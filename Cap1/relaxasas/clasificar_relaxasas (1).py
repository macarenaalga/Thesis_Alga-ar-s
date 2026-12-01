#!/usr/bin/env python3
"""Clasifica por clase MOB cada secuencia de relaxasa del arbol, una por una.

Por que hace falta: la columna relaxase_type(s) de tabla_unificada.tsv es la clase
que MOB-typer asigna AL PLASMIDO. Veintisiete de los 69 plasmidos con relaxasa
llevan mas de una, de modo que esa clase no puede atribuirse a una secuencia en
particular. Este script clasifica cada secuencia contra la misma base de
referencia que usa MOB-typer, de modo que cada hoja del arbol reciba su propia
clase, y despues contrasta ambas asignaciones.

Salidas (en --salida-dir):
  relaxasas_clase_mob.tsv          clase por secuencia, con su mejor hit
  relaxasas_inventario_con_mob.tsv el inventario con la columna mob_suite poblada
  informe_concordancia_mob.txt     contraste secuencia vs plasmido

Uso tipico:
  python3 clasificar_relaxasas.py \\
      --consultas  relaxasas/alineamiento/relaxasas_recortadas.faa \\
      --inventario relaxasas/anotacion/relaxasas_inventario.tsv \\
      --tabla      tabla_unificada.tsv

La base de MOB-suite se detecta sola si el paquete esta instalado en el entorno
activo; si no, pasale la ruta con --mob-db.
"""
from __future__ import annotations

import argparse
import csv
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

CAMPOS_BLAST = ["qseqid", "sseqid", "stitle", "pident", "length",
                "qlen", "slen", "evalue", "bitscore"]


# --------------------------------------------------------------------- utilidades
def salir(msg: str) -> None:
    sys.exit(f"ERROR: {msg}")


def localizar_mob_db(ruta_dada: str | None) -> Path:
    """Devuelve el FASTA de relaxasas de referencia de MOB-suite."""
    if ruta_dada:
        p = Path(ruta_dada)
        if not p.is_file():
            salir(f"no existe el archivo indicado en --mob-db: {p}")
        return p

    try:
        import mob_suite  # noqa: F401  (solo para ubicar el paquete)
        base = Path(mob_suite.__file__).parent / "databases"
    except Exception:
        salir("MOB-suite no esta instalado en este entorno. Activa el entorno de "
              "MOB-suite o pasa la ruta del FASTA de relaxasas con --mob-db "
              "(suele ser <...>/mob_suite/databases/mob.proteins.faa).")

    for nombre in ("mob.proteins.faa", "mob.proteins.fas", "mob.proteins.fasta"):
        cand = base / nombre
        if cand.is_file():
            return cand
    salir(f"no encontre el FASTA de relaxasas dentro de {base}. "
          f"Pasalo con --mob-db. Contenido: {sorted(p.name for p in base.glob('*'))[:20]}")


def leer_fasta_ids(fasta: Path) -> list[str]:
    ids = []
    with fasta.open(encoding="utf8", errors="replace") as fh:
        for linea in fh:
            if linea.startswith(">"):
                ids.append(linea[1:].split()[0].strip())
    return ids


def clase_desde_cabecera(texto: str, patron: re.Pattern) -> str | None:
    m = patron.search(texto)
    return m.group(0).upper() if m else None


# ------------------------------------------------------------------------ BLAST
def correr_blast(consultas: Path, mob_db: Path, trabajo: Path,
                 evalue: float, hilos: int) -> Path:
    for prog in ("makeblastdb", "blastp"):
        if shutil.which(prog) is None:
            salir(f"falta {prog} en el PATH. Activa el entorno que tenga BLAST+ "
                  "(el de MOB-suite ya lo trae).")

    trabajo.mkdir(parents=True, exist_ok=True)
    db = trabajo / "mob_proteins"
    subprocess.run(["makeblastdb", "-in", str(mob_db), "-dbtype", "prot",
                    "-out", str(db)], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)

    crudo = trabajo / "blastp_relaxasas.tsv"
    subprocess.run(["blastp",
                    "-query", str(consultas), "-db", str(db),
                    "-outfmt", "6 " + " ".join(CAMPOS_BLAST),
                    "-evalue", str(evalue),
                    "-max_target_seqs", "25",
                    "-num_threads", str(hilos),
                    "-out", str(crudo)], check=True)
    return crudo


def mejor_hit(crudo: Path, min_ident: float, min_cov: float,
              patron: re.Pattern) -> tuple[dict, Counter]:
    """Mejor hit por consulta, aplicando identidad y cobertura minimas."""
    mejores: dict[str, dict] = {}
    motivos = Counter()
    with crudo.open(encoding="utf8", errors="replace") as fh:
        for fila in csv.reader(fh, delimiter="\t"):
            if len(fila) < len(CAMPOS_BLAST):
                continue
            h = dict(zip(CAMPOS_BLAST, fila))
            pident = float(h["pident"])
            aln, qlen, slen = int(h["length"]), int(h["qlen"]), int(h["slen"])
            cov_q, cov_s = aln / qlen * 100, aln / slen * 100
            if pident < min_ident:
                motivos["identidad baja"] += 1
                continue
            if min(cov_q, cov_s) < min_cov:
                motivos["cobertura baja"] += 1
                continue
            clase = clase_desde_cabecera(h["sseqid"] + " " + h["stitle"], patron)
            if clase is None:
                motivos["cabecera sin clase MOB"] += 1
                continue
            bits = float(h["bitscore"])
            prev = mejores.get(h["qseqid"])
            if prev is None or bits > prev["bitscore"]:
                mejores[h["qseqid"]] = dict(
                    clase=clase, hit=h["sseqid"], titulo=h["stitle"][:90],
                    pident=pident, cov_q=cov_q, cov_s=cov_s,
                    evalue=h["evalue"], bitscore=bits)
    return mejores, motivos


# ------------------------------------------------------------------- inventario
def cargar_inventario(ruta: Path) -> tuple[list[dict], list[str]]:
    with ruta.open(encoding="utf8", errors="replace") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        filas = list(rd)
        cols = list(rd.fieldnames or [])
    if "etiqueta" not in cols:
        salir(f"{ruta} no tiene columna 'etiqueta'")
    if "mob_suite" not in cols:
        cols.append("mob_suite")
    return filas, cols


def clase_por_plasmido(tabla: Path) -> dict[str, str]:
    """Clase que MOB-typer asigna a cada plasmido, desde tabla_unificada.tsv."""
    out: dict[str, str] = {}
    with tabla.open(encoding="utf8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            crudo = (r.get("ID") or "").split("__")[0]
            # NZ_CP011506_1 -> NZ_CP011506.1
            acc = re.sub(r"_(\d+)$", r".\1", crudo)
            clase = (r.get("relaxase_type(s)") or "").strip()
            if acc and clase and clase != "-":
                out[acc] = clase
    return out


# ----------------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--consultas", required=True, type=Path,
                    help="FASTA de las relaxasas del arbol (relaxasas_recortadas.faa)")
    ap.add_argument("--inventario", required=True, type=Path,
                    help="relaxasas_inventario.tsv")
    ap.add_argument("--tabla", required=True, type=Path,
                    help="tabla_unificada.tsv, para la clase por plasmido")
    ap.add_argument("--mob-db", default=None,
                    help="FASTA de relaxasas de referencia de MOB-suite "
                         "(por defecto se busca en el paquete instalado)")
    ap.add_argument("--salida-dir", type=Path, default=Path("."))
    ap.add_argument("--min-ident", type=float, default=80.0,
                    help="identidad minima %%, por defecto 80 como MOB-typer")
    ap.add_argument("--min-cov", type=float, default=80.0,
                    help="cobertura minima %% sobre consulta y referencia, "
                         "por defecto 80")
    ap.add_argument("--evalue", type=float, default=1e-5)
    ap.add_argument("--hilos", type=int, default=4)
    ap.add_argument("--patron-clase", default=r"MOB[A-Z]",
                    help="expresion regular que extrae la clase de la cabecera "
                         "de la referencia; verificala con --mostrar-cabeceras")
    ap.add_argument("--mostrar-cabeceras", action="store_true",
                    help="imprime diez cabeceras de la base y termina, para "
                         "comprobar que el patron de clase es el correcto")
    ap.add_argument("--blast-existente", type=Path, default=None,
                    help="reutiliza una salida de blastp ya calculada")
    args = ap.parse_args()

    patron = re.compile(args.patron_clase)
    mob_db = localizar_mob_db(args.mob_db)
    print(f"base de referencia : {mob_db}")

    if args.mostrar_cabeceras:
        with mob_db.open(encoding="utf8", errors="replace") as fh:
            vistas = 0
            for linea in fh:
                if linea.startswith(">"):
                    c = clase_desde_cabecera(linea, patron)
                    print(f"  {linea.rstrip()[:100]}   -> clase: {c}")
                    vistas += 1
                    if vistas == 10:
                        break
        return

    for p in (args.consultas, args.inventario, args.tabla):
        if not p.is_file():
            salir(f"no existe {p}")
    args.salida_dir.mkdir(parents=True, exist_ok=True)

    ids = leer_fasta_ids(args.consultas)
    print(f"secuencias de consulta: {len(ids)}")

    crudo = args.blast_existente or correr_blast(
        args.consultas, mob_db, args.salida_dir / "blast_tmp",
        args.evalue, args.hilos)
    mejores, motivos = mejor_hit(crudo, args.min_ident, args.min_cov, patron)
    print(f"clasificadas: {len(mejores)} de {len(ids)}")
    if motivos:
        print("  hits descartados por:",
              ", ".join(f"{k} ({v})" for k, v in motivos.most_common()))
    if not mejores:
        print("\nNINGUNA secuencia supero los umbrales. Antes de bajarlos, corre con "
              "--mostrar-cabeceras y comproba que --patron-clase extrae bien la clase.")

    # ---- salida 1: clase por secuencia
    f1 = args.salida_dir / "relaxasas_clase_mob.tsv"
    with f1.open("w", newline="", encoding="utf8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["etiqueta", "clase_mob_secuencia", "hit_referencia",
                    "pident", "cov_consulta", "cov_referencia", "evalue",
                    "titulo_referencia"])
        for q in ids:
            m = mejores.get(q)
            w.writerow([q, m["clase"] if m else "sin_clasificar",
                        m["hit"] if m else "", f"{m['pident']:.1f}" if m else "",
                        f"{m['cov_q']:.1f}" if m else "",
                        f"{m['cov_s']:.1f}" if m else "",
                        m["evalue"] if m else "", m["titulo"] if m else ""])
    print("escrito:", f1)

    # ---- salida 2: inventario con mob_suite poblada
    filas, cols = cargar_inventario(args.inventario)
    sin_hoja = 0
    for r in filas:
        m = mejores.get(r["etiqueta"])
        r["mob_suite"] = m["clase"] if m else ""
        if r["etiqueta"] not in ids:
            sin_hoja += 1
    f2 = args.salida_dir / "relaxasas_inventario_con_mob.tsv"
    with f2.open("w", newline="", encoding="utf8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(filas)
    print("escrito:", f2)
    if sin_hoja:
        print(f"  aviso: {sin_hoja} filas del inventario no aparecen en el FASTA "
              "de consultas; revisa que ambos sean de la misma corrida.")

    # ---- salida 3: contraste secuencia vs plasmido
    porpl = clase_por_plasmido(args.tabla)
    coincide = discrepa = sin_dato = sin_clase_sec = 0
    lineas_disc, lineas_multi = [], []
    por_plasmido_clases = defaultdict(set)

    for r in filas:
        et = r["etiqueta"]
        sec = mejores.get(et, {}).get("clase")
        pls = [p for p in (r.get("plasmidos_identicos") or "").split(";") if p]
        if not pls and r.get("accession"):
            pls = [r["accession"]]
        for p in pls:
            if sec:
                por_plasmido_clases[p].add(sec)
        clases_pl = {porpl[p] for p in pls if p in porpl}
        if sec is None:
            sin_clase_sec += 1
            continue
        if not clases_pl:
            sin_dato += 1
            continue
        if any(sec in c.split(",") for c in clases_pl):
            coincide += 1
        else:
            discrepa += 1
            lineas_disc.append(
                f"  {et}\n      clase por secuencia : {sec}\n"
                f"      clase del plasmido  : {', '.join(sorted(clases_pl))}\n"
                f"      producto anotado    : {r.get('producto', '')}\n"
                f"      plasmidos           : {', '.join(pls)}")

    for p, cs in sorted(por_plasmido_clases.items()):
        if len(cs) > 1:
            lineas_multi.append(f"  {p}: {', '.join(sorted(cs))}")

    f3 = args.salida_dir / "informe_concordancia_mob.txt"
    with f3.open("w", encoding="utf8") as fh:
        pr = lambda *a: print(*a, file=fh)
        pr("Contraste entre la clase MOB de cada secuencia y la del plasmido")
        pr("=" * 66)
        pr(f"consultas                                  : {len(ids)}")
        pr(f"clasificadas por secuencia                 : {len(mejores)}")
        pr(f"  identidad minima                         : {args.min_ident} %")
        pr(f"  cobertura minima (consulta y referencia) : {args.min_cov} %")
        pr(f"  e-value maximo                           : {args.evalue}")
        pr("")
        pr(f"coinciden con la clase del plasmido        : {coincide}")
        pr(f"discrepan                                  : {discrepa}")
        pr(f"sin clase del plasmido con que comparar    : {sin_dato}")
        pr(f"sin clasificar por secuencia               : {sin_clase_sec}")
        pr("")
        pr("Nota: una secuencia 'coincide' si su clase esta entre las que MOB-typer")
        pr("informa para el plasmido. En los plasmidos con varias relaxasas, la clase")
        pr("por plasmido es un conjunto y la coincidencia es por lo tanto mas laxa.")
        if lineas_disc:
            pr("\nDiscrepancias")
            pr("-" * 66)
            pr("Son los casos donde la clasificacion por secuencia aporta algo que la")
            pr("del plasmido no podia dar. Revisalos uno por uno.")
            pr("\n".join(lineas_disc))
        pr("\nPlasmidos con relaxasas de mas de una clase, segun las secuencias")
        pr("-" * 66)
        pr("\n".join(lineas_multi) if lineas_multi
           else "  ninguno: cada plasmido porta relaxasas de una sola clase")
        pr("\nReparto de clases por secuencia")
        pr("-" * 66)
        for c, n in Counter(m["clase"] for m in mejores.values()).most_common():
            pr(f"  {c:8} {n}")
        if sin_clase_sec:
            pr(f"  {'(ninguna)':8} {sin_clase_sec}")
    print("escrito:", f3)
    print(f"\ncoinciden {coincide} · discrepan {discrepa} · "
          f"sin dato {sin_dato} · sin clasificar {sin_clase_sec}")
    print(f"Lee {f3} y revisa las discrepancias: son el resultado interesante.")


if __name__ == "__main__":
    main()
