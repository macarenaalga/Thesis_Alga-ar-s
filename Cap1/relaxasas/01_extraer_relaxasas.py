#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
01_extraer_relaxasas.py
=======================
Extrae proteinas de relaxasa desde las anotaciones de Bakta, las curva,
las recorta a los N aminoacidos N-terminales y escribe un FASTA listo
para alinear, con los terminales etiquetados a partir de la tabla de
metadatos.

Uso minimo
----------
    python3 01_extraer_relaxasas.py --bakta ruta/al/directorio_bakta

Uso completo
------------
    python3 01_extraer_relaxasas.py \
        --bakta        ruta/al/directorio_bakta \
        --metadatos    tabla_unificada.tsv \
        --salida       relaxasas \
        --recorte      300 \
        --min-long     120

Que produce (en el directorio de salida)
----------------------------------------
    relaxasas_completas.faa      todas las proteinas candidatas, sin recortar
    relaxasas_recortadas.faa     las mismas, recortadas a --recorte aa  <-- entrada del paso 03
    relaxasas_inventario.tsv     una fila por proteina: de donde sale y por que se incluyo
    relaxasas_descartadas.tsv    candidatas excluidas, con el motivo
    relaxasas_por_plasmido.tsv   recuento por plasmido, para cruzar con MOB-typer

Requisitos
----------
    Python >= 3.8. Sin dependencias externas obligatorias.
    pandas es opcional: si no esta instalado, el script lee los metadatos
    con el modulo csv de la biblioteca estandar.
"""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

# ---------------------------------------------------------------------------
# 1. CRITERIO DE IDENTIFICACION DE RELAXASAS
# ---------------------------------------------------------------------------
# Bakta anota las relaxasas de forma heterogenea: a veces con el nombre del
# gen (mobA, traI, trwC, nikB), a veces solo con el producto ("relaxase",
# "conjugative transfer relaxase", "MobA/MobL family protein"), y a veces
# con el dominio Pfam en DbXrefs. Buscamos en los tres campos.
#
# Si agregas o quitas patrones, tocalos aca y volve a correr: el inventario
# registra que patron disparo cada inclusion, asi que el criterio queda
# auditable.

PATRONES_PRODUCTO = [
    # termino generico
    (r"\brelaxase\b",                      "producto:relaxase"),
    (r"\bnickase\b",                       "producto:nickase"),
    (r"\bmobilization\s+protein\b",        "producto:mobilization_protein"),
    (r"\bconjugal\s+transfer\s+(nickase|relaxase)", "producto:conjugal_transfer"),
    # familias
    (r"\bMobA/MobL\b",                     "producto:MobA/MobL"),
    (r"\bMobF\b",                          "producto:MobF"),
    (r"\bMobQ\b",                          "producto:MobQ"),
    (r"\bMobV\b",                          "producto:MobV"),
    (r"\bMobC\b",                          "producto:MobC"),
    (r"\bTraI\b",                          "producto:TraI"),
    (r"\bTrwC\b",                          "producto:TrwC"),
    (r"\bNikB\b",                          "producto:NikB"),
    # OJO: TraA NO va aca. En los sistemas conjugativos tipo F, TraA es la
    # subunidad de PILINA, no la relaxasa (esa es TraI). Incluirla metia 6
    # terminales de ~132 aa, hidrofobicos y sin dominio catalitico, que
    # ensuciaban el alineamiento. Esta en PATRONES_EXCLUSION.
    # dominios descriptivos que Bakta usa a veces
    (r"\bRelaxase/Mobilisation\b",         "producto:dominio_relaxasa"),
    (r"\bDNA\s+relaxase\b",                "producto:DNA_relaxase"),
]

PATRONES_GEN = [
    (r"^mob[AFQVCL]?$",  "gen:mob*"),
    (r"^traI$",          "gen:traI"),      # traA excluido: es pilina
    (r"^trw[CAB]$",      "gen:trw*"),
    (r"^nik[AB]$",       "gen:nik*"),
    (r"^vir[D]2$",       "gen:virD2"),
]

# Dominios Pfam/InterPro asociados a relaxasas. Si Bakta los pone en
# DbXrefs, son la evidencia mas fuerte que tenemos sin correr hmmscan.
PATRONES_DBXREF = [
    (r"PF03389",  "pfam:PF03389_MobA_MobL"),
    (r"PF03432",  "pfam:PF03432_Relaxase"),
    (r"PF12846",  "pfam:PF12846_AAA_10"),       # dominio helicasa de TraI
    (r"PF02534",  "pfam:PF02534_T4SS_TraI"),
    (r"PF13814",  "pfam:PF13814_Relaxase_MobL"),
    (r"PF01076",  "pfam:PF01076_Mob_Pre"),      # MOBV / pre-mob
]

# Falsos positivos frecuentes: proteinas de la maquinaria de conjugacion
# que NO son la relaxasa pero cuyo nombre matchea los patrones de arriba.
# Se excluyen explicitamente y quedan registradas en el archivo de descartes.
PATRONES_EXCLUSION = [
    # TraA = pilina del sistema tipo F, no la relaxasa. Se excluye explicita-
    # mente porque "Conjugal transfer protein TraA" matchea 'conjugal transfer'.
    (r"\bTraA\b",                          "excl:TraA_es_pilina"),
    (r"\bpilin\b",                         "excl:pilina"),
    (r"\bpilus\s+assembly\b",              "excl:ensamblado_de_pilus"),
    (r"\bcoupling\s+protein\b",            "excl:T4CP_no_es_relaxasa"),
    (r"\bTraD\b",                          "excl:TraD_coupling"),
    (r"\bTraG\b",                          "excl:TraG_coupling"),
    (r"\bVirD4\b",                         "excl:VirD4_coupling"),
    (r"\bsingle-strand(ed)?\s+binding\b",  "excl:SSB"),
    (r"\bhelicase\s+subunit\b",            "excl:helicasa_generica"),
    (r"\btopoisomerase\b",                 "excl:topoisomerasa"),
    (r"\bresolvase\b",                     "excl:resolvasa"),
    (r"\bintegrase\b",                     "excl:integrasa"),
    (r"\btransposase\b",                   "excl:transposasa"),
]

RX_PRODUCTO  = [(re.compile(p, re.I), e) for p, e in PATRONES_PRODUCTO]
RX_GEN       = [(re.compile(p, re.I), e) for p, e in PATRONES_GEN]
RX_DBXREF    = [(re.compile(p, re.I), e) for p, e in PATRONES_DBXREF]
RX_EXCLUSION = [(re.compile(p, re.I), e) for p, e in PATRONES_EXCLUSION]


def clasificar(gen, producto, dbxrefs):
    """Devuelve (incluir: bool, etiqueta: str).

    La exclusion tiene prioridad sobre la inclusion: una proteina anotada
    como 'conjugal transfer coupling protein TraD' matchea 'TraD' en los
    patrones de exclusion y se descarta aunque el producto contenga
    'conjugal transfer'.
    """
    campos = " | ".join(x for x in (gen, producto, dbxrefs) if x)
    for rx, etq in RX_EXCLUSION:
        if rx.search(campos):
            return False, etq
    for rx, etq in RX_DBXREF:
        if dbxrefs and rx.search(dbxrefs):
            return True, etq
    for rx, etq in RX_PRODUCTO:
        if producto and rx.search(producto):
            return True, etq
    for rx, etq in RX_GEN:
        if gen and rx.search(gen.strip()):
            return True, etq
    return False, ""


# ---------------------------------------------------------------------------
# 2. LECTURA DE LA SALIDA DE BAKTA
# ---------------------------------------------------------------------------
# Bakta escribe, por muestra, un prefijo comun con varias extensiones:
#   PREFIJO.tsv   tabla de features (la que trae Gene y Product)
#   PREFIJO.faa   proteinas traducidas
#   PREFIJO.gff3  ...
#
# Puede estar organizado de dos maneras, y el script acepta las dos:
#   (a) un subdirectorio por plasmido:  bakta_out/PREFIJO/PREFIJO.tsv
#   (b) todo plano:                     bakta_out/PREFIJO.tsv
#
# Se recorre recursivamente buscando pares .tsv/.faa con el mismo prefijo.
#
# CUIDADO con los archivos auxiliares de Bakta. Ademas de PREFIJO.tsv y
# PREFIJO.faa, Bakta escribe PREFIJO.hypotheticals.tsv y
# PREFIJO.hypotheticals.faa, que al quitarles la extension forman un SEGUNDO
# par valido con prefijo 'PREFIJO.hypotheticals'. Si no se excluyen, el
# script los toma como un plasmido adicional. PREFIJO.inference.tsv tambien
# se descarta (no tiene .faa pareja, pero ensucia el informe).

SUFIJOS_AUXILIARES = (".hypotheticals", ".inference", ".partial", ".tmp")


def localizar_muestras(raiz):
    """Devuelve {prefijo: {'tsv': ruta, 'faa': ruta}} para cada muestra."""
    encontrados = defaultdict(dict)
    for dirpath, _dirnames, filenames in os.walk(raiz):
        for fn in filenames:
            for ext in ("tsv", "faa"):
                if fn.endswith("." + ext):
                    prefijo = fn[: -(len(ext) + 1)]
                    if prefijo.endswith(SUFIJOS_AUXILIARES):
                        continue
                    clave = os.path.join(dirpath, prefijo)
                    encontrados[clave][ext] = os.path.join(dirpath, fn)
    completos, incompletos = {}, []
    for clave, d in encontrados.items():
        if "tsv" in d and "faa" in d:
            completos[clave] = d
        else:
            incompletos.append((clave, sorted(d)))
    return completos, incompletos


def leer_tsv_bakta(ruta):
    """Lee el .tsv de Bakta y devuelve {locus_tag: (gen, producto, dbxrefs)}.

    El .tsv de Bakta trae un bloque de comentarios encabezados con '#'
    y una fila de cabecera que tambien empieza con '#'. Localizamos la
    cabecera real buscando la ultima linea '#' que contenga 'Locus Tag'.
    """
    with open(ruta, "r", encoding="utf-8", errors="replace") as fh:
        lineas = fh.read().splitlines()

    idx_cab = None
    for i, ln in enumerate(lineas):
        if ln.startswith("#") and "locus tag" in ln.lower():
            idx_cab = i
    if idx_cab is None:
        return {}

    cab = [c.strip().lstrip("#").strip() for c in lineas[idx_cab].split("\t")]
    def col(nombre):
        for j, c in enumerate(cab):
            if c.lower() == nombre.lower():
                return j
        return None

    j_lt  = col("Locus Tag")
    j_gen = col("Gene")
    j_pro = col("Product")
    j_db  = col("DbXrefs")
    j_tip = col("Type")
    if j_lt is None:
        return {}

    out = {}
    for ln in lineas[idx_cab + 1:]:
        if not ln or ln.startswith("#"):
            continue
        campos = ln.split("\t")
        if len(campos) <= j_lt:
            continue
        # solo CDS: tRNA/rRNA/oriC no tienen proteina en el .faa
        if j_tip is not None and len(campos) > j_tip and campos[j_tip].strip().lower() not in ("cds", ""):
            continue
        lt = campos[j_lt].strip()
        if not lt:
            continue
        g  = campos[j_gen].strip() if j_gen is not None and len(campos) > j_gen else ""
        p  = campos[j_pro].strip() if j_pro is not None and len(campos) > j_pro else ""
        db = campos[j_db].strip()  if j_db  is not None and len(campos) > j_db  else ""
        out[lt] = (g, p, db)
    return out


def leer_fasta(ruta):
    """Generador de (cabecera_completa, secuencia)."""
    cab, buf = None, []
    with open(ruta, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                if cab is not None:
                    yield cab, "".join(buf)
                cab, buf = ln[1:], []
            elif cab is not None:
                buf.append(ln.strip())
    if cab is not None:
        yield cab, "".join(buf)


# ---------------------------------------------------------------------------
# 3. METADATOS PARA LAS ETIQUETAS DE LOS TERMINALES
# ---------------------------------------------------------------------------
# Se busca cada columna por una lista de nombres alternativos, de modo que
# el script funcione con tabla_unificada.tsv, con metadatos.csv o con
# cualquier tabla que tenga un identificador y las variables de interes.

ALIAS = {
    "id":       ["ID", "id", "accession", "Accession", "Nombre", "nombre"],
    "especie":  ["Especie", "especie", "Species", "species", "Organism"],
    "nicho":    ["Niche", "niche", "Nicho", "nicho"],
    "cluster":  ["primary_cluster_id", "primary_cluster", "cluster",
                 "mob_cluster", "primary cluster id"],
    "mob":      ["relaxase_type_accession", "relaxase_type", "mob_type",
                 "relaxase", "rep_type", "mob_suite_relaxase"],
    "pais":     ["Country", "country", "Pais", "pais"],
}


def normalizar_acc(s):
    """Devuelve el accession a partir del prefijo de Bakta o del ID de la tabla.

    Los nombres que produce PICCIS tienen la forma
        AP009388_1__mob_recon__plasmid_AE415
    de la que el accession es la parte anterior al primer '__', con el
    guion bajo final convertido en punto:
        AP009388_1  ->  AP009388.1
    La misma funcion se aplica a los prefijos de Bakta y a la columna ID de
    la tabla de metadatos, de modo que los dos lados normalizan igual.
    """
    s = str(s).split("__")[0].strip()
    s = re.sub(r"[-_](\d+)$", r".\1", s)
    return s


def extraer_bin(prefijo):
    """Devuelve el bin de mob_recon si el nombre lo trae, o ''.

        AP009388_1__mob_recon__plasmid_AE415  ->  AE415
        AP009388_1__mob_recon__plasmid_novel_1 ->  novel_1

    Hace falta porque mob_recon puede repartir una misma entrada en varios
    replicones: dos prefijos distintos dan el MISMO accession, y sin el bin
    los terminales de los dos replicones quedarian indistinguibles.
    """
    m = re.search(r"plasmid[_-](.+)$", str(prefijo))
    if m:
        return m.group(1).strip()
    partes = [p for p in str(prefijo).split("__") if p]
    return partes[-1] if len(partes) > 1 else ""


def leer_metadatos(ruta):
    if not ruta:
        return {}
    # deteccion de delimitador y codificacion, en ese orden de preferencia
    for enc in ("utf-8", "latin-1"):
        try:
            with open(ruta, "r", encoding=enc, errors="strict") as fh:
                muestra = fh.read(8192)
            break
        except UnicodeDecodeError:
            continue
    else:
        enc, muestra = "latin-1", ""
    delim = "\t"
    if muestra:
        try:
            delim = csv.Sniffer().sniff(muestra, delimiters="\t,;").delimiter
        except csv.Error:
            delim = "\t" if "\t" in muestra.splitlines()[0] else ";"

    with open(ruta, "r", encoding=enc, errors="replace", newline="") as fh:
        filas = list(csv.DictReader(fh, delimiter=delim))
    if not filas:
        return {}

    cabeceras = list(filas[0].keys())
    def resolver(clave):
        for cand in ALIAS[clave]:
            for c in cabeceras:
                if c and c.strip().lower() == cand.lower():
                    return c
        return None

    cols = {k: resolver(k) for k in ALIAS}
    if not cols["id"]:
        sys.stderr.write(
            "AVISO: no encontre columna de identificador en %s.\n"
            "       Columnas disponibles: %s\n"
            "       Los terminales van a quedar etiquetados solo con el accession.\n"
            % (ruta, ", ".join(c for c in cabeceras if c))
        )
        return {}

    meta = {}
    for f in filas:
        acc = normalizar_acc(f.get(cols["id"], ""))
        if not acc:
            continue
        meta[acc] = {
            k: (f.get(cols[k], "") or "").strip()
            for k in ("especie", "nicho", "cluster", "mob", "pais")
            if cols[k]
        }
    return meta


def abreviar_especie(s):
    """'Burkholderia multivorans ATCC 17616' -> 'Bmultivorans'."""
    s = re.sub(r"[^A-Za-z ]", " ", str(s)).split()
    if len(s) >= 2:
        return (s[0][0] + s[1]).replace(" ", "")
    return "".join(s) or "sp"


def limpiar_etiqueta(s):
    """Deja solo caracteres que Newick y los programas de arbol toleran."""
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", str(s))
    return re.sub(r"_+", "_", s).strip("_")


# ---------------------------------------------------------------------------
# 4. PROGRAMA PRINCIPAL
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description="Extrae y curva relaxasas desde anotaciones de Bakta.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ap.add_argument("--bakta", required=True,
                    help="directorio con la salida de Bakta (se recorre recursivamente)")
    ap.add_argument("--metadatos", default=None,
                    help="tabla con ID, Especie, Niche, primary_cluster_id "
                         "(tabla_unificada.tsv o metadatos.csv)")
    ap.add_argument("--salida", default="relaxasas",
                    help="directorio de salida")
    ap.add_argument("--recorte", type=int, default=300,
                    help="aminoacidos N-terminales a conservar (0 = no recortar)")
    ap.add_argument("--min-long", type=int, default=120,
                    help="descarta proteinas mas cortas que esto (fragmentos)")
    ap.add_argument("--max-long", type=int, default=3000,
                    help="descarta proteinas mas largas que esto (fusiones/quimeras)")
    ap.add_argument("--sin-dedup", action="store_true",
                    help="conserva secuencias identicas en lugar de colapsarlas")
    args = ap.parse_args()

    if not os.path.isdir(args.bakta):
        sys.exit("ERROR: no existe el directorio %s" % args.bakta)
    os.makedirs(args.salida, exist_ok=True)

    muestras, incompletos = localizar_muestras(args.bakta)
    if not muestras:
        sys.exit(
            "ERROR: no encontre pares .tsv/.faa en %s.\n"
            "       Verifica que apuntas al directorio de salida de Bakta.\n"
            % args.bakta
        )
    print("Muestras con .tsv y .faa: %d" % len(muestras))
    if incompletos:
        print("Prefijos incompletos (ignorados): %d" % len(incompletos))
        for clave, exts in incompletos[:5]:
            print("   %s  (solo %s)" % (os.path.basename(clave), ", ".join(exts)))

    meta = leer_metadatos(args.metadatos)
    if args.metadatos:
        print("Metadatos leidos: %d registros" % len(meta))

    # Si dos prefijos de Bakta distintos dan el mismo accession (mob_recon
    # reparte una entrada en varios replicones), hay que incluir el bin en la
    # etiqueta para no confundirlos. Se decide una sola vez, mirando todo el
    # conjunto, para que las etiquetas queden homogeneas.
    accs = defaultdict(list)
    for clave in muestras:
        accs[normalizar_acc(os.path.basename(clave))].append(clave)
    repetidos = {a for a, v in accs.items() if len(v) > 1}
    if repetidos:
        print("Accession con mas de un replicon de mob_recon: %d"
              % len(repetidos))
        print("   -> las etiquetas incluyen el bin para distinguirlos")

    incluidas   = []   # (etiqueta, secuencia, dict_inventario)
    descartadas = []
    por_plasmido = defaultdict(int)
    sin_meta = set()

    for clave in sorted(muestras):
        rutas = muestras[clave]
        prefijo = os.path.basename(clave)
        acc = normalizar_acc(prefijo)
        binp = extraer_bin(prefijo)
        # identificador que va en la etiqueta del terminal
        idet = "%s_%s" % (acc, binp) if (acc in repetidos and binp) else acc
        anot = leer_tsv_bakta(rutas["tsv"])
        if not anot:
            print("  AVISO: no pude parsear la cabecera de %s" % rutas["tsv"])
            continue

        if meta and acc not in meta:
            sin_meta.add(acc)

        m = meta.get(acc, {})
        esp    = abreviar_especie(m.get("especie", "")) if m.get("especie") else "sp"
        nicho  = (m.get("nicho", "") or "NA")[:12]
        clus   = m.get("cluster", "") or "NA"

        for cab, seq in leer_fasta(rutas["faa"]):
            # el .faa de Bakta pone el locus tag como primer token
            lt = cab.split()[0].strip()
            if lt not in anot:
                continue
            gen, producto, dbx = anot[lt]
            incluir, etq = clasificar(gen, producto, dbx)
            seq = seq.replace("*", "").strip()

            if not incluir:
                continue
            if len(seq) < args.min_long:
                descartadas.append((acc, lt, gen, producto, len(seq),
                                    "corta_<%d" % args.min_long))
                continue
            if len(seq) > args.max_long:
                descartadas.append((acc, lt, gen, producto, len(seq),
                                    "larga_>%d" % args.max_long))
                continue

            por_plasmido[idet] += 1
            n = por_plasmido[idet]
            etiqueta = limpiar_etiqueta(
                "%s_%s_%s_%s_r%d" % (idet, esp, nicho, clus, n)
            )
            incluidas.append((etiqueta, seq, {
                "accession": acc,
                "bakta_prefijo": prefijo,
                "bin_mob_recon": binp,
                "locus_tag": lt,
                "gen": gen,
                "producto": producto,
                "dbxrefs": dbx,
                "criterio": etq,
                "longitud": len(seq),
                "especie": m.get("especie", ""),
                "nicho": m.get("nicho", ""),
                "cluster": clus,
                "mob_suite": m.get("mob", ""),
                "pais": m.get("pais", ""),
                "etiqueta": etiqueta,
            }))

    if not incluidas:
        sys.exit(
            "ERROR: no se identifico ninguna relaxasa.\n"
            "       Revisa los patrones de PATRONES_PRODUCTO / PATRONES_GEN:\n"
            "       es posible que tu version de Bakta use nombres distintos.\n"
            "       Para ver que productos hay, corre:\n"
            "         cut -f8 %s/*/*.tsv | sort -u | grep -i -E 'mob|tra|relax|nick'\n"
            % args.bakta
        )

    # --- deduplicacion de secuencias identicas ------------------------------
    # Dos plasmidos recurrentes en cepas distintas portan la misma relaxasa.
    # Para el arbol se colapsan (un terminal por secuencia unica) y se anota
    # en la etiqueta cuantos plasmidos la comparten; el inventario conserva
    # la correspondencia completa.
    if args.sin_dedup:
        finales = incluidas
        colapsos = {}
    else:
        porseq = defaultdict(list)
        for etiqueta, seq, inv in incluidas:
            porseq[seq].append((etiqueta, inv))
        finales, colapsos = [], {}
        for seq, lista in porseq.items():
            etiqueta, inv = lista[0]
            if len(lista) > 1:
                etiqueta = "%s_x%d" % (etiqueta, len(lista))
                colapsos[etiqueta] = [i["accession"] for _e, i in lista]
            inv = dict(inv, etiqueta=etiqueta,
                       n_plasmidos_identicos=len(lista),
                       plasmidos_identicos=";".join(i["accession"] for _e, i in lista))
            finales.append((etiqueta, seq, inv))
        finales.sort(key=lambda t: t[0])

    # --- escritura -----------------------------------------------------------
    def escribir_fasta(ruta, registros, recorte):
        with open(ruta, "w", encoding="utf-8") as fh:
            for etiqueta, seq, _inv in registros:
                s = seq[:recorte] if recorte else seq
                fh.write(">%s\n" % etiqueta)
                for i in range(0, len(s), 60):
                    fh.write(s[i:i + 60] + "\n")

    f_comp = os.path.join(args.salida, "relaxasas_completas.faa")
    f_rec  = os.path.join(args.salida, "relaxasas_recortadas.faa")
    escribir_fasta(f_comp, finales, 0)
    escribir_fasta(f_rec,  finales, args.recorte)

    campos = ["etiqueta", "accession", "bin_mob_recon", "bakta_prefijo",
              "locus_tag", "gen", "producto",
              "criterio", "longitud", "especie", "nicho", "cluster",
              "mob_suite", "pais", "n_plasmidos_identicos",
              "plasmidos_identicos", "dbxrefs"]
    with open(os.path.join(args.salida, "relaxasas_inventario.tsv"),
              "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for _e, _s, inv in finales:
            w.writerow(inv)

    with open(os.path.join(args.salida, "relaxasas_descartadas.tsv"),
              "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["accession", "locus_tag", "gen", "producto",
                    "longitud", "motivo"])
        w.writerows(descartadas)

    with open(os.path.join(args.salida, "relaxasas_por_plasmido.tsv"),
              "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["identificador", "n_relaxasas"])
        for acc in sorted(por_plasmido):
            w.writerow([acc, por_plasmido[acc]])

    # --- resumen -------------------------------------------------------------
    n_plas = len(por_plasmido)
    print("\n" + "=" * 62)
    print("RESUMEN")
    print("=" * 62)
    print("Plasmidos procesados                  : %d" % len(muestras))
    print("Plasmidos con >=1 relaxasa            : %d" % n_plas)
    print("Plasmidos sin relaxasa detectada      : %d" % (len(muestras) - n_plas))
    print("Relaxasas candidatas (antes de dedup) : %d" % len(incluidas))
    print("Terminales en el FASTA final          : %d" % len(finales))
    print("Descartadas por longitud              : %d" % len(descartadas))
    if colapsos:
        print("Secuencias compartidas por >1 plasmido : %d" % len(colapsos))
    if sin_meta:
        print("\nAVISO: %d accession sin fila en los metadatos; sus terminales"
              % len(sin_meta))
        print("       quedaron etiquetados con 'sp_NA_NA'. Primeros:")
        for a in sorted(sin_meta)[:8]:
            print("         %s" % a)

    criterios = defaultdict(int)
    for _e, _s, inv in finales:
        criterios[inv["criterio"]] += 1
    print("\nCriterio que disparo cada inclusion:")
    for k in sorted(criterios, key=lambda x: -criterios[x]):
        print("   %-34s %d" % (k, criterios[k]))

    print("\nSalida:")
    print("   %s" % f_comp)
    print("   %s   <-- entrada del paso 03" % f_rec)
    print("   %s" % os.path.join(args.salida, "relaxasas_inventario.tsv"))

    if len(finales) < 4:
        print("\nATENCION: con %d terminales no hay arbol que reconstruir."
              % len(finales))
    print("\nSiguiente paso:")
    print("   bash 02_descargar_referencias.sh")
    print("   bash 03_alinear_y_arbol.sh %s referencias/referencias_relaxasas.faa"
          % f_rec)


if __name__ == "__main__":
    main()
