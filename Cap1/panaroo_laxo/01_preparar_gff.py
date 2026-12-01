#!/usr/bin/env python3
"""
Prepara los GFF3 de Bakta para correr Panaroo por fuera de PICCIS.

Replica exactamente el preprocesamiento del pipeline, de modo que la
corrida con parametros por defecto sea una reproduccion legitima de la
publicada y no una aproximacion.

Que hace:
  - recorre la carpeta de salida de Bakta, un subdirectorio por plasmido
  - se queda con los plasmidos del conjunto de analisis, leidos de
    piccis_score.tsv (los que tienen al menos una deteccion)
  - descarta los GFF3 sin ningun CDS, igual que hace PICCIS
  - SANEA cada GFF3 con el mismo criterio que _sanitizar_gff3() del
    pipeline: retira las lineas CDS cuya traduccion tiene un codon de
    parada antes del final
  - deja los archivos saneados en la carpeta de salida

Sobre el saneado
----------------
PICCIS traduce cada CDS con Bio.Seq.translate() y descarta la linea si
aparece "*" en aa_str[:-1], es decir en cualquier posicion menos la
ultima. Aca no se usa Biopython: para detectar un codon de parada basta
con comparar cada triplete contra TAA, TAG y TGA, que son los mismos en
la tabla 1 que usa el pipeline y en la 11 que usa Bakta. El resultado es
identico y el script no depende de una biblioteca externa.

Dos detalles del pipeline que se reproducen tal cual, aunque sean
discutibles, porque el objetivo es que las dos corridas coincidan:
  - solo se evaluan las lineas CDS. Si un CDS se retira, la linea "gene"
    correspondiente queda en el archivo.
  - los codones con letras ambiguas (N) no cuentan como parada.

Uso:
  python3 01_preparar_gff.py \
      --bakta  ~/Escritorio/plasmidos_piccis/bakta_out \
      --score  ~/Escritorio/plasmidos_piccis/piccis_score.tsv \
      --salida ~/Escritorio/panaroo_laxo/gff
"""

import argparse
import csv
import re
import sys
from pathlib import Path

STOPS = {"TAA", "TAG", "TGA"}
COMPLEMENTO = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def normalizar(nombre):
    """AM747723_1__mob_recon__plasmid_AD976 -> AM747723.1"""
    base = str(nombre).split("__")[0].strip()
    return re.sub(r"[-_](\d+)$", r".\1", base)


def leer_conjunto(ruta_score):
    """Accesiones con al menos una deteccion positiva."""
    incluidos, excluidos = set(), set()
    with open(ruta_score, newline="") as fh:
        for fila in csv.DictReader(fh, delimiter="\t"):
            ident = (fila.get("ID") or "").strip()
            if not ident:
                continue
            acc = normalizar(ident)
            if (fila.get("confiabilidad") or "").strip() == "No plasmids":
                excluidos.add(acc)
            else:
                incluidos.add(acc)
    return incluidos, excluidos


def leer_fasta(ruta):
    """Lee un FASTA a un diccionario {id: secuencia}. Sin dependencias."""
    seqs, ident, trozos = {}, None, []
    with open(ruta, errors="replace") as fh:
        for linea in fh:
            if linea.startswith(">"):
                if ident is not None:
                    seqs[ident] = "".join(trozos)
                ident = linea[1:].split()[0] if len(linea) > 1 else ""
                trozos = []
            else:
                trozos.append(linea.strip())
    if ident is not None:
        seqs[ident] = "".join(trozos)
    return seqs


def revcomp(s):
    return s.translate(COMPLEMENTO)[::-1]


def tiene_stop_interno(seq):
    """True si hay un codon de parada antes del ultimo codon completo."""
    n_codones = len(seq) // 3
    if n_codones < 2:
        return False
    for i in range(n_codones - 1):          # se excluye el ultimo, como [:-1]
        if seq[i * 3:i * 3 + 3].upper() in STOPS:
            return True
    return False


def sanear(ruta_gff, seqs):
    """Devuelve (lineas_resultantes, n_cds, n_removidos)."""
    salida, n_cds, removidos = [], 0, 0
    en_fasta = False

    with open(ruta_gff, errors="replace") as fh:
        for linea in fh:
            if linea.startswith("##FASTA"):
                en_fasta = True
            if en_fasta:
                salida.append(linea)
                continue
            if linea.startswith("#") or not linea.strip():
                salida.append(linea)
                continue

            campos = linea.split("\t")
            if len(campos) < 9:
                salida.append(linea)
                continue

            tipo = campos[2]
            if tipo not in ("CDS", "gene"):
                salida.append(linea)
                continue
            if tipo == "CDS":
                n_cds += 1

            if seqs and tipo == "CDS":
                seqid = campos[0]
                if seqid in seqs:
                    try:
                        inicio = int(campos[3]) - 1
                        fin = int(campos[4])
                    except ValueError:
                        salida.append(linea)
                        continue
                    sub = seqs[seqid][inicio:fin]
                    if campos[6] == "-":
                        sub = revcomp(sub)
                    if tiene_stop_interno(sub):
                        removidos += 1
                        continue

            salida.append(linea)

    return salida, n_cds, removidos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bakta", required=True, type=Path)
    ap.add_argument("--score", required=True, type=Path)
    ap.add_argument("--salida", required=True, type=Path)
    args = ap.parse_args()

    for ruta in (args.bakta, args.score):
        if not ruta.exists():
            sys.exit(f"ERROR: no existe {ruta}")

    incluidos, excluidos = leer_conjunto(args.score)
    print(f"Conjunto de analisis segun piccis_score: {len(incluidos)} plasmidos")
    print(f"Excluidos por ausencia de deteccion    : {len(excluidos)}")

    args.salida.mkdir(parents=True, exist_ok=True)
    for viejo in args.salida.glob("*.gff3"):
        viejo.unlink()

    escritos, vistos = [], set()
    sin_fasta_externo, sin_cds, no_gff = [], [], []
    total_removidos = 0

    for sub in sorted(p for p in args.bakta.iterdir() if p.is_dir()):
        acc = normalizar(sub.name)
        if acc not in incluidos:
            continue
        if acc in vistos:
            print(f"  AVISO: {acc} aparece mas de una vez en bakta_out; "
                  f"se conserva el primero")
            continue

        candidatos = sorted(sub.glob("*.gff3"))
        if not candidatos:
            no_gff.append(sub.name)
            continue
        gff = candidatos[0]

        # El .fna que PICCIS busca: mismo nombre, o el primero del directorio.
        fna = gff.with_suffix(".fna")
        if not fna.exists():
            fna = next(iter(sorted(sub.glob("*.fna"))), None)
        seqs = leer_fasta(fna) if (fna and fna.exists()) else {}
        if not seqs:
            sin_fasta_externo.append(sub.name)

        lineas, n_cds, removidos = sanear(gff, seqs)
        if n_cds == 0:
            sin_cds.append(sub.name)
            continue

        (args.salida / f"{acc}.gff3").write_text("".join(lineas))
        escritos.append(acc)
        vistos.add(acc)
        total_removidos += removidos
        if removidos:
            print(f"  {acc}: {removidos} CDS con codon de parada interno retirados "
                  f"(de {n_cds})")

    print(f"\nGFF3 escritos en {args.salida}: {len(escritos)}")
    print(f"CDS retirados por el saneado, en total: {total_removidos}")

    faltantes = sorted(incluidos - vistos)
    if faltantes:
        print(f"\nFALTAN {len(faltantes)} plasmidos del conjunto, sin GFF3 utilizable:")
        for a in faltantes:
            print(f"  {a}")
    if sin_fasta_externo:
        print(f"\nAVISO: {len(sin_fasta_externo)} plasmidos sin .fna en su carpeta. "
              f"Sus CDS no se evaluaron, igual que haria PICCIS:")
        for n in sin_fasta_externo:
            print(f"  {n}")
    for etiqueta, lista in (("sin ningun CDS", sin_cds),
                            ("sin archivo .gff3", no_gff)):
        if lista:
            print(f"\nDescartados por estar {etiqueta}: {len(lista)}")
            for n in lista:
                print(f"  {n}")

    if len(escritos) != len(incluidos):
        print("\nATENCION: el numero de GFF3 no coincide con el conjunto de "
              "analisis. Revisá la lista de faltantes antes de correr Panaroo.")
        sys.exit(1)

    print("\nListo. El numero de GFF3 coincide con el conjunto de analisis.")


if __name__ == "__main__":
    main()
