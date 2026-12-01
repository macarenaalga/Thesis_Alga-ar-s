#!/usr/bin/env python3
"""
Compara la particion del pangenoma entre las corridas de Panaroo.

Produce la tabla que va al capitulo: para cada umbral, cuantas familias
hay en core, soft-core, shell y cloud, y cual es la frecuencia maxima
alcanzada por una familia. Esa ultima cifra es la que responde la
objecion: si al aflojar el criterio de agrupamiento la familia mas
frecuente sigue muy por debajo del total, el core vacio no es un
artefacto del umbral.

Uso:
  python3 03_comparar.py --resultados ~/Escritorio/panaroo_laxo/resultados
"""

import argparse
import csv
import sys
from pathlib import Path


def leer_rtab(ruta):
    """Devuelve (n_muestras, lista de frecuencias por familia)."""
    frecuencias = []
    with open(ruta, newline="") as fh:
        lector = csv.reader(fh, delimiter="\t")
        cabecera = next(lector)
        n = len(cabecera) - 1
        for fila in lector:
            if len(fila) < 2:
                continue
            frecuencias.append(sum(1 for v in fila[1:] if v.strip() == "1"))
    return n, frecuencias


def particion(n, frecuencias):
    """Esquema Tettelin/Vernikos: core >=99%, soft-core 95-99%, shell 15-95%."""
    import math
    u_core = math.ceil(0.99 * n)
    u_soft = math.ceil(0.95 * n)
    u_shell = math.ceil(0.15 * n)

    presentes = [f for f in frecuencias if f > 0]
    core = sum(1 for f in presentes if f >= u_core)
    soft = sum(1 for f in presentes if u_soft <= f < u_core)
    shell = sum(1 for f in presentes if u_shell <= f < u_soft)
    cloud = sum(1 for f in presentes if f < u_shell)
    singleton = sum(1 for f in presentes if f == 1)
    maximo = max(presentes) if presentes else 0

    return {
        "n_muestras": n,
        "familias": len(presentes),
        "core": core,
        "soft_core": soft,
        "shell": shell,
        "cloud": cloud,
        "singleton": singleton,
        "max_frecuencia": maximo,
        "max_pct": 100.0 * maximo / n if n else 0.0,
        "umbrales": (u_core, u_soft, u_shell),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True, type=Path)
    args = ap.parse_args()

    etiquetas = {
        "default": "0,98 / 0,70 (por defecto)",
        "laxo70": "0,70 / 0,50",
        "laxo50": "0,50 / 0,30",
    }

    filas = []
    for nombre in ("default", "laxo70", "laxo50"):
        rtab = args.resultados / nombre / "gene_presence_absence.Rtab"
        if not rtab.exists():
            print(f"  (falta {nombre}: no hay {rtab.name})", file=sys.stderr)
            continue
        n, frec = leer_rtab(rtab)
        d = particion(n, frec)
        d["corrida"] = nombre
        d["etiqueta"] = etiquetas.get(nombre, nombre)
        filas.append(d)

    if not filas:
        sys.exit("No encontré ninguna corrida completa.")

    n = filas[0]["n_muestras"]
    u_core, u_soft, u_shell = filas[0]["umbrales"]
    print(f"\nMuestras: {n}")
    print(f"Umbrales de particion: core >= {u_core}, soft-core {u_soft}-{u_core-1}, "
          f"shell {u_shell}-{u_soft-1}, cloud <= {u_shell-1}\n")

    print("| Umbral de identidad (-c / -f) | Familias | *Core* | *Soft-core* | *Shell* | *Cloud* | Familia más frecuente |")
    print("|---|---|---|---|---|---|---|")
    for d in filas:
        print("| {etiqueta} | {familias:,} | **{core}** | {soft_core} | {shell} | {cloud} | "
              "{max_frecuencia} de {n_muestras} ({max_pct:.1f} %) |".format(**d)
              .replace(",", "."))

    print()
    for d in filas:
        print(f"{d['corrida']:>8}: {d['singleton']} familias en un solo plasmido "
              f"({100.0*d['singleton']/d['familias']:.1f} % del total)")

    print()
    if all(d["core"] == 0 for d in filas):
        peor = max(filas, key=lambda d: d["max_frecuencia"])
        print("RESULTADO: el genoma core sigue vacio en todos los umbrales "
              "ensayados.")
        print(f"           La frecuencia maxima alcanzada por una familia es "
              f"{peor['max_frecuencia']} de {peor['n_muestras']} "
              f"({peor['max_pct']:.1f} %), en la corrida '{peor['corrida']}'.")
        print("           La ausencia de core NO se explica por un criterio de "
              "agrupamiento estricto.")
    else:
        con = [d for d in filas if d["core"] > 0]
        print("ATENCION: al aflojar el umbral aparecen familias core:")
        for d in con:
            print(f"           {d['corrida']}: {d['core']} familias core")
        print("           Esto cambia la conclusion central de 3.4 y hay que "
              "reportarlo en Resultados.")


if __name__ == "__main__":
    main()
