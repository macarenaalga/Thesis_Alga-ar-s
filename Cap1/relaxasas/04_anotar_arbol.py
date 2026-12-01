#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
04_anotar_arbol.py
==================
Dos cosas sobre el arbol ya construido:

  (1) Archivos de anotacion para iTOL (https://itol.embl.de), que colorean
      los terminales por especie, nicho y cluster MOB-suite. Se suben al
      arbol arrastrandolos sobre la vista de iTOL.

  (2) Un informe de composicion de clados: para cada agrupamiento sostenido
      (UFBoot >= umbral) dice que especies, nichos y clusters contiene, y
      evalua si los grupos de interes son monofileticos. Esto es lo que
      convierte el arbol en un resultado enunciable en lugar de una figura.

Uso
---
    python3 04_anotar_arbol.py \
        --inventario relaxasas/relaxasas_inventario.tsv \
        --arbol      arbol/relaxasas.treefile \
        --salida     anotacion \
        --soporte    95

Sin dependencias externas.
"""

import argparse
import colorsys
import csv
import os
import re
import sys
from collections import Counter, defaultdict


# ---------------------------------------------------------------------------
# Paleta
# ---------------------------------------------------------------------------
# Se generan colores equiespaciados en matiz, con saturacion y luminosidad
# fijas, de modo que ninguna categoria quede visualmente dominante. Para la
# figura final de la tesis conviene reemplazarlos por la paleta del capitulo.

def paleta(n, s=0.62, v=0.80):
    out = []
    for i in range(max(n, 1)):
        r, g, b = colorsys.hsv_to_rgb(i / max(n, 1), s, v)
        out.append("#%02X%02X%02X" % (int(r * 255), int(g * 255), int(b * 255)))
    return out


COLOR_NICHO = {
    "Clinic":      "#C0392B",
    "Clinico":     "#C0392B",
    "Clínico":     "#C0392B",
    "Environment": "#1E8449",
    "Ambiental":   "#1E8449",
    "Veterinary":  "#B9770E",
    "Veterinario": "#B9770E",
    "Industrial":  "#5B2C6F",
}
GRIS = "#BDC3C7"


# ---------------------------------------------------------------------------
# Newick minimo
# ---------------------------------------------------------------------------
# Solo necesitamos: hojas de cada nodo interno y el soporte del nodo.
# IQ-TREE escribe los soportes como etiqueta interna, en formato
# "aLRT/UFBoot" cuando se corrio con --alrt, o solo "UFBoot" si no.

class Nodo(object):
    __slots__ = ("hijos", "nombre", "soporte_alrt", "soporte_boot")

    def __init__(self):
        self.hijos = []
        self.nombre = None
        self.soporte_alrt = None
        self.soporte_boot = None

    def hojas(self):
        if not self.hijos:
            return [self.nombre]
        out = []
        for h in self.hijos:
            out.extend(h.hojas())
        return out

    def internos(self):
        if not self.hijos:
            return
        yield self
        for h in self.hijos:
            for n in h.internos():
                yield n


def _parse_soporte(txt):
    """'98.5/100' -> (98.5, 100.0) ; '100' -> (None, 100.0)"""
    if not txt:
        return None, None
    txt = txt.strip().strip("'\"")
    if "/" in txt:
        a, _, b = txt.partition("/")
        try:
            return float(a), float(b)
        except ValueError:
            return None, None
    try:
        return None, float(txt)
    except ValueError:
        return None, None


def leer_newick(ruta):
    with open(ruta, "r", encoding="utf-8", errors="replace") as fh:
        s = fh.read().strip()
    s = s.rstrip(";")
    pos = [0]

    def parse_nodo():
        n = Nodo()
        if pos[0] < len(s) and s[pos[0]] == "(":
            pos[0] += 1
            while True:
                n.hijos.append(parse_nodo())
                if pos[0] < len(s) and s[pos[0]] == ",":
                    pos[0] += 1
                    continue
                break
            if pos[0] < len(s) and s[pos[0]] == ")":
                pos[0] += 1
        # etiqueta (nombre de hoja, o soporte si es nodo interno)
        ini = pos[0]
        while pos[0] < len(s) and s[pos[0]] not in "(),:;":
            pos[0] += 1
        etiqueta = s[ini:pos[0]].strip()
        # longitud de rama
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += 1
            while pos[0] < len(s) and s[pos[0]] not in "(),;":
                pos[0] += 1
        if n.hijos:
            n.soporte_alrt, n.soporte_boot = _parse_soporte(etiqueta)
        else:
            n.nombre = etiqueta.strip("'\"")
        return n

    raiz = parse_nodo()
    return raiz


# ---------------------------------------------------------------------------
# Inventario
# ---------------------------------------------------------------------------

def leer_inventario(ruta):
    with open(ruta, "r", encoding="utf-8", errors="replace", newline="") as fh:
        filas = list(csv.DictReader(fh, delimiter="\t"))
    inv = {}
    for f in filas:
        etq = (f.get("etiqueta") or "").strip()
        if etq:
            inv[etq] = f
    return inv


def es_referencia(etq):
    return etq.startswith(("PROTOTIPO_", "Paeruginosa", "Reutropha", "Azoarcus"))


def clase_mob_prototipo(etq):
    m = re.match(r"PROTOTIPO_(MOB[A-Z])", etq)
    return m.group(1) if m else None


# ---------------------------------------------------------------------------
# Datasets de iTOL
# ---------------------------------------------------------------------------

def escribir_colorstrip(ruta, titulo, asign, leyenda, ancho=25):
    colores = sorted(set(leyenda.values()))
    etiquetas = sorted(leyenda)
    with open(ruta, "w", encoding="utf-8") as fh:
        fh.write("DATASET_COLORSTRIP\nSEPARATOR TAB\n")
        fh.write("DATASET_LABEL\t%s\n" % titulo)
        fh.write("COLOR\t%s\n" % (colores[0] if colores else GRIS))
        fh.write("STRIP_WIDTH\t%d\n" % ancho)
        fh.write("MARGIN\t2\nBORDER_WIDTH\t0.5\nSHOW_STRIP_LABELS\t0\n")
        fh.write("LEGEND_TITLE\t%s\n" % titulo)
        fh.write("LEGEND_SHAPES\t%s\n" % "\t".join("1" for _ in etiquetas))
        fh.write("LEGEND_COLORS\t%s\n" % "\t".join(leyenda[e] for e in etiquetas))
        fh.write("LEGEND_LABELS\t%s\n" % "\t".join(etiquetas))
        fh.write("DATA\n")
        for terminal, (color, val) in sorted(asign.items()):
            fh.write("%s\t%s\t%s\n" % (terminal, color, val))


def escribir_etiquetas(ruta, mapa):
    with open(ruta, "w", encoding="utf-8") as fh:
        fh.write("LABELS\nSEPARATOR TAB\nDATA\n")
        for k, v in sorted(mapa.items()):
            fh.write("%s\t%s\n" % (k, v))


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--inventario", required=True,
                    help="relaxasas_inventario.tsv del paso 01")
    ap.add_argument("--arbol", required=True,
                    help="relaxasas.treefile del paso 03")
    ap.add_argument("--salida", default="anotacion")
    ap.add_argument("--soporte", type=float, default=95.0,
                    help="UFBoot minimo para considerar un clado sostenido")
    ap.add_argument("--min-hojas", type=int, default=3,
                    help="tamano minimo de clado a informar")
    ap.add_argument("--max-fraccion", type=float, default=0.7,
                    help="se omiten los clados que contienen mas que esta "
                         "fraccion de los terminales: son nodos basales, no "
                         "agrupamientos informativos")
    args = ap.parse_args()

    os.makedirs(args.salida, exist_ok=True)
    inv = leer_inventario(args.inventario)
    raiz = leer_newick(args.arbol)
    terminales = raiz.hojas()
    print("Terminales en el arbol : %d" % len(terminales))
    print("Filas en el inventario : %d" % len(inv))

    faltan = [t for t in terminales if t not in inv and not es_referencia(t)]
    if faltan:
        print("\nAVISO: %d terminales del arbol no estan en el inventario:"
              % len(faltan))
        for t in faltan[:8]:
            print("   %s" % t)
        print("   (si son referencias con otro prefijo, ajusta es_referencia())")

    # ---- datasets de iTOL -------------------------------------------------
    especies = sorted({inv[t].get("especie", "") for t in terminales
                       if t in inv and inv[t].get("especie")})
    clusters = sorted({inv[t].get("cluster", "") for t in terminales
                       if t in inv and inv[t].get("cluster") not in (None, "", "NA")})
    col_esp = dict(zip(especies, paleta(len(especies))))
    col_clu = dict(zip(clusters, paleta(len(clusters), s=0.45, v=0.92)))

    a_esp, a_nic, a_clu, etiqs = {}, {}, {}, {}
    nichos_vistos = set()
    # Un terminal que no esta en el inventario puede ser una referencia
    # externa o un terminal de un arbol DESACTUALIZADO respecto del
    # inventario. Se distinguen, porque confundirlos oculta justamente ese
    # desajuste: la version anterior etiquetaba los dos como "referencia".
    desfasados = []
    for t in terminales:
        if t not in inv:
            etq = "referencia" if es_referencia(t) else "sin metadatos"
            if etq == "sin metadatos":
                desfasados.append(t)
            a_esp[t] = (GRIS, etq)
            a_nic[t] = (GRIS, etq)
            a_clu[t] = (GRIS, etq)
            continue
        f = inv[t]
        esp = f.get("especie", "") or "NA"
        nic = f.get("nicho", "") or "NA"
        clu = f.get("cluster", "") or "NA"
        nichos_vistos.add(nic)
        a_esp[t] = (col_esp.get(esp, GRIS), esp)
        a_nic[t] = (COLOR_NICHO.get(nic, GRIS), nic)
        a_clu[t] = (col_clu.get(clu, GRIS), clu)
        etiqs[t] = "%s | %s" % (f.get("accession", t), esp)

    # Aviso fuerte: el arbol y el inventario no son de la misma corrida
    solo_inv = sorted(set(inv) - set(terminales))
    if desfasados or solo_inv:
        print("")
        print("!" * 68)
        print("ATENCION: el arbol y el inventario NO coinciden.")
        print("!" * 68)
        if desfasados:
            print("  %d terminal(es) del arbol sin fila en el inventario:"
                  % len(desfasados))
            for t in desfasados[:10]:
                print("     %s" % t)
        if solo_inv:
            print("  %d fila(s) del inventario ausentes del arbol:"
                  % len(solo_inv))
            for t in solo_inv[:10]:
                print("     %s" % t)
        print("")
        print("  Esto pasa cuando se corre 04 sobre un arbol construido a")
        print("  partir de un FASTA anterior. Volve a correr el paso 03 con")
        print("  el relaxasas_recortadas.faa actual antes de interpretar nada.")
        print("")

    escribir_colorstrip(os.path.join(args.salida, "itol_especie.txt"),
                        "Especie", a_esp,
                        dict(col_esp, **{"referencia": GRIS}))
    escribir_colorstrip(os.path.join(args.salida, "itol_nicho.txt"),
                        "Nicho", a_nic,
                        {n: COLOR_NICHO.get(n, GRIS) for n in nichos_vistos} or {"NA": GRIS})
    escribir_colorstrip(os.path.join(args.salida, "itol_cluster_mob.txt"),
                        "Cluster MOB-suite", a_clu,
                        dict(col_clu, **{"referencia": GRIS}))
    escribir_etiquetas(os.path.join(args.salida, "itol_etiquetas.txt"), etiqs)

    # ---- informe de clados ------------------------------------------------
    informe = os.path.join(args.salida, "informe_clados.txt")
    with open(informe, "w", encoding="utf-8") as fh:
        def P(*a):
            linea = " ".join(str(x) for x in a)
            print(linea)
            fh.write(linea + "\n")

        P("")
        P("=" * 68)
        P("CLADOS SOSTENIDOS (UFBoot >= %g, >= %d hojas)"
          % (args.soporte, args.min_hojas))
        P("=" * 68)

        # Un nodo que contiene casi todos los terminales es un nodo basal:
        # dice que el arbol tiene una raiz, no que haya un agrupamiento. Se
        # omiten y se cuentan por separado, para que el informe no abra con
        # dos "clados" que son el arbol entero.
        tope = int(args.max_fraccion * len(terminales))
        n_clados, n_basales = 0, 0
        for nodo in raiz.internos():
            if nodo.soporte_boot is None or nodo.soporte_boot < args.soporte:
                continue
            hojas = nodo.hojas()
            if len(hojas) < args.min_hojas:
                continue
            if len(hojas) > tope:
                n_basales += 1
                continue
            n_clados += 1
            esp = Counter(inv[h].get("especie", "?") for h in hojas if h in inv)
            nic = Counter(inv[h].get("nicho", "?") for h in hojas if h in inv)
            clu = Counter(inv[h].get("cluster", "?") for h in hojas if h in inv)
            refs = [h for h in hojas if es_referencia(h)]
            protos = [clase_mob_prototipo(h) for h in refs]
            protos = sorted({p for p in protos if p})

            sop = ("aLRT %.0f / UFBoot %.0f" % (nodo.soporte_alrt, nodo.soporte_boot)
                   if nodo.soporte_alrt is not None
                   else "UFBoot %.0f" % nodo.soporte_boot)
            P("")
            P("Clado %d  (n=%d, %s)" % (n_clados, len(hojas), sop))
            if protos:
                P("   clase MOB inferida por el prototipo incluido : %s"
                  % ", ".join(protos))
            if refs:
                P("   referencias dentro del clado : %s" % ", ".join(refs))
            P("   especies : %s" % ", ".join("%s(%d)" % (k, v)
                                             for k, v in esp.most_common()))
            P("   nichos   : %s" % ", ".join("%s(%d)" % (k, v)
                                             for k, v in nic.most_common()))
            P("   clusters : %s" % ", ".join("%s(%d)" % (k, v)
                                             for k, v in clu.most_common(6)))
            if len(esp) == 1 and len(hojas) >= 3:
                P("   >>> clado especie-especifico")
            if len(nic) == 1 and len(hojas) >= 4:
                P("   >>> clado nicho-especifico (%s)" % list(nic)[0])

        if n_basales:
            P("")
            P("(%d nodo(s) basal(es) con mas de %d terminales omitidos: "
              "contienen casi todo el arbol)" % (n_basales, tope))

        if n_clados == 0:
            P("")
            P("Ningun clado alcanza el umbral. Con 300 aa y relaxasas de")
            P("clases MOB divergentes es un resultado posible y en si mismo")
            P("informativo: significa que la senal filogenetica no resuelve")
            P("la estructura por debajo del nivel de clase MOB. Bajar el")
            P("umbral con --soporte 70 permite ver que estructura hay, pero")
            P("esas ramas no se informan como sostenidas.")

        # ---- monofilia --------------------------------------------------
        P("")
        P("=" * 68)
        P("MONOFILIA DE LOS GRUPOS DE INTERES")
        P("=" * 68)
        P("Un grupo es monofiletico si existe un nodo cuyas hojas son")
        P("exactamente las del grupo. 'parafiletico/polifiletico' significa")
        P("que las relaxasas del grupo no descienden de un unico ancestro")
        P("dentro de este arbol.")

        clados = [frozenset(n.hojas()) for n in raiz.internos()]
        clados_set = set(clados)

        def evaluar(titulo, grupos):
            P("")
            P("-- %s" % titulo)
            for nombre, miembros in sorted(grupos.items()):
                if len(miembros) < 2:
                    continue
                fs = frozenset(miembros)
                if fs in clados_set:
                    estado = "MONOFILETICO"
                else:
                    # clado mas chico que los contiene a todos
                    conten = [c for c in clados if fs <= c]
                    if conten:
                        menor = min(conten, key=len)
                        ajenos = len(menor) - len(fs)
                        estado = ("no monofiletico; el clado minimo que los "
                                  "contiene suma %d terminal%s ajeno%s"
                                  % (ajenos, "" if ajenos == 1 else "es",
                                     "" if ajenos == 1 else "s"))
                    else:
                        estado = "no monofiletico; dispersos en el arbol"
                P("   %-34s n=%-3d %s" % (nombre[:34], len(miembros), estado))

        por_esp = defaultdict(list)
        por_nic = defaultdict(list)
        por_clu = defaultdict(list)
        for t in terminales:
            if t not in inv:
                continue
            f = inv[t]
            if f.get("especie"):
                por_esp[f["especie"]].append(t)
            if f.get("nicho"):
                por_nic[f["nicho"]].append(t)
            if f.get("cluster") not in (None, "", "NA"):
                por_clu[f["cluster"]].append(t)

        evaluar("Por especie", por_esp)
        evaluar("Por nicho de aislamiento", por_nic)
        evaluar("Por cluster MOB-suite", {k: v for k, v in por_clu.items()
                                          if len(v) >= 2})

        bcc = [t for t in terminales if t in inv]
        if bcc and len(bcc) < len(terminales):
            evaluar("Conjunto BCC completo frente a las referencias externas",
                    {"relaxasas de BCC": bcc})
            P("")
            P("   Si el conjunto BCC NO es monofiletico, significa que alguna")
            P("   relaxasa de P. aeruginosa, R. eutropha o Azoarcus cae dentro")
            P("   de la diversidad de BCC. Ese es el resultado con mas peso")
            P("   para el objetivo especifico 3: indica intercambio horizontal")
            P("   entre BCC y su vecindario ecologico, y no divergencia vertical.")

    print("")
    print("=" * 68)
    print("Salida en %s/" % args.salida)
    print("  itol_especie.txt       arrastrar sobre el arbol en iTOL")
    print("  itol_nicho.txt")
    print("  itol_cluster_mob.txt")
    print("  itol_etiquetas.txt     renombra los terminales a 'accession | especie'")
    print("  informe_clados.txt     el texto para Resultados")
    print("=" * 68)


if __name__ == "__main__":
    main()
