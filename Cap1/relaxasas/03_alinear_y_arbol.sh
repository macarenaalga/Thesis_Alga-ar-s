#!/usr/bin/env bash
# =============================================================================
# 03_alinear_y_arbol.sh
# =============================================================================
# Alineamiento, depuracion y reconstruccion filogenetica de las relaxasas.
#
#   MAFFT --auto            alineamiento multiple
#   trimAl -automated1      depuracion de columnas poco informativas
#   IQ-TREE -m MFP          seleccion automatica del modelo (ModelFinder Plus)
#           -B 1000         bootstrap ultrarrapido (UFBoot2)
#           --alrt 1000     test aLRT tipo SH, como soporte complementario
#
# USO
#     bash 03_alinear_y_arbol.sh <relaxasas.faa> [referencias.faa] [hilos]
#
# EJEMPLO
#     bash 03_alinear_y_arbol.sh \
#          relaxasas/relaxasas_recortadas.faa \
#          referencias/referencias_relaxasas.faa \
#          8
#
# REQUISITOS
#     conda install -c bioconda mafft trimal iqtree
#
# POR QUE DOS MEDIDAS DE SOPORTE
#     UFBoot y aLRT fallan de maneras distintas: UFBoot puede ser optimista
#     con alineamientos cortos, aLRT es mas conservador con ramas internas
#     muy cortas. Para la tesis, informa una rama como sostenida solo si
#     UFBoot >= 95 Y aLRT >= 80. Con 300 aa, un unico valor alto no alcanza.
# =============================================================================

set -euo pipefail

ENTRADA="${1:-}"
REFS="${2:-}"
HILOS="${3:-AUTO}"
DIR="${DIR_SALIDA:-arbol}"
RECORTE="${RECORTE:-300}"      # aa N-terminales; 0 desactiva el recorte

if [[ -z "$ENTRADA" || ! -s "$ENTRADA" ]]; then
    echo "USO: bash $0 <relaxasas.faa> [referencias.faa] [hilos]" >&2
    exit 1
fi

for prog in mafft trimal; do
    command -v "$prog" >/dev/null 2>&1 || {
        echo "ERROR: falta $prog. Instalalo con:" >&2
        echo "   conda install -c bioconda mafft trimal iqtree" >&2
        exit 1; }
done

# iqtree2 y iqtree usan flags distintos para el bootstrap
if command -v iqtree2 >/dev/null 2>&1; then
    IQ=iqtree2; FLAG_BOOT="-B"
elif command -v iqtree >/dev/null 2>&1; then
    IQ=iqtree
    if iqtree --help 2>&1 | grep -q -- " -B "; then FLAG_BOOT="-B"; else FLAG_BOOT="-bb"; fi
else
    echo "ERROR: falta iqtree. conda install -c bioconda iqtree" >&2
    exit 1
fi

# IQ-TREE aborta con "You have specified more threads than CPU cores
# available" si se le piden mas hilos que nucleos. Se recorta en silencio al
# numero disponible, avisando, en lugar de dejar que falle al final de una
# corrida que ya gasto varios minutos en MAFFT y trimAl.
NUCLEOS=$( (nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1) | head -1)
if [[ "$HILOS" =~ ^[0-9]+$ ]] && [[ "$HILOS" -gt "$NUCLEOS" ]]; then
    echo "AVISO: pediste $HILOS hilos y hay $NUCLEOS nucleos. Se usan $NUCLEOS."
    HILOS="$NUCLEOS"
fi

mkdir -p "$DIR"
COMBI="$DIR/relaxasas_mas_refs.faa"
ALN="$DIR/relaxasas.aln"
TRIM="$DIR/relaxasas.trim.aln"

# -----------------------------------------------------------------------------
# 1. Combinar consulta + referencias
# -----------------------------------------------------------------------------
echo ">>> [1/4] Preparando el conjunto"
cat "$ENTRADA" > "$COMBI"
if [[ -n "$REFS" && -s "$REFS" ]]; then
    cat "$REFS" >> "$COMBI"
    echo "    referencias agregadas: $(grep -c '^>' "$REFS")"
else
    echo "    AVISO: sin referencias externas. El arbol va a quedar sin raiz"
    echo "           y sin calibracion de clases MOB. Corre 02 primero."
fi

N=$(grep -c '^>' "$COMBI")
echo "    terminales totales: $N"
[[ "$N" -ge 4 ]] || { echo "ERROR: hacen falta al menos 4 terminales." >&2; exit 1; }

# -----------------------------------------------------------------------------
# 1b. RECORTE HOMOGENEO
# -----------------------------------------------------------------------------
# Paso imprescindible. Las relaxasas de consulta vienen recortadas a los 300 aa
# N-terminales (paso 01), pero las referencias vienen completas y pueden tener
# miles de aminoacidos. Alinear fragmentos de 300 aa contra proteinas de 2500
# produce un alineamiento dominado por huecos, y trimAl despues elimina casi
# todas las columnas: el arbol sale de un alineamiento vacio o casi.
#
# Se recorta TODO al mismo largo. Es consistente con la biologia del problema:
# la clasificacion MOB se define sobre el dominio catalitico N-terminal
# (Garcillan-Barcia et al., 2009), que es justamente lo que queda.
if [[ "$RECORTE" -gt 0 ]]; then
    echo ""
    echo ">>> [1b/4] Recortando todo a los primeros $RECORTE aa"
    python3 - "$COMBI" "$RECORTE" <<'PY'
import sys
ruta, n = sys.argv[1], int(sys.argv[2])

regs, cab, buf = [], None, []
with open(ruta, "r", encoding="utf-8", errors="replace") as fh:
    for ln in fh:
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            if cab is not None:
                regs.append((cab, "".join(buf)))
            cab, buf = ln[1:], []
        elif cab is not None:
            buf.append(ln.strip())
if cab is not None:
    regs.append((cab, "".join(buf)))

recortadas, ya_cortas, cortitas = 0, 0, []
with open(ruta, "w", encoding="utf-8") as fo:
    for cab, seq in regs:
        seq = seq.replace("*", "").strip()
        if len(seq) > n:
            recortadas += 1
            seq = seq[:n]
        else:
            ya_cortas += 1
            if len(seq) < n * 0.5:
                cortitas.append((cab.split()[0], len(seq)))
        fo.write(">%s\n" % cab)
        for i in range(0, len(seq), 60):
            fo.write(seq[i:i+60] + "\n")

print("    recortadas: %d    ya estaban en %d aa o menos: %d"
      % (recortadas, n, ya_cortas))
if cortitas:
    print("    AVISO: %d secuencias cubren menos de la mitad del largo de"
          % len(cortitas))
    print("           referencia. Van a aportar sobre todo huecos:")
    for nom, L in cortitas[:10]:
        print("             %-44s %d aa" % (nom, L))
    print("           Si son muchas, conviene bajar RECORTE o excluirlas.")
PY
fi

# nombres duplicados rompen IQ-TREE sin un mensaje claro
DUP=$(grep '^>' "$COMBI" | sed 's/^>//' | awk '{print $1}' | sort | uniq -d)
if [[ -n "$DUP" ]]; then
    echo "ERROR: hay nombres de terminal duplicados:" >&2
    echo "$DUP" >&2
    exit 1
fi

# -----------------------------------------------------------------------------
# 2. MAFFT
# -----------------------------------------------------------------------------
echo ""
echo ">>> [2/4] MAFFT"
MAFFT_HILOS=$([[ "$HILOS" == "AUTO" ]] && echo -1 || echo "$HILOS")
mafft --auto --anysymbol --thread "$MAFFT_HILOS" "$COMBI" > "$ALN" 2> "$DIR/mafft.log"
echo "    $ALN"
echo "    columnas: $(awk '/^>/{if(s){print length(s); exit}} !/^>/{s=s$0}' "$ALN")"

# -----------------------------------------------------------------------------
# 3. trimAl
# -----------------------------------------------------------------------------
echo ""
echo ">>> [3/4] trimAl"
trimal -in "$ALN" -out "$TRIM" -automated1 > "$DIR/trimal.log" 2>&1
COLS=$(awk '/^>/{if(s){print length(s); exit}} !/^>/{s=s$0}' "$TRIM")
echo "    $TRIM"
echo "    columnas retenidas: $COLS"

if [[ -z "$COLS" || "$COLS" -lt 50 ]]; then
    echo ""
    echo "    ATENCION: trimAl dejo muy pocas columnas ($COLS)."
    echo "    Eso pasa cuando el conjunto mezcla relaxasas de clases MOB muy"
    echo "    divergentes: no hay posiciones homologas suficientes para todas."
    echo "    Dos salidas posibles:"
    echo "      (a) usar -gt 0.5 -cons 50 en lugar de -automated1, mas permisivo"
    echo "      (b) construir un arbol por clase MOB en lugar de uno global"
    echo "    Para (a):  trimal -in $ALN -out $TRIM -gt 0.5 -cons 50"
    echo "               y volve a correr este script desde el paso 4."
fi

# -----------------------------------------------------------------------------
# 4. IQ-TREE
# -----------------------------------------------------------------------------
echo ""
echo ">>> [4/4] IQ-TREE ($IQ)"
echo "    (puede tardar varios minutos)"

# La version anterior canalizaba la salida a 'grep ... || true', de modo que
# un fallo de IQ-TREE quedaba invisible y el script segu1a como si hubiera
# funcionado. Ahora se guarda todo, se comprueba el estado de salida real y,
# si falla, se muestra el final del log y se corta.
set +e
"$IQ" \
    -s "$TRIM" \
    -m MFP \
    "$FLAG_BOOT" 1000 \
    --alrt 1000 \
    -T "$HILOS" \
    --prefix "$DIR/relaxasas" \
    -redo \
    > "$DIR/iqtree.stdout" 2>&1
RC=$?
set -e

grep -E "Best-fit model|BEST SCORE|Total wall|WARNING|ERROR" "$DIR/iqtree.stdout" \
    | head -20 || true

if [[ $RC -ne 0 || ! -s "$DIR/relaxasas.treefile" ]]; then
    echo ""
    echo "============================================================"
    echo "IQ-TREE FALLO (codigo $RC) o no dejo el arbol."
    echo "============================================================"
    echo ""
    echo "Ultimas 25 lineas de $DIR/iqtree.stdout:"
    tail -25 "$DIR/iqtree.stdout" | sed 's/^/    /'
    echo ""
    echo "Causas habituales y como probarlas:"
    echo ""
    echo "  1. Flags incompatibles con la version instalada."
    echo "     IQ-TREE 1.x usa  -nt / -alrt / -pre"
    echo "     IQ-TREE 2.x usa  -T  / --alrt / --prefix"
    echo "     Comproba la version:   $IQ --version | head -3"
    echo "     Si es 1.x, corre a mano:"
    echo "       $IQ -s $TRIM -m MFP -bb 1000 -alrt 1000 \\"
    echo "            -nt $HILOS -pre $DIR/relaxasas -redo"
    echo ""
    echo "  2. Demasiados hilos para el tamano del alineamiento."
    echo "     Volve a correr este script con 1 hilo:"
    echo "       bash $0 \"$ENTRADA\" \"$REFS\" 1"
    echo ""
    echo "  3. Secuencias identicas o nombres repetidos."
    echo "     IQ-TREE los informa en el log; con -redo los tolera, pero"
    echo "     si se queja, revisa $COMBI"
    exit 1
fi

echo ""
echo "============================================================"
echo "LISTO"
echo "============================================================"
echo "  Arbol (Newick, con soportes) : $DIR/relaxasas.treefile"
echo "  Reporte (modelo, soportes)   : $DIR/relaxasas.iqtree"
echo "  Log completo                 : $DIR/relaxasas.log"
echo ""
MODELO=$(grep -m1 "Best-fit model" "$DIR/relaxasas.iqtree" 2>/dev/null || true)
[[ -n "$MODELO" ]] && echo "  $MODELO"
echo ""
echo "Para Materiales y Metodos necesitas estos tres datos del .iqtree:"
echo "   - el modelo seleccionado (linea 'Best-fit model according to BIC')"
echo "   - el numero de sitios del alineamiento depurado ($COLS columnas)"
echo "   - el numero de terminales ($N)"
echo ""
echo "Siguiente paso -- anotaciones para visualizar:"
echo "   python3 04_anotar_arbol.py \\"
echo "       --inventario relaxasas/relaxasas_inventario.tsv \\"
echo "       --arbol $DIR/relaxasas.treefile"
