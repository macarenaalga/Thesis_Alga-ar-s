#!/usr/bin/env bash
# Corre Panaroo sobre los GFF3 preparados, con tres juegos de umbrales.
#
# No usa set -e a proposito: queremos que si una corrida falla, las otras
# sigan y el resumen final diga cual fallo.
set -uo pipefail

# ---------------------------------------------------------------- parametros
GFF="${1:-$HOME/Escritorio/panaroo_laxo/gff}"
OUT="${2:-$HOME/Escritorio/panaroo_laxo/resultados}"
ENTORNO="panaroo_env"

# Hilos: nunca mas que los nucleos reales.
NUCLEOS=$( (nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1) | head -1)
HILOS="${HILOS:-$NUCLEOS}"
if [[ "$HILOS" -gt "$NUCLEOS" ]]; then
    echo "AVISO: pediste $HILOS hilos y hay $NUCLEOS nucleos. Se usan $NUCLEOS."
    HILOS="$NUCLEOS"
fi

# ---------------------------------------------------------------- chequeos
if [[ ! -d "$GFF" ]]; then
    echo "ERROR: no existe la carpeta de GFF3: $GFF"
    echo "Correé primero 01_preparar_gff.py"
    exit 1
fi

N=$(find "$GFF" -maxdepth 1 -name "*.gff3" | wc -l)
if [[ "$N" -lt 2 ]]; then
    echo "ERROR: hay $N archivos .gff3 en $GFF. Panaroo necesita al menos 2."
    exit 1
fi
echo "GFF3 de entrada: $N"
echo "Hilos          : $HILOS"

if ! conda run -n "$ENTORNO" panaroo --version > /dev/null 2>&1; then
    echo "ERROR: no pude ejecutar panaroo en el entorno '$ENTORNO'."
    echo "Probá: conda run -n $ENTORNO panaroo --version"
    exit 1
fi
VERSION=$(conda run -n "$ENTORNO" panaroo --version 2>&1 | tail -1)
echo "Panaroo        : $VERSION"
echo

mkdir -p "$OUT"

# ---------------------------------------------------------------- corridas
#
# No se usa --remove-invalid-genes: PICCIS tampoco lo usa. El descarte de
# genes con codon de parada interno ya lo hizo 01_preparar_gff.py, con el
# mismo criterio que el sanitizador del pipeline.
#
# Panaroo tiene dos umbrales de identidad que actuan en etapas distintas:
#
#   -c / --threshold          identidad para el agrupamiento inicial (def. 0.98)
#   -f / --family_threshold   identidad para unir grupos en familias (def. 0.70)
#   --len_dif_percent         diferencia de longitud tolerada (def. 0.98)
#
# Aflojar solo -c no alcanza: --len_dif_percent sigue bloqueando la union de
# secuencias de longitud distinta. Por eso se afloja junto con -c.
#
# nombre | -c | -f | --len_dif_percent
CORRIDAS=(
    "default|0.98|0.70|0.98"
    "laxo70|0.70|0.50|0.70"
    "laxo50|0.50|0.30|0.50"
)

RESUMEN="$OUT/corridas.tsv"
printf "corrida\tthreshold\tfamily_threshold\tlen_dif_percent\testado\tsegundos\n" > "$RESUMEN"

for fila in "${CORRIDAS[@]}"; do
    IFS='|' read -r NOMBRE C F L <<< "$fila"
    DIR="$OUT/$NOMBRE"

    if [[ -s "$DIR/gene_presence_absence.Rtab" ]]; then
        echo "== $NOMBRE: ya existe, se omite (borrá $DIR para rehacerla)"
        printf "%s\t%s\t%s\t%s\tomitida\t0\n" "$NOMBRE" "$C" "$F" "$L" >> "$RESUMEN"
        continue
    fi

    echo "== $NOMBRE  (-c $C  -f $F  --len_dif_percent $L)"
    rm -rf "$DIR"
    mkdir -p "$DIR"
    INICIO=$SECONDS

    conda run -n "$ENTORNO" panaroo \
        -i "$GFF"/*.gff3 \
        -o "$DIR" \
        --clean-mode sensitive \
        -c "$C" \
        -f "$F" \
        --len_dif_percent "$L" \
        -t "$HILOS" \
        > "$DIR/panaroo.stdout" 2>&1
    RC=$?
    DUR=$(( SECONDS - INICIO ))

    if [[ $RC -ne 0 ]] || [[ ! -s "$DIR/gene_presence_absence.Rtab" ]]; then
        echo "   FALLO (codigo $RC). Ultimas lineas del log:"
        tail -15 "$DIR/panaroo.stdout" | sed 's/^/     /'
        printf "%s\t%s\t%s\t%s\tFALLO\t%d\n" "$NOMBRE" "$C" "$F" "$L" "$DUR" >> "$RESUMEN"
        continue
    fi

    FAM=$(( $(wc -l < "$DIR/gene_presence_absence.Rtab") - 1 ))
    echo "   OK en ${DUR}s — $FAM familias"
    printf "%s\t%s\t%s\t%s\tok\t%d\n" "$NOMBRE" "$C" "$F" "$L" "$DUR" >> "$RESUMEN"
done

echo
echo "Resumen de corridas: $RESUMEN"
cat "$RESUMEN"
echo
echo "Ahora corré:  python3 03_comparar.py --resultados $OUT"
