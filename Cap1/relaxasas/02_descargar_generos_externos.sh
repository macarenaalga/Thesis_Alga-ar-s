#!/usr/bin/env bash
# =============================================================================
# 02_descargar_generos_externos.sh   (reemplaza a 02_descargar_referencias.sh)
# =============================================================================
# Descarga relaxasas de los tres generos de comparacion:
#     Pseudomonas aeruginosa
#     Ralstonia eutropha  (= Cupriavidus necator)
#     Azoarcus sp.
#
# Los PROTOTIPOS DE CLASE MOB ya NO se bajan de aca: salen de la base local
# de MOB-suite con 02b_prototipos_desde_mobsuite.sh, que es la fuente
# coherente con las asignaciones que ya tenes en Resultados.
#
# QUE SE ARREGLO RESPECTO DE LA VERSION ANTERIOR
#   - El tope por consulta ahora se aplica de verdad (la version anterior
#     pedia 5 y bajaba 152: 'efetch -stop' no limitaba, y las consultas
#     devolvian 30.000 candidatos).
#   - Las consultas se restringen por organismo Y por nombre de proteina, en
#     lugar de 'TrwC AND relaxase' sobre toda la base.
#   - Se piden los candidatos ordenados por relevancia y despues se FILTRAN
#     por criterios explicitos antes de quedarse con los mejores. El filtro
#     descarta lo que ensuciaba el resultado anterior: 'partial',
#     'hypothetical', 'fragment', estructuras del PDB, metagenomas, y
#     cualquier cosa fuera del rango de longitud de una relaxasa.
#
# USO
#     bash 02_descargar_generos_externos.sh [n_por_genero]
#
# REQUISITOS
#     curl (y opcionalmente EDirect). Recomendado:
#         export NCBI_EMAIL="tu@mail.com"
#         export NCBI_API_KEY="..."     # opcional
# =============================================================================

set -euo pipefail

N_POR_GENERO="${1:-3}"
CANDIDATOS_POR_GENERO=40      # cuantos se evaluan antes de filtrar
DIR="referencias"
SALIDA="$DIR/generos_externos.faa"
TABLA="$DIR/generos_externos_verificar.tsv"
DESCARTES="$DIR/generos_externos_descartados.tsv"
EMAIL="${NCBI_EMAIL:-tu_mail@ejemplo.com}"
EUTILS="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

mkdir -p "$DIR"
command -v curl >/dev/null 2>&1 || { echo "ERROR: hace falta curl." >&2; exit 1; }

# -----------------------------------------------------------------------------
# Consultas: organismo + nombre de proteina, ordenadas por relevancia.
# -----------------------------------------------------------------------------
CONSULTAS=$(cat <<'EOF'
Paeruginosa	"Pseudomonas aeruginosa"[Organism] AND (relaxase[Title] OR MobA[Title] OR TraI[Title] OR nickase[Title])
Reutropha	("Ralstonia eutropha"[Organism] OR "Cupriavidus necator"[Organism]) AND (relaxase[Title] OR MobA[Title] OR TraI[Title] OR mobilization[Title])
Azoarcus	"Azoarcus"[Organism] AND (relaxase[Title] OR MobA[Title] OR TraI[Title] OR mobilization[Title])
EOF
)

: > "$SALIDA"
printf 'etiqueta\taccession\tlongitud_aa\tdescripcion\n' > "$TABLA"
printf 'genero\taccession\tlongitud_aa\tmotivo_descarte\tdescripcion\n' > "$DESCARTES"

esearch_ids () {   # $1 = consulta, $2 = retmax
    curl -sS --max-time 60 --get \
        --data-urlencode "db=protein" \
        --data-urlencode "term=$1" \
        --data-urlencode "retmax=$2" \
        --data-urlencode "sort=relevance" \
        --data-urlencode "email=$EMAIL" \
        ${NCBI_API_KEY:+--data-urlencode "api_key=$NCBI_API_KEY"} \
        "$EUTILS/esearch.fcgi" \
    | grep -o '<Id>[0-9]*</Id>' | sed 's/<[^>]*>//g' || true
}

efetch_fasta () {  # $1 = lista de UIDs separados por coma
    curl -sS --max-time 120 --get \
        --data-urlencode "db=protein" \
        --data-urlencode "id=$1" \
        --data-urlencode "rettype=fasta" \
        --data-urlencode "retmode=text" \
        --data-urlencode "email=$EMAIL" \
        ${NCBI_API_KEY:+--data-urlencode "api_key=$NCBI_API_KEY"} \
        "$EUTILS/efetch.fcgi" || true
}

while IFS=$'\t' read -r etiqueta consulta; do
    [[ -z "${etiqueta:-}" || "$etiqueta" == \#* ]] && continue
    echo ""
    echo ">>> $etiqueta"
    echo "    consulta: $consulta"

    ids=$(esearch_ids "$consulta" "$CANDIDATOS_POR_GENERO")
    n_ids=$(printf '%s\n' "$ids" | grep -c . || true)
    if [[ "$n_ids" -eq 0 ]]; then
        echo "    SIN RESULTADOS. Revisala a mano y, si encontras algo, agrega"
        echo "    el accession a $DIR/accession_verificados.txt:"
        echo "    https://www.ncbi.nlm.nih.gov/protein/?term=$(printf '%s' "$consulta" | sed 's/ /+/g; s/"/%22/g; s/\[/%5B/g; s/\]/%5D/g')"
        continue
    fi
    echo "    candidatos evaluados: $n_ids"

    # una sola peticion con todos los UIDs, en lugar de una por secuencia
    lote=$(printf '%s' "$ids" | tr '\n' ',' | sed 's/,$//')
    TMPFA=$(mktemp)
    efetch_fasta "$lote" > "$TMPFA"
    if [[ ! -s "$TMPFA" ]]; then
        echo "    la descarga no devolvio nada"; rm -f "$TMPFA"; continue
    fi
    echo "    secuencias bajadas: $(grep -c '^>' "$TMPFA")"

    # El filtrado y la seleccion se hacen en Python: en shell esto se vuelve
    # ilegible y es justo donde se escondian los errores de la version previa.
    # El FASTA se pasa POR ARCHIVO y no por pipe: el heredoc de abajo ocupa
    # el stdin del interprete, asi que un pipe aca se perderia en silencio.
    python3 - "$etiqueta" "$N_POR_GENERO" \
        "$SALIDA" "$TABLA" "$DESCARTES" "$TMPFA" <<'PY'
import re, sys

etiqueta, npg = sys.argv[1], int(sys.argv[2])
f_salida, f_tabla, f_desc, f_entrada = sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]

# --- criterios de exclusion, explicitos y auditables ---------------------
MALO = [
    (r"\bpartial\b",            "parcial"),
    (r"\bfragment\b",           "fragmento"),
    (r"\bhypothetical\b",       "hipotetica"),
    (r"\bputative uncharacter", "no caracterizada"),
    (r"^Chain [A-Z],",          "estructura_PDB"),
    (r"\bmetagenome\b",         "metagenoma"),
    (r"\bMAG:",                 "genoma_ensamblado_de_metagenoma"),
    (r"\bunnamed\b",            "sin_nombre"),
]
# Rango de longitud de una relaxasa: por debajo de 200 aa es un dominio o un
# fragmento; por encima de 2000 es una fusion o una proteina que no es la
# relaxasa (helicasas y primasas grandes caen ahi).
LARGO_MIN, LARGO_MAX = 200, 2000

# el nombre tiene que decir que es: evita arrastrar exonucleasas y primasas
BUENO = re.compile(r"relaxase|nickase|\bMob[A-Z]?\b|MobA/MobL|\bTraI\b|"
                   r"mobilization|mobilisation|conjugal transfer|"
                   r"conjugative transfer", re.I)

def leer(ruta):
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

buenos, descartes = [], []
for cab, seq in leer(f_entrada):
    seq = seq.replace("*", "").strip()
    acc = cab.split()[0]
    desc = cab[len(acc):].strip()
    motivo = None
    for rx, m in MALO:
        if re.search(rx, desc, re.I):
            motivo = m; break
    if motivo is None and not (LARGO_MIN <= len(seq) <= LARGO_MAX):
        motivo = "longitud_%d_fuera_de_%d-%d" % (len(seq), LARGO_MIN, LARGO_MAX)
    if motivo is None and not BUENO.search(desc):
        motivo = "el_nombre_no_indica_relaxasa"
    if motivo:
        descartes.append((acc, len(seq), motivo, desc))
    else:
        buenos.append((acc, len(seq), desc, seq))

# De los que pasan, se eligen los mas largos: en este rango, mas largo
# tiende a ser la proteina completa y no un dominio aislado.
buenos.sort(key=lambda t: -t[1])
elegidos = buenos[:npg]

with open(f_salida, "a", encoding="utf-8") as fo, \
     open(f_tabla, "a", encoding="utf-8") as ft, \
     open(f_desc, "a", encoding="utf-8") as fd:
    for i, (acc, L, desc, seq) in enumerate(elegidos, 1):
        etq = "%s_%d_%s" % (etiqueta, i, acc)
        fo.write(">%s\n" % etq)
        for j in range(0, len(seq), 60):
            fo.write(seq[j:j+60] + "\n")
        ft.write("%s\t%s\t%d\t%s\n" % (etq, acc, L, desc))
        print("    [%d] %-16s %5d aa  %s" % (i, acc, L, desc[:66]))
    for acc, L, motivo, desc in descartes:
        fd.write("%s\t%s\t%d\t%s\t%s\n" % (etiqueta, acc, L, motivo, desc))

print("    pasaron el filtro: %d   descartados: %d   escritos: %d"
      % (len(buenos), len(descartes), len(elegidos)))
if not elegidos:
    print("    NINGUNO paso el filtro. Mira los motivos en %s" % f_desc)
PY
    rm -f "$TMPFA"
    sleep 0.5
done <<< "$CONSULTAS"

echo ""
echo "============================================================"
echo "  FASTA      : $SALIDA  ($(grep -c '^>' "$SALIDA" 2>/dev/null || echo 0) secuencias)"
echo "  Verificar  : $TABLA"
echo "  Descartados: $DESCARTES   (con el motivo de cada uno)"
echo "============================================================"
echo ""
echo "Verificacion, breve: abri $TABLA y confirma que cada secuencia es del"
echo "genero que dice la etiqueta y que la descripcion nombra una relaxasa o"
echo "una proteina de movilizacion. Si alguna no corresponde, borra su bloque"
echo "del FASTA; son tres a nueve secuencias."
echo ""
echo "Siguiente paso:"
echo "    cat referencias/prototipos_mob.faa $SALIDA \\"
echo "        > referencias/todas_las_referencias.faa"
echo "    bash 03_alinear_y_arbol.sh relaxasas/relaxasas_recortadas.faa \\"
echo "        referencias/todas_las_referencias.faa 8"
