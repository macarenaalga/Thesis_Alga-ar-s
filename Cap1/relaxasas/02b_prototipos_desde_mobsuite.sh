#!/usr/bin/env bash
# =============================================================================
# 02b_prototipos_desde_mobsuite.sh   (v3)
# =============================================================================
# Extrae las relaxasas de referencia de cada clase MOB desde mob.proteins.faa,
# la base local de MOB-suite.
#
# CORRECCION DE LA v3
#   La v2 moria en silencio: usaba 'set -e' junto con una funcion auxiliar que
#   devolvia 1 cuando no agregaba un candidato, y con 'set -e' una funcion que
#   devuelve 1 termina el script. Se veia como el script imprimiendo la
#   primera linea y saliendo sin mensaje. Esta version no usa 'set -e' en la
#   etapa de busqueda y maneja los errores de forma explicita.
#
# USO
#     bash 02b_prototipos_desde_mobsuite.sh [n_por_clase]
#
#     # con la ruta explicita, que es lo mas confiable:
#     MOB_SUITE_DB=/ruta/a/mob_suite/databases \
#         bash 02b_prototipos_desde_mobsuite.sh 2
# =============================================================================

set -uo pipefail          # NO '-e': ver la nota de arriba

N_POR_CLASE="${1:-2}"
DIR="referencias"
SALIDA="$DIR/prototipos_mob.faa"
INV="$DIR/prototipos_mob_inventario.tsv"
mkdir -p "$DIR"

echo ">>> Buscando mob.proteins.faa"

ARCHIVO=""

# -----------------------------------------------------------------------------
# 1. Ruta explicita en MOB_SUITE_DB (puede ser el directorio o el archivo)
# -----------------------------------------------------------------------------
if [[ -n "${MOB_SUITE_DB:-}" ]]; then
    if [[ -f "$MOB_SUITE_DB" ]]; then
        ARCHIVO="$MOB_SUITE_DB"
    elif [[ -d "$MOB_SUITE_DB" ]]; then
        for cand in "$MOB_SUITE_DB/mob.proteins.faa" \
                    "$MOB_SUITE_DB/databases/mob.proteins.faa"; do
            if [[ -s "$cand" ]]; then ARCHIVO="$cand"; break; fi
        done
        if [[ -z "$ARCHIVO" ]]; then
            hallado=$(find "$MOB_SUITE_DB" -maxdepth 3 -type f -name "mob*proteins*.faa" 2>/dev/null | head -1)
            if [[ -n "$hallado" ]]; then ARCHIVO="$hallado"; fi
        fi
    fi
    if [[ -n "$ARCHIVO" ]]; then
        echo "    desde MOB_SUITE_DB: $ARCHIVO"
    else
        echo "    MOB_SUITE_DB no contiene mob.proteins.faa: ${MOB_SUITE_DB}"
    fi
fi

# -----------------------------------------------------------------------------
# 2. Buscar en el sistema, excluyendo la cache de paquetes de conda
# -----------------------------------------------------------------------------
if [[ -z "$ARCHIVO" ]]; then
    echo "    buscando en \$HOME (puede tardar unos segundos)..."
    LISTA=$(find "$HOME" -maxdepth 10 -type f -name "mob.proteins.faa" \
                 -not -path "*/pkgs/*" -not -path "*/.cache/*" 2>/dev/null)
    if [[ -n "$LISTA" ]]; then
        n=$(printf '%s\n' "$LISTA" | grep -c .)
        echo "    encontradas $n copias:"
        printf '%s\n' "$LISTA" | sed 's/^/        /'
        # preferir un entorno conda dedicado antes que la instalacion base
        ARCHIVO=$(printf '%s\n' "$LISTA" | grep "/envs/" | head -1)
        if [[ -z "$ARCHIVO" ]]; then
            ARCHIVO=$(printf '%s\n' "$LISTA" | head -1)
        fi
        echo "    usando: $ARCHIVO"
        if [[ "$n" -gt 1 ]]; then
            echo ""
            echo "    NOTA: hay mas de una copia. Si no son identicas, importa"
            echo "    cual se usa: tiene que ser la que produjo tus asignaciones"
            echo "    de clase MOB. Compara con:"
            printf '%s\n' "$LISTA" | tr '\n' ' ' | sed 's/^/        md5sum /'
            echo ""
            echo "    Para forzar otra:  MOB_SUITE_DB=<ruta> bash $0 $N_POR_CLASE"
        fi
    fi
fi

# -----------------------------------------------------------------------------
# 3. Sin archivo: informar y salir
# -----------------------------------------------------------------------------
if [[ -z "$ARCHIVO" || ! -s "$ARCHIVO" ]]; then
    echo ""
    echo "============================================================"
    echo "No encontre mob.proteins.faa"
    echo "============================================================"
    echo ""
    echo "Buscala a mano:"
    echo "    find / -name 'mob.proteins.faa' 2>/dev/null"
    echo ""
    echo "Y pasa su ruta (el archivo o su directorio):"
    echo "    MOB_SUITE_DB=/ruta/al/archivo bash $0 $N_POR_CLASE"
    echo ""
    echo "Si no existe en este equipo, descargala con 'mob_init' en el"
    echo "entorno que tenga MOB-suite, o usa el camino de NCBI:"
    echo "    bash 02_descargar_generos_externos.sh"
    exit 1
fi

echo ""
echo ">>> Archivo de referencia"
echo "    $ARCHIVO"
echo "    secuencias: $(grep -c '^>' "$ARCHIVO" 2>/dev/null)"
echo ""
echo "    primeras cabeceras:"
grep -m3 '^>' "$ARCHIVO" 2>/dev/null | sed 's/^/      /'

# -----------------------------------------------------------------------------
# 4. Extraer N secuencias por clase MOB
# -----------------------------------------------------------------------------
echo ""
echo ">>> Extrayendo $N_POR_CLASE secuencia(s) por clase MOB"

python3 - "$ARCHIVO" "$SALIDA" "$INV" "$N_POR_CLASE" <<'PY'
import re, sys
from collections import defaultdict

entrada, salida, inv, npc = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
CLASES = ["MOBF", "MOBP", "MOBH", "MOBQ", "MOBV", "MOBC", "MOBT"]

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

porclase = defaultdict(list)
sin_clase, cortas, ejemplos_sin = 0, 0, []

for cab, seq in leer(entrada):
    seq = seq.replace("*", "").strip()
    up = cab.upper()
    cl_hallada = None
    for cl in CLASES:
        if cl in up:
            cl_hallada = cl
            break
    if cl_hallada is None:
        sin_clase += 1
        if len(ejemplos_sin) < 3:
            ejemplos_sin.append(cab[:90])
        continue
    if len(seq) < 150:
        cortas += 1
        continue
    porclase[cl_hallada].append((cab, seq))

if not porclase:
    print("ERROR: ninguna cabecera trae el nombre de una clase MOB.")
    print("       Cabeceras de ejemplo:")
    for e in ejemplos_sin:
        print("         %s" % e)
    print("")
    print("       Si las clases aparecen con otro formato (por ejemplo 'MOB_F'")
    print("       o solo 'F'), avisame y ajusto el patron.")
    sys.exit(1)

# SELECCION POR CERCANIA A LA MEDIANA DE LA CLASE.
#
# La version anterior tomaba las secuencias MAS LARGAS de cada clase, y eso
# elegia mal: devolvia entradas de 2500 aa para MOBQ, cuando una relaxasa
# MOBQ tipica (MobA de RSF1010) ronda los 780. Esas entradas larguisimas son
# proteinas de fusion o multidominio, no prototipos representativos.
#
# Tomar la mediana de la clase evita los dos extremos a la vez: los
# fragmentos cortos y las fusiones largas. Se informa la mediana junto con
# lo elegido para que la decision quede a la vista.
def mediana(valores):
    v = sorted(valores)
    n = len(v)
    if n == 0:
        return 0
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0

with open(salida, "w", encoding="utf-8") as fo, open(inv, "w", encoding="utf-8") as fi:
    fi.write("etiqueta\tclase_mob\tlongitud_aa\tmediana_clase\tcabecera_original\n")
    total, ausentes = 0, []
    for cl in CLASES:
        cands = porclase.get(cl, [])
        med = mediana([len(s) for _c, s in cands])
        lista = sorted(cands, key=lambda t: abs(len(t[1]) - med))[:npc]
        for i, (cab, seq) in enumerate(lista, 1):
            etq = "PROTOTIPO_%s_%d" % (cl, i)
            fo.write(">%s\n" % etq)
            for j in range(0, len(seq), 60):
                fo.write(seq[j:j+60] + "\n")
            fi.write("%s\t%s\t%d\t%g\t%s\n" % (etq, cl, len(seq), med, cab))
            total += 1
        disp = len(cands)
        if not lista:
            ausentes.append(cl)
        largos = ", ".join(str(len(s)) for _c, s in lista) or "-"
        print("    %-6s disponibles=%-5d mediana=%-6g elegidas: %s%s"
              % (cl, disp, med, largos, "   <-- AUSENTE" if not lista else ""))

print("")
if sin_clase:
    print("    %d cabeceras sin clase MOB reconocible (ignoradas)" % sin_clase)
if cortas:
    print("    %d descartadas por ser menores a 150 aa" % cortas)
print("    total escrito: %d" % total)
if ausentes:
    print("")
    print("    CLASES AUSENTES: %s" % ", ".join(ausentes))
    print("    Si alguna de estas la detectaste en tus plasmidos, avisame:")
    print("    sin su prototipo el clado correspondiente queda sin calibrar.")
PY

rc=$?
if [[ $rc -ne 0 ]]; then
    echo ""
    echo "La extraccion fallo. Pasame las cabeceras de ejemplo que imprimio."
    exit $rc
fi

echo ""
echo "============================================================"
echo "  FASTA     : $SALIDA  ($(grep -c '^>' "$SALIDA" 2>/dev/null) secuencias)"
echo "  Inventario: $INV"
echo "  Origen    : $ARCHIVO"
echo "============================================================"
echo ""
echo "Anotate la ruta de origen: va en Materiales y Metodos como fuente de"
echo "los prototipos (base de MOB-suite; Robertson & Nash, 2018)."
echo ""
echo "Siguiente paso:"
echo "    bash 02_descargar_generos_externos.sh 3"
echo "    cat $SALIDA referencias/generos_externos.faa \\"
echo "        > referencias/todas_las_referencias.faa"
echo "    bash 03_alinear_y_arbol.sh relaxasas/relaxasas_recortadas.faa \\"
echo "        referencias/todas_las_referencias.faa 8"
