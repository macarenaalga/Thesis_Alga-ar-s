# Filogenia de relaxasas — corrida final

**Capítulo I, subsección 2.7 · conjunto de 101 plásmidos · 13 de octubre de 2026**

Reemplaza a las versiones anteriores de este README. Incorpora las cinco correcciones que salieron de la primera corrida y está ajustado al conjunto final.

---

## 0 · Antes de empezar

### Entorno

```bash
conda create -n relaxasas -c bioconda -c conda-forge \
    mafft trimal iqtree python=3.10
conda activate relaxasas
```

Los dos scripts de Python no usan dependencias externas. `entrez-direct` ya no hace falta: el paso 02 usa `curl`.

### Verificar que Bakta corresponde al conjunto final

Esto es lo primero, porque la corrida anterior de la filogenia se hizo sobre un conjunto distinto:

```bash
cd ~/Escritorio/plasmidos_piccis

# cuántas anotaciones hay (tiene que dar 101)
ls -d bakta_out/*/ | wc -l

# ¿alguna de las 19 sin detección quedó dentro por error?
for a in $(cut -f1 19_nunca_detectadas.txt); do
  ls -d bakta_out/*${a%.*}* 2>/dev/null
done
```

Si `bakta_out` tiene más o menos de 101 carpetas, hay que rehacer Bakta antes de seguir: todo lo demás se construye encima.

### Archivos que el pipeline espera

| Archivo | De dónde sale |
|---|---|
| `bakta_out/` | Anotación de los 101 plásmidos, una carpeta por plásmido |
| `tabla_unificada.tsv` | Salida de PICCIS; aporta especie, nicho y cluster para etiquetar los terminales |
| `mob.proteins.faa` | Base local de MOB-suite, en tu equipo está en<br>`/home/quimica/miniconda3/envs/mob_env/lib/python3.11/site-packages/mob_suite/databases/` |

---

## 1 · Corrida completa

Cinco comandos, en este orden.

```bash
cd ~/Escritorio/plasmidos_piccis/relaxasas

# ---- 1. Extraer y curar las relaxasas desde Bakta ------------------------
python3 01_extraer_relaxasas.py \
    --bakta     ../bakta_out \
    --metadatos ../tabla_unificada.tsv \
    --salida    relaxasas

# ---- 2. Prototipos de clase MOB desde la base local de MOB-suite --------
MOB_SUITE_DB=/home/quimica/miniconda3/envs/mob_env/lib/python3.11/site-packages/mob_suite/databases \
    bash 02b_prototipos_desde_mobsuite.sh 2

# ---- 3. Relaxasas de los tres géneros de comparación -------------------
bash 02_descargar_generos_externos.sh 3

# ---- 4. Dejar SOLO los prototipos de las cuatro clases presentes -------
python3 - <<'PY'
EXCLUIR = ("PROTOTIPO_MOBV", "PROTOTIPO_MOBC", "PROTOTIPO_MOBT")
regs, cab, buf = [], None, []
for ln in open("referencias/prototipos_mob.faa"):
    ln = ln.rstrip("\n")
    if ln.startswith(">"):
        if cab is not None: regs.append((cab, "".join(buf)))
        cab, buf = ln[1:], []
    else:
        buf.append(ln.strip())
if cab is not None: regs.append((cab, "".join(buf)))

with open("referencias/prototipos_4clases.faa", "w") as f:
    n = 0
    for c, s in regs:
        if any(c.startswith(e) for e in EXCLUIR):
            print("excluida:", c); continue
        f.write(">%s\n%s\n" % (c, s)); n += 1
print("conservadas:", n)
PY

cat referencias/prototipos_4clases.faa referencias/generos_externos.faa \
    > referencias/referencias_finales.faa

# ---- 5. Alinear, depurar, reconstruir y anotar -------------------------
bash 03_alinear_y_arbol.sh \
    relaxasas/relaxasas_recortadas.faa \
    referencias/referencias_finales.faa 8

python3 04_anotar_arbol.py \
    --inventario relaxasas/relaxasas_inventario.tsv \
    --arbol      arbol/relaxasas.treefile \
    --salida     anotacion
```

### Por qué se excluyen MOBV, MOBC y MOBT

MOB-typer asignó **solo cuatro clases** en los 101 plásmidos: MOBF 43, MOBP 16, MOBH 7, MOBQ 5. Los prototipos de las otras tres no calibran ningún clado del árbol y son las secuencias más divergentes del conjunto, así que solo aportan ruido.

Una advertencia honesta: cuando probamos esto, excluirlas **no mejoró** el alineamiento (98 → 86 columnas retenidas, proporcionalmente igual). La saturación entre clases MOB es intrínseca a comparar 300 aa, no la causaban esos prototipos. Se las excluye por un argumento conceptual —no calibrar con clases ausentes—, no por una ganancia técnica.

---

## 2 · Controles al terminar cada paso

### Después del 01

```bash
# plásmidos que aportaron relaxasa
tail -n +2 relaxasas/relaxasas_por_plasmido.tsv | wc -l

# qué criterio disparó cada inclusión (lo imprime el script)
# y las secuencias sospechosamente cortas:
awk -F'\t' 'NR==1 || ($9+0)<160 {print $1"\t"$9"\t"$7"\t"$8}' \
    relaxasas/relaxasas_inventario.tsv
```

**Qué esperar:** MOB-typer identifica relaxasa en **67 de los 101** plásmidos. En la corrida anterior Bakta recuperaba el 81 % de lo que veía MOB-typer, así que un número razonable está entre **50 y 60 plásmidos**. Si da mucho menos, los patrones de `PATRONES_PRODUCTO` no están pegando con los nombres de tu versión de Bakta; si da más de 67, algo se está incluyendo de más y hay que mirar la columna `criterio` del inventario.

El `awk` saca las secuencias por debajo de 160 aa. En la corrida anterior eran 8, varias con sufijo `_x9` y `_x6` — es decir, compartidas por muchos plásmidos. Mirá su `producto`: si no son relaxasas verdaderas sino proteínas de movilización cortas, conviene sacarlas del árbol y decirlo en Métodos.

### Después del 02b

Abrí `referencias/prototipos_mob_inventario.tsv` y confirmá que hay al menos una secuencia para **MOBF, MOBP, MOBH y MOBQ**. El script imprime la mediana de longitud de cada clase junto con lo elegido; si una elegida se aparta mucho de su mediana, mirala.

### Después del 02

Abrí `referencias/generos_externos_verificar.tsv` y confirmá que cada secuencia es del género que dice su etiqueta y que la descripción nombra una relaxasa o una proteína de movilización. Son tres a nueve secuencias, es un minuto. Los descartes y su motivo quedan en `generos_externos_descartados.tsv`.

Si alguna consulta vuelve vacía, el script imprime la URL de NCBI lista para abrir; pegás el accession en `referencias/accession_verificados.txt` y corrés `bash 02_descargar_generos_externos.sh --desde-lista`.

### Después del 03

Las dos líneas que importan:

```
    columnas: NNN              <- alineamiento de MAFFT
    columnas retenidas: NN     <- después de trimAl
```

**Si quedan menos de 50 columnas**, el árbol global no es viable y hay que pasar a un árbol por clase MOB. El script te avisa y te da las dos alternativas. En la corrida anterior quedaron 86 de 711, que es poco pero suficiente.

También anotá si aparece `WARNING: Some pairwise ML distances are too long (saturated)`. En la corrida anterior apareció, y condiciona cómo se interpreta el árbol (ver abajo).

---

## 3 · Cómo interpretar el resultado

Esto es lo que más conviene tener claro de antemano, porque decide qué se puede afirmar en la tesis y qué no.

### La topología profunda no es confiable

La advertencia de saturación significa que las distancias entre clases MOB están por encima de lo que el modelo puede estimar. **No reportes nada que dependa de las ramas basales.** En particular, la prueba de monofilia del conjunto BCC completo frente a las referencias externas que imprime el `04` descansa justamente en esos nodos: no va en Resultados.

### Los clados superficiales sí lo son

`anotacion/informe_clados.txt` lista cada clado sostenido con su composición por especie, nicho y cluster. Esos son los resultados enunciables. Informá una rama como sostenida solo si **UFBoot ≥ 95 y aLRT ≥ 80**: con 300 aa un solo valor alto no alcanza, y por eso el script corre las dos medidas.

En la corrida anterior, los tres clados que valían la pena fueron:

- Uno de seis terminales (aLRT 100 / UFBoot 98) con cuatro relaxasas de plásmidos **ambientales** de BCC junto con las referencias de *Azoarcus* y *Ralstonia eutropha*. Es el resultado con más peso para el objetivo específico 3: dice que las relaxasas ambientales de BCC son más próximas a las de proteobacterias ambientales que a las de los plásmidos clínicos del propio complejo. Intercambio horizontal en el nicho, no herencia vertical.
- Uno de nueve (UFBoot 98) con los dos prototipos MOBQ y una relaxasa de *P. aeruginosa*, que valida la asignación MOBQ.
- Uno de tres (UFBoot 100) específico de *B. multivorans* coincidente con el cluster AE415, el único monofilético del conjunto. Dos métodos independientes recuperando el mismo grupo.

Fijate si se repiten con el conjunto de 101.

### Los nodos basales ya no ensucian el informe

El `04` omite los clados que contienen más del 70 % de los terminales y los cuenta aparte. Sin eso, el informe abría con dos "clados" que eran el árbol entero. Podés ajustarlo con `--max-fraccion`.

### Si no sale ningún clado sostenido

Es un desenlace posible y **es un resultado, no un fracaso**: significa que la señal filogenética no resuelve estructura por debajo del nivel de clase MOB, lo cual es consistente con el resto del capítulo (pangenoma sin *core*, plasmidoma muy modular). Se reporta como resultado negativo acotado y el objetivo específico 3 se cumple igual con la distribución de clases MOB. Lo que no conviene es bajar el umbral y presentar ramas débiles como si fueran sólidas; `--soporte 70` existe para explorar, pero el informe sigue diciendo cuál era el umbral.

---

## 4 · Qué anotar para Materiales y Métodos

De `arbol/relaxasas.iqtree`:

- [ ] Modelo seleccionado (línea `Best-fit model according to BIC`) — en la corrida anterior, `Q.PFAM+R2`
- [ ] Número de sitios del alineamiento depurado
- [ ] Número de terminales
- [ ] Si apareció la advertencia de saturación

De la corrida:

- [ ] Plásmidos que aportaron relaxasa, sobre los 67 que identifica MOB-typer → la frase de Métodos tiene que decir **sobre cuántos** se construyó la filogenia, no dar a entender que cubre los 101
- [ ] Ruta de `mob.proteins.faa` como fuente de los prototipos (cita: Robertson & Nash, 2018)
- [ ] Accession de las relaxasas de los tres géneros externos

De `conda list | grep -E "mafft|trimal|iqtree"`:

- [ ] MAFFT, trimAl e IQ-TREE — tres de los huecos `[VERSIÓN]` del anexo de Materiales y Métodos

---

## 5 · Qué hace cada script

### `01_extraer_relaxasas.py`

Recorre `bakta_out` recursivamente buscando pares `.tsv`/`.faa`. Identifica relaxasas por tres vías, en orden de prioridad: **dominio Pfam en `DbXrefs`** (PF03389, PF03432, PF12846, PF02534, PF13814, PF01076), **nombre del producto** (`relaxase`, `MobA/MobL`, `TraI`, `TrwC`, `NikB`, `nickase`, `mobilization protein`) y **nombre del gen** (`mobA`, `traI`, `trwC`, `nikB`, `virD2`).

Excluye explícitamente los falsos positivos frecuentes: proteínas de acoplamiento T4CP (TraD, TraG, VirD4), SSB, topoisomerasas, resolvasas, integrasas y transposasas. Esto importa — `TraD` matchea varios patrones de inclusión y no es la relaxasa.

Filtra por longitud (120–3000 aa), recorta a los 300 aa N-terminales y colapsa las secuencias idénticas en un terminal etiquetado `_xN`, conservando en el inventario qué plásmidos la comparten. El colapso hace falta por la redundancia entre registros que decidiste no deduplicar: sin él, los plásmidos recurrentes meten terminales de rama cero que inflan los soportes.

Dos detalles de tu estructura de archivos que el script maneja:

- **Ignora los auxiliares `.hypotheticals.*` y `.inference.tsv`.** Al quitarles la extensión forman un par `.tsv`/`.faa` válido, y sin excluirlos aparecían como plásmidos extra.
- **Resuelve las colisiones de accession.** El accession sale del prefijo (`AP009388_1__mob_recon__plasmid_AE415` → `AP009388.1`), con la misma normalización que se aplica a la columna `ID` de los metadatos. Si mob_recon repartió una entrada en varios replicones, dos prefijos distintos dan el mismo accession: el script detecta la colisión y agrega el bin (`AP009388.1_AE415`) para que los terminales no se confundan. Te avisa por pantalla cuántos casos hubo. Con los nombres nuevos del conjunto final (`__input__`, `__platon__`) la normalización funciona igual.

Los terminales quedan etiquetados `accession_Especie_Nicho_Cluster_rN`, legibles sin anotación externa.

### `02b_prototipos_desde_mobsuite.sh`

Saca los prototipos de clase MOB de la base local de MOB-suite, que son **las mismas secuencias con que MOB-typer asignó la clase a tus plásmidos**. Eso mantiene coherente la asignación que infieras de los clados con la que ya reportás en Resultados; si se calibrara con secuencias traídas de NCBI podrías terminar con dos criterios distintos en el mismo capítulo.

Elige por **cercanía a la mediana de longitud de cada clase**, no por longitud máxima. La versión anterior tomaba las más largas y devolvía entradas de 2.500 aa para MOBQ, cuando una MobA de RSF1010 ronda los 780 — eran proteínas de fusión, no prototipos.

Ignora las rutas bajo `pkgs/` (la caché de paquetes de conda, que no tiene las bases descargadas) y exige que el directorio candidato tenga archivos de verdad.

### `02_descargar_generos_externos.sh`

Baja relaxasas de *P. aeruginosa*, *Ralstonia eutropha* (= *Cupriavidus necator*; la consulta incluye los dos nombres porque los depósitos recientes usan el nuevo) y *Azoarcus* sp.

Pide los candidatos ordenados por relevancia y los **filtra** antes de elegir: descarta `partial`, `fragment`, `hypothetical`, estructuras del PDB, metagenomas y MAG, lo que cae fuera del rango 200–2000 aa, y lo que por su nombre no es una relaxasa. Ese filtro existe porque la primera versión del script pedía 5 secuencias y bajaba 152 de cualquier cosa.

### `03_alinear_y_arbol.sh`

MAFFT `--auto` → trimAl `-automated1` → IQ-TREE `-m MFP -B 1000 --alrt 1000`.

**Recorta todo a 300 aa antes de alinear.** Las relaxasas de consulta ya vienen recortadas, pero las referencias llegan completas y pueden tener miles de aminoácidos; alinear fragmentos de 300 contra proteínas de 2.500 produce un alineamiento dominado por huecos que trimAl después vacía. El recorte es además coherente con el problema: la clasificación MOB se define sobre el dominio catalítico N-terminal (Garcillán-Barcia et al., 2009). Se cambia con `RECORTE=400 bash 03_...`.

Detecta si tenés `iqtree` o `iqtree2` y ajusta el flag de bootstrap (`-bb` contra `-B`), que es la causa más común de que este comando falle copiado de un protocolo ajeno.

### `04_anotar_arbol.py`

Genera cuatro archivos para arrastrar sobre el árbol en [iTOL](https://itol.embl.de) — bandas por especie, por nicho y por cluster MOB-suite, más el renombrado de terminales — y escribe `informe_clados.txt`, que es lo que de verdad se usa en Resultados.

---

## 6 · Problemas conocidos

| Síntoma | Causa | Solución |
|---|---|---|
| `01` no encuentra ninguna relaxasa | Los nombres de producto de tu Bakta no coinciden con los patrones | `cut -f8 ../bakta_out/*/*.tsv \| sort -u \| grep -i -E 'mob\|tra\|relax\|nick'` y ajustá `PATRONES_PRODUCTO` al principio del script |
| `01` reporta más muestras que las esperadas | Se colaron los `.hypotheticals` | Ya está corregido; si vuelve a pasar, mirá `SUFIJOS_AUXILIARES` |
| `02b` no encuentra la base | Buscó en la caché de conda | Pasá la ruta con `MOB_SUITE_DB=` |
| `02b` sale sin decir nada | Era un `set -e` que mataba el script en silencio | Corregido en la v3; si pasa de nuevo, corré con `bash -x` |
| trimAl deja <50 columnas | Clases MOB demasiado divergentes | Un árbol por clase MOB, o `trimal -gt 0.5 -cons 50` |
| IQ-TREE falla con el flag de bootstrap | `iqtree` v1 usa `-bb`, v2 usa `-B` | El `03` lo detecta solo |
| El informe abre con clados de casi todos los terminales | Nodos basales | Corregido con `--max-fraccion 0.7` |

---

## 7 · Si decidís no hacer la filogenia

Es una opción legítima. Borrá el bloque marcado de la subsección 2.7 de Materiales y Métodos y las cuatro referencias que indica el anexo (Katoh & Standley, Capella-Gutiérrez et al., Minh et al., Hoang et al.). El objetivo específico 3 se cumple igual con la distribución de clases MOB, que ya tenés calculada: MOBF 43, MOBP 16, MOBH 7, MOBQ 5 sobre 67 plásmidos con relaxasa.
