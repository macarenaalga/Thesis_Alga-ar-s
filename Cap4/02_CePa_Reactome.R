# ==============================================================================
# 02_CePa_Reactome.R  -  CePa (análisis de topología) sobre las MISMAS vías que SPIA
# ------------------------------------------------------------------------------
# Diseño idéntico al de SPIA y PADOG, para comparar especificidad entre métodos:
#   - Vías     : reactome_entrez.rds (graphite, de 00a), el mismo archivo que SPIA
#   - Genes DE : la MISMA entrada que SPIA (colapso/<criterio>/, de 00c): limma por
#                sonda, sonda de menor p por gen, p < 0,05
#   - Real + las MISMAS 20 permutaciones
#   - Al final corre el 09 (CePa por centralidad y combinado)
#
# Diferencias con el 02_CePa.R anterior:
#   - genes DE: equivalente (gen DE si su mejor sonda tiene p < 0,05), pero ahora
#     real y permutado usan exactamente el mismo pipeline
#   - fondo (bk): genes medidos en el array (antes, el valor por defecto de CePa)
#   - iter: 1000 (antes 100)
#   - aristas no dirigidas en ambos sentidos (opcional)
#   - IDs Entrez en vez de símbolos (mismas vías de graphite)
#
# CePa (Gu et al. 2012) es SIEMPRE un método de topología: cada gen pesa según su
# centralidad en el grafo de la vía. Tiene dos marcos (parámetro 'marco'):
#   "ORA": entra la lista de genes DE (la misma que SPIA). Puntaje = suma de las
#          centralidades de los nodos DE; nulo = nodos DE sorteados al azar.
#   "GSA": entra la matriz de expresión + grupos (como PADOG), sin umbral de DE.
#          Puntaje = t de cada nodo ponderado por su centralidad; nulo = permutar
#          las etiquetas de las muestras.
# p mínimo posible = 1/(iter + 1).
#   iter = 100  -> p mín 0,0099: con ~1400 vías el BH casi nunca llega a 0,05
#   iter = 1000 -> p mín 0,001 (recomendado)
#
# Salidas (carpeta cepa_ora/ o cepa_gsa/):
#   resultados/CePa_Result_<GSE>.rds
#   resultados/CePa_Resultpermutados_<GSE>_repXX.rds
#   catalogo_reactome_cepa.rds      catálogo de vías usado
#   falsos_positivos/               salidas del 09
# ==============================================================================

dir_scripts <- "I:/Tesis_reactome/reactome_tesis/5_R"   # 09, funciones de SPIA, utils_tiempos
criterio    <- "sonda_minp"     # entrada DE: la misma que el SPIA final
dir_entrada <- file.path("colapso", criterio)
marco       <- "ORA"            # "ORA" (lista DE, como SPIA) o "GSA" (matriz de expresión, como PADOG)
dir_base    <- paste0("cepa_", tolower(marco))
iter        <- 1000
nucleos     <- 1                # >1 usa cepa.all.parallel
min_genes   <- 10               # filtro de tamaño de vía, igual que tu 02_CePa.R anterior
max_genes   <- 500
no_dirigidas_ambos_sentidos <- TRUE   # FALSE = como el 02_CePa.R anterior (solo origen -> destino)
alpha_DE    <- 0.05
correr_09   <- TRUE

suppressPackageStartupMessages({ library(CePa); library(graphite) })
source(file.path(dir_scripts, "spia_reactome_funciones.R"))     # preparar_DE()
usar_medir <- file.exists(file.path(dir_scripts, "utils_tiempos.R"))
if (usar_medir) { source(file.path(dir_scripts, "utils_tiempos.R")); script_name <- "02_CePa_Reactome" }

dir_res <- file.path(dir_base, "resultados")
dir.create(dir_res, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Catálogo de vías para CePa a partir de graphite
#    interacción = arista dirigida origen -> destino; nodo = gen (Entrez)
#    las aristas no dirigidas se cargan en ambos sentidos
# ------------------------------------------------------------------------------
archivo_pc <- file.path(dir_base, "catalogo_reactome_cepa.rds")
if (file.exists(archivo_pc)) {
  pc <- readRDS(archivo_pc)
} else {
  reac <- readRDS("reactome_entrez.rds")
  if (methods::is(reac, "PathwayList"))
    reac <- setNames(lapply(seq_along(reac), function(i) reac[[i]]), names(reac))

  aristas <- lapply(reac, function(p) {
    es <- tryCatch(graphite::edges(p, which = "proteins"), error = function(e) graphite::edges(p))
    if (is.null(es) || !nrow(es)) return(NULL)
    a <- data.frame(input = sub("^.*:", "", es$src), output = sub("^.*:", "", es$dest),
                    stringsAsFactors = FALSE)
    if (no_dirigidas_ambos_sentidos && "direction" %in% names(es)) {
      und <- es$direction == "undirected"
      if (any(und)) a <- rbind(a, data.frame(input = a$output[und], output = a$input[und]))
    }
    a <- a[a$input != a$output, ]
    unique(a)
  })
  names(aristas) <- vapply(reac, function(p) p@title, "")
  aristas <- aristas[!sapply(aristas, is.null)]
  aristas <- aristas[!duplicated(names(aristas))]

  todas <- unique(do.call(rbind, aristas))
  todas$interaction.id <- paste0("i", seq_len(nrow(todas)))
  clave <- paste(todas$input, todas$output)
  pathList <- lapply(aristas, function(a) todas$interaction.id[match(paste(a$input, a$output), clave)])
  interactionList <- todas[, c("interaction.id", "input", "output")]
  nodos <- unique(c(todas$input, todas$output))
  mapping <- data.frame(node.id = nodos, gene = nodos, stringsAsFactors = FALSE)   # nodo = gen

  pc <- set.pathway.catalogue(pathList = pathList, interactionList = interactionList,
                              mapping = mapping, min.gene = min_genes, max.gene = max_genes)
  saveRDS(pc, archivo_pc)
}
message(length(pc$pathList), " vías Reactome en el catálogo de CePa")

# ------------------------------------------------------------------------------
# 2. Lotes: real + 20 réplicas con la misma entrada DE que SPIA
# ------------------------------------------------------------------------------
f_rep <- sort(list.files(dir_entrada, pattern = "^datasets_permutados_rep[0-9]+\\.rds$"))
lotes <- c(real = "datasets_reales_mismo_pipeline.rds",
           setNames(f_rep, sub("^datasets_permutados_(rep[0-9]+)\\.rds$", "\\1", f_rep)))
if (length(f_rep) == 0) stop("No hay réplicas en ", dir_entrada, ": correr 00c primero.")

archivo_salida <- function(lote, g)
  file.path(dir_res, if (lote == "real") paste0("CePa_Result_", g, ".rds")
                     else paste0("CePa_Resultpermutados_", g, "_", lote, ".rds"))

# Para el marco GSA: matriz de expresión por gen (Entrez, de 00a) y grupos
# (reales de 00a; permutados de etiquetas_permutadas.csv, los mismos que SPIA)
if (marco == "GSA") {
  pre <- readRDS("datasets_preprocesados.rds"); pre <- pre[!sapply(pre, is.null)]
  expr_gsa <- lapply(pre, function(d) { m <- d$expr_entrez; m[rowSums(!is.finite(m)) == 0, , drop = FALSE] })
  grupos_reales <- lapply(pre, function(d) setNames(as.character(d$groups), colnames(d$expr_entrez)))
  rm(pre)
  etiq <- read.csv("etiquetas_permutadas.csv", stringsAsFactors = FALSE)
  grupos_gsa <- function(lote, g, muestras) {
    if (lote == "real") return(unname(grupos_reales[[g]][muestras]))
    e <- etiq[etiq$replica == lote & etiq$dataset == g, ]
    gp <- e$permutada[match(muestras, e$muestra)]
    if (anyNA(gp)) stop(g, " ", lote, ": las muestras no coinciden con etiquetas_permutadas.csv")
    gp
  }
}

# ------------------------------------------------------------------------------
# 3. CePa por lote y dataset (se puede interrumpir y relanzar)
# ------------------------------------------------------------------------------
correr_todo <- function() {
  for (k in seq_along(lotes)) {
    lote <- names(lotes)[k]
    datos <- readRDS(file.path(dir_entrada, lotes[[k]]))
    for (j in seq_along(datos)) {
      g <- names(datos)[j]
      f <- archivo_salida(lote, g)
      if (file.exists(f)) next
      set.seed(12345 + 1000 * k + j)
      t0 <- proc.time()[["elapsed"]]
      if (marco == "ORA") {
        de <- preparar_DE(datos[[j]]$tt, alpha_DE)
        args <- list(dif = names(de$DE), bk = de$ALL)
        detalle <- sprintf("%d DE de %d", length(de$DE), length(de$ALL))
      } else {
        m <- expr_gsa[[g]]
        grp <- grupos_gsa(lote, g, colnames(m))
        args <- list(mat = m, label = sampleLabel(grp, treatment = "CASE", control = "CTRL"))
        detalle <- sprintf("%d genes x %d muestras", nrow(m), ncol(m))
      }
      res <- tryCatch(
        if (nucleos > 1) do.call(cepa.all.parallel, c(args, list(pc = pc, iter = iter, ncores = nucleos)))
        else do.call(cepa.all, c(args, list(pc = pc, iter = iter))),
        error = function(e) { message("   ✘ ", lote, " ", g, ": ", e$message); NULL })
      if (is.null(res)) next
      saveRDS(res, f)
      message(sprintf("   ✔ %s %s [%s]: %s (%.1f min)", lote, g, marco, detalle,
                      (proc.time()[["elapsed"]] - t0) / 60))
    }
  }
}
if (usar_medir) medir("analisis_CePa_Reactome", { correr_todo(); invisible(TRUE) }) else correr_todo()

# ------------------------------------------------------------------------------
# 4. Especificidad con el 09
# ------------------------------------------------------------------------------
esperados <- unlist(lapply(names(lotes), function(l) {
  g <- names(readRDS(file.path(dir_entrada, lotes[[l]]))); sapply(g, archivo_salida, lote = l) }))
faltan <- sum(!file.exists(esperados))
if (correr_09 && faltan == 0) {
  e <- new.env()
  e$.override_09 <- list(dir_resultados = dir_res, dir_salida = file.path(dir_base, "falsos_positivos"))
  sys.source(file.path(dir_scripts, "09_falsos_positivos_permutacion.R"), envir = e)
} else if (faltan > 0) {
  message("\nFaltan ", faltan, " resultados: relanzar el script para completarlos.")
}
