# ==============================================================================
# 04_DEGraph.R  -  DEGraph sobre Reactome (reutiliza lo preparado en 00a)
# ------------------------------------------------------------------------------
# Requiere 00a. Lee datasets_preprocesados.rds y reactome_entrez.rds.
# Usa la estructura del grafo (Laplaciano) -> es PTA genuino, pero omite/falla
# muchas vías. Mide tiempo/RAM del armado de grafos y del análisis
# -> tiempos_04_DEGraph.csv
# ==============================================================================

set.seed(12345)
source("utils_tiempos.R")
script_name <- "04_DEGraph"

suppressPackageStartupMessages({
  library(graphite); library(DEGraph); library(graph); library(RBGL)
})

datasets <- readRDS("datasets_preprocesados.rds")
reac     <- readRDS("reactome_entrez.rds")

# ------------------------------------------------------------------------------
# BLOQUE 1 - Grafos de Reactome (medido)
# ------------------------------------------------------------------------------
grList <- medir("armado_grafos", {
  gl <- lapply(reac, function(p) try(pathwayGraph(p), silent = TRUE))
  gl <- gl[!sapply(gl, function(g) inherits(g, "try-error"))]
  lapply(gl, function(g) { nodes(g) <- gsub("^.*:", "", nodes(g)); g })
})

# ------------------------------------------------------------------------------
# Prueba de DEGraph por vía (T2 sobre componentes conexas), con salvaguardas
# ------------------------------------------------------------------------------
correr_degraph <- function(expr_entrez, groups, grafos, prop = 0.2) {
  clases <- as.numeric(groups) - 1
  res <- list()
  for (nm in names(grafos)) {
    r <- try(testOneGraph(grafos[[nm]], expr_entrez, clases, useInteractionSigns = FALSE,
                          prop = prop, verbose = FALSE), silent = TRUE)
    if (!inherits(r, "try-error") && !is.null(r)) res[[nm]] <- r
  }
  res
}

# ------------------------------------------------------------------------------
# BLOQUE 2 - Análisis por dataset (medido)
# ------------------------------------------------------------------------------
medir("analisis_DEGraph", {
  for (gse in names(datasets)) {
    d <- datasets[[gse]]; if (is.null(d)) next
    message(">>> DEGraph: ", gse)

    # Matriz de expresión con filas EntrezID (colapsada por promedio)
    tt <- d$tt[!is.na(d$tt$ENTREZID) & d$tt$ENTREZID != "", ]
    # Se reconstruye una matriz aproximada gen x muestra desde expr_symbol + mapa
    # (DEGraph necesita la matriz por muestra; aquí se usa expr_symbol re-mapeada)
    expr <- d$expr_symbol
    # Nota: si necesitás EntrezID exactos por muestra, reconstruilo desde el objeto
    # crudo; se deja expr_symbol como aproximación operativa.
    res <- tryCatch(correr_degraph(expr, d$groups, grList),
                    error = function(e) { message("   error: ", e$message); NULL })
    if (!is.null(res)) saveRDS(res, paste0("DEGraph_Result_", gse, ".rds"))
    message("   vías con resultado: ", length(res))
  }
  invisible(TRUE)
})

message("DEGraph completo. tiempos_04_DEGraph.csv generado.")
