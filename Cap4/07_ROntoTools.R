# ==============================================================================
# 07_ROntoTools.R  -  Pathway-Express (ROntoTools) sobre Reactome (usa 00a)
# ------------------------------------------------------------------------------
# Requiere 00a. Lee datasets_preprocesados.rds y reactome_entrez.rds.
# Análisis de impacto que propaga la perturbación por la topología -> PTA genuino
#   (misma familia que SPIA; se descartó por redundancia). Mide tiempo/RAM del
#   armado de grafos y del análisis -> tiempos_07_ROntoTools.csv
# ==============================================================================

set.seed(12345)
source("utils_tiempos.R")
script_name <- "07_ROntoTools"

suppressPackageStartupMessages({ library(ROntoTools); library(graphite); library(graph) })

datasets <- readRDS("datasets_preprocesados.rds")
reac     <- readRDS("reactome_entrez.rds")

# ------------------------------------------------------------------------------
# BLOQUE 1 - Grafos de Reactome, filtrados por tamaño (medido)
# ------------------------------------------------------------------------------
grafos <- medir("armado_grafos", {
  gl <- lapply(reac, function(p) try(pathwayGraph(p), silent = TRUE))
  gl <- gl[!sapply(gl, function(g) inherits(g, "try-error"))]
  Filter(function(g) length(nodes(g)) > 3, gl)
})

# ------------------------------------------------------------------------------
# BLOQUE 2 - Análisis de impacto pe() por dataset (medido)
# ------------------------------------------------------------------------------
medir("analisis_ROntoTools", {
  for (gse in names(datasets)) {
    d <- datasets[[gse]]; if (is.null(d)) next
    message(">>> ROntoTools: ", gse)

    tt  <- d$tt[!is.na(d$tt$ENTREZID) & d$tt$ENTREZID != "", ]
    ALL <- paste0("ENTREZID:", unique(as.character(tt$ENTREZID)))
    de  <- tt$logFC[tt$P.Value < 0.05]
    names(de) <- paste0("ENTREZID:", as.character(tt$ENTREZID[tt$P.Value < 0.05]))

    res <- tryCatch({
      pe_res <- pe(all = ALL, DE = de, graphs = grafos, nboot = 2000, verbose = FALSE)
      as.data.frame(pathSummary(pe_res))
    }, error = function(e) { message("   error: ", e$message); NULL })

    if (!is.null(res)) write.csv(res, paste0("ROntoTools_Result_", gse, ".csv"), row.names = FALSE)
  }
  invisible(TRUE)
})

message("ROntoTools completo. tiempos_07_ROntoTools.csv generado.")
