# ==============================================================================
# 06_NetGSA.R  -  NetGSA sobre Reactome (reutiliza lo preparado en 00a)
# ------------------------------------------------------------------------------
# Requiere 00a. Lee datasets_preprocesados.rds. Usa el soporte nativo de netgsa
#   para Reactome (obtainEdgeList) -> es PTA genuino; se descartó por costo.
# Mide tiempo/RAM del armado de red y del análisis -> tiempos_06_NetGSA.csv
# ==============================================================================

set.seed(12345)
source("utils_tiempos.R")
script_name <- "06_NetGSA"

suppressPackageStartupMessages({
  library(netgsa); library(graphite); library(org.Hs.eg.db); library(AnnotationDbi)
})

datasets <- readRDS("datasets_preprocesados.rds")

correr_netgsa <- function(gse, d) {
  # Matriz de expresión con filas EntrezID (con prefijo, como espera netgsa)
  m <- d$expr_symbol
  map <- AnnotationDbi::select(org.Hs.eg.db, keys = rownames(m),
                               keytype = "SYMBOL", columns = "ENTREZID")
  map <- map[!is.na(map$ENTREZID), ]
  m   <- m[rownames(m) %in% map$SYMBOL, , drop = FALSE]
  rownames(m) <- paste0("ENTREZID:", map$ENTREZID[match(rownames(m), map$SYMBOL)])

  group <- d$groups

  # Red y pertenencia desde Reactome (medido dentro del bloque de análisis)
  pmat  <- netgsa::createPathwayMembership(graphite::pathways("hsapiens","reactome"),
                                           genes_in_data = rownames(m), min_size = 5)
  edges <- obtainEdgeList(rownames(m), c("reactome"))
  net   <- prepareAdjMat(m, group, edges, cluster = TRUE, file_e = NULL, file_ne = NULL)
  res   <- NetGSA(net[["Adj"]], m, group, pmat, lklMethod = "REHE",
                  sampling = TRUE, sample_n = 0.25, sample_p = 0.25)
  res[["results"]]
}

# ------------------------------------------------------------------------------
# Análisis por dataset (medido en conjunto)
# ------------------------------------------------------------------------------
medir("analisis_NetGSA", {
  for (gse in names(datasets)) {
    d <- datasets[[gse]]; if (is.null(d)) next
    message(">>> NetGSA: ", gse)
    res <- tryCatch(correr_netgsa(gse, d),
                    error = function(e) { message("   error: ", e$message); NULL })
    if (!is.null(res)) write.csv(res, paste0("NetGSA_Result_", gse, ".csv"), row.names = FALSE)
  }
  invisible(TRUE)
})

message("NetGSA completo. tiempos_06_NetGSA.csv generado.")
