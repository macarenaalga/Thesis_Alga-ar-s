# ==============================================================================
# 03_GANPA.R  -  GANPA sobre Reactome (reutiliza lo preparado en 00a)
# ------------------------------------------------------------------------------
# Requiere 00a. Lee datasets_preprocesados.rds y reactome_symbol.rds.
# Nota metodológica: Reactome aporta los CONJUNTOS DE GENES (nodos de cada vía);
#   la topología/ponderación proviene de la red gNET (externa), no de Reactome.
# Mide tiempo/RAM del armado de gene sets y del análisis -> tiempos_03_GANPA.csv
# ==============================================================================

set.seed(12345)
source("I:/Tesis_reactome/reactome_tesis/2_R/utils_tiempos.R")
#source("utils_tiempos.R")
script_name <- "03_GANPApermutados"

suppressPackageStartupMessages({
  library(GANPA); library(GANPAdata); library(graphite)
  library(preprocessCore); library(limma)
})

datasets <- readRDS("datasets_permutados.rds")
react    <- readRDS("reactome_symbol.rds")

# Red de asociación génica (externa, del paquete GANPAdata)
data("gNET", package = "GANPAdata")
names(gNET) <- toupper(trimws(as.character(names(gNET))))

# ------------------------------------------------------------------------------
# BLOQUE 1 - Gene sets de Reactome curados a los genes presentes en gNET (medido)
# ------------------------------------------------------------------------------
gsets.reactome <- medir("armado_gene_sets", {
  gs <- lapply(react, function(x) {
    g <- gsub("^SYMBOL:", "", nodes(x))
    intersect(toupper(trimws(g)), names(gNET))
  })
  gs[sapply(gs, length) >= 5]
})

# ------------------------------------------------------------------------------
# BLOQUE 2 - Análisis por dataset (medido en conjunto)
# ------------------------------------------------------------------------------
correr_ganpa <- function(gse, d) {
  m <- d$expr_symbol
  rownames(m) <- toupper(trimws(rownames(m)))
  comunes <- intersect(rownames(m), names(gNET))
  m <- m[comunes, , drop = FALSE]
  m <- m + abs(min(m, na.rm = TRUE)) + 1
  m <- normalize.quantiles(m); rownames(m) <- comunes

  g <- d$groups
  idx_ctrl <- which(g == "CTRL"); idx_case <- which(g == "CASE")
  if (length(idx_ctrl) < 3 || length(idx_case) < 3) stop("muestras insuficientes")

  mm <- cbind(m[, idx_ctrl, drop = FALSE], m[, idx_case, drop = FALSE])
  nombres <- c(paste0("CTRL_", seq_along(idx_ctrl)), paste0("CASE_", seq_along(idx_case)))
  colnames(mm) <- nombres
  sinfo <- data.frame(sampleid = nombres,
                      status = c(rep("CTRL", length(idx_ctrl)), rep("CASE", length(idx_case))),
                      row.names = nombres, stringsAsFactors = FALSE)

  GSE.Test.Main(gExprs.obj = list(gExprs = mm, sampleinfo = sinfo),
                gsets = gsets.reactome, gNET = gNET,
                permN = 1000, output.label = paste0("GANPA_", gse), msp.correction = FALSE)
}

medir("analisis_GANPApermutados", {
  for (gse in names(datasets)) {
    d <- datasets[[gse]]; if (is.null(d)) next
    message(">>> GANPA: ", gse)
    tryCatch(correr_ganpa(gse, d), error = function(e) message("   error: ", e$message))
  }
  invisible(TRUE)
})

message("GANPA completo. Resultados y tiempos_03_GANPA.csv generados.")
