# ==============================================================================
# 05_TopologyGSA.R  -  TopologyGSA sobre Reactome (reutiliza lo preparado en 00a)
# ------------------------------------------------------------------------------
# Requiere 00a. Lee datasets_preprocesados.rds y reactome_symbol.rds.
#
# ADVERTENCIA METODOLÓGICA (motivo del descarte): las vías se toman como
#   PERTENENCIA gen->vía y los DAG se arman SIN aristas, por lo que la topología
#   se pierde. Se conserva así para documentar y CRONOMETRAR el método descartado.
# Mide tiempo/RAM del armado de vías y del análisis -> tiempos_05_TopologyGSA.csv
# ==============================================================================

set.seed(12345)
source("utils_tiempos.R")
script_name <- "05_TopologyGSA"

suppressPackageStartupMessages({
  library(graphite); library(graph); library(topologyGSA)
})

datasets <- readRDS("datasets_preprocesados.rds")
react    <- readRDS("reactome_symbol.rds")

# ------------------------------------------------------------------------------
# BLOQUE 1 - Pertenencia gen->vía desde Reactome (medido)  [sin aristas]
# ------------------------------------------------------------------------------
pathway2genes <- medir("armado_vias", {
  gs <- lapply(react, function(p) unique(gsub("^.*:", "", nodes(p))))
  gs[sapply(gs, length) >= 5]
})

# ------------------------------------------------------------------------------
# BLOQUE 2 - clique.mean.test por vía (medido)
# ------------------------------------------------------------------------------
medir("analisis_TopologyGSA", {
  for (gse in names(datasets)) {
    d <- datasets[[gse]]; if (is.null(d)) next
    message(">>> TopologyGSA: ", gse)

    m <- d$expr_symbol; rownames(m) <- toupper(rownames(m))
    y1 <- t(m[, d$groups == "CTRL", drop = FALSE])
    y2 <- t(m[, d$groups == "CASE", drop = FALSE])

    res <- data.frame(Pathway = character(), p.value = numeric())
    for (pw in names(pathway2genes)) {
      genes <- intersect(toupper(pathway2genes[[pw]]), colnames(y1))
      if (length(genes) < 5) next
      dag <- new("graphNEL", nodes = genes, edgemode = "directed")  # <-- sin aristas
      tr  <- try(clique.mean.test(y1[, genes, drop = FALSE], y2[, genes, drop = FALSE],
                                  dag = dag, alpha = 0.05, perm.num = 1000, paired = FALSE),
                 silent = TRUE)
      if (!inherits(tr, "try-error"))
        res <- rbind(res, data.frame(Pathway = pw, p.value = tr$p.value))
    }
    if (nrow(res) > 0) {
      res$padj <- p.adjust(res$p.value, "BH")
      write.csv(res[order(res$padj), ], paste0("TopologyGSA_Result_", gse, ".csv"),
                row.names = FALSE)
    }
  }
  invisible(TRUE)
})

message("TopologyGSA completo. tiempos_05_TopologyGSA.csv generado.")
