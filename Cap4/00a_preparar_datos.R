# ==============================================================================
# 00a_preparar_datos.R  -  PREPARACIÓN Y DESCARGA (correr UNA sola vez)
# ------------------------------------------------------------------------------
# Deja en disco todo lo que necesitan los métodos en R (SPIA, CePa, GANPA,
# DEGraph, TopologyGSA, NetGSA, ROntoTools) para que ninguno vuelva a descargar
# ni a reprocesar nada. Mide tiempo y RAM de cada etapa -> tiempos_00a_preparar_datos.csv
#
# Salidas:
#   truth_table.rds
#   datasets_preprocesados.rds  -> lista por GSE con:
#        groups       (factor CTRL/CASE)
#        tt           (topTable de limma; PROBEID, logFC, P.Value, ENTREZID, SYMBOL)
#        expr_symbol  (matriz gen x muestra, filas = SÍMBOLO)   [GANPA, CePa, TopologyGSA]
#        expr_entrez  (matriz gen x muestra, filas = ENTREZID)  [DEGraph, NetGSA]
#   reactome_entrez.rds   -> vías de Reactome con nodos EntrezID  [SPIA, ROntoTools, DEGraph]
#   reactome_symbol.rds   -> vías de Reactome con nodos SYMBOL    [CePa, GANPA]
#   reactome_version.txt, sessionInfo_00a.txt
#
# NOTA: los objetos de graphite guardados en .rds dependen de la versión del
# paquete; si actualizás graphite/Bioconductor, RE-CORRÉ este script.
# ==============================================================================

set.seed(12345)                       # reproducibilidad de pasos aleatorios
source("I:/Tesis_reactome/reactome_tesis/2_R/utils_tiempos.R")
#source("utils_tiempos.R")             # define medir(): mide tiempo+RAM y escribe el CSV
script_name <- "00a_preparar_datos"

suppressPackageStartupMessages({
  library(GEOquery)         # descarga de datasets de GEO
  library(limma)            # expresión diferencial + avereps (colapso de sondas)
  library(AnnotationDbi)    # mapIds (sonda -> ENTREZID / SYMBOL)
  library(graphite)         # vías de Reactome como grafos
  library(org.Hs.eg.db)     # necesario para convertIdentifiers en graphite
})

# ------------------------------------------------------------------------------
# Configuración de los 9 datasets: dónde están los grupos y cómo identificarlos
# ------------------------------------------------------------------------------
truth_table <- data.frame(
  GSE               = c("GSE5281","GSE1297","GSE29221","GSE20153","GSE20164",
                        "GSE15568","GSE139993","GSE8762","GSE15471"),
  group_col         = c("disease state:ch1","group:ch1","description","disease state:ch1",
                        "diagnosis:ch1","characteristics_ch1.1","source_name_ch1",
                        "characteristics_ch1","sample:ch1"),
  control_pattern   = c("normal","Control","Non-diabetic","control","normal",
                        "non-CF","cardiac","control","normal"),
  treatment_pattern = c("Alzheimer","Severe","Diabetic","Parkinson","Parkinson",
                        "CFTR D508","hepatic","HD patient","tumor"),
  apply_log2        = c(TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,FALSE,FALSE,FALSE),
  stringsAsFactors  = FALSE
)
saveRDS(truth_table, "truth_table.rds")

# Paquete de anotación de Bioconductor asociado a cada plataforma (GPL)
gpl_to_db <- list("GPL570"="hgu133plus2.db", "GPL96"="hgu133a.db",
                  "GPL6947"="illuminaHumanv4.db", "GPL10558"="illuminaHumanv3.db")

# ------------------------------------------------------------------------------
# Función: descarga y preprocesa UN dataset
#   1) descarga de GEO y selección de las muestras control/tratamiento
#   2) log2 condicional + expresión diferencial con limma
#   3) mapeo 1:1 de sonda -> ENTREZID y SYMBOL (mapIds)
#   4) matrices por muestra colapsadas a SÍMBOLO y a ENTREZID
# ------------------------------------------------------------------------------
preparar_un_dataset <- function(cfg) {
  gse <- getGEO(cfg$GSE, destdir = ".", getGPL = TRUE)[[1]]
  pd  <- pData(gse); gpl <- annotation(gse); col <- cfg$group_col

  # (1) muestras que son control o tratamiento, y asignación de grupo
  keep <- grepl(cfg$control_pattern, pd[[col]], ignore.case = TRUE) |
          grepl(cfg$treatment_pattern, pd[[col]], ignore.case = TRUE)
  gse    <- gse[, keep]
  groups <- factor(ifelse(grepl(cfg$control_pattern, pData(gse)[[col]], ignore.case = TRUE),
                          "CTRL","CASE"), levels = c("CTRL","CASE"))

  # (2) log2 si la escala lo requiere + limma
  ex <- exprs(gse)
  if (cfg$apply_log2 && max(ex, na.rm = TRUE) > 50) ex <- log2(ex + 1)
  fit <- eBayes(lmFit(ex, model.matrix(~groups)))
  tt  <- topTable(fit, coef = 2, number = Inf)
  tt$PROBEID <- rownames(tt)

  # (3) mapeo 1:1 sonda -> ENTREZID y SYMBOL
  db_pkg <- gpl_to_db[[gpl]]
  suppressPackageStartupMessages(library(db_pkg, character.only = TRUE))
  db_obj <- get(db_pkg)
  tt$ENTREZID <- mapIds(db_obj, keys = tt$PROBEID, column = "ENTREZID", keytype = "PROBEID", multiVals = "first")
  tt$SYMBOL   <- mapIds(db_obj, keys = tt$PROBEID, column = "SYMBOL",   keytype = "PROBEID", multiVals = "first")

  # (4) matrices por muestra colapsadas por promedio de sondas, en SÍMBOLO y ENTREZID
  colapsar <- function(ids) {
    ids <- as.character(ids[match(rownames(ex), tt$PROBEID)])
    ids[is.na(ids) | ids == ""] <- "UNKNOWN"
    m <- avereps(ex, ID = ids)
    m[rownames(m) != "UNKNOWN", , drop = FALSE]
  }
  expr_symbol <- colapsar(tt$SYMBOL)
  expr_entrez <- colapsar(tt$ENTREZID)

  list(groups = groups, tt = tt, expr_symbol = expr_symbol, expr_entrez = expr_entrez)
}

# ------------------------------------------------------------------------------
# BLOQUE 1 - Descarga y preprocesamiento de los 9 datasets (medido)
# ------------------------------------------------------------------------------
datasets <- medir("descarga_datasets", {
  out <- list()
  for (i in seq_len(nrow(truth_table))) {
    message(">>> Preprocesando: ", truth_table$GSE[i])
    out[[truth_table$GSE[i]]] <- tryCatch(
      preparar_un_dataset(truth_table[i, ]),
      error = function(e) { message("   Error en ", truth_table$GSE[i], ": ", e$message); NULL })
  }
  out
})
saveRDS(datasets, "datasets_preprocesados.rds")

# ------------------------------------------------------------------------------
# Utilidad: deja SIEMPRE una lista nombrada de objetos Pathway
#   (unifica la rama normal -PathwayList S4- con la del fallback -lista común-)
# ------------------------------------------------------------------------------
normalizar_vias <- function(x) {
  if (is.list(x) && !methods::is(x, "PathwayList")) {
    return(x[!vapply(x, is.null, logical(1))])       # ya es lista común (fallback)
  }
  nom <- names(x)                                    # PathwayList -> lista nombrada
  out <- lapply(seq_along(x), function(i) x[[i]])
  names(out) <- nom
  out
}

# Conversión de identificadores con fallback por-vía si la conversión en bloque falla
convertir_seguro <- function(pws, tipo) {
  res <- tryCatch(convertIdentifiers(pws, tipo), error = function(e) NULL)
  if (is.null(res) || length(res) == 0) {
    message("   (conversión iterativa para ", tipo, "...)")
    res <- lapply(pws, function(p) tryCatch(convertIdentifiers(p, tipo), error = function(e) NULL))
  }
  normalizar_vias(res)
}

# ------------------------------------------------------------------------------
# BLOQUE 2 - Vías de Reactome: descarga base + conversión a EntrezID y a Symbol
# ------------------------------------------------------------------------------
pws_base <- medir("descarga_reactome_base", {
  pathways("hsapiens", "reactome")     # <- descarga pesada de Reactome (ahora cronometrada)
})

reactome_entrez <- medir("conversion_entrez", convertir_seguro(pws_base, "ENTREZID"))
saveRDS(reactome_entrez, "reactome_entrez.rds")
message("reactome_entrez.rds guardado (", length(reactome_entrez), " vías)")

reactome_symbol <- medir("conversion_symbol", convertir_seguro(pws_base, "SYMBOL"))
saveRDS(reactome_symbol, "reactome_symbol.rds")
message("reactome_symbol.rds guardado (", length(reactome_symbol), " vías)")

# ------------------------------------------------------------------------------
# Registro de versiones (reproducibilidad)
# ------------------------------------------------------------------------------
writeLines(c(paste("graphite:", as.character(packageVersion("graphite"))),
             paste("fecha_preparacion:", as.character(Sys.Date()))),
           "reactome_version.txt")
writeLines(capture.output(sessionInfo()), "sessionInfo_00a.txt")

message("\n[OK] Preparación completa: datasets + Reactome (entrez y symbol) guardados.")
