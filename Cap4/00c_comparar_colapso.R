# ==============================================================================
# 00c_comparar_colapso.R  -  Tres formas de pasar de SONDAS a GENES (entrada de SPIA)
# ------------------------------------------------------------------------------
# Objetivo: decidir con datos cómo construir la lista de genes DE para SPIA.
# Para cada criterio se genera el escenario REAL y las MISMAS 20 permutaciones
# (mismas etiquetas que 00b, leídas de etiquetas_permutadas.csv).
#
#   sonda_minp : limma por sonda; por gen se usa la sonda de MENOR p
#                (lo que se hacía originalmente con el tt de 00a)
#   promedio   : se promedian las sondas de cada gen (avereps) y luego limma
#                (lo que hace hoy 00b con expr_symbol)
#   maxmean    : por gen se elige la sonda de MAYOR expresión media, sin mirar
#                las etiquetas (collapseRows "MaxMean", Miller et al. 2011)
#
# El criterio correcto es el que da más vías en el real manteniendo bajos los
# falsos positivos en las permutaciones (se evalúa en 01c).
#
# Requiere: correr en la MISMA carpeta que 00a (usa los archivos de GEO ya
# descargados; no vuelve a bajar nada), truth_table.rds y, si existe,
# etiquetas_permutadas.csv (de 00b).
#
# Salidas (carpeta colapso/):
#   colapso/<criterio>/datasets_reales_mismo_pipeline.rds
#   colapso/<criterio>/datasets_permutados_repXX.rds
#   colapso/diagnostico_colapso.csv   nº de genes y de DE por criterio, réplica y dataset
# ==============================================================================

n_perm       <- 20
semilla_base <- 1000      # igual que 00b (solo se usa si no está etiquetas_permutadas.csv)
alpha_DE     <- 0.05
criterios    <- c("sonda_minp", "promedio", "maxmean")
dir_base     <- "colapso"

suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(AnnotationDbi)
})
truth_table <- readRDS("truth_table.rds")
gpl_to_db <- list("GPL570" = "hgu133plus2.db", "GPL96" = "hgu133a.db",
                  "GPL6947" = "illuminaHumanv4.db", "GPL10558" = "illuminaHumanv3.db")

# ------------------------------------------------------------------------------
# 1. Datos por sonda (mismo procesamiento que 00a, desde los archivos ya bajados)
# ------------------------------------------------------------------------------
# getGEO(<GSE>) consulta el servidor de NCBI aunque el archivo ya esté bajado;
# por eso se lee directamente el series_matrix local que dejó 00a.
dir_geo <- "."            # carpeta donde están los GSExxxx_series_matrix.txt.gz

leer_local <- function(id) {
  f <- list.files(dir_geo, pattern = paste0("^", id, "(-GPL[0-9]+)?_series_matrix\\.txt(\\.gz)?$"),
                  full.names = TRUE, recursive = TRUE)
  if (length(f)) {
    if (length(f) > 1) message("  ", id, ": varios archivos, se usa ", basename(f[1]))
    return(getGEO(filename = f[1], getGPL = FALSE))
  }
  message("  ", id, ": no hay archivo local en '", normalizePath(dir_geo), "'; se intenta descargar")
  getGEO(id, destdir = dir_geo, getGPL = FALSE)[[1]]
}

cargar <- function(cfg) {
  gse <- leer_local(cfg$GSE)
  pd <- pData(gse); col <- cfg$group_col
  keep <- grepl(cfg$control_pattern, pd[[col]], ignore.case = TRUE) |
          grepl(cfg$treatment_pattern, pd[[col]], ignore.case = TRUE)
  gse <- gse[, keep]
  groups <- factor(ifelse(grepl(cfg$control_pattern, pData(gse)[[col]], ignore.case = TRUE),
                          "CTRL", "CASE"), levels = c("CTRL", "CASE"))
  ex <- exprs(gse)
  if (cfg$apply_log2 && max(ex, na.rm = TRUE) > 50) ex <- log2(ex + 1)
  db_pkg <- gpl_to_db[[annotation(gse)]]
  suppressPackageStartupMessages(library(db_pkg, character.only = TRUE))
  ids <- mapIds(get(db_pkg), keys = rownames(ex), column = "ENTREZID",
                keytype = "PROBEID", multiVals = "first")
  ok <- !is.na(ids) & ids != ""
  list(ex = ex[ok, , drop = FALSE], ids = as.character(ids[ok]), groups = groups)
}

message("Cargando datos por sonda (desde los archivos de GEO locales)...")
datos <- list()
for (i in seq_len(nrow(truth_table))) {
  g <- truth_table$GSE[i]
  datos[[g]] <- tryCatch(cargar(truth_table[i, ]), error = function(e) {
    message("  ", g, ": ", e$message); NULL })
  if (!is.null(datos[[g]])) message("  ", g, ": ", nrow(datos[[g]]$ex), " sondas, ",
                                     length(unique(datos[[g]]$ids)), " genes")
}
datos <- datos[!sapply(datos, is.null)]
if (!length(datos))
  stop("No se pudo cargar ningún dataset. Revisar que la carpeta de trabajo (", getwd(),
       ") o dir_geo tenga los GSExxxx_series_matrix.txt.gz de 00a.", call. = FALSE)

# Control: los grupos deben coincidir con los de 00a
if (file.exists("datasets_preprocesados.rds")) {
  pre <- readRDS("datasets_preprocesados.rds")
  for (g in intersect(names(datos), names(pre)))
    if (!identical(as.character(datos[[g]]$groups), as.character(pre[[g]]$groups)))
      warning(g, ": los grupos no coinciden con 00a", call. = FALSE)
  rm(pre)
}

# ------------------------------------------------------------------------------
# 2. Matrices por criterio (las de "promedio" y "maxmean" no dependen de las
#    etiquetas, así que se calculan una sola vez)
# ------------------------------------------------------------------------------
matriz_gen <- function(d, criterio) {
  if (criterio == "sonda_minp") return(list(m = d$ex, ids = d$ids))
  if (criterio == "promedio") {
    m <- avereps(d$ex, ID = d$ids)
    return(list(m = m, ids = rownames(m)))
  }
  media <- rowMeans(d$ex, na.rm = TRUE)                       # maxmean
  o <- order(d$ids, -media)
  sel <- o[!duplicated(d$ids[o])]
  m <- d$ex[sel, , drop = FALSE]
  list(m = m, ids = d$ids[sel])
}

limma_tt <- function(mg, g) {
  fit <- eBayes(lmFit(mg$m, model.matrix(~ g)))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$ENTREZID <- mg$ids            # sonda_minp: varias filas por gen; preparar_DE elige la de menor p
  tt
}

n_DE <- function(tt) {             # mismo criterio que preparar_DE de SPIA
  t2 <- tt[!is.na(tt$ENTREZID) & is.finite(tt$P.Value) & is.finite(tt$logFC), ]
  t2 <- t2[order(t2$P.Value), ]; t2 <- t2[!duplicated(t2$ENTREZID), ]
  c(n_genes = nrow(t2), n_DE = sum(t2$P.Value < alpha_DE))
}

# ------------------------------------------------------------------------------
# 3. Etiquetas permutadas: las mismas de 00b (o regeneradas con sus semillas)
# ------------------------------------------------------------------------------
permutar_grupos <- function(groups) {
  g <- as.character(groups)
  idx_ctrl <- which(g == "CTRL"); idx_case <- which(g == "CASE")
  flip_ctrl <- idx_ctrl[sample.int(length(idx_ctrl), floor(length(idx_ctrl) / 2))]
  flip_case <- idx_case[sample.int(length(idx_case), floor(length(idx_case) / 2))]
  g[flip_ctrl] <- "CASE"; g[flip_case] <- "CTRL"
  factor(g, levels = c("CTRL", "CASE"))
}

etiq <- if (file.exists("etiquetas_permutadas.csv")) read.csv("etiquetas_permutadas.csv", stringsAsFactors = FALSE) else NULL
etiquetas <- list()
for (i in seq_len(n_perm)) {
  rep_id <- sprintf("rep%02d", i)
  if (is.null(etiq)) set.seed(semilla_base + i)
  for (g in names(datos)) {
    gr <- datos[[g]]$groups
    if (!is.null(etiq)) {
      e <- etiq[etiq$replica == rep_id & etiq$dataset == g, ]
      gp <- e$permutada[match(colnames(datos[[g]]$ex), e$muestra)]
      if (anyNA(gp)) stop(g, " ", rep_id, ": muestras de etiquetas_permutadas.csv no coinciden")
      etiquetas[[rep_id]][[g]] <- factor(gp, levels = c("CTRL", "CASE"))
    } else {
      etiquetas[[rep_id]][[g]] <- permutar_grupos(gr)
    }
  }
}
message(if (is.null(etiq)) "Etiquetas regeneradas con las semillas de 00b."
        else "Usando las mismas etiquetas de etiquetas_permutadas.csv.")

# ------------------------------------------------------------------------------
# 4. Real + réplicas para cada criterio
# ------------------------------------------------------------------------------
diag <- list()
for (cr in criterios) {
  message("\n=== Criterio: ", cr, " ===")
  dir_cr <- file.path(dir_base, cr); dir.create(dir_cr, recursive = TRUE, showWarnings = FALSE)
  mats <- lapply(datos, matriz_gen, criterio = cr)

  real <- list()
  for (g in names(datos)) {
    tt <- limma_tt(mats[[g]], datos[[g]]$groups)
    real[[g]] <- list(groups = datos[[g]]$groups, tt = tt)
    nd <- n_DE(tt)
    diag[[length(diag) + 1]] <- data.frame(criterio = cr, replica = "real", dataset = g,
                                           n_genes = nd[["n_genes"]], n_DE = nd[["n_DE"]])
  }
  saveRDS(real, file.path(dir_cr, "datasets_reales_mismo_pipeline.rds"))
  message("  real: ", paste(names(real), sapply(real, function(x) n_DE(x$tt)[["n_DE"]]),
                            sep = "=", collapse = ", "))

  for (rep_id in names(etiquetas)) {
    lote <- list()
    for (g in names(datos)) {
      gp <- etiquetas[[rep_id]][[g]]
      tt <- limma_tt(mats[[g]], gp)
      lote[[g]] <- list(groups = gp, tt = tt)
      nd <- n_DE(tt)
      diag[[length(diag) + 1]] <- data.frame(criterio = cr, replica = rep_id, dataset = g,
                                             n_genes = nd[["n_genes"]], n_DE = nd[["n_DE"]])
    }
    saveRDS(lote, file.path(dir_cr, paste0("datasets_permutados_", rep_id, ".rds")))
  }
  message("  ", length(etiquetas), " réplicas guardadas en ", dir_cr)
}

diag <- do.call(rbind, diag)
diag$frac_DE <- diag$n_DE / diag$n_genes
write.csv(diag, file.path(dir_base, "diagnostico_colapso.csv"), row.names = FALSE)

message("\nFracción de genes DE (real vs. media de las réplicas; en el nulo lo esperable es ~", alpha_DE, "):")
res <- do.call(rbind, lapply(split(diag, list(diag$criterio, diag$dataset), drop = TRUE), function(x)
  data.frame(criterio = x$criterio[1], dataset = x$dataset[1],
             DE_real = x$n_DE[x$replica == "real"],
             frac_DE_real = round(x$frac_DE[x$replica == "real"], 3),
             frac_DE_nulo = round(mean(x$frac_DE[x$replica != "real"]), 3))))
print(res[order(res$dataset, res$criterio), ], row.names = FALSE)
message("\nListo. Siguiente paso: 01c_SPIA_comparar_colapso.R")
