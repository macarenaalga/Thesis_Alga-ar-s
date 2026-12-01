# ==============================================================================
# 01c_SPIA_comparar_colapso.R  -  SPIA + especificidad para los 3 criterios
# ------------------------------------------------------------------------------
# Para cada criterio de 00c (sonda_minp, promedio, maxmean):
#   1. corre SPIA (mismo algoritmo validado) sobre el real y las 20 réplicas;
#   2. corre el 09 sobre esos resultados;
#   3. arma una tabla comparativa final.
#
# Se puede interrumpir y volver a lanzar: los CSV de SPIA que ya existen no se
# recalculan. Tiempo estimado: 3 criterios x 21 escenarios x 9 datasets.
#
# Salidas:
#   colapso/<criterio>/resultados/         CSV de SPIA (real y réplicas)
#   colapso/<criterio>/falsos_positivos/   salidas del 09
#   colapso/comparacion_colapso.csv        tabla por dataset y criterio
#   colapso/comparacion_colapso_global.csv totales por criterio
#   colapso/vias_reales_por_criterio.csv   vías significativas del real por criterio
# ==============================================================================

dir_scripts <- "I:/Tesis_reactome/reactome_tesis/4_3"   # funciones de SPIA y el 09
criterios   <- c("sonda_minp", "promedio", "maxmean")
dir_base    <- "colapso"
nB          <- 2000
alpha_DE    <- 0.05
min_rcond   <- 1e-3
dataset_excluido_global <- "GSE8762"   # se informa también el total sin este dataset

suppressPackageStartupMessages(library(graphite))
source(file.path(dir_scripts, "spia_reactome_funciones.R"))

reac <- readRDS("reactome_entrez.rds")
if (methods::is(reac, "PathwayList"))
  reac <- setNames(lapply(seq_along(reac), function(i) reac[[i]]), names(reac))
path.info <- armar_path_info(reac)
message("Vías con topología válida: ", length(path.info))

# ------------------------------------------------------------------------------
# 1. SPIA por criterio, escenario y dataset
# ------------------------------------------------------------------------------
for (cr in criterios) {
  dir_cr  <- file.path(dir_base, cr)
  dir_res <- file.path(dir_cr, "resultados"); dir.create(dir_res, recursive = TRUE, showWarnings = FALSE)
  f_rep <- sort(list.files(dir_cr, pattern = "^datasets_permutados_rep[0-9]+\\.rds$"))
  lotes <- c("datasets_reales_mismo_pipeline.rds", f_rep)
  message("\n=== ", cr, ": real + ", length(f_rep), " réplicas ===")

  t0 <- proc.time()[["elapsed"]]; hechos <- 0
  for (k in seq_along(lotes)) {
    es_real <- k == 1
    rep_id  <- if (es_real) "" else sub("^datasets_permutados_(rep[0-9]+)\\.rds$", "\\1", lotes[k])
    lote    <- readRDS(file.path(dir_cr, lotes[k]))
    for (j in seq_along(lote)) {
      gse <- names(lote)[j]
      out <- file.path(dir_res, paste0(if (es_real) "SPIA_Result_" else "SPIA_Resultpermutados_",
                                       gse, if (es_real) "" else paste0("_", rep_id), ".csv"))
      if (file.exists(out)) next                                  # ya calculado
      set.seed(12345 + 1000 * k + j)                              # reproducible aunque se reanude
      de <- preparar_DE(lote[[j]]$tt, alpha_DE)
      res <- SPIA_Reactome(de$DE, de$ALL, path.info, nB = nB, min_rcond = min_rcond)
      if (is.null(res))                                           # sin vías evaluables: archivo vacío
        res <- data.frame(Name = character(), pSize = numeric(), NDE = numeric(), pNDE = numeric(),
                          tA = numeric(), pPERT = numeric(), pG = numeric(), Status = character(),
                          pGFdr = numeric(), rcond = numeric())
      write.csv(res, out, row.names = FALSE)
      hechos <- hechos + 1
    }
    if (hechos > 0) {
      seg <- proc.time()[["elapsed"]] - t0
      message(sprintf("  %s %s listo (%.0f min acumulados)", cr,
                      if (es_real) "real" else rep_id, seg / 60))
    }
  }

  # 2. Especificidad con el 09 (en un entorno aparte, con las carpetas de este criterio)
  e <- new.env()
  e$.override_09 <- list(dir_resultados = dir_res, dir_salida = file.path(dir_cr, "falsos_positivos"))
  sys.source(file.path(dir_scripts, "09_falsos_positivos_permutacion.R"), envir = e)
}

# ------------------------------------------------------------------------------
# 3. Comparación entre criterios
# ------------------------------------------------------------------------------
diag <- read.csv(file.path(dir_base, "diagnostico_colapso.csv"), stringsAsFactors = FALSE)
comp <- do.call(rbind, lapply(criterios, function(cr) {
  r <- read.csv(file.path(dir_base, cr, "falsos_positivos", "resumen_especificidad.csv"),
                stringsAsFactors = FALSE)
  r <- r[r$metodo == "SPIA", ]
  d <- diag[diag$criterio == cr, ]
  data.frame(
    criterio = cr, dataset = r$dataset,
    DE_real = d$n_DE[d$replica == "real"][match(r$dataset, d$dataset[d$replica == "real"])],
    frac_DE_nulo = sapply(r$dataset, function(g) mean(d$frac_DE[d$replica != "real" & d$dataset == g])),
    sig_real = r$n_sig_real,
    FP_media = r$n_sig_perm_media, FP_mediana = r$n_sig_perm_mediana,
    prop_rep_con_FP = r$prop_perm_con_alguna_FP,
    FDR_empirico = r$FDR_empirico,
    frac_p_nominal_nulo = r$frac_p_nominal_perm)
}))
comp <- comp[order(comp$dataset, comp$criterio), ]
write.csv(comp, file.path(dir_base, "comparacion_colapso.csv"), row.names = FALSE)

global <- do.call(rbind, lapply(criterios, function(cr) {
  x <- comp[comp$criterio == cr, ]; y <- x[x$dataset != dataset_excluido_global, ]
  data.frame(criterio = cr,
             sig_real_total = sum(x$sig_real), FP_media_total = sum(x$FP_media),
             FDR_empirico_global = sum(x$FP_media) / max(sum(x$sig_real), 1),
             sig_real_sin_excluido = sum(y$sig_real), FP_media_sin_excluido = sum(y$FP_media),
             FDR_empirico_sin_excluido = sum(y$FP_media) / max(sum(y$sig_real), 1),
             frac_DE_nulo_media = mean(x$frac_DE_nulo))
}))
write.csv(global, file.path(dir_base, "comparacion_colapso_global.csv"), row.names = FALSE)

vias <- do.call(rbind, lapply(criterios, function(cr) {
  f <- list.files(file.path(dir_base, cr, "resultados"), pattern = "^SPIA_Result_.*\\.csv$", full.names = TRUE)
  do.call(rbind, lapply(f, function(x) {
    r <- read.csv(x, stringsAsFactors = FALSE); r <- r[!is.na(r$pGFdr) & r$pGFdr < 0.05, ]
    if (!nrow(r)) return(NULL)
    data.frame(criterio = cr, dataset = sub("^SPIA_Result_(.*)\\.csv$", "\\1", basename(x)),
               via = r$Name, pNDE = r$pNDE, pPERT = r$pPERT, pGFdr = r$pGFdr, Status = r$Status)
  }))
}))
write.csv(vias, file.path(dir_base, "vias_reales_por_criterio.csv"), row.names = FALSE)

message("\n==== Comparación global ====")
print(global, row.names = FALSE)
message("\n==== Por dataset ====")
print(comp, row.names = FALSE)
