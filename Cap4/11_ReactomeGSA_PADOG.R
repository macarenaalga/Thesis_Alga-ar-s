# ==============================================================================
# 11_ReactomeGSA_PADOG.R  -  ReactomeGSA (PADOG): escenario real + 20 permutados
# ------------------------------------------------------------------------------
# Mismo diseño que SPIA, para que la especificidad sea comparable:
#   - real      : expresión y grupos de 00a (datasets_preprocesados.rds)
#   - permutados: las MISMAS 20 permutaciones de etiquetas que SPIA
#                 (etiquetas_permutadas.csv, generado por 00b)
#   - después corre el 09 sobre los resultados (FDR empírico, etc.)
#
# PADOG trabaja con la matriz de expresión por muestra (no con una lista de genes
# DE), así que se usa expr_symbol de 00a: sondas promediadas por símbolo, un
# criterio que no depende de las etiquetas y es igual en real y permutado.
#
# El análisis corre en el servidor de Reactome: hace falta conexión a internet.
# Se puede interrumpir y relanzar: lo que ya está guardado no se repite.
#
# Salidas (carpeta padog/):
#   resultados/PADOG_Result_<GSE>.csv
#   resultados/PADOG_Resultpermutados_<GSE>_repXX.csv
#   crudos/<lote>.rds               objeto de resultado completo de ReactomeGSA
#   falsos_positivos/               salidas del 09
#   log_padog.csv                   estado de cada envío
# ==============================================================================

dir_scripts <- "I:/Tesis_reactome/reactome_tesis/5_R"   # donde están el 09 y utils_tiempos.R
dir_base    <- "padog"
n_perm      <- 20
alpha       <- 0.05
max_intentos <- 3          # reintentos por envío si falla el servidor
max_minutos  <- 40         # si un envío no termina en este tiempo, se abandona y se reenvía
envio_por_dataset <- TRUE  # TRUE = un envío por dataset (si uno se traba, se pierde menos)
correr_09   <- TRUE

suppressPackageStartupMessages({ library(ReactomeGSA); library(Biobase) })
usar_medir <- file.exists(file.path(dir_scripts, "utils_tiempos.R"))
if (usar_medir) { source(file.path(dir_scripts, "utils_tiempos.R")); script_name <- "11_ReactomeGSA_PADOG" }

dir_res  <- file.path(dir_base, "resultados")
dir_raw  <- file.path(dir_base, "crudos")
dir.create(dir_res, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_raw, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Datos: expresión por gen + grupos reales + etiquetas permutadas
# ------------------------------------------------------------------------------
datos <- readRDS("datasets_preprocesados.rds")
datos <- datos[!sapply(datos, is.null)]

expr <- lapply(datos, function(d) {
  m <- d$expr_symbol
  m <- m[rowSums(!is.finite(m)) == 0, , drop = FALSE]          # PADOG no admite NA
  m
})
grupos_reales <- lapply(datos, function(d) factor(as.character(d$groups), c("CTRL", "CASE")))

etiq <- read.csv("etiquetas_permutadas.csv", stringsAsFactors = FALSE)
reps <- sprintf("rep%02d", seq_len(n_perm))
grupos_perm <- lapply(reps, function(r) {
  lapply(setNames(names(expr), names(expr)), function(g) {
    e <- etiq[etiq$replica == r & etiq$dataset == g, ]
    gp <- e$permutada[match(colnames(expr[[g]]), e$muestra)]
    if (anyNA(gp)) stop(g, " ", r, ": las muestras no coinciden con etiquetas_permutadas.csv")
    factor(gp, levels = c("CTRL", "CASE"))
  })
})
names(grupos_perm) <- reps

# Lotes: "real" + "rep01".."rep20"; cada uno = lista dataset -> grupos
lotes <- c(list(real = grupos_reales), grupos_perm)

archivo_salida <- function(lote, g)
  file.path(dir_res, if (lote == "real") paste0("PADOG_Result_", g, ".csv")
                     else paste0("PADOG_Resultpermutados_", g, "_", lote, ".csv"))

# ------------------------------------------------------------------------------
# 2. Envío a ReactomeGSA y extracción de resultados
# ------------------------------------------------------------------------------
armar_eset <- function(g, grupos) {
  pd <- data.frame(grupo = as.character(grupos), row.names = colnames(expr[[g]]))
  ExpressionSet(assayData = expr[[g]], phenoData = AnnotatedDataFrame(pd))
}

enviar <- function(lote, gses) {
  req <- ReactomeAnalysisRequest(method = "PADOG")
  req <- set_parameters(request = req, create_reactome_visualization = FALSE)
  for (g in gses)
    req <- add_dataset(request = req, expression_values = armar_eset(g, lotes[[lote]][[g]]),
                       name = g, type = "microarray_norm", comparison_factor = "grupo",
                       comparison_group_1 = "CTRL", comparison_group_2 = "CASE")
  esperar_resultado(req)
}

# Envía y espera con límite de tiempo (perform_reactome_analysis espera indefinidamente)
esperar_resultado <- function(req) {
  id <- start_reactome_analysis(req)
  t0 <- Sys.time(); ultimo <- -1
  repeat {
    Sys.sleep(20)
    st <- tryCatch(get_reactome_analysis_status(id), error = function(e) NULL)
    estado <- if (is.null(st)) "desconocido" else tolower(as.character(st$status))
    avance <- if (!is.null(st$completed)) round(100 * as.numeric(st$completed)) else NA
    if (!identical(avance, ultimo)) { message("      estado: ", estado, " (", avance, " %)"); ultimo <- avance }
    if (estado == "complete") return(get_reactome_analysis_result(id))
    if (estado == "failed") stop("el servidor informó fallo: ", st$description)
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    if (mins > max_minutos) stop(sprintf("sin terminar después de %.0f min (id %s)", mins, id))
  }
}

# Tabla estándar a partir del resultado (los nombres de columna varían entre versiones)
extraer <- function(res, g) {
  df <- tryCatch(res@results[[g]]$pathways, error = function(e) NULL)
  if (is.null(df)) df <- tryCatch(get_result(res, type = "pathways", name = g), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) return(NULL)
  cn <- tolower(gsub("[^A-Za-z]", "", colnames(df)))
  col <- function(...) { i <- match(c(...), cn); i <- i[!is.na(i)]
                         if (length(i)) df[[i[1]]] else rep(NA, nrow(df)) }
  id <- if ("pathway" %in% cn) df[[match("pathway", cn)]] else rownames(df)
  out <- data.frame(ID = id, Name = col("name"),
                    PValue = as.numeric(col("pvalue", "pval", "p")),
                    FDR = as.numeric(col("fdr", "padj", "adjpval")),
                    Direction = col("direction"),
                    NGenes = as.numeric(col("ngenes", "size")),
                    av_foldchange = as.numeric(col("avfoldchange")),
                    stringsAsFactors = FALSE)
  if (all(is.na(out$FDR)) && any(!is.na(out$PValue))) out$FDR <- p.adjust(out$PValue, "BH")
  out[order(out$PValue), ]
}

registro <- list()
log_estado <- function(lote, g, estado, n_sig = NA)
  registro[[length(registro) + 1]] <<- data.frame(lote = lote, dataset = g, estado = estado,
                                                  n_sig = n_sig, hora = format(Sys.time()))

procesar_lote <- function(lote) {
  pend <- names(lotes[[lote]])[!file.exists(sapply(names(lotes[[lote]]), archivo_salida, lote = lote))]
  if (!length(pend)) return(invisible(NULL))
  message("\n>>> ", lote, ": enviando ", length(pend), " dataset(s) a ReactomeGSA")

  res <- NULL
  if (!envio_por_dataset) {                          # todos los datasets en un solo envío
    for (k in seq_len(max_intentos)) {
      res <- tryCatch(enviar(lote, pend), error = function(e) { message("   intento ", k, ": ", e$message); NULL })
      if (!is.null(res)) break
      Sys.sleep(30 * k)
    }
    if (!is.null(res)) saveRDS(res, file.path(dir_raw, paste0(lote, ".rds")))
  }

  for (g in pend) {
    tab <- if (!is.null(res)) extraer(res, g) else NULL
    k <- 0
    while (is.null(tab) && k < max_intentos) {        # envío individual (con reintentos)
      k <- k + 1
      message("   ", g, " (intento ", k, ")")
      r1 <- tryCatch(enviar(lote, g), error = function(e) { message("   ", g, ": ", e$message); NULL })
      if (!is.null(r1)) { tab <- extraer(r1, g); saveRDS(r1, file.path(dir_raw, paste0(lote, "_", g, ".rds"))) }
      if (is.null(tab)) Sys.sleep(30 * k)
    }
    if (is.null(tab)) { log_estado(lote, g, "ERROR"); message("   ✘ ", g); next }
    write.csv(tab, archivo_salida(lote, g), row.names = FALSE)
    n_sig <- sum(tab$FDR < alpha, na.rm = TRUE)
    log_estado(lote, g, "OK", n_sig)
    message("   ✔ ", g, ": ", nrow(tab), " vías, ", n_sig, " con FDR < ", alpha)
  }
}

correr_todo <- function() for (lote in names(lotes)) procesar_lote(lote)
if (usar_medir) medir("analisis_ReactomeGSA_PADOG", { correr_todo(); invisible(TRUE) }) else correr_todo()

if (length(registro)) {
  log_file <- file.path(dir_base, "log_padog.csv")
  reg <- do.call(rbind, registro)
  if (file.exists(log_file)) reg <- rbind(read.csv(log_file, stringsAsFactors = FALSE), reg)
  write.csv(reg, log_file, row.names = FALSE)
  if (any(reg$estado == "ERROR"))
    message("\n⚠ Hubo envíos con error (ver ", log_file, "). Volver a correr el script para reintentarlos.")
}

# ------------------------------------------------------------------------------
# 3. Especificidad con el 09 (mismas métricas que SPIA)
# ------------------------------------------------------------------------------
faltan <- sum(!file.exists(unlist(lapply(names(lotes), function(l)
  sapply(names(lotes[[l]]), archivo_salida, lote = l)))))
if (correr_09 && faltan == 0) {
  e <- new.env()
  e$.override_09 <- list(dir_resultados = dir_res, dir_salida = file.path(dir_base, "falsos_positivos"))
  sys.source(file.path(dir_scripts, "09_falsos_positivos_permutacion.R"), envir = e)
} else if (faltan > 0) {
  message("\nFaltan ", faltan, " resultados: el 09 se corre cuando estén todos (relanzar el script).")
}
