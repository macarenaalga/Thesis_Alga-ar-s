# =============================================================================
# 09_falsos_positivos_permutacion.R
# -----------------------------------------------------------------------------
# Especificidad (escenario nulo) — Capítulo IV, §4.4.4
#
# Compara las vías significativas de cada método sobre el dataset REAL y sobre
# el dataset con etiquetas PERMUTADAS (biología rota). Bajo el nulo global
# toda vía significativa en el permutado es un falso positivo.
#
# Convención de nombres (en `dir_resultados`):
#   SPIA_Result_<GSE>.csv              SPIA_Resultpermutados_<GSE>.csv
#   PADOG_Result_<GSE>.csv             PADOG_Resultpermutados_<GSE>_repXX.csv  (ReactomeGSA)
#   CePa_Result_<GSE>.rds              CePa_Resultpermutados_<GSE>.rds
#   GANPA_<GSE>_MeanAbs_OrigW.csv      GANPA_<GSE>_MeanAbs_OrigWpermutados.csv  (opcional)
# Si hay varias permutaciones, basta con que compartan el prefijo, p. ej.
#   SPIA_Resultpermutados_GSE15568_rep01.csv, ..._rep02.csv  -> se promedian.
#
# Salidas (en `dir_salida`):
#   resumen_especificidad.csv   una fila por dataset x método (x centralidad CePa)
#   detalle_por_permutacion.csv una fila por dataset x método x permutación
#   vias_clasificadas_<GSE>.csv cada vía: robusta / artefacto / solo_permutado
#   graficos_<GSE>.pdf          barras, histogramas de p y QQ contra uniforme
#
# Solo usa R base (no requiere instalar paquetes). No hace falta CePa cargado:
# el .rds se lee como lista.
# =============================================================================

# ----------------------------- CONFIGURACIÓN ---------------------------------
dir_resultados <- "resultados"          # donde están los CSV / RDS
dir_salida     <- "falsos_positivos"
datasets       <- NULL                  # NULL = autodetectar a partir de los <METODO>_Result_*.csv
alpha          <- 0.05                  # umbral para FDR y para p nominal

# Centralidades de CePa a evaluar (las 6 por defecto de cepa.all)
cepa_centralidades <- c("equal.weight", "in.degree", "out.degree",
                        "betweenness", "in.reach", "out.reach")

# Métodos y patrones de archivo. {GSE} se reemplaza por el ID del dataset.
metodos <- list(
  SPIA = list(real = "SPIA_Result_{GSE}.csv",
              perm = "SPIA_Resultpermutados_{GSE}*.csv",
              lector = "leer_spia"),
  CePa = list(real = "CePa_Result_{GSE}.rds",
              perm = "CePa_Resultpermutados_{GSE}*.rds",
              lector = "leer_cepa"),
  PADOG = list(real = "PADOG_Result_{GSE}.csv",
               perm = "PADOG_Resultpermutados_{GSE}*.csv",
               lector = "leer_padog"),
  GANPA = list(real = "GANPA_{GSE}_MeanAbs_OrigW.csv",
               perm = "GANPA_{GSE}_MeanAbs_OrigWpermutados*.csv",
               lector = "leer_ganpa")
)
# Si otro script (p. ej. 01c) define .override_09, sus valores reemplazan a los de arriba
if (exists(".override_09", inherits = FALSE))
  for (nm in names(.override_09)) assign(nm, .override_09[[nm]])
# -----------------------------------------------------------------------------

dir.create(dir_salida, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. LECTORES -> formato estándar
#    data.frame(via, p, fdr, size, + columnas de diagnóstico)
#    Para CePa se devuelve una LISTA de data.frames (uno por centralidad).
# =============================================================================

leer_spia <- function(archivo) {
  d <- read.csv(archivo, check.names = FALSE, stringsAsFactors = FALSE)
  data.frame(via   = d$Name,
             p     = d$pG,
             fdr   = d$pGFdr,           # BH que calcula SPIA sobre las vías reportadas
             size  = d$pSize,
             n_de  = d$NDE,
             pNDE  = d$pNDE,
             pPERT = d$pPERT,
             tA    = d$tA,
             stringsAsFactors = FALSE)
}

leer_cepa <- function(archivo) {
  x <- readRDS(archivo)
  x <- x[!vapply(x, is.null, logical(1))]
  vias <- names(x)
  saca <- function(campo, cen) vapply(x, function(v) {
    r <- tryCatch(v[[cen]][[campo]], error = function(e) NULL)
    if (is.null(r) || length(r) == 0) NA_real_ else as.numeric(r[1])
  }, numeric(1))
  n_iter <- length(x[[1]][[1]]$score.random)   # p mínima posible = 1/(n_iter+1)
  out <- lapply(cepa_centralidades, function(cen) {
    p <- saca("p.value", cen)
    cnt <- t(vapply(x, function(v) {
      r <- tryCatch(v[[cen]]$count, error = function(e) NULL)
      if (is.null(r)) rep(NA_real_, 4) else as.numeric(r[c("n.dif.gene", "n.gene", "n.dif.node", "n.node")])
    }, numeric(4)))
    data.frame(via = vias, p = p,
               fdr = p.adjust(p, "BH"),  # CePa no ajusta: BH por centralidad
               size = cnt[, 2], n_de = cnt[, 1], n_nodos = cnt[, 4],
               stringsAsFactors = FALSE)
  })
  names(out) <- cepa_centralidades

  # Combinación de las 6 centralidades: min(p) con Bonferroni (x6) y luego BH.
  # (Usar "significativa en cualquier centralidad" SIN corregir infla los FP.)
  pm <- sapply(out, `[[`, "p")
  p_comb <- pmin(1, apply(pm, 1, min, na.rm = TRUE) * ncol(pm))
  out[["min6_Bonf"]] <- data.frame(via = vias, p = p_comb, fdr = p.adjust(p_comb, "BH"),
                                   size = out[[1]]$size, n_de = out[[1]]$n_de,
                                   n_nodos = out[[1]]$n_nodos, stringsAsFactors = FALSE)
  attr(out, "n_iter") <- n_iter
  out
}

leer_padog <- function(archivo) {        # ReactomeGSA-PADOG (11_ReactomeGSA_PADOG.R)
  d <- read.csv(archivo, check.names = FALSE, stringsAsFactors = FALSE)
  data.frame(via = d$Name, p = d$PValue, fdr = d$FDR, size = d$NGenes,
             direction = d$Direction, stringsAsFactors = FALSE)
}

leer_ganpa <- function(archivo) {
  d <- read.csv(archivo, check.names = FALSE, stringsAsFactors = FALSE)
  names(d)[1] <- "via"
  data.frame(via = d$via, p = d$permP, fdr = d$permFDR, size = d$Size,
             randP = d$randP, randFDR = d$randFDR, stringsAsFactors = FALSE)
}

# Unifica: siempre devuelve lista nombrada de data.frames (sub-método -> df)
leer <- function(lector, archivo) {
  r <- get(lector)(archivo)
  if (is.data.frame(r)) list(`_` = r) else r
}

# =============================================================================
# 2. MÉTRICAS
# =============================================================================

sig <- function(d) d$via[!is.na(d$fdr) & d$fdr < alpha]

# Métricas de UNA permutación contra el real
comparar_una <- function(real, perm) {
  R <- sig(real); P <- sig(perm)
  comunes <- intersect(real$via, perm$via)
  rho <- if (length(comunes) > 5) suppressWarnings(cor(
    -log10(real$p[match(comunes, real$via)]),
    -log10(perm$p[match(comunes, perm$via)]),
    method = "spearman", use = "complete.obs")) else NA

  pp <- perm$p[!is.na(perm$p)]
  ks <- if (length(pp) > 10) suppressWarnings(ks.test(pp, "punif")$p.value) else NA

  # Sesgo por tamaño: ¿los FP son vías grandes?
  s_sig <- perm$size[perm$via %in% P]; s_no <- perm$size[!perm$via %in% P]
  p_tam <- if (length(s_sig) >= 3 && length(s_no) >= 3)
    suppressWarnings(wilcox.test(s_sig, s_no)$p.value) else NA

  data.frame(
    n_eval_perm         = nrow(perm),
    n_sig_perm          = length(P),                       # falsos positivos (FDR<alpha)
    tasa_FP_fdr         = length(P) / nrow(perm),
    alguna_FP           = length(P) > 0,                   # bajo nulo global, esperado P<=alpha
    frac_p_nominal_perm = mean(pp < alpha),                # esperado ~ alpha si está calibrado
    frac_p_en_piso_perm = mean(pp <= min(pp) + 1e-12),     # p saturada en el mínimo posible
    KS_uniforme_p       = ks,                              # p chico = p del permutado NO uniforme
    n_sig_ambos         = length(intersect(R, P)),
    jaccard             = if (length(union(R, P))) length(intersect(R, P)) / length(union(R, P)) else NA,
    frac_real_en_perm   = if (length(R)) length(intersect(R, P)) / length(R) else NA,
    spearman_real_perm  = rho,                             # alto = ranking dictado por la vía, no por las etiquetas
    tam_mediano_FP      = if (length(s_sig)) median(s_sig, na.rm = TRUE) else NA,
    tam_mediano_noFP    = if (length(s_no))  median(s_no,  na.rm = TRUE) else NA,
    wilcox_tamano_p     = p_tam
  )
}

# Diagnóstico específico de SPIA: ¿qué evidencia sostiene a las significativas?
diag_spia <- function(d) {
  S <- d[!is.na(d$fdr) & d$fdr < alpha, ]
  piso <- if ("pPERT" %in% names(d) && any(!is.na(d$pPERT))) min(d$pPERT, na.rm = TRUE) else NA
  # Siempre devuelve UNA fila: con 0 significativas los conteos son 0 (antes
  # devolvía NULL y cbind() fallaba justo en el mejor caso: permutado sin FP).
  data.frame(
    SPIA_pPERT_piso            = piso,
    SPIA_sig_con_pNDE_lt_alpha = sum(S$pNDE < alpha),
    SPIA_sig_con_pPERT_lt_alpha= sum(S$pPERT < alpha),
    SPIA_sig_con_pPERT_en_piso = sum(S$pPERT <= piso + 1e-12),
    SPIA_sig_solo_por_pPERT    = sum(S$pNDE >= alpha & S$pPERT < alpha)
  )
}

# =============================================================================
# 3. BUCLE PRINCIPAL
# =============================================================================

buscar <- function(patron, gse) {
  pat <- gsub("{GSE}", gse, patron, fixed = TRUE)
  rx  <- glob2rx(pat)
  sort(list.files(dir_resultados, pattern = rx, full.names = TRUE))
}

if (is.null(datasets)) {
  f <- list.files(dir_resultados, pattern = "^(SPIA|PADOG|CePa)_Result_.*\\.(csv|rds)$")
  datasets <- unique(sub("^(SPIA|PADOG|CePa)_Result_(.*)\\.(csv|rds)$", "\\2", f))
}
if (!length(datasets))
  stop("No hay archivos <METODO>_Result_<GSE> en '", normalizePath(dir_resultados, mustWork = FALSE),
       "' (directorio de trabajo: ", getwd(), "). Revisar dir_resultados.", call. = FALSE)

resumen <- list(); detalle <- list()

for (gse in datasets) {
  message("\n=== ", gse, " ===")
  clasif <- list(); para_graficos <- list()

  for (m in names(metodos)) {
    cfg <- metodos[[m]]
    f_real <- buscar(cfg$real, gse)
    f_perm <- setdiff(buscar(cfg$perm, gse), f_real)
    if (!length(f_real)) { message("  ", m, ": sin archivo real, se omite"); next }
    if (!length(f_perm)) { message("  ", m, ": sin permutados, se omite");   next }
    message("  ", m, ": 1 real + ", length(f_perm), " permutación(es)")

    real_l <- leer(cfg$lector, f_real[1])
    perm_ll <- lapply(f_perm, function(f) leer(cfg$lector, f))

    for (sub in names(real_l)) {
      etiqueta <- if (sub == "_") m else paste0(m, "_", sub)
      real  <- real_l[[sub]]
      perms <- lapply(perm_ll, `[[`, sub)

      # --- detalle por permutación
      det <- do.call(rbind, lapply(seq_along(perms), function(i)
        cbind(dataset = gse, metodo = etiqueta, permutacion = basename(f_perm[i]),
              comparar_una(real, perms[[i]]))))
      detalle[[length(detalle) + 1]] <- det

      # --- resumen (promedio sobre permutaciones)
      R <- sig(real)
      n_fp <- det$n_sig_perm
      fila <- data.frame(
        dataset = gse, metodo = etiqueta, n_permutaciones = length(perms),
        n_eval_real = nrow(real),
        n_sig_real  = length(R),
        n_sig_perm_media = mean(n_fp), n_sig_perm_mediana = median(n_fp),
        n_sig_perm_sd = if (length(n_fp) > 1) sd(n_fp) else NA,
        n_sig_perm_max   = max(n_fp),
        tasa_FP_fdr_media = mean(det$tasa_FP_fdr),
        prop_perm_con_alguna_FP = mean(det$alguna_FP),
        frac_p_nominal_perm = mean(det$frac_p_nominal_perm),
        # FDR empírico (estilo SAM): FP esperados / descubrimientos reales
        FDR_empirico = if (length(R)) min(1, mean(n_fp) / length(R)) else NA,
        senal_ruido  = length(R) / max(mean(n_fp), 1),
        jaccard_medio = mean(det$jaccard, na.rm = TRUE),
        frac_real_en_perm = mean(det$frac_real_en_perm, na.rm = TRUE),
        spearman_real_perm = mean(det$spearman_real_perm, na.rm = TRUE),
        frac_p_en_piso_perm = mean(det$frac_p_en_piso_perm),
        KS_uniforme_p_mediana = median(det$KS_uniforme_p, na.rm = TRUE),
        tam_mediano_FP = median(det$tam_mediano_FP, na.rm = TRUE),
        tam_mediano_noFP = median(det$tam_mediano_noFP, na.rm = TRUE),
        stringsAsFactors = FALSE)
      if (m == "SPIA") {
        dr <- diag_spia(real)
        dp <- as.data.frame(as.list(colMeans(do.call(rbind, lapply(perms, diag_spia)), na.rm = TRUE)))  # media de las réplicas
        if (!is.null(dr)) names(dr) <- paste0(names(dr), "_real")
        if (!is.null(dp)) names(dp) <- paste0(names(dp), "_perm")
        fila <- cbind(fila, dr, dp)
      }
      if (m == "CePa") fila$CePa_p_minima <- 1 / (attr(real_l, "n_iter") + 1)
      resumen[[length(resumen) + 1]] <- fila

      # --- clasificación vía por vía
      frec <- table(unlist(lapply(perms, sig)))
      todas <- union(real$via, unlist(lapply(perms, `[[`, "via")))
      f_perm_v <- as.numeric(frec[todas]); f_perm_v[is.na(f_perm_v)] <- 0
      sr <- todas %in% R
      clasif[[etiqueta]] <- data.frame(
        metodo = etiqueta, via = todas,
        p_real   = real$p[match(todas, real$via)],
        fdr_real = real$fdr[match(todas, real$via)],
        size     = real$size[match(todas, real$via)],
        sig_real = sr,
        veces_sig_perm = f_perm_v,
        frac_sig_perm  = f_perm_v / length(perms),
        clase = ifelse(sr & f_perm_v == 0, "robusta",
                ifelse(sr & f_perm_v > 0, "artefacto_posible",
                ifelse(!sr & f_perm_v > 0, "solo_permutado", "no_significativa"))),
        stringsAsFactors = FALSE)
      para_graficos[[etiqueta]] <- list(real = real, perm = perms[[1]],
                                        n_real = length(R), n_perm = mean(n_fp))
    }
  }

  if (length(clasif)) {
    cl <- do.call(rbind, clasif)
    cl <- cl[cl$clase != "no_significativa", ]
    cl <- cl[order(cl$metodo, cl$clase, cl$fdr_real), ]
    write.csv(cl, file.path(dir_salida, paste0("vias_clasificadas_", gse, ".csv")), row.names = FALSE)
  }

  # ---------------------------- GRÁFICOS ------------------------------------
  if (length(para_graficos)) {
    pdf(file.path(dir_salida, paste0("graficos_", gse, ".pdf")), width = 11, height = 7)
    # (a) Barras: significativas real vs permutado
    mat <- rbind(Real = sapply(para_graficos, `[[`, "n_real"),
                 Permutado = sapply(para_graficos, `[[`, "n_perm"))
    op <- par(mar = c(10, 5, 4, 2))
    barplot(mat, beside = TRUE, las = 2, col = c("steelblue", "firebrick"),
            ylab = paste0("Vías con FDR < ", alpha),
            main = paste0(gse, ": vías significativas, real vs etiquetas permutadas"),
            legend.text = TRUE, args.legend = list(x = "topright", bty = "n"))
    par(op)
    # (b) Histogramas de p y (c) QQ contra uniforme, por método
    for (et in names(para_graficos)) {
      g <- para_graficos[[et]]
      pr <- as.numeric(g$real$p); pp <- sort(as.numeric(g$perm$p)[!is.na(g$perm$p)]); n <- length(pp)
      if (sum(!is.na(pr)) < 2 || n < 2) next              # nada que graficar
      par(mfrow = c(1, 3))
      hist(pr, breaks = 40, col = "steelblue", main = paste(et, "- real"), xlab = "p")
      hist(pp, breaks = 40, col = "firebrick", main = paste(et, "- permutado"), xlab = "p")
      plot(-log10(ppoints(n)), -log10(pp), pch = 16, cex = .5, col = "firebrick",
           xlab = "-log10 p esperada (uniforme)", ylab = "-log10 p observada",
           main = paste(et, "- QQ permutado"))
      abline(0, 1, lty = 2)
    }
    dev.off()
  }
}

res <- do.call(rbind, lapply(resumen, function(x) { x[setdiff(unique(unlist(lapply(resumen, names))), names(x))] <- NA; x }))
res <- res[, unique(unlist(lapply(resumen, names)))]
write.csv(res, file.path(dir_salida, "resumen_especificidad.csv"), row.names = FALSE)
write.csv(do.call(rbind, detalle), file.path(dir_salida, "detalle_por_permutacion.csv"), row.names = FALSE)

message("\nListo. Resumen:")
print(res[, c("dataset", "metodo", "n_sig_real", "n_sig_perm_media", "n_sig_perm_mediana",
              "FDR_empirico", "frac_p_nominal_perm", "frac_real_en_perm")], row.names = FALSE)
