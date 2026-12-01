# ==============================================================================
# 01_SPIA.R  -  SPIA sobre Reactome (reutiliza lo preparado en 00a / 00b)
# ------------------------------------------------------------------------------
# VERSIÓN CORREGIDA. Cambios respecto de la anterior (fiel a Tarca et al. 2009
# y al código del paquete SPIA):
#   1. El tA observado usa SOLO los logFC de los genes DE (resto = 0), igual
#      que el bootstrap. Antes usaba el logFC de TODOS los genes de la vía.
#   2. El bootstrap muestrea logFC del vector DE (no de todos los genes).
#   3. Orientación de la matriz: [destino, origen] (j upstream actúa sobre i),
#      de modo que colSums(con) = nº de genes downstream (denominador de SPIA).
#   4. Conectividad como SPIA original: solo cuentan relaciones con beta != 0
#      (con = sum |sign(beta)|); aristas no dirigidas en ambos sentidos.
#   5. Probes duplicadas colapsadas a una por Entrez (la de menor p).
#   6. Piso de pPERT = 1/(nB*100) y caso ob == 0 como en SPIA original.
#   7. Bootstrap vectorizado (una multiplicación de matrices por vía).
# Un mismo script corre el escenario real y el permutado (parámetro `modo`).
# ==============================================================================

modo <- "real"          # "real" o "permutado"
nB   <- 2000
alpha_DE <- 0.05        # criterio de gen DE (p nominal de limma)

set.seed(12345)
source("I:/Tesis_reactome/reactome_tesis/2_R/utils_tiempos.R")
script_name <- if (modo == "real") "01_SPIA" else "01_SPIApermutado"

datasets <- readRDS(if (modo == "real") "datasets_preprocesados.rds" else "datasets_permutados.rds")
reac     <- readRDS("reactome_entrez.rds")
sufijo   <- if (modo == "real") "SPIA_Result_" else "SPIA_Resultpermutados_"

if (methods::is(reac, "PathwayList")) {
  reac <- setNames(lapply(seq_along(reac), function(i) reac[[i]]), names(reac))
}

# ------------------------------------------------------------------------------
# Entrada por dataset (EntrezID, una fila por gen)
#   ALL = universo de genes medidos
#   DE  = logFC de los genes DE (P.Value < alpha_DE)
# ------------------------------------------------------------------------------
processed_data <- lapply(datasets, function(d) {
  if (is.null(d)) return(NULL)
  tt <- d$tt[!is.na(d$tt$ENTREZID) & d$tt$ENTREZID != "" &
               is.finite(d$tt$logFC) & is.finite(d$tt$P.Value), ]
  tt$ENTREZID <- as.character(tt$ENTREZID)
  tt <- tt[order(tt$P.Value), ]
  tt <- tt[!duplicated(tt$ENTREZID), ]            # una probe por gen (menor p)
  sig <- tt$P.Value < alpha_DE
  list(ALL = tt$ENTREZID,
       DE  = setNames(as.numeric(tt$logFC[sig]), tt$ENTREZID[sig]))
})
processed_data <- processed_data[!sapply(processed_data, is.null)]
for (g in names(processed_data))
  message(g, ": ", length(processed_data[[g]]$DE), " genes DE de ",
          length(processed_data[[g]]$ALL))

beta_reactome <- c(
  "Control(Out: INHIBITION of BiochemicalReaction)" = -1, "Binding" = 0,
  "Control(In: INHIBITION of BiochemicalReaction)"   = -1,
  "Control(Out: ACTIVATION of BiochemicalReaction)"  =  1,
  "Control(In: ACTIVATION of BiochemicalReaction)"   =  1,
  "Process(BiochemicalReaction)"                     =  0, "Control(indirect)" = 1,
  "Control(Out: ACTIVATION of TemplateReaction)"     =  1,
  "Control(In: ACTIVATION of Degradation)"           =  1,
  "Control(In: INHIBITION of Degradation)"           = -1
)

# ------------------------------------------------------------------------------
# BLOQUE 1 - Topología por vía
#   s[i, j]   = suma de beta de las relaciones j -> i  (i = destino, j = origen)
#   con[i, j] = nº de relaciones CON SIGNO j -> i (beta != 0, como SPIA)
# ------------------------------------------------------------------------------
path.info <- medir("armado_grafos", {
  pl <- lapply(reac, function(p) {
    nodos <- unique(gsub("^.*:", "", nodes(p)))
    sz <- length(nodos)
    if (sz < 2) return(NULL)
    ar <- edges(p)
    if (is.null(ar) || nrow(ar) == 0) return(NULL)
    ar$src  <- gsub("^.*:", "", ar$src)
    ar$dest <- gsub("^.*:", "", ar$dest)
    ar <- ar[ar$src %in% nodos & ar$dest %in% nodos & ar$type %in% names(beta_reactome), ]
    if (nrow(ar) == 0) return(NULL)
    # Aristas no dirigidas: se agregan en ambos sentidos
    if ("direction" %in% names(ar)) {
      und <- ar[ar$direction == "undirected", ]
      if (nrow(und)) {
        inv <- und; inv$src <- und$dest; inv$dest <- und$src
        ar <- rbind(ar, inv)
      }
    }
    s_mat   <- matrix(0, sz, sz, dimnames = list(nodos, nodos))
    con_mat <- matrix(0, sz, sz, dimnames = list(nodos, nodos))
    for (i in seq_len(nrow(ar))) {
      o <- ar$src[i]; d <- ar$dest[i]
      s_mat[d, o]   <- s_mat[d, o]   + beta_reactome[[ar$type[i]]]
      con_mat[d, o] <- con_mat[d, o] + abs(sign(beta_reactome[[ar$type[i]]]))
    }
    if (sum(abs(s_mat)) == 0) return(NULL)        # sin relaciones con signo
    list(title = p@title, nodos = nodos, s = s_mat, con = con_mat)
  })
  pl[!sapply(pl, is.null)]
})
message("Vías con topología válida: ", length(path.info))

# ------------------------------------------------------------------------------
# SPIA (Tarca et al. 2009)
#   PF = solve(I - B) * DE ;  tA = sum(PF - DE)  con DE = logFC solo de genes DE
# ------------------------------------------------------------------------------
SPIA_Reactome <- function(de, all, path_info, nB = 2000) {
  results <- vector("list", length(path_info))
  n_descartadas <- 0                               # vías con valores no finitos
  for (i in seq_along(path_info)) {
    path  <- path_info[[i]]
    nodos <- path$nodos; sz <- length(nodos)
    
    z <- colSums(path$con); z[z == 0] <- 1       # nº de downstream de cada origen
    M <- path$s / matrix(z, sz, sz, byrow = TRUE)
    diag(M) <- diag(M) - 1
    
    X <- de[nodos]
    noMy <- sum(!is.na(X))
    X[is.na(X)] <- 0
    ok <- nodos %in% all
    pSize <- sum(ok)
    if (noMy == 0 || sum(ok) < noMy) next
    detM <- det(M)
    if (!is.finite(detM) || abs(detM) <= 1e-07) next
    invM <- try(solve(M), silent = TRUE)
    if (inherits(invM, "try-error") || any(!is.finite(invM))) {
      n_descartadas <- n_descartadas + 1; next
    }
    
    tAraw <- sum(invM %*% -X - X)
    if (!is.finite(tAraw)) { n_descartadas <- n_descartadas + 1; next }
    pNDE  <- phyper(noMy - 1, pSize, length(all) - pSize, length(de), lower.tail = FALSE)
    
    # Bootstrap vectorizado: nB vectores con noMy logFC DE en posiciones al azar
    idx_ok <- which(ok)
    Xn <- matrix(0, sz, nB)
    for (k in seq_len(nB)) {
      Xn[idx_ok[sample.int(length(idx_ok), noMy)], k] <- sample(de, noMy)
    }
    pf <- colSums(invM %*% -Xn - Xn)
    pf <- pf[is.finite(pf)]
    if (length(pf) < nB / 2) { n_descartadas <- n_descartadas + 1; next }
    
    mnn <- median(pf); pfc <- pf - mnn; ob <- tAraw - mnn
    nB_ef <- length(pf)                            # réplicas válidas
    if (ob > 0) {
      pPERT <- sum(pfc >= ob) / nB_ef * 2
    } else if (ob < 0) {
      pPERT <- sum(pfc <= ob) / nB_ef * 2
    } else {
      pPERT <- if (all(pfc == 0)) NA else 1
    }
    if (!is.na(pPERT)) {
      if (pPERT <= 0) pPERT <- 1 / nB_ef / 100
      if (pPERT > 1)  pPERT <- 1
    }
    if (is.na(pPERT)) {
      pG <- pNDE                                   # sin información de perturbación
    } else {
      k <- max(pPERT * pNDE, .Machine$double.xmin)
      pG <- k - k * log(k)                         # combinación de Fisher (SPIA)
    }
    results[[i]] <- data.frame(Name = path$title, pSize = pSize, NDE = noMy,
                               pNDE = pNDE, tA = ob, pPERT = pPERT, pG = pG,
                               Status = ifelse(ob > 0, "Activated", "Inhibited"))
  }
  if (n_descartadas > 0)
    message("   ", n_descartadas, " vías descartadas por valores no finitos (matriz mal condicionada)")
  res <- do.call(rbind, results)
  if (is.null(res) || !nrow(res)) return(NULL)
  res$pGFdr <- p.adjust(res$pG, "fdr")
  res[order(res$pG), ]
}

# ------------------------------------------------------------------------------
# BLOQUE 2 - Análisis por dataset
# ------------------------------------------------------------------------------
medir(paste0("analisis_SPIA_", modo), {
  for (gse in names(processed_data)) {
    message(">>> SPIA (", modo, "): ", gse)
    d <- processed_data[[gse]]
    res <- SPIA_Reactome(d$DE, d$ALL, path.info, nB = nB)
    if (!is.null(res)) write.csv(res, paste0(sufijo, gse, ".csv"), row.names = FALSE)
  }
  invisible(TRUE)
})

message("SPIA (", modo, ") completo.")