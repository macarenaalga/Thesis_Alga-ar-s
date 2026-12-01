# ==============================================================================
# spia_reactome_funciones.R  -  Funciones compartidas de SPIA sobre Reactome
# ------------------------------------------------------------------------------
# Lo usan 01_SPIA.R (análisis) y 01b_validacion_SPIA.R (validación), así ambos
# ejecutan EXACTAMENTE el mismo código.
#
# Decisiones metodológicas (para Métodos):
#   1. Vocabulario de aristas: tabla de graphite (Sales et al. 2012) que traduce
#      cada tipo de relación de Reactome al vocabulario de relaciones de SPIA.
#   2. Pesos: vector beta ORIGINAL de SPIA (Tarca et al. 2009):
#      activación/expresión = +1, inhibición/represión = -1, resto = 0.
#   3. Orientación: matriz [destino, origen], la misma convención que usa SPIA
#      para KEGG (makeSPIAdata). graphite::prepareSPIA arma [origen, destino],
#      lo que invierte el sentido de la propagación.
#   4. Filtros: mismas reglas que graphite (>= 5 aristas por vía, solo proteínas)
#      y que spia() (|det(M)| > 1e-7; vías sin relaciones con signo se excluyen).
#   5. Diagnóstico numérico: se informa rcond(M) de cada vía; opcionalmente se
#      excluyen matrices mal condicionadas (min_rcond).
# ==============================================================================

# Relaciones de SPIA y sus pesos beta por defecto (copiados de SPIA::spia)
spia_rel <- c("activation", "compound", "binding/association", "expression",
              "inhibition", "activation_phosphorylation", "phosphorylation",
              "inhibition_phosphorylation", "inhibition_dephosphorylation",
              "dissociation", "dephosphorylation", "activation_dephosphorylation",
              "state change", "activation_indirect effect", "inhibition_ubiquination",
              "ubiquination", "expression_indirect effect", "inhibition_indirect effect",
              "repression", "dissociation_phosphorylation",
              "indirect effect_phosphorylation", "activation_binding/association",
              "indirect effect", "activation_compound", "activation_ubiquination")
spia_beta <- setNames(c(1,0,0,1,-1,1,0,-1,-1,0,0,1,0,1,-1,0,1,-1,-1,0,0,1,0,1,1),
                      spia_rel)

# Traducción Reactome -> SPIA. Se toma de la versión instalada de graphite; si no
# está disponible, se usa esta copia (graphite 1.59, R/tables.R).
mapa_tipos_graphite <- function() {
  ei <- tryCatch(get("edgeInfo", envir = asNamespace("graphite")), error = function(e) NULL)
  if (!is.null(ei)) return(setNames(as.character(ei$spiaType), as.character(ei$type)))
  m <- matrix(c(
    "Binding", "binding/association",
    "Control(In)", "indirect effect",
    "Control(In: ACTIVATION of BiochemicalReaction)", "activation",
    "Control(In: ACTIVATION of ComplexAssembly)", "activation",
    "Control(In: ACTIVATION of Degradation)", "activation",
    "Control(In: ACTIVATION of Transport)", "activation",
    "Control(In: INHIBITION of BiochemicalReaction)", "inhibition",
    "Control(In: INHIBITION of ComplexAssembly)", "inhibition",
    "Control(In: INHIBITION of Degradation)", "inhibition",
    "Control(In: INHIBITION of Transport)", "inhibition",
    "Control(In: INHIBITION-COMPETITIVE of BiochemicalReaction)", "inhibition",
    "Control(In: unknown of BiochemicalReaction)", "indirect effect",
    "Control(In: unknown of Process)", "indirect effect",
    "Control(In: unknown of Transport)", "activation",
    "Control(Out)", "indirect effect",
    "Control(Out: ACTIVATION of ACTIVATION)", "activation",
    "Control(Out: ACTIVATION of BiochemicalReaction)", "activation",
    "Control(Out: ACTIVATION of ComplexAssembly)", "activation",
    "Control(Out: ACTIVATION of Process)", "activation",
    "Control(Out: ACTIVATION of TemplateReaction)", "activation",
    "Control(Out: ACTIVATION of Transport)", "activation",
    "Control(Out: ACTIVATION-ALLOSTERIC of ACTIVATION)", "activation",
    "Control(Out: INHIBITION of ACTIVATION)", "inhibition",
    "Control(Out: INHIBITION of BiochemicalReaction)", "inhibition",
    "Control(Out: INHIBITION of ComplexAssembly)", "inhibition",
    "Control(Out: INHIBITION of Process)", "inhibition",
    "Control(Out: INHIBITION of TemplateReaction)", "inhibition",
    "Control(Out: INHIBITION of Transport)", "inhibition",
    "Control(Out: INHIBITION-COMPETITIVE of ACTIVATION)", "inhibition",
    "Control(Out: INHIBITION-COMPETITIVE of BiochemicalReaction)", "inhibition",
    "Control(Out: INHIBITION-NONCOMPETITIVE of ACTIVATION)", "inhibition",
    "Control(Out: INHIBITION-OTHER of ACTIVATION)", "inhibition",
    "Control(Out: unknown of BiochemicalReaction)", "indirect effect",
    "Control(Out: unknown of Process)", "indirect effect",
    "Control(Out: unknown of Transport)", "indirect effect",
    "Control(indirect)", "indirect effect",
    "Process", "activation",
    "Process(BiochemicalReaction)", "activation",
    "Process(activation)", "activation",
    "Process(binding/association)", "binding/association",
    "Process(demethylation)", "state change",
    "Process(dephosphorylation)", "dephosphorylation",
    "Process(dissociation)", "dissociation",
    "Process(expression)", "expression",
    "Process(glycosylation)", "glycosylation",
    "Process(indirect effect)", "indirect effect",
    "Process(indirect)", "indirect effect",
    "Process(inhibition)", "inhibition",
    "Process(methylation)", "methylation",
    "Process(missing interaction)", "indirect effect",
    "Process(missing)", "indirect effect",
    "Process(phosphorylation)", "phosphorylation",
    "Process(repression)", "inhibition",
    "Process(state change)", "indirect effect",
    "Process(ubiquitination)", "ubiquitination"
  ), ncol = 2, byrow = TRUE)
  setNames(m[, 2], m[, 1])
}

# ------------------------------------------------------------------------------
# Topología de UNA vía a partir de su tabla de aristas (src, dest, type).
# Devuelve NULL si la vía no es utilizable.
#   s[i, j]   = suma de beta de las relaciones j -> i   (i destino, j origen)
#   con[i, j] = nº de relaciones CON SIGNO j -> i
# Cada relación de un mismo tipo cuenta una vez por par (como SPIA y graphite).
# ------------------------------------------------------------------------------
armar_via <- function(es, titulo, mapa, min_aristas = 5) {
  if (is.null(es) || nrow(es) == 0) return(NULL)
  es$src  <- sub("^.*:", "", as.character(es$src))
  es$dest <- sub("^.*:", "", as.character(es$dest))
  es$spia <- unname(mapa[as.character(es$type)])
  sin_mapa <- is.na(es$spia)
  if (any(sin_mapa))
    warning("'", titulo, "': tipos de arista sin traducción (se descartan): ",
            paste(unique(es$type[sin_mapa]), collapse = ", "), call. = FALSE)
  es <- es[!sin_mapa, , drop = FALSE]
  if (nrow(es) < min_aristas) return(NULL)                 # regla de graphite

  nodos <- union(unique(es$src), unique(es$dest))
  sz <- length(nodos)
  s <- con <- matrix(0, sz, sz, dimnames = list(nodos, nodos))
  for (r in intersect(unique(es$spia), spia_rel)) {       # tipos fuera de SPIA no suman
    sel <- es[es$spia == r, , drop = FALSE]
    Mr <- matrix(0, sz, sz)
    Mr[cbind(match(sel$dest, nodos), match(sel$src, nodos))] <- 1   # [destino, origen]
    s   <- s   + Mr * spia_beta[[r]]
    con <- con + Mr * abs(sign(spia_beta[[r]]))
  }
  z <- colSums(con); z[z == 0] <- 1
  if (sum(abs(s / matrix(z, sz, sz, byrow = TRUE))) == 0) return(NULL)  # como spia()
  list(title = titulo, nodos = nodos, s = s, con = con)
}

# Todas las vías de una lista de graphite (Pathway S4)
armar_path_info <- function(reac, min_aristas = 5) {
  mapa <- mapa_tipos_graphite()
  pl <- lapply(reac, function(p) {
    es <- tryCatch(graphite::edges(p, which = "proteins"),
                   error = function(e) graphite::edges(p))
    armar_via(es, p@title, mapa, min_aristas)
  })
  pl <- pl[!vapply(pl, is.null, logical(1))]
  names(pl) <- vapply(pl, `[[`, "", "title")
  pl
}

# ------------------------------------------------------------------------------
# SPIA (Tarca et al. 2009), fiel a SPIA::spia(), con bootstrap vectorizado.
#   min_rcond = 0 reproduce spia(); > 0 excluye matrices mal condicionadas.
# ------------------------------------------------------------------------------
SPIA_Reactome <- function(de, all, path_info, nB = 2000, min_rcond = 0) {
  results <- vector("list", length(path_info))
  n_mal_cond <- 0
  for (i in seq_along(path_info)) {
    path  <- path_info[[i]]
    nodos <- path$nodos; sz <- length(nodos)

    z <- colSums(path$con); z[z == 0] <- 1
    M <- path$s / matrix(z, sz, sz, byrow = TRUE)
    diag(M) <- diag(M) - 1

    X <- de[nodos]; noMy <- sum(!is.na(X)); X[is.na(X)] <- 0
    ok <- nodos %in% all; pSize <- sum(ok)
    if (noMy == 0 || pSize < noMy) next
    detM <- det(M)
    if (!is.finite(detM) || abs(detM) <= 1e-07) next
    rc <- rcond(M)
    if (rc < min_rcond) { n_mal_cond <- n_mal_cond + 1; next }
    invM <- try(solve(M), silent = TRUE)
    if (inherits(invM, "try-error") || any(!is.finite(invM))) { n_mal_cond <- n_mal_cond + 1; next }

    tAraw <- sum(invM %*% -X - X)
    if (!is.finite(tAraw)) { n_mal_cond <- n_mal_cond + 1; next }
    pNDE <- phyper(noMy - 1, pSize, length(all) - pSize, length(de), lower.tail = FALSE)

    idx_ok <- which(ok)
    Xn <- matrix(0, sz, nB)
    for (k in seq_len(nB)) Xn[idx_ok[sample.int(length(idx_ok), noMy)], k] <- sample(de, noMy)
    pf <- colSums(invM %*% -Xn - Xn); pf <- pf[is.finite(pf)]
    if (length(pf) < nB / 2) { n_mal_cond <- n_mal_cond + 1; next }
    nB_ef <- length(pf)

    mnn <- median(pf); pfc <- pf - mnn; ob <- tAraw - mnn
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
    pG <- if (is.na(pPERT)) pNDE else {
      k <- max(pPERT * pNDE, .Machine$double.xmin); k - k * log(k)
    }
    results[[i]] <- data.frame(Name = path$title, pSize = pSize, NDE = noMy, pNDE = pNDE,
                               tA = ob, pPERT = pPERT, pG = pG,
                               Status = ifelse(ob > 0, "Activated", "Inhibited"),
                               rcond = rc, stringsAsFactors = FALSE)
  }
  if (n_mal_cond > 0)
    message("   ", n_mal_cond, " vías excluidas por matriz mal condicionada o valores no finitos")
  res <- do.call(rbind, results)
  if (is.null(res) || !nrow(res)) return(NULL)
  res$pGFdr <- p.adjust(res$pG, "fdr")
  res <- res[order(res$pG), c("Name", "pSize", "NDE", "pNDE", "tA", "pPERT",
                              "pG", "Status", "pGFdr", "rcond")]
  rownames(res) <- NULL
  res
}

# ------------------------------------------------------------------------------
# Entrada DE de un dataset (una fila por Entrez, la probe de menor p)
# ------------------------------------------------------------------------------
preparar_DE <- function(tt, alpha_DE = 0.05) {
  tt <- tt[!is.na(tt$ENTREZID) & tt$ENTREZID != "" &
           is.finite(tt$logFC) & is.finite(tt$P.Value), ]
  tt$ENTREZID <- as.character(tt$ENTREZID)
  tt <- tt[order(tt$P.Value), ]
  tt <- tt[!duplicated(tt$ENTREZID), ]
  sig <- tt$P.Value < alpha_DE
  list(ALL = tt$ENTREZID,
       DE  = setNames(as.numeric(tt$logFC[sig]), tt$ENTREZID[sig]))
}
