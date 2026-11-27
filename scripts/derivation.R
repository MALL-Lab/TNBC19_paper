#!/usr/bin/env Rscript
# ==============================================================================
# TNBC-19 derivation procedure (single implementation)
#
# derive_tnbc19() implements the procedure that produced frozen_lasso19.tsv
# and frozen_lasso19_age.tsv (FROZEN_SIGNATURE.md). Every script that
# re-derives the panel calls it: pipeline.R (record derivation and
# reproduction check), nested_cv.R, nested_cv_lambda.R, sensitivity_lambda.R
# and sensitivity_screening.R.
#
# Default procedure:
#   1. univariate Cox of OS on each gene (log2 expression, Wald p-value),
#      keep raw p < UV_PVAL (0.05)
#   2. z-score of the kept genes with the mean and SD of the derivation set
#   3. glmnet::cv.glmnet, Cox, alpha = 1, deviance, standardize = FALSE,
#      NFOLDS_CV folds with an explicit foldid drawn after set.seed(seed),
#      set.seed(seed) again before the call, Age unpenalised on its raw scale
#   4. lambda on the fitted path whose number of non-zero gene coefficients
#      is closest to TARGET_NGENES (20), lambda_rule = "nearest_target". On
#      ties which.min keeps the first path value, that is the largest lambda
# The betas are in z-units of the derivation set, the units of
# frozen_lasso19.tsv.
#
# The panel was produced with lambda.1se when it keeps at least 5 genes and
# the rule of step 4 otherwise, lambda_rule = "1se_else_nearest". On the
# SCAN-B training fit lambda.1se keeps no gene, so that rule and the default
# "nearest_target" select the same lambda.
#
# Options for the sensitivity analyses (the defaults are the procedure
# above): screen = "bh_fdr" (BH FDR < fdr_screen) or "none", another raw p
# threshold (p_screen), lambda_rule = "lambda.min", "lambda.1se" or
# "1se_else_nearest", and lambda_mult, a multiplier applied to the lambda
# chosen by the rule.
#
# Usage, after _config.R:
#   source(file.path(SCRIPTS_DIR, "derivation.R"))
# ==============================================================================

library(survival)
library(glmnet)

# --- Univariate Cox screen ----------------------------------------------------
# One Cox model of OS per column of X, Wald p-value. A fit that warns is
# refitted with the warning suppressed. Genes whose fit fails keep NA.
uv_cox_screen <- function(X, time, event) {
  surv_obj <- Surv(time, event)
  n_genes  <- ncol(X)
  coef_v <- hr_v <- p_v <- rep(NA_real_, n_genes)
  for (i in seq_len(n_genes)) {
    x <- X[, i]
    fit <- tryCatch(
      coxph(surv_obj ~ x),
      error = function(e) NULL,
      warning = function(w) suppressWarnings(coxph(surv_obj ~ x))
    )
    if (!is.null(fit)) {
      s <- summary(fit)
      coef_v[i] <- s$coefficients[1, "coef"]
      hr_v[i]   <- s$coefficients[1, "exp(coef)"]
      p_v[i]    <- s$coefficients[1, "Pr(>|z|)"]
    }
  }
  data.frame(gene = colnames(X), coef = coef_v, hr = hr_v, pvalue = p_v,
             stringsAsFactors = FALSE)
}

# --- Coefficients of a cv.glmnet fit at one lambda -----------------------------
lasso_coefs_at <- function(cvfit, lambda) {
  cf <- coef(cvfit, s = lambda)
  setNames(as.numeric(cf), rownames(cf))
}

# --- Lambda rule ----------------------------------------------------------------
# Returns the lambda of the rule and the number of non-zero gene coefficients
# at every lambda of the fitted path (-1 for the unpenalised Age term).
select_lambda <- function(cvfit,
                          rule   = c("nearest_target", "lambda.min",
                                     "lambda.1se", "1se_else_nearest"),
                          target = TARGET_NGENES) {
  rule <- match.arg(rule)
  path   <- cvfit$glmnet.fit$lambda
  n_path <- sapply(path, function(l) sum(coef(cvfit, s = l) != 0) - 1)
  nearest <- path[which.min(abs(n_path - target))]
  lambda <- switch(rule,
    nearest_target   = nearest,
    lambda.min       = cvfit$lambda.min,
    lambda.1se       = cvfit$lambda.1se,
    "1se_else_nearest" = {
      n_1se <- sum(coef(cvfit, s = "lambda.1se") != 0) - 1
      if (n_1se >= 5) cvfit$lambda.1se else nearest
    })
  list(lambda = lambda, n_path = n_path)
}

# --- Derivation -----------------------------------------------------------------
# expr_train: samples x genes, log2 expression (matrix or data.frame)
# time, event, age: one value per row of expr_train, no missing values
# uv: optional screening table of uv_cox_screen() for these same data, to
#     avoid refitting it (its gene column must equal colnames(expr_train))
# min_screened: fewer screened genes than this returns no fit (cvfit NULL)
derive_tnbc19 <- function(expr_train, time, event, age,
                          seed         = SEED,
                          screen       = c("raw_p", "bh_fdr", "none"),
                          p_screen     = UV_PVAL,
                          fdr_screen   = FDR_SCREENING,
                          target       = TARGET_NGENES,
                          lambda_rule  = c("nearest_target", "lambda.min",
                                           "lambda.1se", "1se_else_nearest"),
                          lambda_mult  = 1,
                          nfolds       = NFOLDS_CV,
                          uv           = NULL,
                          min_screened = 1L) {
  screen      <- match.arg(screen)
  lambda_rule <- match.arg(lambda_rule)
  n <- nrow(expr_train)
  stopifnot(length(time) == n, length(event) == n, length(age) == n,
            length(lambda_mult) == 1, lambda_mult > 0)
  if (anyNA(time) || anyNA(event) || anyNA(age)) {
    stop("derive_tnbc19: missing time, event or age (glmnet cannot fit them)")
  }

  # 1. Univariate Cox screen
  if (is.null(uv)) {
    uv <- uv_cox_screen(expr_train, time, event)
  } else if (!identical(uv$gene, colnames(expr_train))) {
    stop("derive_tnbc19: uv$gene does not match colnames(expr_train)")
  }
  if (!"p_adj" %in% names(uv)) uv$p_adj <- p.adjust(uv$pvalue, method = "BH")
  keep <- switch(screen,
    raw_p  = !is.na(uv$pvalue) & uv$pvalue < p_screen,
    bh_fdr = !is.na(uv$p_adj) & uv$p_adj < fdr_screen,
    none   = rep(TRUE, nrow(uv)))
  screened <- uv$gene[keep]

  settings <- list(seed = seed, screen = screen, p_screen = p_screen,
                   fdr_screen = fdr_screen, target = target,
                   lambda_rule = lambda_rule, lambda_mult = lambda_mult,
                   nfolds = nfolds)
  out <- list(genes = character(0), betas = setNames(numeric(0), character(0)),
              age_beta = NA_real_, lambda = NA_real_, lambda_base = NA_real_,
              n_path = NULL, cvfit = NULL, uv = uv, screened = screened,
              center = NULL, scale = NULL, foldid = NULL, settings = settings)
  if (length(screened) < max(1L, min_screened)) return(out)

  # 2. z-score with the mean and SD of the derivation set
  x_genes <- scale(as.matrix(expr_train[, screened, drop = FALSE]))
  if (any(!is.finite(x_genes))) {
    stop("derive_tnbc19: non-finite z-scores (constant gene in the derivation set)")
  }
  center <- attr(x_genes, "scaled:center")
  sds    <- attr(x_genes, "scaled:scale")
  x  <- cbind(x_genes, Age = age)
  pf <- c(rep(1, length(screened)), 0)

  # 3. LASSO-Cox with explicit inner foldid, Age unpenalised
  set.seed(seed)
  foldid <- sample(rep(seq_len(nfolds), length.out = nrow(x)))
  set.seed(seed)
  cvfit <- cv.glmnet(
    x = x, y = Surv(time, event), family = "cox",
    alpha = 1, foldid = foldid,
    penalty.factor = pf, type.measure = "deviance",
    standardize = FALSE
  )

  # 4. Lambda rule, optional multiplier, coefficients
  sel    <- select_lambda(cvfit, rule = lambda_rule, target = target)
  lambda <- sel$lambda * lambda_mult
  coefs  <- lasso_coefs_at(cvfit, lambda)
  genes  <- names(coefs)[coefs != 0 & names(coefs) != "Age"]

  out$genes       <- genes
  out$betas       <- coefs[genes]
  out$age_beta    <- coefs[["Age"]]
  out$lambda      <- lambda
  out$lambda_base <- sel$lambda
  out$n_path      <- sel$n_path
  out$cvfit       <- cvfit
  out$center      <- center
  out$scale       <- sds
  out$foldid      <- foldid
  out
}

# --- Reproduction check of the frozen panel ------------------------------------
# Stops unless a derivation reproduces the frozen panel: the same genes in
# the same order, and every gene coefficient and the Age coefficient within
# tol. frozen is frozen_lasso19.tsv read with read.delim, age_beta the Age
# row of frozen_lasso19_age.tsv.
assert_frozen_reproduced <- function(der, frozen, age_beta, tol = 1e-10) {
  stopifnot(length(age_beta) == 1, is.numeric(frozen$beta))
  same_genes <- identical(unname(der$genes), frozen$gene_versioned)
  if (!same_genes) {
    stop(sprintf(paste0("Derivation does not reproduce the frozen panel: ",
                        "%d genes derived, %d frozen, not the same genes in the same order. ",
                        "Derived only: %s. Frozen only: %s"),
                 length(der$genes), nrow(frozen),
                 paste(setdiff(der$genes, frozen$gene_versioned), collapse = ", "),
                 paste(setdiff(frozen$gene_versioned, der$genes), collapse = ", ")))
  }
  d_beta <- max(abs(unname(der$betas) - frozen$beta))
  d_age  <- abs(der$age_beta - age_beta)
  cat(sprintf("  Frozen panel check: %d genes in the same order, max |beta diff| = %.3e, |Age diff| = %.3e (tolerance %.0e)\n",
              length(der$genes), d_beta, d_age, tol))
  if (!(d_beta <= tol) || !(d_age <= tol)) {
    stop(sprintf("Derived coefficients differ from the frozen panel: max |beta diff| = %.3e, |Age diff| = %.3e, tolerance %.0e",
                 d_beta, d_age, tol))
  }
  cat("  Frozen panel reproduced\n")
  invisible(list(max_abs_diff_beta = d_beta, abs_diff_age = d_age))
}
