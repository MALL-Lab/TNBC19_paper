#!/usr/bin/env Rscript
# ==============================================================================
# Nested 10-fold CV of the FULL pipeline (screening + LASSO-Cox)
#
# Rationale: the cv.glmnet inside pipeline.R tunes lambda but does
# NOT cross-validate the univariate screening step. Reported C-index therefore
# underestimates optimism. This script re-fits the entire derivation within
# each outer fold with derive_tnbc19() (derivation.R), the procedure that
# produced the frozen panel (FROZEN_SIGNATURE.md):
#   - univariate Cox (Wald p) on every gene of the fold-train, keep raw
#     p < UV_PVAL
#   - z-score the kept genes with the fold-train mean/SD (the same centre and
#     scale are applied to the held-out fold), Age on its raw scale
#   - cv.glmnet(standardize = FALSE), Age unpenalised, explicit inner foldid
#     drawn with seed SEED + fold
#   - lambda on the fitted path whose number of non-zero gene coefficients
#     is closest to TARGET_NGENES (largest lambda on ties), the default
#     rule of derive_tnbc19(), count recorded per fold. The panel was
#     produced with lambda.1se when it keeps at least 5 genes and this
#     rule otherwise (FROZEN_SIGNATURE.md)
# and reports honest out-of-fold C-index on SCAN-B for two scores:
#   - risk_genes     = sum(beta_i * z_i) over the selected genes, without Age.
#                      PRIMARY estimate, comparable to the frozen TNBC-19 score
#   - risk_genes_age = risk_genes + beta_Age * Age
#
# Before the outer loop the same derivation is applied to the full SCAN-B
# training set (n=572, seed SEED) as a sanity check: the univariate step must
# reproduce uv_cox_results.rds and the derived panel must reproduce the
# frozen TNBC-19 panel (genes, order and coefficients), or the script stops.
#
# Inputs:  counts_train_full.rds, counts_test_full.rds, metadata_train.rds,
#          metadata_test.rds, uv_cox_results.rds, lasso_cvfit.rds
#          (from pipeline.R), frozen_lasso19.tsv, frozen_lasso19_age.tsv
# Outputs: nested_cv_cindex.rds / .tsv, nested_cv_folds.rds / .tsv,
#          nested_cv_oof_predictions.tsv
# ==============================================================================

library(survival)
library(glmnet)
library(dplyr, warn.conflicts = FALSE)

source(file.path(here::here(), "scripts", "_config.R"))
source(file.path(SCRIPTS_DIR, "derivation.R"))

# --- Config: match pipeline.R -----------------------------------------------
# SEED, UV_PVAL, NFOLDS_CV (inner CV) and TARGET_NGENES come from _config.R
# and the procedure from derivation.R, so the nested CV cannot drift from
# the derivation of the frozen panel.

N_OUTER_FOLDS <- 10

AGE_COL <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."

log_step("nested_cv.R: start")

# --- Load and rebuild full SCAN-B cohort ------------------------------------

counts_train   <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test    <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))

counts_full <- as.matrix(rbind(counts_train, counts_test))
meta_full   <- rbind(metadata_train, metadata_test)
age_full    <- as.numeric(meta_full[[AGE_COL]])

# Drop rows with missing age (LASSO cannot handle NA in design matrix)
keep <- !is.na(age_full) & !is.na(meta_full$OS_days) & !is.na(meta_full$OS_event)
counts_full <- counts_full[keep, ]
meta_full   <- meta_full[keep, ]
age_full    <- age_full[keep]

cat(sprintf("=== Nested %d-fold CV on SCAN-B (n=%d, events=%d) ===\n",
            N_OUTER_FOLDS, nrow(counts_full), sum(meta_full$OS_event)))

# --- Outer folds (stratified by event) --------------------------------------

set.seed(SEED)
assign_strat_folds <- function(event, k) {
  f <- integer(length(event))
  idx_e <- which(event == 1)
  idx_c <- which(event == 0)
  f[idx_e] <- sample(rep(seq_len(k), length.out = length(idx_e)))
  f[idx_c] <- sample(rep(seq_len(k), length.out = length(idx_c)))
  f
}
folds <- assign_strat_folds(meta_full$OS_event, N_OUTER_FOLDS)

# --- Full-pipeline fitter for one outer fold --------------------------------
# derive_tnbc19() on the fold-train data (screen, z-score, inner CV, lambda
# rule), then the held-out fold is scored with the fold-train centre/scale.
# X_te = NULL skips the held-out prediction.

fit_fold <- function(X_tr, time_tr, event_tr, age_tr, X_te, age_te, seed) {

  der  <- derive_tnbc19(X_tr, time_tr, event_tr, age_tr, seed = seed)
  n_te <- if (is.null(X_te)) 0L else nrow(X_te)
  selected <- der$genes

  # No screened gene: glmnet needs at least one penalised column next to Age
  risk_genes <- risk_genes_age <- NULL
  if (is.null(der$cvfit)) {
    risk_genes <- risk_genes_age <- rep(NA_real_, n_te)
  } else if (!is.null(X_te)) {
    risk_genes <- rep(0, n_te)
    if (length(selected) > 0) {
      z_te <- scale(X_te[, selected, drop = FALSE],
                    center = der$center[selected], scale = der$scale[selected])
      risk_genes <- as.numeric(z_te %*% der$betas[selected])
    }
    risk_genes_age <- risk_genes + der$age_beta * age_te
  }

  list(risk_genes = risk_genes, risk_genes_age = risk_genes_age,
       uv_p = der$uv$pvalue, sig_genes = der$screened, selected = selected,
       lambda = der$lambda, exact = length(selected) == TARGET_NGENES,
       der = der)
}

# Harrell's C of a FIXED out-of-fold score (higher = worse prognosis). The
# score is not refitted on the held-out data, so a reversed association
# shows up as C < 0.5 instead of being absorbed by a coxph sign flip.
conc_ci <- function(time, event, risk) {
  conc <- survival::concordance(Surv(time, event) ~ risk, reverse = TRUE)
  c(C  = conc$concordance,
    lo = conc$concordance - 1.96 * sqrt(conc$var),
    hi = conc$concordance + 1.96 * sqrt(conc$var))
}

# --- Sanity check on the full SCAN-B training set ---------------------------
# (i) The univariate step must reproduce pipeline.R (uv_cox_results.rds).
# (ii) The derivation run with seed SEED, as in pipeline.R, must reproduce
# the frozen TNBC-19 panel: same genes in the same order, gene and Age
# coefficients within 1e-10 (assert_frozen_reproduced in derivation.R).

cat("\n=== Sanity check: derivation on the full SCAN-B training set ===\n")
log_step("Sanity derivation start")

frozen   <- read.delim(FROZEN_SIGNATURE_PATH, stringsAsFactors = FALSE)
age_tbl  <- read.delim(FROZEN_AGE_PATH, stringsAsFactors = FALSE)
age_beta <- age_tbl$beta[age_tbl$term == "Age"]
uv_ref   <- readRDS(file.path(RESULTS_DIR, "uv_cox_results.rds"))

sanity <- fit_fold(
  X_tr     = as.matrix(counts_train),
  time_tr  = metadata_train$OS_days,
  event_tr = metadata_train$OS_event,
  age_tr   = as.numeric(metadata_train[[AGE_COL]]),
  X_te = NULL, age_te = NULL,
  seed = SEED
)

stopifnot(identical(uv_ref$gene, colnames(counts_train)))
uv_diff <- max(abs(sanity$uv_p - uv_ref$pvalue))
ref_sig <- uv_ref$gene[!is.na(uv_ref$pvalue) & uv_ref$pvalue < UV_PVAL]
cat(sprintf("  Univariate p-values vs uv_cox_results.rds: max abs diff = %.3e (%d genes)\n",
            uv_diff, length(uv_ref$pvalue)))
cat(sprintf("  Raw p < %.2f: %d genes here, %d in uv_cox_results.rds, identical set = %s\n",
            UV_PVAL, length(sanity$sig_genes), length(ref_sig),
            identical(sanity$sig_genes, ref_sig)))
if (uv_diff >= 1e-8 || !identical(sanity$sig_genes, ref_sig)) {
  stop("Univariate screen does not reproduce pipeline.R (uv_cox_results.rds)")
}

# Same cv.glmnet fit as the record derivation of pipeline.R? (informative)
ref_cvfit_path <- file.path(RESULTS_DIR, "lasso_cvfit.rds")
if (file.exists(ref_cvfit_path)) {
  ref_cvfit <- readRDS(ref_cvfit_path)
  same_dim <- length(ref_cvfit$lambda) == length(sanity$der$cvfit$lambda)
  cat(sprintf("  cv.glmnet vs lasso_cvfit.rds: same path length = %s, max abs diff lambda = %s, cvm = %s\n",
              same_dim,
              if (same_dim) sprintf("%.3e", max(abs(ref_cvfit$lambda - sanity$der$cvfit$lambda))) else "NA",
              if (same_dim) sprintf("%.3e", max(abs(ref_cvfit$cvm - sanity$der$cvfit$cvm))) else "NA"))
}

cat(sprintf("  Selected: %d genes (target %d, lambda = %.8f)\n",
            length(sanity$selected), TARGET_NGENES, sanity$lambda))
assert_frozen_reproduced(sanity$der, frozen, age_beta)
log_step("Sanity derivation done")

# --- Run outer CV -----------------------------------------------------------

oof <- data.frame(
  sample         = rownames(counts_full),
  fold           = folds,
  OS_days        = meta_full$OS_days,
  OS_event       = meta_full$OS_event,
  risk_genes     = NA_real_,
  risk_genes_age = NA_real_,
  stringsAsFactors = FALSE
)

fold_summary <- data.frame(
  Fold             = seq_len(N_OUTER_FOLDS),
  N_train          = NA_integer_,
  N_test           = NA_integer_,
  Events_tr        = NA_integer_,
  Events_te        = NA_integer_,
  N_screened       = NA_integer_,
  N_selected       = NA_integer_,
  Exact_target     = NA,
  Lambda           = NA_real_,
  N_overlap_frozen = NA_integer_,
  C_genes          = NA_real_,
  C_genes_lo       = NA_real_,
  C_genes_hi       = NA_real_,
  C_genes_age      = NA_real_,
  C_genes_age_lo   = NA_real_,
  C_genes_age_hi   = NA_real_,
  Selected_genes   = NA_character_,
  stringsAsFactors = FALSE
)

cat("\n=== Outer folds ===\n")
for (k in seq_len(N_OUTER_FOLDS)) {
  te_idx <- which(folds == k)
  tr_idx <- which(folds != k)

  res <- fit_fold(
    X_tr     = counts_full[tr_idx, ],
    time_tr  = meta_full$OS_days[tr_idx],
    event_tr = meta_full$OS_event[tr_idx],
    age_tr   = age_full[tr_idx],
    X_te     = counts_full[te_idx, ],
    age_te   = age_full[te_idx],
    seed     = SEED + k
  )

  oof$risk_genes[te_idx]     <- res$risk_genes
  oof$risk_genes_age[te_idx] <- res$risk_genes_age

  # Fold-level C-index for both scores
  if (!all(is.na(res$risk_genes))) {
    c_g  <- conc_ci(oof$OS_days[te_idx], oof$OS_event[te_idx], res$risk_genes)
    c_ga <- conc_ci(oof$OS_days[te_idx], oof$OS_event[te_idx], res$risk_genes_age)
    fold_summary[k, c("C_genes", "C_genes_lo", "C_genes_hi")] <- c_g
    fold_summary[k, c("C_genes_age", "C_genes_age_lo", "C_genes_age_hi")] <- c_ga
  }
  fold_summary$N_train[k]          <- length(tr_idx)
  fold_summary$N_test[k]           <- length(te_idx)
  fold_summary$Events_tr[k]        <- sum(meta_full$OS_event[tr_idx])
  fold_summary$Events_te[k]        <- sum(meta_full$OS_event[te_idx])
  fold_summary$N_screened[k]       <- length(res$sig_genes)
  fold_summary$N_selected[k]       <- length(res$selected)
  fold_summary$Exact_target[k]     <- res$exact
  fold_summary$Lambda[k]           <- res$lambda
  fold_summary$N_overlap_frozen[k] <- sum(res$selected %in% frozen$gene_versioned)
  fold_summary$Selected_genes[k]   <- paste(res$selected, collapse = ",")

  cat(sprintf("  Fold %2d: n_tr=%d (%d ev), n_te=%d (%d ev), screened=%d, selected=%d (target %d), C genes=%.3f, C genes+Age=%.3f\n",
              k, fold_summary$N_train[k], fold_summary$Events_tr[k],
              fold_summary$N_test[k], fold_summary$Events_te[k],
              fold_summary$N_screened[k], fold_summary$N_selected[k],
              TARGET_NGENES,
              fold_summary$C_genes[k], fold_summary$C_genes_age[k]))
}
log_step("Outer folds done")

# --- Pooled C-index from out-of-fold predictions ----------------------------

valid <- !is.na(oof$risk_genes)
pool_g  <- conc_ci(oof$OS_days[valid], oof$OS_event[valid], oof$risk_genes[valid])
pool_ga <- conc_ci(oof$OS_days[valid], oof$OS_event[valid], oof$risk_genes_age[valid])

fold_stats <- function(x) c(mean(x, na.rm = TRUE), sd(x, na.rm = TRUE),
                            median(x, na.rm = TRUE))
fs_g  <- fold_stats(fold_summary$C_genes)
fs_ga <- fold_stats(fold_summary$C_genes_age)

cat("\n=== Nested 10-fold CV summary ===\n")
cat(sprintf("  Out-of-fold predictions: %d / %d samples\n", sum(valid), nrow(oof)))
cat(sprintf("  Genes only (primary):  pooled C = %.3f [%.3f - %.3f], per-fold mean = %.3f, SD = %.3f, median = %.3f\n",
            pool_g["C"], pool_g["lo"], pool_g["hi"], fs_g[1], fs_g[2], fs_g[3]))
cat(sprintf("  Genes + Age:           pooled C = %.3f [%.3f - %.3f], per-fold mean = %.3f, SD = %.3f, median = %.3f\n",
            pool_ga["C"], pool_ga["lo"], pool_ga["hi"], fs_ga[1], fs_ga[2], fs_ga[3]))
cat(sprintf("  Mean genes screened per fold (raw p < %.2f): %.1f\n",
            UV_PVAL, mean(fold_summary$N_screened)))
cat(sprintf("  Mean genes selected per fold: %.1f\n",
            mean(fold_summary$N_selected)))
cat(sprintf("  Folds with exactly %d genes: %d / %d\n", TARGET_NGENES,
            sum(fold_summary$Exact_target), N_OUTER_FOLDS))
cat(sprintf("  Folds with fewer than %d genes screened: %d\n", TARGET_NGENES,
            sum(fold_summary$N_screened < TARGET_NGENES)))

summary_tbl <- data.frame(
  Metric = c("Pooled C-index (genes only)",
             "Pooled 95% CI lower (genes only)",
             "Pooled 95% CI upper (genes only)",
             "Per-fold C-index mean (genes only)",
             "Per-fold C-index SD (genes only)",
             "Per-fold C-index median (genes only)",
             "Pooled C-index (genes + Age)",
             "Pooled 95% CI lower (genes + Age)",
             "Pooled 95% CI upper (genes + Age)",
             "Per-fold C-index mean (genes + Age)",
             "Per-fold C-index SD (genes + Age)",
             "Per-fold C-index median (genes + Age)",
             sprintf("Mean genes screened (raw p < %.2f)", UV_PVAL),
             "Mean genes selected",
             sprintf("Folds with exactly %d genes", TARGET_NGENES),
             sprintf("Folds with fewer than %d genes screened", TARGET_NGENES)),
  Value  = unname(c(round(pool_g, 3),
                    round(fs_g, 3),
                    round(pool_ga, 3),
                    round(fs_ga, 3),
                    round(mean(fold_summary$N_screened), 1),
                    round(mean(fold_summary$N_selected), 1),
                    sum(fold_summary$Exact_target),
                    sum(fold_summary$N_screened < TARGET_NGENES))),
  stringsAsFactors = FALSE
)

# --- Save -------------------------------------------------------------------

saveRDS(fold_summary, file.path(RESULTS_DIR, "nested_cv_folds.rds"))
saveRDS(summary_tbl,  file.path(RESULTS_DIR, "nested_cv_cindex.rds"))
write.table(fold_summary, file.path(RESULTS_DIR, "nested_cv_folds.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(summary_tbl, file.path(RESULTS_DIR, "nested_cv_cindex.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(oof, file.path(RESULTS_DIR, "nested_cv_oof_predictions.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

log_step("nested_cv.R: done")
cat("\nDone.\n")
