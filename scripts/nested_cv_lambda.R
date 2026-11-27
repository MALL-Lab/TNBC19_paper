#!/usr/bin/env Rscript
# ==============================================================================
# Nested 10-fold CV on SCAN-B TRAIN ONLY to compare the lambda rules
#
# sensitivity_lambda.R compares the three lambda rules on the held-out test
# set, which describes them but cannot justify the rule without using the
# test set. This script compares them within the training set only.
#
# Outer 10-fold CV on the training cohort. Within each outer fold, the
# derivation of the frozen panel is re-run with derive_tnbc19()
# (derivation.R, FROZEN_SIGNATURE.md): univariate Cox screen at raw
# p < UV_PVAL, z-score with the fold-train mean/SD, cv.glmnet with an
# explicit inner foldid (seed SEED + fold, standardize = FALSE, Age
# unpenalised). Three lambda options are taken from the same inner CV fit
# and each is evaluated on the outer held-out fold, z-scored with the
# fold-train mean/SD:
#   - lambda.min
#   - lambda.1se
#   - custom_20: the lambda on the path whose gene count is closest to
#     TARGET_NGENES (20), the default rule of derive_tnbc19(). The panel was
#     produced with lambda.1se when it keeps at least 5 genes and this rule
#     otherwise.
# Report mean per-fold and pooled OOF C-index per strategy. A strategy that
# keeps fewer than 2 genes in a fold has no C-index for that fold (C is NA
# in nested_cv_lambda_folds.tsv). A strategy without a C-index in any fold
# has no row in nested_cv_lambda_summary.tsv (lambda.1se, which keeps no
# gene in any fold).
#
# The script then reports whether custom_20 is within 1 SE of the strategy
# with the best pooled C-index or below it by more than 1 SE.
#
# Outputs:
#   results/nested_cv_lambda_folds.tsv
#   results/nested_cv_lambda_summary.tsv
# ==============================================================================

library(survival)
library(glmnet)

source(file.path(here::here(), "scripts", "_config.R"))
source(file.path(SCRIPTS_DIR, "derivation.R"))

# SEED, UV_PVAL, NFOLDS_CV (inner CV) and TARGET_NGENES come from _config.R
N_OUTER <- 10

AGE_COL <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."

# --- Load SCAN-B train only (test held out for final eval) ------------------

counts_train   <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
age_train      <- as.numeric(metadata_train[[AGE_COL]])

keep <- !is.na(age_train) & !is.na(metadata_train$OS_days) &
        !is.na(metadata_train$OS_event)
counts_train   <- counts_train[keep, ]
metadata_train <- metadata_train[keep, ]
age_train      <- age_train[keep]

cat(sprintf("=== Nested %d-fold CV on SCAN-B TRAIN (n=%d, events=%d) ===\n",
            N_OUTER, nrow(counts_train), sum(metadata_train$OS_event)))

# Stratified outer folds by event
set.seed(SEED)
assign_strat_folds <- function(event, k) {
  f <- integer(length(event))
  idx_e <- which(event == 1)
  idx_c <- which(event == 0)
  f[idx_e] <- sample(rep(seq_len(k), length.out = length(idx_e)))
  f[idx_c] <- sample(rep(seq_len(k), length.out = length(idx_c)))
  f
}
folds <- assign_strat_folds(metadata_train$OS_event, N_OUTER)

# --- Per-fold pipeline evaluating 3 lambda strategies -----------------------

run_fold <- function(fold_k) {
  tr <- which(folds != fold_k)
  te <- which(folds == fold_k)

  X_tr <- counts_train[tr, ]
  a_tr <- age_train[tr]

  # Derivation procedure of the frozen panel on the fold-train data
  # (screen, z-score, inner CV with seed SEED + fold_k, nearest-to-target
  # lambda). Folds with fewer than 5 screened genes are skipped.
  der <- derive_tnbc19(X_tr, metadata_train$OS_days[tr],
                       metadata_train$OS_event[tr], a_tr,
                       seed = SEED + fold_k, min_screened = 5L)
  if (is.null(der$cvfit)) return(NULL)
  cv <- der$cvfit

  # Three lambda options on the same inner CV fit
  strategies <- list(
    "lambda.min" = select_lambda(cv, "lambda.min")$lambda,
    "lambda.1se" = select_lambda(cv, "lambda.1se")$lambda,
    "custom_20"  = der$lambda
  )

  # For each strategy, build outer-fold risk and evaluate. The held-out
  # genes are z-scored with the fold-train mean/SD, the units of the betas.
  X_te <- counts_train[te, ]
  s_te <- Surv(metadata_train$OS_days[te], metadata_train$OS_event[te])
  a_te <- age_train[te]
  x_te <- cbind(scale(as.matrix(X_te[, der$screened, drop = FALSE]),
                      center = der$center, scale = der$scale),
                Age = a_te)

  rows <- do.call(rbind, lapply(names(strategies), function(st) {
    lam <- strategies[[st]]
    betas <- lasso_coefs_at(cv, lam)
    betas <- betas[betas != 0]
    n_genes <- sum(names(betas) != "Age")
    if (n_genes < 2) {
      return(data.frame(Strategy = st, Fold = fold_k, Lambda = lam,
                        N_genes = n_genes, C = NA, Risk = I(list(NULL))))
    }
    common <- intersect(colnames(x_te), names(betas))
    risk <- as.numeric(x_te[, common, drop = FALSE] %*% betas[common])
    c_hat <- tryCatch(
      survival::concordance(coxph(s_te ~ risk))$concordance,
      error = function(e) NA)
    data.frame(Strategy = st, Fold = fold_k, Lambda = lam,
               N_genes = n_genes, C = c_hat,
               Risk = I(list(list(idx = te, risk = risk))))
  }))
  rows
}

all_rows <- do.call(rbind, lapply(seq_len(N_OUTER), run_fold))

# --- Summary ----------------------------------------------------------------

per_fold_tbl <- all_rows[, c("Strategy", "Fold", "Lambda", "N_genes", "C")]
per_fold_tbl$Lambda <- round(per_fold_tbl$Lambda, 5)
per_fold_tbl$C      <- round(per_fold_tbl$C, 3)
cat("\n--- Per-fold C-index by strategy ---\n")
print(per_fold_tbl[order(per_fold_tbl$Strategy, per_fold_tbl$Fold), ])

summary_tbl <- aggregate(C ~ Strategy, data = all_rows,
                         FUN = function(x) c(
                           mean = mean(x, na.rm = TRUE),
                           sd   = sd(x, na.rm = TRUE),
                           median = median(x, na.rm = TRUE)
                         ))
summary_tbl <- do.call(data.frame, summary_tbl)
summary_tbl$ngenes_mean <- tapply(all_rows$N_genes, all_rows$Strategy,
                                  function(x) round(mean(x), 1))[
                                  summary_tbl$Strategy]

# Pooled OOF C-index per strategy
pooled <- do.call(rbind, lapply(unique(all_rows$Strategy), function(st) {
  rs <- all_rows$Risk[all_rows$Strategy == st]
  pred <- rep(NA_real_, nrow(counts_train))
  for (r in rs) {
    if (!is.null(r)) pred[r$idx] <- r$risk
  }
  valid <- !is.na(pred)
  s_all <- Surv(metadata_train$OS_days[valid],
                metadata_train$OS_event[valid])
  conc <- tryCatch(survival::concordance(coxph(s_all ~ pred[valid])),
                   error = function(e) NULL)
  if (is.null(conc)) return(NULL)
  data.frame(Strategy = st,
             C_pooled = round(conc$concordance, 3),
             CI_lo    = round(conc$concordance - 1.96 * sqrt(conc$var), 3),
             CI_hi    = round(conc$concordance + 1.96 * sqrt(conc$var), 3))
}))

cat("\n--- Pooled out-of-fold C-index by strategy ---\n")
print(pooled)

# Combine summary + pooled
final <- merge(summary_tbl, pooled, by = "Strategy")
names(final) <- c("Strategy", "C_mean", "C_sd", "C_median",
                  "N_genes_mean",
                  "C_pooled", "Pooled_CI_lo", "Pooled_CI_hi")
final$C_mean   <- round(final$C_mean, 3)
final$C_sd     <- round(final$C_sd, 3)
final$C_median <- round(final$C_median, 3)
cat("\n--- Summary ---\n")
print(final)

# custom_20 against the best pooled C-index
best_row <- final[which.max(final$C_pooled), ]
cat("\n--- custom_20 against the best pooled C-index ---\n")
cat(sprintf("  Best pooled OOF C-index: %s (C=%.3f [%.3f-%.3f], %.1f genes)\n",
            best_row$Strategy, best_row$C_pooled,
            best_row$Pooled_CI_lo, best_row$Pooled_CI_hi,
            best_row$N_genes_mean))
custom_row <- final[final$Strategy == "custom_20", ]
best_se <- (final[which.max(final$C_pooled), "Pooled_CI_hi"] -
            final[which.max(final$C_pooled), "C_pooled"]) / 1.96
diff_custom <- best_row$C_pooled - custom_row$C_pooled
cat(sprintf("  custom_20 deficit vs best: %.3f (best SE: %.3f)\n",
            diff_custom, best_se))
if (!is.na(diff_custom) && diff_custom <= best_se) {
  cat("  custom_20 within 1 SE of the best pooled C\n")
} else {
  cat("  custom_20 below the best pooled C by more than 1 SE\n")
}

# --- Save --------------------------------------------------------------------

saveRDS(per_fold_tbl,
        file.path(RESULTS_DIR, "nested_cv_lambda_folds.rds"))
saveRDS(final,
        file.path(RESULTS_DIR, "nested_cv_lambda_summary.rds"))
write.table(per_fold_tbl,
            file.path(RESULTS_DIR, "nested_cv_lambda_folds.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(final,
            file.path(RESULTS_DIR, "nested_cv_lambda_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
