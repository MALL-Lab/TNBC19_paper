#!/usr/bin/env Rscript
# ==============================================================================
# Sensitivity analysis: lambda selection
# Rationale: check that targeting TARGET_NGENES is not data dredging
# This script compares lambda.min, lambda.1se, and the pipeline choice
# (custom_20: the lambda on the path whose gene count is closest to
# TARGET_NGENES). All three come from the same cv.glmnet fit of the
# derivation of the frozen panel (derive_tnbc19 in derivation.R: raw
# p < UV_PVAL screen, z-score with the training mean/SD, explicit foldid,
# standardize = FALSE, Age unpenalised), so the betas are in z-units of
# SCAN-B train and the test set is z-scored with the training mean/SD.
# ==============================================================================

library(survival)
library(glmnet)
library(dplyr, warn.conflicts = FALSE)
library(ggplot2)
library(boot)

source(file.path(here::here(), "scripts", "_config.R"))
source(file.path(SCRIPTS_DIR, "derivation.R"))

N_BOOT  <- N_BOOT_MIN  # 1000, the minimum set in _config.R

# --- Load precomputed data ---------------------------------------------------

counts_train   <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test    <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
uv_results     <- readRDS(file.path(RESULTS_DIR, "uv_cox_results.rds"))

age_col <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."
age_train <- as.numeric(metadata_train[[age_col]])
age_test  <- as.numeric(metadata_test[[age_col]])

surv_train <- Surv(metadata_train$OS_days, metadata_train$OS_event)
surv_test  <- Surv(metadata_test$OS_days, metadata_test$OS_event)

# --- Derivation of the frozen panel, three lambdas on its fit ----------------

deriv <- derive_tnbc19(counts_train, metadata_train$OS_days,
                       metadata_train$OS_event, age_train, uv = uv_results)
cvfit <- deriv$cvfit

# z-score of the given genes with the training mean/SD of the derivation
z_train_scale <- function(counts, genes) {
  scale(as.matrix(counts[, genes, drop = FALSE]),
        center = deriv$center[genes], scale = deriv$scale[genes])
}

eval_lambda <- function(lambda) {
  coefs <- lasso_coefs_at(cvfit, lambda)
  nonzero <- coefs[coefs != 0]
  gene_betas <- nonzero[names(nonzero) != "Age"]
  if (length(gene_betas) == 0) {
    return(list(lambda = lambda, n_genes = 0,
                c_train = NA, c_test = NA, genes = character()))
  }

  gb <- names(gene_betas)
  train_expr <- cbind(z_train_scale(counts_train, gb), Age = age_train)
  test_expr  <- cbind(z_train_scale(counts_test, gb),  Age = age_test)

  risk_train <- as.numeric(train_expr[, names(nonzero)] %*% nonzero)
  risk_test  <- as.numeric(test_expr[, names(nonzero)] %*% nonzero)

  c_train <- survival::concordance(coxph(surv_train ~ risk_train))$concordance
  c_test  <- survival::concordance(coxph(surv_test  ~ risk_test))$concordance

  list(lambda = lambda, n_genes = length(gene_betas),
       c_train = c_train, c_test = c_test,
       genes = gb)
}

# Lambda of the pipeline (gene count on the path closest to TARGET_NGENES)
chosen_lambda <- deriv$lambda

cat("=== Lambda selection sensitivity ===\n\n")

results <- list(
  "lambda.min"   = eval_lambda(select_lambda(cvfit, "lambda.min")$lambda),
  "lambda.1se"   = eval_lambda(select_lambda(cvfit, "lambda.1se")$lambda),
  "custom_20"    = eval_lambda(chosen_lambda)
)

summary_df <- data.frame(
  Strategy = names(results),
  Lambda   = sapply(results, function(r) r$lambda),
  N_genes  = sapply(results, function(r) r$n_genes),
  C_train  = round(sapply(results, function(r) r$c_train), 3),
  C_test   = round(sapply(results, function(r) r$c_test), 3)
)
print(summary_df)

# --- Bootstrap C-index for chosen lambda -------------------------------------

cat("\n=== Bootstrap 95% CI for C-index (test set) ===\n")

boot_cindex <- function(lambda, B = N_BOOT) {
  coefs <- lasso_coefs_at(cvfit, lambda)
  nonzero <- coefs[coefs != 0]
  if (length(nonzero) == 0) return(c(median = NA, lo = NA, hi = NA))
  gb <- names(nonzero)[names(nonzero) != "Age"]

  # Full test risk score, test z-scored with the training mean/SD
  test_expr <- cbind(z_train_scale(counts_test, gb), Age = age_test)
  risk_test <- as.numeric(test_expr[, names(nonzero)] %*% nonzero)

  n <- length(risk_test)
  cidx <- replicate(B, {
    idx <- sample(seq_len(n), size = n, replace = TRUE)
    tryCatch({
      conc <- survival::concordance(
        coxph(Surv(metadata_test$OS_days[idx], metadata_test$OS_event[idx]) ~
              risk_test[idx]))
      conc$concordance
    }, error = function(e) NA)
  })
  cidx <- cidx[!is.na(cidx)]
  c(median = median(cidx),
    lo     = quantile(cidx, 0.025, names = FALSE),
    hi     = quantile(cidx, 0.975, names = FALSE))
}

set.seed(SEED)
boot_results <- data.frame(
  Strategy = character(), median = numeric(),
  lo = numeric(), hi = numeric()
)
for (nm in names(results)) {
  if (results[[nm]]$n_genes > 0) {
    b <- boot_cindex(results[[nm]]$lambda)
    boot_results <- rbind(boot_results,
      data.frame(Strategy = nm, median = round(b[1], 3),
                 lo = round(b[2], 3), hi = round(b[3], 3)))
  }
}
cat("\n")
print(boot_results)

# --- Gene overlap across strategies -----------------------------------------

cat("\n=== Gene overlap across strategies ===\n")
for (i in seq_along(results)) {
  for (j in seq_along(results)) {
    if (i < j) {
      g1 <- results[[i]]$genes; g2 <- results[[j]]$genes
      if (length(g1) > 0 && length(g2) > 0) {
        ov <- length(intersect(g1, g2))
        cat(sprintf("  %s (%d) vs %s (%d): %d shared\n",
                    names(results)[i], length(g1),
                    names(results)[j], length(g2), ov))
      }
    }
  }
}

# --- CV curve plot ----------------------------------------------------------

# Same content as plot.cv.glmnet (-log(lambda) on x, mean deviance with
# +/- 1 SE bars, non-zero coefficients on top), drawn by hand so that the
# lambda.1se and lambda.min lines get their own colours and labels.
gene_txt <- function(n) {
  if (n == 0) "no gene" else if (n == 1) "1 gene" else paste(n, "genes")
}
col_1se    <- "black"
col_min    <- "#0072B2"
col_chosen <- "#E69F00"
x_cv  <- -log(cvfit$lambda)
bar_w <- diff(range(x_cv)) * 0.01
# Top-axis labels: always at the three marked lambdas, plus path points
# about every 0.5 units of -log(lambda) away from them
idx_mark <- sapply(c(results[["lambda.1se"]]$lambda, chosen_lambda,
                     results[["lambda.min"]]$lambda),
                   function(l) which.min(abs(cvfit$lambda - l)))
idx_grid <- sapply(seq(ceiling(2 * (max(x_cv[idx_mark]) + 0.3)) / 2,
                       max(x_cv), by = 0.5),
                   function(g) which.min(abs(x_cv - g)))
idx_top  <- sort(unique(c(idx_mark, idx_grid)))

png(file.path(FIGURES_DIR, "FigureS_lambda_selection.png"),
    width = 7, height = 5.25, units = "in", res = 300)
par(mar = c(4.1, 4.1, 4.1, 1.1), mgp = c(2.4, 0.8, 0), las = 1)
plot(x_cv, cvfit$cvm, type = "n",
     ylim = range(cvfit$cvup, cvfit$cvlo),
     xlab = expression(-log(lambda)),
     ylab = "Partial likelihood deviance")
segments(x_cv, cvfit$cvup, x_cv, cvfit$cvlo, col = "darkgrey")
segments(x_cv - bar_w, cvfit$cvup, x_cv + bar_w, cvfit$cvup, col = "darkgrey")
segments(x_cv - bar_w, cvfit$cvlo, x_cv + bar_w, cvfit$cvlo, col = "darkgrey")
points(x_cv, cvfit$cvm, pch = 20, col = "red")
axis(side = 3, at = x_cv[idx_top], labels = paste(cvfit$nzero[idx_top]),
     tick = FALSE, line = -0.4)
mtext("Non-zero coefficients (age included)", side = 3, line = 2.2)
abline(v = -log(results[["lambda.1se"]]$lambda), col = col_1se,
       lty = 3, lwd = 2)
abline(v = -log(results[["lambda.min"]]$lambda), col = col_min,
       lty = 3, lwd = 2)
abline(v = -log(chosen_lambda), col = col_chosen, lty = 2, lwd = 2)
legend("top", inset = 0.03, bg = "white", box.col = "grey70",
       seg.len = 3,
       legend = as.expression(list(
         bquote(lambda["1se"] * ":" ~ .(gene_txt(results[["lambda.1se"]]$n_genes))),
         bquote("Chosen" ~ lambda * ":" ~
                  .(gene_txt(results[["custom_20"]]$n_genes)) *
                  ", closest to" ~ .(TARGET_NGENES)),
         bquote(lambda["min"] * ":" ~ .(gene_txt(results[["lambda.min"]]$n_genes))))),
       col = c(col_1se, col_chosen, col_min), lty = c(3, 2, 3),
       lwd = 2)
dev.off()

# --- Save -------------------------------------------------------------------

saveRDS(summary_df,   file.path(RESULTS_DIR, "sensitivity_lambda_summary.rds"))
saveRDS(boot_results, file.path(RESULTS_DIR, "sensitivity_lambda_bootstrap.rds"))
write.table(summary_df, file.path(RESULTS_DIR, "sensitivity_lambda.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(boot_results,
            file.path(RESULTS_DIR, "sensitivity_lambda_bootstrap.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
