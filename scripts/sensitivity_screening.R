#!/usr/bin/env Rscript
# ==============================================================================
# Sensitivity analysis: effect of univariate Cox pre-screening (raw p<0.05)
# Rationale: check whether the pre-filter introduces selection bias
# Each strategy runs the derivation of the frozen panel (derive_tnbc19 in
# derivation.R: z-score with the training mean/SD, explicit foldid,
# standardize = FALSE, Age unpenalised) with a different screen:
#   (a) raw p < UV_PVAL, the screen of the frozen panel
#   (b) no pre-screening (LASSO on all genes)
#   (c) BH FDR < FDR_SCREENING, a stricter screen
# and reports lambda.min, lambda.1se and custom_20 (the lambda on the path
# whose gene count is closest to TARGET_NGENES, the default rule of
# derive_tnbc19(), which gives the frozen panel with screen (a)) from each
# fit. Betas are in z-units of SCAN-B train and the test set is z-scored
# with the training mean/SD.
# ==============================================================================

library(survival)
library(glmnet)
library(dplyr, warn.conflicts = FALSE)

source(file.path(here::here(), "scripts", "_config.R"))
source(file.path(SCRIPTS_DIR, "derivation.R"))

counts_train   <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test    <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
uv_results     <- readRDS(file.path(RESULTS_DIR, "uv_cox_results.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))

age_col <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."
age_train <- as.numeric(metadata_train[[age_col]])
age_test  <- as.numeric(metadata_test[[age_col]])
surv_train <- Surv(metadata_train$OS_days, metadata_train$OS_event)
surv_test  <- Surv(metadata_test$OS_days, metadata_test$OS_event)

fit_lasso <- function(screen, label) {
  der <- derive_tnbc19(counts_train, metadata_train$OS_days,
                       metadata_train$OS_event, age_train,
                       screen = screen, uv = uv_results)
  cvfit <- der$cvfit
  cat(sprintf("\n=== %s (%d candidate genes) ===\n", label, length(der$screened)))

  n_min <- sum(coef(cvfit, s = "lambda.min") != 0) - 1
  n_1se <- sum(coef(cvfit, s = "lambda.1se") != 0) - 1
  cat(sprintf("  lambda.min: %d genes, lambda.1se: %d genes, custom_20: %d genes\n",
              n_min, n_1se, length(der$genes)))

  eval_at <- function(lambda) {
    coefs <- lasso_coefs_at(cvfit, lambda)
    nz <- coefs[coefs != 0]
    gb <- names(nz)[names(nz) != "Age"]
    if (length(gb) == 0) return(list(n = 0, genes = character(),
                                     c_train = NA, c_test = NA))
    z_scale <- function(counts) {
      scale(as.matrix(counts[, gb, drop = FALSE]),
            center = der$center[gb], scale = der$scale[gb])
    }
    train_expr <- cbind(z_scale(counts_train), Age = age_train)
    test_expr  <- cbind(z_scale(counts_test),  Age = age_test)
    r_train <- as.numeric(train_expr[, names(nz)] %*% nz)
    r_test  <- as.numeric(test_expr[, names(nz)]  %*% nz)
    list(n = length(gb), genes = gb,
         c_train = survival::concordance(coxph(surv_train ~ r_train))$concordance,
         c_test  = survival::concordance(coxph(surv_test  ~ r_test))$concordance)
  }

  list(label = label,
       lambda.min = eval_at(select_lambda(cvfit, "lambda.min")$lambda),
       lambda.1se = eval_at(select_lambda(cvfit, "lambda.1se")$lambda),
       custom_20  = eval_at(der$lambda))
}

cat("Pre-screening strategies:\n")
cat(sprintf("  (a) raw p<%.2f: %d genes (frozen panel)\n", UV_PVAL,
            sum(!is.na(uv_results$pvalue) & uv_results$pvalue < UV_PVAL)))
cat(sprintf("  (b) all:    %d genes\n", ncol(counts_train)))
cat(sprintf("  (c) BH FDR<%.2f: %d genes\n", FDR_SCREENING,
            sum(!is.na(uv_results$p_adj) & uv_results$p_adj < FDR_SCREENING)))

# Run LASSO for each strategy
res_screened <- fit_lasso("raw_p",  sprintf("(a) Pre-screen raw p<%.2f", UV_PVAL))
res_fdr      <- fit_lasso("bh_fdr", sprintf("(c) Pre-screen BH FDR<%.2f", FDR_SCREENING))
res_all      <- fit_lasso("none",   "(b) No pre-screen")

# Summary table
# Overlap with the frozen panel and the selected genes outside it (symbols),
# so the comparison with TNBC-19 quoted in the text comes from this table
sym_of <- function(ids) {
  s <- suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db, keys = sub("\\..*", "", ids),
    keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
  ifelse(is.na(s) | s == "", ids, unname(s))
}
make_row <- function(res, lam_name) {
  r <- res[[lam_name]]
  extra <- setdiff(r$genes, lasso_signature$gene_versioned)
  data.frame(Strategy = res$label, Lambda = lam_name,
             N_genes = r$n,
             C_train = round(r$c_train, 3),
             C_test  = round(r$c_test, 3),
             N_shared_frozen = length(intersect(r$genes,
                                                lasso_signature$gene_versioned)),
             Genes_not_in_frozen = if (length(extra) == 0) "none" else
               paste(sym_of(extra), collapse = ","))
}
summary_df <- do.call(rbind, lapply(
  list(res_screened, res_fdr, res_all), function(res) {
    do.call(rbind, lapply(c("custom_20", "lambda.min", "lambda.1se"),
                          function(l) make_row(res, l)))
  }))

cat("\n=== Summary table ===\n")
print(summary_df)

# Gene overlap across strategies (using lambda.min)
cat("\n=== Gene overlap (lambda.min) ===\n")
g_screened <- res_screened$lambda.min$genes
g_fdr      <- res_fdr$lambda.min$genes
g_all      <- res_all$lambda.min$genes

cat(sprintf("  Screened (%d) vs All (%d): %d shared (%.1f%% of screened)\n",
            length(g_screened), length(g_all),
            length(intersect(g_screened, g_all)),
            100 * length(intersect(g_screened, g_all)) / length(g_screened)))
cat(sprintf("  Screened (%d) vs FDR (%d): %d shared\n",
            length(g_screened), length(g_fdr),
            length(intersect(g_screened, g_fdr))))

# Overlap with published TNBC-19
n_sig <- nrow(lasso_signature)
cat(sprintf("\n  TNBC-19 vs (a) raw p<%.2f lambda.min: %d/%d shared\n", UV_PVAL,
            length(intersect(lasso_signature$gene_versioned, g_screened)), n_sig))
cat(sprintf("  TNBC-19 vs no-screen lambda.min: %d/%d shared\n",
            length(intersect(lasso_signature$gene_versioned, g_all)), n_sig))
for (res in list(res_screened, res_fdr, res_all)) {
  cat(sprintf("  TNBC-19 vs %s custom_20 (%d genes): %d/%d shared\n",
              res$label, res$custom_20$n,
              length(intersect(lasso_signature$gene_versioned, res$custom_20$genes)),
              n_sig))
}

saveRDS(summary_df, file.path(RESULTS_DIR, "sensitivity_screening.rds"))
write.table(summary_df,
            file.path(RESULTS_DIR, "sensitivity_screening.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
