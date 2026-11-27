#!/usr/bin/env Rscript
# ==============================================================================
# Global BH correction across all hypothesis tests that contribute to a
# reportable claim in the manuscript.
#
# Rationale: each module keeps its raw p-values, and the FDR is computed
# once, at the end, over the union of the pooled test families. This
# script is that final step.
#
# Pooled tests (primary contributors to the narrative):
#   - Gene-level univariate Cox screening (uv_cox_results)
#   - TF-level univariate Cox in each cohort (tf_univariate_cox*)
#   - Immune cell-level univariate Cox (immune_cox_univariate)
#
# NOT pooled (different families, reported separately):
#   - Enrichment (clusterProfiler already applies BH within each ontology)
#   - Benchmark C-index comparisons (different inference, not p-values)
#   - Calibration slope tests (secondary diagnostics)
#
# Outputs:
#   results/global_bh_tests.rds  (one row per test, with p_raw and p_bh_global)
#   results/global_bh_tests.tsv
#   results/global_bh_summary.tsv (counts by source x threshold)
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(dplyr, warn.conflicts = FALSE)
})

log_step("=== Global BH across primary test families ===")

safe_read <- function(path, cols_pval) {
  if (!file.exists(path)) {
    log_step(sprintf("  (skip, not found: %s)", basename(path)))
    return(NULL)
  }
  x <- readRDS(path)
  if (is.null(x) || !is.data.frame(x) || nrow(x) == 0) return(NULL)
  pcol <- intersect(cols_pval, names(x))
  if (length(pcol) == 0) return(NULL)
  data.frame(source = basename(path),
             feature = if ("gene" %in% names(x)) x$gene
                       else if ("TF" %in% names(x)) x$TF
                       else if ("cell_type" %in% names(x)) x$cell_type
                       else if ("Variable" %in% names(x)) x$Variable
                       else seq_len(nrow(x)),
             p_raw = suppressWarnings(as.numeric(x[[pcol[1]]])),
             stringsAsFactors = FALSE)
}

sources <- list(
  gene_uv_scanb    = file.path(RESULTS_DIR, "uv_cox_results.rds"),
  tf_uv_scanb      = file.path(RESULTS_DIR, "tf_univariate_cox.rds"),
  tf_uv_tcga       = file.path(RESULTS_DIR, "tf_univariate_cox_tcga.rds"),
  tf_uv_metabric   = file.path(RESULTS_DIR, "tf_univariate_cox_metabric.rds"),
  immune_uv_scanb  = file.path(RESULTS_DIR, "immune_cox_univariate.rds")
)
pcols <- c("pvalue", "p_value", "p")

pooled <- do.call(rbind, Map(function(src, path) {
  df <- safe_read(path, pcols)
  if (is.null(df)) return(NULL)
  df$test_family <- src
  df
}, names(sources), sources))

if (is.null(pooled) || nrow(pooled) == 0) {
  log_step("No test results available; skipping global BH.")
  quit(status = 0L)
}

pooled <- pooled[!is.na(pooled$p_raw), ]
log_step(sprintf("Pooled %d tests from %d families:",
                 nrow(pooled), length(unique(pooled$test_family))))
print(table(pooled$test_family))

# Global BH over the entire pool
pooled$p_bh_global  <- p.adjust(pooled$p_raw, method = "BH")
# And also Bonferroni for comparison (stricter)
pooled$p_bonf_global <- p.adjust(pooled$p_raw, method = "bonferroni")

# --- Summary: counts passing at various thresholds --------------------------

thresholds <- c(0.05, 0.10)
summary_tbl <- do.call(rbind, lapply(unique(pooled$test_family), function(fam) {
  sub <- pooled[pooled$test_family == fam, ]
  data.frame(test_family = fam, n_tests = nrow(sub),
             n_raw_p05    = sum(sub$p_raw < 0.05),
             n_bh_local05 = sum(p.adjust(sub$p_raw, "BH") < 0.05),
             n_bh_global05 = sum(sub$p_bh_global < 0.05),
             n_bh_global10 = sum(sub$p_bh_global < 0.10),
             n_bonf_global05 = sum(sub$p_bonf_global < 0.05))
}))
totals <- data.frame(test_family = "TOTAL",
                      n_tests = nrow(pooled),
                      n_raw_p05 = sum(pooled$p_raw < 0.05),
                      n_bh_local05 = NA_integer_,
                      n_bh_global05 = sum(pooled$p_bh_global < 0.05),
                      n_bh_global10 = sum(pooled$p_bh_global < 0.10),
                      n_bonf_global05 = sum(pooled$p_bonf_global < 0.05))
summary_tbl <- rbind(summary_tbl, totals)
log_step("Counts by family:")
print(summary_tbl)

# --- Save ------------------------------------------------------------------

saveRDS(pooled, file.path(RESULTS_DIR, "global_bh_tests.rds"))
write.table(pooled, file.path(RESULTS_DIR, "global_bh_tests.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(summary_tbl, file.path(RESULTS_DIR, "global_bh_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

log_step("Done.")
