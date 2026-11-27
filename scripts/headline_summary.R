#!/usr/bin/env Rscript
# ==============================================================================
# Headline summary table for manuscript (TRIPOD-compliant single source of truth)
#
# Rationale: nested 10-fold CV on SCAN-B gives the HONEST primary
# estimate of discrimination, with single-split test-set C as confirmatory
# and TCGA+METABRIC as external validation. This script assembles one
# manuscript-ready table with:
#   - Internal CV (nested 10-fold on SCAN-B full)
#   - Single-split test (SCAN-B test) as confirmatory
#   - External (TCGA, METABRIC, and FUSCC and Wang 2024 when their results
#     are present)
#   - Calibration slope (pre and post recalibration)
#   - HR per 1-SD of risk score
#   - C-index of PAM50 and OncotypeDX in SCAN-B test, TCGA and METABRIC
#
# Outputs:
#   results/headline_summary.tsv
#   results/headline_summary.rds
# ==============================================================================

library(dplyr, warn.conflicts = FALSE)

PROJECT_ROOT <- here::here()
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")

read_tsv <- function(path) {
  read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
}

nested_cv   <- read_tsv(file.path(RESULTS_DIR, "nested_cv_cindex.tsv"))
val_sum     <- read_tsv(file.path(RESULTS_DIR, "validation_summary.tsv"))
hr_sd       <- read_tsv(file.path(RESULTS_DIR, "hr_per_sd.tsv"))
cal_slope   <- read_tsv(file.path(RESULTS_DIR, "calibration_slope.tsv"))
recal_slope <- read_tsv(file.path(RESULTS_DIR, "recalibration_slopes.tsv"))
bench_prim  <- read_tsv(file.path(RESULTS_DIR, "benchmark_primary.tsv"))
# FUSCC: optional (present only if fuscc_validation.R has been run)
fuscc_val   <- if (file.exists(file.path(RESULTS_DIR, "validation_fuscc.tsv")))
                 read_tsv(file.path(RESULTS_DIR, "validation_fuscc.tsv")) else NULL
fuscc_hr    <- if (file.exists(file.path(RESULTS_DIR, "fuscc_hr_per_sd.tsv")))
                 read_tsv(file.path(RESULTS_DIR, "fuscc_hr_per_sd.tsv")) else NULL
fuscc_slope <- if (file.exists(file.path(RESULTS_DIR, "fuscc_calibration_slope.tsv")))
                 read_tsv(file.path(RESULTS_DIR, "fuscc_calibration_slope.tsv")) else NULL
# Wang 2024: optional (present only if wang_validation.R has been run)
wang_val    <- if (file.exists(file.path(RESULTS_DIR, "wang_validation.tsv")))
                 read_tsv(file.path(RESULTS_DIR, "wang_validation.tsv")) else NULL

# --- Nested CV headline row -------------------------------------------------

nested_c <- as.numeric(nested_cv$Value[nested_cv$Metric == "Pooled C-index (genes only)"])
nested_lo <- as.numeric(nested_cv$Value[nested_cv$Metric == "Pooled 95% CI lower (genes only)"])
nested_hi <- as.numeric(nested_cv$Value[nested_cv$Metric == "Pooled 95% CI upper (genes only)"])
nested_mean <- as.numeric(nested_cv$Value[nested_cv$Metric == "Per-fold C-index mean (genes only)"])
nested_sd   <- as.numeric(nested_cv$Value[nested_cv$Metric == "Per-fold C-index SD (genes only)"])

# --- Assemble per-cohort headline -------------------------------------------

headline <- data.frame(
  Stage   = character(), Cohort = character(),
  N = integer(), Events = integer(),
  C_index = numeric(), C_lo = numeric(), C_hi = numeric(),
  HR_per_SD = numeric(), HR_SD_lo = numeric(), HR_SD_hi = numeric(),
  HR_SD_p   = numeric(),
  Cal_slope_pre  = numeric(), Cal_slope_pre_lo = numeric(),
  Cal_slope_pre_hi = numeric(),
  Cal_slope_post = numeric(),
  Endpoint = character(),
  Strength = character(),
  stringsAsFactors = FALSE
)

# Categorise evidence strength. Applied per row after assembling the table.
#   CONFIRMATORY_STRONG: HR/SD p < 0.01 and C-index lower CI > 0.55
#   CONFIRMATORY_MODERATE: HR/SD p < 0.05 and C-index lower CI > 0.50
#   MARGINAL: otherwise HR/SD p < 0.10 (e.g. p < 0.05 with the C-index lower
#             CI not above 0.50, or 0.05 <= p < 0.10)
#   NS: HR/SD p >= 0.10
#   INTERNAL_CV: nested CV baseline (no p-value reported)
# The rule is applied to unrounded values: a C-index bound written as 0.550
# may be 0.5503, which is STRONG. An input is taken from the
# <column>_unrounded companion column when the upstream TSV carries one. A
# value only available rounded is accepted when rounding cannot have moved
# it across a threshold. Otherwise the script stops.
rule_value <- function(d, col) {
  raw <- paste0(col, "_unrounded")
  if (raw %in% names(d)) d[[raw]] else d[[col]]
}
# Half a unit in the last significant digit of a value read from a TSV, the
# most that rounding can have moved it (negligible for an unrounded double)
rounding_halfwidth <- function(x) {
  if (is.na(x) || x == 0) return(0)
  s <- which(abs(signif(x, 1:15) - x) <= 1e-12 * abs(x))[1]
  if (is.na(s)) return(0)
  0.5 * 10^(floor(log10(abs(x))) - s + 1)
}
strength_rule <- function(c_lo, hr_p) {
  if (hr_p < 0.01 && !is.na(c_lo) && c_lo > 0.55) return("CONFIRMATORY_STRONG")
  if (hr_p < 0.05 && !is.na(c_lo) && c_lo > 0.50) return("CONFIRMATORY_MODERATE")
  if (hr_p < 0.10) return("MARGINAL")
  "NS"
}
classify_strength <- function(c_lo, hr_p, row) {
  # Defensive: length-zero inputs -> NA
  if (length(hr_p) == 0 || length(c_lo) == 0) return(NA_character_)
  hr_p <- hr_p[1]; c_lo <- c_lo[1]
  if (is.na(hr_p)) return("INTERNAL_CV")
  # The label rises with c_lo and falls with hr_p, so the two corners of the
  # rounding box bound every label the unrounded values can give
  h_c <- rounding_halfwidth(c_lo); h_p <- rounding_halfwidth(hr_p)
  weakest   <- strength_rule(c_lo - h_c, hr_p + h_p)
  strongest <- strength_rule(c_lo + h_c, hr_p - h_p)
  if (weakest != strongest) {
    stop(sprintf(paste0("Strength of '%s' depends on rounding (C-index lower ",
                        "bound %s, p %s, label %s or %s). The upstream TSV ",
                        "must carry the unrounded value in a <column>_unrounded ",
                        "column."), row, format(c_lo), format(hr_p),
                 weakest, strongest), call. = FALSE)
  }
  weakest
}

# Row 1: Nested 10-fold CV (primary internal)
headline <- rbind(headline, data.frame(
  Stage = "Internal (primary)",
  Cohort = "SCAN-B full - nested 10-fold CV",
  N = as.integer(sum(val_sum$N[1:2])),
  Events = as.integer(sum(val_sum$Events[1:2])),
  C_index = nested_c, C_lo = nested_lo, C_hi = nested_hi,
  HR_per_SD = NA, HR_SD_lo = NA, HR_SD_hi = NA, HR_SD_p = NA,
  Cal_slope_pre = NA, Cal_slope_pre_lo = NA, Cal_slope_pre_hi = NA,
  Cal_slope_post = NA,
  Endpoint = "OS",
  Strength = "INTERNAL_CV"
))

# Row 2: SCAN-B test (confirmatory single-split)
test_hr  <- hr_sd[hr_sd$Cohort == "SCAN-B_test", ]
test_cal <- cal_slope[cal_slope$Cohort == "SCAN-B_test", ]
test_rec <- recal_slope[recal_slope$Cohort == "SCAN-B_test" &
                         recal_slope$Stage == "post", ]
test_bench <- bench_prim[bench_prim$Cohort == "SCAN-B_test" &
                          bench_prim$Signature == "TNBC_19", ]
headline <- rbind(headline, data.frame(
  Stage = "Internal (confirmatory)",
  Cohort = "SCAN-B test (single split)",
  N = as.integer(val_sum$N[val_sum$Cohort == "SCAN-B test"]),
  Events = as.integer(val_sum$Events[val_sum$Cohort == "SCAN-B test"]),
  C_index = test_bench$C,
  C_lo    = test_bench$CI_lo,
  C_hi    = test_bench$CI_up,
  HR_per_SD = test_hr$HR_per_SD,
  HR_SD_lo  = test_hr$CI_lo,
  HR_SD_hi  = test_hr$CI_hi,
  HR_SD_p   = test_hr$p,
  Cal_slope_pre = test_cal$Slope,
  Cal_slope_pre_lo = test_cal$CI_lo,
  Cal_slope_pre_hi = test_cal$CI_hi,
  Cal_slope_post = test_rec$Slope,
  Endpoint = "OS",
  Strength = classify_strength(rule_value(test_bench, "CI_lo"),
                               rule_value(test_hr, "p"), "SCAN-B test")
))

# Row 3: TCGA (external)
tcga_hr  <- hr_sd[hr_sd$Cohort == "TCGA", ]
tcga_cal <- cal_slope[cal_slope$Cohort == "TCGA", ]
tcga_rec <- recal_slope[recal_slope$Cohort == "TCGA" &
                         recal_slope$Stage == "post", ]
tcga_bench <- bench_prim[bench_prim$Cohort == "TCGA" &
                          bench_prim$Signature == "TNBC_19", ]
tcga_val_row <- val_sum[val_sum$Cohort == "TCGA-BRCA TNBC IHC", ]
headline <- rbind(headline, data.frame(
  Stage = "External",
  Cohort = "TCGA TNBC IHC",
  N = as.integer(tcga_val_row$N),
  Events = as.integer(tcga_val_row$Events),
  C_index = tcga_bench$C,
  C_lo    = tcga_bench$CI_lo,
  C_hi    = tcga_bench$CI_up,
  HR_per_SD = tcga_hr$HR_per_SD,
  HR_SD_lo  = tcga_hr$CI_lo,
  HR_SD_hi  = tcga_hr$CI_hi,
  HR_SD_p   = tcga_hr$p,
  Cal_slope_pre = tcga_cal$Slope,
  Cal_slope_pre_lo = tcga_cal$CI_lo,
  Cal_slope_pre_hi = tcga_cal$CI_hi,
  Cal_slope_post = tcga_rec$Slope,
  Endpoint = "OS",
  Strength = classify_strength(rule_value(tcga_bench, "CI_lo"),
                               rule_value(tcga_hr, "p"), "TCGA")
))

# Row 4: METABRIC (external, full cBioPortal profile, 18/19 signature genes)
met_hr  <- hr_sd[hr_sd$Cohort == "METABRIC", ]
met_cal <- cal_slope[cal_slope$Cohort == "METABRIC", ]
met_rec <- recal_slope[recal_slope$Cohort == "METABRIC" &
                        recal_slope$Stage == "post", ]
met_bench <- bench_prim[bench_prim$Cohort == "METABRIC" &
                         bench_prim$Signature == "TNBC_19", ]
met_val_row <- val_sum[grep("METABRIC", val_sum$Cohort), ]
headline <- rbind(headline, data.frame(
  Stage = "External",
  Cohort = "METABRIC TNBC IHC",
  N = as.integer(met_val_row$N),
  Events = as.integer(met_val_row$Events),
  C_index = met_bench$C,
  C_lo    = met_bench$CI_lo,
  C_hi    = met_bench$CI_up,
  HR_per_SD = met_hr$HR_per_SD,
  HR_SD_lo  = met_hr$CI_lo,
  HR_SD_hi  = met_hr$CI_hi,
  HR_SD_p   = met_hr$p,
  Cal_slope_pre = met_cal$Slope,
  Cal_slope_pre_lo = met_cal$CI_lo,
  Cal_slope_pre_hi = met_cal$CI_hi,
  Cal_slope_post = met_rec$Slope,
  Endpoint = "OS",
  Strength = classify_strength(rule_value(met_bench, "CI_lo"),
                               rule_value(met_hr, "p"), "METABRIC")
))

# Row 5: FUSCC (external, RFS endpoint) -- only if available
if (!is.null(fuscc_val) && !is.null(fuscc_hr) && !is.null(fuscc_slope)) {
  headline <- rbind(headline, data.frame(
    Stage = "External (RFS endpoint)",
    Cohort = "FUSCC-TNBC (19/19 genes)",
    N = as.integer(fuscc_val$N),
    Events = as.integer(fuscc_val$Events),
    C_index = fuscc_val$C_index,
    C_lo    = fuscc_val$CI_lower,
    C_hi    = fuscc_val$CI_upper,
    HR_per_SD = fuscc_hr$HR_per_SD,
    HR_SD_lo  = fuscc_hr$CI_lo,
    HR_SD_hi  = fuscc_hr$CI_hi,
    HR_SD_p   = fuscc_hr$p,
    Cal_slope_pre = fuscc_slope$Slope,
    Cal_slope_pre_lo = fuscc_slope$CI_lo,
    Cal_slope_pre_hi = fuscc_slope$CI_hi,
    Cal_slope_post = 1,
    Endpoint = "RFS",
    Strength = classify_strength(rule_value(fuscc_val, "CI_lower"),
                                 rule_value(fuscc_hr, "p"), "FUSCC")
  ))
}

# Row 6: Wang 2024 (supportive external OS) -- only if available. Aggregate
# rows of wang_validation.tsv. Calibration is not part of the Wang analysis,
# so the slope columns stay NA.
if (!is.null(wang_val)) {
  wang_hr <- wang_val[wang_val$analysis == "primary", ]
  wang_c  <- wang_val[wang_val$analysis == "primary directional C", ]
  stopifnot(nrow(wang_hr) == 1, nrow(wang_c) == 1)
  headline <- rbind(headline, data.frame(
    Stage = "External (supportive, OS)",
    Cohort = "Wang 2024 (19/19 genes)",
    N = as.integer(wang_hr$n),
    Events = as.integer(wang_hr$events),
    C_index = wang_c$estimate,
    C_lo    = wang_c$ci_lo,
    C_hi    = wang_c$ci_hi,
    HR_per_SD = wang_hr$estimate,
    HR_SD_lo  = wang_hr$ci_lo,
    HR_SD_hi  = wang_hr$ci_hi,
    HR_SD_p   = wang_hr$p,
    Cal_slope_pre = NA_real_, Cal_slope_pre_lo = NA_real_,
    Cal_slope_pre_hi = NA_real_, Cal_slope_post = NA_real_,
    Endpoint = "OS",
    Strength = classify_strength(rule_value(wang_c, "ci_lo"),
                                 rule_value(wang_hr, "p"), "Wang 2024")
  ))
}

# --- Head-to-head vs PAM50 / OncotypeDX -------------------------------------
# Primary method, as in benchmark_primary.tsv (figure_benchmark_forest.R,
# the rows of Figure 1B): PC1 with external scaling for both assays, one row
# per assay and cohort. benchmark_primary.tsv has the column names of
# benchmark_fair.tsv (C, CI_lo, CI_up, p, CI_lo_unrounded) and the cohort
# keys with an underscore. HR_SD_p of these rows holds the median-split
# log-rank p of the score (column p), and Strength is computed from it.
# classify_strength() does not look at the direction of C: a benchmark row
# with C below 0.5 and p < 0.10 is labelled MARGINAL, which is not evidence
# in favour of that assay.

keep_sigs <- c("PAM50", "OncotypeDX")
for (sig in keep_sigs) {
  for (co_key in c("SCAN-B_test", "TCGA", "METABRIC")) {
    r <- bench_prim[bench_prim$Signature == sig & bench_prim$Cohort == co_key, ]
    stopifnot(nrow(r) == 1, r$Method == "PC1", !is.na(r$C))
    # Map to validation_summary cohort label
    val_row <- switch(co_key,
      "SCAN-B_test" = val_sum[val_sum$Cohort == "SCAN-B test", ],
      "TCGA"        = val_sum[val_sum$Cohort == "TCGA-BRCA TNBC IHC", ],
      "METABRIC"    = val_sum[grep("METABRIC", val_sum$Cohort), ])
    stopifnot(nrow(val_row) == 1)
    headline <- rbind(headline, data.frame(
      Stage   = sprintf("Benchmark (%s)", sig),
      Cohort  = sub("_", " ", co_key),
      N = as.integer(val_row$N),
      Events = as.integer(val_row$Events),
      C_index = r$C, C_lo = r$CI_lo, C_hi = r$CI_up,
      HR_per_SD = NA_real_, HR_SD_lo = NA_real_, HR_SD_hi = NA_real_,
      HR_SD_p = r$p,
      Cal_slope_pre = NA_real_, Cal_slope_pre_lo = NA_real_,
      Cal_slope_pre_hi = NA_real_, Cal_slope_post = NA_real_,
      Endpoint = "OS",
      Strength = classify_strength(rule_value(r, "CI_lo"), r$p,
                                   sprintf("%s %s", sig, co_key))
    ))
  }
}

# Round for display
numcols <- c("C_index", "C_lo", "C_hi",
             "HR_per_SD", "HR_SD_lo", "HR_SD_hi",
             "Cal_slope_pre", "Cal_slope_pre_lo", "Cal_slope_pre_hi",
             "Cal_slope_post")
headline[numcols] <- lapply(headline[numcols], function(x) round(x, 3))
headline$HR_SD_p <- signif(headline$HR_SD_p, 3)

cat("=== Manuscript headline table ===\n")
print(headline)

# Also report per-fold variability for nested CV
cat(sprintf("\nNested 10-fold CV (SCAN-B full): mean per-fold C = %.3f +/- %.3f\n",
            nested_mean, nested_sd))

# --- Save -------------------------------------------------------------------

saveRDS(headline, file.path(RESULTS_DIR, "headline_summary.rds"))
write.table(headline, file.path(RESULTS_DIR, "headline_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
