#!/usr/bin/env Rscript
# ==============================================================================
# Cross-cohort heterogeneity (I^2) of the early-window HR + post-hoc power
#
# Rationale: quantify between-cohort heterogeneity instead of
# asserting a "narrow band" visually, and report the minimum hazard ratio each
# cohort could detect so that non-significant results are read as limited power
# rather than absence of effect.
#
# Reads results/cohort_ph_sensitivity.tsv (period-split HR + events per cohort).
# Reporting-only: runs locally with no raw data. Writes:
#   results/cohort_heterogeneity.tsv     (fixed-effect meta-analysis, I^2)
#   results/power_min_detectable_hr.tsv  (min detectable HR per cohort)
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

CUT_YR <- 5L  # early/late split, must match cohort_ph_sensitivity.R

ph <- read.delim(file.path(RESULTS_DIR, "cohort_ph_sensitivity.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)

# --- Fixed-effect meta-analysis of period-split HRs -------------------------
# Inverse-variance pooling on the log scale with Cochran's Q and I^2. With two
# cohorts, Q (1 df) equals the squared z statistic of the difference between
# their log HRs. The unrounded log HR and SE of cohort_ph_sensitivity.R are
# pooled when present, otherwise both are recovered from the 3-decimal HR and
# CI, which rounds the inputs before the pooled CI is rounded
fe_meta <- function(d, label) {
  unrounded <- all(c("logHR", "se_logHR") %in% names(d)) &&
    !anyNA(d$logHR) && !anyNA(d$se_logHR)
  if (unrounded) {
    theta <- d$logHR
    se    <- d$se_logHR
  } else {
    log_step(sprintf("%s: no unrounded logHR/se_logHR, pooling the 3-decimal HR and CI",
                     label))
    theta <- log(d$HR)
    se    <- (log(d$CI_hi) - log(d$CI_lo)) / (2 * qnorm(0.975))
  }
  w     <- 1 / se^2
  theta_bar <- sum(w * theta) / sum(w)
  Qstat <- sum(w * (theta - theta_bar)^2)
  dfQ   <- length(theta) - 1L
  I2    <- if (Qstat > 0) max(0, (Qstat - dfQ) / Qstat) * 100 else 0
  p_het <- 1 - pchisq(Qstat, dfQ)
  pooled_ci <- exp(theta_bar + c(-1, 1) * qnorm(0.975) * sqrt(1 / sum(w)))
  data.frame(
    Analysis        = label,
    K_cohorts       = length(theta),
    Cohorts         = paste(d$Cohort, collapse = ", "),
    Pooled_HR       = round(exp(theta_bar), 3),
    Pooled_CI_lo    = round(pooled_ci[1], 3),
    Pooled_CI_hi    = round(pooled_ci[2], 3),
    Cochran_Q       = round(Qstat, 3),
    df              = dfQ,
    p_heterogeneity = signif(p_het, 3),
    I2_pct          = round(I2, 1),
    # unrounded pooled estimate for 2-decimal labels: rounding the 3-decimal
    # columns again moves a bound of 1.2349 to 1.235 and then to 1.24
    Pooled_HR_unrounded    = exp(theta_bar),
    Pooled_CI_lo_unrounded = pooled_ci[1],
    Pooled_CI_hi_unrounded = pooled_ci[2],
    Pooled_from = if (unrounded) "unrounded logHR, se_logHR" else "3-decimal HR, CI"
  )
}

# Early window (0-5y): every cohort
early <- ph[ph$Model == sprintf("Period 0-%dy", CUT_YR) & !is.na(ph$HR), ]
het_early <- fe_meta(early,
  "Early-window (0-5y) HR per 1-SD, fixed-effect meta-analysis")

# Late window (5y+): only cohorts with at least 10 late events, the same
# minimum as LATE_MIN_EVENTS in figures_main.R and LATE_MIN in
# wang_validation.R. Its Q p-value is the test of their difference.
LATE_MIN_EVENTS <- 10L
late <- ph[ph$Model == sprintf("Period %dy+", CUT_YR) & !is.na(ph$HR) &
             ph$Events >= LATE_MIN_EVENTS, ]
het_late <- if (nrow(late) >= 2) fe_meta(late,
  "Late-window (5y+) HR per 1-SD, cohorts with >= 10 late events, difference test") else NULL

het_tbl <- rbind(het_early, het_late)
write.table(het_tbl, file.path(RESULTS_DIR, "cohort_heterogeneity.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
log_step(sprintf("Heterogeneity: I2=%.1f%%, Q p=%.3f, pooled HR=%.3f (%.3f-%.3f)",
                 het_early$I2_pct, het_early$p_heterogeneity, het_early$Pooled_HR,
                 het_early$Pooled_CI_lo, het_early$Pooled_CI_hi))
if (!is.null(het_late))
  log_step(sprintf("Late window (%s): difference p=%.3f",
                   het_late$Cohorts, het_late$p_heterogeneity))

# --- Post-hoc minimum detectable HR per cohort ------------------------------
# Continuous covariate standardized to SD=1 (HR per 1-SD). Schoenfeld/Hsieh:
# events = (z_{1-a/2} + z_{power})^2 / (log HR)^2  =>  HR_min = exp(z / sqrt(D)).
std <- ph[ph$Model == "Standard Cox",
          c("Cohort", "Endpoint", "Events", "HR", "p")]
std <- std[!duplicated(std$Cohort), ]
min_hr <- function(events, power) exp((qnorm(0.975) + qnorm(power)) / sqrt(events))
std$HR_min_detectable_80 <- round(min_hr(std$Events, 0.80), 2)
std$HR_min_detectable_90 <- round(min_hr(std$Events, 0.90), 2)
std$Powered_80 <- std$HR >= std$HR_min_detectable_80
write.table(std, file.path(RESULTS_DIR, "power_min_detectable_hr.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
log_step("Saved: power_min_detectable_hr.tsv")
print(std, row.names = FALSE)
