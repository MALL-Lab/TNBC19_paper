#!/usr/bin/env Rscript
# ==============================================================================
# Multivariable Cox: signature vs clinical variables
# Rationale: test independence from clinical variables and added value
# Tests whether TNBC-19 risk score adds prognostic value beyond
# age + pT (stage) + NHG (grade, G3 vs G1-2) + LN (nodal)
# SCAN-B models are fitted on the full SCAN-B cohort (train + test pooled),
# so every SCAN-B metric below is in-sample. METABRIC gives the external
# sensitivity analysis with the same added-value metrics.
# ==============================================================================

library(survival)
library(splines)
library(dplyr, warn.conflicts = FALSE)

# PROJECT_ROOT, RESULTS_DIR and read_metabric_expression()
source(file.path(here::here(), "scripts", "_config.R"))

# --- Load data ---------------------------------------------------------------

counts_train    <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test     <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train  <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test   <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

age_col <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."

# --- Compute LASSO risk score on full cohort --------------------------------
# Full SCAN-B cohort = train + test pooled. 80% of these patients were used
# to derive the signature, so the SCAN-B models below are in-sample.

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]

counts_all <- rbind(counts_train, counts_test)
metadata_all <- rbind(metadata_train, metadata_test)

sig_expr <- as.matrix(counts_all[, names(gene_betas)])
sig_expr <- scale(sig_expr,
                  center = train_scaling$center, scale = train_scaling$scale)
risk_score <- as.numeric(sig_expr %*% gene_betas)
metadata_all$risk_score <- risk_score

# --- Build clinical model frame ---------------------------------------------

df <- data.frame(
  OS_days    = metadata_all$OS_days,
  OS_event   = metadata_all$OS_event,
  risk_score = risk_score,
  age        = as.numeric(metadata_all[[age_col]]),
  pT         = metadata_all$pT,
  # Grade collapsed to G3 vs G1-2: only 8 G1 patients in the complete-case
  # set, too few for a stable G1 estimate in a 3-level factor
  NHG        = factor(ifelse(metadata_all$NHG == 3, "G3", "G1-2"),
                      levels = c("G1-2", "G3")),
  LN         = metadata_all$LN,
  stringsAsFactors = FALSE
)

# Collapse pT to T1/T2/T3+ to reduce factor levels
df$pT_grouped <- case_when(
  grepl("^T1", df$pT) ~ "T1",
  df$pT == "T2"       ~ "T2",
  df$pT %in% c("T3", "T4") ~ "T3plus",
  TRUE                ~ NA_character_
)
df$pT_grouped <- factor(df$pT_grouped, levels = c("T1", "T2", "T3plus"))

cat("=== Multivariable Cox in the full SCAN-B cohort (train + test pooled, in-sample) ===\n")
cat(sprintf("Total patients: %d, with complete clinical data: %d\n",
            nrow(df), sum(complete.cases(df[, c("OS_days","OS_event","age",
                                                "pT_grouped","NHG","LN")]))))

df_complete <- df[complete.cases(df[, c("OS_days", "OS_event", "risk_score",
                                        "age", "pT_grouped", "NHG", "LN")]), ]
cat(sprintf("Using %d patients (%d events) of the full SCAN-B cohort for multivariable analysis\n",
            nrow(df_complete), sum(df_complete$OS_event)))

# --- Models ------------------------------------------------------------------

surv <- Surv(df_complete$OS_days, df_complete$OS_event)

# Standardize risk_score to SD=1 so HR reports "per 1-SD increase"
# (raw risk_score scale depends on sum of LASSO betas and is not comparable
#  across cohorts; reporting HR per 1-SD is the Royston & Altman standard).
# The SD is that of the TRAINING risk score, computed exactly as in
# nomogram.R, so both scripts and the manuscript share one scale.
risk_train_only <- as.numeric(
  scale(as.matrix(counts_train[, names(gene_betas)]),
        center = train_scaling$center,
        scale = train_scaling$scale) %*% gene_betas)
rs_sd_train <- sd(risk_train_only)
df_complete$risk_score_std <- df_complete$risk_score / rs_sd_train

# Age as natural cubic spline (df=3, 2 internal knots + boundary), which
# captures a non-linear hazard at the age extremes without binning.
mod_null  <- coxph(surv ~ 1, data = df_complete)
mod_clin  <- coxph(surv ~ ns(age, df = 3) + pT_grouped + NHG + LN,
                   data = df_complete)
mod_sig   <- coxph(surv ~ risk_score_std, data = df_complete)
mod_full  <- coxph(surv ~ risk_score_std + ns(age, df = 3) +
                          pT_grouped + NHG + LN,
                   data = df_complete)

# Sanity check: spline vs linear age (likelihood-ratio for non-linearity)
mod_clin_lin <- coxph(surv ~ age + pT_grouped + NHG + LN, data = df_complete)
cat("\n--- Age non-linearity test (linear vs spline) ---\n")
print(anova(mod_clin_lin, mod_clin))

cat("\n--- Clinical-only model ---\n")
print(summary(mod_clin))

cat("\n--- Signature-only model ---\n")
print(summary(mod_sig))

cat("\n--- Full model (signature + clinical) ---\n")
print(summary(mod_full))

# --- Likelihood ratio tests --------------------------------------------------

cat("\n=== Likelihood ratio tests ===\n")

lrt_sig_vs_clin <- anova(mod_clin, mod_full)
cat("\nClinical vs Clinical+Signature (does signature add value?):\n")
print(lrt_sig_vs_clin)

lrt_clin_vs_sig <- anova(mod_sig, mod_full)
cat("\nSignature vs Signature+Clinical (do clinicals add value to signature?):\n")
print(lrt_clin_vs_sig)

# --- Model performance --------------------------------------------------------

cat("\n=== Concordance (C-index) comparison, full SCAN-B (in-sample) ===\n")

models <- list(
  "Clinical only"        = mod_clin,
  "Signature only"       = mod_sig,
  "Signature + clinical" = mod_full
)

perf <- do.call(rbind, lapply(names(models), function(nm) {
  m <- models[[nm]]
  conc <- survival::concordance(m)
  data.frame(Model = nm,
             N_covariates = length(coef(m)),
             C_index  = round(conc$concordance, 3),
             C_lower  = round(conc$concordance - 1.96 * sqrt(conc$var), 3),
             C_upper  = round(conc$concordance + 1.96 * sqrt(conc$var), 3),
             AIC      = round(AIC(m), 1),
             BIC      = round(BIC(m), 1),
             logLik   = round(as.numeric(logLik(m)), 1))
}))
print(perf)

# --- Coefficient table: every term of the three SCAN-B models ---------------
# HR with Wald 95% CI on the log scale (beta +/- 1.96 SE) and Wald p, kept
# unrounded. The Figure 4A forest (figures_main.R) reads this table, so the
# manuscript and the figure share one source.

cox_terms <- function(m, model) {
  s  <- summary(m)$coefficients
  b  <- s[, "coef"]
  se <- s[, "se(coef)"]
  data.frame(model  = model,
             term   = rownames(s),
             HR     = exp(b),
             CI_lo  = exp(b - 1.96 * se),
             CI_hi  = exp(b + 1.96 * se),
             p      = s[, "Pr(>|z|)"],
             N      = m$n,
             events = m$nevent,
             row.names = NULL)
}
coef_tbl <- do.call(rbind, lapply(names(models), function(nm)
  cox_terms(models[[nm]], nm)))

# --- Cross-check: is risk_score significant in full model? ------------------

cat("\n=== Interpretation ===\n")
rs_coef <- coef(mod_full)["risk_score_std"]
rs_p    <- summary(mod_full)$coefficients["risk_score_std", "Pr(>|z|)"]
rs_hr   <- exp(rs_coef)
rs_ci   <- summary(mod_full)$conf.int["risk_score_std",
                                      c("lower .95", "upper .95")]

cat(sprintf("Risk score (per 1-SD) in full multivariable model:\n"))
cat(sprintf("  SD(risk_score) in training = %.3f\n", rs_sd_train))
cat(sprintf("  HR per 1-SD = %.3f [%.3f - %.3f], p = %.2e\n",
            rs_hr, rs_ci[1], rs_ci[2], rs_p))

if (rs_p < 0.05) {
  cat("  -> Signature is INDEPENDENTLY prognostic of clinical variables.\n")
} else {
  cat("  -> Signature is NOT independently prognostic.\n")
}

# --- Formal delta-C test (paired bootstrap): Signature+Clinical vs Clinical-
#     A formal test of added prognostic value, beyond comparing two C
#     values. Uses paired bootstrap (B=1000) to construct a confidence
#     interval and p-value for the observed ΔC (one-sided, H0: ΔC<=0).

cat("\n=== Delta C-index test, full SCAN-B in-sample (paired bootstrap B=1000) ===\n")
set.seed(55)
B <- 1000
n <- nrow(df_complete)
lp_clin <- predict(mod_clin, type = "lp")
lp_full <- predict(mod_full, type = "lp")

dc_boot <- replicate(B, {
  idx <- sample.int(n, replace = TRUE)
  surv_b <- Surv(df_complete$OS_days[idx], df_complete$OS_event[idx])
  c_c <- tryCatch(
    survival::concordance(coxph(surv_b ~ lp_clin[idx]))$concordance,
    error = function(e) NA)
  c_f <- tryCatch(
    survival::concordance(coxph(surv_b ~ lp_full[idx]))$concordance,
    error = function(e) NA)
  c_f - c_c
})
dc_boot <- dc_boot[!is.na(dc_boot)]
delta_c_obs <- survival::concordance(mod_full)$concordance -
               survival::concordance(mod_clin)$concordance
# One-sided p (H0: ΔC <= 0): proportion of bootstrap ΔC <= 0
p_delta <- mean(dc_boot <= 0)

cat(sprintf("  Observed ΔC = %.3f\n", delta_c_obs))
cat(sprintf("  Bootstrap 95%% CI = [%.3f, %.3f]\n",
            quantile(dc_boot, 0.025),
            quantile(dc_boot, 0.975)))
cat(sprintf("  One-sided p (H0: ΔC<=0) = %.4f\n", p_delta))

# --- Survival NRI / IDI at 5 years via IPCW (Pencina-Uno, survIDINRI) -------
# Why IPCW: dropping the patients censored before 5 years would bias the
# estimand. survIDINRI::IDI.INF uses inverse probability of censoring
# weighting (IPCW) to handle censoring without dropping, and returns
# bootstrap CIs for IDI, continuous-NRI and median NRI.

cat("\n=== IPCW NRI / IDI at 5 years, full SCAN-B in-sample (survIDINRI, npert=1000) ===\n")
t_target <- 5 * 365.25

if (requireNamespace("survIDINRI", quietly = TRUE)) {
  library(survIDINRI)
  mm_clin <- model.matrix(~ ns(age, df = 3) + pT_grouped + NHG + LN,
                          data = df_complete)[, -1]
  mm_full <- model.matrix(~ risk_score_std + ns(age, df = 3) +
                            pT_grouped + NHG + LN,
                          data = df_complete)[, -1]
  indat   <- as.matrix(cbind(time  = df_complete$OS_days,
                             event = df_complete$OS_event))
  set.seed(55)
  idi_inf <- IDI.INF(
    indata = indat, covs0 = mm_clin, covs1 = mm_full,
    t0 = t_target, npert = 1000, seed1 = 55
  )
  # survIDINRI returns list with M1 (IDI), M2 (cont NRI), M3 (median NRI)
  nri_events     <- NA  # survIDINRI integrates events/nonevents in cont-NRI
  nri_nonevents  <- NA
  nri_continuous <- idi_inf$m2[1]
  nri_cont_lo    <- idi_inf$m2[2]
  nri_cont_hi    <- idi_inf$m2[3]
  idi_total      <- idi_inf$m1[1]
  idi_lo         <- idi_inf$m1[2]
  idi_hi         <- idi_inf$m1[3]
  nri_median     <- idi_inf$m3[1]
  nri_med_lo     <- idi_inf$m3[2]
  nri_med_hi     <- idi_inf$m3[3]
  cat(sprintf("  IDI (IPCW)       = %.3f [%.3f - %.3f]\n",
              idi_total, idi_lo, idi_hi))
  cat(sprintf("  Continuous NRI   = %.3f [%.3f - %.3f]\n",
              nri_continuous, nri_cont_lo, nri_cont_hi))
  cat(sprintf("  Median NRI       = %.3f [%.3f - %.3f]\n",
              nri_median, nri_med_lo, nri_med_hi))
  idi_events    <- NA  # not provided by IDI.INF (summary-level metrics only)
  idi_nonevents <- NA
} else {
  cat("  survIDINRI not installed; skipping IPCW NRI/IDI.\n")
  nri_events <- nri_nonevents <- nri_continuous <- nri_cont_lo <-
    nri_cont_hi <- idi_total <- idi_lo <- idi_hi <- nri_median <-
    nri_med_lo <- nri_med_hi <- idi_events <- idi_nonevents <- NA
}

reclass_tbl <- data.frame(
  Metric = c("Delta C-index (full - clinical)",
             "Delta C 95% CI lower",
             "Delta C 95% CI upper",
             "Delta C p (one-sided, H0: deltaC<=0)",
             "IPCW continuous NRI",
             "IPCW continuous NRI CI lower",
             "IPCW continuous NRI CI upper",
             "IPCW median NRI",
             "IPCW median NRI CI lower",
             "IPCW median NRI CI upper",
             "IPCW IDI (5y)",
             "IPCW IDI CI lower",
             "IPCW IDI CI upper"),
  Value = round(c(delta_c_obs,
                  quantile(dc_boot, 0.025),
                  quantile(dc_boot, 0.975),
                  p_delta,
                  nri_continuous, nri_cont_lo, nri_cont_hi,
                  nri_median,     nri_med_lo,  nri_med_hi,
                  idi_total,      idi_lo,      idi_hi), 4)
)

# --- METABRIC sensitivity multivariable: score + age + T + grade + LN -------
# External multivariable sensitivity analysis. METABRIC has 146 events
# and age, grade, LN and tumour size. pT is not recorded as such,
# so a T category is derived from TUMOR_SIZE (mm) mirroring the SCAN-B pT
# grouping: T1 <= 20, T2 > 20 and <= 50, T3plus > 50. TUMOR_STAGE (global
# AJCC stage, 26% missing) is not used. Grade is G3 vs G1-2 as in SCAN-B
# (METABRIC TNBC has no G1). The same added-value metrics as SCAN-B are
# computed on the METABRIC complete cases.

cat("\n=== METABRIC multivariable sensitivity (score + age + T + grade + LN) ===\n")

met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC",
                               "metabric_sample_clinical.rds"))
met_expr  <- read_metabric_expression()
met_clin <- merge(met_clin,
                  met_sclin[, c("patientId", "PR_STATUS", "HER2_STATUS",
                                "GRADE", "TUMOR_SIZE")],
                  by = "patientId", all.x = TRUE)
met_tnbc <- met_clin[!is.na(met_clin$ER_IHC) &
                      met_clin$ER_IHC == "Negative" &
                      met_clin$PR_STATUS == "Negative" &
                      met_clin$HER2_STATUS == "Negative", ]
met_tnbc$OS_MONTHS <- as.numeric(met_tnbc$OS_MONTHS)
met_tnbc$OS_event <- as.integer(
  gsub(".*:(\\w+)", "\\1", met_tnbc$OS_STATUS) == "DECEASED")
met_tnbc$OS_days <- met_tnbc$OS_MONTHS * 30.44
met_tnbc <- met_tnbc[!is.na(met_tnbc$OS_days) &
                     !is.na(met_tnbc$OS_event) & met_tnbc$OS_days > 0, ]

common <- intersect(met_tnbc$patientId, colnames(met_expr))
met_tnbc <- met_tnbc[met_tnbc$patientId %in% common, ]

avail_met <- intersect(rownames(met_expr), lasso_signature$SYMBOL)
m_expr <- scale(t(met_expr[avail_met, met_tnbc$patientId]))
gbs_sym <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gbs_sym) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gbs_sym)), lasso_signature$ENSEMBL)]
risk_met <- as.numeric(m_expr %*% gbs_sym[avail_met])

# Assemble covariates from METABRIC
met_age <- suppressWarnings(as.numeric(met_tnbc$AGE_AT_DIAGNOSIS))
met_nhg <- met_tnbc$GRADE
met_ln  <- suppressWarnings(as.numeric(met_tnbc$LYMPH_NODES_EXAMINED_POSITIVE))
# Missing node counts stay NA (dropped as incomplete), never coded as N0
met_ln  <- as.integer(met_ln > 0)
met_size <- suppressWarnings(as.numeric(met_tnbc$TUMOR_SIZE))
met_t    <- case_when(
  met_size <= 20 ~ "T1",
  met_size <= 50 ~ "T2",
  met_size >  50 ~ "T3plus",
  TRUE           ~ NA_character_
)

met_df <- data.frame(
  OS_days        = met_tnbc$OS_days,
  OS_event       = met_tnbc$OS_event,
  risk_score_std = risk_met / sd(risk_met, na.rm = TRUE),
  age            = met_age,
  pT_grouped     = factor(met_t, levels = c("T1", "T2", "T3plus")),
  NHG            = factor(ifelse(met_nhg == 3, "G3", "G1-2"),
                          levels = c("G1-2", "G3")),
  LN             = met_ln
)
met_df <- met_df[complete.cases(met_df), ]
cat(sprintf("  METABRIC with complete covariates: %d (%d events)\n",
            nrow(met_df), sum(met_df$OS_event)))

if (nrow(met_df) > 40 && sum(met_df$OS_event) > 20) {
  s_met <- Surv(met_df$OS_days, met_df$OS_event)
  m_clin_met <- coxph(s_met ~ ns(age, df = 3) + pT_grouped + NHG + LN,
                      data = met_df)
  m_full_met <- coxph(s_met ~ risk_score_std + ns(age, df = 3) +
                              pT_grouped + NHG + LN,
                      data = met_df)
  lrt_met <- anova(m_clin_met, m_full_met)
  c_clin_met <- survival::concordance(m_clin_met)$concordance
  c_full_met <- survival::concordance(m_full_met)$concordance
  rs_coef_met <- coef(m_full_met)["risk_score_std"]
  rs_p_met    <- summary(m_full_met)$coefficients["risk_score_std",
                                                  "Pr(>|z|)"]
  rs_ci_met   <- summary(m_full_met)$conf.int["risk_score_std",
                                              c("lower .95", "upper .95")]
  cat(sprintf("  C (clinical only):          %.3f\n", c_clin_met))
  cat(sprintf("  C (signature + clinical):   %.3f\n", c_full_met))
  cat(sprintf("  HR per 1-SD = %.3f [%.3f-%.3f], p = %.2e\n",
              exp(rs_coef_met), rs_ci_met[1], rs_ci_met[2], rs_p_met))
  cat(sprintf("  LRT signature-add p = %.2e\n",
              lrt_met$`Pr(>|Chi|)`[2]))
  cat("\n--- METABRIC clinical-only model ---\n")
  print(summary(m_clin_met))
  cat("\n--- METABRIC full model (signature + clinical) ---\n")
  print(summary(m_full_met))

  # Delta C (paired bootstrap B=1000), same pattern as SCAN-B
  cat("\n--- METABRIC Delta C-index test (paired bootstrap B=1000) ---\n")
  set.seed(55)
  n_met <- nrow(met_df)
  lp_clin_met <- predict(m_clin_met, type = "lp")
  lp_full_met <- predict(m_full_met, type = "lp")

  dc_boot_met <- replicate(B, {
    idx <- sample.int(n_met, replace = TRUE)
    surv_b <- Surv(met_df$OS_days[idx], met_df$OS_event[idx])
    c_c <- tryCatch(
      survival::concordance(coxph(surv_b ~ lp_clin_met[idx]))$concordance,
      error = function(e) NA)
    c_f <- tryCatch(
      survival::concordance(coxph(surv_b ~ lp_full_met[idx]))$concordance,
      error = function(e) NA)
    c_f - c_c
  })
  dc_boot_met <- dc_boot_met[!is.na(dc_boot_met)]
  delta_c_met <- c_full_met - c_clin_met
  # One-sided p (H0: deltaC <= 0): proportion of bootstrap deltaC <= 0
  p_delta_met <- mean(dc_boot_met <= 0)

  cat(sprintf("  Observed Delta C = %.3f\n", delta_c_met))
  cat(sprintf("  Bootstrap 95%% CI = [%.3f, %.3f]\n",
              quantile(dc_boot_met, 0.025),
              quantile(dc_boot_met, 0.975)))
  cat(sprintf("  One-sided p (H0: deltaC<=0) = %.4f\n", p_delta_met))

  # IPCW NRI / IDI at 5 years (survIDINRI, npert=1000), same as SCAN-B
  cat("\n--- METABRIC IPCW NRI / IDI at 5 years (survIDINRI, npert=1000) ---\n")
  if (requireNamespace("survIDINRI", quietly = TRUE)) {
    library(survIDINRI)
    mm_clin_met <- model.matrix(~ ns(age, df = 3) + pT_grouped + NHG + LN,
                                data = met_df)[, -1]
    mm_full_met <- model.matrix(~ risk_score_std + ns(age, df = 3) +
                                  pT_grouped + NHG + LN,
                                data = met_df)[, -1]
    indat_met   <- as.matrix(cbind(time  = met_df$OS_days,
                                   event = met_df$OS_event))
    set.seed(55)
    idi_inf_met <- IDI.INF(
      indata = indat_met, covs0 = mm_clin_met, covs1 = mm_full_met,
      t0 = t_target, npert = 1000, seed1 = 55
    )
    met_idi     <- idi_inf_met$m1[1:3]
    met_nri     <- idi_inf_met$m2[1:3]
    met_nri_med <- idi_inf_met$m3[1:3]
    cat(sprintf("  IDI (IPCW)       = %.3f [%.3f - %.3f]\n",
                met_idi[1], met_idi[2], met_idi[3]))
    cat(sprintf("  Continuous NRI   = %.3f [%.3f - %.3f]\n",
                met_nri[1], met_nri[2], met_nri[3]))
    cat(sprintf("  Median NRI       = %.3f [%.3f - %.3f]\n",
                met_nri_med[1], met_nri_med[2], met_nri_med[3]))
  } else {
    cat("  survIDINRI not installed, skipping IPCW NRI/IDI.\n")
    met_idi <- met_nri <- met_nri_med <- rep(NA, 3)
  }

  metabric_reclass <- data.frame(
    Metric = reclass_tbl$Metric,
    Value  = round(c(delta_c_met,
                     quantile(dc_boot_met, 0.025),
                     quantile(dc_boot_met, 0.975),
                     p_delta_met,
                     met_nri, met_nri_med, met_idi), 4)
  )
  metabric_sens <- data.frame(
    Metric = c("N complete", "Events",
               "C (clinical only)", "C (signature + clinical)",
               "HR per 1-SD", "HR 95% CI lower", "HR 95% CI upper",
               "LRT signature-add p",
               "HR per 1-SD p", "LRT signature-add chi-square",
               # unrounded p for the Fig 3B verdict (no double rounding)
               "LRT signature-add p unrounded"),
    Value  = c(nrow(met_df), sum(met_df$OS_event),
               round(c_clin_met, 3), round(c_full_met, 3),
               round(exp(rs_coef_met), 3), round(rs_ci_met[1], 3),
               round(rs_ci_met[2], 3),
               signif(lrt_met$`Pr(>|Chi|)`[2], 3),
               signif(rs_p_met, 3), round(lrt_met$Chisq[2], 3),
               lrt_met$`Pr(>|Chi|)`[2])
  )
} else {
  metabric_sens <- data.frame(Metric = "Insufficient events for sensitivity",
                              Value = NA)
  metabric_reclass <- data.frame(Metric = reclass_tbl$Metric, Value = NA)
}

# --- Save --------------------------------------------------------------------

saveRDS(list(clin = mod_clin, sig = mod_sig, full = mod_full),
        file.path(RESULTS_DIR, "multivariable_cox_models.rds"))
write.table(coef_tbl,
            file.path(RESULTS_DIR, "multivariable_cox_coefficients.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
saveRDS(perf, file.path(RESULTS_DIR, "multivariable_performance.rds"))
saveRDS(reclass_tbl, file.path(RESULTS_DIR, "multivariable_reclassification.rds"))
saveRDS(metabric_sens, file.path(RESULTS_DIR, "multivariable_metabric_sens.rds"))
saveRDS(metabric_reclass,
        file.path(RESULTS_DIR, "multivariable_metabric_reclassification.rds"))
write.table(perf, file.path(RESULTS_DIR, "multivariable_performance.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(reclass_tbl,
            file.path(RESULTS_DIR, "multivariable_reclassification.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(metabric_sens,
            file.path(RESULTS_DIR, "multivariable_metabric_sens.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(metabric_reclass,
            file.path(RESULTS_DIR, "multivariable_metabric_reclassification.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
