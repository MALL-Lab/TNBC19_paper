#!/usr/bin/env Rscript
# ==============================================================================
# METABRIC TNBC-19 with 7 versus 18 genes, side by side
#
# TNBC-19 scored on the 18 signature genes of the full METABRIC profile
# (HNRNPH2 absent, the primary METABRIC score) next to the fixed
# 7-gene subset MET7_GENES of _config.R (sensitivity analysis). Same cohort
# (TNBC by IHC, 276 patients, 146 deaths), frozen betas, z-scores within the
# cohort, no refit. Each quantity copies the code path of the script that
# publishes it for the primary score:
#   N, deaths, Harrell C and 95% CI, median-split log-rank      pipeline.R
#   HR per 1-SD, quartile groups, four-group log-rank of the
#   KM figure (survminer p = survdiff), Schoenfeld global test   survival_metrics.R
#   period-split HR 0-5 y and >= 5 y (survSplit at 5 y)          metabric_ph_sensitivity.R
#   clinical model with and without the score (complete cases,
#   age spline, T from tumour size, grade G3, nodes)            multivariable_clinical.R
#
# QC: the script stops unless
#   - the 18-gene column reproduces, to the printed precision,
#     validation_summary.tsv (step 01), multivariable_metabric_sens.tsv
#     (step 02), hr_per_sd.tsv, quartile_hrs.tsv, ph_schoenfeld.tsv and the
#     METABRIC row of km_logrank.tsv (step 03) and
#     metabric_ph_sensitivity.tsv (step 21)
#   - the 7-gene column reproduces the reference values of the 7-gene subset
#     analysis reported in the manuscript (EXPECTED_7 below)
#
# Outputs: results/metabric_7vs18.tsv (one row per quantity, one column per
#         panel, source = script and file that publish the 18-gene value)
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(survival)
  library(splines)
  library(dplyr, warn.conflicts = FALSE)
})

log_step("=== METABRIC TNBC-19, 7 versus 18 genes ===")
log_dataset("METABRIC")

CUT_YR <- 5  # period split, same cut as metabric_ph_sensitivity.R

# --- Frozen betas and the two gene sets --------------------------------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]
stopifnot(length(gene_betas) == N_SIGNATURE_GENES, !anyNA(names(gene_betas)))

met_expr <- read_metabric_expression()

# Signature order, as pipeline.R (18 genes) and metabric_7gene_analysis.R (7)
genes_18 <- lasso_signature$SYMBOL[lasso_signature$SYMBOL %in% rownames(met_expr)]
genes_7  <- intersect(lasso_signature$SYMBOL, MET7_GENES)
# The full profile measures 18 of the 19 genes, and MET7 is a subset of them
stopifnot(length(genes_18) == 18, setequal(genes_7, MET7_GENES),
          all(genes_7 %in% genes_18))
panels <- setNames(list(genes_7, genes_18),
                   sprintf("genes_%d", c(length(genes_7), length(genes_18))))
log_step(sprintf("18-gene panel, absent from the profile: %s",
                 paste(setdiff(lasso_signature$SYMBOL, genes_18),
                       collapse = ", ")))
log_step(sprintf("7-gene panel (MET7_GENES): %s", paste(genes_7, collapse = ", ")))

# --- METABRIC TNBC IHC cohort (pipeline.R), clinical covariates of
#     multivariable_clinical.R --------------------------------------------------

met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC",
                               "metabric_sample_clinical.rds"))
met_clin <- merge(met_clin,
                  met_sclin[, c("patientId", "PR_STATUS", "HER2_STATUS",
                                "GRADE", "TUMOR_SIZE")],
                  by = "patientId", all.x = TRUE)
met_tnbc <- met_clin %>%
  filter(ER_IHC == "Negative", PR_STATUS == "Negative",
         HER2_STATUS == "Negative")
met_tnbc$OS_MONTHS <- as.numeric(met_tnbc$OS_MONTHS)
met_tnbc$OS_event <- as.integer(
  gsub(".*:(\\w+)", "\\1", met_tnbc$OS_STATUS) == "DECEASED")
met_tnbc$OS_days <- met_tnbc$OS_MONTHS * 30.44
met_tnbc <- met_tnbc[!is.na(met_tnbc$OS_days) &
                     !is.na(met_tnbc$OS_event) & met_tnbc$OS_days > 0, ]
met_tnbc <- met_tnbc[met_tnbc$patientId %in% colnames(met_expr), ]
log_step(sprintf("METABRIC TNBC IHC: n=%d, deaths=%d",
                 nrow(met_tnbc), sum(met_tnbc$OS_event)))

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

# --- Score and evaluation -----------------------------------------------------

# Frozen-beta score with z-scores within the cohort (pipeline.R)
score_panel <- function(genes) {
  m_expr <- scale(t(as.matrix(met_expr[genes, met_tnbc$patientId])))
  as.numeric(m_expr %*% gene_betas[genes])
}

eval_panel <- function(risk) {
  time  <- met_tnbc$OS_days
  event <- met_tnbc$OS_event
  surv_obj <- Surv(time, event)
  out <- list(N = length(time), events = sum(event))

  # pipeline.R, compute_validation()
  conc <- survival::concordance(coxph(surv_obj ~ risk))
  out$C    <- conc$concordance
  out$C_lo <- conc$concordance - 1.96 * sqrt(conc$var)
  out$C_hi <- conc$concordance + 1.96 * sqrt(conc$var)
  risk_group <- ifelse(risk > median(risk), "High", "Low")
  out$logrank_median_p <- 1 - pchisq(survdiff(surv_obj ~ risk_group)$chisq,
                                     df = 1)

  # survival_metrics.R section 6, HR per 1-SD
  out$risk_sd <- sd(risk)
  risk_std <- risk / out$risk_sd
  s <- summary(coxph(Surv(time, event) ~ risk_std))
  out$HR_sd    <- s$coefficients[1, "exp(coef)"]
  out$HR_sd_lo <- s$conf.int[1, "lower .95"]
  out$HR_sd_hi <- s$conf.int[1, "upper .95"]
  out$HR_sd_p  <- s$coefficients[1, "Pr(>|z|)"]

  # survival_metrics.R sections 3 and 5: quartile groups, Cox HR versus Q1
  # (QC of the grouping) and the four-group log-rank printed on the KM figure
  # (survminer computes it with survdiff)
  qg <- cut(risk, breaks = quantile(risk, 0:4/4),
            labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
  sq <- summary(coxph(Surv(time, event) ~ qg))
  for (q in c("Q2", "Q3", "Q4")) {
    rn <- paste0("qg", q)
    out[[paste0(q, "_HR")]]    <- sq$coefficients[rn, "exp(coef)"]
    out[[paste0(q, "_CI_lo")]] <- sq$conf.int[rn, "lower .95"]
    out[[paste0(q, "_CI_hi")]] <- sq$conf.int[rn, "upper .95"]
    out[[paste0(q, "_p")]]     <- sq$coefficients[rn, "Pr(>|z|)"]
  }
  sd4 <- survdiff(Surv(time, event) ~ qg)
  out$logrank_q_chisq <- sd4$chisq
  out$logrank_q_df    <- length(sd4$n) - 1
  out$logrank_q_p     <- pchisq(sd4$chisq, out$logrank_q_df,
                                lower.tail = FALSE)

  # survival_metrics.R section 8, Schoenfeld test of the raw score
  zph <- survival::cox.zph(coxph(Surv(time, event) ~ risk),
                           transform = "km", global = TRUE)
  out$schoenfeld_chisq <- zph$table["GLOBAL", "chisq"]
  out$schoenfeld_p     <- zph$table["GLOBAL", "p"]

  # metabric_ph_sensitivity.R, Models 0 and 2 (standardised score)
  df <- data.frame(risk_std = scale(risk)[, 1], OS_days = time,
                   OS_event = event)
  s0 <- summary(coxph(Surv(OS_days, OS_event) ~ risk_std, data = df))
  out$std_HR    <- s0$coefficients[1, "exp(coef)"]
  out$std_CI_lo <- s0$conf.int[1, "lower .95"]
  out$std_CI_hi <- s0$conf.int[1, "upper .95"]
  out$std_p     <- s0$coefficients[1, "Pr(>|z|)"]
  split_df <- survSplit(Surv(OS_days, OS_event) ~ risk_std, data = df,
                        cut = CUT_YR * 365.25, episode = "period", zero = 0)
  split_df$period_fct <- factor(split_df$period, levels = c(1, 2),
                                labels = c("0-5y", "5y+"))
  s2 <- summary(coxph(Surv(tstart, OS_days, OS_event) ~ risk_std:period_fct,
                      data = split_df))
  rn_early <- grep("0-5y", rownames(s2$conf.int), value = TRUE)[1]
  rn_late  <- grep("5y\\+", rownames(s2$conf.int), value = TRUE)[1]
  for (per in c("early", "late")) {
    rn <- if (per == "early") rn_early else rn_late
    k  <- if (per == "early") 1 else 2
    out[[paste0(per, "_HR")]]     <- s2$conf.int[rn, "exp(coef)"]
    out[[paste0(per, "_CI_lo")]]  <- s2$conf.int[rn, "lower .95"]
    out[[paste0(per, "_CI_hi")]]  <- s2$conf.int[rn, "upper .95"]
    out[[paste0(per, "_p")]]      <- s2$coefficients[rn, "Pr(>|z|)"]
    out[[paste0(per, "_N")]]      <- sum(split_df$period == k)
    out[[paste0(per, "_events")]] <- sum(split_df$OS_event[split_df$period == k])
  }

  # multivariable_clinical.R, METABRIC sensitivity in the complete cases
  met_df <- data.frame(
    OS_days        = time,
    OS_event       = event,
    risk_score_std = risk / sd(risk, na.rm = TRUE),
    age            = met_age,
    pT_grouped     = factor(met_t, levels = c("T1", "T2", "T3plus")),
    NHG            = factor(ifelse(met_nhg == 3, "G3", "G1-2"),
                            levels = c("G1-2", "G3")),
    LN             = met_ln
  )
  met_df <- met_df[complete.cases(met_df), ]
  s_met <- Surv(met_df$OS_days, met_df$OS_event)
  m_clin_met <- coxph(s_met ~ ns(age, df = 3) + pT_grouped + NHG + LN,
                      data = met_df)
  m_full_met <- coxph(s_met ~ risk_score_std + ns(age, df = 3) +
                              pT_grouped + NHG + LN,
                      data = met_df)
  lrt_met <- anova(m_clin_met, m_full_met)
  sf <- summary(m_full_met)
  out$clin_N         <- nrow(met_df)
  out$clin_events    <- sum(met_df$OS_event)
  out$C_clin         <- survival::concordance(m_clin_met)$concordance
  out$C_clin_score   <- survival::concordance(m_full_met)$concordance
  out$HR_adj         <- sf$conf.int["risk_score_std", "exp(coef)"]
  out$HR_adj_lo      <- sf$conf.int["risk_score_std", "lower .95"]
  out$HR_adj_hi      <- sf$conf.int["risk_score_std", "upper .95"]
  out$HR_adj_p       <- sf$coefficients["risk_score_std", "Pr(>|z|)"]
  out$LRT_chisq      <- lrt_met$Chisq[2]
  out$LRT_df         <- lrt_met$Df[2]
  out$LRT_p          <- lrt_met$`Pr(>|Chi|)`[2]
  out
}

res <- lapply(panels, function(g) eval_panel(score_panel(g)))
log_step(sprintf("Pearson r between the 7-gene and 18-gene scores: %.3f",
                 cor(score_panel(genes_7), score_panel(genes_18))))

# --- QC ----------------------------------------------------------------------
# Each check rounds the observed value as the reference file prints it
# (how = round to `digits` decimals or signif to `digits` digits) and
# compares it with the printed value with a numerical tolerance, not exact
# equality: the check passes when the printed value is within half a unit of
# its last digit (plus 1e-6 of that unit) of the observed value, so a
# floating-point tie at a rounding boundary passes whichever way it was
# rounded, and any larger difference fails.

ex <- function(key, value, digits, how = "round") {
  data.frame(key = key, value = as.numeric(value), digits = digits, how = how)
}

# 18 genes: outputs of steps 01, 02, 03 and 21
read_res <- function(name) {
  read.delim(file.path(RESULTS_DIR, name), stringsAsFactors = FALSE,
             check.names = FALSE)
}
vs  <- read_res("validation_summary.tsv")
vs  <- vs[grepl("^METABRIC", vs$Cohort), ]
hrs <- read_res("hr_per_sd.tsv")
hrs <- hrs[hrs$Cohort == "METABRIC", ]
qh  <- read_res("quartile_hrs.tsv")
qh  <- qh[qh$Cohort == "METABRIC", ]
phs <- read_res("ph_schoenfeld.tsv")
phs <- phs[phs$Cohort == "METABRIC" & phs$Variable == "GLOBAL", ]
km  <- read_res("km_logrank.tsv")
km  <- km[km$Cohort == "METABRIC", ]
mps <- read_res("metabric_ph_sensitivity.tsv")
mvs <- read_res("multivariable_metabric_sens.tsv")
mv  <- setNames(mvs$Value, mvs$Metric)
stopifnot(nrow(vs) == 1, nrow(hrs) == 1, nrow(qh) == 3, nrow(phs) == 1,
          nrow(km) == 1,
          vs$Cohort == sprintf("METABRIC TNBC (%d/%d genes)",
                               length(genes_18), length(gene_betas)))
mp <- function(model, col) mps[[col]][mps$Model == model]
q3 <- function(q, col) qh[[col]][qh$Quartile == q]

expected_18 <- rbind(
  ex("N", vs$N, 0), ex("events", vs$Events, 0),
  ex("C", vs$C_index, 3), ex("C_lo", vs$CI_lower, 3),
  ex("C_hi", vs$CI_upper, 3),
  # printed unrounded, compared at 6 significant digits
  ex("logrank_median_p", signif(vs$LogRank_p, 6), 6, "signif"),
  ex("risk_sd", hrs$Risk_SD, 3), ex("HR_sd", hrs$HR_per_SD, 3),
  ex("HR_sd_lo", hrs$CI_lo, 3), ex("HR_sd_hi", hrs$CI_hi, 3),
  ex("HR_sd_p", hrs$p, 3, "signif"),
  do.call(rbind, lapply(c("Q2", "Q3", "Q4"), function(q) rbind(
    ex(paste0(q, "_HR"), q3(q, "HR"), 2),
    ex(paste0(q, "_CI_lo"), q3(q, "CI_lo"), 2),
    ex(paste0(q, "_CI_hi"), q3(q, "CI_hi"), 2),
    ex(paste0(q, "_p"), q3(q, "p"), 3, "signif")))),
  ex("schoenfeld_chisq", phs$chisq, 3),
  ex("schoenfeld_p", phs$p, 3, "signif"),
  # four-group log-rank of the KM figure, km_logrank.tsv (p_unrounded is
  # printed unrounded and compared at 6 significant digits)
  ex("N", km$n, 0), ex("events", km$events, 0),
  ex("logrank_q_chisq", km$chisq, 3), ex("logrank_q_df", km$df, 0),
  ex("logrank_q_p", km$p, 2, "signif"),
  ex("logrank_q_p", signif(km$p_unrounded, 6), 6, "signif"),
  ex("std_HR", mp("Standard Cox", "HR"), 3),
  ex("std_CI_lo", mp("Standard Cox", "CI_lo"), 3),
  ex("std_CI_hi", mp("Standard Cox", "CI_hi"), 3),
  ex("std_p", mp("Standard Cox", "p"), 3, "signif"),
  do.call(rbind, lapply(c("early", "late"), function(per) {
    model <- if (per == "early") "Period 0-5y" else "Period 5y+"
    rbind(ex(paste0(per, "_HR"), mp(model, "HR"), 3),
          ex(paste0(per, "_CI_lo"), mp(model, "CI_lo"), 3),
          ex(paste0(per, "_CI_hi"), mp(model, "CI_hi"), 3),
          ex(paste0(per, "_p"), mp(model, "p"), 3, "signif"),
          ex(paste0(per, "_N"), mp(model, "N"), 0),
          ex(paste0(per, "_events"), mp(model, "Events"), 0))
  })),
  ex("clin_N", mv["N complete"], 0), ex("clin_events", mv["Events"], 0),
  ex("C_clin", mv["C (clinical only)"], 3),
  ex("C_clin_score", mv["C (signature + clinical)"], 3),
  ex("HR_adj", mv["HR per 1-SD"], 3),
  ex("HR_adj_lo", mv["HR 95% CI lower"], 3),
  ex("HR_adj_hi", mv["HR 95% CI upper"], 3),
  ex("HR_adj_p", mv["HR per 1-SD p"], 3, "signif"),
  ex("LRT_chisq", mv["LRT signature-add chi-square"], 3),
  ex("LRT_p", mv["LRT signature-add p"], 3, "signif"))

# 7 genes: reference values of the 7-gene subset analysis reported in the
# manuscript (7-gene column of Supplementary Table S8, 18-gene and 7-gene
# scores side by side, and METABRIC met7 row of sevengene_panel.tsv). C and
# HR per 1-SD keep 4 decimals as in sevengene_panel.tsv, the median-split
# log-rank p keeps 6 significant digits, and the other quantities keep the
# precision of hr_per_sd.tsv, quartile_hrs.tsv, ph_schoenfeld.tsv,
# metabric_ph_sensitivity.tsv and multivariable_metabric_sens.tsv. The
# four-group log-rank p keeps the 2 significant digits that survminer prints
# on the KM figure (0.001 in the table).
EXPECTED_7 <- rbind(
  ex("N", 276, 0), ex("events", 146, 0),
  ex("C", 0.5961, 4), ex("C_lo", 0.5503, 4), ex("C_hi", 0.6419, 4),
  ex("logrank_median_p", 0.000497893, 6, "signif"),
  ex("risk_sd", 0.144, 3),
  ex("HR_sd", 1.2768, 4), ex("HR_sd_lo", 1.0884, 4), ex("HR_sd_hi", 1.4979, 4),
  ex("HR_sd_p", 0.00271, 3, "signif"),
  ex("Q2_HR", 1.16, 2), ex("Q2_CI_lo", 0.70, 2), ex("Q2_CI_hi", 1.93, 2),
  ex("Q2_p", 0.555, 3, "signif"),
  ex("Q3_HR", 1.63, 2), ex("Q3_CI_lo", 1.02, 2), ex("Q3_CI_hi", 2.63, 2),
  ex("Q3_p", 0.0431, 3, "signif"),
  ex("Q4_HR", 2.28, 2), ex("Q4_CI_lo", 1.44, 2), ex("Q4_CI_hi", 3.63, 2),
  ex("Q4_p", 0.000492, 3, "signif"),
  ex("logrank_q_p", 0.0014, 2, "signif"),
  ex("schoenfeld_chisq", 5.381, 3), ex("schoenfeld_p", 0.0204, 3, "signif"),
  ex("early_HR", 1.503, 3), ex("early_CI_lo", 1.230, 3),
  ex("early_CI_hi", 1.837, 3), ex("early_p", 6.63e-05, 3, "signif"),
  ex("early_N", 276, 0), ex("early_events", 92, 0),
  ex("late_HR", 0.947, 3), ex("late_CI_lo", 0.717, 3),
  ex("late_CI_hi", 1.251, 3), ex("late_p", 0.702, 3, "signif"),
  ex("late_N", 175, 0), ex("late_events", 54, 0),
  ex("clin_N", 262, 0), ex("clin_events", 139, 0),
  ex("C_clin", 0.626, 3), ex("C_clin_score", 0.649, 3),
  ex("HR_adj", 1.202, 3), ex("HR_adj_lo", 1.012, 3), ex("HR_adj_hi", 1.427, 3),
  ex("LRT_p", 0.036, 3, "signif"))

qc_compare <- function(obs, expected, panel) {
  do.call(rbind, lapply(seq_len(nrow(expected)), function(i) {
    e <- expected[i, ]
    o <- obs[[e$key]]
    if (is.null(o)) o <- NA_real_
    r <- if (e$how == "signif") signif(o, e$digits) else round(o, e$digits)
    # unit of the last printed digit
    unit <- if (e$how == "signif" && isTRUE(e$value != 0))
      10^(floor(log10(abs(e$value))) - e$digits + 1) else 10^(-e$digits)
    data.frame(panel = panel, key = e$key, observed = o, rounded = r,
               expected = e$value,
               ok = isTRUE(abs(o - e$value) <= (0.5 + 1e-6) * unit))
  }))
}

qc_df <- rbind(qc_compare(res[["genes_18"]], expected_18, "genes_18"),
               qc_compare(res[["genes_7"]],  EXPECTED_7,  "genes_7"))
cat("\n=== QC against the published values ===\n")
print(qc_df, digits = 6, row.names = FALSE)
if (!all(qc_df$ok)) {
  bad <- qc_df[!qc_df$ok, ]
  stop(sprintf("QC failed, not reproduced:\n  %s",
               paste(sprintf("%s %s (observed %.6g, expected %.6g)",
                             bad$panel, bad$key, bad$observed, bad$expected),
                     collapse = "\n  ")))
}
log_step(sprintf("QC passed: %d checks (18 genes %d, 7 genes %d)",
                 nrow(qc_df), sum(qc_df$panel == "genes_18"),
                 sum(qc_df$panel == "genes_7")))

# --- Table: one row per quantity, one column per panel -----------------------
# fmt: n = count, est = estimate (4 decimals), p = p-value (3 significant)

QUANT <- rbind(
  data.frame(key = "N", label = "N", fmt = "n",
             source = "pipeline.R, validation_summary.tsv"),
  data.frame(key = "events", label = "Deaths", fmt = "n",
             source = "pipeline.R, validation_summary.tsv"),
  data.frame(key = "n_genes", label = "Signature genes scored", fmt = "n",
             source = "pipeline.R, validation_summary.tsv"),
  data.frame(key = c("C", "C_lo", "C_hi"),
             label = c("Harrell C", "Harrell C 95% CI lower",
                       "Harrell C 95% CI upper"),
             fmt = "est", source = "pipeline.R, validation_summary.tsv"),
  data.frame(key = "logrank_median_p",
             label = "Log-rank p, high vs low at the median", fmt = "p",
             source = "pipeline.R, validation_summary.tsv"),
  data.frame(key = c("HR_sd", "HR_sd_lo", "HR_sd_hi", "HR_sd_p"),
             label = c("HR per 1-SD", "HR per 1-SD 95% CI lower",
                       "HR per 1-SD 95% CI upper", "HR per 1-SD p"),
             fmt = c("est", "est", "est", "p"),
             source = "survival_metrics.R, hr_per_sd.tsv"),
  data.frame(key = c("early_HR", "early_CI_lo", "early_CI_hi", "early_p",
                     "early_N", "early_events"),
             label = c("HR per 1-SD 0-5 y", "HR per 1-SD 0-5 y 95% CI lower",
                       "HR per 1-SD 0-5 y 95% CI upper", "HR per 1-SD 0-5 y p",
                       "N 0-5 y", "Deaths 0-5 y"),
             fmt = c("est", "est", "est", "p", "n", "n"),
             source = "metabric_ph_sensitivity.R, metabric_ph_sensitivity.tsv"),
  data.frame(key = c("late_HR", "late_CI_lo", "late_CI_hi", "late_p",
                     "late_N", "late_events"),
             label = c("HR per 1-SD >= 5 y", "HR per 1-SD >= 5 y 95% CI lower",
                       "HR per 1-SD >= 5 y 95% CI upper",
                       "HR per 1-SD >= 5 y p", "N >= 5 y", "Deaths >= 5 y"),
             fmt = c("est", "est", "est", "p", "n", "n"),
             source = "metabric_ph_sensitivity.R, metabric_ph_sensitivity.tsv"),
  data.frame(key = c("schoenfeld_chisq", "schoenfeld_p"),
             label = c("Schoenfeld global chi-square", "Schoenfeld global p"),
             fmt = c("est", "p"),
             source = "survival_metrics.R, ph_schoenfeld.tsv"),
  data.frame(key = c("logrank_q_chisq", "logrank_q_df", "logrank_q_p"),
             label = c("Four-group log-rank chi-square (quartiles)",
                       "Four-group log-rank df", "Four-group log-rank p"),
             fmt = c("est", "n", "p"),
             source = "survival_metrics.R, km_logrank.tsv"),
  data.frame(key = c("clin_N", "clin_events", "C_clin", "C_clin_score",
                     "HR_adj", "HR_adj_lo", "HR_adj_hi", "HR_adj_p",
                     "LRT_chisq", "LRT_df", "LRT_p"),
             label = c("Clinical model N (complete cases)",
                       "Clinical model deaths", "C clinical",
                       "C clinical + score", "Adjusted HR per 1-SD",
                       "Adjusted HR per 1-SD 95% CI lower",
                       "Adjusted HR per 1-SD 95% CI upper",
                       "Adjusted HR per 1-SD p",
                       "LRT chi-square, score added to clinical",
                       "LRT df", "LRT p"),
             fmt = c("n", "n", "est", "est", "est", "est", "est", "p",
                     "est", "n", "p"),
             source = "multivariable_clinical.R, multivariable_metabric_sens.tsv"))

for (nm in names(panels)) res[[nm]]$n_genes <- length(panels[[nm]])

fmt_value <- function(x, fmt) {
  switch(fmt, n = round(x), est = round(x, 4), p = signif(x, 3))
}
tbl <- data.frame(quantity = QUANT$label)
for (nm in names(panels)) {
  tbl[[nm]] <- mapply(function(k, f) fmt_value(res[[nm]][[k]], f),
                      QUANT$key, QUANT$fmt, USE.NAMES = FALSE)
}
tbl$source <- QUANT$source

cat("\n=== METABRIC TNBC-19, 7 versus 18 genes ===\n")
print(tbl, row.names = FALSE)

out_path <- file.path(RESULTS_DIR, "metabric_7vs18.tsv")
write.table(tbl, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
log_step(sprintf("Saved: %s", out_path))

# --- Array intensity of the signature genes in the TNBC cohort --------------
# Some of the 11 genes of the full profile outside MET7 lie near the floor of
# the array, which the limitations mention. Mean and SD of the log2
# intensity in the 276 TNBC samples, and the percentile of
# the gene's mean among the means of all genes of the profile in the same
# samples (0 = lowest expressed gene, 100 = highest).
tnbc_expr <- as.matrix(met_expr[, met_tnbc$patientId])
gene_means <- rowMeans(tnbc_expr, na.rm = TRUE)
intensity <- data.frame(
  gene        = lasso_signature$SYMBOL,
  in_profile  = lasso_signature$SYMBOL %in% rownames(tnbc_expr),
  in_MET7     = lasso_signature$SYMBOL %in% MET7_GENES,
  mean_log2   = NA_real_, sd_log2 = NA_real_, pct_rank_mean = NA_real_)
for (i in which(intensity$in_profile)) {
  g <- intensity$gene[i]
  intensity$mean_log2[i] <- round(gene_means[[g]], 3)
  intensity$sd_log2[i]   <- round(sd(tnbc_expr[g, ], na.rm = TRUE), 3)
  intensity$pct_rank_mean[i] <- round(100 * mean(gene_means < gene_means[[g]]), 1)
}
intensity_path <- file.path(RESULTS_DIR, "metabric_gene_intensity.tsv")
write.table(intensity, intensity_path, sep = "\t", row.names = FALSE,
            quote = FALSE)
log_step(sprintf("Saved: %s (profile minimum %.2f, median gene mean %.2f)",
                 intensity_path, min(tnbc_expr, na.rm = TRUE),
                 median(gene_means, na.rm = TRUE)))

log_step("Done.")
