#!/usr/bin/env Rscript
# ==============================================================================
# Sensitivity analysis for METABRIC PH assumption violation
#
# Context: ph_schoenfeld.tsv (survival_metrics.R) reports the Schoenfeld test
# of the METABRIC risk score (GLOBAL chisq and p in that TSV). If the PH
# assumption fails, the log-HR is not constant over time and the reported HR
# is a weighted time-average, not a constant.
# This script makes the time-variation explicit and gives three
# ways to read the result:
#   (1) Time-varying coefficient Cox with tt(risk) = risk * log(time)
#   (2) Period-split Cox: separate HR for [0, 5y) and [5y, end]
#   (3) Landmark at 5y: among those event-free at 5y, does risk still predict?
#
# Outputs:
#   results/metabric_ph_sensitivity.tsv (HR per model/period)
#   results/metabric_ph_sensitivity.rds
#   figures/FigureS_metabric_ph_sensitivity.png
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(survival)
  library(dplyr, warn.conflicts = FALSE)
  library(ggplot2)
  library(patchwork)
})

log_step("=== METABRIC PH sensitivity ===")

# --- Load precomputed risk scores + METABRIC metadata -----------------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC",
                                "metabric_sample_clinical.rds"))
met_expr  <- read_metabric_expression()

met_clin <- merge(met_clin,
                   met_sclin[, c("patientId", "PR_STATUS", "HER2_STATUS")],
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

common <- intersect(met_tnbc$patientId, colnames(met_expr))
met_tnbc <- met_tnbc[met_tnbc$patientId %in% common, ]

# Score with the available genes (those that map to microarray)
available_genes <- lasso_signature$SYMBOL[
  lasso_signature$SYMBOL %in% rownames(met_expr)]
log_step(sprintf("METABRIC: %d / %d signature genes mapped",
                 length(available_genes), nrow(lasso_signature)))

m_expr <- t(as.matrix(met_expr[available_genes, met_tnbc$patientId]))
m_expr <- scale(m_expr)

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

risk <- as.numeric(m_expr %*% gene_betas[available_genes])
met_tnbc$risk_std <- scale(risk)[, 1]
met_tnbc$t_yr   <- met_tnbc$OS_days / 365.25

# --- Model 0: standard Cox (reference) --------------------------------------

surv <- Surv(met_tnbc$OS_days, met_tnbc$OS_event)
m0 <- coxph(surv ~ risk_std, data = met_tnbc)
s0 <- summary(m0)
hr0 <- s0$coefficients[1, "exp(coef)"]
ci0 <- s0$conf.int[1, c("lower .95", "upper .95")]
log_step(sprintf("Model 0 (standard): HR=%.3f [%.3f-%.3f] p=%.3g",
                 hr0, ci0[1], ci0[2], s0$coefficients[1, "Pr(>|z|)"]))

zph <- survival::cox.zph(m0, transform = "km", global = TRUE)
log_step("Schoenfeld PH test on standard model:")
print(zph$table)

# --- Model 1: time-varying coefficient (risk * log(time)) -------------------

m1 <- coxph(surv ~ risk_std + tt(risk_std), data = met_tnbc,
            tt = function(x, t, ...) x * log(t))
s1 <- summary(m1)
log_step("Model 1 (tt = risk_std * log(t)): full summary")
print(s1$coefficients)

# --- Model 2: period-split Cox ---------------------------------------------
# Split follow-up at 5 years; fit HR separately for early and late periods.

CUT_YR <- 5
met_split <- survSplit(Surv(OS_days, OS_event) ~ risk_std,
                       data = met_tnbc,
                       cut = CUT_YR * 365.25, episode = "period",
                       zero = 0)
met_split$period_fct <- factor(met_split$period,
                                levels = c(1, 2),
                                labels = c("0-5y", "5y+"))

m2 <- coxph(Surv(tstart, OS_days, OS_event) ~ risk_std:period_fct,
            data = met_split)
s2 <- summary(m2)
log_step(sprintf("Model 2 (period split at %dy):", CUT_YR))
print(s2$coefficients)
# Row names include ":period_fct<LEVEL>"
rn_early <- grep("0-5y", rownames(s2$conf.int), value = TRUE)[1]
rn_late  <- grep("5y\\+", rownames(s2$conf.int), value = TRUE)[1]
hr_early <- s2$conf.int[rn_early, ]
hr_late  <- s2$conf.int[rn_late,  ]

# --- Model 3: 5-year landmark ----------------------------------------------
# Among patients still alive at the landmark, does risk still predict
# additional survival?

lm_df <- met_tnbc[met_tnbc$OS_days > CUT_YR * 365.25, ]
lm_df$OS_days_post <- lm_df$OS_days - CUT_YR * 365.25
log_step(sprintf("Landmark at %dy: n=%d, events after landmark=%d",
                 CUT_YR, nrow(lm_df), sum(lm_df$OS_event)))
m3 <- coxph(Surv(OS_days_post, OS_event) ~ risk_std, data = lm_df)
s3 <- summary(m3)
hr3 <- s3$conf.int[1, ]

# --- Assemble table --------------------------------------------------------

tbl <- data.frame(
  Model = c("Standard Cox",
            "Time-varying: risk_std",
            "Time-varying: risk_std x log(t)",
            sprintf("Period 0-%dy", CUT_YR),
            sprintf("Period %dy+",  CUT_YR),
            sprintf("Landmark %dy", CUT_YR)),
  HR = c(round(hr0, 3),
         round(s1$coefficients["risk_std", "exp(coef)"], 3),
         round(s1$coefficients["tt(risk_std)", "exp(coef)"], 3),
         round(hr_early[1], 3),
         round(hr_late[1], 3),
         round(hr3[1], 3)),
  CI_lo = c(round(ci0[1], 3),
            round(s1$conf.int["risk_std", "lower .95"], 3),
            round(s1$conf.int["tt(risk_std)", "lower .95"], 3),
            round(hr_early[3], 3),
            round(hr_late[3], 3),
            round(hr3[3], 3)),
  CI_hi = c(round(ci0[2], 3),
            round(s1$conf.int["risk_std", "upper .95"], 3),
            round(s1$conf.int["tt(risk_std)", "upper .95"], 3),
            round(hr_early[4], 3),
            round(hr_late[4], 3),
            round(hr3[4], 3)),
  p = c(signif(s0$coefficients[1, "Pr(>|z|)"], 3),
        signif(s1$coefficients["risk_std", "Pr(>|z|)"], 3),
        signif(s1$coefficients["tt(risk_std)", "Pr(>|z|)"], 3),
        signif(s2$coefficients[rn_early, "Pr(>|z|)"], 3),
        signif(s2$coefficients[rn_late,  "Pr(>|z|)"], 3),
        signif(s3$coefficients[1, "Pr(>|z|)"], 3)),
  N     = c(nrow(met_tnbc), nrow(met_tnbc), nrow(met_tnbc),
            nrow(met_split[met_split$period == 1, ]),
            nrow(met_split[met_split$period == 2, ]),
            nrow(lm_df)),
  Events = c(sum(met_tnbc$OS_event), sum(met_tnbc$OS_event),
             sum(met_tnbc$OS_event),
             sum(met_split$OS_event[met_split$period == 1]),
             sum(met_split$OS_event[met_split$period == 2]),
             sum(lm_df$OS_event))
)
cat("\n=== Summary ===\n")
print(tbl)

# --- Schoenfeld residual plot (scaled) -------------------------------------

# Short titles so they fit the 4.5-in half-width (the figure is also embedded
# as panel C of Figure2_main). Unicode escapes keep the source ASCII.
png(file.path(FIGURES_DIR, "FigureS_metabric_ph_sensitivity.png"),
    width = 9, height = 4, units = "in", res = 300)
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
# Same test on a model fitted in years, for a year axis. With the KM
# transform the residuals and the test do not depend on the time scale.
zph_yr <- survival::cox.zph(coxph(Surv(t_yr, OS_event) ~ risk_std,
                                  data = met_tnbc),
                            transform = "km", global = TRUE)
stopifnot(isTRUE(all.equal(zph_yr$table, zph$table, tolerance = 1e-8)))
plot(zph_yr, var = "risk_std",
     main = "METABRIC: Schoenfeld residuals",
     xlab = "Time (years)", ylab = "Scaled \u03b2(t), risk score",
     col = "#0072B2", lwd = 2)
abline(h = 0, lty = 2, col = "grey60")
# Period HRs plot
per_df <- data.frame(period = c("0\u20135 y", "\u22655 y"),
                     hr    = c(hr_early[1], hr_late[1]),
                     lo    = c(hr_early[3], hr_late[3]),
                     hi    = c(hr_early[4], hr_late[4]))
plot(1:2, per_df$hr, pch = 19, col = "#D55E00",
     xlim = c(0.5, 2.5), ylim = c(min(per_df$lo, 0.8),
                                    max(per_df$hi, 2.0)),
     xaxt = "n", log = "y", bty = "l",
     xlab = "Period", ylab = "HR per 1-SD of risk (log scale)",
     main = "METABRIC: period-split HRs")
axis(1, at = 1:2, labels = per_df$period)
arrows(1:2, per_df$lo, 1:2, per_df$hi, angle = 90, code = 3,
       length = 0.05, col = "#D55E00", lwd = 2)
abline(h = 1, lty = 2, col = "grey60")
dev.off()
log_step(sprintf("Saved: %s",
                 file.path(FIGURES_DIR, "FigureS_metabric_ph_sensitivity.png")))

# --- Save ------------------------------------------------------------------

saveRDS(list(table = tbl, schoenfeld = zph),
        file.path(RESULTS_DIR, "metabric_ph_sensitivity.rds"))
write.table(tbl,
            file.path(RESULTS_DIR, "metabric_ph_sensitivity.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

log_step("Done.")
