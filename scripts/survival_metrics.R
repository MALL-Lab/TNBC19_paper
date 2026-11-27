#!/usr/bin/env Rscript
# ==============================================================================
# Comprehensive survival model evaluation
# Metrics beyond the basic C-index:
#   - Bootstrap 1000x C-index with stratified resampling
#   - Time-dependent AUC at 3, 5, 10 years
#   - Calibration plots (observed vs predicted survival)
#   - Dose-response: HR by risk quartile, KM curves by risk quartile
#   - HR per 1-SD, calibration slope, Schoenfeld test of proportional hazards
# The integrated Brier score is computed in brier_dca.R.
# ==============================================================================

library(survival)
library(timeROC)
library(pec)
library(rms)
library(dplyr, warn.conflicts = FALSE)
library(ggplot2)
library(patchwork)

source(file.path(here::here(), "scripts", "_config.R"))

N_BOOT      <- 1000
TIME_POINTS <- c(1095, 1825, 3650)  # 3, 5, 10 years

# --- Okabe-Ito palette ------------------------------------------------------
OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#E69F00"
OI_PURPLE <- "#CC79A7"
OI_GREY   <- "#999999"

theme_tnbc <- function(base_size = 11) {
  theme_minimal(base_size = base_size) %+replace%
    theme(text = element_text(color = "#000000"),
          axis.text = element_text(color = "#555555"),
          axis.title = element_text(face = "bold"),
          panel.grid.minor = element_blank(),
          legend.position = "bottom", legend.title = element_blank(),
          plot.title = element_text(face = "bold", hjust = 0,
                                    size = rel(1.1)))
}

# --- Risk scores for 4 cohorts (SCAN-B train, SCAN-B test, TCGA, METABRIC),
#     recomputed from the frozen betas ---------------------------------------

counts_train    <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test     <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train  <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test   <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

# Build risk_score for SCAN-B train/test using symbol names
colnames(counts_train) <- sub("\\..*", "", colnames(counts_train))
colnames(counts_test)  <- sub("\\..*", "", colnames(counts_test))
sig_ens <- lasso_signature$ENSEMBL
# Scale test using train parameters (same as pipeline)
train_sig_expr <- as.matrix(counts_train[, sig_ens])
colnames(train_sig_expr) <- lasso_signature$SYMBOL
train_sig_scaled <- scale(train_sig_expr,
                          center = train_scaling$center,
                          scale = train_scaling$scale)

test_sig_expr <- as.matrix(counts_test[, sig_ens])
colnames(test_sig_expr) <- lasso_signature$SYMBOL
test_sig_scaled <- scale(test_sig_expr,
                         center = train_scaling$center,
                         scale = train_scaling$scale)

risk_train <- as.numeric(train_sig_scaled[, names(gene_betas)] %*% gene_betas)
risk_test  <- as.numeric(test_sig_scaled[,  names(gene_betas)] %*% gene_betas)

# Load TCGA and METABRIC results (risk scores need recomputing)
library(SummarizedExperiment)
library(org.Hs.eg.db)

se <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_se.rds"))
tcga_ihc <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_ihc.rds"))
tcga_tnbc <- tcga_ihc[tcga_ihc$er_status_by_ihc == "Negative" &
                       tcga_ihc$pr_status_by_ihc == "Negative" &
                       tcga_ihc$her2_status_by_ihc == "Negative", ]
cd <- as.data.frame(colData(se))
cd <- cd[cd$sample_type == "Primary Tumor", ]
cd$patient_short <- substr(cd$patient, 1, 12)
tcga_tnbc$patient_short <- substr(tcga_tnbc$patient_id, 1, 12)
cd <- cd[cd$patient_short %in% tcga_tnbc$patient_short, ]
cd$OS_days <- ifelse(cd$vital_status == "Dead",
                     as.numeric(cd$days_to_death),
                     as.numeric(cd$days_to_last_follow_up))
cd$OS_event <- ifelse(cd$vital_status == "Dead", 1, 0)
cd <- cd[!is.na(cd$OS_days) & !is.na(cd$OS_event) & cd$OS_days > 0, ]

fpkm <- assay(se, "fpkm_unstrand")
ensembl_se <- sub("\\..*", "", rownames(fpkm))
sig_idx <- match(lasso_signature$ENSEMBL, ensembl_se)
sig_found <- !is.na(sig_idx)
tcga_expr <- t(fpkm[sig_idx[sig_found], rownames(cd)])
colnames(tcga_expr) <- lasso_signature$SYMBOL[sig_found]
tcga_expr <- scale(log2(tcga_expr + 1))
risk_tcga <- as.numeric(tcga_expr[, intersect(colnames(tcga_expr), names(gene_betas))] %*%
                        gene_betas[intersect(colnames(tcga_expr), names(gene_betas))])

met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_sample_clinical.rds"))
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
avail_met <- intersect(rownames(met_expr), names(gene_betas))
m_expr <- scale(t(met_expr[avail_met, met_tnbc$patientId]))
risk_met <- as.numeric(m_expr %*% gene_betas[avail_met])

# Package cohorts
cohorts <- list(
  "SCAN-B_train" = list(risk = risk_train,
                        time = metadata_train$OS_days,
                        event = metadata_train$OS_event),
  "SCAN-B_test"  = list(risk = risk_test,
                        time = metadata_test$OS_days,
                        event = metadata_test$OS_event),
  "TCGA"         = list(risk = risk_tcga,
                        time = cd$OS_days, event = cd$OS_event),
  "METABRIC"     = list(risk = risk_met,
                        time = met_tnbc$OS_days, event = met_tnbc$OS_event)
)

for (nm in names(cohorts)) {
  cat(sprintf("%-15s n=%d, events=%d (%.1f%%), maxT=%.0f days\n",
              nm, length(cohorts[[nm]]$time), sum(cohorts[[nm]]$event),
              100 * mean(cohorts[[nm]]$event),
              as.numeric(max(cohorts[[nm]]$time))))
}

# ==============================================================================
# 1. BOOTSTRAP C-INDEX (stratified by event)
# ==============================================================================

cat("\n=== 1. Bootstrap C-index (1000 iterations, stratified by event) ===\n")

boot_cindex <- function(risk, time, event, B = N_BOOT) {
  n <- length(time)
  idx_event <- which(event == 1)
  idx_cens  <- which(event == 0)
  cidx <- replicate(B, {
    s <- c(sample(idx_event, length(idx_event), replace = TRUE),
           sample(idx_cens,  length(idx_cens),  replace = TRUE))
    tryCatch({
      survival::concordance(
        coxph(Surv(time[s], event[s]) ~ risk[s]))$concordance
    }, error = function(e) NA)
  })
  cidx <- cidx[!is.na(cidx)]
  c(median = median(cidx),
    mean   = mean(cidx),
    lo     = quantile(cidx, 0.025, names = FALSE),
    hi     = quantile(cidx, 0.975, names = FALSE),
    sd     = sd(cidx))
}

set.seed(55)
boot_results <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  b <- boot_cindex(co$risk, co$time, co$event)
  data.frame(Cohort = nm,
             C_median = round(b["median"], 3),
             C_mean   = round(b["mean"], 3),
             CI_lo    = round(b["lo"], 3),
             CI_hi    = round(b["hi"], 3),
             SD       = round(b["sd"], 4))
}))
print(boot_results)

# ==============================================================================
# 2. TIME-DEPENDENT AUC (3, 5, 10 years)
# ==============================================================================

cat("\n=== 2. Time-dependent AUC (timeROC) ===\n")

td_auc <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  tp <- TIME_POINTS[TIME_POINTS < max(co$time)]
  if (length(tp) == 0) return(NULL)
  res <- tryCatch(
    timeROC(T = co$time, delta = co$event, marker = co$risk,
            cause = 1, times = tp, iid = TRUE),
    error = function(e) NULL)
  if (is.null(res)) return(NULL)
  data.frame(Cohort = nm,
             Years  = tp / 365.25,
             AUC    = round(res$AUC, 3),
             AUC_se = round(res$inference$vect_sd_1, 3))
}))
print(td_auc)

# ==============================================================================
# 3. RISK QUARTILES (dose-response)
# ==============================================================================

cat("\n=== 3. Hazard ratios by risk quartile (reference = Q1) ===\n")

quartile_hrs <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  qg <- cut(co$risk, breaks = quantile(co$risk, 0:4/4),
            labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
  fit <- tryCatch(coxph(Surv(co$time, co$event) ~ qg),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)
  data.frame(Cohort   = nm,
             Quartile = rownames(s$coefficients),
             HR       = round(s$coefficients[, "exp(coef)"], 2),
             CI_lo    = round(s$conf.int[, "lower .95"], 2),
             CI_hi    = round(s$conf.int[, "upper .95"], 2),
             p        = signif(s$coefficients[, "Pr(>|z|)"], 3))
}))
quartile_hrs$Quartile <- gsub("qg", "", quartile_hrs$Quartile)
print(quartile_hrs)

# ==============================================================================
# 4. CALIBRATION (observed vs predicted survival at 5 years)
# ==============================================================================

cat("\n=== 4. Calibration at 5 years ===\n")

# Fit Cox on train, predict on each cohort
cox_train <- coxph(Surv(metadata_train$OS_days, metadata_train$OS_event) ~
                   risk_train, x = TRUE)

plot_calibration <- function(risk, time, event, cox_fit, t_year = 5,
                             cohort_name, n_groups = 5) {
  # Predicted survival at t_year for each subject
  new_data <- data.frame(risk_train = risk)
  sf <- survfit(cox_fit, newdata = new_data, se.fit = FALSE)
  # Extract prob at nearest time point
  target_t <- t_year * 365.25
  idx <- which.min(abs(sf$time - target_t))
  pred_surv <- sf$surv[idx, ]
  pred_risk <- 1 - pred_surv

  # Group by predicted risk
  gp <- cut(pred_risk, breaks = quantile(pred_risk, (0:n_groups)/n_groups),
            include.lowest = TRUE, labels = paste0("G", 1:n_groups))
  obs <- sapply(levels(gp), function(g) {
    sel <- gp == g & !is.na(gp)
    fit_g <- survfit(Surv(time[sel], event[sel]) ~ 1)
    idx_g <- which.min(abs(fit_g$time - target_t))
    1 - fit_g$surv[idx_g]
  })
  pred <- tapply(pred_risk, gp, mean)

  data.frame(Cohort = cohort_name,
             Group = names(obs),
             Predicted = round(pred, 3),
             Observed  = round(obs, 3))
}

calib <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  if (max(co$time) < 5 * 365.25) return(NULL)
  tryCatch(plot_calibration(co$risk, co$time, co$event, cox_train,
                            t_year = 5, cohort_name = nm),
           error = function(e) {cat("  ", nm, ": error\n"); NULL})
}))
print(calib)

# Calibration plot
if (!is.null(calib) && nrow(calib) > 0) {
  fig_cal <- ggplot(calib, aes(x = Predicted, y = Observed, color = Cohort)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = OI_GREY) +
    geom_point(size = 3) +
    geom_line(aes(group = Cohort), linewidth = 0.6) +
    scale_color_manual(values = c("SCAN-B_train" = OI_BLUE,
                                  "SCAN-B_test"  = "#56B4E9",
                                  "TCGA"         = OI_ORANGE,
                                  "METABRIC"     = OI_PURPLE)) +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Predicted 5-year event probability",
         y = "Observed 5-year event probability",
         title = "Calibration at 5 years",
         subtitle = "Dashed = perfect calibration") +
    theme_tnbc()
  ggsave(file.path(FIGURES_DIR, "FigureS_calibration_5y.png"),
         fig_cal, width = 6, height = 6, dpi = 300)
}

# ==============================================================================
# 5. KM PLOT BY RISK QUARTILE
# ==============================================================================

cat("\n=== 5. KM plots by risk quartile ===\n")

# The four-group log-rank p printed on each KM figure is labelled with
# format_p() of _config.R, the same rule as the text.
library(survminer)
# Cohort names printed in the KM titles (the list keys are internal)
KM_COHORT_LABEL <- c("SCAN-B_train" = "SCAN-B training",
                     "SCAN-B_test"  = "SCAN-B test",
                     "TCGA"         = "TCGA",
                     "METABRIC"     = "METABRIC")
# Text size in pt for every element of the KM PNG. The 4.1-in-wide PNG is
# shown at about 7.7 cm in the supplement (11 pt prints at about 8 pt) and
# embedded in Figures 1 and 2 of the manuscript, where it prints at 6 pt or
# more (figures_main.R sizes those panels for it).
KM_TXT <- 11
KM_W <- 4.1; KM_H <- 4.8
# Height of the risk-table panel relative to the curve panel
KM_TABLE_REL <- 0.36
km_table_theme <- theme_cleantable() +
  theme(plot.title  = element_text(size = KM_TXT, face = "bold"),
        axis.text.y = element_text(size = KM_TXT, face = "bold"),
        panel.grid  = element_blank())
km_logrank <- list()
for (nm in names(cohorts)) {
  co <- cohorts[[nm]]
  qg <- cut(co$risk, breaks = quantile(co$risk, 0:4/4),
            labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
  # Time in years for display, log-rank test unaffected by the time scale
  df <- data.frame(time = co$time / 365.25, event = co$event, Quartile = qg)
  fit <- survfit(Surv(time, event) ~ Quartile, data = df)
  # Four-group log-rank test of the figure (the survdiff that ggsurvplot
  # runs for pval = TRUE), kept in km_logrank.tsv as the source of the text
  lr    <- survdiff(Surv(time, event) ~ Quartile, data = df)
  lr_df <- length(lr$n) - 1L
  lr_p  <- pchisq(lr$chisq, lr_df, lower.tail = FALSE)
  km_logrank[[nm]] <- data.frame(Cohort = nm, n = sum(lr$n),
                                 events = sum(lr$obs),
                                 chisq = round(lr$chisq, 3), df = lr_df,
                                 p = signif(lr_p, 2), p_unrounded = lr_p,
                                 p_label = format_p(lr_p))
  p <- ggsurvplot(fit, data = df, pval = format_p(lr_p),
                  pval.size = KM_TXT / .pt,
                  risk.table = TRUE,
                  palette = c(OI_BLUE, "#56B4E9", OI_ORANGE, OI_PURPLE),
                  legend.labs = levels(qg), legend.title = "Risk quartile",
                  title = sprintf("%s by risk quartile", KM_COHORT_LABEL[[nm]]),
                  xlab = "Time (years)", ylab = "Overall survival",
                  break.time.by = if (max(df$time) > 15) 5 else 2,
                  ggtheme = theme_tnbc(KM_TXT) +
                    theme(legend.position = "top",
                          legend.margin = margin(0, 0, 0, 0),
                          legend.box.spacing = unit(4, "pt")),
                  font.main = c(KM_TXT + 1, "bold"),
                  font.x = c(KM_TXT, "bold"), font.y = c(KM_TXT, "bold"),
                  font.tickslab = KM_TXT, font.legend = KM_TXT,
                  fontsize = KM_TXT / .pt,
                  risk.table.title = "Number at risk",
                  tables.theme = km_table_theme,
                  risk.table.y.text = TRUE, risk.table.y.text.col = TRUE)
  # Curves and risk table stacked with patchwork, which aligns the left and
  # right edges of the two panel areas, so that each at-risk count sits
  # under its time tick. The print method of ggsurvplot equalises only the
  # panel widths, which shifts the table when its y-axis has no title.
  km_fig <- p$plot / (p$table + theme(legend.position = "none")) +
    plot_layout(heights = c(1, KM_TABLE_REL))
  png(file.path(FIGURES_DIR,
                sprintf("FigureS_km_quartiles_%s.png", nm)),
      width = KM_W, height = KM_H, units = "in", res = 300)
  print(km_fig)
  dev.off()
}
km_logrank <- do.call(rbind, km_logrank)
rownames(km_logrank) <- NULL
print(km_logrank)

# ==============================================================================
# 6. CONTINUOUS HR PER 1-SD OF RISK SCORE (within each cohort)
# ==============================================================================
# Rationale: reporting HR from raw risk score is scale-dependent on the sum of
# betas and not comparable across cohorts. HR per 1-SD is the standard
# reporting convention for continuous prognostic scores (e.g., Royston and
# Altman).

cat("\n=== 6. HR per 1-SD of risk score ===\n")

hr_per_sd <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  rs_sd <- sd(co$risk)
  risk_std <- co$risk / rs_sd
  fit <- coxph(Surv(co$time, co$event) ~ risk_std)
  s <- summary(fit)
  data.frame(Cohort   = nm,
             Risk_SD  = round(rs_sd, 3),
             HR_per_SD = round(s$coefficients[1, "exp(coef)"], 3),
             CI_lo    = round(s$conf.int[1, "lower .95"], 3),
             CI_hi    = round(s$conf.int[1, "upper .95"], 3),
             p        = signif(s$coefficients[1, "Pr(>|z|)"], 3),
             # unrounded p for the evidence-strength rule of headline_summary.R
             p_unrounded = s$coefficients[1, "Pr(>|z|)"])
}))
print(hr_per_sd)

# ==============================================================================
# 7. CALIBRATION SLOPE (van Houwelingen / Royston)
# ==============================================================================
# For each external cohort, fit Cox on the linear predictor (PI) derived with
# frozen training betas. The coefficient of PI is the calibration slope:
#   slope = 1  -> perfectly calibrated
#   slope < 1  -> optimistic (overfit on training)
#   slope > 1  -> underfit (signal stronger in external cohort)
# References: van Houwelingen HC, Stat Med 2000. Royston and Altman,
# BMC MRM 2013.

cat("\n=== 7. Calibration slope (van Houwelingen) ===\n")

calibration_slope <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  # PI is the risk score itself (linear predictor with frozen train betas)
  fit <- coxph(Surv(co$time, co$event) ~ co$risk)
  s <- summary(fit)
  slope <- s$coefficients[1, "coef"]
  se    <- s$coefficients[1, "se(coef)"]
  data.frame(Cohort = nm,
             Slope  = round(slope, 3),
             CI_lo  = round(slope - 1.96 * se, 3),
             CI_hi  = round(slope + 1.96 * se, 3),
             SE     = round(se, 3),
             p_vs_1 = signif(2 * pnorm(-abs((slope - 1) / se)), 3))
}))
print(calibration_slope)
cat("  Interpretation: slope close to 1 = well calibrated.\n")
cat("                  p_vs_1 tests H0: slope = 1.\n")

# ==============================================================================
# 8. PROPORTIONAL HAZARDS ASSUMPTION (Schoenfeld residuals)
# ==============================================================================
# Rationale: Cox models assume constant HR over time. With OS follow-up
# >5 years in SCAN-B/METABRIC, violations would bias both C-index and HR
# estimates. cox.zph() tests H0 that the log(HR) is constant in time for
# each covariate and globally.
#   p > 0.05 -> no evidence against PH (safe to report HR)
#   p < 0.05 -> time-varying effect, consider stratified model or
#               reporting HR at specific time points.

cat("\n=== 8. Proportional hazards assumption (Schoenfeld) ===\n")

ph_test <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  fit <- coxph(Surv(co$time, co$event) ~ co$risk)
  zph <- survival::cox.zph(fit, transform = "km", global = TRUE)
  # cox.zph returns rho, chisq, df, p per variable plus a GLOBAL row
  tbl <- as.data.frame(zph$table)
  tbl$Cohort   <- nm
  tbl$Variable <- rownames(tbl)
  tbl[, c("Cohort", "Variable", "chisq", "df", "p")]
}))
ph_test$PH_ok <- ph_test$p > 0.05
rownames(ph_test) <- NULL
ph_test$chisq <- round(as.numeric(ph_test$chisq), 3)
ph_test$p     <- signif(as.numeric(ph_test$p), 3)
print(ph_test)

violations <- ph_test[!ph_test$PH_ok & ph_test$Variable == "GLOBAL", ]
if (nrow(violations) > 0) {
  cat(sprintf("\n  WARNING: Global PH assumption violated in %d cohort(s): %s\n",
              nrow(violations), paste(violations$Cohort, collapse = ", ")))
  cat("  Consider stratified Cox or time-varying effect reporting.\n")
} else {
  cat("\n  All cohorts: global PH assumption not rejected (p > 0.05).\n")
}

saveRDS(ph_test, file.path(RESULTS_DIR, "ph_schoenfeld.rds"))
write.table(ph_test, file.path(RESULTS_DIR, "ph_schoenfeld.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --- Save -------------------------------------------------------------------

saveRDS(boot_results,      file.path(RESULTS_DIR, "bootstrap_cindex.rds"))
saveRDS(td_auc,            file.path(RESULTS_DIR, "time_dependent_auc.rds"))
saveRDS(quartile_hrs,      file.path(RESULTS_DIR, "quartile_hrs.rds"))
saveRDS(calib,             file.path(RESULTS_DIR, "calibration_5y.rds"))
saveRDS(hr_per_sd,         file.path(RESULTS_DIR, "hr_per_sd.rds"))
saveRDS(calibration_slope, file.path(RESULTS_DIR, "calibration_slope.rds"))

write.table(boot_results,      file.path(RESULTS_DIR, "bootstrap_cindex.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(td_auc,            file.path(RESULTS_DIR, "time_dependent_auc.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(quartile_hrs,      file.path(RESULTS_DIR, "quartile_hrs.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(km_logrank,        file.path(RESULTS_DIR, "km_logrank.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(calib,             file.path(RESULTS_DIR, "calibration_5y.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(hr_per_sd,         file.path(RESULTS_DIR, "hr_per_sd.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(calibration_slope, file.path(RESULTS_DIR, "calibration_slope.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
