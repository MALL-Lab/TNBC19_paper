#!/usr/bin/env Rscript
# ==============================================================================
# External recalibration (van Houwelingen / Royston & Altman)
#
# Rationale: calibration_slope.tsv (survival_metrics.R) reports slopes far
# from 1 for several external cohorts (see that TSV). A recalibration step
# re-fits a linear transformation of the prognostic index
# (PI) per external cohort before re-evaluating calibration and absolute risk.
#
# For each external cohort (SCAN-B test, TCGA, METABRIC):
#   PI_ext = X_ext %*% beta_train     (frozen train betas)
#   PI_cal = gamma_0 + gamma_1 * PI_ext
#   gamma_0, gamma_1 obtained via coxph(Surv_ext ~ PI_ext).
#   After recalibration: slope = 1 by construction.
#   Absolute-risk recalibration: also refit the baseline hazard S0_ext(t)
#   with coxph(..., x=TRUE, y=TRUE) and survfit(), so 5-year predictions
#   reflect the external cohort's event rate.
#
# Outputs:
#   results/recalibration_slopes.tsv/.rds    (pre/post slope + 95% CI, and the
#                                             C-index, invariant under a
#                                             monotone transform, as a sanity
#                                             check)
#   results/recalibration_5y.tsv/.rds        (5-y observed vs predicted,
#                                             pre/post)
#   figures/FigureS_recalibration_5y.png     (pre/post calibration plot)
# ==============================================================================

library(survival)
library(SummarizedExperiment)
library(org.Hs.eg.db)
library(ggplot2)
library(patchwork)
library(dplyr, warn.conflicts = FALSE)

source(file.path(here::here(), "scripts", "_config.R"))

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

# --- Risk scores recomputed as in survival_metrics.R ------------------------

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

# Build risk_score per cohort using frozen training betas and train-cohort
# center/sd (deployment scenario). Gene-only (no Age), so that the
# recalibration assesses the signature alone.
colnames(counts_train) <- sub("\\..*", "", colnames(counts_train))
colnames(counts_test)  <- sub("\\..*", "", colnames(counts_test))
sig_ens <- lasso_signature$ENSEMBL

train_sig_scaled <- scale(as.matrix(counts_train[, sig_ens]),
                          center = train_scaling$center,
                          scale = train_scaling$scale)
colnames(train_sig_scaled) <- lasso_signature$SYMBOL
risk_train <- as.numeric(train_sig_scaled[, names(gene_betas)] %*% gene_betas)

test_sig_scaled <- scale(as.matrix(counts_test[, sig_ens]),
                         center = train_scaling$center,
                         scale = train_scaling$scale)
colnames(test_sig_scaled) <- lasso_signature$SYMBOL
risk_test <- as.numeric(test_sig_scaled[, names(gene_betas)] %*% gene_betas)

# --- TCGA + METABRIC risk scores (external-scale, since we cannot apply the
#     SCAN-B train-scale to other platforms fairly, genes are comparable
#     at z-score level only) ---------------------------------------------------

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
risk_tcga <- as.numeric(
  tcga_expr[, intersect(colnames(tcga_expr), names(gene_betas))] %*%
    gene_betas[intersect(colnames(tcga_expr), names(gene_betas))])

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
avail_met <- intersect(rownames(met_expr), names(gene_betas))
m_expr <- scale(t(met_expr[avail_met, met_tnbc$patientId]))
risk_met <- as.numeric(m_expr %*% gene_betas[avail_met])

cohorts <- list(
  "SCAN-B_test" = list(risk = risk_test,
                       time = metadata_test$OS_days,
                       event = metadata_test$OS_event),
  "TCGA"        = list(risk = risk_tcga,
                       time = cd$OS_days, event = cd$OS_event),
  "METABRIC"    = list(risk = risk_met,
                       time = met_tnbc$OS_days, event = met_tnbc$OS_event)
)

# ==============================================================================
# 1. Pre-recalibration slope + C-index
# ==============================================================================

cat("=== 1. Pre-recalibration (frozen train betas) ===\n")

pre_slope <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  fit <- coxph(Surv(co$time, co$event) ~ co$risk)
  s <- summary(fit)
  slope <- s$coefficients[1, "coef"]
  se    <- s$coefficients[1, "se(coef)"]
  cidx  <- survival::concordance(fit)$concordance
  data.frame(Cohort = nm, Stage = "pre",
             Slope  = round(slope, 3),
             Slope_SE = round(se, 3),
             Slope_lo = round(slope - 1.96 * se, 3),
             Slope_hi = round(slope + 1.96 * se, 3),
             C_index  = round(cidx, 3),
             p_vs_1 = signif(2 * pnorm(-abs((slope - 1) / se)), 3))
}))
print(pre_slope)

# ==============================================================================
# 2. Recalibrated risk: fit coxph(S ~ PI) per cohort, beta * risk + S0_ext   
# ==============================================================================

cat("\n=== 2. Recalibration (per-cohort Cox re-fit) ===\n")

# Helper: fit the recalibration Cox model and extract the recalibrated linear
# predictor, plus the absolute 5-y risk from S0_ext(1825) at risk = 0 and
# beta * risk.
recal_cohort <- function(risk, time, event, t_target_days = 1825) {
  fit <- coxph(Surv(time, event) ~ risk, x = TRUE, y = TRUE)
  lp  <- predict(fit, type = "lp")
  # Baseline S0(t) at t_target_days
  sf <- survfit(fit, newdata = data.frame(risk = 0))
  idx <- which.min(abs(sf$time - t_target_days))
  S0  <- as.numeric(sf$surv[idx])
  # Predicted absolute risk: 1 - S0^exp(beta * risk). S0 is the survival at
  # risk = 0, so the exponent is the uncentred linear predictor beta * risk
  # and not predict(type = "lp"), which is centred at the cohort mean
  pred_abs <- 1 - S0 ^ exp(coef(fit)[["risk"]] * risk)
  list(fit = fit, lp = lp, S0 = S0, pred_abs = pred_abs,
       t_target = t_target_days)
}

recal_results <- lapply(cohorts, function(co) {
  recal_cohort(co$risk, co$time, co$event)
})

post_slope <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co   <- cohorts[[nm]]
  rec  <- recal_results[[nm]]
  # Slope after recalibration = 1 by construction, but we refit on the LP to
  # verify and get SE for reporting
  fit <- coxph(Surv(co$time, co$event) ~ rec$lp)
  s <- summary(fit)
  slope <- s$coefficients[1, "coef"]
  se    <- s$coefficients[1, "se(coef)"]
  cidx  <- survival::concordance(fit)$concordance
  data.frame(Cohort = nm, Stage = "post",
             Slope  = round(slope, 3),
             Slope_SE = round(se, 3),
             Slope_lo = round(slope - 1.96 * se, 3),
             Slope_hi = round(slope + 1.96 * se, 3),
             C_index  = round(cidx, 3),
             p_vs_1 = signif(2 * pnorm(-abs((slope - 1) / se)), 3))
}))
print(post_slope)

slope_tbl <- rbind(pre_slope, post_slope)
slope_tbl <- slope_tbl[order(slope_tbl$Cohort, slope_tbl$Stage), ]

# ==============================================================================
# 3. 5-year calibration: pre (train-based) vs post (recalibrated) vs observed
# ==============================================================================

cat("\n=== 3. 5-year calibration (pre vs post recalibration) ===\n")

# Pre: use training-derived Cox to predict 5-y survival on external cohort.
cox_train <- coxph(Surv(metadata_train$OS_days, metadata_train$OS_event) ~
                    risk_train, x = TRUE)
target_t <- 5 * 365.25

pre_pred_surv <- function(risk_ext) {
  sf <- survfit(cox_train, newdata = data.frame(risk_train = risk_ext),
                se.fit = FALSE)
  idx <- which.min(abs(sf$time - target_t))
  as.numeric(sf$surv[idx, ])
}

calibration_points <- function(pred_risk, time, event, n_groups = 5,
                                 label) {
  gp <- cut(pred_risk,
            breaks = unique(quantile(pred_risk, (0:n_groups)/n_groups)),
            include.lowest = TRUE)
  if (length(levels(gp)) < 2) return(NULL)
  obs <- sapply(levels(gp), function(g) {
    sel <- gp == g & !is.na(gp)
    if (sum(sel) < 5) return(NA_real_)
    fit_g <- survfit(Surv(time[sel], event[sel]) ~ 1)
    idx_g <- which.min(abs(fit_g$time - target_t))
    1 - as.numeric(fit_g$surv[idx_g])
  })
  pred <- tapply(pred_risk, gp, mean)
  data.frame(Stage = label, Group = seq_along(pred),
             Predicted = round(as.numeric(pred), 3),
             Observed  = round(obs, 3))
}

cal5 <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  if (max(co$time) < target_t) return(NULL)
  # Pre: 1 - S_train(t | risk_ext)
  pre_pred_risk <- 1 - pre_pred_surv(co$risk)
  pre_df <- calibration_points(pre_pred_risk, co$time, co$event,
                               label = "pre")
  # Post: use recalibrated model's predicted absolute risk
  post_pred_risk <- recal_results[[nm]]$pred_abs
  post_df <- calibration_points(post_pred_risk, co$time, co$event,
                                label = "post")
  if (is.null(pre_df) && is.null(post_df)) return(NULL)
  df <- rbind(pre_df, post_df)
  df$Cohort <- nm
  df
}))

if (!is.null(cal5) && nrow(cal5) > 0) {
  cal5 <- cal5[, c("Cohort", "Stage", "Group", "Predicted", "Observed")]
  print(cal5)
}

# ==============================================================================
# 4. Save
# ==============================================================================

saveRDS(slope_tbl, file.path(RESULTS_DIR, "recalibration_slopes.rds"))
write.table(slope_tbl,
            file.path(RESULTS_DIR, "recalibration_slopes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

if (!is.null(cal5)) {
  saveRDS(cal5, file.path(RESULTS_DIR, "recalibration_5y.rds"))
  write.table(cal5, file.path(RESULTS_DIR, "recalibration_5y.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

# ==============================================================================
# 5. Figure: two panels (before and after recalibration), cohorts by colour
# ==============================================================================

if (!is.null(cal5) && nrow(cal5) > 0) {
  cal5$Stage <- factor(cal5$Stage, levels = c("pre", "post"),
                       labels = c("Pre-recalibration",
                                  "Post-recalibration"))
  fig <- ggplot(cal5, aes(x = Predicted, y = Observed, color = Cohort)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = OI_GREY) +
    geom_point(size = 2.6) +
    geom_line(aes(group = interaction(Cohort, Stage)), linewidth = 0.5) +
    facet_wrap(~ Stage) +
    scale_color_manual(values = c("SCAN-B_test" = "#56B4E9",
                                  "TCGA"        = OI_ORANGE,
                                  "METABRIC"    = OI_PURPLE),
                       breaks = c("SCAN-B_test", "TCGA", "METABRIC"),
                       labels = c("SCAN-B test", "TCGA", "METABRIC")) +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Predicted 5-year event probability",
         y = "Observed 5-year event probability",
         title = "External recalibration at 5 years",
         subtitle = "Dashed = perfect calibration") +
    theme_tnbc() +
    theme(strip.text = element_text(face = "bold", size = rel(0.9)),
          plot.subtitle = element_text(color = "#555555", hjust = 0,
                                       size = rel(0.9)),
          panel.spacing.x = unit(1.2, "lines"))
  ggsave(file.path(FIGURES_DIR, "FigureS_recalibration_5y.png"),
         fig, width = 8, height = 4.8, dpi = 300)
  cat(sprintf("  Saved: %s\n",
              file.path(FIGURES_DIR, "FigureS_recalibration_5y.png")))
}

cat("\nDone.\n")
