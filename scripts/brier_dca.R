#!/usr/bin/env Rscript
# ==============================================================================
# Clinical utility metrics: integrated Brier score + Decision Curve Analysis
# Rationale: the C-index measures discrimination but not calibration
# or clinical net benefit. Brier + DCA address these.
# ==============================================================================

library(survival)
library(pec)
library(riskRegression)
library(dplyr, warn.conflicts = FALSE)
library(ggplot2)

PROJECT_ROOT <- here::here()
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")
FIGURES_DIR  <- file.path(PROJECT_ROOT, "figures")

# --- Okabe-Ito --------------------------------------------------------------
OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#E69F00"
OI_PURPLE <- "#CC79A7"
OI_GREY   <- "#999999"
OI_SKY    <- "#56B4E9"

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

# --- Risk scores for SCAN-B training and test, recomputed from the frozen
#     betas and the training scaling as in survival_metrics.R ---------------

source_risk_scores <- function() {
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

  sig_ens <- lasso_signature$gene_versioned
  train_sig <- as.matrix(counts_train[, sig_ens])
  colnames(train_sig) <- lasso_signature$SYMBOL
  train_sig <- scale(train_sig, center = train_scaling$center,
                     scale = train_scaling$scale)
  risk_train <- as.numeric(train_sig[, names(gene_betas)] %*% gene_betas)

  test_sig <- as.matrix(counts_test[, sig_ens])
  colnames(test_sig) <- lasso_signature$SYMBOL
  test_sig <- scale(test_sig, center = train_scaling$center,
                    scale = train_scaling$scale)
  risk_test <- as.numeric(test_sig[, names(gene_betas)] %*% gene_betas)

  list(
    "SCAN-B_train" = list(risk = risk_train,
                          time = metadata_train$OS_days,
                          event = metadata_train$OS_event),
    "SCAN-B_test"  = list(risk = risk_test,
                          time = metadata_test$OS_days,
                          event = metadata_test$OS_event)
  )
}

cohorts <- source_risk_scores()

# ==============================================================================
# 1. INTEGRATED BRIER SCORE
# ==============================================================================

cat("=== 1. Integrated Brier Score (train/test) ===\n")

fit_train <- coxph(Surv(time, event) ~ risk,
                   data = as.data.frame(cohorts[["SCAN-B_train"]]),
                   x = TRUE, y = TRUE)
null_train <- coxph(Surv(time, event) ~ 1,
                    data = as.data.frame(cohorts[["SCAN-B_train"]]),
                    x = TRUE, y = TRUE)

eval_times <- seq(365, 3650, by = 365)  # yearly from 1y to 10y

brier_train <- pec(list(Null = null_train, Signature = fit_train),
                   data = as.data.frame(cohorts[["SCAN-B_train"]]),
                   formula = Surv(time, event) ~ risk,
                   times = eval_times, cens.model = "marginal",
                   reference = FALSE)
cat("\nBrier scores, SCAN-B train (reference = null Kaplan-Meier):\n")
print(crps(brier_train, times = c(1825, 3650)))  # 5y, 10y integrated

# Same for test: the model fitted on training, evaluated on the test data
test_df <- as.data.frame(cohorts[["SCAN-B_test"]])
brier_test <- pec(list(Signature = fit_train),
                  data = test_df,
                  formula = Surv(time, event) ~ risk,
                  times = eval_times, cens.model = "marginal",
                  reference = TRUE)
cat("\nBrier scores, SCAN-B test:\n")
print(crps(brier_test, times = c(1825, 3650)))

# ==============================================================================
# 2. DECISION CURVE ANALYSIS (net benefit at 5 years)
# ==============================================================================

cat("\n=== 2. Decision Curve Analysis (5-year horizon) ===\n")

library(dcurves)

# Add predicted 5y mortality to data
train_df <- as.data.frame(cohorts[["SCAN-B_train"]])
train_df$pred_5y <- 1 - predictSurvProb(fit_train, newdata = train_df,
                                         times = 1825)[, 1]

test_df$pred_5y <- 1 - predictSurvProb(fit_train, newdata = test_df,
                                        times = 1825)[, 1]

dca_train <- dca(Surv(time, event) ~ pred_5y,
                 data = train_df, time = 1825,
                 thresholds = seq(0.05, 0.5, 0.025),
                 label = list(pred_5y = "TNBC-19 signature"))

dca_test <- dca(Surv(time, event) ~ pred_5y,
                data = test_df, time = 1825,
                thresholds = seq(0.05, 0.5, 0.025),
                label = list(pred_5y = "TNBC-19 signature"))

# Build plots (colours keyed by the dcurves labels so the signature is the
# highlighted curve, legend shared by both panels)
dca_cols <- c("TNBC-19 signature" = OI_BLUE, "Treat All" = OI_GREY,
              "Treat None" = "#000000")
dca_labs <- c("TNBC-19 signature" = "TNBC-19 signature",
              "Treat All" = "Treat all", "Treat None" = "Treat none")

plot_dca_panel <- function(dca_obj, title) {
  plot(dca_obj, smooth = FALSE) +
    scale_color_manual(values = dca_cols, breaks = names(dca_cols),
                       labels = dca_labs) +
    labs(title = title,
         x = "Threshold probability (5-year risk of death)",
         y = "Net benefit") +
    theme_tnbc(base_size = 12) +
    theme(legend.position = "bottom")
}

fig_dca_train <- plot_dca_panel(dca_train, "SCAN-B training")
fig_dca_test  <- plot_dca_panel(dca_test,  "SCAN-B test")

library(patchwork)
fig_dca <- (fig_dca_train + fig_dca_test) +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")
ggsave(file.path(FIGURES_DIR, "FigureS_DCA.png"),
       fig_dca, width = 8, height = 4, dpi = 300)

# Save DCA data (dca object stores data in $dca slot)
dca_train_df <- dca_train$dca
dca_test_df  <- dca_test$dca
dca_summary <- rbind(
  data.frame(Cohort = "SCAN-B_train", dca_train_df),
  data.frame(Cohort = "SCAN-B_test",  dca_test_df)
)
saveRDS(dca_summary, file.path(RESULTS_DIR, "dca_summary.rds"))
write.table(dca_summary, file.path(RESULTS_DIR, "dca_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ==============================================================================
# 3. BRIER SCORE PLOT (pec::plot)
# ==============================================================================

# Both panels label the covariate-free Kaplan-Meier model the same way (pec
# names it "Null" in training and "Reference" in test). The time axis stays
# in days internally and is labelled in years (ticks every 2 years).
brier_years <- seq(0, 10, by = 2)
brier_legend <- c("Kaplan-Meier reference", "TNBC-19 signature")

plot_brier_panel <- function(pec_obj, title, sig_col) {
  plot(pec_obj, xlim = c(0, 3650), ylim = c(0, 0.3),
       xlab = "Time (years)", ylab = "Prediction error (Brier score)",
       col = c("#000000", sig_col),
       axis1.at = brier_years * 365.25, axis1.labels = brier_years,
       axis2.las = 1,
       legend.legend = brier_legend, legend.cex = 0.9)
  title(main = title, adj = 0, line = 1.2, cex.main = 1.1)
}

png(file.path(FIGURES_DIR, "FigureS_brier.png"),
    width = 8, height = 4, units = "in", res = 300)
par(mfrow = c(1, 2), mar = c(4, 4.6, 2.8, 1), mgp = c(2.6, 0.7, 0))
plot_brier_panel(brier_train, "SCAN-B training", OI_BLUE)
plot_brier_panel(brier_test,  "SCAN-B test",     OI_BLUE)
dev.off()

# --- Save -------------------------------------------------------------------

saveRDS(brier_train, file.path(RESULTS_DIR, "brier_train.rds"))
saveRDS(brier_test,  file.path(RESULTS_DIR, "brier_test.rds"))

# Extract IBS at 5y and 10y into table
ibs_summary <- data.frame(
  Cohort = c(rep("SCAN-B_train", 4), rep("SCAN-B_test", 4)),
  Model  = c("Null", "Signature", "Null", "Signature",
             "Reference", "Signature", "Reference", "Signature"),
  Time_days = c(1825, 1825, 3650, 3650, 1825, 1825, 3650, 3650),
  IBS = c(as.numeric(crps(brier_train, times = 1825)),
          as.numeric(crps(brier_train, times = 3650)),
          as.numeric(crps(brier_test,  times = 1825)),
          as.numeric(crps(brier_test,  times = 3650)))
)
cat("\n=== Integrated Brier Scores summary ===\n")
print(ibs_summary)

write.table(ibs_summary, file.path(RESULTS_DIR, "integrated_brier_scores.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
