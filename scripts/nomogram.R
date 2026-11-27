#!/usr/bin/env Rscript
# ==============================================================================
# Clinical nomogram combining TNBC-19 risk score with clinical covariates
#
# Builds a Cox model with rms::cph and renders a nomogram that predicts
# 3- and 5-year overall survival from:
#   - TNBC-19 risk score (per 1-SD)
#   - Age (restricted cubic spline, 3 knots)
#   - Tumor stage (pT grouped)
#   - Nottingham histologic grade (NHG, G3 vs G1-2)
#   - Lymph node status (LN)
#
# Fitted on the full SCAN-B cohort (train + test pooled), so the apparent
# C-index is in-sample. Also reports Harrell's C and performs internal
# validation via rms::validate (bootstrap 1000x, optimism-corrected C-index
# and calibration slope) and rms::calibrate (bootstrap 1000x).
#
# Inputs:  pipeline.R outputs (counts, metadata, frozen betas and training
#          scaling), risk_score_std recomputed here.
# Outputs: figures/Figure_nomogram.png,
#          figures/FigureS_calibration_rms_5y.png,
#          results/nomogram_cph_fit.rds, results/nomogram_object.rds,
#          results/nomogram_validate.rds,
#          results/nomogram_validate_summary.rds/.tsv,
#          results/nomogram_calibrate_5y.rds
# ==============================================================================

library(survival)
library(rms)
library(dplyr, warn.conflicts = FALSE)

PROJECT_ROOT <- here::here()
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")
FIGURES_DIR  <- file.path(PROJECT_ROOT, "figures")

AGE_COL <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."

# --- Load data --------------------------------------------------------------

counts_train    <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test     <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train  <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test   <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]

# --- Recompute risk_score on full SCAN-B (train+test) -----------------------

counts_all <- rbind(counts_train, counts_test)
meta_all   <- rbind(metadata_train, metadata_test)

sig_expr <- as.matrix(counts_all[, names(gene_betas)])
sig_expr <- scale(sig_expr,
                  center = train_scaling$center, scale = train_scaling$scale)
risk_score <- as.numeric(sig_expr %*% gene_betas)

# Standardize to 1-SD using training SD only (to keep the nomogram's
# "risk score" axis interpretable as SD units of the training cohort)
risk_train_only <- as.numeric(
  scale(as.matrix(counts_train[, names(gene_betas)]),
        center = train_scaling$center,
        scale = train_scaling$scale) %*% gene_betas)
rs_sd_train <- sd(risk_train_only)

df <- data.frame(
  OS_days        = meta_all$OS_days,
  OS_event       = meta_all$OS_event,
  risk_score_std = risk_score / rs_sd_train,
  age            = as.numeric(meta_all[[AGE_COL]]),
  pT             = meta_all$pT,
  # Grade collapsed to G3 vs G1-2 (only 8 G1 complete cases), as in
  # multivariable_clinical.R
  NHG            = factor(ifelse(meta_all$NHG == 3, "G3", "G1-2"),
                          levels = c("G1-2", "G3")),
  LN             = meta_all$LN,
  stringsAsFactors = FALSE
)

df$pT_grouped <- case_when(
  grepl("^T1", df$pT)      ~ "T1",
  df$pT == "T2"            ~ "T2",
  df$pT %in% c("T3", "T4") ~ "T3plus",
  TRUE                     ~ NA_character_
)
df$pT_grouped <- factor(df$pT_grouped, levels = c("T1", "T2", "T3plus"))

df <- df[complete.cases(df[, c("OS_days", "OS_event", "risk_score_std",
                               "age", "pT_grouped", "NHG", "LN")]), ]

# Display names for the nomogram. Renaming factor levels and coding the
# binary LN as a two-level factor leave the model unchanged (same reference
# levels and the same 0/1 contrast). intToUtf8(8211) is an en dash, written
# so to keep the source ASCII.
levels(df$pT_grouped) <- c("T1", "T2", "T3+")
levels(df$NHG)        <- c(paste0("1", intToUtf8(8211), "2"), "3")
df$LN <- factor(ifelse(df$LN == 1, "Positive", "Negative"),
                levels = c("Negative", "Positive"))
label(df$risk_score_std) <- "Risk score (per 1-SD)"
label(df$age)            <- "Age (years)"
label(df$pT_grouped)     <- "T stage"
label(df$NHG)            <- "Grade"
label(df$LN)             <- "Node status"

cat(sprintf("=== Nomogram on the full SCAN-B cohort, train + test pooled, in-sample (n=%d, events=%d) ===\n",
            nrow(df), sum(df$OS_event)))
cat(sprintf("SD(risk_score) in training = %.3f\n", rs_sd_train))

# --- Fit Cox with rms::cph --------------------------------------------------

dd <- datadist(df)
options(datadist = "dd")

cph_fit <- cph(Surv(OS_days, OS_event) ~ risk_score_std + rcs(age, 3) +
                 pT_grouped + NHG + LN,
               data = df, x = TRUE, y = TRUE, surv = TRUE,
               time.inc = 1825)  # 5-year reference

cat("\n--- cph model summary ---\n")
print(cph_fit)
cat(sprintf("\nHarrell's C (apparent, in-sample): %.3f\n",
            rcorr.cens(-predict(cph_fit), Surv(df$OS_days, df$OS_event))[1]))

# --- Nomogram (3y + 5y OS) --------------------------------------------------

surv_fn <- Survival(cph_fit)
surv3 <- function(lp) surv_fn(1095, lp)  # 3 years (days)
surv5 <- function(lp) surv_fn(1825, lp)  # 5 years (days)

NOM_FUN_AT <- c(0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99)

# Nomogram object saved to results/ (default axis values)
nom <- nomogram(
  cph_fit,
  fun = list(surv3, surv5),
  funlabel = c("3-year OS probability", "5-year OS probability"),
  fun.at = NOM_FUN_AT,
  lp = FALSE
)

# Drawing copy with chosen ages on the age axis (display only, the model and
# the saved object are unchanged). Ages in the data run from 30 to 95. The
# spline effect of age is U-shaped and nearly flat below 60 (30, 50 and 60
# lie within about 1.5 points of each other), so only these three ages are
# marked there. rms draws the falling part of a non-monotonic axis (30 to 50)
# below the line and the rising part (60 on) above it.
AGE_AT <- c(30, 50, 60, 70, 75, 80, 85, 90, 95)
nom_plot <- nomogram(
  cph_fit,
  age = AGE_AT,
  fun = list(surv3, surv5),
  funlabel = c("3-year OS probability", "5-year OS probability"),
  fun.at = NOM_FUN_AT,
  lp = FALSE
)

NOM_CEX_AXIS <- 0.95
png(file.path(FIGURES_DIR, "Figure_nomogram.png"),
    width = 9, height = 6.6, units = "in", res = 300)
par(mar = c(0.8, 1.1, 2.2, 1))
# Ages 50 (0 points) and 30 (1.25 points) are both labelled below the line,
# too close for centred labels. They stay on one line, each label set off
# to the outer side of its tick: "50" ends at its tick and "30" starts at
# its tick. Labels are centred by axis(), so the offset is made of spaces
# as wide as the label itself, measured on this device.
sp_n <- ceiling(strwidth("50", units = "inches", cex = NOM_CEX_AXIS) /
                strwidth(" ",  units = "inches", cex = NOM_CEX_AXIS))
age_lab <- as.character(AGE_AT)
age_lab[AGE_AT == 50] <- paste0("50", strrep(" ", sp_n))
age_lab[AGE_AT == 30] <- paste0(strrep(" ", sp_n), "30")
nom_plot[[label(df$age)]]$age <- age_lab
# force.label = TRUE draws every label (rms otherwise drops one of a close
# pair), so the render has to be checked for collisions after any change.
plot(nom_plot, xfrac = 0.3, cex.axis = NOM_CEX_AXIS, cex.var = 1.0,
     force.label = TRUE, col.grid = c("#CCCCCC", "#EEEEEE"),
     total.points.label = "Total points")
title(main = "TNBC overall survival nomogram (full SCAN-B cohort)",
      cex.main = 1.1)
dev.off()
cat(sprintf("  Saved: %s\n",
            file.path(FIGURES_DIR, "Figure_nomogram.png")))

# --- Internal validation: bootstrap optimism-corrected C + slope ------------

cat("\n--- Internal validation (bootstrap B=1000) ---\n")
# B=1000, the minimum number of bootstrap replicates used throughout the
# analysis, so that the optimism estimates are stable.
set.seed(55)
val <- validate(cph_fit, method = "boot", B = 1000,
                dxy = TRUE, u = 1825, pr = FALSE)
print(val)

# Convert Dxy to C-index: C = (Dxy + 1) / 2
dxy_apparent  <- val["Dxy", "index.orig"]
dxy_optimism  <- val["Dxy", "optimism"]
dxy_corrected <- val["Dxy", "index.corrected"]
slope         <- val["Slope", "index.corrected"]

c_apparent   <- (dxy_apparent  + 1) / 2
c_corrected  <- (dxy_corrected + 1) / 2

cat(sprintf("\n  C-index apparent:           %.3f\n", c_apparent))
cat(sprintf("  C-index optimism:           %.3f\n", dxy_optimism / 2))
cat(sprintf("  C-index optimism-corrected: %.3f\n", c_corrected))
cat(sprintf("  Calibration slope (corr.):  %.3f (1 = perfect)\n", slope))

validate_tbl <- data.frame(
  Metric = c("C-index apparent",
             "C-index optimism",
             "C-index optimism-corrected",
             "Calibration slope (corrected)"),
  Value  = round(c(c_apparent,
                   dxy_optimism / 2,
                   c_corrected,
                   slope), 3)
)

# --- Calibration curve at 5 years (rms::calibrate) --------------------------

cat("\n--- Calibration curve at 5 years (B=1000) ---\n")
set.seed(55)
cal5 <- tryCatch(
  calibrate(cph_fit, method = "boot", B = 1000, u = 1825,
            m = max(30, floor(nrow(df) / 5))),
  error = function(e) { cat("  calibrate error:", e$message, "\n"); NULL })

if (!is.null(cal5)) {
  png(file.path(FIGURES_DIR, "FigureS_calibration_rms_5y.png"),
      width = 6, height = 6, units = "in", res = 300)
  plot(cal5, xlab = "Predicted 5-year OS", ylab = "Observed 5-year OS",
       subtitles = FALSE)
  title(main = "Bootstrap-calibrated 5-year OS (B=1000)", cex.main = 1.0)
  dev.off()
  cat(sprintf("  Saved: %s\n",
              file.path(FIGURES_DIR, "FigureS_calibration_rms_5y.png")))
}

# --- Save -------------------------------------------------------------------

saveRDS(cph_fit,      file.path(RESULTS_DIR, "nomogram_cph_fit.rds"))
saveRDS(nom,          file.path(RESULTS_DIR, "nomogram_object.rds"))
saveRDS(val,          file.path(RESULTS_DIR, "nomogram_validate.rds"))
saveRDS(validate_tbl, file.path(RESULTS_DIR, "nomogram_validate_summary.rds"))
write.table(validate_tbl,
            file.path(RESULTS_DIR, "nomogram_validate_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
if (!is.null(cal5)) saveRDS(cal5, file.path(RESULTS_DIR, "nomogram_calibrate_5y.rds"))

cat("\nDone.\n")
