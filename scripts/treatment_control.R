#!/usr/bin/env Rscript
# ==============================================================================
# Treatment confounding control
# Rationale: TNBC patients receive heterogeneous chemo regimens
# Tests:
#  - Signature adjusted for TreatGroup
#  - Stratified analysis in chemo vs no-chemo
#  - Interaction: risk_score x treatment
# Data: SCAN-B only (TreatGroup). METABRIC does carry treatment annotation
# (CHEMOTHERAPY, RADIO_THERAPY and HORMONE_THERAPY, 0% missing in the TNBC IHC
# subset, n=276) but is not analysed here. TCGA lacks systematic treatment
# annotation (GDC treatment records list chemotherapy for 76/115 TNBC
# patients and carry no explicit "no chemotherapy" entry for the rest).
# ==============================================================================

library(survival)
library(dplyr, warn.conflicts = FALSE)
library(ggplot2)
library(survminer)

# Paths, log_step() and format_p()
source(file.path(here::here(), "scripts", "_config.R"))

OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#E69F00"
OI_VERMIL <- "#D55E00"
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

# --- Load data -------------------------------------------------------------

counts_train   <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test    <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

metadata_all <- rbind(metadata_train, metadata_test)
counts_all   <- rbind(counts_train, counts_test)
colnames(counts_all) <- sub("\\..*", "", colnames(counts_all))

# Risk score
gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]
sig_expr <- as.matrix(counts_all[, lasso_signature$ENSEMBL])
colnames(sig_expr) <- lasso_signature$SYMBOL
sig_expr <- scale(sig_expr, center = train_scaling$center,
                  scale = train_scaling$scale)
risk_score <- as.numeric(sig_expr[, names(gene_betas)] %*% gene_betas)

# --- Build working dataframe ------------------------------------------------

age_col <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."

df <- data.frame(
  OS_days = metadata_all$OS_days,
  OS_event = metadata_all$OS_event,
  risk     = risk_score,
  age      = as.numeric(metadata_all[[age_col]]),
  pT       = metadata_all$pT,
  NHG      = factor(metadata_all$NHG),
  LN       = metadata_all$LN,
  TreatGroup = metadata_all$TreatGroup,
  stringsAsFactors = FALSE
)

# Collapse treatment to three levels: None, Chemo (any group that includes
# chemotherapy) and Endo (endocrine therapy alone), any other value NA. The
# interaction test and the KM figure below keep only Chemo and None.
df$chemo_binary <- case_when(
  grepl("Chemo", df$TreatGroup) ~ "Chemo",
  df$TreatGroup == "None"       ~ "None",
  df$TreatGroup == "Endo"       ~ "Endo",
  TRUE                          ~ NA_character_
)
df$chemo_binary <- factor(df$chemo_binary,
                          levels = c("None", "Chemo", "Endo"))

cat("=== Treatment distribution ===\n")
print(table(df$chemo_binary, useNA = "always"))
cat(sprintf("\nEvents by treatment:\n"))
print(df %>% group_by(chemo_binary) %>%
      summarise(n = n(), events = sum(OS_event, na.rm = TRUE),
                pct = round(100 * mean(OS_event, na.rm = TRUE), 1)))

df_complete <- df[complete.cases(df[, c("OS_days","OS_event","risk",
                                        "chemo_binary")]), ]
cat(sprintf("\nUsing %d patients with treatment info\n", nrow(df_complete)))

# --- 1. Risk score in each treatment arm ----------------------------------

cat("\n=== 1. Risk score distribution by treatment ===\n")
print(df_complete %>% group_by(chemo_binary) %>%
      summarise(median_risk = round(median(risk), 3),
                IQR = paste0("[", round(quantile(risk, 0.25), 2), "-",
                             round(quantile(risk, 0.75), 2), "]")))
kw <- kruskal.test(risk ~ chemo_binary, data = df_complete)
cat(sprintf("Kruskal-Wallis: chi2=%.2f, p=%.2e\n",
            kw$statistic, kw$p.value))

# --- 2. Multivariable Cox with treatment -----------------------------------

cat("\n=== 2. Multivariable Cox: signature + treatment ===\n")

surv <- Surv(df_complete$OS_days, df_complete$OS_event)

m_risk   <- coxph(surv ~ risk, data = df_complete)
m_treat  <- coxph(surv ~ chemo_binary, data = df_complete)
m_both   <- coxph(surv ~ risk + chemo_binary, data = df_complete)
# Full model requires complete cases on all vars
df_full_cases <- df_complete[complete.cases(df_complete), ]
m_full <- coxph(Surv(OS_days, OS_event) ~ risk + chemo_binary + age + pT +
                NHG + LN, data = df_full_cases)

cat("Risk only:\n")
print(round(summary(m_risk)$conf.int, 3))

cat("\nTreatment only:\n")
print(round(summary(m_treat)$conf.int, 3))

cat("\nRisk + Treatment:\n")
print(round(summary(m_both)$conf.int, 3))

cat("\nLRT: risk adds to treatment?\n")
print(anova(m_treat, m_both))

# --- 3. Stratified analysis: risk score within each treatment arm ---------

cat("\n=== 3. Risk score stratified by treatment ===\n")

for (tr in levels(df_complete$chemo_binary)) {
  sub_df <- df_complete[df_complete$chemo_binary == tr &
                        !is.na(df_complete$chemo_binary), ]
  if (nrow(sub_df) < 30 || sum(sub_df$OS_event) < 10) {
    cat(sprintf("  %s: n=%d, events=%d (skipped, too small)\n",
                tr, nrow(sub_df), sum(sub_df$OS_event)))
    next
  }
  fit <- coxph(Surv(OS_days, OS_event) ~ risk, data = sub_df)
  s <- summary(fit)
  conc <- survival::concordance(fit)
  cat(sprintf("  %-5s: n=%d, events=%d, HR=%.2f [%.2f-%.2f], p=%.2e, C=%.3f\n",
              tr, nrow(sub_df), sum(sub_df$OS_event),
              s$conf.int["risk", "exp(coef)"],
              s$conf.int["risk", "lower .95"],
              s$conf.int["risk", "upper .95"],
              s$coefficients["risk", "Pr(>|z|)"],
              conc$concordance))
}

# --- 4. Interaction test: risk x treatment --------------------------------

cat("\n=== 4. Interaction test: risk x treatment ===\n")

# Filter to Chemo vs None (dominant arms)
df_int <- df_complete[df_complete$chemo_binary %in% c("None","Chemo"), ]
df_int$chemo_binary <- droplevels(df_int$chemo_binary)

m_add <- coxph(Surv(OS_days, OS_event) ~ risk + chemo_binary, data = df_int)
m_int <- coxph(Surv(OS_days, OS_event) ~ risk * chemo_binary, data = df_int)

cat("Additive model (risk + treatment):\n")
print(round(summary(m_add)$coefficients, 4))
cat("\nInteraction model (risk * treatment):\n")
print(round(summary(m_int)$coefficients, 4))
cat("\nLRT for interaction:\n")
lrt_int <- anova(m_add, m_int)
print(lrt_int)

# --- 5. KM stratified ------------------------------------------------------

df_complete$risk_group <- ifelse(df_complete$risk > median(df_complete$risk),
                                 "High", "Low")
df_complete$risk_group <- factor(df_complete$risk_group, levels = c("Low","High"))

# Filter to Chemo vs None for cleaner KM
df_km <- df_complete[df_complete$chemo_binary %in% c("Chemo","None"), ]
df_km$strata <- paste(df_km$chemo_binary, df_km$risk_group, sep = "_")
df_km$strata <- factor(df_km$strata,
                       levels = c("None_Low","None_High",
                                  "Chemo_Low","Chemo_High"))

# Time in years for display, log-rank test unaffected by the time scale
df_km$OS_years <- df_km$OS_days / 365.25
fit_km <- survfit(Surv(OS_years, OS_event) ~ strata, data = df_km)
# Four-group log-rank across the treatment by risk strata, labelled with the
# rule of the text (format_p in _config.R)
lr_km <- survdiff(Surv(OS_years, OS_event) ~ strata, data = df_km)
lr_p  <- pchisq(lr_km$chisq, df = length(lr_km$n) - 1, lower.tail = FALSE)
log_step(sprintf("KM treatment x risk: four-group log-rank p = %.3g", lr_p))
p <- ggsurvplot(fit_km, data = df_km, pval = format_p(lr_p), risk.table = TRUE,
                palette = c(OI_BLUE, OI_VERMIL, "#56B4E9", "#CC79A7"),
                legend.labs = c("None / Low", "None / High",
                                "Chemo / Low", "Chemo / High"),
                title = "SCAN-B: survival by treatment and risk group",
                xlab = "Time (years)", ylab = "Overall survival",
                break.time.by = 2,
                ggtheme = theme_tnbc(), tables.theme = theme_tnbc(10),
                risk.table.y.text = TRUE, risk.table.y.text.col = TRUE,
                legend.title = "Chemotherapy / risk")
png(file.path(FIGURES_DIR, "FigureS_km_treatment_risk.png"),
    width = 9, height = 7, units = "in", res = 300)
print(p)
dev.off()

# --- Save -----------------------------------------------------------------

saveRDS(list(additive = m_add, interaction = m_int),
        file.path(RESULTS_DIR, "treatment_cox_models.rds"))
# Interaction LRT quoted in the manuscript (Chemo vs None, full SCAN-B)
write.table(data.frame(test      = "LRT risk x chemotherapy (Chemo vs None)",
                       statistic = lrt_int$Chisq[2],
                       df        = lrt_int$Df[2],
                       p         = lrt_int$`Pr(>|Chi|)`[2],
                       N         = m_int$n,
                       events    = m_int$nevent),
            file.path(RESULTS_DIR, "treatment_interaction.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
