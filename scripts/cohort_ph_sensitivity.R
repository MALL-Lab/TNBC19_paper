#!/usr/bin/env Rscript
# ==============================================================================
# Cross-cohort PH sensitivity: generalizes metabric_ph_sensitivity.R to the
# five available cohorts (SCAN-B_test, TCGA, METABRIC, FUSCC, Wang).
#
# Goal: robustness check of the "early prognostic window" seen in METABRIC
# (PH test in ph_schoenfeld.tsv, period 0-5y vs 5y+ HR in
# metabric_ph_sensitivity.tsv). If the same pattern holds across other
# cohorts, the conclusion is cross-cohort consistent, not a METABRIC artefact.
#
# FUSCC note: endpoint is RFS (not OS). We still run the same analysis so
# its position in the forest is visible, but we tag endpoint explicitly and
# the caller should interpret it as supportive rather than confirmatory.
#
# Wang note: Wang et al. 2024 (OS, 21 events) enters from the per-patient
# cache of wang_validation.R. It is a supportive cohort, and its late
# estimate rests on 10 events.
#
# Outputs:
#   results/cohort_ph_sensitivity.tsv / .rds
#   figures/FigureS_cohort_ph_sensitivity.png
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(survival)
  library(dplyr, warn.conflicts = FALSE)
  library(ggplot2)
  library(patchwork)
  library(SummarizedExperiment)
})

set.seed(SEED)
log_step("=== Cross-cohort PH sensitivity ===")

CUT_YR <- 5

# Okabe-Ito palette, one colour per cohort in the figure
COHORT_COL <- c("SCAN-B_test" = "#0072B2",
                "TCGA"         = "#E69F00",
                "METABRIC"     = "#CC79A7",
                "FUSCC"        = "#D55E00",
                "Wang"         = "#56B4E9")

# --- Helper: fit all PH sensitivity models on one cohort --------------------

fit_ph_sensitivity <- function(cohort_name, risk_score, os_days, os_event,
                                endpoint = "OS") {
  log_step(sprintf("Fitting %s (endpoint=%s): n=%d, events=%d",
                   cohort_name, endpoint, length(os_days), sum(os_event)))

  # Standardize risk score within cohort (z-score) for HR comparability
  rs_sd <- sd(risk_score, na.rm = TRUE)
  if (!is.finite(rs_sd) || rs_sd == 0) {
    warning(sprintf("%s: risk score SD is zero or NA, skipping", cohort_name))
    return(NULL)
  }
  df <- data.frame(
    risk_std = as.numeric(scale(risk_score)),
    OS_days  = as.numeric(os_days),
    OS_event = as.integer(os_event)
  )
  df <- df[!is.na(df$risk_std) & !is.na(df$OS_days) &
           !is.na(df$OS_event) & df$OS_days > 0, ]
  n_total   <- nrow(df)
  ev_total  <- sum(df$OS_event)

  # --- Model 0: standard Cox ------------------------------------------------
  m0  <- tryCatch(coxph(Surv(OS_days, OS_event) ~ risk_std, data = df),
                  error = function(e) NULL)
  if (is.null(m0)) return(NULL)
  s0  <- summary(m0)
  hr0 <- s0$coefficients[1, "exp(coef)"]
  ci0 <- s0$conf.int[1, c("lower .95", "upper .95")]
  p0  <- s0$coefficients[1, "Pr(>|z|)"]
  se0 <- s0$coefficients[1, "se(coef)"]

  zph <- tryCatch(survival::cox.zph(m0, transform = "km", global = TRUE),
                  error = function(e) NULL)
  if (!is.null(zph)) {
    global_row <- zph$table["GLOBAL", , drop = TRUE]
    ph_chisq <- as.numeric(global_row["chisq"])
    ph_p     <- as.numeric(global_row["p"])
  } else {
    ph_chisq <- NA_real_
    ph_p     <- NA_real_
  }

  # --- Model 1: time-varying coefficient risk * log(t) ----------------------
  m1 <- tryCatch(coxph(Surv(OS_days, OS_event) ~ risk_std + tt(risk_std),
                        data = df,
                        tt = function(x, t, ...) x * log(t)),
                  error = function(e) NULL)
  if (!is.null(m1)) {
    s1 <- summary(m1)
    tv_hr   <- s1$coefficients["tt(risk_std)", "exp(coef)"]
    tv_cilo <- s1$conf.int["tt(risk_std)", "lower .95"]
    tv_cihi <- s1$conf.int["tt(risk_std)", "upper .95"]
    tv_p    <- s1$coefficients["tt(risk_std)", "Pr(>|z|)"]
    tv_se   <- s1$coefficients["tt(risk_std)", "se(coef)"]
    base_hr   <- s1$coefficients["risk_std", "exp(coef)"]
    base_cilo <- s1$conf.int["risk_std", "lower .95"]
    base_cihi <- s1$conf.int["risk_std", "upper .95"]
    base_p    <- s1$coefficients["risk_std", "Pr(>|z|)"]
    base_se   <- s1$coefficients["risk_std", "se(coef)"]
  } else {
    tv_hr <- tv_cilo <- tv_cihi <- tv_p <- tv_se <- NA_real_
    base_hr <- base_cilo <- base_cihi <- base_p <- base_se <- NA_real_
  }

  # --- Model 2: period split at CUT_YR --------------------------------------
  split_df <- tryCatch(
    survSplit(Surv(OS_days, OS_event) ~ risk_std, data = df,
              cut = CUT_YR * 365.25, episode = "period", zero = 0),
    error = function(e) NULL)

  hr_early <- ci_early_lo <- ci_early_hi <- p_early <- se_early <- NA_real_
  hr_late  <- ci_late_lo  <- ci_late_hi  <- p_late  <- se_late  <- NA_real_
  n_early  <- ev_early    <- NA_integer_
  n_late   <- ev_late     <- NA_integer_

  if (!is.null(split_df) && length(unique(split_df$period)) >= 2) {
    split_df$period_fct <- factor(split_df$period, levels = c(1, 2),
                                   labels = c("0-5y", "5y+"))
    m2 <- tryCatch(coxph(Surv(tstart, OS_days, OS_event) ~
                           risk_std:period_fct, data = split_df),
                   error = function(e) NULL)
    if (!is.null(m2)) {
      s2 <- summary(m2)
      rn_e <- grep("0-5y", rownames(s2$conf.int), value = TRUE)[1]
      rn_l <- grep("5y\\+", rownames(s2$conf.int), value = TRUE)[1]
      if (!is.na(rn_e)) {
        hr_early     <- s2$conf.int[rn_e, "exp(coef)"]
        ci_early_lo  <- s2$conf.int[rn_e, "lower .95"]
        ci_early_hi  <- s2$conf.int[rn_e, "upper .95"]
        p_early      <- s2$coefficients[rn_e, "Pr(>|z|)"]
        se_early     <- s2$coefficients[rn_e, "se(coef)"]
      }
      if (!is.na(rn_l)) {
        hr_late      <- s2$conf.int[rn_l, "exp(coef)"]
        ci_late_lo   <- s2$conf.int[rn_l, "lower .95"]
        ci_late_hi   <- s2$conf.int[rn_l, "upper .95"]
        p_late       <- s2$coefficients[rn_l, "Pr(>|z|)"]
        se_late      <- s2$coefficients[rn_l, "se(coef)"]
      }
    }
    n_early  <- sum(split_df$period == 1)
    ev_early <- sum(split_df$OS_event[split_df$period == 1])
    n_late   <- sum(split_df$period == 2)
    ev_late  <- sum(split_df$OS_event[split_df$period == 2])
  } else if (!is.null(split_df)) {
    # Only early period exists (no patient followed past CUT_YR)
    n_early  <- nrow(split_df)
    ev_early <- sum(split_df$OS_event)
  }

  # --- Model 3: 5-year landmark --------------------------------------------
  lm_df <- df[df$OS_days > CUT_YR * 365.25, ]
  lm_hr <- lm_cilo <- lm_cihi <- lm_p <- lm_se <- NA_real_
  if (nrow(lm_df) >= 10 && sum(lm_df$OS_event) >= 5) {
    lm_df$OS_days_post <- lm_df$OS_days - CUT_YR * 365.25
    m3 <- tryCatch(coxph(Surv(OS_days_post, OS_event) ~ risk_std,
                          data = lm_df),
                    error = function(e) NULL)
    if (!is.null(m3)) {
      s3      <- summary(m3)
      lm_hr   <- s3$conf.int[1, "exp(coef)"]
      lm_cilo <- s3$conf.int[1, "lower .95"]
      lm_cihi <- s3$conf.int[1, "upper .95"]
      lm_p    <- s3$coefficients[1, "Pr(>|z|)"]
      lm_se   <- s3$coefficients[1, "se(coef)"]
    }
  }

  # --- Assemble tidy table for this cohort ---------------------------------
  out <- data.frame(
    Cohort           = cohort_name,
    Endpoint         = endpoint,
    Model            = c("Standard Cox",
                          "Time-varying: risk_std (baseline)",
                          "Time-varying: risk_std x log(t)",
                          sprintf("Period 0-%dy", CUT_YR),
                          sprintf("Period %dy+",  CUT_YR),
                          sprintf("Landmark %dy", CUT_YR)),
    HR               = c(hr0, base_hr, tv_hr, hr_early, hr_late, lm_hr),
    CI_lo            = c(ci0[1], base_cilo, tv_cilo,
                          ci_early_lo, ci_late_lo, lm_cilo),
    CI_hi            = c(ci0[2], base_cihi, tv_cihi,
                          ci_early_hi, ci_late_hi, lm_cihi),
    p                = c(p0, base_p, tv_p, p_early, p_late, lm_p),
    N                = c(n_total, n_total, n_total,
                          n_early, n_late,
                          ifelse(nrow(lm_df) == 0, NA_integer_, nrow(lm_df))),
    Events           = c(ev_total, ev_total, ev_total,
                          ev_early, ev_late,
                          ifelse(nrow(lm_df) == 0, NA_integer_,
                                  sum(lm_df$OS_event))),
    PH_chisq_global  = ph_chisq,
    PH_p_global      = ph_p,
    stringsAsFactors = FALSE
  )
  # Unrounded log HR and its SE, appended after the display columns, so that
  # heterogeneity_power.R pools them instead of the 3-decimal HR and CI
  out$logHR    <- log(out$HR)
  out$se_logHR <- c(se0, base_se, tv_se, se_early, se_late, lm_se)
  # Round numeric columns for display, keep p-values significant
  out$HR    <- round(out$HR, 3)
  out$CI_lo <- round(out$CI_lo, 3)
  out$CI_hi <- round(out$CI_hi, 3)
  out$p     <- signif(out$p, 3)
  out$PH_chisq_global <- round(out$PH_chisq_global, 3)
  out$PH_p_global     <- signif(out$PH_p_global, 3)
  out
}

# --- Load frozen TNBC-19 artefacts (shared across cohorts) -----------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

log_step(sprintf("LASSO signature: %d genes (plus Age: %s)",
                 length(gene_betas),
                 ifelse("Age" %in% names(lasso_coefs), "yes", "no")))

# --- Build risk scores per cohort -------------------------------------------

cohort_inputs <- list()

# 1) SCAN-B_test (RNA-seq, frozen train scaling) -----------------------------
tryCatch({
  counts_test    <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
  metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
  colnames(counts_test) <- sub("\\..*", "", colnames(counts_test))
  sig_ens <- lasso_signature$ENSEMBL
  test_sig_expr <- as.matrix(counts_test[, sig_ens])
  colnames(test_sig_expr) <- lasso_signature$SYMBOL
  test_sig_scaled <- scale(test_sig_expr,
                           center = train_scaling$center,
                           scale  = train_scaling$scale)
  risk_test <- as.numeric(test_sig_scaled[, names(gene_betas)] %*% gene_betas)
  cohort_inputs[["SCAN-B_test"]] <- list(
    risk     = risk_test,
    os_days  = metadata_test$OS_days,
    os_event = metadata_test$OS_event,
    endpoint = "OS")
}, error = function(e) log_step(paste("SCAN-B_test load error:", e$message)))

# 2) TCGA-BRCA TNBC (IHC, external z-score) ----------------------------------
tryCatch({
  se        <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_se.rds"))
  tcga_ihc  <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_ihc.rds"))
  tcga_tnbc <- tcga_ihc[tcga_ihc$er_status_by_ihc == "Negative" &
                         tcga_ihc$pr_status_by_ihc == "Negative" &
                         tcga_ihc$her2_status_by_ihc == "Negative", ]
  cd <- as.data.frame(colData(se))
  cd <- cd[cd$sample_type == "Primary Tumor", ]
  cd$patient_short <- substr(cd$patient, 1, 12)
  tcga_tnbc$patient_short <- substr(tcga_tnbc$patient_id, 1, 12)
  cd <- cd[cd$patient_short %in% tcga_tnbc$patient_short, ]
  cd$OS_days  <- ifelse(cd$vital_status == "Dead",
                         as.numeric(cd$days_to_death),
                         as.numeric(cd$days_to_last_follow_up))
  cd$OS_event <- ifelse(cd$vital_status == "Dead", 1, 0)
  cd <- cd[!is.na(cd$OS_days) & !is.na(cd$OS_event) & cd$OS_days > 0, ]

  fpkm       <- assay(se, "fpkm_unstrand")
  ensembl_se <- sub("\\..*", "", rownames(fpkm))
  sig_idx    <- match(lasso_signature$ENSEMBL, ensembl_se)
  sig_found  <- !is.na(sig_idx)
  tcga_expr  <- t(fpkm[sig_idx[sig_found], rownames(cd)])
  colnames(tcga_expr) <- lasso_signature$SYMBOL[sig_found]
  tcga_expr  <- scale(log2(tcga_expr + 1))
  common_g   <- intersect(colnames(tcga_expr), names(gene_betas))
  risk_tcga  <- as.numeric(tcga_expr[, common_g] %*% gene_betas[common_g])
  cohort_inputs[["TCGA"]] <- list(
    risk     = risk_tcga,
    os_days  = cd$OS_days,
    os_event = cd$OS_event,
    endpoint = "OS")
}, error = function(e) log_step(paste("TCGA load error:", e$message)))

# 3) METABRIC (microarray, per-cohort z-score, same score as pipeline.R) -----
tryCatch({
  met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC",
                                  "metabric_clinical.rds"))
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
  common   <- intersect(met_tnbc$patientId, colnames(met_expr))
  met_tnbc <- met_tnbc[met_tnbc$patientId %in% common, ]
  avail_met <- intersect(rownames(met_expr), names(gene_betas))
  m_expr   <- scale(t(met_expr[avail_met, met_tnbc$patientId]))
  risk_met <- as.numeric(m_expr %*% gene_betas[avail_met])
  cohort_inputs[["METABRIC"]] <- list(
    risk     = risk_met,
    os_days  = met_tnbc$OS_days,
    os_event = met_tnbc$OS_event,
    endpoint = "OS")
}, error = function(e) log_step(paste("METABRIC load error:", e$message)))

# 4) FUSCC-TNBC (RNA-seq, RFS endpoint) --------------------------------------
# Reuse the risk scores already computed by fuscc_validation.R if available,
# otherwise recompute from source files.
tryCatch({
  fuscc_rds <- file.path(RESULTS_DIR, "fuscc_risk_scores.rds")
  if (file.exists(fuscc_rds)) {
    fuscc_risk <- readRDS(fuscc_rds)
    cohort_inputs[["FUSCC"]] <- list(
      risk     = fuscc_risk$risk_score,
      os_days  = fuscc_risk$RFS_time_Days,
      os_event = fuscc_risk$RFS_Status,
      endpoint = "RFS")
  } else {
    log_step("FUSCC risk scores cache not found; recomputing from source")
    suppressPackageStartupMessages(library(readxl))
    fpkm_path <- file.path(DATA_DIR, "FUSCC-TNBC",
                            "FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv")
    hdr_raw <- readLines(fpkm_path, n = 1)
    hdr     <- strsplit(hdr_raw, "\t")[[1]]
    hdr[1]  <- sub("^gene_symbol ", "", hdr[1])
    fpkm    <- read.table(fpkm_path, header = FALSE, sep = "\t", skip = 1,
                           stringsAsFactors = FALSE, check.names = FALSE,
                           row.names = 1, quote = "")
    colnames(fpkm) <- hdr[-1]
    clin_raw <- read_excel(file.path(DATA_DIR, "FUSCC-TNBC", "mmc2.xlsx"),
                            sheet = 1, col_names = FALSE, skip = 1)
    hdr_clin <- as.character(unlist(clin_raw[1, ]))
    hdr_clin <- make.names(hdr_clin)
    clin <- as.data.frame(clin_raw[-1, ])
    names(clin) <- hdr_clin
    clin$Project_ID    <- as.character(clin$Project_ID)
    clin$RNA_Seqencing <- as.character(clin$RNA_Seqencing)
    clin$RFS_Status    <- suppressWarnings(as.integer(clin$RFS_Status))
    clin$RFS_time_Days <- suppressWarnings(as.numeric(clin$RFS_time_Days))
    keep <- clin$RNA_Seqencing == "YES" &
            !is.na(clin$RFS_Status) & !is.na(clin$RFS_time_Days) &
            clin$RFS_time_Days > 0
    clin <- clin[keep, ]
    common <- intersect(clin$Project_ID, colnames(fpkm))
    clin   <- clin[match(common, clin$Project_ID), ]
    fpkm_sub <- fpkm[, common, drop = FALSE]
    avail    <- intersect(lasso_signature$SYMBOL, rownames(fpkm_sub))
    expr_mat <- t(as.matrix(fpkm_sub[avail, ]))
    expr_mat <- log2(expr_mat + 1)
    expr_mat <- scale(expr_mat)
    col_sd   <- apply(expr_mat, 2, sd, na.rm = TRUE)
    expr_mat <- expr_mat[, !is.na(col_sd) & col_sd > 0, drop = FALSE]
    betas_use <- gene_betas[intersect(colnames(expr_mat), names(gene_betas))]
    risk_fuscc <- as.numeric(expr_mat[, names(betas_use)] %*% betas_use)
    cohort_inputs[["FUSCC"]] <- list(
      risk     = risk_fuscc,
      os_days  = clin$RFS_time_Days,
      os_event = clin$RFS_Status,
      endpoint = "RFS")
  }
}, error = function(e) log_step(paste("FUSCC load error:", e$message)))

# 5) Wang 2024 spatial TNBC (RNA-seq, OS endpoint) ----------------------------
# Per-patient cache written by wang_validation.R (gitignored .rds, the source
# data are not re-read here). Same within-cohort z score as wang_validation.R.
tryCatch({
  wang_rds <- file.path(RESULTS_DIR, "wang_risk_scores.rds")
  if (file.exists(wang_rds)) {
    wang_risk <- readRDS(wang_rds)
    cohort_inputs[["Wang"]] <- list(
      risk     = wang_risk$risk_score,
      os_days  = wang_risk$OS_days,
      os_event = wang_risk$OS_event,
      endpoint = "OS")
  } else {
    log_step("Wang 2024 risk scores cache not found, run wang_validation.R")
  }
}, error = function(e) log_step(paste("Wang load error:", e$message)))

log_step(sprintf("Loaded cohorts: %s",
                 paste(names(cohort_inputs), collapse = ", ")))

# --- Iterate over cohorts ---------------------------------------------------

all_res <- lapply(names(cohort_inputs), function(nm) {
  ci <- cohort_inputs[[nm]]
  res <- tryCatch(
    fit_ph_sensitivity(cohort_name = nm,
                        risk_score  = ci$risk,
                        os_days     = ci$os_days,
                        os_event    = ci$os_event,
                        endpoint    = ci$endpoint),
    error = function(e) {
      log_step(sprintf("%s: fit_ph_sensitivity error: %s", nm, e$message))
      NULL
    })
  res
})
all_res <- do.call(rbind, all_res[!vapply(all_res, is.null, logical(1))])

cat("\n=== Combined results ===\n")
print(all_res, row.names = FALSE)

# --- Save tables ------------------------------------------------------------

saveRDS(all_res, file.path(RESULTS_DIR, "cohort_ph_sensitivity.rds"))
write.table(all_res,
            file.path(RESULTS_DIR, "cohort_ph_sensitivity.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
log_step(sprintf("Saved: %s",
                 file.path(RESULTS_DIR, "cohort_ph_sensitivity.tsv")))

# --- Figure: 2 panels -------------------------------------------------------
# Panel A: period-split HR forest (0-5y vs 5y+) per cohort
# Panel B: PH global chisq bar chart per cohort

period_df <- all_res %>%
  filter(Model %in% c(sprintf("Period 0-%dy", CUT_YR),
                      sprintf("Period %dy+",  CUT_YR))) %>%
  mutate(Period = ifelse(grepl("0-", Model), "0-5y", "5y+"),
         Cohort_label = ifelse(Endpoint == "RFS",
                                paste0(Cohort, " (RFS)"), Cohort))
period_df$Cohort_label <- factor(
  period_df$Cohort_label,
  levels = unique(period_df$Cohort_label[order(period_df$Endpoint,
                                                period_df$Cohort)]))

ph_df <- all_res %>%
  filter(Model == "Standard Cox") %>%
  mutate(Cohort_label = ifelse(Endpoint == "RFS",
                                paste0(Cohort, " (RFS)"), Cohort)) %>%
  select(Cohort, Cohort_label, Endpoint, PH_chisq_global, PH_p_global) %>%
  distinct()
ph_df$Cohort_label <- factor(
  ph_df$Cohort_label,
  levels = unique(ph_df$Cohort_label[order(ph_df$Endpoint, ph_df$Cohort)]))

theme_ph <- function(base_size = 11) {
  theme_minimal(base_size = base_size) %+replace%
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom",
          plot.title = element_text(face = "bold", hjust = 0, size = rel(1.1)),
          axis.title = element_text(face = "bold"))
}

pA <- ggplot(period_df,
             aes(x = HR, y = Cohort_label, color = Cohort,
                 shape = Period)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey60") +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi),
                  height = 0.15,
                  position = position_dodge(width = 0.5)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = COHORT_COL, guide = "none") +
  scale_shape_manual(values = c("0-5y" = 16, "5y+" = 17)) +
  scale_x_log10() +
  labs(x = "HR per 1-SD of risk (log scale)", y = NULL,
       shape = "Period",
       title = "A. Period-split HR (0-5y vs 5y+) per cohort",
       subtitle = "Filled circle = early window; triangle = late window") +
  theme_ph()

pB <- ggplot(ph_df,
             aes(x = Cohort_label, y = PH_chisq_global, fill = Cohort)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = qchisq(0.95, df = 1), linetype = "dashed",
             color = "grey40") +
  geom_text(aes(label = sprintf("p=%s",
                                 formatC(PH_p_global, format = "g",
                                          digits = 2))),
            vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = COHORT_COL, guide = "none") +
  labs(x = NULL, y = "Schoenfeld global chi-square (df=1)",
       title = "B. PH test: global chi-square per cohort",
       subtitle = "Dashed line = chi2(0.95, 1) = 3.84 (reject PH above)") +
  theme_ph() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

fig <- pA + pB + plot_layout(widths = c(1.2, 1))
ggsave(file.path(FIGURES_DIR, "FigureS_cohort_ph_sensitivity.png"),
       fig, width = 10, height = 5, dpi = 300)
log_step(sprintf("Saved: %s",
                 file.path(FIGURES_DIR,
                            "FigureS_cohort_ph_sensitivity.png")))

log_step("Done.")
