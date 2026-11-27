#!/usr/bin/env Rscript
# ==============================================================================
# 7-gene subset analysis (sensitivity analysis)
# The fixed 7-gene subset MET7_GENES (_config.R) is scored for sensitivity
# analyses and is the secondary panel of the Wang 2024 analysis. The full
# METABRIC profile measures 18 of the 19 genes (scored in pipeline.R).
# Question: how does that 7-gene restriction (frozen betas, no refit) perform
# in the cohorts where all 19 genes are measured, and how much of the full
# signal does it carry?
#
# Primary analysis (frozen betas, Age excluded, no refitting):
#   full19 = betas of all signature genes measured in the cohort
#   met7   = betas restricted to MET7_GENES
#   comp12 = betas of the remaining measured genes
#   Every gene is measured in the RNA-seq cohorts (19 = 7 + 12). The full
#   METABRIC profile lacks HNRNPH2, so there full19 uses 18 genes and comp12
#   uses 11. Columns n_genes and genes_absent give the genes actually used.
#   Cohorts: SCAN-B test, TCGA TNBC IHC, FUSCC (RFS, skipped when
#   data/FUSCC-TNBC is absent), METABRIC TNBC IHC and Wang 2024 (OS, scores
#   read from the gitignored per-patient cache of wang_validation.R).
#   Within-cohort z-scores for every cohort, the repo convention for external
#   cohorts.
#   Metrics: directional Harrell C (higher score = shorter survival, no sign
#   flip), HR per 1-SD with Wald p, Pearson r between met7 and full19 scores.
#   QC row: SCAN-B test full19 with training scaling, must reproduce the
#   SCAN-B test values reported in the manuscript (C 0.595, HR 1.507).
# Pooling: fixed-effect inverse-variance log HR per SD, Cochran Q and I2,
#   with the weight share of each cohort (weights column, in the order of
#   the cohorts column). The full19 pools of SCAN-B test, TCGA, FUSCC and
#   Wang, and of the three OS cohorts among them, are the meta-analysis that
#   adds the primary Wang estimate (section 4 of wang_validation.R). The
#   other pools that include Wang are sensitivity analyses. The last pool
#   adds METABRIC full19 (18/19 genes) to the full-panel cohorts, and the
#   pools before it never include METABRIC full19.
# Secondary analysis: unpenalised Cox refitted on the 7 genes in SCAN-B train
#   (train scaling), evaluated with directional C in every cohort.
# TCGA duplicate patient: TCGA-AC-A2QH enters the TCGA TNBC cohort with two
#   primary-tumour aliquots (01A and 01B). Sensitivity with one sample per
#   patient (01A kept).
# HNRNPH2 drop check: the full METABRIC profile lacks HNRNPH2. In the cohorts
#   that measure all 19 genes (SCAN-B test, TCGA, FUSCC), Pearson r between
#   the 19-gene score and the score without HNRNPH2 (frozen betas, same
#   scaling), and C and HR per 1-SD with and without the gene (difference =
#   without minus with). Wang is skipped: its cache holds the panel scores
#   only, not a score without HNRNPH2.
#
# Outputs:
#   results/sevengene_panel.tsv                     (primary)
#   results/sevengene_pooled.tsv                    (pooled HR per SD)
#   results/metabric_7gene_sensitivity.tsv / .rds   (secondary)
#   results/cox_7gene_scanb.rds                     (refitted 7-gene Cox)
#   results/tcga_dedup_sensitivity.tsv              (TCGA one sample/patient)
#   results/hnrnph2_drop_check.tsv                  (score without HNRNPH2)
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(survival)
  library(dplyr, warn.conflicts = FALSE)
  library(readxl)
  library(SummarizedExperiment)
})

set.seed(SEED)
log_step("=== 7-gene subset analysis ===")

CUT_YR <- 5  # period split, same cut as cohort_ph_sensitivity.R

# SCAN-B test values of TNBC-19 reported in the manuscript (genes only,
# training scaling). Used only as a reproduction check of the QC row, never
# in the analysis.
QC_PUBLISHED <- c(C = 0.595, HR = 1.507)

# --- Helpers -----------------------------------------------------------------

# Within-cohort z-score per gene, dropping constant genes (fuscc_validation.R)
zscore_cohort <- function(m) {
  m <- scale(m)
  col_sd <- apply(m, 2, sd, na.rm = TRUE)
  m[, !is.na(col_sd) & col_sd > 0, drop = FALSE]
}

# Frozen-beta linear predictor of a panel on a scaled matrix
panel_score <- function(z, betas, genes) {
  g <- intersect(genes, colnames(z))
  as.numeric(z[, g, drop = FALSE] %*% betas[g])
}

# Panel genes left out of the score (not measured or constant), "none" if all
absent_genes <- function(genes, used) {
  a <- setdiff(genes, used)
  if (length(a) == 0) "none" else paste(a, collapse = ",")
}

# Directional Harrell C (larger score predicts shorter survival, the sign is
# never flipped) and HR per 1-SD of the score with Wald p
eval_score <- function(risk, time, event) {
  s    <- Surv(time, event)
  conc <- concordance(s ~ risk, reverse = TRUE)
  risk_sd <- risk / sd(risk)
  sm   <- summary(coxph(s ~ risk_sd))
  data.frame(n         = length(time),
             events    = sum(event),
             C         = conc$concordance,
             C_lo      = conc$concordance - 1.96 * sqrt(conc$var),
             C_hi      = conc$concordance + 1.96 * sqrt(conc$var),
             HR_per_SD = sm$conf.int[1, "exp(coef)"],
             HR_lo     = sm$conf.int[1, "lower .95"],
             HR_hi     = sm$conf.int[1, "upper .95"],
             logHR     = sm$coefficients[1, "coef"],
             se_logHR  = sm$coefficients[1, "se(coef)"],
             p         = sm$coefficients[1, "Pr(>|z|)"])
}

# Fixed-effect inverse-variance pooling of log HR with Cochran Q and I2
pool_fe <- function(loghr, se) {
  w    <- 1 / se^2
  est  <- sum(w * loghr) / sum(w)
  se_p <- sqrt(1 / sum(w))
  Q    <- sum(w * (loghr - est)^2)
  df   <- length(loghr) - 1
  data.frame(k         = length(loghr),
             pooled_HR = exp(est),
             pooled_lo = exp(est - 1.96 * se_p),
             pooled_hi = exp(est + 1.96 * se_p),
             pooled_p  = 2 * pnorm(-abs(est / se_p)),
             Q         = Q,
             Q_df      = df,
             p_Q       = pchisq(Q, df, lower.tail = FALSE),
             I2        = if (Q > 0) max(0, (Q - df) / Q) else 0)
}

# Period 0-CUT_YR HR, Model 2 of cohort_ph_sensitivity.R reproduced verbatim
period_early_hr <- function(risk, time, event) {
  df <- data.frame(risk_std = as.numeric(scale(risk)),
                   OS_days  = as.numeric(time),
                   OS_event = as.integer(event))
  split_df <- survSplit(Surv(OS_days, OS_event) ~ risk_std, data = df,
                        cut = CUT_YR * 365.25, episode = "period", zero = 0)
  split_df$period_fct <- factor(split_df$period, levels = c(1, 2),
                                labels = c("0-5y", "5y+"))
  s2 <- summary(coxph(Surv(tstart, OS_days, OS_event) ~
                        risk_std:period_fct, data = split_df))
  rn_e <- grep("0-5y", rownames(s2$conf.int), value = TRUE)[1]
  data.frame(HR_0_5y     = s2$conf.int[rn_e, "exp(coef)"],
             HR_0_5y_lo  = s2$conf.int[rn_e, "lower .95"],
             HR_0_5y_hi  = s2$conf.int[rn_e, "upper .95"],
             p_0_5y      = s2$coefficients[rn_e, "Pr(>|z|)"],
             events_0_5y = sum(split_df$OS_event[split_df$period == 1]))
}

# --- Frozen TNBC-19 betas and panels -----------------------------------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]
stopifnot(length(gene_betas) == N_SIGNATURE_GENES, !anyNA(names(gene_betas)))

# Fixed 7-gene subset of TNBC-19 scored with its frozen coefficients
# (MET7_GENES of _config.R, here in the order of the signature betas) and
# its complement within the signature.
met_expr <- read_metabric_expression()
met7_genes   <- intersect(names(gene_betas), MET7_GENES)
comp12_genes <- setdiff(names(gene_betas), met7_genes)
# Output labels assume the 7/12 split of the 19-gene signature, and every
# met7 gene must be in the METABRIC profile
stopifnot(setequal(met7_genes, MET7_GENES),
          length(comp12_genes) == length(gene_betas) - length(MET7_GENES),
          all(MET7_GENES %in% rownames(met_expr)))

log_step(sprintf("Fixed 7-gene subset MET7_GENES (%d/%d): %s",
                 length(met7_genes), length(gene_betas),
                 paste(met7_genes, collapse = ", ")))
log_step(sprintf("Complement within the signature (%d): %s",
                 length(comp12_genes), paste(comp12_genes, collapse = ", ")))
log_step(sprintf("Share of sum|beta| carried by met7: %.3f",
                 sum(abs(gene_betas[met7_genes])) / sum(abs(gene_betas))))

panels <- list(full19 = names(gene_betas),
               met7   = met7_genes,
               comp12 = comp12_genes)

# --- Cohorts (log-scale expression, samples x gene symbols) ------------------

cohorts <- list()

# 1) SCAN-B test (log2 FPKM+1)
counts_test   <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_test <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
stopifnot(all(lasso_signature$gene_versioned %in% colnames(counts_test)),
          nrow(counts_test) == nrow(metadata_test))
scanb_test <- as.matrix(counts_test[, lasso_signature$gene_versioned])
colnames(scanb_test) <- lasso_signature$SYMBOL
assert_scale(scanb_test, "log2")
cohorts[["SCAN-B test"]] <- list(
  expr = scanb_test, time = metadata_test$OS_days,
  event = metadata_test$OS_event, endpoint = "OS",
  panels = names(panels))

# 2) TCGA-BRCA TNBC IHC (Ensembl route of survival_metrics.R, log2 FPKM+1)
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
stopifnot(!anyNA(sig_idx))
tcga_expr  <- log2(t(fpkm[sig_idx, rownames(cd)]) + 1)
colnames(tcga_expr) <- lasso_signature$SYMBOL
assert_scale(tcga_expr, "log2")
cohorts[["TCGA"]] <- list(
  expr = tcga_expr, time = cd$OS_days, event = cd$OS_event,
  endpoint = "OS", panels = names(panels))

# 3) FUSCC-TNBC (as fuscc_validation.R, log2 FPKM+1, RFS endpoint). Optional
# cohort, skipped when data/FUSCC-TNBC is not populated
fpkm_path <- file.path(DATA_DIR, "FUSCC-TNBC",
                       "FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv")
if (file.exists(fpkm_path)) {
  hdr    <- strsplit(readLines(fpkm_path, n = 1), "\t")[[1]]
  hdr[1] <- sub("^gene_symbol ", "", hdr[1])
  fuscc_fpkm <- read.table(fpkm_path, header = FALSE, sep = "\t", skip = 1,
                           stringsAsFactors = FALSE, check.names = FALSE,
                           row.names = 1, quote = "")
  colnames(fuscc_fpkm) <- hdr[-1]
  clin_raw <- suppressMessages(
    read_excel(file.path(DATA_DIR, "FUSCC-TNBC", "mmc2.xlsx"),
               sheet = 1, col_names = FALSE, skip = 1))
  clin <- as.data.frame(clin_raw[-1, ])
  names(clin) <- make.names(as.character(unlist(clin_raw[1, ])))
  clin$Project_ID    <- as.character(clin$Project_ID)
  clin$RNA_Seqencing <- as.character(clin$RNA_Seqencing)
  clin$RFS_Status    <- suppressWarnings(as.integer(clin$RFS_Status))
  clin$RFS_time_Days <- suppressWarnings(as.numeric(clin$RFS_time_Days))
  clin <- clin[clin$RNA_Seqencing == "YES" & !is.na(clin$RFS_Status) &
               !is.na(clin$RFS_time_Days) & clin$RFS_time_Days > 0, ]
  common <- intersect(clin$Project_ID, colnames(fuscc_fpkm))
  clin   <- clin[match(common, clin$Project_ID), ]
  fuscc_avail <- intersect(lasso_signature$SYMBOL, rownames(fuscc_fpkm))
  fuscc_expr  <- log2(t(as.matrix(fuscc_fpkm[fuscc_avail, common])) + 1)
  assert_scale(fuscc_expr, "log2")
  cohorts[["FUSCC"]] <- list(
    expr = fuscc_expr, time = clin$RFS_time_Days, event = clin$RFS_Status,
    endpoint = "RFS", panels = names(panels))
} else {
  log_step(sprintf("FUSCC data not present (%s), FUSCC rows and pools skipped",
                   fpkm_path))
}

# 4) METABRIC TNBC IHC (filter of benchmark_fair.R). Every signature gene of
# the full profile, as pipeline.R scores TNBC-19 (18 of 19, HNRNPH2 absent),
# so full19 and comp12 use the measured genes and met7 keeps its 7 genes
met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC",
                               "metabric_sample_clinical.rds"))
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
met_tnbc <- met_tnbc[met_tnbc$patientId %in% colnames(met_expr), ]
met_genes <- intersect(names(gene_betas), rownames(met_expr))
log_step(sprintf("METABRIC: %d/%d signature genes in the full profile, absent: %s",
                 length(met_genes), length(gene_betas),
                 paste(setdiff(names(gene_betas), met_genes), collapse = ", ")))
cohorts[["METABRIC"]] <- list(
  expr = t(as.matrix(met_expr[met_genes, met_tnbc$patientId])),
  time = met_tnbc$OS_days, event = met_tnbc$OS_event,
  endpoint = "OS", panels = names(panels))

for (co in names(cohorts)) {
  x <- cohorts[[co]]
  log_step(sprintf("%-11s n=%d, events=%d, endpoint=%s, genes=%d",
                   co, nrow(x$expr), sum(x$event), x$endpoint, ncol(x$expr)))
}

# 5) Wang 2024 (OS), per-patient cache of wang_validation.R. The frozen-beta
# panel scores (within-cohort z on the 92 analysed patients) come precomputed
# because Wang per-patient data are only kept in the gitignored .rds cache.
wang_rds <- file.path(RESULTS_DIR, "wang_risk_scores.rds")
wang <- if (file.exists(wang_rds)) readRDS(wang_rds) else NULL
if (!is.null(wang)) {
  stopifnot(setequal(attr(wang, "met7_genes"), met7_genes),
            setequal(attr(wang, "comp12_genes"), comp12_genes))
  log_step(sprintf("%-11s n=%d, events=%d, endpoint=OS, genes=%d (cache)",
                   "Wang", nrow(wang), sum(wang$OS_event),
                   length(attr(wang, "genes_used"))))
} else {
  log_step("Wang 2024 cache not found (run wang_validation.R), Wang rows skipped")
}

# --- Primary: frozen-beta panels, within-cohort z ----------------------------

log_step("Primary analysis: frozen-beta panels, within-cohort z-scores")

panel_rows <- list()
for (co in names(cohorts)) {
  x <- cohorts[[co]]
  z <- zscore_cohort(x$expr)
  r_met7_full19 <- cor(panel_score(z, gene_betas, panels$met7),
                       panel_score(z, gene_betas, panels$full19))
  for (p in x$panels) {
    risk <- panel_score(z, gene_betas, panels[[p]])
    panel_rows[[length(panel_rows) + 1]] <- data.frame(
      cohort = co, endpoint = x$endpoint, panel = p,
      scaling = "within-cohort z",
      n_genes = length(intersect(panels[[p]], colnames(z))),
      genes_absent = absent_genes(panels[[p]], colnames(z)),
      eval_score(risk, x$time, x$event),
      r_met7_full19 = r_met7_full19)
  }
}

if (!is.null(wang)) {
  wang_scores <- list(full19 = wang$risk_score, met7 = wang$risk_met7,
                      comp12 = wang$risk_comp12)
  for (p in names(panels)) {
    panel_rows[[length(panel_rows) + 1]] <- data.frame(
      cohort = "Wang", endpoint = "OS", panel = p,
      scaling = "within-cohort z",
      n_genes = length(intersect(panels[[p]], attr(wang, "genes_used"))),
      genes_absent = absent_genes(panels[[p]], attr(wang, "genes_used")),
      eval_score(wang_scores[[p]], wang$OS_days, wang$OS_event),
      r_met7_full19 = cor(wang$risk_met7, wang$risk_score))
  }
}

# QC row: SCAN-B test full19 with the frozen training scaling
ctr <- train_scaling$center[lasso_signature$gene_versioned]
scl <- train_scaling$scale[lasso_signature$gene_versioned]
stopifnot(!anyNA(ctr), !anyNA(scl))
z_train <- scale(scanb_test, center = ctr, scale = scl)
qc <- data.frame(
  cohort = "SCAN-B test (QC)", endpoint = "OS", panel = "full19",
  scaling = "training (lasso_train_scaling.rds)",
  n_genes = length(gene_betas),
  genes_absent = "none",
  eval_score(panel_score(z_train, gene_betas, panels$full19),
             metadata_test$OS_days, metadata_test$OS_event),
  r_met7_full19 = cor(panel_score(z_train, gene_betas, panels$met7),
                      panel_score(z_train, gene_betas, panels$full19)))
log_step(sprintf("QC SCAN-B test full19, training scaling: C=%.3f, HR/SD=%.3f [%.3f-%.3f], p=%.3f (published C %.3f, HR %.3f)",
                 qc$C, qc$HR_per_SD, qc$HR_lo, qc$HR_hi, qc$p,
                 QC_PUBLISHED["C"], QC_PUBLISHED["HR"]))
if (abs(qc$C - QC_PUBLISHED["C"]) > 0.002 ||
    abs(qc$HR_per_SD - QC_PUBLISHED["HR"]) > 0.01) {
  stop("QC failed: SCAN-B test full19 does not reproduce the published values")
}

panel_df <- do.call(rbind, c(panel_rows, list(qc)))
rownames(panel_df) <- NULL

cat("\n=== Primary: frozen-beta panels ===\n")
print(panel_df %>%
        select(cohort, panel, n_genes, n, events, C, C_lo, C_hi,
               HR_per_SD, HR_lo, HR_hi, p, r_met7_full19),
      digits = 3, row.names = FALSE)

# --- Pooled HR per SD (fixed effect) -----------------------------------------

prim <- panel_df[panel_df$scaling == "within-cohort z", ]
# All 19 genes measured. FUSCC is optional, so the pool labels count the
# cohorts actually present (3 full cohorts when FUSCC is there)
full_cohorts <- intersect(c("SCAN-B test", "TCGA", "FUSCC"), names(cohorts))
cohorts_no_wang <- c(full_cohorts, "METABRIC")
n_full <- length(full_cohorts)

pool_sets <- setNames(list(
    prim[prim$panel == "met7" & prim$cohort %in% cohorts_no_wang, ],
    prim[prim$panel == "full19" & prim$cohort %in% full_cohorts, ],
    prim[prim$panel == "met7" & prim$cohort %in% full_cohorts, ]),
  c(sprintf("met7, %d cohorts", n_full + 1),
    sprintf("full19, %d cohorts with all 19 genes", n_full),
    sprintf("met7, same %d cohorts as full19", n_full)))

# Pools that add Wang 2024 (OS, all 19 genes measured)
if (!is.null(wang)) {
  pool_sets <- c(pool_sets, setNames(list(
      prim[prim$panel == "full19" & prim$cohort %in% c(full_cohorts, "Wang"), ],
      prim[prim$panel == "full19" & prim$endpoint == "OS" &
           prim$cohort %in% c(full_cohorts, "Wang"), ],
      prim[prim$panel == "met7" &
           prim$cohort %in% c(cohorts_no_wang, "Wang"), ],
      prim[prim$panel == "met7" & prim$cohort %in% c(full_cohorts, "Wang"), ]),
    c(sprintf("full19, %d cohorts with all 19 genes", n_full + 1),
      "full19, 3 OS cohorts with all 19 genes",  # FUSCC (RFS) never enters
      sprintf("met7, %d cohorts", n_full + 2),
      sprintf("met7, %d RNA-seq cohorts", n_full + 1))))
}

# Full panel adding METABRIC scored on the genes of its full profile (18/19).
# It is the last pool, and no pool above includes METABRIC full19
full_met <- prim[prim$panel == "full19" &
                 prim$cohort %in% c(full_cohorts, "Wang", "METABRIC"), ]
pool_sets[[sprintf("full19, %d cohorts, METABRIC with %d/%d genes",
                   nrow(full_met),
                   full_met$n_genes[full_met$cohort == "METABRIC"],
                   length(gene_betas))]] <- full_met

pooled_df <- do.call(rbind, lapply(names(pool_sets), function(nm) {
  d <- pool_sets[[nm]]
  w <- 1 / d$se_logHR^2
  data.frame(set = nm,
             cohorts = paste(d$cohort, collapse = ", "),
             endpoints = paste(unique(d$endpoint), collapse = ", "),
             pool_fe(d$logHR, d$se_logHR),
             weights = paste(sprintf("%.4f", w / sum(w)), collapse = ", "))
}))

cat("\n=== Fixed-effect pooled HR per SD ===\n")
print(pooled_df, digits = 3, row.names = FALSE)

# --- Secondary: 7-gene Cox refitted on SCAN-B train --------------------------

log_step("Secondary analysis: unpenalised 7-gene Cox refitted on SCAN-B train")

counts_train   <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
met7_ver <- lasso_signature$gene_versioned[
  match(met7_genes, lasso_signature$SYMBOL)]

x_train_7 <- as.matrix(counts_train[, met7_ver])
colnames(x_train_7) <- met7_genes
surv_train <- Surv(metadata_train$OS_days, metadata_train$OS_event)

# Train scaling, same protocol as the full signature
x_train_7_scaled <- scale(x_train_7)
train_center <- attr(x_train_7_scaled, "scaled:center")
train_sd     <- attr(x_train_7_scaled, "scaled:scale")

cox_7   <- coxph(surv_train ~ x_train_7_scaled)
betas_7 <- setNames(coef(cox_7), met7_genes)

cat("\n7-gene Cox coefficients (refitted on SCAN-B train):\n")
print(round(summary(cox_7)$coefficients[, c("coef", "exp(coef)", "Pr(>|z|)")],
            4))

eval_refit <- function(z, time, event, cohort, endpoint, scaling) {
  risk <- as.numeric(z[, met7_genes] %*% betas_7)
  lr_p <- 1 - pchisq(survdiff(Surv(time, event) ~
                                ifelse(risk > median(risk), "H", "L"))$chisq,
                     1)
  data.frame(Cohort = cohort, Endpoint = endpoint, Scaling = scaling,
             eval_score(risk, time, event), logrank_p = lr_p)
}

x_test_7 <- scale(scanb_test[, met7_genes],
                  center = train_center, scale = train_sd)

refit_rows <- list(
  eval_refit(x_train_7_scaled, metadata_train$OS_days,
             metadata_train$OS_event, "SCAN-B train (apparent, in-sample)",
             "OS", "training"),
  eval_refit(x_test_7, metadata_test$OS_days, metadata_test$OS_event,
             "SCAN-B test", "OS", "training"))
for (co in intersect(c("TCGA", "FUSCC", "METABRIC"), names(cohorts))) {
  x <- cohorts[[co]]
  refit_rows[[length(refit_rows) + 1]] <- eval_refit(
    zscore_cohort(x$expr[, met7_genes]), x$time, x$event, co, x$endpoint,
    "within-cohort z")
}
refit_df <- do.call(rbind, refit_rows)
rownames(refit_df) <- NULL

cat("\n=== Secondary: refitted 7-gene Cox, directional C ===\n")
print(refit_df %>%
        select(Cohort, Scaling, n, events, C, C_lo, C_hi,
               HR_per_SD, HR_lo, HR_hi, p, logrank_p),
      digits = 3, row.names = FALSE)

# --- TCGA duplicate patient: one sample per patient --------------------------
# TCGA-AC-A2QH contributes two primary-tumour aliquots (01A and 01B, same
# censored follow-up). Keep the lowest vial per patient (01A), recompute the
# within-cohort z-scores on the deduplicated cohort and compare with the
# primary analysis of the 115 samples.

log_step("TCGA duplicate-patient sensitivity")

vial <- substr(rownames(cd), 14, 16)
ord  <- order(cd$patient_short, vial)
keep_barcodes <- rownames(cd)[ord][!duplicated(cd$patient_short[ord])]
dropped <- setdiff(rownames(cd), keep_barcodes)
log_step(sprintf("TCGA rows=%d, patients=%d, dropped aliquot(s): %s",
                 nrow(cd), length(unique(cd$patient_short)),
                 paste(dropped, collapse = ", ")))

dedup_eval <- function(rows, label) {
  z    <- zscore_cohort(tcga_expr[rows, , drop = FALSE])
  risk <- panel_score(z, gene_betas, panels$full19)
  tm   <- cd[rows, "OS_days"]
  ev   <- cd[rows, "OS_event"]
  data.frame(version = label,
             n_patients = length(unique(cd[rows, "patient_short"])),
             n_genes = ncol(z),
             eval_score(risk, tm, ev),
             period_early_hr(risk, tm, ev))
}

dedup_df <- rbind(
  dedup_eval(rownames(cd), "115 samples (primary analysis)"),
  dedup_eval(rownames(cd)[rownames(cd) %in% keep_barcodes],
             "114 patients (01A kept)"))
dedup_df$dropped_samples <- c("none", paste(dropped, collapse = ","))

cat("\n=== TCGA full19: 115 samples vs one sample per patient ===\n")
print(dedup_df %>%
        select(version, n, n_patients, events, C, C_lo, C_hi,
               HR_per_SD, HR_lo, HR_hi, p,
               HR_0_5y, HR_0_5y_lo, HR_0_5y_hi, p_0_5y, events_0_5y),
      digits = 3, row.names = FALSE)

# --- HNRNPH2 drop check ------------------------------------------------------
# METABRIC scores TNBC-19 on 18 genes because its full profile lacks
# HNRNPH2. Where all 19 genes are measured, the same frozen-beta score with
# and without HNRNPH2 on the same scaled matrix shows what that gene adds.

log_step("HNRNPH2 drop check: 19-gene score versus the score without HNRNPH2")

DROP_GENE  <- "HNRNPH2"
stopifnot(DROP_GENE %in% names(gene_betas))
genes_drop <- setdiff(names(gene_betas), DROP_GENE)

drop_check <- function(z, time, event, cohort, endpoint, scaling) {
  risk_with    <- panel_score(z, gene_betas, names(gene_betas))
  risk_without <- panel_score(z, gene_betas, genes_drop)
  e_with    <- eval_score(risk_with, time, event)
  e_without <- eval_score(risk_without, time, event)
  data.frame(cohort = cohort, endpoint = endpoint, scaling = scaling,
             n = e_with$n, events = e_with$events,
             r_with_without = cor(risk_with, risk_without),
             C_with     = e_with$C,
             C_without  = e_without$C,
             C_diff     = e_without$C - e_with$C,
             HR_with    = e_with$HR_per_SD,
             HR_without = e_without$HR_per_SD,
             HR_diff    = e_without$HR_per_SD - e_with$HR_per_SD)
}

drop_rows <- list()
for (co in intersect(c("SCAN-B test", "TCGA", "FUSCC"), names(cohorts))) {
  x <- cohorts[[co]]
  z <- zscore_cohort(x$expr)
  if (!all(names(gene_betas) %in% colnames(z))) {
    log_step(sprintf("%s: not all %d signature genes measured, skipped",
                     co, length(gene_betas)))
    next
  }
  drop_rows[[length(drop_rows) + 1]] <- drop_check(
    z, x$time, x$event, co, x$endpoint, "within-cohort z")
}
# SCAN-B test with training scaling, as in the QC row
drop_rows[[length(drop_rows) + 1]] <- drop_check(
  z_train, metadata_test$OS_days, metadata_test$OS_event, "SCAN-B test (QC)",
  "OS", "training (lasso_train_scaling.rds)")
if (!is.null(wang)) {
  log_step("Wang: the cache holds no score without HNRNPH2, Wang skipped")
}
drop_df <- do.call(rbind, drop_rows)
rownames(drop_df) <- NULL

cat("\n=== HNRNPH2 drop check (difference = without minus with) ===\n")
print(drop_df, digits = 4, row.names = FALSE)

# --- Save -------------------------------------------------------------------

round_tbl <- function(d) {
  num4 <- intersect(c("C", "C_lo", "C_hi", "HR_per_SD", "HR_lo", "HR_hi",
                      "r_met7_full19", "pooled_HR", "pooled_lo", "pooled_hi",
                      "Q", "I2", "HR_0_5y", "HR_0_5y_lo", "HR_0_5y_hi",
                      "C_with", "C_without", "C_diff",
                      "HR_with", "HR_without", "HR_diff"),
                    names(d))
  num5 <- intersect(c("logHR", "se_logHR", "r_with_without"), names(d))
  pval <- intersect(c("p", "pooled_p", "p_Q", "p_0_5y", "logrank_p"),
                    names(d))
  d[num4] <- lapply(d[num4], round, 4)
  d[num5] <- lapply(d[num5], round, 5)
  d[pval] <- lapply(d[pval], signif, 3)
  d
}

write_tsv <- function(d, name) {
  write.table(round_tbl(d), file.path(RESULTS_DIR, name),
              sep = "\t", row.names = FALSE, quote = FALSE)
  log_step(sprintf("Saved: %s", file.path(RESULTS_DIR, name)))
}

write_tsv(panel_df,  "sevengene_panel.tsv")
write_tsv(pooled_df, "sevengene_pooled.tsv")
write_tsv(refit_df,  "metabric_7gene_sensitivity.tsv")
write_tsv(dedup_df,  "tcga_dedup_sensitivity.tsv")
write_tsv(drop_df,   "hnrnph2_drop_check.tsv")
saveRDS(refit_df, file.path(RESULTS_DIR, "metabric_7gene_sensitivity.rds"))
saveRDS(cox_7,    file.path(RESULTS_DIR, "cox_7gene_scanb.rds"))

log_step("Done.")
