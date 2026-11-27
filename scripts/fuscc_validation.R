#!/usr/bin/env Rscript
# ==============================================================================
# External validation on FUSCC-TNBC (NODE OEP000155 / Figshare 19783498)
#
# Rationale: a second RNA-seq external cohort. FUSCC provides 360
# RNA-seq samples with RFS follow-up (NOT OS, an important methodological note).
#
# Key design choices:
#   - Endpoint = RFS (recurrence-free survival). This is a DIFFERENT endpoint
#     from SCAN-B/TCGA (OS). Report explicitly and treat as supportive rather
#     than confirmatory of OS generalization.
#   - External scaling (z-score within FUSCC cohort). Same convention as
#     TCGA/METABRIC in benchmark_fair.R.
#   - Gene symbols matched to TNBC_19 signature symbols (HGNC).
#
# Inputs:
#   data/FUSCC-TNBC/FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv  (56858 x 360)
#   data/FUSCC-TNBC/mmc2.xlsx                                 (Table S1)
# Outputs:
#   results/validation_fuscc.rds/.tsv
#   results/fuscc_hr_per_sd.rds/.tsv
#   results/fuscc_calibration_slope.rds/.tsv
#   results/fuscc_risk_scores.rds/.tsv (per-patient, gitignored, not
#                                       redistributed)
# ==============================================================================

library(survival)
library(readxl)
library(dplyr, warn.conflicts = FALSE)

PROJECT_ROOT <- here::here()
# An empty TNBC19_DATA_DIR behaves as unset
data_env     <- Sys.getenv("TNBC19_DATA_DIR")
data_root    <- if (nzchar(data_env)) data_env else
                  file.path(PROJECT_ROOT, "data")
DATA_DIR     <- file.path(data_root, "FUSCC-TNBC")
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")

# --- Load TNBC-19 signature with frozen coefficients -----------------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

# --- Load FUSCC FPKM expression matrix --------------------------------------
# Quirk: header has "gene_symbol " prefix glued to first sample name via
# space instead of tab. read.table with row.names=1 handles the mangled
# first column by treating it as rowname.

cat("=== Loading FUSCC FPKM matrix ===\n")
fpkm_path <- file.path(DATA_DIR, "FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv")

# Read header line separately and construct proper column names
hdr_raw <- readLines(fpkm_path, n = 1)
hdr <- strsplit(hdr_raw, "\t")[[1]]
hdr[1] <- sub("^gene_symbol ", "", hdr[1])  # strip prefix before first sample

fpkm <- read.table(fpkm_path, header = FALSE, sep = "\t", skip = 1,
                   stringsAsFactors = FALSE, check.names = FALSE,
                   row.names = 1, quote = "")
colnames(fpkm) <- hdr[-1]  # hdr[1] is the gene_symbol label, cols are samples

cat(sprintf("  FUSCC FPKM: %d genes x %d samples\n",
            nrow(fpkm), ncol(fpkm)))

# --- Load FUSCC clinical (Table S1 / mmc2.xlsx) -----------------------------

cat("\n=== Loading FUSCC clinical (mmc2.xlsx Table S1) ===\n")
clin_raw <- read_excel(file.path(DATA_DIR, "mmc2.xlsx"),
                       sheet = 1, col_names = FALSE, skip = 1)
hdr_clin <- as.character(unlist(clin_raw[1, ]))
hdr_clin <- make.names(hdr_clin)
clin <- as.data.frame(clin_raw[-1, ])
names(clin) <- hdr_clin

clin$Project_ID     <- as.character(clin$Project_ID)
clin$RNA_Seqencing  <- as.character(clin$RNA_Seqencing)
clin$Age_at_surgery <- suppressWarnings(as.numeric(clin$Age_at_surgery))
clin$RFS_Status     <- suppressWarnings(as.integer(clin$RFS_Status))
clin$RFS_time_Days  <- suppressWarnings(as.numeric(clin$RFS_time_Days))

cat(sprintf("  Clinical rows: %d\n", nrow(clin)))
cat(sprintf("  RNA_Seqencing == YES: %d\n",
            sum(clin$RNA_Seqencing == "YES", na.rm = TRUE)))
cat(sprintf("  RFS events (Status=1): %d / %d\n",
            sum(clin$RFS_Status == 1, na.rm = TRUE),
            sum(!is.na(clin$RFS_Status))))

# Filter to RNA-seq + valid RFS
keep <- clin$RNA_Seqencing == "YES" &
        !is.na(clin$RFS_Status) &
        !is.na(clin$RFS_time_Days) &
        clin$RFS_time_Days > 0
clin <- clin[keep, ]
cat(sprintf("  After filter (RNA + valid RFS): %d patients, %d events\n",
            nrow(clin), sum(clin$RFS_Status == 1)))

# Match with FPKM columns
common <- intersect(clin$Project_ID, colnames(fpkm))
cat(sprintf("  Samples present in both clinical and FPKM: %d\n",
            length(common)))

clin <- clin[match(common, clin$Project_ID), ]
fpkm_sub <- fpkm[, common, drop = FALSE]

# --- Compute TNBC-19 risk score (external scaling) -------------------------

cat("\n=== Computing TNBC_19 risk score on FUSCC ===\n")

avail <- intersect(lasso_signature$SYMBOL, rownames(fpkm_sub))
cat(sprintf("  Signature genes available in FUSCC: %d / %d\n",
            length(avail), nrow(lasso_signature)))

# log2(FPKM+1) -> z-score per gene across patients
expr_mat <- t(as.matrix(fpkm_sub[avail, ]))
expr_mat <- log2(expr_mat + 1)
expr_mat <- scale(expr_mat)

# Drop genes that ended up constant after scaling (shouldn't happen with 360
# samples, but guard anyway)
col_sd <- apply(expr_mat, 2, sd, na.rm = TRUE)
expr_mat <- expr_mat[, !is.na(col_sd) & col_sd > 0, drop = FALSE]

betas_use <- gene_betas[intersect(colnames(expr_mat), names(gene_betas))]
risk <- as.numeric(expr_mat[, names(betas_use)] %*% betas_use)

# --- Evaluate discrimination + calibration ----------------------------------

surv <- Surv(clin$RFS_time_Days, clin$RFS_Status)

conc <- survival::concordance(coxph(surv ~ risk))
c_index <- conc$concordance
c_se    <- sqrt(conc$var)

# Log-rank on median split
rg <- ifelse(risk > median(risk), "High", "Low")
lr_p <- 1 - pchisq(survdiff(surv ~ rg)$chisq, df = 1)

# HR per 1-SD of risk score
rs_sd <- sd(risk)
risk_std <- risk / rs_sd
fit_std <- coxph(surv ~ risk_std)
s_std <- summary(fit_std)

# Calibration slope (van Houwelingen): coxph(surv ~ risk) coef
slope     <- summary(coxph(surv ~ risk))$coefficients[1, "coef"]
slope_se  <- summary(coxph(surv ~ risk))$coefficients[1, "se(coef)"]

cat(sprintf("\n=== FUSCC validation results (RFS endpoint) ===\n"))
cat(sprintf("  N: %d    Events: %d  (rate %.1f%%)\n",
            nrow(clin), sum(clin$RFS_Status == 1),
            100 * mean(clin$RFS_Status == 1)))
cat(sprintf("  C-index (RFS): %.3f [%.3f - %.3f]\n",
            c_index, c_index - 1.96 * c_se, c_index + 1.96 * c_se))
cat(sprintf("  Log-rank (median split) p: %.2e\n", lr_p))
cat(sprintf("  HR per 1-SD: %.3f [%.3f - %.3f], p = %.2e\n",
            s_std$coefficients[1, "exp(coef)"],
            s_std$conf.int[1, "lower .95"],
            s_std$conf.int[1, "upper .95"],
            s_std$coefficients[1, "Pr(>|z|)"]))
cat(sprintf("  Calibration slope: %.3f [%.3f - %.3f]  (1 = perfect)\n",
            slope, slope - 1.96 * slope_se, slope + 1.96 * slope_se))

# --- Save -------------------------------------------------------------------

val_fuscc <- data.frame(
  Cohort    = "FUSCC-TNBC",
  Endpoint  = "RFS (recurrence-free survival)",
  Platform  = "RNA-seq (Illumina)",
  N         = nrow(clin),
  Events    = sum(clin$RFS_Status == 1),
  C_index   = round(c_index, 3),
  CI_lower  = round(c_index - 1.96 * c_se, 3),
  CI_upper  = round(c_index + 1.96 * c_se, 3),
  LogRank_p = signif(lr_p, 3),
  N_available = length(avail),
  N_total   = nrow(lasso_signature)
)

hr_fuscc <- data.frame(
  Cohort    = "FUSCC-TNBC (RFS)",
  Risk_SD   = round(rs_sd, 3),
  HR_per_SD = round(s_std$coefficients[1, "exp(coef)"], 3),
  CI_lo     = round(s_std$conf.int[1, "lower .95"], 3),
  CI_hi     = round(s_std$conf.int[1, "upper .95"], 3),
  p         = signif(s_std$coefficients[1, "Pr(>|z|)"], 3)
)

slope_fuscc <- data.frame(
  Cohort = "FUSCC-TNBC (RFS)",
  Slope  = round(slope, 3),
  CI_lo  = round(slope - 1.96 * slope_se, 3),
  CI_hi  = round(slope + 1.96 * slope_se, 3),
  SE     = round(slope_se, 3),
  p_vs_1 = signif(2 * pnorm(-abs((slope - 1) / slope_se)), 3)
)

saveRDS(val_fuscc,   file.path(RESULTS_DIR, "validation_fuscc.rds"))
saveRDS(hr_fuscc,    file.path(RESULTS_DIR, "fuscc_hr_per_sd.rds"))
saveRDS(slope_fuscc, file.path(RESULTS_DIR, "fuscc_calibration_slope.rds"))

write.table(val_fuscc,
            file.path(RESULTS_DIR, "validation_fuscc.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(hr_fuscc,
            file.path(RESULTS_DIR, "fuscc_hr_per_sd.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(slope_fuscc,
            file.path(RESULTS_DIR, "fuscc_calibration_slope.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Also save the risk score + metadata for downstream scripts (KM, recalibration)
fuscc_risk <- data.frame(
  Project_ID    = clin$Project_ID,
  RFS_time_Days = clin$RFS_time_Days,
  RFS_Status    = clin$RFS_Status,
  Age           = clin$Age_at_surgery,
  risk_score    = risk
)
saveRDS(fuscc_risk, file.path(RESULTS_DIR, "fuscc_risk_scores.rds"))
write.table(fuscc_risk, file.path(RESULTS_DIR, "fuscc_risk_scores.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
