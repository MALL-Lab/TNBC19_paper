#!/usr/bin/env Rscript
# ==============================================================================
# LASSO-Cox prognostic signature for TNBC
#
# Base pipeline:
#   1. Preprocessing SCAN-B (FPKM -> log2 -> protein-coding filter)
#   2. Train/test split (80/20)
#   3. Univariate Cox screening
#   4. LASSO-Cox feature selection (cv.glmnet, family="cox")
#   5. Evaluation on SCAN-B train/test
#   6. External validation: TCGA-BRCA and METABRIC, TNBC by IHC
#   7. Functional enrichment (ORA) + comparison with known signatures
#   8. Benchmark vs PAM50, OncotypeDX, and TNBC-specific published signatures
#
# All paths relative to the project root (data/ holds the inputs)
# ==============================================================================

library(readxl)
library(survival)
library(glmnet)
library(SummarizedExperiment)
library(clusterProfiler)
library(ReactomePA)
library(org.Hs.eg.db)
library(dplyr, warn.conflicts = FALSE)
select <- dplyr::select

# --- Config -----------------------------------------------------------------
# All shared constants and helpers live in _config.R (paths, SEED, FDR
# policy, bootstrap minimum, scale assertion). Per-script overrides are
# discouraged.

source(file.path(here::here(), "scripts", "_config.R"))
# derive_tnbc19(): the derivation procedure of the frozen panel
source(file.path(SCRIPTS_DIR, "derivation.R"))

# --- Paths to raw data --------------------------------------------------------

CLINICAL_PATH   <- file.path(DATA_DIR, "scanB", "scanb2022",
                             "Supplementary Data Table 1 - 2021-12-17.xlsx")
EXPRESSION_PATH <- file.path(DATA_DIR, "scanB", "scanb2022", "adjusted",
                             "SCANB.9206.genematrix_noNeg.Rdata")

# ==============================================================================
# 1. PREPROCESSING
# ==============================================================================

cat("=== 1. Loading and preprocessing SCAN-B data ===\n")

clin <- read_excel(CLINICAL_PATH, sheet = "SCANB.9206")
cat(sprintf("  Clinical data: %d samples x %d variables\n", nrow(clin), ncol(clin)))

load(EXPRESSION_PATH)
expr_matrix <- SCANB.9206.genematrix_noNeg
cat(sprintf("  Expression matrix: %d genes x %d samples\n",
            nrow(expr_matrix), ncol(expr_matrix)))

# Filter TNBC
clin_tnbc <- clin %>% filter(ClinGroup == "TNBC")
cat(sprintf("  TNBC patients (unique): %d\n", length(unique(clin_tnbc$Patient))))

id_tnbc <- clin_tnbc[[1]]
scanb <- as.data.frame(expr_matrix)
scanb_tnbc <- scanb %>% select(all_of(id_tnbc))

# Remove technical replicates: keep lowest FRACTION_DUPLICATION
clin_tnbc <- do.call(rbind, lapply(split(clin_tnbc, clin_tnbc$Patient), function(group) {
  if (nrow(group) > 1) return(group[which.min(group$FRACTION_DUPLICATION), ])
  group
}))

scanb_tnbc <- scanb_tnbc %>% select(all_of(clin_tnbc[[1]]))
scanb_tnbc <- as.data.frame(t(scanb_tnbc))
cat(sprintf("  After replicate removal: %d samples x %d genes\n",
            nrow(scanb_tnbc), ncol(scanb_tnbc)))

# Remove genes with >20% zeros
threshold <- nrow(scanb_tnbc) * ZERO_FRAC_THRESHOLD
scanb_tnbc <- scanb_tnbc %>% select(where(~ sum(. == 0) <= threshold))
cat(sprintf("  After zero-expression filter: %d genes\n", ncol(scanb_tnbc)))

# Protein-coding filter
pc_mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = keys(org.Hs.eg.db, keytype = "ENSEMBL"),
  columns = c("ENSEMBL", "GENETYPE"), keytype = "ENSEMBL"
)
protein_coding_ids <- unique(pc_mapping$ENSEMBL[pc_mapping$GENETYPE == "protein-coding"])
scanb_ids_no_version <- sub("\\..*$", "", colnames(scanb_tnbc))
scanb_tnbc <- scanb_tnbc[, scanb_ids_no_version %in% protein_coding_ids]
cat(sprintf("  After protein-coding filter: %d genes\n", ncol(scanb_tnbc)))

# ==============================================================================
# 2. TRAIN/TEST SPLIT
# ==============================================================================

cat("\n=== 2. Train/test split ===\n")

counts <- log2(scanb_tnbc + 1)
names(clin_tnbc) <- make.names(names(clin_tnbc))

set.seed(SEED)
n_train <- floor(TRAIN_FRAC * nrow(clin_tnbc))
train_idx <- sample(seq_len(nrow(clin_tnbc)), size = n_train)

metadata_train <- clin_tnbc[train_idx, ]
metadata_test  <- clin_tnbc[-train_idx, ]
counts_train   <- counts[train_idx, ]
counts_test    <- counts[-train_idx, ]

cat(sprintf("  Train: %d samples (%d events), Test: %d samples\n",
            nrow(counts_train), sum(metadata_train$OS_event), nrow(counts_test)))

# Save full matrices for benchmark script
saveRDS(counts_train, file.path(RESULTS_DIR, "counts_train_full.rds"))
saveRDS(counts_test, file.path(RESULTS_DIR, "counts_test_full.rds"))
saveRDS(metadata_train, file.path(RESULTS_DIR, "metadata_train.rds"))
saveRDS(metadata_test, file.path(RESULTS_DIR, "metadata_test.rds"))

# ==============================================================================
# 3. UNIVARIATE COX SCREENING
# ==============================================================================

cat("\n=== 3. Univariate Cox screening ===\n")

# One Cox model of OS per gene (Wald p-value), uv_cox_screen() of
# derivation.R. The genes at raw p < UV_PVAL are the LASSO input of section
# 4. The BH-adjusted p-value is kept for the descriptive count of univariate
# associations at FDR < FDR_SCREENING (and for bh_global.R). It is not a
# derivation step. Screening variants: sensitivity_screening.R.
uv_results <- uv_cox_screen(counts_train, metadata_train$OS_days,
                            metadata_train$OS_event)
uv_results$p_adj <- p.adjust(uv_results$pvalue, method = "BH")

n_raw <- sum(uv_results$pvalue < UV_PVAL, na.rm = TRUE)
n_bh  <- sum(uv_results$p_adj < FDR_SCREENING, na.rm = TRUE)
cat(sprintf("  Converged: %d / %d\n", sum(!is.na(uv_results$pvalue)), ncol(counts_train)))
cat(sprintf("  Raw p<%.2f: %d (LASSO pre-filter)\n", UV_PVAL, n_raw))
cat(sprintf("  BH-adj FDR<%.2f: %d (descriptive)\n", FDR_SCREENING, n_bh))

saveRDS(uv_results, file.path(RESULTS_DIR, "uv_cox_results.rds"))

# ==============================================================================
# 4. LASSO-COX FEATURE SELECTION
# ==============================================================================

cat("\n=== 4. LASSO-Cox feature selection ===\n")

age_col <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."
age_train <- as.numeric(metadata_train[[age_col]])
age_test  <- as.numeric(metadata_test[[age_col]])

# derive_tnbc19() (derivation.R) implements the derivation of the frozen
# panel (FROZEN_SIGNATURE.md): the raw p < UV_PVAL genes of section 3,
# z-scored with the TRAINING mean/sd, then
# cv.glmnet (Cox, explicit foldid from SEED, standardize = FALSE, Age
# unpenalised on its raw scale) and the lambda on the fitted path whose
# number of non-zero gene coefficients is closest to TARGET_NGENES, the
# default rule of derive_tnbc19(). The panel was produced with lambda.1se
# when it keeps at least 5 genes and that rule otherwise. lambda.1se keeps
# no gene on this fit, so both select the same lambda.
# The z-score puts the betas in z-units (SD of training) instead of raw
# log2(FPKM). External cohorts cannot reuse SCAN-B center/sd because their
# platforms differ (METABRIC is microarray, TCGA/FUSCC are RNA-seq with
# their own pipelines), so every cohort applies its OWN z-score before
# multiplying by the betas and the risk scores share a "SD of local
# distribution" scale.
deriv <- derive_tnbc19(counts_train, metadata_train$OS_days,
                       metadata_train$OS_event, age_train, uv = uv_results)
cvfit         <- deriv$cvfit
train_center  <- deriv$center
train_sd      <- deriv$scale

n_min <- sum(coef(cvfit, s = "lambda.min") != 0) - 1
n_1se <- sum(coef(cvfit, s = "lambda.1se") != 0) - 1
cat(sprintf("  Screened genes (raw p<%.2f): %d\n", UV_PVAL, length(deriv$screened)))
cat(sprintf("  lambda.min: %.6f (%d genes)\n", cvfit$lambda.min, n_min))
cat(sprintf("  lambda.1se: %.6f (%d genes)\n", cvfit$lambda.1se, n_1se))
cat(sprintf("  Chosen lambda: %.7f (%d genes, the count on the path closest to %d)\n",
            deriv$lambda, length(deriv$genes), TARGET_NGENES))

selected_genes <- deriv$genes
cat(sprintf("  Final signature: %d genes\n", length(selected_genes)))

# Map to symbols
ensembl_no_version <- sub("\\..*", "", selected_genes)
lasso_signature <- AnnotationDbi::select(
  org.Hs.eg.db, keys = ensembl_no_version,
  columns = c("ENSEMBL", "SYMBOL"), keytype = "ENSEMBL"
)
lasso_signature <- lasso_signature[!duplicated(lasso_signature$ENSEMBL), ]
lasso_signature$coef <- deriv$betas[selected_genes]
lasso_signature$gene_versioned <- selected_genes

cat(sprintf("  Genes: %s\n", paste(lasso_signature$SYMBOL, collapse = ", ")))

all_betas <- c(deriv$betas, Age = deriv$age_beta)

saveRDS(cvfit, file.path(RESULTS_DIR, "lasso_cvfit.rds"))
saveRDS(lasso_signature, file.path(RESULTS_DIR, "lasso_signature.rds"))
saveRDS(all_betas, file.path(RESULTS_DIR, "lasso_coefficients.rds"))

# ==============================================================================
# 4b. FROZEN SIGNATURE
# ==============================================================================
# The published panel is fixed in frozen_lasso19.tsv and
# frozen_lasso19_age.tsv (FROZEN_SIGNATURE.md). The derivation of section 4
# must reproduce it: the build stops if the genes or their order differ, or
# if any gene coefficient or the Age coefficient differs by more than 1e-10.
# With FREEZE_SIGNATURE TRUE the genes and coefficients read from the TSVs
# are then applied to every cohort, as published.
cat("\n=== 4b. Frozen signature ===\n")
if (!file.exists(FROZEN_SIGNATURE_PATH) || !file.exists(FROZEN_AGE_PATH)) {
  stop("Frozen panel not found: ", FROZEN_SIGNATURE_PATH, ", ", FROZEN_AGE_PATH)
}
for (f in list(c(FROZEN_SIGNATURE_PATH, FROZEN_SIGNATURE_SHA256),
               c(FROZEN_AGE_PATH, FROZEN_AGE_SHA256))) {
  sha <- file_sha256(f[1])
  if (!identical(sha, f[2])) {
    stop(sprintf("Frozen panel SHA-256 mismatch for %s: got %s, expected %s",
                 f[1], sha, f[2]))
  }
}
cat("  Frozen panel files: SHA-256 verified\n")
frozen   <- read.delim(FROZEN_SIGNATURE_PATH, stringsAsFactors = FALSE)
age_tbl  <- read.delim(FROZEN_AGE_PATH, stringsAsFactors = FALSE)
age_beta <- age_tbl$beta[age_tbl$term == "Age"]
assert_frozen_reproduced(deriv, frozen, age_beta)

if (isTRUE(FREEZE_SIGNATURE)) {
  cat(sprintf("  Applying the frozen panel of %d genes\n", nrow(frozen)))

  missing_frozen <- setdiff(frozen$gene_versioned, colnames(counts_train))
  if (length(missing_frozen) > 0) {
    stop("Frozen genes absent from counts_train: ",
         paste(missing_frozen, collapse = ", "))
  }

  # Rebuild the canonical objects that sections 5+ consume.
  lasso_signature <- data.frame(
    ENSEMBL        = frozen$ENSEMBL,
    SYMBOL         = frozen$SYMBOL,
    coef           = frozen$beta,
    gene_versioned = frozen$gene_versioned,
    stringsAsFactors = FALSE)
  all_betas <- c(setNames(frozen$beta, frozen$gene_versioned), Age = age_beta)

  # Recompute training center/sd for the frozen genes directly, so the
  # section-5 reindexing resolves for every frozen gene from the frozen
  # gene list alone.
  x_frozen <- as.matrix(counts_train[, frozen$gene_versioned])
  train_center[frozen$gene_versioned] <- colMeans(x_frozen)
  train_sd[frozen$gene_versioned]     <- apply(x_frozen, 2, sd)

  cat(sprintf("  Frozen genes: %s\n",
              paste(lasso_signature$SYMBOL, collapse = ", ")))

  saveRDS(lasso_signature, file.path(RESULTS_DIR, "lasso_signature.rds"))
  saveRDS(all_betas,       file.path(RESULTS_DIR, "lasso_coefficients.rds"))
}

# ==============================================================================
# 5. EVALUATE ON SCAN-B
# ==============================================================================
# NOTE on risk definition: for SCAN-B train and test, compute_validation()
# below receives `all_betas`, which includes the unpenalized Age
# coefficient. Their C-indices in validation_summary.tsv therefore reflect a
# "genes + Age" scorer, matching the clinical-deployment use case where age
# is always known. TCGA and METABRIC are scored with the gene betas only.
# For apples-to-apples cross-signature comparison (gene-only scorer), see
# benchmark_fair.R / benchmark_fair.tsv. On SCAN-B test the two give
# C=0.613 with Age and C=0.595 without. The difference is expected because
# age is an independently prognostic variable in TNBC.

cat("\n=== 5. Evaluate on SCAN-B ===\n")

compute_validation <- function(expr_matrix, surv_time, surv_event,
                               betas, cohort_name) {
  common <- intersect(colnames(expr_matrix), names(betas))
  risk <- as.numeric(expr_matrix[, common] %*% betas[common])

  surv_obj <- Surv(surv_time, surv_event)
  conc <- survival::concordance(coxph(surv_obj ~ risk))
  risk_group <- ifelse(risk > median(risk), "High", "Low")
  lr <- survdiff(surv_obj ~ risk_group)
  lr_p <- 1 - pchisq(lr$chisq, df = 1)

  cat(sprintf("\n  %s: n=%d, events=%d (%.1f%%)\n",
              cohort_name, length(surv_time), sum(surv_event),
              100 * mean(surv_event)))
  cat(sprintf("    C-index: %.3f [%.3f - %.3f]\n",
              conc$concordance,
              conc$concordance - 1.96 * sqrt(conc$var),
              conc$concordance + 1.96 * sqrt(conc$var)))
  cat(sprintf("    Log-rank p: %.2e\n", lr_p))

  list(cohort = cohort_name, n = length(surv_time), events = sum(surv_event),
       cindex = conc$concordance,
       ci_lower = conc$concordance - 1.96 * sqrt(conc$var),
       ci_upper = conc$concordance + 1.96 * sqrt(conc$var),
       logrank_p = lr_p)
}

# Train: reuse the z-scored input from section 4 (betas are in z-units,
# so train_center/train_sd are the SCREENING-step center/sd already applied).
gene_betas <- all_betas[names(all_betas) != "Age"]
# Reindex train_center/sd (computed in section 4 on all screened genes) to
# the subset of LASSO-selected genes.
sig_center <- train_center[names(gene_betas)]
sig_sd     <- train_sd[names(gene_betas)]

train_expr <- as.matrix(counts_train[, names(gene_betas)])
train_expr <- scale(train_expr, center = sig_center, scale = sig_sd)
train_expr <- cbind(train_expr, Age = age_train)

train_res <- compute_validation(
  train_expr, metadata_train$OS_days, metadata_train$OS_event,
  all_betas, "SCAN-B train")

# Test (same center/sd as training -- no data leakage)
test_expr <- as.matrix(counts_test[, names(gene_betas)])
test_expr <- scale(test_expr, center = sig_center, scale = sig_sd)
test_expr <- cbind(test_expr, Age = age_test)

test_res <- compute_validation(
  test_expr, metadata_test$OS_days, metadata_test$OS_event,
  all_betas, "SCAN-B test")

# Save the center/sd of the LASSO-selected genes (for downstream scripts that
# reload risk scores; e.g., survival_metrics.R and recalibration_external.R).
saveRDS(list(center = sig_center, scale = sig_sd),
        file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

# ==============================================================================
# 6. EXTERNAL VALIDATION
# ==============================================================================

cat("\n=== 6. External validation ===\n")

gene_betas_symbol <- gene_betas
names(gene_betas_symbol) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

# --- TCGA-BRCA TNBC (IHC) ---
cat("--- TCGA-BRCA ---\n")
se <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_se.rds"))
tcga_ihc <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_ihc.rds"))

# Filter TNBC by IHC (ER-/PR-/HER2- strict)
tcga_tnbc <- tcga_ihc[tcga_ihc$er_status_by_ihc == "Negative" &
                       tcga_ihc$pr_status_by_ihc == "Negative" &
                       tcga_ihc$her2_status_by_ihc == "Negative", ]
cat(sprintf("  TCGA TNBC by IHC: %d patients\n", nrow(tcga_tnbc)))

# Match with SE samples (primary tumor only)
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
cat(sprintf("  TCGA TNBC with survival data: %d patients\n", nrow(cd)))

fpkm <- assay(se, "fpkm_unstrand")
ensembl_se <- sub("\\..*", "", rownames(fpkm))
sig_idx <- match(lasso_signature$ENSEMBL, ensembl_se)
sig_found <- !is.na(sig_idx)
cat(sprintf("  Genes found: %d / %d\n", sum(sig_found), nrow(lasso_signature)))

tcga_expr <- t(fpkm[sig_idx[sig_found], rownames(cd)])
colnames(tcga_expr) <- lasso_signature$SYMBOL[sig_found]
tcga_expr <- log2(tcga_expr + 1)
tcga_expr <- scale(tcga_expr)

tcga_res <- compute_validation(
  tcga_expr, cd$OS_days, cd$OS_event,
  gene_betas_symbol, "TCGA-BRCA TNBC IHC")

saveRDS(tcga_res, file.path(RESULTS_DIR, "validation_tcga.rds"))

# --- METABRIC TNBC ---
cat("\n--- METABRIC ---\n")
met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_sample_clinical.rds"))
met_expr  <- read_metabric_expression()

met_clin <- merge(met_clin, met_sclin[, c("patientId", "PR_STATUS", "HER2_STATUS")],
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

available_genes <- lasso_signature$SYMBOL[
  lasso_signature$SYMBOL %in% rownames(met_expr)]
cat(sprintf("  Genes available: %d / %d\n",
            length(available_genes), nrow(lasso_signature)))

common_samples <- intersect(met_tnbc$patientId, colnames(met_expr))
met_tnbc <- met_tnbc[met_tnbc$patientId %in% common_samples, ]

m_expr <- t(met_expr[available_genes, met_tnbc$patientId])
m_expr <- scale(m_expr)

met_res <- compute_validation(
  m_expr, met_tnbc$OS_days, met_tnbc$OS_event,
  gene_betas_symbol,
  sprintf("METABRIC TNBC (%d/%d genes)", length(available_genes), nrow(lasso_signature)))

saveRDS(met_res, file.path(RESULTS_DIR, "validation_metabric.rds"))

# ==============================================================================
# 7. FUNCTIONAL ENRICHMENT + KNOWN SIGNATURE COMPARISON
# ==============================================================================

cat("\n=== 7. Functional enrichment (ORA) ===\n")

sig_entrez <- AnnotationDbi::select(
  org.Hs.eg.db, keys = lasso_signature$ENSEMBL,
  columns = c("ENSEMBL", "ENTREZID", "SYMBOL"), keytype = "ENSEMBL"
)
sig_entrez <- sig_entrez[!is.na(sig_entrez$ENTREZID) &
                         !duplicated(sig_entrez$ENSEMBL), ]
gene_list <- unique(sig_entrez$ENTREZID)

bg_mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = keys(org.Hs.eg.db, keytype = "ENSEMBL"),
  columns = c("ENSEMBL", "ENTREZID", "GENETYPE"), keytype = "ENSEMBL"
)
bg_entrez <- bg_mapping %>%
  filter(GENETYPE == "protein-coding", !is.na(ENTREZID)) %>%
  pull(ENTREZID) %>% unique()

go_bp <- enrichGO(gene = gene_list, universe = bg_entrez,
                  OrgDb = org.Hs.eg.db, ont = "BP",
                  pAdjustMethod = "BH", pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2, readable = TRUE)
go_mf <- enrichGO(gene = gene_list, universe = bg_entrez,
                  OrgDb = org.Hs.eg.db, ont = "MF",
                  pAdjustMethod = "BH", pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2, readable = TRUE)
# No KEGG: enrichKEGG downloads it live from rest.kegg.jp (no dated,
# versioned snapshot) and KEGG restricts redistribution.
reactome <- enrichPathway(gene = gene_list, universe = bg_entrez,
                          organism = "human", pAdjustMethod = "BH",
                          pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                          readable = TRUE)

cat(sprintf("  GO BP: %d, GO MF: %d, Reactome: %d\n",
            nrow(as.data.frame(go_bp)), nrow(as.data.frame(go_mf)),
            nrow(as.data.frame(reactome))))

# Known signature comparison (canonical gene lists from signatures.R)
source(file.path(PROJECT_ROOT, "scripts",
                 "signatures.R"))
our_genes <- lasso_signature$SYMBOL
known_sigs <- list(PAM50 = PAM50, OncotypeDX = ONCOTYPEDX,
                   MammaPrint = MAMMAPRINT)

cat("\n  Overlap with known signatures:\n")
overlap_results <- list()
for (nm in names(known_sigs)) {
  ov <- intersect(our_genes, known_sigs[[nm]])
  cat(sprintf("    %s (%d genes): %d overlap%s\n", nm, length(known_sigs[[nm]]),
              length(ov), ifelse(length(ov) > 0, paste0(" -> ", paste(ov, collapse=", ")), "")))
  overlap_results[[nm]] <- ov
}

# ==============================================================================
# 8. BENCHMARK vs KNOWN SIGNATURES
# ==============================================================================

cat("\n=== 8. Benchmark vs known and TNBC-specific signatures ===\n")

# Helper: evaluate any gene list on a cohort using PC1 as risk score
eval_external_signature <- function(expr_matrix, surv_time, surv_event,
                                    gene_list, sig_name) {
  available <- intersect(gene_list, colnames(expr_matrix))
  if (length(available) < 2) {
    return(data.frame(Signature = sig_name, N_genes = length(gene_list),
                      N_available = length(available),
                      C_index = NA, CI_lower = NA, CI_upper = NA,
                      LogRank_p = NA, stringsAsFactors = FALSE))
  }
  pca <- prcomp(expr_matrix[, available, drop = FALSE], center = TRUE, scale. = TRUE)
  risk <- pca$x[, 1]
  surv_obj <- Surv(surv_time, surv_event)
  # Sign-flip the PC so that higher PC score => higher hazard. Using the Cox
  # coefficient sign (not correlation with the 0/1 event indicator, which
  # ignores event time and can mis-flip the direction).
  cox_fit <- coxph(surv_obj ~ risk)
  if (coef(cox_fit)[1] < 0) {
    risk <- -risk
    cox_fit <- coxph(surv_obj ~ risk)
  }
  conc <- survival::concordance(cox_fit)
  risk_group <- ifelse(risk > median(risk), "High", "Low")
  lr_p <- 1 - pchisq(survdiff(surv_obj ~ risk_group)$chisq, df = 1)

  data.frame(Signature = sig_name, N_genes = length(gene_list),
             N_available = length(available),
             C_index = round(conc$concordance, 3),
             CI_lower = round(conc$concordance - 1.96 * sqrt(conc$var), 3),
             CI_upper = round(conc$concordance + 1.96 * sqrt(conc$var), 3),
             LogRank_p = lr_p, stringsAsFactors = FALSE)
}

# Competitor signatures sourced from signatures.R (single canonical source).
# The names are keys of this table. Published labels: Yang_3gene_ICG is
# "Liu 2022" (key Yang_3 in SIGNATURE_LABELS) and Keenan_2gene is
# "Alsaleem 2020" (key Keenan_2).
competitor_sigs <- list(
  PAM50          = list(genes = PAM50,      trained = "Multi-cohort"),
  OncotypeDX     = list(genes = ONCOTYPEDX, trained = "Multi-cohort"),
  Chen2022_6gene = list(genes = CHEN2022_6, trained = "TCGA"),
  Yang_3gene_ICG = list(genes = YANG_3,     trained = "TCGA"),
  Keenan_2gene   = list(genes = KEENAN_2,   trained = "Nottingham")
)

# Build symbol-named expression matrices for SCAN-B test, TCGA, METABRIC
# SCAN-B test: map Ensembl to symbols
scanb_ensembl <- sub("\\..*", "", colnames(counts_test))
scanb_map <- AnnotationDbi::select(org.Hs.eg.db,
  keys = scanb_ensembl, columns = c("ENSEMBL", "SYMBOL"), keytype = "ENSEMBL")
scanb_map <- scanb_map[!duplicated(scanb_map$ENSEMBL), ]
scanb_symbols <- scanb_map$SYMBOL[match(scanb_ensembl, scanb_map$ENSEMBL)]
scanb_valid <- !is.na(scanb_symbols) & !duplicated(scanb_symbols)
scanb_bench_expr <- scale(counts_test[, scanb_valid])
colnames(scanb_bench_expr) <- scanb_symbols[scanb_valid]

# TCGA: already loaded as tcga_expr (Ensembl-indexed), rebuild with symbols
rd <- as.data.frame(rowData(se))
tcga_all_expr <- t(fpkm[, rownames(cd)])
colnames(tcga_all_expr) <- rd$gene_name[match(colnames(tcga_all_expr), rownames(rd))]
tcga_valid <- !is.na(colnames(tcga_all_expr)) & !duplicated(colnames(tcga_all_expr))
tcga_bench_expr <- scale(log2(tcga_all_expr[, tcga_valid] + 1))

# METABRIC: already loaded, expression has symbols in rownames
met_bench_expr <- scale(t(met_expr[, met_tnbc$patientId]))

# Define cohorts for benchmark
bench_cohorts <- list(
  list(name = "SCAN-B test", expr = scanb_bench_expr,
       os_days = metadata_test$OS_days, os_event = metadata_test$OS_event,
       unfair_for = character(0)),
  list(name = "TCGA TNBC", expr = tcga_bench_expr,
       os_days = cd$OS_days, os_event = cd$OS_event,
       unfair_for = c("Chen2022_6gene", "Yang_3gene_ICG")),
  # Keenan_2gene (KEENAN_2, label "Alsaleem 2020" in SIGNATURE_LABELS) was
  # derived on the Nottingham series, so no cohort evaluated here overlaps
  # its training set.
  list(name = "METABRIC TNBC", expr = met_bench_expr,
       os_days = met_tnbc$OS_days, os_event = met_tnbc$OS_event,
       unfair_for = character(0))
)

# Run benchmark
bench_results <- list()
for (co in bench_cohorts) {
  cat(sprintf("\n  --- %s ---\n", co$name))

  # Our signature (with fitted betas)
  our_available <- intersect(lasso_signature$SYMBOL, colnames(co$expr))
  if (length(our_available) >= 2) {
    our_risk <- as.numeric(
      co$expr[, our_available] %*% gene_betas_symbol[our_available])
    surv_obj <- Surv(co$os_days, co$os_event)
    conc <- survival::concordance(coxph(surv_obj ~ our_risk))
    lr_p <- 1 - pchisq(
      survdiff(surv_obj ~ ifelse(our_risk > median(our_risk), "High", "Low"))$chisq, 1)
    our_row <- data.frame(
      Signature = "TNBC_19", N_genes = nrow(lasso_signature),
      N_available = length(our_available),
      C_index = round(conc$concordance, 3),
      CI_lower = round(conc$concordance - 1.96 * sqrt(conc$var), 3),
      CI_upper = round(conc$concordance + 1.96 * sqrt(conc$var), 3),
      LogRank_p = lr_p, Cohort = co$name,
      Trained_on = "SCAN-B", Fair = TRUE, stringsAsFactors = FALSE)
  } else {
    our_row <- data.frame(
      Signature = "TNBC_19", N_genes = nrow(lasso_signature),
      N_available = length(our_available),
      C_index = NA, CI_lower = NA, CI_upper = NA, LogRank_p = NA,
      Cohort = co$name, Trained_on = "SCAN-B", Fair = TRUE,
      stringsAsFactors = FALSE)
  }
  bench_results <- c(bench_results, list(our_row))

  cat(sprintf("    TNBC_19: %d/%d, C=%.3f, p=%.2e\n",
              our_row$N_available, our_row$N_genes,
              ifelse(is.na(our_row$C_index), 0, our_row$C_index),
              ifelse(is.na(our_row$LogRank_p), 1, our_row$LogRank_p)))

  # Competitor signatures
  for (sig_name in names(competitor_sigs)) {
    sig <- competitor_sigs[[sig_name]]
    res <- eval_external_signature(co$expr, co$os_days, co$os_event,
                                   sig$genes, sig_name)
    res$Cohort <- co$name
    res$Trained_on <- sig$trained
    res$Fair <- !(sig_name %in% co$unfair_for)
    bench_results <- c(bench_results, list(res))

    flag <- ifelse(res$Fair, "", " (not independent)")
    cat(sprintf("    %s: %d/%d, C=%.3f, p=%.2e%s\n",
                sig_name, res$N_available, res$N_genes,
                ifelse(is.na(res$C_index), 0, res$C_index),
                ifelse(is.na(res$LogRank_p), 1, res$LogRank_p), flag))
  }
}

benchmark_df <- do.call(rbind, bench_results)

cat("\n  Benchmark table:\n")
print(benchmark_df[, c("Cohort", "Signature", "N_available",
                        "C_index", "LogRank_p", "Fair")])

# ==============================================================================
# 9. SAVE ALL RESULTS
# ==============================================================================

cat("\n=== 9. Saving results ===\n")

saveRDS(go_bp, file.path(RESULTS_DIR, "enrichment_go_bp.rds"))
saveRDS(go_mf, file.path(RESULTS_DIR, "enrichment_go_mf.rds"))
saveRDS(reactome, file.path(RESULTS_DIR, "enrichment_reactome.rds"))
saveRDS(overlap_results, file.path(RESULTS_DIR, "signature_overlap.rds"))
saveRDS(benchmark_df, file.path(RESULTS_DIR, "benchmark_all_signatures.rds"))
write.table(benchmark_df, file.path(RESULTS_DIR, "benchmark_all_signatures.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

for (nm in c("go_bp", "go_mf", "reactome")) {
  df <- as.data.frame(get(nm))
  if (nrow(df) > 0) {
    write.table(df, file.path(RESULTS_DIR, paste0("enrichment_", nm, ".tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
}

# Final summary table
summary_df <- data.frame(
  Cohort = c("SCAN-B train", "SCAN-B test",
             tcga_res$cohort, met_res$cohort),
  N = c(train_res$n, test_res$n, tcga_res$n, met_res$n),
  Events = c(train_res$events, test_res$events,
             tcga_res$events, met_res$events),
  C_index = round(c(train_res$cindex, test_res$cindex,
                    tcga_res$cindex, met_res$cindex), 3),
  CI_lower = round(c(train_res$ci_lower, test_res$ci_lower,
                     tcga_res$ci_lower, met_res$ci_lower), 3),
  CI_upper = round(c(train_res$ci_upper, test_res$ci_upper,
                     tcga_res$ci_upper, met_res$ci_upper), 3),
  LogRank_p = c(train_res$logrank_p, test_res$logrank_p,
                tcga_res$logrank_p, met_res$logrank_p)
)

cat("\n=== Final Summary ===\n")
print(summary_df)

write.table(summary_df, file.path(RESULTS_DIR, "validation_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
saveRDS(summary_df, file.path(RESULTS_DIR, "validation_summary.rds"))

cat(sprintf("\nSignature: %d genes\n", nrow(lasso_signature)))
cat(sprintf("Genes: %s\n", paste(lasso_signature$SYMBOL, collapse = ", ")))
cat("\nDone.\n")
