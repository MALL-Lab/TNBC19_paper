#!/usr/bin/env Rscript
# ==============================================================================
# Like-for-like benchmark: use published coefficients for competitor signatures
# Rationale: pipeline.R uses PC1 for competitors but LASSO betas for our
# signature, which is not a like-for-like comparison.
#
# Strategy:
#   - PAM50 and OncotypeDX: gene lists scored with PC1 and MeanZ, as the other
#     competitors (the real PAM50 ROR of SCAN-B is in benchmark_paired.R)
#   - Published TNBC signatures with coefficients: use them
#   - Signatures with a published scoring algorithm but no coefficients
#     (Conte 2024 IGG): that algorithm in its published direction
#   - Our TNBC-19: evaluate also with PC1 for apples-to-apples
#   - All signatures: evaluate with ssGSEA-like mean z-score as consistent baseline
#   - TNBC-19 also with the frozen training centre and SD (Scaling "train")
# ==============================================================================

library(survival)
library(SummarizedExperiment)
library(dplyr, warn.conflicts = FALSE)

set.seed(55)  # determinism for any downstream stochastic steps

source(file.path(here::here(), "scripts", "_config.R"))

# --- Load data --------------------------------------------------------------

counts_test     <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_test   <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

# --- Evaluation helpers -----------------------------------------------------

eval_risk <- function(risk, surv_time, surv_event, label, orient = TRUE) {
  surv <- Surv(surv_time, surv_event)
  # For PC1/MeanZ the sign is arbitrary, so it is aligned post hoc with
  # higher-risk-higher-hazard in the evaluation cohort (orient = TRUE): flip
  # when the Cox coefficient is < 0, and concordance() on the Cox fit is
  # oriented by the fitted coefficient. This favours those competitors.
  # For coefficient-based scorers (LASSO Coefs, Chen2022 Coefs) the direction
  # is fixed by the published betas (orient = FALSE): no flip, and the
  # C-index is the directional concordance of the score as published.
  if (orient) {
    cox_fit <- coxph(surv ~ risk)
    if (!is.na(coef(cox_fit)[1]) && coef(cox_fit)[1] < 0) {
      risk <- -risk
      cox_fit <- coxph(surv ~ risk)
    }
    conc <- survival::concordance(cox_fit)
  } else {
    conc <- survival::concordance(surv ~ risk, reverse = TRUE)
  }
  lr_p <- 1 - pchisq(
    survdiff(surv ~ ifelse(risk > median(risk), "H", "L"))$chisq, 1)
  # Unrounded bounds feed the evidence-strength rule of headline_summary.R
  # (through benchmark_primary.tsv)
  data.frame(Signature = label,
             C = round(conc$concordance, 3),
             CI_lo = round(conc$concordance - 1.96 * sqrt(conc$var), 3),
             CI_up = round(conc$concordance + 1.96 * sqrt(conc$var), 3),
             p = lr_p,
             CI_lo_unrounded = conc$concordance - 1.96 * sqrt(conc$var),
             CI_up_unrounded = conc$concordance + 1.96 * sqrt(conc$var))
}

# Four scoring strategies:
#   (1) PC1 of the signature genes (as in pipeline.R)
#   (2) MeanZ, mean z-score (ssGSEA-like, simple and interpretable)
#   (3) Published coefficients, when available (TNBC_19 and Chen2022_6gene)
#   (4) Published scoring algorithm, when there are no coefficients
#       (SIGNATURE_PUBLISHED_ALGORITHM of signatures.R, Conte2024_IGG)

score_pc1 <- function(expr, genes) {
  avail <- intersect(genes, colnames(expr))
  if (length(avail) < 2) return(NULL)
  m <- expr[, avail, drop = FALSE]
  # Drop constant / all-NA columns that break prcomp scaling
  col_sd <- apply(m, 2, sd, na.rm = TRUE)
  m <- m[, !is.na(col_sd) & col_sd > 0, drop = FALSE]
  if (ncol(m) < 2) return(NULL)
  pc <- prcomp(m, center = TRUE, scale. = TRUE)$x[, 1]
  pc
}
score_meanz <- function(expr, genes) {
  avail <- intersect(genes, colnames(expr))
  if (length(avail) < 1) return(NULL)
  m <- expr[, avail, drop = FALSE]
  col_sd <- apply(m, 2, sd, na.rm = TRUE)
  m <- m[, !is.na(col_sd) & col_sd > 0, drop = FALSE]
  if (ncol(m) < 1) return(NULL)
  m <- scale(m)
  rowMeans(m, na.rm = TRUE)
}

# --- Prepare 3 cohorts: SCAN-B test, TCGA, METABRIC -------------------------

cat("=== Preparing cohorts ===\n")

# SCAN-B test: map Ensembl to symbols
library(org.Hs.eg.db)
scanb_ens <- sub("\\..*", "", colnames(counts_test))
scanb_map <- AnnotationDbi::select(org.Hs.eg.db,
  keys = scanb_ens, columns = c("ENSEMBL", "SYMBOL"), keytype = "ENSEMBL")
scanb_map <- scanb_map[!duplicated(scanb_map$ENSEMBL), ]
scanb_sym <- scanb_map$SYMBOL[match(scanb_ens, scanb_map$ENSEMBL)]
keep_sc <- !is.na(scanb_sym) & !duplicated(scanb_sym)
scanb_expr <- as.matrix(counts_test[, keep_sc])
colnames(scanb_expr) <- scanb_sym[keep_sc]
cat(sprintf("  SCAN-B test: %d samples x %d genes\n",
            nrow(scanb_expr), ncol(scanb_expr)))

# TCGA TNBC IHC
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
rd <- as.data.frame(rowData(se))
fpkm <- assay(se, "fpkm_unstrand")[, rownames(cd)]
tcga_sym <- rd$gene_name[match(rownames(fpkm), rownames(rd))]
keep_tc <- !is.na(tcga_sym) & !duplicated(tcga_sym)
tcga_expr <- t(log2(fpkm[keep_tc, ] + 1))
colnames(tcga_expr) <- tcga_sym[keep_tc]
cat(sprintf("  TCGA:        %d samples x %d genes\n",
            nrow(tcga_expr), ncol(tcga_expr)))

# METABRIC TNBC IHC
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
metabric_expr <- t(as.matrix(met_expr[, met_tnbc$patientId]))
cat(sprintf("  METABRIC:    %d samples x %d genes\n",
            nrow(metabric_expr), ncol(metabric_expr)))

# --- Signatures to benchmark ------------------------------------------------

# Competitor signatures and trained-on map from canonical signatures.R
source(file.path(PROJECT_ROOT, "scripts",
                 "signatures.R"))

sigs <- list(
  TNBC_19            = list(genes = lasso_signature$SYMBOL, betas = gene_betas),
  PAM50               = list(genes = PAM50,                  betas = NULL),
  OncotypeDX          = list(genes = ONCOTYPEDX,             betas = NULL),
  Chen2022_6gene      = list(genes = CHEN2022_6,             betas = CHEN2022_6_BETAS),
  Yang_3              = list(genes = YANG_3,                 betas = NULL),
  Keenan_2            = list(genes = KEENAN_2,               betas = NULL),
  Wu2022_ferroptosis  = list(genes = WU2022_FERROPTOSIS,     betas = NULL),
  Pu2022_necroptosis  = list(genes = PU2022_NECROPTOSIS,     betas = NULL),
  Zhu2022_cuproptosis = list(genes = ZHU2022_CUPROPTOSIS,    betas = NULL),
  Zhang2023_EMT       = list(genes = ZHANG2023_EMT,          betas = NULL),
  Xu2023_stemness     = list(genes = XU2023_STEMNESS,        betas = NULL),
  Song2024_immune     = list(genes = SONG2024_IMMUNE,        betas = NULL),
  Sato2024_immuneRec  = list(genes = SATO2024_IMMUNE_REC,    betas = NULL),
  Conte2024_IGG       = list(genes = CONTE2024_IGG,          betas = NULL)
)

sig_trained_on <- SIGNATURE_TRAINED_ON

cohorts <- list(
  "SCAN-B_test" = list(expr = scanb_expr,
    os_days = metadata_test$OS_days, os_event = metadata_test$OS_event),
  "TCGA"        = list(expr = tcga_expr,
    os_days = cd$OS_days, os_event = cd$OS_event),
  "METABRIC"    = list(expr = metabric_expr,
    os_days = met_tnbc$OS_days, os_event = met_tnbc$OS_event)
)

# --- Run the benchmark with the four scoring strategies ---------------------

cat("\n=== Benchmark (PC1 / MeanZ / published coefficients /",
    "published algorithm) ===\n")

all_rows <- list()
for (co_name in names(cohorts)) {
  co <- cohorts[[co_name]]
  cat(sprintf("\n--- %s (n=%d, events=%d) ---\n",
              co_name, length(co$os_days), sum(co$os_event)))

  for (sig_name in names(sigs)) {
    sig <- sigs[[sig_name]]
    avail <- intersect(sig$genes, colnames(co$expr))

    # PC1
    pc <- score_pc1(co$expr, sig$genes)
    if (!is.null(pc)) {
      r <- eval_risk(pc, co$os_days, co$os_event, sig_name)
      r$Method <- "PC1"; r$Scaling <- "external"
      r$Cohort <- co_name; r$N_available <- length(avail)
      r$N_total <- length(sig$genes)
      all_rows <- c(all_rows, list(r))
    }

    # Mean Z-score
    mz <- score_meanz(co$expr, sig$genes)
    if (!is.null(mz)) {
      r <- eval_risk(mz, co$os_days, co$os_event, sig_name)
      r$Method <- "MeanZ"; r$Scaling <- "external"
      r$Cohort <- co_name; r$N_available <- length(avail)
      r$N_total <- length(sig$genes)
      all_rows <- c(all_rows, list(r))
    }

    # Published coefficients, external scaling (default apples-to-apples).
    # Scaling column documents which normalization was used:
    #   "external" = scale within the evaluation cohort itself (like-for-like)
    #   "train"    = scale using frozen train-cohort center/sd (deployment scenario,
    #                only defined for TNBC_19 which is trained in this study)
    if (!is.null(sig$betas) && length(avail) >= 2) {
      avail_with_beta <- intersect(avail, names(sig$betas))
      if (length(avail_with_beta) >= 2) {
        m <- scale(co$expr[, avail_with_beta, drop = FALSE])
        risk <- as.numeric(m %*% sig$betas[avail_with_beta])
        r <- eval_risk(risk, co$os_days, co$os_event, sig_name, orient = FALSE)
        r$Method <- "Coefs"; r$Scaling <- "external"; r$Cohort <- co_name
        r$N_available <- length(avail_with_beta)
        r$N_total <- length(sig$genes)
        all_rows <- c(all_rows, list(r))
      }
    }

    # Published scoring algorithm (SIGNATURE_PUBLISHED_ALGORITHM), external
    # scaling. The published direction is kept (orient = FALSE), as for Coefs.
    alg <- SIGNATURE_PUBLISHED_ALGORITHM[[sig_name]]
    if (!is.null(alg)) {
      stopifnot(alg$score == "MeanZ")
      risk <- alg$direction * score_meanz(co$expr, sig$genes)
      r <- eval_risk(risk, co$os_days, co$os_event, sig_name, orient = FALSE)
      r$Method <- "Published"; r$Scaling <- "external"; r$Cohort <- co_name
      r$N_available <- length(avail)
      r$N_total <- length(sig$genes)
      all_rows <- c(all_rows, list(r))
    }
  }
}

# ---- TNBC_19, deployment scaling -------------------------------------------
# TNBC_19 with the frozen training centre and SD, genes only (deployment
# scaling). validation_summary.tsv (pipeline.R) adds the Age term on SCAN-B
# (section 5) and z-scores TCGA and METABRIC within each cohort (section 6),
# so its C-indices differ from these rows. The external-scale rows above are
# the like-for-like cross-signature evaluation.
cat("\n--- TNBC_19 deployment scaling (training centre and SD,",
    "genes only) ---\n")
lasso_sym <- lasso_signature$SYMBOL
lasso_ver <- lasso_signature$gene_versioned
# train_scaling$center is keyed by Ensembl-versioned IDs (same as gene_versioned)
train_ctr <- train_scaling$center
train_sd  <- train_scaling$scale
stopifnot(all(lasso_ver %in% names(train_ctr)))
train_ctr <- train_ctr[lasso_ver]
train_sd  <- train_sd[lasso_ver]
names(train_ctr) <- lasso_sym
names(train_sd)  <- lasso_sym

# Genes only, without Age: this script does not load age for TCGA and
# METABRIC, so every cohort gets the train-scaled gene score.
for (co_name in names(cohorts)) {
  co <- cohorts[[co_name]]
  avail <- intersect(lasso_sym, colnames(co$expr))
  avail <- intersect(avail, names(train_ctr))
  if (length(avail) < 2) next
  # Train-scale: subtract train mean, divide by train sd (per-gene, frozen).
  m <- co$expr[, avail, drop = FALSE]
  m <- sweep(m, 2, train_ctr[avail], FUN = "-")
  m <- sweep(m, 2, train_sd[avail],  FUN = "/")
  risk <- as.numeric(m %*% gene_betas[avail])
  r <- eval_risk(risk, co$os_days, co$os_event, "TNBC_19", orient = FALSE)
  r$Method <- "Coefs"; r$Scaling <- "train"; r$Cohort <- co_name
  r$N_available <- length(avail); r$N_total <- length(lasso_sym)
  all_rows <- c(all_rows, list(r))
  cat(sprintf("  %-12s  n_available=%2d  C=%.3f [%.3f-%.3f]\n",
              co_name, length(avail), r$C, r$CI_lo, r$CI_up))
}

bench <- do.call(rbind, all_rows)
# Cohort name -> training label token(s) for the Fair column (TRUE when the
# comparison is independent, that is, the signature was not trained on the
# cohort). Each token is a regular expression matched with grepl() against
# the Trained_on label of the signature.
cohort_tokens <- list(
  "SCAN-B_test" = c("SCAN-B_test", "SCAN-B$"),   # held-out test, not SCAN-B_train
  "TCGA"        = "TCGA",
  "METABRIC"    = "METABRIC"
)
bench$Trained_on <- unlist(sig_trained_on[bench$Signature])
bench$Fair <- mapply(function(sig, co) {
  trained <- sig_trained_on[[sig]]
  toks <- cohort_tokens[[co]]
  # FALSE when any token matches the Trained_on label
  !any(sapply(toks, function(t) grepl(t, trained)))
}, bench$Signature, bench$Cohort)

bench <- bench[, c("Cohort", "Signature", "Trained_on", "Fair",
                   "Method", "Scaling",
                   "N_available", "N_total", "C", "CI_lo", "CI_up", "p",
                   "CI_lo_unrounded", "CI_up_unrounded")]
bench <- bench[order(bench$Cohort, bench$Signature, bench$Method,
                     bench$Scaling), ]

cat("\n=== Benchmark table ===\n")
print(bench, row.names = FALSE)

# --- Save -------------------------------------------------------------------

saveRDS(bench, file.path(RESULTS_DIR, "benchmark_fair.rds"))
write.table(bench, file.path(RESULTS_DIR, "benchmark_fair.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
