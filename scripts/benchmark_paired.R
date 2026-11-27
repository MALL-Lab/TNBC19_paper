#!/usr/bin/env Rscript
# ==============================================================================
# Paired benchmark: TNBC-19 vs PAM50 / OncotypeDX, plus the real PAM50 ROR
# Marginal C-index CIs do not test a difference between two scores measured
# on the same patients, so the comparison with PAM50 and OncotypeDX is paired.
#
#   (1) Rebuilds the exact per-patient scores behind Figure 1B and
#       results/benchmark_fair.tsv: TNBC_19 (Coefs, external scaling), PAM50
#       (PC1, external) and OncotypeDX (PC1, external) in SCAN-B test, TCGA
#       and METABRIC. Loading and scoring code is copied from benchmark_fair.R.
#       QC: the 9 C-indices must match benchmark_fair.tsv to 3 decimals.
#   (2) Paired patient bootstrap of Delta C = C(TNBC-19) - C(competitor).
#       eval_risk() orients the PC1 scores by the sign of their Cox coefficient
#       in the full evaluation cohort (TNBC_19 Coefs keep the published
#       direction). That orientation is kept fixed inside the
#       bootstrap (no per-resample re-orientation), and the resampled C is
#       the directional C of the oriented score. Sensitivity rows orient the
#       comparator so that its full-cohort C is >= 0.5 (favours the comparator).
#   (3) Real PAM50 risk-of-recurrence score shipped with SCAN-B (NCN.ROR.asT0,
#       nearest-centroid PAM50) in SCAN-B test: directional C, HR per 1-SD
#       and paired Delta C against TNBC-19 on the same patients.
#
# PAM50 and OncotypeDX in (1) and (2) are gene-list proxies (PC1 of the gene
# set), not the clinical algorithms. Only (3) uses a published PAM50 output.
#
# Outputs: results/benchmark_paired_deltaC.tsv, results/pam50_ror_scanb_test.tsv
# ==============================================================================

library(survival)
library(SummarizedExperiment)
library(dplyr, warn.conflicts = FALSE)

source(file.path(here::here(), "scripts",
                 "_config.R"))
source(file.path(SCRIPTS_DIR, "signatures.R"))

N_BOOT <- N_BOOT_MIN

# --- Load data (copied from benchmark_fair.R) --------------------------------

counts_test     <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_test   <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
metadata_train  <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

# Expression rows and metadata rows are paired by position downstream
stopifnot(identical(sub("\\..*", "", rownames(counts_test)),
                    as.character(metadata_test$Sample)))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

# --- Evaluation helpers (eval_risk and score_pc1 verbatim) ------------------

eval_risk <- function(risk, surv_time, surv_event, label, orient = TRUE) {
  surv <- Surv(surv_time, surv_event)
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
  data.frame(Signature = label,
             C = round(conc$concordance, 3),
             CI_lo = round(conc$concordance - 1.96 * sqrt(conc$var), 3),
             CI_up = round(conc$concordance + 1.96 * sqrt(conc$var), 3),
             p = lr_p)
}

score_pc1 <- function(expr, genes) {
  avail <- intersect(genes, colnames(expr))
  if (length(avail) < 2) return(NULL)
  m <- expr[, avail, drop = FALSE]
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

# Orientation applied by eval_risk(): -1 when the Cox coefficient of the raw
# score in the full evaluation cohort is negative, +1 otherwise
eval_risk_sign <- function(risk, surv_time, surv_event) {
  b <- coef(coxph(Surv(surv_time, surv_event) ~ risk))[1]
  if (!is.na(b) && b < 0) -1 else 1
}

# Directional Harrell C (higher score = higher risk), with its variance
c_dir <- function(time, event, score) {
  survival::concordancefit(Surv(time, event), score, reverse = TRUE)
}

# Paired bootstrap of C(a) - C(b) on fixed, already oriented scores.
# idx is an n x B matrix of resampled row indices shared by both scores.
paired_boot <- function(time, event, score_a, score_b, idx) {
  d <- apply(idx, 2, function(i) {
    c_dir(time[i], event[i], score_a[i])$concordance -
      c_dir(time[i], event[i], score_b[i])$concordance
  })
  list(d = d,
       ci = unname(quantile(d, c(0.025, 0.975))),
       p = min(1, 2 * min(mean(d <= 0), mean(d >= 0))))
}

# --- Prepare 3 cohorts (copied from benchmark_fair.R) ------------------------

cat("=== Preparing cohorts ===\n")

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

sigs <- list(
  TNBC_19    = list(genes = lasso_signature$SYMBOL, betas = gene_betas),
  PAM50      = list(genes = PAM50,                  betas = NULL),
  OncotypeDX = list(genes = ONCOTYPEDX,             betas = NULL)
)

cohorts <- list(
  "SCAN-B_test" = list(expr = scanb_expr,
    os_days = metadata_test$OS_days, os_event = metadata_test$OS_event),
  "TCGA"        = list(expr = tcga_expr,
    os_days = cd$OS_days, os_event = cd$OS_event),
  "METABRIC"    = list(expr = metabric_expr,
    os_days = met_tnbc$OS_days, os_event = met_tnbc$OS_event)
)

# Frozen train center and sd, only for the sign diagnostic of the train-scaled
# TNBC_19 row (copied from benchmark_fair.R)
train_ctr <- train_scaling$center[lasso_signature$gene_versioned]
train_sd  <- train_scaling$scale[lasso_signature$gene_versioned]
names(train_ctr) <- lasso_signature$SYMBOL
names(train_sd)  <- lasso_signature$SYMBOL

# --- Per-patient scores of the Figure 1B rows -------------------------------

score_tnbc19_coefs <- function(expr) {
  sig <- sigs$TNBC_19
  avail <- intersect(sig$genes, colnames(expr))
  avail_with_beta <- intersect(avail, names(sig$betas))
  m <- scale(expr[, avail_with_beta, drop = FALSE])
  list(score = as.numeric(m %*% sig$betas[avail_with_beta]),
       n_genes = length(avail_with_beta))
}

scores <- list()
for (co_name in names(cohorts)) {
  co <- cohorts[[co_name]]
  tn <- score_tnbc19_coefs(co$expr)
  scores[[co_name]] <- list(
    TNBC_19    = list(raw = tn$score, method = "Coefs", n_genes = tn$n_genes),
    PAM50      = list(raw = score_pc1(co$expr, PAM50), method = "PC1",
                      n_genes = length(intersect(PAM50, colnames(co$expr)))),
    OncotypeDX = list(raw = score_pc1(co$expr, ONCOTYPEDX), method = "PC1",
                      n_genes = length(intersect(ONCOTYPEDX, colnames(co$expr)))))
}

# --- QC: reproduce the 9 benchmark_fair.tsv rows -----------------------------

cat("\n=== QC against results/benchmark_fair.tsv ===\n")
bench <- read.delim(file.path(RESULTS_DIR, "benchmark_fair.tsv"),
                    stringsAsFactors = FALSE)
qc_rows <- list()
for (co_name in names(cohorts)) {
  co <- cohorts[[co_name]]
  for (sig_name in names(sigs)) {
    s <- scores[[co_name]][[sig_name]]
    # Published coefficients fix the direction (no post hoc orientation)
    is_coefs <- s$method == "Coefs"
    r <- eval_risk(s$raw, co$os_days, co$os_event, sig_name,
                   orient = !is_coefs)
    ref <- bench[bench$Cohort == co_name & bench$Signature == sig_name &
                 bench$Method == s$method & bench$Scaling == "external", ]
    stopifnot(nrow(ref) == 1)
    sgn <- if (is_coefs) 1 else eval_risk_sign(s$raw, co$os_days, co$os_event)
    scores[[co_name]][[sig_name]]$sign <- sgn
    scores[[co_name]][[sig_name]]$oriented <- sgn * s$raw
    c_or <- c_dir(co$os_days, co$os_event, sgn * s$raw)$concordance
    qc_rows[[length(qc_rows) + 1]] <- data.frame(
      Cohort = co_name, Signature = sig_name, Method = s$method,
      N_available = s$n_genes, N_available_tsv = ref$N_available,
      C_tsv = ref$C, CI_lo_tsv = ref$CI_lo, CI_up_tsv = ref$CI_up,
      C_rebuilt = r$C, CI_lo_rebuilt = r$CI_lo, CI_up_rebuilt = r$CI_up,
      Sign = sgn, C_dir_oriented = round(c_or, 6))
    # The bootstrap statistic must equal the point estimate definition
    stopifnot(abs(round(c_or, 3) - r$C) < 1e-9)
  }
}
qc <- do.call(rbind, qc_rows)
print(qc, row.names = FALSE)
qc_ok <- all(qc$C_rebuilt == qc$C_tsv) && all(qc$CI_lo_rebuilt == qc$CI_lo_tsv) &&
  all(qc$CI_up_rebuilt == qc$CI_up_tsv) && all(qc$N_available == qc$N_available_tsv)
if (!qc_ok) stop("QC failed: rebuilt scores do not reproduce benchmark_fair.tsv")
cat("QC passed: 9/9 rows reproduce C, CI and N_available to 3 decimals\n")

# --- Sign diagnostic of eval_risk() for every method -------------------------
# Raw Cox coefficient of each score as computed, whether eval_risk() flips it,
# and the directional C of the unflipped score.

cat("\n=== eval_risk() sign diagnostic (log only) ===\n")
diag_rows <- list()
add_diag <- function(co_name, sig_name, method, scaling, raw, co) {
  b <- unname(coef(coxph(Surv(co$os_days, co$os_event) ~ raw))[1])
  data.frame(Cohort = co_name, Signature = sig_name, Method = method,
             Scaling = scaling, Cox_coef_raw = round(b, 4),
             Flipped = !is.na(b) && b < 0,
             C_dir_raw = round(c_dir(co$os_days, co$os_event, raw)$concordance, 3))
}
for (co_name in names(cohorts)) {
  co <- cohorts[[co_name]]
  for (sig_name in names(sigs)) {
    sg <- sigs[[sig_name]]
    if (sig_name == "TNBC_19") {
      diag_rows[[length(diag_rows) + 1]] <- add_diag(co_name, sig_name,
        "Coefs", "external", scores[[co_name]]$TNBC_19$raw, co)
      av <- intersect(intersect(sg$genes, colnames(co$expr)), names(train_ctr))
      m <- sweep(co$expr[, av, drop = FALSE], 2, train_ctr[av], FUN = "-")
      m <- sweep(m, 2, train_sd[av], FUN = "/")
      diag_rows[[length(diag_rows) + 1]] <- add_diag(co_name, sig_name,
        "Coefs", "train", as.numeric(m %*% gene_betas[av]), co)
    }
    diag_rows[[length(diag_rows) + 1]] <- add_diag(co_name, sig_name,
      "PC1", "external", score_pc1(co$expr, sg$genes), co)
    diag_rows[[length(diag_rows) + 1]] <- add_diag(co_name, sig_name,
      "MeanZ", "external", score_meanz(co$expr, sg$genes), co)
  }
}
print(do.call(rbind, diag_rows), row.names = FALSE)

# --- Paired bootstrap Delta C ------------------------------------------------

cat(sprintf("\n=== Paired bootstrap Delta C (B = %d, seed = %d) ===\n",
            N_BOOT, SEED))
delta_rows <- list()
for (co_name in names(cohorts)) {
  co <- cohorts[[co_name]]
  n <- length(co$os_days)
  # One resample matrix per cohort, shared by both comparators
  set.seed(SEED)
  idx <- replicate(N_BOOT, sample.int(n, n, replace = TRUE))
  tn <- scores[[co_name]]$TNBC_19
  c_tn <- c_dir(co$os_days, co$os_event, tn$oriented)$concordance
  for (comp in c("PAM50", "OncotypeDX")) {
    cp <- scores[[co_name]][[comp]]
    # Primary: the eval_risk() orientation (sign of the full-cohort Cox
    # coefficient), as in Figure 1B. Sensitivity: the comparator orientation
    # that gives it C >= 0.5 in the full cohort. The two differ only when
    # the Cox coefficient and the C-index of the comparator disagree in sign.
    c_raw <- c_dir(co$os_days, co$os_event, cp$raw)$concordance
    orient <- c(eval_risk_cox_sign = cp$sign,
                comparator_max_C   = if (c_raw >= 0.5) 1 else -1)
    for (o in names(orient)) {
      cp_score <- orient[[o]] * cp$raw
      c_cp <- c_dir(co$os_days, co$os_event, cp_score)$concordance
      bt <- paired_boot(co$os_days, co$os_event, tn$oriented, cp_score, idx)
      delta_rows[[length(delta_rows) + 1]] <- data.frame(
        Cohort = co_name, Comparator = comp, Comparator_method = cp$method,
        Scaling = "external", Orientation = o,
        N = n, Events = sum(co$os_event),
        N_genes_TNBC19 = tn$n_genes, N_genes_comparator = cp$n_genes,
        Sign_TNBC19 = tn$sign, Sign_comparator = orient[[o]],
        C_TNBC19 = round(c_tn, 3), C_comparator = round(c_cp, 3),
        Delta_C = round(c_tn - c_cp, 3),
        Delta_CI_lo = round(bt$ci[1], 3), Delta_CI_up = round(bt$ci[2], 3),
        Boot_SE = round(sd(bt$d), 3), p_boot = round(bt$p, 3), B = N_BOOT)
    }
  }
}
delta_tbl <- do.call(rbind, delta_rows)
delta_tbl <- delta_tbl[order(delta_tbl$Orientation != "eval_risk_cox_sign"), ]
print(delta_tbl, row.names = FALSE)
write.table(delta_tbl, file.path(RESULTS_DIR, "benchmark_paired_deltaC.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --- Real PAM50 ROR in SCAN-B test -------------------------------------------
# NCN.ROR.asT0 is the SCAN-B nearest-centroid PAM50 ROR with the tumour size
# term set to T0. NCN.ROR.asT1 sets it to T1 and is rank-identical, so the C
# is the same. A size-matched variant (asT1 when T.size == 1, asT0 when
# T.size == 0) is reported as a secondary row on patients with known size.

cat("\n=== Real PAM50 ROR (SCAN-B test) ===\n")
ror_col <- "NCN.ROR.asT0"
stopifnot(ror_col %in% names(metadata_test))
cat(sprintf("  %s available: SCAN-B test %d/%d, SCAN-B train %d/%d\n", ror_col,
            sum(!is.na(metadata_test[[ror_col]])), nrow(metadata_test),
            sum(!is.na(metadata_train[[ror_col]])), nrow(metadata_train)))
cat(sprintf("  Spearman(NCN.ROR.asT0, NCN.ROR.asT1) in SCAN-B test = %.4f\n",
            cor(metadata_test$NCN.ROR.asT0, metadata_test$NCN.ROR.asT1,
                method = "spearman", use = "complete.obs")))

tn_scanb <- scores[["SCAN-B_test"]]$TNBC_19
ror_variants <- list(
  "NCN.ROR.asT0" = metadata_test$NCN.ROR.asT0,
  "NCN.ROR size-matched (asT0 if T.size 0, asT1 if T.size 1)" =
    ifelse(metadata_test$T.size == 1, metadata_test$NCN.ROR.asT1,
           ifelse(metadata_test$T.size == 0, metadata_test$NCN.ROR.asT0,
                  NA_real_))
)

ror_rows <- list()
for (rv in names(ror_variants)) {
  ror <- ror_variants[[rv]]
  ok <- !is.na(ror) & !is.na(tn_scanb$oriented) &
    !is.na(metadata_test$OS_days) & !is.na(metadata_test$OS_event)
  tt <- metadata_test$OS_days[ok]
  ee <- metadata_test$OS_event[ok]
  x_ror <- ror[ok]
  x_tn  <- tn_scanb$oriented[ok]
  cr <- c_dir(tt, ee, x_ror)
  ct <- c_dir(tt, ee, x_tn)
  fit <- coxph(Surv(tt, ee) ~ I(x_ror / sd(x_ror)))
  s <- summary(fit)
  set.seed(SEED)
  idx <- replicate(N_BOOT, sample.int(sum(ok), sum(ok), replace = TRUE))
  bt <- paired_boot(tt, ee, x_tn, x_ror, idx)
  ror_rows[[length(ror_rows) + 1]] <- data.frame(
    Cohort = "SCAN-B_test", Score = rv, N = sum(ok), Events = sum(ee),
    SD_score = round(sd(x_ror), 3),
    C_ROR = round(cr$concordance, 3),
    C_ROR_CI_lo = round(cr$concordance - 1.96 * sqrt(cr$var), 3),
    C_ROR_CI_up = round(cr$concordance + 1.96 * sqrt(cr$var), 3),
    HR_per_SD = round(s$conf.int[1, "exp(coef)"], 3),
    HR_CI_lo = round(s$conf.int[1, "lower .95"], 3),
    HR_CI_up = round(s$conf.int[1, "upper .95"], 3),
    Wald_p = signif(s$coefficients[1, "Pr(>|z|)"], 3),
    C_TNBC19_same_patients = round(ct$concordance, 3),
    C_TNBC19_CI_lo = round(ct$concordance - 1.96 * sqrt(ct$var), 3),
    C_TNBC19_CI_up = round(ct$concordance + 1.96 * sqrt(ct$var), 3),
    Delta_C_TNBC19_minus_ROR = round(ct$concordance - cr$concordance, 3),
    Delta_CI_lo = round(bt$ci[1], 3), Delta_CI_up = round(bt$ci[2], 3),
    Boot_SE = round(sd(bt$d), 3), p_boot = round(bt$p, 3), B = N_BOOT)
}
ror_tbl <- do.call(rbind, ror_rows)
print(ror_tbl, row.names = FALSE)
write.table(ror_tbl, file.path(RESULTS_DIR, "pam50_ror_scanb_test.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
