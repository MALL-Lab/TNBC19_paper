#!/usr/bin/env Rscript
# ==============================================================================
# Head-to-head: TNBC-19 vs the Conte 2024 B-cell immune signature (IGG)
#
# Conte B et al. eBioMedicine 2024;102:105043 (CONTE2024_IGG in signatures.R),
# the 14-gene IGG module of HER2DX. Primary IGG score = its published
# algorithm (SIGNATURE_PUBLISHED_ALGORITHM): mean of the within-cohort z-scores
# of the available genes, higher = better prognosis, so the risk score is minus
# the mean z, with no post hoc orientation (as for published coefficients).
# The PC1 score, oriented post hoc by eval_risk() like the other gene-list
# competitors, is reported for transparency.
#
# Cohorts:
#   - SCAN-B test, TCGA, METABRIC (OS). Loading and TNBC-19 scoring copied from
#     benchmark_paired.R (Coefs, external scaling, METABRIC with the 18
#     signature genes of its full profile, HNRNPH2 absent).
#   - FUSCC (RFS). Loading and TNBC-19 scoring as in fuscc_validation.R.
#   - Wang 2024 (OS). log2(CPM + 1) and TNBC-19 scoring as in
#     wang_validation.R.
#   FUSCC and Wang are skipped when their data are not present.
#
# Per cohort: genes mappable, directional Harrell C of both scores, HR per 1-SD
# of the IGG risk score, paired patient bootstrap of
# Delta C = C(TNBC-19) - C(IGG) (B = N_BOOT_MIN, seed SEED, one resample matrix
# per cohort as in benchmark_paired.R), Spearman rho between the TNBC-19 risk
# score and the IGG score as published (higher = better prognosis, so a
# negative rho means the two scores agree), and a bivariable Cox model of both
# risk scores per 1-SD with the two likelihood-ratio tests.
#
# QC: TNBC-19 and IGG (Published, PC1) C-indices must reproduce
# benchmark_fair.tsv, and TNBC-19 must reproduce validation_fuscc.tsv,
# wang_validation.tsv and the per-patient caches fuscc_risk_scores.rds and
# wang_risk_scores.rds when present.
#
# Data policy: Wang per-patient values stay in memory, the output holds
# aggregate statistics only.
#
# Output: results/benchmark_conte_igg.tsv
# ==============================================================================

library(survival)
library(SummarizedExperiment)
library(dplyr, warn.conflicts = FALSE)
library(readxl)

source(file.path(here::here(), "scripts",
                 "_config.R"))
source(file.path(SCRIPTS_DIR, "signatures.R"))

N_BOOT  <- N_BOOT_MIN
IGG     <- CONTE2024_IGG
IGG_ALG <- SIGNATURE_PUBLISHED_ALGORITHM[["Conte2024_IGG"]]
stopifnot(IGG_ALG$score == "MeanZ")

# --- Load data (copied from benchmark_paired.R) ------------------------------

counts_test     <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_test   <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))

# Expression rows and metadata rows are paired by position downstream
stopifnot(identical(sub("\\..*", "", rownames(counts_test)),
                    as.character(metadata_test$Sample)))

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

# --- Evaluation helpers (verbatim from benchmark_paired.R) -------------------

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

# TNBC-19 Coefs score with external scaling (verbatim from benchmark_paired.R)
score_tnbc19_coefs <- function(expr) {
  avail <- intersect(lasso_signature$SYMBOL, colnames(expr))
  avail_with_beta <- intersect(avail, names(gene_betas))
  m <- scale(expr[, avail_with_beta, drop = FALSE])
  list(score = as.numeric(m %*% gene_betas[avail_with_beta]),
       n_genes = length(avail_with_beta))
}

# --- SCAN-B test, TCGA, METABRIC (copied from benchmark_paired.R) ------------

log_step("=== TNBC-19 vs Conte 2024 IGG: preparing cohorts ===")

library(org.Hs.eg.db)
scanb_ens <- sub("\\..*", "", colnames(counts_test))
scanb_map <- AnnotationDbi::select(org.Hs.eg.db,
  keys = scanb_ens, columns = c("ENSEMBL", "SYMBOL"), keytype = "ENSEMBL")
scanb_map <- scanb_map[!duplicated(scanb_map$ENSEMBL), ]
scanb_sym <- scanb_map$SYMBOL[match(scanb_ens, scanb_map$ENSEMBL)]
keep_sc <- !is.na(scanb_sym) & !duplicated(scanb_sym)
scanb_expr <- as.matrix(counts_test[, keep_sc])
colnames(scanb_expr) <- scanb_sym[keep_sc]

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
rm(se, fpkm); invisible(gc())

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

cohorts <- list(
  "SCAN-B_test" = list(expr = scanb_expr, endpoint = "OS",
    time = metadata_test$OS_days, event = metadata_test$OS_event),
  "TCGA"        = list(expr = tcga_expr, endpoint = "OS",
    time = cd$OS_days, event = cd$OS_event),
  "METABRIC"    = list(expr = metabric_expr, endpoint = "OS",
    time = met_tnbc$OS_days, event = met_tnbc$OS_event))
for (co_name in names(cohorts)) {
  cohorts[[co_name]]$tn <- score_tnbc19_coefs(cohorts[[co_name]]$expr)
}

# --- FUSCC, RFS (loading and TNBC-19 scoring as in fuscc_validation.R) -------

fuscc_path <- file.path(DATA_DIR, "FUSCC-TNBC",
                        "FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv")
if (file.exists(fuscc_path)) {
  # Header quirk: "gene_symbol " glued to the first sample name
  hdr <- strsplit(readLines(fuscc_path, n = 1), "\t")[[1]]
  hdr[1] <- sub("^gene_symbol ", "", hdr[1])
  ffpkm <- read.table(fuscc_path, header = FALSE, sep = "\t", skip = 1,
                      stringsAsFactors = FALSE, check.names = FALSE,
                      row.names = 1, quote = "")
  colnames(ffpkm) <- hdr[-1]
  clin_raw <- read_excel(file.path(DATA_DIR, "FUSCC-TNBC", "mmc2.xlsx"),
                         sheet = 1, col_names = FALSE, skip = 1)
  fclin <- as.data.frame(clin_raw[-1, ])
  names(fclin) <- make.names(as.character(unlist(clin_raw[1, ])))
  fclin$Project_ID    <- as.character(fclin$Project_ID)
  fclin$RNA_Seqencing <- as.character(fclin$RNA_Seqencing)
  fclin$RFS_Status    <- suppressWarnings(as.integer(fclin$RFS_Status))
  fclin$RFS_time_Days <- suppressWarnings(as.numeric(fclin$RFS_time_Days))
  fclin <- fclin[fclin$RNA_Seqencing == "YES" & !is.na(fclin$RFS_Status) &
                 !is.na(fclin$RFS_time_Days) & fclin$RFS_time_Days > 0, ]
  fcommon <- intersect(fclin$Project_ID, colnames(ffpkm))
  fclin <- fclin[match(fcommon, fclin$Project_ID), ]
  fgenes <- union(intersect(lasso_signature$SYMBOL, rownames(ffpkm)),
                  intersect(IGG, rownames(ffpkm)))
  fus_expr <- log2(t(as.matrix(ffpkm[fgenes, fcommon, drop = FALSE])) + 1)
  rm(ffpkm); invisible(gc())
  # TNBC-19: log2(FPKM + 1), z within FUSCC, constant genes dropped, betas
  fz <- scale(fus_expr[, intersect(lasso_signature$SYMBOL, colnames(fus_expr)),
                       drop = FALSE])
  f_sd <- apply(fz, 2, sd, na.rm = TRUE)
  fz <- fz[, !is.na(f_sd) & f_sd > 0, drop = FALSE]
  fb <- gene_betas[intersect(colnames(fz), names(gene_betas))]
  fus_tn <- as.numeric(fz[, names(fb)] %*% fb)
  fcache_path <- file.path(RESULTS_DIR, "fuscc_risk_scores.rds")
  if (file.exists(fcache_path)) {
    fcache <- readRDS(fcache_path)
    stopifnot(identical(fcache$Project_ID, fclin$Project_ID),
              isTRUE(all.equal(fcache$RFS_time_Days, fclin$RFS_time_Days)),
              identical(as.integer(fcache$RFS_Status), fclin$RFS_Status),
              isTRUE(all.equal(fcache$risk_score, fus_tn, tolerance = 1e-10)))
    log_step("FUSCC TNBC-19 score equals fuscc_risk_scores.rds")
  }
  cohorts[["FUSCC"]] <- list(expr = fus_expr, endpoint = "RFS",
    time = fclin$RFS_time_Days, event = fclin$RFS_Status,
    tn = list(score = fus_tn, n_genes = length(fb)))
} else {
  log_step("FUSCC data not present, skipping")
}

# --- Wang 2024, OS (preprocessing and TNBC-19 scoring as in wang_validation.R)

wang_dir <- file.path(DATA_DIR, "Wang2024")
if (file.exists(file.path(wang_dir, "bulk_count.RDS"))) {
  bulk <- readRDS(file.path(wang_dir, "bulk_count.RDS"))
  wcl  <- readRDS(file.path(wang_dir, "Clinical", "Clinical.RDS"))
  wcl$ST_TNBC_ID <- as.character(wcl$ST_TNBC_ID)
  wcl <- wcl[!is.na(wcl$OS[, 1]) & !is.na(wcl$OS[, 2]), ]
  w_ids <- wcl$ST_TNBC_ID
  # Clinical.RDS stores days / 365
  w_days  <- round(wcl$OS[, 1] * 365)
  w_event <- as.integer(wcl$OS[, 2])
  # log2(CPM + 1), library size = sum over all rows of each sample
  w_lib <- colSums(bulk)
  w_lc  <- log2(t(t(bulk) / w_lib) * 1e6 + 1)
  wgenes <- union(intersect(names(gene_betas), rownames(w_lc)),
                  intersect(IGG, rownames(w_lc)))
  w_expr <- t(w_lc[wgenes, w_ids, drop = FALSE])
  assert_scale(w_expr, "log2")
  rm(bulk, w_lc); invisible(gc())
  # TNBC-19: within-cohort z, constant genes dropped, frozen betas
  wz <- scale(w_expr[, intersect(names(gene_betas), colnames(w_expr)),
                     drop = FALSE])
  w_sd <- apply(wz, 2, sd, na.rm = TRUE)
  wz <- wz[, !is.na(w_sd) & w_sd > 0, drop = FALSE]
  wang_tn <- as.numeric(wz %*% gene_betas[colnames(wz)])
  wcache_path <- file.path(RESULTS_DIR, "wang_risk_scores.rds")
  if (file.exists(wcache_path)) {
    wcache <- readRDS(wcache_path)
    stopifnot(identical(wcache$ST_TNBC_ID, w_ids),
              isTRUE(all.equal(wcache$OS_days, w_days)),
              identical(as.integer(wcache$OS_event), w_event),
              isTRUE(all.equal(wcache$risk_score, wang_tn, tolerance = 1e-10)))
    log_step("Wang TNBC-19 score equals wang_risk_scores.rds")
  }
  cohorts[["Wang"]] <- list(expr = w_expr, endpoint = "OS",
    time = w_days, event = w_event,
    tn = list(score = wang_tn, n_genes = ncol(wz)))
} else {
  log_step("Wang 2024 data not present, skipping")
}

# --- Per-cohort comparison ---------------------------------------------------

prev_eval <- SIGNATURE_PREVIOUSLY_EVALUATED_IN[["Conte2024_IGG"]]
rows  <- list()
fair_check <- list()
for (co_name in names(cohorts)) {
  co <- cohorts[[co_name]]
  n  <- length(co$time)
  stopifnot(nrow(co$expr) == n, length(co$tn$score) == n)
  sv <- Surv(co$time, co$event)
  avail <- intersect(IGG, colnames(co$expr))
  tn <- co$tn$score
  # IGG as published (higher = better prognosis) and as a risk score
  igg      <- score_meanz(co$expr, IGG)
  igg_risk <- IGG_ALG$direction * igg

  r_tn  <- eval_risk(tn, co$time, co$event, "TNBC_19", orient = FALSE)
  r_igg <- eval_risk(igg_risk, co$time, co$event, "Conte2024_IGG",
                     orient = FALSE)
  r_pc1 <- eval_risk(score_pc1(co$expr, IGG), co$time, co$event,
                     "Conte2024_IGG", orient = TRUE)
  fair_check[[co_name]] <- list(TNBC_19 = r_tn, Published = r_igg,
                                PC1 = r_pc1, n_tn = co$tn$n_genes,
                                n_igg = length(avail),
                                c_tn = c_dir(co$time, co$event, tn)$concordance)

  s_igg <- summary(coxph(sv ~ I(igg_risk / sd(igg_risk))))

  # Paired bootstrap, one resample matrix per cohort (benchmark_paired.R)
  set.seed(SEED)
  idx <- replicate(N_BOOT, sample.int(n, n, replace = TRUE))
  c_tn  <- c_dir(co$time, co$event, tn)$concordance
  c_igg <- c_dir(co$time, co$event, igg_risk)$concordance
  bt <- paired_boot(co$time, co$event, tn, igg_risk, idx)

  # Bivariable Cox, both risk scores per 1-SD, and the two LRTs
  tn_sd  <- tn / sd(tn)
  igg_sd <- igg_risk / sd(igg_risk)
  f_tn   <- coxph(sv ~ tn_sd)
  f_igg  <- coxph(sv ~ igg_sd)
  f_both <- coxph(sv ~ tn_sd + igg_sd)
  ci_b   <- summary(f_both)$conf.int
  lrt_tn  <- 2 * (f_both$loglik[2] - f_igg$loglik[2])
  lrt_igg <- 2 * (f_both$loglik[2] - f_tn$loglik[2])

  rows[[co_name]] <- data.frame(
    Cohort = co_name, Endpoint = co$endpoint, N = n, Events = sum(co$event),
    Genes_TNBC19 = co$tn$n_genes, Genes_IGG = length(avail),
    Genes_IGG_total = length(IGG),
    IGG_genes_missing = paste(setdiff(IGG, avail), collapse = ","),
    Previously_evaluated_Conte2024 = sub("_test$", "", co_name) %in% prev_eval,
    C_TNBC19 = r_tn$C, C_TNBC19_lo = r_tn$CI_lo, C_TNBC19_hi = r_tn$CI_up,
    C_IGG = r_igg$C, C_IGG_lo = r_igg$CI_lo, C_IGG_hi = r_igg$CI_up,
    C_IGG_PC1 = r_pc1$C, C_IGG_PC1_lo = r_pc1$CI_lo, C_IGG_PC1_hi = r_pc1$CI_up,
    HR_IGG_per_SD = round(s_igg$conf.int[1, "exp(coef)"], 4),
    HR_IGG_lo = round(s_igg$conf.int[1, "lower .95"], 4),
    HR_IGG_hi = round(s_igg$conf.int[1, "upper .95"], 4),
    HR_IGG_p = signif(s_igg$coefficients[1, "Pr(>|z|)"], 3),
    Delta_C = round(c_tn - c_igg, 3),
    Delta_CI_lo = round(bt$ci[1], 3), Delta_CI_up = round(bt$ci[2], 3),
    Boot_SE = round(sd(bt$d), 3), p_boot = round(bt$p, 3),
    B = N_BOOT, Seed = SEED,
    Rho_TNBC19_vs_IGG = round(cor(tn, igg, method = "spearman"), 3),
    Biv_HR_TNBC19 = round(ci_b["tn_sd", 1], 4),
    Biv_HR_TNBC19_lo = round(ci_b["tn_sd", 3], 4),
    Biv_HR_TNBC19_hi = round(ci_b["tn_sd", 4], 4),
    Biv_HR_IGG = round(ci_b["igg_sd", 1], 4),
    Biv_HR_IGG_lo = round(ci_b["igg_sd", 3], 4),
    Biv_HR_IGG_hi = round(ci_b["igg_sd", 4], 4),
    LRT_TNBC19_added_chisq = round(lrt_tn, 3),
    LRT_TNBC19_added_p = signif(1 - pchisq(lrt_tn, 1), 3),
    LRT_IGG_added_chisq = round(lrt_igg, 3),
    LRT_IGG_added_p = signif(1 - pchisq(lrt_igg, 1), 3),
    stringsAsFactors = FALSE)
}
res <- do.call(rbind, rows)
rownames(res) <- NULL

# --- QC ----------------------------------------------------------------------

log_step("QC against benchmark_fair.tsv, validation_fuscc.tsv, wang_validation.tsv")
bench <- read.delim(file.path(RESULTS_DIR, "benchmark_fair.tsv"),
                    stringsAsFactors = FALSE)
for (co_name in intersect(c("SCAN-B_test", "TCGA", "METABRIC"), names(cohorts))) {
  fc <- fair_check[[co_name]]
  for (k in list(c("TNBC_19", "Coefs", "TNBC_19"),
                 c("Conte2024_IGG", "Published", "Published"),
                 c("Conte2024_IGG", "PC1", "PC1"))) {
    ref <- bench[bench$Cohort == co_name & bench$Signature == k[1] &
                 bench$Method == k[2] & bench$Scaling == "external", ]
    got <- fc[[k[3]]]
    n_av <- if (k[1] == "TNBC_19") fc$n_tn else fc$n_igg
    ok <- nrow(ref) == 1 && ref$C == got$C && ref$CI_lo == got$CI_lo &&
      ref$CI_up == got$CI_up && ref$N_available == n_av
    if (!ok) stop(sprintf("QC failed: %s %s %s does not reproduce benchmark_fair.tsv",
                          co_name, k[1], k[2]))
  }
}
if ("FUSCC" %in% names(cohorts) &&
    file.exists(file.path(RESULTS_DIR, "validation_fuscc.tsv"))) {
  vf <- read.delim(file.path(RESULTS_DIR, "validation_fuscc.tsv"),
                   stringsAsFactors = FALSE)
  r <- fair_check[["FUSCC"]]$TNBC_19
  stopifnot(vf$C_index == r$C, vf$CI_lower == r$CI_lo, vf$CI_upper == r$CI_up,
            vf$N == length(cohorts$FUSCC$time))
}
if ("Wang" %in% names(cohorts) &&
    file.exists(file.path(RESULTS_DIR, "wang_validation.tsv"))) {
  wv <- read.delim(file.path(RESULTS_DIR, "wang_validation.tsv"),
                   stringsAsFactors = FALSE)
  wv <- wv[wv$analysis == "primary directional C", ]
  stopifnot(nrow(wv) == 1, wv$n == length(cohorts$Wang$time),
            abs(wv$estimate - fair_check[["Wang"]]$c_tn) < 5e-6)
}
log_step("QC passed")

# --- Save --------------------------------------------------------------------

options(width = 200)
print(res, row.names = FALSE)
write.table(res, file.path(RESULTS_DIR, "benchmark_conte_igg.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
log_step(sprintf("Saved %s", file.path(RESULTS_DIR, "benchmark_conte_igg.tsv")))

cat("\nDone.\n")
