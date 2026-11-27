#!/usr/bin/env Rscript
# ==============================================================================
# Supportive external validation on Wang et al. 2024 (Nat Commun 15:10232)
#
# Spatial TNBC cohort (Brussels, 2000-2016), Zenodo 10.5281/zenodo.8135721
# version 14204217. Supportive, not confirmatory: the cohort has 21 OS
# events, so a non-significant HR is not read as absence of effect.
#
# The code is divided into sections 1 to 9. The column section of
# wang_validation.tsv, wang_biology.tsv and wang_archetypes.tsv gives the
# section that produced each row.
#   - Section 1, setup: constants, expected values and the md5 of the input
#     version analysed.
#   - Section 2, data and provenance: md5 check of the inputs, patients with
#     valid OS, 92 of 94 (two patients have no OS, EXCLUDED_IDS below).
#     OS in days = years x 365 (Clinical.RDS stores days / 365), for
#     consistency with the other cohorts.
#   - Section 3, preprocessing: expression = log2(CPM + 1), library size =
#     sum over all rows. Within-cohort z per gene on the 92 analysed
#     patients, as in the other external cohorts. Score = sum(beta_i * z_i)
#     with the frozen betas, Age excluded, no refit.
#   - Section 4, primary: HR per 1-SD (Wald p) and directional Harrell C, OS
#     without administrative censoring.
#   - Section 5, early window: period split 0-5y / 5y+ (Model 2 of
#     cohort_ph_sensitivity.R) and cox.zph. The late estimate is interpretable
#     only with at least LATE_MIN (10) late events.
#   - Section 6, exploratory secondary family: seven HR per 1-SD, BH within
#     the family.
#   - Section 7, exploratory multivariable Cox: score + age + nodal status.
#   - Section 8, biology without outcomes: Spearman with sTILs, CD20, CD3 and
#     the 30-gene TLS signature of Wang (Supplementary Data 17), Kruskal-Wallis
#     by TIME class, Bareche subtype and spatial archetype, and the median
#     score per TIME class.
#   - Section 9, spatial archetypes (SA) in our cohorts: SA labels of SCAN-B
#     and METABRIC tumours from sheet "fig8c" of the Source Data (MOESM15.xlsx).
#     SCAN-B test with the full 19-gene panel (mapped by exact sample ID, then
#     by Patient), METABRIC TNBC IHC with the 7-gene subset (mapped by
#     patientId). SCAN-B train is not used (in-sample). z within the full
#     cohort as in sevengene_panel.tsv, then restricted to mapped patients.
#     Kruskal-Wallis of the score by SA and Cox OS HR per 1-SD of the analysed
#     set: full cohort, mapped unadjusted and mapped with strata(SA).
# The fixed-effect meta-analysis that pools the primary Wang estimate with
# the other cohorts is computed in metabric_7gene_analysis.R
# (sevengene_pooled.tsv) from the cache below.
#
# Data policy: Wang per-patient derived data are NOT redistributed. Per-patient
# values (scores, times, clinical variables) are written only to
# results/wang_risk_scores.rds, which is gitignored. The SA label per SCAN-B and
# METABRIC patient (section 9) is kept in memory only. TSV outputs hold
# aggregate statistics only.
#
# Inputs:
#   data/Wang2024/bulk_count.RDS        (Salmon counts, genes x ST_TNBC_ID)
#   data/Wang2024/PB_count.RDS          (Visium pseudobulk counts, secondary S7)
#   data/Wang2024/Clinical/Clinical.RDS (Surv objects in years)
#   data/Wang2024/MOESM9.xlsx           (Supplementary Data 17, TLS signature)
#   data/Wang2024/MOESM15.xlsx          (Source Data, sheet fig8c, section 9)
#   data/scanB/scanb2022/Supplementary Data Table 1 - 2021-12-17.xlsx
#                                       (sheet SCANB.9206, sample to Patient)
#   data/METABRIC/*.rds, results/counts_test_full.rds, results/metadata_test.rds
# Outputs:
#   results/wang_validation.tsv   (sections 4 to 7, aggregate)
#   results/wang_biology.tsv      (section 8, aggregate)
#   results/wang_archetypes.tsv   (section 9, aggregate)
#   results/wang_risk_scores.rds  (per-patient cache, gitignored)
# ==============================================================================

# --- Section 1: setup ---------------------------------------------------------

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(survival)
  library(readxl)
})

set.seed(SEED)
log_step("=== Wang 2024 external validation (sections 1-9) ===")
log_dataset("Wang2024")

WANG_DIR <- file.path(DATA_DIR, "Wang2024")
CUT_YR   <- 5      # period split, same cut as cohort_ph_sensitivity.R
LATE_MIN <- 10     # minimum late events for an interpretable late estimate
# Consistency reference: pooled full-panel HR per 1-SD of SCAN-B test, TCGA
# and FUSCC (sevengene_pooled.tsv)
HR_REF   <- 1.41

# Expected primary HR per 1-SD (1.43 in the manuscript). The script stops
# if the pipeline does not reproduce it within HR_TOL.
HR_EXPECTED <- 1.432
HR_TOL      <- 0.001

# Patients without OS in Clinical.RDS, excluded
EXCLUDED_IDS <- c("30", "66")

# Fixed 7-gene subset of TNBC-19, scored with its frozen coefficients
# (MET7_GENES of _config.R): secondary S5 of section 6 and section 9
MET7 <- MET7_GENES

# md5 of the Zenodo version analysed (see scripts/data_prep/README.md).
# MOESM9.xlsx is checked by content (TLS_GENES below), not by md5: Office
# files can be rewritten when they are opened or synchronised, which
# changes their md5 without changing the cell values.
WANG_MD5 <- c("bulk_count.RDS"        = "b2122b5e88e48609e95bce2df12c32f1",
              "PB_count.RDS"          = "4678950f20300f4de0e6edc781eb0c01",
              "Clinical/Clinical.RDS" = "fbc7c488009dcd2fe6fd74de62247e58")

# 30-gene TLS signature as listed in Supplementary Data 17 of MOESM9.xlsx
# (Wang et al., Nat Commun 2024, doi:10.1038/s41467-024-54145-w)
TLS_GENES <- c("CD79B", "CD79A", "TNFRSF13C", "BLK", "FCRLA", "VPREB3", "CXCR5",
               "LTB", "CD22", "TCL1A", "CD37", "MS4A1", "NIBAN3", "CD19", "FCMR",
               "SELL", "IKZF3", "RASGRP2", "TCF7", "CCL19", "RIPOR2", "CCR7",
               "CD52", "LINC00926", "IL16", "AL928768.3", "POU2AF1", "CXCL13",
               "RAC2", "ATP2A3")

# Section 9. MOESM15.xlsx is checked by content (sheet fig8c), not by md5, for
# the same reason as MOESM9.xlsx (md5 of the original download:
# d1f3adf9f85bf6d6bfddccb937df7974).
FIG8C_N_STUDY <- c("METABRIC" = 335L, "SCAN-B" = 672L, "Spatial TNBC" = 94L)
SCANB_CLIN_XLSX <- file.path(DATA_DIR, "scanB", "scanb2022",
                             "Supplementary Data Table 1 - 2021-12-17.xlsx")
# Expected mapped patients and full-cohort HR per 1-SD (the HR equals the
# SCAN-B test full19 and METABRIC met7 rows of sevengene_panel.tsv). The
# script stops if they are not reproduced.
S9_MAPPED_EXPECTED  <- c("SCAN-B test" = 133L, "METABRIC" = 258L)
S9_HR_FULL_EXPECTED <- c("SCAN-B test" = 1.5155, "METABRIC" = 1.2768)

# --- Section 2: data and provenance ------------------------------------------

md5 <- tools::md5sum(file.path(WANG_DIR, names(WANG_MD5)))
names(md5) <- names(WANG_MD5)
for (f in names(WANG_MD5)) log_step(sprintf("md5 %-22s %s", f, md5[[f]]))
if (!identical(unname(md5), unname(WANG_MD5))) {
  stop("Wang 2024 input files differ from the version analysed (md5)")
}

bulk <- readRDS(file.path(WANG_DIR, "bulk_count.RDS"))
pb   <- readRDS(file.path(WANG_DIR, "PB_count.RDS"))
cl   <- readRDS(file.path(WANG_DIR, "Clinical", "Clinical.RDS"))
cl$ST_TNBC_ID <- as.character(cl$ST_TNBC_ID)
stopifnot(!anyNA(bulk), !anyNA(pb), all(bulk >= 0), all(pb >= 0),
          !anyDuplicated(cl$ST_TNBC_ID),
          setequal(colnames(bulk), cl$ST_TNBC_ID),
          setequal(colnames(pb), cl$ST_TNBC_ID))
assert_scale(bulk, "raw")
assert_scale(pb, "raw")
log_step(sprintf("bulk: %d genes x %d samples, pseudobulk: %d x %d, clinical rows: %d",
                 nrow(bulk), ncol(bulk), nrow(pb), ncol(pb), nrow(cl)))

os_ok <- !is.na(cl$OS[, 1]) & !is.na(cl$OS[, 2])
log_step(sprintf("Excluded for missing OS (ST_TNBC_ID): %s",
                 paste(cl$ST_TNBC_ID[!os_ok], collapse = ", ")))
stopifnot(setequal(cl$ST_TNBC_ID[!os_ok], EXCLUDED_IDS))
cl  <- cl[os_ok, ]
ids <- cl$ST_TNBC_ID

# Survival times: Clinical.RDS stores days / 365, recover integer days
to_days <- function(s) {
  d <- s[, 1] * 365
  stopifnot(all(abs(d - round(d)) < 1e-6, na.rm = TRUE))
  round(d)
}
os_days <- to_days(cl$OS)
os_e    <- as.integer(cl$OS[, 2])
log_step(sprintf("Analysed patients: %d, OS events: %d, OS time 0 (kept, censored): %d",
                 length(ids), sum(os_e), sum(os_days == 0)))

# --- Section 3: preprocessing -------------------------------------------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]
stopifnot(length(gene_betas) == N_SIGNATURE_GENES, !anyNA(names(gene_betas)),
          all(abs(gene_betas[lasso_signature$SYMBOL] - lasso_signature$coef) < 1e-12))
COMP12 <- setdiff(names(gene_betas), MET7)
stopifnot(all(MET7 %in% names(gene_betas)), length(COMP12) == 12)

# log2(CPM + 1), library size = sum over all rows of each sample
log_cpm <- function(counts) {
  lib <- colSums(counts)
  log2(t(t(counts) / lib) * 1e6 + 1)
}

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

# Signature z matrix (patients x genes) for one count matrix, with gene QC
build_expr <- function(counts, label) {
  lc <- log_cpm(counts)
  present <- names(gene_betas) %in% rownames(lc)
  x <- t(lc[intersect(names(gene_betas), rownames(lc)), ids, drop = FALSE])
  assert_scale(x, "log2")
  z <- zscore_cohort(x)
  dropped <- setdiff(colnames(x), colnames(z))
  log_step(sprintf("%s: signature genes present %d/%d, constant genes dropped: %s",
                   label, sum(present), length(gene_betas),
                   if (length(dropped)) paste(dropped, collapse = ", ") else "none"))
  info <- data.frame(source = label, gene = names(gene_betas),
                     beta = round(as.numeric(gene_betas), 6),
                     in_met7 = names(gene_betas) %in% MET7,
                     present = present,
                     sd_log2cpm = round(apply(x, 2, sd)[names(gene_betas)], 3),
                     used = names(gene_betas) %in% colnames(z),
                     row.names = NULL)
  print(info, row.names = FALSE)
  list(z = z, lc = lc)
}

eb <- build_expr(bulk, "bulk")
ep <- build_expr(pb,   "pseudobulk")

risk_bulk   <- panel_score(eb$z, gene_betas, names(gene_betas))
risk_met7   <- panel_score(eb$z, gene_betas, MET7)
risk_comp12 <- panel_score(eb$z, gene_betas, COMP12)
risk_pb     <- panel_score(ep$z, gene_betas, names(gene_betas))
log_step(sprintf("Score SD: full19 %.4f, met7 %.4f, comp12 %.4f, pseudobulk %.4f",
                 sd(risk_bulk), sd(risk_met7), sd(risk_comp12), sd(risk_pb)))

# Per-patient cache (gitignored .rds, never written to TSV). Columns follow
# the FUSCC cache read by cohort_ph_sensitivity.R.
wang_risk <- data.frame(
  ST_TNBC_ID  = ids,
  OS_days     = os_days,
  OS_event    = os_e,
  risk_score  = risk_bulk,
  risk_met7   = risk_met7,
  risk_comp12 = risk_comp12,
  stringsAsFactors = FALSE)
# Panel definitions travel with the cache so downstream scripts can check them
attr(wang_risk, "genes_used")   <- colnames(eb$z)
attr(wang_risk, "met7_genes")   <- MET7
attr(wang_risk, "comp12_genes") <- COMP12
saveRDS(wang_risk, file.path(RESULTS_DIR, "wang_risk_scores.rds"))
log_step(sprintf("Saved per-patient cache: %s",
                 file.path(RESULTS_DIR, "wang_risk_scores.rds")))

# --- Helpers ------------------------------------------------------------------

hr_per_sd <- function(risk, time, event) {
  s  <- Surv(time, event)
  sm <- summary(coxph(s ~ I(risk / sd(risk))))
  data.frame(n        = length(time),
             events   = sum(event),
             HR       = sm$conf.int[1, "exp(coef)"],
             lo       = sm$conf.int[1, "lower .95"],
             hi       = sm$conf.int[1, "upper .95"],
             logHR    = sm$coefficients[1, "coef"],
             se_logHR = sm$coefficients[1, "se(coef)"],
             p        = sm$coefficients[1, "Pr(>|z|)"])
}

# Directional Harrell C: larger score predicts shorter survival, no sign flip
directional_c <- function(risk, time, event) {
  conc <- concordance(Surv(time, event) ~ risk, reverse = TRUE)
  data.frame(C    = conc$concordance,
             C_lo = conc$concordance - 1.96 * sqrt(conc$var),
             C_hi = conc$concordance + 1.96 * sqrt(conc$var))
}

# Evidence-strength label of section 4, the rule of classify_strength() in
# headline_summary.R (manuscript table of discrimination and HR per 1-SD
# across cohorts), applied to the unrounded C lower bound and HR p
strength_label <- function(c_lo, hr_p) {
  if (hr_p < 0.01 && c_lo > 0.55) return("CONFIRMATORY_STRONG")
  if (hr_p < 0.05 && c_lo > 0.50) return("CONFIRMATORY_MODERATE")
  if (hr_p < 0.10) return("MARGINAL")
  "NS"
}

# Consistency criterion against the reference pooled HR
interpret <- function(hr, lo, hi, ref = HR_REF) {
  if (hr > 1 && lo <= ref && hi >= ref) return("consistent")
  if (hr < 1 || hi < ref) return("inconsistent")
  "inconclusive"
}

rows <- list()
add_row <- function(...) {
  rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
}

# --- Section 4: primary -------------------------------------------------------

log_step("Section 4: primary (OS, no administrative censoring, bulk, full19)")
prim  <- hr_per_sd(risk_bulk, os_days, os_e)
primc <- directional_c(risk_bulk, os_days, os_e)
lab    <- strength_label(primc$C_lo, prim$p)
interp <- interpret(prim$HR, prim$lo, prim$hi)
log_step(sprintf("Primary: n=%d, events=%d, HR/SD %.4f [%.4f-%.4f], p=%.4g, C %.4f [%.4f-%.4f]",
                 prim$n, prim$events, prim$HR, prim$lo, prim$hi, prim$p,
                 primc$C, primc$C_lo, primc$C_hi))
log_step(sprintf("Strength %s, interpretation vs pooled HR %.2f: %s",
                 lab, HR_REF, interp))
if (abs(prim$HR - HR_EXPECTED) > HR_TOL) {
  stop(sprintf("Primary HR %.4f differs from the verified %.3f by more than %.3f",
               prim$HR, HR_EXPECTED, HR_TOL))
}

add_row(section = "4", analysis = "primary", endpoint = "OS", source = "bulk",
        panel = "full19", term = "score per SD", n = prim$n, events = prim$events,
        estimate = prim$HR, ci_lo = prim$lo, ci_hi = prim$hi,
        logHR = prim$logHR, se_logHR = prim$se_logHR, p = prim$p,
        note = paste0("strength=", lab,
                      " (classify_strength of headline_summary.R)",
                      " interpretation=", interp,
                      " (reference: pooled full-panel HR ", HR_REF,
                      " of SCAN-B test, TCGA and FUSCC)"))
add_row(section = "4", analysis = "primary directional C", endpoint = "OS",
        source = "bulk", panel = "full19", term = "Harrell C (reverse=TRUE)",
        n = prim$n, events = prim$events, estimate = primc$C, ci_lo = primc$C_lo,
        ci_hi = primc$C_hi, logHR = NA, se_logHR = NA, p = NA,
        note = "asymptotic CI")

# --- Section 5: early window --------------------------------------------------
# Model 0, cox.zph and Model 2 of cohort_ph_sensitivity.R reproduced verbatim

fit_period <- function(risk_score, os_days, os_event) {
  df <- data.frame(
    risk_std = as.numeric(scale(risk_score)),
    OS_days  = as.numeric(os_days),
    OS_event = as.integer(os_event)
  )
  df <- df[!is.na(df$risk_std) & !is.na(df$OS_days) &
           !is.na(df$OS_event) & df$OS_days > 0, ]
  m0  <- coxph(Surv(OS_days, OS_event) ~ risk_std, data = df)
  s0  <- summary(m0)
  zph <- survival::cox.zph(m0, transform = "km", global = TRUE)
  split_df <- survSplit(Surv(OS_days, OS_event) ~ risk_std, data = df,
                        cut = CUT_YR * 365.25, episode = "period", zero = 0)
  split_df$period_fct <- factor(split_df$period, levels = c(1, 2),
                                labels = c("0-5y", "5y+"))
  m2 <- coxph(Surv(tstart, OS_days, OS_event) ~ risk_std:period_fct,
              data = split_df)
  s2 <- summary(m2)
  rn_e <- grep("0-5y", rownames(s2$conf.int), value = TRUE)[1]
  rn_l <- grep("5y\\+", rownames(s2$conf.int), value = TRUE)[1]
  pick <- function(s, rn) c(HR = s$conf.int[rn, "exp(coef)"],
                            lo = s$conf.int[rn, "lower .95"],
                            hi = s$conf.int[rn, "upper .95"],
                            p  = s$coefficients[rn, "Pr(>|z|)"])
  list(n_total = nrow(df), ev_total = sum(df$OS_event),
       m0 = pick(s0, 1),
       zph_chisq = as.numeric(zph$table["GLOBAL", "chisq"]),
       zph_df    = as.numeric(zph$table["GLOBAL", "df"]),
       zph_p     = as.numeric(zph$table["GLOBAL", "p"]),
       early = pick(s2, rn_e), late = pick(s2, rn_l),
       n_early  = sum(split_df$period == 1),
       ev_early = sum(split_df$OS_event[split_df$period == 1]),
       n_late   = sum(split_df$period == 2),
       ev_late  = sum(split_df$OS_event[split_df$period == 2]))
}

log_step("Section 5: period split 0-5y / 5y+ and PH test")
ps <- fit_period(risk_bulk, os_days, os_e)
late_ok <- ps$ev_late >= LATE_MIN
log_step(sprintf("0-5y: HR %.4f [%.4f-%.4f], events %d. 5y+: HR %.4f [%.4f-%.4f], events %d (interpretable: %s). cox.zph p=%.4g",
                 ps$early[["HR"]], ps$early[["lo"]], ps$early[["hi"]], ps$ev_early,
                 ps$late[["HR"]], ps$late[["lo"]], ps$late[["hi"]], ps$ev_late,
                 late_ok, ps$zph_p))

add_row(section = "5", analysis = "standard Cox, period-split input (OS_days > 0)",
        endpoint = "OS", source = "bulk", panel = "full19",
        term = "score per SD (scale())", n = ps$n_total, events = ps$ev_total,
        estimate = ps$m0[["HR"]], ci_lo = ps$m0[["lo"]], ci_hi = ps$m0[["hi"]],
        logHR = log(ps$m0[["HR"]]), se_logHR = NA, p = ps$m0[["p"]],
        note = "check row, equals primary (one patient with OS time 0 dropped)")
add_row(section = "5", analysis = "period 0-5y", endpoint = "OS", source = "bulk",
        panel = "full19", term = "score per SD x period 0-5y",
        n = ps$n_early, events = ps$ev_early,
        estimate = ps$early[["HR"]], ci_lo = ps$early[["lo"]],
        ci_hi = ps$early[["hi"]], logHR = log(ps$early[["HR"]]),
        se_logHR = NA, p = ps$early[["p"]],
        note = "n = patients contributing time to the period")
add_row(section = "5", analysis = "period 5y+", endpoint = "OS", source = "bulk",
        panel = "full19", term = "score per SD x period 5y+",
        n = ps$n_late, events = ps$ev_late,
        estimate = ps$late[["HR"]], ci_lo = ps$late[["lo"]],
        ci_hi = ps$late[["hi"]], logHR = log(ps$late[["HR"]]),
        se_logHR = NA, p = ps$late[["p"]],
        note = paste0("late events >= ", LATE_MIN, ": ", late_ok,
                      if (late_ok) " (interpretable)" else " (not interpretable)"))
add_row(section = "5", analysis = "cox.zph global (transform=km)", endpoint = "OS",
        source = "bulk", panel = "full19", term = "Schoenfeld chi-square",
        n = ps$n_total, events = ps$ev_total, estimate = ps$zph_chisq,
        ci_lo = NA, ci_hi = NA, logHR = NA, se_logHR = NA, p = ps$zph_p,
        note = paste0("df=", ps$zph_df))

# --- Section 6: exploratory secondary family (BH within family) --------------

log_step("Section 6: exploratory secondary family")
ep_days  <- function(nm) to_days(cl[[nm]])
ep_event <- function(nm) as.integer(cl[[nm]][, 2])
stopifnot(!anyNA(ep_days("iDFS")), !anyNA(ep_days("RFS")), !anyNA(ep_days("DRFS")))
CENS10 <- 10 * 365
t10 <- pmin(os_days, CENS10)
e10 <- ifelse(os_days > CENS10, 0L, os_e)

sec <- list(
  list(id = 1, analysis = "OS censored at 10 years", endpoint = "OS (10y admin censoring)",
       source = "bulk", panel = "full19", risk = risk_bulk, t = t10, e = e10),
  list(id = 2, analysis = "iDFS", endpoint = "iDFS", source = "bulk", panel = "full19",
       risk = risk_bulk, t = ep_days("iDFS"), e = ep_event("iDFS")),
  list(id = 3, analysis = "RFS", endpoint = "RFS", source = "bulk", panel = "full19",
       risk = risk_bulk, t = ep_days("RFS"), e = ep_event("RFS")),
  list(id = 4, analysis = "DRFS", endpoint = "DRFS", source = "bulk", panel = "full19",
       risk = risk_bulk, t = ep_days("DRFS"), e = ep_event("DRFS")),
  list(id = 5, analysis = "METABRIC 7-gene subset", endpoint = "OS", source = "bulk",
       panel = "met7", risk = risk_met7, t = os_days, e = os_e),
  list(id = 6, analysis = "12-gene complement", endpoint = "OS", source = "bulk",
       panel = "comp12", risk = risk_comp12, t = os_days, e = os_e),
  list(id = 7, analysis = "ST pseudobulk", endpoint = "OS", source = "pseudobulk",
       panel = "full19", risk = risk_pb, t = os_days, e = os_e))
sec_res <- do.call(rbind, lapply(sec, function(s)
  data.frame(id = s$id, analysis = s$analysis, endpoint = s$endpoint,
             source = s$source, panel = s$panel, hr_per_sd(s$risk, s$t, s$e))))
sec_res$p_BH <- p.adjust(sec_res$p, method = "BH")
print(sec_res, digits = 4, row.names = FALSE)

for (i in seq_len(nrow(sec_res))) {
  r <- sec_res[i, ]
  add_row(section = "6", analysis = paste0("S", r$id, " ", r$analysis),
          endpoint = r$endpoint, source = r$source, panel = r$panel,
          term = "score per SD", n = r$n, events = r$events,
          estimate = r$HR, ci_lo = r$lo, ci_hi = r$hi, logHR = r$logHR,
          se_logHR = r$se_logHR, p = r$p,
          note = "exploratory, BH over the 7 secondary analyses")
}

# --- Section 7: exploratory multivariable -------------------------------------

log_step("Section 7: multivariable Cox (score per SD + age + N+ vs N0)")
# LN.status is coded 0/1/2. Code 0 is N0, codes 1 and 2 are node positive.
mv <- data.frame(t = os_days, e = os_e, score_sd = risk_bulk / sd(risk_bulk),
                 age = cl$Age_at_diagnosis,
                 LN_pos = ifelse(is.na(cl$LN.status), NA,
                                 as.integer(cl$LN.status >= 1)))
cc <- complete.cases(mv)
ms <- summary(coxph(Surv(t, e) ~ score_sd + age + LN_pos, data = mv[cc, ]))
log_step(sprintf("Complete cases: %d, events: %d, N+: %d",
                 sum(cc), sum(mv$e[cc]), sum(mv$LN_pos[cc])))
mv_terms <- c(score_sd = "score per SD (adjusted)", age = "age per year",
              LN_pos = "N+ vs N0")
for (term in names(mv_terms)) {
  add_row(section = "7", analysis = "multivariable Cox", endpoint = "OS",
          source = "bulk", panel = "full19", term = mv_terms[[term]],
          n = sum(cc), events = sum(mv$e[cc]),
          estimate = ms$conf.int[term, "exp(coef)"],
          ci_lo = ms$conf.int[term, "lower .95"],
          ci_hi = ms$conf.int[term, "upper .95"],
          logHR = ms$coefficients[term, "coef"],
          se_logHR = ms$coefficients[term, "se(coef)"],
          p = ms$coefficients[term, "Pr(>|z|)"],
          note = sprintf("N+ n=%d", sum(mv$LN_pos[cc])))
}

res <- do.call(rbind, rows)
res$p_BH <- NA_real_
s6 <- res$section == "6"
res$p_BH[s6] <- p.adjust(res$p[s6], method = "BH")
num <- c("estimate", "ci_lo", "ci_hi", "logHR", "se_logHR")
res[num]  <- lapply(res[num], function(x) round(x, 5))
res$p     <- signif(res$p, 4)
res$p_BH  <- signif(res$p_BH, 4)
res <- res[, c("section", "analysis", "endpoint", "source", "panel", "term",
               "n", "events", "estimate", "ci_lo", "ci_hi", "logHR",
               "se_logHR", "p", "p_BH", "note")]

# --- Section 8: biology without outcomes (exploratory) -------------------------

log_step("Section 8: biology (Spearman and Kruskal-Wallis), 92 patients with OS")

# 30-gene TLS signature of Wang (Supplementary Data 17), mean z per patient
sd17 <- suppressMessages(read_excel(file.path(WANG_DIR, "MOESM9.xlsx"),
                                    sheet = "Supplementary Data 17",
                                    col_names = FALSE))
stopifnot(identical(as.character(sd17[[1]][2]), "Genes"))
tls <- as.character(sd17[[1]][3:nrow(sd17)])
tls <- tls[!is.na(tls) & !grepl("^\\(", tls)]
stopifnot(identical(tls, TLS_GENES))
tls_used <- intersect(tls, rownames(eb$lc))
z_tls <- zscore_cohort(t(eb$lc[tls_used, ids, drop = FALSE]))
tls_score   <- rowMeans(z_tls)
tls_noCD79A <- rowMeans(z_tls[, setdiff(colnames(z_tls), "CD79A"), drop = FALSE])
log_step(sprintf("TLS genes: %d listed, %d used, absent in bulk: %s, shared with TNBC-19: %s",
                 length(tls), ncol(z_tls),
                 paste(setdiff(tls, colnames(z_tls)), collapse = ", "),
                 paste(intersect(tls, names(gene_betas)), collapse = ", ")))

# Spearman with 95% CI by Fisher z with the Bonett and Wright variance
spearman_ci <- function(x, y) {
  ok <- complete.cases(x, y)
  x <- x[ok]
  y <- y[ok]
  n <- length(x)
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  r  <- unname(ct$estimate)
  se <- sqrt((1 + r^2 / 2) / (n - 3))
  data.frame(n = n, k_groups = NA_integer_, estimate = r,
             ci_lo = tanh(atanh(r) - 1.96 * se),
             ci_hi = tanh(atanh(r) + 1.96 * se),
             df = NA_real_, eta2_H = NA_real_, p = ct$p.value)
}

# Kruskal-Wallis of the score by group, with eta squared from H
kw_by <- function(score, grp) {
  ok <- !is.na(grp) & !is.na(score)
  s <- score[ok]
  g <- factor(grp[ok])
  kt <- kruskal.test(s ~ g)
  k <- nlevels(g)
  n <- length(s)
  H <- unname(kt$statistic)
  data.frame(n = n, k_groups = k, estimate = H, ci_lo = NA_real_,
             ci_hi = NA_real_, df = unname(kt$parameter),
             eta2_H = max(0, (H - k + 1) / (n - k)), p = kt$p.value)
}

# TIME class "nd" (not determined) is not a biological category
time_cls <- ifelse(cl$TIME_classes.by.pathologist == "nd", NA,
                   cl$TIME_classes.by.pathologist)
sa_raw <- cl$`Spatial archetypes_defined_on_ST_global_pseudobulk`
sa <- ifelse(is.na(sa_raw), NA, paste0("SA", sa_raw))

bio <- rbind(
  data.frame(test = "Spearman", variable = "sTILs (%), pathologist",
             spearman_ci(risk_bulk, cl$sTILs.percentage.bypathologist)),
  data.frame(test = "Spearman", variable = "CD20 (%), pathologist",
             spearman_ci(risk_bulk, cl$`CD20.percentage.by pathologist`)),
  data.frame(test = "Spearman", variable = "CD3 (%), pathologist",
             spearman_ci(risk_bulk, cl$CD3.percentage.bypathologist)),
  data.frame(test = "Spearman",
             variable = sprintf("TLS score (%d genes, mean z)", ncol(z_tls)),
             spearman_ci(risk_bulk, tls_score)),
  data.frame(test = "Spearman",
             variable = sprintf("TLS score without CD79A (%d genes, mean z)",
                                ncol(z_tls) - 1),
             spearman_ci(risk_bulk, tls_noCD79A)),
  data.frame(test = "Kruskal-Wallis",
             variable = "TIME class, pathologist (nd excluded)",
             kw_by(risk_bulk, time_cls)),
  data.frame(test = "Kruskal-Wallis",
             variable = "Bareche subtype (global pseudobulk)",
             kw_by(risk_bulk, cl$Bareche_molecular_subtype_defined_on_global_pseudobulk)),
  data.frame(test = "Kruskal-Wallis",
             variable = "Spatial archetype (Clinical.RDS)",
             kw_by(risk_bulk, sa)))
# BH over the 8 tests of section 8, reported for information only
bio$p_BH_informative <- p.adjust(bio$p, method = "BH")
bio <- data.frame(section = "8", bio,
                  note = ifelse(bio$test == "Spearman",
                                "estimate = rho, Fisher z CI (Bonett-Wright)",
                                "estimate = H, eta2_H = (H - k + 1) / (n - k)"),
                  stringsAsFactors = FALSE)

# Median score per TIME class (aggregate, nd excluded), appended after the BH
TIME_LEVELS <- c("FI", "MR", "SR", "ID")
stopifnot(setequal(unique(time_cls[!is.na(time_cls)]), TIME_LEVELS))
time_f <- factor(time_cls, levels = TIME_LEVELS)
bio <- rbind(bio, data.frame(
  section = "8", test = "Group median",
  variable = paste0("TIME class, pathologist: ", TIME_LEVELS),
  n = as.integer(table(time_f)), k_groups = NA_integer_,
  estimate = unname(tapply(risk_bulk, time_f, median)),
  ci_lo = NA_real_, ci_hi = NA_real_, df = NA_real_, eta2_H = NA_real_,
  p = NA_real_, p_BH_informative = NA_real_,
  note = "estimate = median score (frozen-beta scale), nd excluded",
  stringsAsFactors = FALSE))

r4 <- c("estimate", "ci_lo", "ci_hi", "eta2_H")
bio[r4] <- lapply(bio[r4], function(x) round(x, 5))
bio$p                <- signif(bio$p, 3)
bio$p_BH_informative <- signif(bio$p_BH_informative, 3)

# --- Section 9: spatial archetypes in SCAN-B test and METABRIC (exploratory) --
# SA labels per patient come from Wang 2024 and stay in memory. Only counts,
# Kruskal-Wallis and Cox summaries are written.

log_step("Section 9: spatial archetypes (fig8c) in SCAN-B test and METABRIC")

m15_path <- file.path(WANG_DIR, "MOESM15.xlsx")
log_step(sprintf("md5 %-22s %s (checked by content)", "MOESM15.xlsx",
                 unname(tools::md5sum(m15_path))))
f8_raw <- suppressMessages(read_excel(m15_path, sheet = "fig8c"))
stopifnot(all(c("ID", "study", "Spatial Archetype") %in% names(f8_raw)))
f8 <- data.frame(ID    = as.character(f8_raw$ID),
                 study = as.character(f8_raw$study),
                 SA    = as.character(f8_raw$`Spatial Archetype`),
                 stringsAsFactors = FALSE)
n_study <- table(f8$study)
stopifnot(setequal(names(n_study), names(FIG8C_N_STUDY)),
          all(n_study[names(FIG8C_N_STUDY)] == FIG8C_N_STUDY),
          all(tapply(f8$ID, f8$study, anyDuplicated) == 0),
          all(f8$SA %in% paste0("SA", 1:9)))
log_step(sprintf("fig8c: %d rows (%s)", nrow(f8),
                 paste(names(n_study), n_study, sep = " ", collapse = ", ")))

# SCAN-B test: frozen 19-gene panel, z within the 143 test patients
counts_test   <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_test <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
stopifnot(all(lasso_signature$gene_versioned %in% colnames(counts_test)),
          nrow(counts_test) == nrow(metadata_test),
          !anyDuplicated(metadata_test$Patient))
sb_x <- as.matrix(counts_test[, lasso_signature$gene_versioned])
colnames(sb_x) <- lasso_signature$SYMBOL
assert_scale(sb_x, "log2")
sb_z <- zscore_cohort(sb_x)
stopifnot(ncol(sb_z) == N_SIGNATURE_GENES)
sbt <- data.frame(sample  = metadata_test$GEX.assay,
                  Patient = metadata_test$Patient,
                  time    = metadata_test$OS_days,
                  event   = metadata_test$OS_event,
                  score   = panel_score(sb_z, gene_betas, names(gene_betas)),
                  stringsAsFactors = FALSE)

# Wang SCAN-B sample IDs to Patient through the release used by pipeline.R
scanb_clin <- suppressMessages(read_excel(SCANB_CLIN_XLSX, sheet = "SCANB.9206",
                                          guess_max = 20000))
wsc <- f8[f8$study == "SCAN-B", ]
wsc$Patient <- scanb_clin$Patient[match(wsc$ID, scanb_clin$GEX.assay)]
stopifnot(!anyNA(wsc$Patient))
sa_by_patient <- tapply(wsc$SA, wsc$Patient,
                        function(x) paste(sort(unique(x)), collapse = "/"))
n_multi_sa <- sum(grepl("/", sa_by_patient))
# Step 1: exact sample ID. Step 2: Patient, only if the patient has one SA
sa_exact   <- wsc$SA[match(sbt$sample, wsc$ID)]
sa_patient <- unname(sa_by_patient[sbt$Patient])
sa_patient[grepl("/", sa_patient)] <- NA
both <- !is.na(sa_exact) & !is.na(sa_patient)
n_agree <- sum(sa_exact[both] == sa_patient[both])
sbt$via <- ifelse(!is.na(sa_exact), "exact sample ID",
                  ifelse(!is.na(sa_patient), "Patient", NA))
sbt$SA  <- ifelse(!is.na(sa_exact), sa_exact, sa_patient)
log_step(sprintf("SCAN-B test: %d/%d mapped (exact %d, Patient %d), fig8c SCAN-B patients with more than one SA: %d, exact vs Patient SA agree %d/%d",
                 sum(!is.na(sbt$SA)), nrow(sbt), sum(sbt$via %in% "exact sample ID"),
                 sum(sbt$via %in% "Patient"), n_multi_sa, n_agree, sum(both)))

# METABRIC TNBC IHC (filter of benchmark_fair.R): 7-gene subset, z within the
# full cohort
met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC",
                               "metabric_sample_clinical.rds"))
met_expr  <- read_metabric_expression()
met_clin <- merge(met_clin,
                  met_sclin[, c("patientId", "PR_STATUS", "HER2_STATUS")],
                  by = "patientId", all.x = TRUE)
met_tnbc <- met_clin[met_clin$ER_IHC %in% "Negative" &
                     met_clin$PR_STATUS %in% "Negative" &
                     met_clin$HER2_STATUS %in% "Negative", ]
met_tnbc$OS_MONTHS <- as.numeric(met_tnbc$OS_MONTHS)
met_tnbc$OS_event <- as.integer(
  gsub(".*:(\\w+)", "\\1", met_tnbc$OS_STATUS) == "DECEASED")
met_tnbc$OS_days <- met_tnbc$OS_MONTHS * 30.44
met_tnbc <- met_tnbc[!is.na(met_tnbc$OS_days) & !is.na(met_tnbc$OS_event) &
                     met_tnbc$OS_days > 0, ]
met_tnbc <- met_tnbc[met_tnbc$patientId %in% colnames(met_expr), ]
stopifnot(all(MET7 %in% names(gene_betas)), all(MET7 %in% rownames(met_expr)))
mb_z <- zscore_cohort(t(as.matrix(met_expr[MET7, met_tnbc$patientId])))
stopifnot(ncol(mb_z) == length(MET7))
wmb <- f8[f8$study == "METABRIC", ]
mbt <- data.frame(sample  = met_tnbc$patientId,
                  time    = met_tnbc$OS_days,
                  event   = met_tnbc$OS_event,
                  score   = panel_score(mb_z, gene_betas, MET7),
                  stringsAsFactors = FALSE)
mbt$SA  <- wmb$SA[match(mbt$sample, wmb$ID)]
mbt$via <- ifelse(is.na(mbt$SA), NA, "patientId")
n_wmb_out <- sum(!wmb$ID %in% mbt$sample)
log_step(sprintf("METABRIC: %d/%d mapped, fig8c METABRIC IDs outside our TNBC IHC cohort: %d",
                 sum(!is.na(mbt$SA)), nrow(mbt), n_wmb_out))

# Cox OS of the score per 1-SD of the analysed set, optionally stratified by SA
s9_cox <- function(d, by_sa = FALSE) {
  d$rstd <- d$score / sd(d$score)
  fit <- if (by_sa) coxph(Surv(time, event) ~ rstd + strata(SA), data = d)
         else coxph(Surv(time, event) ~ rstd, data = d)
  sm <- summary(fit)
  data.frame(n = sm$n, events = sm$nevent,
             estimate = sm$conf.int["rstd", "exp(coef)"],
             ci_lo    = sm$conf.int["rstd", "lower .95"],
             ci_hi    = sm$conf.int["rstd", "upper .95"],
             logHR    = sm$coefficients["rstd", "coef"],
             se_logHR = sm$coefficients["rstd", "se(coef)"],
             p        = sm$coefficients["rstd", "Pr(>|z|)"])
}

arch_rows <- list()
# Statistics travel in a named list: passing them through ... would let a
# name such as p partially match the formal panel
add_arch <- function(cohort, panel, block, analysis, n, events,
                     stats = list(), note = NA_character_) {
  base <- data.frame(section = "9", cohort = cohort, panel = panel,
                     block = block, analysis = analysis, n = n, events = events,
                     k_groups = NA_integer_, estimate = NA_real_,
                     ci_lo = NA_real_, ci_hi = NA_real_, logHR = NA_real_,
                     se_logHR = NA_real_, df = NA_real_, eta2_H = NA_real_,
                     p = NA_real_, logHR_change_pct = NA_real_,
                     note = note, stringsAsFactors = FALSE)
  stopifnot(all(names(stats) %in% names(base)))
  for (nm in names(stats)) base[[nm]] <- stats[[nm]]
  arch_rows[[length(arch_rows) + 1]] <<- base
}
COX_STATS <- c("estimate", "ci_lo", "ci_hi", "logHR", "se_logHR", "p")

s9_cohorts <- list(
  list(cohort = "SCAN-B test", panel = "full19", d = sbt,
       map_note = sprintf("Wang SCAN-B IDs mapped to Patient via SCANB.9206, fig8c SCAN-B patients with more than one SA: %d, exact vs Patient SA agree %d/%d",
                          n_multi_sa, n_agree, sum(both))),
  list(cohort = "METABRIC", panel = "met7", d = mbt,
       map_note = sprintf("fig8c METABRIC IDs outside our TNBC IHC cohort: %d",
                          n_wmb_out)))

for (x in s9_cohorts) {
  d <- x$d
  mapped <- !is.na(d$SA)
  add_arch(x$cohort, x$panel, "mapping", "full cohort",
           nrow(d), sum(d$event))
  for (v in intersect(c("exact sample ID", "Patient", "patientId"), d$via)) {
    add_arch(x$cohort, x$panel, "mapping", paste0("mapped by ", v),
             sum(d$via %in% v), sum(d$event[d$via %in% v]),
             note = if (v == "Patient") "SA of another sample of the same patient" else NA)
  }
  add_arch(x$cohort, x$panel, "mapping", "mapped, total",
           sum(mapped), sum(d$event[mapped]), note = x$map_note)
  add_arch(x$cohort, x$panel, "mapping", "unmapped",
           sum(!mapped), sum(d$event[!mapped]))
  if (sum(mapped) != S9_MAPPED_EXPECTED[[x$cohort]]) {
    stop(sprintf("%s: %d mapped patients, %d expected",
                 x$cohort, sum(mapped), S9_MAPPED_EXPECTED[[x$cohort]]))
  }

  dm <- d[mapped, ]
  kw <- kw_by(dm$score, dm$SA)
  add_arch(x$cohort, x$panel, "Kruskal-Wallis", "score by SA (mapped)",
           kw$n, sum(dm$event),
           stats = as.list(kw[c("k_groups", "estimate", "df", "eta2_H", "p")]),
           note = "estimate = H, eta2_H = (H - k + 1) / (n - k)")

  c_full <- s9_cox(d)
  if (abs(c_full$estimate - S9_HR_FULL_EXPECTED[[x$cohort]]) > HR_TOL) {
    stop(sprintf("%s: full-cohort HR %.4f differs from the verified %.4f",
                 x$cohort, c_full$estimate, S9_HR_FULL_EXPECTED[[x$cohort]]))
  }
  c_map <- s9_cox(dm)
  c_str <- s9_cox(dm, by_sa = TRUE)
  ev_sa <- tapply(dm$event, dm$SA, sum)
  add_arch(x$cohort, x$panel, "Cox OS", "full cohort (reference)",
           c_full$n, c_full$events, stats = as.list(c_full[COX_STATS]),
           note = "HR per 1-SD of the full cohort")
  add_arch(x$cohort, x$panel, "Cox OS", "mapped, unadjusted",
           c_map$n, c_map$events, stats = as.list(c_map[COX_STATS]),
           note = "HR per 1-SD of the mapped set")
  add_arch(x$cohort, x$panel, "Cox OS", "mapped, stratified by SA",
           c_str$n, c_str$events,
           stats = c(as.list(c_str[COX_STATS]),
                     logHR_change_pct = 100 * (c_str$logHR - c_map$logHR) /
                       c_map$logHR),
           note = sprintf("strata(SA), %d strata, strata without events: %d, logHR_change_pct vs mapped unadjusted",
                          length(ev_sa), sum(ev_sa == 0)))
  log_step(sprintf("%s: KW H=%.2f df=%d p=%.3g. HR full %.3f, mapped %.3f [%.3f-%.3f], strata(SA) %.3f [%.3f-%.3f], log HR change %.1f%%",
                   x$cohort, kw$estimate, as.integer(kw$df), kw$p, c_full$estimate,
                   c_map$estimate, c_map$ci_lo, c_map$ci_hi, c_str$estimate,
                   c_str$ci_lo, c_str$ci_hi,
                   100 * (c_str$logHR - c_map$logHR) / c_map$logHR))
}

arch <- do.call(rbind, arch_rows)
r5 <- c("estimate", "ci_lo", "ci_hi", "logHR", "se_logHR")
arch[r5] <- lapply(arch[r5], function(x) round(x, 5))
arch$eta2_H           <- round(arch$eta2_H, 4)
arch$logHR_change_pct <- round(arch$logHR_change_pct, 2)
arch$p                <- signif(arch$p, 4)

# --- Save (aggregate only) ----------------------------------------------------

cat("\n=== wang_validation.tsv ===\n")
print(res, row.names = FALSE)
cat("\n=== wang_biology.tsv ===\n")
print(bio, row.names = FALSE)
cat("\n=== wang_archetypes.tsv ===\n")
print(arch, row.names = FALSE)

write.table(res, file.path(RESULTS_DIR, "wang_validation.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
write.table(bio, file.path(RESULTS_DIR, "wang_biology.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
log_step(sprintf("Saved: %s", file.path(RESULTS_DIR, "wang_validation.tsv")))
log_step(sprintf("Saved: %s", file.path(RESULTS_DIR, "wang_biology.tsv")))
write.table(arch, file.path(RESULTS_DIR, "wang_archetypes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
log_step(sprintf("Saved: %s", file.path(RESULTS_DIR, "wang_archetypes.tsv")))

log_step("Done.")
