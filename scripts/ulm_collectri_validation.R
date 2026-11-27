#!/usr/bin/env Rscript
# ==============================================================================
# External validation of TF activities (ULM + CollecTRI)
# Runs ULM on TCGA-BRCA TNBC (IHC) and METABRIC TNBC (IHC)
# Compares top TFs with SCAN-B findings
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

library(decoupleR)
library(SummarizedExperiment)
library(survival)
library(dplyr, warn.conflicts = FALSE)
library(ggplot2)
library(org.Hs.eg.db)

MIN_REGULON <- 5

# --- Load CollecTRI (frozen snapshot) and SCAN-B results --------------------

net <- load_collectri_snapshot()
scanb_cox <- readRDS(file.path(RESULTS_DIR, "tf_univariate_cox.rds"))
cat(sprintf("CollecTRI: %d interactions, %d TFs\n",
            nrow(net), length(unique(net$source))))
cat(sprintf("SCAN-B results: %d TFs tested\n", nrow(scanb_cox)))

# --- Helper: ULM + Cox univariate per TF ------------------------------------
# os_days and os_event must be named by sample id, in the column order of
# expr. run_ulm() returns its rows ordered by (source, condition), so the
# columns of tf_mat come out sorted by sample id and not in the order of
# expr. The survival vectors are re-ordered to tf_mat by sample id before
# any Cox fit (as ulm_collectri.R does for SCAN-B).

run_ulm_cox <- function(expr, os_days, os_event, cohort_name) {
  stopifnot(!is.null(names(os_days)), !anyDuplicated(names(os_days)),
            identical(names(os_days), names(os_event)),
            identical(names(os_days), colnames(expr)))
  cat(sprintf("\n--- %s: %d samples, %d events ---\n",
              cohort_name, length(os_days), sum(os_event)))

  act <- run_ulm(mat = expr, net = net,
                 .source = "source", .target = "target", .mor = "mor",
                 minsize = MIN_REGULON)
  tf_mat <- act %>%
    filter(statistic == "ulm") %>%
    tidyr::pivot_wider(id_cols = source, names_from = condition,
                       values_from = score) %>%
    tibble::column_to_rownames("source") %>%
    as.matrix()
  cat(sprintf("  ULM: %d TFs x %d samples\n", nrow(tf_mat), ncol(tf_mat)))

  idx <- match(colnames(tf_mat), names(os_days))
  stopifnot(!anyNA(idx), length(idx) == length(os_days))
  os_days  <- os_days[idx]
  os_event <- os_event[idx]
  stopifnot(identical(names(os_days), colnames(tf_mat)),
            identical(names(os_event), colnames(tf_mat)))

  tf_list <- lapply(rownames(tf_mat), function(tf) {
    a <- tf_mat[tf, ]
    ok <- !is.na(a)
    if (sum(ok) < 15) return(NULL)
    fit <- tryCatch(coxph(Surv(os_days[ok], os_event[ok]) ~ a[ok]),
                    error = function(e) NULL)
    if (is.null(fit) || length(coef(fit)) == 0) return(NULL)
    s <- summary(fit)
    data.frame(TF      = tf,
               HR      = s$coefficients[1, "exp(coef)"],
               CI_low  = s$conf.int[1, "lower .95"],
               CI_up   = s$conf.int[1, "upper .95"],
               p_value = s$coefficients[1, "Pr(>|z|)"])
  })
  tf_list <- tf_list[!sapply(tf_list, is.null)]
  res <- do.call(rbind, tf_list)
  res$p_adj <- p.adjust(res$p_value, method = "BH")
  res <- res %>% arrange(p_adj)
  cat(sprintf("  TFs with FDR < 0.05: %d\n",
              sum(res$p_adj < 0.05, na.rm = TRUE)))
  res
}

# --- TCGA-BRCA TNBC (IHC) ---------------------------------------------------

cat("\n### TCGA-BRCA ###\n")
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

fpkm <- assay(se, "fpkm_unstrand")[, rownames(cd)]
ens_no_ver <- sub("\\..*", "", rownames(fpkm))
mapping <- AnnotationDbi::select(org.Hs.eg.db, keys = ens_no_ver,
                                 columns = c("ENSEMBL", "SYMBOL"),
                                 keytype = "ENSEMBL")
mapping <- mapping[!is.na(mapping$SYMBOL) & !duplicated(mapping$ENSEMBL), ]
sym <- mapping$SYMBOL[match(ens_no_ver, mapping$ENSEMBL)]
keep <- !is.na(sym) & !duplicated(sym)
tcga_expr <- log2(fpkm[keep, ] + 1)
rownames(tcga_expr) <- sym[keep]

tcga_cox <- run_ulm_cox(tcga_expr,
                        setNames(cd$OS_days,  rownames(cd)),
                        setNames(cd$OS_event, rownames(cd)),
                        "TCGA-BRCA TNBC IHC")

# --- METABRIC TNBC (IHC) ----------------------------------------------------

cat("\n### METABRIC ###\n")
met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_sample_clinical.rds"))
met_expr  <- read_metabric_expression()  # full profile, see _config.R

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
met_expr_sub <- as.matrix(met_expr[, met_tnbc$patientId])

met_cox <- run_ulm_cox(met_expr_sub,
                       setNames(met_tnbc$OS_days,  met_tnbc$patientId),
                       setNames(met_tnbc$OS_event, met_tnbc$patientId),
                       "METABRIC TNBC IHC")

# --- Merge three cohorts ----------------------------------------------------

select <- dplyr::select  # avoid conflict with AnnotationDbi

merged <- scanb_cox %>%
  select(TF, HR_scanb = HR, p_scanb = p_value, padj_scanb = p_adj) %>%
  full_join(tcga_cox %>%
              select(TF, HR_tcga = HR, p_tcga = p_value,
                     padj_tcga = p_adj),
            by = "TF") %>%
  full_join(met_cox %>%
              select(TF, HR_metabric = HR, p_metabric = p_value,
                     padj_metabric = p_adj),
            by = "TF")

# Discovery cohort (SCAN-B): use FDR
# Validation cohorts (TCGA, METABRIC): use raw p<0.05 + concordant direction
# Rationale: limited power in external cohorts, especially TCGA (18 events)

cat(sprintf("\n### Cross-cohort summary ###\n"))
cat(sprintf("SCAN-B: %d TFs at FDR<0.05, %d at raw p<0.05\n",
            sum(merged$padj_scanb < 0.05, na.rm = TRUE),
            sum(merged$p_scanb < 0.05, na.rm = TRUE)))
cat(sprintf("TCGA:   %d TFs at FDR<0.05, %d at raw p<0.05\n",
            sum(merged$padj_tcga < 0.05, na.rm = TRUE),
            sum(merged$p_tcga < 0.05, na.rm = TRUE)))
cat(sprintf("METABRIC: %d TFs at FDR<0.05, %d at raw p<0.05\n",
            sum(merged$padj_metabric < 0.05, na.rm = TRUE),
            sum(merged$p_metabric < 0.05, na.rm = TRUE)))

# Triple significance (relaxed for external)
triple <- merged %>%
  filter(padj_scanb < 0.05, p_tcga < 0.05, p_metabric < 0.05)
cat(sprintf("\nTFs significant in all three (SCAN-B FDR<0.05 + TCGA/METABRIC p<0.05): %d\n",
            nrow(triple)))

# Concordant direction
triple_concordant <- triple %>%
  filter(sign(HR_scanb - 1) == sign(HR_tcga - 1),
         sign(HR_scanb - 1) == sign(HR_metabric - 1))
cat(sprintf("TFs with concordant direction across all cohorts: %d\n",
            nrow(triple_concordant)))

# Only direction concordance (no p-value filter on external)
direction_concordant <- merged %>%
  filter(padj_scanb < 0.05,
         !is.na(HR_tcga), !is.na(HR_metabric),
         sign(HR_scanb - 1) == sign(HR_tcga - 1),
         sign(HR_scanb - 1) == sign(HR_metabric - 1))
cat(sprintf("\nTFs with same direction in all 3 cohorts (no p on external): %d / %d SCAN-B significant\n",
            nrow(direction_concordant),
            sum(merged$padj_scanb < 0.05, na.rm = TRUE)))

cat("\nTop 20 triple-concordant TFs:\n")
print(head(triple_concordant %>% arrange(p_scanb), 20))

# --- Robust SCAN-B + METABRIC subset (consumed by figure_tf_panel.R) --------
# METABRIC has more events than TCGA (full follow-up microarray cohort), so
# the SCAN-B + METABRIC pair is the high-power validation evidence. TFs are
# "robust" if SCAN-B FDR<0.05 AND METABRIC raw p<0.05 with concordant
# direction. TCGA HR is carried along for the multi-cohort plot but not
# used as a filter (only 18 events).
robust_scanb_metabric <- merged %>%
  filter(padj_scanb < 0.05,
         !is.na(HR_metabric), !is.na(p_metabric), p_metabric < 0.05,
         sign(HR_scanb - 1) == sign(HR_metabric - 1))
cat(sprintf("\nRobust TFs (SCAN-B FDR<0.05 + METABRIC p<0.05 concordant): %d\n",
            nrow(robust_scanb_metabric)))

saveRDS(tcga_cox,             file.path(RESULTS_DIR, "tf_univariate_cox_tcga.rds"))
saveRDS(met_cox,              file.path(RESULTS_DIR, "tf_univariate_cox_metabric.rds"))
saveRDS(merged,               file.path(RESULTS_DIR, "tf_cox_merged.rds"))
saveRDS(triple_concordant,    file.path(RESULTS_DIR, "tf_cox_triple_concordant.rds"))
saveRDS(direction_concordant, file.path(RESULTS_DIR, "tf_cox_direction_concordant.rds"))
saveRDS(robust_scanb_metabric, file.path(RESULTS_DIR, "tf_robust_scanb_metabric.rds"))
write.table(robust_scanb_metabric,
            file.path(RESULTS_DIR, "tf_robust_scanb_metabric.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

write.table(merged, file.path(RESULTS_DIR, "tf_cox_merged.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(triple_concordant,
            file.path(RESULTS_DIR, "tf_cox_triple_concordant.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
# Tri-cohort direction concordance (no p cutoff on the external cohorts),
# kept as a sensitivity set. The set reported in the manuscript is
# robust_scanb_metabric above, and triple significance is the strict
# sensitivity set.
write.table(direction_concordant,
            file.path(RESULTS_DIR, "tf_cox_direction_concordant.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --- Figure: top concordant TFs ---------------------------------------------

if (nrow(triple_concordant) > 0) {
  plot_data <- triple_concordant %>%
    arrange(p_scanb) %>%
    head(20) %>%
    tidyr::pivot_longer(cols = c(HR_scanb, HR_tcga, HR_metabric),
                        names_to = "cohort", values_to = "HR") %>%
    mutate(cohort = factor(sub("HR_", "", cohort),
                           levels = c("scanb", "tcga", "metabric"),
                           labels = c("SCAN-B", "TCGA", "METABRIC")))

  # Diagnostic figure, not in the manuscript. The subtitle states the
  # triple_concordant rule and how many of its TFs are drawn.
  n_tf <- nrow(triple_concordant)
  rep_sub <- sprintf(paste0("%s with SCAN-B FDR < 0.05, unadjusted p < 0.05 in TCGA and METABRIC\n",
                            "and HR on the same side of 1 in all three (univariate Cox, ULM activity)"),
                     if (n_tf > 20) sprintf("Top 20 of %d TFs (by SCAN-B p)", n_tf)
                     else sprintf("%d TF%s", n_tf, if (n_tf == 1) "" else "s"))

  fig <- ggplot(plot_data, aes(x = HR, y = reorder(TF, -HR), color = cohort)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "#999999") +
    scale_color_manual(values = c("SCAN-B" = "#0072B2",
                                  "TCGA" = "#E69F00",
                                  "METABRIC" = "#CC79A7")) +
    labs(x = "Hazard Ratio", y = NULL,
         title = "TFs replicating across three cohorts",
         subtitle = rep_sub,
         color = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom")

  ggsave(file.path(FIGURES_DIR, "FigureS_tf_replication.png"),
         fig, width = 8, height = 7, dpi = 300)
  cat("\nFigure saved: FigureS_tf_replication.png\n")
}

cat("\nDone.\n")
