#!/usr/bin/env Rscript
# ==============================================================================
# Batch effect QC across SCAN-B / TCGA / METABRIC
#
# Rationale: the QC covers two RNA-seq cohorts (SCAN-B test, TCGA) and one
# microarray cohort (METABRIC), and documents whether cohort/platform
# dominates variance over biological signal.
#
# This script does NOT apply ComBat (the pipeline keeps per-cohort z-score
# by design, see section 4 of pipeline.R). Instead it provides objective
# evidence that the cohort effect, after per-cohort z-scoring on the LASSO
# signature genes, does not dominate the outcome signal.
#
# Outputs:
#   - results/batch_pca_variance.tsv: variance explained by cohort vs event
#   - figures/FigureS_batch_pca.png: PCA plot colored by cohort and by event
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(survival)
  library(dplyr, warn.conflicts = FALSE)
  library(ggplot2)
  library(patchwork)
  library(org.Hs.eg.db)
})

log_step("=== Batch effect QC ===")

# --- Load LASSO signature and per-cohort expression -------------------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
sig_symbols     <- lasso_signature$SYMBOL
log_step(sprintf("LASSO signature: %d genes", length(sig_symbols)))

# SCAN-B test (already log2)
counts_test    <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
assert_scale(as.matrix(counts_test), "log2")

scanb_ens  <- sub("\\..*", "", colnames(counts_test))
mapping <- AnnotationDbi::select(org.Hs.eg.db, keys = scanb_ens,
                                  columns = c("ENSEMBL", "SYMBOL"),
                                  keytype = "ENSEMBL")
mapping <- mapping[!is.na(mapping$SYMBOL) & !duplicated(mapping$ENSEMBL), ]
sym <- mapping$SYMBOL[match(scanb_ens, mapping$ENSEMBL)]
keep <- !is.na(sym) & sym %in% sig_symbols & !duplicated(sym)
scanb_mat_raw <- as.matrix(counts_test[, keep])
colnames(scanb_mat_raw) <- sym[keep]
scanb_mat <- scale(scanb_mat_raw)  # per-cohort z-score
log_step(sprintf("SCAN-B test: %d samples x %d signature genes",
                 nrow(scanb_mat), ncol(scanb_mat)))

# TCGA
log_dataset("TCGA")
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
cd$OS_event <- ifelse(cd$vital_status == "Dead", 1, 0)
cd <- cd[!is.na(cd$OS_event), ]

fpkm <- assay(se, "fpkm_unstrand")[, rownames(cd)]
rd <- as.data.frame(rowData(se))
sym_tcga <- rd$gene_name[match(rownames(fpkm), rownames(rd))]
keep_tcga <- !is.na(sym_tcga) & sym_tcga %in% sig_symbols &
             !duplicated(sym_tcga)
tcga_mat_raw <- t(log2(fpkm[keep_tcga, ] + 1))
colnames(tcga_mat_raw) <- sym_tcga[keep_tcga]
assert_scale(tcga_mat_raw, "log2")
tcga_mat <- scale(tcga_mat_raw)
log_step(sprintf("TCGA: %d samples x %d signature genes",
                 nrow(tcga_mat), ncol(tcga_mat)))

# METABRIC (full cBioPortal profile, log2 intensity, scale() z-scores each
# gene within the cohort)
log_dataset("METABRIC")
met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC",
                                "metabric_sample_clinical.rds"))
met_expr  <- read_metabric_expression()
met_clin <- merge(met_clin,
                  met_sclin[, c("patientId", "PR_STATUS", "HER2_STATUS")],
                  by = "patientId", all.x = TRUE)
met_tnbc <- met_clin %>% filter(ER_IHC == "Negative",
                                 PR_STATUS == "Negative",
                                 HER2_STATUS == "Negative")
met_tnbc$OS_event <- as.integer(
  gsub(".*:(\\w+)", "\\1", met_tnbc$OS_STATUS) == "DECEASED")
met_tnbc <- met_tnbc[!is.na(met_tnbc$OS_event), ]
common <- intersect(met_tnbc$patientId, colnames(met_expr))
met_tnbc <- met_tnbc[met_tnbc$patientId %in% common, ]

avail_met <- intersect(sig_symbols, rownames(met_expr))
met_mat_raw <- t(as.matrix(met_expr[avail_met, met_tnbc$patientId]))
assert_scale(met_mat_raw, "log2")
met_mat <- scale(met_mat_raw)
log_step(sprintf("METABRIC: %d samples x %d signature genes",
                 nrow(met_mat), ncol(met_mat)))

# --- Combine on common genes ------------------------------------------------

common_genes <- Reduce(intersect, list(colnames(scanb_mat),
                                        colnames(tcga_mat),
                                        colnames(met_mat)))
log_step(sprintf("Common signature genes across cohorts: %d",
                 length(common_genes)))

# Two combined matrices: raw (log2 scale per cohort, no normalisation) and
# post per-cohort z-score. Comparing them shows whether the cohort effect
# exists in the raw data and whether z-scoring removes it.
mat_raw <- rbind(
  scanb_mat_raw[, common_genes, drop = FALSE],
  tcga_mat_raw[,  common_genes, drop = FALSE],
  met_mat_raw[,   common_genes, drop = FALSE]
)
mat_z <- rbind(
  scanb_mat[, common_genes, drop = FALSE],
  tcga_mat[,  common_genes, drop = FALSE],
  met_mat[,   common_genes, drop = FALSE]
)
cohort <- factor(c(rep("SCAN-B test", nrow(scanb_mat)),
                    rep("TCGA TNBC",   nrow(tcga_mat)),
                    rep("METABRIC TNBC", nrow(met_mat))),
                  levels = c("SCAN-B test", "TCGA TNBC", "METABRIC TNBC"))
event  <- c(metadata_test$OS_event, cd$OS_event, met_tnbc$OS_event)

# --- PCA (two conditions) ---------------------------------------------------
# PCA #1: raw log2 (each cohort kept on its own scale). Shows the batch
#         effect before any correction.
# PCA #2: per-cohort z-score. This is what the pipeline actually feeds to
#         the scorer, so it shows the residual batch effect after the
#         implicit correction.

r2 <- function(y, x) summary(lm(y ~ x))$r.squared

compute_pca_tbl <- function(mat, condition_label) {
  pca <- prcomp(mat, center = TRUE, scale. = FALSE)
  ve  <- (pca$sdev^2) / sum(pca$sdev^2)
  log_step(sprintf("[%s] PC1 var=%.1f%%, PC2 var=%.1f%%",
                   condition_label, 100 * ve[1], 100 * ve[2]))
  tbl <- data.frame(
    Condition  = condition_label,
    PC         = c("PC1", "PC2"),
    var_explained_pct = round(100 * ve[1:2], 2),
    r2_cohort = round(c(r2(pca$x[, 1], cohort),
                         r2(pca$x[, 2], cohort)), 4),
    r2_event  = round(c(r2(pca$x[, 1], factor(event)),
                         r2(pca$x[, 2], factor(event))), 4)
  )
  tbl$cohort_dominates <- tbl$r2_cohort > tbl$r2_event
  list(pca = pca, var_exp = ve, tbl = tbl)
}

res_raw <- compute_pca_tbl(mat_raw, "raw_log2")
res_z   <- compute_pca_tbl(mat_z,   "per_cohort_zscore")

variance_tbl <- rbind(res_raw$tbl, res_z$tbl)
log_step("Variance explained per PC (both conditions):")
print(variance_tbl)

write.table(variance_tbl,
            file.path(RESULTS_DIR, "batch_pca_variance.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --- Figure: 2x2 panel (condition x colour) ---------------------------------
# Row 1: raw log2, cohort-coloured | event-coloured
# Row 2: z-scored, cohort-coloured | event-coloured

df_raw <- data.frame(PC1 = res_raw$pca$x[, 1], PC2 = res_raw$pca$x[, 2],
                     cohort = cohort, event = factor(event,
                                                      labels = c("alive","event")))
df <- data.frame(PC1 = res_z$pca$x[, 1], PC2 = res_z$pca$x[, 2],
                 cohort = cohort, event = factor(event,
                                                  labels = c("alive","event")))
var_exp <- res_z$var_exp

OI_BLUE <- "#0072B2"; OI_ORANGE <- "#E69F00"; OI_PURPLE <- "#CC79A7"
OI_GREY <- "#999999"; OI_RED    <- "#D55E00"

# Printed at 0.95 of the text width (about 15 cm). An 8 in canvas with
# base_size 11 keeps axis text above 6 pt in print.
SUP2 <- intToUtf8(178)  # superscript 2 for R2
COHORT_LABELS <- c("SCAN-B test" = "SCAN-B test", "TCGA TNBC" = "TCGA",
                   "METABRIC TNBC" = "METABRIC")
EVENT_LABELS  <- c("alive" = "No OS event", "event" = "OS event")

theme_pca <- function() {
  theme_minimal(base_size = 11) +
    theme(legend.position = "bottom",
          legend.margin = margin(t = -4),
          panel.grid.minor = element_blank(),
          axis.text = element_text(color = "#333333"),
          plot.title = element_text(face = "bold", size = rel(1)),
          plot.subtitle = element_text(size = rel(0.85), color = "#333333",
                                       lineheight = 1.1),
          plot.title.position = "plot")
}

make_panel <- function(df_i, tbl_i, ve_i, title_prefix) {
  var_line <- sprintf("PC1 %.1f%%, PC2 %.1f%% of variance,",
                      100 * ve_i[1], 100 * ve_i[2])
  fig_c <- ggplot(df_i, aes(PC1, PC2, color = cohort)) +
    geom_point(alpha = 0.7, size = 1.1) +
    scale_color_manual(values = c("SCAN-B test" = OI_BLUE,
                                   "TCGA TNBC" = OI_ORANGE,
                                   "METABRIC TNBC" = OI_PURPLE),
                       labels = COHORT_LABELS) +
    labs(title = sprintf("%s, coloured by cohort", title_prefix),
         subtitle = sprintf("%s\ncohort R%s PC1 = %.3f, PC2 = %.3f",
                            var_line, SUP2,
                            tbl_i$r2_cohort[1], tbl_i$r2_cohort[2]),
         x = sprintf("PC1 (%.1f%%)", 100 * ve_i[1]),
         y = sprintf("PC2 (%.1f%%)", 100 * ve_i[2]), color = NULL) +
    guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    theme_pca()
  fig_e <- ggplot(df_i, aes(PC1, PC2, color = event)) +
    geom_point(alpha = 0.7, size = 1.1) +
    scale_color_manual(values = c("alive" = OI_GREY, "event" = OI_RED),
                       labels = EVENT_LABELS) +
    labs(title = sprintf("%s, coloured by OS event", title_prefix),
         subtitle = sprintf("%s\nOS event R%s PC1 = %.3f, PC2 = %.3f",
                            var_line, SUP2,
                            tbl_i$r2_event[1], tbl_i$r2_event[2]),
         x = sprintf("PC1 (%.1f%%)", 100 * ve_i[1]),
         y = sprintf("PC2 (%.1f%%)", 100 * ve_i[2]), color = NULL) +
    guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    theme_pca()
  fig_c + fig_e
}

panel_raw <- make_panel(df_raw, subset(variance_tbl, Condition == "raw_log2"),
                         res_raw$var_exp, "Native scale")
panel_z   <- make_panel(df,     subset(variance_tbl,
                                        Condition == "per_cohort_zscore"),
                         res_z$var_exp, "Per-cohort z-score")

panel <- panel_raw / panel_z
ggsave(file.path(FIGURES_DIR, "FigureS_batch_pca.png"),
       panel, width = 8, height = 7.6, dpi = 300)

log_step(sprintf("Saved: %s",
                 file.path(FIGURES_DIR, "FigureS_batch_pca.png")))
log_step("Done.")
