#!/usr/bin/env Rscript
# ==============================================================================
# CONSORT-like patient flow diagram of the TNBC-19 analysis
# Shows cohort derivation, exclusions, and EPV for each analysis step
#
# Genes shown in the "N-gene signature" node and the coverage per external
# cohort are read dynamically from results/ so the figure never drifts from
# the current pipeline outputs:
#   - results/lasso_signature.rds  -> $SYMBOL (gene list)
#   - results/uv_cox_results.rds   -> genes tested and genes at raw
#                                     p < UV_PVAL (derivation screen)
#   - results/coverage_table.tsv   -> Genes_mappable / Coverage_pct per cohort
#                                     (+ EPV_per_gene for METABRIC)
# The TCGA-BRCA starting count is read from data/TCGA/tcga_brca_ihc.rds.
#
# Output: figures/FigureS_consort_flow.png (supplementary figure)
# ==============================================================================

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

source(file.path(here::here(), "scripts", "_config.R"))

# --- Dynamic inputs ---------------------------------------------------------
sig <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
n_sig <- length(sig$SYMBOL)

# Wrap the gene list at 5 genes per line (per_line below) so the node box
# stays compact.
wrap_genes <- function(symbols, per_line = 6L) {
  chunks <- split(symbols, ceiling(seq_along(symbols) / per_line))
  paste(vapply(chunks, paste, character(1), collapse = ", "),
        collapse = "\\n")
}
genes_str <- wrap_genes(sig$SYMBOL, per_line = 5L)

# Screening counts from the univariate Cox table of the training set. The
# derivation (derive_tnbc19 in derivation.R) keeps the genes at raw
# p < UV_PVAL and takes the lambda whose gene count is closest to
# TARGET_NGENES. The size of the resulting panel is n_sig.
uv <- readRDS(file.path(RESULTS_DIR, "uv_cox_results.rds"))
n_genes_scr <- format(nrow(uv), big.mark = ",")
n_raw <- format(sum(uv$pvalue < UV_PVAL, na.rm = TRUE), big.mark = ",")

# Coverage per external cohort (genes mappable out of the signature).
cov_tab <- read.table(file.path(RESULTS_DIR, "coverage_table.tsv"),
                      sep = "\t", header = TRUE, check.names = FALSE,
                      stringsAsFactors = FALSE)

get_cov <- function(cohort_name) {
  row <- cov_tab[cov_tab$Cohort == cohort_name, , drop = FALSE]
  if (nrow(row) == 0L) {
    return(sprintf("coverage n/a (missing in coverage_table.tsv)"))
  }
  sprintf("coverage %d/%d genes (%.1f%%)",
          row$Genes_mappable[1], n_sig, row$Coverage_pct[1])
}

tcga_cov   <- get_cov("TCGA TNBC IHC")
met_cov    <- get_cov("METABRIC TNBC IHC")
# METABRIC carries only the mappable subset, so its EPV denominator is the
# number of mapped genes (EPV_per_gene in coverage_table.tsv).
met_row <- cov_tab[cov_tab$Cohort == "METABRIC TNBC IHC", , drop = FALSE]
met_epv <- if (nrow(met_row) == 1L) {
  sprintf("EPV = %d/%d = %.1f", met_row$Events, met_row$Genes_mappable,
          met_row$EPV_per_gene)
} else {
  "EPV = events/mapped genes"
}
fuscc_cov  <- get_cov("FUSCC-TNBC (RFS)")
wang_cov   <- get_cov("Wang 2024")
scanb_tr_cov <- get_cov("SCAN-B train")
scanb_te_cov <- get_cov("SCAN-B test")

# TCGA-BRCA patients with BCR clinical data (IHC table, one row per patient)
tcga_ihc   <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_ihc.rds"))
n_tcga_bcr <- format(length(unique(tcga_ihc$patient_id)), big.mark = ",")

# --- Build diagram ----------------------------------------------------------
# Layout: the SCAN-B chain runs down the centre, the hold-out test box sits
# beside the signature (its dashed arrow is horizontal), and the external
# cluster is three boxes wide (TCGA, METABRIC, FUSCC above Wang). Dashed
# arrows mark where the signature is evaluated, as the legend under the
# diagram says. The figure is printed at 0.9 of the text width (about
# 14.4 cm), so the layout is kept compact to hold the node text above 6 pt in
# print, and ratio = 1.32 (height/width) keeps it within one page with its
# caption.
NODE_FS <- 12
flow <- grViz(sprintf("
digraph consort {
  graph [rankdir=TB, fontname='Helvetica', bgcolor='white',
         nodesep=0.22, ranksep=0.24, splines=ortho, pad=0.08, ratio=1.32,
         label='Dashed arrows: the signature is applied to the SCAN-B test set and to the external cohorts',
         labelloc='b', labeljust='c', fontsize=%d, fontcolor='#333333']
  node  [shape=box, style='rounded,filled', fontname='Helvetica',
         fontsize=%d, color='#0072B2', fillcolor='#E8F4FD',
         fontcolor='#000000', penwidth=1.5, margin='0.10,0.05', height=0.3]
  edge  [color='#555555', penwidth=1.2, arrowsize=0.7,
         fontname='Helvetica', fontsize=%d]

  // ========== DISCOVERY: SCAN-B ==========
  subgraph cluster_discovery {
    label='DISCOVERY COHORT';
    color='#0072B2'; fontname='Helvetica'; fontsize=%d; style='rounded';
    fontcolor='#0072B2'; labelloc='t'; margin=8;

    scanb_total [label='SCAN-B 2022 release\\n9,206 samples\\n(Staaf et al., npj Breast Cancer 2022)',
                 fillcolor='#CCE5FF']
    scanb_tnbc  [label='TNBC by IHC (ClinGroup = TNBC)\\n874 samples from 715 unique patients']
    scanb_dedup [label='Remove technical replicates\\n(keep the lowest duplication fraction)\\n715 patients',
                 fillcolor='#CCE5FF']
    scanb_genes [label='Gene filtering\\ngenes with zero expression in > 20%% of samples removed\\nprotein-coding genes kept (org.Hs.eg.db)\\n%s genes retained']
    scanb_split [label='Training/test split (80/20, seed 55)',
                 fillcolor='#CCE5FF']
  }

  // ========== DISCOVERY: training and test ==========
  scanb_train [label='SCAN-B training (OS)\\nn = 572, events = 164 (28.7%%)\\nEPV = 164/%d = 8.6\\n%s',
               fillcolor='#FFF2CC', color='#E69F00']
  scanb_test  [label='SCAN-B test (OS)\\nn = 143, events = 32 (22.4%%)\\nEPV = 32/%d = 1.7\\n%s',
               fillcolor='#FFF2CC', color='#E69F00']

  // ========== FEATURE SELECTION ==========
  uv_cox   [label='Univariate Cox screening\\n%s genes, %s at raw p < %.2f',
            fillcolor='#E8F4E8', color='#009E73']
  lasso    [label='LASSO-Cox path, age unpenalised\\npenalty at the path point with the\\ngene count closest to %d',
            fillcolor='#E8F4E8', color='#009E73']
  signature [label='%d-gene signature\\n%s',
               fillcolor='#E8F4E8', color='#009E73']
  {rank=same; signature; scanb_test}

  // ========== EXTERNAL VALIDATION ==========
  subgraph cluster_ext {
    label='EXTERNAL VALIDATION (IHC-unified TNBC)';
    color='#D55E00'; fontname='Helvetica'; fontsize=%d; style='rounded';
    fontcolor='#D55E00'; labelloc='b'; margin=8;

    tcga_start  [label='TCGA-BRCA (GDC)\\n%s patients\\n(TCGAbiolinks clinical data)']
    tcga_filter [label='Exclude:\\n- Non-primary tumour\\n- Missing IHC (ER, PR, HER2)\\n- ER+, PR+ or HER2+ by IHC\\n- Missing survival',
                 fillcolor='#FFE5E5']
    tcga_final  [label='TCGA, TNBC by IHC (OS)\\nn = 115, events = 18 (15.7%%)\\nEPV = 18/%d = 0.95\\n%s',
                 fillcolor='#FFE5E5', color='#D55E00']

    met_start   [label='METABRIC (cBioPortal)\\n2,509 patients']
    met_filter  [label='Exclude:\\n- ER+, PR+ or HER2+ by IHC\\n- Missing survival',
                 fillcolor='#FFE5E5']
    met_final   [label='METABRIC, TNBC by IHC (OS)\\nn = 276, events = 146 (52.9%%)\\n%s\\n%s',
                 fillcolor='#FFE5E5', color='#D55E00']

    fuscc_final [label='FUSCC (RFS, figshare)\\nn = 357, events = 49 (13.7%%)\\nEPV = 49/%d = 2.6\\n%s',
                 fillcolor='#FFE5E5', color='#D55E00']

    wang_final  [label='Wang (OS, Zenodo)\\n94 samples (92 patients)\\n2 relapse samples without\\nOS excluded\\nn = 92, events = 21 (22.8%%)\\nEPV = 21/%d = 1.1\\n%s',
                 fillcolor='#FFE5E5', color='#D55E00']
    // Column order TCGA, METABRIC, then FUSCC above Wang, so the cluster is
    // three boxes wide instead of four.
    {rank=same; tcga_start; met_start; fuscc_final}
    tcga_start -> met_start -> fuscc_final [style=invis]
    fuscc_final -> wang_final [style=invis]
  }

  // Edges
  scanb_total -> scanb_tnbc
  scanb_tnbc  -> scanb_dedup
  scanb_dedup -> scanb_genes
  scanb_genes -> scanb_split
  scanb_split -> scanb_train
  scanb_split -> scanb_test

  scanb_train -> uv_cox
  uv_cox -> lasso
  lasso -> signature
  signature -> scanb_test [style=dashed]

  signature -> tcga_start  [style=dashed]
  tcga_start -> tcga_filter
  tcga_filter -> tcga_final

  signature -> met_start [style=dashed]
  met_start -> met_filter
  met_filter -> met_final

  signature -> fuscc_final [style=dashed]

  signature -> wang_final [style=dashed]
}
",
  NODE_FS - 1L, NODE_FS, NODE_FS - 1L, NODE_FS,
  n_genes_scr,
  n_sig, scanb_tr_cov,
  n_sig, scanb_te_cov,
  n_genes_scr, n_raw, UV_PVAL,
  TARGET_NGENES,
  n_sig, genes_str,
  NODE_FS,
  n_tcga_bcr,
  n_sig, tcga_cov,
  met_epv, met_cov,
  n_sig, fuscc_cov,
  n_sig, wang_cov
))

svg <- export_svg(flow)
out_png <- file.path(FIGURES_DIR, "FigureS_consort_flow.png")
# Natural size of the layout in points, to keep the aspect ratio and to report
# the printed font size at 0.9 of a 16 cm text width.
svg_w <- as.numeric(sub("pt", "", regmatches(svg, regexpr("(?<=width=\")[0-9.]+pt", svg, perl = TRUE))))
svg_h <- as.numeric(sub("pt", "", regmatches(svg, regexpr("(?<=height=\")[0-9.]+pt", svg, perl = TRUE))))
png_w <- 2400
rsvg_png(charToRaw(svg), out_png, width = png_w,
         height = round(png_w * svg_h / svg_w))
cat(sprintf("Layout %.0f x %.0f pt (height/width %.2f), node text at 14.4 cm: %.1f pt\n",
            svg_w, svg_h, svg_h / svg_w, NODE_FS * (0.9 * 16 / 2.54 * 72) / svg_w))

cat(sprintf("Saved: %s\n", out_png))
cat(sprintf("Signature (%d genes): %s\n",
            n_sig, paste(sig$SYMBOL, collapse = ", ")))
cat("Coverage per cohort:\n")
print(cov_tab[, c("Cohort", "Genes_mappable", "Coverage_pct")])
