#!/usr/bin/env Rscript
# ==============================================================================
# Signature coverage table by cohort
#
# For each validation cohort, report:
#   - Platform and dataset version
#   - N patients, events, EPV (events per mappable signature gene)
#   - How many of the N_signature genes are mappable in that expression profile
#   - Which genes are missing (if any)
#
# This is Table S1 of the manuscript. It is the table that
# a reader needs to assess whether cross-cohort validation is
# testing the same signature or subsets thereof.
#
# Outputs:
#   results/coverage_table.tsv
#   results/coverage_missing_genes.tsv (long format: cohort x missing_gene)
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(org.Hs.eg.db)
  library(dplyr, warn.conflicts = FALSE)
})

log_step("=== Signature coverage by cohort ===")

# --- Load signature ---------------------------------------------------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
sig_symbols <- lasso_signature$SYMBOL
sig_ensembl <- lasso_signature$ENSEMBL
N_SIG <- length(sig_symbols)
log_step(sprintf("Signature size: %d genes", N_SIG))

# --- Helper -----------------------------------------------------------------

make_row <- function(cohort, platform, dataset_version, N, events,
                      genes_available, sig_symbols) {
  missing <- setdiff(sig_symbols, genes_available)
  n_mappable <- length(intersect(sig_symbols, genes_available))
  # Events per mappable signature gene: the score evaluated in each cohort
  # only carries the signature genes present in its expression profile
  # (METABRIC: full cBioPortal profile, read_metabric_expression()), so the
  # EPV denominator is the number of genes actually in the model.
  EPV <- round(events / n_mappable, 2)
  data.frame(
    Cohort = cohort,
    Platform = platform,
    Dataset_version = dataset_version,
    N_patients = as.integer(N),
    Events     = as.integer(events),
    EPV_per_gene = EPV,
    Genes_mappable = n_mappable,
    Coverage_pct = round(100 * n_mappable / N_SIG, 1),
    Missing_genes = paste(missing, collapse = ","),
    stringsAsFactors = FALSE
  )
}

rows <- list()

# --- SCAN-B (training platform, used as reference) -------------------------

counts_train   <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test    <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))

# Map SCAN-B columns (Ensembl) to symbols for coverage check
scanb_ens <- unique(sub("\\..*", "", c(colnames(counts_train),
                                        colnames(counts_test))))
mapping <- AnnotationDbi::select(org.Hs.eg.db, keys = scanb_ens,
                                  columns = c("ENSEMBL", "SYMBOL"),
                                  keytype = "ENSEMBL")
scanb_symbols <- unique(mapping$SYMBOL[!is.na(mapping$SYMBOL)])

rows[[length(rows) + 1]] <- make_row(
  "SCAN-B train", "RNA-seq (StringTie FPKM, adjusted gene matrix)",
  DATASET_VERSIONS$SCANB,
  nrow(counts_train), sum(metadata_train$OS_event, na.rm = TRUE),
  scanb_symbols, sig_symbols)
rows[[length(rows) + 1]] <- make_row(
  "SCAN-B test", "RNA-seq (StringTie FPKM, adjusted gene matrix)",
  DATASET_VERSIONS$SCANB,
  nrow(counts_test), sum(metadata_test$OS_event, na.rm = TRUE),
  scanb_symbols, sig_symbols)

# --- TCGA -------------------------------------------------------------------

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
cd$OS_days <- ifelse(cd$vital_status == "Dead",
                      as.numeric(cd$days_to_death),
                      as.numeric(cd$days_to_last_follow_up))
cd <- cd[!is.na(cd$OS_event) & !is.na(cd$OS_days) & cd$OS_days > 0, ]

rd <- as.data.frame(rowData(se))
tcga_symbols <- unique(rd$gene_name[!is.na(rd$gene_name)])
rows[[length(rows) + 1]] <- make_row(
  "TCGA TNBC IHC", "RNA-seq (fpkm_unstrand, GDC)",
  DATASET_VERSIONS$TCGA,
  nrow(cd), sum(cd$OS_event), tcga_symbols, sig_symbols)

# --- METABRIC ---------------------------------------------------------------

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
met_tnbc <- met_tnbc[!is.na(met_tnbc$OS_event) &
                      !is.na(met_tnbc$OS_MONTHS), ]
common <- intersect(met_tnbc$patientId, colnames(met_expr))
met_tnbc <- met_tnbc[met_tnbc$patientId %in% common, ]

metabric_symbols <- rownames(met_expr)
rows[[length(rows) + 1]] <- make_row(
  "METABRIC TNBC IHC", "Microarray (Illumina HT-12)",
  DATASET_VERSIONS$METABRIC,
  nrow(met_tnbc), sum(met_tnbc$OS_event),
  metabric_symbols, sig_symbols)

# --- FUSCC ------------------------------------------------------------------

fuscc_expr_path <- file.path(DATA_DIR, "FUSCC-TNBC",
                              "FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv")
if (file.exists(fuscc_expr_path)) {
  # Read only the first column (gene symbols) with a streaming read
  con <- file(fuscc_expr_path, "r")
  header <- readLines(con, n = 1)   # discard header
  lines <- readLines(con)
  close(con)
  fuscc_symbols <- unique(sub("\t.*$", "", lines))
  # Read validation_fuscc.tsv for canonical N/events (already computed)
  fuscc_val_path <- file.path(RESULTS_DIR, "validation_fuscc.tsv")
  if (file.exists(fuscc_val_path)) {
    fv <- read.table(fuscc_val_path, header = TRUE, sep = "\t",
                      stringsAsFactors = FALSE)
    n_patients <- as.integer(fv$N[1])
    n_events   <- as.integer(fv$Events[1])
  } else {
    n_patients <- NA_integer_
    n_events   <- NA_integer_
  }
  rows[[length(rows) + 1]] <- make_row(
    "FUSCC-TNBC (RFS)", "RNA-seq (FPKM, hg38)",
    DATASET_VERSIONS$FUSCC,
    n_patients, n_events, fuscc_symbols, sig_symbols)
} else {
  log_step("FUSCC data not present; skipping")
}

# --- Wang 2024 --------------------------------------------------------------
# Gene symbols from the bulk count matrix. N and OS events from the aggregate
# primary row of wang_validation.tsv (no per-patient data read here).

wang_bulk_path <- file.path(DATA_DIR, "Wang2024", "bulk_count.RDS")
wang_val_path  <- file.path(RESULTS_DIR, "wang_validation.tsv")
if (file.exists(wang_bulk_path) && file.exists(wang_val_path)) {
  wang_symbols <- rownames(readRDS(wang_bulk_path))
  wv <- read.delim(wang_val_path, stringsAsFactors = FALSE)
  wv <- wv[wv$analysis == "primary", ]
  stopifnot(nrow(wv) == 1)
  rows[[length(rows) + 1]] <- make_row(
    "Wang 2024", "RNA-seq (Salmon counts, log2 CPM+1)",
    DATASET_VERSIONS$Wang2024,
    wv$n, wv$events, wang_symbols, sig_symbols)
} else {
  log_step("Wang 2024 data or wang_validation.tsv not present, skipping")
}

# --- Assemble and save ------------------------------------------------------

coverage_tbl <- do.call(rbind, rows)
rownames(coverage_tbl) <- NULL
log_step("Coverage table:")
print(coverage_tbl[, c("Cohort", "Platform", "N_patients", "Events",
                        "Genes_mappable", "Coverage_pct")])

write.table(coverage_tbl[, setdiff(names(coverage_tbl), "Missing_genes")],
            file.path(RESULTS_DIR, "coverage_table.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Long format: cohort x missing_gene
missing_long <- do.call(rbind, lapply(seq_len(nrow(coverage_tbl)), function(i) {
  mg <- coverage_tbl$Missing_genes[i]
  if (!nzchar(mg)) return(NULL)
  genes <- strsplit(mg, ",")[[1]]
  data.frame(Cohort = coverage_tbl$Cohort[i], Missing_gene = genes,
             stringsAsFactors = FALSE)
}))
if (!is.null(missing_long)) {
  write.table(missing_long,
              file.path(RESULTS_DIR, "coverage_missing_genes.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  log_step(sprintf("Wrote %d missing-gene entries across cohorts",
                   nrow(missing_long)))
}

log_step("Done.")
