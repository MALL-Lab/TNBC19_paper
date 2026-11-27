#!/usr/bin/env Rscript
# ==============================================================================
# Shared configuration: paths, seed, dataset versions, scale assertions
#
# Sourced by most analysis scripts. Centralizes:
#   - PROJECT_ROOT, DATA_DIR, RESULTS_DIR, FIGURES_DIR
#   - SEED (single value for all stochastic operations)
#   - Dataset version manifest
#   - assert_scale() helper for QC at every matrix load
#   - read_metabric_expression() and the fixed 7-gene subset MET7_GENES
#   - load_collectri_snapshot() (versioned CollecTRI snapshot, SHA-256 checked)
#
# Usage at the top of an analysis script:
#   source(file.path(here::here(), "scripts", "_config.R"))
# ==============================================================================

# PROJECT_ROOT is the folder that holds the .here marker, which here::here()
# finds from the working directory. Every path of the analysis is relative to
# it. The input data are in data/ under it, or in the folder named by the
# environment variable TNBC19_DATA_DIR. An empty TNBC19_DATA_DIR counts as
# unset, as in build_paper.sh.
PROJECT_ROOT <- here::here()
DATA_DIR     <- local({
  d <- Sys.getenv("TNBC19_DATA_DIR")
  if (nzchar(d)) d else file.path(PROJECT_ROOT, "data")
})
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")
FIGURES_DIR  <- file.path(PROJECT_ROOT, "figures")
SCRIPTS_DIR  <- file.path(PROJECT_ROOT, "scripts")

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

# --- Single source of truth for randomness ----------------------------------
SEED <- 55L

# --- Dataset version manifest -----------------------------------------------
# Whenever a dataset is updated, change the version string here AND re-run
# the full pipeline. Scripts log their dataset version on load.
DATASET_VERSIONS <- list(
  SCANB    = "2022 release (FPKM, 9206 samples, n=874 TNBC post-filter)",
  TCGA     = "GDC Data Release 45.0 (fpkm_unstrand SE) + curated IHC TNBC subset",
  METABRIC = paste("cBioPortal brca_metabric_mrna (Illumina HT-12 v3, full",
                   "profile, 19,850 genes, portal v7.2.0, study importDate",
                   "2026-01-05, retrieved 2026-10-25) + sample IHC clinical",
                   "(TNBC by ER/PR/HER2 IHC)"),
  FUSCC    = "figshare 10.6084/m9.figshare.19783498.v5 (FPKM, n=357 TNBC)",
  Wang2024 = "Zenodo 10.5281/zenodo.14204217 (Salmon counts, n=92 TNBC with OS)"
)

# --- Multiple-testing policy ------------------------------------------------
# p-values reported as findings are BH-adjusted. The univariate Cox
# pre-filter of the signature derivation keeps raw p < UV_PVAL, the screen of
# the procedure that produced the frozen panel (FROZEN_SIGNATURE.md). It only
# narrows the LASSO input and is not an inferential claim. The count at BH
# FDR < FDR_SCREENING is reported as a descriptive result of the univariate
# associations and is a screening variant in sensitivity_screening.R.
UV_PVAL       <- 0.05
FDR_SCREENING <- 0.10
FDR_REPORTING <- 0.05

# --- Bootstrap policy -------------------------------------------------------
# Minimum N for reporting bootstrap CIs. Lower values are not allowed in
# production scripts (fewer replicates give unstable percentile CIs).
N_BOOT_MIN <- 1000L

# --- Hyperparameters --------------------------------------------------------
TRAIN_FRAC          <- 0.8
ZERO_FRAC_THRESHOLD <- 0.20
NFOLDS_CV           <- 10
TARGET_NGENES       <- 20  # derivation target: the lambda on the cv.glmnet
                            # path whose number of non-zero gene coefficients
                            # is closest to 20, the largest lambda on ties
                            # (derive_tnbc19 in derivation.R). On the SCAN-B
                            # training set the closest count on the path is
                            # 19, which names the signature TNBC-19. This
                            # value drives the re-derivations (nested CV,
                            # sensitivities), not the frozen panel.
N_SIGNATURE_GENES   <- 19L  # size of the frozen panel (frozen_lasso19.tsv)

# --- Frozen signature panel -------------------------------------------------
# frozen_lasso19.tsv (19 genes, betas in z-units of SCAN-B train) and
# frozen_lasso19_age.tsv (unpenalised Age coefficient) come from a
# univariate Cox screen at raw p < 0.05 (2,344 genes), z-score with the
# training mean and SD, cv.glmnet with explicit foldid and seed 55, and the
# lambda rule of FROZEN_SIGNATURE.md. lambda.1se keeps no gene on this fit,
# so the rule takes the lambda whose gene count is closest to
# TARGET_NGENES = 20, which gives 19 genes. The panel was frozen on
# 2026-08-05. derive_tnbc19() implements that procedure and reproduces the
# panel to machine precision. pipeline.R stops if the derivation of the run
# does not reproduce it and, when FREEZE_SIGNATURE is TRUE, applies the
# frozen genes and coefficients to every cohort. Provenance and checksums:
# FROZEN_SIGNATURE.md.
FREEZE_SIGNATURE      <- TRUE
FROZEN_SIGNATURE_PATH <- file.path(PROJECT_ROOT, "frozen_lasso19.tsv")
FROZEN_AGE_PATH       <- file.path(PROJECT_ROOT, "frozen_lasso19_age.tsv")
# SHA-256 of both files (LF line endings fixed by .gitattributes)
FROZEN_SIGNATURE_SHA256 <- "e50d1fec7648763b942815cc164ea68126409ed2a87ecb6d4cad88e94becad7d"
FROZEN_AGE_SHA256       <- "9e52fde37a1afd99b3c55492b3f007403e0d7119f59c6b5ca69517763bcb4c40"

# --- Scale assertion --------------------------------------------------------
# Stop the pipeline if a matrix is loaded on an unexpected scale. Catches
# cases where someone re-runs a script after changing the dataset release.
assert_scale <- function(mat, expected = c("log2", "raw", "zscore",
                                            "microarray_z")) {
  expected <- match.arg(expected)
  m <- max(mat, na.rm = TRUE)
  ok <- switch(expected,
    log2          = m < 25,
    raw           = m > 100,
    zscore        = abs(m) < 20,
    microarray_z  = abs(m) < 20
  )
  if (!ok) {
    stop(sprintf("Scale mismatch: max=%.2f incompatible with expected '%s'",
                 m, expected))
  }
  invisible(TRUE)
}

# --- Logger -----------------------------------------------------------------
# Minimal structured log used by every script header.
log_step <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
}

log_dataset <- function(name) {
  v <- DATASET_VERSIONS[[name]]
  if (is.null(v)) stop(sprintf("Unknown dataset: %s", name))
  log_step(sprintf("Dataset %s: %s", name, v))
}

# --- p-value label for figures ----------------------------------------------
# Same rule as the text: "p < 0.001" below 0.001, otherwise 2 significant
# digits. signif() first, so a value just below a decade keeps 2 significant
# digits (0.0999 gives "0.10", not "0.100").
format_p <- function(p) {
  if (p < 0.001) "p < 0.001" else
    paste("p =", formatC(signif(p, 2), digits = 2, format = "fg", flag = "#"))
}

# --- METABRIC expression ----------------------------------------------------
# Full cBioPortal profile brca_metabric_mrna (19,850 genes x 1,980 samples,
# HUGO symbols as row names). It carries 18 of the 19 signature genes
# (HNRNPH2 is absent). cBioPortal writes open reading frame symbols in upper
# case (C19ORF33), so they are put back in HGNC case (C19orf33) on load. No
# other symbol is changed: no aliases or synonyms, as in the other cohorts.
METABRIC_EXPR_PATH <- file.path(DATA_DIR, "METABRIC",
                                "metabric_expression_full.rds")
# SHA-256 of the full-profile copy analysed (see data_prep/README.md)
METABRIC_EXPR_SHA256 <- "4acb9a0027af72fb2a85c1cd1e8eee1e2d82f21367f647c6fe4ff8078480ee8c"

# SHA-256 of a file's bytes (digest if installed, otherwise openssl)
file_sha256 <- function(path) {
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(file = path, algo = "sha256"))
  }
  if (requireNamespace("openssl", quietly = TRUE)) {
    # raw = TRUE: read the bytes as they are, without compression detection
    con <- file(path, open = "rb", raw = TRUE)
    on.exit(close(con), add = TRUE)
    return(as.vector(as.character(openssl::sha256(con))))  # drop "hash" class
  }
  stop("Neither digest nor openssl is installed: cannot verify ", path)
}

read_metabric_expression <- function() {
  if (!file.exists(METABRIC_EXPR_PATH)) {
    stop(sprintf("METABRIC expression not found: %s", METABRIC_EXPR_PATH))
  }
  sha <- file_sha256(METABRIC_EXPR_PATH)
  if (!identical(sha, METABRIC_EXPR_SHA256)) {
    stop(sprintf("METABRIC expression SHA-256 mismatch for %s: got %s, expected %s",
                 METABRIC_EXPR_PATH, sha, METABRIC_EXPR_SHA256))
  }
  expr <- readRDS(METABRIC_EXPR_PATH)
  orf <- grepl("^C[0-9XY]+ORF[0-9]+$", rownames(expr))
  rownames(expr)[orf] <- sub("ORF", "orf", rownames(expr)[orf])
  log_step(sprintf("METABRIC expression: %d genes x %d samples (%d orf symbols normalised), SHA-256 verified, from %s",
                   nrow(expr), ncol(expr), sum(orf), METABRIC_EXPR_PATH))
  expr
}

# MET7_GENES is a fixed 7-gene subset of TNBC-19, scored with its frozen
# coefficients as a sensitivity analysis (metabric_7gene_analysis.R,
# metabric_7vs18.R) and as a secondary panel in the Wang cohort
# (wang_validation.R, secondary analysis 5 of section 6). Section 9 of
# wang_validation.R also scores it in METABRIC.
MET7_GENES <- c("CDH17", "RBM3", "CD79A", "PRSS35", "GBP2", "HEYL", "TNFAIP8L1")

# --- CollecTRI snapshot -----------------------------------------------------
# Prior knowledge is read from a dated snapshot versioned with the paper
# and is never downloaded at run time. The SHA-256 pins the exact file:
# replacing the snapshot requires updating both the file name and the hash
# here.
COLLECTRI_SNAPSHOT <- file.path(PROJECT_ROOT, "prior_knowledge",
                                "collectri_human_2026-08-05.rds")
COLLECTRI_SHA256   <- "5d2946a32e23cf679bd99c886dfbca63e1e369cff4650ae053320487f089fe38"

load_collectri_snapshot <- function() {
  if (!file.exists(COLLECTRI_SNAPSHOT)) {
    stop(sprintf("CollecTRI snapshot not found: %s (it is versioned with the paper and never downloaded)",
                 COLLECTRI_SNAPSHOT))
  }
  sha <- file_sha256(COLLECTRI_SNAPSHOT)
  if (!identical(sha, COLLECTRI_SHA256)) {
    stop(sprintf("CollecTRI snapshot SHA-256 mismatch for %s: got %s, expected %s",
                 COLLECTRI_SNAPSHOT, sha, COLLECTRI_SHA256))
  }
  net <- readRDS(COLLECTRI_SNAPSHOT)
  log_step(sprintf("CollecTRI snapshot: %d interactions, SHA-256 verified (%s)",
                   nrow(net), COLLECTRI_SNAPSHOT))
  net
}
