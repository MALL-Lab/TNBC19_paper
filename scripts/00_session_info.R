#!/usr/bin/env Rscript
# ==============================================================================
# Session info: what is needed to reconstruct the environment (R version and
# platform, BLAS/LAPACK, versions of the packages the pipeline steps load,
# source releases of the annotation databases, SHA-256 of the frozen inputs)
# Runs first in build_paper.sh and writes results/session_info.txt, with the
# paths relative to the repository and to the data folder
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

# Packages loaded by the build steps, plus GO.db and reactome.db (the data
# behind enrichGO and enrichPathway). The data_prep download scripts record
# their own package versions next to the data they write.
KEY_PACKAGES <- c(
  "glmnet", "survival", "survminer", "rms", "boot",
  "survIDINRI", "pec", "timeROC", "riskRegression", "dcurves",
  "SummarizedExperiment", "clusterProfiler", "ReactomePA",
  "org.Hs.eg.db", "GO.db", "reactome.db", "AnnotationDbi",
  "decoupleR", "GSVA", "digest", "openssl",
  "dplyr", "tidyr", "tibble", "ggplot2", "patchwork", "ggrepel", "cowplot",
  "svglite", "rsvg", "magick", "DiagrammeR", "DiagrammeRsvg",
  "readxl", "here"
)

# Annotation packages and the function that returns their source metadata
ANNOTATION_DB_INFO <- c(org.Hs.eg.db = "org.Hs.eg_dbInfo",
                        GO.db        = "GO_dbInfo",
                        reactome.db  = "reactome_dbInfo")

# Frozen inputs and the SHA-256 that _config.R pins for each
FROZEN_INPUTS <- list(
  METABRIC_expression = list(path = METABRIC_EXPR_PATH,
                             sha  = METABRIC_EXPR_SHA256),
  CollecTRI_snapshot  = list(path = COLLECTRI_SNAPSHOT,
                             sha  = COLLECTRI_SHA256),
  Frozen_signature    = list(path = FROZEN_SIGNATURE_PATH,
                             sha  = FROZEN_SIGNATURE_SHA256),
  Frozen_age_beta     = list(path = FROZEN_AGE_PATH,
                             sha  = FROZEN_AGE_SHA256)
)

# Paths are written relative to the repository (<repo>) and to the data
# folder (<data>), so that the report records no local path. A root matches
# only the whole path or a path that continues with "/". The repository is
# tried first, so data/ inside it is written as <repo>/data and a repository
# inside the data folder keeps <repo> for its own files.
to_slash <- function(x) gsub("\\", "/", x, fixed = TRUE)
PATH_ROOTS <- c("<repo>" = sub("/+$", "", to_slash(PROJECT_ROOT)),
                "<data>" = sub("/+$", "", to_slash(DATA_DIR)))
rel_path <- function(p) {
  p <- to_slash(p)
  for (tag in names(PATH_ROOTS)) {
    root <- PATH_ROOTS[[tag]]
    if (p == root || startsWith(p, paste0(root, "/"))) {
      return(gsub("/+", "/", sub(root, tag, p, fixed = TRUE)))
    }
  }
  p
}

# Empty BLAS/LAPACK paths are printed as such, not hidden
show_value <- function(x) if (length(x) == 1 && nzchar(x)) x else "(empty, not reported by R)"

si <- sessionInfo()
out_path <- file.path(RESULTS_DIR, "session_info.txt")

sink(out_path)
cat("=== Reproducibility report ===\n")
cat(sprintf("Generated: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
cat(sprintf("R version: %s\n", R.version.string))
cat(sprintf("Platform: %s\n", R.version$platform))
cat(sprintf("Running under: %s\n", si$running))
cat(sprintf("Working dir: %s\n", rel_path(getwd())))
cat(sprintf("Project root: %s\n", rel_path(PROJECT_ROOT)))
cat(sprintf("Seed: %d\n", SEED))

cat("\n=== Dataset versions ===\n")
for (nm in names(DATASET_VERSIONS)) {
  cat(sprintf("  %s: %s\n", nm, DATASET_VERSIONS[[nm]]))
}

cat("\n=== Frozen inputs (SHA-256) ===\n")
for (nm in names(FROZEN_INPUTS)) {
  f <- FROZEN_INPUTS[[nm]]
  sha <- if (!file.exists(f$path)) "FILE NOT FOUND" else
    tryCatch(file_sha256(f$path),
             error = function(e) paste("ERROR:", conditionMessage(e)))
  status <- if (identical(sha, f$sha)) "matches _config.R" else
    sprintf("DOES NOT MATCH _config.R (%s)", f$sha)
  cat(sprintf("  %s: %s\n    %s  %s\n", nm, rel_path(f$path), sha, status))
}

cat("\n=== Linear algebra ===\n")
cat(sprintf("  Matrix products: %s\n", show_value(si$matprod)))
cat(sprintf("  BLAS:            %s\n", show_value(si$BLAS)))
cat(sprintf("  LAPACK:          %s\n", show_value(si$LAPACK)))
cat(sprintf("  LAPACK library:  %s\n", show_value(La_library())))
cat(sprintf("  LAPACK version:  %s\n", show_value(La_version())))

cat("\n=== Key package versions ===\n")
for (pkg in KEY_PACKAGES) {
  v <- tryCatch(as.character(packageVersion(pkg)),
                error = function(e) "NOT INSTALLED")
  cat(sprintf("  %-25s %s\n", pkg, v))
}

cat("\n=== Annotation database sources ===\n")
for (pkg in names(ANNOTATION_DB_INFO)) {
  info <- tryCatch(getExportedValue(pkg, ANNOTATION_DB_INFO[[pkg]])(),
                   error = function(e) NULL)
  if (is.null(info)) {
    cat(sprintf("  %-14s NOT AVAILABLE\n", pkg))
    next
  }
  # Entrez, GO and Ensembl sources (the ones the pipeline maps through) and
  # the schema version, which for reactome.db is the Reactome release
  keep <- grepl("^(EG|GO|GOEG|EN)?SOURCEDATE$|SCHEMAVERSION$", info$name)
  cat(sprintf("  %-14s %-16s %s\n", pkg, info$name[keep], info$value[keep]),
      sep = "")
}

cat("\n=== Full sessionInfo() ===\n")
print(sessionInfo())
sink()

cat(sprintf("Saved: %s\n", out_path))
