#!/usr/bin/env Rscript
# ==============================================================================
# Data prep: TCGA-BRCA RNA-seq (STAR - Counts) SummarizedExperiment from the GDC
#
# Regenerates data/TCGA/tcga_brca_se.rds, the object read by pipeline.R and
# by every validation script of the paper (fpkm_unstrand assay + colData
# with vital_status, days_to_death, days_to_last_follow_up, age, stage).
#
# Procedure (the one that produced the file used by the paper):
#   GDCquery(project = "TCGA-BRCA",
#            data.category = "Transcriptome Profiling",
#            data.type     = "Gene Expression Quantification",
#            workflow.type = "STAR - Counts")
#   GDCdownload(query, method = "api", files.per.chunk = 50)
#   GDCprepare(query, save = FALSE)
#
# Compared with these calls, only the location of the downloaded files
# differs. GDCdownload/GDCprepare store each file as
#   <cache>/TCGA-BRCA/Transcriptome_Profiling/Gene_Expression_Quantification/
#   <file_id>/<file_name>
# which adds ~180 characters to the cache path and breaks on Windows when
# long paths are disabled (MAX_PATH = 260). This script stores the files as
# <cache>/<file_id>/<file_name> (the gdc-client layout), uses the 8.3 short
# name of the cache on Windows, and calls the same TCGAbiolinks functions
# that GDCdownload and GDCprepare call internally:
#   - GDCdownload.by.chunk(): POST to https://api.gdc.cancer.gov/data/ in
#     chunks of 50 files, untar, md5 check against the GDC manifest. Each
#     chunk runs on its own and files still missing are retried in chunks
#     of 10 and then 1 (the GDC sometimes streams a truncated tarball, which
#     makes GDCdownload() stop at that chunk)
#   - readTranscriptomeProfiling(): STAR branch of GDCprepare (fread of every
#     file, colDataPrepare() with GDC clinical API + TCGA marker-paper
#     subtypes, rowRanges from gencode v36 in TCGAbiolinksGUI.data)
#   - metadata(se) <- list(data_release = getGDCInfo()$data_release), as
#     GDCprepare does
# Every downloaded file is verified again against the GDC md5 before reading.
# These are internal functions (':::') of TCGAbiolinks 2.38.0.
#
# The content depends on the GDC data release at the time of the run
# (clinical fields are updated between releases). The release is stored in
# metadata(se)$data_release and in the provenance file.
#
# Column order. The paper's file (GDC Data Release 45.0) has its columns in
# the order the GDC API returned then. That order is not stable across
# releases and cannot be rebuilt from the API. It changes no value, but the
# seeded bootstraps of the paper resample patients by position
# (survival_metrics.R, benchmark_paired.R, benchmark_conte.R), so another
# order changes the TCGA bootstrap CIs: bootstrap median C-index 0.642
# [0.494, 0.779] with the paper's order and 0.639 [0.499, 0.772] with the Data
# Release 46.0 order. The C-index of the whole cohort (0.638) does not change.
# By default the columns are therefore put in the order
# of tcga_brca_se_column_order.txt (next to this script), the 1,231 aliquot
# barcodes of the paper's file in its order.
#
# Usage (from any folder, the repository root is found from the script path):
#   Rscript scripts/data_prep/download_tcga_brca.R \
#     --out <dir> [--cache <dir>] [--column-order <file> | --gdc-order] \
#     [--force] [--allow-data-dir]
#
#   --out             output folder, required. There is no default: data/ may
#                     be a link to a folder shared with other analyses, write
#                     elsewhere and copy.
#   --cache           GDC download cache (default: <tempdir()>/GDCdata, removed
#                     by R at the end of the session). Already downloaded files
#                     with the right md5 are reused. Never deleted by this script.
#   --column-order    text file with one aliquot barcode per line ('#' lines
#                     ignored). Default: tcga_brca_se_column_order.txt next to
#                     this script (order of the paper's file, see above).
#   --gdc-order       keep the order returned by the GDC API instead. Does not
#                     reproduce the TCGA bootstrap CIs of the paper.
#   --force           overwrite an existing output (refused otherwise)
#   --allow-data-dir  allow --out or --cache inside the data folder, which is
#                     data/ or TNBC19_DATA_DIR when it is set. Without it the
#                     script refuses to write there, with or without --force.
#
# The checks on the arguments and on existing outputs run before any package
# is loaded and before anything is written. The script does not source
# _config.R, which creates results/ and figures/ when sourced.
#
# TCGAbiolinks writes temporary tarballs and two helper files (results.rds,
# df.rds) to the working directory, so the script works inside
# <cache>/_staging and restores the working directory on exit.
#
# Requires: TCGAbiolinks (tested with 2.38.0), TCGAbiolinksGUI.data,
#           SummarizedExperiment, digest. ~5.3 GB of disk for the cache
#           (1,231 files), ~0.8 GB for the output, and ~14 GB of RAM for the
#           preparation step (peak working set 13.3 GiB measured on Windows,
#           GDC Data Release 46.0).
#
# Outputs:
#   <out>/tcga_brca_se.rds
#   <out>/tcga_brca_se.rds.provenance.txt  release, query, manifest hash,
#       package versions, script sha256 and git commit, output md5 and sha256
# ==============================================================================

# --- Logger and script location ---------------------------------------------

log_step <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
}

# The root of the analysis is two levels above this script
# (<root>/scripts/data_prep/)
script_file <- local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f) != 1) {
    stop("Run this script with Rscript: its own path is needed to find the ",
         "repository and to record its sha256")
  }
  normalizePath(gsub("~+~", " ", sub("^--file=", "", f), fixed = TRUE),
                winslash = "/")
})
REPO_ROOT <- normalizePath(file.path(dirname(script_file), "..", ".."),
                           winslash = "/")
SCRIPT_REL <- "scripts/data_prep/download_tcga_brca.R"
if (!file.exists(file.path(REPO_ROOT, SCRIPT_REL))) {
  stop("This script must run from its place in the repository: ", SCRIPT_REL)
}
# Data folder: TNBC19_DATA_DIR when it is set and not empty, otherwise data/
DATA_DIR <- local({
  d <- Sys.getenv("TNBC19_DATA_DIR")
  if (nzchar(d)) d else file.path(REPO_ROOT, "data")
})

# --- Arguments --------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- paste("Usage: Rscript download_tcga_brca.R --out <dir> [--cache <dir>]",
               "[--column-order <file> | --gdc-order] [--force] [--allow-data-dir]")
known_flags <- c("--out", "--cache", "--column-order", "--gdc-order",
                 "--force", "--allow-data-dir")
unknown <- setdiff(args[startsWith(args, "--")], known_flags)
if (length(unknown) > 0) {
  stop("Unknown argument(s): ", paste(unknown, collapse = ", "), "\n", usage)
}
get_arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1], "--")) {
    stop(sprintf("Argument %s needs a value", flag))
  }
  args[i + 1]
}
out_dir    <- get_arg("--out",   NA_character_)
cache_dir  <- get_arg("--cache", file.path(tempdir(), "GDCdata"))
order_file <- get_arg("--column-order",
                      file.path(dirname(script_file), "tcga_brca_se_column_order.txt"))
gdc_order  <- "--gdc-order" %in% args
force      <- "--force" %in% args
allow_data <- "--allow-data-dir" %in% args

if (is.na(out_dir) || !nzchar(out_dir)) {
  stop("--out <dir> is required. There is no default: data/ may be a link ",
       "to a folder shared with other analyses, write elsewhere and copy.\n",
       usage)
}
if (gdc_order && "--column-order" %in% args) {
  stop("--column-order and --gdc-order are mutually exclusive")
}
if (gdc_order) order_file <- NA_character_

# --- Output guards ----------------------------------------------------------

# Absolute path with junctions and symlinks resolved. The folder may not
# exist yet, so the deepest existing parent is resolved and the rest kept.
real_path <- function(p) {
  p <- normalizePath(path.expand(p), winslash = "/", mustWork = FALSE)
  rest <- character(0)
  while (!file.exists(p) && dirname(p) != p) {
    rest <- c(basename(p), rest)
    p <- dirname(p)
  }
  paste(c(normalizePath(p, winslash = "/"), rest), collapse = "/")
}
is_within <- function(path, dir) {
  canon <- function(x) {
    x <- sub("/$", "", gsub("/+", "/", x))
    if (.Platform$OS.type == "windows") tolower(x) else x
  }
  path <- canon(path)
  dir  <- canon(dir)
  path == dir || startsWith(path, paste0(dir, "/"))
}
# TRUE when 'p' is the data folder or below it, through a link or through
# the folder the link points to
writes_in_data <- function(p) {
  data_dirs <- unique(c(DATA_DIR, real_path(DATA_DIR)))
  paths     <- unique(c(normalizePath(path.expand(p), winslash = "/",
                                      mustWork = FALSE), real_path(p)))
  any(vapply(paths, function(x) any(vapply(data_dirs, is_within, logical(1),
                                           path = x)), logical(1)))
}

targets <- c("--out" = out_dir, "--cache" = cache_dir)
in_data <- vapply(targets, writes_in_data, logical(1))
if (any(in_data) && !allow_data) {
  stop("Refusing to write inside the data folder ", DATA_DIR, ": ",
       paste(sprintf("%s %s", names(targets)[in_data], targets[in_data]),
             collapse = ", "),
       "\nWrite elsewhere and copy, or add --allow-data-dir.")
}

out_file  <- file.path(out_dir, "tcga_brca_se.rds")
prov_file <- paste0(out_file, ".provenance.txt")

existing <- c(out_file, prov_file)[file.exists(c(out_file, prov_file))]
if (length(existing) > 0 && !force) {
  stop("Refusing to overwrite existing output:\n  ",
       paste(existing, collapse = "\n  "),
       "\nUse --force to overwrite, or --out <dir> to write elsewhere.")
}

column_order <- NULL
if (!is.na(order_file)) {
  if (!file.exists(order_file)) stop("Column order file not found: ", order_file)
  column_order <- trimws(readLines(order_file))
  column_order <- column_order[nzchar(column_order) & !startsWith(column_order, "#")]
  if (anyDuplicated(column_order)) stop("Duplicated barcodes in ", order_file)
}

# --- Provenance helpers -----------------------------------------------------

# sha256 of a file (tools::sha256sum from R 4.5.0, digest before). With
# lf = TRUE the carriage returns are dropped first, so that a text file gives
# the same hash in a CRLF (Windows) and in a LF checkout.
sha256_file <- function(path, lf = FALSE) {
  has_tools <- exists("sha256sum", envir = asNamespace("tools"))
  if (!lf) {
    return(if (has_tools) unname(tools::sha256sum(path)) else
      digest::digest(file = path, algo = "sha256"))
  }
  bytes <- readBin(path, "raw", file.size(path))
  bytes <- bytes[bytes != as.raw(13)]
  if (has_tools) unname(tools::sha256sum(bytes = bytes)) else
    digest::digest(bytes, algo = "sha256", serialize = FALSE)
}

# Commit of the repository and whether this script differs from it
git_commit <- function() {
  git <- Sys.which("git")
  if (!nzchar(git)) return("not available (git not found)")
  q <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
  run <- function(...) {
    tryCatch(suppressWarnings(system2(git, c("--no-optional-locks", "-C",
                                             q(REPO_ROOT), ...),
                                      stdout = TRUE, stderr = FALSE)),
             error = function(e) character(0))
  }
  sha <- run("rev-parse", "HEAD")
  if (length(sha) != 1 || !grepl("^[0-9a-f]{40}$", sha)) {
    return("not available (not a git checkout)")
  }
  st <- run("status", "--porcelain", "--", q(SCRIPT_REL))
  state <- if (length(st) == 0) "script as committed" else
    if (startsWith(st[1], "??")) "script not committed yet" else
      "script modified since this commit"
  sprintf("%s (%s)", sha, state)
}

# --- Packages and constants -------------------------------------------------

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
})

GDC_PROJECT     <- "TCGA-BRCA"
GDC_CATEGORY    <- "Transcriptome Profiling"
GDC_DATA_TYPE   <- "Gene Expression Quantification"
GDC_WORKFLOW    <- "STAR - Counts"
GDC_DATA_URL    <- "https://api.gdc.cancer.gov/data/"
FILES_PER_CHUNK <- 50
CHUNK_SIZES     <- c(FILES_PER_CHUNK, 10, 1)   # files per chunk, by attempt

log_step("=== TCGA-BRCA STAR - Counts SummarizedExperiment from GDC ===")
log_step(sprintf("Output: %s", out_file))
log_step(sprintf("Cache:  %s", cache_dir))
if (length(existing) > 0) {
  log_step("--force given: existing output will be replaced")
}
if (any(in_data)) {
  log_step("--allow-data-dir given: writing inside the data folder")
}
if (is.null(column_order)) {
  log_step("Column order: as returned by the GDC API (--gdc-order)")
} else {
  log_step(sprintf("Column order: %d barcodes from %s", length(column_order), order_file))
}

dir.create(out_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
staging_dir <- file.path(cache_dir, "_staging")
dir.create(staging_dir, showWarnings = FALSE)

is_windows <- .Platform$OS.type == "windows"
if (is_windows) {
  # 8.3 short names shorten the prefix of every cached file path
  cache_dir   <- gsub("\\\\", "/", utils::shortPathName(cache_dir))
  staging_dir <- file.path(cache_dir, "_staging")
}

# --- GDC release and query --------------------------------------------------

gdc_info <- TCGAbiolinks::getGDCInfo()
if (!identical(gdc_info$status, "OK")) stop("GDC API status is not OK")
log_step(sprintf("GDC: %s (API tag %s, commit %s)",
                 gdc_info$data_release, gdc_info$tag, gdc_info$commit))

query <- GDCquery(project       = GDC_PROJECT,
                  data.category = GDC_CATEGORY,
                  data.type     = GDC_DATA_TYPE,
                  workflow.type = GDC_WORKFLOW)
res <- query$results[[1]]
log_step(sprintf("Query: %d files, %d unique cases, %.2f GB",
                 nrow(res), length(unique(res$cases)),
                 sum(as.numeric(res$file_size)) / 1e9))

# Same guard as GDCprepare(): one column per aliquot
if (any(duplicated(res$cases))) {
  stop("Duplicated cases in the GDC query, GDCprepare() would refuse them: ",
       paste(head(unique(res$cases[duplicated(res$cases)])), collapse = ", "))
}

if (!is.null(column_order) && !setequal(column_order, res$cases)) {
  stop(sprintf(paste0("--column-order does not match the GDC query: %d barcodes ",
                      "only in the file, %d only in the query (e.g. %s)"),
               length(setdiff(column_order, res$cases)),
               length(setdiff(res$cases, column_order)),
               paste(head(c(setdiff(column_order, res$cases),
                            setdiff(res$cases, column_order)), 3),
                     collapse = ", ")))
}

files <- file.path(cache_dir, res$file_id, res$file_name)

# Windows without long path support: every path must stay below MAX_PATH
if (is_windows) {
  long_paths <- tryCatch({
    key <- paste("SYSTEM", "CurrentControlSet", "Control", "FileSystem",
                 sep = "\\")
    isTRUE(suppressWarnings(
      utils::readRegistry(key, hive = "HLM")$LongPathsEnabled == 1))
  }, error = function(e) FALSE)
  longest <- max(nchar(c(files,
                         file.path(staging_dir, res$file_id, res$file_name))))
  if (!long_paths && longest > 259) {
    stop(sprintf(paste0("Cached file paths reach %d characters and Windows ",
                        "long paths are disabled (limit 259). ",
                        "Use a shorter --cache."), longest))
  }
}

# TCGAbiolinks writes tarballs and helper files to the working directory
in_dir <- function(dir, expr) {
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  expr
}

# --- Download (GDC API, chunks of 50 files, md5 checked) --------------------

manifest <- TCGAbiolinks:::getManifest(query)   # same row order as res

verify_cache <- function() {
  ok <- file.exists(files)
  ok[ok] <- unname(tools::md5sum(files[ok])) == res$md5sum[ok]
  ok
}

# Each chunk is downloaded on its own so that one failed chunk (the GDC
# sometimes streams a truncated tarball) does not stop the others. Files
# still missing are retried with smaller chunks.
download_chunks <- function(todo, step) {
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / step))
  for (k in seq_along(chunks)) {
    m <- todo[chunks[[k]], ]
    in_dir(staging_dir, tryCatch(
      TCGAbiolinks:::GDCdownload.by.chunk(server   = GDC_DATA_URL,
                                          manifest = m,
                                          name     = "tcga_brca_star.tar.gz",
                                          path     = cache_dir,
                                          step     = step),
      error = function(e) log_step(sprintf("  chunk %d/%d (%d files) failed: %s",
                                           k, length(chunks), nrow(m),
                                           conditionMessage(e)))))
  }
}

ok <- verify_cache()
log_step(sprintf("Cache already holds %d of %d files with the GDC md5",
                 sum(ok), length(ok)))
for (attempt in seq_along(CHUNK_SIZES)) {
  if (all(ok)) break
  stale <- file.exists(files) & !ok
  if (any(stale)) file.remove(files[stale])
  todo <- manifest[!ok, ]
  log_step(sprintf("Download attempt %d: %d files, %.2f GB, %d files per chunk",
                   attempt, nrow(todo), sum(as.numeric(todo$size)) / 1e9,
                   CHUNK_SIZES[attempt]))
  download_chunks(todo, CHUNK_SIZES[attempt])
  ok <- verify_cache()
}
if (!all(ok)) {
  stop(sprintf("%d of %d files missing or with wrong md5 after %d attempts, e.g. %s",
               sum(!ok), length(ok), length(CHUNK_SIZES),
               paste(head(res$file_id[!ok], 3), collapse = ", ")))
}
log_step(sprintf("All %d files present with the GDC md5", length(files)))

# --- Prepare (STAR branch of GDCprepare) -------------------------------------

log_step("Building SummarizedExperiment (readTranscriptomeProfiling)")
se <- in_dir(staging_dir, TCGAbiolinks:::readTranscriptomeProfiling(
  files                = files,
  data.type            = as.character(query$data.type),
  workflow.type        = unique(res$analysis_workflow_type),
  cases                = res$cases,
  summarizedExperiment = TRUE))
gdc_info_end <- TCGAbiolinks::getGDCInfo()
metadata(se) <- list(data_release = gdc_info_end$data_release)
if (!identical(gdc_info_end$data_release, gdc_info$data_release)) {
  warning("GDC data release changed during the run: ",
          gdc_info$data_release, " -> ", gdc_info_end$data_release)
}
invisible(gc())

if (!is.null(column_order)) {
  se <- se[, column_order]
  invisible(gc())
  log_step("Columns put in the order of the column order file")
}

log_step(sprintf("SE: %d genes x %d samples, assays: %s",
                 nrow(se), ncol(se), paste(assayNames(se), collapse = ", ")))
st <- table(se$sample_type, useNA = "ifany")
log_step(sprintf("Sample types: %s",
                 paste(sprintf("%s=%d", names(st), st), collapse = ", ")))

# --- Save (temporary file, then rename) -------------------------------------

# An old provenance file is removed first, so that a failure below never
# leaves a new .rds next to the provenance of the previous one
if (file.exists(prov_file)) invisible(file.remove(prov_file))
tmp_file <- paste0(out_file, ".partial")
saveRDS(se, tmp_file)
if (file.exists(out_file)) invisible(file.remove(out_file))
if (!file.rename(tmp_file, out_file)) stop("Could not rename ", tmp_file)
log_step(sprintf("Saved %s (%.1f MB)", out_file, file.size(out_file) / 1e6))

# --- Provenance -------------------------------------------------------------

pkg_version <- function(p) {
  tryCatch(as.character(utils::packageVersion(p)),
           error = function(e) "not installed")
}
pkgs <- c("TCGAbiolinks", "TCGAbiolinksGUI.data", "SummarizedExperiment",
          "data.table", "httr", "jsonlite", "digest")
manifest_lines <- sort(paste(res$file_id, res$md5sum, sep = "\t"))
manifest_sha256 <- digest::digest(paste(manifest_lines, collapse = "\n"),
                                  algo = "sha256", serialize = FALSE)
out_md5    <- unname(tools::md5sum(out_file))
out_sha256 <- sha256_file(out_file)

prov <- c(
  sprintf("file: %s", basename(out_file)),
  sprintf("date: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  sprintf("script: %s", SCRIPT_REL),
  sprintf("script_sha256 (LF line endings): %s", sha256_file(script_file, lf = TRUE)),
  sprintf("git_commit: %s", git_commit()),
  sprintf("command: Rscript %s %s", SCRIPT_REL, paste(args, collapse = " ")),
  "source: NCI Genomic Data Commons (GDC) API, https://api.gdc.cancer.gov",
  sprintf("project: %s", GDC_PROJECT),
  sprintf("data.category: %s", GDC_CATEGORY),
  sprintf("data.type: %s", GDC_DATA_TYPE),
  sprintf("workflow.type: %s", GDC_WORKFLOW),
  sprintf("gdc_data_release: %s", gdc_info$data_release),
  sprintf("gdc_data_release_at_prepare: %s", gdc_info_end$data_release),
  sprintf("gdc_api_tag: %s", gdc_info$tag),
  sprintf("gdc_api_commit: %s", gdc_info$commit),
  sprintf("gdc_files: %d", nrow(res)),
  sprintf("gdc_files_total_bytes: %.0f", sum(as.numeric(res$file_size))),
  sprintf("gdc_manifest_sha256 (sorted file_id<TAB>md5sum lines): %s",
          manifest_sha256),
  sprintf("download: GDC /data endpoint, chunks of %s files by attempt, md5 of every file verified",
          paste(CHUNK_SIZES, collapse = "/")),
  sprintf("column_order: %s",
          if (is.null(column_order)) "as returned by the GDC API (--gdc-order)" else
            sprintf("%s, %d barcodes (sha256 with LF line endings %s)",
                    basename(order_file), length(column_order),
                    sha256_file(order_file, lf = TRUE))),
  sprintf("dim: %d genes x %d samples", nrow(se), ncol(se)),
  sprintf("assays: %s", paste(assayNames(se), collapse = ", ")),
  "rowRanges: gencode v36 (TCGAbiolinksGUI.data::gencode.v36.annotation.genes)",
  sprintf("R: %s", R.version.string),
  sprintf("packages: %s",
          paste(sprintf("%s %s", pkgs, vapply(pkgs, pkg_version, "")),
                collapse = ", ")),
  sprintf("size_bytes: %.0f", file.size(out_file)),
  sprintf("md5: %s", out_md5),
  sprintf("sha256: %s", out_sha256)
)
writeLines(prov, prov_file)
log_step(sprintf("Provenance: %s", prov_file))
log_step(sprintf("md5 %s  sha256 %s", out_md5, out_sha256))
log_step("=== Done ===")
