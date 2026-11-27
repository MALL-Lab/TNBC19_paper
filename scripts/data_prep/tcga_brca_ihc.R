#!/usr/bin/env Rscript
# ==============================================================================
# Data prep: TCGA-BRCA receptor status by IHC (data/TCGA/tcga_brca_ihc.rds)
#
# Regenerates, from public GDC data, the patient-level IHC table that every
# TCGA validation script reads to define TNBC (ER, PR and HER2 "Negative" by
# IHC, see pipeline.R section 6).
#
# Origin: the paper's tcga_brca_ihc.rds was built on 2026-04-06 from the TCGA
# BCR clinical XML read with TCGAbiolinks (1,097 patients, 116 of them TNBC
# by IHC).
# This script rebuilds it from those files, and the result is byte-identical
# to the paper's file (md5 f29353dde34f97663d089d1e427218df, written with
# R 4.5.2, GDC Data Release 46.0):
#   1. GDCquery(project = "TCGA-BRCA", data.category = "Clinical",
#               data.type = "Clinical Supplement", data.format = "BCR XML")
#      gives one nationwidechildrens.org_clinical.<barcode>.xml per patient.
#      GDCdownload() fetches them and each file is checked against the GDC
#      md5 (GDCdownload turns some failures into warnings).
#   2. From the <brca:patient> node of each XML, four direct children are
#      read. Each output column is named after the preferred_name attribute
#      the XML declares for that element (the same names the BCR Biotab
#      patient table uses as headers):
#        shared:bcr_patient_barcode                             -> patient_id
#        brca_shared:breast_carcinoma_estrogen_receptor_status  -> er_status_by_ihc
#        brca_shared:breast_carcinoma_progesterone_receptor_status
#                                                               -> pr_status_by_ihc
#        brca_shared:lab_proc_her2_neu_immunohistochemistry_receptor_status
#                                                               -> her2_status_by_ihc
#   3. Missing values stay as "" (empty XML element. Biotab writes them as
#      "[Not Evaluated]" or "[Not Available]"). The status columns are
#      factors with alphabetical levels, as TCGAbiolinks::GDCprepare_clinic()
#      returns them. Rows sorted by patient_id, automatic row names.
#   The XML is parsed with xml2 from the bytes in memory, not through
#   GDCprepare_clinic(): xml2 opens a file through its normalized (long)
#   path, which fails on Windows once it exceeds 260 characters. For these
#   four fields the result is the same as GDCprepare_clinic() (xmlToDataFrame
#   on the same node).
#
# Usage (from any folder, the repository root is found from the script path):
#   Rscript scripts/data_prep/tcga_brca_ihc.R \
#     --out <dir> [--cache <dir>] [--force] [--allow-data-dir]
#     --out <dir>       output folder, required. There is no default: data/
#                       may be a link to a folder shared with other analyses,
#                       write elsewhere and copy.
#     --cache <dir>     folder that keeps the downloaded XML (default: a
#                       temporary folder removed when R exits). The GDC layout
#                       adds about 130 characters, so on Windows the 8.3 short
#                       name of the folder is used.
#     --force           overwrite existing outputs (refused otherwise)
#     --allow-data-dir  allow --out or --cache inside the data folder, which
#                       is data/ or TNBC19_DATA_DIR when it is set. Without it
#                       the script refuses to write there, with or without
#                       --force.
#
# The checks on the arguments and on existing outputs run before any package
# is loaded and before anything is written. The script does not source
# _config.R, which creates results/ and figures/ when sourced.
#
# Requires: TCGAbiolinks (tested with 2.38.0), xml2, httr, jsonlite. About
# 81 MB of disk for the 1,097 XML files and a few minutes.
#
# Output:
#   <out>/tcga_brca_ihc.rds                  data.frame, 1097 x 4
#   <out>/tcga_brca_ihc.rds.provenance.txt   source, release, versions, script
#                                            sha256 and git commit, hashes
# ==============================================================================

# --- Logger and script location -----------------------------------------------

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
SCRIPT_REL <- "scripts/data_prep/tcga_brca_ihc.R"
if (!file.exists(file.path(REPO_ROOT, SCRIPT_REL))) {
  stop("This script must run from its place in the repository: ", SCRIPT_REL)
}
# Data folder: TNBC19_DATA_DIR when it is set and not empty, otherwise data/
DATA_DIR <- local({
  d <- Sys.getenv("TNBC19_DATA_DIR")
  if (nzchar(d)) d else file.path(REPO_ROOT, "data")
})

# --- Arguments ----------------------------------------------------------------
args  <- commandArgs(trailingOnly = TRUE)
usage <- paste("Usage: Rscript tcga_brca_ihc.R --out <dir> [--cache <dir>]",
               "[--force] [--allow-data-dir]")
known <- c("--out", "--cache", "--force", "--allow-data-dir")
bad   <- setdiff(args[startsWith(args, "--")], known)
if (length(bad) > 0) {
  stop("Unknown option(s): ", paste(bad, collapse = ", "), "\n", usage)
}

get_opt <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1], "--")) {
    stop(sprintf("Option %s needs a value", flag))
  }
  args[i + 1]
}

out_dir    <- get_opt("--out", NA_character_)
cache_dir  <- get_opt("--cache", file.path(tempdir(), "gdc"))
force      <- "--force" %in% args
allow_data <- "--allow-data-dir" %in% args

if (is.na(out_dir) || !nzchar(out_dir)) {
  stop("--out <dir> is required. There is no default: data/ may be a link ",
       "to a folder shared with other analyses, write elsewhere and copy.\n",
       usage)
}

# --- Output guards --------------------------------------------------------------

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

out_file  <- file.path(out_dir, "tcga_brca_ihc.rds")
prov_file <- paste0(out_file, ".provenance.txt")

existing <- c(out_file, prov_file)[file.exists(c(out_file, prov_file))]
if (length(existing) > 0 && !force) {
  stop("Refusing to overwrite existing output(s):\n  ",
       paste(existing, collapse = "\n  "),
       "\nUse --force to overwrite, or --out <dir> to write elsewhere.")
}

# --- Provenance helpers -----------------------------------------------------------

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

# --- Packages -----------------------------------------------------------------------

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(xml2)
  library(httr)
  library(jsonlite)
})

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
if (.Platform$OS.type == "windows") {
  # 8.3 short names keep the GDC layout below MAX_PATH (260 characters)
  cache_dir <- gsub("\\\\", "/", utils::shortPathName(cache_dir))
}

log_step(sprintf("Output: %s", out_file))
log_step(sprintf("Download cache: %s", cache_dir))
if (length(existing) > 0) {
  log_step("--force given: existing output will be replaced")
}
if (any(in_data)) {
  log_step("--allow-data-dir given: writing inside the data folder")
}

# --- GDC release ----------------------------------------------------------------
gdc_api <- "https://api.gdc.cancer.gov"
status  <- fromJSON(content(GET(paste0(gdc_api, "/status")),
                            as = "text", encoding = "UTF-8"))
log_step(sprintf("GDC: %s (API %s)", status$data_release, status$tag))

# --- Query and download the BCR clinical XML --------------------------------------
query <- GDCquery(project       = "TCGA-BRCA",
                  data.category = "Clinical",
                  data.type     = "Clinical Supplement",
                  data.format   = "BCR XML")
files <- getResults(query)
log_step(sprintf("BCR XML files: %d (cases: %d)",
                 nrow(files), length(unique(files$cases))))
if (anyDuplicated(files$cases)) stop("More than one BCR XML per case")

# GDCdownload untars into the working directory before moving the files to
# 'directory', so it runs inside the cache to keep the caller's folder clean
# (the relative 'directory' also keeps Windows paths short).
old_wd <- setwd(cache_dir)
tryCatch(GDCdownload(query, method = "api", directory = "GDCdata",
                     files.per.chunk = 100),
         finally = setwd(old_wd))

# GDCdownload turns some failures into warnings, so check every file here.
xml_paths <- file.path(cache_dir, "GDCdata", "TCGA-BRCA", "Clinical",
                       "Clinical_Supplement", files$file_id, files$file_name)
missing_xml <- !file.exists(xml_paths)
if (any(missing_xml)) {
  stop(sprintf("%d XML files missing after download (first: %s)",
               sum(missing_xml), xml_paths[which(missing_xml)[1]]))
}
md5_ok <- unname(tools::md5sum(xml_paths)) == files$md5sum
if (!all(md5_ok)) stop(sprintf("md5 mismatch in %d XML files", sum(!md5_ok)))
log_step(sprintf("Downloaded and md5-verified %d XML files (%.1f MB)",
                 length(xml_paths), sum(as.numeric(files$file_size)) / 1e6))

# --- Parse the patient node ---------------------------------------------------------
fields <- c(
  patient_id         = "shared:bcr_patient_barcode",
  er_status_by_ihc   = "brca_shared:breast_carcinoma_estrogen_receptor_status",
  pr_status_by_ihc   = "brca_shared:breast_carcinoma_progesterone_receptor_status",
  her2_status_by_ihc = "brca_shared:lab_proc_her2_neu_immunohistochemistry_receptor_status"
)
status_cols <- names(fields)[-1]

parse_patient <- function(path) {
  doc <- read_xml(readBin(path, "raw", file.size(path)))
  ns  <- xml_ns(doc)
  pat <- xml_find_all(doc, "//brca:patient", ns)
  if (length(pat) != 1) stop("Expected one brca:patient node in ", basename(path))
  vapply(names(fields), function(col) {
    node <- xml_find_all(pat, fields[[col]], ns)
    if (length(node) != 1) {
      stop(sprintf("Expected one %s in %s", fields[[col]], basename(path)))
    }
    # The column name must be the preferred_name declared in the XML
    if (col != "patient_id" && xml_attr(node, "preferred_name") != col) {
      stop(sprintf("preferred_name of %s is not %s in %s",
                   fields[[col]], col, basename(path)))
    }
    xml_text(node)
  }, character(1))
}

vals <- t(vapply(xml_paths, parse_patient, character(length(fields)),
                 USE.NAMES = FALSE))
dimnames(vals) <- list(NULL, names(fields))
if (anyNA(vals)) stop("NA values after parsing")
if (!identical(sort(vals[, "patient_id"]), sort(files$cases))) {
  stop("Parsed barcodes do not match the GDC cases of the query")
}

# Sort first and build the data.frame in one call, so the attributes come
# out in the order data.frame() writes them (names, class, row.names) and
# the serialized object matches the paper's file byte for byte.
vals <- vals[order(vals[, "patient_id"], method = "radix"), , drop = FALSE]
as_status <- function(x) factor(x, levels = sort(unique(x), method = "radix"))
ihc <- data.frame(
  patient_id         = vals[, "patient_id"],
  er_status_by_ihc   = as_status(vals[, "er_status_by_ihc"]),
  pr_status_by_ihc   = as_status(vals[, "pr_status_by_ihc"]),
  her2_status_by_ihc = as_status(vals[, "her2_status_by_ihc"]),
  stringsAsFactors   = FALSE
)

# --- Checks ------------------------------------------------------------------------
if (anyDuplicated(ihc$patient_id)) stop("Duplicated patient_id")
allowed <- c("", "Equivocal", "Indeterminate", "Negative", "Positive")
for (v in status_cols) {
  extra <- setdiff(levels(ihc[[v]]), allowed)
  if (length(extra) > 0) {
    stop(sprintf("Unexpected values in %s: %s", v, paste(extra, collapse = ", ")))
  }
  log_step(sprintf("%s: %s", v,
                   paste(sprintf("'%s'=%d", levels(ihc[[v]]),
                                 tabulate(ihc[[v]], nlevels(ihc[[v]]))),
                         collapse = ", ")))
}
n_tnbc <- sum(ihc$er_status_by_ihc == "Negative" &
              ihc$pr_status_by_ihc == "Negative" &
              ihc$her2_status_by_ihc == "Negative")
log_step(sprintf("Patients: %d. TNBC by IHC (ER, PR, HER2 all 'Negative'): %d",
                 nrow(ihc), n_tnbc))

# --- Write -------------------------------------------------------------------------
# An old provenance file is removed first, so that a failure below never
# leaves a new .rds next to the provenance of the previous one
if (file.exists(prov_file)) invisible(file.remove(prov_file))
tmp_file <- paste0(out_file, ".partial")
saveRDS(ihc, tmp_file)
if (file.exists(out_file)) invisible(file.remove(out_file))
if (!file.rename(tmp_file, out_file)) stop("Could not rename ", tmp_file)

tmp_manifest <- tempfile(fileext = ".txt")
writeLines(sort(paste(files$file_id, files$md5sum, sep = "\t")), tmp_manifest)
manifest_md5 <- unname(tools::md5sum(tmp_manifest))
unlink(tmp_manifest)

pkg_ver <- function(p) as.character(utils::packageVersion(p))
prov <- c(
  sprintf("file: %s", basename(out_file)),
  sprintf("created: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  sprintf("script: %s", SCRIPT_REL),
  sprintf("script_sha256 (LF line endings): %s", sha256_file(script_file, lf = TRUE)),
  sprintf("git_commit: %s", git_commit()),
  sprintf("command: Rscript %s %s", SCRIPT_REL, paste(args, collapse = " ")),
  sprintf("source: GDC API %s (/files via TCGAbiolinks::GDCquery, /data via GDCdownload)",
          gdc_api),
  "project: TCGA-BRCA",
  "query: data.category = Clinical, data.type = Clinical Supplement, data.format = BCR XML",
  sprintf("gdc_data_release: %s (API tag %s, commit %s)",
          status$data_release, status$tag, status$commit),
  sprintf("input_files: %d BCR XML, %.0f bytes, updated_datetime %s to %s",
          nrow(files), sum(as.numeric(files$file_size)),
          min(files$updated_datetime), max(files$updated_datetime)),
  sprintf("input_manifest_md5: %s (md5 of the sorted 'file_id<TAB>md5sum' lines written with writeLines)",
          manifest_md5),
  paste("processing: <brca:patient> children bcr_patient_barcode,",
        "breast_carcinoma_estrogen_receptor_status,",
        "breast_carcinoma_progesterone_receptor_status,",
        "lab_proc_her2_neu_immunohistochemistry_receptor_status renamed to their",
        "preferred_name, missing kept as '', status columns factor (alphabetical",
        "levels), rows sorted by patient_id"),
  sprintf("output: data.frame %d rows x %d cols, TNBC by IHC = %d",
          nrow(ihc), ncol(ihc), n_tnbc),
  sprintf("R: %s", R.version.string),
  sprintf("packages: TCGAbiolinks %s, xml2 %s, httr %s, jsonlite %s",
          pkg_ver("TCGAbiolinks"), pkg_ver("xml2"), pkg_ver("httr"),
          pkg_ver("jsonlite")),
  sprintf("md5: %s", unname(tools::md5sum(out_file))),
  sprintf("sha256: %s", sha256_file(out_file))
)
writeLines(prov, prov_file)

log_step(sprintf("Saved %s", out_file))
log_step(sprintf("Saved %s", prov_file))
