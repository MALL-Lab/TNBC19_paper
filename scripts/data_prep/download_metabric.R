#!/usr/bin/env Rscript
# ==============================================================================
# Data prep: METABRIC clinical tables and mRNA expression from cBioPortal
#
# Downloads the METABRIC inputs of the paper from the public cBioPortal API:
# the two clinical tables and the mRNA expression profile brca_metabric_mrna
# (metabric_expression_full.rds), with every gene of the array that
# cBioPortal maps to an Entrez id (19,850 genes, 18 of the 19 TNBC-19 genes).
#
# What this script does (public cBioPortal REST API, study brca_metabric):
#   1. Patient clinical table: GET /studies/brca_metabric/clinical-data
#      (clinicalDataType = PATIENT, projection = DETAILED), pivoted wide (one
#      column per clinical attribute) -> metabric_clinical.rds
#   2. Sample clinical table: same endpoint with clinicalDataType = SAMPLE
#      -> metabric_sample_clinical.rds
#   3. Gene table: GET /genes (every gene known to the portal). The profile
#      is queried for all of them, in batches of GENE_BATCH_SIZE symbols, for
#      every sample of the study (GET /studies/brca_metabric/samples), with
#      POST /molecular-profiles/brca_metabric_mrna/molecular-data/fetch.
#      Genes without data in the profile return no records.
#      -> metabric_expression_full.rds: data.frame, genes x samples, HUGO
#         symbols as row names, samples in the order of /samples, genes in
#         C-locale order of the symbol.
#      -> metabric_gene_map_full.rds: entrezGeneId, hugoGeneSymbol of every
#         Entrez gene with at least one value in the profile.
#   Symbols are stored as cBioPortal serves them. cBioPortal writes the "orf"
#   of open reading frame symbols in upper case (C19ORF33 for C19orf33).
#   read_metabric_expression() in _config.R restores the HGNC case on read
#   for the 190 rows matching ^C[0-9XY]+ORF[0-9]+$ (five suffixed symbols,
#   none used by the paper, stay in upper case).
#
# Processing of the expression records:
#   - records joined to the gene map by entrezGeneId, then
#     pivot_wider(names_from = sampleId, values_from = value, values_fn = mean)
#   - Duplicated symbols: if two Entrez ids share a HUGO symbol, or the server
#     returns a (gene, sample) pair twice, the cell is the mean of the values
#     returned (values_fn = mean). A value the server does not return stays
#     NA (the API omits NA cells, it does not send nulls). The number of
#     collapsed cells is logged and written to the provenance file.
#     Each batch holds whole symbols (all Entrez ids of a symbol go in the
#     same batch), so per-batch pivoting equals one global pivot.
#   - No filtering, no transformation (values are the log2 intensities that
#     cBioPortal serves for the Illumina HT-12 v3 profile).
# Safeguards (no effect on values):
#   - The profile id is pinned to brca_metabric_mrna. The first
#     MRNA_EXPRESSION profile whose id contains "mrna" is logged next to it as
#     a cross-check.
#   - A failed request is retried and then stops the script, so no batch is
#     ever skipped and no sample is lost silently.
#   - Batches run over genes, and every request covers all the samples.
#
# Usage (from any folder, the repository root is found from the script path):
#   Rscript scripts/data_prep/download_metabric.R \
#     --out <dir> [--force] [--allow-data-dir]
#     --out <dir>       output folder, required (--out=<dir> also works). There
#                       is no default: data/ may be a link to a folder shared
#                       with other analyses, write elsewhere and copy.
#     --force           overwrite existing output files (refused otherwise)
#     --allow-data-dir  allow --out inside the data folder, which is data/ or
#                       TNBC19_DATA_DIR when it is set. Without it the script
#                       refuses to write there, with or without --force.
#
# The checks on the arguments and on existing outputs run before any package
# is loaded and before any request. The script does not source _config.R,
# which creates results/ and figures/ when sourced.
#
# Requires: httr, jsonlite, dplyr, tidyr, tibble. About 45 min (180 requests
# of 250 symbols x 2,509 samples) and 121 MB of disk for the outputs.
#
# Outputs (each with <output>.provenance.txt: date, source, server versions,
# package versions, script sha256 and git commit, md5, sha256):
#   <out>/metabric_clinical.rds
#   <out>/metabric_sample_clinical.rds
#   <out>/metabric_expression_full.rds
#   <out>/metabric_gene_map_full.rds
# ==============================================================================

# --- Logger and script location -------------------------------------------------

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
SCRIPT_REL <- "scripts/data_prep/download_metabric.R"
if (!file.exists(file.path(REPO_ROOT, SCRIPT_REL))) {
  stop("This script must run from its place in the repository: ", SCRIPT_REL)
}
# Data folder: TNBC19_DATA_DIR when it is set and not empty, otherwise data/
DATA_DIR <- local({
  d <- Sys.getenv("TNBC19_DATA_DIR")
  if (nzchar(d)) d else file.path(REPO_ROOT, "data")
})

# --- Arguments ----------------------------------------------------------------

usage <- "Usage: Rscript download_metabric.R --out <dir> [--force] [--allow-data-dir]"
args  <- commandArgs(trailingOnly = TRUE)
out_dir    <- NA_character_
force      <- FALSE
allow_data <- FALSE
i <- 1L
while (i <= length(args)) {
  a <- args[i]
  if (a == "--out") {
    if (i == length(args) || startsWith(args[i + 1L], "--")) {
      stop("--out needs a directory. ", usage)
    }
    out_dir <- args[i + 1L]
    i <- i + 2L
  } else if (startsWith(a, "--out=")) {
    out_dir <- sub("^--out=", "", a)
    i <- i + 1L
  } else if (a == "--force") {
    force <- TRUE
    i <- i + 1L
  } else if (a == "--allow-data-dir") {
    allow_data <- TRUE
    i <- i + 1L
  } else {
    stop("Unknown argument: ", a, "\n", usage)
  }
}
if (is.na(out_dir) || !nzchar(out_dir)) {
  stop("--out <dir> is required. There is no default: data/ may be a link ",
       "to a folder shared with other analyses, write elsewhere and copy.\n",
       usage)
}

# --- Output guards ----------------------------------------------------------------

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

in_data <- writes_in_data(out_dir)
if (in_data && !allow_data) {
  stop("Refusing to write inside the data folder ", DATA_DIR, ": --out ",
       out_dir, "\nWrite elsewhere and copy, or add --allow-data-dir.")
}

out_files <- c(
  clinical        = file.path(out_dir, "metabric_clinical.rds"),
  sample_clinical = file.path(out_dir, "metabric_sample_clinical.rds"),
  expression      = file.path(out_dir, "metabric_expression_full.rds"),
  gene_map        = file.path(out_dir, "metabric_gene_map_full.rds"))
prov_files <- paste0(out_files, ".provenance.txt")

# Refuse before any download, so that nothing is fetched for nothing
existing <- c(out_files, prov_files)[file.exists(c(out_files, prov_files))]
if (length(existing) > 0 && !force) {
  stop("Refusing to overwrite existing output file(s):\n  ",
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

# --- Packages and constants -----------------------------------------------------

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(dplyr, warn.conflicts = FALSE)
  library(tidyr)
  library(tibble)
})

log_step("=== METABRIC download from cBioPortal (full mRNA profile) ===")

CBIO_BASE       <- "https://www.cbioportal.org/api"
STUDY_ID        <- "brca_metabric"
PROFILE_ID      <- "brca_metabric_mrna"
GENE_BATCH_SIZE <- 250L   # HUGO symbols per molecular-data request
MAX_TRIES       <- 5L

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
log_step(sprintf("Output folder: %s%s", normalizePath(out_dir, winslash = "/"),
                 if (force) " (--force: existing files are overwritten)" else ""))
if (in_data) {
  log_step("--allow-data-dir given: writing inside the data folder")
}

# --- API helpers ----------------------------------------------------------------

# GET with query parameters and a JSON accept header, parsed with
# fromJSON(flatten = TRUE), with retries and a stop on a persistent error
cbio_get <- function(endpoint, ...) {
  url <- paste0(CBIO_BASE, endpoint)
  for (k in seq_len(MAX_TRIES)) {
    resp <- tryCatch(GET(url, query = list(...),
                         add_headers(accept = "application/json")),
                     error = function(e) e)
    if (!inherits(resp, "error") && status_code(resp) == 200) {
      return(fromJSON(content(resp, as = "text", encoding = "UTF-8"),
                      flatten = TRUE))
    }
    msg <- if (inherits(resp, "error")) conditionMessage(resp) else
      paste("HTTP", status_code(resp))
    log_step(sprintf("GET %s failed (%s), try %d/%d", endpoint, msg, k,
                     MAX_TRIES))
    if (k < MAX_TRIES) Sys.sleep(2^k)
  }
  stop("API error after ", MAX_TRIES, " tries for ", url)
}

# POST of the molecular-data filter. Returns the parsed data.frame (empty
# list when no gene of the batch is in the profile).
cbio_fetch_expr <- function(entrez_ids, sample_ids) {
  url  <- paste0(CBIO_BASE, "/molecular-profiles/", PROFILE_ID,
                 "/molecular-data/fetch")
  body <- toJSON(list(entrezGeneIds = entrez_ids, sampleIds = sample_ids),
                 auto_unbox = FALSE)
  for (k in seq_len(MAX_TRIES)) {
    resp <- tryCatch(POST(url, body = body, content_type_json(),
                          add_headers(accept = "application/json")),
                     error = function(e) e)
    if (!inherits(resp, "error") && status_code(resp) == 200) {
      return(fromJSON(content(resp, as = "text", encoding = "UTF-8"),
                      flatten = TRUE))
    }
    msg <- if (inherits(resp, "error")) conditionMessage(resp) else
      paste("HTTP", status_code(resp))
    log_step(sprintf("POST molecular-data failed (%s), try %d/%d", msg, k,
                     MAX_TRIES))
    if (k < MAX_TRIES) Sys.sleep(2^k)
  }
  stop("API error after ", MAX_TRIES, " tries for ", url)
}

# --- Server and study metadata (for provenance) --------------------------------

retrieved_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
info     <- cbio_get("/info")
study    <- cbio_get(paste0("/studies/", STUDY_ID))
profiles <- cbio_get(paste0("/studies/", STUDY_ID, "/molecular-profiles"))

log_step(sprintf("cBioPortal %s (db %s, gene table %s)", info$portalVersion,
                 info$dbVersion, info$geneTableVersion))
log_step(sprintf("Study %s: '%s', importDate %s, %d samples, %d with mRNA microarray",
                 study$studyId, study$name, study$importDate,
                 study$allSampleCount, study$mrnaMicroarraySampleCount))

prof <- profiles[profiles$molecularProfileId == PROFILE_ID, ]
if (nrow(prof) != 1 || prof$molecularAlterationType != "MRNA_EXPRESSION" ||
    prof$datatype != "CONTINUOUS") {
  stop("Profile ", PROFILE_ID, " not found as a CONTINUOUS MRNA_EXPRESSION ",
       "profile of ", STUDY_ID)
}
first_mrna_profile <- profiles %>%
  filter(grepl("mrna", molecularProfileId, ignore.case = TRUE),
         molecularAlterationType == "MRNA_EXPRESSION") %>%
  slice(1)
log_step(sprintf("Profile %s: '%s' (first MRNA_EXPRESSION profile with mrna in its id: %s)",
                 PROFILE_ID, prof$name, first_mrna_profile$molecularProfileId))

# --- 1. Patient clinical --------------------------------------------------------

log_step("Patient clinical data")
clinical_raw <- cbio_get(paste0("/studies/", STUDY_ID, "/clinical-data"),
                         clinicalDataType = "PATIENT", projection = "DETAILED")
clinical_mb <- clinical_raw %>%
  select(patientId, clinicalAttributeId, value) %>%
  pivot_wider(names_from = clinicalAttributeId, values_from = value)
log_step(sprintf("  %d records -> %d patients x %d columns", nrow(clinical_raw),
                 nrow(clinical_mb), ncol(clinical_mb)))

# --- 2. Sample clinical ---------------------------------------------------------

log_step("Sample clinical data")
sample_raw <- cbio_get(paste0("/studies/", STUDY_ID, "/clinical-data"),
                       clinicalDataType = "SAMPLE", projection = "DETAILED")
sample_clinical <- sample_raw %>%
  select(patientId, sampleId, clinicalAttributeId, value) %>%
  pivot_wider(names_from = clinicalAttributeId, values_from = value)
log_step(sprintf("  %d records -> %d samples x %d columns", nrow(sample_raw),
                 nrow(sample_clinical), ncol(sample_clinical)))

# --- 3. Full expression profile -------------------------------------------------

# Every gene known to the portal. pageSize is sent as a string: httr would
# encode the number 100000 as "1e+05", which the API rejects.
genes_meta <- GET(paste0(CBIO_BASE, "/genes"), query = list(projection = "META"),
                  add_headers(accept = "application/json"))
n_genes_server <- as.integer(headers(genes_meta)[["total-count"]])
if (status_code(genes_meta) != 200 || length(n_genes_server) != 1) {
  stop("Could not read the gene count (GET /genes?projection=META)")
}
genes_all <- cbio_get("/genes", projection = "SUMMARY",
                      pageSize = "100000", pageNumber = "0")
if (nrow(genes_all) != n_genes_server) {
  stop(sprintf("Gene table incomplete: %d rows, server total-count %d",
               nrow(genes_all), n_genes_server))
}
gene_table <- genes_all %>%
  select(entrezGeneId, hugoGeneSymbol) %>%
  distinct()
log_step(sprintf("Gene table: %d genes (%d distinct symbols)", nrow(gene_table),
                 length(unique(gene_table$hugoGeneSymbol))))

samples    <- cbio_get(paste0("/studies/", STUDY_ID, "/samples"))
sample_ids <- samples$sampleId
log_step(sprintf("Samples queried: %d", length(sample_ids)))

# Batches of whole symbols, in C-locale symbol order
symbols  <- unique(gene_table$hugoGeneSymbol)
symbols  <- symbols[order(symbols, method = "radix")]
sym_batch <- setNames(ceiling(seq_along(symbols) / GENE_BATCH_SIZE), symbols)
gene_table$batch <- unname(sym_batch[gene_table$hugoGeneSymbol])
n_batches <- max(gene_table$batch)
log_step(sprintf("Fetching %s in %d batches of %d symbols", PROFILE_ID,
                 n_batches, GENE_BATCH_SIZE))

gene_map <- gene_table %>% select(entrezGeneId, hugoGeneSymbol)
wide_list    <- vector("list", n_batches)
n_records    <- 0
n_collapsed  <- 0      # (symbol, sample) cells that were averaged
entrez_found <- integer(0)
t_start <- Sys.time()
for (b in seq_len(n_batches)) {
  batch_entrez <- gene_table$entrezGeneId[gene_table$batch == b]
  batch_data   <- cbio_fetch_expr(batch_entrez, sample_ids)
  if (is.data.frame(batch_data) && nrow(batch_data) > 0) {
    n_records    <- n_records + nrow(batch_data)
    entrez_found <- c(entrez_found, unique(batch_data$entrezGeneId))
    batch_long <- batch_data %>%
      inner_join(gene_map, by = "entrezGeneId") %>%
      select(sampleId, hugoGeneSymbol, value)
    n_collapsed <- n_collapsed +
      sum(duplicated(batch_long[, c("hugoGeneSymbol", "sampleId")]))
    wide_list[[b]] <- batch_long %>%
      pivot_wider(names_from = sampleId, values_from = value, values_fn = mean)
  }
  if (b %% 10 == 0 || b == n_batches) {
    log_step(sprintf("  batch %d/%d, %d records so far, %d genes, %.1f min",
                     b, n_batches, n_records, length(entrez_found),
                     as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
  rm(batch_data)
  invisible(gc(verbose = FALSE))
}

# Samples missing from a batch become NA columns, as in one global pivot
expr_bound <- bind_rows(wide_list)
rm(wide_list)
invisible(gc(verbose = FALSE))
if (anyDuplicated(expr_bound$hugoGeneSymbol)) {
  stop("A symbol was split across batches, per-batch pivot is not valid")
}
expr_samples <- sample_ids[sample_ids %in% names(expr_bound)]
expr_wide <- expr_bound[order(expr_bound$hugoGeneSymbol, method = "radix"),
                        c("hugoGeneSymbol", expr_samples)] %>%
  column_to_rownames("hugoGeneSymbol")
rm(expr_bound)
invisible(gc(verbose = FALSE))

# Scale check, same rule as assert_scale(mat, "log2") in _config.R
expr_mat_chk <- as.matrix(expr_wide)
if (!(max(expr_mat_chk, na.rm = TRUE) < 25)) {
  stop(sprintf("Scale mismatch: max=%.2f incompatible with expected 'log2'",
               max(expr_mat_chk, na.rm = TRUE)))
}
n_na_cells <- sum(is.na(expr_mat_chk))
n_na_genes <- sum(rowSums(is.na(expr_mat_chk)) > 0)
val_range  <- range(expr_mat_chk, na.rm = TRUE)
rm(expr_mat_chk)
log_step(sprintf("Expression: %d records -> %d genes x %d samples, %d NA cells in %d genes, %d collapsed cells",
                 n_records, nrow(expr_wide), ncol(expr_wide), n_na_cells,
                 n_na_genes, n_collapsed))
if (ncol(expr_wide) != study$mrnaMicroarraySampleCount) {
  log_step(sprintf("WARNING: %d samples with data, study reports %d",
                   ncol(expr_wide), study$mrnaMicroarraySampleCount))
}

gene_map_full <- as.data.frame(gene_map[gene_map$entrezGeneId %in%
                                           entrez_found, ])
gene_map_full <- gene_map_full[order(gene_map_full$hugoGeneSymbol,
                                     gene_map_full$entrezGeneId,
                                     method = "radix"), ]
rownames(gene_map_full) <- NULL

# --- Write outputs and provenance -------------------------------------------------

pkgs <- c("httr", "jsonlite", "dplyr", "tidyr", "tibble")
pkg_versions <- paste(
  sprintf("%s %s", pkgs,
          vapply(pkgs, function(p) as.character(packageVersion(p)), "")),
  collapse = ", ")

script_lines <- c(
  sprintf("script: %s", SCRIPT_REL),
  sprintf("script_sha256 (LF line endings): %s", sha256_file(script_file, lf = TRUE)),
  sprintf("git_commit: %s", git_commit()),
  sprintf("command: Rscript %s %s", SCRIPT_REL, paste(args, collapse = " ")))

server_lines <- c(
  sprintf("server: %s", CBIO_BASE),
  sprintf("server /info: portalVersion %s, dbVersion %s, geneTableVersion %s, gitCommitId %s",
          info$portalVersion, info$dbVersion, info$geneTableVersion,
          info$gitCommitId),
  sprintf("study: %s (%s), importDate %s, citation: %s, pmid %s",
          study$studyId, study$name, study$importDate, study$citation,
          study$pmid),
  sprintf("study sample counts: allSampleCount %d, mrnaMicroarraySampleCount %d",
          study$allSampleCount, study$mrnaMicroarraySampleCount))

write_with_provenance <- function(obj, path, source_lines, object_lines) {
  prov <- paste0(path, ".provenance.txt")
  # An old provenance file is removed first, so that a failure below never
  # leaves a new .rds next to the provenance of the previous one
  if (file.exists(prov)) file.remove(prov)
  tmp <- paste0(path, ".tmp")
  saveRDS(obj, tmp)
  if (file.exists(path)) file.remove(path)
  if (!file.rename(tmp, path)) stop("Could not move ", tmp, " to ", path)
  md5    <- unname(tools::md5sum(path))
  sha256 <- sha256_file(path)
  writeLines(c(
    sprintf("file: %s", basename(path)),
    sprintf("created: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("data retrieved from the server: %s", retrieved_at),
    script_lines,
    "source: cBioPortal public REST API",
    server_lines,
    source_lines,
    object_lines,
    sprintf("R: %s", R.version.string),
    sprintf("packages: %s", pkg_versions),
    sprintf("md5: %s", md5),
    sprintf("sha256: %s", sha256)),
    prov)
  log_step(sprintf("Wrote %s (md5 %s)", path, md5))
}

write_with_provenance(
  clinical_mb, out_files[["clinical"]],
  c(sprintf("endpoint: GET /studies/%s/clinical-data?clinicalDataType=PATIENT&projection=DETAILED",
            STUDY_ID),
    "processing: select(patientId, clinicalAttributeId, value), pivot_wider(names_from = clinicalAttributeId, values_from = value)"),
  sprintf("object: %s, %d patients x %d columns (%d records)",
          paste(class(clinical_mb), collapse = "/"), nrow(clinical_mb),
          ncol(clinical_mb), nrow(clinical_raw)))

write_with_provenance(
  sample_clinical, out_files[["sample_clinical"]],
  c(sprintf("endpoint: GET /studies/%s/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED",
            STUDY_ID),
    "processing: select(patientId, sampleId, clinicalAttributeId, value), pivot_wider(names_from = clinicalAttributeId, values_from = value)"),
  sprintf("object: %s, %d samples x %d columns (%d records)",
          paste(class(sample_clinical), collapse = "/"),
          nrow(sample_clinical), ncol(sample_clinical), nrow(sample_raw)))

expr_source <- c(
  sprintf("profile: %s ('%s', %s, %s): %s", PROFILE_ID, prof$name,
          prof$molecularAlterationType, prof$datatype, prof$description),
  sprintf("endpoints: GET /genes (projection SUMMARY, %d genes, total-count %d), GET /studies/%s/samples (%d samples), POST /molecular-profiles/%s/molecular-data/fetch (entrezGeneIds + sampleIds, %d batches of %d symbols)",
          nrow(genes_all), n_genes_server, STUDY_ID, length(sample_ids),
          PROFILE_ID, n_batches, GENE_BATCH_SIZE),
  sprintf("records returned: %d (the API omits NA cells)", n_records),
  "processing: inner_join(gene map, by = entrezGeneId), pivot_wider(names_from = sampleId, values_from = value, values_fn = mean), no filtering or transformation",
  sprintf("duplicated symbols: (symbol, sample) cells averaged by values_fn = mean: %d", n_collapsed),
  "symbols: as served by cBioPortal (open reading frame symbols in upper case, e.g. C19ORF33)")

write_with_provenance(
  expr_wide, out_files[["expression"]], expr_source,
  c(sprintf("object: data.frame, %d genes (HUGO symbols, row names, C-locale order) x %d samples (order of /samples)",
            nrow(expr_wide), ncol(expr_wide)),
    sprintf("NA cells: %d in %d genes, value range %.4f to %.4f (log2 intensity)",
            n_na_cells, n_na_genes, val_range[1], val_range[2])))

write_with_provenance(
  gene_map_full, out_files[["gene_map"]],
  c("endpoint: GET /genes (projection SUMMARY)",
    sprintf("content: entrezGeneId and hugoGeneSymbol of the %d Entrez genes with at least one value in %s",
            nrow(gene_map_full), PROFILE_ID)),
  sprintf("object: data.frame, %d rows x 2 columns, %d distinct symbols",
          nrow(gene_map_full), length(unique(gene_map_full$hugoGeneSymbol))))

log_step("Done.")
