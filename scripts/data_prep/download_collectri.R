#!/usr/bin/env Rscript
# ==============================================================================
# Data prep: re-create the frozen CollecTRI network used by the paper
# (prior_knowledge/collectri_human_2026-08-05.rds) from the OmniPath REST API
#
# The snapshot was downloaded from the OmniPath REST API on 2026-08-05 (11:41
# UTC). The raw table had 64,516 rows and the signed network has 61,036
# interactions and 1,196 TFs. It was built with this rule, which this script
# applies:
#   1. GET https://omnipathdb.org/interactions?datasets=collectri
#      &genesymbols=true&fields=sources,references
#   2. Row sign (mor): consensus_stimulation / consensus_inhibition first,
#      then is_stimulation / is_inhibition, 0 when neither pair resolves it
#   3. Self-loops and NA or empty gene symbols are dropped
#   4. Aggregation by (source, target): sign of the sum of the non-zero row
#      signs (majority). Pairs with no signed row, or with a tie, are dropped
#   5. Result: data.frame(source, target, mor), mor integer, rows in the
#      (source, target) group order returned by dplyr
# Do not replace this rule. decoupleR::get_collectri() returns a different
# network (43,159 edges), and other sign rules (for instance unanimity, or row
# flags before consensus) can diverge on pairs whose rows carry conflicting
# signs.
#
# The paper never calls this script. The analysis scripts read the frozen
# snapshot through load_collectri_snapshot() in _config.R, which checks its
# sha256 and never downloads. This script documents how the snapshot is
# produced and re-creates it.
#
# Comparing a rebuild with the snapshot: RDS serialisation is not byte-stable
# (R version, compression and serialisation details change the bytes), so a
# rebuilt collectri_human.rds does NOT reproduce the snapshot sha256 even when
# its content is the same. Compare the content instead:
#   identical(readRDS("<out>/collectri_human.rds"), load_collectri_snapshot())
# The script runs that comparison itself when the snapshot is present and
# records the result in the provenance file. The OmniPath server exposes no
# release identifier, so a rebuild on a later date may legitimately differ.
# This is why the analysis reads the frozen snapshot and never downloads the
# network live.
#
# Writes (into --out, which is mandatory, there is no default):
#   collectri_rest_interactions.tsv     raw REST table as served
#   collectri_human.rds                 data.frame(source, target, mor)
#   collectri_human.rds.provenance.txt  date, endpoint, server, rule, sha256
#                                       of the raw table and of the output,
#                                       comparison with the snapshot, script
#                                       path and sha256 (of the file as it
#                                       is on disk), R and package versions
# Existing outputs are never overwritten unless --force is given.
#
# Usage (working directory inside this repository, for here::here()):
#   Rscript scripts/data_prep/download_collectri.R \
#     --out <dir> [--force]
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages(library(dplyr, warn.conflicts = FALSE))

# --- Arguments ---------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
i_out <- match("--out", args)
if (is.na(i_out) || i_out == length(args) || startsWith(args[i_out + 1], "--")) {
  stop("--out <dir> is required (no default, the script never writes into ",
       "data/ or into the repository on its own)")
}
OUT_DIR <- args[i_out + 1]
FORCE   <- "--force" %in% args

COLLECTRI_URL <- paste0("https://omnipathdb.org/interactions?",
                        "datasets=collectri&genesymbols=true",
                        "&fields=sources,references")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
out_int  <- file.path(OUT_DIR, "collectri_rest_interactions.tsv")
out_rds  <- file.path(OUT_DIR, "collectri_human.rds")
out_prov <- paste0(out_rds, ".provenance.txt")
existing <- c(out_int, out_rds, out_prov)
existing <- existing[file.exists(existing)]
if (length(existing) > 0 && !FORCE) {
  stop(sprintf(paste0("Refusing to overwrite existing file(s): %s. ",
                      "Re-run with --force to replace them."),
               paste(existing, collapse = ", ")))
}

# --- Helpers -----------------------------------------------------------------

sha256_file <- function(path) {
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(file = path, algo = "sha256"))
  }
  con <- file(path, open = "rb")
  on.exit(close(con))
  as.character(openssl::sha256(con))
}

pkg_version <- function(p) {
  tryCatch(as.character(packageVersion(p)), error = function(e) "not installed")
}

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                      value = TRUE))[1]
script_sha256 <- if (is.na(this_file)) "unknown (not run through Rscript)" else
  sha256_file(this_file)

# --- Download ----------------------------------------------------------------

about_txt <- tryCatch(
  readLines("https://omnipathdb.org/about", warn = FALSE)[1],
  error = function(e) "unavailable")
log_step(sprintf("OmniPath server: %s", about_txt))

log_step(sprintf("Downloading CollecTRI: %s", COLLECTRI_URL))
options(timeout = 300)
tmp <- tempfile(fileext = ".tsv")
download.file(COLLECTRI_URL, tmp, mode = "wb", quiet = TRUE)
download_date <- format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC")

df <- read.delim(tmp, sep = "\t", stringsAsFactors = FALSE)
needed <- c("source_genesymbol", "target_genesymbol", "is_stimulation",
            "is_inhibition", "consensus_stimulation", "consensus_inhibition")
if (nrow(df) == 0 || !all(needed %in% names(df))) {
  stop("Unexpected REST response: missing columns or no rows")
}
log_step(sprintf("  Downloaded %d rows", nrow(df)))

# --- Build the signed network (rule of the 2026-08-05 snapshot) --------------

to_bool <- function(x) tolower(trimws(as.character(x))) == "true"
df$is_stim   <- to_bool(df$is_stimulation)
df$is_inh    <- to_bool(df$is_inhibition)
df$cons_stim <- to_bool(df$consensus_stimulation)
df$cons_inh  <- to_bool(df$consensus_inhibition)
df$mor <- with(df, ifelse(cons_stim & !cons_inh, 1L,
                   ifelse(cons_inh & !cons_stim, -1L,
                   ifelse(is_stim & !is_inh, 1L,
                   ifelse(is_inh & !is_stim, -1L, 0L)))))

net <- data.frame(source = df$source_genesymbol, target = df$target_genesymbol,
                  mor = df$mor, stringsAsFactors = FALSE)
net <- subset(net, source != target & !is.na(source) & !is.na(target) &
                nzchar(source) & nzchar(target))
agg <- net %>%
  group_by(source, target) %>%
  summarise(mor = {
    nz <- mor[mor != 0]
    if (length(nz) == 0) 0L else {
      s <- sum(nz)
      if (s > 0) 1L else if (s < 0) -1L else 0L
    }
  }, .groups = "drop") %>%
  filter(mor != 0)
agg <- as.data.frame(agg)

n_tf     <- length(unique(agg$source))
n_target <- length(unique(agg$target))
log_step(sprintf("  Final net: %d signed interactions, %d TFs, %d targets",
                 nrow(agg), n_tf, n_target))

# --- Content comparison with the frozen snapshot ----------------------------

snapshot_line <- tryCatch({
  if (!file.exists(COLLECTRI_SNAPSHOT)) {
    sprintf("snapshot not found: %s", COLLECTRI_SNAPSHOT)
  } else {
    ref <- load_collectri_snapshot()
    same <- identical(agg, ref)
    k_new <- paste(agg$source, agg$target, agg$mor)
    k_ref <- paste(ref$source, ref$target, ref$mor)
    sprintf(paste0("identical() with %s: %s (only in rebuild: %d, ",
                   "only in snapshot: %d)"),
            basename(COLLECTRI_SNAPSHOT), same,
            length(setdiff(k_new, k_ref)), length(setdiff(k_ref, k_new)))
  }
}, error = function(e) sprintf("snapshot check failed: %s", conditionMessage(e)))
log_step(sprintf("  %s", snapshot_line))

# --- Write outputs and provenance --------------------------------------------

if (!file.copy(tmp, out_int, overwrite = TRUE)) {
  stop(sprintf("Could not write %s", out_int))
}
unlink(tmp)
saveRDS(agg, out_rds)
log_step(sprintf("Wrote %s and %s", out_int, out_rds))

prov <- c(
  sprintf("file: %s", basename(out_rds)),
  sprintf("date (UTC): %s", download_date),
  sprintf("endpoint: %s", COLLECTRI_URL),
  sprintf("server /about: %s", about_txt),
  "data release: the OmniPath server exposes no release identifier, the date and hashes identify this copy",
  "rule: as for the 2026-08-05 snapshot (consensus sign first, then row flags, no self-loops, majority of non-zero row signs per (source, target), ties dropped)",
  sprintf("raw table: %s, %d rows, sha256 %s",
          basename(out_int), nrow(df), sha256_file(out_int)),
  sprintf("output rows: %d", nrow(agg)),
  sprintf("output TFs (unique source): %d", n_tf),
  sprintf("output targets (unique target): %d", n_target),
  sprintf("output sha256: %s", sha256_file(out_rds)),
  "note: RDS bytes are not stable across R versions or runs, compare content with identical(), not the file sha256",
  sprintf("snapshot comparison: %s", snapshot_line),
  sprintf("script: %s", if (is.na(this_file)) "unknown" else this_file),
  sprintf("script sha256: %s", script_sha256),
  sprintf("R: %s", R.version.string),
  "packages:",
  sprintf("  %s %s", c("dplyr", "digest", "openssl", "here"),
          vapply(c("dplyr", "digest", "openssl", "here"), pkg_version,
                 character(1)))
)
writeLines(prov, out_prov)
log_step(sprintf("Wrote %s", out_prov))
log_step("Done.")
