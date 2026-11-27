#!/usr/bin/env bash
# ==============================================================================
# Full build script of the TNBC-19 analysis
#
# Order matters: pipeline.R produces the base RDS files that downstream
# scripts consume. Each script reads the outputs of the steps before it and
# saves to results/ or figures/.
#
# Sourced by the steps, not run as steps here:
#   scripts/_config.R      shared configuration (sourced by most steps)
#   scripts/signatures.R   gene lists and coefficients of the signatures
#   scripts/derivation.R   derivation procedure of the signature
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# Input data: data/ next to this script, or the folder named by
# TNBC19_DATA_DIR (scripts/_config.R reads the same variable)
DATA_DIR="${TNBC19_DATA_DIR:-$SCRIPT_DIR/data}"

# Detect Rscript. Order:
#   1. Honour caller's $RSCRIPT (set by SLURM script or interactive override).
#      Module-loaded environments (CESGA apptainer) export Rscript as a shell
#      function which does not survive a subshell, so the caller must pass it
#      explicitly via env.
#   2. Fall back to Rscript on PATH.
#   3. Fall back to the Windows default install path.
if [[ -n "${RSCRIPT:-}" ]]; then
  : # honour caller's choice as-is
elif command -v Rscript >/dev/null 2>&1; then
  RSCRIPT="Rscript"
elif [[ -x "/c/Program Files/R/R-4.5.2/bin/Rscript.exe" ]]; then
  RSCRIPT="/c/Program Files/R/R-4.5.2/bin/Rscript.exe"
else
  echo "ERROR: Rscript not found on PATH and R-4.5.2 not at default location." >&2
  exit 1
fi

run_step () {
  local label="$1"
  local script="$2"
  echo
  echo "=== [$label] $script ==="
  "$RSCRIPT" --vanilla "scripts/$script"
}

# --- Reproducibility manifest (session info, package versions) -------------
run_step "00/32 Session info"              00_session_info.R

# --- Base pipeline (produces counts_*, metadata_*, lasso_*, validation_*) ---
run_step "01/32 Base pipeline"             pipeline.R

# --- Core survival analyses (consume pipeline.R outputs) -------------------
run_step "02/32 Multivariable + spline"    multivariable_clinical.R
run_step "03/32 Survival metrics + cal"    survival_metrics.R
run_step "04/32 Nested 10-fold CV (full)"  nested_cv.R
run_step "05/32 Nested 10-fold CV lambda"  nested_cv_lambda.R
run_step "06/32 External recalibration"    recalibration_external.R
run_step "07/32 Nomogram + validate"       nomogram.R
run_step "08/32 Brier + DCA"               brier_dca.R

# --- Second RNA-seq external: FUSCC-TNBC (optional: skip if data missing) ---
if [[ -f "$DATA_DIR/FUSCC-TNBC/FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv" ]]; then
  run_step "09/32 FUSCC-TNBC validation"   fuscc_validation.R
else
  echo
  echo "=== [09/32 FUSCC-TNBC validation] SKIPPED ($DATA_DIR/FUSCC-TNBC/ not populated) ==="
fi

# --- Supportive OS external: Wang 2024 spatial TNBC --------------------------
# Writes aggregate TSVs only. The per-patient cache results/wang_risk_scores.rds
# (gitignored) feeds benchmark_conte.R, cohort_ph_sensitivity.R and
# metabric_7gene_analysis.R.
if [[ -f "$DATA_DIR/Wang2024/bulk_count.RDS" ]]; then
  run_step "09b/32 Wang 2024 validation"   wang_validation.R
else
  echo
  echo "=== [09b/32 Wang 2024 validation] SKIPPED ($DATA_DIR/Wang2024/ not populated) ==="
fi

# --- Benchmarks --------------------------------------------------------------
run_step "10/32 Fair benchmark"            benchmark_fair.R
run_step "10b/32 Paired benchmark (dC)"    benchmark_paired.R
# TNBC-19 vs Conte 2024 IGG in the 5 cohorts (aggregate TSV only). For QC it
# reads benchmark_fair.tsv (step 10), validation_fuscc.tsv, wang_validation.tsv
# and the FUSCC/Wang caches (steps 09, 09b). FUSCC and Wang are skipped inside
# the script when their data are absent.
run_step "10c/32 Conte 2024 IGG benchmark" benchmark_conte.R

# --- Sensitivity analyses ----------------------------------------------------
run_step "11/32 Sensitivity lambda"        sensitivity_lambda.R
run_step "12/32 Sensitivity screening"     sensitivity_screening.R

# --- Clinical + treatment ----------------------------------------------------
run_step "13/32 Treatment control"         treatment_control.R
run_step "14/32 METABRIC 7-gene"           metabric_7gene_analysis.R
run_step "15/32 Table 1 clinical"          table1_clinical.R

# --- Molecular subtypes + TF activity ---------------------------------------
run_step "16/32 TNBC subtypes"             tnbc_subtypes_signed.R
# C-index intra-subtype (in-sample): tests if TNBC-19 discriminates
# uniformly within Lehmann/Burstein subtypes, or if there is heterogeneity
# by subtype. Consumes results/tnbc_subtypes_signed.rds (from step 16).
run_step "17/32 C-index by subtype"        cindex_by_subtype.R
run_step "18/32 ULM CollecTRI"             ulm_collectri.R
run_step "19/32 ULM CollecTRI validation"  ulm_collectri_validation.R
run_step "19b/32 TF survival figure"       figure_tf_activity_survival.R
run_step "20/32 Immune infiltration"       immune_infiltration.R

# --- Sensitivity: METABRIC PH violation ------------------------------------
# ph_schoenfeld.tsv shows a PH violation in METABRIC. This script
# reports time-varying HR and period-split Cox (0-5y vs >5y) and a 5y
# landmark to make the time dependence explicit for readers.
run_step "21/32 METABRIC PH sensitivity"   metabric_ph_sensitivity.R

# --- Sensitivity: METABRIC 7 vs 18 genes ------------------------------------
# The side-by-side supplementary table of the 18-gene and 7-gene scores:
# TNBC-19 on the 18 genes of the full profile next to the fixed 7-gene
# subset. Its QC reads the outputs of steps 01, 02, 03 and 21 and stops the
# build unless the 18-gene column reproduces them and the 7-gene column its
# reference values (EXPECTED_7 in the script).
run_step "21b/32 METABRIC 7 vs 18 genes"   metabric_7vs18.R

# --- Sensitivity: cross-cohort PH generalization ---------------------------
# Generalizes the PH sensitivity analysis to all 5 cohorts (SCAN-B_test,
# TCGA, METABRIC, FUSCC, Wang) to check if the "early prognostic window" (HR
# 0-5y >> HR 5y+) observed in METABRIC is consistent cross-cohort or
# METABRIC-specific. FUSCC endpoint is RFS (flagged in output).
run_step "22/32 Cohort PH sensitivity"     cohort_ph_sensitivity.R

# --- Supplementary: signature coverage table -------------------------------
# Table S1 of manuscript: N patients, events, EPV and signature coverage
# (% of signature genes present in each expression profile, 18/19 in the
# full METABRIC microarray profile).
run_step "23/32 Coverage table"            coverage_table.R

# --- QC: cross-cohort batch effect on signature genes ---------------------
# Mixed platforms (RNA-seq SCAN-B/TCGA + microarray METABRIC):
# does cohort dominate variance over the OS event signal? Reports
# results/batch_pca_variance.tsv + figures/FigureS_batch_pca.png.
run_step "24/32 Batch effect QC"           _qc_batch_check.R

# --- Figures -----------------------------------------------------------------
run_step "25/32 CONSORT flow"              figure_consort.R
run_step "26/32 TF panel"                  figure_tf_panel.R
run_step "27/32 Benchmark forest plots"    figure_benchmark_forest.R
run_step "28/32 Time-dependent AUC"        figure_time_dependent_auc.R

# --- Multiple testing: global BH pool --------------------------------------
# The FDR is computed once over the union of all primary test families
# (gene screening + TF Cox per cohort + immune Cox). Must run after all
# univariate Cox scripts have written their .rds.
run_step "29/32 Global BH pool"            bh_global.R

# --- Headline summary (single source of truth for manuscript) ---------------
run_step "30/32 Headline summary"          headline_summary.R

# --- Cross-cohort heterogeneity + post-hoc power ---------------------------
# Fixed-effect meta-analysis (I^2) of the early-window HR across cohorts and
# the minimum hazard ratio detectable per cohort given its event count.
# Reads cohort_ph_sensitivity.tsv, writes
# cohort_heterogeneity.tsv + power_min_detectable_hr.tsv.
run_step "31/32 Heterogeneity + power"     heterogeneity_power.R

# --- Main figure mosaics (5 composed main figures) --------------------------
# Assembles figures/Figure{1..5}_main.{png,svg} from results/*.tsv, embedding
# the supplementary PNG of a panel when it cannot be rebuilt. A panel that can
# be neither rebuilt nor embedded stops the step, unless a layout-only run is
# requested explicitly with FIGURES_ALLOW_PLACEHOLDERS=1.
run_step "32/32 Main figure mosaics"       figures_main.R

echo
echo "=== Done. ==="
