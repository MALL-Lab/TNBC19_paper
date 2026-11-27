#!/bin/bash
#SBATCH --job-name=tnbc19_pipe
#SBATCH --output=cluster/slurm-%j.out
#SBATCH --error=cluster/slurm-%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --partition=medium

# ==============================================================================
# Example SLURM job for CESGA FinisTerrae III: full TNBC-19 pipeline. Adapt
# the partition, the module and the library path to another cluster.
#
# Usage from the root of the checkout on the cluster scratch (the folder of
# build_paper.sh, with data/ in it or TNBC19_DATA_DIR set):
#   sbatch cluster/run_pipeline.sbatch
#
# Requested resources (with margin, not measured):
#   - 8 CPUs: headroom for multithreaded BLAS/OpenMP (capped at 2 below)
#   - 32 GB: holds METABRIC microarray + TCGA SE + SCAN-B 9k expr in memory
#   - 6 h: generous margin (the reference run took 30 to 45 min on a
#     workstation)
# ==============================================================================

set -euo pipefail

echo "=== Job ${SLURM_JOB_ID:-local} on $(hostname) ==="
echo "    Submitted: $(date)"
echo "    Working dir: $(pwd)"
echo "    CPUs: ${SLURM_CPUS_PER_TASK:-?}, mem: ${SLURM_MEM_PER_NODE:-?} MB"
echo

# --- Load R apptainer container -----------------------------------------------
# This module provides R 4.5.2 with Bioconductor 3.21. The reference run used
# R 4.5.2 with Bioconductor 3.22 on Windows, so the outputs can differ.
module purge
module load cesga/system R/4.5.2-bioconductor-3.21-apptainer

# Make user library visible to the R interpreter inside the container
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"

# Limit BLAS/OpenMP threads (no script runs in parallel)
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2

# --- Verify environment --------------------------------------------------------
Rscript - <<'RVERIFY'
cat("R:", R.version.string, "\n")
cat("libPaths:\n")
print(.libPaths())
RVERIFY

# --- Run the full pipeline ----------------------------------------------------
# `Rscript` from the apptainer module is a bash function, not a binary.
# Functions are NOT inherited by child shells unless exported with `-f`.
# build_paper.sh runs in a subshell (`bash ...`), so we both export the
# function and pass RSCRIPT in the env.
export -f Rscript
export RSCRIPT=Rscript

echo
echo "=== Starting build_paper.sh at $(date) ==="
bash build_paper.sh

echo
echo "=== Done at $(date) ==="
