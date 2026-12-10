#!/bin/bash
###############################################################################
#
#   04_aggregate.sh
#   Soybean Remote Sensing Pipeline -- Growth-stage window models: aggregation
#
#   SLURM script that runs 04b_aggregate_results.R after all array jobs of the
#   growth-stage window models are complete.
#
#   Can be submitted in two ways:
#
#   1. With dependency (automatic -- preferred):
#      sbatch --dependency=afterok:<JOB_ID> 04_aggregate.sh
#
#   2. Standalone (manual -- after checking all jobs finished):
#      sbatch 04_aggregate.sh
#      (or: bash 04_aggregate.sh)
#
#   Resources: 1 node, 4 cores, 16GB RAM, 1-hour wall time
#   (Aggregation is lightweight -- only reads RDS files and writes CSVs.)
#
#   Author:  Bishal G. Tamang
#
###############################################################################
#SBATCH --job-name=growth_stage_windows_agg
#SBATCH --output=/path/to/project/outputs/logs/growth_stage_windows_aggregate_%j.out
#SBATCH --error=/path/to/project/outputs/logs/growth_stage_windows_aggregate_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --partition=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

set -euo pipefail

# --- Resolve project root ---
PROJECT_ROOT="/path/to/project"

# Check project root
if [ ! -f "${PROJECT_ROOT}/config/config.R" ]; then
    echo "ERROR: Cannot find config/config.R in PROJECT_ROOT=${PROJECT_ROOT}"
    echo "       Set PROJECT_ROOT at the top of this script."
    exit 1
fi

echo "============================================================"
echo "  Soybean Remote Sensing Pipeline"
echo "  Growth-stage window models: results aggregation"
echo "============================================================"
echo ""
echo "Project root: ${PROJECT_ROOT}"
echo "Job ID: ${SLURM_JOB_ID:-local}"
echo "Start time: $(date '+%Y-%m-%d %H:%M:%S')"
echo ""

# --- Create required directories ---
mkdir -p "${PROJECT_ROOT}/outputs/logs"
mkdir -p "${PROJECT_ROOT}/outputs/growth_stage_windows"

# --- Load R module ---
module load R   # the R module of your cluster

# --- Change to project root ---
cd "${PROJECT_ROOT}"

# --- Check for growth-stage window result files ---
N_RESULTS=$(find "${PROJECT_ROOT}/outputs/growth_stage_windows" -name "*_results.rds" \
            -not -name "*checkpoint*" 2>/dev/null | wc -l)

if [ "$N_RESULTS" -eq 0 ]; then
    echo "WARNING: No growth-stage window result files found in outputs/growth_stage_windows/"
    echo "         Ensure modeling jobs completed before running aggregation."
    echo "         Continuing anyway (the R script will provide details)..."
fi
echo "Found ${N_RESULTS} result files to aggregate."
echo ""

# --- Run aggregation script ---
echo "Starting R aggregation script at $(date '+%Y-%m-%d %H:%M:%S')"

Rscript "${PROJECT_ROOT}/04_growth_stage_windows/04b_aggregate_results.R"

EXIT_CODE=$?

echo ""
echo "Aggregation finished with exit code: ${EXIT_CODE}"
echo "End time: $(date '+%Y-%m-%d %H:%M:%S')"
echo ""

# --- List output files ---
if [ "$EXIT_CODE" -eq 0 ]; then
    echo "Output files:"
    ls -lh "${PROJECT_ROOT}/outputs/growth_stage_windows/growth_stage_windows_"*.csv 2>/dev/null || true
    ls -lh "${PROJECT_ROOT}/outputs/growth_stage_windows/growth_stage_windows_"*.rds 2>/dev/null || true
    echo ""
    echo "============================================================"
    echo "  Growth-stage window models: aggregation completed successfully"
    echo "============================================================"
else
    echo "============================================================"
    echo "  Growth-stage window models: aggregation FAILED (exit code: ${EXIT_CODE})"
    echo "  Check outputs/logs/growth_stage_windows_aggregate_${SLURM_JOB_ID:-local}.err"
    echo "============================================================"
fi

exit ${EXIT_CODE}
