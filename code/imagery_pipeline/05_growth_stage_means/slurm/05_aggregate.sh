#!/bin/bash
###############################################################################
#
#   05_aggregate.sh
#   Soybean Remote Sensing Pipeline -- Growth-stage mean models: aggregation job
#
#   Submits the aggregation job of the growth-stage mean models to SLURM.  It
#   must run after all array tasks of the growth-stage mean models are
#   complete (pass the array job ID to make SLURM wait for them).
#
#   Usage:
#     # Submit with dependency on the array job:
#     bash 05_growth_stage_means/slurm/05_aggregate.sh <JOB_ID>
#
#     # Or standalone (after all tasks have completed):
#     bash 05_growth_stage_means/slurm/05_aggregate.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

set -euo pipefail

# ---- Resolve project root ---------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STEP_DIR="$(dirname "$SCRIPT_DIR")"
PROJECT_ROOT="$(dirname "$STEP_DIR")"

# Optional dependency job ID (first argument)
DEP_JOB_ID="${1:-}"

echo "============================================================"
echo "  Soybean Remote Sensing Pipeline"
echo "  Growth-stage mean models: aggregation -- SLURM submission"
echo "============================================================"
echo ""
echo "Project root: ${PROJECT_ROOT}"
echo ""

# ---- Ensure output directories exist ----------------------------------------
mkdir -p "${PROJECT_ROOT}/outputs/logs"
mkdir -p "${PROJECT_ROOT}/outputs/growth_stage_means"

# ---- Check that growth-stage mean results exist --------------------------------------
N_RESULTS=$(ls -1 "${PROJECT_ROOT}"/outputs/growth_stage_means/*_results.rds 2>/dev/null | wc -l || echo "0")
N_COMPARISONS=$(ls -1 "${PROJECT_ROOT}"/outputs/growth_stage_means/*_stacking_comparison.csv 2>/dev/null | wc -l || echo "0")

echo "Found ${N_RESULTS} growth-stage mean RDS result files."
echo "Found ${N_COMPARISONS} growth-stage mean comparison CSV files."

if [ "${N_RESULTS}" -eq 0 ] && [ "${N_COMPARISONS}" -eq 0 ] && [ -z "${DEP_JOB_ID}" ]; then
  echo "WARNING: No growth-stage mean result files found and no dependency specified."
  echo "  Results may not be available yet."
fi

echo ""

# ---- Build sbatch arguments -------------------------------------------------
SBATCH_ARGS=(
    --job-name=soybean_means_agg
    --output="${PROJECT_ROOT}/outputs/logs/growth_stage_means_aggregate_%j.out"
    --error="${PROJECT_ROOT}/outputs/logs/growth_stage_means_aggregate_%j.err"
    --nodes=1
    --ntasks=1
    --cpus-per-task=4
    --mem=16G
    --time=01:00:00
    --partition=normal
    --mail-type=END,FAIL
    --mail-user=your.email@example.org
)

if [ -n "${DEP_JOB_ID}" ]; then
    SBATCH_ARGS+=(--dependency=afterok:${DEP_JOB_ID})
    echo "Dependency: afterok:${DEP_JOB_ID}"
fi

# ---- Submit aggregation job -------------------------------------------------
cd "${PROJECT_ROOT}"

SUBMIT_OUTPUT=$(sbatch "${SBATCH_ARGS[@]}" \
    --wrap="module load R && Rscript --vanilla ${PROJECT_ROOT}/05_growth_stage_means/05c_aggregate_results.R")

AGG_JOB_ID=$(echo "$SUBMIT_OUTPUT" | grep -oP '\d+$')

echo ""
echo "${SUBMIT_OUTPUT}"
echo ""
echo "============================================================"
echo "  Aggregation job submitted!"
echo "  Job ID: ${AGG_JOB_ID}"
echo "============================================================"
echo ""
echo "Monitor with:"
echo "  squeue -j ${AGG_JOB_ID}"
echo "  tail -f outputs/logs/growth_stage_means_aggregate_${AGG_JOB_ID}.out"
echo ""
echo "Key outputs (after completion):"
echo "  outputs/growth_stage_means/growth_stage_means_stacking_comparison.csv"
echo "  outputs/growth_stage_means/growth_stage_means_platform_comparison.csv"
echo "  outputs/growth_stage_means/growth_stage_means_base_model_contributions.csv"
echo "  outputs/growth_stage_means/growth_stage_means_all_results.csv"
echo ""
