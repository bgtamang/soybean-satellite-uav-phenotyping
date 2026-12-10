#!/bin/bash
###############################################################################
#
#   02_script_generator.sh
#   Single-date models: find the flight timepoints and write the SLURM task map
#
#   Reads each harmonized CSV to find unique Timepoint values using
#   awk (no R dependency), then builds a task map for the SLURM array job.
#
#   Usage:
#     bash 02_single_date_models/slurm/02_script_generator.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STEP_DIR="$(dirname "$SCRIPT_DIR")"
PROJECT_ROOT="$(dirname "$STEP_DIR")"

GEN_DIR="${SCRIPT_DIR}/generated"
mkdir -p "$GEN_DIR"

DATA_DIR="${PROJECT_ROOT}/data/processed"
DATASETS=("SF_UAV" "EF_UAV" "SF_SATELLITE" "EF_SATELLITE")
TARGETS=("yield" "peak_lai")

TASK_MAP="${GEN_DIR}/task_map.txt"

echo "# Single-date models, task map: TASK_ID DATASET TIMEPOINT TARGET" > "$TASK_MAP"
echo "# Generated: $(date '+%Y-%m-%d %H:%M:%S')" >> "$TASK_MAP"

TASK_ID=0

for DS in "${DATASETS[@]}"; do
    CSV_FILE="${DATA_DIR}/${DS}_harmonized.csv"
    if [ ! -f "$CSV_FILE" ]; then
        echo "WARNING: ${CSV_FILE} not found. Skipping ${DS}."
        continue
    fi

    # Find Timepoint column index from header, extract unique sorted values
    TP_COL=$(head -1 "$CSV_FILE" | tr ',' '\n' | grep -n '^"*Timepoint"*$' | cut -d: -f1)

    if [ -z "$TP_COL" ]; then
        echo "WARNING: Timepoint column not found in ${DS}. Skipping."
        continue
    fi

    TIMEPOINTS=$(awk -F',' -v col="$TP_COL" 'NR>1 {gsub(/"/, "", $col); if ($col != "" && $col != "NA") print $col}' "$CSV_FILE" | sort -u | sort -V)

    echo "  ${DS}: $(echo $TIMEPOINTS | tr '\n' ' ')"

    for TP in ${TIMEPOINTS}; do
        for TG in "${TARGETS[@]}"; do
            TASK_ID=$((TASK_ID + 1))
            echo "${TASK_ID} ${DS} ${TP} ${TG}" >> "$TASK_MAP"
        done
    done
done

N_TASKS=${TASK_ID}

echo ""
echo "Task map: ${TASK_MAP}"
echo "Total tasks: ${N_TASKS}"
echo ""

echo "${N_TASKS}" > "${GEN_DIR}/n_tasks.txt"

echo "Done. Next steps:"
echo "  1. Review task map:  cat ${TASK_MAP}"
echo "  2. Submit:           sbatch ${SCRIPT_DIR}/02_submit.sh"
