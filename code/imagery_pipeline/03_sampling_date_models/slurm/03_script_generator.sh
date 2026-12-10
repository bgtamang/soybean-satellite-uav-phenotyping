#!/bin/bash
###############################################################################
#
#   03_script_generator.sh
#   Soybean Remote Sensing Pipeline -- Sampling-date models: SLURM script generator
#
#   Generates individual R scripts for per-timepoint LAI prediction:
#     4 datasets x 10 LAI timepoints = 40 tasks
#
#   Per-timepoint LAI tasks filter on LAI_TP_Matched (DAP-aligned nearest-
#   neighbor matching within 5-day tolerance) rather than the raw Timepoint
#   column (per-platform folder numbering).  This ensures that spectral
#   data used to predict LAI_TP03 was acquired near the actual LAI_TP03
#   measurement date.
#
#   Tasks where no spectral observation aligns to a given LAI timepoint
#   (LAI_TP_Matched has no rows for that value) will exit cleanly.
#
#   Each generated script is a self-contained R file that:
#     1. Sources the pipeline configuration and utilities
#     2. Loads data for its assigned dataset
#     3. Filters to LAI-aligned spectral observations
#     4. Runs the modeling pipeline (each model x 50 reps)
#     5. Saves results
#
#   Output:
#     03_sampling_date_models/slurm/generated/task_N.R (N = 1, 2, ...)
#
#   Usage:
#     bash 03_sampling_date_models/slurm/03_script_generator.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

set -euo pipefail

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
BASE_DIR="/path/to/project"
OUTPUT_DIR="${BASE_DIR}/03_sampling_date_models/slurm/generated"

# Datasets
DATASETS=("SF_UAV" "EF_UAV" "SF_SATELLITE" "EF_SATELLITE")

# LAI timepoints: only TP01-TP10 have ground-truth LAI measurements.
# These are LAI measurement timepoint labels (from LAI_DAP_reference.csv),
# NOT the per-platform acquisition folder numbering.
LAI_TIMEPOINTS=("TP01" "TP02" "TP03" "TP04" "TP05" "TP06" "TP07" "TP08" "TP09" "TP10")

# ---------------------------------------------------------------------------
# Setup
# ---------------------------------------------------------------------------
echo "============================================================"
echo "  Sampling-date models: SLURM script generator"
echo "  Base directory: ${BASE_DIR}"
echo "============================================================"
echo ""

# Create output directory
mkdir -p "${OUTPUT_DIR}"

# Remove scripts left by an earlier run of this generator
rm -f "${OUTPUT_DIR}"/task_*.R
echo "Cleaned previous generated scripts."

TASK_ID=0

# ---------------------------------------------------------------------------
# Generate per-timepoint LAI prediction scripts
#   (4 datasets x 10 LAI timepoints = 40 tasks)
#
#   For each LAI measurement timepoint (TP01-TP10), filter the harmonized
#   data to rows where LAI_TP_Matched == TPxx.  This selects spectral
#   observations whose acquisition date falls within the 5-day DAP
#   tolerance of the LAI measurement date (nearest-neighbor alignment
#   computed in 01b_temporal_mapping.R).
#
#   Target: LAI_TP01, ..., LAI_TP10 — the LAI value measured at that
#   specific timepoint.  This is the standard RS approach: predict
#   current LAI from temporally aligned spectral data.
#
#   Tasks where no spectral observation aligns to a given LAI timepoint
#   (LAI_TP_Matched has no rows for that value) will exit cleanly.
# ---------------------------------------------------------------------------
echo "--- Generating per-timepoint LAI scripts ---"

for DATASET in "${DATASETS[@]}"; do
    for TP in "${LAI_TIMEPOINTS[@]}"; do
        LAI_TARGET="LAI_${TP}"
        TASK_ID=$((TASK_ID + 1))
        SCRIPT="${OUTPUT_DIR}/task_${TASK_ID}.R"

        cat > "${SCRIPT}" <<RSCRIPT
#!/usr/bin/env Rscript
###############################################################################
# Auto-generated task script: sampling-date models (LAI of one sampling date)
# Task ID: ${TASK_ID}
# Dataset: ${DATASET}
# Target:  ${LAI_TARGET}
# LAI Timepoint: ${TP}
# Generated: $(date "+%Y-%m-%d %H:%M:%S")
###############################################################################

# ---- Setup ----
PROJECT_ROOT <- "${BASE_DIR}"
source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))
source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
source(file.path(PROJECT_ROOT, "02_single_date_models",
                 "02_shared_functions.R"))
load_packages(verbose = FALSE, exclude_groups = "spatial")

# ---- Parameters ----
DATASET   <- "${DATASET}"
TARGET    <- "${LAI_TARGET}"
TIMEPOINT <- "${TP}"
TASK_ID   <- ${TASK_ID}

log_msg(paste0("Task ", TASK_ID, ": Per-TP LAI | ",
                DATASET, " | ", TARGET, " | ", TIMEPOINT))

# ---- Load data ----
data_file <- file.path(CONFIG\$paths\$data_processed,
                        paste0(DATASET, "_harmonized.csv"))
data <- load_dataset(data_file, name = DATASET)

# Check that LAI column exists
if (!TARGET %in% colnames(data)) {
  log_msg(paste0("SKIPPED: Target column '", TARGET,
                  "' not found in data."), level = "WARN")
  quit(status = 0)
}

# ---- Filter to LAI-aligned spectral observations ----
# LAI_TP_Matched is set by 01b_temporal_mapping.R via DAP nearest-neighbor
# matching.  It identifies which LAI measurement date each spectral
# acquisition aligns to (within a 5-day tolerance window).
# Filtering on LAI_TP_Matched == "TP03" gives spectral rows acquired
# near the LAI_TP03 field measurement date.
tp_result <- tryCatch(
  prepare_timepoint_data(data, "LAI_TP_Matched", TIMEPOINT, TARGET, CONFIG),
  error = function(e) {
    log_msg(paste0("SKIPPED LAI timepoint ", TIMEPOINT, ": ",
                    conditionMessage(e)), level = "WARN")
    NULL
  }
)

if (is.null(tp_result)) {
  log_msg("No spectral data aligned to this LAI timepoint. Exiting cleanly.")
  quit(status = 0)
}

if (tp_result\$n_plots < 10L) {
  log_msg(paste0("SKIPPED: only ", tp_result\$n_plots, " plots."),
          level = "WARN")
  quit(status = 0)
}

# ---- Target info ----
target_info <- list(
  label = TARGET,
  type  = "lai_individual"
)

# ---- Run modeling pipeline ----
ds_name    <- paste0(DATASET, "_LAI_", TIMEPOINT)
output_dir <- file.path(CONFIG\$paths\$outputs_sampling_date, "individual_timepoints")
ensure_dir(output_dir)
log_file   <- file.path(CONFIG\$paths\$outputs_logs,
                         paste0("sampling_date_", ds_name, ".log"))

results <- run_modeling_pipeline(tp_result\$data, ds_name, TARGET,
                                  target_info, CONFIG, log_file)
save_model_results(results, output_dir, ds_name, target_info, TASK_ID)

log_msg(paste0("Task ", TASK_ID, " COMPLETE."))
RSCRIPT

        echo "  Generated: task_${TASK_ID}.R  (${DATASET} / ${LAI_TARGET} / ${TP})"
    done
done

N_TOTAL=${TASK_ID}

echo ""
echo "============================================================"
echo "  Script generation complete!"
echo "  Per-TP LAI scripts:        ${N_TOTAL}"
echo ""
echo "  Output directory:    ${OUTPUT_DIR}"
echo ""
echo "  Next step: update 03_submit.sh --array=1-${N_TOTAL}"
echo "  Then run:  sbatch 03_sampling_date_models/slurm/03_submit.sh"
echo "============================================================"
