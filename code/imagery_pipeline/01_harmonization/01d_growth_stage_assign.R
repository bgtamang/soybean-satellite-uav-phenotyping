###############################################################################
#                                                                             #
#   01d_growth_stage_assign.R                                                 #
#   Soybean Remote Sensing Pipeline -- Data Harmonization Stage               #
#                                                                             #
#   Purpose:                                                                  #
#     Assign phenological growth stage labels based on Days After Planting    #
#     (DAP). Growth stages partition the soybean growing season into          #
#     biologically meaningful periods used for temporal model grouping.       #
#                                                                             #
#   Growth Stage Boundaries:                                                  #
#     Based on soybean phenology in central Illinois.                         #
#                                                                             #
#     Vegetative (V stages): emergence through beginning bloom (~0-45 DAP)    #
#       - Encompasses VE (emergence) through V6/V7 (6th-7th trifoliolate)     #
#       - Canopy developing; LAI increasing rapidly                           #
#                                                                             #
#     Reproductive (R1-R6): beginning bloom through full seed (~46-80 DAP)    #
#       - R1 (beginning bloom) through R5/R6 (beginning/full seed)            #
#       - Peak canopy; LAI at maximum; active pod/seed filling                #
#                                                                             #
#     Maturity (R7-R8): beginning maturity through full maturity (~81+ DAP)   #
#       - R7 (beginning maturity) through R8 (full maturity/harvest)          #
#       - Canopy senescing; LAI declining; yield determined                   #
#                                                                             #
#     Based on Fehr & Caviness (1977) soybean growth stage classification:    #
#       Fehr, W.R. and C.E. Caviness. 1977. Stages of soybean development.    #
#       Special Report 80, Iowa State University, Ames, IA.                   #
#                                                                             #
#   Inputs (from HARMONIZE_ENV):                                              #
#     - HARMONIZE_ENV$merged_data (must contain DAP column from 01b)          #
#                                                                             #
#   Outputs (updates HARMONIZE_ENV):                                          #
#     - HARMONIZE_ENV$merged_data with Growth_Stage column                    #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R (CONFIG$data$growth_stages)                           #
#     - R/utils_common.R (log_msg, format_duration)                           #
#     - dplyr                                                                 #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################

log_msg("=== 01d: Growth Stage Assignment ===")
step_start <- Sys.time()

suppressPackageStartupMessages({
  library(dplyr)
})

# ---- Validate inputs -------------------------------------------------------
if (!exists("HARMONIZE_ENV") || is.null(HARMONIZE_ENV$merged_data)) {
  stop("01d: HARMONIZE_ENV$merged_data not found. Run 01a-01c first.",
       call. = FALSE)
}

merged_data <- HARMONIZE_ENV$merged_data

if (!"DAP" %in% colnames(merged_data)) {
  stop("01d: 'DAP' column not found in merged_data. Run 01b first.",
       call. = FALSE)
}

# ---- Retrieve growth stage boundaries from config ---------------------------
growth_stages <- CONFIG$data$growth_stages
if (is.null(growth_stages) || length(growth_stages) == 0) {
  stop("01d: CONFIG$data$growth_stages is not defined.", call. = FALSE)
}

# Log the boundaries for full traceability
log_msg("Growth stage boundaries (from CONFIG):")
for (gs_name in names(growth_stages)) {
  gs <- growth_stages[[gs_name]]
  dap_max_str <- if (is.infinite(gs$dap_max)) "Inf" else as.character(gs$dap_max)
  log_msg(paste0("  ", gs$label, ": DAP ", gs$dap_min, " -- ", dap_max_str))
}


# =============================================================================
# 1. ASSIGN GROWTH STAGE
# =============================================================================
# For each observation, compare its DAP value against the growth stage
# boundaries. If DAP falls within [dap_min, dap_max], assign that stage.
#
# Boundary logic (inclusive on both sides):
#   Vegetative:    0 <= DAP <= 45   (V stages, pre-reproductive)
#   Reproductive: 46 <= DAP <= 80   (R1-R6, bloom through full seed)
#   Maturity:     81 <= DAP         (R7-R8, senescence through harvest)
#
# These thresholds were adapted from Fehr & Caviness (1977) and field
# observations from the 2024 trial in central Illinois.

assign_growth_stage <- function(dap_value, stages) {
  if (is.na(dap_value)) return(NA_character_)

  for (gs_name in names(stages)) {
    gs <- stages[[gs_name]]
    if (dap_value >= gs$dap_min && dap_value <= gs$dap_max) {
      return(gs$label)
    }
  }

  # If DAP does not fall within any defined stage (e.g., negative DAP)
  return(NA_character_)
}

# Apply growth stage assignment
merged_data$Growth_Stage <- vapply(
  merged_data$DAP,
  assign_growth_stage,
  character(1),
  stages = growth_stages,
  USE.NAMES = FALSE
)

# Convert to ordered factor for correct sorting in downstream analyses
stage_order <- vapply(growth_stages, function(gs) gs$label, character(1))
merged_data$Growth_Stage <- factor(
  merged_data$Growth_Stage,
  levels = stage_order,
  ordered = TRUE
)

n_assigned <- sum(!is.na(merged_data$Growth_Stage))
n_missing <- sum(is.na(merged_data$Growth_Stage))
log_msg(paste0("Growth stage assignment: ", n_assigned, " assigned, ",
                n_missing, " unassigned (NA DAP or out-of-range)"))


# =============================================================================
# 2. LOG OBSERVATION COUNTS PER GROWTH STAGE PER FIELD/PLATFORM
# =============================================================================

log_msg("Observation counts per Growth Stage per Field/Platform:")

if ("Location" %in% colnames(merged_data) &&
    "Platform" %in% colnames(merged_data)) {

  combos <- unique(merged_data[, c("Location", "Platform"), drop = FALSE])
  combos <- combos[complete.cases(combos), , drop = FALSE]

  min_obs_threshold <- 3L  # Minimum observations per growth stage

  for (i in seq_len(nrow(combos))) {
    loc  <- combos$Location[i]
    plat <- combos$Platform[i]
    mask <- merged_data$Location == loc & merged_data$Platform == plat
    sub  <- merged_data[mask, , drop = FALSE]

    # Count per growth stage
    stage_counts <- table(sub$Growth_Stage, useNA = "ifany")
    dataset_label <- paste0(loc, "_", plat)

    log_msg(paste0("  ", dataset_label, ":"))
    for (s in names(stage_counts)) {
      count <- stage_counts[s]
      stage_label <- if (is.na(s)) "NA" else s
      log_msg(paste0("    ", stage_label, ": ", count, " observations"))
    }

    # ---- Warn if any growth stage has fewer than 3 observations -------------
    named_stages <- stage_counts[!is.na(names(stage_counts))]
    low_count_stages <- names(named_stages[named_stages < min_obs_threshold])

    if (length(low_count_stages) > 0) {
      log_msg(paste0("  WARNING: ", dataset_label,
                      " has <", min_obs_threshold,
                      " observations in stage(s): ",
                      paste(low_count_stages, collapse = ", ")),
              level = "WARN")
      cleaning_log_entry(paste0("WARNING: ", dataset_label, " low observation count in: ",
                                 paste(low_count_stages, collapse = ", ")))
    }
  }
} else {
  # Fallback: log overall counts without field/platform breakdown
  stage_counts <- table(merged_data$Growth_Stage, useNA = "ifany")
  for (s in names(stage_counts)) {
    stage_label <- if (is.na(s)) "NA" else s
    log_msg(paste0("  ", stage_label, ": ", stage_counts[s], " observations"))
  }
}

cleaning_log_entry(paste0("Growth stage assignment: ", n_assigned, " assigned, ",
                           n_missing, " unassigned"))


# =============================================================================
# 3. UPDATE HARMONIZE_ENV
# =============================================================================

HARMONIZE_ENV$merged_data <- merged_data

log_msg(paste0("Updated merged_data: ", nrow(merged_data), " rows x ",
                ncol(merged_data), " cols"))

step_elapsed <- as.numeric(difftime(Sys.time(), step_start, units = "secs"))
log_msg(paste0("=== 01d complete: ", format_duration(step_elapsed), " ==="))

###############################################################################
# END OF 01d_growth_stage_assign.R
###############################################################################
