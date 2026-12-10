###############################################################################
#                                                                             #
#   Soybean Remote Sensing Pipeline -- HPC Configuration Override             #
#                                                                             #
#   This file is sourced AFTER config.R to override paths and parallel        #
#   settings for the high-performance computing (HPC) environment.            #
#                                                                             #
#   Usage:                                                                    #
#     source("config/config.R")                                               #
#     source("config/config_hpc.R")   # overrides specific entries            #
#                                                                             #
#   The HPC cluster runs Linux, so FORK-based parallelism is available        #
#   (faster than PSOCK because workers share the parent process memory).      #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# ---- HPC base directory ----------------------------------------------------
# Set HPC_BASE to the folder of the pipeline on the HPC filesystem.
HPC_BASE <- "/path/to/project"


# ---- Override paths ---------------------------------------------------------
# The paths below are rebuilt relative to HPC_BASE (set above), so that
# jobs submitted via SLURM find the directories.

CONFIG$paths$project_root      <- HPC_BASE

CONFIG$paths$data_raw          <- file.path(HPC_BASE, "data")
CONFIG$paths$data_orthomosaics <- file.path(HPC_BASE, "data", "orthomosaics")
CONFIG$paths$data_metadata     <- file.path(HPC_BASE, "data", "metadata")
CONFIG$paths$data_extracted    <- file.path(HPC_BASE, "data", "extracted")
CONFIG$paths$data_processed    <- file.path(HPC_BASE, "data", "processed")

CONFIG$paths$outputs             <- file.path(HPC_BASE, "outputs")
CONFIG$paths$outputs_extraction  <- file.path(HPC_BASE, "outputs", "extraction")
CONFIG$paths$outputs_single_date    <- file.path(HPC_BASE, "outputs", "single_date")
CONFIG$paths$outputs_sampling_date      <- file.path(HPC_BASE, "outputs", "sampling_date")
CONFIG$paths$outputs_growth_stage_windows      <- file.path(HPC_BASE, "outputs", "growth_stage_windows")
CONFIG$paths$outputs_growth_stage_means      <- file.path(HPC_BASE, "outputs", "growth_stage_means")
CONFIG$paths$outputs_site_transfer      <- file.path(HPC_BASE, "outputs", "site_transfer")
CONFIG$paths$outputs_logs        <- file.path(HPC_BASE, "outputs", "logs")


# ---- Override parallel settings ---------------------------------------------
# CONFIG$parallel is not read by the current steps (see config.R, section
# 13); steps 05 to 07 use the CPUs that SLURM allocates.
CONFIG$parallel$cluster_type <- "FORK"

CONFIG$parallel$max_cores <- 32L

CONFIG$parallel$timeout_seconds <- 14400L


# ---- Confirmation message ---------------------------------------------------
message("[CONFIG_HPC] HPC overrides applied.",
        " Base: ", HPC_BASE,
        " | cluster_type: ", CONFIG$parallel$cluster_type,
        " | max_cores: ", CONFIG$parallel$max_cores)
