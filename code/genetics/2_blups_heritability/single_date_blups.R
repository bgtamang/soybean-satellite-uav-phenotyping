## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
################################################################################
# BLUPs OF THE SINGLE-DATE PREDICTIONS (one per acquisition date and algorithm)
#
# For each site and platform, the observed trait and every single-date prediction (acquisition
# date x algorithm) are turned into line BLUPs. Across sites (BOTH), the acquisitions of the two
# sites are matched by days after planting and fitted jointly. Traits are named
# SD_<date>_<algorithm>_peak_lai (SD = single date) and observed_peak_lai.
#
# BLUP model (per-location, single platform):
#   lmer(y ~ Spacing + (1|BC3_ID))
#
# BLUP model (cross-location):
#   lmer(y ~ Location*Spacing + (1|BC3_ID) + (1|BC3_ID:Env))
#   Where Env = interaction(Location, Spacing)
#
# H² calculation: Cullis method
#   H2_Cullis = 1 - mean(PEV) / sigma_g2
#   Where PEV = prediction error variance from mixed model
#
# Design structure:
#   - EF: Set 1 (~100 genotypes) at 2 spacings (15", 30")
#   - SF: Set 1 (~100 genotypes) at 2 spacings + Set 2 (~100) at 1 spacing
#   - Cross-location: combines SF + EF with Location as fixed effect
#
# Output files (results/genetics/single_date_blups):
#   Per-location:   blups_SF_UAV.csv, blups_SF_SATELLITE.csv, blups_EF_UAV.csv, blups_EF_SATELLITE.csv
#   Cross-location: blups_BOTH_UAV.csv, blups_BOTH_SATELLITE.csv
#   each with pev_*.csv (prediction error variances) and blup_summary_*.csv (heritability per trait)
#
################################################################################

cat("\n================================================================================\n")
cat("BLUPs of the single-date predictions\n")
cat("================================================================================\n")
cat("Date:", format(Sys.Date(), "%Y-%m-%d"), "\n")
cat("R Version:", R.version.string, "\n\n")

# --- Packages ---
required <- c("lme4", "tidyverse")
missing <- required[!required %in% installed.packages()[, "Package"]]
if (length(missing) > 0) {
  cat("Installing:", paste(missing, collapse = ", "), "\n")
  install.packages(missing)
}

suppressPackageStartupMessages({
  library(lme4)
  library(tidyverse)
})

options(stringsAsFactors = FALSE)
set.seed(42)

# --- R² Pre-Filter Threshold ---
# Exclude ML model predictions with cross-validation R² <= this value.
# Models with R² <= 0 predict worse than the mean and produce degenerate BLUPs
# (h2 ~ 0, var_geno ~ 0), which cause extreme GWAS lambda inflation (up to 55+).
R2_THRESHOLD <- 0
r2_skip_log <- data.frame(dataset = character(),
                          timepoint = character(), model = character(),
                          target = character(), r2 = numeric(),
                          stringsAsFactors = FALSE)

# --- Paths ---
PROJECT_ROOT <- .rs_root

DATA_DIR   <- file.path(PROJECT_ROOT, "data", "processed")
PRED_DIR   <- file.path(PROJECT_ROOT, "outputs", "single_date")
OUT_DIR    <- file.path(PROJECT_ROOT, "results", "genetics", "single_date_blups"); dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
GENO_FILE  <- file.path(PROJECT_ROOT, "data", "genotype", "genotype.csv")

cat("Project root:", PROJECT_ROOT, "\n")
cat("Single-date predictions:", PRED_DIR, "\n")
cat("Output dir:", OUT_DIR, "\n\n")

# --- Get list of genotyped BC3_IDs ---
geno_raw <- read.csv(GENO_FILE, stringsAsFactors = FALSE, nrows = 1)
geno_ids <- grep("^BC3_", names(geno_raw), value = TRUE)
geno_ids <- gsub("BC3_", "", geno_ids)
cat(sprintf("Genotyped individuals: %d\n\n", length(geno_ids)))

# ==============================================================================
# Helper: Get model R² values from metrics files (for R² pre-filter)
# ==============================================================================
#' @param pred_file Path to a *_predictions.csv file
#' @return Named numeric vector: model_name -> mean_R2. NULL if metrics not found.
get_model_r2 <- function(pred_file) {
  # Metrics file: replace _predictions.csv -> _model_metrics_summary.csv
  metrics_file <- sub("_predictions\\.csv$", "_model_metrics_summary.csv", pred_file)
  if (!file.exists(metrics_file)) return(NULL)
  metrics <- tryCatch(read.csv(metrics_file, stringsAsFactors = FALSE),
                      error = function(e) NULL)
  if (is.null(metrics)) return(NULL)
  r2_rows <- metrics[metrics$metric == "R2", ]
  if (nrow(r2_rows) == 0) return(NULL)
  setNames(r2_rows$mean, r2_rows$model)
}

# ==============================================================================
# Helper: Read predictions and compute median across reps per Plot_ID x model
# ==============================================================================
read_plot_medians <- function(filepath, silent = FALSE) {
  if (!file.exists(filepath)) {
    if (!silent) cat(sprintf("    SKIP (not found): %s\n", basename(filepath)))
    return(NULL)
  }

  raw <- tryCatch(read.csv(filepath, stringsAsFactors = FALSE),
                  error = function(e) NULL)
  if (is.null(raw) || nrow(raw) == 0) {
    if (!silent) cat(sprintf("    SKIP (empty or error): %s\n", basename(filepath)))
    return(NULL)
  }

  # Median predicted across reps, keep observed (constant across reps)
  medians <- raw %>%
    group_by(model, Plot_ID) %>%
    summarise(
      median_predicted = median(predicted, na.rm = TRUE),
      observed = first(observed),
      n_reps = n(),
      .groups = "drop"
    )

  if (!silent) {
    cat(sprintf("    %s: %d models, %d plots\n",
                basename(filepath),
                n_distinct(medians$model),
                n_distinct(medians$Plot_ID)))
  }

  return(medians)
}

# ==============================================================================
# Helper: Load plot mapping from harmonized CSV
# ==============================================================================
load_plot_mapping <- function(dataset, data_dir) {
  fpath <- file.path(data_dir, paste0(dataset, "_harmonized.csv"))
  if (!file.exists(fpath)) {
    cat(sprintf("  WARNING: %s not found\n", fpath))
    return(NULL)
  }

  harm <- read.csv(fpath, stringsAsFactors = FALSE)

  # Extract unique Plot_ID -> BC3_ID, Spacing, Location
  # Location is needed for cross-location analyses
  mapping <- harm %>%
    select(Plot_ID, BC3_ID, Spacing, Location) %>%
    distinct(Plot_ID, .keep_all = TRUE) %>%
    mutate(BC3_ID = as.character(BC3_ID),
           Spacing = as.character(Spacing),
           Location = as.character(Location))

  cat(sprintf("  %s: %d plots -> %d BC3_IDs (spacings: %s)\n",
              dataset, nrow(mapping), n_distinct(mapping$BC3_ID),
              paste(unique(mapping$Spacing), collapse = ", ")))

  return(mapping)
}

# ==============================================================================
# Helper: Harmonic mean (for effective environments)
# ==============================================================================
harmonic_mean <- function(x) {
  x <- x[x > 0 & !is.na(x)]
  if (length(x) == 0) return(NA)
  1 / mean(1/x)
}

# ==============================================================================
# Helper: Compute BLUPs for one trait vector (with Cullis H²)
# ==============================================================================
compute_blup <- function(df, value_col, trait_name, has_location = FALSE) {
  # df must have columns: BC3_ID, Spacing, and the value_col
  # If has_location = TRUE, also requires Location column
  # Returns named vector of BLUPs per BC3_ID
  #
  # Model structure:
  #   - Single location: y ~ Spacing + (1|BC3_ID)
  #   - Cross-location:  y ~ Location*Spacing + (1|BC3_ID) + (1|BC3_ID:Env)
  #     where Env = interaction(Location, Spacing)
  #
  # H² calculation: Cullis method
  #   H2_Cullis = 1 - mean(PEV) / sigma_g2

  df <- df %>%
    filter(!is.na(.data[[value_col]]),
           !is.na(Spacing),
           Spacing != "NA") %>%
    mutate(BC3_ID = as.character(BC3_ID),
           Spacing = as.factor(as.character(Spacing)))

  if (nrow(df) < 10) {
    return(NULL)
  }

  n_spacings <- n_distinct(df$Spacing)
  n_locations <- if (has_location) n_distinct(df$Location) else 1

  # Define environment and build formula
  if (has_location && n_locations > 1) {
    # Cross-location model with G×E
    df <- df %>%
      mutate(Location = as.factor(Location),
             Env = interaction(Location, Spacing, drop = TRUE))

    n_envs <- n_distinct(df$Env)

    if (n_envs > 1 && n_spacings > 1) {
      # Full model with G×E
      formula_str <- paste(value_col, "~ Location*Spacing + (1|BC3_ID) + (1|BC3_ID:Env)")
    } else if (n_envs > 1) {
      # Simplified: Location + G×E
      formula_str <- paste(value_col, "~ Location + (1|BC3_ID) + (1|BC3_ID:Env)")
    } else {
      # Single env fallback
      formula_str <- paste(value_col, "~ Location + (1|BC3_ID)")
    }
  } else {
    # Single location model - G×E not estimable with only 2 spacings
    # Use simple model: y ~ Spacing + (1|BC3_ID)
    df <- df %>% mutate(Env = Spacing)
    if (n_spacings > 1) {
      formula_str <- paste(value_col, "~ Spacing + (1|BC3_ID)")
    } else {
      formula_str <- paste(value_col, "~ 1 + (1|BC3_ID)")
    }
  }

  # For cross-location with G×E, filter to multi-environment genotypes first
  # This ensures the G×E term can be estimated properly
  if (has_location && n_locations > 1 && "Env" %in% names(df)) {
    # Find genotypes with observations in multiple environments
    env_counts <- df %>%
      group_by(BC3_ID) %>%
      summarise(n_env = n_distinct(Env), n_obs = n(), .groups = "drop")

    multi_env_genos <- env_counts %>% filter(n_env >= 2) %>% pull(BC3_ID)
    single_env_genos <- env_counts %>% filter(n_env == 1) %>% pull(BC3_ID)

    # Use multi-environment genotypes for model fitting
    if (length(multi_env_genos) >= 20) {
      df <- df %>% filter(BC3_ID %in% multi_env_genos)
    }
  }

  # Fit mixed model with robust control
  # Note: check.nobs.vs.nlev = "ignore" allows fitting when levels = observations
  # check.nobs.vs.nRE = "ignore" allows fitting when observations = random effects
  # This is needed for G×E models where each BC3_ID:Env cell has 1 observation
  fit <- tryCatch({
    lmer(as.formula(formula_str), data = df, REML = TRUE,
         control = lmerControl(optimizer = "bobyqa",
                               optCtrl = list(maxfun = 1e5),
                               check.conv.singular = "ignore",
                               check.nobs.vs.nlev = "ignore",
                               check.nobs.vs.nRE = "ignore"))
  }, warning = function(w) {
    # Ignore singular fit warnings and continue
    suppressWarnings(
      lmer(as.formula(formula_str), data = df, REML = TRUE,
           control = lmerControl(optimizer = "bobyqa",
                                 optCtrl = list(maxfun = 1e5),
                                 check.conv.singular = "ignore",
                                 check.nobs.vs.nlev = "ignore",
                                 check.nobs.vs.nRE = "ignore"))
    )
  }, error = function(e) {
    # Only fall back if model truly fails (not just singular)
    cat(sprintf("        compute_blup: ERROR in model fit: %s\n", e$message))
    tryCatch({
      if (has_location && n_locations > 1) {
        # Try simpler cross-location model (without G×E)
        lmer(as.formula(paste(value_col, "~ Location + Spacing + (1|BC3_ID)")),
             data = df, REML = TRUE,
             control = lmerControl(check.conv.singular = "ignore",
                                   check.nobs.vs.nlev = "ignore"))
      } else if (n_spacings > 1) {
        lmer(as.formula(paste(value_col, "~ Spacing + (1|BC3_ID)")),
             data = df, REML = TRUE,
             control = lmerControl(check.conv.singular = "ignore"))
      } else {
        lmer(as.formula(paste(value_col, "~ 1 + (1|BC3_ID)")),
             data = df, REML = TRUE,
             control = lmerControl(check.conv.singular = "ignore"))
      }
    }, error = function(e2) NULL)
  })

  if (is.null(fit)) {
    return(NULL)
  }

  # Extract BLUPs: intercept + random effect = adjusted genotype mean
  intercept <- fixef(fit)[1]
  re <- ranef(fit, condVar = TRUE)$BC3_ID
  blups <- intercept + re[, 1]
  names(blups) <- rownames(re)

  # Extract PEV (prediction error variance)
  pev_array <- attr(re, "postVar")
  pev <- if (!is.null(pev_array)) {
    setNames(as.numeric(pev_array[1, 1, ]), rownames(re))
  } else {
    setNames(rep(NA, length(blups)), names(blups))
  }

  # Variance components
  vc <- as.data.frame(VarCorr(fit))
  var_geno <- vc$vcov[vc$grp == "BC3_ID"]
  var_gxe <- if ("BC3_ID:Env" %in% vc$grp) vc$vcov[vc$grp == "BC3_ID:Env"] else 0
  var_resid <- vc$vcov[vc$grp == "Residual"]

  # Handle missing variance components
  if (length(var_geno) == 0) var_geno <- 0
  if (length(var_gxe) == 0) var_gxe <- 0
  if (length(var_resid) == 0) var_resid <- 0

  # Effective environments per genotype (harmonic mean)
  if ("Env" %in% names(df)) {
    env_per_gen <- df %>%
      group_by(BC3_ID) %>%
      summarise(n_env = n_distinct(Env), .groups = "drop")
    E_eff <- harmonic_mean(env_per_gen$n_env)
  } else {
    E_eff <- 1
  }

  # --- Cullis H² ---
  # H2_Cullis = 1 - mean(PEV) / sigma_g2
  if (var_geno > 0 && !all(is.na(pev))) {
    h2_cullis <- 1 - mean(pev, na.rm = TRUE) / var_geno
    # Bound to [0, 1]
    h2_cullis <- max(0, min(1, h2_cullis))
  } else {
    h2_cullis <- NA
  }

  # --- Line-mean H² (for reference) ---
  # H2_line_mean = sigma_g / (sigma_g + sigma_gxe/E_eff + sigma_e/E_eff)
  if (var_geno > 0) {
    h2_line_mean <- var_geno / (var_geno + var_gxe/E_eff + var_resid/E_eff)
  } else {
    h2_line_mean <- 0
  }

  return(list(
    blups = blups,
    pev = pev,
    h2_cullis = h2_cullis,
    h2_line_mean = h2_line_mean,
    var_geno = var_geno,
    var_gxe = var_gxe,
    var_resid = var_resid,
    E_eff = E_eff
  ))
}

# ==============================================================================
# Helper: Extract timepoint from filename
# ==============================================================================
extract_timepoint <- function(filepath) {
  bn <- basename(filepath)
  # Pattern: {DATASET}_TP{nn}_{target}_predictions.csv
  match <- regmatches(bn, regexpr("TP[0-9]+", bn))
  if (length(match) == 1) return(match)
  return(NULL)
}

# ==============================================================================
# Main processing function for one location x platform
# ==============================================================================
process_dataset <- function(location, platform, plot_map_geno, geno_ids,
                            PRED_DIR) {

  dataset <- paste0(location, "_", platform)
  cat(sprintf("\n  Processing: %s\n", dataset))
  cat(sprintf("  %s\n", paste(rep("-", 50), collapse = "")))

  # Initialize BLUP matrix
  bc3_ids_here <- sort(unique(plot_map_geno$BC3_ID))
  blup_matrix <- data.frame(BC3_ID = bc3_ids_here)
  pev_matrix <- data.frame(BC3_ID = bc3_ids_here)
  trait_summary <- data.frame()

  # =========================================================================
  # Observed BLUPs
  # =========================================================================
  cat("    --- Observed traits ---\n")

  for (target in "peak_lai") {
    # Use any single-date prediction file to get the observed values
    pattern <- paste0(dataset, "_TP.*_", target, "_predictions.csv")
    files <- list.files(PRED_DIR, pattern = pattern, full.names = TRUE)

    if (length(files) == 0) {
      cat(sprintf("      observed_%s: no prediction files found\n", target))
      next
    }

    obs_raw <- read.csv(files[1], stringsAsFactors = FALSE)

    # Get one observed value per Plot_ID (constant across reps and models)
    obs_per_plot <- obs_raw %>%
      distinct(Plot_ID, .keep_all = TRUE) %>%
      select(Plot_ID, observed) %>%
      inner_join(plot_map_geno, by = "Plot_ID")

    col_name <- paste0("observed_", target)
    result <- compute_blup(obs_per_plot, "observed", col_name)

    if (!is.null(result)) {
      blup_matrix[[col_name]] <- result$blups[blup_matrix$BC3_ID]
      pev_matrix[[col_name]] <- result$pev[blup_matrix$BC3_ID]

      trait_summary <- rbind(trait_summary, data.frame(
        dataset = dataset, trait = col_name, kind = "observed",
        model = NA, target = target, timepoint = NA,
        n_blups = sum(!is.na(result$blups[blup_matrix$BC3_ID])),
        h2_cullis = result$h2_cullis, h2_line_mean = result$h2_line_mean,
            var_geno = result$var_geno, var_gxe = result$var_gxe, var_resid = result$var_resid,
            E_eff = result$E_eff
      ))
      cat(sprintf("      %s: %d BLUPs, H2_Cullis=%.3f\n", col_name,
                  sum(!is.na(result$blups[blup_matrix$BC3_ID])), result$h2_cullis))
    }
  }

  # =========================================================================
  # Single-date predictions: all acquisition dates
  # =========================================================================
  cat("    --- Single-date predictions (all acquisition dates) ---\n")

  for (target in "peak_lai") {
    pattern <- paste0(dataset, "_TP.*_", target, "_predictions.csv")
    pred_files <- list.files(PRED_DIR, pattern = pattern, full.names = TRUE)

    if (length(pred_files) == 0) {
      cat(sprintf("      %s: no prediction files found\n", target))
      next
    }

    cat(sprintf("      %s: %d timepoints\n", target, length(pred_files)))

    for (pred_file in pred_files) {
      tp <- extract_timepoint(pred_file)
      if (is.null(tp)) next

      medians <- read_plot_medians(pred_file, silent = TRUE)
      if (is.null(medians)) next

      medians <- medians %>%
        inner_join(plot_map_geno, by = "Plot_ID")

      models <- sort(unique(medians$model))

      # --- R² pre-filter: skip models with R² <= threshold ---
      model_r2 <- get_model_r2(pred_file)
      if (!is.null(model_r2)) {
        for (m_check in models) {
          if (m_check %in% names(model_r2) && model_r2[m_check] <= R2_THRESHOLD) {
            cat(sprintf("        SKIP R2: %s %s %s %s (R2=%.4f)\n",
                        dataset, tp, m_check, target, model_r2[m_check]))
            r2_skip_log <<- rbind(r2_skip_log, data.frame(
              dataset = dataset, timepoint = tp,
              model = m_check, target = target, r2 = model_r2[m_check],
              stringsAsFactors = FALSE))
          }
        }
        models <- models[!(models %in% names(model_r2)[model_r2 <= R2_THRESHOLD])]
      }

      for (m in models) {
        m_data <- medians %>% filter(model == m)
        col_name <- paste0("SD_", tp, "_", m, "_", target)
        result <- compute_blup(m_data, "median_predicted", col_name)

        if (!is.null(result)) {
          blup_matrix[[col_name]] <- result$blups[blup_matrix$BC3_ID]
          pev_matrix[[col_name]] <- result$pev[blup_matrix$BC3_ID]

          trait_summary <- rbind(trait_summary, data.frame(
            dataset = dataset, trait = col_name, kind = "single_date",
            model = m, target = target, timepoint = tp,
            n_blups = sum(!is.na(result$blups[blup_matrix$BC3_ID])),
            h2_cullis = result$h2_cullis, h2_line_mean = result$h2_line_mean,
            var_geno = result$var_geno, var_gxe = result$var_gxe, var_resid = result$var_resid,
            E_eff = result$E_eff
          ))
        }
      }
    }
  }

  n_cols <- ncol(blup_matrix) - 1  # exclude BC3_ID column
  cat(sprintf("    Total: %d traits computed\n", n_cols))

  return(list(
    blup_matrix = blup_matrix,
    pev_matrix = pev_matrix,
    trait_summary = trait_summary
  ))
}

# ==============================================================================
# Main: Process each location x platform
# ==============================================================================

locations <- c("SF", "EF")
platforms <- c("UAV", "SATELLITE")

all_results <- list()
blup_summary_all <- data.frame()

for (loc in locations) {
  for (plat in platforms) {
    dataset <- paste0(loc, "_", plat)
    cat(sprintf("\n%s\n", paste(rep("=", 70), collapse = "")))
    cat(sprintf("Dataset: %s\n", dataset))
    cat(sprintf("%s\n", paste(rep("=", 70), collapse = "")))

    # Load plot mapping
    plot_map <- load_plot_mapping(dataset, DATA_DIR)
    if (is.null(plot_map)) next

    # Filter to genotyped individuals
    plot_map_geno <- plot_map %>% filter(BC3_ID %in% geno_ids)
    cat(sprintf("  Plots with genotyped BC3_ID: %d (of %d)\n",
                nrow(plot_map_geno), nrow(plot_map)))
    cat(sprintf("  Genotyped BC3_IDs: %d\n",
                n_distinct(plot_map_geno$BC3_ID)))

    # Process this dataset
    result <- process_dataset(loc, plat, plot_map_geno, geno_ids,
                              PRED_DIR)

    # Save BLUP files
    blup_file <- file.path(OUT_DIR, paste0("blups_", dataset, ".csv"))
    pev_file <- file.path(OUT_DIR, paste0("pev_", dataset, ".csv"))
    summary_file <- file.path(OUT_DIR, paste0("blup_summary_", dataset, ".csv"))

    write.csv(result$blup_matrix, blup_file, row.names = FALSE)
    write.csv(result$pev_matrix, pev_file, row.names = FALSE)
    write.csv(result$trait_summary, summary_file, row.names = FALSE)

    cat(sprintf("\n  Saved: %s (%d genotypes x %d traits)\n", blup_file,
                nrow(result$blup_matrix), ncol(result$blup_matrix) - 1))

    all_results[[dataset]] <- result
    blup_summary_all <- rbind(blup_summary_all, result$trait_summary)
  }
}

# ==============================================================================
# Process cross-location (BOTH) for each platform
# ==============================================================================

cat(sprintf("\n%s\n", paste(rep("=", 70), collapse = "")))
cat("Processing cross-location (SF + EF) datasets\n")
cat(sprintf("%s\n", paste(rep("=", 70), collapse = "")))

for (plat in c("UAV", "SATELLITE")) {
  cat(sprintf("\n  Processing: BOTH_%s\n", plat))
  cat(sprintf("  %s\n", paste(rep("-", 50), collapse = "")))

  # Load plot mappings for both locations
  sf_map <- load_plot_mapping(paste0("SF_", plat), DATA_DIR)
  ef_map <- load_plot_mapping(paste0("EF_", plat), DATA_DIR)

  if (is.null(sf_map) || is.null(ef_map)) next

  # Filter to genotyped and add Location column
  sf_geno <- sf_map %>% filter(BC3_ID %in% geno_ids) %>% mutate(Location = "SF")
  ef_geno <- ef_map %>% filter(BC3_ID %in% geno_ids) %>% mutate(Location = "EF")

  # Find shared BC3_IDs
  shared_bc3 <- intersect(sf_geno$BC3_ID, ef_geno$BC3_ID)
  cat(sprintf("    SF genotypes: %d, EF genotypes: %d, Shared: %d\n",
              n_distinct(sf_geno$BC3_ID), n_distinct(ef_geno$BC3_ID), length(shared_bc3)))

  # Combine plot mappings
  combined_map <- bind_rows(sf_geno, ef_geno)

  # All BC3_IDs (union)
  all_bc3 <- sort(unique(combined_map$BC3_ID))
  blup_matrix <- data.frame(BC3_ID = all_bc3)
  pev_matrix <- data.frame(BC3_ID = all_bc3)
  trait_summary <- data.frame()

  # For BOTH, we need to combine predictions from both locations
  # Match by DAP (days after planting) within ±5 days, NOT by timepoint number

  # Single-date predictions: match the acquisitions of the two sites by days after planting
  cat("    --- Single-date predictions (cross-location, DAP-matched) ---\n")

  # Build DAP lookup tables from harmonized data
  sf_dataset <- paste0("SF_", plat)
  ef_dataset <- paste0("EF_", plat)

  sf_harm_file <- file.path(DATA_DIR, paste0(sf_dataset, "_harmonized.csv"))
  ef_harm_file <- file.path(DATA_DIR, paste0(ef_dataset, "_harmonized.csv"))

  # Read just DAP and Timepoint columns
  sf_dap_lookup <- tryCatch({
    read.csv(sf_harm_file, stringsAsFactors = FALSE)[, c("DAP", "Timepoint")] %>%
      distinct() %>%
      filter(!is.na(DAP), !is.na(Timepoint))
  }, error = function(e) NULL)

  ef_dap_lookup <- tryCatch({
    read.csv(ef_harm_file, stringsAsFactors = FALSE)[, c("DAP", "Timepoint")] %>%
      distinct() %>%
      filter(!is.na(DAP), !is.na(Timepoint))
  }, error = function(e) NULL)

  if (is.null(sf_dap_lookup) || is.null(ef_dap_lookup)) {
    cat("      WARNING: Could not load DAP lookup tables\n")
  } else {
    # Find DAP-matched pairs (within 5 days)
    dap_matches <- data.frame()
    for (i in 1:nrow(sf_dap_lookup)) {
      sf_dap <- sf_dap_lookup$DAP[i]
      sf_tp <- sf_dap_lookup$Timepoint[i]

      # Find EF timepoint within 5 days
      ef_match <- ef_dap_lookup %>%
        mutate(dap_diff = abs(DAP - sf_dap)) %>%
        filter(dap_diff <= 5) %>%
        arrange(dap_diff) %>%
        slice(1)

      if (nrow(ef_match) > 0) {
        dap_matches <- rbind(dap_matches, data.frame(
          sf_tp = sf_tp,
          sf_dap = sf_dap,
          ef_tp = ef_match$Timepoint,
          ef_dap = ef_match$DAP,
          dap_diff = ef_match$dap_diff,
          avg_dap = round((sf_dap + ef_match$DAP) / 2)
        ))
      }
    }

    # Remove duplicate EF matches (keep closest)
    dap_matches <- dap_matches %>%
      group_by(ef_tp) %>%
      arrange(dap_diff) %>%
      slice(1) %>%
      ungroup()

    cat(sprintf("      Found %d DAP-matched timepoint pairs (within 5 days)\n", nrow(dap_matches)))

    if (nrow(dap_matches) > 0) {
      for (target in "peak_lai") {
        sf_pattern <- paste0(sf_dataset, "_TP.*_", target, "_predictions.csv")
        ef_pattern <- paste0(ef_dataset, "_TP.*_", target, "_predictions.csv")

        sf_files <- list.files(PRED_DIR, pattern = sf_pattern, full.names = TRUE)
        ef_files <- list.files(PRED_DIR, pattern = ef_pattern, full.names = TRUE)

        names(sf_files) <- sapply(sf_files, extract_timepoint)
        names(ef_files) <- sapply(ef_files, extract_timepoint)

        matched_count <- 0
        for (j in 1:nrow(dap_matches)) {
          sf_tp <- dap_matches$sf_tp[j]
          ef_tp <- dap_matches$ef_tp[j]
          avg_dap <- dap_matches$avg_dap[j]

          if (!sf_tp %in% names(sf_files) || !ef_tp %in% names(ef_files)) next

          sf_med <- read_plot_medians(sf_files[sf_tp], silent = TRUE)
          ef_med <- read_plot_medians(ef_files[ef_tp], silent = TRUE)

          if (is.null(sf_med) || is.null(ef_med)) next

          # Add location and merge with plot mapping
          sf_med <- sf_med %>% inner_join(sf_geno, by = "Plot_ID")
          ef_med <- ef_med %>% inner_join(ef_geno, by = "Plot_ID")

          # Combine
          combined_med <- bind_rows(sf_med, ef_med)

          models <- sort(unique(combined_med$model))

          # --- R² pre-filter: skip models with R² <= threshold at EITHER location ---
          sf_r2 <- get_model_r2(sf_files[sf_tp])
          ef_r2 <- get_model_r2(ef_files[ef_tp])
          if (!is.null(sf_r2) || !is.null(ef_r2)) {
            for (m_check in models) {
              sf_ok <- is.null(sf_r2) || !(m_check %in% names(sf_r2)) || sf_r2[m_check] > R2_THRESHOLD
              ef_ok <- is.null(ef_r2) || !(m_check %in% names(ef_r2)) || ef_r2[m_check] > R2_THRESHOLD
              if (!sf_ok || !ef_ok) {
                sf_val <- if (!is.null(sf_r2) && m_check %in% names(sf_r2)) sf_r2[m_check] else NA
                ef_val <- if (!is.null(ef_r2) && m_check %in% names(ef_r2)) ef_r2[m_check] else NA
                cat(sprintf("        SKIP R2: BOTH_%s DAP%s %s %s (SF=%.4f, EF=%.4f)\n",
                            plat, avg_dap, m_check, target,
                            ifelse(is.na(sf_val), 999, sf_val),
                            ifelse(is.na(ef_val), 999, ef_val)))
                r2_skip_log <<- rbind(r2_skip_log, data.frame(
                  dataset = paste0("BOTH_", plat),
                  timepoint = paste0("DAP", avg_dap),
                  model = m_check, target = target,
                  r2 = min(c(sf_val, ef_val), na.rm = TRUE),
                  stringsAsFactors = FALSE))
              }
            }
            bad_models <- character(0)
            for (m_check in models) {
              sf_ok <- is.null(sf_r2) || !(m_check %in% names(sf_r2)) || sf_r2[m_check] > R2_THRESHOLD
              ef_ok <- is.null(ef_r2) || !(m_check %in% names(ef_r2)) || ef_r2[m_check] > R2_THRESHOLD
              if (!sf_ok || !ef_ok) bad_models <- c(bad_models, m_check)
            }
            models <- models[!models %in% bad_models]
          }

          for (m in models) {
            m_data <- combined_med %>% filter(model == m)
            # Use DAP in column name instead of timepoint
            col_name <- paste0("SD_DAP", avg_dap, "_", m, "_", target)
            result <- compute_blup(m_data, "median_predicted", col_name, has_location = TRUE)

            if (!is.null(result)) {
              blup_matrix[[col_name]] <- result$blups[blup_matrix$BC3_ID]
              pev_matrix[[col_name]] <- result$pev[blup_matrix$BC3_ID]

              trait_summary <- rbind(trait_summary, data.frame(
                dataset = paste0("BOTH_", plat), trait = col_name, kind = "single_date",
                model = m, target = target, timepoint = paste0("DAP", avg_dap),
                n_blups = sum(!is.na(result$blups[blup_matrix$BC3_ID])),
                h2_cullis = result$h2_cullis, h2_line_mean = result$h2_line_mean,
                var_geno = result$var_geno, var_gxe = result$var_gxe, var_resid = result$var_resid,
                E_eff = result$E_eff
              ))
              matched_count <- matched_count + 1
            }
          }
        }
        cat(sprintf("      %s: %d DAP-matched traits computed\n", target, matched_count))
      }
    }
  }

  # Observed (combine from both locations)
  cat("    --- Observed (cross-location) ---\n")

  for (target in "peak_lai") {
    sf_dataset <- paste0("SF_", plat)
    ef_dataset <- paste0("EF_", plat)

    sf_pattern <- paste0(sf_dataset, "_TP01_", target, "_predictions.csv")
    ef_pattern <- paste0(ef_dataset, "_TP01_", target, "_predictions.csv")

    sf_files <- list.files(PRED_DIR, pattern = sf_pattern, full.names = TRUE)
    ef_files <- list.files(PRED_DIR, pattern = ef_pattern, full.names = TRUE)

    if (length(sf_files) == 0 || length(ef_files) == 0) next

    sf_raw <- read.csv(sf_files[1], stringsAsFactors = FALSE)
    ef_raw <- read.csv(ef_files[1], stringsAsFactors = FALSE)

    sf_obs <- sf_raw %>%
      distinct(Plot_ID, .keep_all = TRUE) %>%
      select(Plot_ID, observed) %>%
      inner_join(sf_geno, by = "Plot_ID")

    ef_obs <- ef_raw %>%
      distinct(Plot_ID, .keep_all = TRUE) %>%
      select(Plot_ID, observed) %>%
      inner_join(ef_geno, by = "Plot_ID")

    combined_obs <- bind_rows(sf_obs, ef_obs)

    col_name <- paste0("observed_", target)
    result <- compute_blup(combined_obs, "observed", col_name, has_location = TRUE)

    if (!is.null(result)) {
      blup_matrix[[col_name]] <- result$blups[blup_matrix$BC3_ID]
      pev_matrix[[col_name]] <- result$pev[blup_matrix$BC3_ID]

      trait_summary <- rbind(trait_summary, data.frame(
        dataset = paste0("BOTH_", plat), trait = col_name, kind = "observed",
        model = NA, target = target, timepoint = NA,
        n_blups = sum(!is.na(result$blups[blup_matrix$BC3_ID])),
        h2_cullis = result$h2_cullis, h2_line_mean = result$h2_line_mean,
            var_geno = result$var_geno, var_gxe = result$var_gxe, var_resid = result$var_resid,
            E_eff = result$E_eff
      ))
      cat(sprintf("      %s: %d BLUPs, H2_Cullis=%.3f\n", col_name,
                  sum(!is.na(result$blups[blup_matrix$BC3_ID])), result$h2_cullis))
    }
  }

  # Save BOTH results
  both_dataset <- paste0("BOTH_", plat)
  blup_file <- file.path(OUT_DIR, paste0("blups_", both_dataset, ".csv"))
  pev_file <- file.path(OUT_DIR, paste0("pev_", both_dataset, ".csv"))
  summary_file <- file.path(OUT_DIR, paste0("blup_summary_", both_dataset, ".csv"))

  write.csv(blup_matrix, blup_file, row.names = FALSE)
  write.csv(pev_matrix, pev_file, row.names = FALSE)
  write.csv(trait_summary, summary_file, row.names = FALSE)

  n_cols <- ncol(blup_matrix) - 1
  cat(sprintf("\n  Saved: %s (%d genotypes x %d traits)\n", blup_file,
              nrow(blup_matrix), n_cols))

  all_results[[both_dataset]] <- list(
    blup_matrix = blup_matrix,
    pev_matrix = pev_matrix,
    trait_summary = trait_summary
  )
  blup_summary_all <- rbind(blup_summary_all, trait_summary)
}

# ==============================================================================
# Cross-Location BLUP Correlations
# ==============================================================================

cat(sprintf("\n%s\n", paste(rep("=", 70), collapse = "")))
cat("Cross-Location BLUP Correlations (SF vs EF for shared genotypes)\n")
cat(sprintf("%s\n", paste(rep("=", 70), collapse = "")))

cross_loc_cors <- data.frame()

for (plat in c("UAV", "SATELLITE")) {
  sf_blups <- all_results[[paste0("SF_", plat)]]$blup_matrix
  ef_blups <- all_results[[paste0("EF_", plat)]]$blup_matrix

  # Find shared BC3_IDs
  shared_ids <- intersect(sf_blups$BC3_ID, ef_blups$BC3_ID)
  cat(sprintf("\n  %s: %d shared genotypes\n", plat, length(shared_ids)))

  # Match rows
  sf_subset <- sf_blups[match(shared_ids, sf_blups$BC3_ID), ]
  ef_subset <- ef_blups[match(shared_ids, ef_blups$BC3_ID), ]

  # Find common trait columns
  sf_traits <- setdiff(names(sf_subset), "BC3_ID")
  ef_traits <- setdiff(names(ef_subset), "BC3_ID")
  common_traits <- intersect(sf_traits, ef_traits)

  cat(sprintf("    Common traits: %d\n", length(common_traits)))

  for (trait in common_traits) {
    sf_vals <- sf_subset[[trait]]
    ef_vals <- ef_subset[[trait]]

    valid <- !is.na(sf_vals) & !is.na(ef_vals)
    if (sum(valid) >= 10) {
      ct <- cor.test(sf_vals[valid], ef_vals[valid])
      cross_loc_cors <- rbind(cross_loc_cors, data.frame(
        platform = plat,
        trait = trait,
        n = sum(valid),
        correlation = ct$estimate,
        p_value = ct$p.value,
        ci_lower = ct$conf.int[1],
        ci_upper = ct$conf.int[2]
      ))
    }
  }
}

if (nrow(cross_loc_cors) > 0) {
  cor_file <- file.path(OUT_DIR, "cross_location_blup_correlations.csv")
  write.csv(cross_loc_cors, cor_file, row.names = FALSE)
  cat(sprintf("\n  Saved: %s (%d correlations)\n", cor_file, nrow(cross_loc_cors)))

  # Summary by kind of trait
  cross_loc_cors <- cross_loc_cors %>%
    mutate(kind = ifelse(grepl("^observed_", trait), "observed", "single_date"))

  cat("\n  Cross-location correlation summary (median r):\n")
  summary_cor <- cross_loc_cors %>%
    group_by(platform, kind) %>%
    summarise(
      n_traits = n(),
      median_r = median(correlation),
      min_r = min(correlation),
      max_r = max(correlation),
      .groups = "drop"
    )
  print(summary_cor)
}

# ==============================================================================
# Final Summary
# ==============================================================================

cat(sprintf("\n%s\n", paste(rep("=", 70), collapse = "")))
cat("BLUP COMPUTATION COMPLETE\n")
cat(sprintf("%s\n", paste(rep("=", 70), collapse = "")))

# Save combined summary
write.csv(blup_summary_all,
          file.path(OUT_DIR, "blup_summary_all.csv"),
          row.names = FALSE)
cat("\nCombined summary saved to: blup_summary_all.csv\n")

# Print summary stats
cat("\nBLUP files created:\n")
blup_files <- list.files(OUT_DIR, pattern = "^blups_.*\\.csv$")
for (f in blup_files) {
  fpath <- file.path(OUT_DIR, f)
  dat <- read.csv(fpath, nrows = 1)
  cat(sprintf("  %s: %d traits\n", f, ncol(dat) - 1))
}

cat(sprintf("\nTotal traits across all datasets: %d\n", nrow(blup_summary_all)))

# Heritability summary by kind of trait (Cullis method)
if (nrow(blup_summary_all) > 0) {
  h2_summary <- blup_summary_all %>%
    group_by(kind) %>%
    summarise(
      n_traits = n(),
      median_h2_cullis = median(h2_cullis, na.rm = TRUE),
      min_h2_cullis = min(h2_cullis, na.rm = TRUE),
      max_h2_cullis = max(h2_cullis, na.rm = TRUE),
      median_h2_line_mean = median(h2_line_mean, na.rm = TRUE),
      .groups = "drop"
    )
  cat("\nHeritability summary by kind of trait (Cullis H²):\n")
  print(h2_summary)
}

# R² pre-filter summary
if (nrow(r2_skip_log) > 0) {
  cat(sprintf("\n--- R² PRE-FILTER SUMMARY (threshold: R² > %.2f) ---\n", R2_THRESHOLD))
  cat(sprintf("Models excluded: %d\n", nrow(r2_skip_log)))
  cat("\nExclusions by dataset:\n")
  print(table(r2_skip_log$dataset, r2_skip_log$target))
  cat("\nFull skip log:\n")
  print(r2_skip_log)

  # Save skip log
  skip_log_file <- file.path(OUT_DIR, "r2_filter_skip_log.csv")
  write.csv(r2_skip_log, skip_log_file, row.names = FALSE)
  cat(sprintf("\nSkip log saved to: %s\n", skip_log_file))
} else {
  cat(sprintf("\n--- R² PRE-FILTER: No models excluded (threshold: R² > %.2f) ---\n", R2_THRESHOLD))
}

cat("\n================================================================================\n")
