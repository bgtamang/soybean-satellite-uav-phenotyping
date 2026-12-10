################################################################################
# GWAS OF THE SINGLE-DATE PREDICTIONS (line BLUPs of every acquisition date and algorithm)
#
# Uses rrBLUP mixed model GWAS on BLUPs from single_date_blups.R
#
# Usage:
#   Rscript single_date_scans.R SF UAV
#   Rscript single_date_scans.R SF SATELLITE
#   Rscript single_date_scans.R EF UAV
#   Rscript single_date_scans.R EF SATELLITE
#   Rscript single_date_scans.R BOTH UAV
#   Rscript single_date_scans.R BOTH SATELLITE
#
# Inputs:
#   results/genetics/single_date_blups/blups_{LOCATION}_{PLATFORM}.csv  (BLUPs per BC3_ID)
#   data/genotype/genotype.csv                (AgriPlex 1K SNP panel)
#
# Algorithm: marker-by-marker mixed model Y ~ Xb + Zu + e
#   where K = genomic relationship matrix (GCTA-style GRM)
#
################################################################################

# ==============================================================================
# SECTION 1: SETUP
# ==============================================================================

cat("\n================================================================================\n")
cat("GWAS OF THE SINGLE-DATE PREDICTIONS\n")
cat("================================================================================\n")
cat("Date:", format(Sys.Date(), "%Y-%m-%d"), "\n")
cat("R Version:", R.version.string, "\n\n")

required_packages <- c(
  "tidyverse", "rrBLUP"
)

missing <- required_packages[!required_packages %in% installed.packages()[, "Package"]]
if (length(missing) > 0) {
  cat("Installing:", paste(missing, collapse = ", "), "\n")
  install.packages(missing)
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(rrBLUP)
})

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(42)
theme_set(theme_classic(base_size = 14))

# --- Helper: Ensure directory exists ---
ensure_dir <- function(path) {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  invisible(path)
}

# --- Helper: Parse trait name into structured metadata ---
parse_trait <- function(trait_name) {
  target <- "peak_lai"
  stem <- sub("_peak_lai$", "", trait_name)

  if (grepl("^observed$", stem)) {
    return(list(kind = "observed", target = target,
                timepoint = NA_character_, model = "observed",
                dir_parts = c("Observed", target)))
  }

  if (grepl("^SD_", stem)) {
    parts <- strsplit(sub("^SD_", "", stem), "_", fixed = FALSE)[[1]]
    timepoint <- parts[1]
    model <- paste(parts[-1], collapse = "_")
    return(list(kind = "single_date", target = target,
                timepoint = timepoint, model = model,
                dir_parts = c("single_date", target, timepoint)))
  }

  return(list(kind = NA_character_, target = target,
              timepoint = NA_character_, model = stem,
              dir_parts = c("Other", target)))
}

# --- Command-line arguments ---
args <- commandArgs(trailingOnly = TRUE)
LOCATION <- ifelse(length(args) >= 1, args[1], "SF")
PLATFORM <- ifelse(length(args) >= 2, args[2], "UAV")
DATASET  <- paste0(LOCATION, "_", PLATFORM)

# --- Paths ---
base_dir   <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd())))); d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
data_dir   <- file.path(base_dir, "results", "genetics", "single_date_blups")   # per-date BLUPs from single_date_blups.R
out_dir    <- file.path(base_dir, "results", "genetics", "gwas", paste0("QTL_", DATASET))

# Create base directories (the folder of each scan is created when it is written)
for (d in c(out_dir,
            file.path(out_dir, "Data"),
            file.path(out_dir, "Kinship"),
            file.path(out_dir, "Summary"))) {
  ensure_dir(d)
}

blup_file <- file.path(data_dir, paste0("blups_", DATASET, ".csv"))
geno_file <- file.path(base_dir, "data", "genotype", "genotype.csv")

cat("Location:", LOCATION, "\n")
cat("Platform:", PLATFORM, "\n")
cat("Dataset:", DATASET, "\n")
cat("BLUP file:", blup_file, "\n")
cat("Genotype file:", geno_file, "\n\n")

if (!file.exists(blup_file)) {
  stop(sprintf("BLUP file not found: %s\nRun single_date_blups.R first.", blup_file))
}

# ==============================================================================
# SECTION 2: LOAD AND PROCESS GENOTYPE DATA
# ==============================================================================

cat("SECTION 2: Loading genotype data...\n")
cat("------------------------------------\n\n")

geno_raw <- read.csv(geno_file, stringsAsFactors = FALSE)

# Extract marker info
marker_info <- geno_raw[, 1:6]
names(marker_info) <- c("AgriPlex_ID", "SNP_ID", "Chr", "bp", "Allele_1", "Allele_2")

write.csv(marker_info,
          file.path(out_dir, "Data", "marker_information.csv"),
          row.names = FALSE)

# Extract BC3 genotype columns
bc3_cols <- grep("^BC3_", names(geno_raw), value = TRUE)
geno_matrix <- as.matrix(geno_raw[, bc3_cols])
rownames(geno_matrix) <- marker_info$SNP_ID
colnames(geno_matrix) <- bc3_cols

n_markers_total <- nrow(geno_matrix)
n_individuals   <- ncol(geno_matrix)

cat(sprintf("  Total markers: %d\n", n_markers_total))
cat(sprintf("  Total individuals: %d\n\n", n_individuals))

# ==============================================================================
# SECTION 3: GENOTYPE CONVERSION AND QC
# ==============================================================================

cat("SECTION 3: Converting genotypes and QC...\n")
cat("-------------------------------------------\n\n")

marker_stats <- data.frame(
  marker = rownames(geno_matrix),
  chr = marker_info$Chr,
  bp = marker_info$bp,
  n_AA = 0, n_AB = 0, n_BB = 0, n_missing = 0,
  call_rate = 0, maf = 0, is_segregating = FALSE
)

geno_numeric <- matrix(NA_real_, nrow = n_individuals, ncol = n_markers_total)
rownames(geno_numeric) <- colnames(geno_matrix)
colnames(geno_numeric) <- rownames(geno_matrix)

for (i in seq_len(n_markers_total)) {
  if (i %% 500 == 0) cat(sprintf("  Processing marker %d of %d\r", i, n_markers_total))

  a1 <- marker_info$Allele_1[i]
  a2 <- marker_info$Allele_2[i]

  for (j in seq_len(n_individuals)) {
    g <- as.character(geno_matrix[i, j])

    if (is.na(g) || g %in% c("", "-", "NN", "FAIL")) {
      geno_numeric[j, i] <- NA
      marker_stats$n_missing[i] <- marker_stats$n_missing[i] + 1
    } else if (grepl("/", g)) {
      parts <- trimws(unlist(strsplit(g, "/")))
      if (length(parts) == 2) {
        if (all(parts == a1)) {
          geno_numeric[j, i] <- 0; marker_stats$n_AA[i] <- marker_stats$n_AA[i] + 1
        } else if (all(parts == a2)) {
          geno_numeric[j, i] <- 2; marker_stats$n_BB[i] <- marker_stats$n_BB[i] + 1
        } else if (setequal(parts, c(a1, a2))) {
          geno_numeric[j, i] <- 1; marker_stats$n_AB[i] <- marker_stats$n_AB[i] + 1
        } else {
          geno_numeric[j, i] <- NA; marker_stats$n_missing[i] <- marker_stats$n_missing[i] + 1
        }
      }
    } else if (nchar(g) == 1) {
      if (g == a1) {
        geno_numeric[j, i] <- 0; marker_stats$n_AA[i] <- marker_stats$n_AA[i] + 1
      } else if (g == a2) {
        geno_numeric[j, i] <- 2; marker_stats$n_BB[i] <- marker_stats$n_BB[i] + 1
      } else {
        geno_numeric[j, i] <- NA; marker_stats$n_missing[i] <- marker_stats$n_missing[i] + 1
      }
    } else if (nchar(g) == 2) {
      b1 <- substr(g, 1, 1); b2 <- substr(g, 2, 2)
      if (b1 == a1 && b2 == a1) {
        geno_numeric[j, i] <- 0; marker_stats$n_AA[i] <- marker_stats$n_AA[i] + 1
      } else if (b1 == a2 && b2 == a2) {
        geno_numeric[j, i] <- 2; marker_stats$n_BB[i] <- marker_stats$n_BB[i] + 1
      } else if (setequal(c(b1, b2), c(a1, a2))) {
        geno_numeric[j, i] <- 1; marker_stats$n_AB[i] <- marker_stats$n_AB[i] + 1
      } else {
        geno_numeric[j, i] <- NA; marker_stats$n_missing[i] <- marker_stats$n_missing[i] + 1
      }
    }
  }

  total_called <- marker_stats$n_AA[i] + marker_stats$n_AB[i] + marker_stats$n_BB[i]
  marker_stats$call_rate[i] <- total_called / n_individuals
  if (total_called > 0) {
    pA <- (2 * marker_stats$n_AA[i] + marker_stats$n_AB[i]) / (2 * total_called)
    marker_stats$maf[i] <- min(pA, 1 - pA)
    marker_stats$is_segregating[i] <- length(unique(na.omit(geno_numeric[, i]))) > 1
  }
}

cat("\nGenotype conversion complete\n\n")

# QC filters
qc_pass <- marker_stats$call_rate >= 0.8 &
  marker_stats$maf >= 0.05 &
  marker_stats$is_segregating

markers_to_keep <- which(qc_pass)
geno_filtered <- geno_numeric[, markers_to_keep, drop = FALSE]
marker_stats_filtered <- marker_stats[markers_to_keep, , drop = FALSE]

cat(sprintf("Markers passing QC: %d / %d (%.1f%%)\n\n",
            length(markers_to_keep), n_markers_total,
            100 * length(markers_to_keep) / n_markers_total))

write.csv(marker_stats_filtered,
          file.path(out_dir, "Data", "marker_stats_filtered.csv"),
          row.names = FALSE)

geno_individuals <- rownames(geno_numeric)

# ==============================================================================
# SECTION 4: LOAD BLUP PHENOTYPE DATA
# ==============================================================================

cat("SECTION 4: Loading BLUP phenotype data...\n")
cat("-------------------------------------------\n\n")

blup_raw <- read.csv(blup_file, stringsAsFactors = FALSE)
blup_raw$BC3_ID <- as.character(blup_raw$BC3_ID)

# Add BC3_ prefix if missing
if (!any(grepl("^BC3_", blup_raw$BC3_ID))) {
  blup_raw$BC3_ID <- paste0("BC3_", blup_raw$BC3_ID)
  cat("  Note: Added 'BC3_' prefix to BLUP IDs to match genotype format\n")
}

# Find overlapping individuals
overlap_ids <- intersect(geno_individuals, blup_raw$BC3_ID)
cat(sprintf("  BLUP genotypes: %d\n", nrow(blup_raw)))
cat(sprintf("  Genotype individuals: %d\n", length(geno_individuals)))
cat(sprintf("  Overlapping: %d\n\n", length(overlap_ids)))

if (length(overlap_ids) < 30) {
  stop("Too few overlapping individuals for QTL mapping!")
}

# Extract BLUP trait columns (everything except BC3_ID)
pred_cols <- setdiff(names(blup_raw), "BC3_ID")
cat(sprintf("  BLUP trait columns: %d\n", length(pred_cols)))
cat(sprintf("    Observed: %d\n", sum(grepl("^observed_", pred_cols))))
cat(sprintf("    Single-date predictions: %d\n\n", sum(grepl("^SD_", pred_cols))))

# Build phenotype matrix
pheno_matrix <- as.matrix(blup_raw[match(overlap_ids, blup_raw$BC3_ID), pred_cols])
rownames(pheno_matrix) <- overlap_ids
pheno_matrix <- apply(pheno_matrix, 2, as.numeric)
rownames(pheno_matrix) <- overlap_ids

# Save phenotype summary
pheno_summary <- data.frame(
  trait = pred_cols,
  n_valid = colSums(!is.na(pheno_matrix)),
  mean = colMeans(pheno_matrix, na.rm = TRUE),
  sd = apply(pheno_matrix, 2, sd, na.rm = TRUE),
  min = apply(pheno_matrix, 2, min, na.rm = TRUE),
  max = apply(pheno_matrix, 2, max, na.rm = TRUE)
)
write.csv(pheno_summary,
          file.path(out_dir, "Data", "blup_phenotype_summary.csv"),
          row.names = FALSE)

cat("BLUP phenotype summary (first 10):\n")
print(head(pheno_summary, 10))
cat("...\n\n")

# ==============================================================================
# SECTION 5: KINSHIP MATRIX
# ==============================================================================

cat("SECTION 5: Computing kinship matrix...\n")
cat("----------------------------------------\n\n")

kinship_markers <- which(marker_stats$call_rate >= 0.8 & marker_stats$maf >= 0.05)
geno_for_kinship <- geno_numeric[overlap_ids, kinship_markers, drop = FALSE]

# Mean-impute missing
for (i in seq_len(ncol(geno_for_kinship))) {
  miss <- is.na(geno_for_kinship[, i])
  if (any(miss)) geno_for_kinship[miss, i] <- mean(geno_for_kinship[, i], na.rm = TRUE)
}

# GRM (GCTA-style)
W <- scale(geno_for_kinship, center = TRUE, scale = FALSE)
K <- tcrossprod(W) / ncol(W)

# Ensure positive definiteness
eig <- eigen(K, symmetric = TRUE)
if (any(eig$values < 0)) {
  eig$values[eig$values < 1e-6] <- 1e-6
  K <- eig$vectors %*% diag(eig$values) %*% t(eig$vectors)
}

K <- K / mean(diag(K))
rownames(K) <- colnames(K) <- overlap_ids

saveRDS(K, file.path(out_dir, "Kinship", "kinship_matrix.rds"))
cat(sprintf("  Kinship: %d individuals, %d markers\n\n", nrow(K), length(kinship_markers)))

# ==============================================================================
# SECTION 6: QTL MAPPING - ALL TRAITS
# ==============================================================================

cat("SECTION 6: QTL mapping for all traits...\n")
cat("------------------------------------------\n\n")

lod_from_p <- function(p) {
  p <- pmax(pmin(p, 1 - 1e-15), 1e-300)
  chi <- qchisq(1 - p, df = 1)
  chi / (2 * log(10))
}

# Store all results
qtl_results_all <- list()
comparison_table <- data.frame()

for (trait_idx in seq_along(pred_cols)) {
  trait <- pred_cols[trait_idx]
  cat(sprintf("  [%d/%d] %s", trait_idx, length(pred_cols), trait))

  # Get phenotype vector
  y <- pheno_matrix[, trait]
  names(y) <- rownames(pheno_matrix)
  valid_idx <- !is.na(y) & names(y) %in% rownames(K)
  y <- y[valid_idx]
  K_clean <- K[names(y), names(y)]

  if (length(y) < 30) {
    cat(" - SKIP (n < 30)\n")
    next
  }

  # Initialize results
  qtl_results <- data.frame(
    marker = marker_stats_filtered$marker,
    chr = marker_stats_filtered$chr,
    pos_bp = marker_stats_filtered$bp,
    pvalue = NA_real_,
    beta = NA_real_,
    se = NA_real_,
    rsq = NA_real_,
    maf = marker_stats_filtered$maf
  )

  successful <- 0

  for (i in seq_len(ncol(geno_filtered))) {
    x_all <- geno_filtered[, i]
    x <- x_all[names(y)]
    ok <- !is.na(x) & (x %in% c(0, 1, 2))

    if (sum(ok) >= 30 && length(unique(x[ok])) > 1) {
      yy <- y[ok]
      xx <- x[ok]
      KK <- K_clean[ok, ok, drop = FALSE]

      X <- cbind(1, xx)
      ms <- tryCatch(mixed.solve(y = yy, X = X, K = KK, method = "REML"),
                     error = function(e) NULL)

      if (!is.null(ms) && length(ms$beta) >= 2) {
        b <- as.numeric(ms$beta[2])

        # Proper mixed-model Wald test for p-value and SE
        V <- KK * ms$Vu + diag(nrow(KK)) * ms$Ve
        V_inv <- tryCatch(chol2inv(chol(V)),
                          error = function(e) {
                            tryCatch(solve(V + diag(1e-6, nrow(V))),
                                     error = function(e2) NULL)
                          })

        if (!is.null(V_inv)) {
          beta_var <- solve(crossprod(X, V_inv %*% X))
          se_mm <- sqrt(beta_var[2, 2])
          z_stat <- b / se_mm
          p_wald <- 2 * pnorm(-abs(z_stat))

          qtl_results$beta[i] <- b
          qtl_results$se[i] <- se_mm
          qtl_results$pvalue[i] <- p_wald

          # Marginal R-squared from mixed model beta
          # R2 = beta^2 * Var(x) / Var(y), using kinship-adjusted beta
          vy <- var(yy)
          rsq_raw <- if (vy > .Machine$double.eps) b^2 * var(xx) / vy else NA_real_
          qtl_results$rsq[i] <- if (!is.na(rsq_raw)) min(rsq_raw, 1.0) else NA_real_
          successful <- successful + 1
        }
      }
    }
  }

  # Derived statistics
  qtl_results$minuslog10p <- -log10(qtl_results$pvalue)
  qtl_results$LOD <- lod_from_p(qtl_results$pvalue)

  # Genomic inflation
  valid_p <- qtl_results$pvalue[!is.na(qtl_results$pvalue) &
                                  qtl_results$pvalue > 0 &
                                  qtl_results$pvalue < 1]
  lambda <- NA
  if (length(valid_p) > 10) {
    chisq_obs <- qchisq(1 - valid_p, 1)
    lambda <- median(chisq_obs, na.rm = TRUE) / qchisq(0.5, 1)
  }

  # Multiple testing
  qtl_results$p_bonf <- p.adjust(qtl_results$pvalue, method = "bonferroni")
  qtl_results$p_fdr <- p.adjust(qtl_results$pvalue, method = "fdr")
  qtl_results$sig_bonf <- qtl_results$p_bonf < 0.05
  qtl_results$sig_05 <- qtl_results$pvalue < 0.05
  qtl_results$sig_fdr <- qtl_results$p_fdr < 0.05

  # Store
  qtl_results_all[[trait]] <- qtl_results

  # Top SNP
  top_idx <- which.min(qtl_results$pvalue)
  top_marker <- qtl_results$marker[top_idx]
  top_p <- qtl_results$pvalue[top_idx]
  top_rsq <- qtl_results$rsq[top_idx]

  # --- Parse trait metadata ---
  meta <- parse_trait(trait)

  # --- Comparison row ---
  comparison_table <- rbind(comparison_table, data.frame(
    trait = trait,
    target = meta$target,
    kind = meta$kind,
    timepoint = ifelse(is.na(meta$timepoint), NA_character_, meta$timepoint),
    model = meta$model,
    n_individuals = length(y),
    n_markers_tested = successful,
    lambda = lambda,
    n_bonf = sum(qtl_results$sig_bonf, na.rm = TRUE),
    n_p05 = sum(qtl_results$sig_05, na.rm = TRUE),
    n_fdr = sum(qtl_results$sig_fdr, na.rm = TRUE),
    top_marker = top_marker,
    top_pvalue = top_p,
    top_rsq = top_rsq,
    top_LOD = qtl_results$LOD[top_idx],
    stringsAsFactors = FALSE
  ))

  cat(sprintf(" | n=%d, tested=%d, lambda=%.2f, Bonf=%d, P<0.05=%d, top=%s (p=%.2e)\n",
              length(y), successful, ifelse(is.na(lambda), NA, lambda),
              sum(qtl_results$sig_bonf, na.rm = TRUE),
              sum(qtl_results$sig_05, na.rm = TRUE),
              top_marker, top_p))

  # --- Save individual QTL results to hierarchical path ---
  trait_results_dir <- do.call(file.path, c(list(out_dir), as.list(meta$dir_parts), "QTL_Results"))
  ensure_dir(trait_results_dir)
  write.csv(qtl_results,
            file.path(trait_results_dir, paste0("qtl_", meta$model, ".csv")),
            row.names = FALSE)

}

# Save all results to Summary
saveRDS(qtl_results_all, file.path(out_dir, "Summary", "qtl_results_all.rds"))
write.csv(comparison_table,
          file.path(out_dir, "Summary", "qtl_comparison_all_models.csv"),
          row.names = FALSE)

cat("\n\nQTL mapping complete for all traits.\n\n")

# ==============================================================================
# SECTION 7: MODEL COMPARISON SUMMARY
# ==============================================================================

cat("SECTION 7: Comparing QTL recovery across models...\n")
cat("----------------------------------------------------\n\n")

# --- 7a. Recovery of SNP1293 (GmJAG1 / Ln gene) ---
ln_snp <- "SNP1293"

ln_recovery <- data.frame()
for (trait in names(qtl_results_all)) {
  qtl <- qtl_results_all[[trait]]
  idx <- which(qtl$marker == ln_snp)
  if (length(idx) == 1 && !is.na(qtl$pvalue[idx])) {
    ct_row <- comparison_table[comparison_table$trait == trait, ]
    ln_recovery <- rbind(ln_recovery, data.frame(
      trait = trait,
      target = ct_row$target,
      kind = ct_row$kind,
      model = ct_row$model,
      pvalue = qtl$pvalue[idx],
      rsq = qtl$rsq[idx],
      LOD = qtl$LOD[idx],
      beta = qtl$beta[idx],
      sig_bonf = qtl$sig_bonf[idx],
      sig_05 = qtl$sig_05[idx]
    ))
  }
}

write.csv(ln_recovery,
          file.path(out_dir, "Summary", "SNP1293_Ln_recovery.csv"),
          row.names = FALSE)

cat("GmJAG1 (SNP1293) recovery across models:\n")
cat("------------------------------------------\n")

cat("\nPeak LAI models:\n")
lai_ln <- ln_recovery %>%
  filter(target == "peak_lai") %>%
  arrange(pvalue)
for (i in seq_len(nrow(lai_ln))) {
  row <- lai_ln[i, ]
  sig_flag <- ifelse(row$sig_bonf, "***BONF", ifelse(row$sig_05, "*P<0.05", "NS"))
  cat(sprintf("  %-35s p=%.2e  R2=%.3f  LOD=%.1f  %s\n",
              row$trait, row$pvalue, row$rsq, row$LOD, sig_flag))
}

# --- 7b. QTL overlap with observed ---
cat("\n\nQTL overlap: observed vs predicted (P < 0.05):\n")
cat("-------------------------------------------------\n")

for (target in "peak_lai") {
  obs_trait <- paste0("observed_", target)
  if (!(obs_trait %in% names(qtl_results_all))) next

  obs_sig <- qtl_results_all[[obs_trait]]$marker[
    which(qtl_results_all[[obs_trait]]$sig_05 == TRUE)]

  if (length(obs_sig) == 0) {
    cat(sprintf("\n  %s: No significant QTLs in observed -> skip\n", target))
    next
  }

  cat(sprintf("\n  %s (observed has %d QTLs at P<0.05):\n", target, length(obs_sig)))

  overlap_results <- data.frame()
  pred_traits <- pred_cols[grepl(paste0("_", target, "$"), pred_cols) &
                             !grepl("^observed_", pred_cols)]

  for (ptrait in pred_traits) {
    if (!(ptrait %in% names(qtl_results_all))) next
    pred_sig <- qtl_results_all[[ptrait]]$marker[
      which(qtl_results_all[[ptrait]]$sig_05 == TRUE)]
    n_overlap <- length(intersect(obs_sig, pred_sig))
    pct_recovered <- 100 * n_overlap / length(obs_sig)

    overlap_results <- rbind(overlap_results, data.frame(
      predicted_trait = ptrait,
      n_pred_sig = length(pred_sig),
      n_overlap = n_overlap,
      pct_recovered = pct_recovered
    ))

    cat(sprintf("    %-35s %3d sig, %3d overlap (%.0f%% recovered)\n",
                ptrait, length(pred_sig), n_overlap, pct_recovered))
  }

  write.csv(overlap_results,
            file.path(out_dir, "Summary",
                      paste0("qtl_overlap_observed_vs_predicted_", target, ".csv")),
            row.names = FALSE)
}

# ==============================================================================
# SECTION 8: GENETIC ARCHITECTURE CORRELATION
# ==============================================================================

cat("\n\nSECTION 8: Genetic architecture correlations...\n")
cat("--------------------------------------------------\n\n")

arch_cors <- data.frame()

for (target in "peak_lai") {
  obs_trait <- paste0("observed_", target)
  if (!(obs_trait %in% names(qtl_results_all))) next

  obs_beta <- qtl_results_all[[obs_trait]]$beta
  pred_traits <- pred_cols[grepl(paste0("_", target, "$"), pred_cols) &
                             !grepl("^observed_", pred_cols)]

  for (ptrait in pred_traits) {
    if (!(ptrait %in% names(qtl_results_all))) next
    pred_beta <- qtl_results_all[[ptrait]]$beta

    valid <- !is.na(obs_beta) & !is.na(pred_beta)
    if (sum(valid) > 10) {
      ct <- cor.test(obs_beta[valid], pred_beta[valid])
      arch_cors <- rbind(arch_cors, data.frame(
        target = target,
        observed = obs_trait,
        predicted = ptrait,
        n_markers = sum(valid),
        correlation = ct$estimate,
        ci_lower = ct$conf.int[1],
        ci_upper = ct$conf.int[2],
        p_value = ct$p.value
      ))
    }
  }
}

if (nrow(arch_cors) > 0) {
  write.csv(arch_cors,
            file.path(out_dir, "Summary",
                      "genetic_architecture_correlations.csv"),
            row.names = FALSE)

  cat("Effect size correlations (observed vs predicted) - ALL MARKERS:\n")
  for (target in "peak_lai") {
    cat(sprintf("\n  %s:\n", target))
    sub <- arch_cors %>% filter(target == !!target) %>% arrange(desc(correlation))
    for (i in seq_len(min(10, nrow(sub)))) {
      row <- sub[i, ]
      cat(sprintf("    %-35s r=%.3f [%.3f, %.3f]  p=%.2e\n",
                  row$predicted, row$correlation, row$ci_lower, row$ci_upper, row$p_value))
    }
  }
}

# --- 8b. Effect size correlations at SIGNIFICANT markers only (P < 0.05) ---
cat("\n\nEffect size correlations at SIGNIFICANT markers (P < 0.05 in observed):\n")

arch_cors_sig <- data.frame()

for (target in "peak_lai") {
  obs_trait <- paste0("observed_", target)
  if (!(obs_trait %in% names(qtl_results_all))) next

  obs_res <- qtl_results_all[[obs_trait]]
  obs_sig_idx <- which(obs_res$pvalue < 0.05)

  if (length(obs_sig_idx) < 3) {
    cat(sprintf("\n  %s: Only %d significant markers in observed (need >= 3)\n",
                target, length(obs_sig_idx)))
    next
  }

  obs_beta_sig <- obs_res$beta[obs_sig_idx]
  pred_traits <- pred_cols[grepl(paste0("_", target, "$"), pred_cols) &
                             !grepl("^observed_", pred_cols)]

  cat(sprintf("\n  %s (%d significant markers in observed):\n", target, length(obs_sig_idx)))

  for (ptrait in pred_traits) {
    if (!(ptrait %in% names(qtl_results_all))) next
    pred_beta_sig <- qtl_results_all[[ptrait]]$beta[obs_sig_idx]

    valid <- !is.na(obs_beta_sig) & !is.na(pred_beta_sig)
    if (sum(valid) >= 3) {
      ct <- cor.test(obs_beta_sig[valid], pred_beta_sig[valid])
      arch_cors_sig <- rbind(arch_cors_sig, data.frame(
        target = target,
        observed = obs_trait,
        predicted = ptrait,
        n_sig_markers = sum(valid),
        correlation = ct$estimate,
        ci_lower = ct$conf.int[1],
        ci_upper = ct$conf.int[2],
        p_value = ct$p.value
      ))
    }
  }
}

if (nrow(arch_cors_sig) > 0) {
  for (target in "peak_lai") {
    sub <- arch_cors_sig %>% filter(target == !!target) %>% arrange(desc(correlation))
    if (nrow(sub) > 0) {
      for (i in seq_len(min(5, nrow(sub)))) {
        row <- sub[i, ]
        cat(sprintf("    %-35s r=%.3f (n=%d sig markers)\n",
                    row$predicted, row$correlation, row$n_sig_markers))
      }
    }
  }

  write.csv(arch_cors_sig,
            file.path(out_dir, "Summary",
                      "genetic_architecture_correlations_significant_only.csv"),
            row.names = FALSE)
}

# --- 8c. SNP1293 (GmJAG1/Ln gene) effect size comparison ---
cat("\n\nSNP1293 (GmJAG1/Ln gene on Chr20) effect size comparison:\n")
cat("----------------------------------------------------------\n")

snp1293_comparison <- data.frame()

for (target in "peak_lai") {
  obs_trait <- paste0("observed_", target)
  if (!(obs_trait %in% names(qtl_results_all))) next

  obs_res <- qtl_results_all[[obs_trait]]
  snp1293_idx <- which(obs_res$marker == "SNP1293")

  if (length(snp1293_idx) == 0) {
    cat(sprintf("  %s: SNP1293 not found (filtered during QC)\n", target))
    next
  }

  obs_beta <- obs_res$beta[snp1293_idx]
  obs_pval <- obs_res$pvalue[snp1293_idx]

  cat(sprintf("\n  %s:\n", target))
  cat(sprintf("    Observed:  beta = %7.4f, p = %.2e %s\n",
              obs_beta, obs_pval,
              ifelse(obs_pval < 0.05/nrow(obs_res), "***BONF",
                     ifelse(obs_pval < 0.05, "*P<0.05", ""))))

  pred_traits <- pred_cols[grepl(paste0("_", target, "$"), pred_cols) &
                             !grepl("^observed_", pred_cols)]

  for (ptrait in pred_traits) {
    if (!(ptrait %in% names(qtl_results_all))) next
    pred_res <- qtl_results_all[[ptrait]]
    pred_beta <- pred_res$beta[snp1293_idx]
    pred_pval <- pred_res$pvalue[snp1293_idx]

    snp1293_comparison <- rbind(snp1293_comparison, data.frame(
      target = target,
      trait = ptrait,
      obs_beta = obs_beta,
      pred_beta = pred_beta,
      beta_ratio = pred_beta / obs_beta,
      obs_pval = obs_pval,
      pred_pval = pred_pval
    ))
  }

  sub <- snp1293_comparison %>%
    filter(target == !!target) %>%
    mutate(beta_diff = abs(obs_beta - pred_beta)) %>%
    arrange(beta_diff) %>%
    head(5)

  cat("    Top 5 predicted (most similar beta to observed):\n")
  for (i in 1:nrow(sub)) {
    row <- sub[i, ]
    sig_flag <- ifelse(row$pred_pval < 0.05/nrow(obs_res), "***BONF",
                       ifelse(row$pred_pval < 0.05, "*P<0.05", ""))
    cat(sprintf("      %-32s beta = %7.4f (ratio=%.2f), p = %.2e %s\n",
                row$trait, row$pred_beta, row$beta_ratio, row$pred_pval, sig_flag))
  }
}

if (nrow(snp1293_comparison) > 0) {
  write.csv(snp1293_comparison,
            file.path(out_dir, "Summary",
                      "SNP1293_effect_size_comparison.csv"),
            row.names = FALSE)
}

# --- 8d. Multi-SNP R-squared (total variance explained jointly) ---
cat("\n\nMulti-SNP R-squared (variance explained by significant QTLs jointly):\n")
cat("---------------------------------------------------------------\n")
cat("Using FDR < 0.05 threshold (falls back to Bonferroni or P<0.05 if needed)\n\n")

multi_snp_rsq <- data.frame()

for (trait in names(qtl_results_all)) {
  qtl_res <- qtl_results_all[[trait]]

  # Get phenotype data
  y <- pheno_matrix[, trait]
  names(y) <- rownames(pheno_matrix)
  valid_pheno <- !is.na(y) & names(y) %in% rownames(K)
  y_valid <- y[valid_pheno]
  geno_valid <- geno_filtered[names(y_valid), , drop = FALSE]

  if (length(y_valid) < 30) next

  # Try FDR < 0.05 first
  sig_idx <- which(qtl_res$sig_fdr)
  threshold_used <- "FDR<0.05"

  # If too many (>20), use Bonferroni
  if (length(sig_idx) > 20) {
    sig_idx <- which(qtl_res$sig_bonf)
    threshold_used <- "Bonferroni"
  }

  # If none with FDR, try Bonferroni
  if (length(sig_idx) == 0) {
    sig_idx <- which(qtl_res$sig_bonf)
    threshold_used <- "Bonferroni"
  }

  # If still none, try P < 0.05
  if (length(sig_idx) == 0) {
    sig_idx <- which(qtl_res$sig_05)
    threshold_used <- "P<0.05"
  }

  # Calculate multi-SNP R-squared using mixed model
  if (length(sig_idx) >= 1 && length(sig_idx) <= 20) {
    sig_markers <- qtl_res$marker[sig_idx]
    geno_sig <- geno_valid[, sig_markers, drop = FALSE]

    valid_names <- names(y_valid)
    K_sub <- K[valid_names, valid_names]

    X_multi <- cbind(1, as.matrix(geno_sig))
    ms_multi <- tryCatch(
      mixed.solve(y = y_valid, X = X_multi, K = K_sub, method = "REML"),
      error = function(e) NULL)

    if (!is.null(ms_multi) && length(ms_multi$beta) >= 2) {
      betas_snp <- ms_multi$beta[-1]
      predicted_snp <- as.numeric(as.matrix(geno_sig) %*% betas_snp)
      total_rsq <- var(predicted_snp) / var(y_valid)
      n_obs <- length(y_valid)
      n_snps <- length(sig_idx)
      adj_rsq <- 1 - (1 - total_rsq) * (n_obs - 1) / (n_obs - n_snps - 1)

      marginal_rsq_sum <- sum(qtl_res$rsq[sig_idx], na.rm = TRUE)

      multi_snp_rsq <- rbind(multi_snp_rsq, data.frame(
        trait = trait,
        n_snps = n_snps,
        threshold = threshold_used,
        joint_rsq = total_rsq,
        joint_rsq_adj = adj_rsq,
        marginal_rsq_sum = marginal_rsq_sum,
        inflation = marginal_rsq_sum / total_rsq
      ))
    }
  } else if (length(sig_idx) == 0) {
    multi_snp_rsq <- rbind(multi_snp_rsq, data.frame(
      trait = trait,
      n_snps = 0,
      threshold = "none",
      joint_rsq = NA,
      joint_rsq_adj = NA,
      marginal_rsq_sum = NA,
      inflation = NA
    ))
  }
}

if (nrow(multi_snp_rsq) > 0) {
  cat("Observed traits:\n")
  obs_rsq <- multi_snp_rsq %>% filter(grepl("^observed_", trait))
  if (nrow(obs_rsq) > 0) {
    for (i in 1:nrow(obs_rsq)) {
      row <- obs_rsq[i, ]
      if (!is.na(row$joint_rsq)) {
        cat(sprintf("  %-25s %d SNPs (%s): Joint R2=%.1f%%, Marginal sum=%.1f%%, Inflation=%.2fx\n",
                    row$trait, row$n_snps, row$threshold,
                    row$joint_rsq * 100, row$marginal_rsq_sum * 100, row$inflation))
      } else {
        cat(sprintf("  %-25s No significant SNPs\n", row$trait))
      }
    }
  } else {
    cat("  No observed traits with multi-SNP analysis\n")
  }

  cat("\nSummary by kind of trait (mean Joint R-squared for traits with significant SNPs):\n")
  kind_summary <- multi_snp_rsq %>%
    filter(!is.na(joint_rsq)) %>%
    mutate(kind = sapply(trait, function(t) parse_trait(t)$kind)) %>%
    group_by(kind) %>%
    summarise(
      n_traits = n(),
      mean_n_snps = mean(n_snps),
      mean_joint_rsq = mean(joint_rsq),
      mean_inflation = mean(inflation, na.rm = TRUE),
      .groups = "drop"
    )

  for (i in 1:nrow(kind_summary)) {
    row <- kind_summary[i, ]
    cat(sprintf("  %-10s %3d traits, avg %.1f SNPs, mean Joint R2=%.1f%%, inflation=%.2fx\n",
                row$kind, row$n_traits, row$mean_n_snps,
                row$mean_joint_rsq * 100, row$mean_inflation))
  }

  write.csv(multi_snp_rsq,
            file.path(out_dir, "Summary",
                      "multi_snp_variance_explained.csv"),
            row.names = FALSE)
}

# ==============================================================================
# SECTION 9: FINAL SUMMARY
# ==============================================================================

cat("\n================================================================================\n")
cat(sprintf("QTL MAPPING COMPLETE: %s\n", DATASET))
cat("================================================================================\n\n")

cat(sprintf("Location: %s\n", LOCATION))
cat(sprintf("Platform: %s\n", PLATFORM))
cat(sprintf("Phenotype type: BLUPs (from single_date_blups.R)\n"))
cat(sprintf("Individuals: %d\n", length(overlap_ids)))
cat(sprintf("Markers tested: %d\n", ncol(geno_filtered)))
cat(sprintf("Traits tested: %d\n\n", length(qtl_results_all)))

cat("COMPARISON TABLE (sorted by P<0.05 count):\n")
cat("--------------------------------------------\n\n")

for (target in "peak_lai") {
  cat(sprintf("--- %s ---\n", toupper(target)))
  sub <- comparison_table %>%
    filter(target == !!target) %>%
    arrange(desc(n_p05))
  for (i in seq_len(nrow(sub))) {
    row <- sub[i, ]
    cat(sprintf("  %-35s Bonf=%2d  P<0.05=%2d  FDR=%2d  lambda=%.2f  top=%s (p=%.2e)\n",
                row$trait, row$n_bonf, row$n_p05, row$n_fdr,
                row$lambda, row$top_marker, row$top_pvalue))
  }
  cat("\n")
}

cat("\nSNP1293 (GmJAG1/Ln) recovery:\n")
if (nrow(ln_recovery) > 0) {
  for (i in seq_len(nrow(ln_recovery))) {
    row <- ln_recovery[i, ]
    cat(sprintf("  %-35s p=%.2e  R2=%.3f  LOD=%.1f\n",
                row$trait, row$pvalue, row$rsq, row$LOD))
  }
}

cat(sprintf("\nOutputs saved to: %s\n", out_dir))
cat("================================================================================\n")
