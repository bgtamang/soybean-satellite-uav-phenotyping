## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
###############################################################################
# ld_analysis.R -- Empirical LD (r2) Analysis
#
# Computes pairwise linkage disequilibrium (r2) from the genotype matrix,
# identifies LD blocks via connected components, and selects one representative
# marker per block for LD-pruned downstream analyses.
#
# Genotype-to-numeric conversion uses the same 0/1/2 additive parser as
# single_date_scans.R, which handles slash-format heterozygote calls ("C / T").
# Markers with a heterozygosity above 0.25 are excluded: the expectation in
# F4-derived lines is about 12.5%, so a higher rate points to a duplicated locus.
# The LD panel has 166 markers.
#
# Input:  data/genotype/genotype.csv (1253 SNPs x 189 BC3F2:4 samples)
# Output: results/genetics/gwas/ld_analysis/
#           numeric_genotype.csv      -- numeric (0/1/2/NA) genotype matrix
#           marker_stats_full.csv     -- per-marker QC stats (all 1253)
#           pairwise_r2_matrix.csv    -- NxN r2 matrix
#           pairwise_r2_long.csv      -- all unique pairs with r2, distance
#           ld_blocks.csv             -- SNP -> LD block assignment
#           ld_pruned_markers.csv     -- one representative per block
#           ld_summary.txt            -- text summary
###############################################################################

cat("\n======================================================================\n")
cat("LD ANALYSIS -- Empirical Pairwise r2 from Genotype Data\n")
cat("======================================================================\n")
cat("Date:", format(Sys.Date(), "%Y-%m-%d"), "\n\n")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# =============================================================================
# Configuration
# =============================================================================
GENO_FILE <- file.path(.rs_root, "data", "genotype", "genotype.csv")
OUT_DIR <- file.path(.rs_root, "results", "genetics", "gwas", "ld_analysis")

R2_THRESHOLD <- 0.5       # r2 threshold for LD block membership
MAF_THRESHOLD <- 0.05     # minimum minor allele frequency
CALL_RATE_THRESHOLD <- 0.80  # minimum call rate per marker
HET_THRESHOLD <- 0.25     # maximum heterozygosity rate (F4 expected ~12.5%)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# Union-Find for connected components
# =============================================================================
uf_create <- function(n) {
  list(parent = 1:n, rank = rep(0L, n))
}

uf_find <- function(uf, x) {
  while (uf$parent[x] != x) {
    uf$parent[x] <- uf$parent[uf$parent[x]]
    x <- uf$parent[x]
  }
  x
}

uf_union <- function(uf, x, y) {
  rx <- uf_find(uf, x)
  ry <- uf_find(uf, y)
  if (rx == ry) return(uf)
  if (uf$rank[rx] < uf$rank[ry]) {
    tmp <- rx; rx <- ry; ry <- tmp
  }
  uf$parent[ry] <- rx
  if (uf$rank[rx] == uf$rank[ry]) uf$rank[rx] <- uf$rank[rx] + 1L
  uf
}

# =============================================================================
# Step 1: Read genotype data
# =============================================================================
cat("[1] Reading genotype data...\n")
geno <- read.csv(GENO_FILE, stringsAsFactors = FALSE, check.names = FALSE)
cat(sprintf("    Raw dimensions: %d SNPs x %d columns\n", nrow(geno), ncol(geno)))

snp_info <- data.frame(
  SNP_ID = geno$SNP_ID,
  Chr = as.integer(geno$Chr),
  bp = as.integer(geno$bp),
  Allele_1 = geno$Allele_1,
  Allele_2 = geno$Allele_2,
  stringsAsFactors = FALSE
)

bc3_cols <- grep("^BC3_", names(geno), value = TRUE)
cat(sprintf("    BC3 samples: %d\n", length(bc3_cols)))
cat(sprintf("    Total SNP markers: %d\n", nrow(snp_info)))

allele_data <- geno[, bc3_cols]

# =============================================================================
# Step 2: Convert to numeric (0/1/2 additive) + QC + het filter
# =============================================================================
cat("\n[2] Converting alleles to numeric (0/1/2) + QC + het filter...\n")

n_snps_raw <- nrow(snp_info)
n_samples <- length(bc3_cols)

marker_stats <- data.frame(
  marker = snp_info$SNP_ID,
  n_AA = 0L, n_AB = 0L, n_BB = 0L, n_missing = 0L,
  call_rate = 0, maf = 0, het_rate = 0,
  stringsAsFactors = FALSE
)

numeric_mat <- matrix(NA_real_, nrow = n_snps_raw, ncol = n_samples)
rownames(numeric_mat) <- snp_info$SNP_ID
colnames(numeric_mat) <- bc3_cols

for (i in seq_len(n_snps_raw)) {
  if (i %% 500 == 0) cat(sprintf("    Processing marker %d of %d\r", i, n_snps_raw))

  a1 <- snp_info$Allele_1[i]
  a2 <- snp_info$Allele_2[i]

  n_AA <- 0L
  n_AB <- 0L
  n_BB <- 0L
  n_missing <- 0L

  for (j in seq_len(n_samples)) {
    g <- as.character(allele_data[i, j])

    if (is.na(g) || g %in% c("", "-", "NN", "FAIL")) {
      numeric_mat[i, j] <- NA
      n_missing <- n_missing + 1L
    } else if (grepl("/", g)) {
      parts <- trimws(unlist(strsplit(g, "/")))
      if (length(parts) == 2) {
        if (all(parts == a1)) {
          numeric_mat[i, j] <- 0
          n_AA <- n_AA + 1L
        } else if (all(parts == a2)) {
          numeric_mat[i, j] <- 2
          n_BB <- n_BB + 1L
        } else if (setequal(parts, c(a1, a2))) {
          numeric_mat[i, j] <- 1
          n_AB <- n_AB + 1L
        } else {
          numeric_mat[i, j] <- NA
          n_missing <- n_missing + 1L
        }
      } else {
        numeric_mat[i, j] <- NA
        n_missing <- n_missing + 1L
      }
    } else if (nchar(g) == 1) {
      if (g == a1) {
        numeric_mat[i, j] <- 0
        n_AA <- n_AA + 1L
      } else if (g == a2) {
        numeric_mat[i, j] <- 2
        n_BB <- n_BB + 1L
      } else {
        numeric_mat[i, j] <- NA
        n_missing <- n_missing + 1L
      }
    } else if (nchar(g) == 2) {
      b1 <- substr(g, 1, 1); b2 <- substr(g, 2, 2)
      if (b1 == a1 && b2 == a1) {
        numeric_mat[i, j] <- 0
        n_AA <- n_AA + 1L
      } else if (b1 == a2 && b2 == a2) {
        numeric_mat[i, j] <- 2
        n_BB <- n_BB + 1L
      } else if (setequal(c(b1, b2), c(a1, a2))) {
        numeric_mat[i, j] <- 1
        n_AB <- n_AB + 1L
      } else {
        numeric_mat[i, j] <- NA
        n_missing <- n_missing + 1L
      }
    } else {
      numeric_mat[i, j] <- NA
      n_missing <- n_missing + 1L
    }
  }

  total_called <- n_AA + n_AB + n_BB
  marker_stats$n_AA[i] <- n_AA
  marker_stats$n_AB[i] <- n_AB
  marker_stats$n_BB[i] <- n_BB
  marker_stats$n_missing[i] <- n_missing
  marker_stats$call_rate[i] <- total_called / n_samples
  if (total_called > 0) {
    pA <- (2 * n_AA + n_AB) / (2 * total_called)
    marker_stats$maf[i] <- min(pA, 1 - pA)
    marker_stats$het_rate[i] <- n_AB / total_called
  }
}
cat("    Genotype conversion complete                              \n")

cat(sprintf("    Before QC: %d SNPs\n", n_snps_raw))

pass_maf <- marker_stats$maf >= MAF_THRESHOLD
pass_cr  <- marker_stats$call_rate >= CALL_RATE_THRESHOLD
pass_het <- marker_stats$het_rate <= HET_THRESHOLD

n_fail_maf <- sum(!pass_maf, na.rm = TRUE)
n_fail_cr  <- sum(!pass_cr, na.rm = TRUE)
n_fail_het <- sum(!pass_het & pass_maf & pass_cr, na.rm = TRUE)

cat(sprintf("    Failed MAF >= %.2f: %d\n", MAF_THRESHOLD, n_fail_maf))
cat(sprintf("    Failed call rate >= %.2f: %d\n", CALL_RATE_THRESHOLD, n_fail_cr))
cat(sprintf("    Failed het rate <= %.2f (among MAF+call-rate passing): %d\n",
            HET_THRESHOLD, n_fail_het))

qc_pass <- pass_maf & pass_cr & pass_het
n_pass <- sum(qc_pass, na.rm = TRUE)
cat(sprintf("    After QC: %d SNPs\n", n_pass))

# Log markers excluded specifically by the het filter
het_excluded <- marker_stats[pass_maf & pass_cr & !pass_het, ]
if (nrow(het_excluded) > 0) {
  cat("\n    Markers excluded by HET filter (het > 25%, presumed paralogs):\n")
  for (i in seq_len(nrow(het_excluded))) {
    cat(sprintf("      %s: n_AB=%d (het=%.1f%%)\n",
                het_excluded$marker[i], het_excluded$n_AB[i],
                100 * het_excluded$het_rate[i]))
  }
}

write.csv(marker_stats, file.path(OUT_DIR, "marker_stats_full.csv"), row.names = FALSE)
cat(sprintf("\n    Saved: marker_stats_full.csv (all %d markers with QC stats)\n", n_snps_raw))

snp_info <- snp_info[qc_pass, ]
snp_info$MAF <- marker_stats$maf[qc_pass]
snp_info$het_rate <- marker_stats$het_rate[qc_pass]
numeric_mat <- numeric_mat[qc_pass, ]

ord <- order(snp_info$Chr, snp_info$bp)
snp_info <- snp_info[ord, ]
numeric_mat <- numeric_mat[ord, ]
rownames(snp_info) <- NULL

n_snps <- nrow(snp_info)
cat(sprintf("    Final: %d markers x %d samples\n", n_snps, n_samples))

numeric_out <- cbind(snp_info, as.data.frame(numeric_mat, check.names = FALSE))
write.csv(numeric_out, file.path(OUT_DIR, "numeric_genotype.csv"), row.names = FALSE)
cat(sprintf("    Saved: numeric_genotype.csv\n"))

# =============================================================================
# Step 3: Compute pairwise r2
# =============================================================================
cat("\n[3] Computing pairwise r2...\n")

geno_t <- t(numeric_mat)
cor_mat <- cor(geno_t, use = "pairwise.complete.obs")
r2_mat <- cor_mat^2
diag(r2_mat) <- 1.0
r2_mat[is.nan(r2_mat)] <- 0

r2_df <- as.data.frame(r2_mat)
names(r2_df) <- snp_info$SNP_ID
r2_df <- cbind(SNP_ID = snp_info$SNP_ID, r2_df)
write.csv(r2_df, file.path(OUT_DIR, "pairwise_r2_matrix.csv"), row.names = FALSE)
cat(sprintf("    Saved: pairwise_r2_matrix.csv (%d x %d)\n", n_snps, n_snps))

cat("    Building long-format pairs...\n")
pairs_list <- vector("list", n_snps * (n_snps - 1) / 2)
idx <- 0
for (i in 1:(n_snps - 1)) {
  for (j in (i + 1):n_snps) {
    idx <- idx + 1
    same_chr <- (snp_info$Chr[i] == snp_info$Chr[j])
    dist_bp <- if (same_chr) abs(snp_info$bp[i] - snp_info$bp[j]) else NA
    pairs_list[[idx]] <- data.frame(
      snp_i = snp_info$SNP_ID[i], chr_i = snp_info$Chr[i], bp_i = snp_info$bp[i],
      snp_j = snp_info$SNP_ID[j], chr_j = snp_info$Chr[j], bp_j = snp_info$bp[j],
      r2 = r2_mat[i, j],
      same_chr = same_chr,
      distance_bp = dist_bp,
      stringsAsFactors = FALSE
    )
  }
}
pairs_df <- bind_rows(pairs_list)
write.csv(pairs_df, file.path(OUT_DIR, "pairwise_r2_long.csv"), row.names = FALSE)
cat(sprintf("    Saved: pairwise_r2_long.csv (%d pairs)\n", nrow(pairs_df)))

# =============================================================================
# Step 4: LD blocks via connected components
# =============================================================================
cat(sprintf("\n[4] Building LD blocks (r2 >= %.2f)...\n", R2_THRESHOLD))

uf <- uf_create(n_snps)
n_edges <- 0
for (i in 1:(n_snps - 1)) {
  for (j in (i + 1):n_snps) {
    if (r2_mat[i, j] >= R2_THRESHOLD) {
      uf <- uf_union(uf, i, j)
      n_edges <- n_edges + 1
    }
  }
}
cat(sprintf("    Edges (pairs with r2 >= %.2f): %d\n", R2_THRESHOLD, n_edges))

roots <- sapply(1:n_snps, function(x) uf_find(uf, x))
unique_roots <- unique(roots)
block_map <- setNames(seq_along(unique_roots), unique_roots)
block_ids <- as.integer(block_map[as.character(roots)])

blocks_df <- data.frame(
  snp = snp_info$SNP_ID,
  chr = snp_info$Chr,
  bp = snp_info$bp,
  maf = snp_info$MAF,
  block_id = block_ids,
  stringsAsFactors = FALSE
)
block_sizes <- table(block_ids)
blocks_df$block_size <- as.integer(block_sizes[as.character(blocks_df$block_id)])

max_r2_in_block <- numeric(n_snps)
for (i in 1:n_snps) {
  members <- which(block_ids == block_ids[i] & seq_len(n_snps) != i)
  if (length(members) == 0) {
    max_r2_in_block[i] <- 0
  } else {
    max_r2_in_block[i] <- max(r2_mat[i, members])
  }
}
blocks_df$max_r2_in_block <- max_r2_in_block

write.csv(blocks_df, file.path(OUT_DIR, "ld_blocks.csv"), row.names = FALSE)
cat("    Saved: ld_blocks.csv\n")

n_blocks <- length(unique(block_ids))
n_singletons <- sum(block_sizes == 1)
n_multi <- n_blocks - n_singletons
cat(sprintf("    Total LD blocks: %d\n", n_blocks))
cat(sprintf("    Singletons: %d, Multi-SNP blocks: %d\n", n_singletons, n_multi))

# =============================================================================
# Step 5: LD-pruned markers (highest MAF per block)
# =============================================================================
cat("\n[5] Selecting representative markers (highest MAF per block)...\n")

pruned <- blocks_df %>%
  group_by(block_id) %>%
  arrange(desc(maf)) %>%
  slice(1) %>%
  ungroup() %>%
  arrange(chr, bp)

write.csv(pruned, file.path(OUT_DIR, "ld_pruned_markers.csv"), row.names = FALSE)
cat(sprintf("    Saved: ld_pruned_markers.csv (%d independent markers)\n", nrow(pruned)))

# =============================================================================
# Step 6: Summary
# =============================================================================
cat("\n[6] Generating summary...\n")

summary_lines <- character()
add <- function(x) summary_lines <<- c(summary_lines, x)

add("======================================================================")
add("LD ANALYSIS SUMMARY")
add("======================================================================")
add(sprintf("Total markers (after QC): %d", n_snps))
add(sprintf("Total samples: %d", n_samples))
add(sprintf("r2 threshold: %.2f", R2_THRESHOLD))
add(sprintf("Het filter: <= %.2f (paralog-exclusion)", HET_THRESHOLD))
add(sprintf("LD blocks: %d (%d singletons, %d multi-SNP)", n_blocks, n_singletons, n_multi))
add(sprintf("Independent markers after pruning: %d", nrow(pruned)))
add("")

same_chr <- pairs_df %>% filter(same_chr == TRUE)
diff_chr <- pairs_df %>% filter(same_chr == FALSE)
add("--- Within vs Between Chromosome r2 ---")
add(sprintf("Within-chromosome:  mean=%.4f, median=%.4f, max=%.4f (n=%d)",
            mean(same_chr$r2, na.rm = TRUE), median(same_chr$r2, na.rm = TRUE),
            max(same_chr$r2, na.rm = TRUE), nrow(same_chr)))
add(sprintf("Between-chromosome: mean=%.4f, median=%.4f, max=%.4f (n=%d)",
            mean(diff_chr$r2, na.rm = TRUE), median(diff_chr$r2, na.rm = TRUE),
            max(diff_chr$r2, na.rm = TRUE), nrow(diff_chr)))
add("")

add("--- Per Chromosome ---")
add(sprintf("%-5s %-10s %-10s %-10s", "Chr", "Markers", "Blocks", "Largest"))
for (ch in sort(unique(blocks_df$chr))) {
  chr_snps <- blocks_df[blocks_df$chr == ch, ]
  chr_blocks <- length(unique(chr_snps$block_id))
  chr_largest <- max(table(chr_snps$block_id))
  add(sprintf("%-5d %-10d %-10d %-10d", ch, nrow(chr_snps), chr_blocks, chr_largest))
}
add("")

add("--- Chr20 / SNP1293 (Ln/ln) Detail ---")
snp1293_idx <- which(snp_info$SNP_ID == "SNP1293")
if (length(snp1293_idx) == 1) {
  snp1293_block <- block_ids[snp1293_idx]
  block_members <- blocks_df[blocks_df$block_id == snp1293_block, ]
  add(sprintf("SNP1293 block ID: %d", snp1293_block))
  add(sprintf("SNP1293 block size: %d", nrow(block_members)))
  add("Block members:")
  for (k in seq_len(nrow(block_members))) {
    m_idx <- which(snp_info$SNP_ID == block_members$snp[k])
    r2_val <- r2_mat[snp1293_idx, m_idx]
    add(sprintf("  %10s  Chr%d:%d  r2=%.4f  MAF=%.3f",
                block_members$snp[k], block_members$chr[k],
                block_members$bp[k], r2_val, block_members$maf[k]))
  }

  chr20_other <- blocks_df[blocks_df$chr == 20 & blocks_df$block_id != snp1293_block, ]
  if (nrow(chr20_other) > 0) {
    add("")
    add("Other Chr20 SNPs (different blocks):")
    for (k in seq_len(nrow(chr20_other))) {
      m_idx <- which(snp_info$SNP_ID == chr20_other$snp[k])
      r2_val <- r2_mat[snp1293_idx, m_idx]
      add(sprintf("  %10s  Chr%d:%d  r2=%.4f  block=%d",
                  chr20_other$snp[k], chr20_other$chr[k],
                  chr20_other$bp[k], r2_val, chr20_other$block_id[k]))
    }
  }
} else {
  add("SNP1293 not found in marker set")
}
add("")

multi_block_ids <- as.integer(names(block_sizes[block_sizes > 1]))
if (length(multi_block_ids) > 0) {
  add("--- All Multi-SNP LD Blocks ---")
  for (bid in sort(multi_block_ids)) {
    members <- blocks_df[blocks_df$block_id == bid, ]
    chrs <- sort(unique(members$chr))
    chr_str <- paste(chrs, collapse = ",")
    snp_str <- paste(members$snp, collapse = ", ")
    add(sprintf("  Block %d (n=%d, Chr=%s): %s", bid, nrow(members), chr_str, snp_str))
  }
}

summary_text <- paste(summary_lines, collapse = "\n")
cat(summary_text)
cat("\n")

writeLines(summary_text, file.path(OUT_DIR, "ld_summary.txt"))
cat("\n    Saved: ld_summary.txt\n")

# =============================================================================
# Done
# =============================================================================
cat("\n======================================================================\n")
cat("LD ANALYSIS COMPLETE\n")
cat(sprintf("Output directory: %s\n", OUT_DIR))
cat(sprintf("  %d markers -> %d LD blocks -> %d independent markers\n",
            n_snps, n_blocks, nrow(pruned)))
cat("======================================================================\n")
