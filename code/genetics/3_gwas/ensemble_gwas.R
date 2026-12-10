# =============================================================================
# ensemble_gwas.R -- GWAS of the multi-date proxy BLUP and of the ground-truth BLUP
#
# One GWAS per cell on the single elastic-net (EN) proxy BLUP, paired with the
# same GWAS on the observed (ground-truth) BLUP from the same file, so the two
# are directly comparable.  Cells = platform (UAV, SATELLITE) x scope (SF, EF,
# combined) x trait (peak_lai by default).
#
# Engine (identical to code/genetics/3_gwas/single_date_scans.R): per-marker rrBLUP
# mixed.solve REML with X = [1, dosage], K = realized kinship of that dataset;
# Wald z = beta/SE with SE from (X'V^-1 X)^-1, V = K*Vu + I*Ve; marginal
# rsq = beta^2 Var(x)/Var(y); BH FDR < 0.05; Bonferroni 0.05/n; lambda_GC.
#
# Inputs (paths from the repository folder):
#   results/genetics/gwas/ld_analysis/numeric_genotype.csv          dosage matrix: 166 markers = the 170 QC-pass
#                                                          markers minus 4 with heterozygosity >25%
#                                                          (SNP0665/0846/0880/1287, paralog artifacts;
#                                                          never near significance in any observed GWAS)
#   results/genetics/gwas/QTL_{SF|EF|BOTH}_{UAV|SATELLITE}/Kinship/kinship_matrix.rds
#   results/genetics/proxy_blups/blups_{UAV|SATELLITE}_{trait}.csv   EN_* and obs_* BLUPs (proxy_blups.R)
#   results/genetics/gwas/ld_analysis/ld_blocks_standard.csv                    within-chr LD pruning (r2>=0.5)
#
# Outputs:
#   results/genetics/ensemble_gwas/per_marker/gwas_{EN|obs}_{platform}_{scope}_{trait}.csv   (schema = qtl_observed.csv + n, locus, pos_bp_display)
#   results/genetics/ensemble_gwas/ensemble_gwas_all_markers.csv    all cells stacked (long)
#   results/genetics/ensemble_gwas/ensemble_gwas_summary.csv        one row per cell x source
#   results/genetics/ensemble_gwas/ensemble_fdr_loci.csv            FDR<0.05 markers with LD locus, per cell x source
#   results/genetics/ensemble_gwas/sessionInfo.txt
#
# SNP1293 (GmJAG1 / Ln) note: its recorded bp (34,667,185) is a placeholder
# ~1.16 Mb from the gene.  pos_bp is kept as recorded;
# pos_bp_display carries the by-identity gene coordinate (Wm82.a2) shown in the figures.
#
# Run:  Rscript code/genetics/3_gwas/ensemble_gwas.R   (from the repository folder, or set RS_ROOT)
# =============================================================================

suppressPackageStartupMessages(library(rrBLUP))

find_root <- function() {
  cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())))
  for (d in cand) if (nzchar(d) && dir.exists(file.path(d, "code")) &&
                      dir.exists(file.path(d, "results", "genetics", "proxy_blups")))
    return(normalizePath(d, winslash = "/"))
  stop("Cannot locate the project folder (needs code/ and results/genetics/proxy_blups). Set RS_ROOT.")
}
ROOT  <- find_root()
QBASE <- file.path(ROOT, "results", "genetics", "gwas")
OUTD  <- file.path(ROOT, "results", "genetics", "ensemble_gwas"); dir.create(file.path(OUTD, "per_marker"), recursive = TRUE, showWarnings = FALSE)

TRAITS    <- strsplit(Sys.getenv("RS_TRAITS", "peak_lai"), ",")[[1]]
PLATFORMS <- c("UAV", "SATELLITE")
SCOPES    <- c("SF", "EF", "combined")
SOURCES   <- c("EN", "obs")
GMJAG1    <- "SNP1293"
GMJAG1_GENE_BP_A2 <- 35828042L      # Glyma.20G116200, Wm82.a2
FDR_ALPHA <- 0.05
cat(sprintf("ROOT = %s\nTraits: %s\n\n", ROOT, paste(TRAITS, collapse = ", ")))

# ---- genotype (MAF >= 0.05 -> GWAS panel) -----------------------------------
g <- read.csv(file.path(QBASE, "ld_analysis", "numeric_genotype.csv"), check.names = FALSE)
meta_cols <- c("SNP_ID", "Chr", "bp", "Allele_1", "Allele_2", "MAF", "het_rate")
ind  <- setdiff(colnames(g), meta_cols)
keep <- which(g$MAF >= 0.05)
G  <- t(as.matrix(g[keep, ind])); colnames(G) <- g$SNP_ID[keep]
mk <- data.frame(marker = g$SNP_ID[keep], chr = g$Chr[keep], pos_bp = g$bp[keep], maf = g$MAF[keep],
                 stringsAsFactors = FALSE)
mk$pos_bp_display <- ifelse(mk$marker == GMJAG1, GMJAG1_GENE_BP_A2, mk$pos_bp)
cat(sprintf("Genotype panel: %d markers (MAF>=0.05) x %d individuals\n", ncol(G), nrow(G)))

# ---- LD blocks -> locus ids ---------------------------------------------------
ldb <- read.csv(file.path(ROOT, "results", "genetics", "gwas", "ld_analysis", "ld_blocks_standard.csv"))
blk <- setNames(ldb$block_id, ldb$snp); isrep <- setNames(ldb$is_rep, ldb$snp)
locus_id <- function(s) { b <- blk[s]; ifelse(is.na(b), paste0("single_", s), paste0("blk", b)) }
mk$locus <- locus_id(mk$marker); mk$locus_rep <- ifelse(is.na(isrep[mk$marker]), 1L, as.integer(isrep[mk$marker]))


# ---- GWAS engine ---------------------------------------------------------------
gwas_wald <- function(y, K) {
  ids <- Reduce(intersect, list(names(y), rownames(K), rownames(G)))
  if (length(ids) < 30) return(NULL)
  y <- y[ids]; KK <- K[ids, ids]; Gi <- G[ids, , drop = FALSE]
  res <- mk; res$n <- NA_integer_; res$beta <- NA_real_; res$se <- NA_real_; res$pvalue <- NA_real_; res$rsq <- NA_real_
  for (i in seq_len(ncol(Gi))) {
    x <- Gi[, i]; ok <- !is.na(x) & x %in% c(0, 1, 2)
    if (sum(ok) < 30 || length(unique(x[ok])) < 2) next
    yy <- y[ok]; xx <- x[ok]; Kk <- KK[ok, ok, drop = FALSE]; X <- cbind(1, xx)
    ms <- tryCatch(mixed.solve(y = yy, X = X, K = Kk, method = "REML"), error = function(e) NULL)
    if (is.null(ms) || length(ms$beta) < 2) next
    V  <- Kk * ms$Vu + diag(length(yy)) * ms$Ve
    Vi <- tryCatch(chol2inv(chol(V)), error = function(e)
            tryCatch(solve(V + diag(1e-6, nrow(V))), error = function(e2) NULL))
    if (is.null(Vi)) next
    b  <- as.numeric(ms$beta[2]); se <- sqrt(solve(crossprod(X, Vi %*% X))[2, 2])
    res$n[i] <- sum(ok); res$beta[i] <- b; res$se[i] <- se; res$pvalue[i] <- 2 * pnorm(-abs(b / se))
    vy <- var(yy); res$rsq[i] <- if (vy > .Machine$double.eps) min(b^2 * var(xx) / vy, 1) else NA_real_
  }
  res$minuslog10p <- -log10(res$pvalue)
  res$LOD    <- qchisq(res$pvalue, 1, lower.tail = FALSE) / (2 * log(10))
  res$p_bonf <- p.adjust(res$pvalue, "bonferroni"); res$p_fdr <- p.adjust(res$pvalue, "fdr")
  res$sig_bonf <- res$p_bonf < 0.05; res$sig_05 <- res$pvalue < 0.05; res$sig_fdr <- res$p_fdr < FDR_ALPHA
  vp <- res$pvalue[is.finite(res$pvalue) & res$pvalue > 0 & res$pvalue < 1]
  lambda <- if (length(vp) > 10) median(qchisq(vp, 1, lower.tail = FALSE)) / qchisq(0.5, 1) else NA_real_
  list(table = res, lambda = lambda, n_ind = length(ids))
}
scope_ds <- function(sc, pl) paste0(c(combined = "QTL_BOTH_", SF = "QTL_SF_", EF = "QTL_EF_")[[sc]], pl)

# ---- run all cells ---------------------------------------------------------------
all_tab <- list(); summ <- list(); fdr_rows <- list(); res_store <- list()
for (tr in TRAITS) for (pl in PLATFORMS) {
  B <- read.csv(file.path(ROOT, "results", "genetics", "proxy_blups", sprintf("blups_%s_%s.csv", pl, tr)))
  for (sc in SCOPES) {
    K <- readRDS(file.path(QBASE, scope_ds(sc, pl), "Kinship", "kinship_matrix.rds"))
    for (src in SOURCES) {
      y <- setNames(B[[paste0(src, "_", sc)]], B$BC3_ID); y <- y[is.finite(y)]
      gw <- gwas_wald(y, K)
      if (is.null(gw)) { cat(sprintf("  SKIP %s %s %s %s (n<30)\n", tr, pl, sc, src)); next }
      t <- gw$table; t$trait <- tr; t$platform <- pl; t$scope <- sc; t$source <- src
      key <- paste(src, pl, sc, tr, sep = "_"); res_store[[key]] <- t
      write.csv(t[, c("marker","chr","pos_bp","pos_bp_display","locus","locus_rep","n","pvalue","beta","se","rsq","maf",
                      "minuslog10p","LOD","p_bonf","p_fdr","sig_bonf","sig_05","sig_fdr")],
                file.path(OUTD, "per_marker", sprintf("gwas_%s.csv", key)), row.names = FALSE)
      all_tab[[key]] <- t
      f <- t[which(t$sig_fdr), ]; f <- f[order(f$pvalue), ]
      ln <- t[t$marker == GMJAG1, ]
      ln_rank <- rank(t$pvalue, na.last = "keep")[t$marker == GMJAG1]
      summ[[key]] <- data.frame(trait = tr, platform = pl, scope = sc, source = src,
        n_ind = gw$n_ind, n_tested = sum(is.finite(t$pvalue)), lambda = round(gw$lambda, 3),
        n_sig05 = sum(t$sig_05, na.rm = TRUE), n_fdr = nrow(f), n_bonf = sum(t$sig_bonf, na.rm = TRUE),
        n_fdr_loci = length(unique(f$locus)),
        fdr_p_threshold = if (nrow(f)) signif(max(f$pvalue), 3) else NA,
        bonf_p_threshold = signif(0.05 / sum(is.finite(t$pvalue)), 3),
        top_marker = t$marker[which.min(t$pvalue)], top_p = signif(min(t$pvalue, na.rm = TRUE), 3),
        GmJAG1_p = signif(ln$pvalue, 3), GmJAG1_beta = round(ln$beta, 4), GmJAG1_se = round(ln$se, 4),
        GmJAG1_rsq = round(ln$rsq, 3), GmJAG1_rank = ln_rank,
        GmJAG1_fdr = isTRUE(ln$sig_fdr), GmJAG1_bonf = isTRUE(ln$sig_bonf),
        fdr_markers = paste(f$marker, collapse = ";"), fdr_loci = paste(unique(f$locus), collapse = ";"),
        stringsAsFactors = FALSE)
      if (nrow(f)) fdr_rows[[key]] <- data.frame(trait = tr, platform = pl, scope = sc, source = src,
        f[, c("marker","chr","pos_bp","pos_bp_display","locus","locus_rep","beta","se","pvalue","p_fdr","rsq","maf","sig_bonf")],
        is_GmJAG1 = f$marker == GMJAG1, stringsAsFactors = FALSE)
      cat(sprintf("  %-8s %-9s %-8s %-3s n=%3d lambda=%.2f FDR=%2d (loci %d) Bonf=%2d | GmJAG1 p=%.1e beta=%+.3f rsq=%.2f rank=%d\n",
                  tr, pl, sc, src, gw$n_ind, gw$lambda, nrow(f), length(unique(f$locus)),
                  sum(t$sig_bonf, na.rm = TRUE), ln$pvalue, ln$beta, ln$rsq, ln_rank))
    }
  }
}
ALL  <- do.call(rbind, all_tab);  write.csv(ALL,  file.path(OUTD, "ensemble_gwas_all_markers.csv"), row.names = FALSE)
SUMM <- do.call(rbind, summ);     write.csv(SUMM, file.path(OUTD, "ensemble_gwas_summary.csv"),     row.names = FALSE)
FDRL <- if (length(fdr_rows)) do.call(rbind, fdr_rows) else data.frame()
write.csv(FDRL, file.path(OUTD, "ensemble_fdr_loci.csv"), row.names = FALSE)



writeLines(capture.output(sessionInfo()), file.path(OUTD, "sessionInfo.txt"))
cat("\n=== SUMMARY ===\n"); print(SUMM[, c("trait","platform","scope","source","n_ind","lambda","n_fdr","n_fdr_loci","n_bonf","GmJAG1_p","GmJAG1_beta","GmJAG1_rsq","GmJAG1_rank","fdr_markers")], row.names = FALSE)
cat(sprintf("\nSaved -> %s\n", OUTD))
