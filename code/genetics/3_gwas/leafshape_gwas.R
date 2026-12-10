## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# leafshape_gwas.R -- association scan of the scored leaflet shape (leaflet length:width ratio) on the 166-marker panel
#
# Phenotype = across-environment line BLUP of the leaflet length:width ratio (data/metadata/leaflet_ratio_blups.csv;
# test lines only, checks excluded). GWAS engine, marker panel (166 SNPs, MAF >= 0.05), kinship (QTL_BOTH_UAV realized
# kinship, 189 genotyped lines) and thresholds are identical to code/genetics/3_gwas/ensemble_gwas.R. The table is the one
# drawn in fig. S4.
#
# Inputs: data/metadata/leaflet_ratio_blups.csv
#         results/genetics/gwas/ld_analysis/numeric_genotype.csv           (ld_analysis.R)
#         results/genetics/gwas/QTL_BOTH_UAV/Kinship/kinship_matrix.rds    (single_date_scans.R BOTH UAV)
# Output: results/genetics/ensemble_gwas/leafshape_gwas_166.csv   one row per marker: n, beta, SE, P, marginal r2,
#         -log10 P, Bonferroni and FDR P values and calls; n_ind, lambda and the Cullis H2 of the phenotype on every row
# Run   : Rscript code/genetics/3_gwas/leafshape_gwas.R
# =============================================================================
suppressPackageStartupMessages(library(rrBLUP))
ROOT <- .rs_root
QBASE <- file.path(ROOT, "results", "genetics", "gwas")
OUTD  <- file.path(ROOT, "results", "genetics", "ensemble_gwas"); dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
## SNP1293 = GmJAG1 (Ln): pos_bp is kept as recorded; pos_bp_display carries the gene's position (Wm82.a2), as in ensemble_gwas.R
GMJAG1 <- "SNP1293"; GMJAG1_GENE_BP_A2 <- 35828042L

## ---- phenotype ----
b <- read.csv(file.path(ROOT, "data", "metadata", "leaflet_ratio_blups.csv"), stringsAsFactors = FALSE)
b <- b[b$type == "test" & grepl("^BC3_[0-9]+$", b$Gen), ]
y <- setNames(b$BLUP, b$Gen); H2 <- unique(round(b$H2_Cullis, 3)); cat("leaf-ratio BLUPs:", length(y), "test lines; Cullis H2 =", H2, "\n")

## ---- genotype + kinship (as ensemble_gwas.R) ----
g <- read.csv(file.path(QBASE, "ld_analysis", "numeric_genotype.csv"), check.names = FALSE)
meta_cols <- c("SNP_ID", "Chr", "bp", "Allele_1", "Allele_2", "MAF", "het_rate"); ind <- setdiff(colnames(g), meta_cols)
keep <- which(g$MAF >= 0.05); G <- t(as.matrix(g[keep, ind])); colnames(G) <- g$SNP_ID[keep]
mk <- data.frame(marker = g$SNP_ID[keep], chr = g$Chr[keep], pos_bp = g$bp[keep], maf = g$MAF[keep], stringsAsFactors = FALSE)
mk$pos_bp_display <- ifelse(mk$marker == GMJAG1, GMJAG1_GENE_BP_A2, mk$pos_bp)
stopifnot(nrow(mk) == 166)
K <- readRDS(file.path(QBASE, "QTL_BOTH_UAV", "Kinship", "kinship_matrix.rds"))

## ---- per-marker mixed model: rrBLUP REML with X = [1, dosage]; Wald z = beta / SE, V = K Vu + I Ve ----
gwas_wald <- function(y, K) {
  ids <- Reduce(intersect, list(names(y), rownames(K), rownames(G)))
  y <- y[ids]; KK <- K[ids, ids]; Gi <- G[ids, , drop = FALSE]
  res <- mk; res$n <- NA_integer_; res$beta <- NA_real_; res$se <- NA_real_; res$pvalue <- NA_real_; res$rsq <- NA_real_
  for (i in seq_len(ncol(Gi))) {
    x <- Gi[, i]; ok <- !is.na(x) & x %in% c(0, 1, 2)
    if (sum(ok) < 30 || length(unique(x[ok])) < 2) next
    yy <- y[ok]; xx <- x[ok]; Kk <- KK[ok, ok, drop = FALSE]; X <- cbind(1, xx)
    ms <- tryCatch(mixed.solve(y = yy, X = X, K = Kk, method = "REML"), error = function(e) NULL)
    if (is.null(ms) || length(ms$beta) < 2) next
    V <- Kk * ms$Vu + diag(length(yy)) * ms$Ve
    Vi <- tryCatch(chol2inv(chol(V)), error = function(e) tryCatch(solve(V + diag(1e-6, nrow(V))), error = function(e2) NULL))
    if (is.null(Vi)) next
    bb <- as.numeric(ms$beta[2]); se <- sqrt(solve(crossprod(X, Vi %*% X))[2, 2])
    res$n[i] <- sum(ok); res$beta[i] <- bb; res$se[i] <- se; res$pvalue[i] <- 2 * pnorm(-abs(bb / se))
    vy <- var(yy); res$rsq[i] <- if (vy > .Machine$double.eps) min(bb^2 * var(xx) / vy, 1) else NA_real_
  }
  res$minuslog10p <- -log10(res$pvalue); res$p_bonf <- p.adjust(res$pvalue, "bonferroni"); res$p_fdr <- p.adjust(res$pvalue, "fdr")
  res$sig_bonf <- res$p_bonf < 0.05; res$sig_fdr <- res$p_fdr < 0.05
  vp <- res$pvalue[is.finite(res$pvalue) & res$pvalue > 0 & res$pvalue < 1]
  list(table = res, lambda = median(qchisq(vp, 1, lower.tail = FALSE)) / qchisq(0.5, 1), n_ind = length(ids))
}
r <- gwas_wald(y, K); t <- r$table
cat(sprintf("n = %d lines, lambda = %.2f, FDR markers: %s\n", r$n_ind, r$lambda, paste(t$marker[t$sig_fdr], collapse = ", ")))
gj <- t[t$marker == GMJAG1, ]; cat(sprintf("SNP1293: P = %.2e, beta = %.3f, r2 = %.3f, rank %d\n", gj$pvalue, gj$beta, gj$rsq, rank(t$pvalue)[t$marker == GMJAG1]))
t$n_ind <- r$n_ind; t$lambda <- r$lambda; t$H2_cullis_pheno <- H2
write.csv(t, file.path(OUTD, "leafshape_gwas_166.csv"), row.names = FALSE)
