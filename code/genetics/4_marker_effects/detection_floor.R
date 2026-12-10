## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# detection_floor.R -- smallest marker r2 (share of BLUP variance) at which a per-marker Wald test
# reaches a given P value: r2 = z^2 / (z^2 + n - 2), z = two-sided normal quantile of P,
# n = lines in the ground-truth scan (n_ind in ensemble_gwas_summary.csv).
# Gives the detection floor reported in the Discussion of the genetics paper (about 7% at SoyFACE and 12% at
# the Energy Farm, Bonferroni).
# Input : results/genetics/ensemble_gwas/ensemble_gwas_summary.csv   (from code/genetics/3_gwas/ensemble_gwas.R)
# Output: results/genetics/ensemble_gwas/detection_floor.csv
# =============================================================================
ROOT <- .rs_root
OUTD <- file.path(ROOT, "results", "genetics", "ensemble_gwas")
s <- read.csv(file.path(OUTD, "ensemble_gwas_summary.csv"), stringsAsFactors = FALSE)
s <- s[s$trait == "peak_lai" & s$source == "obs", ]
n_tested <- unique(s$n_tested); stopifnot(length(n_tested) == 1)

scopes <- c(SF = "SF", EF = "EF", joint = "combined")      # output label = scan scope
crit <- data.frame(criterion = c(sprintf("Bonferroni 0.05/%d", n_tested), "P = 1e-3", "P = 0.05"),
                   p = c(0.05 / n_tested, 1e-3, 0.05), stringsAsFactors = FALSE)
rows <- list()
for (lab in names(scopes)) {
  n <- unique(s$n_ind[s$scope == scopes[[lab]]]); stopifnot(length(n) == 1)   # same lines on both platforms
  z <- qnorm(1 - crit$p / 2)
  r2 <- z^2 / (z^2 + n - 2)
  rows[[lab]] <- data.frame(scope = lab, n_lines = n, criterion = crit$criterion, p = crit$p,
                            z = round(z, 3), min_marker_r2 = round(r2, 4), min_marker_pct = round(100 * r2, 1))
}
out <- do.call(rbind, rows)
write.csv(out, file.path(OUTD, "detection_floor.csv"), row.names = FALSE)
print(out, row.names = FALSE)
