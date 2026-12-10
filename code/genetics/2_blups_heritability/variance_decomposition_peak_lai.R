## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
################################################################################
# Variance decomposition of plot-level ground-truth peak LAI
#
# Splits the plot-to-plot spread in measured peak LAI (the plot ranges quoted in
# the Results) into row spacing, genotype and residual plot variation.
#
# Model (per site, NIL plots only, checks excluded), identical in form to the
# within-site BLUP model of single_date_blups.R:
#     peak_lai ~ Spacing + (1 | line)          REML, lme4::lmer (same package as single_date_blups.R)
# Variance among plots attributable to spacing = variance of the fitted fixed
# part across plots; genotype = line variance component; residual = error
# variance (contains field position and plot noise). Shares are of their sum.
# Also reports a sequential (type I) ANOVA and the within-spacing plot ranges.
#
# Caveat (stated in the table legend): spacing was allocated by pass, so the
# spacing component also absorbs any field gradient aligned with passes.
#
# Input : data/metadata/Soybean_LAI_Yield.csv (trait table, adjusted with the check plots)
# Output: results/genetics/phenomics/variance_decomposition_peak_lai.csv
# Run   : Rscript <this file>
################################################################################
suppressPackageStartupMessages(library(lme4))
ROOT <- .rs_root
d <- read.csv(file.path(ROOT, "data", "metadata", "Soybean_LAI_Yield.csv"))
d <- d[d$Line == "BC3" & is.finite(d$peak_lai), ]
d$BC3_ID <- factor(d$BC3_ID)
d$Spacing_cm <- factor(ifelse(d$Spacing == 15, "38", "76"), levels = c("76", "38"))  # 15 in = 38 cm, 30 in = 76 cm

out <- list()
for (loc in c("SF", "EF")) {
  g <- droplevels(d[d$Location == loc, ])
  m <- lmer(peak_lai ~ Spacing_cm + (1 | BC3_ID), data = g, REML = TRUE)
  vc <- as.data.frame(VarCorr(m)); v_g <- vc$vcov[vc$grp == "BC3_ID"]; v_e <- vc$vcov[vc$grp == "Residual"]
  v_s <- var(predict(m, re.form = NA))
  tot <- v_s + v_g + v_e
  a  <- anova(lm(peak_lai ~ Spacing_cm + BC3_ID, data = g)); ss <- a[["Sum Sq"]]; names(ss) <- rownames(a)
  rng <- function(v) c(min = min(v), max = max(v), fold = max(v) / min(v), sd = sd(v), mean = mean(v))
  r38 <- rng(g$peak_lai[g$Spacing_cm == "38"]); r76 <- rng(g$peak_lai[g$Spacing_cm == "76"]); rall <- rng(g$peak_lai)
  out[[loc]] <- data.frame(
    Site = loc, n_plots = nrow(g), n_lines = nlevels(g$BC3_ID),
    plot_min = rall["min"], plot_max = rall["max"], plot_fold = rall["fold"], plot_sd = rall["sd"], plot_var = var(g$peak_lai),
    n_plots_38cm = sum(g$Spacing_cm == "38"), mean_38cm = r38["mean"], min_38cm = r38["min"], max_38cm = r38["max"], fold_38cm = r38["fold"],
    n_plots_76cm = sum(g$Spacing_cm == "76"), mean_76cm = r76["mean"], min_76cm = r76["min"], max_76cm = r76["max"], fold_76cm = r76["fold"],
    spacing_effect_38_minus_76 = unname(fixef(m)[2]), spacing_effect_se = sqrt(as.matrix(vcov(m))[2, 2]),
    var_spacing = v_s, var_genotype = v_g, var_residual = v_e, var_total_model = tot,
    pct_spacing = 100 * v_s / tot, pct_genotype = 100 * v_g / tot, pct_residual = 100 * v_e / tot,
    sd_genotype = sqrt(v_g), sd_residual = sqrt(v_e),
    typeI_pct_spacing = 100 * ss["Spacing_cm"] / sum(ss), typeI_pct_line = 100 * ss["BC3_ID"] / sum(ss), typeI_pct_residual = 100 * ss["Residuals"] / sum(ss),
    row.names = NULL)
}
res <- do.call(rbind, out)
dir.create(file.path(ROOT, "results", "genetics", "phenomics"), showWarnings = FALSE, recursive = TRUE)
write.csv(res, file.path(ROOT, "results", "genetics", "phenomics", "variance_decomposition_peak_lai.csv"), row.names = FALSE)
print(t(round(res[, -1], 3)))
cat("\nsaved results/genetics/phenomics/variance_decomposition_peak_lai.csv\n")
