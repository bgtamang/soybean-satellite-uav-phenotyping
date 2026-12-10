###############################################################################
# 08_repeatability.R -- plot-level repeatability of the two targets
#
# QUESTION  How much of the plot-to-plot variation in peak LAI and yield is repeatable across plots of the same line
#           at each site?
#
# METHOD    One row per plot from the harmonized tables (targets are plot values, identical across platforms).
#           Spacing is a fixed design effect (two row spacings, allocated by pass), so it is removed first:
#             y_adj = y - mean(y | spacing)         [within site]
#           Repeatability among lines with >= 2 plots:
#             (i)  ANOVA / method-of-moments ICC with unbalanced n0 (base R)
#             (ii) REML variance components, y ~ spacing + (1|line), lme4 (if installed)
#           95% CI for (i) by bootstrap over lines (1000 resamples).
#           Also reported: raw ICC (spacing not removed), and ICC with the replicated check (BC3_ID 'LD11',
#           13 + 11 plots) excluded.
#
# INPUTS (read only)  data/processed/{SF,EF}_UAV_harmonized.csv
# OUTPUTS             results/prediction/repeatability/repeatability.csv, plots_one_row_per_plot.csv
###############################################################################
.code_dir <- local({
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
OUT <- res_dir("repeatability")
set.seed(20260925)
has_lme4 <- requireNamespace("lme4", quietly = TRUE)

## ---- one row per plot -----------------------------------------------------------------------
load_plots <- function(loc) {
  d <- read.csv(file.path(IN_DATA, "processed", paste0(loc, "_UAV_harmonized.csv")), stringsAsFactors = FALSE)
  p <- d[!duplicated(d$Plot_ID), c("Plot_ID", "BC3_ID", "Line", "Spacing", "Leaf_type", "peak_lai", "yield")]
  p$BC3_ID <- as.character(p$BC3_ID); p$Location <- loc
  p
}
plots <- rbind(load_plots("SF"), load_plots("EF"))

## ---- estimators -------------------------------------------------------------------------------
icc_anova <- function(y, g) {                       # one-way random effects, unbalanced (Searle)
  ok <- is.finite(y) & !is.na(g); y <- y[ok]; g <- as.character(g[ok])
  cnt <- table(g); keep <- names(cnt)[cnt >= 2]; y <- y[g %in% keep]; g <- g[g %in% keep]
  k <- length(unique(g)); N <- length(y); if (k < 2) return(c(icc = NA, k = k, N = N))
  gm <- tapply(y, g, mean); gn <- tapply(y, g, length); grand <- mean(y)
  ssb <- sum(gn * (gm - grand)^2); ssw <- sum((y - gm[g])^2)
  msb <- ssb / (k - 1); msw <- ssw / (N - k); n0 <- (N - sum(gn^2) / N) / (k - 1)
  s2g <- max((msb - msw) / n0, 0)
  c(icc = s2g / (s2g + msw), k = k, N = N, var_g = s2g, var_e = msw)
}
icc_boot <- function(y, g, B = 1000) {
  ok <- is.finite(y) & !is.na(g); y <- y[ok]; g <- as.character(g[ok])
  cnt <- table(g); keep <- names(cnt)[cnt >= 2]; y <- y[g %in% keep]; g <- g[g %in% keep]
  ids <- unique(g); idx <- split(seq_along(y), g)
  v <- replicate(B, { s <- sample(ids, replace = TRUE)
    ii <- unlist(lapply(seq_along(s), function(j) idx[[s[j]]])); gg <- rep(seq_along(s), times = lengths(idx[s]))
    icc_anova(y[ii], gg)["icc"] })
  quantile(v, c(0.025, 0.975), na.rm = TRUE)
}
icc_reml <- function(y, g, sp) {
  if (!has_lme4) return(NA_real_)
  ok <- is.finite(y) & !is.na(g); df <- data.frame(y = y[ok], g = factor(g[ok]), sp = factor(sp[ok]))
  cnt <- table(df$g); df <- df[df$g %in% names(cnt)[cnt >= 2], ]; df$g <- droplevels(df$g)
  m <- lme4::lmer(y ~ sp + (1 | g), data = df, REML = TRUE)
  vc <- as.data.frame(lme4::VarCorr(m)); vg <- vc$vcov[vc$grp == "g"]; ve <- vc$vcov[vc$grp == "Residual"]
  vg / (vg + ve)
}

## ---- run ------------------------------------------------------------------------------------------
rows <- list()
for (loc in LOCATIONS) for (tg in TARGETS) {
  p <- plots[plots$Location == loc & is.finite(plots[[tg]]) & !is.na(plots$Spacing), ]
  y <- p[[tg]]; g <- p$BC3_ID; sp <- factor(p$Spacing)
  y_adj <- y - tapply(y, sp, mean)[as.character(sp)]
  raw  <- icc_anova(y, g); adj <- icc_anova(y_adj, g); ci <- icc_boot(y_adj, g)
  nochk <- p$BC3_ID != "LD11"; adj_nochk <- icc_anova(y_adj[nochk], g[nochk])
  reml <- icc_reml(y, g, sp)
  # descriptive: spacing means and SDs
  sp_means <- tapply(y, sp, mean)
  rows[[length(rows) + 1]] <- data.frame(
    location = loc, target = tg,
    n_plots = length(y), n_genotypes = length(unique(g)),
    n_genotypes_ge2 = unname(adj["k"]), n_plots_in_ge2 = unname(adj["N"]),
    mean = mean(y), sd = sd(y), cv_pct = 100 * sd(y) / mean(y),
    mean_15in = unname(sp_means["15"]), mean_30in = unname(sp_means["30"]),
    icc_raw = unname(raw["icc"]),
    icc_spacing_adj = unname(adj["icc"]), icc_adj_ci_lo = unname(ci[1]), icc_adj_ci_hi = unname(ci[2]),
    icc_spacing_adj_no_check = unname(adj_nochk["icc"]),
    icc_reml_spacing_fixed = reml,
    var_genotype = unname(adj["var_g"]), var_residual = unname(adj["var_e"]),
    stringsAsFactors = FALSE)
}
R <- do.call(rbind, rows); rownames(R) <- NULL
## yield bu/ac -> kg/ha for the columns in target units (ICC and CV are unit-free)
R <- yield_to_kg_ha(R, c("mean", "sd", "mean_15in", "mean_30in"))
R <- yield_to_kg_ha(R, c("var_genotype", "var_residual"), power = 2)
R$unit <- unname(UNIT_LABEL[R$target])
write.csv(R, file.path(OUT, "repeatability.csv"), row.names = FALSE)
plots_out <- plots; plots_out$yield <- plots_out$yield * BU_AC_TO_KG_HA; names(plots_out)[names(plots_out) == "yield"] <- "yield_kg_ha"
write.csv(plots_out, file.path(OUT, "plots_one_row_per_plot.csv"), row.names = FALSE)

print(R[, c("location","target","n_plots","n_genotypes_ge2","icc_raw","icc_spacing_adj","icc_adj_ci_lo","icc_adj_ci_hi","icc_spacing_adj_no_check","icc_reml_spacing_fixed")], digits = 3, row.names = FALSE)
