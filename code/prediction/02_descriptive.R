###############################################################################
# 02_descriptive.R -- descriptive numbers (trait variation, imagery, spectral agreement)
#
# METHOD    (1) Trait distribution over the modeled plots (01_plot_accounting.R modeled_plot_ids.csv), per site x target:
#               n, mean, SD, CV, min, quartiles, max; yield converted from bu ac-1 to kg ha-1.
#           (2) Pixels per plot and outlier removal from the extraction outlier statistics (one file per acquisition;
#               n_original = pixels inside the polygon, n_kept = after the |z| > 3 mask), modeled plots only.
#           (3) Cross-platform agreement summarized from the Figure 2 source tables (mean R2 over the aligned
#               UAV-satellite date pairs per band / index; per-date Pearson r per site).
#
# INPUTS (read only)  data/processed/{SF,EF}_UAV_harmonized.csv; outputs/extraction/{SF,EF}/{UAV,Satellite}/outlier_stats_*.csv;
#                     the summary tables in figures/prediction/Figure2/sources/ (Combined_R2_summary_statistics.csv,
#                     all_correlations_summary.csv, all_index_correlations_summary.csv); results/prediction/plot_accounting/modeled_plot_ids.csv
# OUTPUTS  results/prediction/descriptive/  trait_summary.csv, imagery_pixels_qc.csv, cross_platform_agreement.csv,
#          cross_platform_per_date_range.csv
###############################################################################
.code_dir <- local({
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
OUT <- res_dir("descriptive")
FIG2 <- file.path(ROOT, "figures", "prediction", "Figure2", "sources")                # the summary tables of Figure 2

## ---- (1) trait distribution over the modeled plots ---------------------------------------------------------------
plots <- do.call(rbind, lapply(LOCATIONS, function(loc) {
  d <- read.csv(file.path(IN_DATA, "processed", paste0(loc, "_UAV_harmonized.csv")), stringsAsFactors = FALSE)
  p <- d[!duplicated(d$Plot_ID), c("Plot_ID", "Ortho_ID", "Spacing", "Leaf_type", "peak_lai", "yield")]; p$Location <- loc; p
}))
mod_ids <- read.csv(file.path(res_dir("plot_accounting"), "modeled_plot_ids.csv"), stringsAsFactors = FALSE)
trait <- do.call(rbind, lapply(LOCATIONS, function(loc) do.call(rbind, lapply(TARGETS, function(tg) {
  ids <- mod_ids$Plot_ID[mod_ids$dataset == paste0(loc, "_UAV") & mod_ids$target == tg]
  y <- plots[[tg]][match(ids, plots$Plot_ID)]; stopifnot(all(is.finite(y)))
  if (tg == "yield") y <- y * BU_AC_TO_KG_HA
  q <- quantile(y, c(0.25, 0.5, 0.75))
  data.frame(location = loc, target = tg, unit = unname(UNIT_LABEL[tg]), n = length(y), mean = mean(y), sd = sd(y), cv_pct = 100 * sd(y) / mean(y),
             min = min(y), q25 = q[[1]], median = q[[2]], q75 = q[[3]], max = max(y), stringsAsFactors = FALSE)
}))))
write.csv(trait, file.path(OUT, "trait_summary.csv"), row.names = FALSE)

## ---- (2) pixels per plot and QC removal ------------------------------------------------------------------------------
img <- do.call(rbind, lapply(LOCATIONS, function(loc) do.call(rbind, lapply(c("UAV", "Satellite"), function(pl) {
  fs <- list.files(file.path(IN_OUTPUTS, "extraction", loc, pl), pattern = "^outlier_stats_.*\\.csv$", full.names = TRUE)
  ## the modeled plots only
  pk <- plots[plots$Location == loc & plots$Plot_ID %in% mod_ids$Plot_ID, ]; keep <- pk$Ortho_ID
  s <- do.call(rbind, lapply(fs, function(f) { o <- read.csv(f, stringsAsFactors = FALSE); o <- o[o$plot_id %in% keep, ]; o$file <- basename(f); o }))
  s$spacing <- pk$Spacing[match(s$plot_id, pk$Ortho_ID)]
  ## per acquisition, median pixels of a 76-cm (5.4 m2) and a 38-cm (2.7 m2) plot; then the median over acquisitions.
  ## (Pooled mean +/- SD mixes the two plot sizes and, at SF, one low-altitude UAV flight, so it is multimodal.)
  m76 <- median(tapply(s$n_original[s$spacing == 30], s$file[s$spacing == 30], median))
  m38 <- median(tapply(s$n_original[s$spacing == 15], s$file[s$spacing == 15], median))
  data.frame(location = loc, platform = toupper(pl), n_acquisitions = length(fs), n_plot_acquisitions = nrow(s),
             px_76cm_plot = m76, px_38cm_plot = m38,
             px_per_plot_mean = mean(s$n_original), px_per_plot_sd = sd(s$n_original), px_per_plot_median = median(s$n_original),
             pct_pixels_removed = 100 * sum(s$n_original - s$n_kept) / sum(s$n_original),
             pct_removed_per_acquisition_min = min(tapply(100 * (s$n_original - s$n_kept), s$file, sum) / tapply(s$n_original, s$file, sum)),
             pct_removed_per_acquisition_max = max(tapply(100 * (s$n_original - s$n_kept), s$file, sum) / tapply(s$n_original, s$file, sum)),
             stringsAsFactors = FALSE)
}))))
write.csv(img, file.path(OUT, "imagery_pixels_qc.csv"), row.names = FALSE)

## ---- (3) cross-platform agreement (Figure 2 source tables) --------------------------------------------------------
agr <- read.csv(file.path(FIG2, "Combined_R2_summary_statistics.csv"), stringsAsFactors = FALSE)
agr <- agr[order(-agr$mean_R2), ]; agr$rank <- seq_len(nrow(agr))
write.csv(agr, file.path(OUT, "cross_platform_agreement.csv"), row.names = FALSE)
bands <- read.csv(file.path(FIG2, "all_correlations_summary.csv"), stringsAsFactors = FALSE); names(bands)[names(bands) == "Band"] <- "Variable"
vis   <- read.csv(file.path(FIG2, "all_index_correlations_summary.csv"), stringsAsFactors = FALSE); names(vis)[names(vis) == "Index"] <- "Variable"
pd <- rbind(cbind(type = "band", bands[, c("Location", "Variable", "DAP", "N_obs", "Correlation", "Mean_DAP_diff")]),
            cbind(type = "index", vis[, c("Location", "Variable", "DAP", "N_obs", "Correlation", "Mean_DAP_diff")]))
pdr <- do.call(rbind, lapply(split(pd, list(pd$Location, pd$Variable), drop = TRUE), function(s)
  data.frame(type = s$type[1], location = s$Location[1], variable = s$Variable[1], n_date_pairs = nrow(s), n_plots = max(s$N_obs),
             r_min = min(s$Correlation), r_max = max(s$Correlation), max_days_apart = max(s$Mean_DAP_diff), stringsAsFactors = FALSE)))
pdr <- pdr[order(pdr$type, pdr$variable, pdr$location), ]; rownames(pdr) <- NULL
write.csv(pdr, file.path(OUT, "cross_platform_per_date_range.csv"), row.names = FALSE)
print(trait[, c("location","target","n","mean","sd","min","max")], digits = 4, row.names = FALSE)
print(img, digits = 4, row.names = FALSE)
