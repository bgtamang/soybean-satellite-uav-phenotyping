###############################################################################
# 07_covariates.R -- what the imagery adds beyond row spacing and leaf type
#
# QUESTION  Two design covariates known at planting (row spacing 38/76 cm; broad/narrow leaf type) explain much of
#           the plot-level variation in both targets. How much of the imagery models' R2 is beyond them?
#
# METHOD    Per cell (site x platform x target) and per model (4 base learners + stack):
#             pred_i = mean out-of-sample test prediction for plot i over the repetitions in which plot i was in
#                      the test set (outputs/growth_stage_means; whole-season features: outputs/whole_season).
#             R2_cov        = R2 of lm(y ~ spacing + leaf)                       (in-sample, 3 df)
#             R2_img        = 1 - SSres/SStot of pred_i                          (out-of-sample)
#             R2_cov_img    = R2 of lm(y ~ spacing + leaf + pred_i)              (in-sample)
#             increment     = R2_cov_img - R2_cov     (imagery beyond covariates)
#             partial_r2    = R2 of pred_i for the covariate residuals of y
#             within-spacing: R2 and cor2 of pred_i vs y inside each spacing level
#           Yardstick (Figure 3C-D): lm(y ~ spacing + leaf) refitted in every repetition on the plots outside that
#             repetition's test set and scored on the same test plots, so its mean test R2 compares directly with the
#             stack's repetition-mean test R2.
#
# INPUTS (read only)  outputs/growth_stage_means/*_predictions.csv, outputs/whole_season/*_predictions.csv,
#                     data/processed/{SF,EF}_UAV_harmonized.csv; results/prediction/plot_accounting/modeled_plot_ids.csv,
#                     results/prediction/stacking/stack_vs_fixed_summary_<run>.csv (consistency check)
# OUTPUTS  results/prediction/covariates/  plot_level_predictions_<run>.csv, covariate_increment_<run>.csv,
#          within_spacing_<run>.csv, covariate_only_baseline.csv, covariate_test_partitions_{per_rep,summary}.csv
#          (yield means and plot values in kg ha-1; R2 unit-free)
###############################################################################
.code_dir <- local({
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
OUT <- res_dir("covariates")
MODELS <- c(BASE_LEARNERS, STACK_NAME)

## ---- plots with covariates ------------------------------------------------------------------------------
plots <- do.call(rbind, lapply(LOCATIONS, function(loc) {
  d <- read.csv(file.path(IN_DATA, "processed", paste0(loc, "_UAV_harmonized.csv")), stringsAsFactors = FALSE)
  p <- d[!duplicated(d$Plot_ID), c("Plot_ID", "BC3_ID", "Spacing", "Leaf_type", "peak_lai", "yield")]
  p$Location <- loc; p
}))
plots$Spacing <- factor(plots$Spacing); plots$Leaf_type <- factor(plots$Leaf_type)

## ---- covariate-only baseline (independent of any model) ---------------------------------------------------
cov_base <- do.call(rbind, lapply(LOCATIONS, function(loc) do.call(rbind, lapply(TARGETS, function(tg) {
  p <- plots[plots$Location == loc & is.finite(plots[[tg]]) & !is.na(plots$Spacing) & !is.na(plots$Leaf_type), ]
  y <- p[[tg]]
  r2 <- function(f) summary(lm(f, data = p))$r.squared
  # leave-one-out predictive R2 for the covariate model (cells are large, so LOO ~ in-sample)
  loo <- sapply(seq_len(nrow(p)), function(i) predict(lm(as.formula(paste(tg, "~ Spacing + Leaf_type")), data = p[-i, ]), newdata = p[i, ]))
  data.frame(location = loc, target = tg, n = nrow(p),
             R2_spacing = r2(as.formula(paste(tg, "~ Spacing"))), R2_leaf = r2(as.formula(paste(tg, "~ Leaf_type"))),
             R2_spacing_leaf = r2(as.formula(paste(tg, "~ Spacing + Leaf_type"))),
             R2_spacing_leaf_LOO = r2_fn(y, loo),
             mean_15in = mean(y[p$Spacing == "15"]), mean_30in = mean(y[p$Spacing == "30"]),
             mean_broad = mean(y[p$Leaf_type == "Broad"]), mean_narrow = mean(y[p$Leaf_type == "Narrow"]),
             stringsAsFactors = FALSE)
}))))
cov_base <- yield_to_kg_ha(cov_base, c("mean_15in", "mean_30in", "mean_broad", "mean_narrow"))   # yield bu/ac -> kg/ha
cov_base$mean_unit <- unname(UNIT_LABEL[cov_base$target])
write.csv(cov_base, file.path(OUT, "covariate_only_baseline.csv"), row.names = FALSE)

## ---- per run ----------------------------------------------------------------------------------------------
run_block <- function(run_dir, tag) {
  files <- list.files(run_dir, pattern = "_predictions\\.csv$", full.names = TRUE); stopifnot(length(files) == 12)
  plot_pred <- do.call(rbind, lapply(files, function(f) {
    p <- read.csv(f, stringsAsFactors = FALSE)
    ag <- aggregate(predicted ~ Plot_ID + model + dataset + target, data = p, FUN = mean)
    nr <- aggregate(predicted ~ Plot_ID + model + dataset + target, data = p, FUN = length); names(nr)[5] <- "n_reps_in_test"
    ob <- aggregate(observed ~ Plot_ID + model + dataset + target, data = p, FUN = function(x) x[1])
    m <- merge(merge(ag, nr), ob); m
  }))
  plot_pred$Location <- sub("_.*", "", plot_pred$dataset)
  plot_pred <- merge(plot_pred, plots[, c("Plot_ID", "BC3_ID", "Spacing", "Leaf_type")], by = "Plot_ID")
  pp_out <- yield_to_kg_ha(plot_pred, c("predicted", "observed")); pp_out$unit <- unname(UNIT_LABEL[pp_out$target])
  write.csv(pp_out, file.path(OUT, paste0("plot_level_predictions_", tag, ".csv")), row.names = FALSE)

  cells <- unique(plot_pred[, c("dataset", "target")]); inc <- list(); ws <- list()
  for (i in seq_len(nrow(cells))) for (mo in MODELS) {
    s <- plot_pred[plot_pred$dataset == cells$dataset[i] & plot_pred$target == cells$target[i] & plot_pred$model == mo &
                   !is.na(plot_pred$Spacing) & !is.na(plot_pred$Leaf_type), ]
    if (nrow(s) < 20) next
    y <- s$observed; pr <- s$predicted
    m_cov <- lm(y ~ Spacing + Leaf_type, data = s); m_both <- lm(y ~ Spacing + Leaf_type + pr, data = s)
    r2_cov <- summary(m_cov)$r.squared; r2_both <- summary(m_both)$r.squared
    resid_y <- residuals(m_cov)
    inc[[length(inc) + 1]] <- data.frame(run = tag, dataset = cells$dataset[i], target = cells$target[i], model = mo,
      n_plots_predicted = nrow(s), n_plots_modeled = sum(plots$Location == s$Location[1] & is.finite(plots[[cells$target[i]]])),
      R2_cov = r2_cov, R2_img = r2_fn(y, pr), R2_cov_plus_img = r2_both, increment = r2_both - r2_cov,
      partial_R2_img_given_cov = cor(resid_y, residuals(lm(pr ~ Spacing + Leaf_type, data = s)))^2,
      cor2_img = cor(y, pr)^2, stringsAsFactors = FALSE)
    for (sp in levels(droplevels(s$Spacing))) { w <- s[s$Spacing == sp, ]
      ws[[length(ws) + 1]] <- data.frame(run = tag, dataset = cells$dataset[i], target = cells$target[i], model = mo, spacing_in = sp,
        n = nrow(w), R2_within = r2_fn(w$observed, w$predicted), cor2_within = cor(w$observed, w$predicted)^2,
        rho_within = rho_fn(w$observed, w$predicted), stringsAsFactors = FALSE) }
  }
  inc <- do.call(rbind, inc); ws <- do.call(rbind, ws)
  write.csv(inc, file.path(OUT, paste0("covariate_increment_", tag, ".csv")), row.names = FALSE)
  write.csv(ws, file.path(OUT, paste0("within_spacing_", tag, ".csv")), row.names = FALSE)
  list(inc = inc, ws = ws)
}
C  <- run_block(file.path(IN_OUTPUTS, "growth_stage_means"),   "growth_stage_means")
C1 <- run_block(file.path(IN_OUTPUTS, "whole_season"), "whole_season")

## ---- covariate-only model on the pipeline's own 50 test partitions (yardstick of Figure 3C-D) ----------------------
mod_ids <- read.csv(file.path(res_dir("plot_accounting"), "modeled_plot_ids.csv"), stringsAsFactors = FALSE)
cov_test <- function(run_dir, tag) {
  files <- list.files(run_dir, pattern = "_predictions\\.csv$", full.names = TRUE); stopifnot(length(files) == 12)
  do.call(rbind, lapply(files, function(f) {
    p <- read.csv(f, stringsAsFactors = FALSE); p <- p[p$model == STACK_NAME, ]
    ds <- p$dataset[1]; tg <- p$target[1]
    m <- mod_ids[mod_ids$dataset == ds & mod_ids$target == tg, ]
    m$y <- plots[[tg]][match(m$Plot_ID, plots$Plot_ID)]
    stopifnot(all(p$Plot_ID %in% m$Plot_ID), all(is.finite(m$y)), !anyNA(m$Spacing), !anyNA(m$Leaf_type))
    stopifnot(max(abs(p$observed - m$y[match(p$Plot_ID, m$Plot_ID)])) < 1e-6)       # same target values as the pipeline
    m$Spacing <- factor(m$Spacing); m$Leaf_type <- factor(m$Leaf_type)
    do.call(rbind, lapply(sort(unique(p$rep)), function(r) {
      pr <- p[p$rep == r, ]; te <- m$Plot_ID %in% pr$Plot_ID
      fit <- lm(y ~ Spacing + Leaf_type, data = m[!te, ])
      yhat <- predict(fit, newdata = m[te, ])
      data.frame(run = tag, dataset = ds, target = tg, rep = r, n_fit = sum(!te), n_test = sum(te),
                 R2_cov_test = r2_fn(m$y[te], yhat), R2_stack_test = r2_fn(pr$observed, pr$predicted),
                 test_set = paste(sort(pr$Plot_ID), collapse = "|"), stringsAsFactors = FALSE)
    }))
  }))
}
CT <- rbind(cov_test(file.path(IN_OUTPUTS, "growth_stage_means"), "growth_stage_means"), cov_test(file.path(IN_OUTPUTS, "whole_season"), "whole_season"))
## the two runs share partitions (see 05_growth_windows.R), so the covariate R2 must be identical between them
k3 <- CT[CT$run == "growth_stage_means", ]; k31 <- CT[CT$run == "whole_season", ]
key <- function(d) paste(d$dataset, d$target, d$rep); stopifnot(identical(sort(key(k3)), sort(key(k31))))
stopifnot(identical(k3$test_set[order(key(k3))], k31$test_set[order(key(k31))]))
## are the partitions also shared across platforms within a site x target? (UAV and satellite: yes; combined: own partitions)
CT$site <- sub("_.*", "", CT$dataset)
k3us <- k3[!grepl("COMBINED", k3$dataset), ]
same_uav_sat <- all(sapply(split(k3us, list(sub("_.*", "", k3us$dataset), k3us$target, k3us$rep), drop = TRUE), function(s) length(unique(s$test_set)) == 1))
same_across_platforms <- all(sapply(split(k3, list(sub("_.*", "", k3$dataset), k3$target, k3$rep), drop = TRUE), function(s) length(unique(s$test_set)) == 1))
CTsum <- do.call(rbind, lapply(split(CT, list(CT$run, CT$dataset, CT$target), drop = TRUE), function(s) {
  d <- paired_ci(s$R2_stack_test - s$R2_cov_test)
  data.frame(run = s$run[1], dataset = s$dataset[1], target = s$target[1], n_reps = nrow(s),
             n_fit_median = median(s$n_fit), n_test_median = median(s$n_test),
             R2_cov_test = mean(s$R2_cov_test), R2_cov_test_sd = sd(s$R2_cov_test), R2_stack_test = mean(s$R2_stack_test),
             diff_stack_minus_cov = unname(d["mean"]), ci_lo = unname(d["lo"]), ci_hi = unname(d["hi"]), win_rate = unname(d["win"]),
             stringsAsFactors = FALSE) }))
CTsum <- CTsum[order(CTsum$run, CTsum$target, match(CTsum$dataset, unique(CELLS$dataset))), ]; rownames(CTsum) <- NULL
## consistency check: the stack's repetition-mean test R2 equals that of 06_stacking.R
for (tg_run in c("growth_stage_means", "whole_season")) {
  Asum <- read.csv(file.path(res_dir("stacking"), paste0("stack_vs_fixed_summary_", tg_run, ".csv")), stringsAsFactors = FALSE)
  s <- CTsum[CTsum$run == tg_run, ]; a <- Asum$R2_stack[match(paste(s$dataset, s$target), paste(Asum$dataset, Asum$target))]
  stopifnot(max(abs(a - s$R2_stack_test)) < 1e-9)
}
write.csv(CT[, setdiff(names(CT), c("test_set", "site"))], file.path(OUT, "covariate_test_partitions_per_rep.csv"), row.names = FALSE)
write.csv(CTsum, file.path(OUT, "covariate_test_partitions_summary.csv"), row.names = FALSE)
cat("Covariate yardstick: partitions shared UAV = satellite:", same_uav_sat, "; shared with combined:", same_across_platforms, "\n")

S <- C$inc[C$inc$model == STACK_NAME, ]

print(cov_base[, c("location","target","n","R2_spacing","R2_leaf","R2_spacing_leaf","R2_spacing_leaf_LOO")], digits = 3, row.names = FALSE)
print(S[, c("dataset","target","n_plots_predicted","R2_cov","R2_img","R2_cov_plus_img","increment")], digits = 3, row.names = FALSE)
