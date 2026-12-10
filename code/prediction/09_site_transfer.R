###############################################################################
# 09_site_transfer.R -- cross-location transfer: ranking vs level, and local recalibration
#
# QUESTION  Direct transfer between the sites is scored by predictive R2 (1 - SSres/SStot) and by the squared
#           correlation of predicted and observed values. Is a failure of transfer a ranking failure or a level
#           (bias / scale) failure, and does a one- or two-parameter recalibration on a few receiving-site plots
#           match pooled retraining with 10% of those plots?
#
# METHOD    From the saved site-transfer objects (50 repetitions, 4 base learners):
#           (1) direct transfer, all receiving-site plots: R2_ss, cor2, Spearman rho, bias, slope of observed on
#               predicted, RMSE (bias and RMSE of yield in kg ha-1, see 00_setup.R).
#           (2) recalibration: within each repetition, draw k receiving-site plots at random (k = the number of
#               receiving-site plots the 10% pooling used in that repetition), fit
#                 (a) intercept only        obs = pred + b
#                 (b) intercept + slope     obs = a + c*pred
#               on the k plots, apply to the remaining plots and score R2_ss there; NDRAW draws per repetition, averaged.
#           (3) pooled (source + 10% receiving site) and receiving-site-only (10%) test R2 from the saved retraining
#               objects, and the within-site baseline = best fixed algorithm mean R2 (06_stacking.R).
#           (4) pooling curve: pooled and local-only test R2 for 10, 20, 30, 40, 50 and 75% of the receiving-site
#               plots, paired by repetition.
#
# INPUTS (read only)  outputs/site_transfer/direct_transfer_*.rds, retraining_*_prop<p>.rds;
#                     results/prediction/stacking/stack_vs_fixed_summary_growth_stage_means.csv (within-site baseline)
# OUTPUTS  results/prediction/site_transfer/  direct_transfer_metrics.csv, recalibration_vs_pooling.csv, per_rep_direct.csv,
#          pooling_curve.csv, pooling_curve_all_models.csv, pooling_curve_summary.csv
###############################################################################
.code_dir <- local({
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
OUT <- res_dir("site_transfer")
TRANSFER_DIR <- file.path(IN_OUTPUTS, "site_transfer"); set.seed(20260925); NDRAW <- 10

DIRS <- c("EF_to_SF", "SF_to_EF"); PLATS <- c("uav", "satellite", "combined")
plat_up <- c(uav = "UAV", satellite = "SATELLITE", combined = "COMBINED")
base <- read.csv(file.path(ROOT, "results", "prediction", "stacking", "stack_vs_fixed_summary_growth_stage_means.csv"), stringsAsFactors = FALSE)

recal <- function(obs, pred, k, ndraw) {
  n <- length(obs); r <- matrix(NA_real_, ndraw, 2)
  for (d in seq_len(ndraw)) {
    cal <- sample.int(n, k); ev <- setdiff(seq_len(n), cal)
    b <- mean(obs[cal] - pred[cal]);            r[d, 1] <- r2_fn(obs[ev], pred[ev] + b)
    if (sd(pred[cal]) > 0) { co <- coef(lm(obs[cal] ~ pred[cal])); r[d, 2] <- r2_fn(obs[ev], co[1] + co[2] * pred[ev]) }
  }
  colMeans(r, na.rm = TRUE)
}

per_rep <- list(); cmp <- list()
for (dr in DIRS) for (pl in PLATS) for (tg in TARGETS) {
  f_dt <- file.path(TRANSFER_DIR, sprintf("direct_transfer_%s_%s_%s.rds", dr, pl, tg))
  f_rt <- file.path(TRANSFER_DIR, sprintf("retraining_%s_%s_%s_prop0.1.rds", dr, pl, tg))
  if (!file.exists(f_dt) || !file.exists(f_rt)) { cat("missing", f_dt, "\n"); next }
  dt <- readRDS(f_dt)$data; rt <- readRDS(f_rt)$data
  ## receiving-site plots the 10% pooling used, PER REPETITION: the line-grouped split varies (the 13/11-plot check line
  ## is in the training share in some repetitions only), so repetition r of the recalibration uses repetition r's count.
  k_rep <- vapply(rt$combined, function(z) { x <- z[[BASE_LEARNERS[1]]]; if (is.null(x)) NA_real_ else as.numeric(x$n_target_train) }, numeric(1))
  k_rep[!is.finite(k_rep)] <- median(k_rep, na.rm = TRUE)
  target_loc <- sub(".*_to_", "", dr); ds <- paste0(target_loc, "_", plat_up[pl])
  for (r in seq_along(dt$per_rep)) for (m in BASE_LEARNERS) {
    e <- dt$per_rep[[r]][[m]]; if (is.null(e) || is.null(e$predictions)) next
    obs <- e$observed; pred <- e$predictions; ok <- is.finite(obs) & is.finite(pred); obs <- obs[ok]; pred <- pred[ok]
    k <- k_rep[(r - 1) %% length(k_rep) + 1]
    rc <- recal(obs, pred, k, NDRAW); varies <- sd(pred) > 0          # a constant prediction has no correlation
    per_rep[[length(per_rep) + 1]] <- data.frame(direction = dr, platform = plat_up[pl], target = tg, model = m, rep = r, n_target = length(obs),
      R2_ss = r2_fn(obs, pred), cor2 = if (varies) cor(obs, pred)^2 else NA_real_, rho = if (varies) rho_fn(obs, pred) else NA_real_, bias = mean(pred - obs),
      slope_obs_on_pred = unname(coef(lm(obs ~ pred))[2]), rmse = rmse_fn(obs, pred),
      R2_recal_intercept = rc[1], R2_recal_slope = rc[2], k_cal = k, stringsAsFactors = FALSE)
  }
  # pooled / target-only at 10% from the retraining object
  for (m in BASE_LEARNERS) {
    pooled <- sapply(rt$combined,    function(z) z[[m]]$test_metrics$R2); tonly <- sapply(rt$target_only, function(z) z[[m]]$test_metrics$R2)
    pooled_cor <- sapply(rt$combined, function(z) z[[m]]$test_metrics$R2_cor)
    cmp[[length(cmp) + 1]] <- data.frame(direction = dr, platform = plat_up[pl], target = tg, model = m,
      k_cal = median(k_rep), k_cal_min = min(k_rep), k_cal_max = max(k_rep),
      R2_pooled_10pct = mean(pooled, na.rm = TRUE), cor2_pooled_10pct = mean(pooled_cor, na.rm = TRUE),
      R2_target_only_10pct = mean(tonly, na.rm = TRUE), stringsAsFactors = FALSE)
  }
}
per_rep <- do.call(rbind, per_rep); cmp <- do.call(rbind, cmp)
per_rep <- yield_to_kg_ha(per_rep, c("bias", "rmse"))          # yield bu/ac -> kg/ha; R2, cor2, slope unit-free
write.csv(per_rep, file.path(OUT, "per_rep_direct.csv"), row.names = FALSE)

## ---- aggregate ------------------------------------------------------------------------------------------
## column-wise means: a repetition whose transferred model predicts a constant has undefined cor2 / rho / recalibration
## slope, but its R2_ss and bias are valid and must stay in the mean (the formula interface of aggregate() would drop
## the whole repetition; 6 of 2,400 rows, all yield)
MCOLS <- c("R2_ss", "cor2", "rho", "bias", "slope_obs_on_pred", "rmse", "R2_recal_intercept", "R2_recal_slope")
KEYS  <- c("direction", "platform", "target", "model")
agg <- aggregate(per_rep[, MCOLS], by = per_rep[, KEYS], FUN = mean, na.rm = TRUE)
n_t <- aggregate(per_rep[, "n_target", drop = FALSE], by = per_rep[, KEYS], FUN = function(x) x[1])
n_na <- aggregate(list(n_reps_with_undefined_metric = !complete.cases(per_rep[, MCOLS])), by = per_rep[, KEYS], FUN = sum)
agg <- merge(merge(agg, n_t), n_na); agg <- merge(agg, cmp)
agg$target_loc <- sub(".*_to_", "", agg$direction); agg$dataset <- paste0(agg$target_loc, "_", agg$platform)
agg <- merge(agg, base[, c("dataset", "target", "R2_best_fixed", "best_fixed_model")], by = c("dataset", "target"), all.x = TRUE)
names(agg)[names(agg) == "R2_best_fixed"] <- "R2_within_location"
agg$pct_within_direct   <- 100 * agg$R2_ss / agg$R2_within_location
agg$pct_within_recal_i  <- 100 * agg$R2_recal_intercept / agg$R2_within_location
agg$pct_within_recal_s  <- 100 * agg$R2_recal_slope / agg$R2_within_location
agg$pct_within_pooled   <- 100 * agg$R2_pooled_10pct / agg$R2_within_location
agg$bias_rmse_unit      <- unname(UNIT_LABEL[agg$target])
agg <- agg[order(agg$target, agg$direction, agg$platform, agg$model), ]
write.csv(agg, file.path(OUT, "direct_transfer_metrics.csv"), row.names = FALSE)

## best-per-cell rows: the best fixed algorithm by direct cor2 (ranking), followed through the chain
best <- do.call(rbind, lapply(split(agg, list(agg$direction, agg$platform, agg$target), drop = TRUE), function(s) s[which.max(s$cor2), ]))
best <- best[order(best$target, best$direction, best$platform), ]
write.csv(best, file.path(OUT, "recalibration_vs_pooling.csv"), row.names = FALSE)

## ---- pooling curve: source + p receiving-site plots vs the same p plots alone -------------------------------------------
## The pipeline drew one receiving-site split per repetition and proportion and used it for BOTH routes (identical
## test plots in every repetition, asserted below), so pooled - local-only is a paired difference.
PROPS <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.75)
pc <- list()
for (dr in DIRS) for (pl in PLATS) for (tg in TARGETS) for (pp in PROPS) {
  f_rt <- file.path(TRANSFER_DIR, sprintf("retraining_%s_%s_%s_prop%s.rds", dr, pl, tg, pp)); if (!file.exists(f_rt)) { cat("missing", f_rt, "\n"); next }
  rt <- readRDS(f_rt)$data
  for (m in BASE_LEARNERS) {
    r2p <- r2l <- ntr <- rep(NA_real_, length(rt$combined))
    for (r in seq_along(rt$combined)) { a <- rt$combined[[r]][[m]]; b <- rt$target_only[[r]][[m]]; if (is.null(a) || is.null(b)) next
      stopifnot(setequal(a$test_plot_ids, b$test_plot_ids), a$n_target_train == b$n_target_train)
      r2p[r] <- a$test_metrics$R2; r2l[r] <- b$test_metrics$R2; ntr[r] <- a$n_target_train }
    ## No confidence interval here: 25-90% of the receiving-site plots are test plots in every
    ## repetition, so the corrected resampled t statistic used elsewhere (paired_ci, 00_setup.R; variance factor
    ## 1/J + n_test/n_train, up to 1/50 + 9 at 10%) gives intervals wider than the range of R2, and the uncorrected one
    ## treats overlapping repetitions as independent. The paired difference is described instead: its mean, the number of
    ## repetitions in which pooled training was more accurate, and its 2.5th-97.5th percentiles across repetitions.
    dd <- (r2p - r2l)[is.finite(r2p - r2l)]
    pc[[length(pc) + 1]] <- data.frame(direction = dr, platform = plat_up[pl], target = tg, model = m, proportion = pp,
      n_local_plots = median(ntr, na.rm = TRUE), n_reps = length(dd),
      R2_pooled = mean(r2p, na.rm = TRUE), R2_local_only = mean(r2l, na.rm = TRUE),
      pooled_minus_local = mean(dd), n_reps_pooled_better = sum(dd > 0),
      diff_p025 = unname(quantile(dd, 0.025)), diff_p975 = unname(quantile(dd, 0.975)), stringsAsFactors = FALSE)
  }
}
pc <- do.call(rbind, pc)
pc$target_loc <- sub(".*_to_", "", pc$direction); pc$dataset <- paste0(pc$target_loc, "_", pc$platform)
pc <- merge(pc, base[, c("dataset", "target", "R2_best_fixed")], by = c("dataset", "target"), all.x = TRUE)
names(pc)[names(pc) == "R2_best_fixed"] <- "R2_within_location"
pc$pct_within_pooled <- 100 * pc$R2_pooled / pc$R2_within_location
pc$pct_within_local  <- 100 * pc$R2_local_only / pc$R2_within_location
pc <- pc[order(pc$target, pc$direction, pc$platform, pc$model, pc$proportion), ]
write.csv(pc, file.path(OUT, "pooling_curve_all_models.csv"), row.names = FALSE)
## the best-ranking model in direct transfer followed along the curve; its 10% rows equal recalibration_vs_pooling.csv
pcb <- merge(pc, best[, c("direction", "platform", "target", "model")], by = c("direction", "platform", "target", "model"))
chk <- merge(pcb[pcb$proportion == 0.1, c("direction", "platform", "target", "R2_pooled")], best[, c("direction", "platform", "target", "R2_pooled_10pct")])
stopifnot(max(abs(chk$R2_pooled - chk$R2_pooled_10pct)) < 1e-9)
pcb <- pcb[order(pcb$target, pcb$direction, pcb$platform, pcb$proportion), ]
write.csv(pcb, file.path(OUT, "pooling_curve.csv"), row.names = FALSE)
pcs <- do.call(rbind, lapply(split(pcb, list(pcb$target, pcb$proportion), drop = TRUE), function(s)
  data.frame(target = s$target[1], proportion = s$proportion[1], n_cells = nrow(s), n_local_plots_min = min(s$n_local_plots), n_local_plots_max = max(s$n_local_plots),
             pct_pooled_median = median(s$pct_within_pooled), pct_pooled_min = min(s$pct_within_pooled), pct_pooled_max = max(s$pct_within_pooled),
             pct_local_median = median(s$pct_within_local), pct_local_min = min(s$pct_within_local), pct_local_max = max(s$pct_within_local),
             gain_median = median(s$pooled_minus_local), gain_min = min(s$pooled_minus_local), gain_max = max(s$pooled_minus_local),
             n_reps = min(s$n_reps), reps_pooled_better_min = min(s$n_reps_pooled_better), reps_pooled_better_max = max(s$n_reps_pooled_better),
             stringsAsFactors = FALSE)))
pcs <- pcs[order(pcs$target, pcs$proportion), ]; rownames(pcs) <- NULL
write.csv(pcs, file.path(OUT, "pooling_curve_summary.csv"), row.names = FALSE)

print(best[, c("direction","platform","target","model","R2_ss","cor2","bias","R2_recal_intercept","R2_recal_slope","R2_pooled_10pct","R2_within_location")], digits = 2, row.names = FALSE)
