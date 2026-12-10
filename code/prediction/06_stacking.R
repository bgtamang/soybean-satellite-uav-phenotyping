###############################################################################
# 06_stacking.R -- stacked ensemble vs a single algorithm fixed in advance
#
# The 4-learner ridge stack is compared pairwise by repetition with each base learner and with the best single
# algorithm fixed across repetitions (highest mean test R2).
#
# INPUTS (read only)
#   outputs/growth_stage_means/<DATASET>_<TARGET>_predictions.csv     growth-stage means
#   outputs/whole_season/<DATASET>_<TARGET>_predictions.csv   whole-season statistics (560 features)
#   outputs/growth_stage_means/base_model_r2_summary.csv, *_summary.csv   consistency check of the recomputed means
#
# OUTPUTS  results/prediction/stacking/
#   per_rep_r2_long_<run>.csv, stack_vs_fixed_summary_<run>.csv, stack_vs_each_algorithm_<run>.csv  (run = growth_stage_means, whole_season)
#   uav_vs_satellite_paired.csv  (UAV and satellite share their 50 test partitions, so their differences are paired;
#                                 combined-platform models used their own partitions)
#   RMSE of yield in kg ha-1
###############################################################################
.code_dir <- local({                       # works under Rterm -f, Rscript --file=, and sys.source()
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
OUT <- res_dir("stacking")

run_block <- function(run_dir, tag) {
  files <- list.files(run_dir, pattern = "_predictions\\.csv$", full.names = TRUE)
  stopifnot(length(files) == 12)
  long <- do.call(rbind, lapply(files, function(f) {
    p <- read.csv(f, stringsAsFactors = FALSE)
    chk <- tapply(p$Plot_ID, list(p$rep, p$model), function(x) paste(sort(x), collapse = "|"))
    if (any(apply(chk, 1, function(r) length(unique(r)) != 1)))
      stop("Plot sets differ across models within a repetition in ", basename(f))
    do.call(rbind, lapply(split(p, list(p$rep, p$model), drop = TRUE), function(s)
      data.frame(dataset = s$dataset[1], target = s$target[1], rep = s$rep[1], model = s$model[1],
                 n_test = nrow(s), R2 = r2_fn(s$observed, s$predicted),
                 RMSE = rmse_fn(s$observed, s$predicted), stringsAsFactors = FALSE)))
  }))
  long <- long[order(long$dataset, long$target, long$rep, long$model), ]; rownames(long) <- NULL
  long <- yield_to_kg_ha(long, "RMSE"); long$RMSE_unit <- unname(UNIT_LABEL[long$target])   # yield bu/ac -> kg/ha
  write.csv(long, file.path(OUT, paste0("per_rep_r2_long_", tag, ".csv")), row.names = FALSE)

  cells <- unique(long[, c("dataset", "target")]); summ <- list(); each <- list()
  for (i in seq_len(nrow(cells))) {
    ds <- cells$dataset[i]; tg <- cells$target[i]
    L <- long[long$dataset == ds & long$target == tg, ]
    W <- reshape(L[, c("rep", "model", "R2")], idvar = "rep", timevar = "model", direction = "wide")
    names(W) <- sub("^R2\\.", "", names(W)); W <- W[order(W$rep), ]
    stopifnot(all(c(BASE_LEARNERS, STACK_NAME) %in% names(W)))
    means <- colMeans(W[, c(BASE_LEARNERS, STACK_NAME)])
    best_fixed <- names(which.max(means[BASE_LEARNERS]))
    best_per_rep <- apply(W[, BASE_LEARNERS], 1, max)
    cf <- paired_ci(W[[STACK_NAME]] - W[[best_fixed]]); cp <- paired_ci(W[[STACK_NAME]] - best_per_rep)
    summ[[i]] <- data.frame(run = tag, dataset = ds, target = tg, n_reps = nrow(W),
      R2_lasso = means["lasso"], R2_ridge = means["ridge"], R2_rf = means["rf"], R2_svm = means["svm"],
      best_fixed_model = best_fixed, R2_best_fixed = means[best_fixed],
      R2_best_per_rep_testselected = mean(best_per_rep), R2_stack = means[STACK_NAME],
      diff_stack_minus_best_fixed = cf["mean"], ci_lo = cf["lo"], ci_hi = cf["hi"],
      win_rate_vs_best_fixed = cf["win"], p_paired_t = cf["p_t"],
      diff_stack_minus_best_per_rep = cp["mean"], ci_lo_perrep = cp["lo"], ci_hi_perrep = cp["hi"],
      stringsAsFactors = FALSE)
    each[[i]] <- do.call(rbind, lapply(BASE_LEARNERS, function(m) { ci <- paired_ci(W[[STACK_NAME]] - W[[m]])
      data.frame(run = tag, dataset = ds, target = tg, algorithm = m, R2_algorithm = means[m], R2_stack = means[STACK_NAME],
                 diff = ci["mean"], ci_lo = ci["lo"], ci_hi = ci["hi"], win_rate = ci["win"], p_paired_t = ci["p_t"],
                 stringsAsFactors = FALSE) }))
  }
  summ <- do.call(rbind, summ); each <- do.call(rbind, each); rownames(summ) <- rownames(each) <- NULL
  write.csv(summ, file.path(OUT, paste0("stack_vs_fixed_summary_", tag, ".csv")), row.names = FALSE)
  write.csv(each, file.path(OUT, paste0("stack_vs_each_algorithm_", tag, ".csv")), row.names = FALSE)
  list(summ = summ, each = each)
}

A  <- run_block(file.path(IN_OUTPUTS, "growth_stage_means"),   "growth_stage_means")
A1 <- run_block(file.path(IN_OUTPUTS, "whole_season"), "whole_season")

## ---- consistency check: the recomputed means equal the pipeline's summaries ---------------------------
pb <- read.csv(file.path(IN_OUTPUTS, "growth_stage_means", "base_model_r2_summary.csv"), stringsAsFactors = FALSE)
xc <- do.call(rbind, lapply(seq_len(nrow(A$summ)), function(i) {
  s <- A$summ[i, ]; ps <- read.csv(file.path(IN_OUTPUTS, "growth_stage_means", paste0(s$dataset, "_", s$target, "_summary.csv")))
  b <- pb[pb$dataset == s$dataset & pb$target == s$target, ]
  rbind(data.frame(dataset = s$dataset, target = s$target, quantity = paste0("mean R2 ", BASE_LEARNERS),
                   recomputed = as.numeric(s[, paste0("R2_", BASE_LEARNERS)]), pipeline = b$mean_R2[match(BASE_LEARNERS, b$base_model)]),
        data.frame(dataset = s$dataset, target = s$target, quantity = "mean R2 stack", recomputed = s$R2_stack, pipeline = mean(ps$stacked_ridge_R2)),
        data.frame(dataset = s$dataset, target = s$target, quantity = "mean R2 best-per-rep", recomputed = s$R2_best_per_rep_testselected, pipeline = mean(ps$best_individual_R2)))
}))
xc$abs_diff <- abs(xc$recomputed - xc$pipeline)
max_dev <- max(xc$abs_diff); cat("Consistency check: max |recomputed - pipeline| =", signif(max_dev, 3), "\n")
if (max_dev > 1e-3) stop("Recomputed means deviate from pipeline summaries by > 0.001")

S <- A$summ; S1 <- A1$summ

## ---- UAV vs satellite, paired by repetition (the two platforms share their 50 test partitions) -------------------
uav_sat <- function(run_dir, tag) {
  L <- read.csv(file.path(OUT, paste0("per_rep_r2_long_", tag, ".csv")), stringsAsFactors = FALSE)
  do.call(rbind, lapply(LOCATIONS, function(loc) do.call(rbind, lapply(TARGETS, function(tg) {
    tset <- function(pl) { p <- read.csv(file.path(run_dir, paste0(loc, "_", pl, "_", tg, "_predictions.csv")), stringsAsFactors = FALSE)
      p <- p[p$model == STACK_NAME, ]; tapply(p$Plot_ID, p$rep, function(x) paste(sort(x), collapse = "|")) }
    stopifnot(identical(tset("UAV"), tset("SATELLITE")))           # identical test plots in every repetition
    do.call(rbind, lapply(c(BASE_LEARNERS, STACK_NAME), function(m) {
      u <- L[L$dataset == paste0(loc, "_UAV") & L$target == tg & L$model == m, ]
      s <- L[L$dataset == paste0(loc, "_SATELLITE") & L$target == tg & L$model == m, ]; s <- s[match(u$rep, s$rep), ]
      d <- paired_ci(u$R2 - s$R2)
      data.frame(run = tag, location = loc, target = tg, model = m, n_reps = nrow(u), R2_uav = mean(u$R2), R2_satellite = mean(s$R2),
                 diff_uav_minus_sat = unname(d["mean"]), ci_lo = unname(d["lo"]), ci_hi = unname(d["hi"]), uav_win_rate = unname(d["win"]),
                 sat_pct_of_uav = 100 * mean(s$R2) / mean(u$R2), stringsAsFactors = FALSE) }))
  }))))
}
US <- rbind(uav_sat(file.path(IN_OUTPUTS, "growth_stage_means"), "growth_stage_means"), uav_sat(file.path(IN_OUTPUTS, "whole_season"), "whole_season"))
write.csv(US, file.path(OUT, "uav_vs_satellite_paired.csv"), row.names = FALSE)
print(S[, c("dataset","target","best_fixed_model","R2_best_fixed","R2_stack","diff_stack_minus_best_fixed","ci_lo","ci_hi")], digits = 3, row.names = FALSE)
print(S1[, c("dataset","target","best_fixed_model","R2_best_fixed","R2_stack","diff_stack_minus_best_fixed","ci_lo","ci_hi")], digits = 3, row.names = FALSE)
