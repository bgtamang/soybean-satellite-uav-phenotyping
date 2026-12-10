###############################################################################
# 05_growth_windows.R -- growth-stage windows vs an all-dates baseline with the same feature construction
#
# QUESTION  Does imagery from one growth-stage window predict as well as imagery from the whole season when both use
#           the same feature construction (five temporal statistics, 560 features)? The growth-stage means (336
#           features) are a separate construction, compared here with the all-dates statistics.
#
# PAIRING   growth-stage window, growth-stage mean and whole-season used identical line-grouped partitions in every repetition (asserted
#           below), so every comparison is a paired difference over 50 repetitions, per algorithm and cell.
#
# MODELS COMPARED (all 4 base learners, 8 cells = 2 sites x 2 platforms x 2 targets)
#   VEG, REPRO, MAT   growth-stage window: 5 statistics within the window, 560 features (outputs/growth_stage_windows)
#   ALL_560           whole-season base learners: 5 statistics over all dates, 560 features (outputs/whole_season)
#   STAGEMEAN         growth-stage mean base learners: growth-stage means, 336 features (outputs/growth_stage_means)
#
# OUTPUTS  results/prediction/growth_windows/  per_rep_r2_all_sources.csv, window_vs_baseline.csv,
#          window_vs_baseline_best_fixed.csv
###############################################################################
.code_dir <- local({
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
OUT <- res_dir("growth_windows")
STAGES <- c("Vegetative", "Reproductive", "Maturity")
per_rep_r2 <- function(p) {   # p: rep, model, Plot_ID, observed, predicted
  do.call(rbind, lapply(split(p, list(p$rep, p$model), drop = TRUE), function(s)
    data.frame(rep = s$rep[1], model = s$model[1], n_test = nrow(s), R2 = r2_fn(s$observed, s$predicted),
               plots = paste(sort(s$Plot_ID), collapse = "|"), stringsAsFactors = FALSE)))
}

## ---- collect ---------------------------------------------------------------------------------------------
rows <- list()
for (loc in LOCATIONS) for (pl in c("UAV", "SATELLITE")) for (tg in TARGETS) {
  ds <- paste0(loc, "_", pl)
  for (st in STAGES) {
    f <- file.path(IN_OUTPUTS, "growth_stage_windows", sprintf("%s_%s_%s_predictions.csv", ds, st, tg))
    r <- per_rep_r2(read.csv(f, stringsAsFactors = FALSE)); r$source <- toupper(substr(st, 1, ifelse(st == "Reproductive", 5, 3)))
    r$dataset <- ds; r$target <- tg; rows[[length(rows) + 1]] <- r
  }
  for (src in c("whole_season", "growth_stage_means")) {
    p <- read.csv(file.path(IN_OUTPUTS, src, sprintf("%s_%s_predictions.csv", ds, tg)), stringsAsFactors = FALSE)
    p <- p[p$model %in% BASE_LEARNERS, ]
    r <- per_rep_r2(p); r$source <- ifelse(src == "whole_season", "ALL_560", "STAGEMEAN"); r$dataset <- ds; r$target <- tg
    rows[[length(rows) + 1]] <- r
  }
}
L <- do.call(rbind, rows); rownames(L) <- NULL
L$source <- factor(L$source, levels = c("VEG", "REPRO", "MAT", "ALL_560", "STAGEMEAN"))

## ---- pairing check: identical test plots across sources within rep x cell -------------------------------------------------
pc <- aggregate(plots ~ dataset + target + rep + model, data = L, FUN = function(x) length(unique(x)))
cat("Rep x cell x model combinations with non-identical test plot sets across sources:", sum(pc$plots != 1), "of", nrow(pc), "\n")
stopifnot(all(pc$plots == 1))
write.csv(L[, c("dataset", "target", "source", "model", "rep", "n_test", "R2")], file.path(OUT, "per_rep_r2_all_sources.csv"), row.names = FALSE)

## ---- paired comparisons ------------------------------------------------------------------------------------------------------
W <- reshape(L[, c("dataset", "target", "model", "rep", "source", "R2")], idvar = c("dataset", "target", "model", "rep"),
             timevar = "source", direction = "wide"); names(W) <- sub("^R2\\.", "", names(W))
cmp <- list()
for (key in split(W, list(W$dataset, W$target, W$model), drop = TRUE)) {
  for (win in c("VEG", "REPRO", "MAT")) for (bl in c("ALL_560", "STAGEMEAN")) {
    d <- key[[win]] - key[[bl]]; ci <- paired_ci(d)
    cmp[[length(cmp) + 1]] <- data.frame(dataset = key$dataset[1], target = key$target[1], model = key$model[1], window = win, baseline = bl,
      R2_window = mean(key[[win]]), R2_baseline = mean(key[[bl]]), diff = ci["mean"], ci_lo = ci["lo"], ci_hi = ci["hi"], win_rate = ci["win"], p_paired_t = ci["p_t"],
      stringsAsFactors = FALSE)
  }
  d <- key[["ALL_560"]] - key[["STAGEMEAN"]]; ci <- paired_ci(d)
  cmp[[length(cmp) + 1]] <- data.frame(dataset = key$dataset[1], target = key$target[1], model = key$model[1], window = "ALL_560", baseline = "STAGEMEAN",
    R2_window = mean(key[["ALL_560"]]), R2_baseline = mean(key[["STAGEMEAN"]]), diff = ci["mean"], ci_lo = ci["lo"], ci_hi = ci["hi"], win_rate = ci["win"], p_paired_t = ci["p_t"],
    stringsAsFactors = FALSE)
}
cmp <- do.call(rbind, cmp); rownames(cmp) <- NULL
write.csv(cmp, file.path(OUT, "window_vs_baseline.csv"), row.names = FALSE)

## best fixed algorithm per cell for the ALL_560 baseline, and that same algorithm's window results
means <- aggregate(R2 ~ dataset + target + source + model, data = L, FUN = mean)
bestF <- do.call(rbind, lapply(split(means[means$source == "ALL_560", ], list(means$dataset[means$source == "ALL_560"], means$target[means$source == "ALL_560"]), drop = TRUE),
                 function(s) s[which.max(s$R2), c("dataset", "target", "model")]))
BF <- merge(bestF, cmp)
BF <- BF[order(BF$target, BF$dataset, BF$baseline, BF$window), ]
write.csv(BF, file.path(OUT, "window_vs_baseline_best_fixed.csv"), row.names = FALSE)

RA <- BF[BF$window == "REPRO" & BF$baseline == "ALL_560", ]
AS <- BF[BF$window == "ALL_560" & BF$baseline == "STAGEMEAN", ]
print(RA[, c("dataset","target","model","R2_window","R2_baseline","diff","ci_lo","ci_hi")], digits = 3, row.names = FALSE)
print(AS[, c("dataset","target","model","R2_window","R2_baseline","diff","ci_lo","ci_hi")], digits = 3, row.names = FALSE)
