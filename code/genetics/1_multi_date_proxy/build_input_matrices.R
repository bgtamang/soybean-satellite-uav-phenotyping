## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# Input matrices for the multi-date proxy (no modeling).
# For each site x platform: rows = plots; columns = the out-of-sample predictions of the
# single-date base learners, one column per acquisition date x algorithm (lasso, ridge, rf, svm).
# Input : outputs/single_date/{site}_{platform}_TPnn_peak_lai_predictions.csv
# Output: results/genetics/multi_date_proxy/input_matrices/{site}_{platform}_peak_lai_input.csv
# =============================================================================
ROOT <- .rs_root
SDP <- file.path(ROOT,"outputs", "single_date")
OUT <- file.path(ROOT,"results", "genetics", "multi_date_proxy", "input_matrices"); dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
MODELS <- c("lasso","ridge","rf","svm")

# out-of-sample predictions of the single-date base learners
oos_single <- function(ds, tgt) {
  cols <- list(); obs <- numeric(0)
  add <- function(view, f) {
    d <- read.csv(f); d <- d[d$model %in% MODELS, ]
    for (mo in unique(d$model)) {
      dm <- d[d$model==mo,]; cols[[paste(view,mo,sep="_")]] <<- tapply(dm$predicted, dm$Plot_ID, mean)
    }
    o <- tapply(d$observed, d$Plot_ID, function(x) x[1]); obs[names(o)] <<- o
  }
  for (f in list.files(SDP, sprintf("^%s_TP\\d+_%s_predictions.csv$",ds,tgt), full.names=TRUE))
    add(paste0("TP",sub(sprintf("^%s_TP(\\d+)_.*",ds),"\\1",basename(f))), f)
  plots <- sort(unique(names(obs)))
  X <- sapply(cols, function(cc) cc[plots]); rownames(X) <- plots
  list(X=X, y=obs[plots], plots=plots)
}
build <- function(ds, tgt) oos_single(ds, tgt)

cat(sprintf("%-14s %-9s %6s %6s  %s\n","dataset","target","nplot","nbase","NA_cells"))
for (ds in c("SF_UAV","EF_UAV","SF_SATELLITE","EF_SATELLITE"))
  for (tgt in "peak_lai") {
    b <- build(ds,tgt)
    out <- data.frame(Plot_ID=b$plots, observed=as.numeric(b$y), b$X, check.names=FALSE)
    f <- file.path(OUT, sprintf("%s_%s_input.csv",ds,tgt))
    write.csv(out, f, row.names=FALSE)
    cat(sprintf("%-14s %-9s %6d %6d  %d\n", ds, tgt, nrow(out), ncol(b$X), sum(is.na(b$X))))
  }
cat("\nSaved input matrices to:", OUT, "\n")
