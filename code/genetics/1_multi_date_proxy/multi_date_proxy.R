## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# Multi-date proxy: elastic-net stacking of the single-date base learners, 50 repeats.
# For each site x platform: plot-level 10-fold cross-validation. Within each training fold, columns
# with a positive in-fold R2 are kept, missing entries are filled with training-fold column means,
# alpha is chosen from 0.25, 0.5, 0.75 and 1 and lambda by an inner 5-fold cross-validation
# (cv.glmnet), and the fitted model predicts the held-out fold. Each repeat gives one out-of-sample
# proxy value per plot and one R2. The best single date x algorithm column (bestTP) is kept for comparison.
# Input : results/genetics/multi_date_proxy/input_matrices/{site}_{platform}_peak_lai_input.csv
# Output: results/genetics/multi_date_proxy/predictions/{site}_{platform}_peak_lai_proxies50.csv   50 proxies per plot
#         results/genetics/multi_date_proxy/predictions/proxy_R2.csv                               R2: mean, 2.5th and 97.5th percentile
# Runs in parallel on N_CORE workers.
# =============================================================================
suppressPackageStartupMessages(library(parallel))

ROOT <- .rs_root
IN   <- file.path(ROOT, "results", "genetics", "multi_date_proxy", "input_matrices")
PRED <- file.path(ROOT, "results", "genetics", "multi_date_proxy", "predictions"); dir.create(PRED, recursive=TRUE, showWarnings=FALSE)
PROG <- file.path(PRED, "_progress"); unlink(PROG, recursive=TRUE); dir.create(PROG, showWarnings=FALSE)
DATASETS <- c("SF_UAV","EF_UAV","SF_SATELLITE","EF_SATELLITE")
TARGETS  <- "peak_lai"
N_REP <- 50L; N_CORE <- 11L

r2 <- function(p,y){ ok<-is.finite(p)&is.finite(y); if(sum(ok)<5) return(NA); 1-sum((y[ok]-p[ok])^2)/sum((y[ok]-mean(y[ok]))^2) }
en_proxy <- function(X, y, nfold=10) {
  n <- length(y); fold <- sample(rep(1:nfold, length.out=n)); proxy <- rep(NA_real_, n)
  for (f in 1:nfold) {
    tr <- which(fold!=f); te <- which(fold==f)
    cm  <- apply(X[tr,,drop=FALSE], 2, function(c) mean(c[is.finite(c)]))
    Xtr <- X[tr,,drop=FALSE]; Xte <- X[te,,drop=FALSE]
    for (j in seq_len(ncol(X))) { Xtr[!is.finite(Xtr[,j]),j]<-cm[j]; Xte[!is.finite(Xte[,j]),j]<-cm[j] }
    sel <- which(apply(Xtr, 2, function(c) r2(c, y[tr])) > 0)
    if (length(sel) < 2) sel <- order(apply(Xtr,2,function(c) r2(c,y[tr])), decreasing=TRUE)[1:2]
    best <- NULL; bcv <- Inf
    for (a in c(0.25,0.5,0.75,1.0)) { cf <- tryCatch(glmnet::cv.glmnet(Xtr[,sel,drop=FALSE], y[tr], alpha=a, nfolds=5), error=function(e) NULL)
      if (!is.null(cf) && min(cf$cvm) < bcv) { bcv <- min(cf$cvm); best <- cf } }
    if (!is.null(best)) proxy[te] <- as.numeric(predict(best, Xte[,sel,drop=FALSE], s="lambda.min"))
  }
  setNames(proxy, names(y))
}
best_single_tp <- function(X, y) { cr2 <- apply(X, 2, function(c) r2(c, y)); j <- which.max(cr2)
  list(proxy=setNames(X[,j], rownames(X)), name=colnames(X)[j], r2=as.numeric(cr2[j])) }

## pre-load the input matrices once (exported to workers)
MATS <- list()
for (ds in DATASETS) for (tgt in TARGETS) {
  M <- read.csv(file.path(IN, sprintf("%s_%s_input.csv", ds, tgt)), check.names=FALSE)
  X <- as.matrix(M[,-(1:2)]); rownames(X) <- M$Plot_ID
  MATS[[paste(ds,tgt,sep="|")]] <- list(X=X, y=setNames(M$observed, M$Plot_ID))
}

## one (task,rep) unit: returns the rep's proxy + CV R2; drops a progress marker
do_rep <- function(job) {
  d <- MATS[[job$key]]; set.seed(job$rep)
  pr <- en_proxy(d$X, d$y)
  file.create(file.path(PROG, sprintf("%s__%02d.done", gsub("[|]","_",job$key), job$rep)))
  list(key=job$key, rep=job$rep, proxy=as.numeric(pr[names(d$y)]), r2=r2(pr, d$y))
}

jobs <- unlist(lapply(names(MATS), function(k) lapply(1:N_REP, function(r) list(key=k, rep=r))), recursive=FALSE)
t0 <- Sys.time(); cat(sprintf("%d (dataset, repeat) units on %d cores...\n", length(jobs), N_CORE))
cl <- makeCluster(N_CORE)
clusterEvalQ(cl, suppressPackageStartupMessages(library(glmnet)))
clusterExport(cl, c("MATS","PROG","N_REP","r2","en_proxy"))
out <- parLapplyLB(cl, jobs, do_rep)
stopCluster(cl)

## assemble per task: R2 summary + saved 50 proxies (+ bestTP, observed)
rows <- list()
for (key in names(MATS)) {
  parts <- strsplit(key,"[|]")[[1]]; ds <- parts[1]; tgt <- parts[2]
  d <- MATS[[key]]; y <- d$y
  sub <- Filter(function(o) o$key==key, out); sub <- sub[order(sapply(sub, `[[`, "rep"))]
  r2v <- sapply(sub, `[[`, "r2")
  P <- sapply(sub, `[[`, "proxy"); colnames(P) <- sprintf("en_r%02d", sapply(sub, `[[`, "rep"))
  bst <- best_single_tp(d$X, y)
  prox <- data.frame(Plot_ID=names(y), observed=as.numeric(y), bestTP=as.numeric(bst$proxy[names(y)]), P, check.names=FALSE)
  write.csv(prox, file.path(PRED, sprintf("%s_%s_proxies50.csv", ds, tgt)), row.names=FALSE)
  rows[[length(rows)+1]] <- data.frame(dataset=ds, target=tgt, n_base=ncol(d$X),
    R2_EN_mean=round(mean(r2v),3), R2_EN_lo=round(quantile(r2v,.025),3), R2_EN_hi=round(quantile(r2v,.975),3),
    R2_EN_sd=round(sd(r2v),3), R2_bestTP=round(bst$r2,3), bestTP=bst$name, stringsAsFactors=FALSE)
}
summ <- do.call(rbind, rows)
write.csv(summ, file.path(PRED,"proxy_R2.csv"), row.names=FALSE)
unlink(PROG, recursive=TRUE)
cat(sprintf("Done in %.1f min.\n", as.numeric(difftime(Sys.time(), t0, units="mins"))))
print(summ[,c("dataset","target","n_base","R2_EN_mean","R2_EN_lo","R2_EN_hi","R2_bestTP","bestTP")], row.names=FALSE)
cat("\nSaved R2 -> predictions/proxy_R2.csv\nSaved 50 proxies per dataset -> predictions/*_proxies50.csv\n")
