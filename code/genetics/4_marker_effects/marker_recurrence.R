## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# RMIP / recurrence (stability-selection) metric for the union-FDR SNPs.
# For each dataset (location x platform) x trait, count how often each SNP is
# FDR-significant across the N single-date scans (acquisition date x algorithm)
# (lambda<2 only -- SAME basis as pooled_markers.R's union). RMIP = n_calls / N.
# Annotate each SNP with the mean lambda of the cells that CALL it (so recurrence
# inside inflated models is flagged), then cross-tab against the
# OBSERVED-trait SF-intersect-EF replication, to test whether the high-RMIP SNPs
# are the ones that replicate on the measured trait.
# =============================================================================
ROOT <- .rs_root
QB <- file.path(ROOT,"results", "genetics", "gwas")
OUT <- file.path(ROOT,"results", "genetics", "pooled_markers")
LAMBDA <- 2.0; LN <- "SNP1293"
g <- read.csv(file.path(QB,"ld_analysis/numeric_genotype.csv"),check.names=FALSE)
chrc <- setNames(g$Chr,g$SNP_ID); posc <- setNames(g$bp,g$SNP_ID)
DSETS <- c("SF_UAV","EF_UAV","SF_SATELLITE","EF_SATELLITE"); TGT <- "peak_lai"
istrue <- function(v) toupper(trimws(as.character(v)))=="TRUE"
cln <- function(x){ x<-trimws(as.character(x)); ifelse(is.na(x)|x%in%c("NA","",""),"",x) }

# ---- per-SNP recurrence within one dataset x trait ----
recur <- function(ds,tgt){
  dp <- file.path(QB,paste0("QTL_",ds)); sp <- file.path(dp,"Summary","qtl_comparison_all_models.csv")
  if(!file.exists(sp)) return(NULL)
  s <- read.csv(sp,stringsAsFactors=FALSE); s <- s[s$target==tgt & s$kind=="single_date",]
  s <- s[is.finite(suppressWarnings(as.numeric(s$lambda))) & as.numeric(s$lambda)<LAMBDA,]
  if(!nrow(s)) return(NULL)
  snp<-c(); lam<-c(); N<-0L
  for(i in seq_len(nrow(s))){
    fp <- file.path(dp,"single_date",tgt,cln(s$timepoint[i]),"QTL_Results",paste0("qtl_",s$model[i],".csv"))
    if(!file.exists(fp)) next
    d <- read.csv(fp,stringsAsFactors=FALSE); if(!"sig_fdr"%in%names(d)) next
    N <- N+1L; fm <- d$marker[sapply(d$sig_fdr,istrue)]
    if(length(fm)){ snp<-c(snp,fm); lam<-c(lam,rep(as.numeric(s$lambda[i]),length(fm))) }
  }
  loc <- sub("_.*","",ds); plat <- sub(".*_","",ds)
  if(!length(snp)) return(data.frame(dataset=ds,location=loc,platform=plat,trait=tgt,N=N,snp=character(0)))
  cnt <- table(snp); ml <- tapply(lam,snp,mean); u <- names(cnt)
  data.frame(dataset=ds,location=loc,platform=plat,trait=tgt,N=N,snp=u,
    chr=as.integer(chrc[u]),Mb=round(as.numeric(posc[u])/1e6,2),
    n_calls=as.integer(cnt[u]),RMIP=round(as.integer(cnt[u])/N,3),
    mean_lambda_call=round(as.numeric(ml[u]),2),row.names=NULL,stringsAsFactors=FALSE)
}

# ---- OBSERVED-trait FDR markers ----
obs_fdr <- function(ds,tgt){
  fp <- file.path(QB,paste0("QTL_",ds),"Observed",tgt,"QTL_Results","qtl_observed.csv")
  if(!file.exists(fp)) return(character(0))
  d <- read.csv(fp,stringsAsFactors=FALSE); if(!"sig_fdr"%in%names(d)) return(character(0))
  d$marker[sapply(d$sig_fdr,istrue)]
}

allrec <- do.call(rbind, lapply(DSETS, function(ds) do.call(rbind, lapply(TGT, function(t) recur(ds,t)))))
allrec <- allrec[!is.na(allrec$snp) & nchar(allrec$snp)>0,]

# observed SF-intersect-EF replication, per platform x trait
repl <- list()
for(pl in c("UAV","SATELLITE")) for(t in TGT){
  r <- intersect(obs_fdr(paste0("SF_",pl),t), obs_fdr(paste0("EF_",pl),t))
  repl[[paste(pl,t)]] <- r
}
allrec$obs_replicated <- mapply(function(pl,t,sn) sn %in% repl[[paste(pl,t)]], allrec$platform, allrec$trait, allrec$snp)
write.csv(allrec[order(allrec$dataset,allrec$trait,-allrec$RMIP),], file.path(OUT,"rmip_per_snp.csv"), row.names=FALSE)

# ---- summary: candidate counts at RMIP thresholds, per dataset x trait ----
summ <- do.call(rbind, lapply(DSETS, function(ds) do.call(rbind, lapply(TGT, function(t){
  x <- allrec[allrec$dataset==ds & allrec$trait==t,]; N <- if(nrow(x)) x$N[1] else NA
  data.frame(dataset=ds,trait=t,N_gwas=N,n_union=nrow(x),
    RMIP_ge_0.10=sum(x$RMIP>=0.10),RMIP_ge_0.25=sum(x$RMIP>=0.25),RMIP_ge_0.50=sum(x$RMIP>=0.50),
    max_RMIP=ifelse(nrow(x),max(x$RMIP),NA),n_obs_repl=sum(x$obs_replicated),stringsAsFactors=FALSE)
}))))
write.csv(summ, file.path(OUT,"rmip_summary.csv"), row.names=FALSE)

cat("=== RMIP summary (candidates by recurrence threshold) ===\n"); print(summ,row.names=FALSE)
cat("\nN_gwas = number of single-date scans with lambda<2 (the union denominator).\n")
cat("RMIP = fraction of those GWAS in which the SNP is FDR-significant.\n")

cat("\n=== GmJAG1 / SNP1293 recurrence (the positive control) ===\n")
ln <- allrec[allrec$snp==LN,c("dataset","trait","n_calls","N","RMIP","mean_lambda_call","obs_replicated")]
print(ln[order(ln$trait,ln$dataset),],row.names=FALSE)

cat("\n=== Cross-check: do OBSERVED-replicated SNPs have high proxy RMIP? ===\n")
for(pl in c("UAV","SATELLITE")) for(t in TGT){
  r <- repl[[paste(pl,t)]]; if(!length(r)){ cat(sprintf("%-10s %-9s : 0 observed-replicated markers\n",pl,t)); next }
  for(sn in r){
    rs <- allrec[allrec$platform==pl & allrec$trait==t & allrec$snp==sn,c("location","RMIP","mean_lambda_call")]
    cat(sprintf("%-10s %-9s %-10s replicated; proxy RMIP: %s\n", pl, t, sn,
      paste(sprintf("%s=%.2f(lam%.1f)",rs$location,rs$RMIP,rs$mean_lambda_call),collapse="  ")))
  }
}

cat("\n=== Top-5 recurrent candidates per dataset x trait (RMIP-ranked) ===\n")
for(ds in DSETS) for(t in TGT){
  x <- allrec[allrec$dataset==ds & allrec$trait==t,]; if(!nrow(x)) next
  x <- x[order(-x$RMIP),][seq_len(min(5,nrow(x))),]
  cat(sprintf("\n-- %s / %s (N=%d) --\n",ds,t,x$N[1]))
  print(x[,c("snp","chr","Mb","n_calls","RMIP","mean_lambda_call","obs_replicated")],row.names=FALSE)
}
cat("\nWrote results/genetics/pooled_markers/rmip_per_snp.csv and rmip_summary.csv\n")
