## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# Variance in the ground-truth BLUP explained by the
# LD-pruned FDR SNP set, with three estimates that show the selection bias:
#   (1) in-sample   : adjusted R2 of lm(GT ~ reps)            [optimistic upper bound]
#   (2) cross-valid : 5-fold x 10-rep out-of-sample predictive R2 on a FIXED externally-
#                     selected set (coefficients re-estimated per fold; selection NOT re-nested
#                     -> upper bound on the full-set increment). + line-level bootstrap CI.
#   (3) null        : adj R2 of 1000 random same-size SNP sets [chance baseline]; reported both
#                     UNMATCHED (emp_p) and LD-block+MAF-MATCHED (emp_p_matched).
# GmJAG1 (SNP1293) reported in-sample and CV as the pre-known, selection-free anchor.
# FDR set = union of all model x timepoint GWAS (lambda<2) from source QTL_*/single_date,
# LD-pruned to one rep per block. Per platform x trait x scope.
# =============================================================================
ROOT  <- .rs_root
QBASE <- file.path(ROOT,"results", "genetics", "gwas"); BL <- file.path(ROOT,"results", "genetics", "proxy_blups")
OUT<-file.path(ROOT,"results/genetics/PVE")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
PLAT <- c("UAV","SATELLITE"); TGT <- "peak_lai"; SC <- c("combined","SF","EF"); LAMBDA<-2.0; NPERM<-1000L

g <- read.csv(file.path(QBASE,"ld_analysis/numeric_genotype.csv"), check.names=FALSE)
ind <- setdiff(colnames(g),c("SNP_ID","Chr","bp","Allele_1","Allele_2","MAF","het_rate"))
G <- t(as.matrix(g[,ind])); colnames(G)<-g$SNP_ID
for(j in seq_len(ncol(G))){ x<-G[,j]; m<-is.na(x)|!(x%in%c(0,1,2)); if(any(m)) G[m,j]<-mean(x[!m],na.rm=TRUE) }
ldb <- read.csv(file.path(ROOT,"results", "genetics", "gwas", "ld_analysis", "ld_blocks_standard.csv")); blk<-setNames(ldb$block_id,ldb$snp)  # standard within-chr LD pruning
mafv <- setNames(g$MAF, g$SNP_ID)               # MAF per SNP (for the matched null)
blkv <- setNames(blk[colnames(G)], colnames(G)) # LD block per genotyped SNP (NA = singleton)
cl <- function(x){ x<-as.character(x); if(is.na(x)||x %in% c("NA","nan","","None","NaN")) "" else x }
is_true <- function(v) toupper(trimws(as.character(v)))=="TRUE"
fdrm <- function(fp){ if(!file.exists(fp)) return(character(0)); d<-read.csv(fp,stringsAsFactors=FALSE); if(!"sig_fdr"%in%names(d)) return(character(0)); d$marker[sapply(d$sig_fdr,is_true)] }
union_det <- function(ds,tgt){ dp<-file.path(QBASE,ds); sp<-file.path(dp,"Summary","qtl_comparison_all_models.csv"); if(!file.exists(sp)) return(integer(0))
  s<-read.csv(sp,stringsAsFactors=FALSE); s<-s[s$target==tgt & s$kind=="single_date",]; s<-s[is.finite(suppressWarnings(as.numeric(s$lambda))) & as.numeric(s$lambda)<LAMBDA,]
  det<-integer(0); for(i in seq_len(nrow(s))){ fm<-fdrm(file.path(dp,"single_date",tgt,cl(s$timepoint[i]),"QTL_Results",paste0("qtl_",s$model[i],".csv")))
    for(m in fm) det[m]<-ifelse(is.na(det[m]),1L,det[m]+1L) }; det }
ld_reps <- function(det){ if(!length(det)) return(character(0)); o<-names(det)[order(det,decreasing=TRUE)]; reps<-character(0); seen<-c()
  for(s in o){ b<-blk[s]; if(is.na(b)){reps<-c(reps,s)} else if(!(b%in%seen)){reps<-c(reps,s);seen<-c(seen,b)} }; reps }
scope_ds <- function(sc,pl) paste0(c(combined="QTL_BOTH_",SF="QTL_SF_",EF="QTL_EF_")[[sc]], pl)

adjr2 <- function(y,X){ X<-as.matrix(X); if(ncol(X)<1) return(NA); fit<-tryCatch(lm(y~X),error=function(e)NULL); if(is.null(fit)) return(NA); summary(fit)$adj.r.squared }
cv_r2 <- function(y,X,nfold=5,nrep=10){ X<-cbind(1,as.matrix(X)); n<-length(y); if(ncol(X)<2) return(NA); v<-numeric(nrep)
  for(r in 1:nrep){ set.seed(100+r); fold<-sample(rep(1:nfold,length.out=n)); pred<-rep(NA,n)
    for(f in 1:nfold){ tr<-which(fold!=f); te<-which(fold==f); b<-tryCatch(qr.solve(X[tr,,drop=FALSE],y[tr]),error=function(e)NULL); if(!is.null(b)) pred[te]<-X[te,,drop=FALSE]%*%b }
    ok<-is.finite(pred)&is.finite(y); v[r]<- if(sum(ok)>5) 1-sum((y[ok]-pred[ok])^2)/sum((y[ok]-mean(y[ok]))^2) else NA }
  mean(v,na.rm=TRUE) }
null_dist <- function(y,Gl,k){ if(k<1) return(rep(NA,NPERM)); pool<-colnames(Gl); sapply(1:NPERM,function(p){set.seed(p); adjr2(y, Gl[,sample(pool,k),drop=FALSE])}) }
# matched null: sample k DISTINCT LD blocks (singletons = own block), one SNP per
# block whose MAF is nearest the corresponding observed-rep MAF -> removes the LD-redundancy /
# MAF-enrichment asymmetry that makes the naive null too easy to beat.
null_matched <- function(y,Gl,reps){ k<-length(reps); if(k<1) return(rep(NA,NPERM)); pool<-colnames(Gl)
  pb <- blkv[pool]; pb <- ifelse(is.na(pb), -seq_along(pb), pb); blocks <- split(pool, pb)
  pmaf <- mafv[pool]; tmaf <- mafv[reps]; if(length(blocks)<k) return(rep(NA,NPERM))
  sapply(1:NPERM, function(p){ set.seed(7000+p); cb<-sample(names(blocks),k)
    snps<-mapply(function(bn,tm){cand<-blocks[[bn]]; cand[which.min(abs(pmaf[cand]-tm))]}, cb, tmaf)
    adjr2(y, Gl[,snps,drop=FALSE]) }) }
# CV vector (per-rep) for fold-assignment SD; and a line-level bootstrap CI on CV-PVE
cv_vec <- function(y,X,nfold=5,nrep=10){ X<-cbind(1,as.matrix(X)); n<-length(y); if(ncol(X)<2) return(rep(NA,nrep)); v<-numeric(nrep)
  for(r in 1:nrep){ set.seed(100+r); fold<-sample(rep(1:nfold,length.out=n)); pred<-rep(NA,n)
    for(f in 1:nfold){ tr<-which(fold!=f); te<-which(fold==f); b<-tryCatch(qr.solve(X[tr,,drop=FALSE],y[tr]),error=function(e)NULL); if(!is.null(b)) pred[te]<-X[te,,drop=FALSE]%*%b }
    ok<-is.finite(pred)&is.finite(y); v[r]<- if(sum(ok)>5) 1-sum((y[ok]-pred[ok])^2)/sum((y[ok]-mean(y[ok]))^2) else NA }; v }
boot_cv <- function(y,X,B=500){ X<-as.matrix(X); n<-length(y); bs<-numeric(B)
  for(b in 1:B){ set.seed(3000+b); idx<-sample(n,n,replace=TRUE); bs[b]<-cv_r2(y[idx],X[idx,,drop=FALSE],nrep=1) }
  quantile(bs, c(.025,.975), na.rm=TRUE) }

rows<-list()
for(pl in PLAT) for(tgt in TGT){ B<-read.csv(file.path(BL,sprintf("blups_%s_%s.csv",pl,tgt)))
  for(sc in SC){
    gt<-setNames(B[[paste0("obs_",sc)]],B$BC3_ID); gt<-gt[is.finite(gt)]
    reps<-ld_reps(union_det(scope_ds(sc,pl),tgt)); reps<-reps[reps%in%colnames(G)]
    lines<-intersect(names(gt),rownames(G)); y<-gt[lines]; Gl<-G[lines,,drop=FALSE]
    ins<-if(length(reps)) adjr2(y,Gl[,reps,drop=FALSE]) else NA
    cv <-if(length(reps)) cv_r2(y,Gl[,reps,drop=FALSE]) else NA
    nd <-null_dist(y,Gl,length(reps)); empp<-if(length(reps)&&is.finite(ins)) mean(nd>=ins,na.rm=TRUE) else NA
    ndm<-if(length(reps)) null_matched(y,Gl,reps) else rep(NA,NPERM); emppm<-if(length(reps)&&is.finite(ins)) mean(ndm>=ins,na.rm=TRUE) else NA
    cvv<-if(length(reps)) cv_vec(y,Gl[,reps,drop=FALSE]) else NA; repsd<-if(length(reps)) sd(cvv,na.rm=TRUE) else NA
    bci<-if(length(reps)) boot_cv(y,Gl[,reps,drop=FALSE]) else c(NA,NA)
    gmi<-if("SNP1293"%in%colnames(G)) adjr2(y,Gl[,"SNP1293",drop=FALSE]) else NA
    gmc<-if("SNP1293"%in%colnames(G)) cv_r2(y,Gl[,"SNP1293",drop=FALSE]) else NA
    rows[[length(rows)+1]]<-data.frame(platform=pl,target=tgt,scope=sc,n_lines=length(lines),n_reps=length(reps),
      PVE_insample=round(ins,3), PVE_cv=round(cv,3), PVE_cv_repsd=round(repsd,3),
      PVE_cv_lo=round(bci[1],3), PVE_cv_hi=round(bci[2],3),
      PVE_GmJAG1_in=round(gmi,3), PVE_GmJAG1_cv=round(gmc,3),
      null_mean=round(mean(nd,na.rm=TRUE),3), null_p95=round(quantile(nd,0.95,na.rm=TRUE),3),
      emp_p=round(empp,3), emp_p_matched=round(emppm,3))
  } }
df<-do.call(rbind,rows); write.csv(df,file.path(OUT,"pve_full.csv"),row.names=FALSE)
cat("PVE: in-sample / CV (+bootstrap CI) / GmJAG1-alone / null (unmatched & LD+MAF-matched emp_p):\n\n")
print(df[,c("platform","target","scope","n_lines","PVE_cv","PVE_cv_lo","PVE_cv_hi","PVE_GmJAG1_cv","emp_p","emp_p_matched")],row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT,"sessionInfo.txt"))

cat("\nSaved -> results/genetics/PVE/pve_full.csv\n")
