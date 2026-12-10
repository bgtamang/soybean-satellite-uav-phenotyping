## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# Pooled markers -- union of all model x timepoint FDR SNPs (lambda<2, from
# source QTL_*/single_date) -> LD-pruned independent loci, the GmJAG1 positive control,
# and cross-location (SF & EF) replication. Per platform x trait x scope.
# Raw pooled counts grow with the number of scans; the readouts that do not are
# GmJAG1 recovery and cross-location replication.
# Outputs: pooled_summary.csv, pooled_markers.csv, cross_site_replication.csv.
# =============================================================================
ROOT  <- .rs_root
QBASE <- file.path(ROOT,"results", "genetics", "gwas")
OUT<-file.path(ROOT,"results/genetics/pooled_markers")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
PLAT <- c("UAV","SATELLITE"); TGT <- "peak_lai"; SC <- c("combined","SF","EF"); LAMBDA<-2.0; LN<-"SNP1293"

g <- read.csv(file.path(QBASE,"ld_analysis/numeric_genotype.csv"), check.names=FALSE)
chrc<-setNames(g$Chr,g$SNP_ID); posc<-setNames(g$bp,g$SNP_ID); hetv<-setNames(g$het_rate,g$SNP_ID); GENO<-g$SNP_ID
ldb <- read.csv(file.path(ROOT,"results", "genetics", "gwas", "ld_analysis", "ld_blocks_standard.csv")); blk<-setNames(ldb$block_id,ldb$snp)  # standard within-chr LD pruning
prune <- function(s){ if(!length(s)) return(0L); b<-blk[s]; length(unique(b[!is.na(b)]))+sum(is.na(b)) }
cln<-function(x){x<-as.character(x);if(is.na(x)||x%in%c("NA","nan","","None","NaN"))""else x}; istrue<-function(v)toupper(trimws(as.character(v)))=="TRUE"
fdrm<-function(fp){if(!file.exists(fp))return(character(0));d<-read.csv(fp,stringsAsFactors=FALSE);if(!"sig_fdr"%in%names(d))return(character(0));d$marker[sapply(d$sig_fdr,istrue)]}
union_fdr<-function(ds,tgt){dp<-file.path(QBASE,ds);sp<-file.path(dp,"Summary","qtl_comparison_all_models.csv");if(!file.exists(sp))return(character(0))
  s<-read.csv(sp,stringsAsFactors=FALSE);s<-s[s$target==tgt & s$kind=="single_date",];s<-s[is.finite(suppressWarnings(as.numeric(s$lambda)))&as.numeric(s$lambda)<LAMBDA,]
  u<-character(0);for(i in seq_len(nrow(s)))u<-union(u,fdrm(file.path(dp,"single_date",tgt,cln(s$timepoint[i]),"QTL_Results",paste0("qtl_",s$model[i],".csv"))));u}
scope_ds <- function(sc,pl) paste0(c(combined="QTL_BOTH_",SF="QTL_SF_",EF="QTL_EF_")[[sc]], pl)

## summary + marker list
sumrows<-list(); snprows<-list()
for(pl in PLAT) for(tgt in TGT) for(sc in SC){
  u<-union_fdr(scope_ds(sc,pl),tgt)
  sumrows[[length(sumrows)+1]]<-data.frame(platform=pl,target=tgt,scope=sc,
    n_union_SNPs=length(u), n_union_genotyped=length(intersect(u,GENO)), n_LDpruned_loci=prune(u),
    GmJAG1_recovered=as.integer(LN%in%u))
  if(length(u)) snprows[[length(snprows)+1]]<-data.frame(platform=pl,target=tgt,scope=sc,marker=as.character(u),
    chr=as.integer(chrc[u]), bp=as.numeric(posc[u]), block=as.integer(blk[u]), het_rate=round(as.numeric(hetv[u]),3),
    genotyped=u%in%GENO, is_GmJAG1=u==LN, row.names=NULL, stringsAsFactors=FALSE)
}
ds_sum<-do.call(rbind,sumrows); write.csv(ds_sum,file.path(OUT,"pooled_summary.csv"),row.names=FALSE)
write.csv(do.call(rbind,snprows),file.path(OUT,"pooled_markers.csv"),row.names=FALSE)

## cross-location replication (SF & EF, per platform x trait)
reprows<-list()
for(pl in PLAT) for(tgt in TGT){ sf<-union_fdr(paste0("QTL_SF_",pl),tgt); ef<-union_fdr(paste0("QTL_EF_",pl),tgt); rep<-intersect(sf,ef)
  reprows[[length(reprows)+1]]<-data.frame(platform=pl,target=tgt,
    n_SF=length(sf),n_EF=length(ef),ld_SF=prune(sf),ld_EF=prune(ef),
    n_replicated=length(rep),ld_replicated=prune(rep),GmJAG1_replicated=as.integer(LN%in%rep),
    replicated_snps=paste(rep,collapse=";")) }
xrep<-do.call(rbind,reprows); write.csv(xrep,file.path(OUT,"cross_site_replication.csv"),row.names=FALSE)

## OBSERVED-TRAIT replication (ground truth, NOT the proxy): the readout on the measured trait.
## Reads the single observed-phenotype GWAS (QTL_*/Observed/<tgt>/QTL_Results/qtl_observed.csv).
fdr_obs <- function(ds,tgt) fdrm(file.path(QBASE,ds,"Observed",tgt,"QTL_Results","qtl_observed.csv"))
obsrows<-list()
for(pl in PLAT) for(tgt in TGT){ sf<-fdr_obs(paste0("QTL_SF_",pl),tgt); ef<-fdr_obs(paste0("QTL_EF_",pl),tgt)
  cb<-fdr_obs(paste0("QTL_BOTH_",pl),tgt); rep<-intersect(sf,ef)
  obsrows[[length(obsrows)+1]]<-data.frame(platform=pl,target=tgt,
    obs_SF=length(sf),obs_EF=length(ef),obs_combined=length(cb),
    obs_replicated=length(rep),obs_repl_LDpruned=prune(rep),GmJAG1_obs_replicated=as.integer(LN%in%rep),
    obs_SF_snps=paste(sf,collapse=";"),obs_replicated_snps=paste(rep,collapse=";")) }
obsrep<-do.call(rbind,obsrows); write.csv(obsrep,file.path(OUT,"observed_replication.csv"),row.names=FALSE)

cat("=== Pooled markers (union -> LD-pruned loci; GmJAG1 recovered) ===\n"); print(ds_sum,row.names=FALSE)
cat("\n=== Cross-location replication, PROXY (single-date base learners; anti-conservative) ===\n"); print(xrep[,c("platform","target","ld_SF","ld_EF","ld_replicated","GmJAG1_replicated")],row.names=FALSE)
cat("\n=== Cross-location replication, OBSERVED trait (ground truth) ===\n"); print(obsrep[,c("platform","target","obs_SF","obs_EF","obs_replicated","GmJAG1_obs_replicated","obs_replicated_snps")],row.names=FALSE)

cat("\nSaved -> results/genetics/pooled_markers/{pooled_summary,pooled_markers,cross_site_replication}.csv\n")
