## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# Marker-effect concordance -- does the multi-date proxy reproduce ground-truth marker
# effect sizes? GWAS (per-marker REML Wald) the EN proxy BLUP and the observed BLUP
# (combined/SF/EF) per platform x trait; correlate per-marker betas.
# PRIMARY: across ALL 166 markers (no selection -> no winner's curse), Pearson +
#   Spearman, with the Ln region removed step by step (genome-wide robustness).
# SECONDARY: across the EN-FDR-significant subset (selection-conditioned -- the
#   convention; reported with n so the bias is visible).
# Saves correlation summary, per-marker betas, and the GT-vs-EN beta scatter.
# =============================================================================
suppressPackageStartupMessages(library(rrBLUP))
ROOT  <- .rs_root
QBASE <- file.path(ROOT,"results", "genetics", "gwas"); BL <- file.path(ROOT,"results", "genetics", "proxy_blups")
OUT<-file.path(ROOT,"results/genetics/marker_correlation")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
PLAT <- c("UAV","SATELLITE"); TGT <- "peak_lai"; SC <- c("combined","SF","EF")

g <- read.csv(file.path(QBASE,"ld_analysis/numeric_genotype.csv"), check.names=FALSE)
ind <- setdiff(colnames(g),c("SNP_ID","Chr","bp","Allele_1","Allele_2","MAF","het_rate")); keep<-which(g$MAF>=0.05)
G <- t(as.matrix(g[keep,ind])); colnames(G)<-g$SNP_ID[keep]; SNP<-g$SNP_ID[keep]
ldb <- read.csv(file.path(ROOT,"results", "genetics", "gwas", "ld_analysis", "ld_blocks_standard.csv")); chrc<-setNames(ldb$chr,ldb$snp)  # standard within-chr LD pruning
ln_core <- ldb$snp[ldb$block_id == ldb$block_id[ldb$snp=="SNP1293"]]; gm20 <- ldb$snp[ldb$chr==20]  # ln_core = GmJAG1's LD block

# GWAS returning per-marker beta (per-marker REML Wald)
gwas_beta <- function(bl,K){ ids<-Reduce(intersect,list(names(bl),rownames(K),rownames(G))); if(length(ids)<30) return(setNames(rep(NA_real_,length(SNP)),SNP))
  y<-bl[ids]; KK<-K[ids,ids]; Gi<-G[ids,,drop=FALSE]; b<-rep(NA_real_,ncol(Gi))
  for(i in seq_len(ncol(Gi))){ x<-Gi[,i]; ok<-!is.na(x)&x%in%c(0,1,2); if(sum(ok)<30||length(unique(x[ok]))<2) next
    X<-cbind(1,x[ok]); ms<-tryCatch(mixed.solve(y[ok],X=X,K=KK[ok,ok],method="REML"),error=function(e)NULL); if(is.null(ms)||length(ms$beta)<2) next; b[i]<-ms$beta[2] }
  setNames(b,SNP) }
scope_ds <- function(sc,pl) paste0(c(combined="QTL_BOTH_",SF="QTL_SF_",EF="QTL_EF_")[[sc]], pl)
# union FDR set for a cell = SNPs FDR<0.05 in any model x timepoint (lambda<2), from source
cln<-function(x){x<-as.character(x);if(is.na(x)||x%in%c("NA","nan","","None","NaN"))""else x}; istrue<-function(v)toupper(trimws(as.character(v)))=="TRUE"
fdrm<-function(fp){if(!file.exists(fp))return(character(0));d<-read.csv(fp,stringsAsFactors=FALSE);if(!"sig_fdr"%in%names(d))return(character(0));d$marker[sapply(d$sig_fdr,istrue)]}
union_fdr<-function(ds,tgt){dp<-file.path(QBASE,ds);sp<-file.path(dp,"Summary","qtl_comparison_all_models.csv");if(!file.exists(sp))return(character(0))
  s<-read.csv(sp,stringsAsFactors=FALSE);s<-s[s$target==tgt & s$kind=="single_date",];s<-s[is.finite(suppressWarnings(as.numeric(s$lambda)))&as.numeric(s$lambda)<2,]
  u<-character(0);for(i in seq_len(nrow(s)))u<-union(u,fdrm(file.path(dp,"single_date",tgt,cln(s$timepoint[i]),"QTL_Results",paste0("qtl_",s$model[i],".csv"))));u}
co <- function(a,b,keep,method){ a<-a[keep]; b<-b[keep]; ok<-is.finite(a)&is.finite(b); if(sum(ok)<5) return(NA); round(cor(a[ok],b[ok],method=method),3) }

rows<-list(); betas<-list()
for(pl in PLAT) for(tgt in TGT){ B<-read.csv(file.path(BL,sprintf("blups_%s_%s.csv",pl,tgt)))
  for(sc in SC){ en<-setNames(B[[paste0("EN_",sc)]],B$BC3_ID); en<-en[is.finite(en)]; ob<-setNames(B[[paste0("obs_",sc)]],B$BC3_ID); ob<-ob[is.finite(ob)]
    K<-readRDS(file.path(QBASE,scope_ds(sc,pl),"Kinship","kinship_matrix.rds")); be<-gwas_beta(en,K); bo<-gwas_beta(ob,K)
    enfdr<-intersect(union_fdr(scope_ds(sc,pl),tgt), SNP)
    rows[[length(rows)+1]]<-data.frame(platform=pl,target=tgt,scope=sc,
      r_all=co(bo,be,SNP,"pearson"), rho_all=co(bo,be,SNP,"spearman"),
      r_no1293=co(bo,be,setdiff(SNP,"SNP1293"),"pearson"), r_noLn=co(bo,be,setdiff(SNP,ln_core),"pearson"), r_noGm20=co(bo,be,setdiff(SNP,gm20),"pearson"),
      n_unionFDR=length(enfdr), r_unionFDR=co(bo,be,enfdr,"pearson"), rho_unionFDR=co(bo,be,enfdr,"spearman"),
      GT_beta_Ln=round(bo["SNP1293"],3), EN_beta_Ln=round(be["SNP1293"],3))
    betas[[length(betas)+1]]<-data.frame(platform=pl,target=tgt,scope=sc,marker=SNP,chr=chrc[SNP],GT_beta=round(bo,4),EN_beta=round(be,4),EN_fdr=SNP%in%enfdr)
  } }
df<-do.call(rbind,rows); write.csv(df,file.path(OUT,"marker_corr_summary.csv"),row.names=FALSE)
B<-do.call(rbind,betas); write.csv(B,file.path(OUT,"per_marker_betas.csv"),row.names=FALSE)
cat("GT-vs-EN marker beta correlation -- ALL markers (Pearson r_all/Spearman rho_all; Ln-removal gradient) vs union-FDR subset (r_unionFDR/rho_unionFDR, n_unionFDR):\n\n")
print(df[,c("platform","target","scope","r_all","rho_all","r_noLn","r_noGm20","n_unionFDR","r_unionFDR","rho_unionFDR")],row.names=FALSE)

cat("Saved -> results/genetics/marker_correlation/{marker_corr_summary.csv, per_marker_betas.csv}\n")
