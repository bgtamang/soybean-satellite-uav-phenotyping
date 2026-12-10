## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# LD blocks: within-chromosome pairwise LD pruning at r2 >= 0.5
# (equivalent to PLINK --indep-pairwise).
# Produces a block partition (one block = one independent representative + the
# markers pruned to it, all on the SAME chromosome). Output: ld_blocks_standard.csv
# (columns: snp, block_id, chr, bp, is_rep) -- same shape the consumers expect.
# =============================================================================
ROOT <- .rs_root
QBASE<- file.path(ROOT,"results", "genetics", "gwas"); ENS<-file.path(ROOT,"results", "genetics", "gwas", "ld_analysis")
g<-read.csv(file.path(QBASE,"ld_analysis/numeric_genotype.csv"),check.names=FALSE)
ind<-setdiff(colnames(g),c("SNP_ID","Chr","bp","Allele_1","Allele_2","MAF","het_rate"))
GT<-as.matrix(g[,ind]); rownames(GT)<-g$SNP_ID
chrv<-setNames(g$Chr,g$SNP_ID); mafv<-setNames(g$MAF,g$SNP_ID); bpv<-setNames(g$bp,g$SNP_ID); SNP<-g$SNP_ID
R2<-suppressWarnings(cor(t(GT),use="pairwise.complete.obs"))^2; diag(R2)<-0

rows<-list(); bid<-0
for(ch in sort(unique(chrv))){
  s<-SNP[chrv==ch]; s<-s[order(-mafv[s])]   # most-informative first
  reps<-character(0); assign<-setNames(rep(NA_integer_,length(s)),s)
  for(m in s){ conf<-NA
    for(rp in reps) if(!is.na(R2[m,rp]) && R2[m,rp]>=0.5){ conf<-rp; break }
    if(is.na(conf)){ bid<-bid+1; reps<-c(reps,m); attr(reps,paste0("bid_",m))<-bid; assign[m]<-bid }
    else assign[m]<- assign[conf] }
  for(m in s) rows[[length(rows)+1]]<-data.frame(snp=m, block_id=assign[m], chr=ch, bp=bpv[m],
    is_rep=as.integer(m%in%reps), row.names=NULL)
}
B<-do.call(rbind,rows); B<-B[order(B$chr,B$bp),]
write.csv(B, file.path(ENS,"ld_blocks_standard.csv"), row.names=FALSE)
cat(sprintf("standard LD blocks: %d markers -> %d independent blocks across %d chromosomes; cross-chr blocks=%d\n",
  nrow(B), length(unique(B$block_id)), length(unique(B$chr)),
  sum(tapply(B$chr,B$block_id,function(x)length(unique(x)))>1)))
cat("GmJAG1 (SNP1293) block:", B$block_id[B$snp=="SNP1293"], " | markers in it:",
  paste(B$snp[B$block_id==B$block_id[B$snp=="SNP1293"]],collapse=","), "\n")
cat("Saved -> results/genetics/gwas/ld_analysis/ld_blocks_standard.csv\n")
