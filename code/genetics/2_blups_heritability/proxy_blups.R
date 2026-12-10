## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# Line BLUPs and heritability of the multi-date proxy and of ground-truth peak LAI.
# Per platform (UAV, SATELLITE): from the proxy (mean of the 50 repeats) and the observed value of each plot, fit
#   across sites (joint analysis): value ~ Location*Spacing + (1|Line) + (1|Line:Env), lines grown in at least two environments
#   within a site                : value ~ Spacing + (1|Line)
# and keep one BLUP per line (EN_* = proxy, obs_* = ground truth) for SF, EF and combined (= across sites).
# The recurrent-parent check LD11-2170 (non-numeric BC3_ID) is a design check, not a member of the mapping
# population, and is excluded from the models. Cullis heritability: H2 = 1 - mean(PEV) / line variance.
# Input : results/genetics/multi_date_proxy/predictions/{site}_{platform}_peak_lai_proxies50.csv
#         data/processed/{site}_{platform}_harmonized.csv   (plot to line and row-spacing map)
# Output: results/genetics/proxy_blups/blups_{platform}_peak_lai.csv, blups_h2_summary.csv
# =============================================================================
suppressPackageStartupMessages(library(lme4))
ROOT <- .rs_root
PROC <- file.path(ROOT,"data", "processed"); PRED <- file.path(ROOT,"results", "genetics", "multi_date_proxy", "predictions")
OUT  <- file.path(ROOT,"results", "genetics", "proxy_blups"); dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
EXCLUDE_CHECK <- TRUE   # drop the recurrent-parent check (non-numeric BC3_ID) from all BLUP models
PLATFORMS <- c("UAV","SATELLITE"); TARGETS <- "peak_lai"

## per-plot table for one site: Plot_ID, BC3_ID, Spacing, Location, en, obs
site_tab <- function(ds, tgt, loc) {
  P <- read.csv(file.path(PRED, sprintf("%s_%s_proxies50.csv", ds, tgt)), check.names=FALSE)
  en <- rowMeans(P[, grep("^en_r", names(P)), drop=FALSE], na.rm=TRUE)
  harm <- read.csv(file.path(PROC, paste0(ds,"_harmonized.csv"))); map <- unique(harm[,c("Plot_ID","BC3_ID","Spacing")])
  d <- merge(data.frame(Plot_ID=P$Plot_ID, en=en, obs=P$observed), map, by="Plot_ID")
  d$Location <- loc; d <- d[is.finite(d$en) & !is.na(d$BC3_ID) & !is.na(d$Spacing), ]
  if (EXCLUDE_CHECK) { is_chk <- !grepl("^[0-9]+$", as.character(d$BC3_ID))
    if (any(is_chk)) cat(sprintf("  %s: dropping %d check plots (%s)
", ds, sum(is_chk), paste(unique(d$BC3_ID[is_chk]), collapse=","))); d <- d[!is_chk, ] }
  d
}

## BLUP genotype values (same models as single_date_blups.R):
##   cross-location/combined: y ~ Location*Spacing + (1|BC3_ID) + (1|BC3_ID:Env),
##                            Env = interaction(Location, Spacing), multi-environment genotypes only
##   per-location:            y ~ Spacing + (1|BC3_ID)
##   H2_Cullis = 1 - mean(PEV)/var_geno ; bobyqa optimizer.
blup_vals <- function(d, resp) {
  d <- d[is.finite(d[[resp]]), ]; d$BC3_ID <- factor(as.character(d$BC3_ID))
  d$Spacing <- factor(as.character(d$Spacing)); n_spac <- nlevels(d$Spacing)
  n_loc <- if ("Location" %in% names(d)) length(unique(d$Location)) else 1
  if (n_loc > 1) {
    d$Location <- factor(as.character(d$Location))
    d$Env <- interaction(d$Location, d$Spacing, drop=TRUE)
    ec <- tapply(as.character(d$Env), as.character(d$BC3_ID), function(e) length(unique(e)))
    multi <- names(ec)[ec >= 2]
    if (length(multi) >= 20) d <- d[as.character(d$BC3_ID) %in% multi, ]
    d$BC3_ID <- factor(as.character(d$BC3_ID)); d$Env <- interaction(d$Location, d$Spacing, drop=TRUE)
    n_env <- nlevels(d$Env)
    form <- if (n_env>1 && n_spac>1) sprintf("%s ~ Location*Spacing + (1|BC3_ID) + (1|BC3_ID:Env)", resp)
            else if (n_env>1)        sprintf("%s ~ Location + (1|BC3_ID) + (1|BC3_ID:Env)", resp)
            else                     sprintf("%s ~ Location + (1|BC3_ID)", resp)
  } else {
    form <- if (n_spac>1) sprintf("%s ~ Spacing + (1|BC3_ID)", resp) else sprintf("%s ~ 1 + (1|BC3_ID)", resp)
  }
  fit <- tryCatch(suppressWarnings(lmer(as.formula(form), d, REML=TRUE,
    control=lmerControl(optimizer="bobyqa", optCtrl=list(maxfun=1e5),
      check.conv.singular="ignore", check.nobs.vs.nlev="ignore", check.nobs.vs.nRE="ignore"))),
    error=function(e) NULL)
  if (is.null(fit)) return(NULL)
  re <- ranef(fit, condVar=TRUE)$BC3_ID; bl <- setNames(fixef(fit)[1]+re[,1], paste0("BC3_", rownames(re)))
  pev <- as.numeric(attr(re,"postVar")[1,1,]); vc <- as.data.frame(VarCorr(fit)); vgg <- vc$vcov[vc$grp=="BC3_ID"]
  h2 <- if (length(vgg) && vgg>0) max(0,min(1,1-mean(pev,na.rm=TRUE)/vgg)) else NA
  list(blup=bl, h2=h2, n=nlevels(d$BC3_ID))
}

cat(sprintf("%-10s %-9s %-8s | %5s %5s | h2_EN h2_obs\n","platform","trait","scope","nLine","nPlot"))
hsum <- list()
for (pl in PLATFORMS) for (tgt in TARGETS) {
  sf <- site_tab(paste0("SF_",pl), tgt, "SF"); ef <- site_tab(paste0("EF_",pl), tgt, "EF")
  comb <- rbind(sf, ef)
  fits <- list(combined=comb, SF=sf, EF=ef)
  cols <- list()
  for (scope in names(fits)) {
    d <- fits[[scope]]
    en <- blup_vals(d, "en"); ob <- blup_vals(d, "obs")
    if (!is.null(en)) cols[[paste0("EN_",scope)]] <- en$blup
    if (!is.null(ob)) cols[[paste0("obs_",scope)]] <- ob$blup
    cat(sprintf("%-10s %-9s %-8s | %5s %5s | %.3f %.3f\n", pl, tgt, scope,
        if(!is.null(en)) en$n else NA, nrow(d), if(!is.null(en)) en$h2 else NA, if(!is.null(ob)) ob$h2 else NA))
    hsum[[length(hsum)+1]] <- data.frame(platform=pl, target=tgt, scope=scope,
      h2_EN=round(if(!is.null(en))en$h2 else NA,3), h2_obs=round(if(!is.null(ob))ob$h2 else NA,3))
  }
  lines <- sort(unique(unlist(lapply(cols, names))))
  M <- data.frame(BC3_ID=lines); for (cn in names(cols)) M[[cn]] <- cols[[cn]][lines]
  write.csv(M, file.path(OUT, sprintf("blups_%s_%s.csv", pl, tgt)), row.names=FALSE)
}
write.csv(do.call(rbind,hsum), file.path(OUT,"blups_h2_summary.csv"), row.names=FALSE)
cat("\nSaved per-line BLUPs -> results/genetics/proxy_blups/blups_<platform>_<trait>.csv\n")
