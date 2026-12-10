###############################################################################
# 01_plot_accounting.R -- plot, line and check accounting
#
# QUESTION  How many plots and lines did each analysis use, and why do the counts differ from the trial totals?
#
# CHAIN     trial phenotype file (all plots incl. donor parents, secondary checks, fill)
#             -> harmonized plot set (what the pipeline ingested)
#             -> plots with a value for each target (what was modeled; growth-stage window/3/4 feature files)
#
# INPUTS (read only)
#   data/metadata/Soybean_LAI_Yield.csv           full trial phenotype table
#   data/processed/{SF,EF}_UAV_harmonized.csv     pipeline plot set (identical for SATELLITE)
#   data/model_inputs/MANIFEST.csv              plots per modeled cell (growth-stage window / growth-stage mean)
#   data/model_inputs/growth_stage_means/*_features.csv     modeled plot IDs (for line counts)
# OUTPUTS  results/prediction/plot_accounting/  accounting_plots.csv, accounting_genotypes.csv, accounting_genotypes_total.csv,
#          modeled_plot_ids.csv, trial_plots_not_harmonized.csv
###############################################################################
.code_dir <- local({
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
OUT <- res_dir("plot_accounting")

## ---- 1. trial phenotype table ---------------------------------------------------------------------
meta <- read.csv(file.path(IN_DATA, "metadata", "Soybean_LAI_Yield.csv"), stringsAsFactors = FALSE)
meta$BC3_ID <- as.character(meta$BC3_ID); meta$Line[is.na(meta$Line) | meta$Line == ""] <- "(blank)"
cat("Trial table rows:", nrow(meta), "\n"); print(table(meta$Location, meta$Line, useNA = "ifany"))

## ---- 2. harmonized plot set ------------------------------------------------------------------------
harm <- do.call(rbind, lapply(LOCATIONS, function(loc) {
  d <- read.csv(file.path(IN_DATA, "processed", paste0(loc, "_UAV_harmonized.csv")), stringsAsFactors = FALSE)
  p <- d[!duplicated(d$Plot_ID), c("Plot_ID", "Ortho_ID", "BC3_ID", "Line", "Spacing", "Leaf_type", "peak_lai", "yield")]
  p$BC3_ID <- as.character(p$BC3_ID); p$Location <- loc
  p$Line[is.na(p$Line) | p$Line == ""] <- "(blank)"
  p
}))
harm$is_check <- !is.na(harm$BC3_ID) & harm$BC3_ID == "LD11"
harm$has_lai  <- is.finite(harm$peak_lai); harm$has_yield <- is.finite(harm$yield)
harm$has_meta <- !is.na(harm$Spacing) & !is.na(harm$Leaf_type) & harm$Line != "(blank)"

## ---- 2b. which trial plots never reached the harmonized set? -----------------------------------------
meta$Plot_ID <- paste0(meta$Location, "_", meta$Ortho_ID)
meta$in_harmonized <- meta$Plot_ID %in% harm$Plot_ID
dropped <- meta[!meta$in_harmonized, ]
drop_tab <- as.data.frame(table(Location = dropped$Location, Line = dropped$Line))
drop_tab <- drop_tab[drop_tab$Freq > 0, ]
cat("Trial plots absent from harmonized set, by Line class:\n"); print(drop_tab, row.names = FALSE)
write.csv(dropped[, c("Location", "Plot_ID", "Loc_ID", "BC3_ID", "Line", "Spacing", "Leaf_type", "peak_lai", "yield")],
          file.path(OUT, "trial_plots_not_harmonized.csv"), row.names = FALSE)
# harmonized plots that have no metadata: are they in the trial file at all?
nometa_ids <- harm$Plot_ID[!harm$has_meta]
cat("Harmonized plots without metadata:", length(nometa_ids), "; present in trial file:", sum(nometa_ids %in% meta$Plot_ID), "\n")

## ---- 3. modeled sets from the feature files -----------------------------------------------------------
man <- read.csv(file.path(IN_DATA, "model_inputs", "MANIFEST.csv"), stringsAsFactors = FALSE)
mean_files <- man[man$step == "growth_stage_means", ]
modeled <- do.call(rbind, lapply(seq_len(nrow(mean_files)), function(i) {
  f <- read.csv(file.path(IN_DATA, "model_inputs", "growth_stage_means", mean_files$file[i]), stringsAsFactors = FALSE)
  data.frame(dataset = mean_files$dataset[i], target = mean_files$target[i], Plot_ID = f$Plot_ID, BC3_ID = as.character(f$BC3_ID),
             Spacing = f$Spacing, Leaf_type = f$Leaf_type, stringsAsFactors = FALSE)
}))
write.csv(modeled, file.path(OUT, "modeled_plot_ids.csv"), row.names = FALSE)
# modeled set is identical across platforms within site x target?
same_across_platforms <- all(sapply(split(modeled, list(modeled$target, sub("_.*", "", modeled$dataset))), function(s) {
  ids <- split(s$Plot_ID, s$dataset); length(unique(lapply(ids, sort))) == 1 }))
cat("Modeled plot set identical across platforms within site x target:", same_across_platforms, "\n")
# does the modeled set equal harmonized plots with a target value?
chk <- sapply(LOCATIONS, function(loc) sapply(TARGETS, function(tg) {
  a <- sort(unique(modeled$Plot_ID[modeled$dataset == paste0(loc, "_UAV") & modeled$target == tg]))
  b <- sort(harm$Plot_ID[harm$Location == loc & is.finite(harm[[tg]])])
  identical(a, b) }))
cat("Modeled set == harmonized plots with a target value:\n"); print(chk)

## ---- 4. accounting tables ------------------------------------------------------------------------------
acc <- do.call(rbind, lapply(LOCATIONS, function(loc) {
  m <- meta[meta$Location == loc, ]; h <- harm[harm$Location == loc, ]
  data.frame(location = loc,
    trial_plots_total          = nrow(m),
    trial_plots_by_line        = paste(names(table(m$Line)), table(m$Line), sep = "=", collapse = "; "),
    harmonized_plots           = nrow(h),
    harmonized_no_metadata     = sum(!h$has_meta),
    harmonized_check_plots     = sum(h$is_check),
    harmonized_nil_plots       = sum(!h$is_check & h$has_meta),
    plots_spacing_15in         = sum(h$Spacing == 15, na.rm = TRUE),
    plots_spacing_30in         = sum(h$Spacing == 30, na.rm = TRUE),
    plots_broad                = sum(h$Leaf_type == "Broad", na.rm = TRUE),
    plots_narrow               = sum(h$Leaf_type == "Narrow", na.rm = TRUE),
    missing_peak_lai           = sum(!h$has_lai),
    missing_yield              = sum(!h$has_yield),
    modeled_plots_peak_lai    = sum(h$has_lai),
    modeled_plots_yield       = sum(h$has_yield),
    modeled_plots_both        = sum(h$has_lai & h$has_yield),
    stringsAsFactors = FALSE)
}))
write.csv(acc, file.path(OUT, "accounting_plots.csv"), row.names = FALSE)

gen <- do.call(rbind, lapply(LOCATIONS, function(loc) {
  h <- harm[harm$Location == loc, ]
  g_all <- unique(h$BC3_ID[h$has_meta]); g_lai <- unique(h$BC3_ID[h$has_lai]); g_yld <- unique(h$BC3_ID[h$has_yield])
  nil <- function(g) sum(g != "LD11")
  data.frame(location = loc,
    genotypes_incl_check = length(g_all), nil_lines = nil(g_all),
    nil_lines_with_peak_lai = nil(g_lai), nil_lines_with_yield = nil(g_yld),
    nil_lines_2plots = sum(table(h$BC3_ID[h$has_meta & !h$is_check]) >= 2),
    nil_lines_1plot  = sum(table(h$BC3_ID[h$has_meta & !h$is_check]) == 1),
    nil_broad = length(unique(h$BC3_ID[h$has_meta & !h$is_check & h$Leaf_type == "Broad"])),
    nil_narrow = length(unique(h$BC3_ID[h$has_meta & !h$is_check & h$Leaf_type == "Narrow"])),
    stringsAsFactors = FALSE)
}))
sf_g <- unique(harm$BC3_ID[harm$Location == "SF" & harm$has_meta & !harm$is_check])
ef_g <- unique(harm$BC3_ID[harm$Location == "EF" & harm$has_meta & !harm$is_check])
gen_tot <- data.frame(nil_lines_union = length(union(sf_g, ef_g)), nil_lines_both_sites = length(intersect(sf_g, ef_g)),
                      nil_lines_SF_only = length(setdiff(sf_g, ef_g)), nil_lines_EF_only = length(setdiff(ef_g, sf_g)))
write.csv(gen, file.path(OUT, "accounting_genotypes.csv"), row.names = FALSE)
write.csv(gen_tot, file.path(OUT, "accounting_genotypes_total.csv"), row.names = FALSE)

print(acc[, c("location","trial_plots_total","harmonized_plots","harmonized_no_metadata","harmonized_check_plots","missing_peak_lai","missing_yield","modeled_plots_peak_lai","modeled_plots_yield")], row.names = FALSE)
print(gen, row.names = FALSE); print(gen_tot, row.names = FALSE)
