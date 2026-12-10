# agreement_tables.R -- agreement between UAV and satellite plot values (4 spectral bands, 11 vegetation indices).
#
# Per site (EF, SF) and UAV date, over the plots whose satellite date is at most 5 days away: the Pearson correlation
# of the UAV and satellite plot means with its p-value, and the R-squared and RMSE of a linear fit of the satellite
# mean on the UAV mean. Then the mean, SD, SE, minimum and maximum of that R-squared per band and per index (MTCI
# left out) over both sites and all dates.
#
# Reads  EF_UAV_Satellite_aligned_cleaned.csv and SF_UAV_Satellite_aligned_cleaned.csv in
#        figures/prediction/Figure2/sources/ and writes three tables to the same folder:
#          all_correlations_summary.csv         spectral bands, one row per site and date
#          all_index_correlations_summary.csv   vegetation indices, one row per site and date
#          Combined_R2_summary_statistics.csv   R-squared per band and per index
#
# Run from the repository folder (the one that holds code/, data/ and outputs/), or set RS_ROOT to it:
#   Rscript code/prediction/agreement_tables.R

## Repository root: the folder that holds code/, data/ and outputs/, found from the working directory or its
## parents, or set with the environment variable RS_ROOT.
.rs_root <- function() {
  is_root <- function(d) all(dir.exists(file.path(d, c("code", "data", "outputs"))))
  env <- Sys.getenv("RS_ROOT", unset = "")
  if (nzchar(env) && is_root(env)) return(normalizePath(env))
  d <- normalizePath(getwd())
  for (i in 1:6) {
    if (is_root(d)) return(d)
    d <- dirname(d)
  }
  stop("Cannot find the repository folder (with code/, data/ and outputs/). Run from it, or set RS_ROOT.")
}
SRC <- file.path(.rs_root(), "figures", "prediction", "Figure2", "sources")

sites <- lapply(c(EF = "EF", SF = "SF"),
                function(s) read.csv(file.path(SRC, paste0(s, "_UAV_Satellite_aligned_cleaned.csv"))))

## UAV (row 1) and satellite (row 2) column of each variable
bands   <- sapply(c("Red", "Green", "NIR", "Red_edge"),
                  function(v) c(paste0("MS_", v, "_Mean"), paste0("Satellite_Satellite_", v, "_Mean")))
indices <- sapply(c("NDVI", "GNDVI", "NDRE", "NGRDI", "SAVI", "MSAVI", "MTCI", "CIgreen", "CIrededge", "OSAVI", "RGRI"),
                  function(v) c(paste0(v, "_MS_Mean"), paste0("Satellite_", v, "_Satellite_Mean")))

## One row per UAV date with at least 10 plots that have both values and dates at most 5 days apart.
## Filename is a name for the row's scatter plot; no plot is written.
agreement <- function(site, var, uav, sat) {
  d <- sites[[site]]
  d <- na.omit(d[which(abs(d$DAP_difference) <= 5), c("Plot_ID", uav, sat, "DAP_difference", "DAP")])
  do.call(rbind, lapply(sort(unique(d$DAP)), function(dap) {
    x <- d[d$DAP == dap, ]
    if (nrow(x) < 10) return(NULL)
    ct  <- cor.test(x[[uav]], x[[sat]])
    fit <- lm(x[[sat]] ~ x[[uav]])
    data.frame(Location = site, Variable = var, DAP = dap, N_obs = nrow(x), Correlation = unname(ct$estimate),
               R_squared = summary(fit)$r.squared, P_value = ct$p.value, RMSE = sqrt(mean(residuals(fit)^2)),
               Mean_DAP_diff = mean(abs(x$DAP_difference)),
               Filename = sprintf("correlation_DAP_%03d_n%d_r%.3f.png", dap, nrow(x), ct$estimate))
  }))
}

## All variables of EF, then of SF
agreement_table <- function(pairs, label) {
  grid <- expand.grid(var = colnames(pairs), site = names(sites), stringsAsFactors = FALSE)
  out  <- do.call(rbind, Map(function(s, v) agreement(s, v, pairs[1, v], pairs[2, v]), grid$site, grid$var))
  names(out)[names(out) == "Variable"] <- label
  out
}

## The index table is stored as a spreadsheet program saves it: a number that R writes in scientific notation keeps
## three significant digits (1.74E-83), any other number at most 11 characters besides its sign (-0.433780672).
sheet_text <- function(x) {
  sci <- grepl("e", vapply(x, format, "", digits = 15))
  dec <- pmax(0, 10 - pmax(1, floor(log10(abs(x))) + 1))   # decimals that fit in 11 characters
  out <- sprintf("%.*f", dec, x)
  out[dec > 0] <- sub("\\.?0+$", "", out[dec > 0])
  out[sci] <- sprintf("%.2E", x[sci])
  out
}

write.csv(agreement_table(bands, "Band"), file.path(SRC, "all_correlations_summary.csv"), row.names = FALSE)
index <- agreement_table(indices, "Index")
num <- vapply(index, is.numeric, NA)
index[num] <- lapply(index[num], sheet_text)
write.csv(index, file.path(SRC, "all_index_correlations_summary.csv"), row.names = FALSE, quote = FALSE)

## R-squared per band and per index (MTCI left out), from the values as stored in the two tables above
spec <- read.csv(file.path(SRC, "all_correlations_summary.csv"))
vi   <- read.csv(file.path(SRC, "all_index_correlations_summary.csv"))
vi   <- vi[vi$Index != "MTCI", ]
r2   <- rbind(data.frame(Type = "Spectral Band", Variable = spec$Band, R2 = spec$R_squared),
              data.frame(Type = "Vegetation Index", Variable = vi$Index, R2 = vi$R_squared))
keys <- unique(r2[order(r2$Type, r2$Variable, method = "radix"), c("Type", "Variable")])
combined <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  v <- r2$R2[r2$Type == keys$Type[i] & r2$Variable == keys$Variable[i]]
  data.frame(keys[i, ], n = length(v), mean_R2 = mean(v), sd_R2 = sd(v), se_R2 = sd(v) / sqrt(length(v)),
             min_R2 = min(v), max_R2 = max(v))
}))
combined$Variable[combined$Variable == "Red_edge"] <- "Red Edge"
write.csv(combined, file.path(SRC, "Combined_R2_summary_statistics.csv"), row.names = FALSE)

cat("Wrote the three agreement tables to figures/prediction/Figure2/sources/\n")
