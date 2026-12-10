###############################################################################
# 03_pixel_size.R -- pixel size of every UAV flight and satellite acquisition, from pixel counts and plot outlines
#   The extraction counts the pixels whose centers fall inside a plot outline (terra::extract(touches = FALSE), no edge
#   buffer; code/imagery_pipeline/00_image_processing/00a_extract_satellite.R), so one pixel covers outline area /
#   pixel count. On the four dates with Figure 2A image crops (UAV 26-27 July and 23 August, satellite 26 July and
#   22 August) the estimate agrees within 3% with the crop's own raster resolution (checked below).
# Output: results/prediction/pixel_size/gsd_by_date.csv (one row per acquisition), outline_areas.csv (one row per plot),
#         crop_raster_resolution.csv (raster resolution of the Figure 2A crops)
###############################################################################
.code_dir <- local({ a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1]); f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".") })
source(file.path(.code_dir, "00_setup.R")); suppressPackageStartupMessages(library(sf))
OUTD <- res_dir("pixel_size"); GRID <- file.path(ROOT, "figures", "prediction", "Figure2", "sources", "panelA", "grids")
CROP <- file.path(ROOT, "figures", "prediction", "Figure2", "sources", "panelA", "crops")
MOD <- read.csv(file.path(ROOT, "results", "prediction", "plot_accounting", "modeled_plot_ids.csv"), stringsAsFactors = FALSE)

## ---- outline area of every plot (m2, UTM 16N) ----------------------------------------------------------------------------------
## The extraction numbers plots by their row in the outline file (terra::extract ID), and the plot-ID mapping lists them in that
## order. Three SoyFACE labels (P_R 15_15-15_17) occur twice, so the join is by row, not by label. Of the four outline files kept
## per site (Figure 2A sources), all hold the same outlines, and all but the Energy Farm UAV file of 23 August keep the mapping's
## row order; areas are taken from one that does. The pixel-count test below confirms the plot numbering on every date.
AREA <- do.call(rbind, lapply(c("SF", "EF"), function(loc) {
  map <- read.csv(file.path(IN_DATA, "metadata", paste0(loc, "_plot_id_mapping.csv")), stringsAsFactors = FALSE)
  map <- map[order(map$Sequential_ID), ]; stopifnot(identical(map$Sequential_ID, seq_len(nrow(map))))
  gd <- list.files(GRID, paste0("^", loc, "_"), full.names = TRUE); stopifnot(length(gd) == 4)
  g <- lapply(gd, function(d) st_read(list.files(d, "[.]shp$", full.names = TRUE)[1], quiet = TRUE))
  ar <- lapply(g, function(s) as.numeric(st_area(st_transform(s, 32616)))); stopifnot(all(lengths(ar) == nrow(map)))
  ref <- which(vapply(g, function(s) identical(as.character(s$P_R), as.character(map$P_R)), TRUE)); stopifnot(length(ref) >= 3)
  stopifnot(all(vapply(ar[ref], function(a) max(abs(a - ar[[ref[1]]])), 1) < 0.001),         # files in the mapping's order: identical outlines
            all(vapply(ar, function(a) max(abs(sort(a) - sort(ar[[ref[1]]]))), 1) < 0.1))    # the edited EF UAV 23 August copy: within 0.1 m2
  h <- read.csv(file.path(IN_DATA, "processed", paste0(loc, "_UAV_harmonized.csv")), stringsAsFactors = FALSE)
  h <- h[!duplicated(h$Plot_ID), c("Plot_ID", "Ortho_ID", "Spacing")]
  z <- merge(data.frame(plot_id = map$Sequential_ID, area = ar[[ref[1]]]), h, by.x = "plot_id", by.y = "Ortho_ID")
  stopifnot(!any(is.na(z$Spacing) & z$Plot_ID %in% MOD$Plot_ID)); z <- z[!is.na(z$Spacing), ]   # no spacing = not modeled
  stopifnot(all(z$Spacing %in% c(15, 30)), all(tapply(z$area, z$Spacing, median)[c("15", "30")] > c(2.5, 5.5)))  # 38- vs 76-cm outlines
  data.frame(location = loc, Plot_ID = z$Plot_ID, plot_id = z$plot_id, spacing_cm = ifelse(z$Spacing == 30, 76, 38), area_m2 = z$area)
}))
AREA$modeled <- AREA$Plot_ID %in% MOD$Plot_ID
stopifnot(sum(AREA$modeled & AREA$location == "SF") == 317, sum(AREA$modeled & AREA$location == "EF") == 233)
write.csv(AREA, file.path(OUTD, "outline_areas.csv"), row.names = FALSE)

## ---- pixel size of each acquisition: median over the modeled plots of sqrt(outline area / pixels inside it) ------------------
EXT <- file.path(IN_OUTPUTS, "extraction")
rows <- list()
for (loc in c("SF", "EF")) for (pl in c("UAV", "Satellite")) {
  fs <- list.files(file.path(EXT, loc, pl), "^outlier_stats_.*[.]csv$", full.names = TRUE)
  for (f in fs) {
    d <- read.csv(f, stringsAsFactors = FALSE); d <- merge(d, AREA[AREA$location == loc & AREA$modeled, ], by = "plot_id")
    d <- d[d$n_original > 0, ]; side <- sqrt(d$area_m2 / d$n_original)                        # m
    stopifnot(cor(log(d$n_original), log(d$area_m2)) > 0.97)          # pixels follow the outline areas: plot i is outline i on this date
    dt <- sub(".*_(\\d+)_(\\d+)_(\\d+)[.]csv$", "20\\3-\\1-\\2", basename(f)); dt <- format(as.Date(dt, "%Y-%m-%d"))
    rows[[length(rows) + 1]] <- data.frame(platform = pl, location = loc, file = basename(f), date = dt, n_plots = nrow(d),
      median_px_76cm = median(d$n_original[d$spacing_cm == 76]), median_px_38cm = median(d$n_original[d$spacing_cm == 38]),
      gsd_cm_median = 100 * median(side), gsd_cm_q10 = 100 * unname(quantile(side, 0.1)), gsd_cm_q90 = 100 * unname(quantile(side, 0.9)))
  }
}
G <- do.call(rbind, rows); G <- G[order(G$platform, G$location, G$date), ]
stopifnot(sum(G$platform == "UAV" & G$location == "SF") == 26, sum(G$platform == "UAV" & G$location == "EF") == 11,
          sum(G$platform == "Satellite") == 12)

## ---- check against the raster resolution of the Figure 2A crops -------------------------------------------------------------
crop_dims <- function(f) { r <- terra::rast(f); rr <- terra::res(r)
  if (terra::is.lonlat(r)) { lat <- mean(as.vector(terra::ext(r))[3:4]); rr <- rr * c(111320 * cos(lat * pi / 180), 110574) }  # degrees -> m
  100 * rr }                                                                                # cm, east-west and north-south
crop_side <- function(f) sqrt(prod(crop_dims(f)))                                           # cm, side of a square of the same area
CHK <- data.frame(location = c("SF", "SF", "EF", "EF", "SF", "SF", "EF", "EF"), platform = rep(c("UAV", "Satellite"), each = 4),
  date = c("2024-07-26", "2024-08-23", "2024-07-27", "2024-08-23", "2024-07-26", "2024-08-22", "2024-07-26", "2024-08-22"),
  crop = c("SF_76_jul_uav_ms.tif", "SF_76_aug_uav_ms.tif", "EF_76_jul_uav_ms.tif", "EF_76_aug_uav_ms.tif",
           "SF_76_jul_sat.tif", "SF_76_aug_sat.tif", "EF_76_jul_sat.tif", "EF_76_aug_sat.tif"))
CHK$crop_cm <- vapply(file.path(CROP, CHK$crop), crop_side, 1)
CHK$crop_ew_cm <- vapply(file.path(CROP, CHK$crop), function(f) crop_dims(f)[1], 1); CHK$crop_ns_cm <- vapply(file.path(CROP, CHK$crop), function(f) crop_dims(f)[2], 1)
CHK$estimate_cm <- vapply(seq_len(nrow(CHK)), function(i) G$gsd_cm_median[G$location == CHK$location[i] & G$platform == CHK$platform[i] & G$date == CHK$date[i]], 1)
CHK$ratio <- CHK$estimate_cm / CHK$crop_cm
print(CHK, digits = 3)
stopifnot(all(abs(CHK$ratio - 1) < 0.03))
G$crop_check_cm <- NA_real_
for (i in seq_len(nrow(CHK))) G$crop_check_cm[G$location == CHK$location[i] & G$platform == CHK$platform[i] & G$date == CHK$date[i]] <- CHK$crop_cm[i]
G$note <- "pixel size = sqrt(outline area / pixels inside the outline), median over the modeled plots; crop_check_cm = raster resolution of the Figure 2A crop on that date"
write.csv(G, file.path(OUTD, "gsd_by_date.csv"), row.names = FALSE)
write.csv(CHK, file.path(OUTD, "crop_raster_resolution.csv"), row.names = FALSE)
for (k in split(G, paste(G$platform, G$location))) cat(sprintf("%-9s %s: median %.2f cm (range %.2f-%.2f) over %d acquisitions\n", k$platform[1], k$location[1],
  median(k$gsd_cm_median), min(k$gsd_cm_median), max(k$gsd_cm_median), nrow(k)))
cat("Wrote", file.path(OUTD, "gsd_by_date.csv"), "\n")
