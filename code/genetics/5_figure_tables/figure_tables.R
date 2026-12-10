## project folder = the folder that holds code/ and data/ (run from inside it, or set RS_ROOT)
.rs_root <- local({ cand <- c(Sys.getenv("RS_ROOT"), getwd(), dirname(getwd()), dirname(dirname(getwd())), dirname(dirname(dirname(getwd()))))
  d <- cand[nzchar(cand) & dir.exists(file.path(cand, "code")) & dir.exists(file.path(cand, "data"))]; if (!length(d)) stop("Set RS_ROOT to the folder that holds code/ and data/"); normalizePath(d[1], winslash = "/") })
# =============================================================================
# figure_tables.R -- the table behind fig. S2: seasonal course of the plot band values, satellite and UAV, both sites
#
# Per-plot band means from the harmonized extraction, i.e. the same values the prediction models used. For each site,
# platform and acquisition date: mean, SD and number of plots of each of the four bands shared by the two platforms. Plot
# counts are taken from the data (all imaged plots, check plots included). Acquisitions are numbered TP01, TP02, ... in date
# order within each site and platform. Values are in sensor units: satellite = scaled digital numbers of the delivered
# product, UAV = Pix4Dfields band output. Neither is physical reflectance; features were standardized within platform before
# modeling.
#
# Input : data/processed/{SF,EF}_{UAV,SATELLITE}_harmonized.csv  (columns Date, <Band>_Mean)
# Output: figures/genetics/Supplementary/figS2_reflectance_data.csv  (site, platform, band, tp, date, n, mean, sd)
# Run   : Rscript code/genetics/5_figure_tables/figure_tables.R
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
ROOT <- .rs_root
RAW  <- file.path(ROOT, "data", "processed")
OUT  <- file.path(ROOT, "figures", "genetics", "Supplementary"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

BANDS <- c(Green = "Green_Mean", Red = "Red_Mean", `Red edge` = "Red_edge_Mean", NIR = "NIR_Mean")
SITES <- c("SF", "EF"); PLATS <- c(SATELLITE = "Satellite", UAV = "UAV")

parse_date <- function(x) as.Date(sub("^[A-Z]+_", "", x), format = "%m-%d-%y")

## ---- summarize: mean and SD of each band across plots, per acquisition ----
summ <- bind_rows(lapply(SITES, function(s) bind_rows(lapply(names(PLATS), function(p) {
  d <- read.csv(file.path(RAW, sprintf("%s_%s_harmonized.csv", s, p)), stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(all(BANDS %in% names(d)), "Date" %in% names(d))
  d$date <- parse_date(d$Date); stopifnot(!any(is.na(d$date)))
  dates <- sort(unique(d$date)); tp <- setNames(sprintf("TP%02d", seq_along(dates)), as.character(dates))
  bind_rows(lapply(names(BANDS), function(b) {
    v <- d[[BANDS[b]]]
    d %>% mutate(value = v) %>% group_by(date) %>%
      summarise(mean = mean(value, na.rm = TRUE), sd = sd(value, na.rm = TRUE), n = sum(is.finite(value)), .groups = "drop") %>%
      mutate(site = s, platform = PLATS[[p]], band = b, tp = tp[as.character(date)])
  }))
}))))
summ$band <- factor(summ$band, levels = names(BANDS))
write.csv(summ %>% select(site, platform, band, tp, date, n, mean, sd) %>% arrange(site, platform, band, date),
          file.path(OUT, "figS2_reflectance_data.csv"), row.names = FALSE)

## ---- check: the number of dates as stated in the Methods (dates and plots per site and platform printed) ----
chk <- summ %>% distinct(site, platform, date, n) %>% group_by(site, platform) %>% summarise(dates = n(), plots = max(n), .groups = "drop")
print(as.data.frame(chk))
stopifnot(chk$dates[chk$site == "SF" & chk$platform == "UAV"] == 26, chk$dates[chk$site == "EF" & chk$platform == "UAV"] == 11,
          all(chk$dates[chk$platform == "Satellite"] == 6))
