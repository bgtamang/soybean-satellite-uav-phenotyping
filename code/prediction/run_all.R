###############################################################################
# run_all.R -- rebuild every result table, the tables behind the figures and the supplementary tables of the
# prediction paper, in order.
#
# Run from the repository folder (the one that holds code/, data/ and outputs/), with R 4.6 or later:
#   Rscript code/prediction/run_all.R
# or, where Rscript is not available:  R --vanilla -q -f code/prediction/run_all.R
# The R packages and the Python step are listed in code/README.md.
#
# The scripts read data/ and the model outputs in outputs/ (written by the pipeline in code/imagery_pipeline,
# run on a computing cluster) and write results/prediction/ and the figure tables in figures/prediction/.
###############################################################################
code_dir <- local({
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else normalizePath(file.path("code", "prediction"))
})

SCRIPTS <- c("01_plot_accounting.R", "02_descriptive.R", "03_pixel_size.R", "04_single_date_accuracy.R", "05_growth_windows.R",
             "06_stacking.R", "07_covariates.R", "08_repeatability.R", "09_site_transfer.R", "10_figure_tables.R",
             "11_tables_s1_s3.R", "12_table_s2.R", "13_supplementary_data.R")

t0 <- Sys.time()
for (s in SCRIPTS) {
  cat("\n=====", s, "=====\n")
  env <- new.env()
  sys.source(file.path(code_dir, s), envir = env)
}
## Word version of Tables S1-S3 (python-docx), from the CSVs and notes that 11 and 12 wrote
cat("\n===== 14_supplementary_tables_docx.py =====\n")
py <- Sys.which(c("python", "python3")); py <- py[nzchar(py)]
if (!length(py)) stop("Python 3 with python-docx is needed for the Word tables (14_supplementary_tables_docx.py)")
stopifnot(system2(py[1], shQuote(file.path(code_dir, "14_supplementary_tables_docx.py"))) == 0)
cat("\nrun_all complete in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
