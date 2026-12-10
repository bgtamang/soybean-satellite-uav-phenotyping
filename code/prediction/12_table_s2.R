###############################################################################
# 12_table_s2.R -- Table S2: the twelve vegetation indices, their formulas and the source of each index
#   Formulas: as computed per pixel for both platforms by compute_vegetation_indices() in
#   code/imagery_pipeline/00_image_processing/00a_extract_satellite.R (12-index list uav_vi_list in 00_config_extraction.R;
#   the harmonized tables in data/processed carry exactly these 12).
#   Sources: the original paper of each index, listed with the table.
# Output: figures/prediction/Supplementary/TableS2/ (read by 14_supplementary_tables_docx.py, which writes the Word version)
#   TableS2_vegetation_indices.csv   the table as text
#   TableS2_references.csv           full references of the sources
#   TableS2_notes.txt                notes under the table (none)
###############################################################################
.code_dir <- local({ a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1]); f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".") })
source(file.path(.code_dir, "00_setup.R"))
D <- fig_dir(file.path("Supplementary", "TableS2"))

## content ------------------------------------------------------------------------------------------------------------------
TAB <- data.frame(stringsAsFactors = FALSE,
  index = c("NDVI", "GNDVI", "NDRE", "SAVI", "OSAVI", "MSAVI", "NGRDI", "MTCI", "CIgreen", "CIrededge", "RGRI", "NDWI"),
  full_name = c("Normalized Difference Vegetation Index", "Green Normalized Difference Vegetation Index",
                "Normalized Difference Red Edge Index", "Soil-Adjusted Vegetation Index", "Optimized Soil-Adjusted Vegetation Index",
                "Modified Soil-Adjusted Vegetation Index", "Normalized Green-Red Difference Index", "MERIS Terrestrial Chlorophyll Index",
                "Green Chlorophyll Index", "Red Edge Chlorophyll Index", "Red-Green Ratio Index", "Normalized Difference Water Index"),
  formula = c("(NIR − Red) / (NIR + Red)", "(NIR − Green) / (NIR + Green)", "(NIR − RedEdge) / (NIR + RedEdge)",
              "1.5 × (NIR − Red) / (NIR + Red + 0.5)", "(NIR − Red) / (NIR + Red + 0.16)",
              "0.5 × (2 × NIR + 1 − √((2 × NIR + 1)² − 8 × (NIR − Red)))", "(Green − Red) / (Green + Red)",
              "(NIR − RedEdge) / (RedEdge − Red)", "NIR / Green − 1", "NIR / RedEdge − 1", "Red / Green", "(Green − NIR) / (Green + NIR)"),
  source = c("Rouse et al., 1974; Tucker, 1979", "Gitelson et al., 1996", "Barnes et al., 2000", "Huete, 1988", "Rondeaux et al., 1996",
             "Qi et al., 1994", "Tucker, 1979", "Dash and Curran, 2004", "Gitelson et al., 2003", "Gitelson et al., 2003",
             "Gamon and Surfus, 1999", "McFeeters, 1996"))
## No notes under the table: the sources follow it directly.
NOTES <- character(0)
## full references, in the style of the main reference list (key/key2/n_authors/year give the in-text citation)
REF <- data.frame(stringsAsFactors = FALSE,
  key = c("Barnes", "Dash", "Gamon", "Gitelson", "Gitelson", "Huete", "McFeeters", "Qi", "Rondeaux", "Rouse", "Tucker"),
  key2 = c("", "Curran", "Surfus", "", "", "", "", "", "", "", ""),
  n_authors = c(13, 2, 2, 3, 3, 1, 1, 5, 3, 4, 1),
  year = c("2000", "2004", "1999", "1996", "2003", "1988", "1996", "1994", "1996", "1974", "1979"),
  doi = c("", "10.1080/0143116042000274015", "10.1046/j.1469-8137.1999.00424.x", "10.1016/S0034-4257(96)00072-7",
          "10.1078/0176-1617-00887", "10.1016/0034-4257(88)90106-X", "10.1080/01431169608948714", "10.1016/0034-4257(94)90134-1",
          "10.1016/0034-4257(95)00186-7", "", "10.1016/0034-4257(79)90013-0"),
  text = c("Barnes EM, Clarke TR, Richards SE, Colaizzi PD, Haberland J, Kostrzewski M, Waller P, Choi C, Riley E, Thompson T, Lascano RJ, Li H, Moran MS. 2000. Coincident detection of crop water stress, nitrogen status and canopy density using ground-based multispectral data. In: Proceedings of the 5th International Conference on Precision Agriculture, Bloomington, MN, USA, 16-19 July 2000. ASA-CSSA-SSSA, Madison, WI.",
           "Dash J, Curran PJ. 2004. The MERIS terrestrial chlorophyll index. International Journal of Remote Sensing 25: 5403-5413.",
           "Gamon JA, Surfus JS. 1999. Assessing leaf pigment content and activity with a reflectometer. New Phytologist 143: 105-117.",
           "Gitelson AA, Kaufman YJ, Merzlyak MN. 1996. Use of a green channel in remote sensing of global vegetation from EOS-MODIS. Remote Sensing of Environment 58: 289-298.",
           "Gitelson AA, Gritz Y, Merzlyak MN. 2003. Relationships between leaf chlorophyll content and spectral reflectance and algorithms for non-destructive chlorophyll assessment in higher plant leaves. Journal of Plant Physiology 160: 271-282.",
           "Huete AR. 1988. A soil-adjusted vegetation index (SAVI). Remote Sensing of Environment 25: 295-309.",
           "McFeeters SK. 1996. The use of the Normalized Difference Water Index (NDWI) in the delineation of open water features. International Journal of Remote Sensing 17: 1425-1432.",
           "Qi J, Chehbouni A, Huete AR, Kerr YH, Sorooshian S. 1994. A modified soil adjusted vegetation index. Remote Sensing of Environment 48: 119-126.",
           "Rondeaux G, Steven M, Baret F. 1996. Optimization of soil-adjusted vegetation indices. Remote Sensing of Environment 55: 95-107.",
           "Rouse JW, Haas RH, Schell JA, Deering DW. 1974. Monitoring vegetation systems in the Great Plains with ERTS. In: Third Earth Resources Technology Satellite-1 Symposium, Vol. I, NASA SP-351. NASA, Washington, DC, pp. 309-317.",
           "Tucker CJ. 1979. Red and photographic infrared linear combinations for monitoring vegetation. Remote Sensing of Environment 8: 127-150."))
## every source in the table has a reference and every reference is cited in the table
cite_of <- function(i) paste0(REF$key[i], if (REF$n_authors[i] == 2) paste(" and", REF$key2[i]) else if (REF$n_authors[i] >= 3) " et al." else "", ", ", REF$year[i])
cites <- vapply(seq_len(nrow(REF)), cite_of, "")
in_table <- unique(trimws(unlist(strsplit(TAB$source, ";", fixed = TRUE))))
stopifnot(setequal(cites, in_table), nrow(TAB) == 12, !anyDuplicated(TAB$index))
write.csv(TAB, file.path(D, "TableS2_vegetation_indices.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(REF, file.path(D, "TableS2_references.csv"), row.names = FALSE, fileEncoding = "UTF-8")
writeLines(NOTES, file.path(D, "TableS2_notes.txt"), useBytes = TRUE)   # read by 14_supplementary_tables_docx.py
cat("Table S2 done.\n")
