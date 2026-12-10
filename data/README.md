# Data

| Folder or file | Content |
|---|---|
| `metadata/Soybean_LAI_Yield.csv` | the trial table, one row per plot (350 at SoyFACE, 255 at the Energy Farm): site, plot IDs, line, row spacing (15 or 30 inches = 38 or 76 cm), leaflet type, peak LAI, grain yield and the ten LAI readings (`LAI_TP01` to `LAI_TP10`) |
| `metadata/LAI_DAP_reference.csv` | days after planting and growth stage of the ten LAI measurement dates |
| `metadata/Satellite_UAV_DAP_reference.xlsx` | days after planting and growth stage of every image acquisition |
| `metadata/SF_plot_id_mapping.csv`, `EF_plot_id_mapping.csv` | plot outline ID (`Sequential_ID`) to field position (`P_R`, pass and row) |
| `metadata/Folder_IDs.xlsx`, `Platform_number.xlsx` | image folder name per site, platform and date; dates and plots per platform |
| `metadata/satellite_band_order.txt` | band order and wavelengths of the satellite deliveries |
| `metadata/leaflet_ratio_blups.csv` | line BLUPs of the leaflet length:width ratio (genetics paper, fig. S4) |
| `genotype/genotype.csv` | AgriPlex 1K soybean SNP panel: 1,253 markers (rows) with chromosome, position (Wm82.a2) and alleles, for the genotyped lines (columns `BC3_n`) and the lines LD11-2170, PI612713A and PI547745 |
| `extracted/UAV/`, `extracted/Satellite/` | plot features of each image: band and vegetation-index statistics per plot, one table per site and date |
| `processed/` | one table per site and platform (`{SF,EF}_{UAV,SATELLITE,COMBINED}_harmonized.csv`, COMBINED = UAV and satellite features side by side): the plot features of every acquisition joined with the trial table. Every column is described in `processed/data_dictionary.csv`. The harmonization also writes a copy of `LAI_DAP_reference.csv` here. |
| `model_inputs/` | the feature tables of the growth-stage window models (`growth_stage_windows/`) and of the growth-stage mean models (`growth_stage_means/`), listed in `MANIFEST.csv` |


## Units

LAI is in m2 m-2. Yield is in bushels per acre (bu ac-1, where 1 bu ac-1 = 67.25 kg ha-1) in every table of `data/`
and `outputs/`, and the analysis code converts it to kg ha-1 or t ha-1 where it reports it. Days after planting count
from the planting date of each site (SoyFACE June 4, Energy Farm May 30, 2024). Band values stay on the scale of each
sensor (the provider's 0-10,000 scale for the satellite and the Pix4Dfields output for the UAV), not 0-1 reflectance.
Peak LAI is the maximum of a local regression (loess) through the ten readings of a plot, adjusted with the check plots.
