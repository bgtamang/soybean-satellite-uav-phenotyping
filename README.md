# Soybean field plots seen by satellite and UAV

Bishal G. Tamang

![SoyFACE field plots through the 2024 season, seen by the UAV and by the satellite](assets/season_timelapse.gif)

This repository holds the data and code of two papers on a 2024 soybean field trial in Urbana, Illinois.
Near-isogenic lines that differ in leaflet shape (the *Ln* locus, *GmJAG1*) were grown at SoyFACE and at the Energy
Farm in 38-cm and 76-cm rows. The plots were imaged by a multispectral UAV (DJI Mavic 3 Multispectral, with 26 flights
at SoyFACE and 11 at the Energy Farm) and by the Pléiades Neo satellite (six acquisitions per site), and leaf area
index (LAI) was measured on the ground ten times per plot before the grain yield was harvested. The genetics paper
tests whether a canopy trait predicted from satellite images can be used to map genes, and the prediction paper
compares the accuracy of satellite and UAV imagery for canopy and yield traits.


## From images to results

![The same SoyFACE plots on July 26, 2024, seen by the UAV and by the satellite](assets/uav_vs_satellite.png)

The orthomosaics of every UAV flight and satellite acquisition are too large for this repository. They are in the
genetics dataset at the Illinois Data Bank (https://doi.org/10.13012/B2IDB-6580726_V1), as `01_SF.zip` (SoyFACE) and
`01_EF.zip` (Energy Farm) with the plot outlines of each date, and `01_Metadata.zip` (plot outline IDs and field
positions). This repository starts from what the imagery pipeline measured on those images.

| Folder | Content |
|---|---|
| `data/extracted/` | band and vegetation-index statistics of every plot in every image |
| `data/metadata/`, `data/genotype/` | the trial table (LAI readings, peak LAI, yield, row spacing, leaflet type), dates, plot maps and SNP genotypes |
| `data/processed/`, `data/model_inputs/` | the plot features joined with the trial table, and the tables the models read |
| `outputs/` | the model outputs of the imagery pipeline |
| `results/` | the tables written by the analysis code |
| `figures/` | the tables behind the figures, listed for each figure in `figures/README.md` |


## Code

| Step | Folder | Genetics | Prediction |
|---|---|:-:|:-:|
| Plot features from the images | `code/imagery_pipeline/00_image_processing`, `01_harmonization` | yes | yes |
| Single-date models of peak LAI and yield | `code/imagery_pipeline/02_single_date_models` | yes | yes |
| Models on sampling dates, growth-stage windows, growth-stage means and the whole season | `code/imagery_pipeline/03_` to `06_` | | yes |
| Transfer between the sites, learning curves | `code/imagery_pipeline/07_site_transfer`, `08_learning_curve` | | yes |
| Accuracy, repeatability and transfer, with the figure and supplementary tables | `code/prediction` | | yes |
| Multi-date proxy, line BLUPs, association scans and marker effects, with the figure tables | `code/genetics` | yes | |

The imagery pipeline ran on a computing cluster. Its outputs are included, so the analyses run on a laptop with
R 4.6. From this folder,

    Rscript code/prediction/run_all.R

rebuilds the tables of the prediction paper in a few minutes. `code/README.md` gives the run order of the genetics
analysis and the software, and `code/imagery_pipeline/README.md` explains how to start again from the images.


## Citation

Tamang BG, Varela S, Bernard G, Leakey ADB, Ainsworth EA. Eyes-in-the-sky for crop genetics: quantitative trait locus
detection from satellite imagery. (submitted)

Tamang BG, Concepcion JCT, Cheung S, Bernard G, Varela SQ, Leakey ADB, Ainsworth EA. Satellite imagery at submeter
resolution approaches UAV accuracy for canopy and yield phenotyping in soybean field plots. (in preparation)

The archived copy of the data and code of each paper is at the Illinois Data Bank: genetics
https://doi.org/10.13012/B2IDB-6580726_V1 and prediction https://doi.org/10.13012/B2IDB-5500070_V1.


## License

Code: MIT License (`license.txt`). Data and result tables: CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/).


## Funding

Realizing Increased Photosynthetic Efficiency (RIPE), Gates Agricultural Innovations grant 57248.
