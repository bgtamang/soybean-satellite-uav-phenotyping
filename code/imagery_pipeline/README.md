# Imagery pipeline

From the orthomosaics to plot features and model outputs. It ran on a computing cluster with SLURM in R 4.4.0,
except for the growth-stage-mean and site-transfer models of peak LAI, which ran in R 4.6.1. Its outputs are in
`data/` and `outputs/` of the repository, so the analyses do not need it.

| Folder | Step | Writes |
|---|---|---|
| `00_image_processing/` | pixel extraction per plot from the orthomosaics, outlier removal, vegetation indices, plot statistics | `data/extracted/`, `outputs/extraction/` |
| `01_harmonization/` | joins the plot features to the trial table; acquisition dates, days after planting, growth stages; UAV + satellite tables | `data/processed/` |
| `02_single_date_models/` | models of peak LAI and yield on each acquisition date | `outputs/single_date/` |
| `03_sampling_date_models/` | models of the LAI measured on each sampling date | `outputs/sampling_date/` |
| `04_growth_stage_windows/` | models on the dates of one growth stage | `outputs/growth_stage_windows/` |
| `05_growth_stage_means/` | base learners and their stack on growth-stage means | `outputs/growth_stage_means/` |
| `06_whole_season/` | the same on whole-season statistics | `outputs/whole_season/` |
| `07_site_transfer/` | transfer of models between the sites, with and without plots of the receiving site | `outputs/site_transfer/` |
| `08_learning_curve/` | learning curves of ridge regression | `outputs/learning_curve/` |
| `model_input_tables.py` | the model input tables of steps 04 and 05, written out for reading (Python with pandas) | `data/model_inputs/` |
| `config/` | settings, paths and tuning grids (`config.R`), cluster settings (`config_hpc.R`), packages (`packages.R`) | |
| `R/` | shared functions: data, splitting, preprocessing, models, metrics, importance | |

Steps 00 and 01 are R scripts run in order (`01_harmonization/01_run_harmonization.R` runs 01a to 01f). Steps 02 to 07
have SLURM job scripts in `slurm/`, where a generator writes the task list and a submit script runs it. Steps 03, 04,
05 and 07 also have a `*_run_*.R` script that runs the step without SLURM. Step 08 runs with
`Rscript 08_learning_curve/run_all.R`. Every data split uses a fixed seed.


## Running it again

The pipeline treats its own folder as the project folder. To run it, copy or link `data/` and `outputs/` of the
repository into this folder, and unzip `01_SF.zip` and `01_EF.zip` of the Illinois Data Bank dataset
(https://doi.org/10.13012/B2IDB-6580726_V1) into `data/orthomosaics/SF/` and `data/orthomosaics/EF/`, so that each
acquisition is in `data/orthomosaics/{SF,EF}/{Satellite,UAV}/<date folder>/`. The satellite band order changed between
deliveries (`data/metadata/satellite_band_order.txt`), and the extraction reads each date with its own order
(`00_image_processing/00_config_extraction.R`).

Before submitting the job scripts, set the project path (`/path/to/project`) in `config/config_hpc.R` and in the job
scripts, and the e-mail address and the R module (the `module load` line) in the job scripts. Steps 02 and 03 ran with
all seven algorithms, so set `model_names = NULL` in `config/config.R` before running them again.
