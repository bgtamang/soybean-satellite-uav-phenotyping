# Model outputs

Written by the imagery pipeline (`code/imagery_pipeline`) on a computing cluster. In file names, `TPnn` numbers the
acquisition dates of a site and platform in time order, and in `sampling_date/`, `LAI_TPnn` numbers the ten LAI
sampling dates.

| Folder | Content |
|---|---|
| `single_date/` | models of peak LAI and yield on each acquisition date: out-of-sample predictions of each plot (`*_predictions.csv`), accuracy, chosen tuning settings, selected features, feature importance and the plot splits |
| `sampling_date/` | the same for the LAI measured on each sampling date (`individual_timepoints/`, with the XGBoost models in `xgboost/`) |
| `growth_stage_windows/` | models on the dates of one growth stage (vegetative, reproductive, maturation) |
| `growth_stage_means/` | base learners and their ridge stack on growth-stage means: predictions, accuracy summaries, stack weights (`*_contributions_ridge.csv`) and `base_model_r2_summary.csv` |
| `whole_season/` | the same on whole-season statistics |
| `site_transfer/` | transfer between the sites: direct transfer and retraining with part of the receiving site's plots |
| `learning_curve/` | learning curves of ridge regression |
| `extraction/` | outlier statistics and quality checks of the pixel extraction, one table each per image |

The full model objects (.rds) of the steps other than the site transfer are in the prediction dataset at the Illinois
Data Bank (https://doi.org/10.13012/B2IDB-5500070_V1).
