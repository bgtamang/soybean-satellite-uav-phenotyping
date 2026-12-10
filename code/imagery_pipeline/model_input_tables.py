#!/usr/bin/env python3
"""
Writes the feature tables of the growth-stage window models (step 04: five
temporal statistics per stage) and of the growth-stage mean models (step 05:
stage means) to CSV.

The modeling pipeline builds these feature tables in memory when it fits the
models; only the harmonized tables (data/processed/*_harmonized.csv) are saved.
This script rebuilds the tables in Python with the aggregation of the R
functions and writes them to disk, so that the model inputs can be inspected:
  - growth-stage window models: prepare_growth_stage_data()             (04_shared_functions.R)
  - growth-stage mean models: prepare_growth_stage_mean_aggregation()   (05_shared_functions.R)
  - growth-stage mean models, COMBINED: prepare_combined_growth_stage_aggregation()

The tables follow the run grids of the R run scripts:
  - 04_run_growth_stage_windows.R   (datasets x growth stages x targets)
  - 05_run_growth_stage_means.R     (locations x platforms x targets)

Outputs go to:
  data/model_inputs/growth_stage_windows/*.csv
  data/model_inputs/growth_stage_means/*.csv
  data/model_inputs/MANIFEST.csv
"""

import os
import re
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))           # the repository folder
PROCESSED = os.path.join(ROOT, "data", "processed")
OUT = os.path.join(ROOT, "data", "model_inputs")
OUT2 = os.path.join(OUT, "growth_stage_windows")
OUT3 = os.path.join(OUT, "growth_stage_means")
os.makedirs(OUT2, exist_ok=True)
os.makedirs(OUT3, exist_ok=True)

# --- config: metadata_cols (everything else, if numeric, is a feature) -------
# Mirrors config/config.R  data$metadata_cols
METADATA_COLS = set([
    "Plot_ID", "Ortho_ID", "BC3_ID", "Loc_ID", "Location", "Platform", "Line",
    "Leaf_type", "Spacing", "Timepoint", "Growth_Stage", "DAP",
    "Acquisition_Date", "LAI_TP_Matched", "LAI_DAP", "DAP_Difference",
    "Alignment_Quality", "Is_Check", "ProcessedFile", "Field", "Date",
    "Source_TIF", "yield", "peak_lai",
] + [f"LAI_TP{n:02d}" for n in range(1, 11)] + [
    "UAV_DAP", "SAT_DAP", "Cross_Platform_DAP_Diff",
    "UAV_Acquisition_Date", "SAT_Acquisition_Date",
    "UAV_DAP_Difference", "SAT_DAP_Difference",
    "UAV_Alignment_Quality", "SAT_Alignment_Quality",
    "UAV_Timepoint", "SAT_Timepoint",
    "UAV_LAI_DAP", "SAT_LAI_DAP",
    "UAV_Date", "SAT_Date",
    "UAV_Source_TIF", "SAT_Source_TIF",
    "UAV_ProcessedFile", "SAT_ProcessedFile",
    "UAV_Field", "SAT_Field",
])

META_KEEP = ["BC3_ID", "Ortho_ID", "Loc_ID", "Spacing", "Leaf_type",
             "Location", "Line"]

STAGE_TARGETS = {
    "peak_lai": ["Vegetative", "Reproductive", "Maturity"],
    "yield":    ["Vegetative", "Reproductive", "Maturity"],
}
STAGE_PREFIX = {"Vegetative": "veg", "Reproductive": "repro", "Maturity": "mat"}
WINDOW_STAGES = ["Vegetative", "Reproductive", "Maturity"]
EPS = np.finfo(float).eps

manifest = []


def feature_cols_of(df):
    """identify_feature_cols(): non-metadata, numeric."""
    cols = [c for c in df.columns if c not in METADATA_COLS]
    return [c for c in cols if pd.api.types.is_numeric_dtype(df[c])]


def first_per_plot(g, col):
    return g[col].iloc[0]


def stage_tag(stage):
    return re.sub(r"[^A-Za-z0-9]", "_", stage).lower()


# ---------------------------------------------------------------------------
# GROWTH-STAGE WINDOW: per (dataset, stage, target) -> 5 temporal stats per feature
# ---------------------------------------------------------------------------
def growth_stage_windows_one(df, fcols, stage, target):
    """Reproduces prepare_growth_stage_data() for a single stage + target."""
    suffixes = ["_mean", "_max", "_min", "_sd", "_cv"]
    tag = stage_tag(stage)
    out_rows = []
    # preserve first-appearance plot order
    plots = list(dict.fromkeys(df["Plot_ID"].tolist()))
    for pid in plots:
        pdata = df[df["Plot_ID"] == pid]
        row = {"Plot_ID": pid}
        for mc in [m for m in META_KEEP if m in df.columns]:
            row[mc] = pdata[mc].iloc[0]
        row[target] = pdata[target].iloc[0]
        sdata = pdata[pdata["Growth_Stage"] == stage]
        for fc in fcols:
            base = f"{fc}_gs_{tag}"
            if len(sdata) == 0:
                for suf in suffixes:
                    row[base + suf] = np.nan
                continue
            vals = sdata[fc].to_numpy(dtype=float)
            vals = vals[~np.isnan(vals)]
            if vals.size == 0:
                for suf in suffixes:
                    row[base + suf] = np.nan
                continue
            m = float(np.mean(vals))
            mx = float(np.max(vals))
            mn = float(np.min(vals))
            s = float(np.std(vals, ddof=1)) if vals.size > 1 else np.nan
            cv = (s / abs(m)) if (not np.isnan(s) and abs(m) > EPS) else np.nan
            row[base + "_mean"] = m
            row[base + "_max"] = mx
            row[base + "_min"] = mn
            row[base + "_sd"] = s
            row[base + "_cv"] = cv
        out_rows.append(row)
    res = pd.DataFrame(out_rows)
    # Inf -> NaN
    res = res.replace([np.inf, -np.inf], np.nan)
    # drop NA target (matches R: removes plots with NA target)
    res = res[res[target].notna()].reset_index(drop=True)
    return res


# ---------------------------------------------------------------------------
# GROWTH-STAGE MEAN: stage-mean aggregation (stages per target: STAGE_TARGETS)
# ---------------------------------------------------------------------------
def growth_stage_means_aggregate(df, fcols, target, prefix_platform=None):
    """Reproduces prepare_growth_stage_mean_aggregation().
    If prefix_platform in {'uav','sat'} also applies the platform double-prefix
    used by prepare_combined_growth_stage_aggregation()."""
    stages = STAGE_TARGETS[target]
    plots = list(dict.fromkeys(df["Plot_ID"].tolist()))
    out_rows = []
    for pid in plots:
        pdata = df[df["Plot_ID"] == pid]
        row = {"Plot_ID": pid}
        for mc in [m for m in META_KEEP if m in df.columns]:
            row[mc] = pdata[mc].iloc[0]
        row[target] = pdata[target].iloc[0]
        for stage in stages:
            pref = STAGE_PREFIX[stage]
            sdata = pdata[pdata["Growth_Stage"] == stage]
            for fc in fcols:
                name = f"{pref}_{fc}"
                if prefix_platform:
                    name = f"{prefix_platform}_{name}"
                if len(sdata) == 0:
                    row[name] = np.nan
                    continue
                vals = sdata[fc].to_numpy(dtype=float)
                vals = vals[~np.isnan(vals)]
                if vals.size == 0:
                    row[name] = np.nan
                else:
                    m = float(np.mean(vals))
                    row[name] = m if np.isfinite(m) else np.nan
        out_rows.append(row)
    res = pd.DataFrame(out_rows).replace([np.inf, -np.inf], np.nan)
    return res


def load_harmonized(dataset):
    path = os.path.join(PROCESSED, f"{dataset}_harmonized.csv")
    return pd.read_csv(path, low_memory=False)


# ===========================================================================
# RUN GROWTH-STAGE WINDOW
# ===========================================================================
print("=== GROWTH-STAGE WINDOW ===")
WINDOW_DATASETS = ["SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE"]
for ds in WINDOW_DATASETS:
    df = load_harmonized(ds)
    fcols = feature_cols_of(df)
    for stage in WINDOW_STAGES:
        for target in ["yield", "peak_lai"]:
            res = growth_stage_windows_one(df, fcols, stage, target)
            nfeat = len(fcols) * 5
            fname = f"{ds}_{stage}_{target}_features.csv"
            res.to_csv(os.path.join(OUT2, fname), index=False)
            manifest.append(dict(step="growth_stage_windows", file=fname, dataset=ds,
                                 platform=ds.split("_", 1)[1],
                                 location=ds.split("_", 1)[0], stage=stage,
                                 target=target, n_plots=len(res),
                                 n_base_features=len(fcols),
                                 n_feature_cols=nfeat))
            print(f"  {fname:55s} plots={len(res):4d} feat_cols={nfeat}")

# ===========================================================================
# RUN GROWTH-STAGE MEAN
# ===========================================================================
print("=== GROWTH-STAGE MEAN ===")
for loc in ["SF", "EF"]:
    for target in ["peak_lai", "yield"]:
        # --- single-platform UAV / SATELLITE ---
        for plat in ["UAV", "SATELLITE"]:
            ds = f"{loc}_{plat}"
            df = load_harmonized(ds)
            df = df[df[target].notna()]            # remove NA target (run script)
            fcols = feature_cols_of(df)
            res = growth_stage_means_aggregate(df, fcols, target)
            nstages = len(STAGE_TARGETS[target])
            nfeat = len(fcols) * nstages
            fname = f"{loc}_{plat}_{target}_features.csv"
            res.to_csv(os.path.join(OUT3, fname), index=False)
            manifest.append(dict(step="growth_stage_means", file=fname, dataset=ds,
                                 platform=plat, location=loc, stage=";".join(STAGE_TARGETS[target]),
                                 target=target, n_plots=len(res),
                                 n_base_features=len(fcols),
                                 n_feature_cols=nfeat))
            print(f"  {fname:55s} plots={len(res):4d} feat_cols={nfeat}")

        # --- COMBINED: aggregate UAV + SAT separately, double-prefix, inner join ---
        uav = load_harmonized(f"{loc}_UAV")
        sat = load_harmonized(f"{loc}_SATELLITE")
        uav = uav[uav[target].notna()]
        sat = sat[sat[target].notna()]
        uav_fc = feature_cols_of(uav)
        sat_fc = feature_cols_of(sat)
        uav_agg = growth_stage_means_aggregate(uav, uav_fc, target, prefix_platform="uav")
        sat_agg = growth_stage_means_aggregate(sat, sat_fc, target, prefix_platform="sat")
        # keep Plot_ID + sat feature cols only from satellite side
        sat_feat = [c for c in sat_agg.columns
                    if c.startswith("sat_")]
        sat_side = sat_agg[["Plot_ID"] + sat_feat]
        merged = pd.merge(uav_agg, sat_side, on="Plot_ID", how="inner")
        nstages = len(STAGE_TARGETS[target])
        nfeat = (len(uav_fc) + len(sat_fc)) * nstages
        fname = f"{loc}_COMBINED_{target}_features.csv"
        merged.to_csv(os.path.join(OUT3, fname), index=False)
        manifest.append(dict(step="growth_stage_means", file=fname, dataset=f"{loc}_COMBINED",
                             platform="COMBINED", location=loc,
                             stage=";".join(STAGE_TARGETS[target]),
                             target=target, n_plots=len(merged),
                             n_base_features=len(uav_fc) + len(sat_fc),
                             n_feature_cols=nfeat))
        print(f"  {fname:55s} plots={len(merged):4d} feat_cols={nfeat}")

# ---------------------------------------------------------------------------
mdf = pd.DataFrame(manifest)
mdf.to_csv(os.path.join(OUT, "MANIFEST.csv"), index=False)
print(f"\nWrote {len(mdf)} feature CSVs. Manifest: data/model_inputs/MANIFEST.csv")
print(mdf.groupby('step')[['n_plots']].count().rename(columns={'n_plots': 'n_files'}))
