"""Compares the fuel metrics from arbor_fuels.R against production across scans, and counts the models that use what moved.

No field fuel measurements exist for these scans, so this measures change, not accuracy. A metric counts as moved when its
scan ranking against production has rank correlation under 0.8 or its median change is over 25%.

Usage: python benchmarks/arbor_fuels_compare.py <fuels_dir> <model_dependencies.csv> <density_classes.csv or none> <out_dir>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

fuels_dir, deps_path, _, out_dir = sys.argv[1:5]
RHO_MIN, CHANGE_MAX = 0.8, 0.25
NOT_METRICS = {"variant", "scan", "SaplingsN", "sapling_points_0_3", "nonocarea"}

fuels = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(fuels_dir, "*.csv")))])
print("scans:", fuels.scan.nunique(), " NA or Inf cells:", int((~np.isfinite(fuels.drop(columns=["variant", "scan"]).fillna(np.inf))).sum().sum()))
base = fuels[fuels.variant == "production"].set_index("scan")


def family(metric):
    for prefix, name in [("fuel0_3", "all fuel 0-3 m"), ("shrubs_", "shrub points"), ("fine_", "fine fuel"), ("hr0_10", "1-10 hr"),
                         ("hr100_1000", "100-1000 hr")]:
        if metric.startswith(prefix):
            return name
    if metric in ("TBA", "Basalarea", "TreesN", "MDBH", "MeanTH", "MaxTH", "SDHT"):
        return "trees"
    if metric in ("ShrubsN", "shrubArea", "scaledShrubArea", "MeanSH", "MeanSA", "MaxSH", "SDSHT", "MeanSD", "MaxSD", "MinSD", "SDSD"):
        return "shrub objects"
    return "volumes, CBH, cover"


rows = []
for variant in ("arbor_trees", "arbor_classes"):
    other = fuels[fuels.variant == variant].set_index("scan").loc[base.index]
    for metric in base.columns:
        if metric in NOT_METRICS:
            continue
        a, b = base[metric].astype(float), other[metric].astype(float)
        rho = a.corr(b, method="spearman") if a.nunique() > 1 and b.nunique() > 1 else np.nan
        change = np.abs(b - a) / np.where(a.abs() > 0, a.abs(), np.nan)
        rows.append(dict(variant=variant, metric=metric, family=family(metric), rho=rho, median_change=np.nanmedian(change),
                         signed_change=np.nanmedian((b - a) / np.where(a.abs() > 0, a.abs(), np.nan)), production=a.median(), other=b.median()))
out = pd.DataFrame(rows)
out["moved"] = (out.rho < RHO_MIN) | (out.median_change > CHANGE_MAX)  # a metric that is constant has no rho and has not moved
out.to_csv(os.path.join(out_dir, "fuels_compare.csv"), index=False)
pd.set_option("display.width", 200, "display.max_rows", 200)
print(out.groupby(["family", "variant"]).agg(metrics=("metric", "size"), moved=("moved", "sum"), rho=("rho", "median"),
                                             change=("median_change", "median")).round(2).to_string())
print(out[out.metric.isin(["TBA", "Basalarea", "TreesN", "MDBH", "ShrubsN", "MeanSA", "shrubArea", "CBH", "canopyCover", "mGCvol", "mUSvol",
                           "fuel0_3l1_cnt", "fine_l1_cnt", "shrubs_l1_cnt", "hr0_10_l1_cnt", "hr100_1000_l1_cnt"])]
      .sort_values(["metric", "variant"]).round(3).to_string())

deps = pd.read_csv(deps_path)
rows = []
for variant in ("arbor_trees", "arbor_classes"):
    v = out[out.variant == variant]
    present, moved = set(v.metric), set(v[v.moved].metric)
    for model, g in deps.groupby("model"):
        rows.append(dict(variant=variant, model=model, response=g.response.iloc[0], predictors=g.predictor.nunique(),
                         touched=g.predictor[g.predictor.isin(present)].nunique(), moved=g.predictor[g.predictor.isin(moved)].nunique()))
exposure = pd.DataFrame(rows)
exposure.to_csv(os.path.join(out_dir, "fuels_model_exposure.csv"), index=False)
print(exposure.groupby("variant").agg(models=("model", "size"), any_touched=("touched", lambda s: (s > 0).sum()), any_moved=("moved", lambda s: (s > 0).sum()),
                                      half_moved=("moved", lambda s: 0)).to_string())
exposure["half"] = exposure.moved >= exposure.predictors / 2
print(exposure.groupby("variant").half.sum().to_string())
print(exposure.groupby(["variant", "response"]).agg(models=("model", "size"), any_moved=("moved", lambda s: (s > 0).sum())).unstack(0).to_string())
