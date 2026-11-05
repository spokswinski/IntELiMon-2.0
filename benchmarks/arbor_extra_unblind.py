"""Joins the blind labels of arbor_hough stems to the field match, checks the controls and weights up to all extras.

Usage: python benchmarks/arbor_extra_unblind.py <labels.csv> <sample_dir> <out_dir>
"""
import os
import sys

import numpy as np
import pandas as pd

labels_path, sample_dir, out_dir = sys.argv[1:4]
pd.set_option("display.width", 220)
labels = pd.read_csv(labels_path)
key = pd.read_csv(os.path.join(sample_dir, "key.csv"))
extras = pd.read_csv(os.path.join(sample_dir, "all_extras.csv"))
d = key.merge(labels, on="blind_id")
d["over_10"] = d.dbh >= 10

controls = d[d.matched]
print("Controls: matched field stems, labelled blind")
print(controls[["blind_id", "plot", "label", "fit_ok", "dbh", "field_dbh", "height", "arc"]].round(1).sort_values("label").to_string(index=False))

sample = d[~d.matched].copy()
print("\nExtras by label and fitted DBH class")
print(pd.crosstab(sample.label, sample.over_10, margins=True).to_string())
print("\nExtras by label and density")
print(pd.crosstab(sample.label, sample.density, margins=True).to_string())

# Each sampled extra stands for its share of the extras in the same DBH class and density
extras["over_10"] = extras.dbh >= 10
pool = extras.groupby(["over_10", "density"]).size().rename("pool")
taken = sample.groupby(["over_10", "density"]).size().rename("taken")
sample = sample.join(pool, on=["over_10", "density"]).join(taken, on=["over_10", "density"])
sample["weight"] = sample.pool / sample.taken
sample["ba"] = np.pi * (sample.dbh / 200) ** 2 * 10000 / (np.pi * 100)
weighted = sample.groupby("label").agg(stems=("weight", "sum"), ba_per_18_plots=("ba", lambda v: np.sum(v * sample.loc[v.index, "weight"])))
weighted["share"] = weighted.stems / weighted.stems.sum()
weighted["ba_share"] = weighted.ba_per_18_plots / weighted.ba_per_18_plots.sum()
weighted["ba_m2ha_mean_plot"] = weighted.ba_per_18_plots / 18
print("\nWeighted to all", len(extras), "extras")
print(weighted.round(2).to_string())
print("\nFit judged acceptable, by label")
print(pd.crosstab(sample.label, sample.fit_ok).to_string())

print("\nExtras labelled tree, nearest field stem after rotation")
print(sample[sample.label == "tree"][["blind_id", "plot", "density", "dbh", "height", "arc", "range_m", "nearest_field_m", "nearest_stem_m"]].round(1)
      .sort_values(["plot", "range_m"]).to_string(index=False))
print("\nFeatures by label (extras and controls apart)")
d["group"] = np.where(d.matched, "matched", d.label)
print(d.groupby("group")[["dbh", "height", "arc", "n_slice", "range_m"]].median().round(1).join(d.groupby("group").size().rename("n")).to_string())

# How well height alone would keep the stems worth keeping
print("\nShare kept by a height limit")
rows = []
for limit in (3, 5, 8):
    row = dict(height_at_least=limit)
    for group, g in d.groupby("group"):
        row[group] = (g.height >= limit).mean()
    rows.append(row)
print(pd.DataFrame(rows).round(2).to_string(index=False))

d.drop(columns=[c for c in ("over_10", "group") if c in d]).round(3).to_csv(os.path.join(out_dir, "extra_stem_labels_joined.csv"), index=False)
weighted.round(3).to_csv(os.path.join(out_dir, "extra_stem_weighted.csv"))
