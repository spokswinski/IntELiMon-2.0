"""Draws the sample of arbor_hough extra stems to label, mixed with matched stems as blind controls.

Extras are stems within the 10 m plot that match no field stem. They are sampled by density class and by whether the
fitted DBH is at least the 10 cm field limit, because stems under it could be real and still not be inventoried.

Usage: python benchmarks/arbor_extra_sample.py <field_dir> <results_dir> <out_dir>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_dir, results, out_dir = sys.argv[1:4]
MATCH_M = 1.0
RADIUS = 10.0
TAKE = {True: 40, False: 20}  # extras by fitted DBH >= 10 cm
CONTROLS = 16
rng = np.random.default_rng(20261103)
os.makedirs(out_dir, exist_ok=True)

inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
stems = pd.read_csv(os.path.join(results, "stems.csv"))
stems = stems[stems.method == "arbor_hough"].reset_index(drop=True)
stems["matched"] = False
stems["field_dbh"] = np.nan
for plot, p in stems.groupby("plot"):
    g = inventory[inventory.int_plot == plot]
    a = np.radians(g.azimuth.values + p.rotation.iloc[0])
    fx, fy = g.distance.values * np.sin(a), g.distance.values * np.cos(a)
    d = np.hypot(fx[:, None] - p.x.values, fy[:, None] - p.y.values)
    ua, ub = set(), set()
    for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
        if d[i, j] > MATCH_M:
            break
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            stems.loc[p.index[j], ["matched", "field_dbh"]] = [True, g.dbh.values[i]]
    # Nearest other candidate and nearest field stem, for duplicate and near-miss checks after unblinding
    xy = p[["x", "y"]].values
    gap = np.hypot(xy[:, None, 0] - xy[:, 0], xy[:, None, 1] - xy[:, 1])
    np.fill_diagonal(gap, np.inf)
    stems.loc[p.index, "nearest_stem_m"] = gap.min(axis=1) if len(p) > 1 else np.nan
    stems.loc[p.index, "nearest_field_m"] = d.min(axis=0)
inside = stems[stems.range_m <= RADIUS].copy()
extras = inside[~inside.matched].copy()
extras["over_10"] = extras.dbh >= 10

picked = []
for over, take in TAKE.items():
    pool = extras[extras.over_10 == over]
    shares = pool.density.value_counts(normalize=True)
    counts = (shares * take).round().astype(int)
    counts[counts.index[0]] += take - counts.sum()
    for density, n in counts.items():
        group = pool[pool.density == density]
        picked.append(group.iloc[rng.choice(len(group), min(n, len(group)), replace=False)])
controls = inside[inside.matched]
picked.append(controls.iloc[rng.choice(len(controls), CONTROLS, replace=False)])
sample = pd.concat(picked).sample(frac=1, random_state=20261103).reset_index(drop=True)
sample["blind_id"] = np.arange(1, len(sample) + 1)
sample.to_csv(os.path.join(out_dir, "key.csv"), index=False)
sample[["blind_id", "plot", "site", "TreeID", "x", "y", "dbh", "height", "arc", "n_slice", "nearest_stem_m"]].to_csv(
    os.path.join(out_dir, "to_render.csv"), index=False)
extras.drop(columns="over_10").to_csv(os.path.join(out_dir, "all_extras.csv"), index=False)
print(len(extras), "extras;", int(extras.over_10.sum()), "at or over 10 cm")
print(extras.groupby(["over_10", "density"]).size().to_string())
print(len(sample), "sampled")
