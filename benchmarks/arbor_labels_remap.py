"""Carries the blind stem labels to a new arbor run, whose instance numbers can differ, by matching stem positions.

Usage: python benchmarks/arbor_labels_remap.py <old_joined.csv> <results_dir>
"""
import os
import sys

import numpy as np
import pandas as pd

LIMIT_M = 0.5
old_path, results = sys.argv[1:3]
old = pd.read_csv(old_path)
stems = pd.read_csv(os.path.join(results, "stems.csv"))
stems = stems[stems.method == "arbor_hough"]
rows = []
for _, s in old.iterrows():
    p = stems[stems["plot"] == s["plot"]]
    d = np.hypot(p.x.values - s.x, p.y.values - s.y)
    if len(d) and d.min() <= LIMIT_M:
        rows.append({**s.to_dict(), "TreeID": int(p.TreeID.values[d.argmin()]), "moved_m": d.min()})
new = pd.DataFrame(rows)
new.to_csv(os.path.join(results, "extra_stem_labels_joined.csv"), index=False)
print("labels carried over:", len(new), "of", len(old), " median move (m):", round(new.moved_m.median(), 3))
