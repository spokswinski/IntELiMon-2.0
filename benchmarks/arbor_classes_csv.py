"""Writes each arbor instance's class under the rule carried forward from the occlusion test.

An instance with 60% of its points on a circle is a tree at 9 cm width and 5 m height or more, and a sapling otherwise. Other
instances are shrubs. Trees need a DBH candidate, and a tree within 1 m of a stronger one becomes a fragment of it.

Usage: python benchmarks/arbor_classes_csv.py <results_dir> <out.csv>
"""
import os
import sys

import numpy as np
import pandas as pd

results, out_path = sys.argv[1:3]
RING, WIDTH, HEIGHT, MERGE = 0.6, 0.09, 5, 1.0
shape = pd.read_csv(os.path.join(results, "stem_shape.csv"))
stems = pd.read_csv(os.path.join(results, "stems.csv"))
stems = stems[stems.method == "arbor_hough"][["plot", "TreeID", "x", "y"]]
d = shape.merge(stems, on=["plot", "TreeID"], how="left")
trunk = d.ring_share >= RING
tree = trunk & (d.width_m >= WIDTH) & (d.climb_h >= HEIGHT) & d.x.notna()
d["cls"] = np.where(tree, "tree", np.where(trunk, "sapling", "shrub"))
for _, g in d[tree].groupby("plot"):
    g = g.sort_values("ring_share", ascending=False)
    x, y, keep = g.x.values, g.y.values, []
    for i, idx in enumerate(g.index):
        if all(np.hypot(x[i] - x[k], y[i] - y[k]) > MERGE for k in keep):
            keep.append(i)
        else:
            d.loc[idx, "cls"] = "fragment"
d[["plot", "TreeID", "cls"]].to_csv(out_path, index=False)
print(d.cls.value_counts().to_dict())
