"""Adds variants of the ported stem fits that replace unreliable diameters with 1.2 times the widest span of the stem points.

A circle fitted to a flattened or one-sided stem can come out far too large, while the scan still sees the stem's real edges.
A tree's fit counts as unreliable when its points cover little of the circle (median arc below A degrees) and the diameter moves
a lot between repeated fits (max minus min over seeds above S cm). Both use the same 1.05-1.55 m slice of stem points.

Two spans are tried:
  span     all of the tree's stem points in the slice. When the Hough circle is too big these include whatever lay inside it.
  cluster  the largest group of slice points connected through 2 cm cells (8-neighbour), taken as the visible stem surface.

Writes a copy of each scan folder with the extra variants in fits.csv, for arbor_field_score.py, and spans.csv with each tree's
fit statistics and both spans.

Usage: python benchmarks/field_span_rule.py <run_dir> <out_run_dir>
"""
import glob
import os
import shutil
import sys

import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.spatial import ConvexHull

run_dir, out_dir = sys.argv[1:3]
FACTOR, CELL = 1.2, 0.02
RULES = {f"a{a}_s{s}": (a, s) for a in (90, 120, 150) for s in (5, 10)}
RULES["a120_any"] = (120, -1)  # arc alone, usable with a single fit


def max_span(x, y):
    if len(x) < 2:
        return 0.0
    p = np.c_[x, y]
    if len(p) > 3:
        try:
            p = p[ConvexHull(p).vertices]
        except Exception:
            pass
    d = np.hypot(p[:, None, 0] - p[None, :, 0], p[:, None, 1] - p[None, :, 1])
    return float(d.max())


def cluster_span(x, y):
    i, j = np.floor((x - x.min()) / CELL).astype(int), np.floor((y - y.min()) / CELL).astype(int)
    grid = np.zeros((i.max() + 1, j.max() + 1), dtype=bool)
    grid[i, j] = True
    lab, n = ndimage.label(grid, structure=np.ones((3, 3)))
    if n == 0:
        return 0.0
    pl = lab[i, j]
    keep = pl == np.bincount(pl)[1:].argmax() + 1
    return max_span(x[keep], y[keep])


all_trees = []
for scan_dir in sorted(glob.glob(os.path.join(run_dir, "*_2"))):
    scan = os.path.basename(scan_dir)
    dest = os.path.join(out_dir, scan)
    os.makedirs(dest, exist_ok=True)
    shutil.copy(os.path.join(scan_dir, "dbh_slice.csv"), dest)
    fits = pd.read_csv(os.path.join(scan_dir, "fits.csv"))
    pts = pd.read_csv(os.path.join(scan_dir, "slice_points.csv.gz"))
    spans = pts.groupby("TreeID").apply(lambda g: pd.Series(dict(span=max_span(g.X.values, g.Y.values),
                                                                 cluster=cluster_span(g.X.values, g.Y.values)))).reset_index()
    tree = fits.groupby("TreeID").agg(arc=("arc", "median"), lo=("Radius", "min"), hi=("Radius", "max"),
                                      dbh=("Radius", lambda r: r.median() * 200)).reset_index()
    tree["spread_cm"] = (tree.hi - tree.lo) * 200
    tree = tree.merge(spans, on="TreeID", how="left")
    tree["scan"] = scan
    all_trees.append(tree)
    frames = [fits]
    for kind in ("span", "cluster"):
        for name, (a, s) in RULES.items():
            bad = tree[(tree.arc < a) & (tree.spread_cm > s)].set_index("TreeID")
            v = fits.copy()
            v["variant"] = f"{kind}_{name}"
            hit = v.TreeID.isin(bad.index)
            v.loc[hit, "Radius"] = FACTOR * v.loc[hit, "TreeID"].map(bad[kind]) / 2
            frames.append(v)
    pd.concat(frames).to_csv(os.path.join(dest, "fits.csv"), index=False)
pd.concat(all_trees).round(3).to_csv(os.path.join(out_dir, "spans.csv"), index=False)
print("written", out_dir)
