"""Rasterizes the heights of production's three fuel layers and summarizes each raster, for every scan.

For each layer (fuelht, hr0_10, hr100_1000) and voxel edge (0.10, 0.25, 0.50, 1.00 m), points are voxelized, then each
column becomes one raster cell holding its highest occupied voxel (top of voxel, m). Cells cover the 15 m scan circle.
Statistics are over occupied cells, plus cover (occupied share of the circle) and filled depth (occupied voxels per occupied
column times the edge, m). An empty layer gives zeros, as production does, so no value is NA or infinite.

Usage: python benchmarks/mfbd_rasters.py <layers_dir> <out.csv>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

layers_dir, out_csv = sys.argv[1:3]
EDGES, RADIUS = (0.10, 0.25, 0.50, 1.00), 15.0


def moments(v):
    if len(v) < 3 or v.std() == 0:
        return 0.0, 0.0
    z = (v - v.mean()) / v.std()
    return float((z ** 3).mean()), float((z ** 4).mean() - 3)


def summarize(xyz, edge):
    cells = np.pi * RADIUS ** 2 / edge ** 2
    names = ["mean", "sd", "cv", "median", "p90", "max", "skew", "kurt", "cover", "depth"]
    if not len(xyz):
        return dict.fromkeys(names, 0.0)
    v = np.floor(xyz / edge).astype(np.int64)
    v = np.unique(v, axis=0)
    col = pd.DataFrame(v, columns=["i", "j", "k"]).groupby(["i", "j"]).k.agg(["max", "size"])
    top = (col["max"].values + 1) * edge
    skew, kurt = moments(top)
    return dict(mean=top.mean(), sd=top.std(), cv=top.std() / top.mean() if top.mean() > 0 else 0.0, median=np.median(top),
                p90=np.quantile(top, 0.9), max=top.max(), skew=skew, kurt=kurt, cover=len(col) / cells, depth=col["size"].mean() * edge)


rows = []
for path in sorted(glob.glob(os.path.join(layers_dir, "*_info.csv"))):
    scan = os.path.basename(path)[:-len("_info.csv")]
    row = dict(scan=scan, nonocarea=float(pd.read_csv(path).nonocarea.iloc[0]))
    for layer in ("fuelht", "hr0_10", "hr100_1000"):
        pts = pd.read_csv(os.path.join(layers_dir, f"{scan}_{layer}.csv"))
        xyz = pts[["X", "Y", "Z"]].to_numpy(float)
        xyz = xyz[np.hypot(xyz[:, 0], xyz[:, 1]) <= RADIUS] if len(xyz) else xyz
        row[f"{layer}_points"] = len(xyz)
        for edge in EDGES:
            for k, value in summarize(xyz, edge).items():
                row[f"{layer}_{int(round(edge * 100))}cm_{k}"] = value
    rows.append(row)
    print(scan, {k: v for k, v in row.items() if k.endswith("_points")}, flush=True)
out = pd.DataFrame(rows)
assert np.isfinite(out.drop(columns="scan").to_numpy(float)).all()
out.to_csv(out_csv, index=False)
print(len(out), "scans,", out.shape[1] - 1, "columns")
