"""Check what the IntELiMon box-count fDim measures: slope by scale, for a set of PTX scans.

Reproduces the legacy fit (log10 box count against log10 of 1/volume) on the clipped cloud, then
reports local slopes as a usual fractal dimension (slope against 1/edge length).

Usage: python benchmarks/fdim_scales.py <output.csv> <scan.ptx> [<scan.ptx> ...]
"""
import os
import sys

import numpy as np
import pandas as pd

edges = np.array([0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6, 51.2])
out_csv, scans = sys.argv[1], sys.argv[2:]
rows = []
for path in scans:
    d = pd.read_csv(path, sep=" ", skiprows=10, header=None, usecols=[0, 1, 2],
                    names=["x", "y", "z"], dtype="float64", engine="pyarrow").to_numpy()
    d = d[(d[:, 0] != 0) & (d[:, 1] != 0) & (d[:, 2] != 0)]
    d = d[d[:, 0] ** 2 + d[:, 1] ** 2 <= 15 ** 2]
    counts = []
    for e in edges:
        # TreeLS anchors its grid on the scanner at (0, 0, 0), so the largest boxes split at the origin.
        k = np.floor(d / e).astype(np.int64) + 40_000
        counts.append(len(np.unique(k[:, 0] * 10_000_000_000 + k[:, 1] * 100_000 + k[:, 2])))
    counts = np.array(counts, dtype=float)
    x, y = np.log10(1 / edges ** 3), np.log10(counts)
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    local = -np.diff(y) / np.diff(np.log10(edges))
    row = {"scan": os.path.basename(path), "points": d.shape[0], "fDim_legacy": slope, "fInt": intercept,
           "r2": 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum(),
           "D_all_scales": slope * 3}
    for e1, v in zip(edges[:-1], local):
        row[f"D_{e1:g}"] = v
    use = (edges >= 0.1) & (edges <= 1.6)
    row["D_0.1_1.6"] = -np.polyfit(np.log10(edges[use]), y[use], 1)[0]
    rows.append(row)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
pd.DataFrame(rows).to_csv(out_csv, index=False)
