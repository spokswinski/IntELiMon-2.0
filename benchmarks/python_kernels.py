"""Time Python versions of the slowest legacy steps on one PTX scan.

This is a speed test of the data flow, not a validated port. The only value checked against
production is per_gap.

Usage: python benchmarks/python_kernels.py <scan.ptx> [api_metrics.json]
"""
import json
import sys
import time

import numpy as np
import pandas as pd
import psutil
from scipy.spatial import cKDTree

path = sys.argv[1]
timings = {}


def step(name, t0):
    timings[name] = time.perf_counter() - t0
    print(f"{name}: {timings[name]:.2f} s, peak {psutil.Process().memory_info().peak_wset / 2**30:.2f} GB", flush=True)


t0 = time.perf_counter()
with open(path) as f:
    n_col, n_row = int(f.readline()), int(f.readline())
try:
    d = pd.read_csv(path, sep=" ", skiprows=10, header=None, usecols=[0, 1, 2],
                    names=["x", "y", "z"], dtype="float64", engine="pyarrow")
except (ImportError, ValueError):
    d = pd.read_csv(path, sep=" ", skiprows=10, header=None, usecols=[0, 1, 2],
                    names=["x", "y", "z"], dtype="float64")
xyz = d.to_numpy(dtype=np.float32)
del d
step("read PTX", t0)

# Spherical voxels: one pass over pulses in place of 40 per-pulse columns and a raster stack.
t0 = time.perf_counter()
n_rad, agg, bin_max = 40, 10, 40
returned = ~(xyz[:, 0] == 0) | ~(xyz[:, 1] == 0) | ~(xyz[:, 2] == 0)
per_gap = (1 - returned.mean()) * 100
col = np.arange(xyz.shape[0]) // n_row
row = np.arange(xyz.shape[0]) % n_row
cell = (col // agg) * (n_row // agg + 1) + row // agg
n_cell = int(cell.max()) + 1
pulses = np.bincount(cell, minlength=n_cell)
dist = np.sqrt((xyz[returned] ** 2).sum(axis=1))
bins = np.minimum(dist.astype(np.int32), n_rad)
hits = np.bincount(cell[returned] * (n_rad + 1) + bins, minlength=n_cell * (n_rad + 1))
hits = hits.reshape(n_cell, n_rad + 1)[:, :n_rad].astype(np.float32)
entering = pulses[:, None] - np.hstack([np.zeros((n_cell, 1)), np.cumsum(hits, axis=1)[:, :-1]])
with np.errstate(divide="ignore", invalid="ignore"):
    prop = hits / entering
del dist, bins, col, row, cell
step("spherical pulse counts and proportions", t0)

# Clip to the plot radius and thin to 2 cm voxels, as the legacy pipeline does before kNN.
t0 = time.perf_counter()
p = xyz[returned & (xyz[:, 0] ** 2 + xyz[:, 1] ** 2 <= 15 ** 2)]
del xyz, returned
keys = np.floor(p / 0.02).astype(np.int64)
keys = keys - keys.min(axis=0)
key = keys[:, 0] * 2_000_000 * 2_000_000 + keys[:, 1] * 2_000_000 + keys[:, 2]
_, first = np.unique(key, return_index=True)
thin = p[first].astype(np.float64)
del key, keys
step(f"clip and 2 cm voxel ({thin.shape[0]:,} points)", t0)

# kNN features: verticality and eigenentropy from k = 25 neighbours.
t0 = time.perf_counter()
_, idx = cKDTree(thin).query(thin, k=25, workers=-1)
step("kNN query k=25", t0)

t0 = time.perf_counter()
vert = np.empty(thin.shape[0], np.float32)
entropy = np.empty(thin.shape[0], np.float32)
for start in range(0, thin.shape[0], 200_000):
    block = thin[idx[start:start + 200_000]]
    block = block - block.mean(axis=1, keepdims=True)
    cov = np.einsum("nki,nkj->nij", block, block) / 24
    val, vec = np.linalg.eigh(cov)
    val = np.clip(val, 1e-15, None)
    share = val / val.sum(axis=1, keepdims=True)
    entropy[start:start + 200_000] = -(share * np.log(share)).sum(axis=1)
    vert[start:start + 200_000] = np.degrees(np.arccos(np.abs(vec[:, 2, 0])))
step("eigen features", t0)

print(f"total {sum(timings.values()):.1f} s")
print(f"peak memory {psutil.Process().memory_info().peak_wset / 2**30:.2f} GB")
print("spherical array", prop.shape, f"{prop.nbytes / 2**20:.0f} MB")
if len(sys.argv) > 2:
    api = json.load(open(sys.argv[2]))
    print(f"per_gap python {per_gap:.10f} api {float(api['per_gap']):.10f}")
