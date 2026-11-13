"""Builds candidate fuel bed point clouds from the labelled points of benchmarks/mfbd_segment.R and measures each one's height.

A candidate is one source (which points are removed), one height cap, one floor and one radius. Each is measured on cube voxels of
10, 25, 50 and 100 cm. Heights are voxel centres, in m. Cells are columns inside the radius, leaving out 1 m around the scanner.
"Observed" columns are those with any return under 6 m, so a column with no fuel but a visible ground counts as zero depth, as a
field measurement would. "connected" follows the first run of voxels up from the lowest one, allowing one empty voxel, so foliage
hanging above a gap is not counted as fuel bed.

Usage: python benchmarks/mfbd_fuelbed.py <points_dir> <out.csv>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

points_dir, out_csv = sys.argv[1:3]
BASE, EDGES, RADII, FLOORS = 0.10, (0.10, 0.25, 0.50, 1.00), (10.0, 15.0), (0.0, 0.10)
COLUMNS = ["X", "Y", "Z", "cls", "arb", "wood", "Linearity", "kept", "shrub", "cwd"]


def sources(p, stems, instances):
    """Returns name -> mask of points kept, for each way of removing parts of the cloud."""
    no_stem = (p.cls != 20).to_numpy()
    arb = p.arb.to_numpy()
    tall = {h: instances.treeID[instances.top >= h].to_numpy() for h in (3, 5)}
    in_tree = {h: np.isin(arb, ids) for h, ids in tall.items()}
    x, y = p.X.to_numpy(), p.Y.to_numpy()

    def beside_stem(buffer):
        hit = np.zeros(len(p), bool)
        for s in stems.itertuples():
            hit |= (x - s.X) ** 2 + (y - s.Y) ** 2 <= (s.Radius + buffer) ** 2
        return hit

    kept = (p.kept == 1).to_numpy()
    fine = kept & (p.shrub == 0).to_numpy() & no_stem
    linear = fine & (p.Linearity > 0.8).to_numpy()
    coarse = (p.cwd == 1).to_numpy()
    return {
        "all_points": np.ones(len(p), bool),
        "no_ground_class": (p.cls != 2).to_numpy(),
        "no_stems": no_stem,
        "stem_cyl_25cm": no_stem & ~beside_stem(0.25),
        "stem_cyl_50cm": no_stem & ~beside_stem(0.50),
        "arbor_no_wood": no_stem & (p.wood == 0).to_numpy(),
        "arbor_no_instances": no_stem & (arb == 0),
        "arbor_no_trees_3m": no_stem & ~in_tree[3],
        "arbor_no_trees_5m": no_stem & ~in_tree[5],
        "arbor5m_stem_cyl_25cm": no_stem & ~in_tree[5] & ~beside_stem(0.25),
        "veg_kept": kept & no_stem,
        "fine": fine,
        "fine_arbor5m": fine & ~in_tree[5],
        "shrubs": (p.shrub == 1).to_numpy(),
        "hr0_10": linear,
        "hr100_1000": coarse,
        "hr0_10_plus_100_1000": linear | coarse,
    }


def measure(ix, iy, iz, edge, observed, prefix, row):
    """Adds the height statistics of one set of 10 cm voxels, regridded to cube voxels of edge."""
    names = ("mean_occ", "mean_obs", "median_obs", "p75_obs", "p90_obs", "p95_obs", "cover", "fill", "connected_mean_obs", "connected_p90_obs")
    tag = f"{prefix}|{int(round(edge * 100))}cm"
    if not len(ix):
        row.update({f"{tag}|{n}": 0.0 for n in names})
        return
    scale = BASE / edge
    # One integer per voxel sorts by column, then height, far faster than comparing rows
    key = np.unique((np.floor(ix * scale).astype(np.int64) + 1000) * 4000 ** 2 + (np.floor(iy * scale).astype(np.int64) + 1000) * 4000
                    + np.floor(iz * scale).astype(np.int64))
    v = np.column_stack([key // 4000 ** 2, (key // 4000) % 4000, key % 4000])
    new_col = np.r_[True, (v[1:, 0] != v[:-1, 0]) | (v[1:, 1] != v[:-1, 1])]
    starts = np.flatnonzero(new_col)
    ends = np.r_[starts[1:], len(v)]
    tops = (v[ends - 1, 2] + 0.5) * edge
    # A run ends at the first jump of more than one empty voxel in a column
    breaks = np.r_[False, (v[1:, 2] - v[:-1, 2]) > 2] & ~new_col
    run = np.cumsum(breaks) - np.cumsum(breaks)[starts][np.cumsum(new_col) - 1]
    first = run == 0
    last_first = np.flatnonzero(first & np.r_[(run[1:] != 0) | new_col[1:], True])
    connected = (v[last_first, 2] + 0.5) * edge
    n_obs = max(observed(edge), len(tops))

    def zeros(a):
        return np.r_[a, np.zeros(n_obs - len(a))]

    filled, joined = zeros(tops), zeros(connected)
    row.update({
        f"{tag}|mean_occ": tops.mean(), f"{tag}|mean_obs": filled.mean(), f"{tag}|median_obs": np.median(filled),
        f"{tag}|p75_obs": np.quantile(filled, 0.75), f"{tag}|p90_obs": np.quantile(filled, 0.9), f"{tag}|p95_obs": np.quantile(filled, 0.95),
        f"{tag}|cover": len(tops) / n_obs, f"{tag}|fill": len(v) * edge / n_obs,
        f"{tag}|connected_mean_obs": joined.mean(), f"{tag}|connected_p90_obs": np.quantile(joined, 0.9),
    })


rows = []
for info_path in sorted(glob.glob(os.path.join(points_dir, "*_info.csv"))):
    scan = os.path.basename(info_path)[:-len("_info.csv")]
    info = pd.read_csv(info_path).iloc[0]
    p = pd.read_csv(os.path.join(points_dir, f"{scan}_points.csv.gz"), usecols=COLUMNS)
    r = np.hypot(p.X, p.Y)
    p = p[(r >= 1) & (r <= max(RADII))].reset_index(drop=True)
    stems, inst = pd.read_csv(os.path.join(points_dir, f"{scan}_stems.csv")), pd.read_csv(os.path.join(points_dir, f"{scan}_instances.csv"))
    masks = sources(p, stems, inst)
    ix, iy, iz = np.floor(p.X.to_numpy() / BASE).astype(np.int64), np.floor(p.Y.to_numpy() / BASE).astype(np.int64), np.floor(p.Z.to_numpy() / BASE).astype(np.int64)
    # Reduce to 10 cm voxels first: a voxel belongs to a source if any of its points does
    base_key = (ix + 1000) * 4000 ** 2 + (iy + 1000) * 4000 + iz
    unique_key, inverse = np.unique(base_key, return_inverse=True)
    masks = {name: np.bincount(inverse, mask, len(unique_key)) > 0 for name, mask in masks.items()}
    ix, iy, iz = unique_key // 4000 ** 2 - 1000, (unique_key // 4000) % 4000 - 1000, unique_key % 4000
    centre = np.hypot((ix + 0.5) * BASE, (iy + 0.5) * BASE)
    row = dict(scan=scan, CBH=float(info.CBH), nonocarea=float(info.nonocarea))
    cbh_k = int(np.clip(np.floor(info.CBH / BASE), 1, 30))
    caps = {"1m": 10, "2m": 20, "3m": 30, "CBH": cbh_k}
    for radius in RADII:
        inside = centre <= radius

        def observed_cells(edge, cache={}):
            key = (scan, radius, edge)
            if key not in cache:
                s = BASE / edge
                cache[key] = len(np.unique((np.floor(ix[inside] * s).astype(np.int64) + 1000) * 4000 + np.floor(iy[inside] * s).astype(np.int64) + 1000))
            return cache[key]

        for name, mask in masks.items():
            m = mask & inside
            for cap, k_cap in caps.items():
                for floor in FLOORS:
                    k_floor = int(round(floor / BASE))
                    keep = m & (iz < k_cap) & (iz >= k_floor)
                    prefix = f"{name}|cap{cap}|floor{int(floor * 100)}cm|r{int(radius)}"
                    for edge in EDGES:
                        measure(ix[keep], iy[keep], iz[keep], edge, observed_cells, prefix, row)
    rows.append(row)
    print(scan, len(p), "points", len(row), "columns", flush=True)
out = pd.DataFrame(rows)
values = out.drop(columns="scan").to_numpy(float)
assert np.isfinite(values).all()
out.to_csv(out_csv, index=False)
print(len(out), "scans,", out.shape[1] - 1, "columns")
