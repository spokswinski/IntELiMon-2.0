"""Tests column width for the fuel bed height, keeping height at 10 cm voxels, and compares with field MFBD with no fitted line.

Points are removed as in the named source, then each column of the given width takes the first connected run of 10 cm voxels up from
its lowest voxel, allowing one empty voxel. Columns observed with any return but no fuel count as zero. "within r" is the correlation
after subtracting each site's mean from both sides, since field crews and protocols differ between sites.

Usage: python benchmarks/mfbd_column_scale.py <points_dir> <field_data.xlsx> <out.csv>
"""
import glob
import os
import sys

import numpy as np
import openpyxl
import pandas as pd

points_dir, field_xlsx, out_csv = sys.argv[1:4]
WIDTHS, RADII, CAP = (0.10, 0.25, 0.50, 1.00), (10.0, 15.0), 20
sheet = openpyxl.load_workbook(field_xlsx).active
field = {r[0]: float(r[1]) for r in sheet.iter_rows(min_row=2, values_only=True) if r[0]}
rows = []
for info in sorted(glob.glob(os.path.join(points_dir, "*_info.csv"))):
    scan = os.path.basename(info)[:-len("_info.csv")]
    p = pd.read_csv(os.path.join(points_dir, f"{scan}_points.csv.gz"), usecols=["X", "Y", "Z", "cls", "arb"])
    inst = pd.read_csv(os.path.join(points_dir, f"{scan}_instances.csv"))
    r0 = np.hypot(p.X, p.Y)
    p = p[(r0 >= 1) & (r0 <= max(RADII))]
    x, y, z = p.X.to_numpy(), p.Y.to_numpy(), p.Z.to_numpy()
    r = np.hypot(x, y)
    no_stem, arb = (p.cls != 20).to_numpy(), p.arb.to_numpy()
    sources = {
        "arbor_no_trees_3m": no_stem & ~np.isin(arb, inst.treeID[inst.top >= 3]),
        "arbor_no_trees_5m": no_stem & ~np.isin(arb, inst.treeID[inst.top >= 5]),
        "no_stems": no_stem,
    }
    row = dict(scan=scan, field=field[scan.rsplit("_", 1)[0]])
    k = np.floor(z / 0.1).astype(np.int64)
    for radius in RADII:
        inside = r <= radius
        for width in WIDTHS:
            i, j = np.floor(x / width).astype(np.int64) + 1000, np.floor(y / width).astype(np.int64) + 1000
            n_obs = len(np.unique(i[inside] * 4000 + j[inside]))
            for name, mask in sources.items():
                m = inside & mask & (k < CAP)
                key = np.unique((i[m] * 4000 + j[m]) * 4000 + k[m])
                col, level = key // 4000, key % 4000
                new = np.r_[True, col[1:] != col[:-1]]
                breaks = np.r_[False, np.diff(level) > 2] & ~new
                total = np.cumsum(breaks)
                run = total - total[np.flatnonzero(new)][np.cumsum(new) - 1]
                first = run == 0
                last = np.flatnonzero(first & np.r_[(run[1:] != 0) | new[1:], True])
                h = np.r_[(level[last] + 0.5) * 10, np.zeros(max(n_obs - len(last), 0))]
                tag = f"{name}|r{int(radius)}|{int(round(width * 100))}cm"
                row[f"{tag}|mean"] = h.mean()
                for q in (50, 75, 90, 95):
                    row[f"{tag}|p{q}"] = np.quantile(h, q / 100)
    rows.append(row)
    print(scan, flush=True)
d = pd.DataFrame(rows)
d = d[d.scan.str.rsplit("_", n=1).str[0].isin(field)].reset_index(drop=True)
y = d.field.to_numpy(float)
site = d.scan.str[:5]
out = []
for c in [c for c in d.columns if "|" in c]:
    v = d[c].to_numpy(float)
    e = v - y
    a, b = pd.Series(v) - pd.Series(v).groupby(site).transform("mean"), pd.Series(y) - pd.Series(y).groupby(site).transform("mean")
    name, radius, width, stat = c.split("|")
    out.append(dict(source=name, radius=radius, width=width, stat=stat, mae=np.abs(e).mean(), rmse=np.sqrt((e ** 2).mean()), bias=e.mean(), r=np.corrcoef(v, y)[0, 1], within_r=np.corrcoef(a, b)[0, 1]))
out = pd.DataFrame(out).round(2)
out.to_csv(out_csv, index=False)
pd.set_option("display.width", 200, "display.max_rows", 200)
print(out[out.source == "arbor_no_trees_3m"].sort_values(["radius", "width", "stat"]).to_string(index=False))
print("\nBest for each column width across sources, radii and statistics, by mean absolute error")
print(out.sort_values("mae").groupby("width").head(3).sort_values(["width", "mae"]).to_string(index=False))
