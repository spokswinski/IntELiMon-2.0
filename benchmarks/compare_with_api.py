"""Compare one local IntELiMon output folder with saved API metrics and inventory.

Usage: python benchmarks/compare_with_api.py <output_dir> <api_metrics.json> <api_inventory.json> <out.csv>
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

out_dir, api_metrics, api_inventory, out_csv = sys.argv[1:5]

api = json.load(open(api_metrics))
local = pd.read_csv(glob.glob(os.path.join(out_dir, "metrics", "*.csv"))[0]).iloc[0]
rows = []
for name, api_value in api.items():
    if name not in local.index:
        continue
    try:
        a, b = float(api_value), float(local[name])
    except (TypeError, ValueError):
        print("text:", name, api_value, local[name])
        continue
    rel = abs(b - a) / abs(a) if a else (0.0 if b == 0 else np.inf)
    rows.append((name, a, b, b - a, rel))
d = pd.DataFrame(rows, columns=["metric", "api", "local", "diff", "rel"])
d.sort_values("rel", ascending=False).to_csv(out_csv, index=False)

print("only in API:", [k for k in api if k not in local.index])
print("numeric compared:", len(d))
for tol, label in [(1e-9, "exact"), (1e-4, "<0.01%"), (0.01, "<1%"), (0.05, "<5%")]:
    print(label, int((d.rel < tol).sum()))
pd.set_option("display.width", 200)
pd.set_option("display.max_rows", 300)
print(d[d.rel >= 1e-9].sort_values("rel", ascending=False).round(6).to_string(index=False))

ia = pd.DataFrame(json.load(open(api_inventory))).apply(pd.to_numeric, errors="coerce")
il = pd.read_csv(glob.glob(os.path.join(out_dir, "Inventory", "*.csv"))[0])
matched = []
for _, r in ia.iterrows():
    dist = np.hypot(il.X - r.X, il.Y - r.Y)
    j = dist.idxmin()
    matched.append((r.TreeID, il.TreeID[j], dist[j], r.DBH, il.DBH[j], r.H, il.H[j]))
m = pd.DataFrame(matched, columns=["idA", "idL", "dist", "dbhA", "dbhL", "hA", "hL"])
g = m[m.dist < 0.25]
e = (g.dbhL - g.dbhA).abs()
print(f"stems API {len(ia)} local {len(il)}, matched {len(g)}, same IDs {(g.idA == g.idL).sum()}")
print(f"DBH abs diff in: median {e.median():.2f} max {e.max():.2f}; H abs max {(g.hL - g.hA).abs().max():.3f}")
print("API only:\n", m[m.dist >= 0.25].round(3).to_string(index=False))
print("local only:\n", il[~il.TreeID.isin(set(g.idL))][["TreeID", "X", "Y", "Radius", "H", "DBH"]].round(3).to_string(index=False))
