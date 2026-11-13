"""Compares production metrics from treels_free.R's two modes, scan by scan, and matches the two inventories tree by tree.

For each metric: median and largest relative change (lidr vs treels), and the rank correlation across scans, since the site models
care most about whether scans keep their order. Trees match when their centres are within 0.5 m.

Usage: python benchmarks/treels_free_compare.py <out_dir> <metrics_out.csv> <trees_out.csv> [field_data.xlsx]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

out_dir, metrics_csv, trees_csv = sys.argv[1:4]
field_xlsx = sys.argv[4] if len(sys.argv) > 4 else None
scans = sorted({os.path.basename(p).rsplit("_", 2)[0] for p in glob.glob(os.path.join(out_dir, "*_metrics.csv"))})
scans = [s for s in scans if all(os.path.exists(os.path.join(out_dir, f"{s}_{m}_metrics.csv")) for m in ("treels", "lidr"))]
a = pd.concat([pd.read_csv(os.path.join(out_dir, f"{s}_treels_metrics.csv")) for s in scans]).set_index("scan")
b = pd.concat([pd.read_csv(os.path.join(out_dir, f"{s}_lidr_metrics.csv")) for s in scans]).set_index("scan")
print(len(scans), "scans with both modes")

rows = []
for c in [c for c in a.columns if c not in ("mode",) and not c.startswith("secs_")]:
    x, y = a[c].astype(float), b[c].astype(float)
    denom = np.where(np.abs(x) > 1e-9, np.abs(x), np.nan)
    rel = (y - x) / denom * 100
    rows.append(dict(metric=c, treels_median=x.median(), lidr_median=y.median(), median_change_pct=np.nanmedian(rel),
                     largest_change_pct=rel[np.nanargmax(np.abs(rel))] if np.isfinite(rel).any() else np.nan,
                     scans_changed=int((np.abs(y - x) > 1e-9 * np.maximum(1, np.abs(x))).sum()),
                     rank_r=x.rank().corr(y.rank()) if x.nunique() > 1 and y.nunique() > 1 else np.nan))
m = pd.DataFrame(rows)
m.round(4).to_csv(metrics_csv, index=False)
pd.set_option("display.width", 220, "display.max_rows", 300)
print(m.round(3).to_string(index=False))

t = []
for s in scans:
    ia = pd.read_csv(os.path.join(out_dir, f"{s}_treels_inv.csv"))
    ib = pd.read_csv(os.path.join(out_dir, f"{s}_lidr_inv.csv"))
    used = set()
    for _, r in ia.iterrows():
        d = np.hypot(ib.X - r.X, ib.Y - r.Y) if len(ib) else np.array([])
        j = int(np.argmin(d)) if len(d) else -1
        ok = j >= 0 and d[j] <= 0.5 and j not in used
        if ok:
            used.add(j)
        t.append(dict(scan=s, side="both" if ok else "treels only", dbh_treels=r.DBH, dbh_lidr=ib.DBH.iloc[j] if ok else np.nan,
                      h_treels=r.H, h_lidr=ib.H.iloc[j] if ok else np.nan, range_m=np.hypot(r.X, r.Y)))
    for j in set(range(len(ib))) - used:
        t.append(dict(scan=s, side="lidr only", dbh_lidr=ib.DBH.iloc[j], h_lidr=ib.H.iloc[j], range_m=np.hypot(ib.X.iloc[j], ib.Y.iloc[j])))
t = pd.DataFrame(t)
t.round(3).to_csv(trees_csv, index=False)
both = t[t.side == "both"]
print("\nTrees:", t.side.value_counts().to_dict())
if len(both):
    e = both.dbh_lidr - both.dbh_treels
    print(f"matched DBH (in): median diff {e.median():.2f}, mean abs diff {e.abs().mean():.2f}, within 1 in {np.mean(e.abs() <= 1):.2f}, "
          f"over 5 in {np.mean(e.abs() > 5):.2f}; height mean abs diff {np.abs(both.h_lidr - both.h_treels).mean():.2f} m")
for side in ("treels only", "lidr only"):
    g = t[t.side == side]
    if len(g):
        col = "dbh_treels" if side == "treels only" else "dbh_lidr"
        print(f"{side}: DBH median {g[col].median():.1f} in, range median {g.range_m.median():.1f} m")
secs = pd.DataFrame({m: d.filter(like="secs_").sum(axis=1) for m, d in (("treels", a), ("lidr", b))})
print("\nseconds per scan (median):", secs.median().round(0).to_dict())
print(pd.concat({"treels": a.filter(like="secs_").median(), "lidr": b.filter(like="secs_").median()}, axis=1).to_string())

if field_xlsx:
    import openpyxl
    sheet = openpyxl.load_workbook(field_xlsx).active
    field = {r[0]: float(r[1]) for r in sheet.iter_rows(min_row=2, values_only=True) if r[0]}
    f = pd.Series({s: field.get(s.rsplit("_", 1)[0], np.nan) for s in scans})
    for name, d in (("treels", a), ("lidr", b)):
        e = d.fuelbed_p90_cm - f
        print(f"fuel bed p90 vs field MFBD ({name}): MAE {e.abs().mean():.1f} cm, bias {e.mean():.1f}, r {np.corrcoef(d.fuelbed_p90_cm[f.notna()], f.dropna())[0, 1]:.2f}")
