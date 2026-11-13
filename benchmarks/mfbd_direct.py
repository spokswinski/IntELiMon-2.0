"""Tests heights used directly as MFBD, with no line fitted. The candidate is chosen inside each fold by mean absolute error on the
training plots, by plot and by site, and the whole search is repeated on shuffled field values. Also reports one named candidate
by site and plot.

Usage: python benchmarks/mfbd_direct.py <fuelbed.csv> <field_data.xlsx> <out_prefix> [shuffles]
"""
import sys

import numpy as np
import openpyxl
import pandas as pd

features_csv, field_xlsx, prefix = sys.argv[1:4]
SHUFFLES = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
NAMED = "arbor_no_trees_3m|cap2m|floor0cm|r10|10cm|connected_p90_obs"
sheet = openpyxl.load_workbook(field_xlsx).active
field = {r[0]: float(r[1]) for r in sheet.iter_rows(min_row=2, values_only=True) if r[0]}
d = pd.read_csv(features_csv)
d["key"] = d.scan.str.rsplit("_", n=1).str[0]
d = d[d.key.isin(field)].sort_values("scan").reset_index(drop=True)
y = d.key.map(field).to_numpy(float)
site = d.scan.str[:5].to_numpy()
names = np.array([c for c in d.columns if "|" in c and not c.endswith(("|cover", "|fill"))])
X = d[names].to_numpy(float) * 100
n = len(y)


def stats(p, yy):
    e = p - yy
    return dict(rmse=float(np.sqrt((e ** 2).mean())), mae=float(np.abs(e).mean()), bias=float(e.mean()), r2=float(1 - (e ** 2).sum() / ((yy - yy.mean()) ** 2).sum()), r=float(np.corrcoef(p, yy)[0, 1]))


def by_plot(yy):
    a = np.abs(X - yy[:, None])
    total = a.sum(0)
    picks = np.argmin(total - a, axis=1)
    return X[np.arange(n), picks], picks


def by_site(yy):
    a = np.abs(X - yy[:, None])
    total, p, picks = a.sum(0), np.zeros(n), {}
    for s in np.unique(site):
        m = site == s
        j = int(np.argmin(total - a[m].sum(0)))
        p[m], picks[s] = X[m, j], names[j]
    return p, picks


p_plot, picks = by_plot(y)
p_site, site_picks = by_site(y)
print(n, "plots,", len(names), "height candidates; no-lidar spread (SD of field)", round(y.std(ddof=1), 1))
print("plot held out", {k: round(v, 2) for k, v in stats(p_plot, y).items()})
print("site held out", {k: round(v, 2) for k, v in stats(p_site, y).items()})
print("plot picks", pd.Series(names[picks]).value_counts().head(4).to_dict())
print("site picks", site_picks)

rng = np.random.default_rng(1)
real_mae = np.abs(p_plot - y).mean()
real_site_mae = np.abs(p_site - y).mean()
null, null_site, within = [], [], []
for b in range(SHUFFLES):
    yy = rng.permutation(y)
    p, _ = by_plot(yy)
    null.append(np.abs(p - yy).mean())
    p, _ = by_site(yy)
    null_site.append(np.abs(p - yy).mean())
    yw = y.copy()
    for s in np.unique(site):
        k = np.flatnonzero(site == s)
        yw[k] = rng.permutation(y[k])
    p, _ = by_plot(yw)
    within.append(np.abs(p - yw).mean())
null, null_site, within = np.array(null), np.array(null_site), np.array(within)
print(f"plot held out MAE {real_mae:.1f}: shuffled median {np.median(null):.1f}, share as good {(null <= real_mae).mean():.4f}")
print(f"site held out MAE {real_site_mae:.1f}: shuffled median {np.median(null_site):.1f}, share as good {(null_site <= real_site_mae).mean():.4f}")
print(f"plot held out MAE {real_mae:.1f}, shuffled within site: median {np.median(within):.1f}, share as good {(within <= real_mae).mean():.4f}")

x = d[NAMED].to_numpy(float) * 100
print("\nNamed candidate:", NAMED)
print("all", {k: round(v, 2) for k, v in stats(x, y).items()})
for s in np.unique(site):
    m = site == s
    print(s, m.sum(), {k: round(v, 2) for k, v in stats(x[m], y[m]).items()}, "rank r", round(pd.Series(x[m]).corr(pd.Series(y[m]), method="spearman"), 2))
out = pd.DataFrame(dict(scan=d.scan, field_cm=y, named_cm=x.round(1), error=(x - y).round(1), picked_plot_heldout=p_plot.round(1), picked_site_heldout=p_site.round(1)))
print(out.to_string(index=False))
out.to_csv(prefix + "_direct_predictions.csv", index=False)
