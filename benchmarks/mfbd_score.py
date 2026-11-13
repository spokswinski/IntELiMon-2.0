"""Scores the fuel bed candidates of benchmarks/mfbd_fuelbed.py against field mean fuel bed depth.

Field values are taken to be cm, and candidate heights in m are multiplied by 100 for the direct comparison. With thousands of
candidates and few plots the best in-sample match is mostly chance, so the held-out figures choose the candidate inside each fold,
using only the training plots, and the shuffle test repeats that whole search on shuffled field values.

Usage: python benchmarks/mfbd_score.py <fuelbed.csv> <field_data.xlsx> <api_flsmr.csv> <out_prefix> [shuffles]
"""
import sys

import numpy as np
import openpyxl
import pandas as pd

features_csv, field_xlsx, api_csv, prefix = sys.argv[1:5]
SHUFFLES = int(sys.argv[5]) if len(sys.argv) > 5 else 500
pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_columns", 40, "display.max_colwidth", 70)

sheet = openpyxl.load_workbook(field_xlsx).active
field = {r[0]: float(r[1]) for r in sheet.iter_rows(min_row=2, values_only=True) if r[0]}
d = pd.read_csv(features_csv)
d["key"] = d.scan.str.rsplit("_", n=1).str[0]
d = d[d.key.isin(field) & ~d.key.isin(["AZCNF_0191_20221012"])].sort_values("scan").reset_index(drop=True)
y = d.key.map(field).to_numpy(float)
site = d.scan.str[:5].to_numpy()
names = [c for c in d.columns if "|" in c]
X = d[names].to_numpy(float)
n = len(y)
print(n, "plots,", len(names), "candidates; field MFBD mean", round(y.mean(), 1), "range", y.min(), y.max())
heights = np.array([not (c.endswith("|cover") or c.endswith("|fill")) for c in names])
source = np.array([c.split("|")[0] for c in names])


def rmse(e):
    return float(np.sqrt(np.mean(e ** 2)))


def summary(label, p, yy=y):
    p = np.maximum(p, 0)
    e = p - yy
    return dict(method=label, n=len(yy), rmse=rmse(e), mae=float(np.abs(e).mean()), bias=float(e.mean()),
                r2=float(1 - (e ** 2).sum() / ((yy - yy.mean()) ** 2).sum()), r=float(np.corrcoef(p, yy)[0, 1]) if np.std(p) > 0 else 0.0)


def fit_best(Xt, yt, Xs):
    """Chooses the candidate with the best straight line on the training plots and predicts the held-out ones."""
    xc, yc = Xt - Xt.mean(0), yt - yt.mean()
    sxx, sxy = (xc ** 2).sum(0), xc.T @ yc
    score = np.divide(sxy ** 2, sxx, out=np.zeros_like(sxy), where=sxx > 1e-12)
    j = int(np.argmax(score))
    b = sxy[j] / sxx[j] if sxx[j] > 1e-12 else 0.0
    return yt.mean() + b * (Xs[:, j] - Xt[:, j].mean()), j


def fit_two(Xt, yt, Xs):
    """Adds a second candidate chosen on the residuals, with both removed of the first candidate's line."""
    _, j = fit_best(Xt, yt, Xs)
    xc = Xt - Xt.mean(0)
    x1 = xc[:, j]
    s11 = (x1 ** 2).sum()
    if s11 < 1e-12:
        return np.full(len(Xs), yt.mean()), (j, j)
    yc = yt - yt.mean()
    ry = yc - x1 * (x1 @ yc) / s11
    rx = xc - np.outer(x1, (x1 @ xc) / s11)
    sxx, sxy = (rx ** 2).sum(0), rx.T @ ry
    score = np.divide(sxy ** 2, sxx, out=np.zeros_like(sxy), where=sxx > 1e-6)
    k = int(np.argmax(score))
    A = np.column_stack([np.ones(len(yt)), Xt[:, j], Xt[:, k]])
    return np.column_stack([np.ones(len(Xs)), Xs[:, j], Xs[:, k]]) @ np.linalg.lstsq(A, yt, rcond=None)[0], (j, k)


def direct_best(Xt, yt):
    return int(np.argmin(np.abs(Xt * 100 - yt[:, None]).mean(0)))


def folds(groups):
    return [(groups != g, groups == g) for g in np.unique(groups)]


def nested(fit, groups, yy=y, XX=X):
    p, picks = np.zeros(n), []
    for tr, te in folds(groups):
        p[te], j = fit(XX[tr], yy[tr], XX[te])
        picks.append(j)
    return p, picks


plots = np.arange(n)
rows = [
    summary("mean of other plots (no lidar)", np.array([y[np.arange(n) != i].mean() for i in range(n)])),
    summary("mean of other plots at the same site (no lidar)", np.array([y[(site == site[i]) & (np.arange(n) != i)].mean() for i in range(n)])),
]
one, one_picks = nested(fit_best, plots)
two, two_picks = nested(fit_two, plots)
rows.append(summary("best candidate + line, chosen per fold, plot held out", one))
rows.append(summary("best two candidates, chosen per fold, plot held out", two))
site_one, site_picks = nested(fit_best, site)
rows.append(summary("best candidate + line, chosen per fold, site held out", site_one))
direct = np.zeros(n)
direct_picks = []
Xh = X[:, heights]
hnames = np.array(names)[heights]
for tr, te in folds(plots):
    j = direct_best(Xh[tr], y[tr])
    direct[te] = Xh[te, j] * 100
    direct_picks.append(hnames[j])
rows.append(summary("best direct height (no line), chosen per fold, plot held out", direct))
result = pd.DataFrame(rows)
print("\n=== Held-out skill (cm)")
print(result.round(2).to_string(index=False))
result.to_csv(prefix + "_heldout.csv", index=False)

print("\nPicks across plot-held-out folds:", pd.Series([names[j] for j in one_picks]).value_counts().head(6).to_dict())
print("Picks across site-held-out folds:", [names[j] for j in site_picks])
print("Direct picks:", pd.Series(direct_picks).value_counts().head(4).to_dict())

if True:
    print(f"\n=== Held-out by site: error for each held-out site, best candidate + line")
    for s in np.unique(site):
        print(s, (site == s).sum(), "plots: RMSE", round(rmse(np.maximum(site_one[site == s], 0) - y[site == s]), 1), " site mean of field", round(y[site == s].mean(), 1))

print("\n=== Each source on its own: search limited to that source, chosen per fold, plot held out")
source_rows = []
for s in sorted(set(source)):
    m = source == s
    p, picks = nested(fit_best, plots, y, X[:, m])
    sp, _ = nested(fit_best, site, y, X[:, m])
    source_rows.append(dict(source=s, heldout_rmse=rmse(np.maximum(p, 0) - y), heldout_r2=summary("", p)["r2"], site_heldout_rmse=rmse(np.maximum(sp, 0) - y), usual_pick=pd.Series(np.array(names)[m][picks]).mode()[0]))
source_table = pd.DataFrame(source_rows).sort_values("heldout_rmse")
print(source_table.round(2).to_string(index=False))
source_table.to_csv(prefix + "_sources.csv", index=False)

print("\n=== Best matches in sample, optimistic and listed only to show what was found")
xc, yc = X - X.mean(0), y - y.mean()
with np.errstate(all="ignore"):
    r = (xc.T @ yc) / np.sqrt((xc ** 2).sum(0) * (yc ** 2).sum())
r = np.nan_to_num(r)
loo_rows = []
for j in np.argsort(-np.abs(r))[:25]:
    p = np.array([np.polyval(np.polyfit(np.delete(X[:, j], i), np.delete(y, i), 1), X[i, j]) for i in range(n)])
    loo_rows.append(dict(candidate=names[j], r=r[j], loo_rmse=rmse(np.maximum(p, 0) - y)))
top = pd.DataFrame(loo_rows)
print(top.round(3).to_string(index=False))
top.to_csv(prefix + "_top_in_sample.csv", index=False)

print("\n=== Closest direct heights in sample, no line fitted, optimistic")
mae = np.abs(Xh * 100 - y[:, None]).mean(0)
direct_rows = []
for j in np.argsort(mae)[:15]:
    e = Xh[:, j] * 100 - y
    direct_rows.append(dict(candidate=hnames[j], mae=mae[j], rmse=rmse(e), bias=e.mean(), r=np.corrcoef(Xh[:, j], y)[0, 1] if Xh[:, j].std() > 0 else 0))
direct_table = pd.DataFrame(direct_rows)
print(direct_table.round(2).to_string(index=False))
direct_table.to_csv(prefix + "_direct.csv", index=False)

print("\n=== Natural fuel bed definitions, fixed in advance: 15 m radius, 25 cm voxels, floor 0, connected mean over observed columns")
fixed_rows = []
for s in sorted(set(source)):
    for cap in ("1m", "2m", "3m", "CBH"):
        c = f"{s}|cap{cap}|floor0cm|r15|25cm|connected_mean_obs"
        x = d[c].to_numpy(float)
        p = np.array([np.polyval(np.polyfit(np.delete(x, i), np.delete(y, i), 1), x[i]) for i in range(n)])
        fixed_rows.append(dict(source=s, cap=cap, direct_mae=np.abs(x * 100 - y).mean(), direct_bias=(x * 100 - y).mean(), r=np.corrcoef(x, y)[0, 1] if x.std() > 0 else 0, loo_rmse=rmse(np.maximum(p, 0) - y)))
fixed = pd.DataFrame(fixed_rows).sort_values("loo_rmse")
print(fixed.round(2).head(20).to_string(index=False))
fixed.to_csv(prefix + "_fixed.csv", index=False)

api = pd.read_csv(api_csv).set_index("scan").api_MFBD.reindex(d.scan).to_numpy(float)
m = np.isfinite(api)
print("\n=== Production MFBD model from the API, FLSMR only; those plots may be its training plots")
fl = pd.DataFrame([summary("production FLSMR model (API)", api[m], y[m]), summary("best candidate + line, plot held out", one[m], y[m]),
                   summary("best candidate + line, site held out", site_one[m], y[m])])
print(fl.round(2).to_string(index=False))
fl.to_csv(prefix + "_flsmr.csv", index=False)

print("\n=== Shuffle test: the whole search repeated on shuffled field values")
rng = np.random.default_rng(1)
real_one, real_site = rmse(np.maximum(one, 0) - y), rmse(np.maximum(site_one, 0) - y)
null_one, null_within = [], []
for b in range(SHUFFLES):
    yy = rng.permutation(y)
    p, _ = nested(fit_best, plots, yy)
    null_one.append(rmse(np.maximum(p, 0) - yy))
    # Keeps plots within their site, which asks whether lidar adds anything beyond site differences
    yw = y.copy()
    for s in np.unique(site):
        k = np.flatnonzero(site == s)
        yw[k] = rng.permutation(y[k])
    p, _ = nested(fit_best, plots, yw)
    null_within.append(rmse(np.maximum(p, 0) - yw))
null_one, null_within = np.array(null_one), np.array(null_within)
print(f"plot held out RMSE {real_one:.1f}; shuffled median {np.median(null_one):.1f}; share of shuffles as good {(null_one <= real_one).mean():.3f}")
print(f"shuffled within site only: median {np.median(null_within):.1f}; share as good {(null_within <= real_one).mean():.3f}")

pd.DataFrame(dict(scan=d.scan, site=site, field=y, heldout_plot=np.maximum(one, 0), heldout_site=np.maximum(site_one, 0), heldout_two=np.maximum(two, 0), direct_pick=direct)).round(2).to_csv(prefix + "_predictions.csv", index=False)
