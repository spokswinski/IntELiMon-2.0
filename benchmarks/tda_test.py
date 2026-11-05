"""Tests whether whole-scan topology metrics add to fDim for predicting field measurements on the 18 field plots.

Each target is modeled on fDim alone, then on fDim plus one topology metric. A metric is kept only if both hold for a target:
  1. Its leave-one-plot-out error is lower than fDim alone, by more than the best metric reaches in 95% of shuffles. Each
     shuffle moves all metrics together between plots, and takes the best gain across all metrics, so the search is paid for.
  2. It is also better than fDim alone when fitted on one site and tested on the other, in both directions.

Alpha filtration values are squared radii, so lifetimes are in metres of radius after a square root. Bars that never die are
dropped, so no metric holds an infinite value.

Usage: python benchmarks/tda_test.py <field_dir> <diagram_dir> <results_dir>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_dir, diagram_dir, results = sys.argv[1:4]
SHUFFLES, LONG_M = 2000, 0.25
rng = np.random.default_rng(3)
pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_columns", 40)


def metrics(path):
    d = pd.read_csv(path)
    d = d[np.isfinite(d.death)]
    d["life"] = np.sqrt(d.death) - np.sqrt(d.birth)
    row = {}
    for dim, g in d.groupby("dimension"):
        life = g.life[g.life > 0].values
        p = life / life.sum()
        row[f"H{dim}_total"] = life.sum()
        row[f"H{dim}_long"] = (life > LONG_M).sum()
        row[f"H{dim}_entropy"] = -(p * np.log(p)).sum() / np.log(len(p))
        row[f"H{dim}_p99"] = np.quantile(life, 0.99)
    return row


rows = []
for path in sorted(glob.glob(os.path.join(diagram_dir, "*.csv"))):
    scan, cloud = os.path.basename(path)[:-4].rsplit("_", 1)
    row = {f"{cloud}_{k}": v for k, v in metrics(path).items()}
    rows.append(dict(plot=int(scan.split("_")[1]), **row))
tda = pd.DataFrame(rows).groupby("plot").first()
assert np.isfinite(tda.values).all() and len(tda) == 18
tda.round(5).to_csv(os.path.join(results, "tda_metrics.csv"))

inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
selected = pd.read_csv(os.path.join(field_dir, "selected_IntELiMon_2.0_plots.csv")).set_index("plot")
fractal = pd.read_csv(os.path.join(results, "fractal_metrics.csv")).set_index("plot")
area = pd.read_csv(os.path.join(results, "unoccluded_area.csv")).set_index("plot")
plots = sorted(selected.index)
site = selected.site_code.reindex(plots).values
field = inventory.groupby("int_plot").agg(stems=("dbh", "size"), ba=("dbh", lambda v: (np.pi * (v / 200) ** 2).sum() * 10000 / (np.pi * 100)),
                                          qmd=("dbh", lambda v: np.sqrt((v ** 2).mean())), height=("height", "mean")).reindex(plots)
targets = pd.DataFrame(dict(log_stems=np.log(field.stems), log_ba=np.log(field.ba), qmd=field.qmd, height=field.height), index=plots)
fdim = fractal.fDim.reindex(plots).values
X = tda.reindex(plots)
X = pd.DataFrame((X - X.mean()) / X.std(), index=plots, columns=X.columns)
names = list(X.columns)


def predict(train_x, train_y, test_x):
    a = np.column_stack([np.ones(len(train_x)), train_x])
    return np.column_stack([np.ones(len(test_x)), test_x]) @ np.linalg.lstsq(a, train_y, rcond=None)[0]


def rmse_loo(x, y):
    n = len(y)
    return np.sqrt(np.mean([(predict(np.delete(x, i, 0), np.delete(y, i), x[[i]])[0] - y[i]) ** 2 for i in range(n)]))


def rmse_site(x, y, s):
    return {t: np.sqrt(np.mean((predict(x[site != t], y[site != t], x[site == t]) - y[site == t]) ** 2)) for t in s}


print("=== Does topology track fDim, points or the open area? Rank correlations, then rank correlation with stems")
points = fractal.points.reindex(plots).values
open_area = area.nonocarea.reindex(plots).values
info = pd.DataFrame({m: dict(fDim=pd.Series(X[m].values).corr(pd.Series(fdim), method="spearman"),
                             points=pd.Series(X[m].values).corr(pd.Series(points), method="spearman"),
                             unoccluded=pd.Series(X[m].values).corr(pd.Series(open_area), method="spearman"),
                             stems=pd.Series(X[m].values).corr(pd.Series(field.stems.values), method="spearman")) for m in names}).T
print(info.round(2).to_string())
print("\nfDim with stems", round(pd.Series(fdim).corr(pd.Series(field.stems.values), method="spearman"), 2),
      " fDim with unoccluded area", round(pd.Series(fdim).corr(pd.Series(open_area), method="spearman"), 2))

summary = []
detail = []
sites = sorted(set(site))
for target in targets.columns:
    y = targets[target].values
    base_x = fdim.reshape(-1, 1)
    base_loo, base_site = rmse_loo(base_x, y), rmse_site(base_x, y, sites)
    gains = {}
    for m in names:
        x = np.column_stack([fdim, X[m].values])
        loo, by_site = rmse_loo(x, y), rmse_site(x, y, sites)
        gains[m] = base_loo - loo
        detail.append(dict(target=target, metric=m, base_loo=base_loo, loo=loo, gain=base_loo - loo,
                           **{f"site_{t}_gain": base_site[t] - by_site[t] for t in sites}))
    null = np.empty(SHUFFLES)
    for b in range(SHUFFLES):
        order = rng.permutation(len(plots))
        null[b] = max(base_loo - rmse_loo(np.column_stack([fdim, X[m].values[order]]), y) for m in names)
    best = max(gains, key=gains.get)
    row = [d for d in detail if d["target"] == target and d["metric"] == best][0]
    summary.append(dict(target=target, fdim_rmse=base_loo, sd=y.std(ddof=1), best_metric=best, best_rmse=base_loo - gains[best], gain=gains[best], shuffle_95=np.quantile(null, 0.95),
                        share_shuffled_as_good=np.mean(null >= gains[best]), **{f"site_{t}_gain": row[f"site_{t}_gain"] for t in sites},
                        passes=bool(np.mean(null >= gains[best]) <= 0.05 and all(row[f"site_{t}_gain"] > 0 for t in sites))))
summary = pd.DataFrame(summary)
detail = pd.DataFrame(detail)
summary.round(4).to_csv(os.path.join(results, "tda_test.csv"), index=False)
detail.round(4).to_csv(os.path.join(results, "tda_test_detail.csv"), index=False)
print("\n=== Best topology metric added to fDim, by target (lower RMSE is better; gain is RMSE removed)")
print(summary.round(3).to_string(index=False))
print("\n=== Metrics that improve on fDim at both sites and by plot")
print(detail[(detail.gain > 0) & (detail[[f"site_{t}_gain" for t in sites]] > 0).all(axis=1)].round(3).to_string(index=False))
