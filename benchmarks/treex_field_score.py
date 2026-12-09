"""Scores treeX's stems on the 18 field-matched GAFSQ and SCSRF plots the way tree_lists.py scores the TreeLS and arbor methods.

treeX (https://github.com/anditockner/treeX) is run on each scan's LAS with extractVegetation() and clustSplit(TLS = TRUE), and
leaves <run dir>/<plot>/<plot>/trees_dbh.txt (x, y, z, id, cluster, dbh in cm). The field map of each plot is turned by the rotation
in results/tree_lists/alignment.csv, so the turn is the one the other methods use. A treeX tree and a field tree match when they
are within 1 m, closest pairs first, one to one. Trees inside the 10 m plot that match no field tree are extras.

Usage: python benchmarks/treex_field_score.py <field dir> <treeX run dir> <alignment.csv> <out dir>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_dir, run_dir, alignment_csv, out_dir = sys.argv[1:5]
os.makedirs(out_dir, exist_ok=True)
MATCH_M, PLOT_RADIUS, CM_PER_IN = 1.0, 10.0, 2.54


def greedy(ax, ay, bx, by, limit):
    if len(ax) == 0 or len(bx) == 0:
        return []
    d = np.hypot(ax[:, None] - bx, ay[:, None] - by)
    pairs, ua, ub = [], set(), set()
    for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
        if d[i, j] > limit:
            break
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            pairs.append((i, j, d[i, j]))
    return pairs


inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
rotation = pd.read_csv(alignment_csv).set_index("plot")["rotation"]
rows, plot_rows = [], []
for plot, g in inventory.groupby("int_plot"):
    g = g.reset_index(drop=True)
    path = os.path.join(run_dir, str(plot), str(plot), "trees_dbh.txt")
    t = pd.read_csv(path, sep="\t") if os.path.exists(path) else pd.DataFrame(columns=["x", "y", "dbh"])
    a = np.radians(g.azimuth.values + rotation[plot])
    fx, fy = g.distance.values * np.sin(a), g.distance.values * np.cos(a)
    pairs = greedy(fx, fy, t.x.values, t.y.values, MATCH_M)
    hit = {i: (j, d) for i, j, d in pairs}
    for i, row in g.iterrows():
        j, d = hit.get(i, (None, np.nan))
        rows.append(dict(plot=plot, field_dbh_cm=row.dbh, found=j is not None, offset=d,
                         dbh_cm=t.dbh.values[j] if j is not None else np.nan))
    used = {j for _, j, _ in pairs}
    rng = np.hypot(t.x.values, t.y.values)
    extra = [k for k in range(len(t)) if k not in used and rng[k] <= PLOT_RADIUS]
    plot_rows.append(dict(plot=plot, field=len(g), found=len(pairs), reported_in_plot=int((rng <= PLOT_RADIUS).sum()),
                          extra=len(extra), extra_4in_and_over=int(sum(t.dbh.values[k] >= 4 * CM_PER_IN for k in extra)),
                          ran=os.path.exists(path)))
trees, plots = pd.DataFrame(rows), pd.DataFrame(plot_rows)
f = trees[trees.found]
err = f.dbh_cm - f.field_dbh_cm
summary = dict(method="treex", field_trees=len(trees), found=len(f), missed=len(trees) - len(f), recall=len(f) / len(trees),
               extra_trees=int(plots.extra.sum()), extra_4in_and_over=int(plots.extra_4in_and_over.sum()),
               precision=len(f) / (len(f) + plots.extra.sum()), dbh_bias_cm=err.mean(), dbh_mae_cm=err.abs().mean(),
               dbh_median_abs_err_cm=err.abs().median(), over_10cm_error=int((err.abs() > 10).sum()))
pd.DataFrame([summary]).round(3).to_csv(os.path.join(out_dir, "summary.csv"), index=False)
plots.to_csv(os.path.join(out_dir, "plots.csv"), index=False)
trees.round(3).to_csv(os.path.join(out_dir, "field_trees.csv"), index=False)
trees["class"] = pd.cut(trees.field_dbh_cm / CM_PER_IN, [0, 4, 6, 8, 10, 12, 14, 16, 100], right=False)
pd.set_option("display.width", 200)
print(pd.DataFrame([summary]).round(3).to_string(index=False))
print(plots.to_string(index=False))
print(trees.groupby("class", observed=True).found.agg(["sum", "count", "mean"]).round(2).to_string())
