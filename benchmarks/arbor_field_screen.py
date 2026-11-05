"""Tests simple false-stem screens on the field-matched scans, choosing each on one site and scoring it on the other.

Reads the stems and rotations from arbor_field_score.py. A screen is chosen on the lowest mean of plot basal area error
(m2/ha) and plot stem count error (stems) on its training site.

Usage: python benchmarks/arbor_field_screen.py <field_dir> <results_dir>
"""
import glob
import itertools
import os
import sys

import numpy as np
import pandas as pd

field_dir, results = sys.argv[1:3]
MATCH_M = 1.0
RADIUS = 10.0
inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
stems = pd.read_csv(os.path.join(results, "stems.csv"))
stems = stems[stems.dbh.notna()]
rotation = stems.groupby("plot").rotation.first()


def ba(values):
    return float(np.sum(np.pi * (np.asarray(values) / 200) ** 2)) * 10000 / (np.pi * RADIUS ** 2)


def dedupe(p, limit):
    """Keeps the stem with the most DBH points among any within limit of each other."""
    if limit <= 0 or len(p) < 2:
        return p
    p = p.sort_values("n_slice", ascending=False, na_position="last")
    keep = []
    for i, (x, y) in enumerate(zip(p.x.values, p.y.values)):
        if all(np.hypot(x - p.x.values[k], y - p.y.values[k]) > limit for k in keep):
            keep.append(i)
    return p.iloc[keep]


def evaluate(p_all, plots):
    rows = []
    for plot in plots:
        g = inventory[inventory.int_plot == plot]
        a = np.radians(g.azimuth.values + rotation[plot])
        fx, fy = g.distance.values * np.sin(a), g.distance.values * np.cos(a)
        p = p_all[p_all["plot"] == plot]
        inside = p[p.range_m <= RADIUS]
        pairs = []
        if len(p):
            d = np.hypot(fx[:, None] - p.x.values, fy[:, None] - p.y.values)
            ua, ub = set(), set()
            for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
                if d[i, j] > MATCH_M:
                    break
                if i not in ua and j not in ub:
                    ua.add(i)
                    ub.add(j)
                    pairs.append((i, j))
        err = [p.dbh.values[j] - g.dbh.values[i] for i, j in pairs]
        rows.append(dict(plot=plot, field=len(g), matched=len(pairs), n=len(inside), ba_err=ba(inside.dbh) - ba(g.dbh),
                         abs_err=np.sum(np.abs(err)), within_5=int(np.sum(np.abs(err) <= 5))))
    r = pd.DataFrame(rows)
    return dict(recall=r.matched.sum() / r.field.sum(), reported=r.n.sum(), field=r.field.sum(),
                precision=min(r.matched.sum() / max(r.n.sum(), 1), 1), good_dbh=r.within_5.sum() / r.field.sum(),
                dbh_mae=r.abs_err.sum() / max(r.matched.sum(), 1), ba_mae=r.ba_err.abs().mean(), ba_bias=r.ba_err.mean(),
                ba_median=r.ba_err.abs().median(), n_mae=(r.n - r.field).abs().mean(), n_bias=(r.n - r.field).mean())


def apply(p, rule):
    q = p[(p.dbh >= rule["min_dbh"]) & (p.dbh <= rule["max_dbh"]) & (p.height >= rule["min_h"])]
    if "arc" in q and q.arc.notna().any():
        q = q[(q.arc >= rule["min_arc"]) & (q.n_slice >= rule["min_n"])]
    if rule["merge"] > 0:
        q = pd.concat([dedupe(g, rule["merge"]) for _, g in q.groupby("plot")], ignore_index=True) if len(q) else q
    return q


grid = [dict(zip(("min_dbh", "max_dbh", "min_h", "min_arc", "min_n", "merge"), v)) for v in itertools.product(
    (0, 10), (1000, 100, 70), (0, 3, 5, 8), (0, 45, 60, 90, 120, 150), (0, 30, 100), (0, 0.5, 1.0))]
site_plots = {s: sorted(stems[stems.site == s]["plot"].unique()) for s in stems.site.unique()}
all_plots = sorted(stems["plot"].unique())
rows = []
heldout = {}
density_plots = {d: sorted(g["plot"].unique()) for d, g in stems.groupby("density")}
pd.set_option("display.width", 250)
for method in ("production", "arbor_hough", "arbor_map"):
    p_all = stems[stems.method == method]
    rows.append(dict(method=method, screen="none", test="all", **evaluate(p_all, all_plots)))
    for train, test in (("GAFSQ", "SCSRF"), ("SCSRF", "GAFSQ")):
        best, best_score = None, np.inf
        train_stems = p_all[p_all.site == train]
        for rule in grid:
            e = evaluate(apply(train_stems, rule), site_plots[train])
            s = e["ba_mae"] + e["n_mae"]
            if s < best_score:
                best, best_score = rule, s
        kept = apply(p_all[p_all.site == test], best)
        heldout.setdefault(method, []).append(kept)
        rows.append(dict(method=method, screen=f"chosen on {train}: {best}", test=test,
                         **evaluate(kept, site_plots[test])))
        rows.append(dict(method=method, screen="none", test=test, **evaluate(p_all[p_all.site == test], site_plots[test])))
for method in ("arbor_stock", "arbor_patched"):
    p_all = stems[stems.method == method]
    rows.append(dict(method=method, screen="none", test="all", **evaluate(p_all, all_plots)))
    for floor, min_h in ((10, 0), (10, 5)):
        q = p_all[(p_all.dbh >= floor) & (p_all.height >= min_h)]
        rows.append(dict(method=method, screen=f"dbh>={floor}, height>={min_h}", test="all", **evaluate(q, all_plots)))
        for site in site_plots:
            rows.append(dict(method=method, screen=f"dbh>={floor}, height>={min_h}", test=site,
                             **evaluate(q[q.site == site], site_plots[site])))
    d = p_all[p_all.direct.astype(str) == "True"]
    rows.append(dict(method=method, screen="direct measurements only", test="all", **evaluate(d, all_plots)))
for method, frames in heldout.items():
    kept = pd.concat(frames, ignore_index=True)
    rows.append(dict(method=method, screen="held-out sites pooled", test="all", **evaluate(kept, all_plots)))
    for density, plots in density_plots.items():
        rows.append(dict(method=method, screen="held-out sites pooled", test=density,
                         **evaluate(kept[kept["plot"].isin(plots)], plots)))
for method in ("production", "arbor_hough", "arbor_patched"):
    p_all = stems[stems.method == method]
    for density, plots in density_plots.items():
        rows.append(dict(method=method, screen="none", test=density, **evaluate(p_all[p_all["plot"].isin(plots)], plots)))
out = pd.DataFrame(rows)
out.round(3).to_csv(os.path.join(results, "screens.csv"), index=False)
print(out.round(2).to_string(index=False))

# Where the remaining error comes from
trees = pd.read_csv(os.path.join(results, "field_stems.csv"))
trees["err"] = trees.dbh - trees.field_dbh
print(trees.groupby(["method", "direct"]).err.agg(["size", "mean", lambda e: e.abs().mean(), lambda e: e.abs().median()]).round(2).to_string())
print(trees[(trees.method == "arbor_hough") & ~trees.found][["plot", "field_dbh", "field_height", "field_distance", "status", "species"]].to_string(index=False))
print(trees[(trees.method == "production") & ~trees.found].groupby("plot").size().to_string())
print(trees[(trees.method.isin(["arbor_hough", "production"])) & (trees.err.abs() > 10)][["method", "plot", "field_dbh", "dbh", "field_distance", "offset"]].round(1).to_string(index=False))
print(stems[stems.method.isin(["production", "arbor_hough"]) & (stems.range_m <= 10) & (stems.dbh > 100)][["method", "plot", "dbh", "height", "arc", "n_slice", "range_m"]].round(1).to_string(index=False))
