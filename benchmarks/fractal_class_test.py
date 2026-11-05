"""Tests whether scan-level metrics such as fDim and fInt could set the tree, sapling and shrub limits for each scan.

Three checks: what each metric tracks, whether it follows the class rule's errors, and whether two tiers of limits split on
the metric beat one set of limits on held-out plots. The tier test is run on shuffled metric values too, to show how much
gain comes from having two sets of limits rather than from the metric. Only limits applied after arbor are tested here,
not arbor's own parameters.

Usage: python benchmarks/fractal_class_test.py <field_dir> <results_dir> <shape.csv> <fractal.csv>
"""
import glob
import itertools
import os
import sys

import numpy as np
import pandas as pd

field_dir, results, shape_path, fractal_path = sys.argv[1:5]
MATCH_M, RADIUS, SHUFFLES = 1.0, 10.0, 200
FIXED = (0.6, 5, 0.09)
pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_columns", 40)
rng = np.random.default_rng(1)

inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
selected = pd.read_csv(os.path.join(field_dir, "selected_IntELiMon_2.0_plots.csv")).set_index("plot")
stems = pd.read_csv(os.path.join(results, "stems.csv"))
stems = stems[stems.method == "arbor_hough"].merge(pd.read_csv(shape_path), on=["plot", "TreeID"], how="left", suffixes=("", "_s"))
rotation = stems.groupby("plot").rotation.first()
frac = pd.read_csv(fractal_path).set_index("plot")
plots = sorted(frac.index)
site = selected.site_code.reindex(plots)
METRICS = [c for c in frac.columns if c not in ("scan", "points", "voxels_2cm", "voxels_10cm")]
grid = list(itertools.product((0.3, 0.4, 0.5, 0.6, 0.7, 0.8), (3, 4, 5, 6, 8), (0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.12, 0.15)))


def ba(values):
    return float(np.sum(np.pi * (np.asarray(values) / 200) ** 2)) * 10000 / (np.pi * RADIUS ** 2)


def merge_close(g):
    g = g.sort_values("ring_share", ascending=False)
    x, y, keep = g.x.values, g.y.values, []
    for i in range(len(g)):
        if all(np.hypot(x[i] - x[k], y[i] - y[k]) > 1.0 for k in keep):
            keep.append(i)
    return g.iloc[keep]


def plot_row(k, g, plot):
    a = np.radians(g.azimuth.values + rotation[plot])
    fx, fy = g.distance.values * np.sin(a), g.distance.values * np.cos(a)
    inside = k[k.range_m <= RADIUS]
    matched, err = 0, 0.0
    if len(k):
        d = np.hypot(fx[:, None] - k.x.values, fy[:, None] - k.y.values)
        ua, ub = set(), set()
        for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
            if d[i, j] > MATCH_M:
                break
            if i not in ua and j not in ub:
                ua.add(i)
                ub.add(j)
                matched += 1
                err += abs(k.dbh.values[j] - g.dbh.values[i])
    return dict(field=len(g), matched=matched, n=len(inside), ba_err=ba(inside.dbh) - ba(g.dbh), abs_err=err)


by_plot = {p: stems[stems["plot"] == p] for p in plots}
fields = {p: inventory[inventory.int_plot == p] for p in plots}
table = {}
for rule in grid:
    ring, height, width = rule
    for p in plots:
        s = by_plot[p]
        table[rule, p] = plot_row(merge_close(s[(s.ring_share >= ring) & (s.width_m >= width) & (s.climb_h >= height)]), fields[p], p)


def score(assignment):
    r = pd.DataFrame([table[rule, p] for p, rule in assignment.items()])
    return dict(found=r.matched.sum() / r.field.sum(), reported=int(r.n.sum()), dbh_mae=r.abs_err.sum() / max(r.matched.sum(), 1),
                ba_mae=r.ba_err.abs().mean(), ba_bias=r.ba_err.mean(), n_mae=(r.n - r.field).abs().mean())


def best_rule(train):
    """Same aim as arbor_stem_classes.py: lowest basal area error plus count error."""
    if not len(train):
        return FIXED
    return min(grid, key=lambda rule: np.mean([abs(table[rule, p]["ba_err"]) + abs(table[rule, p]["n"] - table[rule, p]["field"]) for p in train]))


def folds(kind):
    if kind == "site":
        return [([p for p in plots if site[p] != s], [p for p in plots if site[p] == s]) for s in sorted(site.unique())]
    return [([q for q in plots if q != p], [p]) for p in plots]


def one_tier(kind):
    out = {}
    for train, test in folds(kind):
        rule = best_rule(train)
        out.update({p: rule for p in test})
    return out


def two_tiers(values, kind):
    out = {}
    for train, test in folds(kind):
        cut = np.median([values[p] for p in train])
        low, high = best_rule([p for p in train if values[p] <= cut]), best_rule([p for p in train if values[p] > cut])
        out.update({p: (low if values[p] <= cut else high) for p in test})
    return out


print("=== What each metric tracks (rank correlation across", len(plots), "scans)")
context = frac.assign(field_stems=pd.Series({p: len(fields[p]) for p in plots}), density=selected.density_class.reindex(plots).map({"Low": 0, "Medium": 1, "High": 2}),
                      site_is_scsrf=(site == "SCSRF").astype(int))
print(context[METRICS + ["points", "voxels_2cm", "field_stems", "density", "site_is_scsrf"]].corr(method="spearman")
      .loc[METRICS, ["points", "voxels_2cm", "field_stems", "density", "site_is_scsrf"]].round(2).to_string())
ranks = context[METRICS + ["points", "field_stems"]].rank()
residual = ranks.field_stems - np.polyval(np.polyfit(ranks.points, ranks.field_stems, 1), ranks.points)
print("\nPartial rank correlation with field stems, holding point count constant")
print({m: round(float(np.corrcoef(ranks[m] - np.polyval(np.polyfit(ranks.points, ranks[m], 1), ranks.points), residual)[0, 1]), 2) for m in METRICS})
print("points against field stems:", round(ranks.points.corr(ranks.field_stems), 2))
print("within site:", {s: round(context[site == s].fDim.corr(context[site == s].field_stems, method="spearman"), 2) for s in sorted(site.unique())})
print(frac[METRICS].describe().loc[["min", "50%", "max"]].round(3).to_string())

fixed = pd.DataFrame({p: table[FIXED, p] for p in plots}).T
fixed["n_err"] = fixed.n - fixed.field
fixed["missed"] = fixed.field - fixed.matched
instances = stems[stems.range_m <= RADIUS].copy()
trunk = instances.ring_share >= FIXED[0]
instances["cls"] = np.where(trunk & (instances.width_m >= FIXED[2]) & (instances.climb_h >= FIXED[1]), "tree", np.where(trunk, "sapling", "shrub"))
shares = instances.groupby("plot").cls.value_counts(normalize=True).unstack(fill_value=0).reindex(plots).fillna(0)
outcomes = pd.DataFrame(dict(n_err=fixed.n_err, abs_n_err=fixed.n_err.abs(), missed=fixed.missed, ba_err=fixed.ba_err, abs_ba_err=fixed.ba_err.abs(),
                             shrub_share=shares.get("shrub"), sapling_share=shares.get("sapling"))).astype(float)
print("\n=== Metric against class rule outcomes, all scans (|rho| near 0.47 is the 5% level for 18 scans, before testing many pairs)")
print(pd.concat([frac[METRICS], outcomes], axis=1).corr(method="spearman").loc[METRICS, outcomes.columns].round(2).to_string())
within = pd.concat([frac[METRICS], outcomes], axis=1).groupby(site).rank()
print("\n=== Same, ranked within each site, which removes the site difference")
print(within.corr(method="spearman").loc[METRICS, outcomes.columns].round(2).to_string())

print("\n=== Limits chosen on held-out plots")
rows = []
for kind in ("site", "plot"):
    rows.append(dict(split=kind, limits="one set", metric="", **score(one_tier(kind))))
    rows.append(dict(split=kind, limits="fixed 60%, 9 cm, 5 m", metric="", **score({p: FIXED for p in plots})))
    for metric in METRICS:
        values = frac[metric].to_dict()
        real = score(two_tiers(values, kind))
        shuffled = []
        for _ in range(SHUFFLES if kind == "plot" else SHUFFLES):
            order = rng.permutation(plots)
            result = score(two_tiers(dict(zip(plots, [values[p] for p in order])), kind))
            shuffled.append(result["ba_mae"] + result["n_mae"])
        total = real["ba_mae"] + real["n_mae"]
        rows.append(dict(split=kind, limits="two tiers", metric=metric, **real, shuffled_median=np.median(shuffled),
                         shuffled_share_better=np.mean(np.array(shuffled) <= total)))
out = pd.DataFrame(rows)
out.round(3).to_csv(os.path.join(results, "fractal_class_test.csv"), index=False)
print(out.round(2).to_string(index=False))

labels = pd.read_csv(os.path.join(results, "extra_stem_labels_joined.csv"))
check = labels.merge(stems[["plot", "TreeID", "ring_share", "width_m", "climb_h"]], on=["plot", "TreeID"])
ctrunk = check.ring_share >= FIXED[0]
check["cls"] = np.where(ctrunk & (check.width_m >= FIXED[2]) & (check.climb_h >= FIXED[1]), "tree", np.where(ctrunk, "sapling", "shrub"))
check["truth"] = check.label.replace({"fragment": "tree"})
check["right"] = check.cls == check.truth
print("\n=== Blind labels, fixed rule: share right", round(check.right.mean(), 3), "of", len(check))
rows = []
for metric in METRICS:
    v = check["plot"].map(frac[metric])
    high = v > v.median()
    rows.append(dict(metric=metric, right_low=check.right[~high].mean(), right_high=check.right[high].mean(),
                     rho_with_right=v.corr(check.right.astype(float), method="spearman")))
print(pd.DataFrame(rows).round(2).to_string(index=False))
