"""Sorts arbor instances into tree, sapling and shrub from their shape, and scores the result against the field.

Rules are chosen on one site and scored on the other. Only stems classed as trees count toward stems and basal area,
and they keep the production DBH fit. Blind labels are compared afterwards and are not used to choose the rules.

Usage: python benchmarks/arbor_stem_classes.py <field_dir> <results_dir> <shape.csv>
"""
import glob
import itertools
import os
import sys

import numpy as np
import pandas as pd

field_dir, results, shape_path = sys.argv[1:4]
MATCH_M = 1.0
RADIUS = 10.0
pd.set_option("display.width", 220)
inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
stems = pd.read_csv(os.path.join(results, "stems.csv"))
stems = stems[stems.method == "arbor_hough"]
stems = stems.merge(pd.read_csv(shape_path), on=["plot", "TreeID"], how="left", suffixes=("", "_shape"))
rotation = stems.groupby("plot").rotation.first()
sites = {s: sorted(g["plot"].unique()) for s, g in stems.groupby("site")}
all_plots = sorted(stems["plot"].unique())


def ba(values):
    return float(np.sum(np.pi * (np.asarray(values) / 200) ** 2)) * 10000 / (np.pi * RADIUS ** 2)


def classify(p, rule):
    trunk = p.ring_share >= rule["ring"]
    big = (p.width_m >= rule["width"]) & (p.climb_h >= rule["height"])
    classes = np.where(trunk & big, "tree", np.where(trunk, "sapling", "shrub"))
    return pd.Series(classes, index=p.index)


def merge_close(p, limit):
    """Keeps the most ring-like tree among any within limit of each other, for trunks split into pieces."""
    if limit <= 0 or len(p) < 2:
        return p
    kept = []
    for _, g in p.groupby("plot"):
        g = g.sort_values("ring_share", ascending=False)
        x, y, keep = g.x.values, g.y.values, []
        for i in range(len(g)):
            if all(np.hypot(x[i] - x[k], y[i] - y[k]) > limit for k in keep):
                keep.append(i)
        kept.append(g.iloc[keep])
    return pd.concat(kept)


def evaluate(p, plots, pairs_out=None):
    rows = []
    for plot in plots:
        g = inventory[inventory.int_plot == plot]
        a = np.radians(g.azimuth.values + rotation[plot])
        fx, fy = g.distance.values * np.sin(a), g.distance.values * np.cos(a)
        k = p[p["plot"] == plot]
        inside = k[k.range_m <= RADIUS]
        pairs = []
        if len(k):
            d = np.hypot(fx[:, None] - k.x.values, fy[:, None] - k.y.values)
            ua, ub = set(), set()
            for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
                if d[i, j] > MATCH_M:
                    break
                if i not in ua and j not in ub:
                    ua.add(i)
                    ub.add(j)
                    pairs.append((i, j))
        if pairs_out is not None:
            pairs_out.extend(dict(plot=plot, field_dbh=g.dbh.values[i], field_height=g.height.values[i], dbh=k.dbh.values[j],
                                  height=k.height.values[j], height_inst=k.height_inst.values[j], climb_h=k.climb_h.values[j],
                                  ring_share=k.ring_share.values[j], width_m=k.width_m.values[j]) for i, j in pairs)
        err = [k.dbh.values[j] - g.dbh.values[i] for i, j in pairs]
        rows.append(dict(plot=plot, field=len(g), matched=len(pairs), n=len(inside), ba_err=ba(inside.dbh) - ba(g.dbh),
                         abs_err=np.sum(np.abs(err))))
    r = pd.DataFrame(rows)
    return dict(found=r.matched.sum() / r.field.sum(), reported=int(r.n.sum()), field=int(r.field.sum()),
                dbh_mae=r.abs_err.sum() / max(r.matched.sum(), 1), ba_mae=r.ba_err.abs().mean(), ba_median=r.ba_err.abs().median(),
                ba_bias=r.ba_err.mean(), n_mae=(r.n - r.field).abs().mean())


grid = [dict(zip(("ring", "height", "width", "merge"), v)) for v in itertools.product(
    (0.3, 0.4, 0.5, 0.6, 0.7, 0.8), (3, 4, 5, 6, 8), (0.05, 0.06, 0.07, 0.08, 0.10, 0.12, 0.15), (0, 0.5, 1.0))]


def trees_of(p, rule):
    return merge_close(p[classify(p, rule) == "tree"], rule["merge"])


rows, kept, chosen = [], [], {}
for train, test in (("GAFSQ", "SCSRF"), ("SCSRF", "GAFSQ")):
    tr = stems[stems.site == train]
    best = min(grid, key=lambda rule: (lambda e: e["ba_mae"] + e["n_mae"])(evaluate(trees_of(tr, rule), sites[train])))
    te = stems[stems.site == test].copy()
    te["cls"] = classify(te, best)
    te["is_kept"] = te.index.isin(trees_of(te, best).index)
    kept.append(te)
    chosen[test] = best
    rows.append(dict(test=test, rule=str(best), **evaluate(te[te.is_kept], sites[test])))
    rows.append(dict(test=test, rule="none", **evaluate(te, sites[test])))
held = pd.concat(kept)
pairs = []
rows.append(dict(test="both", rule="held-out, pooled", **evaluate(held[held.is_kept], all_plots, pairs)))
rows.append(dict(test="both", rule="none", **evaluate(stems, all_plots)))
for density, g in held.groupby("density"):
    plots = sorted(g["plot"].unique())
    rows.append(dict(test=density, rule="held-out, pooled", **evaluate(g[g.is_kept], plots)))
# Fixed comparison rule from the earlier work, also on the shape-measured stems
simple = stems[(stems.height >= 5) & (stems.dbh >= 10)]
rows.append(dict(test="both", rule="height>=5 and fit>=10, not held out", **evaluate(simple, all_plots)))
# Limits set from the protocol, not fitted: only 2 of 181 field stems are under 5 m, and one scan sees somewhat less than
# the full diameter of the 10 cm smallest stem. Neighbouring values show how much the result depends on them.
FIXED = dict(ring=0.5, height=5, width=0.08, merge=1.0)
variants = [FIXED] + [{**FIXED, key: value} for key, values in (("width", (0.06, 0.07, 0.09, 0.10)), ("ring", (0.4, 0.6, 0.7)), ("height", (4, 6, 8)))
                      for value in values]
for rule in variants:
    rows.append(dict(test="both", rule="fixed " + str(rule), **evaluate(trees_of(stems, rule), all_plots)))
fixed = stems.copy()
fixed["cls"] = classify(fixed, FIXED)
fixed_trees = trees_of(fixed, FIXED)
for column in ("site", "density"):
    for level, g in fixed_trees.groupby(column):
        rows.append(dict(test=level, rule="fixed", **evaluate(g, sorted(stems[stems[column] == level]["plot"].unique()))))
out = pd.DataFrame(rows)
out.round(3).to_csv(os.path.join(results, "stem_classes.csv"), index=False)
print(out.round(2).to_string(index=False))
print(chosen)

labels = pd.read_csv(os.path.join(results, "extra_stem_labels_joined.csv"))
joined = labels[["plot", "TreeID", "label", "matched"]].merge(held[["plot", "TreeID", "cls", "dbh", "ring_share", "arc", "radius_cv", "width_m", "climb_h", "height_inst"]], on=["plot", "TreeID"])
joined["truth"] = np.where(joined.matched, "matched:" + joined.label, joined.label)
print("\nBlind labels against held-out classes")
print(pd.crosstab(joined.truth, joined.cls, margins=True).to_string())
print("\nShape by blind label")
print(joined.groupby("truth")[["ring_share", "arc", "radius_cv", "width_m", "climb_h", "height_inst"]].median().round(2).to_string())

check = labels[["plot", "TreeID", "label", "matched"]].merge(fixed[["plot", "TreeID", "cls"]], on=["plot", "TreeID"])
check["truth"] = np.where(check.matched, "matched:" + check.label, check.label)
print("\nBlind labels against the fixed rule")
print(pd.crosstab(check.truth, check.cls, margins=True).to_string())
fixed_inside = fixed[fixed.range_m <= RADIUS]
print(fixed_inside.groupby("cls").agg(stems=("dbh", "size"), median_fit=("dbh", "median"), ba_mean_plot=("dbh", lambda v: ba(v) / len(all_plots))).round(2).to_string())
fp = []
evaluate(fixed_trees, all_plots, fp)
fp = pd.DataFrame(fp)
fa = []
evaluate(stems, all_plots, fa)
fa = pd.DataFrame(fa)
fa["kept"] = [(p, d) in set(zip(fp["plot"], fp.field_dbh)) for p, d in zip(fa["plot"], fa.field_dbh)]
fa["dbh_class"] = pd.cut(fa.field_dbh, [0, 20, 40, 200], labels=["10-20", "20-40", "40+"])
print(fa.groupby("dbh_class", observed=True).kept.agg(["size", "sum"]).to_string())
print("fixed rule height MAE: instance", round((fp.height_inst - fp.field_height).abs().mean(), 2), "climb", round((fp.climb_h - fp.field_height).abs().mean(), 2))

inside = held[held.range_m <= RADIUS]
print("\nClasses within 10 m")
print(inside.groupby("cls").agg(stems=("dbh", "size"), median_fit=("dbh", "median"), ba_mean_plot=("dbh", lambda v: ba(v) / len(all_plots))).round(2).to_string())

# Height of field stems found, and which field stems every class decision lost
m = pd.DataFrame(pairs)
print("\nHeight error on kept matched stems (m): instance", round((m.height_inst - m.field_height).abs().mean(), 2),
      " climb", round((m.climb_h - m.field_height).abs().mean(), 2), " production-fit H", round((m.height - m.field_height).abs().mean(), 2),
      " n", len(m))
allp = []
evaluate(stems, all_plots, allp)
a = pd.DataFrame(allp)
print("All arbor-matched stems: instance height under 5 m", int((a.height_inst < 5).sum()), " climb under 5 m", int((a.climb_h < 5).sum()),
      " MAE instance", round((a.height_inst - a.field_height).abs().mean(), 2), " MAE climb", round((a.climb_h - a.field_height).abs().mean(), 2))
key = set(zip(m["plot"], m.field_dbh))
a["kept"] = [(p, d) in key for p, d in zip(a["plot"], a.field_dbh)]
a["dbh_class"] = pd.cut(a.field_dbh, [0, 20, 40, 200], labels=["10-20", "20-40", "40+"])
print(a.groupby("dbh_class", observed=True).kept.agg(["size", "sum"]).to_string())
print(a[~a.kept][["plot", "field_dbh", "field_height", "ring_share", "width_m", "climb_h", "height_inst"]].round(2).sort_values("field_dbh").to_string(index=False))
