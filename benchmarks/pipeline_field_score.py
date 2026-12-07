"""Scores the stem inventories of a 2.0 pipeline run against a field stem map (site, plot, distance, azimuth, dbh, height).

Scans are not north-aligned, so each field map is turned onto its scan. The turn comes from the points at stem height alone
(benchmarks/pipeline_dbh_slice.R), not from the pipeline's stems, so the score does not choose the turn that suits it. Field stems
and the pipeline's trees (Class tree, DBH 10 cm or more) are matched one to one, closest pairs first, within 1 m. The score is for
each plot radius given, which counts only the stems inside it.
A turn is only as reliable as the best score is above the best score 20 degrees or more away, which is reported as the ratio.

Usage: python benchmarks/pipeline_field_score.py <field csv> <pipeline run dir> <slice dir> <out dir> <plot radius, m> [more radii]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_csv, run_dir, slice_dir, out_dir = sys.argv[1:5]
radii = [float(r) for r in sys.argv[5:]]
assert radii, "give at least one plot radius"
MATCH_M = 1.0
os.makedirs(out_dir, exist_ok=True)
field = pd.read_csv(field_csv)


def greedy(ax, ay, bx, by, limit):
    """One-to-one pairs of a and b, closest first."""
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


def field_xy(g, deg):
    a = np.radians(g.azimuth.values + deg)
    return g.distance.values * np.sin(a), g.distance.values * np.cos(a)


def align(g, slice_xy):
    """Turn whose field stems best coincide with the stem-height points, and the best score 20 or more degrees away."""
    cells = np.floor(slice_xy / 0.1).astype(int)
    u, c = np.unique(cells, axis=0, return_counts=True)
    grid = {tuple(k): min(v, 20) for k, v in zip(u, c)}
    scores = np.zeros(360)
    for deg in range(360):
        x, y = field_xy(g, deg)
        total = 0.0
        for xi, yi, r in zip(x, y, g.dbh.values / 200):
            reach = r + 0.15
            cx, cy = int(np.floor(xi / 0.1)), int(np.floor(yi / 0.1))
            span = int(np.ceil(reach / 0.1))
            hits = sum(grid.get((i, j), 0) for i in range(cx - span, cx + span + 1) for j in range(cy - span, cy + span + 1)
                       if (i * 0.1 + 0.05 - xi) ** 2 + (j * 0.1 + 0.05 - yi) ** 2 <= reach ** 2)
            total += min(hits, 60)
        scores[deg] = total
    best = int(np.argmax(scores))
    away = np.minimum(np.abs(np.arange(360) - best), 360 - np.abs(np.arange(360) - best)) >= 20
    return best, scores[best], scores[away].max(), np.median(scores)


def align_by_stems(g, trees):
    """Turn that gives the most one-to-one matches with the pipeline's own trees. Optimistic: it chooses the turn that suits them."""
    best = (-1, 0.0, 0)
    for d in range(360):
        fx, fy = field_xy(g, d)
        pairs = greedy(fx, fy, trees.X.values, trees.Y.values, MATCH_M)
        key = (len(pairs), -sum(p[2] for p in pairs), d)
        if key[:2] > best[:2]:
            best = key
    return best[2], best[0]


def matches_at(g, trees, d):
    fx, fy = field_xy(g, d)
    return len(greedy(fx, fy, trees.X.values, trees.Y.values, MATCH_M))


plots, plots_stem, align_rows = {}, {}, []
for path in sorted(glob.glob(os.path.join(run_dir, "Inventory", "*_inv.csv"))):
    scan = os.path.basename(path)[: -len("_inv.csv")]
    plot = int(scan.split("_")[1])
    g = field[field["plot"] == plot].reset_index(drop=True)
    inv = pd.read_csv(path)
    inv["dbh_cm"] = inv.DBH * 2.54
    inv["range_m"] = np.hypot(inv.X, inv.Y)
    sl = pd.read_csv(os.path.join(slice_dir, scan + "_slice.csv"))[["X", "Y"]].values
    deg, top, runner, median = align(g, sl)
    near = inv[(inv.Class == "tree") & (inv.range_m <= max(radii) + 1.0)]
    deg_stems, matches_stems = align_by_stems(g[g.distance <= max(radii)].reset_index(drop=True), near)
    gg = g[g.distance <= max(radii)].reset_index(drop=True)
    gap = min(abs(deg - deg_stems), 360 - abs(deg - deg_stems))
    align_rows.append(dict(scan=scan, plot=plot, field_stems=len(g), turn_deg=deg, score=top, runner_up=runner, median=median,
                           ratio=top / max(runner, 1), turn_by_stems=deg_stems, matches_at_stem_turn=matches_stems,
                           matches_at_point_turn=matches_at(gg, near, deg), turns_differ_by=gap))
    plots[plot] = (g, inv, deg)
    plots_stem[plot] = (g, inv, deg_stems)
align_table = pd.DataFrame(align_rows)
align_table.round(2).to_csv(os.path.join(out_dir, "alignment.csv"), index=False)
weak = set(align_table[align_table["ratio"] < 1.3]["plot"])


def score(radius, shift=0, limit=MATCH_M, only=None, table=None):
    tree_rows, plot_rows = [], []
    for plot, (g, inv, deg) in (table or plots).items():
        if only is not None and plot not in only:
            continue
        g = g[g.distance <= radius].reset_index(drop=True)
        trees = inv[(inv.Class == "tree") & (inv.range_m <= radius + 1.0)].reset_index(drop=True)
        saplings = inv[(inv.Class == "sapling") & (inv.range_m <= radius + 1.0)].reset_index(drop=True)
        fx, fy = field_xy(g, deg + shift)
        pairs = greedy(fx, fy, trees.X.values, trees.Y.values, limit)
        found = {i: (j, d) for i, j, d in pairs}
        rest = [i for i in range(len(g)) if i not in found]
        sap_pairs = {i: (j, d) for i, j, d in greedy(fx[rest], fy[rest], saplings.X.values, saplings.Y.values, limit)} if rest else {}
        sap_found = {rest[i] for i in sap_pairs}
        for i, row in g.iterrows():
            j, d = found.get(i, (None, np.nan))
            tree_rows.append(dict(plot=plot, field_dbh=row.dbh, field_height=row.height, field_distance=row.distance,
                                  status=row.status, found=j is not None, as_sapling=i in sap_found, offset=d,
                                  dbh=trees.dbh_cm.values[j] if j is not None else np.nan,
                                  height=trees.H.values[j] if j is not None else np.nan,
                                  source=trees.Source.values[j] if j is not None else None))
        inside = (trees.range_m <= radius).values
        matched_b = {j for _, j, _ in pairs}
        extra = np.array([k not in matched_b for k in range(len(trees))], dtype=bool) & inside
        ba = lambda v: float(np.sum(np.pi * (np.asarray(v) / 200) ** 2)) * 10000 / (np.pi * radius ** 2)
        plot_rows.append(dict(plot=plot, field_n=len(g), matched=len(pairs), pipeline_trees_in_plot=int(inside.sum()),
                              extra=int(extra.sum()), extra_arbor=int((extra & (trees.Source.values == "arbor")).sum()),
                              extra_under_20cm=int((extra & (trees.dbh_cm.values < 20)).sum()),
                              extra_20cm_up=int((extra & (trees.dbh_cm.values >= 20)).sum()), field_ba=ba(g.dbh),
                              pipeline_ba=ba(trees.dbh_cm.values[inside])))
    return pd.DataFrame(tree_rows), pd.DataFrame(plot_rows)


def summary(trees, pl):
    f = trees[trees.found]
    err = f.dbh - f.field_dbh
    return dict(field=len(trees), matched=len(f), recall=len(f) / max(len(trees), 1),
                found_only_as_sapling=int(trees.as_sapling.sum()), pipeline_trees=int(pl.pipeline_trees_in_plot.sum()),
                extra=int(pl.extra.sum()), extra_arbor_only=int(pl.extra_arbor.sum()), extra_under_20cm=int(pl.extra_under_20cm.sum()),
                extra_20cm_up=int(pl.extra_20cm_up.sum()), precision=pl.matched.sum() / max(pl.matched.sum() + pl.extra.sum(), 1),
                dbh_bias=err.mean(), dbh_mae=err.abs().mean(), dbh_medae=err.abs().median(), within_2_5cm=(err.abs() <= 2.5).mean(),
                over_10cm=int((err.abs() > 10).sum()), height_mae=(f.height - f.field_height).abs().mean(),
                height_bias=(f.height - f.field_height).mean(), ba_field=pl.field_ba.mean(), ba_pipeline=pl.pipeline_ba.mean(),
                ba_mae=(pl.pipeline_ba - pl.field_ba).abs().mean(), ba_bias=(pl.pipeline_ba - pl.field_ba).mean())


pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 40)
print("ALIGNMENT (ratio is the best score over the best 20+ degrees away; below 1.3 is weak)")
print(align_table.round(2).to_string(index=False))
print("weak plots:", sorted(weak))
results, all_trees, all_plots = [], [], []
for radius in radii:
    for label, only, table in (("all plots", None, None), ("without weak alignments", set(plots) - weak, None),
                               ("turned by the pipeline's own stems (optimistic)", None, plots_stem)):
        trees, pl = score(radius, only=only, table=table)
        results.append(dict(radius=radius, plots=label, n_plots=pl["plot"].nunique(), **summary(trees, pl)))
        if only is None and table is None:
            trees["radius"], pl["radius"] = radius, radius
            all_trees.append(trees)
            all_plots.append(pl)
            chance = [score(radius, shift=s)[0].found.mean() for s in range(40, 330, 40)]
            tight = score(radius, limit=0.5)[0].found.mean()
            results[-1].update(recall_0_5m=tight, chance_recall_mean=float(np.mean(chance)), chance_recall_max=float(np.max(chance)))
res = pd.DataFrame(results)
res.round(3).to_csv(os.path.join(out_dir, "summary.csv"), index=False)
pd.concat(all_trees).round(3).to_csv(os.path.join(out_dir, "field_stems.csv"), index=False)
pd.concat(all_plots).round(3).to_csv(os.path.join(out_dir, "plots.csv"), index=False)
print("\nSUMMARY")
print(res.round(2).T.to_string())

primary = radii[0] if len(radii) == 1 else radii[-1]
trees = pd.concat(all_trees)
trees = trees[trees.radius == primary]
trees["dbh_class"] = pd.cut(trees.field_dbh, [0, 20, 40, 60, 200], labels=["11-20", "20-40", "40-60", "60+"])
trees["range_class"] = pd.cut(trees.field_distance, [0, 4, 8, 20], labels=["0-4", "4-8", "8+"])
print(f"\nrecall by field DBH class (radius {primary} m)"); print(trees.groupby("dbh_class", observed=True).found.agg(["sum", "count", "mean"]).round(2).to_string())
print("recall by distance from the scanner"); print(trees.groupby("range_class", observed=True).found.agg(["sum", "count", "mean"]).round(2).to_string())
print("recall, live and dead stems"); print(trees.groupby("status").found.agg(["sum", "count", "mean"]).round(2).to_string())
f = trees[trees.found]
print("matched stems by source:", f.source.value_counts().to_dict())
print("DBH error by field class (matched, cm; pipeline minus field)"); print(f.assign(err=f.dbh - f.field_dbh).groupby("dbh_class", observed=True).err.agg(["count", "mean", lambda v: v.abs().mean()]).round(2).to_string())
print(f"\nper plot (radius {primary} m)")
pp = pd.concat(all_plots)
pp = pp[pp.radius == primary].merge(align_table[["plot", "ratio"]], on="plot")
print(pp.round(1).to_string(index=False))
