"""Scores stem finding against the field-matched inventories, by density class, site, range and DBH class.

Scans are not north-aligned, so each field map is rotated onto its scan. The rotation comes from the DBH-height points
alone, not from any method's stems, so all methods share it. Stems match one to one, closest pairs first.

Usage: python benchmarks/arbor_field_score.py <field_dir> <run_dir> <out_dir>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_dir, run_dir, out_dir = sys.argv[1:4]
PLOT_RADIUS = 10.0
MATCH_M = 1.0
MIN_DBH = 10.0  # cm, the smallest field stem is 10.1
os.makedirs(out_dir, exist_ok=True)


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
    """Rotation whose field stems best coincide with DBH-height points, with the runner-up at least 20 degrees away."""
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


selected = pd.read_csv(os.path.join(field_dir, "selected_IntELiMon_2.0_plots.csv"))
inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
supplied = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "IntELiMon", "*_15m_radius.csv"))])

methods_all, align_rows = [], []
for scan_dir in sorted(glob.glob(os.path.join(run_dir, "*_2"))):
    scan = os.path.basename(scan_dir)
    site, plot = scan.split("_")[0], int(scan.split("_")[1])
    fits_path = os.path.join(scan_dir, "fits.csv")
    if not os.path.exists(fits_path):
        sys.exit(f"{scan} has no fits.csv: rerun it, or every total here would silently leave it out")
    g = inventory[inventory.int_plot == plot].reset_index(drop=True)
    deg, top, runner, median = align(g, pd.read_csv(os.path.join(scan_dir, "dbh_slice.csv"))[["X", "Y"]].values)
    align_rows.append(dict(plot=plot, site=site, stems=len(g), rotation=deg, score=top, runner_up=runner, median=median))

    fits = pd.read_csv(fits_path)
    fits["dbh"] = fits.Radius * 200
    med = fits.groupby(["variant", "TreeID"]).agg(
        x=("X", "median"), y=("Y", "median"), dbh=("dbh", "median"), height=("H", "first"), arc=("arc", "median"),
        n_slice=("n_slice", "first"), spread=("dbh", lambda v: v.max() - v.min()), error=("Error", "median")).reset_index()
    med["direct"] = True
    frames = [med.rename(columns={"variant": "method"})]
    for name, csv in (("arbor_stock", "arbor_stock.csv"), ("arbor_patched", "arbor_patched.csv"), ("arbor_rule", "arbor_rule.csv"),
                      ("arbor_fit", "arbor_fit.csv")):
        path = os.path.join(scan_dir, csv)
        if os.path.exists(path):
            t = pd.read_csv(path)
            frames.append(pd.DataFrame(dict(method=name, TreeID=t.treeID, x=t.x, y=t.y, dbh=t.dbh * 100, height=t.H,
                                            direct=t.direct)))
    s = supplied[supplied["plot"] == plot]
    frames.append(pd.DataFrame(dict(method="intelimon_supplied", TreeID=np.arange(len(s)), x=s.x.values, y=s.y.values,
                                    dbh=s.dbh.values, height=s.height.values, direct=True)))
    stems = pd.concat(frames, ignore_index=True)
    stems["plot"], stems["site"], stems["rotation"] = plot, site, deg
    stems["range_m"] = np.hypot(stems.x, stems.y)
    methods_all.append(stems)

align_table = pd.DataFrame(align_rows)
align_table.round(1).to_csv(os.path.join(out_dir, "alignment.csv"), index=False)
print(align_table.round(1).to_string())
all_stems = pd.concat(methods_all, ignore_index=True)
info = selected.set_index("plot")
all_stems["density"] = all_stems["plot"].map(info.density_class)
all_stems.to_csv(os.path.join(out_dir, "stems.csv"), index=False)


def score(stems, limit=MATCH_M, shift=0):
    """Returns per-field-stem matches and per-plot totals for one method, optionally with the field map rotated away."""
    tree_rows, plot_rows = [], []
    for plot, g in inventory.groupby("int_plot"):
        p = stems[stems["plot"] == plot]
        if p.empty and plot not in set(all_stems["plot"]):
            continue
        g = g.reset_index(drop=True)
        deg = all_stems.loc[all_stems["plot"] == plot, "rotation"].iloc[0]
        fx, fy = field_xy(g, deg + shift)
        pairs = greedy(fx, fy, p.x.values, p.y.values, limit)
        matched_b = {j for _, j, _ in pairs}
        matched_a = {i: (j, d) for i, j, d in pairs}
        for i, row in g.iterrows():
            j, d = matched_a.get(i, (None, np.nan))
            tree_rows.append(dict(plot=plot, field_dbh=row.dbh, field_height=row.height, field_distance=row.distance,
                                  status=row.status, species=row.species, found=j is not None, offset=d,
                                  dbh=p.dbh.values[j] if j is not None else np.nan,
                                  height=p.height.values[j] if j is not None else np.nan,
                                  direct=p.direct.values[j] if j is not None else np.nan))
        inside = p.range_m.values <= PLOT_RADIUS
        extra = np.array([k not in matched_b for k in range(len(p))], dtype=bool) & inside
        ba = lambda v: float(np.sum(np.pi * (np.asarray(v) / 200) ** 2)) * 10000 / (np.pi * PLOT_RADIUS ** 2)
        plot_rows.append(dict(plot=plot, field_n=len(g), matched=len(pairs), n_in_plot=int(inside.sum()),
                              extra=int(extra.sum()), extra_10cm=int((extra & (p.dbh.values >= MIN_DBH)).sum()),
                              n_10cm=int((inside & (p.dbh.values >= MIN_DBH)).sum()), field_ba=ba(g.dbh),
                              ba=ba(p.dbh.values[inside]), ba_10cm=ba(p.dbh.values[inside & (p.dbh.values >= MIN_DBH)])))
    return pd.DataFrame(tree_rows), pd.DataFrame(plot_rows)


def summary(trees, plots):
    found = trees[trees.found]
    err = found.dbh - found.field_dbh
    herr = found.height - found.field_height
    return dict(
        field=len(trees), matched=len(found), recall=len(found) / max(len(trees), 1),
        reported=plots.n_in_plot.sum(), extra=plots.extra.sum(), extra_10cm=plots.extra_10cm.sum(),
        precision=plots.matched.sum() / max(plots.matched.sum() + plots.extra.sum(), 1),
        precision_10cm=plots.matched.sum() / max(plots.matched.sum() + plots.extra_10cm.sum(), 1),
        dbh_bias=err.mean(), dbh_median_err=err.median(), dbh_mae=err.abs().mean(), dbh_medae=err.abs().median(),
        within_2_5cm=(err.abs() <= 2.5).mean(), over_10cm=(err.abs() > 10).sum(), h_mae=herr.abs().mean(), h_bias=herr.mean(),
        ba_field=plots.field_ba.mean(), ba=plots.ba.mean(), ba_10cm=plots.ba_10cm.mean(),
        ba_mae=(plots.ba - plots.field_ba).abs().mean(), ba_10cm_mae=(plots.ba_10cm - plots.field_ba).abs().mean(),
        n_mae=(plots.n_10cm - plots.field_n).abs().mean())


order = ["port", "port_rule", "port_rule_arc", "port_guard", "port_rule_guard", "dens", "dens_rule", "dens_guard", "dens_rule_guard", "tls", "arbor_labels", "combined_all", "combined_mature", "tls_mature", "r0_all", "r0_mature", "r1_all", "r1_mature", "r2_all", "r2_mature", "production", "intelimon_supplied", "arbor_hough", "arbor_map", "arbor_wood", "arbor_stock", "arbor_rule", "arbor_fit", "arbor_patched"]
rows, tree_tables, plot_tables, chance = [], [], [], []
for method in [m for m in order if m in set(all_stems.method)] + sorted(set(all_stems.method) - set(order)):
    stems = all_stems[all_stems.method == method]
    trees, plots = score(stems)
    for frame in (trees, plots):
        frame["method"] = method
        frame["density"] = frame["plot"].map(info.density_class)
        frame["site"] = frame["plot"].map(info.site_code)
    tree_tables.append(trees)
    plot_tables.append(plots)
    rows.append(dict(method=method, group="all", level="all", **summary(trees, plots)))
    for col in ("density", "site"):
        for level, t in trees.groupby(col):
            rows.append(dict(method=method, group=col, level=level, **summary(t, plots[plots[col] == level])))
    # Matches expected from positions alone: the field map turned well away from its true rotation
    chance_found = [score(stems, shift=s)[0].found.mean() for s in range(40, 330, 40)]
    tight = score(stems, limit=0.5)[0].found.mean()
    chance.append(dict(method=method, recall_1m=trees.found.mean(), recall_0_5m=tight, chance_recall_1m=np.mean(chance_found),
                       chance_max=np.max(chance_found)))

results = pd.DataFrame(rows)
results.round(3).to_csv(os.path.join(out_dir, "summary.csv"), index=False)
trees_all = pd.concat(tree_tables, ignore_index=True)
plots_all = pd.concat(plot_tables, ignore_index=True)
trees_all.round(3).to_csv(os.path.join(out_dir, "field_stems.csv"), index=False)
plots_all.round(3).to_csv(os.path.join(out_dir, "plots.csv"), index=False)
pd.DataFrame(chance).round(3).to_csv(os.path.join(out_dir, "chance.csv"), index=False)

pd.set_option("display.width", 250)
cols = ["method", "level", "field", "matched", "recall", "reported", "extra", "extra_10cm", "precision_10cm", "dbh_bias", "dbh_mae",
        "dbh_medae", "within_2_5cm", "over_10cm", "h_mae", "ba_field", "ba", "ba_10cm", "ba_10cm_mae", "n_mae"]
print(results[results.group == "all"][cols].round(2).to_string(index=False))
print(results[results.group == "density"][cols].round(2).to_string(index=False))
print(results[results.group == "site"][cols].round(2).to_string(index=False))
print(pd.DataFrame(chance).round(3).to_string(index=False))

trees_all["dbh_class"] = pd.cut(trees_all.field_dbh, [0, 20, 40, 200], labels=["10-20", "20-40", "40+"])
trees_all["range_class"] = pd.cut(trees_all.field_distance, [0, 5, 10.01], labels=["0-5", "5-10"])
print(trees_all.pivot_table(index="method", columns="dbh_class", values="found", aggfunc="mean", observed=True).round(2).to_string())
print(trees_all.pivot_table(index="method", columns="range_class", values="found", aggfunc="mean", observed=True).round(2).to_string())
print(plots_all.pivot_table(index="plot", columns="method", values="matched").astype(int).join(info[["density_class", "tree_count"]]).to_string())
print(plots_all.pivot_table(index="plot", columns="method", values="ba_10cm").round(1).join(plots_all.groupby("plot").field_ba.first().round(1)).to_string())
