"""Re-scores stem finding allowing for occlusion, since one scan cannot see every field stem.

A field stem counts as visible if enough DBH-height points lie on or near it. Methods are then scored on visible stems,
and stems and basal area per hectare are compared with the field after dividing by the unoccluded area.

Usage: python benchmarks/occlusion_score.py <field_dir> <run_dir> <results_dir> <shape.csv>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_dir, run_dir, results, shape_path = sys.argv[1:5]
MATCH_M = 1.0
RADIUS = 10.0
SEARCH_M = 0.3  # beyond the stem's edge, allowing for position error
MIN_CELLS = 30  # distinct 1 cm cells of DBH-height points
PLOT_HA = np.pi * RADIUS ** 2 / 10000
pd.set_option("display.width", 220)

inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
selected = pd.read_csv(os.path.join(field_dir, "selected_IntELiMon_2.0_plots.csv")).set_index("plot")
area = pd.read_csv(os.path.join(results, "unoccluded_area.csv")).set_index("plot")
area["visible_10m"] = area.ground_cells_10m / area.circle_cells_10m
area["visible_15m"] = area.ground_cells_15m / area.circle_cells_15m
all_stems = pd.read_csv(os.path.join(results, "stems.csv"))
all_stems = all_stems[all_stems.dbh.notna()]
rotation = all_stems.groupby("plot").rotation.first()

# The stem's visibility comes from the points alone, so it is the same for every method
rows = []
for scan_dir in sorted(glob.glob(os.path.join(run_dir, "*_2"))):
    plot = int(os.path.basename(scan_dir).split("_")[1])
    slice_xy = pd.read_csv(os.path.join(scan_dir, "dbh_slice.csv"))[["X", "Y"]].values
    g = inventory[inventory.int_plot == plot].reset_index(drop=True)
    a = np.radians(g.azimuth.values + rotation[plot])
    fx, fy = g.distance.values * np.sin(a), g.distance.values * np.cos(a)
    slice_range = np.hypot(slice_xy[:, 0], slice_xy[:, 1])
    slice_angle = np.arctan2(slice_xy[:, 0], slice_xy[:, 1])
    for i in range(len(g)):
        r = g.dbh.values[i] / 200
        cells = int((np.hypot(slice_xy[:, 0] - fx[i], slice_xy[:, 1] - fy[i]) <= r + SEARCH_M).sum())
        # Share of the stem's width from the scanner blocked by anything at DBH height at least 30 cm in front of it
        half = np.arcsin(min(r / max(g.distance.values[i], r + 1e-3), 1))
        centre = np.arctan2(fx[i], fy[i])
        offset = (slice_angle - centre + np.pi) % (2 * np.pi) - np.pi
        front = (np.abs(offset) <= half) & (slice_range < g.distance.values[i] - r - 0.3)
        bins = np.floor((offset[front] + half) / (2 * half) * 20).astype(int)
        blocked = len(set(np.clip(bins, 0, 19))) / 20
        rows.append(dict(plot=plot, idx=i, x=fx[i], y=fy[i], field_dbh=g.dbh.values[i], field_height=g.height.values[i],
                         distance=g.distance.values[i], status=g.status.values[i], cells=cells, blocked=blocked,
                         visible=cells >= MIN_CELLS))
vis = pd.DataFrame(rows)
vis["density"] = vis["plot"].map(selected.density_class)
vis["site"] = vis["plot"].map(selected.site_code)
vis.round(3).to_csv(os.path.join(results, "field_stem_visibility.csv"), index=False)
print("Field stems:", len(vis), " with few points:", int((~vis.visible).sum()), " blocked 50%+:", int((vis.blocked >= 0.5).sum()))
print(vis.groupby("density").agg(n=("visible", "size"), visible=("visible", "mean"), blocked_mean=("blocked", "mean")).round(2).to_string())
print(vis[~vis.visible][["plot", "field_dbh", "field_height", "distance", "cells", "blocked", "status"]].round(2).to_string(index=False))


def classes(p, ring=0.5, width=0.08):
    trunk = p.ring_share >= ring
    return np.where(trunk & (p.width_m >= width) & (p.climb_h >= 5), "tree", np.where(trunk, "sapling", "shrub"))


def merge_close(p, limit=1.0):
    kept = []
    for _, g in p.groupby("plot"):
        g = g.sort_values("ring_share", ascending=False)
        x, y, keep = g.x.values, g.y.values, []
        for i in range(len(g)):
            if all(np.hypot(x[i] - x[k], y[i] - y[k]) > limit for k in keep):
                keep.append(i)
        kept.append(g.iloc[keep])
    return pd.concat(kept)


hough = all_stems[all_stems.method == "arbor_hough"].merge(pd.read_csv(shape_path), on=["plot", "TreeID"], how="left", suffixes=("", "_s"))
hough["cls"] = classes(hough)
production = all_stems[all_stems.method == "production"]
methods = {
    "production, no filter": production,
    "production, height>=8 arc>=90": production[(production.height >= 8) & (production.arc >= 90)],
    "arbor, no filter": hough,
    "arbor, height>=5 fit>=10": hough[(hough.height >= 5) & (hough.dbh >= 10)],
    "arbor, class rule": merge_close(hough[hough.cls == "tree"]),
    "arbor, stricter class rule": merge_close(hough[classes(hough, 0.6, 0.09) == "tree"]),  # the rule the fuel run uses
    "supplied IntELiMon": all_stems[all_stems.method == "intelimon_supplied"],
}


def ba_ha(values):
    return np.sum(np.pi * (np.asarray(values) / 200) ** 2)


out, plot_rows = [], []
for name, stems in methods.items():
    for plot in sorted(vis["plot"].unique()):
        v = vis[vis["plot"] == plot].reset_index(drop=True)
        p = stems[stems["plot"] == plot]
        d = np.hypot(v.x.values[:, None] - p.x.values, v.y.values[:, None] - p.y.values) if len(p) else np.zeros((len(v), 0))
        ua, ub = set(), set()
        if d.size:
            for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
                if d[i, j] > MATCH_M:
                    break
                if i not in ua and j not in ub:
                    ua.add(i)
                    ub.add(j)
        inside10 = p[p.range_m <= RADIUS]
        inside15 = p[p.range_m <= 15]
        field_n = len(v) / PLOT_HA
        field_ba = ba_ha(v.field_dbh) / PLOT_HA
        visible_area = area.visible_10m[plot] * PLOT_HA
        area_15 = area.ground_cells_15m[plot] / 10000
        prod_area = area.nonocarea[plot] / 10000
        plot_rows.append(dict(
            method=name, plot=plot, density=selected.density_class[plot], site=selected.site_code[plot],
            found=len(ua), found_visible=sum(1 for i in ua if v.visible[i]), visible=int(v.visible.sum()), field=len(v),
            n_raw=len(inside10) / PLOT_HA, ba_raw=ba_ha(inside10.dbh) / PLOT_HA,
            n_scaled=len(inside10) / visible_area, ba_scaled=ba_ha(inside10.dbh) / visible_area,
            n_15=len(inside15) / area_15, ba_15=ba_ha(inside15.dbh) / area_15,
            n_prod=len(inside15) / prod_area, ba_prod=ba_ha(inside15.dbh) / prod_area,
            field_n=field_n, field_ba=field_ba))
plots = pd.DataFrame(plot_rows)
plots.round(3).to_csv(os.path.join(results, "occlusion_plots.csv"), index=False)


def errors(g, n, b):
    return dict(**{f"n_mae_{n}": (g[f"n_{n}"] - g.field_n).abs().mean(), f"n_bias_{n}": (g[f"n_{n}"] - g.field_n).mean(),
                   f"ba_mae_{n}": (g[f"ba_{b}"] - g.field_ba).abs().mean(), f"ba_med_{n}": (g[f"ba_{b}"] - g.field_ba).abs().median(),
                   f"ba_bias_{n}": (g[f"ba_{b}"] - g.field_ba).mean()})


for name, g in plots.groupby("method", sort=False):
    row = dict(method=name, found_all=g.found.sum() / g.field.sum(), found_visible=g.found_visible.sum() / g.visible.sum())
    for kind in ("raw", "scaled", "15", "prod"):
        row.update(errors(g, kind, kind))
    out.append(row)
summary = pd.DataFrame(out)
summary.round(3).to_csv(os.path.join(results, "occlusion_summary.csv"), index=False)
print(summary[["method", "found_all", "found_visible"]].round(3).to_string(index=False))
for kind in ("raw", "scaled", "15", "prod"):
    print("\n", kind, "per hectare: stems/ha and m2/ha")
    print(summary[["method", f"n_mae_{kind}", f"n_bias_{kind}", f"ba_mae_{kind}", f"ba_med_{kind}", f"ba_bias_{kind}"]].round(1).to_string(index=False))
print("\nUnoccluded area")
print(area.join(selected[["density_class"]])[["density_class", "nonocarea", "raster_cells", "zero_cells", "na_cells", "ground_cells_15m", "circle_cells_15m", "visible_15m", "ground_cells_10m", "visible_10m"]].round(2).sort_values("visible_10m").to_string())
print(area.join(selected[["density_class"]]).groupby("density_class")[["nonocarea", "visible_15m", "visible_10m"]].mean().round(2).to_string())
print("\nClass rule by density, scaled to visible area in 10 m")
g = plots[plots.method == "arbor, class rule"]
print(g.groupby("density").apply(lambda s: pd.Series(dict(found=s.found.sum() / s.field.sum(), found_visible=s.found_visible.sum() / s.visible.sum(),
      n_raw_bias=(s.n_raw - s.field_n).mean(), n_scaled_bias=(s.n_scaled - s.field_n).mean(), ba_raw_mae=(s.ba_raw - s.field_ba).abs().mean(),
      ba_scaled_mae=(s.ba_scaled - s.field_ba).abs().mean(), ba_scaled_bias=(s.ba_scaled - s.field_ba).mean())), include_groups=False).round(2).to_string())
