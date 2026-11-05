"""Scores the arbor parameter sweep: does any setting beat the default, and does the best setting depend on fDim?

Class limits stay fixed at 60% on circle, 9 cm width and 5 m height, so only arbor's settings change. Score is plot basal area
error (m2/ha) plus plot stem count error, lower is better. The settings are chosen on held-out plots and sites, and the tier
test is repeated on shuffled fDim values. Blind labels are matched to each setting's stems by position within 0.5 m.

Usage: python benchmarks/arbor_sweep_score.py <field_dir> <sweep_dir> <results_dir>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_dir, sweep_dir, results = sys.argv[1:4]
MATCH_M, RADIUS, LABEL_M, SHUFFLES, DRAWS = 1.0, 10.0, 0.5, 500, 5000
RING, WIDTH, HEIGHT = 0.6, 0.09, 5
pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_columns", 40)
rng = np.random.default_rng(1)

inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
selected = pd.read_csv(os.path.join(field_dir, "selected_IntELiMon_2.0_plots.csv")).set_index("plot")
rotation = pd.read_csv(os.path.join(results, "alignment.csv")).set_index("plot").rotation
fdim = pd.read_csv(os.path.join(results, "fractal_metrics.csv")).set_index("plot").fDim
labels = pd.read_csv(os.path.join(results, "extra_stem_labels_joined.csv"))
plots = sorted(selected.index)
site = selected.site_code.reindex(plots)
density = selected.density_class.reindex(plots)


def ba(values):
    return float(np.sum(np.pi * (np.asarray(values) / 200) ** 2)) * 10000 / (np.pi * RADIUS ** 2)


def merge_close(g):
    g = g.sort_values("ring_share", ascending=False)
    x, y, keep = g.x.values, g.y.values, []
    for i in range(len(g)):
        if all(np.hypot(x[i] - x[k], y[i] - y[k]) > 1.0 for k in keep):
            keep.append(i)
    return g.iloc[keep]


def load(setting):
    shape = pd.read_csv(os.path.join(sweep_dir, f"{setting}_shape.csv"))
    frames = []
    for path in glob.glob(os.path.join(sweep_dir, "*_2", f"{setting}_fits.csv")):
        plot = int(os.path.basename(os.path.dirname(path)).split("_")[1])
        fits = pd.read_csv(path)
        fits["dbh"] = fits.Radius * 200
        med = fits.groupby("TreeID").agg(x=("X", "median"), y=("Y", "median"), dbh=("dbh", "median")).reset_index()
        med["plot"] = plot
        frames.append(med)
    stems = pd.concat(frames).merge(shape, on=["plot", "TreeID"], how="left")
    stems["range_m"] = np.hypot(stems.x, stems.y)
    trunk = stems.ring_share >= RING
    stems["cls"] = np.where(trunk & (stems.width_m >= WIDTH) & (stems.climb_h >= HEIGHT), "tree", np.where(trunk, "sapling", "shrub"))
    return stems


def score_plot(s, plot):
    """One row per plot: stems found and reported, and errors, for stems classed as trees."""
    g = inventory[inventory.int_plot == plot]
    a = np.radians(g.azimuth.values + rotation[plot])
    fx, fy = g.distance.values * np.sin(a), g.distance.values * np.cos(a)
    every = s[s["plot"] == plot]
    k = merge_close(every[every.cls == "tree"])
    matched = 0
    d = np.hypot(fx[:, None] - k.x.values, fy[:, None] - k.y.values) if len(k) else np.zeros((len(g), 0))
    err = 0.0
    if d.size:
        ua, ub = set(), set()
        for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
            if d[i, j] > MATCH_M:
                break
            if i not in ua and j not in ub:
                ua.add(i)
                ub.add(j)
                matched += 1
                err += abs(k.dbh.values[j] - g.dbh.values[i])
    inside = k[k.range_m <= RADIUS]
    return dict(plot=plot, field=len(g), matched=matched, n=len(inside), abs_err=err, ba_err=ba(inside.dbh) - ba(g.dbh))


settings = sorted(os.path.basename(f)[:-len("_shape.csv")] for f in glob.glob(os.path.join(sweep_dir, "*_shape.csv")))
stems, rows, label_rows = {}, [], []
for setting in settings:
    stems[setting] = load(setting)
    rows.extend(dict(setting=setting, **score_plot(stems[setting], p)) for p in plots)
    for _, l in labels.iterrows():
        p = stems[setting][stems[setting]["plot"] == l["plot"]]
        d = np.hypot(p.x.values - l.x, p.y.values - l.y)
        truth = "tree" if l.label == "fragment" else l.label
        hit = len(d) > 0 and d.min() <= LABEL_M
        label_rows.append(dict(setting=setting, plot=l["plot"], truth=truth, present=hit, right=hit and p.cls.values[d.argmin()] == truth))
table = pd.DataFrame(rows)
table["total"] = table.ba_err.abs() + (table.n - table.field).abs()
table.to_csv(os.path.join(results, "arbor_sweep_plots.csv"), index=False)
lab = pd.DataFrame(label_rows)
wide = table.pivot(index="plot", columns="setting", values="total").reindex(plots)


def summary(g):
    return pd.Series(dict(found=g.matched.sum() / g.field.sum(), reported=g.n.sum(), dbh_mae=g.abs_err.sum() / g.matched.sum(), ba_mae=g.ba_err.abs().mean(),
                          ba_bias=g.ba_err.mean(), n_mae=(g.n - g.field).abs().mean(), total=g.total.mean()))


print("=== Fixed class limits, all 18 scans")
overall = table.groupby("setting").apply(summary, include_groups=False)
accuracy = lab.groupby("setting").agg(labels_present=("present", "sum"), labels_right=("right", "sum"))
paired = {}
base = wide["default"].values
for setting in settings:
    diff = wide[setting].values - base
    draws = diff[rng.integers(0, len(diff), (DRAWS, len(diff)))].mean(axis=1)
    paired[setting] = dict(vs_default=diff.mean(), low=np.quantile(draws, 0.025), high=np.quantile(draws, 0.975), better=(diff < 0).sum(), worse=(diff > 0).sum())
print(overall.join(accuracy).join(pd.DataFrame(paired).T).round(2).sort_values("total").to_string())
print(f"The interval is a 95% bootstrap over plots of the change in total from the default. Negative is better. {len(settings) - 1} settings are compared, with no correction.")

print("\n=== Total score by density class")
print(table.assign(density=table["plot"].map(density)).pivot_table(index="setting", columns="density", values="total", aggfunc="mean")[["Low", "Medium", "High"]].round(2).to_string())
print("\n=== Blind labels right by density class")
print(lab.assign(density=lab["plot"].map(density)).pivot_table(index="setting", columns="density", values="right", aggfunc="mean")[["Low", "Medium", "High"]].round(2).to_string())

print("\n=== Does a setting's gain depend on fDim? Rank correlation of (setting - default) with fDim, and high-density gain minus low")
rows = []
high, low = (density == "High").values, (density == "Low").values
for setting in settings:
    if setting == "default":
        continue
    diff = wide[setting].values - base
    idx_h, idx_l = np.where(high)[0], np.where(low)[0]
    draws = diff[rng.choice(idx_h, (DRAWS, len(idx_h)))].mean(axis=1) - diff[rng.choice(idx_l, (DRAWS, len(idx_l)))].mean(axis=1)
    rows.append(dict(setting=setting, rho_fdim=pd.Series(diff).corr(pd.Series(fdim.reindex(plots).values), method="spearman"), high_minus_low=diff[high].mean() - diff[low].mean(),
                     low95=np.quantile(draws, 0.025), high95=np.quantile(draws, 0.975)))
print(pd.DataFrame(rows).round(2).to_string(index=False))


def folds(kind):
    if kind == "site":
        return [([p for p in plots if site[p] != s], [p for p in plots if site[p] == s]) for s in sorted(site.unique())]
    return [([q for q in plots if q != p], [p]) for p in plots]


def best(train):
    return wide.loc[train].mean().idxmin() if len(train) else "default"


def held_score(picks):
    return np.mean([wide.loc[p, s] for p, s in picks.items()])


def one(kind):
    picks = {}
    for train, test in folds(kind):
        choice = best(train)
        picks.update({p: choice for p in test})
    return picks


def tiers(values, kind):
    picks = {}
    for train, test in folds(kind):
        cut = np.median([values[p] for p in train])
        lo, hi = best([p for p in train if values[p] <= cut]), best([p for p in train if values[p] > cut])
        picks.update({p: (lo if values[p] <= cut else hi) for p in test})
    return picks


print("\n=== Settings chosen on held-out plots (lower is better)")
rows = []
values = fdim.reindex(plots).to_dict()
for kind in ("site", "plot"):
    picks = tiers(values, kind)
    shuffled = [held_score(tiers(dict(zip(plots, rng.permutation(list(values.values())))), kind)) for _ in range(SHUFFLES)]
    real = held_score(picks)
    rows.append(dict(split=kind, default=wide["default"].mean(), one_setting=held_score(one(kind)), fdim_tiers=real, shuffled_median=np.median(shuffled),
                     share_shuffled_as_good=np.mean(np.array(shuffled) <= real), oracle_per_plot=wide.min(axis=1).mean()))
    print(kind, "one setting picks:", pd.Series(one(kind)).value_counts().to_dict(), " fDim tier picks:", pd.Series(picks).value_counts().to_dict())
out = pd.DataFrame(rows)
out.round(3).to_csv(os.path.join(results, "arbor_sweep_held_out.csv"), index=False)
print(out.round(2).to_string(index=False))
