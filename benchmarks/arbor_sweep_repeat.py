"""Compares the sweep's default with the earlier field run, which used the same default arbor settings but its own unseeded
RANSAC draws. The gap between them is the noise any setting has to clear. Also writes each setting's change from the default
by site and density class.

Usage: python benchmarks/arbor_sweep_repeat.py <field_dir> <sweep_dir> <earlier_run_dir> <results_dir>
Run arbor_sweep_score.py first, since this reads its arbor_sweep_plots.csv.
"""
import glob, os, sys
import numpy as np, pandas as pd
field_dir, sweep_dir, old_dir, results = sys.argv[1:5]
RADIUS, RING, WIDTH, HEIGHT = 10.0, .6, .09, 5
inv = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
sel = pd.read_csv(os.path.join(field_dir, "selected_IntELiMon_2.0_plots.csv")).set_index("plot")
plots = sorted(sel.index)
def ba(v): return float(np.sum(np.pi * (np.asarray(v) / 200) ** 2)) * 10000 / (np.pi * RADIUS ** 2)
def merge(g):
    g = g.sort_values("ring_share", ascending=False); x, y, keep = g.x.values, g.y.values, []
    for i in range(len(g)):
        if all(np.hypot(x[i]-x[k], y[i]-y[k]) > 1 for k in keep): keep.append(i)
    return g.iloc[keep]
def score(med, shape):
    s = med.merge(shape, on=["plot", "TreeID"], how="left")
    t = s[(s.ring_share >= RING) & (s.width_m >= WIDTH) & (s.climb_h >= HEIGHT)]
    rows = {}
    for p in plots:
        k = merge(t[t["plot"] == p]); k = k[np.hypot(k.x, k.y) <= RADIUS]
        g = inv[inv.int_plot == p]
        rows[p] = dict(n=len(k), field=len(g), ba_err=ba(k.dbh) - ba(g.dbh), total=abs(ba(k.dbh) - ba(g.dbh)) + abs(len(k) - len(g)))
    return pd.DataFrame(rows).T
def med(pattern):
    fr = []
    for path in glob.glob(pattern):
        f = pd.read_csv(path); f["plot"] = int(os.path.basename(os.path.dirname(path)).split("_")[1]); f["dbh"] = f.Radius * 200
        fr.append(f.groupby(["plot", "TreeID"]).agg(x=("X", "median"), y=("Y", "median"), dbh=("dbh", "median")).reset_index())
    return pd.concat(fr)
new_shape = pd.read_csv(os.path.join(sweep_dir, "default_shape.csv"))
old_shape = pd.read_csv(os.path.join(results, "stem_shape.csv"))
new_fit, old_fit = med(os.path.join(sweep_dir, "*_2", "default_fits.csv")), med(os.path.join(old_dir, "*_2", "fits.csv"))
print("old fit file columns", pd.read_csv(glob.glob(os.path.join(old_dir, "*_2", "fits.csv"))[0], nrows=1).columns.tolist())
A = score(new_fit, new_shape); B = score(old_fit, old_shape); C = score(old_fit, new_shape); D = score(new_fit, old_shape)
print("sweep default fits + sweep shape", round(A.total.mean(), 2))
print("earlier fits + earlier shape   ", round(B.total.mean(), 2))
print("earlier fits + sweep shape     ", round(C.total.mean(), 2))
print("sweep default fits + earlier shape", round(D.total.mean(), 2))
out = pd.DataFrame(dict(site=sel.site_code.reindex(plots), density=sel.density_class.reindex(plots), field=A.field, sweep_n=A.n, old_n=B.n, sweep_ba=A.ba_err.round(2), old_ba=B.ba_err.round(2), sweep_total=A.total.round(2), old_total=B.total.round(2)))
print(out.to_string())
print("plot sd of repeat difference", round((A.total - B.total).std(), 2), "mean", round((A.total - B.total).mean(), 2))
print("by site/density repeat change (earlier minus sweep default)")
print(out.assign(d=out.old_total - out.sweep_total).pivot_table(index="site", columns="density", values="d", aggfunc="mean")[["Low", "Medium", "High"]].round(2).to_string())
plots_csv = pd.read_csv(os.path.join(results, "arbor_sweep_plots.csv"))
w = plots_csv.pivot(index="plot", columns="setting", values="total").reindex(plots)
w["earlier_default"] = B.total
print("\nSCSRF High plots, total by setting")
print(w.loc[[p for p in plots if sel.site_code[p] == "SCSRF" and sel.density_class[p] == "High"]].round(2).T.to_string())
print("\nMean with the earlier default in place of the sweep default")
print(w.mean().round(2).sort_values().to_string())
info = sel[["site_code", "density_class"]].reindex(plots)
change = w.drop(columns="earlier_default").sub(w["default"], axis=0).drop(columns="default")
change["earlier_default"] = w["earlier_default"] - w["default"]
by_group = change.join(info).groupby(["site_code", "density_class"]).mean().round(2).T
by_group.to_csv(os.path.join(results, "arbor_sweep_by_site_density.csv"))
print("\nChange from the sweep default by site and density class (negative is better)")
print(by_group.to_string())
