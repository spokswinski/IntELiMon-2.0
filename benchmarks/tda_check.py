"""Stress test for the one topology metric that passed benchmarks/tda_test.py: voids lasting past 0.25 m above ground (H2),
for plot basal area. Checks other lifetime cuts, a coarser voxel, plain metrics in its place, single-plot influence and the
direction of the effect within each site.

Usage: python benchmarks/tda_check.py <field_dir> <diagram_dir_10cm> <diagram_dir_20cm> <results_dir>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_dir, d10, d20, results = sys.argv[1:5]
pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_columns", 40)
inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
selected = pd.read_csv(os.path.join(field_dir, "selected_IntELiMon_2.0_plots.csv")).set_index("plot")
fractal = pd.read_csv(os.path.join(results, "fractal_metrics.csv")).set_index("plot")
area = pd.read_csv(os.path.join(results, "unoccluded_area.csv")).set_index("plot")
plots = sorted(selected.index)
site = selected.site_code.reindex(plots).values
ba = inventory.groupby("int_plot").dbh.apply(lambda v: (np.pi * (v / 200) ** 2).sum() * 10000 / (np.pi * 100)).reindex(plots)
y = np.log(ba.values)
fdim = fractal.fDim.reindex(plots).values


def lives(folder, dim=2):
    out = {}
    for path in glob.glob(os.path.join(folder, "*_above.csv")):
        d = pd.read_csv(path)
        d = d[(d.dimension == dim) & np.isfinite(d.death)]
        out[int(os.path.basename(path).split("_")[1])] = (np.sqrt(d.death) - np.sqrt(d.birth)).values
    return out


def predict(tx, ty, sx):
    return np.column_stack([np.ones(len(sx)), sx]) @ np.linalg.lstsq(np.column_stack([np.ones(len(tx)), tx]), ty, rcond=None)[0]


def loo(x, yy):
    return np.sqrt(np.mean([(predict(np.delete(x, i, 0), np.delete(yy, i), x[[i]])[0] - yy[i]) ** 2 for i in range(len(yy))]))


def by_site(x):
    return {t: np.sqrt(np.mean((predict(x[site != t], y[site != t], x[site == t]) - y[site == t]) ** 2)) for t in sorted(set(site))}


base = fdim.reshape(-1, 1)
base_loo, base_site = loo(base, y), by_site(base)


def row(name, v):
    x = np.column_stack([fdim, v])
    s = by_site(x)
    return dict(metric=name, rmse=loo(x, y), gain=base_loo - loo(x, y), **{f"gain_{t}": base_site[t] - s[t] for t in s})


print("log basal area: mean only", round(y.std(ddof=1) * np.sqrt(1 + 1 / len(y)), 3), " fDim alone", round(base_loo, 3))
life10, life20 = lives(d10), lives(d20)
long25 = np.array([(life10[p] > 0.25).sum() for p in plots], float)
print("H2 long alone", round(loo(long25.reshape(-1, 1), y), 3), " rank with basal area", round(pd.Series(long25).corr(pd.Series(y), method="spearman"), 2),
      " fDim rank with basal area", round(pd.Series(fdim).corr(pd.Series(y), method="spearman"), 2))

print("\n=== Other lifetime cuts and a 20 cm voxel, added to fDim")
rows = [row(f"10cm, over {c} m", np.array([(life10[p] > c).sum() for p in plots], float)) for c in (0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0)]
rows += [row(f"20cm, over {c} m", np.array([(life20[p] > c).sum() for p in plots], float)) for c in (0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0)]
print(pd.DataFrame(rows).round(3).to_string(index=False))

print("\n=== Plain metrics added to fDim, for comparison")
rows = [row(c, fractal[c].reindex(plots).values) for c in ("points", "voxels_2cm", "voxels_10cm", "fInt", "fDim_local", "lac_0_3", "empty_0_3", "lac_1_3", "empty_1_3", "lac_3_9", "empty_3_9")]
rows.append(row("nonocarea", area.nonocarea.reindex(plots).values))
print(pd.DataFrame(rows).round(3).sort_values("rmse").to_string(index=False))

print("\n=== Gain with each plot left out of the whole comparison")
x2 = np.column_stack([fdim, long25])
gains = pd.Series({p: loo(np.delete(base, i, 0), np.delete(y, i)) - loo(np.delete(x2, i, 0), np.delete(y, i)) for i, p in enumerate(plots)})
print(gains.round(3).sort_values().to_string())

print("\n=== Within each site: rank correlation with log basal area, and slope sign with fDim in the model")
for t in sorted(set(site)):
    m = site == t
    b = np.linalg.lstsq(np.column_stack([np.ones(m.sum()), (fdim[m] - fdim[m].mean()) / fdim[m].std(), (long25[m] - long25[m].mean()) / long25[m].std()]), y[m], rcond=None)[0]
    print(t, "H2 long rho", round(pd.Series(long25[m]).corr(pd.Series(y[m]), method="spearman"), 2), " fDim rho", round(pd.Series(fdim[m]).corr(pd.Series(y[m]), method="spearman"), 2),
          " standardized slopes fDim", round(b[1], 2), "H2 long", round(b[2], 2), " H2 long range", long25[m].min(), long25[m].max())
print(pd.DataFrame(dict(site=site, density=selected.density_class.reindex(plots).values, ba=ba.values.round(1), fdim=fdim.round(3), h2_long=long25), index=plots).to_string())
