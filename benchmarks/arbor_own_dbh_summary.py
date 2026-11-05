"""Summarize benchmarks/arbor_own_dbh.R: stems, basal area, run-to-run spread and match to production.

Usage: python benchmarks/arbor_own_dbh_summary.py <fits.csv> <output_prefix>
"""
import sys

import numpy as np
import pandas as pd

MATCH_M = 0.5
fits = pd.read_csv(sys.argv[1])
prefix = sys.argv[2]


def match(a, b, limit=MATCH_M):
    """Greedy one-to-one match of stems a to stems b, closest pairs first."""
    d = np.hypot(a.X.values[:, None] - b.X.values, a.Y.values[:, None] - b.Y.values)
    pairs, used_a, used_b = [], set(), set()
    for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
        if d[i, j] > limit:
            break
        if i not in used_a and j not in used_b:
            used_a.add(i)
            used_b.add(j)
            pairs.append((i, j, d[i, j]))
    return pairs


per_run = fits[fits.range_m <= 15].groupby(["variant", "run"]).agg(
    stems=("DBH", "size"), ba_ft2=("BasalA", "sum"), mean_dbh=("DBH", "mean"), max_dbh=("DBH", "max"),
    over_30in=("DBH", lambda x: (x > 30).sum()), arc_median=("arc", "median"),
    arc_under_60=("arc", lambda x: (x < 60).sum())).reset_index()
per_run.to_csv(prefix + "_per_run.csv", index=False)
print(per_run.groupby("variant").agg(
    stems_min=("stems", "min"), stems_max=("stems", "max"), ba_min=("ba_ft2", "min"), ba_max=("ba_ft2", "max"),
    max_dbh_min=("max_dbh", "min"), max_dbh_max=("max_dbh", "max"), over_30_max=("over_30in", "max"),
    arc_median=("arc_median", "median")).round(1).to_string())

spread = fits.groupby(["variant", "TreeID"]).DBH.agg(lambda x: x.max() - x.min()).reset_index(name="spread_in")
print("\nDBH max-min across 5 runs (in)")
print(spread.groupby("variant").spread_in.describe(percentiles=[.5, .9]).round(2).to_string())

# Each stem's median fit across runs, so the comparison is not one lucky RANSAC draw
med = fits.groupby(["variant", "TreeID"]).agg(
    X=("X", "median"), Y=("Y", "median"), DBH=("DBH", "median"), H=("H", "first"), arc=("arc", "median"),
    n_slice=("n_slice", "first"), range_m=("range_m", "median")).reset_index()
prod = med[med.variant == "production"].reset_index(drop=True)
rows, pairs_out = [], []
for variant, g in med[med.variant != "production"].groupby("variant"):
    g = g.reset_index(drop=True)
    pairs = match(prod, g)
    idx_p = [p[0] for p in pairs]
    idx_g = [p[1] for p in pairs]
    diff = g.DBH.values[idx_g] - prod.DBH.values[idx_p]
    rows.append({"variant": variant, "production_stems": len(prod), "matched": len(pairs),
                 "extra_stems": len(g) - len(pairs), "median_diff_in": np.median(diff),
                 "mae_in": np.abs(diff).mean(), "within_1in": (np.abs(diff) <= 1).sum(),
                 "over_5in": (np.abs(diff) > 5).sum(), "median_center_m": np.median([p[2] for p in pairs]),
                 "h_mae_m": np.abs(g.H.values[idx_g] - prod.H.values[idx_p]).mean()})
    pairs_out.append(pd.DataFrame({
        "variant": variant, "prod_id": prod.TreeID.values[idx_p], "arbor_id": g.TreeID.values[idx_g],
        "range_m": prod.range_m.values[idx_p], "prod_dbh": prod.DBH.values[idx_p], "arbor_dbh": g.DBH.values[idx_g],
        "diff_in": diff, "prod_arc": prod.arc.values[idx_p], "arbor_arc": g.arc.values[idx_g],
        "prod_n": prod.n_slice.values[idx_p], "arbor_n": g.n_slice.values[idx_g],
        "prod_h": prod.H.values[idx_p], "arbor_h": g.H.values[idx_g]}))
    missed = sorted(set(prod.index) - set(idx_p))
    print(f"\n{variant}: production stems not matched:")
    print(prod.loc[missed, ["TreeID", "DBH", "H", "range_m", "arc"]].round(2).to_string(index=False))
print("\nAgainst production, median fit per stem, matched within", MATCH_M, "m")
print(pd.DataFrame(rows).round(2).to_string(index=False))
pd.DataFrame(rows).to_csv(prefix + "_vs_production.csv", index=False)
pd.concat(pairs_out).to_csv(prefix + "_pairs.csv", index=False)

# Production against itself gives the noise floor for the same comparison
p = fits[fits.variant == "production"].pivot(index="TreeID", columns="run", values="DBH")
runs = list(p.columns)
pair_mae = [np.abs(p[a] - p[b]).mean() for i, a in enumerate(runs) for b in runs[i + 1:]]
print(f"\nProduction run-to-run MAE: mean {np.mean(pair_mae):.2f} in, range {min(pair_mae):.2f}-{max(pair_mae):.2f}")
for variant in fits.variant.unique():
    q = fits[fits.variant == variant].pivot(index="TreeID", columns="run", values="DBH")
    m = [np.abs(q[a] - q[b]).mean() for i, a in enumerate(runs) for b in runs[i + 1:]]
    print(f"  {variant}: {np.mean(m):.2f} in")

print("\nLargest fits, median across runs")
print(med.sort_values("DBH", ascending=False).groupby("variant").head(6)[
    ["variant", "TreeID", "DBH", "H", "range_m", "arc", "n_slice"]].sort_values(
    ["variant", "DBH"], ascending=[True, False]).round(2).to_string(index=False))
