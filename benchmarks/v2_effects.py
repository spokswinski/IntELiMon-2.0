"""Effect of the planned 2.0 changes on the 1.2.1 metrics and on the production site models, from runs of the full pipeline script
(benchmarks/make_fast_production.py, fourth output) beside runs of production and of the fast script that matches it.

Three comparisons per scan:
  effect   the full pipeline run against fast4: the range-adaptive noise filter, with the new steps beside it (these do not change legacy columns)
  floor    fast3 against fast4: the same code run twice. Production's shrub step is not repeatable (docs/treels_port.md), so this is
           how much a legacy column moves with no change at all
  seed     the stem metrics TBA, Basalarea and MDBH also move with production's unseeded RANSAC fit; see stem_variants_run.R

A metric's change is divided by its standard deviation across scans (z), so changes in different units can be compared, and a
model's change in prediction is the sum over its terms of coefficient x z x the term's training standard deviation, compared with
the model's residual standard deviation.

Usage: python benchmarks/v2_effects.py <mfbd_out_dir> <njpip_out_dir> <model_terms.csv> <out_prefix> [run, default full]

The run is the folder of the full pipeline script's outputs: "full" for the adaptive filter, "final" for the fixed one.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

mfbd_dir, njpip_dir, terms_csv, prefix = sys.argv[1:5]
RUN = sys.argv[5] if len(sys.argv) > 5 else "full"


def read_metrics(root, run, scan):
    d = pd.read_csv(os.path.join(root, run, "metrics", f"{scan}_metrics.csv"), index_col=0)
    return d.apply(pd.to_numeric, errors="coerce").iloc[0]


def scans_of(root):
    return sorted(os.path.basename(p)[:-4] for p in glob.glob(os.path.join(root, RUN, "timing", "*.csv")))


sets = [(mfbd_dir, "fast3", scans_of(mfbd_dir)), (njpip_dir, "fast", scans_of(njpip_dir))]
rows = {"old": [], "new": [], "again": []}
index = []
for root, first, scans in sets:
    for s in scans:
        index.append(s)
        rows["old"].append(read_metrics(root, "fast4", s))
        rows["new"].append(read_metrics(root, RUN, s))
        rows["again"].append(read_metrics(root, first, s))
old, new, again = (pd.DataFrame(rows[k], index=index) for k in ("old", "new", "again"))
legacy = [c for c in old.columns if c in new.columns and old[c].notna().all()]
sd = old[legacy].std(ddof=1).replace(0, np.nan)

# Timing and memory
t = []
for root, _, scans in sets:
    for s in scans:
        a = pd.read_csv(os.path.join(root, RUN, "timing", f"{s}.csv")).iloc[0]
        b = pd.read_csv(os.path.join(root, RUN, "timing2", f"{s}.csv")).iloc[0]
        r = pd.read_csv(os.path.join(root, "ref", "timing", f"{s}.csv")).iloc[0]
        t.append(dict(scan=s, production_secs=r.secs, production_peak_mb=r.peak_mb, full_secs=a.secs, full_peak_mb=a.peak_mb,
                      sphere_voxels_s=b.sphere_voxels, ray_lengths_s=b.ray_lengths, span_inventory_s=b.span_inventory,
                      fuel_bed_s=b.fuel_bed))
t = pd.DataFrame(t)
t.to_csv(prefix + "_timing.csv", index=False)
print("scans", len(t))
print(t.describe().loc[["min", "50%", "max"]].round(1).T.to_string())
print("sum of full_secs (min)", round(t.full_secs.sum() / 60, 1), " production", round(t.production_secs.sum() / 60, 1))

# Legacy metric changes
z_effect = (new[legacy] - old[legacy]) / sd
z_floor = (again[legacy] - old[legacy]) / sd
summary = pd.DataFrame({
    "scans_changed": (new[legacy] != old[legacy]).sum(),
    "effect_median_abs_z": z_effect.abs().median(), "effect_p90_abs_z": z_effect.abs().quantile(0.9), "effect_max_abs_z": z_effect.abs().max(),
    "floor_median_abs_z": z_floor.abs().median(), "floor_p90_abs_z": z_floor.abs().quantile(0.9), "floor_max_abs_z": z_floor.abs().max(),
    "scans_floor_changed": (again[legacy] != old[legacy]).sum()})
summary["excess_p90_z"] = (summary.effect_p90_abs_z - summary.floor_p90_abs_z).clip(lower=0)
summary.index.name = "metric"
summary.to_csv(prefix + "_legacy_changes.csv")
print("\nlegacy columns compared:", len(legacy), "; unchanged on every scan:", int((summary.scans_changed == 0).sum()),
      "; changed on at least one scan:", int((summary.scans_changed > 0).sum()))
for q in (0.5, 0.9, 1.0):
    print(f"  effect |z| {q:.0%} of metrics at or below {summary.effect_p90_abs_z.quantile(q):.3f} (p90 over scans); floor {summary.floor_p90_abs_z.quantile(q):.3f}")
top = summary.sort_values("effect_p90_abs_z", ascending=False).head(15)
print("\nlargest changes (p90 over scans of |z|):")
print(top[["scans_changed", "effect_p90_abs_z", "effect_max_abs_z", "floor_p90_abs_z", "floor_max_abs_z"]].round(3).to_string())

# Model predictions
terms = pd.read_csv(terms_csv)
terms = terms[terms.term.isin(summary.index)].copy()
terms["z90"] = terms.term.map(summary.effect_p90_abs_z)
terms["zmed"] = terms.term.map(summary.effect_median_abs_z)
terms["floor90"] = terms.term.map(summary.floor_p90_abs_z)
terms["shift90"] = terms.coefficient.abs() * terms.z90 * terms.x_sd
terms["shift_med"] = terms.coefficient.abs() * terms.zmed * terms.x_sd
terms["floor_shift90"] = terms.coefficient.abs() * terms.floor90 * terms.x_sd
models = terms.groupby("model").agg(response=("response", "first"), n=("n", "first"), r2=("r2", "first"), resid_sd=("resid_sd", "first"),
                                    terms=("term", "count"), shift_p90=("shift90", lambda v: float(np.sqrt((v ** 2).sum()))),
                                    shift_median=("shift_med", lambda v: float(np.sqrt((v ** 2).sum()))),
                                    floor_p90=("floor_shift90", lambda v: float(np.sqrt((v ** 2).sum()))))
models["shift_over_resid_sd"] = models.shift_p90 / models.resid_sd
models["floor_over_resid_sd"] = models.floor_p90 / models.resid_sd
largest = terms.sort_values("shift90", ascending=False).groupby("model").first()
models["largest_term"] = largest.term
models = models.sort_values("shift_over_resid_sd", ascending=False)
models.to_csv(prefix + "_model_noise_shift.csv")
print("\nmodels:", len(models))
print("shift in prediction at p90 over scans, in residual SDs of the model:")
print(models.shift_over_resid_sd.describe().round(3).to_string())
print("models at or above 0.25 residual SD:", int((models.shift_over_resid_sd >= 0.25).sum()),
      "; 0.1 to 0.25:", int(((models.shift_over_resid_sd >= 0.1) & (models.shift_over_resid_sd < 0.25)).sum()),
      "; below 0.1:", int((models.shift_over_resid_sd < 0.1).sum()))
print("same measure for the repeat run, with no change at all (floor): median", round(models.floor_over_resid_sd.median(), 3),
      "max", round(models.floor_over_resid_sd.max(), 3), "; at or above 0.25:", int((models.floor_over_resid_sd >= 0.25).sum()))
print(models.head(12)[["response", "n", "resid_sd", "shift_p90", "shift_over_resid_sd", "floor_over_resid_sd", "largest_term"]].round(3).to_string())
