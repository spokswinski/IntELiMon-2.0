"""Changes in total basal area (TBA, and so Basalarea) and mean diameter (MDBH) under the planned stem changes, and what they do to
the production site models that use them.

Input is benchmarks/stem_variants_run.R: 8 RANSAC seeds, the fixed 5 cm or the range-adaptive noise filter, and the span rule off or
on, for each scan. Three things are compared, scan by scan, using the mean over seeds:
  seed noise   spread over seeds of production's own method (fixed filter, rule off): how far the 1.2.1 value moves by chance
  rule         same filter and seeds, rule on against rule off
  filter       adaptive against fixed filter, rule off
  both         adaptive filter with the rule against fixed filter without it (what a 2.0 run gives against a 1.2.1 run)

A change is relative, so Basalarea (TBA over the unoccluded area) changes by the same share as TBA. For a model, the change in
prediction is coefficient x relative change x the predictor's training median, and is compared with the model's residual standard
deviation: under 0.25 is small, 0.25 to 0.5 notable, over 0.5 large. The share of scans in each tier is reported, because most
scans do not change at all while a few change a great deal.

Usage: python benchmarks/stem_model_shift.py <stem_variants.csv> <model_terms.csv> <out_prefix>
"""
import sys

import numpy as np
import pandas as pd

variants_csv, terms_csv, prefix = sys.argv[1:4]
d = pd.read_csv(variants_csv)
means = d.groupby(["scan", "filter", "variant"])[["trees", "TBA", "MDBH", "flagged"]].mean()
wide = means.unstack(["filter", "variant"])


def col(metric, filt, variant):
    return wide[(metric, filt, variant)]


def rel(a, b):
    """Relative change from b to a, NaN where b is 0 and both are 0 treated as no change."""
    out = (a - b) / b.where(b > 0)
    return out.where(~((a == 0) & (b == 0)), 0.0)


# Seed noise: coefficient of variation over seeds, production's own method
fixed_plain = d[(d["filter"] == "fixed") & (d.variant == "plain")]
cv = fixed_plain.groupby("scan").apply(lambda g: pd.Series({"TBA": g.TBA.std(ddof=1) / g.TBA.mean() if g.TBA.mean() > 0 else 0.0,
                                                          "MDBH": g.MDBH.std(ddof=1) / g.MDBH.mean() if g.MDBH.mean() > 0 else 0.0,
                                                          "trees_range": g.trees.max() - g.trees.min()}), include_groups=False)
print("scans:", len(wide), " seeds:", d.seed.nunique())
print("\nSeed noise in production's own method (coefficient of variation over seeds, one scan at a time):")
print(cv.describe().loc[["50%", "75%", "max"]].round(3).to_string())
tba = fixed_plain.pivot(index="scan", columns="seed", values="TBA")
swing = (tba.max(axis=1) / tba.min(axis=1).where(tba.min(axis=1) > 0))
print(f"scans where the largest seed's TBA is over 1.25x the smallest: {int((swing > 1.25).sum())} of {len(swing)}; over 2x: {int((swing > 2).sum())}")

changes = pd.DataFrame({
    "TBA_rule": rel(col("TBA", "fixed", "span_rule"), col("TBA", "fixed", "plain")),
    "MDBH_rule": rel(col("MDBH", "fixed", "span_rule"), col("MDBH", "fixed", "plain")),
    "TBA_filter": rel(col("TBA", "adaptive", "plain"), col("TBA", "fixed", "plain")),
    "MDBH_filter": rel(col("MDBH", "adaptive", "plain"), col("MDBH", "fixed", "plain")),
    "TBA_both": rel(col("TBA", "adaptive", "span_rule"), col("TBA", "fixed", "plain")),
    "MDBH_both": rel(col("MDBH", "adaptive", "span_rule"), col("MDBH", "fixed", "plain")),
    "trees_filter": col("trees", "adaptive", "plain") - col("trees", "fixed", "plain"),
    "trees_flagged": col("flagged", "fixed", "span_rule"),
})
changes = changes.join(cv.add_prefix("seed_cv_"))
changes.to_csv(prefix + "_scan_changes.csv")
print("\nRelative change by scan (share of scans, median and 10th/90th percentile over scans):")
for name in ("TBA_rule", "MDBH_rule", "TBA_filter", "MDBH_filter", "TBA_both", "MDBH_both"):
    v = changes[name].dropna()
    print(f"  {name:12s} changed >5%: {(v.abs() > 0.05).mean():5.0%}  >25%: {(v.abs() > 0.25).mean():5.0%}  median {v.median():+.1%}  "
          f"p10 {v.quantile(0.1):+.1%}  p90 {v.quantile(0.9):+.1%}  min {v.min():+.0%}  max {v.max():+.0%}")
print(f"  scans with at least one tree changed by the rule: {int((changes.trees_flagged > 0).sum())} of {len(changes)}")
print(f"  scans whose tree count the filter changes (seed means): {int((changes.trees_filter.abs() >= 0.5).sum())} of {len(changes)}")

# Models
terms = pd.read_csv(terms_csv)
stem = terms[terms.term.isin(["TBA", "Basalarea", "MDBH"])].copy()
rows = []
for r in stem.itertuples():
    key = "MDBH" if r.term == "MDBH" else "TBA"
    scale = r.coefficient * r.x_median / r.resid_sd
    row = dict(model=r.model, response=r.response, n=r.n, term=r.term, coefficient=r.coefficient, x_median=r.x_median,
               resid_sd=r.resid_sd, x_over_resid=abs(r.x_median * r.coefficient) / r.resid_sd, seed_noise_median=abs(scale) * cv[key].median(),
               seed_noise_p90=abs(scale) * cv[key].quantile(0.9))
    for name in ("rule", "filter", "both"):
        s = scale * changes[f"{key}_{name}"].dropna()
        row[f"{name}_median"] = float(s.median())
        row[f"{name}_p90_abs"] = float(s.abs().quantile(0.9))
        row[f"{name}_max_abs"] = float(s.abs().max())
        row[f"{name}_share_over_0.25"] = float((s.abs() >= 0.25).mean())
        row[f"{name}_share_over_0.5"] = float((s.abs() >= 0.5).mean())
    rows.append(row)
m = pd.DataFrame(rows)
m["tier"] = pd.cut(m["both_p90_abs"], [-1, 0.25, 0.5, np.inf], labels=["small", "notable", "large"])
m = m.sort_values("both_p90_abs", ascending=False)
m.to_csv(prefix + "_models.csv", index=False)
print("\nModels using TBA, Basalarea or MDBH (change in prediction, in residual SDs of the model; 90th percentile over scans):")
cols = ["model", "response", "n", "term", "x_over_resid", "seed_noise_p90", "rule_p90_abs", "filter_p90_abs", "both_p90_abs",
        "both_share_over_0.25", "both_share_over_0.5", "tier"]
print(m[cols].round(2).to_string(index=False))
