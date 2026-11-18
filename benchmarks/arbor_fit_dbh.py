"""Arbor's stems with a circle-fit diameter in place of arbor's allometry diameters.

Arbor measures some stems directly and falls back on allometry for the rest (the `direct` column of arbor_stock.csv). For the
allometry trees, this takes the diameter of the hybrid_labels_rule fit (arbor's point labels, the ported TreeLS stem points and
circle fit with the span rule; the median of the repeats in fits.csv). Directly measured trees keep arbor's diameter, and
positions stay arbor's. Two optional checks keep circles fitted to foliage around small stems out: a fit is not used when it is more
than max_ratio times arbor's allometry diameter, or when arbor's tree is under min_height metres. Trees that fail a check or have
no fit keep the allometry diameter.

Reads <run_dir>/<scan>/arbor_stock.csv and fits.csv (tree_lists_run.sh) and writes <scan>/arbor_fit.csv, with the columns of
arbor_stock.csv (dbh in metres) plus dbh_arbor, dbh_fit_cm and replaced.

Usage: python benchmarks/arbor_fit_dbh.py <run_dir> [max_ratio, default 3; 0 = off] [min_height, default 0 = off]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

run_dir = sys.argv[1]
max_ratio = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
min_height = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
VARIANT = "hybrid_labels_rule"
rows = []
for scan_dir in sorted(glob.glob(os.path.join(run_dir, "*_*_*"))):
    stock_path = os.path.join(scan_dir, "arbor_stock.csv")
    fits_path = os.path.join(scan_dir, "fits.csv")
    if not (os.path.exists(stock_path) and os.path.exists(fits_path)):
        continue
    trees = pd.read_csv(stock_path)
    fits = pd.read_csv(fits_path)
    fits = fits[fits["variant"] == VARIANT]
    fit_cm = (fits["Radius"] * 200).groupby(fits["TreeID"]).median().rename("dbh_fit_cm")
    trees = trees.merge(fit_cm, left_on="treeID", right_index=True, how="left")
    trees["dbh_arbor"] = trees["dbh"]
    ratio_ok = np.ones(len(trees), bool) if max_ratio <= 0 else (trees["dbh_fit_cm"] <= max_ratio * trees["dbh_arbor"] * 100)
    trees["replaced"] = (~trees["direct"]) & trees["dbh_fit_cm"].notna() & ratio_ok & (trees["H"] >= min_height)
    trees["dbh"] = np.where(trees["replaced"], trees["dbh_fit_cm"] / 100, trees["dbh_arbor"])
    trees.to_csv(os.path.join(scan_dir, "arbor_fit.csv"), index=False)
    rows.append((os.path.basename(scan_dir), len(trees), int((~trees["direct"]).sum()), int(trees["replaced"].sum())))
table = pd.DataFrame(rows, columns=["scan", "arbor_trees", "allometry_trees", "replaced"])
print(table.to_string(index=False))
print(f"max_ratio {max_ratio}, min_height {min_height}: {table.replaced.sum()} of {table.allometry_trees.sum()} allometry diameters replaced")
