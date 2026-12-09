"""Turns treeX's trees_dbh.txt files into Inventory/<scan>_inv.csv files that pipeline_field_score.py reads.

treeX gives x, y and the diameter in cm (z is the ground height, and it gives no tree height at this step). The diameter is written
in inches, as the pipeline's inventory has it, and a stem of 10 cm or more is a tree.

Usage: python benchmarks/treex_to_inventory.py <treeX run dir, one folder per plot id> <out dir> <las dir with the scans>
"""
import glob
import os
import sys

import pandas as pd

src, out, las_dir = sys.argv[1:4]
os.makedirs(os.path.join(out, "Inventory"), exist_ok=True)
names = {os.path.basename(f).split("_")[1]: os.path.basename(f)[:-4] for f in glob.glob(os.path.join(las_dir, "*_2.las")) if "stems" not in f}
for plot, scan in sorted(names.items()):
    path = os.path.join(src, plot, plot, "trees_dbh.txt")
    if not os.path.exists(path):
        print(scan, "no trees")
        continue
    t = pd.read_csv(path, sep="\t")
    pd.DataFrame({"TreeID": t.id, "X": t.x, "Y": t.y, "H": float("nan"), "DBH": t.dbh / 2.54,
                  "Class": ["tree" if d >= 10 else "sapling" for d in t.dbh], "Source": "treex"}).to_csv(
        os.path.join(out, "Inventory", scan + "_inv.csv"), index=False)
    print(scan, len(t))
