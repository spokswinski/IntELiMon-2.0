"""Turns for overlaying a field stem map on a scan: the score at every turn, and the field stems placed at the best turns.

Uses the same alignment as benchmarks/pipeline_field_score.py (field stems against the points at stem height, by the field stem
radius plus 15 cm), but keeps the whole score curve, and the best turns that are 20 degrees or more apart, because for some plots
the best turn is not clear.

Usage: python benchmarks/field_overlay_turns.py <field csv> <slice dir> <inventory dir> <out dir> <scan> [more scans]
Writes <scan>_turn_scores.csv (turn, score) and <scan>_field_turns.csv (rank, turn, score, then each field stem placed at that turn).
"""
import os
import sys

import numpy as np
import pandas as pd

field_csv, slice_dir, inv_dir, out_dir = sys.argv[1:5]
scans = sys.argv[5:]
os.makedirs(out_dir, exist_ok=True)
field = pd.read_csv(field_csv)


def field_xy(g, deg):
    a = np.radians(g.azimuth.values + deg)
    return g.distance.values * np.sin(a), g.distance.values * np.cos(a)


def curve(g, slice_xy):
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
    return scores


for scan in scans:
    plot = int(scan.split("_")[1])
    g = field[field["plot"] == plot].reset_index(drop=True)
    sl = pd.read_csv(os.path.join(slice_dir, scan + "_slice.csv"))[["X", "Y"]].values
    scores = curve(g, sl)
    pd.DataFrame(dict(turn=np.arange(360), score=scores)).to_csv(os.path.join(out_dir, scan + "_turn_scores.csv"), index=False)
    # best turns at least 20 degrees from each other (the top of each separate peak)
    order = np.argsort(-scores, kind="stable")
    picked = []
    for d in order:
        if all(min(abs(d - p), 360 - abs(d - p)) >= 20 for p in picked):
            picked.append(int(d))
        if len(picked) == 3:
            break
    rows = []
    for rank, d in enumerate(picked, 1):
        x, y = field_xy(g, d)
        for i in range(len(g)):
            rows.append(dict(rank=rank, turn=d, score=scores[d], stem=i, x=x[i], y=y[i], distance=g.distance[i], dbh_cm=g.dbh[i],
                             height=g.height[i], status=g.status[i], species=g.species[i]))
    pd.DataFrame(rows).round(3).to_csv(os.path.join(out_dir, scan + "_field_turns.csv"), index=False)
    print(scan, "field stems:", len(g), "best turns:", [(d, int(scores[d])) for d in picked], "median score:", np.median(scores))
