"""Measure the real angular grid of PTX scans and compare it with what production 1.2.1 assumes.

Production gives each pulse a direction from its grid position alone: azimuth -180 to 180 across
columns (x and y then negated) and elevation -60 to 90 up the rows. This fits the actual azimuth and
elevation of returned points against column and row, then reports the angle between each 10 x 10
pulse cell's mean point direction, the production direction and the fitted direction.

Usage: python benchmarks/ptx_geometry.py <output.csv> <scan.ptx> [<scan.ptx> ...]
"""
import os
import sys

import numpy as np
import pandas as pd

DEG_LEGACY = 57.2958
AGG = 10


def robust_line(index, value, weight):
    """Weighted line fit, dropping residual outliers for a few rounds."""
    keep = np.ones(len(index), bool)
    for _ in range(6):
        b, a = np.polyfit(index[keep], value[keep], 1, w=np.sqrt(weight[keep]))
        res = value - (a + b * index)
        scale = max(1.4826 * np.median(np.abs(res[keep])), 1e-3)
        keep = np.abs(res) < 4 * scale
    return a, b, scale, keep.mean()


def wrap(degrees):
    return (degrees + 180) % 360 - 180


rows = []
for path in sys.argv[2:]:
    with open(path) as f:
        head = [f.readline().split() for _ in range(10)]
    n_col, n_row = int(head[0][0]), int(head[1][0])
    trans = np.array(head[6:10], dtype=float)
    d = pd.read_csv(path, sep=" ", skiprows=10, header=None, usecols=[0, 1, 2], names=["x", "y", "z"],
                    dtype="float64", engine="pyarrow").to_numpy()
    if d.shape[0] != n_col * n_row:
        print("skipped, point count does not match header:", path, flush=True)
        continue
    col = np.arange(d.shape[0]) // n_row
    row = np.arange(d.shape[0]) % n_row
    ret = ~((d[:, 0] == 0) & (d[:, 1] == 0) & (d[:, 2] == 0))
    d, col, row = d[ret], col[ret], row[ret]
    u = d / np.sqrt((d ** 2).sum(axis=1, keepdims=True))

    n_r = np.bincount(row, minlength=n_row).astype(float)
    el = np.degrees(np.bincount(row, np.arcsin(u[:, 2]), minlength=n_row)) / np.maximum(n_r, 1)
    use = n_r >= 50
    el0, el_step, el_res, _ = robust_line(np.arange(n_row)[use], el[use], n_r[use])

    n_c = np.bincount(col, minlength=n_col).astype(float)
    az_c = np.degrees(np.arctan2(np.bincount(col, u[:, 1], minlength=n_col),
                                 np.bincount(col, u[:, 0], minlength=n_col)))
    use = np.flatnonzero(n_c >= 50)
    # Step from wrapped differences over a span of columns, which noisy columns cannot break
    lag = 50
    step = np.median(wrap(az_c[use[lag:]] - az_c[use[:-lag]]) / (use[lag:] - use[:-lag]))
    angle = np.radians(az_c[use] - step * use)
    phase = np.degrees(np.arctan2(np.sin(angle).mean(), np.cos(angle).mean()))
    a0, b0, az_res, _ = robust_line(use, wrap(az_c[use] - phase - step * use), n_c[use])
    az0, az_step = phase + a0, step + b0

    # Cell directions: observed, production and fitted
    nca, nra = int(np.ceil(n_col / AGG)), int(np.ceil(n_row / AGG))
    cell = col // AGG * nra + row // AGG
    size = nca * nra
    n = np.bincount(cell, minlength=size)
    obs = np.stack([np.bincount(cell, u[:, i], minlength=size) for i in range(3)], axis=1)
    has = n >= 5
    obs = obs[has] / np.sqrt((obs[has] ** 2).sum(axis=1, keepdims=True))
    ca, ra = np.divmod(np.arange(size)[has], nra)
    res_x, res_y = 360 / n_col * AGG, 150 / n_row * AGG
    t = np.radians((-180 + (ca + 0.5) * res_x) * (180 / np.pi) / DEG_LEGACY)
    p = np.radians((90 - (nra - 1 - ra + 0.5) * res_y) * (180 / np.pi) / DEG_LEGACY)
    legacy = np.stack([-np.cos(p) * np.cos(t), -np.cos(p) * np.sin(t), np.sin(p)], axis=1)
    mid_c = ca * AGG + (AGG - 1) / 2
    mid_r = ra * AGG + (AGG - 1) / 2
    az_fit = np.radians(az0 + az_step * mid_c)
    el_fit = np.radians(el0 + el_step * mid_r)
    fit = np.stack([np.cos(el_fit) * np.cos(az_fit), np.cos(el_fit) * np.sin(az_fit), np.sin(el_fit)], axis=1)
    angle = lambda a, b: np.degrees(np.arccos(np.clip((a * b).sum(axis=1), -1, 1)))
    a_legacy, a_fit = angle(obs, legacy), angle(obs, fit)
    w = n[has]
    row_out = {
        "scan": os.path.basename(path), "columns": n_col, "rows": n_row,
        "identity_transform": bool(np.allclose(trans, np.eye(4))),
        "az_col0": az0, "az_step": az_step, "az_span": az_step * n_col, "az_residual": az_res,
        "el_row0": el0, "el_step": el_step, "el_last": el0 + el_step * n_row, "el_residual": el_res,
        "legacy_el_step": 150 / n_row, "legacy_az_step": 360 / n_col,
        "legacy_error_median": np.median(a_legacy), "legacy_error_p95": np.percentile(a_legacy, 95),
        "fit_error_median": np.median(a_fit), "fit_error_p95": np.percentile(a_fit, 95),
        "real_el_p001": np.percentile(np.degrees(np.arcsin(u[:, 2])), 0.1),
        "real_el_p999": np.percentile(np.degrees(np.arcsin(u[:, 2])), 99.9)}
    rows.append(row_out)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row_out.items()}, flush=True)
    pd.DataFrame(rows).to_csv(sys.argv[1], index=False)
