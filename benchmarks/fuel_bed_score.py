"""Scores fuel bed depth from benchmarks/fuel_bed_run.R against field mean fuel bed depth (cm), overall and by site.

Heights are compared directly, with no fitted line. "within r" is the correlation after subtracting each site's mean from both
sides, since field crews and protocols differ between sites. With the production API predictions for FLSMR (optional), the
production model is scored on the same FLSMR plots.

Usage: python benchmarks/fuel_bed_score.py <fuel_bed.csv> <field_data.xlsx> <out.csv> [api_flsmr.csv]
"""
import sys

import numpy as np
import openpyxl
import pandas as pd

results_csv, field_xlsx, out_csv = sys.argv[1:4]
sheet = openpyxl.load_workbook(field_xlsx).active
field = {r[0]: float(r[1]) for r in sheet.iter_rows(min_row=2, values_only=True) if r[0]}
d = pd.read_csv(results_csv)
d["key"] = d.scan.str.rsplit("_", n=1).str[0]
d = d[d.key.isin(field)].sort_values("scan").reset_index(drop=True)
d["field_cm"] = d.key.map(field)
d["site"] = d.scan.str[:5]
variants = {"fbd_cm": "default: stems and 50 cm around them left out, 2 m cap, 90th percentile", "all_points_cm": "all points",
            "no_stem_points_cm": "stem points only left out", "cap1m_cm": "1 m cap", "cap3m_cm": "3 m cap",
            "p75_cm": "75th percentile", "p95_cm": "95th percentile", "fbd_mean_cm": "mean column depth"}


def stats(p, y):
    e = p - y
    r = float(np.corrcoef(p, y)[0, 1]) if len(y) > 2 and p.std() > 0 and y.std() > 0 else float("nan")
    return dict(n=len(y), mae=round(float(np.abs(e).mean()), 1), rmse=round(float(np.sqrt((e ** 2).mean())), 1),
                bias=round(float(e.mean()), 1), r=round(r, 2))


rows = []
y = d.field_cm.to_numpy(float)
centred_y = y - d.groupby("site").field_cm.transform("mean").to_numpy()
for column, label in variants.items():
    p = d[column].to_numpy(float)
    centred_p = p - d.groupby("site")[column].transform("mean").to_numpy()
    rows.append(dict(variant=label, site="all", **stats(p, y), within_r=round(float(np.corrcoef(centred_p, centred_y)[0, 1]), 2)))
    for site, g in d.groupby("site"):
        rows.append(dict(variant=label, site=site, **stats(g[column].to_numpy(float), g.field_cm.to_numpy(float)), within_r=""))
mean_other = np.array([np.delete(y, i).mean() for i in range(len(y))])
rows.append(dict(variant="no lidar: mean of the other plots", site="all", **stats(mean_other, y), within_r=""))
if len(sys.argv) > 4:
    api = pd.read_csv(sys.argv[4])
    print("API columns:", list(api.columns))
    api_key = api.iloc[:, 0].astype(str)
    value = api.select_dtypes("number").iloc[:, -1]
    m = d.merge(pd.DataFrame(dict(key=api_key.str.rsplit("_", n=1).str[0].where(api_key.str.count("_") > 2, api_key), api_cm=value)),
                on="key")
    if len(m):
        rows.append(dict(variant="production FLSMR model (API)", site="FLSMR", **stats(m.api_cm.to_numpy(float), m.field_cm.to_numpy(float)),
                         within_r=""))
        rows.append(dict(variant="default, same FLSMR plots", site="FLSMR", **stats(m.fbd_cm.to_numpy(float), m.field_cm.to_numpy(float)),
                         within_r=""))
out = pd.DataFrame(rows)
out.to_csv(out_csv, index=False)
print(out.to_string(index=False))
print(d[["scan", "field_cm", "fbd_cm", "stems", "fbd_cover_per", "fbd_columns"]].to_string(index=False))
