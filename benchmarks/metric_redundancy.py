"""How many of the published metrics are distinct, from the live API, plus how many the production models use.

Fetches metrics for scans listed by the API, from a random sample of sites, up to a limit per site. Groups metrics whose
absolute rank correlation with a group's first metric is at least the cutoff, in order of how many models use them.

Usage: python benchmarks/metric_redundancy.py <model_dependencies.csv> <cache.json> <out.csv> [per_site]
"""
import json
import os
import random
import sys
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

MAX_SITES = 30
BASE = "https://edcintl.cr.usgs.gov/geoengine5/rest/intelimon/v2"
deps_path, cache_path, out_path = sys.argv[1:4]
per_site = int(sys.argv[4]) if len(sys.argv) > 4 else 15


def get(path, **params):
    url = BASE + path + ("?" + urllib.parse.urlencode(params) if params else "")
    request = urllib.request.Request(url, headers={"User-Agent": "IntELiMon2-redundancy"})
    with urllib.request.urlopen(request, timeout=90) as response:
        return json.load(response)


cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}
scans = cache.get("_scans")
if scans is None:
    plots = get("/plots")
    print("plots", len(plots), "example", json.dumps(plots[:1])[:200], flush=True)
    pairs = sorted({(p.get("site_name"), p.get("plot")) for p in plots})
    random.seed(1)
    by_site = {}
    for site, plot in pairs:
        by_site.setdefault(site, []).append(plot)
    scans = []
    print("sites", len(by_site), flush=True)
    for site in random.sample(sorted(by_site), min(MAX_SITES, len(by_site))):
        site_plots = by_site[site]
        random.shuffle(site_plots)
        found = 0
        for plot in site_plots[:per_site * 2]:
            if found >= per_site:
                break
            try:
                listed = get("/scans", site=site, plot=plot)
            except Exception as error:
                print("no scans", site, plot, repr(error)[:60], flush=True)
                continue
            if listed:
                # One scan per plot, so repeat visits do not inflate the correlations
                s = listed[0]
                scans.append([site, plot, s["date"], s["scanner_id"], s.get("scanner_name")])
                found += 1
    cache["_scans"] = scans
    json.dump(cache, open(cache_path, "w"))
print("scans to read", len(scans), "sites", len({s[0] for s in scans}), flush=True)

records = []
for site, plot, date, scanner, name in scans:
    key = f"{site}_{plot}_{date}_{scanner}"
    if key not in cache:
        try:
            result = get("/scan/metrics", site=site, plot=plot, date=date, scanner_id=scanner)
            cache[key] = result[0] if isinstance(result, list) else result
        except Exception as error:
            print("failed", key, repr(error)[:60], flush=True)
            continue
        if len(cache) % 25 == 0:
            json.dump(cache, open(cache_path, "w"))
    records.append({**cache[key], "_site": site, "_scanner": name})
json.dump(cache, open(cache_path, "w"))

frame = pd.DataFrame(records)
values = frame.drop(columns=[c for c in frame if c.startswith("_")]).apply(pd.to_numeric, errors="coerce")
values = values.loc[:, values.notna().mean() > 0.9]
values = values.loc[:, values.nunique() > 3]
print("scans", len(values), "numeric metrics", values.shape[1], "sites", frame._site.nunique(), flush=True)

deps = pd.read_csv(deps_path)
uses = deps.groupby("predictor").model.nunique()
used = [m for m in values.columns if m in uses.index]
print("predictors used by any model:", deps.predictor.nunique(), "; present here:", len(used), flush=True)
print("uses per predictor:", uses.describe().round(1).to_dict(), flush=True)

corr = values.corr(method="spearman").abs()
order = sorted(values.columns, key=lambda m: -uses.get(m, 0))
rows = []
for cutoff in (0.95, 0.9, 0.8, 0.7):
    leaders = []
    assignment = {}
    for metric in order:
        match = next((lead for lead in leaders if corr.loc[metric, lead] >= cutoff), None)
        if match is None:
            leaders.append(metric)
            match = metric
        assignment[metric] = match
    used_leaders = {assignment[m] for m in used}
    print(f"cutoff {cutoff}: {len(leaders)} groups from {len(order)} metrics; models' predictors fall in "
          f"{len(used_leaders)} groups", flush=True)
    rows.extend({"cutoff": cutoff, "metric": m, "group_lead": lead, "model_uses": int(uses.get(m, 0))}
                for m, lead in assignment.items())
pd.DataFrame(rows).to_csv(out_path, index=False)
