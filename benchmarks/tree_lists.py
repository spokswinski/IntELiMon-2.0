"""Tree-level lists for the field-matched plots, with every method's trees matched to the field trees and to each other.

Reads the stems.csv that arbor_field_score.py wrote for a tree_lists_run.sh run (one row per tree and method, in scan
coordinates, with the field map's rotation for each plot). Within each plot, a method's trees are matched one to one with the field
trees, closest pairs first, within 1 m. Trees inside the 10 m plot that match no field tree are grouped across methods by the same
rule, so each real extra tree has one row with the methods that found it.

Writes to <out_dir>:
  matched_trees.csv          one row per field tree or extra tree: field values and each method's diameter, height and arc
  tree_list_<method>.csv     every tree one method reported (matched or extra), with the field tree it matched
  missed_trees.csv           field trees each method missed, by diameter
  missed_by_class.csv        field trees found and missed per 2-inch class and method
  extras_by_class.csv        trees a method reported that match no field tree, per 2-inch class of the method's own diameter
  extras_shared_by_class.csv unique extra trees per 2-inch class, by which kinds of method (TreeLS, arbor, hybrid) found each
  summary.csv                one row per method: counts, recall, extras, diameter error

Usage: python benchmarks/tree_lists.py <field_dir> <stems.csv> <out_dir>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

field_dir, stems_path, out_dir = sys.argv[1:4]
os.makedirs(out_dir, exist_ok=True)
MATCH_M = 1.0
PLOT_RADIUS = 10.0
CM_PER_IN = 2.54

# Name used here: the variant in stems.csv. The first four are the headline methods.
METHODS = {
    "treels": "port",                      # IntELiMon 2.0's ported TreeLS steps, production's circle fit
    "treels_rule": "port_rule",            # the same with the span rule (arc limit 120 degrees, 1.2 times the visible width)
    "arbor": "arbor_stock",                # arbor's own stems and diameters, allometry where it has no measurement
    "arbor_rule": "arbor_rule",            # arbor's stems with the span rule on its diameters (arbor_span_rule.R)
    "arbor_fit": "arbor_fit",              # arbor's stems with the circle-fit diameter (hybrid_labels) where arbor used allometry
    "hybrid": "hybrid_rule",               # arbor stem positions, ported TreeLS stem points, circle fit with the span rule
    "hybrid_no_rule": "hybrid",            # the same hybrid with production's circle fit
    "hybrid_labels": "hybrid_labels_rule", # arbor's point labels instead of its positions, with the span rule
}
HEADLINE = ["treels", "treels_rule", "arbor", "hybrid"]


def greedy(ax, ay, bx, by, limit):
    """One-to-one pairs (i, j) of a and b, closest first."""
    if len(ax) == 0 or len(bx) == 0:
        return []
    d = np.hypot(np.asarray(ax)[:, None] - np.asarray(bx), np.asarray(ay)[:, None] - np.asarray(by))
    pairs, ua, ub = [], set(), set()
    for i, j in zip(*np.unravel_index(np.argsort(d, axis=None), d.shape)):
        if d[i, j] > limit:
            break
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            pairs.append((int(i), int(j)))
    return pairs


def field_xy(g, deg):
    a = np.radians(g.azimuth.values + deg)
    return g.distance.values * np.sin(a), g.distance.values * np.cos(a)


def size_class(dbh_cm):
    lo = np.floor(np.asarray(dbh_cm, dtype=float) / CM_PER_IN / 2).astype(int) * 2
    return lo


def class_label(lo):
    return f"{lo}-{lo + 2} in"


selected = pd.read_csv(os.path.join(field_dir, "selected_IntELiMon_2.0_plots.csv")).set_index("plot")
inventory = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(field_dir, "*", "Manual", "*_inventory.csv"))])
stems = pd.read_csv(stems_path)
stems = stems[stems.method.isin(METHODS.values())]
missing = set(METHODS.values()) - set(stems.method)
if missing:
    sys.exit(f"stems.csv has no trees for {sorted(missing)}: a run did not finish")
rotation = stems.groupby("plot").rotation.first()

master, lists, missed = [], {m: [] for m in METHODS}, []
for plot in sorted(rotation.index):
    g = inventory[inventory.int_plot == plot].reset_index(drop=True)
    site = selected.loc[plot, "site_code"]
    density = selected.loc[plot, "density_class"]
    fx, fy = field_xy(g, rotation[plot])
    rows = [dict(tree_id=f"{plot}-F{i + 1:02d}", plot=plot, site=site, density=density, in_field=True, x=fx[i], y=fy[i],
                 field_dbh_cm=g.dbh[i], field_height_m=g.height[i], field_distance_m=g.distance[i], field_status=g.status[i],
                 field_species=g.species[i]) for i in range(len(g))]
    clusters = []  # extra trees: dict(x, y, members={method: row index})
    per_method = {}
    for m, variant in METHODS.items():
        p = stems[(stems["plot"] == plot) & (stems.method == variant)].reset_index(drop=True)
        per_method[m] = p
        pairs = greedy(fx, fy, p.x.values, p.y.values, MATCH_M)
        to_field = {j: i for i, j in pairs}
        for i, j in pairs:
            rows[i][m] = j
        free = [j for j in range(len(p)) if j not in to_field and p.range_m[j] <= PLOT_RADIUS]
        open_clusters = [c for c in clusters if m not in c["members"]]
        links = greedy(p.x.values[free], p.y.values[free], [c["x"] for c in open_clusters], [c["y"] for c in open_clusters], MATCH_M)
        linked = set()
        for a, b in links:
            c = open_clusters[b]
            c["members"][m] = free[a]
            linked.add(a)
            xs = [per_method[k].x[v] for k, v in c["members"].items()]
            ys = [per_method[k].y[v] for k, v in c["members"].items()]
            c["x"], c["y"] = float(np.mean(xs)), float(np.mean(ys))
        for a, j in enumerate(free):
            if a not in linked:
                clusters.append(dict(x=float(p.x[j]), y=float(p.y[j]), members={m: j}))
        lists[m].append((plot, site, density, p, to_field, g))
    for k, c in enumerate(sorted(clusters, key=lambda c: np.hypot(c["x"], c["y"]))):
        row = dict(tree_id=f"{plot}-E{k + 1:02d}", plot=plot, site=site, density=density, in_field=False, x=c["x"], y=c["y"])
        row.update(c["members"])
        rows.append(row)
    for row in rows:
        row["range_m"] = float(np.hypot(row["x"], row["y"]))
        for m in METHODS:
            j = row.pop(m, None)
            p = per_method[m]
            found = j is not None
            row[f"{m}_found"] = found
            row[f"{m}_dbh_cm"] = float(p.dbh[j]) if found else np.nan
            row[f"{m}_height_m"] = float(p.height[j]) if found else np.nan
            row[f"{m}_arc"] = float(p.arc[j]) if found and "arc" in p and not np.isnan(p.arc[j]) else np.nan
            row[f"{m}_direct"] = bool(p.direct[j]) if found and not pd.isna(p.direct[j]) else np.nan
            row[f"_{m}_row"] = j if found else -1
        master.append(row)

master = pd.DataFrame(master)
found_cols = [f"{m}_found" for m in METHODS]
master["methods_found"] = master[found_cols].sum(axis=1)
master["field_dbh_in"] = master.field_dbh_cm / CM_PER_IN
for m in METHODS:
    master[f"{m}_dbh_in"] = master[f"{m}_dbh_cm"] / CM_PER_IN
    master[f"{m}_diff_cm"] = master[f"{m}_dbh_cm"] - master.field_dbh_cm
master["field_class"] = [class_label(c) if not np.isnan(v) else "" for c, v in zip(size_class(master.field_dbh_cm.fillna(0)), master.field_dbh_cm)]
public = [c for c in master.columns if not c.startswith("_")]
master[public].round(3).to_csv(os.path.join(out_dir, "matched_trees.csv"), index=False)

# One list per method: every tree it reported, and the field tree it matched
for m in METHODS:
    out = []
    for plot, site, density, p, to_field, g in lists[m]:
        sub = master[master["plot"] == plot]
        by_row = {int(r[f"_{m}_row"]): r for _, r in sub.iterrows() if r[f"_{m}_row"] >= 0}
        for j in range(len(p)):
            if j not in by_row:
                continue  # unmatched and outside the 10 m plot
            r = by_row[j]
            out.append(dict(plot=plot, site=site, density=density, method_tree_id=int(p.TreeID[j]), tree_id=r.tree_id, status="matched" if r.in_field else "extra",
                            x=p.x[j], y=p.y[j], range_m=p.range_m[j], dbh_cm=p.dbh[j], dbh_in=p.dbh[j] / CM_PER_IN,
                            dbh_class=class_label(size_class(p.dbh[j])), height_m=p.height[j],
                            arc=p.arc[j] if "arc" in p else np.nan, direct=p.direct[j], field_dbh_cm=r.field_dbh_cm,
                            field_dbh_in=r.field_dbh_cm / CM_PER_IN, dbh_diff_cm=p.dbh[j] - r.field_dbh_cm,
                            methods_found=int(r.methods_found)))
    pd.DataFrame(out).round(3).sort_values(["plot", "range_m"]).to_csv(os.path.join(out_dir, f"tree_list_{m}.csv"), index=False)

# Field trees each method missed
field = master[master.in_field].copy()
for m in METHODS:
    t = field[~field[f"{m}_found"]]
    missed.append(pd.DataFrame(dict(method=m, tree_id=t.tree_id, plot=t["plot"], site=t.site, density=t.density,
                                    field_dbh_cm=t.field_dbh_cm, field_dbh_in=t.field_dbh_in, field_class=t.field_class,
                                    field_height_m=t.field_height_m, field_distance_m=t.field_distance_m,
                                    field_status=t.field_status, found_by=t[found_cols].sum(axis=1))))
missed = pd.concat(missed, ignore_index=True).round(2)
missed.sort_values(["method", "field_dbh_cm"], ascending=[True, False]).to_csv(os.path.join(out_dir, "missed_trees.csv"), index=False)

# Field trees found and missed by 2-inch class
field["lo"] = size_class(field.field_dbh_cm)
classes = sorted(field.lo.unique())
rows = []
for lo in classes:
    sub = field[field.lo == lo]
    row = {"class": class_label(lo), "field_trees": len(sub)}
    for m in METHODS:
        row[f"{m}_found"] = int(sub[f"{m}_found"].sum())
        row[f"{m}_missed"] = int((~sub[f"{m}_found"]).sum())
    rows.append(row)
by_class = pd.DataFrame(rows)
total = by_class.drop(columns="class").sum()
by_class = pd.concat([by_class, pd.DataFrame([{"class": "all", **total.to_dict()}])], ignore_index=True)
by_class.to_csv(os.path.join(out_dir, "missed_by_class.csv"), index=False)

# Extra trees (no field tree matched) by the method's own diameter class
extra = master[~master.in_field]
all_lo = range(0, int(max(size_class(master[[f"{m}_dbh_cm" for m in METHODS]].max().max()), 8)) + 2, 2)
rows = []
for lo in all_lo:
    row = {"class": class_label(lo)}
    for m in METHODS:
        d = extra[extra[f"{m}_found"]][f"{m}_dbh_cm"]
        row[m] = int(((size_class(d) == lo)).sum())
    rows.append(row)
extras_by_class = pd.DataFrame(rows)
extras_by_class = extras_by_class[extras_by_class[list(METHODS)].sum(axis=1) > 0].reset_index(drop=True)
extras_by_class.loc[len(extras_by_class)] = {"class": "all", **{m: int(extras_by_class[m].sum()) for m in METHODS}}
below = extras_by_class[extras_by_class["class"].isin([class_label(0), class_label(2)])].drop(columns="class").sum()
extras_by_class.loc[len(extras_by_class)] = {"class": "of which 4 in and over", **(extras_by_class.iloc[-1, 1:] - below).to_dict()}
extras_by_class.to_csv(os.path.join(out_dir, "extras_by_class.csv"), index=False)

# Unique extra trees by class (median diameter of the methods that found it) and which kinds of method found each. The three
# hybrids and the two TreeLS variants share their stems, so they count as one kind each.
KINDS = {"treels": ["treels", "treels_rule"], "arbor": ["arbor", "arbor_rule", "arbor_fit"], "hybrid": ["hybrid", "hybrid_no_rule", "hybrid_labels"]}
extra = extra.copy()
extra["dbh_median_cm"] = extra[[f"{m}_dbh_cm" for m in METHODS]].median(axis=1)
extra["lo"] = size_class(extra.dbh_median_cm)
for kind, members in KINDS.items():
    extra[f"kind_{kind}"] = extra[[f"{m}_found" for m in members]].any(axis=1)
extra["kinds_found"] = extra[[f"kind_{k}" for k in KINDS]].sum(axis=1)
rows = []
for lo in sorted(extra.lo.unique()):
    sub = extra[extra.lo == lo]
    rows.append({"class": class_label(lo), "unique_extra_trees": len(sub), "treels_only": int((sub.kind_treels & (sub.kinds_found == 1)).sum()),
                 "arbor_only": int((sub.kind_arbor & (sub.kinds_found == 1)).sum()),
                 "hybrid_only": int((sub.kind_hybrid & (sub.kinds_found == 1)).sum()),
                 "arbor_and_hybrid": int((sub.kind_arbor & sub.kind_hybrid & ~sub.kind_treels).sum()),
                 "treels_and_hybrid": int((sub.kind_treels & sub.kind_hybrid & ~sub.kind_arbor).sum()),
                 "treels_and_arbor": int((sub.kind_treels & sub.kind_arbor & ~sub.kind_hybrid).sum()),
                 "all_three": int((sub.kinds_found == 3).sum())})
shared = pd.DataFrame(rows)
shared.loc[len(shared)] = {"class": "all", **shared.drop(columns="class").sum().to_dict()}
shared.to_csv(os.path.join(out_dir, "extras_shared_by_class.csv"), index=False)
master = master.merge(extra[["tree_id", "kinds_found"]], on="tree_id", how="left")

# One row per method
rows = []
for m in METHODS:
    f = field[field[f"{m}_found"]]
    err = f[f"{m}_dbh_cm"] - f.field_dbh_cm
    n_extra = int(extra[f"{m}_found"].sum())
    rows.append(dict(method=m, field_trees=len(field), found=len(f), missed=len(field) - len(f), recall=len(f) / len(field),
                     extra_trees=n_extra, extra_4in_and_over=int((extra[f"{m}_dbh_cm"] >= 4 * CM_PER_IN).sum()),
                     precision=len(f) / (len(f) + n_extra), dbh_bias_cm=err.mean(), dbh_mae_cm=err.abs().mean(),
                     dbh_median_abs_err_cm=err.abs().median(), over_10cm_error=int((err.abs() > 10).sum())))
summary = pd.DataFrame(rows)
summary.round(3).to_csv(os.path.join(out_dir, "summary.csv"), index=False)

pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 50)
print(summary.round(3).to_string(index=False))
print(by_class.to_string(index=False))
print(extras_by_class.to_string(index=False))
print(shared.to_string(index=False))

# One workbook with every table, for reading and filtering
notes = pd.DataFrame({"sheet": ["summary", "matched_trees", "treels, treels_rule, arbor, hybrid, ...", "missed_trees", "missed_by_class",
                                "extras_by_class", "extras_shared"],
                      "contents": [
                          "One row per method: field trees found and missed, extra trees, diameter error",
                          "One row per field tree (F) or extra tree (E): the field values and each method's diameter, height and arc",
                          "Every tree a method reported inside the plot, with the field tree it matched (status matched or extra)",
                          "Field trees each method missed, by diameter",
                          "Field trees found and missed per 2-inch class",
                          "Trees a method reported that match no field tree, per 2-inch class of the method's own diameter",
                          "Unique extra trees per 2-inch class (median diameter), by which kinds of method found each"]})
with pd.ExcelWriter(os.path.join(out_dir, "tree_lists.xlsx")) as xl:
    notes.to_excel(xl, "read me", index=False)
    summary.round(3).to_excel(xl, "summary", index=False)
    master[public].round(3).to_excel(xl, "matched_trees", index=False)
    for m in METHODS:
        pd.read_csv(os.path.join(out_dir, f"tree_list_{m}.csv")).to_excel(xl, m, index=False)
    missed.sort_values(["method", "field_dbh_cm"], ascending=[True, False]).to_excel(xl, "missed_trees", index=False)
    by_class.to_excel(xl, "missed_by_class", index=False)
    extras_by_class.to_excel(xl, "extras_by_class", index=False)
    shared.to_excel(xl, "extras_shared", index=False)
    for ws in xl.book.worksheets:
        ws.freeze_panes = "A2"
        for col in ws.columns:
            ws.column_dimensions[col[0].column_letter].width = min(40, max(10, len(str(col[0].value)) + 2))
