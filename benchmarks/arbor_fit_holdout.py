"""Holds out half the plots to test the size check on arbor_fit (a circle-fit diameter replaces arbor's allometry diameter unless the
fit is more than a ratio times arbor's diameter).

Needs the tree lists from tree_lists.py run with arbor_fit_dbh.py's check off (max_ratio 0) in <scratch>/fit_r0/out. Over 500 random
50/50 splits of the plots, stratified by site, a ratio is chosen on one half (lowest RMSE of the field-matched diameters, with trees of
4 in or more that match no field tree capped at 3 times arbor's count, floor 6) and scored on the other half, both ways round. The fixed
3 times check, stock arbor and no check are scored on the same held-out halves. Then the same with the two sites swapped.

Usage: python benchmarks/arbor_fit_holdout.py <scratch_dir>
"""
import numpy as np, pandas as pd, sys
S = sys.argv[1]
fit = pd.read_csv(f"{S}/fit_r0/out/tree_list_arbor_fit.csv")
stock = pd.read_csv(f"{S}/fit_r0/out/tree_list_arbor.csv")
k = ["plot", "method_tree_id"]
d = fit.merge(stock[k + ["dbh_cm"]], on=k, suffixes=("_fit", "_stock"))
assert len(d) == len(stock)
d["fitcm"] = np.where(d.direct == False, d.dbh_cm_fit, d.dbh_cm_stock)  # allometry trees: the fit; direct: arbor
RATIOS = [1.5, 2, 3, 4, 6, np.inf]
def final(r):
    ok = d.fitcm <= r * d.dbh_cm_stock
    return np.where((d.direct == False) & ok, d.fitcm, d.dbh_cm_stock)
for r in RATIOS: d[f"f{r}"] = final(r)
d["stock"] = d.dbh_cm_stock
def metrics(sub, col):
    m = sub[sub.status == "matched"]; e = m[col] - m.field_dbh_cm
    x = sub[(sub.status == "extra") & (sub[col] >= 10.16)]
    return np.sqrt((e ** 2).mean()), e.mean(), len(x), len(m)
for r in [1.5, 2, 3, 4, 6, np.inf]:
    a = metrics(d, f"f{r}")
    print(f"all plots ratio {r}: rmse {a[0]:.2f} bias {a[1]:+.2f} extras4in {a[2]} matched {a[3]}")
print("stock", [round(v, 2) for v in metrics(d, "stock")[:3]])
plots = d.groupby("plot").site.first()
rng = np.random.default_rng(1)
def pick(sub, cap):
    stock_ex = metrics(sub, "stock")[2]
    best = None
    for r in RATIOS:
        m = metrics(sub, f"f{r}")
        if m[2] <= max(cap * stock_ex, 6) and (best is None or m[0] < best[1]): best = (r, m[0])
    return best[0]
rows = []
for it in range(500):
    tr = []
    for site, g in plots.groupby(plots):
        idx = g.index.to_numpy(); rng.shuffle(idx); tr += list(idx[: len(idx) // 2])
    train = d[d["plot"].isin(tr)]; test = d[~d["plot"].isin(tr)]
    for half, a, b in (("A", train, test), ("B", test, train)):
        r = pick(a, 3)
        t3, ts, tn = metrics(b, "f3"), metrics(b, "stock"), metrics(b, "fin" if False else "f3")
        rows.append(dict(it=it, half=half, chosen=r, rmse_stock=ts[0], rmse_3=t3[0], rmse_chosen=metrics(b, f"f{r}")[0],
                         ex_stock=ts[2], ex_3=t3[2], ex_chosen=metrics(b, f"f{r}")[2], bias_stock=ts[1], bias_3=t3[1],
                         rmse_none=metrics(b, f"f{np.inf}")[0], ex_none=metrics(b, f"f{np.inf}")[2]))
R = pd.DataFrame(rows)
print("\nrepeated 50/50 splits (500 x 2 held-out halves)")
print("threshold chosen on train (rmse minimised, extras4in capped at 3x stock, floor 6):")
print(R.chosen.value_counts(normalize=True).round(2).to_dict())
for c, n in [("rmse_stock", "stock"), ("rmse_3", "fixed 3x"), ("rmse_chosen", "chosen"), ("rmse_none", "no check")]:
    print(f"held-out RMSE {n}: median {R[c].median():.2f}  5-95% {R[c].quantile(.05):.2f}-{R[c].quantile(.95):.2f}")
for c, n in [("ex_stock", "stock"), ("ex_3", "fixed 3x"), ("ex_chosen", "chosen"), ("ex_none", "no check")]:
    print(f"held-out extras>=4in {n}: median {R[c].median():.0f}  5-95% {R[c].quantile(.05):.0f}-{R[c].quantile(.95):.0f}")
print("3x beats stock RMSE in %.0f%% of halves; chosen beats stock in %.0f%%; 3x better than no-check on extras in %.0f%%" % (
    100 * (R.rmse_3 < R.rmse_stock).mean(), 100 * (R.rmse_chosen < R.rmse_stock).mean(), 100 * (R.ex_3 < R.ex_none).mean()))
print("\nsite swap")
for trs, tes in (("GAFSQ", "SCSRF"), ("SCSRF", "GAFSQ")):
    a, b = d[d.site == trs], d[d.site == tes]
    r = pick(a, 3)
    print(f"train {trs} -> chosen {r}; test {tes}: stock rmse {metrics(b,'stock')[0]:.2f} ex {metrics(b,'stock')[2]} | 3x rmse {metrics(b,'f3')[0]:.2f} ex {metrics(b,'f3')[2]} | chosen rmse {metrics(b,f'f{r}')[0]:.2f} ex {metrics(b,f'f{r}')[2]}")
