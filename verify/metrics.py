"""Metrics: predicted vs measured deltas. Usage: metrics.py tag gene1,gene2,..."""
import sys, numpy as np, pandas as pd

tag, genes = sys.argv[1], sys.argv[2].split(",")
base = "/home/hatch/workspace/orbitcell-verify/deep/"
meas = pd.read_csv(base + tag + "_deltas.csv", index_col=0)
pred = pd.read_csv(base + tag + "_pred_deltas.csv", index_col=0)
counts = pd.read_csv(base + tag + "_counts.csv", index_col=0).iloc[:, 0]
genes = [g for g in genes if g in meas.columns and g in pred.columns]
shared = meas.index.intersection(pred.index)
M, P = meas.loc[shared, genes], pred.loc[shared, genes]
print(f"{tag}: {len(genes)} perturbations, {len(shared)} shared genes")

def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.std() == 0 or y.std() == 0: return np.nan
    return float(np.corrcoef(x, y)[0, 1])

mean_pred = P.mean(axis=1)
rng = np.random.default_rng(0)
rows = []
for i, g in enumerate(genes):
    m, p = M[g], P[g]
    top100 = m.abs().nlargest(100).index
    top50 = m.abs().nlargest(50).index
    others = [h for h in genes if h != g]
    shuffled = np.median([pearson(m, P[h]) for h in others]) if others else np.nan
    rows.append(dict(
        gene=g, n_cells=int(counts.get(g, 0)),
        meas_l2=float(np.sqrt((m**2).sum())), pred_l2=float(np.sqrt((p**2).sum())),
        meas_maxabs=float(m.abs().max()), pred_maxabs=float(p.abs().max()),
        target_meas_delta=float(m[g]) if g in m.index else np.nan,
        target_pred_delta=float(p[g]) if g in p.index else np.nan,
        r_all=pearson(m, p), r_top100=pearson(m[top100], p[top100]),
        sign_top50=float((np.sign(m[top50]) == np.sign(p[top50])).mean()),
        r_mean_baseline=pearson(m, mean_pred),
        r_other_median=float(shuffled),
    ))
df = pd.DataFrame(rows).sort_values("r_all", ascending=False)
df.to_csv(base + tag + "_metrics.csv", index=False)
pd.set_option("display.width", 250)
print(df.round(3).to_string(index=False))
for col in ["r_all", "r_top100", "sign_top50", "r_mean_baseline", "r_other_median"]:
    print(col, "median", round(df[col].median(), 3), "mean", round(df[col].mean(), 3))
