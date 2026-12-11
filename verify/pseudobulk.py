"""Measured pseudobulk deltas: mean log1p(CP10k) per perturbation minus control.
Works for scPerturb h5ad with obs['perturbation']/'target' and raw counts in X.
Chunked over cells in backed mode; only panel genes retained after normalization
(normalization uses full-library row sums)."""
import json, sys, numpy as np, pandas as pd, anndata as ad
from scipy import sparse

def pseudobulk(path, panel_genes, group_col, control_label):
    a = ad.read_h5ad(path, backed="r")
    var = list(a.var_names)
    panel_idx = [var.index(g) for g in panel_genes if g in var]
    panel = [var[i] for i in panel_idx]
    groups = a.obs[group_col].astype(object).fillna('nan').astype(str).values
    if group_col == 'target' and 'perturbation' in a.obs:
        pert = a.obs['perturbation'].astype(object).fillna('nan').astype(str).values
        groups = np.where(pert == 'control', 'control', groups)
    uniq = sorted(set(groups))
    sums = {g: np.zeros(len(panel)) for g in uniq}
    counts = {g: 0 for g in uniq}
    CH = 4000
    for s in range(0, a.shape[0], CH):
        e = min(s + CH, a.shape[0])
        X = a.X[s:e]
        if sparse.issparse(X): X = X.toarray()
        X = np.asarray(X, dtype=np.float64)
        lib = X.sum(1, keepdims=True); lib[lib == 0] = 1
        Xn = np.log1p(X[:, panel_idx] / lib * 1e4)
        codes = pd.Categorical(groups[s:e], categories=uniq).codes
        oh = np.zeros((e-s, len(uniq))); oh[np.arange(e-s), codes] = 1
        agg = oh.T @ Xn
        for i, g in enumerate(uniq):
            sums[g] += agg[i]; counts[g] += int(oh[:, i].sum())
        print(f"  {e}/{a.shape[0]}", flush=True)
    means = pd.DataFrame({g: sums[g] / max(counts[g], 1) for g in uniq}, index=panel)
    deltas = means.sub(means[control_label], axis=0)
    return means, deltas, pd.Series(counts)

if __name__ == "__main__":
    panel = json.load(open("/home/hatch/workspace/orbitcell-verify/deep/panel_genes.json"))
    path, group_col, control, tag = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    means, deltas, counts = pseudobulk(path, panel, group_col, control)
    base = f"/home/hatch/workspace/orbitcell-verify/deep/{tag}"
    means.to_csv(base + "_means.csv"); deltas.to_csv(base + "_deltas.csv"); counts.to_csv(base + "_counts.csv")
    print(counts.to_string())
    print("panel shared", len(means))
