"""Predict OrbitCell deltas for a list of genes; cache to CSV. Usage: predict.py tag gene1,gene2,..."""
import json, sys, time, numpy as np, pandas as pd
from orbitcell import OrbitCellClient

tag, genes = sys.argv[1], sys.argv[2].split(",")
preset = sys.argv[3] if len(sys.argv) > 3 else "k562"
hours = float(sys.argv[4]) if len(sys.argv) > 4 else 24.0
c = OrbitCellClient()
out, viab = {}, {}
for g in genes:
    time.sleep(2)
    t0 = time.time()
    try:
        p = c.predict(actions=[{"type": "crispri", "target": g}], preset=preset, hours=hours)
        out[g] = pd.Series(np.asarray(p.layers["delta"])[0], index=list(p.var_names))
        viab[g] = float(p.obs["viability"].iloc[0])
        print(g, "ok", round(time.time()-t0, 1), "s viability", round(viab[g], 3), flush=True)
    except Exception as e:
        print(g, "FAILED", str(e)[:300], flush=True)
df = pd.DataFrame(out)
import os
prev = f"/home/hatch/workspace/orbitcell-verify/deep/{tag}_pred_deltas.csv"
if os.path.exists(prev):
    old = pd.read_csv(prev, index_col=0)
    df = pd.concat([old[[c for c in old.columns if c not in df.columns]], df], axis=1)
df.to_csv(f"/home/hatch/workspace/orbitcell-verify/deep/{tag}_pred_deltas.csv")
json.dump(viab, open(f"/home/hatch/workspace/orbitcell-verify/deep/{tag}_viability.json", "w"), indent=1)
print("saved", df.shape)
