"""Registered in notes/tmv_robustness_plan.md. usage: tmv_robustness.py DIR_A DIR_B"""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
a = pd.read_csv(f"{sys.argv[1]}/landscape_all_2907.csv").set_index("mutation")
b = pd.read_csv(f"{sys.argv[2]}/landscape_all_2907.csv").set_index("mutation")
common = a.index.intersection(b.index)
a, b = a.loc[common], b.loc[common]
def jac(x, y):
    x, y = set(x[x].index), set(y[y].index); return len(x & y) / max(len(x | y), 1), len(x), len(y), len(x & y)
out = {"n_common": int(len(common)),
       "rho_delta_mean": float(spearmanr(a.delta_mean, b.delta_mean).correlation)}
for m in ("mpnn", "mif"):
    out[f"rho_delta_{m}"] = float(spearmanr(a[f"delta_{m}"], b[f"delta_{m}"]).correlation)
    out[f"rho_s_asm_{m}"] = float(spearmanr(a[f"s_asm_{m}"], b[f"s_asm_{m}"]).correlation)
for k in ("set1", "set2", "set3"):
    j, na, nb, ni = jac(a[k], b[k])
    out[k] = {"jaccard": j, "n_a": na, "n_b": nb, "n_both": ni}
pa, pb = set(a[a.set1].resid), set(b[b.set1].resid)
out["set1_positions_shared"] = len(pa & pb) / max(len(pa | pb), 1)
out["verdict"] = ("STABLE" if out["rho_delta_mean"] >= 0.90 and out["set1"]["jaccard"] >= 0.70
                  else "SENSITIVE (below the frozen thresholds)")
print(json.dumps(out, indent=1))
json.dump(out, open(f"results/tmv_robustness_{sys.argv[3]}.json", "w"), indent=2)
