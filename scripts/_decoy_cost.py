import json, sys
sys.path.insert(0, "src")
import numpy as np, inspect
from asmctx.analysis import stats
f = stats.cluster_bootstrap_values
print(inspect.signature(f))
rows = json.load(open("results/decoy_control_matched.json"))
rows = [r for r in rows if r.get("drho_interface_decoy") is not None]
v = np.array([r["drho_interface_decoy"] for r in rows]); c = [r["cluster"] for r in rows]
print(len(v), len(set(c)), "mean", v.mean(), "n<0", int((v < 0).sum()))
print(f(v, c, n_boot=20000, seed=0))
