"""Registered analysis of notes/eviction_decoy_skempi_plan.md."""
import json, sys
sys.path.insert(0, "src")
import numpy as np
from asmctx.analysis.stats import cluster_bootstrap_values as cb
rows = [r for r in json.load(open("results/skempi_decoy.json"))
        if np.isfinite(r["drho_interface"]) and np.isfinite(r.get("drho_interface_decoy", np.nan))]
cl = [r["pdb"] for r in rows]
nat = np.array([r["drho_interface"] for r in rows]); dec = np.array([r["drho_interface_decoy"] for r in rows])
out = {"n": len(rows), "min_dist_mean": float(np.mean([r["decoy_min_dist"] for r in rows]))}
for k, v in (("native_vs_subunit", nat), ("decoy_vs_subunit", dec), ("native_minus_decoy", nat - dec)):
    s = cb(v.tolist(), cl, n_boot=20000, seed=0)
    out[k] = {x: s[x] for x in ("mean", "ci_low", "ci_high", "n_clusters")}
    out[k]["n_positive"] = int((v > 0).sum())
    print(f"{k:20s} {s['mean']:+.4f} [{s['ci_low']:+.4f}, {s['ci_high']:+.4f}]  >0 in {int((v>0).sum())}/{len(v)}")
json.dump(out, open("results/skempi_decoy_analysis.json", "w"), indent=2)
