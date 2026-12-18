"""Frozen ProteinGym replication of the k-sweep (notes/k_sweep_plan.md)."""
import json, sys
from pathlib import Path
sys.path.insert(0, "src")
import numpy as np
from asmctx.analysis.stats import cluster_bootstrap_values

new = {r["DMS_id"]: r for r in json.load(open("results/benchmark_k16.json"))}
old = {r["DMS_id"]: r for r in json.load(open("results/benchmark_combined.json"))}
ids = sorted(set(new) & set(old))
print(f"assays scored at both k: {len(ids)} (k=48 arm has {len(old)}, k=16 run has {len(new)})")
out = {"n_assays": len(ids)}
for lab, f in (("k=16", lambda i: new[i]["drho_interface"]),
               ("k=48", lambda i: old[i]["drho_interface"])):
    v = [(f(i), old[i]["cluster"]) for i in ids if np.isfinite(f(i))]
    st = cluster_bootstrap_values([a for a, _ in v], [b for _, b in v], n_boot=20000, seed=0)
    out[lab] = {x: st[x] for x in ("mean", "ci_low", "ci_high", "n", "n_clusters")}
    print(f"  {lab}  interface {st['mean']:+.4f} [{st['ci_low']:+.4f},{st['ci_high']:+.4f}] {st['n_clusters']}cl")
d = [(old[i]["drho_interface"] - new[i]["drho_interface"], old[i]["cluster"]) for i in ids
     if np.isfinite(old[i]["drho_interface"]) and np.isfinite(new[i]["drho_interface"])]
st = cluster_bootstrap_values([a for a, _ in d], [b for _, b in d], n_boot=20000, seed=0)
out["paired_48_minus_16"] = {x: st[x] for x in ("mean", "ci_low", "ci_high", "n", "n_clusters", "n_improved", "n_worsened")}
ex = st["ci_low"] > 0 or st["ci_high"] < 0
print(f"  paired 48-16  {st['mean']:+.4f} [{st['ci_low']:+.4f},{st['ci_high']:+.4f}]  "
      f"higher at 48 in {st['n_improved']}/{st['n']}")
verdict = ("FALSIFIED" if st["mean"] < 0 else ("CONFIRMED" if ex else "UNDERPOWERED (positive, interval includes zero)"))
print(f"frozen criterion: {verdict}")
out["verdict"] = verdict
iv = json.loads(Path("results/intervals.json").read_text())
iv["k_sweep_proteingym"] = out
Path("results/intervals.json").write_text(json.dumps(iv, indent=2, default=float))
