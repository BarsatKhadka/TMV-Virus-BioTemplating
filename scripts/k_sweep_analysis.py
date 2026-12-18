"""Frozen test from notes/k_sweep_plan.md: interface delta-rho at k=16 < k=48,
paired interval on (k48 - k16) excluding zero."""
import json
import sys
from pathlib import Path
sys.path.insert(0, "src")
import numpy as np
from asmctx.analysis.stats import cluster_bootstrap_values

D = {}
for k in (16, 24, 32, 48):
    D[k] = {r["pdb"]: r for r in json.load(open(f"results/skempi_k{k}.json"))}
ids = sorted(set.intersection(*[set(d) for d in D.values()]))
print(f"complexes common to all four k: {len(ids)}\n")

out = {"n_complexes": len(ids), "by_k": {}, "paired": {}}
for k in D:
    v = [(D[k][i]["drho_interface"], i) for i in ids
         if D[k][i].get("drho_interface") is not None and np.isfinite(D[k][i]["drho_interface"])]
    st = cluster_bootstrap_values([a for a, _ in v], [b for _, b in v], n_boot=20000, seed=0)
    out["by_k"][k] = {x: st[x] for x in ("mean", "ci_low", "ci_high", "n", "n_clusters")}
    ex = st["ci_low"] > 0 or st["ci_high"] < 0
    print(f"k={k:2d}  interface {st['mean']:+.4f} [{st['ci_low']:+.4f},{st['ci_high']:+.4f}] "
          f"{st['n_clusters']}cl {'RESOLVED' if ex else 'not resolved'}")

print("\npaired differences (k48 minus smaller k), same complexes:")
for k in (16, 24, 32):
    d = []
    for i in ids:
        a, b = D[48][i].get("drho_interface"), D[k][i].get("drho_interface")
        if a is not None and b is not None and np.isfinite(a) and np.isfinite(b):
            d.append((a - b, i))
    st = cluster_bootstrap_values([x for x, _ in d], [c for _, c in d], n_boot=20000, seed=0)
    ex = st["ci_low"] > 0 or st["ci_high"] < 0
    out["paired"][f"48_minus_{k}"] = {x: st[x] for x in ("mean", "ci_low", "ci_high", "n", "n_clusters")}
    print(f"  48-{k:2d}  {st['mean']:+.4f} [{st['ci_low']:+.4f},{st['ci_high']:+.4f}] "
          f"{st['n_improved']}/{st['n']} higher at 48  "
          f"{'EXCLUDES ZERO' if ex else 'includes zero'}")

m = out["paired"]["48_minus_16"]
verdict = "CONFIRMED" if m["ci_low"] > 0 else ("FALSIFIED" if m["mean"] <= 0 else "NOT RESOLVED")
print(f"\nfrozen prediction (k=16 < k=48, paired interval excludes zero): {verdict}")
out["verdict"] = verdict
iv = json.loads(Path("results/intervals.json").read_text())
iv["k_sweep"] = out
Path("results/intervals.json").write_text(json.dumps(iv, indent=2, default=float))
