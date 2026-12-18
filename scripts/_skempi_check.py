"""Post-hoc checks on the SKEMPI arm: the paired contrast, exact zeros, and
whether the non-interface signal is an artifact of partner contact."""
import json, sys
sys.path.insert(0, "src")
import numpy as np
from asmctx.analysis.stats import cluster_bootstrap_values
from asmctx.structure import fetch, load_assembly, rank_neighbours

rows = json.load(open("results/skempi_arm.json"))
print(f"complexes scored: {len(rows)}")

# exact zeros: scores identical under both contexts
z = [r for r in rows if r["drho_global"] == 0.0]
print(f"\nexact-zero drho_global: {len(z)}  {[r['pdb'] for r in z]}")
for r in z:
    asm = load_assembly(fetch(r["pdb"], "data/structures", fmt="cif"))
    nb = [(c, k) for c, _, k in rank_neighbours(asm, r["target_chain"])]
    touching = sum(1 for _, k in nb if k > 0)
    print(f"  {r['pdb']}: target {r['target_chain']}, "
          f"{len(asm.chain_ids)} chains, {touching} contacting")

# paired contrast, the ProteinGym arm's primary endpoint
v, cl = [], []
for r in rows:
    a, b = r["drho_interface"], r["drho_noninterface"]
    if np.isfinite(a) and np.isfinite(b):
        v.append(a - b); cl.append(r["pdb"])
st = cluster_bootstrap_values(v, cl, n_boot=20000, seed=0)
pos = sum(1 for x in v if x > 0)
print(f"\nPAIRED interface - non-interface, within complex:")
print(f"  n={len(v)}  mean {st['mean']:+.4f}  95% CI "
      f"[{st['ci_low']:+.4f}, {st['ci_high']:+.4f}]  "
      f"excludes zero: {st['ci_low'] > 0 or st['ci_high'] < 0}")
print(f"  interface better in {pos}/{len(v)}")

# how big is the non-interface stratum per complex?
nn = [r["n_noninterface"] for r in rows if np.isfinite(r["drho_noninterface"])]
print(f"\nnon-interface stratum sizes: n={len(nn)} complexes, "
      f"median {int(np.median(nn))} mutations, min {min(nn)}, max {max(nn)}")

# magnitude comparison with the ProteinGym arm
print(f"\nmagnitude vs the fitness arm:")
print(f"  SKEMPI interface   +0.1834")
print(f"  ProteinGym interface +0.0299   ratio {0.1834/0.0299:.1f}x")
