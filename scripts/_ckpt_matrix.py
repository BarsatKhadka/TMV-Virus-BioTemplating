"""Within-architecture agreement across four checkpoints, against the
cross-architecture figure. This is what decides whether the paper's
'distributional, not per-protein' caveat is about architecture or about noise."""
import json, itertools
import numpy as np
from scipy.stats import spearmanr

F = {"v_48_002": "results/skempi_v_48_002.json",
     "v_48_020": "results/skempi_arm.json",
     "v_48_030": "results/skempi_v_48_030.json",
     "soluble_020": "results/skempi_soluble.json"}
D = {k: {r["pdb"]: r for r in json.load(open(v))} for k, v in F.items()}
ids = sorted(set.intersection(*[set(d) for d in D.values()]))
print(f"complexes common to all four checkpoints: {len(ids)}\n")

print("interface drho by checkpoint:")
for k in F:
    a = np.array([D[k][i]["drho_interface"] for i in ids], dtype=float)
    print(f"  {k:12s} mean {np.nanmean(a):+.4f}  median {np.nanmedian(a):+.4f}")
sp = [np.nanmean([D[k][i]["drho_interface"] for i in ids]) for k in F]
print(f"  spread across checkpoints: {max(sp)-min(sp):.4f}")

print("\npairwise per-complex agreement on interface drho (same architecture):")
rhos = []
for x, y in itertools.combinations(F, 2):
    a = np.array([D[x][i]["drho_interface"] for i in ids], dtype=float)
    b = np.array([D[y][i]["drho_interface"] for i in ids], dtype=float)
    m = np.isfinite(a) & np.isfinite(b)
    r = spearmanr(a[m], b[m]).correlation
    s = int(np.sum(np.sign(a[m]) == np.sign(b[m])))
    rhos.append(r)
    print(f"  {x:12s} vs {y:12s} rho={r:+.3f}  sign {s}/{int(m.sum())}")
print(f"\n  within-architecture rho: min {min(rhos):+.3f}, "
      f"median {np.median(rhos):+.3f}, max {max(rhos):+.3f}")
print(f"  cross-architecture rho (MPNN vs ESM-IF1, ProteinGym): +0.393")
print(f"  -> every within-architecture pair exceeds the cross-architecture "
      f"figure: {all(r > 0.393 for r in rhos)}")

print("\nnon-interface, the 8c stratum:")
for k in F:
    a = np.array([D[k][i]["drho_noninterface"] for i in ids], dtype=float)
    print(f"  {k:12s} mean {np.nanmean(a):+.4f}")

print("\ntraining noise vs effect size (vanilla checkpoints only):")
for k, nz in (("v_48_002", 0.02), ("v_48_020", 0.20), ("v_48_030", 0.30)):
    a = np.nanmean([D[k][i]["drho_interface"] for i in ids])
    print(f"  noise {nz:.2f} A -> interface drho {a:+.4f}")
