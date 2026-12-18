"""Is the homomer/heteromer leak difference confounded by interface size?

Homomers and heteromers were drawn from different curated study sets. If the
homomer systems simply have larger interfaces, more target positions have a
foreign neighbour able to supply an answer, and the difference would follow
from interface size rather than from sequence identity across the symmetry.
"""
import json, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr
from asmctx.structure import fetch, load_assembly, neighbourhood
from asmctx.structure.knn import PROTEINMPNN_K, foreign_intrusion

rows = json.load(open("results/sequence_leak.json"))["rows"]
out = []
for r in rows:
    asm = load_assembly(fetch(r["pdb"], "data/structures", fmt="cif"))
    ctx = neighbourhood(asm, r["chain"], k=1)
    fi = foreign_intrusion(ctx, k=PROTEINMPNN_K)
    n_t = len(ctx.chains[0])
    # fraction of target positions with at least one foreign neighbour, and
    # the mean number of foreign slots among those positions
    touched = float((fi > 0).mean())
    depth = float(fi[fi > 0].mean()) if (fi > 0).any() else 0.0
    out.append(dict(pdb=r["pdb"], kind=r["kind"], leak=r["leak"],
                    L=n_t, touched=touched, depth=depth))
    print(f"{r['pdb']:6s} {r['kind']:10s} leak={r['leak']:+.3f} "
          f"L={n_t:4d} touched={touched:.3f} depth={depth:5.1f}", flush=True)

hom = [o for o in out if o["kind"] == "homomer"]
het = [o for o in out if o["kind"] == "heteromer"]
print("\n--- do the two groups differ in interface size? ---")
for key in ("touched", "depth", "L"):
    a = np.array([o[key] for o in hom]); b = np.array([o[key] for o in het])
    _, p = mannwhitneyu(a, b, alternative="two-sided")
    print(f"{key:8s} homomer median {np.median(a):8.3f}  "
          f"heteromer {np.median(b):8.3f}   two-sided p={p:.3f}")

print("\n--- does leak track interface size, within and across groups? ---")
lk = np.array([o["leak"] for o in out])
for key in ("touched", "depth", "L"):
    rho, p = spearmanr([o[key] for o in out], lk)
    print(f"all  leak vs {key:8s} rho={rho:+.3f} p={p:.3f}")
for grp, nm in ((hom, "homomer"), (het, "heteromer")):
    rho, p = spearmanr([o["touched"] for o in grp], [o["leak"] for o in grp])
    print(f"{nm:9s} leak vs touched  rho={rho:+.3f} p={p:.3f}")

json.dump(out, open("results/leak_confound.json", "w"), indent=2)
print("\nwrote results/leak_confound.json")
