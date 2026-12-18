"""Screen many homomeric assemblies for in-register stacking.

in_register needs coordinates only, so this is cheap and can cover far more
systems than the leak experiment. Two questions:
  1. how common is the dangerous offset-zero regime?
  2. does it pick out a structurally coherent class, or scattered one-offs?

Nothing here runs a model. The systems flagged high are then candidates for a
PROSPECTIVE leak test: predict catastrophic leak from geometry, then measure.
"""
import sys, json, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np
import pandas as pd
from asmctx.structure import fetch, load_assembly, neighbourhood, rank_neighbours

def in_register(asm, chain_id):
    ctx = neighbourhood(asm, chain_id, 1)
    if len(ctx.chains) < 2:
        return None
    tgt, nb = ctx.chains[0], ctx.chains[1]
    tc, nc = tgt.coords[:, 1, :], nb.coords[:, 1, :]
    d = np.linalg.norm(tc[:, None, :] - nc[None, :, :], axis=-1)
    nearest = np.argmin(d, axis=1)
    mind = d[np.arange(len(tc)), nearest]
    close = mind < 10.0
    if close.sum() < 10:
        return None
    off = nearest - np.arange(len(tc))
    return dict(chain=chain_id, L=len(tc),
                in_register=float((np.abs(off[close]) <= 1).mean()),
                dominant_offset=int(np.bincount(
                    (off[close] - off[close].min())).argmax() + off[close].min()))

sets = pd.read_csv("results/study_sets.csv")
pdbs = sorted({str(p).lower() for p in
               sets[sets.study_set.isin(["primary_homomer", "control_isolated_domain",
                                         "secondary_heteromer", "excluded"])]
               .pdb_id.dropna().unique()})
print(f"screening {len(pdbs)} assemblies (coordinates only, no inference)\n")

out = []
for pdb in pdbs:
    try:
        asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
    except Exception:
        continue
    if len(asm.chain_ids) < 2:
        continue
    best = None
    for c in asm.chain_ids[:8]:
        try:
            r = in_register(asm, c)
        except Exception:
            r = None
        if r and (best is None or r["in_register"] > best["in_register"]):
            best = r
    if best is None:
        continue
    best["pdb"] = pdb
    best["n_chains"] = len(asm.chain_ids)
    out.append(best)
    flag = "  <== HIGH" if best["in_register"] > 0.5 else ""
    print(f"  {pdb}  chains={best['n_chains']:3d} L={best['L']:4d} "
          f"in_register={best['in_register']:.3f} offset={best['dominant_offset']:+4d}{flag}",
          flush=True)

json.dump(out, open("results/register_screen.json", "w"), indent=2)
v = np.array([o["in_register"] for o in out])
print(f"\n=== {len(out)} assemblies screened ===")
print(f"  in_register > 0.5 : {int((v>0.5).sum())}  ({(v>0.5).mean():.1%})")
print(f"  in_register > 0.8 : {int((v>0.8).sum())}  ({(v>0.8).mean():.1%})")
print(f"  median {np.median(v):.3f}   90th pct {np.percentile(v,90):.3f}")
hi = sorted([o for o in out if o["in_register"] > 0.5],
            key=lambda o: -o["in_register"])
print("\nhigh-register assemblies (prospective leak candidates):")
for o in hi:
    print(f"  {o['pdb']}  in_register={o['in_register']:.3f} "
          f"offset={o['dominant_offset']:+d} chains={o['n_chains']} L={o['L']}")
print("wrote results/register_screen.json")
