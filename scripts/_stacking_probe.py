"""Is near-total sequence leak a property of in-register stacking?

8cg3 and 9euu reached 0.98+ recovery with neighbour sequence visible. Both have
every target position touched by a foreign neighbour and ~24 of 48 slots
foreign. This asks whether that signature is *structurally* predictable without
running the expensive conditional scoring at all.

The register test: for each target position i, find the nearest foreign residue
and ask whether it is the homologous position of a symmetry copy, i.e. whether
the neighbour's residue index equals i. In an in-register stack the answer is
yes almost everywhere; in a twisted helix or a domain-swapped dimer it is not.
"""
import json, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np
from asmctx.structure import fetch, load_assembly, neighbourhood

rows = json.load(open("results/sequence_leak.json"))["rows"]
out = []
for r in rows:
    asm = load_assembly(fetch(r["pdb"], "data/structures", fmt="cif"))
    ctx = neighbourhood(asm, r["chain"], k=1)
    tgt = ctx.chains[0]
    if len(ctx.chains) < 2:
        continue
    nb = ctx.chains[1]
    tc = tgt.coords[:, 1, :]           # CA
    nc = nb.coords[:, 1, :]
    d = np.linalg.norm(tc[:, None, :] - nc[None, :, :], axis=-1)
    nearest = np.argmin(d, axis=1)
    mind = d[np.arange(len(tc)), nearest]
    close = mind < 10.0
    if close.sum() == 0:
        continue
    # in-register share: nearest foreign residue is the same sequence index
    offset = nearest - np.arange(len(tc))
    in_reg = float((np.abs(offset[close]) <= 1).mean())
    # how concentrated the offset is: a rigid stack has one dominant offset
    vals, cnts = np.unique(offset[close], return_counts=True)
    dominant = float(cnts.max() / cnts.sum())
    out.append(dict(pdb=r["pdb"], kind=r["kind"], leak=r["leak"],
                    in_register=in_reg, dominant_offset=float(vals[cnts.argmax()]),
                    offset_concentration=dominant))
    print(f"{r['pdb']:6s} {r['kind']:10s} leak={r['leak']:+.3f} "
          f"in_register={in_reg:.3f} dom_offset={vals[cnts.argmax()]:+4.0f} "
          f"concentration={dominant:.3f}", flush=True)

json.dump(out, open("results/stacking_probe.json", "w"), indent=2)
from scipy.stats import spearmanr
lk = [o["leak"] for o in out]
print("\n--- does structural register predict the leak? ---")
for key in ("in_register", "offset_concentration"):
    rho, p = spearmanr([o[key] for o in out], lk)
    print(f"leak vs {key:22s} rho={rho:+.3f} p={p:.4f}")
hi = [o for o in out if o["in_register"] > 0.5]
print(f"\nsystems with >50% in-register nearest neighbours: "
      f"{[(o['pdb'], round(o['leak'],3)) for o in hi]}")
print("wrote results/stacking_probe.json")
