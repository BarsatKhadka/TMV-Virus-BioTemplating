"""TMV interface classification + does context help where theory says it should?

Combines the interface stratification with the k-NN displacement account.
The capacity story predicts the two should agree: residues that gain foreign
neighbours should be the ones burying surface at an interface.
"""
from __future__ import annotations
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from collections import Counter

from asmctx.structure import load_assembly, subunit, neighbourhood, displacement
from asmctx.structure.interface import classify

CIF = "data/structures/6sae.cif"

asm = load_assembly(CIF)
target = next(c for c in asm.chain_ids if c.endswith("_20"))
sub = subunit(asm, target)

for k in [2, 6]:
    ctx = neighbourhood(asm, target, k)
    prof = classify(CIF, ctx)
    print(f"--- k={k} ({ctx.n_chains} chains) ---")
    print("  categories:", prof.summary())
    print(f"  interface residues: {int(prof.is_interface.sum())}/{len(prof.resids)}"
          f" ({prof.is_interface.mean():.1%})")

    d = displacement(sub, ctx, k=48)
    pos = {int(r): i for i, r in enumerate(ctx.target.resids)}
    idx = np.array([pos[int(r)] for r in prof.resids])
    nf = d["n_foreign"][idx]

    print("  mean n_foreign by category:")
    for cat in ["interior", "surface", "support", "core", "rim"]:
        m = prof.category == cat
        if m.any():
            print(f"    {cat:9s} n={int(m.sum()):3d}  mean n_foreign={nf[m].mean():6.2f}")
    ok = nf >= 0
    if ok.sum() > 2:
        r = np.corrcoef(nf[ok], prof.drasa[ok])[0, 1]
        print(f"  corr(n_foreign, buried rASA) = {r:+.3f}")
    print()
