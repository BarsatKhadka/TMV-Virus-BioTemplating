"""TMV neighbourhood topology from 6SAE.

Answers two questions that decide how TMV must be scored:

1. Does the deposited file contain any assembly context at all?
2. Which subunits are a given coat protein's real spatial neighbours, and how do
   they map onto helical lattice steps (lateral vs axial)?

Run:  PYTHONPATH=src python scripts/tmv_topology.py
"""

from __future__ import annotations

import warnings
from collections import Counter

import numpy as np

warnings.filterwarnings("ignore")

from asmctx.structure import (  # noqa: E402
    PROTEINMPNN_K,
    displacement,
    load_assembly,
    load_structure,
    neighbourhood,
    rank_neighbours,
    subunit,
)

CIF = "data/structures/6sae.cif"


def opnum(cid: str) -> int:
    """Operator index from a symmetry-expanded chain label (A, A_2, ... A_40)."""
    return 1 if "_" not in cid else int(cid.split("_")[1])


def main() -> None:
    dep = load_structure(CIF)
    asm = load_assembly(CIF)
    print(f"deposited : {len(dep)} chain(s)  {dep.chain_ids}")
    print(f"assembly  : {len(asm)} chains, lengths={Counter(len(c) for c in asm.chains).most_common(3)}")
    print()

    ids = list(asm.chain_ids)
    centre_op = 20
    target = next(c for c in ids if opnum(c) == centre_op)
    print(f"target {target} (operator {centre_op} of {len(ids)}; central so both sides exist)")
    print()

    ranked = rank_neighbours(asm, target)
    header = "{:10s} {:>4s} {:>9s} {:>10s} {:>9s}".format(
        "chain", "op", "delta_op", "min_CA(A)", "contacts"
    )
    print(header)
    print("-" * len(header))
    for cid, d, n in ranked[:14]:
        print(
            "{:10s} {:4d} {:+9d} {:10.2f} {:9d}".format(
                cid, opnum(cid), opnum(cid) - centre_op, d, n
            )
        )

    contacting = [(cid, d, n) for cid, d, n in ranked if n > 0]
    deltas = sorted(opnum(c) - centre_op for c, _, _ in contacting)
    print()
    print(f"contacting chains: {len(contacting)}")
    print(f"delta_op: {deltas}")

    lateral = [d for d in deltas if abs(d) <= 3]
    axial = [d for d in deltas if abs(d) >= 14]
    print(f"  lateral (|d|<=3)  : {lateral}")
    print(f"  axial   (|d|>=14) : {axial}")
    print()

    # How much structural context does each neighbourhood size actually deliver?
    sub = subunit(asm, target)
    print("{:>4s} {:>8s} {:>10s} {:>12s} {:>14s}".format(
        "k", "chains", "residues", "sees_ctx(%)", "mean_n_foreign"))
    print("-" * 52)
    for k in [0, 1, 2, 4, 6, 8, 12, 16]:
        ctx = neighbourhood(asm, target, k)
        d = displacement(sub, ctx, k=PROTEINMPNN_K)
        ok = d["n_foreign"] >= 0
        pct = 100.0 * float(d["sees_context"][ok].mean()) if ok.any() else 0.0
        mean_f = float(np.maximum(d["n_foreign"][ok], 0).mean()) if ok.any() else 0.0
        print("{:4d} {:8d} {:10d} {:11.1f}% {:14.2f}".format(
            k, ctx.n_chains, ctx.n_residues, pct, mean_f))


if __name__ == "__main__":
    main()
