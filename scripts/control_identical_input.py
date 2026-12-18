"""Control 1: identical input, and the true noise floor.

Three questions, in order of how much they would invalidate downstream results.

A. DETERMINISM. Scoring the same context twice must give bitwise identical
   log-probs. `unconditional_probs` has no sampled decoding order and we set
   backbone_noise=0, so any difference means stochasticity we have not accounted
   for, and every Delta-rho would be partly noise.

B. SANITY. Wild-type recovery should land near 40-50% for a single chain. A
   value near chance (5%) means the alphabet, indexing or coordinates are wrong.
   This catches a whole class of silent error before any correlation is computed.

C. RECEPTIVE FIELD -- the interesting one. ANSWERED, see below.
   `knn.indirect_only_positions` returns residues with zero foreign residues in
   their own k-NN graph. An earlier version of this project claimed their input
   was "provably identical" across contexts, making them a geometric noise
   floor. This script was written to test that claim, and refuted it:

       TMV 6SAE, ProteinMPNN v_48_020, k = 1
       53 residues with n_foreign = 0 moved by up to 0.584 nats,
       against a 4.685 nat maximum over all residues.

   The k-NN graph is only the first hop; three encoder layers give a receptive
   field of roughly three hops, so foreign context reaches residues that never
   touch a foreign neighbour directly. Assembly context has a direct channel
   and an indirect one, and these residues isolate the indirect one.

   The noise floor comes from (A) instead, where it is exactly zero.
   Re-run this script whenever the scorer changes: it is the regression test
   for all three properties.

Run:  PYTHONPATH=src python scripts/control_identical_input.py
"""

from __future__ import annotations

import warnings

import numpy as np

warnings.filterwarnings("ignore")

from asmctx.scoring import ProteinMPNNScorer, wt_recovery  # noqa: E402
from asmctx.structure import (  # noqa: E402
    PROTEINMPNN_K,
    displacement,
    load_assembly,
    neighbourhood,
    subunit,
)

CIF = "data/structures/6sae.cif"
REPO = "/root/ProteinMPNN"


def main() -> None:
    asm = load_assembly(CIF)
    target = next(c for c in asm.chain_ids if c.endswith("_20"))
    sub = subunit(asm, target)
    scorer = ProteinMPNNScorer(REPO, "v_48_020", mode="unconditional", device="cpu")

    print(f"target {target}, {len(sub.target)} residues\n")

    # ---- A. determinism -------------------------------------------------
    lp1 = scorer.log_probs(sub)
    lp2 = scorer.log_probs(sub)
    same = np.array_equal(lp1.values, lp2.values)
    dmax = float(np.abs(lp1.values - lp2.values).max())
    print(f"A. determinism     : identical={same}  max|delta|={dmax:.3e}")
    if not same:
        print("   !! scores are stochastic -- find the source before proceeding")

    # ---- B. sanity ------------------------------------------------------
    rec = wt_recovery(lp1, sub.target.seq)
    print(f"B. wt recovery     : {rec:.1%}  (expect ~0.40-0.50; ~0.05 = broken)")

    # ---- C. receptive field --------------------------------------------
    print()
    print("C. does context reach residues with zero foreign first-hop neighbours?")
    print()
    hdr = "{:>5s} {:>8s} {:>10s} {:>12s} {:>12s} {:>12s}".format(
        "k", "chains", "n_zero", "max|d| zero", "max|d| all", "mean|d| all")
    print(hdr)
    print("-" * len(hdr))

    for k in [1, 2, 6]:
        ctx = neighbourhood(asm, target, k)
        lp = scorer.log_probs(ctx)
        d = displacement(sub, ctx, k=PROTEINMPNN_K)
        zero = np.flatnonzero(d["n_foreign"] == 0)
        delta = np.abs(lp.values - lp1.values)
        mz = float(delta[zero].max()) if len(zero) else float("nan")
        print("{:5d} {:8d} {:10d} {:12.3e} {:12.3e} {:12.3e}".format(
            k, ctx.n_chains, len(zero), mz, float(delta.max()), float(delta.mean())))

    print()
    print("Interpretation: if 'max|d| zero' is ~1e-7 the first-hop argument holds")
    print("and those residues are a usable geometric noise floor. If it is")
    print("comparable to 'max|d| all', message passing carries context further")
    print("than one hop and the noise floor must come from determinism instead.")


if __name__ == "__main__":
    main()
