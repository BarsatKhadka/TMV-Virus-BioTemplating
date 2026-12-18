"""How both models respond to assembly context, on TMV, without any assay data.

Native sequence recovery is the lever here. It needs no experimental
measurements, so it can be run before the ProteinGym join is finished, and it
asks a question the benchmark cannot: does the model *use* the neighbouring
subunits productively, or merely react to them?

    recovery rises with context -> the neighbours carry usable signal
    recovery falls with context -> the neighbours are net harmful, and the
                                   displacement account predicts exactly that

It is a proxy for assay agreement, not a substitute: recovery measures
agreement with the wild type, while a DMS assay measures a phenotype. A model
can recover the native residue better while ranking mutants no better. Treat a
rise as evidence the context is informative, not as evidence the benchmark will
move.

The run is also split by channel, using the decomposition established in
`notes/tmv_topology.md`:

    direct   residues with foreign neighbours inside their own k-NN graph.
             Gains here are paid for: each foreign neighbour evicts an
             own-chain one from a capped graph.
    indirect residues with none. Context reached them by multi-hop message
             passing, costing them no graph slots.

If the capacity account is right, these two groups should not behave alike.

Run:  PYTHONPATH=src python scripts/context_response.py
"""

from __future__ import annotations

import warnings

import numpy as np

warnings.filterwarnings("ignore")

from asmctx.scoring import ESMIF1Scorer, ProteinMPNNScorer, wt_recovery  # noqa: E402
from asmctx.structure import (  # noqa: E402
    displacement,
    load_assembly,
    neighbourhood,
    subunit,
)

CIF = "data/structures/6sae.cif"
MPNN_REPO = "/root/ProteinMPNN"
KS = [0, 1, 2, 4, 6]


def run_model(scorer, asm, target, k_graph: int) -> None:
    sub = subunit(asm, target)
    seq = sub.target.seq
    base = scorer.log_probs(sub)
    base_rec = wt_recovery(base, seq)

    wt_idx = np.array(
        [base.values[i].argmax() for i in range(len(seq))]
    )  # placeholder to keep shapes explicit
    del wt_idx

    hdr = "{:>3s} {:>7s} {:>9s} {:>10s} {:>11s} {:>11s} {:>11s}".format(
        "k", "chains", "recovery", "d_recov", "mean|d|dir", "mean|d|ind", "n_ind"
    )
    print(hdr)
    print("-" * len(hdr))

    for k in KS:
        ctx = neighbourhood(asm, target, k)
        lp = scorer.log_probs(ctx)
        rec = wt_recovery(lp, seq)

        d = displacement(sub, ctx, k=k_graph)
        delta = np.abs(lp.values - base.values).mean(axis=1)
        direct = d["n_foreign"] > 0
        indirect = d["n_foreign"] == 0

        md = float(delta[direct].mean()) if direct.any() else float("nan")
        mi = float(delta[indirect].mean()) if indirect.any() else float("nan")

        print(
            "{:3d} {:7d} {:8.1%} {:+10.2%} {:11.4f} {:11.4f} {:11d}".format(
                k, ctx.n_chains, rec, rec - base_rec, md, mi, int(indirect.sum())
            )
        )


def main() -> None:
    asm = load_assembly(CIF)
    target = next(c for c in asm.chain_ids if c.endswith("_20"))
    print(f"TMV 6SAE, target {target}, {len(asm)} chains in assembly\n")

    print("=" * 70)
    print("ProteinMPNN v_48_020  (unconditional: structure-only, k=48)")
    print("=" * 70)
    run_model(
        ProteinMPNNScorer(MPNN_REPO, "v_48_020", mode="unconditional", device="cpu"),
        asm, target, k_graph=48,
    )

    print()
    print("=" * 70)
    print("ESM-IF1  (coordinate-only encoder, k=30)")
    print("=" * 70)
    run_model(ESMIF1Scorer(device="cpu"), asm, target, k_graph=30)

    print()
    print("recovery  = fraction of positions where argmax == wild type")
    print("d_recov   = change from the single-subunit baseline")
    print("mean|d|   = mean absolute log-prob shift per residue, by channel")


if __name__ == "__main__":
    main()
