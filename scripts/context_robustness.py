"""Is the non-monotone context response reproducible, or a single-chain fluke?

`context_response.py` found that native recovery rises with assembly context,
peaks around k = 2, and then falls back -- in both models, with ESM-IF1
dropping below its own single-subunit baseline at k = 6. That is the signature
the capacity account predicts, but it was measured on one target chain. One
chain is an anecdote.

Both models are bitwise deterministic, so there is no run-to-run noise to
average away. The variation that matters is *between target subunits*, and in a
helical assembly it has a specific cause: operators near the ends of the
deposited 40-subunit segment have incomplete neighbourhoods. A chain at
operator 2 has no -16 or -17 axial partner to find.

So we score a band of interior operators that all have complete neighbour sets,
and ask whether the shape holds. The scientific claim is about the *shape* of
the curve, not its height: recovery differs between chains for reasons that have
nothing to do with context.

Run:  PYTHONPATH=src python scripts/context_robustness.py
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")

from asmctx.scoring import ESMIF1Scorer, ProteinMPNNScorer, wt_recovery  # noqa: E402
from asmctx.structure import (  # noqa: E402
    load_assembly,
    neighbourhood,
    rank_neighbours,
    subunit,
)

CIF = "data/structures/6sae.cif"
MPNN_REPO = "/root/ProteinMPNN"
KS = [0, 1, 2, 4, 6]
OUT = Path("results/context_robustness.json")


def opnum(cid: str) -> int:
    return 1 if "_" not in cid else int(cid.split("_")[1])


def complete_targets(asm, want: int = 6) -> list[str]:
    """Interior chains whose full six-neighbour shell is present."""
    out = []
    for cid in asm.chain_ids:
        n_contacting = sum(1 for _, _, n in rank_neighbours(asm, cid) if n > 0)
        if n_contacting >= want:
            out.append(cid)
    return out


def curve(scorer, asm, target: str) -> dict[int, float]:
    sub = subunit(asm, target)
    seq = sub.target.seq
    return {
        k: wt_recovery(scorer.log_probs(neighbourhood(asm, target, k)), seq)
        for k in KS
    }


def summarise(name: str, curves: list[dict[int, float]]) -> dict:
    arr = np.array([[c[k] for k in KS] for c in curves])  # (n_chains, n_k)
    base = arr[:, 0:1]
    delta = arr - base

    print(f"\n{name}  (n = {len(curves)} target chains)")
    print("{:>3s} {:>12s} {:>12s} {:>14s} {:>9s}".format(
        "k", "recovery", "d_recov", "d_recov sd", "n_better"))
    print("-" * 55)
    for j, k in enumerate(KS):
        print("{:3d} {:11.1%} {:+11.2%} {:13.2%} {:8d}".format(
            k, arr[:, j].mean(), delta[:, j].mean(), delta[:, j].std(),
            int((delta[:, j] > 0).sum())))

    peak_k = [KS[int(np.argmax(d))] for d in delta]
    from collections import Counter
    print(f"per-chain peak k: {Counter(peak_k).most_common()}")
    best = KS[int(np.argmax(delta.mean(axis=0)))]
    print(f"mean curve peaks at k = {best}")
    monotone = int(sum(1 for d in delta if list(d) == sorted(d)))
    print(f"monotonically increasing chains: {monotone}/{len(curves)}")

    return {
        "ks": KS,
        "recovery_mean": arr.mean(axis=0).tolist(),
        "delta_mean": delta.mean(axis=0).tolist(),
        "delta_sd": delta.std(axis=0).tolist(),
        "peak_k_counts": dict(Counter(peak_k)),
        "n_monotone": monotone,
        "n_chains": len(curves),
        "per_chain": [{str(k): c[k] for k in KS} for c in curves],
    }


def main() -> None:
    asm = load_assembly(CIF)
    targets = complete_targets(asm)
    print(f"{len(asm)} chains; {len(targets)} have a complete 6-neighbour shell")
    targets = targets[:: max(1, len(targets) // 8)][:8]
    print(f"scoring {len(targets)}: {[opnum(t) for t in targets]}")

    results = {}
    for name, scorer in [
        ("ProteinMPNN v_48_020 (unconditional)",
         ProteinMPNNScorer(MPNN_REPO, "v_48_020", mode="unconditional", device="cpu")),
        ("ESM-IF1", ESMIF1Scorer(device="cpu")),
    ]:
        curves = [curve(scorer, asm, t) for t in targets]
        results[name] = summarise(name, curves)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(
        {"targets": [opnum(t) for t in targets], "models": results}, indent=2))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
