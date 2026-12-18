"""The homomer sequence leak: does complex-conditioned scoring just copy?

In a homomer every neighbouring subunit carries the *identical* residue at the
homologous position. So when a scorer is allowed to see neighbour sequence, a
symmetric copy of the answer is sitting one chain away. Any apparent gain may
be copying rather than structural reasoning.

This is unexplored. Hsu et al. and Shanker et al. evaluated complex-conditioned
inverse folding on heterocomplexes, where no such correspondence exists. People
now use complex-conditioned ProteinMPNN likelihoods on homo-oligomers for
design, so whether the gain is real matters practically.

DESIGN

Three scorings of the same target chain in the same assembly context:

  unconditional        p(s_i | X)            no sequence visible at all
  conditional true     p(s_i | s_-i, X)      real neighbour sequence
  conditional scram    p(s_i | s'_-i, X)     neighbour sequence permuted,
                                             coordinates untouched

Permuting preserves each neighbour's amino-acid composition and every atom
position; it destroys only the positional correspondence. So

    leak = recovery(conditional true) - recovery(conditional scrambled)

isolates the copying. A homomer should leak; a heteromer should not, and the
heteromer arm is the control that makes the homomer number interpretable.

GUARD

Before any of that, `self_leak_guard` checks the thing that would invalidate
everything: that position i cannot see its own residue. ProteinMPNN's
`conditional_probs` forces i to decode last under a strictly lower-triangular
mask, so it should see every residue but its own. We verify that empirically
rather than trust the reading -- mutate only position i in the input sequence
and require the distribution at i to be unchanged. If it moves, the model is
being handed the answer and every number below is an artefact.

Run:  PYTHONPATH=src python scripts/sequence_leak.py
"""

from __future__ import annotations

import dataclasses
import json
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")

from asmctx.scoring import ProteinMPNNScorer  # noqa: E402
from asmctx.scoring.base import ALPHABET  # noqa: E402
from asmctx.structure import fetch, load_assembly, neighbourhood, rank_neighbours, subunit  # noqa: E402
from asmctx.types import ContextStructure  # noqa: E402

MPNN_REPO = "/root/ProteinMPNN"
OUT = Path("results/sequence_leak.json")

# Measured cost: ProteinMPNN's conditional_probs runs one decoder pass per
# target position, so a single decoding order costs ~17 s at k=1 and ~35 s at
# k=2 on CPU. Three orders per scoring and two scrambles gives 9 orders per
# system, ~2.5 min. Recovery averages over ~150 positions so decoding-order
# noise largely cancels; `scrambled_spread` is reported so that can be checked
# rather than assumed.
N_ORDERS = 3
SCRAMBLE_SEEDS = (1, 2)

# (pdb, kind). Homomers carry the positional correspondence; heteromers are the
# control where neighbour sequence cannot encode the answer by symmetry.
# The first six are the original set. The rest were drawn from the curated
# study sets (scripts/_pick_leak_systems.py) with 60 <= L <= 250 and at least
# one contacting neighbour, to lift the exact permutation test off its floor:
# at 3 versus 3 the smallest achievable one-sided p is 1/20 = 0.050, which the
# first run hit exactly, so no stronger evidence was obtainable from it.
SYSTEMS = [
    ("6sae", "homomer"),    # TMV coat protein, the target application
    ("9r5x", "homomer"),    # amidase D3 hexamer
    ("6ezm", "homomer"),    # HIS7 24-mer
    ("1m4h", "homomer"),    # small homodimer
    ("1brs", "heteromer"),  # barnase-barstar
    ("1ay7", "heteromer"),  # RNase Sa - barstar
    ("3hfm", "heteromer"),  # lysozyme - antibody Fv
    ("5kua", "homomer"),
    ("5v6z", "homomer"),
    ("1gri", "homomer"),
    # Heteromers are listed ahead of the remaining homomers on purpose. The
    # run is repeatedly interrupted and resumed, and after the first
    # interruption the set stood at 6 homomers to 3 heteromers. Continuing in
    # the original order would have added six more homomers before any
    # heteromer, worsening the imbalance the permutation test depends on.
    # Balance first, then extend both arms.
    ("8xsf", "heteromer"),
    ("9mxd", "heteromer"),
    ("5ibp", "heteromer"),
    ("7o7f", "heteromer"),
    ("5ceg", "heteromer"),
    ("9fda", "heteromer"),
    ("9r2q", "heteromer"),
    ("7vvb", "heteromer"),
    ("9pn5", "heteromer"),
    ("8qa4", "homomer"),
    ("7b67", "homomer"),
    ("2g3o", "homomer"),
    ("3bdn", "homomer"),
    ("9euu", "homomer"),
    ("8cg3", "homomer"),
    # Prediction 7 (notes/preregistration.md, frozen at commit 442eb6a before
    # this line existed): four high-register systems from the coordinate-only
    # screen, chosen by in_register alone with no knowledge of their leak.
    ("8kf4", "homomer"),
    ("5app", "homomer"),
    ("3a5t", "homomer"),
    ("6x8o", "homomer"),
]


def scramble_neighbours(ctx: ContextStructure, seed: int) -> ContextStructure:
    """Permute neighbour chain sequences; leave coordinates and target alone."""
    rng = np.random.default_rng(seed)
    new = [ctx.chains[0]]
    for ch in ctx.chains[1:]:
        letters = list(ch.seq)
        perm = rng.permutation(len(letters))
        new.append(dataclasses.replace(ch, seq="".join(letters[p] for p in perm)))
    return dataclasses.replace(ctx, chains=tuple(new))


def recovery(lp: np.ndarray, seq: str) -> float:
    idx = {c: i for i, c in enumerate(ALPHABET)}
    ok = [i for i, a in enumerate(seq) if a in idx and np.isfinite(lp[i]).all()]
    if not ok:
        return float("nan")
    pred = lp[ok].argmax(axis=1)
    true = np.array([idx[seq[i]] for i in ok])
    return float((pred == true).mean())


def self_leak_guard(scorer, ctx) -> dict:
    """Verify position i cannot see its own residue. Must pass before results."""
    base = scorer.conditional_log_probs(ctx, n_orders=2, seed=0).values

    tgt = ctx.target
    probe = 0
    for i, a in enumerate(tgt.seq):
        if a in ALPHABET and a != "X":
            probe = i
            break

    alt = "W" if tgt.seq[probe] != "W" else "A"
    mutated = tgt.seq[:probe] + alt + tgt.seq[probe + 1:]
    ctx2 = dataclasses.replace(
        ctx, chains=(dataclasses.replace(tgt, seq=mutated),) + ctx.chains[1:]
    )
    after = scorer.conditional_log_probs(ctx2, n_orders=2, seed=0).values

    d_self = float(np.abs(base[probe] - after[probe]).max())
    others = [i for i in range(len(tgt.seq)) if i != probe]
    d_other = float(np.abs(base[others] - after[others]).max()) if others else 0.0
    return {
        "probe_position": probe,
        "max_change_at_probe": d_self,
        "max_change_elsewhere": d_other,
        "passes": d_self < 1e-6,
    }


def main() -> None:
    scorer = ProteinMPNNScorer(MPNN_REPO, "v_48_020",
                               mode="unconditional", device="cpu")

    # Resume: each system costs minutes and the host reclaims long jobs, so
    # completed systems are reloaded and skipped.
    rows = []
    guard = None
    if OUT.exists():
        try:
            prev = json.loads(OUT.read_text())
            rows = prev.get("rows", [])
            guard = prev.get("guard")
            if rows:
                print(f"resuming: {len(rows)} systems already measured")
        except Exception:
            rows, guard = [], None
    seen = {r["pdb"] for r in rows}

    guard_done = guard is not None
    for pdb, kind in SYSTEMS:
        if pdb in seen:
            print(f"{pdb} ({kind}): cached")
            continue
        try:
            asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
        except Exception as e:
            print(f"{pdb}: load failed ({type(e).__name__})")
            continue

        best, best_n = None, -1
        for cid in asm.chain_ids[:20]:
            n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
            if n > best_n:
                best, best_n = cid, n
        if best is None or best_n < 1:
            print(f"{pdb}: no contacting neighbour")
            continue

        # k=1 deliberately: one neighbour is the cleanest form of the test --
        # a single identical copy in a homomer, a single partner in a
        # heteromer -- and it is the only size at which the full
        # true-versus-scrambled comparison is affordable on CPU.
        ctx = neighbourhood(asm, best, 1)
        sub = subunit(asm, best)
        seq = ctx.target.seq

        if not guard_done:
            g = self_leak_guard(scorer, ctx)
            print("\n=== self-leak guard ===")
            print(f"  probe position         {g['probe_position']}")
            print(f"  max change AT probe    {g['max_change_at_probe']:.3e}"
                  "   (must be ~0)")
            print(f"  max change elsewhere   {g['max_change_elsewhere']:.3e}"
                  "   (should be > 0)")
            print(f"  passes: {g['passes']}")
            if not g["passes"]:
                print("\nGUARD FAILED - the target position sees its own "
                      "residue. Refusing to produce leak numbers.")
                OUT.parent.mkdir(parents=True, exist_ok=True)
                OUT.write_text(json.dumps({"guard": g, "aborted": True},
                                          indent=2))
                return
            print()
            guard_done = True
            guard = g

        # Each system is wrapped and each result written as it is produced: one
        # system costs minutes, and an earlier run lost a completed TMV
        # measurement because a later system died and nothing had been saved.
        try:
            r_uncond_sub = recovery(scorer.log_probs(sub).values, seq)
            r_uncond = recovery(scorer.log_probs(ctx).values, seq)
            r_true = recovery(
                scorer.conditional_log_probs(ctx, n_orders=N_ORDERS).values, seq)

            scr = [recovery(scorer.conditional_log_probs(
                       scramble_neighbours(ctx, s), n_orders=N_ORDERS).values,
                       seq)
                   for s in SCRAMBLE_SEEDS]
        except Exception as e:
            import traceback
            print(f"{pdb}: scoring failed -- {type(e).__name__}: {e}",
                  flush=True)
            traceback.print_exc()
            continue
        r_scram = float(np.mean(scr))

        row = {
            "pdb": pdb, "kind": kind, "chain": best,
            "n_chains": ctx.n_chains, "n_residues": len(seq),
            "rec_uncond_subunit": r_uncond_sub,
            "rec_uncond_context": r_uncond,
            "rec_cond_true": r_true,
            "rec_cond_scrambled": r_scram,
            "scrambled_spread": float(np.std(scr)),
            "leak": r_true - r_scram,
            "cond_gain_over_uncond": r_true - r_uncond,
        }
        rows.append(row)
        print(f"{pdb} ({kind:10s}) chains={ctx.n_chains} L={len(seq):4d}  "
              f"uncond={r_uncond:.3f}  cond_true={r_true:.3f}  "
              f"cond_scram={r_scram:.3f}  LEAK={row['leak']:+.3f}", flush=True)
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps({"guard": guard, "rows": rows}, indent=2))

    if not rows:
        print("nothing scored")
        return

    print("\n=== leak by assembly kind ===")
    for kind in ("homomer", "heteromer"):
        v = [r["leak"] for r in rows if r["kind"] == kind]
        if v:
            print(f"  {kind:10s} n={len(v)}  mean leak {np.mean(v):+.4f}  "
                  f"values {[f'{x:+.3f}' for x in v]}")

    hom = [r["leak"] for r in rows if r["kind"] == "homomer"]
    het = [r["leak"] for r in rows if r["kind"] == "heteromer"]
    if hom and het:
        print(f"\n  homomer minus heteromer: {np.mean(hom) - np.mean(het):+.4f}")
        print("  (positive = homomers gain from neighbour sequence in a way "
              "heteromers do not,\n   i.e. copying across the symmetry)")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({"guard": guard, "rows": rows}, indent=2))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
