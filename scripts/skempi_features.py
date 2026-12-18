"""Dump per-mutation features for a learned head on binding ddG.

Motivation: section 3.6 measured recovery rising while drho fell, i.e. the
inverse-folding objective is misaligned with mutation-effect ranking. The fix
is not more context but a different objective. SKEMPI supplies 4956 labelled
ddG values, so we can ask whether a light head over BOTH contexts beats the raw
log-odds, with grouped cross-validation so no complex is ever in train and test
together.

Features per mutation: the full 20-dim amino-acid log-prob vector at that
position under the subunit context and under the complex context, plus the wt
and mut indices. This lets a head learn amino-acid-specific recalibration and a
context-difference term rather than only a scalar.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
import numpy as np

from asmctx.structure import fetch, load_assembly, subunit
from asmctx.structure.context import _build
from asmctx.scoring import ProteinMPNNScorer
from asmctx.scoring.base import ALPHABET
from skempi_arm import load, parse_mut, MIN_MUT

OUT = Path("results/skempi_features.json")


def main() -> None:
    df = load()
    big = df.groupby("pdb").size()
    big = big[big >= MIN_MUT].index.tolist()
    rows = []
    if OUT.exists():
        try:
            rows = json.loads(OUT.read_text())
        except Exception:
            rows = []
    done = {r["pdb"] for r in rows}
    print(f"{len(big)} complexes; {len(done)} cached", flush=True)

    sc = ProteinMPNNScorer("/root/ProteinMPNN", "v_48_020",
                           mode="unconditional", device="cpu")
    for i, pdb in enumerate(big, 1):
        if pdb in done:
            continue
        sub_rows = df[df.pdb == pdb]
        try:
            asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
        except Exception:
            continue
        parsed = [(parse_mut(m), r) for m, r in
                  zip(sub_rows["Mutation(s)_PDB"], sub_rows.itertuples())]
        parsed = [(p, r) for p, r in parsed if p]
        if not parsed:
            continue
        counts: dict[str, int] = {}
        for p, _ in parsed:
            counts[p[1]] = counts.get(p[1], 0) + 1
        target = max(counts, key=lambda c: (counts[c], c))
        if target not in set(asm.chain_ids):
            continue
        use = [(p, r) for p, r in parsed if p[1] == target]
        if len(use) < MIN_MUT:
            continue
        ch = asm.chain(target)
        index = {(a, b): k for k, (a, b) in enumerate(zip(ch.resids, ch.icodes))}
        others = [c for c in asm.chain_ids if c != target]
        if not others:
            continue
        try:
            lp_sub = sc.log_probs(subunit(asm, target))
            lp_cpx = sc.log_probs(_build(asm, target, others, "cpx"))
        except Exception:
            continue
        A = lp_sub.values if hasattr(lp_sub, "values") else lp_sub
        B = lp_cpx.values if hasattr(lp_cpx, "values") else lp_cpx
        A, B = np.asarray(A), np.asarray(B)
        if A.ndim == 3:
            A, B = A[0], B[0]
        n_kept = 0
        for (wt, _c, pos, ic, mt), r in use:
            k = index.get((pos, ic.strip()))
            if k is None or ch.seq[k] != wt or k >= len(A):
                continue
            if wt not in ALPHABET or mt not in ALPHABET:
                continue
            rows.append(dict(pdb=pdb, resid=int(pos), wt=wt, mut=mt,
                             loc=str(r.loc), ddg=float(r.ddg),
                             wt_i=ALPHABET.index(wt), mut_i=ALPHABET.index(mt),
                             lp_sub=[float(x) for x in A[k][:20]],
                             lp_cpx=[float(x) for x in B[k][:20]]))
            n_kept += 1
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(rows))
        print(f"  [{i}/{len(big)}] {pdb} +{n_kept} (total {len(rows)})", flush=True)

    print(f"wrote {OUT}: {len(rows)} mutations")


if __name__ == "__main__":
    main()
