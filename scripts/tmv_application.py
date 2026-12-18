"""Apply the study's own procedure to TMV coat protein.

Section 4.2 prescribes scoring TMV candidates under isolated subunit, minimal
complex and assembly neighbourhood, and treating disagreement between the
representations as a flag for experimental attention rather than noise. The
paper never ran it. This does.

Two of the study's findings constrain how it must be run:

  * **Unconditional mode only.** TMV is a homomer, and SS3.8 shows that letting a
    model see neighbour sequence in a homomer lets it copy the identical residue
    from the homologous position - a leak worth +0.078 on this very structure.
    Conditional scoring here would inflate the apparent value of context.
  * **No claim that context is RIGHT.** SS3.3 leaves the 6+ stratum unresolved:
    ProteinMPNN gives no benefit there, ESM-IF1 a positive but unresolved
    estimate. So this reports WHERE the representations disagree, which is the
    prescribed flag, and does not assert which one to believe.

Output: per-position context sensitivity, interface class, and whether the
position is relevant to palladium coordination (His/Cys/Asp/Glu/Met, the
residues that ligate Pd(II) in peptide templates).
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, "src")

import numpy as np
from scipy.stats import spearmanr

from asmctx.structure import fetch, load_assembly, neighbourhood, subunit
from asmctx.structure.interface import classify
from asmctx.scoring.base import ALPHABET

PDB = "6sae"
# InterfaceProfile.category is lowercase; the COR/SUP/RIM spelling belongs to
# SKEMPI's own annotation and is a different vocabulary.
IFACE = {"support", "core", "rim"}
# Residues that ligate Pd(II) in peptide and protein templates. His and Cys
# dominate; Asp/Glu and Met are weaker but documented ligands.
# Asp, Cys, Thr and Glu: the residues the Pd-deposition literature names
# (Basnayake Pussepitiyalage et al., ACS Omega, doi 10.1021/acsomega.4c01391).
# An earlier version used H/C/D/E/M, which was looser than the source supports.
PD_LIGANDS = set("DCTE")
AA20 = ALPHABET[:20]


def rank_change(lp_a: np.ndarray, lp_b: np.ndarray, i: int) -> float:
    """Spearman between the 20 residue preferences at one position.

    Low correlation means the two representations disagree about what belongs
    there -- the quantity SS4.2 asks to be treated as a flag.
    """
    a, b = lp_a[i, :20], lp_b[i, :20]
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 5:
        return float("nan")
    return float(spearmanr(a[m], b[m]).correlation)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=["mpnn", "mif"], default="mpnn")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = Path(a.out or f"results/tmv_{a.model}.json")

    path = fetch(PDB, "data/structures", fmt="cif")
    asm = load_assembly(path)
    # Target the chain with the most contacting neighbours, as the benchmark does
    from benchmark_stratified import pick_target
    target, n_nb = pick_target(asm)
    chain = asm.chain(target)
    print(f"TMV {PDB.upper()}: {len(asm.chain_ids)} chains, target {target}, "
          f"{n_nb} contacting neighbours, {len(chain)} residues")

    if a.model == "mif":
        from asmctx.scoring.mif import MIFScorer
        scorer = MIFScorer(device="cpu")
    else:
        from asmctx.scoring import ProteinMPNNScorer
        # unconditional: structure only, so the homomer leak of SS3.8 cannot enter
        scorer = ProteinMPNNScorer("/root/ProteinMPNN", "v_48_020",
                                   mode="unconditional", device="cpu")

    # minimal() is "target plus every contacting chain", which for TMV equals
    # the full neighbourhood; a genuinely intermediate representation is the
    # target plus its single nearest neighbour.
    ctxs = {"subunit": subunit(asm, target),
            "pair": neighbourhood(asm, target, 1),
            "neighbourhood": neighbourhood(asm, target, n_nb)}
    lps = {}
    for name, ctx in ctxs.items():
        lps[name] = scorer.log_probs(ctx).values
        print(f"  scored {name:14s} ({ctx.n_residues} residues in context)")

    cls = classify(path, ctxs["neighbourhood"])
    loc = {int(rid): str(cat) for rid, cat in zip(cls.resids, cls.category)}
    print(f"  interface classes: {cls.summary()}")

    seq = chain.seq
    rows = []
    for i, wt in enumerate(seq):
        resid = int(chain.resids[i]) if hasattr(chain, "resids") else i + 1
        r_sub_nb = rank_change(lps["subunit"], lps["neighbourhood"], i)
        r_sub_min = rank_change(lps["subunit"], lps["pair"], i)
        best = {k: AA20[int(np.nanargmax(v[i, :20]))] for k, v in lps.items()}
        rows.append({
            "resid": resid, "wt": wt, "loc": loc.get(resid),
            "interface": loc.get(resid) in IFACE,
            "rho_subunit_vs_neighbourhood": r_sub_nb,
            "rho_subunit_vs_pair": r_sub_min,
            "best_subunit": best["subunit"],
            "best_pair": best["pair"],
            "best_neighbourhood": best["neighbourhood"],
            "representations_agree_on_best":
                len(set(best.values())) == 1,
            "pd_relevant_wt": wt in PD_LIGANDS,
            "pd_relevant_any_best": bool(set(best.values()) & PD_LIGANDS),
        })

    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=2, default=float))

    rr = [r for r in rows if np.isfinite(r["rho_subunit_vs_neighbourhood"])]
    iface = [r for r in rr if r["interface"]]
    non = [r for r in rr if not r["interface"]]
    disagree = [r for r in rr if not r["representations_agree_on_best"]]
    print(f"\n=== {len(rr)} positions ===")
    print(f"interface (COR/SUP/RIM): {len(iface)}  "
          f"({len(iface)/max(len(rr),1):.0%} of chain)")
    if iface:
        print(f"  median rank correlation subunit vs assembly, interface:     "
              f"{np.median([r['rho_subunit_vs_neighbourhood'] for r in iface]):+.3f}")
    if non:
        print(f"  median rank correlation subunit vs assembly, non-interface: "
              f"{np.median([r['rho_subunit_vs_neighbourhood'] for r in non]):+.3f}")
    print(f"representations disagree on the best residue at {len(disagree)} "
          f"positions ({len(disagree)/max(len(rr),1):.0%})")
    pd_flag = [r for r in disagree if r["pd_relevant_any_best"]]
    print(f"  of which Pd-ligand relevant: {len(pd_flag)}")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
