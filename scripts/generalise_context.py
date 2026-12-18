"""Does the non-monotone context response generalise beyond TMV?

TMV gave a sharp result -- recovery peaks at k=2 and declines, with benefit
tracking contact density per residue added -- but TMV is one system, and the
six chains tested were symmetry copies of each other. Effective n = 1.

This script tests the same prediction on structurally diverse homomers pulled
from the PDB by point-group symmetry, so the sample is not hand-picked to
agree. The prediction, stated before the run:

    1. Recovery against neighbourhood size is NON-MONOTONE. Adding every
       contacting chain is not optimal.
    2. The gain from adding a neighbour scales with its CONTACT DENSITY --
       contacts made per residue contributed -- and turns negative when that
       density is low.

A monomer is included as a negative control: with no genuine neighbours, any
apparent context effect would indict the pipeline rather than the biology.

Falsification looks like: recovery rising monotonically with k across systems,
or no relationship between contact density and the gain a neighbour delivers.

Run:  PYTHONPATH=src python scripts/generalise_context.py
"""

from __future__ import annotations

import json
import urllib.request
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")

from asmctx.scoring import ProteinMPNNScorer, wt_recovery  # noqa: E402
from asmctx.structure import (  # noqa: E402
    fetch,
    load_assembly,
    neighbourhood,
    rank_neighbours,
    subunit,
)

MPNN_REPO = "/root/ProteinMPNN"
STRUCT_DIR = "data/structures"
OUT = Path("results/generalise_context.json")
KS = [0, 1, 2, 3, 4, 6, 8]
UA = {"User-Agent": "asmctx/0.1"}

# Chosen by symmetry class to span assembly architectures, not by expected
# result. C2/C3/D2 are compact closed oligomers; H is an open helical polymer
# like TMV; C1 is the monomeric control.
TARGETS = [
    ("1m40", "C1  monomer (TEM-1 beta-lactamase) - negative control"),
    ("6sae", "H   helical virus (TMV) - reference system"),
]

RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"


def find_by_symmetry(symbol: str, n: int = 2, max_res: float = 2.5) -> list[str]:
    """Query RCSB for X-ray homomers with the given point-group symmetry."""
    q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "text",
                 "parameters": {"attribute": "rcsb_struct_symmetry.symbol",
                                "operator": "exact_match", "value": symbol}},
                {"type": "terminal", "service": "text",
                 "parameters": {"attribute": "rcsb_entry_info.resolution_combined",
                                "operator": "less", "value": max_res}},
                {"type": "terminal", "service": "text",
                 "parameters": {"attribute":
                                "rcsb_entry_info.polymer_entity_count_protein",
                                "operator": "equals", "value": 1}},
                {"type": "terminal", "service": "text",
                 "parameters": {"attribute":
                                "rcsb_entry_info.deposited_polymer_monomer_count",
                                "operator": "range",
                                "value": {"from": 150, "to": 900}}},
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": n},
                            "results_content_type": ["experimental"]},
    }
    try:
        req = urllib.request.Request(
            RCSB_SEARCH, data=json.dumps(q).encode(),
            headers={**UA, "Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=40) as r:
            data = json.loads(r.read())
        return [h["identifier"].lower() for h in data.get("result_set", [])]
    except Exception as e:
        print(f"  symmetry query {symbol} failed: {e}")
        return []


def analyse(pdb: str, label: str, scorer) -> dict | None:
    try:
        path = fetch(pdb, STRUCT_DIR, fmt="cif")
        asm = load_assembly(path)
    except Exception as e:
        print(f"  {pdb}: load failed ({e})")
        return None

    # Target = the chain with the most contacting neighbours, so the
    # neighbourhood is as complete as the deposited assembly allows.
    best, best_n = None, -1
    for cid in asm.chain_ids[: min(len(asm), 30)]:
        n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
        if n > best_n:
            best, best_n = cid, n
    if best is None:
        return None

    sub = subunit(asm, best)
    seq = sub.target.seq
    if len(seq) < 50:
        print(f"  {pdb}: target chain too short ({len(seq)})")
        return None

    base = wt_recovery(scorer.log_probs(sub), seq)
    ranked = [r for r in rank_neighbours(asm, best) if r[2] > 0]

    rows = []
    prev_rec, prev_res = base, len(seq)
    for k in KS:
        if k > len(ranked):
            break
        ctx = neighbourhood(asm, best, k)
        rec = wt_recovery(scorer.log_probs(ctx), seq)
        added_res = ctx.n_residues - prev_res
        added_contacts = ranked[k - 1][2] if k >= 1 else 0
        rows.append({
            "k": k, "chains": ctx.n_chains, "residues": ctx.n_residues,
            "recovery": rec, "d_recovery": rec - base,
            "step_gain": rec - prev_rec,
            "added_residues": added_res,
            "added_contacts": added_contacts,
            "contact_density": (added_contacts / added_res) if added_res else None,
        })
        prev_rec, prev_res = rec, ctx.n_residues

    print(f"\n  {pdb}  {label}")
    print(f"  {len(asm)} chains in assembly, target {best} ({len(seq)} res), "
          f"{len(ranked)} contacting neighbours")
    print("  {:>3s} {:>7s} {:>9s} {:>10s} {:>10s} {:>9s}".format(
        "k", "chains", "recovery", "d_recov", "step", "dens"))
    for r in rows:
        dens = f"{r['contact_density']:.2f}" if r["contact_density"] else "   -"
        print("  {:3d} {:7d} {:8.1%} {:+10.2%} {:+10.2%} {:>9s}".format(
            r["k"], r["chains"], r["recovery"], r["d_recovery"],
            r["step_gain"], dens))

    if rows:
        peak = max(rows, key=lambda r: r["d_recovery"])
        last = rows[-1]
        monotone = all(
            rows[i]["d_recovery"] <= rows[i + 1]["d_recovery"]
            for i in range(len(rows) - 1)
        )
        print(f"  peak k={peak['k']} ({peak['d_recovery']:+.2%}), "
              f"final k={last['k']} ({last['d_recovery']:+.2%}), "
              f"monotone={monotone}")
        return {"pdb": pdb, "label": label, "target": best, "baseline": base,
                "rows": rows, "peak_k": peak["k"], "monotone": monotone,
                "n_contacting": len(ranked)}
    return None


def main() -> None:
    print("finding diverse homomers by point-group symmetry...")
    targets = list(TARGETS)
    for sym in ["C2", "C3", "D2"]:
        for pdb in find_by_symmetry(sym, n=2):
            targets.append((pdb, f"{sym}  homomer"))
    print(f"testing {len(targets)} systems")

    scorer = ProteinMPNNScorer(
        MPNN_REPO, "v_48_020", mode="unconditional", device="cpu")

    results = []
    for pdb, label in targets:
        r = analyse(pdb, label, scorer)
        if r:
            results.append(r)

    print("\n" + "=" * 66)
    print("SUMMARY")
    print("=" * 66)
    multi = [r for r in results if r["n_contacting"] > 0]
    print(f"systems with neighbours: {len(multi)}")
    print(f"monotone in k:           {sum(r['monotone'] for r in multi)}/{len(multi)}")
    from collections import Counter
    print(f"peak k distribution:     {Counter(r['peak_k'] for r in multi).most_common()}")

    # The quantitative prediction: step gain vs contact density of the chain added.
    pts = [(row["contact_density"], row["step_gain"])
           for r in multi for row in r["rows"]
           if row["contact_density"] is not None]
    if len(pts) >= 4:
        d = np.array([p[0] for p in pts])
        g = np.array([p[1] for p in pts])
        from scipy import stats as st
        rho = st.spearmanr(d, g)
        print(f"\ncontact density vs step gain: n={len(pts)} "
              f"rho={rho.statistic:+.3f} p={rho.pvalue:.4f}")
        print("  (positive rho supports the capacity account)")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(results, indent=2))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
