"""Non-monotonicity, tested on assemblies that can actually show it.

`generalise_context.py` reported 6/7 systems monotone, but six of those were
C2 dimers and C3 trimers with one or two contacting neighbours. A curve over
two points cannot decline. That experiment could not have refuted the
prediction, so it did not test it.

This one only admits systems where the question is answerable:

    >= 4 contacting neighbours around the target chain

which means large rings, helical filaments and icosahedral capsids. The
prediction under test, unchanged:

    recovery against neighbourhood size is NON-MONOTONE -- adding every
    contacting chain is not optimal, and the decline sets in once
    low-contact-density neighbours start consuming k-NN slots.

Falsification is now meaningful: if recovery rises monotonically to the full
shell in systems with six or eight genuine neighbours, the capacity account is
wrong about the cost side, and only the (already supported) density-gain
relationship survives.

Run:  PYTHONPATH=src python scripts/large_assemblies.py
"""

from __future__ import annotations

import json
import urllib.request
import warnings
from collections import Counter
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
OUT = Path("results/large_assemblies.json")
UA = {"User-Agent": "asmctx/0.1"}
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"

MIN_NEIGHBOURS = 4

# The ten ProteinGym homomer assays with >= 6 subunits, from
# notes/assembly_map.md. These are the only systems in the benchmark that can
# answer the non-monotonicity question, so they are tested directly rather than
# through PDB proxies. TMV is included as the reference the prediction came
# from, and 1m40 as the monomer control.
SEED = [
    ("6sae", "H   TMV 2130-mer (reference)"),
    ("1m40", "C1  monomer (control)"),
    ("6e9d", "I   AAV2 capsid 60-mer [CAPSD_AAV2S_Sinai_2021]"),
    ("5kua", "H   pilin filament 26-mer [A0A1I9GEU1_NEIME_Kennouche_2019]"),
    ("6ezm", "O   HIS7 24-mer [HIS7_YEAST_Pokusaeva_2019]"),
    ("9euu", "C2  a-synuclein fibril 18-mer [SYUA_HUMAN_Newberry_2020]"),
    ("8kf4", "H   amyloid-beta 6-mer [A4_HUMAN_Seuma_2022]"),
    ("9r5x", "D3  amidase 6-mer [AMIE_PSEAE_Wrenbeck_2017]"),
    ("1xxa", "D3  ArgR 6-mer [ARGR_ECOLI_Tsuboyama_2023]"),
    ("2cge", "D3  Hsp90 6-mer [HSP82_YEAST x3 assays]"),
]
SEARCH_EXTRA = False  # the benchmark systems are the point; no PDB trawling


def search(symbol: str, n: int, max_monomers: int = 12000) -> list[str]:
    q = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_struct_symmetry.symbol",
                "operator": "exact_match", "value": symbol}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.polymer_entity_count_protein",
                "operator": "equals", "value": 1}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.deposited_polymer_monomer_count",
                "operator": "range",
                "value": {"from": 800, "to": max_monomers}}},
        ]},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": n},
                            "results_content_type": ["experimental"]},
    }
    try:
        req = urllib.request.Request(
            RCSB_SEARCH, data=json.dumps(q).encode(),
            headers={**UA, "Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=45) as r:
            return [h["identifier"].lower()
                    for h in json.loads(r.read()).get("result_set", [])]
    except Exception as e:
        print(f"  search {symbol}: {e}")
        return []


def analyse(pdb: str, label: str, scorer) -> dict | None:
    try:
        path = fetch(pdb, STRUCT_DIR, fmt="cif")
        asm = load_assembly(path)
    except Exception as e:
        print(f"  {pdb}: load failed ({type(e).__name__})")
        return None

    if len(asm) < 2:
        return None

    # Pick the most-buried chain: the one with the most contacting neighbours.
    probe = asm.chain_ids[: min(len(asm), 40)]
    best, best_n, ranked = None, -1, []
    for cid in probe:
        rk = [r for r in rank_neighbours(asm, cid) if r[2] > 0]
        if len(rk) > best_n:
            best, best_n, ranked = cid, len(rk), rk
    if best is None or best_n < MIN_NEIGHBOURS:
        print(f"  {pdb}: only {best_n} contacting neighbours, skipped")
        return None

    sub = subunit(asm, best)
    seq = sub.target.seq
    if not (50 <= len(seq) <= 700):
        print(f"  {pdb}: chain length {len(seq)} out of range, skipped")
        return None

    ks = list(range(0, min(best_n, 8) + 1))
    base = wt_recovery(scorer.log_probs(sub), seq)

    rows, prev_rec, prev_res = [], base, len(seq)
    for k in ks:
        ctx = neighbourhood(asm, best, k)
        if ctx.n_residues > 6000:  # keep CPU passes bounded
            break
        rec = wt_recovery(scorer.log_probs(ctx), seq)
        added = ctx.n_residues - prev_res
        contacts = ranked[k - 1][2] if k >= 1 else 0
        rows.append({
            "k": k, "chains": ctx.n_chains, "residues": ctx.n_residues,
            "recovery": rec, "d_recovery": rec - base,
            "step_gain": rec - prev_rec,
            "added_residues": added, "added_contacts": contacts,
            "contact_density": (contacts / added) if added else None,
        })
        prev_rec, prev_res = rec, ctx.n_residues

    if len(rows) < 4:
        return None

    d = [r["d_recovery"] for r in rows]
    peak = int(np.argmax(d))
    monotone = all(d[i] <= d[i + 1] + 1e-12 for i in range(len(d) - 1))
    decline = d[peak] - d[-1]

    print(f"\n  {pdb}  {label}")
    print(f"  {len(asm)} chains, target {best} ({len(seq)} res), "
          f"{best_n} contacting neighbours")
    print("  {:>3s} {:>7s} {:>8s} {:>9s} {:>9s} {:>7s}".format(
        "k", "chains", "recov", "d_recov", "step", "dens"))
    for r in rows:
        dn = f"{r['contact_density']:.2f}" if r["contact_density"] else "    -"
        print("  {:3d} {:7d} {:7.1%} {:+9.2%} {:+9.2%} {:>7s}".format(
            r["k"], r["chains"], r["recovery"], r["d_recovery"],
            r["step_gain"], dn))
    print(f"  peak k={rows[peak]['k']} ({d[peak]:+.2%}), final ({d[-1]:+.2%}), "
          f"decline={decline:+.2%}, monotone={monotone}")

    return {"pdb": pdb, "label": label, "target": best, "n_neighbours": best_n,
            "baseline": base, "rows": rows, "peak_k": rows[peak]["k"],
            "monotone": monotone, "decline_from_peak": decline}


def main() -> None:
    print(f"testing assemblies with >= {MIN_NEIGHBOURS} contacting neighbours")
    targets = list(SEED)
    if SEARCH_EXTRA:
        for sym, n in [("H", 3), ("I", 2), ("C6", 2), ("D4", 2)]:
            for p in search(sym, n):
                targets.append((p, f"{sym:3s} large homomer"))
    print(f"candidates: {len(targets)}")

    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=["mpnn", "esmif"], default="mpnn")
    args = ap.parse_args()

    global OUT
    if args.model == "esmif":
        from asmctx.scoring import ESMIF1Scorer

        scorer = ESMIF1Scorer(device="cpu")
        OUT = Path("results/large_assemblies_esmif.json")
    else:
        scorer = ProteinMPNNScorer(
            MPNN_REPO, "v_48_020", mode="unconditional", device="cpu")
    print(f"model: {args.model}  ->  {OUT}")

    results = []
    for pdb, label in targets:
        r = analyse(pdb, label, scorer)
        if r:
            results.append(r)

    print("\n" + "=" * 66)
    print(f"SUMMARY  ({len(results)} systems with >= {MIN_NEIGHBOURS} neighbours)")
    print("=" * 66)
    if not results:
        print("no qualifying systems -- the question remains untested")
        return

    mono = sum(r["monotone"] for r in results)
    print(f"monotone:     {mono}/{len(results)}")
    print(f"NON-monotone: {len(results)-mono}/{len(results)}")
    print(f"peak k:       {Counter(r['peak_k'] for r in results).most_common()}")
    declines = [r["decline_from_peak"] for r in results]
    print(f"decline from peak: median {np.median(declines):+.2%}, "
          f"max {max(declines):+.2%}")
    print(f"systems where the FULL shell beats every smaller one: {mono}")

    pts = [(row["contact_density"], row["step_gain"])
           for r in results for row in r["rows"]
           if row["contact_density"] is not None]
    if len(pts) >= 4:
        from scipy import stats as st
        rho = st.spearmanr([p[0] for p in pts], [p[1] for p in pts])
        print(f"\ncontact density vs step gain: n={len(pts)} "
              f"rho={rho.statistic:+.3f} p={rho.pvalue:.4g}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(results, indent=2))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
