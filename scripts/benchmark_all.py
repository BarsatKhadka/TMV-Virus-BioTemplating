"""The benchmark: delta-rho across the curated primary homomer set.

This is the measurement the study exists to make. Everything before it used
native sequence recovery as a stand-in, and the first curated assay
(AMIE_PSEAE, 6170 variants cleanly mapped) showed the stand-in pointing the
wrong way: recovery rose +6.76 % with context while agreement with the assay
fell by 0.049, with every interval excluding zero. Recovery measures agreement
with the wild type; a DMS assay measures a phenotype. They are not the same
quantity and on that system they are anticorrelated.

So no recovery-based result in this project forecasts delta-rho, and this
script replaces rather than confirms them.

Design decisions that matter:

  mapping    Every assay is mapped by alignment and audited. Assays whose
             mapping fails quality thresholds are excluded here with their
             reason recorded, not silently scored on a handful of residues.
  contexts   sub, minimal, and a neighbourhood ladder, with the target chain
             byte-identical across all of them.
  endpoint   Results are broken out by coarse_selection_type, because the
             AMIE result suggests the answer may be endpoint-dependent -- the
             proposal's anticipated Outcome 3.
  stats      Paired within assay; cluster bootstrap across assays, keyed on
             UniProt accession so repeated proteins do not inflate n.

Run:  PYTHONPATH=src python scripts/benchmark_all.py [--limit N] [--model m]
"""

from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

from asmctx.analysis import AssayScores, spearman  # noqa: E402
from asmctx.analysis.stats import cluster_bootstrap_values  # noqa: E402
from asmctx.data import map_assay_to_chain, reference_table, score_variants  # noqa: E402
from asmctx.structure import (  # noqa: E402
    fetch,
    load_assembly,
    neighbourhood,
    rank_neighbours,
    subunit,
)

SETS = Path("results/study_sets.csv")
OUT = Path("results/benchmark.json")
MPNN_REPO = "/root/ProteinMPNN"

MIN_IDENTITY = 0.90
MIN_VARIANT_FRACTION = 0.50
MIN_VARIANTS = 50


def pick_target(asm) -> tuple[str | None, int]:
    best, best_n = None, -1
    for cid in asm.chain_ids[: min(len(asm), 40)]:
        n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
        if n > best_n:
            best, best_n = cid, n
    return best, best_n


def run_assay(row, ref, scorer) -> dict:
    dms_id, pdb = row.DMS_id, row.pdb_id
    rec = {"DMS_id": dms_id, "pdb_id": pdb,
           "endpoint": row.coarse_selection_type,
           "oligomeric_count": row.oligomeric_count,
           "symmetry": row.symmetry}

    meta = ref[ref.DMS_id == dms_id]
    if meta.empty:
        return {**rec, "status": "no_reference_row"}
    meta = meta.iloc[0]

    try:
        asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
    except Exception as e:
        return {**rec, "status": f"load_failed:{type(e).__name__}"}

    target, n_nb = pick_target(asm)
    if target is None:
        return {**rec, "status": "no_target_chain"}
    chain = asm.chain(target)

    try:
        variants, report = map_assay_to_chain(dms_id, meta.target_seq, chain)
    except Exception as e:
        return {**rec, "status": f"map_failed:{type(e).__name__}"}

    frac = report.n_variants_mapped / max(report.n_variants_total, 1)
    rec.update({"target_chain": target, "n_neighbours": n_nb,
                "identity": report.identity, "mapped_fraction": frac,
                "n_variants": report.n_variants_mapped,
                "n_wt_mismatch": report.n_wt_mismatch})

    if report.identity < MIN_IDENTITY:
        return {**rec, "status": f"low_identity({report.identity:.2f})"}
    if frac < MIN_VARIANT_FRACTION:
        return {**rec, "status": f"low_mapped_fraction({frac:.2f})"}
    if report.n_variants_mapped < MIN_VARIANTS:
        return {**rec, "status": f"too_few_variants({report.n_variants_mapped})"}

    ks = sorted({1, 2, max(n_nb, 1)})
    contexts = {"sub": subunit(asm, target)}
    for k in ks:
        if k <= n_nb:
            contexts[f"asm:{k}"] = neighbourhood(asm, target, k)

    scores = {}
    for label, ctx in contexts.items():
        if ctx.n_residues > 7000:
            continue
        try:
            lp = scorer.log_probs(ctx)
        except Exception as e:
            return {**rec, "status": f"score_failed:{type(e).__name__}"}
        s, _ = score_variants(scorer, lp, chain, variants)
        scores[label] = s

    if "sub" not in scores or len(scores) < 2:
        return {**rec, "status": "insufficient_contexts"}

    y = np.array([v.value for v in variants])
    a = AssayScores(assay_id=dms_id, y=y, scores=scores,
                    cluster=str(meta.UniProt_ID))

    rhos = {lab: spearman(s, y) for lab, s in scores.items()}
    drhos = {lab: rhos[lab] - rhos["sub"] for lab in rhos if lab != "sub"}
    full = max(drhos, key=lambda L: int(L.split(":")[1])) if drhos else None

    return {**rec, "status": "ok", "rho": rhos, "drho": drhos,
            "rho_sub": rhos["sub"],
            "drho_full": drhos.get(full), "full_label": full,
            "_assay": a}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--model", choices=["mpnn", "esmif"], default="mpnn")
    args = ap.parse_args()

    sets = pd.read_csv(SETS)
    prim = sets[sets.study_set == "primary_homomer"].copy()
    if args.limit:
        prim = prim.head(args.limit)
    ref = reference_table()
    print(f"primary homomer assays: {len(prim)}  model={args.model}")

    if args.model == "esmif":
        from asmctx.scoring import ESMIF1Scorer
        scorer = ESMIF1Scorer(device="cpu")
    else:
        from asmctx.scoring import ProteinMPNNScorer
        scorer = ProteinMPNNScorer(MPNN_REPO, "v_48_020",
                                   mode="unconditional", device="cpu")

    results, assays = [], []
    for i, (_, row) in enumerate(prim.iterrows(), 1):
        r = run_assay(row, ref, scorer)
        a = r.pop("_assay", None)
        if a is not None:
            assays.append((a, r))
        results.append(r)
        tag = r["status"]
        extra = ""
        if tag == "ok":
            extra = (f"rho_sub={r['rho_sub']:+.3f} "
                     f"drho={r['drho_full']:+.4f} n={r['n_variants']}")
        print(f"  [{i}/{len(prim)}] {r['DMS_id'][:42]:42s} {tag:28s} {extra}",
              flush=True)

    ok = [r for r in results if r["status"] == "ok"]
    print(f"\n=== {len(ok)}/{len(prim)} assays scored ===")
    if not ok:
        return

    d = np.array([r["drho_full"] for r in ok], dtype=float)
    print(f"mean   drho = {np.nanmean(d):+.4f}")
    print(f"median drho = {np.nanmedian(d):+.4f}")
    print(f"improved {int((d > 0).sum())} / worsened {int((d < 0).sum())}")

    clusters = [a.cluster for a, _ in assays]
    vals = [r["drho_full"] for _, r in assays]
    cb = cluster_bootstrap_values(vals, clusters, n_boot=5000)
    print("\ncluster bootstrap, each assay at its largest neighbourhood:")
    print(f"  mean drho {cb['mean']:+.4f}  "
          f"95% CI [{cb['ci_low']:+.4f}, {cb['ci_high']:+.4f}]")
    print(f"  median {cb['median']:+.4f}   clusters={cb['n_clusters']} "
          f"(assays={cb['n']})")
    print(f"  improved {cb['n_improved']}  worsened {cb['n_worsened']}  "
          f"unchanged {cb['n_unchanged']}")
    ci_excludes_zero = (cb['ci_low'] > 0) or (cb['ci_high'] < 0)
    print(f"  CI excludes zero: {ci_excludes_zero}")

    print("\n=== by endpoint ===")
    df = pd.DataFrame([{k: v for k, v in r.items() if k != "_assay"} for r in ok])
    for ep, g in df.groupby("endpoint"):
        print(f"  {ep:20s} n={len(g):2d}  mean drho={g.drho_full.mean():+.4f}  "
              f"improved={int((g.drho_full > 0).sum())}")

    print("\n=== by assembly size ===")
    df["big"] = df.oligomeric_count >= 6
    for big, g in df.groupby("big"):
        lab = ">=6 subunits" if big else "2-5 subunits"
        print(f"  {lab:14s} n={len(g):2d}  mean drho={g.drho_full.mean():+.4f}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    name = OUT if args.model == "mpnn" else OUT.with_name("benchmark_esmif.json")
    name.write_text(json.dumps(results, indent=2, default=str))
    print(f"\nwrote {name}")


if __name__ == "__main__":
    main()
