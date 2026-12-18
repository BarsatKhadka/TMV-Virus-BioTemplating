"""The primary endpoint: delta-rho within interface strata.

The global benchmark returned mean delta-rho = +0.0041, CI [-0.0044, +0.0135].
A null. But that is exactly the number dilution predicts, and the dilution
argument was made in advance (`analysis/stats.py`, with a passing test that
simulates a real interface effect vanishing globally and reappearing within a
stratum). So the global null does not settle the question -- it is the setup
for this script.

If context helps only where there IS an interface, then on an assay where a
fifth of mutated positions touch one, four fifths of the ranks cannot move and
the global statistic is diluted toward zero whatever the truth.

Two outcomes, both informative:

  interface strata show an effect the global number hides
      -> assembly context is real but position-specific, and the global
         benchmark was measuring the wrong thing. This is the result the
         stratification was designed to find.

  interface strata show nothing either
      -> the null is genuine, not an artefact of dilution, and that is a much
         stronger negative than the global number alone could support.

The second outcome is the one that makes the null publishable, so this script
is worth running carefully whichever way it comes out.

Run:  PYTHONPATH=src python scripts/benchmark_stratified.py [--limit N]
"""

from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

from asmctx.analysis import AssayScores, spearman, stratified_drho  # noqa: E402
from asmctx.analysis.stats import cluster_bootstrap_values  # noqa: E402
from asmctx.data import map_assay_to_chain, reference_table, score_variants  # noqa: E402
from asmctx.structure import (  # noqa: E402
    fetch,
    load_assembly,
    neighbourhood,
    rank_neighbours,
    subunit,
)
from asmctx.structure.interface import classify  # noqa: E402

SETS = Path("results/study_sets.csv")
OUT = Path("results/benchmark_stratified.json")
MPNN_REPO = "/root/ProteinMPNN"
INTERFACE = ("support", "core", "rim")
MIN_IDENTITY = 0.90
MIN_FRACTION = 0.50


def pick_target(asm):
    best, best_n = None, -1
    for cid in asm.chain_ids[: min(len(asm), 40)]:
        n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
        if n > best_n:
            best, best_n = cid, n
    return best, best_n


def run(row, ref, scorer) -> dict | None:
    dms_id, pdb = row.DMS_id, row.pdb_id
    meta = ref[ref.DMS_id == dms_id]
    if meta.empty:
        return {"_skip": "not in ProteinGym reference table (assay data absent)"}
    meta = meta.iloc[0]

    try:
        path = fetch(pdb, "data/structures", fmt="cif")
        asm = load_assembly(path)
    except Exception as e:
        return {"_skip": f"structure fetch/parse failed: {type(e).__name__}"}

    target, n_nb = pick_target(asm)
    if target is None or n_nb < 1:
        return {"_skip": "no contacting neighbour chain"}
    chain = asm.chain(target)

    try:
        variants, rep = map_assay_to_chain(dms_id, meta.target_seq, chain)
    except Exception as e:
        return {"_skip": f"assay->chain mapping failed: {type(e).__name__}"}
    frac = rep.n_variants_mapped / max(rep.n_variants_total, 1)
    if rep.identity < MIN_IDENTITY or frac < MIN_FRACTION or len(variants) < 50:
        return {"_skip": f"curation: identity={rep.identity:.3f} "
                          f"frac={frac:.3f} n={len(variants)}"}

    sub = subunit(asm, target)
    ctx = neighbourhood(asm, target, n_nb)
    if ctx.n_residues > 7000:
        ctx = neighbourhood(asm, target, min(n_nb, 4))
    try:
        prof = classify(str(path), ctx)
    except Exception:
        return None

    cat_by_resid = {int(r): c for r, c in zip(prof.resids, prof.category)}

    # A variant's stratum is the most interface-like class among its positions:
    # if any substitution touches an interface, context can act on that variant.
    rank = {"core": 0, "support": 1, "rim": 2, "interior": 3, "surface": 4}
    strata = []
    for v in variants:
        cats = [cat_by_resid.get(m.resid, "unknown") for m in v.mutations]
        known = [c for c in cats if c in rank]
        strata.append(min(known, key=lambda c: rank[c]) if known else "unknown")
    strata = np.array(strata, dtype=object).astype(str)

    scores = {}
    for lab, c in (("sub", sub), ("asm", ctx)):
        lp = scorer.log_probs(c)
        s, _ = score_variants(scorer, lp, chain, variants)
        scores[lab] = s

    y = np.array([v.value for v in variants])
    a = AssayScores(assay_id=dms_id, y=y, scores=scores, strata=strata,
                    cluster=str(meta.UniProt_ID))

    iface = np.isin(strata, INTERFACE)
    strat = stratified_drho(a, "asm", min_n=30)

    iface_mask = iface & np.isfinite(scores["sub"]) & np.isfinite(scores["asm"])
    d_iface = (
        spearman(scores["asm"][iface_mask], y[iface_mask])
        - spearman(scores["sub"][iface_mask], y[iface_mask])
        if iface_mask.sum() >= 30 else float("nan")
    )
    non_mask = (~iface) & np.isfinite(scores["sub"]) & np.isfinite(scores["asm"])
    d_non = (
        spearman(scores["asm"][non_mask], y[non_mask])
        - spearman(scores["sub"][non_mask], y[non_mask])
        if non_mask.sum() >= 30 else float("nan")
    )

    return {
        "DMS_id": dms_id, "pdb_id": pdb, "endpoint": row.coarse_selection_type,
        "cluster": str(meta.UniProt_ID),
        "n_variants": len(variants),
        "interface_fraction": float(iface.mean()),
        "drho_global": spearman(scores["asm"], y) - spearman(scores["sub"], y),
        "drho_interface": d_iface,
        "drho_noninterface": d_non,
        "n_interface": int(iface.sum()),
        "strata": {k: {kk: (None if isinstance(vv, float) and np.isnan(vv) else vv)
                       for kk, vv in val.items()}
                   for k, val in strat.items()},
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--model", choices=["mpnn", "esmif"], default="mpnn")
    ap.add_argument("--sets", default="primary_homomer",
                    help="comma-separated study_set values to include")
    ap.add_argument("--out", default=None)
    ap.add_argument("--k", type=int, default=None,
                    help="override ProteinMPNN's neighbour budget "
                         "(notes/k_sweep_plan.md)")
    ap.add_argument("--manifest", default=None,
                    help="CSV of DMS_id to restrict to; overrides --sets. "
                         "Used for the frozen held-out confirmatory run so the "
                         "analysed set cannot drift after the plan is fixed.")
    args = ap.parse_args()

    wanted = [s.strip() for s in args.sets.split(",")]
    sets = pd.read_csv(SETS)
    if args.manifest:
        keep = set(pd.read_csv(args.manifest).DMS_id)
        prim = sets[sets.DMS_id.isin(keep)]
        missing = keep - set(prim.DMS_id)
        print(f"manifest={args.manifest}  requested={len(keep)}  "
              f"found={len(prim)}" + (f"  MISSING={sorted(missing)}" if missing else ""))
    else:
        prim = sets[sets.study_set.isin(wanted)]
    if args.limit:
        prim = prim.head(args.limit)
    ref = reference_table()
    print(f"sets={wanted}  assays={len(prim)}  model={args.model}")

    global OUT
    if args.out:
        OUT = Path(args.out)
    elif args.model == "esmif":
        OUT = OUT.with_name("benchmark_stratified_esmif.json")

    if args.model == "esmif":
        from asmctx.scoring import ESMIF1Scorer
        scorer = ESMIF1Scorer(device="cpu")
    else:
        from asmctx.scoring import ProteinMPNNScorer
        scorer = ProteinMPNNScorer(MPNN_REPO, "v_48_020",
                                   mode="unconditional", device="cpu",
                                   k_override=args.k)

    # Resume. ESM-IF1 takes hours on CPU and this host kills long jobs under
    # memory pressure, so completed assays are reloaded and skipped and every
    # new result is flushed immediately. A kill then costs one assay, and the
    # run can be restarted in as many short windows as it needs.
    rows = []
    done: set[str] = set()
    if OUT.exists():
        try:
            rows = json.loads(OUT.read_text())
            done = {r["DMS_id"] for r in rows}
            print(f"resuming: {len(done)} assays already scored in {OUT}")
        except Exception:
            rows, done = [], set()

    for i, (_, r) in enumerate(prim.iterrows(), 1):
        if r.DMS_id in done:
            print(f"  [{i}/{len(prim)}] {r.DMS_id[:40]:40s} cached", flush=True)
            continue
        out = run(r, ref, scorer)
        # A skip now carries its reason as {"_skip": ...}, which is truthy, so
        # the success branch must test for a real result rather than for truth.
        if out and "_skip" not in out:
            rows.append(out)
            OUT.parent.mkdir(parents=True, exist_ok=True)
            OUT.write_text(json.dumps(rows, indent=2, default=str))
            print("  [{}/{}] {:40s} iface={:5.1%}  d_glob={:+.4f} "
                  "d_iface={:+.4f} d_non={:+.4f}".format(
                      i, len(prim), out["DMS_id"][:40],
                      out["interface_fraction"], out["drho_global"],
                      out["drho_interface"], out["drho_noninterface"]),
                  flush=True)
        else:
            why = out.get("_skip", "unknown") if isinstance(out, dict) else "unknown"
            print(f"  [{i}/{len(prim)}] {r.DMS_id[:34]:34s} SKIP: {why}", flush=True)

    if not rows:
        print("nothing scored")
        return

    df = pd.DataFrame(rows)
    print(f"\n=== {len(df)} assays ===")
    print(f"mean interface fraction: {df.interface_fraction.mean():.1%}")

    for col, name in [("drho_global", "global"),
                      ("drho_interface", "INTERFACE residues"),
                      ("drho_noninterface", "non-interface residues")]:
        v = df[col].dropna()
        if len(v) < 3:
            print(f"\n{name}: too few assays ({len(v)})")
            continue
        cl = df.loc[v.index, "cluster"].tolist()
        cb = cluster_bootstrap_values(v.tolist(), cl, n_boot=5000)
        excl = (cb["ci_low"] > 0) or (cb["ci_high"] < 0)
        print(f"\n{name}:  n={cb['n']} clusters={cb['n_clusters']}")
        print(f"  mean {cb['mean']:+.4f}  95% CI [{cb['ci_low']:+.4f}, "
              f"{cb['ci_high']:+.4f}]  excludes zero: {excl}")
        print(f"  improved {cb['n_improved']}  worsened {cb['n_worsened']}")

    both = df.dropna(subset=["drho_interface", "drho_noninterface"])
    if len(both) >= 3:
        diff = both.drho_interface - both.drho_noninterface
        cb = cluster_bootstrap_values(diff.tolist(), both.cluster.tolist(),
                                      n_boot=5000)
        excl = (cb["ci_low"] > 0) or (cb["ci_high"] < 0)
        print(f"\nPAIRED interface minus non-interface, within assay: n={cb['n']}")
        print(f"  mean {cb['mean']:+.4f}  95% CI [{cb['ci_low']:+.4f}, "
              f"{cb['ci_high']:+.4f}]  excludes zero: {excl}")
        print(f"  interface better in {int((diff > 0).sum())}/{len(diff)} assays")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(rows, indent=2, default=str))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
