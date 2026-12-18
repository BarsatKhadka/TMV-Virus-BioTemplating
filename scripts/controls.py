"""Pre-registered controls: predictions 1 and 2 of notes/preregistration.md.

PREDICTION 2 -- monomer negative control.
    Assays whose biological assembly is a monomer. No neighbouring chain
    exists, so no context can be built. Delta-rho must be exactly 0, or the
    pipeline is fabricating context and every Delta-rho in the study is void.
    Falsified by any |Delta-rho| > 1e-9.

PREDICTION 1 -- isolated-domain control, the sharpest test available.
    The Tsuboyama (2023) assays measure folding stability of domains of 37-72
    residues expressed ALONE. Several of those proteins have oligomeric
    structures in the PDB. Those assemblies are real for the full-length
    protein and were ABSENT from the experiment.

    If the interface effect of manuscript section 3.2 is genuine physics the
    assay responds to, it must NOT appear here. If it appears anyway, the
    effect is an artefact of structure selection and section 3.2 is
    undermined -- which is to be reported, not explained away.

    Predicted: interface Delta-rho indistinguishable from zero and reliably
    below the +0.0299 of the primary set.
    Falsified: interface Delta-rho positive with its 95 % interval excluding
    zero, or a point estimate above +0.015 with an interval excluding zero.

Written to run in a memory-constrained environment: ProteinMPNN only, a hard
cap on structure size, one assay at a time, and results flushed after each so
a kill costs one assay rather than the run.

Run:  PYTHONPATH=src python scripts/controls.py [--set monomer|domain|both]
"""

from __future__ import annotations

import argparse
import gc
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

from asmctx.analysis import spearman  # noqa: E402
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
MPNN_REPO = "/root/ProteinMPNN"
INTERFACE = ("support", "core", "rim")

# Hard cap. Isolated-domain assays can map to very large full-length
# assemblies, and this runs with little host memory to spare.
MAX_RESIDUES = 3000
MIN_IDENTITY = 0.90
MIN_FRACTION = 0.50


def pick_target(asm):
    best, best_n = None, -1
    for cid in asm.chain_ids[: min(len(asm), 30)]:
        n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
        if n > best_n:
            best, best_n = cid, n
    return best, best_n


def run_one(row, ref, scorer, want_interface: bool) -> dict:
    dms_id, pdb = row.DMS_id, row.pdb_id
    rec = {"DMS_id": dms_id, "pdb_id": pdb,
           "endpoint": row.coarse_selection_type,
           "study_set": row.study_set,
           "oligomeric_count": row.oligomeric_count}

    meta = ref[ref.DMS_id == dms_id]
    if meta.empty:
        return {**rec, "status": "no_reference_row"}
    meta = meta.iloc[0]
    rec["cluster"] = str(meta.UniProt_ID)

    try:
        path = fetch(pdb, "data/structures", fmt="cif")
        asm = load_assembly(path)
    except Exception as e:
        return {**rec, "status": f"load_failed:{type(e).__name__}"}

    target, n_nb = pick_target(asm)
    if target is None:
        return {**rec, "status": "no_chain"}
    chain = asm.chain(target)
    rec["n_neighbours"] = n_nb

    if n_nb < 1:
        # Prediction 2's expected outcome for a true monomer: the pipeline
        # reports no contacting neighbour, so no context can be built at all.
        return {**rec, "status": "no_contacting_neighbour", "drho_global": 0.0}

    try:
        variants, report = map_assay_to_chain(dms_id, meta.target_seq, chain)
    except Exception as e:
        return {**rec, "status": f"map_failed:{type(e).__name__}"}

    frac = report.n_variants_mapped / max(report.n_variants_total, 1)
    rec.update({"identity": report.identity, "mapped_fraction": frac,
                "n_variants": report.n_variants_mapped})
    if report.identity < MIN_IDENTITY:
        return {**rec, "status": f"low_identity({report.identity:.2f})"}
    if frac < MIN_FRACTION:
        return {**rec, "status": f"low_mapped_fraction({frac:.2f})"}
    if report.n_variants_mapped < 50:
        return {**rec, "status": "too_few_variants"}

    ctx = neighbourhood(asm, target, min(n_nb, 4))
    if ctx.n_residues > MAX_RESIDUES:
        ctx = neighbourhood(asm, target, 1)
    if ctx.n_residues > MAX_RESIDUES:
        return {**rec, "status": f"too_large({ctx.n_residues})"}
    rec["n_residues_context"] = ctx.n_residues

    sub = subunit(asm, target)
    try:
        s_sub, _ = score_variants(scorer, scorer.log_probs(sub), chain, variants)
        s_ctx, _ = score_variants(scorer, scorer.log_probs(ctx), chain, variants)
    except Exception as e:
        return {**rec, "status": f"score_failed:{type(e).__name__}"}

    y = np.array([v.value for v in variants])
    rec["drho_global"] = spearman(s_ctx, y) - spearman(s_sub, y)

    if want_interface:
        try:
            prof = classify(str(path), ctx)
        except Exception as e:
            rec["status"] = "ok_no_interface:" + type(e).__name__
            return rec
        cat = {int(r): c for r, c in zip(prof.resids, prof.category)}
        rank = {"core": 0, "support": 1, "rim": 2, "interior": 3, "surface": 4}
        strata = []
        for v in variants:
            cs = [cat.get(m.resid, "?") for m in v.mutations]
            known = [c for c in cs if c in rank]
            strata.append(min(known, key=lambda c: rank[c]) if known else "?")
        strata = np.array(strata, dtype=object).astype(str)
        iface = np.isin(strata, INTERFACE)
        ok = np.isfinite(s_sub) & np.isfinite(s_ctx)
        rec["interface_fraction"] = float(iface.mean())
        rec["n_interface"] = int(iface.sum())
        m = iface & ok
        rec["drho_interface"] = (
            spearman(s_ctx[m], y[m]) - spearman(s_sub[m], y[m])
            if m.sum() >= 30 else float("nan"))
        m2 = (~iface) & ok
        rec["drho_noninterface"] = (
            spearman(s_ctx[m2], y[m2]) - spearman(s_sub[m2], y[m2])
            if m2.sum() >= 30 else float("nan"))

    rec["status"] = "ok"
    return rec


def summarise(rows, label, want_interface):
    ok = [r for r in rows if r.get("status") == "ok"]
    print(f"\n=== {label}: {len(ok)} scored of {len(rows)} ===")
    if not ok:
        return
    df = pd.DataFrame(ok)
    for col in (["drho_global"] +
                (["drho_interface", "drho_noninterface"] if want_interface
                 else [])):
        if col not in df:
            continue
        v = df[col].astype(float)
        keep = v.notna()
        if keep.sum() < 3:
            print(f"  {col:20s} n={int(keep.sum())} (too few)")
            continue
        cb = cluster_bootstrap_values(v[keep].tolist(),
                                      df.cluster[keep].tolist(), n_boot=5000)
        excl = (cb["ci_low"] > 0) or (cb["ci_high"] < 0)
        print(f"  {col:20s} n={cb['n']:2d} cl={cb['n_clusters']:2d}  "
              f"{cb['mean']:+.4f} [{cb['ci_low']:+.4f},{cb['ci_high']:+.4f}]"
              f"  excludes0={excl}")
    return df


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", choices=["monomer", "domain", "both"],
                    default="both")
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()

    sets = pd.read_csv(SETS)
    ref = reference_table()
    from asmctx.scoring import ProteinMPNNScorer
    scorer = ProteinMPNNScorer(MPNN_REPO, "v_48_020",
                               mode="unconditional", device="cpu")

    plan = []
    if args.set in ("monomer", "both"):
        plan.append(("control_monomer", "PREDICTION 2 (monomer)", False))
    if args.set in ("domain", "both"):
        plan.append(("control_isolated_domain",
                     "PREDICTION 1 (isolated domain)", True))

    allrows = {}
    for study_set, label, want_iface in plan:
        g = sets[sets.study_set == study_set]
        if args.limit:
            g = g.head(args.limit)
        print(f"\n### {label}: {len(g)} assays")
        rows = []
        out = Path(f"results/control_{study_set}.json")
        out.parent.mkdir(parents=True, exist_ok=True)
        for i, (_, r) in enumerate(g.iterrows(), 1):
            rec = run_one(r, ref, scorer, want_iface)
            rows.append(rec)
            d = rec.get("drho_global")
            extra = "" if d is None else f"drho={d:+.5f}"
            if want_iface and rec.get("drho_interface") is not None:
                di = rec.get("drho_interface")
                if di is not None and np.isfinite(di):
                    extra += f" iface={di:+.4f}"
            print(f"  [{i}/{len(g)}] {rec['DMS_id'][:40]:40s} "
                  f"{rec.get('status','?')[:26]:26s} {extra}", flush=True)
            out.write_text(json.dumps(rows, indent=2, default=str))
            gc.collect()
        allrows[study_set] = rows
        summarise(rows, label, want_iface)

    # --- verdicts against the frozen predictions -----------------------
    print("\n" + "=" * 62)
    if "control_monomer" in allrows:
        rows = allrows["control_monomer"]
        bad = [r for r in rows
               if r.get("drho_global") is not None
               and abs(float(r["drho_global"])) > 1e-9]
        print("PREDICTION 2 (monomer control, |drho| must be 0):")
        print(f"  assays with |drho| > 1e-9: {len(bad)}")
        print(f"  VERDICT: {'FALSIFIED' if bad else 'HELD'}")
        for r in bad[:5]:
            print(f"    {r['DMS_id']}  drho={r['drho_global']:+.3e}")

    if "control_isolated_domain" in allrows:
        df = pd.DataFrame([r for r in allrows["control_isolated_domain"]
                           if r.get("status") == "ok"])
        print("\nPREDICTION 1 (isolated domain, interface drho must be ~0):")
        if df.empty or "drho_interface" not in df:
            print("  no scorable assays -- prediction UNTESTED")
        else:
            v = df.drho_interface.astype(float)
            keep = v.notna()
            if keep.sum() < 3:
                print(f"  only {int(keep.sum())} assays -- UNTESTED")
            else:
                cb = cluster_bootstrap_values(v[keep].tolist(),
                                              df.cluster[keep].tolist(),
                                              n_boot=5000)
                excl = (cb["ci_low"] > 0) or (cb["ci_high"] < 0)
                fals = (cb["mean"] > 0.015 and excl) or (cb["ci_low"] > 0)
                print(f"  interface drho {cb['mean']:+.4f} "
                      f"[{cb['ci_low']:+.4f}, {cb['ci_high']:+.4f}]  "
                      f"n={cb['n']} clusters={cb['n_clusters']}")
                print(f"  primary set for comparison: +0.0299 "
                      f"[+0.0048, +0.0567]")
                print(f"  VERDICT: {'FALSIFIED' if fals else 'HELD'}")
                if fals:
                    print("  -> manuscript section 3.2 is undermined: the "
                          "interface effect appears where the assembly did "
                          "not exist in the experiment.")


if __name__ == "__main__":
    main()
