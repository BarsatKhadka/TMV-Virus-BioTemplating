"""Prediction 6: does the interface effect require the CORRECT geometry?

Frozen in notes/preregistration.md at commit 5d94644, before this file existed.

The worry this addresses: manuscript section 3.2 reports that assembly context
helps interface residues. But a capped-neighbour-graph model might respond to
the mere presence of foreign backbone near the target, regardless of whether
that backbone is where biology puts it. If so, the result is about model input
statistics, not about assembly, and must be restated.

Three scorings per assay, target chain bit-identical throughout:

    subunit   target alone
    native    target + true contacting neighbours
    decoy     the SAME neighbour chains, each rigidly rotated about the
              target's centroid, presenting a non-native face

The decoy preserves foreign residue count, amino-acid composition, each
neighbour's internal geometry, and its distance from the target centroid. It
destroys only the native interface.

PREDICTED  native interface drho > decoy interface drho, paired difference
           excluding zero.
FALSIFIED  interval includes zero, or decoy >= native.

Stated in advance: a rotated chain may clash with the target. Clashes are
physically meaningless, but the model still sees coordinates, so this measures
geometric specificity rather than offering a realistic alternative assembly.
Minimum heavy-atom distance is reported per assay so severity is visible.

Run:  PYTHONPATH=src python scripts/decoy_control.py [--limit N]
"""

from __future__ import annotations

import argparse
import dataclasses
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
OUT = Path("results/decoy_control.json")
MPNN_REPO = "/root/ProteinMPNN"
INTERFACE = ("support", "core", "rim")
DECOY_SEEDS = (11, 22, 33)
MATCHED = False  # set by --matched
SLOT = False  # set by --slot (notes/slot_matched_decoy_plan.md)
MAX_RESIDUES = 3000


def random_rotation(rng) -> np.ndarray:
    """Uniform random 3x3 rotation (QR of a Gaussian matrix, det forced +1)."""
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def make_matched_decoy(ctx, seed: int, target_dist: float):
    """Rotate, then push each neighbour out until it just touches again.

    The plain rotated decoy leaves atoms overlapping (mean closest approach
    0.9 A), so a vanished benefit could mean "wrong interface" OR merely
    "sterically impossible". This version restores the native closest-approach
    distance, removing that confound: composition, residue count, internal
    geometry AND contact distance all match the native context, and only the
    face presented differs.

    The push is along the target-centroid -> neighbour-centroid axis, found by
    bisection on the translation magnitude.
    """
    rng = np.random.default_rng(seed)
    tgt = ctx.chains[0]
    t = tgt.coords.reshape(-1, 3)
    t = t[np.isfinite(t).all(axis=1)]
    centre = np.nanmean(tgt.coords.reshape(-1, 3), axis=0)

    new = [tgt]
    for ch in ctx.chains[1:]:
        rot = random_rotation(rng)
        shape = ch.coords.shape
        flat = ch.coords.reshape(-1, 3) - centre
        moved = flat @ rot.T

        cen = np.nanmean(moved, axis=0)
        axis = cen / (np.linalg.norm(cen) + 1e-9)

        def closest(shift: float) -> float:
            o = moved + axis * shift + centre
            o = o[np.isfinite(o).all(axis=1)]
            if len(o) == 0 or len(t) == 0:
                return np.inf
            return float(np.linalg.norm(t[:, None, :] - o[None, :, :],
                                        axis=-1).min())

        lo, hi = 0.0, 1.0
        while closest(hi) < target_dist and hi < 400.0:
            hi *= 2.0
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            if closest(mid) < target_dist:
                lo = mid
            else:
                hi = mid
        placed = moved + axis * hi + centre
        new.append(dataclasses.replace(ch, coords=placed.reshape(shape)))
    return dataclasses.replace(ctx, chains=tuple(new))


def make_decoy(ctx, seed: int):
    """Rotate each neighbour rigidly about the target's centroid.

    Rotating about the TARGET centroid (not each neighbour's own) keeps every
    neighbour at the same distance from the target while changing which face it
    presents. Rotating about its own centroid would leave it in place.
    """
    rng = np.random.default_rng(seed)
    tgt = ctx.chains[0]
    centre = np.nanmean(tgt.coords.reshape(-1, 3), axis=0)

    new = [tgt]
    for ch in ctx.chains[1:]:
        rot = random_rotation(rng)
        shape = ch.coords.shape
        flat = ch.coords.reshape(-1, 3) - centre
        moved = flat @ rot.T + centre
        new.append(dataclasses.replace(ch, coords=moved.reshape(shape)))
    return dataclasses.replace(ctx, chains=tuple(new))


def min_heavy_distance(ctx) -> float:
    """Closest approach between the target and any neighbour, in Angstrom."""
    t = ctx.chains[0].coords.reshape(-1, 3)
    t = t[np.isfinite(t).all(axis=1)]
    best = np.inf
    for ch in ctx.chains[1:]:
        o = ch.coords.reshape(-1, 3)
        o = o[np.isfinite(o).all(axis=1)]
        if len(t) == 0 or len(o) == 0:
            continue
        d = np.linalg.norm(t[:, None, :] - o[None, :, :], axis=-1)
        best = min(best, float(d.min()))
    return best


def iface_drho(s_ctx, s_sub, y, iface):
    ok = np.isfinite(s_sub) & np.isfinite(s_ctx)
    m = iface & ok
    if m.sum() < 30:
        return float("nan")
    return spearman(s_ctx[m], y[m]) - spearman(s_sub[m], y[m])


def run_one(row, ref, scorer) -> dict | None:
    dms_id, pdb = row.DMS_id, row.pdb_id
    meta = ref[ref.DMS_id == dms_id]
    if meta.empty:
        return None
    meta = meta.iloc[0]

    try:
        path = fetch(pdb, "data/structures", fmt="cif")
        asm = load_assembly(path)
    except Exception:
        return None

    best, n_nb = None, -1
    for cid in asm.chain_ids[: min(len(asm), 30)]:
        n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
        if n > n_nb:
            best, n_nb = cid, n
    if best is None or n_nb < 1:
        return None
    chain = asm.chain(best)

    try:
        variants, rep = map_assay_to_chain(dms_id, meta.target_seq, chain)
    except Exception:
        return None
    frac = rep.n_variants_mapped / max(rep.n_variants_total, 1)
    if rep.identity < 0.90 or frac < 0.50 or len(variants) < 50:
        return None

    ctx = neighbourhood(asm, best, min(n_nb, 4))
    if ctx.n_residues > MAX_RESIDUES:
        ctx = neighbourhood(asm, best, 1)
    if ctx.n_residues > MAX_RESIDUES:
        return None

    try:
        prof = classify(str(path), ctx)
    except Exception:
        return None
    cat = {int(r): c for r, c in zip(prof.resids, prof.category)}
    rank = {"core": 0, "support": 1, "rim": 2, "interior": 3, "surface": 4}
    strata = []
    for v in variants:
        cs = [cat.get(m.resid, "?") for m in v.mutations]
        known = [c for c in cs if c in rank]
        strata.append(min(known, key=lambda c: rank[c]) if known else "?")
    iface = np.isin(np.array(strata, dtype=object).astype(str), INTERFACE)
    if iface.sum() < 30:
        return None

    y = np.array([v.value for v in variants])
    sub = subunit(asm, best)
    try:
        s_sub, _ = score_variants(scorer, scorer.log_probs(sub), chain, variants)
        s_nat, _ = score_variants(scorer, scorer.log_probs(ctx), chain, variants)
    except Exception:
        return None

    d_native = iface_drho(s_nat, s_sub, y, iface)

    native_dist = min_heavy_distance(ctx)
    decoys, dists, slot_d = [], [], []
    for seed in DECOY_SEEDS:
        if SLOT:
            from decoy_slot_matched import make_slot_matched_decoy
            dec = make_slot_matched_decoy(ctx, seed, native_dist)
        else:
            dec = (make_matched_decoy(ctx, seed, native_dist) if MATCHED
                   else make_decoy(ctx, seed))
        from asmctx.structure.knn import foreign_intrusion
        slot_d.append(float(foreign_intrusion(dec, 48).mean()))
        try:
            s_dec, _ = score_variants(scorer, scorer.log_probs(dec), chain,
                                      variants)
        except Exception:
            continue
        decoys.append(iface_drho(s_dec, s_sub, y, iface))
        dists.append(min_heavy_distance(dec))

    if not decoys:
        return None

    d_decoy = float(np.nanmean(decoys))
    return {
        "DMS_id": dms_id, "pdb_id": pdb, "cluster": str(meta.UniProt_ID),
        "endpoint": row.coarse_selection_type,
        "n_variants": len(variants), "n_interface": int(iface.sum()),
        "n_chains": ctx.n_chains,
        "drho_interface_native": d_native,
        "drho_interface_decoy": d_decoy,
        "decoy_spread": float(np.nanstd(decoys)),
        "native_minus_decoy": d_native - d_decoy,
        "min_dist_native": native_dist,
        "min_dist_decoy": float(np.mean(dists)) if dists else None,
        "slots_native": float(foreign_intrusion(ctx, 48).mean()),
        "slots_decoy": float(np.mean(slot_d)),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--slot", action="store_true")
    ap.add_argument("--matched", action="store_true",
                    help="distance-matched decoy: removes the clash confound")
    args = ap.parse_args()
    global MATCHED, OUT
    MATCHED = args.matched
    global SLOT
    SLOT = args.slot
    if SLOT:
        MATCHED = True
        OUT = OUT.with_name("decoy_control_slot.json")
    elif MATCHED:
        OUT = OUT.with_name("decoy_control_matched.json")
    print(f"decoy mode: {'DISTANCE-MATCHED' if MATCHED else 'plain rotation'}")

    sets = pd.read_csv(SETS)
    prim = sets[sets.study_set.isin(["primary_homomer", "secondary_heteromer"])]
    if args.limit:
        prim = prim.head(args.limit)
    ref = reference_table()

    from asmctx.scoring import ProteinMPNNScorer
    scorer = ProteinMPNNScorer(MPNN_REPO, "v_48_020",
                               mode="unconditional", device="cpu")

    rows = []
    OUT.parent.mkdir(parents=True, exist_ok=True)
    for i, (_, r) in enumerate(prim.iterrows(), 1):
        out = run_one(r, ref, scorer)
        if out:
            rows.append(out)
            print(f"  [{i}/{len(prim)}] {out['DMS_id'][:38]:38s} "
                  f"native={out['drho_interface_native']:+.4f} "
                  f"decoy={out['drho_interface_decoy']:+.4f} "
                  f"diff={out['native_minus_decoy']:+.4f} "
                  f"clash={out['min_dist_decoy']:.1f}A", flush=True)
            OUT.write_text(json.dumps(rows, indent=2, default=str))
        else:
            print(f"  [{i}/{len(prim)}] skipped", flush=True)
        gc.collect()

    if len(rows) < 3:
        print("\ntoo few assays to test prediction 6")
        return

    df = pd.DataFrame(rows)
    print(f"\n=== {len(df)} assays ===")
    for col, name in (("drho_interface_native", "native interface drho"),
                      ("drho_interface_decoy", "decoy interface drho"),
                      ("native_minus_decoy", "native MINUS decoy")):
        v = df[col].astype(float)
        k = v.notna()
        cb = cluster_bootstrap_values(v[k].tolist(), df.cluster[k].tolist(),
                                      n_boot=5000)
        excl = (cb["ci_low"] > 0) or (cb["ci_high"] < 0)
        print(f"  {name:24s} {cb['mean']:+.4f} "
              f"[{cb['ci_low']:+.4f},{cb['ci_high']:+.4f}]  "
              f"n={cb['n']} cl={cb['n_clusters']} excludes0={excl}")

    v = df.native_minus_decoy.astype(float)
    k = v.notna()
    cb = cluster_bootstrap_values(v[k].tolist(), df.cluster[k].tolist(),
                                  n_boot=5000)
    held = cb["ci_low"] > 0
    print(f"\n  native > decoy in {int((v[k] > 0).sum())}/{int(k.sum())} assays")
    print(f"  mean native-decoy distance: "
          f"{df.min_dist_native.mean():.1f} A vs decoy "
          f"{df.min_dist_decoy.mean():.1f} A")
    print("\n" + "=" * 62)
    print(f"PREDICTION 6 VERDICT: {'HELD' if held else 'FALSIFIED'}")
    if not held:
        print("  -> the interface benefit does NOT require the correct")
        print("     interface. Manuscript section 3.2 must be restated as an")
        print("     effect of foreign-backbone presence, not assembly context.")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
