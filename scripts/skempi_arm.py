"""SKEMPI 2.0 arm: does the interface effect hold on binding ddG?

Pre-registered as prediction 8 at commit 53a2fe1, before this file existed.

For each complex: score every single mutation under the target chain alone
(monomer) and under the target chain plus its binding partners (complex), then
correlate each against -ddG and report drho = rho(complex) - rho(monomer),
stratified by SKEMPI's own Levy interface labels.
"""
from __future__ import annotations
import json, sys, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from asmctx.structure import fetch, load_assembly, subunit
from asmctx.structure.context import _build
from asmctx.scoring.proteinmpnn import ProteinMPNNScorer
from asmctx.types import Mutation
from asmctx.analysis.stats import cluster_bootstrap_values

CSV = Path("data/skempi/skempi_v2.csv")
OUT = Path("results/skempi_arm.json")

# Weight set and output are overridable so the same arm can be re-run under
# different ProteinMPNN checkpoints. v_48_020 is the paper's default; the
# soluble weights are trained on a different dataset (membrane proteins
# excluded) and the 002/010/030 vanilla weights differ in training noise, so
# together they test whether the effect depends on the checkpoint rather than
# on the structure.
WEIGHTS = "v_48_020"
REPO = "/root/ProteinMPNN"
MODEL = "mpnn"
K_OVERRIDE = None
SLOT = False
DECOY = False  # --decoy: also score distance-matched decoys (notes/eviction_decoy_skempi_plan.md)
MIN_MUT = 20
IFACE = {"COR", "SUP", "RIM"}
NON = {"SUR", "INT"}
R = 0.0019872


def load() -> pd.DataFrame:
    df = pd.read_csv(CSV, sep=";", low_memory=False)
    df["n_mut"] = df["Mutation(s)_cleaned"].astype(str).str.count(",") + 1
    df = df[df.n_mut == 1].copy()
    for c in ("Affinity_mut_parsed", "Affinity_wt_parsed"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["Affinity_mut_parsed", "Affinity_wt_parsed"])
    df = df[(df.Affinity_mut_parsed > 0) & (df.Affinity_wt_parsed > 0)]
    T = pd.to_numeric(df["Temperature"].astype(str).str.extract(r"(\d+)")[0],
                      errors="coerce").fillna(298.0)
    df["ddg"] = R * T * np.log(df.Affinity_mut_parsed / df.Affinity_wt_parsed)
    df = df[np.isfinite(df.ddg)]
    df["pdb"] = df["#Pdb"].str.split("_").str[0].str.lower()
    df["groups"] = df["#Pdb"].str.split("_").str[1:].apply(lambda x: x)
    df["loc"] = df["iMutation_Location(s)"].astype(str).str.split(",").str[0].str.strip()
    return df


def parse_mut(s: str):
    """SKEMPI 'Mutation(s)_PDB' form: wt, chain, resseq(+icode), mutant."""
    s = str(s).strip()
    if len(s) < 4:
        return None
    wt, chain, mut = s[0], s[1], s[-1]
    pos = s[2:-1]
    icode = ""
    if pos and not pos[-1].isdigit():
        icode, pos = pos[-1], pos[:-1]
    if not pos.lstrip("-").isdigit():
        return None
    return wt, chain, int(pos), icode, mut


def _rm(s, y, m):
    if m.sum() < 10:
        return float("nan")
    return float(spearmanr(s[m], y[m]).correlation)


def run_complex(pdb: str, rows: pd.DataFrame, scorer) -> dict | None:
    try:
        asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
    except Exception as ex:
        print(f"      structure: {type(ex).__name__}", flush=True)
        return None
    present = set(asm.chain_ids)

    # target chain = the one carrying the most mutations
    parsed = [(parse_mut(m), r) for m, r in
              zip(rows["Mutation(s)_PDB"], rows.itertuples())]
    parsed = [(p, r) for p, r in parsed if p]
    if not parsed:
        return None
    counts: dict[str, int] = {}
    for p, _ in parsed:
        counts[p[1]] = counts.get(p[1], 0) + 1
    target = max(counts, key=lambda c: (counts[c], c))
    if target not in present:
        print(f"      target chain {target!r} absent from {present}", flush=True)
        return None

    use = [(p, r) for p, r in parsed if p[1] == target]
    if len(use) < MIN_MUT:
        print(f"      only {len(use)} mutations on target chain", flush=True)
        return None

    sub = subunit(asm, target)
    others = [c for c in asm.chain_ids if c != target]
    if not others:
        return None
    cpx = _build(asm, target, others, "skempi:complex")

    tgt_chain = asm.chain(target)
    index = {(ri, ic): i for i, (ri, ic) in
             enumerate(zip(tgt_chain.resids, tgt_chain.icodes))}

    muts, ddgs, locs = [], [], []
    for (wt, _ch, pos, icode, mt), r in use:
        key = (pos, icode.strip())
        if key not in index:
            continue
        i = index[key]
        if tgt_chain.seq[i] != wt:
            continue
        muts.append(Mutation(chain_id=target, resid=pos, wt=wt,
                             mut=mt, icode=icode.strip()))
        ddgs.append(float(r.ddg))
        locs.append(r.loc)
    if len(muts) < MIN_MUT:
        print(f"      only {len(muts)} mutations survived wt check", flush=True)
        return None

    # Log-probs are computed once per context, then every mutation is scored
    # against them; score_mutation asserts the wild type against the structure.
    try:
        out_s, out_c = [], []
        lp_sub = scorer.log_probs(sub)
        lp_cpx = scorer.log_probs(cpx)
        for m in muts:
            out_s.append(scorer.score_mutation(lp_sub, tgt_chain, m))
            out_c.append(scorer.score_mutation(lp_cpx, tgt_chain, m))
        s_sub = np.array(out_s, dtype=float)
        s_cpx = np.array(out_c, dtype=float)
        s_dec = []
        if DECOY:
            from decoy_control import make_matched_decoy, min_heavy_distance
            from asmctx.structure.knn import foreign_intrusion
            if SLOT:
                from decoy_slot_matched import make_slot_matched_decoy as make_matched_decoy
            nd = min_heavy_distance(cpx)
            slots_n = float(foreign_intrusion(cpx, 48).mean()); slots_d = []
            for seed in (11, 22, 33):
                dctx = make_matched_decoy(cpx, seed, nd)
                slots_d.append(float(foreign_intrusion(dctx, 48).mean()))
                lp_d = scorer.log_probs(dctx)
                s_dec.append(np.array([scorer.score_mutation(lp_d, tgt_chain, m)
                                       for m in muts], dtype=float))
    except Exception as ex:
        print(f"      scoring failed: {type(ex).__name__}: {ex}", flush=True)
        return None

    y = -np.asarray(ddgs)           # positive = less destabilising
    locs = np.array(locs)

    def drho(mask):
        if mask.sum() < 10:
            return float("nan")
        a = spearmanr(s_sub[mask], y[mask]).correlation
        b = spearmanr(s_cpx[mask], y[mask]).correlation
        if not (np.isfinite(a) and np.isfinite(b)):
            return float("nan")
        return float(b - a)

    def drho_decoy(mask):
        if not s_dec or mask.sum() < 10:
            return float("nan")
        a = spearmanr(s_sub[mask], y[mask]).correlation
        vals = [spearmanr(d[mask], y[mask]).correlation - a for d in s_dec]
        return float(np.nanmean(vals))

    allm = np.ones(len(y), bool)
    extra = ({"drho_interface_decoy": drho_decoy(np.isin(locs, list(IFACE))),
              "decoy_min_dist": nd, "slots_native": slots_n,
              "slots_decoy": float(np.mean(slots_d))} if DECOY else {})
    return dict(**extra, pdb=pdb, target_chain=target, n_mut=int(len(y)),
                n_chains=len(asm.chain_ids),
                n_interface=int(np.isin(locs, list(IFACE)).sum()),
                n_noninterface=int(np.isin(locs, list(NON)).sum()),
                drho_global=drho(allm),
                drho_interface=drho(np.isin(locs, list(IFACE))),
                drho_noninterface=drho(np.isin(locs, list(NON))),
                rho_sub=float(spearmanr(s_sub, y).correlation),
                rho_cpx=float(spearmanr(s_cpx, y).correlation),
                rho_cycle=float(spearmanr(s_cpx - s_sub, y).correlation),
                rho_sub_iface=_rm(s_sub, y, np.isin(locs, list(IFACE))),
                rho_cpx_iface=_rm(s_cpx, y, np.isin(locs, list(IFACE))),
                rho_cycle_iface=_rm(s_cpx - s_sub, y, np.isin(locs, list(IFACE))))


def main() -> None:
    df = load()
    big = df.groupby("pdb").size()
    big = big[big >= MIN_MUT].index.tolist()
    print(f"{len(df)} usable single mutations; {len(big)} complexes >= {MIN_MUT}")

    rows = []
    if OUT.exists():
        try:
            rows = json.loads(OUT.read_text())
            print(f"resuming: {len(rows)} complexes already scored")
        except Exception:
            rows = []
    done = {r["pdb"] for r in rows}

    if MODEL == "mif":
        # Third architecture: GNN over a k = 20 graph of Cb distances,
        # dihedrals and angles. Smallest neighbour budget of the three models,
        # and no chain encoding at all (see src/asmctx/scoring/mif.py).
        from asmctx.scoring.mif import MIFScorer
        scorer = MIFScorer(device="cpu")
    elif MODEL == "esmif":
        # ESM-IF1 is a different architecture: GVP encoder with global
        # attention rather than a capped neighbour graph. On ProteinGym its
        # intervals were too wide to resolve a +0.03 effect (section 3.2c);
        # SKEMPI's effect is six times larger, so this is where a second
        # architecture can actually decide the question.
        from asmctx.scoring import ESMIF1Scorer
        scorer = ESMIF1Scorer(device="cpu")
    else:
        scorer = ProteinMPNNScorer(REPO, WEIGHTS, mode="unconditional",
                                   device="cpu", k_override=K_OVERRIDE)
    for i, pdb in enumerate(big, 1):
        if pdb in done:
            print(f"  [{i}/{len(big)}] {pdb} cached", flush=True)
            continue
        out = run_complex(pdb, df[df.pdb == pdb], scorer)
        if out is None:
            print(f"  [{i}/{len(big)}] {pdb} skipped", flush=True)
            continue
        rows.append(out)
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(rows, indent=2))
        print("  [{}/{}] {} n={:3d} iface={:3d} d_glob={:+.4f} "
              "d_iface={:+.4f} d_non={:+.4f}".format(
                  i, len(big), pdb, out["n_mut"], out["n_interface"],
                  out["drho_global"], out["drho_interface"],
                  out["drho_noninterface"]), flush=True)

    if len(rows) < 3:
        print("too few complexes scored")
        return

    print(f"\n=== {len(rows)} complexes ===")
    for key, label, pred in (("drho_global", "global", ""),
                             ("drho_interface", "INTERFACE (COR/SUP/RIM)", "8a/8b"),
                             ("drho_noninterface", "non-interface (SUR/INT)", "8c")):
        v = [r[key] for r in rows]
        cl = [r["pdb"] for r in rows]
        st = cluster_bootstrap_values(v, cl, n_boot=20000, seed=0)
        excl = st["ci_low"] > 0 or st["ci_high"] < 0
        print(f"{label}: n={st['n']} clusters={st['n_clusters']}  {pred}")
        print(f"  mean {st['mean']:+.4f}  95% CI [{st['ci_low']:+.4f}, "
              f"{st['ci_high']:+.4f}]  excludes zero: {excl}")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--weights", default=WEIGHTS)
    ap.add_argument("--repo", default=REPO)
    ap.add_argument("--out", default=None)
    ap.add_argument("--model", choices=["mpnn", "esmif", "mif"], default="mpnn")
    ap.add_argument("--decoy", action="store_true")
    ap.add_argument("--slot", action="store_true")
    ap.add_argument("--k", type=int, default=None,
                    help="override ProteinMPNN's neighbour budget (see "
                         "notes/k_sweep_plan.md)")
    a = ap.parse_args()
    WEIGHTS, REPO, MODEL = a.weights, a.repo, a.model
    K_OVERRIDE = a.k
    DECOY = a.decoy
    SLOT = a.slot
    if DECOY and a.out is None:
        OUT = Path("results/skempi_decoy_slot.json" if SLOT else "results/skempi_decoy.json")
    if a.out:
        OUT = Path(a.out)
    if a.out is None and MODEL in ("esmif", "mif"):
        OUT = Path(f"results/skempi_{MODEL}.json")
    print(f"model={MODEL} weights={WEIGHTS} out={OUT}")
    main()
