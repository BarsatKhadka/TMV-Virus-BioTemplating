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

CSV = Path("data/interface_ddg/interface_ddg_v1.csv")
OUT = Path("results/skempi_csv_arm.json")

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
MIN_MUT = 20
IFACE = {"COR", "SUP", "RIM"}
NON = {"SUR", "INT"}
R = 0.0019872


BASE = ["FoldX", "FlexddG", "ESM_ensemble", "GearBind"]


def load() -> pd.DataFrame:
    """Read interface_ddg_v1.csv directly. Labels, mutations and baseline
    predictions all come from the same row, so no join between files is needed."""
    df = pd.read_csv(CSV, low_memory=False)
    df = df[df.n_mut == 1].copy()
    df["pdb"] = df.pdb_id.str.lower()
    df["Mutation(s)_PDB"] = (df.wt_aa + df.chain.astype(str)
                             + df.pdb_position.astype(int).astype(str) + df.mut_aa)
    df["ddg"] = df.ddG_bind_kcal_mol.astype(float)
    df["loc"] = df.interface_location.astype(str).str.split(",").str[0].str.strip()
    for b in BASE:
        df[b] = df["pred_" + b].astype(float)
    return df[np.isfinite(df.ddg)]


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

    # The CSV's pdb_position is not author numbering for many complexes (found by
    # the wild-type assertion below, which refused to score them). Recover a
    # constant offset only when it is unambiguous: >= 90 % of this chain's
    # mutations must find their wild-type residue at pos + k, against a chance rate
    # of roughly 6 % per site. Every shift applied is recorded in the output.
    def _hits(k):
        return sum(1 for (wt_, _c, pos_, ic_, _m), _r in use
                   if ic_.strip() == "" and (pos_ + k, "") in index
                   and tgt_chain.seq[index[(pos_ + k, "")]] == wt_)
    tgt_chain = asm.chain(target)
    index = {(ri, ic): i for i, (ri, ic) in
             enumerate(zip(tgt_chain.resids, tgt_chain.icodes))}
    base_hits = _hits(0)
    best_k, best_h = 0, base_hits
    for k_ in range(-400, 401):
        h_ = _hits(k_)
        if h_ > best_h:
            best_k, best_h = k_, h_
    offset = 0
    if best_k != 0 and best_h >= 0.9 * len(use) and best_h > 2 * max(base_hits, 1):
        offset = best_k
        use = [((wt_, c_, pos_ + offset, ic_, m_), r_) for (wt_, c_, pos_, ic_, m_), r_ in use]
        print(f"      numbering offset {offset:+d} applied ({best_h}/{len(use)} wt matches vs "
              f"{base_hits} unshifted)", flush=True)

    muts, ddgs, locs = [], [], []
    bl = {b: [] for b in BASE}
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
        for b in BASE:
            bl[b].append(float(getattr(r, b)))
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

    allm = np.ones(len(y), bool)
    ifm, nom = np.isin(locs, list(IFACE)), np.isin(locs, list(NON))

    def rho_on(v, m, sign):
        if m.sum() < 10 or len(set(np.asarray(v)[m])) < 3:
            return float("nan")
        r_ = spearmanr(np.asarray(v)[m], y[m]).correlation
        return float(sign * r_) if np.isfinite(r_) else float("nan")

    # y is -ddg. Baselines predict ddg (positive = destabilising), so correlating
    # them with y and flipping the sign gives rho(pred, ddg), as reported in the
    # file's own convention; ours is rho(score, -ddg). Nothing is flipped after
    # looking at a result: ESM_ensemble and GearBind are taken as documented-by-
    # column-name (pred of ddG_bind) and any odd sign is reported, not corrected.
    extra = {}
    for nm, v, sg in ([("ours_complex", s_cpx, 1), ("ours_subunit", s_sub, 1)]
                      + [(b, bl[b], -1) for b in BASE]):
        extra["rho_" + nm] = rho_on(v, allm, sg)
        extra["rho_" + nm + "_interface"] = rho_on(v, ifm, sg)
    return dict(pdb=pdb, target_chain=target, n_mut=int(len(y)), offset=int(offset),
                n_chains=len(asm.chain_ids),
                n_interface=int(np.isin(locs, list(IFACE)).sum()),
                n_noninterface=int(np.isin(locs, list(NON)).sum()),
                drho_global=drho(allm),
                drho_interface=drho(np.isin(locs, list(IFACE))),
                drho_noninterface=drho(np.isin(locs, list(NON))),
                rho_sub=float(spearmanr(s_sub, y).correlation),
                rho_cpx=float(spearmanr(s_cpx, y).correlation), **extra)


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
    ap.add_argument("--k", type=int, default=None,
                    help="override ProteinMPNN's neighbour budget (see "
                         "notes/k_sweep_plan.md)")
    a = ap.parse_args()
    WEIGHTS, REPO, MODEL = a.weights, a.repo, a.model
    K_OVERRIDE = a.k
    if a.out:
        OUT = Path(a.out)
    if a.out is None and MODEL in ("esmif", "mif"):
        OUT = Path(f"results/skempi_{MODEL}.json")
    print(f"model={MODEL} weights={WEIGHTS} out={OUT}")
    main()
