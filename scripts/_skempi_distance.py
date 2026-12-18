"""Why did prediction 8c fail? Distance-to-interface decides between the two
readings left open in notes/skempi_result.md.

Reading A: SKEMPI's SUR/INT labels sit closer to the interface than
ProteinGym's non-interface positions, so the "non-interface" stratum is really
a near-interface stratum and its +0.0347 is leakage from the interface effect.

Reading B: binding ddG at genuinely distant sites carries real partner
dependence through stability or allostery.

A predicts the non-interface benefit concentrates in residues near the partner
and vanishes with distance. B predicts it persists at distance.
"""
import json, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
import numpy as np
from scipy.stats import spearmanr
from asmctx.structure import fetch, load_assembly, subunit
from asmctx.structure.context import _build
from asmctx.scoring import ProteinMPNNScorer
from asmctx.scoring.base import ALPHABET
from asmctx.analysis.stats import cluster_bootstrap_values
from skempi_arm import load, parse_mut, MIN_MUT

feats = json.load(open("results/skempi_features.json"))
by_pdb = {}
for r in feats:
    by_pdb.setdefault(r["pdb"], []).append(r)

rows = []
for pdb, muts in by_pdb.items():
    try:
        asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
    except Exception:
        continue
    # target chain is the one the features were built on
    df = load(); sub_rows = df[df.pdb == pdb]
    parsed = [parse_mut(m) for m in sub_rows["Mutation(s)_PDB"]]
    parsed = [p for p in parsed if p]
    counts = {}
    for p in parsed:
        counts[p[1]] = counts.get(p[1], 0) + 1
    if not counts:
        continue
    target = max(counts, key=lambda c: (counts[c], c))
    if target not in set(asm.chain_ids):
        continue
    ch = asm.chain(target)
    others = [c for c in asm.chain_ids if c != target]
    if not others:
        continue
    # all partner heavy atoms
    P = np.concatenate([asm.chain(c).coords.reshape(-1, 3) for c in others])
    P = P[np.isfinite(P).all(axis=1)]
    idx = {(a, b): k for k, (a, b) in enumerate(zip(ch.resids, ch.icodes))}
    for r in muts:
        k = idx.get((r["resid"], ""))
        if k is None:
            continue
        tc = ch.coords[k].reshape(-1, 3)
        tc = tc[np.isfinite(tc).all(axis=1)]
        if len(tc) == 0 or len(P) == 0:
            continue
        d = float(np.min(np.linalg.norm(tc[:, None, :] - P[None, :, :], axis=-1)))
        lo_s = r["lp_sub"][r["mut_i"]] - r["lp_sub"][r["wt_i"]]
        lo_c = r["lp_cpx"][r["mut_i"]] - r["lp_cpx"][r["wt_i"]]
        rows.append(dict(pdb=pdb, loc=r["loc"], ddg=r["ddg"], dist=d,
                         lo_sub=lo_s, lo_cpx=lo_c))
    print(f"  {pdb}: {len(muts)} mutations", flush=True)

json.dump(rows, open("results/skempi_distance.json", "w"), indent=2)
print(f"\n{len(rows)} mutations with a partner distance")

NON = {"SUR", "INT"}
non = [r for r in rows if r["loc"] in NON]
print(f"non-interface (SUR/INT): {len(non)}")
d = np.array([r["dist"] for r in non])
print(f"  distance to partner: median {np.median(d):.1f} A, "
      f"IQR [{np.percentile(d,25):.1f}, {np.percentile(d,75):.1f}], max {d.max():.1f}")

# drho within distance bands, per complex
bands = [(0, 8), (8, 12), (12, 20), (20, 1e9)]
print("\nnon-interface drho by distance to the partner chain:")
for lo, hi in bands:
    vals, cl = [], []
    for p in sorted({r["pdb"] for r in non}):
        m = [r for r in non if r["pdb"] == p and lo <= r["dist"] < hi]
        if len(m) < 8:
            continue
        y = -np.array([r["ddg"] for r in m])
        a = spearmanr([r["lo_sub"] for r in m], y).correlation
        b = spearmanr([r["lo_cpx"] for r in m], y).correlation
        if np.isfinite(a) and np.isfinite(b):
            vals.append(float(b - a)); cl.append(p)
    if len(vals) < 3:
        print(f"  {lo:2.0f}-{hi if hi<1e9 else 999:3.0f} A: too few complexes "
              f"({len(vals)})")
        continue
    st = cluster_bootstrap_values(vals, cl, n_boot=20000, seed=0)
    excl = st["ci_low"] > 0 or st["ci_high"] < 0
    print(f"  {lo:2.0f}-{hi if hi<1e9 else 999:3.0f} A: n={len(vals):2d} "
          f"drho {st['mean']:+.4f} [{st['ci_low']:+.4f}, {st['ci_high']:+.4f}] "
          f"{'resolved' if excl else 'not resolved'}")
