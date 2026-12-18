"""First real delta-rho: one assay, end to end, with the mapping audited.

Run:  PYTHONPATH=src python scripts/benchmark_one.py [DMS_id] [pdb_id]
"""
from __future__ import annotations
import sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd

from asmctx.data import load_assay, reference_table, map_assay_to_chain, score_variants
from asmctx.structure import fetch, load_assembly, subunit, neighbourhood, rank_neighbours
from asmctx.scoring import ProteinMPNNScorer
from asmctx.analysis import AssayScores, spearman, drho, paired_variant_bootstrap

DMS_ID = sys.argv[1] if len(sys.argv) > 1 else "ARGR_ECOLI_Tsuboyama_2023_1AOY"
PDB    = sys.argv[2] if len(sys.argv) > 2 else "1xxa"

ref = reference_table()
row = ref[ref.DMS_id == DMS_ID].iloc[0]
target_seq = row.target_seq
print(f"assay {DMS_ID}")
print(f"  endpoint {row.coarse_selection_type}, target_seq {len(target_seq)} aa")

df = load_assay(DMS_ID)
print(f"  {len(df)} measured variants")

asm = load_assembly(fetch(PDB, "data/structures", fmt="cif"))
print(f"  {PDB}: {len(asm)} chains in biological assembly")

# Target chain = most contacting neighbours.
best, best_n = None, -1
for cid in asm.chain_ids[:40]:
    n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
    if n > best_n:
        best, best_n = cid, n
print(f"  target chain {best} ({best_n} contacting neighbours)")

chain = asm.chain(best)
variants, rep = map_assay_to_chain(DMS_ID, target_seq, chain, df)
print("  " + rep.summary())
if not variants:
    sys.exit("no variants mapped -- check the structure/assay pairing")

scorer = ProteinMPNNScorer("/root/ProteinMPNN", "v_48_020",
                           mode="unconditional", device="cpu")

contexts = {"sub": subunit(asm, best)}
for k in [1, 2, best_n]:
    if k >= 1:
        contexts[f"asm:{k}"] = neighbourhood(asm, best, k)

scores = {}
for label, ctx in contexts.items():
    lp = scorer.log_probs(ctx)
    s, y = score_variants(scorer, lp, chain, variants)
    scores[label] = s
    print(f"  scored {label:8s} ({ctx.n_chains} chains): "
          f"{int(np.isfinite(s).sum())}/{len(s)} variants")

y = np.array([v.value for v in variants])
a = AssayScores(assay_id=DMS_ID, y=y, scores=scores, cluster=str(row.UniProt_ID))

print()
print("{:10s} {:>8s} {:>9s} {:>22s}".format("context", "rho", "d_rho", "95% CI (paired)"))
print("-" * 54)
for label in scores:
    r = spearman(scores[label], y)
    if label == "sub":
        print("{:10s} {:8.4f} {:>9s} {:>22s}".format(label, r, "-", "baseline"))
    else:
        d, lo, hi = paired_variant_bootstrap(a, label, n_boot=1000, seed=0)
        print("{:10s} {:8.4f} {:+9.4f} {:>22s}".format(
            label, r, d, f"[{lo:+.4f}, {hi:+.4f}]"))
