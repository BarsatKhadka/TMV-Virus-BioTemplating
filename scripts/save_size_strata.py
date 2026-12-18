"""Regenerate the size-stratum intervals under the single-seed path.

notes/traceability.md records five subgroup bounds reproducing only to ~0.001
because the original analyses did not all fix the same bootstrap seed. Four are
size-stratum bounds, from `_split_analysis.py`, which ran `n_boot=5000` with no
seed. This repeats that stratification under seed 0 and 20000 resamples, the
same path as the rest of results/intervals.json.

The stratifying quantity is `oligomeric_count` from results/study_sets.csv --
the annotated oligomeric state -- binned by pd.cut([1,2,5,1000]) exactly as the
original did. A first version of this script instead counted chains in a built
neighbourhood context, which is a DIFFERENT quantity (contact-limited rather
than annotated) and produced visibly different strata: ProteinMPNN 3-5 came out
+0.0103 against the paper's +0.0661. That was my error, not a discrepancy in the
paper, and it is recorded here because the two definitions are easy to confuse
and the wrong one looks plausible.
"""
import json
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, "src")
from asmctx.analysis.stats import cluster_bootstrap_values

SETS = pd.read_csv("results/study_sets.csv")[["DMS_id", "oligomeric_count"]]
ARMS = {"proteingym_mpnn": "results/benchmark_combined.json",
        "proteingym_esmif": "results/benchmark_stratified_esmif.json"}

res = {}
for name, path in ARMS.items():
    df = pd.DataFrame(json.loads(Path(path).read_text()))
    if "DMS_id" not in df or "drho_interface" not in df:
        print(f"{name}: skipped (no DMS_id/drho_interface)")
        continue
    df = df.merge(SETS, on="DMS_id", how="left")
    df["size"] = pd.cut(df.oligomeric_count, [1, 2, 5, 1000],
                        labels=["dimer", "3-5", "6+"])
    block = {}
    for s, g in df.groupby("size", observed=True):
        v = pd.Series(g.drho_interface).astype(float)
        m = v.notna()
        vals, cl = v[m].tolist(), list(pd.Series(g.cluster)[m])
        if len(vals) < 3:
            continue
        st = cluster_bootstrap_values(vals, cl, n_boot=20000, seed=0)
        block[str(s)] = {"mean": st["mean"], "ci_low": st["ci_low"],
                         "ci_high": st["ci_high"], "n": st["n"],
                         "n_clusters": st["n_clusters"]}
    res[name] = block
    print(f"\n{name}:")
    for b, st in block.items():
        print(f"  {b:6s} {st['mean']:+.4f} [{st['ci_low']:+.4f}, {st['ci_high']:+.4f}]"
              f"  n={st['n']} {st['n_clusters']}cl")

p = Path("results/intervals.json")
cur = json.loads(p.read_text())
cur["size_strata"] = res
p.write_text(json.dumps(cur, indent=2, default=float))
print("\nwrote size_strata into results/intervals.json")
