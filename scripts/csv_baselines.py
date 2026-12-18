"""Zero-shot context-aware score vs FoldX / FlexddG / ESM ensemble / GearBind,
scored on identical mutations and identical labels from interface_ddg_v1.csv.

DESCRIPTIVE: no hypothesis was registered for this comparison. Caveats are
carried into the paper: the baselines' training / out-of-fold status is not
documented in the file; GearBind is a trained model; and only complexes whose
numbering could be aligned to the structure (wild-type assertion) are included.
"""
import json
import sys
from pathlib import Path
sys.path.insert(0, "src")
import numpy as np
from asmctx.analysis.stats import cluster_bootstrap_values

R = json.load(open("results/skempi_csv_arm.json"))
print(f"{len(R)} complexes scored; offsets applied in "
      f"{sum(1 for r in R if r.get('offset'))}")
names = ["ours_complex", "ours_subunit", "FoldX", "FlexddG", "ESM_ensemble", "GearBind"]
out = {"n_complexes": len(R), "n_offset_recovered": sum(1 for r in R if r.get("offset")),
       "strata": {}}
for stratum, suf in (("global", ""), ("interface", "_interface")):
    print(f"\n{stratum}: per-complex rho with the measured ddG (positive = predictor agrees)")
    out["strata"][stratum] = {}
    for nm in names:
        v = [(r["rho_" + nm + suf], r["pdb"]) for r in R
             if r.get("rho_" + nm + suf) is not None and np.isfinite(r["rho_" + nm + suf])]
        st = cluster_bootstrap_values([a for a, _ in v], [b for _, b in v], n_boot=20000, seed=0)
        out["strata"][stratum][nm] = {k: st[k] for k in ("mean", "ci_low", "ci_high", "n_clusters")}
        print(f"  {nm:14s} {st['mean']:+.4f} [{st['ci_low']:+.4f},{st['ci_high']:+.4f}] {st['n_clusters']}cl")
    print("  paired, ours_complex minus each baseline (same complexes):")
    for nm in names[1:]:
        d = [(r["rho_ours_complex" + suf] - r["rho_" + nm + suf], r["pdb"]) for r in R
             if all(np.isfinite(r.get(k + suf, np.nan)) for k in ("rho_ours_complex", "rho_" + nm))]
        st = cluster_bootstrap_values([a for a, _ in d], [b for _, b in d], n_boot=20000, seed=0)
        ex = st["ci_low"] > 0 or st["ci_high"] < 0
        out["strata"][stratum]["diff_vs_" + nm] = {k: st[k] for k in ("mean", "ci_low", "ci_high", "n_clusters")}
        print(f"    - {nm:13s} {st['mean']:+.4f} [{st['ci_low']:+.4f},{st['ci_high']:+.4f}] "
              f"{'EXCLUDES ZERO' if ex else 'includes zero'}")
iv = json.loads(Path("results/intervals.json").read_text())
iv["csv_baselines"] = out
Path("results/intervals.json").write_text(json.dumps(iv, indent=2, default=float))
