"""Stratified analysis of whatever the ESM-IF1 run saved before being killed.

Reads only; starts no job. The run was stopped by host memory pressure at
assay 63 of 70, having flushed 36 completed assays.
"""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, "src")
from asmctx.analysis.stats import cluster_bootstrap_values

e = pd.DataFrame(json.load(open("results/benchmark_stratified_esmif.json")))
m = pd.DataFrame(json.load(open("results/benchmark_combined.json")))
sets = pd.read_csv("results/study_sets.csv")[["DMS_id","study_set","oligomeric_count"]]
e = e.merge(sets, on="DMS_id", how="left")

def boot(v, c):
    p = pd.DataFrame({"v": pd.Series(list(v), dtype="float64"),
                      "c": pd.Series([str(x) for x in c], dtype=object)}).dropna(subset=["v"])
    if len(p) < 3: return None
    return cluster_bootstrap_values(p.v.tolist(), p.c.tolist(), n_boot=5000)

print(f"ESM-IF1: {len(e)} assays saved, {e.cluster.nunique()} clusters\n")
print("=== ESM-IF1 stratified ===")
for col, name in (("drho_global","global"),("drho_interface","INTERFACE"),
                  ("drho_noninterface","non-interface")):
    cb = boot(e[col], e.cluster)
    if not cb: continue
    ex = (cb["ci_low"]>0) or (cb["ci_high"]<0)
    print(f"  {name:14s} n={cb['n']:2d} cl={cb['n_clusters']:2d}  "
          f"{cb['mean']:+.4f} [{cb['ci_low']:+.4f},{cb['ci_high']:+.4f}]  excl0={ex}")

both = e.dropna(subset=["drho_interface","drho_noninterface"])
d = both.drho_interface - both.drho_noninterface
cb = boot(d, both.cluster)
ex = (cb["ci_low"]>0) or (cb["ci_high"]<0)
print(f"\n  PAIRED iface-noniface  n={cb['n']} cl={cb['n_clusters']}  "
      f"{cb['mean']:+.4f} [{cb['ci_low']:+.4f},{cb['ci_high']:+.4f}]  excl0={ex}")
print(f"  interface larger in {int((d>0).sum())}/{len(d)}")

# Same assays, both models
j = e.merge(m[["DMS_id","drho_interface","drho_global"]], on="DMS_id",
            suffixes=("_esm","_mpnn"))
print(f"\n=== head-to-head on the {len(j)} assays both models scored ===")
for col, name in (("drho_global","global"),("drho_interface","interface")):
    a = boot(j[f"{col}_mpnn"], j.cluster); b = boot(j[f"{col}_esm"], j.cluster)
    print(f"  {name:10s} ProteinMPNN {a['mean']:+.4f} [{a['ci_low']:+.4f},{a['ci_high']:+.4f}]")
    print(f"  {name:10s} ESM-IF1     {b['mean']:+.4f} [{b['ci_low']:+.4f},{b['ci_high']:+.4f}]")
ji = j.dropna(subset=["drho_interface_esm","drho_interface_mpnn"])
if len(ji) > 3:
    r = ji.drho_interface_esm.corr(ji.drho_interface_mpnn, method="spearman")
    print(f"\n  per-assay interface drho agreement between models: rho={r:+.3f} n={len(ji)}")
    print(f"  same sign in {int((np.sign(ji.drho_interface_esm)==np.sign(ji.drho_interface_mpnn)).sum())}/{len(ji)}")

print("\n=== ESM-IF1 interface drho by assembly size ===")
e["size"] = pd.cut(e.oligomeric_count,[1,2,5,1000],labels=["2","3-5","6+"])
for s,g in e.groupby("size", observed=True):
    cb = boot(g.drho_interface, g.cluster)
    if cb:
        ex = (cb["ci_low"]>0) or (cb["ci_high"]<0)
        print(f"  {s:4s} n={cb['n']:2d} {cb['mean']:+.4f} "
              f"[{cb['ci_low']:+.4f},{cb['ci_high']:+.4f}] excl0={ex}")
