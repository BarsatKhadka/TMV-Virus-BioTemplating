import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, "src")
from asmctx.analysis.stats import cluster_bootstrap_values

rows = json.load(open("results/benchmark_combined.json"))
df = pd.DataFrame(rows)
sets = pd.read_csv("results/study_sets.csv")[["DMS_id","study_set","oligomeric_count"]]
df = df.merge(sets, on="DMS_id", how="left")

def boot(v, cl, label):
    v = pd.Series(v).astype(float); m = v.notna()
    v, cl = v[m].tolist(), list(pd.Series(cl)[m])
    if len(v) < 3:
        print(f"  {label:34s} n={len(v)} (too few)"); return
    cb = cluster_bootstrap_values(v, cl, n_boot=5000)
    star = " *" if (cb['ci_low']>0 or cb['ci_high']<0) else "  "
    print(f"  {label:34s} n={cb['n']:2d} cl={cb['n_clusters']:2d}  "
          f"{cb['mean']:+.4f} [{cb['ci_low']:+.4f},{cb['ci_high']:+.4f}]{star}")

print("=== HOMOMER vs HETEROMER: interface drho ===")
for s, g in df.groupby("study_set"):
    boot(g.drho_interface, g.cluster, f"{s} interface")
    boot(g.drho_global, g.cluster, f"{s} global")
    print()

print("=== paired interface - non-interface, by set ===")
for s, g in df.groupby("study_set"):
    d = (g.drho_interface - g.drho_noninterface)
    boot(d, g.cluster, f"{s}")

print("\n=== does assembly size matter? (interface drho) ===")
df["size"] = pd.cut(df.oligomeric_count, [1,2,5,1000],
                    labels=["dimer","3-5","6+"])
for s, g in df.groupby("size", observed=True):
    boot(g.drho_interface, g.cluster, f"{s} subunits")

print("\n=== by endpoint (interface drho) ===")
for s, g in df.groupby("endpoint"):
    boot(g.drho_interface, g.cluster, s)

print("\n=== within-protein endpoint sign flips ===")
for acc, g in df.groupby("cluster"):
    if len(g) > 1 and g.drho_interface.notna().sum() > 1:
        v = g.drho_interface.dropna()
        if v.min() < 0 < v.max():
            print(f"  {acc}:")
            for _, r in g.iterrows():
                print(f"     {r.DMS_id[:46]:46s} {r.endpoint:18s} "
                      f"iface={r.drho_interface:+.4f}")
