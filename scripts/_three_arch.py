"""Three architectures on identical SKEMPI complexes."""
import json, itertools
import numpy as np
from scipy.stats import spearmanr

A = {"ProteinMPNN (k=48)": "results/skempi_arm.json",
     "ESM-IF1 (global attn)": "results/skempi_esmif.json",
     "MIF (k=20)": "results/skempi_mif.json"}
D = {k: {r["pdb"]: r for r in json.load(open(v))} for k, v in A.items()}
ids = sorted(set.intersection(*[set(d) for d in D.values()]))
print(f"complexes common to all three: {len(ids)}\n")

iv = json.load(open("results/intervals.json"))
KEY = {"ProteinMPNN (k=48)": "skempi_mpnn_v020",
       "ESM-IF1 (global attn)": "skempi_esmif", "MIF (k=20)": "skempi_mif"}
print("interface drho:")
for k in A:
    kk = KEY[k]
    if kk in iv and "interface" in iv[kk]:
        s = iv[kk]["interface"]
        ex = s["ci_low"] > 0 or s["ci_high"] < 0
        print(f"  {k:22s} {s['mean']:+.4f} [{s['ci_low']:+.4f}, {s['ci_high']:+.4f}] "
              f"{'RESOLVED' if ex else 'not resolved'}")
    else:
        a = np.array([D[k][i]["drho_interface"] for i in ids], float)
        print(f"  {k:22s} {np.nanmean(a):+.4f} (interval pending regeneration)")

print("\nnon-interface drho (the 8c stratum):")
for k in A:
    a = np.array([D[k][i]["drho_noninterface"] for i in ids], float)
    print(f"  {k:22s} {np.nanmean(a):+.4f}")

print("\npairwise per-complex agreement on interface drho:")
for x, y in itertools.combinations(A, 2):
    a = np.array([D[x][i]["drho_interface"] for i in ids], float)
    b = np.array([D[y][i]["drho_interface"] for i in ids], float)
    m = np.isfinite(a) & np.isfinite(b)
    r = spearmanr(a[m], b[m]).correlation
    s = int(np.sum(np.sign(a[m]) == np.sign(b[m])))
    print(f"  {x:22s} vs {y:22s} rho={r:+.3f} sign {s}/{int(m.sum())}")

print("\nneighbour budget vs effect size:")
for k, budget in (("MIF (k=20)", 20), ("ESM-IF1 (global attn)", 30),
                  ("ProteinMPNN (k=48)", 48)):
    a = np.nanmean([D[k][i]["drho_interface"] for i in ids])
    print(f"  k={budget:3d}  interface drho {a:+.4f}   ({k})")
print("  NOTE: budget is confounded with every other architectural difference;")
print("  three points cannot separate k from design.")
