"""Head-to-head on the identical 40 assays, now that both models are complete."""
import json, sys
sys.path.insert(0, "src")
import numpy as np
from scipy.stats import spearmanr
from asmctx.analysis.stats import cluster_bootstrap_values

m = {r["DMS_id"]: r for r in json.load(open("results/benchmark_combined.json"))}
e = {r["DMS_id"]: r for r in json.load(open("results/benchmark_stratified_esmif.json"))}
ids = sorted(set(m) & set(e))
print("assays in common: {}\n".format(len(ids)))

def show(nm, r, extra=""):
    star = "RESOLVED" if (r["ci_low"] > 0 or r["ci_high"] < 0) else "not resolved"
    print("  {:12s} {:+.4f} [{:+.4f}, {:+.4f}]  {:2d}cl  {}{}".format(
        nm, r["mean"], r["ci_low"], r["ci_high"], r["n_clusters"], star, extra))

for key, label in (("drho_global", "global"), ("drho_interface", "interface"),
                   ("drho_noninterface", "non-interface")):
    print(label + ":")
    for nm, d in (("ProteinMPNN", m), ("ESM-IF1", e)):
        v = [d[i][key] for i in ids]
        cl = [d[i]["cluster"] for i in ids]
        show(nm, cluster_bootstrap_values(v, cl, n_boot=20000, seed=0))
    print()

print("paired (interface - non-interface), within assay:")
for nm, d in (("ProteinMPNN", m), ("ESM-IF1", e)):
    v, cl = [], []
    for i in ids:
        a, b = d[i]["drho_interface"], d[i]["drho_noninterface"]
        if np.isfinite(a) and np.isfinite(b):
            v.append(a - b); cl.append(d[i]["cluster"])
    pos = sum(1 for x in v if x > 0)
    show(nm, cluster_bootstrap_values(v, cl, n_boot=20000, seed=0),
         "  interface better {}/{}".format(pos, len(v)))

print("\nper-assay agreement on interface drho:")
a = np.array([m[i]["drho_interface"] for i in ids])
b = np.array([e[i]["drho_interface"] for i in ids])
k = np.isfinite(a) & np.isfinite(b)
rho, p = spearmanr(a[k], b[k])
sign = int(np.sum(np.sign(a[k]) == np.sign(b[k])))
print("  Spearman rho = {:+.3f} (p={:.4f}) over n={}".format(rho, p, int(k.sum())))
print("  sign agreement {}/{}".format(sign, int(k.sum())))
print("  point estimates: MPNN {:+.4f}  ESM-IF1 {:+.4f}  difference {:.4f}".format(
    a[k].mean(), b[k].mean(), abs(a[k].mean() - b[k].mean())))
