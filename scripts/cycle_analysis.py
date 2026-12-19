"""Analysis of notes/stab_ddg_comparison_plan.md (frozen at a2fd0e6)."""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, "src")
from asmctx.analysis.stats import cluster_bootstrap_values as cb
d = pd.DataFrame(json.load(open("results/skempi_cycle.json")))
d = d[d.rho_cycle_iface.notna()]
cl = json.load(open("results/skempi_protein_clusters.json"))
out = {}
def ci(v, c):
    r = cb([float(x) for x in v], list(c), n_boot=20000, seed=0)
    return {k: r[k] for k in ("mean", "ci_low", "ci_high", "n", "n_clusters")}
for tag, a, b in (("cycle_minus_complex_iface", "rho_cycle_iface", "rho_cpx_iface"),
                  ("complex_minus_sub_iface", "rho_cpx_iface", "rho_sub_iface"),
                  ("cycle_minus_sub_iface", "rho_cycle_iface", "rho_sub_iface"),
                  ("cycle_minus_complex_all", "rho_cycle", "rho_cpx")):
    m = d[a].notna() & d[b].notna()
    r = ci((d[a] - d[b])[m], d.pdb[m]); out[tag] = r
    print(f"{tag:28s} {r['mean']:+.4f} [{r['ci_low']:+.4f},{r['ci_high']:+.4f}] n={r['n']}")
for c in ("rho_sub_iface", "rho_cpx_iface", "rho_cycle_iface"):
    print(f"mean {c}: {d[c].mean():+.4f}")
    out["mean_" + c] = float(d[c].mean())
json.dump(out, open("results/cycle_analysis.json", "w"), indent=2)
