"""Does the interface effect depend on unverified assembly assignments?"""
import json
import sys
from pathlib import Path
sys.path.insert(0, "src")
import numpy as np
from asmctx.analysis.stats import cluster_bootstrap_values

prov = {r["pdb"]: r["assembly1_details"]
        for r in json.load(open("results/assembly_provenance.json"))["rows"]}
corr = {p for p, d in prov.items() if d == "author_and_software_defined_assembly"}

def block(name, rows, key_pdb, key_val, key_cl):
    out = {}
    for lab, sel in (("software-corroborated", lambda p: p in corr),
                     ("author-only or software-only", lambda p: p in prov and p not in corr)):
        v = [(r[key_val], r[key_cl]) for r in rows
             if sel(str(r[key_pdb]).lower()) and r.get(key_val) is not None
             and np.isfinite(r[key_val])]
        if len(v) < 3:
            continue
        st = cluster_bootstrap_values([a for a, _ in v], [b for _, b in v],
                                      n_boot=20000, seed=0)
        out[lab] = {k: st[k] for k in ("mean", "ci_low", "ci_high", "n", "n_clusters")}
        ex = st["ci_low"] > 0 or st["ci_high"] < 0
        print(f"  {name:22s} {lab:30s} {st['mean']:+.4f} "
              f"[{st['ci_low']:+.4f},{st['ci_high']:+.4f}] {st['n_clusters']:2d}cl "
              f"{'RESOLVED' if ex else 'not resolved'}")
    return out

res = {}
pg = json.load(open("results/benchmark_combined.json"))
res["proteingym_mpnn_interface"] = block("ProteinGym MPNN", pg, "pdb_id",
                                         "drho_interface", "cluster")
sk = json.load(open("results/skempi_arm.json"))
for r in sk:
    r["cluster"] = r["pdb"]
res["skempi_mpnn_interface"] = block("SKEMPI MPNN", sk, "pdb",
                                     "drho_interface", "cluster")
iv = json.loads(Path("results/intervals.json").read_text())
iv["provenance_robustness"] = res
Path("results/intervals.json").write_text(json.dumps(iv, indent=2, default=float))
print("wrote provenance_robustness into results/intervals.json")
