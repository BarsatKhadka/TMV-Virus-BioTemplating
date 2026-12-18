"""Registered analysis of notes/slot_matched_decoy_plan.md."""
import json, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, "src")
from asmctx.analysis.stats import cluster_bootstrap_values as cb

def ci(v, c):
    r = cb([float(x) for x in v], list(c), n_boot=20000, seed=0)
    return {k: r[k] for k in ("mean", "ci_low", "ci_high", "n", "n_clusters")}
def show(tag, r): print(f"  {tag:34s} {r['mean']:+.4f} [{r['ci_low']:+.4f},{r['ci_high']:+.4f}] n={r['n']} cl={r['n_clusters']}")
out = {}

# ProteinGym
pg = pd.DataFrame(json.load(open("results/decoy_control_slot.json")))
ratio = float((pg.slots_decoy / pg.slots_native).mean())
valid = ratio >= 0.80
print(f"PROTEINGYM n={len(pg)}  mean decoy/native foreign slots = {ratio:.3f}  valid(>=0.80)={valid}")
out["proteingym"] = {"slot_ratio": ratio, "valid": bool(valid), "n": len(pg)}
for k, v in (("native_vs_subunit", pg.drho_interface_native), ("decoy_vs_subunit", pg.drho_interface_decoy),
             ("native_minus_decoy", pg.native_minus_decoy)):
    ok = v.notna(); out["proteingym"][k] = ci(v[ok], pg.cluster[ok]); show("PG " + k, out["proteingym"][k])

# SKEMPI
sk = pd.DataFrame(json.load(open("results/skempi_decoy_slot.json")))
sk = sk[sk.drho_interface.notna() & sk.drho_interface_decoy.notna()]
ratio = float((sk.slots_decoy / sk.slots_native).mean()); valid = ratio >= 0.80
print(f"SKEMPI n={len(sk)}  mean decoy/native foreign slots = {ratio:.3f}  valid(>=0.80)={valid}")
out["skempi"] = {"slot_ratio": ratio, "valid": bool(valid), "n": len(sk)}
d = pd.read_csv("data/skempi/skempi_v2.csv", sep=";", low_memory=False); d["pdb"] = d["#Pdb"].str.split("_").str[0].str.lower()
def norm(s): return re.sub(r"[^a-z0-9]", "", str(s).lower())
par = {}
def f(x):
    par.setdefault(x, x)
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for p in sk.pdb:
    s = d[d.pdb == p].iloc[0]; a, b = "N:" + norm(s["Protein 1"]), "N:" + norm(s["Protein 2"])
    par[f("P:" + p)] = f(a); par[f(a)] = f(b); par[f("P:" + p)] = f(b)
sk["comp"] = [f("P:" + p) for p in sk.pdb]
for name, col in (("pdb", "pdb"), ("component", "comp")):
    for k, v in (("native_vs_subunit", sk.drho_interface), ("decoy_vs_subunit", sk.drho_interface_decoy),
                 ("native_minus_decoy", sk.drho_interface - sk.drho_interface_decoy)):
        key = f"{k}/{name}"; out["skempi"][key] = ci(v, sk[col]); show(f"SK {key}", out["skempi"][key])
json.dump(out, open("results/slot_decoy_analysis.json", "w"), indent=2)
