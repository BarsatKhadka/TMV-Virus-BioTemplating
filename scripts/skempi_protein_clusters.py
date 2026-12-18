"""Re-bootstrap the SKEMPI arms with protein-level clusters (notes/adversarial_review.md H2).
Per-complex clustering treats complexes that share proteins as independent; this does not.
Clusterings: 'pdb' (original), 'component' (complexes connected by a shared protein name),
'target' (target-protein name), 'family' (MANUAL coarse families, assigned by the reviewer
agent from the Protein 1/2 names; a judgment, reported as such)."""
import json, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, "src")
from asmctx.analysis.stats import cluster_bootstrap_values as cb

d = pd.read_csv("data/skempi/skempi_v2.csv", sep=";", low_memory=False)
d["pdb"] = d["#Pdb"].str.split("_").str[0].str.lower()
files = {"mpnn": "skempi_arm", "esmif": "skempi_esmif", "mif": "skempi_mif", "v002": "skempi_v_48_002",
         "v030": "skempi_v_48_030", "soluble": "skempi_soluble"}
R = {k: pd.DataFrame(json.load(open(f"results/{v}.json"))) for k, v in files.items()}
base = R["mpnn"].copy()
FAM = {}
for fam, ids in {
    "cytokine-receptor": "1a22 1bp3 3mzg 1iar 1ktz 3s9d 4nkq 4rs1", "TCR-pMHC": "1ao7 1mi5 1oga 2bnr 3c60 4p23",
    "protease-inhibitor": "1cho 1ppf 1r0r 3sgb 2ftl 1eaw 1tm1 1dan 3bt1 1b41 1fss", "BLIP/beta-lactamase": "1jtd 1jtg 2g2u 3qhy",
    "antibody-antigen": "1jrh 1mhp 1vfb 2jel 3hfm 3ngb 3bn9 3nps 1gc1", "colicin": "1emv 2wpt", "Ras-effector": "1lfd 4g0n"}.items():
    for i in ids.split(): FAM[i] = fam

def norm(s): return re.sub(r"[^a-z0-9]", "", str(s).lower())
def tprot(r):
    s = d[d.pdb == r.pdb].iloc[0]; grp = s["#Pdb"].split("_")
    return s["Protein 1"] if r.target_chain in grp[1] else s["Protein 2"]
base["tp"] = base.apply(tprot, axis=1).map(norm)
base["fam"] = base.pdb.map(FAM).fillna(base.pdb)
par = {}
def f(x):
    par.setdefault(x, x)
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for p in base.pdb:
    s = d[d.pdb == p].iloc[0]; a, b = "N:" + norm(s["Protein 1"]), "N:" + norm(s["Protein 2"])
    par[f("P:" + p)] = f(a); par[f(a)] = f(b); par[f("P:" + p)] = f(b)
base["comp"] = [f("P:" + p) for p in base.pdb]
lab = base.set_index("pdb")[["comp", "tp", "fam"]]
out = {}
for arm, df in R.items():
    df = df.copy(); df["pdbc"] = df.pdb
    for c in ("comp", "tp", "fam"): df[c] = df.pdb.map(lab[c])
    for col, name in (("pdbc", "pdb"), ("comp", "component"), ("tp", "target"), ("fam", "family")):
        for key, expr in (("interface", df.drho_interface), ("non_interface", df.drho_noninterface),
                          ("paired", df.drho_interface - df.drho_noninterface)):
            ok = expr.notna() & np.isfinite(expr.astype(float))
            r = cb(expr[ok].tolist(), df.loc[ok, col].tolist(), n_boot=20000, seed=0)
            out[f"{arm}/{key}/{name}"] = {k: r[k] for k in ("mean", "ci_low", "ci_high", "n", "n_clusters")}
json.dump(out, open("results/skempi_protein_clusters.json", "w"), indent=2)
for arm in R:
    for name in ("pdb", "component", "target", "family"):
        r = out[f"{arm}/interface/{name}"]
        print(f"{arm:8s} interface {name:9s} {r['mean']:+.4f} [{r['ci_low']:+.4f},{r['ci_high']:+.4f}] cl={r['n_clusters']}")
