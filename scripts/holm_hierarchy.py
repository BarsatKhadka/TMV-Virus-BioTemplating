"""Replacement for the 84-intervals-vs-4.2 multiplicity argument (adversarial review H5).
DECLARED AFTER THE RESULTS EXISTED: this is a corrected framing, not a pre-registration.

Tier A (primary, one test per dataset/endpoint):
  A1  ProteinGym, ProteinMPNN, paired interface-minus-non-interface contrast (cluster = UniProt)
  A2  SKEMPI, ProteinMPNN, interface drho (cluster = protein-name connected component)
Tier B (cross-architecture, secondary):
  B1  ProteinGym, ESM-IF1, paired contrast      B2  SKEMPI, ESM-IF1, interface
  B3  SKEMPI, MIF, interface
Test: two-sided sign-flip permutation on cluster means (exact if <=20 clusters, else 200000
draws, seed 0). Holm adjustment over all five. Interface-only ProteinGym rows are components of
A1/B1 and are not separately tested."""
import json, re, sys
import numpy as np, pandas as pd
from itertools import product

def signflip_p(values, clusters, seed=0, n_mc=200000):
    s = pd.Series(values, dtype=float).groupby(pd.Series(clusters).astype(str).values).mean().to_numpy()
    obs = abs(s.mean()); k = len(s)
    if k <= 20:
        signs = np.array(list(product([-1, 1], repeat=k)))
        return float((np.abs((signs * s).mean(axis=1)) >= obs - 1e-12).mean()), k, float(s.mean())
    rng = np.random.default_rng(seed)
    sg = rng.choice([-1, 1], size=(n_mc, k))
    return float(((np.abs((sg * s).mean(axis=1)) >= obs - 1e-12).sum() + 1) / (n_mc + 1)), k, float(s.mean())

def pg_paired(path):
    d = pd.DataFrame(json.load(open(path)))
    d["par"] = d.drho_interface - d.drho_noninterface
    d = d[d.par.notna()]
    return d.par, d.cluster

d = pd.read_csv("data/skempi/skempi_v2.csv", sep=";", low_memory=False); d["pdb"] = d["#Pdb"].str.split("_").str[0].str.lower()
def norm(s): return re.sub(r"[^a-z0-9]", "", str(s).lower())
par = {}
def f(x):
    par.setdefault(x, x)
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
def sk(path):
    df = pd.DataFrame(json.load(open(path))); df = df[df.drho_interface.notna()]
    for p in df.pdb:
        s = d[d.pdb == p].iloc[0]; a, b = "N:" + norm(s["Protein 1"]), "N:" + norm(s["Protein 2"])
        par[f("P:" + p)] = f(a); par[f(a)] = f(b); par[f("P:" + p)] = f(b)
    return df.drho_interface, [f("P:" + p) for p in df.pdb]

tests = {"A1 ProteinGym MPNN paired": pg_paired("results/benchmark_combined.json"),
         "A2 SKEMPI MPNN interface": sk("results/skempi_arm.json"),
         "B1 ProteinGym ESM-IF1 paired": pg_paired("results/benchmark_stratified_esmif.json"),
         "B2 SKEMPI ESM-IF1 interface": sk("results/skempi_esmif.json"),
         "B3 SKEMPI MIF interface": sk("results/skempi_mif.json")}
rows = {}
for name, (v, c) in tests.items():
    p, k, m = signflip_p(list(v), list(c)); rows[name] = {"p_raw": p, "n_clusters": k, "mean": m}
order = sorted(rows, key=lambda n: rows[n]["p_raw"]); m = len(order); run = 0.0
for i, n in enumerate(order):
    run = max(run, min(1.0, (m - i) * rows[n]["p_raw"])); rows[n]["p_holm"] = run
for n in tests:
    r = rows[n]; print(f"{n:34s} mean {r['mean']:+.4f} clusters {r['n_clusters']:2d}  p_raw {r['p_raw']:.5f}  p_holm {r['p_holm']:.5f}  {'SURVIVES' if r['p_holm'] < 0.05 else 'does not survive'}")
json.dump(rows, open("results/holm_hierarchy.json", "w"), indent=2)
