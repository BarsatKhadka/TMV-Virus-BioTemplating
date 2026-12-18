"""Vanilla vs soluble checkpoint on identical SKEMPI complexes."""
import json
import numpy as np
from scipy.stats import spearmanr

v = {r["pdb"]: r for r in json.load(open("results/skempi_arm.json"))}
s = {r["pdb"]: r for r in json.load(open("results/skempi_soluble.json"))}
ids = sorted(set(v) & set(s))
print(f"complexes in common: {len(ids)}\n")
print(f"{'stratum':16s} {'vanilla':>20s} {'soluble':>20s} {'diff':>8s}")
for k, lab in (("drho_global", "global"), ("drho_interface", "interface"),
               ("drho_noninterface", "non-interface")):
    a = np.array([v[i][k] for i in ids], dtype=float)
    b = np.array([s[i][k] for i in ids], dtype=float)
    m = np.isfinite(a) & np.isfinite(b)
    print(f"{lab:16s} {np.nanmean(a):+19.4f} {np.nanmean(b):+19.4f} "
          f"{abs(np.nanmean(a)-np.nanmean(b)):8.4f}")
    rho = spearmanr(a[m], b[m]).correlation
    sign = int(np.sum(np.sign(a[m]) == np.sign(b[m])))
    print(f"{'':16s} per-complex agreement rho={rho:+.3f}, "
          f"sign {sign}/{int(m.sum())}")
