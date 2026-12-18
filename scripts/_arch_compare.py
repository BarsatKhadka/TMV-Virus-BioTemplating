"""ProteinMPNN vs ESM-IF1 on identical SKEMPI complexes -- the arm where both
have the power to resolve."""
import json
import numpy as np
from scipy.stats import spearmanr

m = {r["pdb"]: r for r in json.load(open("results/skempi_arm.json"))}
e = {r["pdb"]: r for r in json.load(open("results/skempi_esmif.json"))}
ids = sorted(set(m) & set(e))
print(f"complexes in common: {len(ids)}\n")
iv = json.load(open("results/intervals.json"))
for k, lab in (("drho_global", "global"), ("drho_interface", "interface"),
               ("drho_noninterface", "non_interface")):
    a = np.array([m[i][k] for i in ids], float)
    b = np.array([e[i][k] for i in ids], float)
    msk = np.isfinite(a) & np.isfinite(b)
    rho = spearmanr(a[msk], b[msk]).correlation
    sign = int(np.sum(np.sign(a[msk]) == np.sign(b[msk])))
    print(f"{lab}:")
    for nm, arm in (("ProteinMPNN", "skempi_mpnn_v020"), ("ESM-IF1", "skempi_esmif")):
        s = iv[arm][lab]
        ex = s["ci_low"] > 0 or s["ci_high"] < 0
        print(f"  {nm:12s} {s['mean']:+.4f} [{s['ci_low']:+.4f}, {s['ci_high']:+.4f}] "
              f"{s['n_clusters']:2d}cl  {'RESOLVED' if ex else 'not resolved'}")
    print(f"  per-complex rho={rho:+.3f}  sign {sign}/{int(msk.sum())}\n")

a = np.array([m[i]["drho_interface"] for i in ids], float)
b = np.array([e[i]["drho_interface"] for i in ids], float)
k = np.isfinite(a) & np.isfinite(b)
print(f"interface point estimates: MPNN {a[k].mean():+.4f}  "
      f"ESM-IF1 {b[k].mean():+.4f}  difference {abs(a[k].mean()-b[k].mean()):.4f}")
print("\nfor contrast, the ProteinGym arm (section 3.2c):")
pg_m = json.load(open("results/intervals.json"))["proteingym_mpnn"]["interface"]
pg_e = json.load(open("results/intervals.json"))["proteingym_esmif"]["interface"]
print(f"  ProteinMPNN {pg_m['mean']:+.4f} [{pg_m['ci_low']:+.4f}, {pg_m['ci_high']:+.4f}] RESOLVED")
print(f"  ESM-IF1     {pg_e['mean']:+.4f} [{pg_e['ci_low']:+.4f}, {pg_e['ci_high']:+.4f}] not resolved")
w_pg = pg_e["ci_high"] - pg_e["ci_low"]
w_sk = iv["skempi_esmif"]["interface"]["ci_high"] - iv["skempi_esmif"]["interface"]["ci_low"]
print(f"\nESM-IF1 interval width: ProteinGym {w_pg:.4f}, SKEMPI {w_sk:.4f}")
print(f"effect/width ratio: ProteinGym {pg_e['mean']/w_pg:.2f}, "
      f"SKEMPI {iv['skempi_esmif']['interface']['mean']/w_sk:.2f}")
