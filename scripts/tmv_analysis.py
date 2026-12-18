"""Statistics and the candidate table for the TMV application."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

LIG = set("DCTE")  # see tmv_application.PD_LIGANDS
out = {}
rows = {m: json.loads(Path(f"results/tmv_{m}.json").read_text())
        for m in ("mpnn", "mif") if Path(f"results/tmv_{m}.json").exists()}

for m, rr in rows.items():
    rr = [r for r in rr if r["rho_subunit_vs_neighbourhood"] == r["rho_subunit_vs_neighbourhood"]]
    i = [r["rho_subunit_vs_neighbourhood"] for r in rr if r["interface"]]
    n = [r["rho_subunit_vs_neighbourhood"] for r in rr if not r["interface"]]
    u, p = mannwhitneyu(i, n, alternative="less")  # interface MORE perturbed => lower rho
    out[m] = {"n_positions": len(rr), "n_interface": len(i),
              "median_rho_interface": float(np.median(i)),
              "median_rho_noninterface": float(np.median(n)),
              "mannwhitney_p_interface_more_perturbed": float(p),
              "n_disagree_best": sum(1 for r in rr if not r["representations_agree_on_best"])}
    print(f"\n{m.upper()}  ({len(rr)} positions, {len(i)} interface)")
    print(f"  median rank corr, interface      {np.median(i):+.3f}")
    print(f"  median rank corr, non-interface  {np.median(n):+.3f}")
    print(f"  interface more perturbed, Mann-Whitney one-sided p = {p:.2g}")

if len(rows) == 2:
    a = {r["resid"]: r for r in rows["mpnn"]}
    b = {r["resid"]: r for r in rows["mif"]}
    ids = sorted(set(a) & set(b))
    va = [a[i]["rho_subunit_vs_neighbourhood"] for i in ids]
    vb = [b[i]["rho_subunit_vs_neighbourhood"] for i in ids]
    m = [x == x and y == y for x, y in zip(va, vb)]
    rho = spearmanr([x for x, k in zip(va, m) if k],
                    [y for y, k in zip(vb, m) if k]).correlation
    out["cross_architecture_rho_per_position"] = float(rho)
    print(f"\nper-position agreement between architectures: rho = {rho:+.3f}")

    # Candidates: both architectures disagree on the best residue AND Pd-relevant
    cand = [i for i in ids
            if not a[i]["representations_agree_on_best"]
            and not b[i]["representations_agree_on_best"]
            and any(r[k] in LIG for r in (a[i], b[i])
                    for k in ("best_subunit", "best_pair", "best_neighbourhood"))]
    out["candidates_both_models"] = cand
    print(f"\npositions flagged by BOTH architectures and Pd-ligand relevant: "
          f"{len(cand)}")
    for i in cand[:14]:
        print(f"  {a[i]['wt']}{i:<4d} {str(a[i]['loc']):8s} "
              f"mpnn sub->asm {a[i]['best_subunit']}->{a[i]['best_neighbourhood']}  "
              f"mif {b[i]['best_subunit']}->{b[i]['best_neighbourhood']}")

Path("results/tmv_analysis.json").write_text(json.dumps(out, indent=2, default=float))
print("\nwrote results/tmv_analysis.json")
