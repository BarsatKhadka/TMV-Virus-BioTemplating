"""Does assembly context shift TMV preferences the way burial predicts?

Both models' isolated-subunit preference is enriched for charged residues and
their assembly preference for hydrophobics. If that shift is real it should be
specific to interface positions, since those are the ones the assembly buries,
and absent at non-interface positions. That is a falsifiable direction, not a
restatement of the rank-correlation result.
"""
import json
from pathlib import Path
import numpy as np
from scipy.stats import fisher_exact

CHARGED = set("DEKR")
HYDROPHOBIC = set("AVLIMFWC")

out = {}
for m in ("mpnn", "mif"):
    p = Path(f"results/tmv_{m}.json")
    if not p.exists():
        continue
    rows = json.loads(p.read_text())
    blk = {}
    for grp, sel in (("interface", lambda r: r["interface"]),
                     ("non_interface", lambda r: not r["interface"])):
        rr = [r for r in rows if sel(r)]
        # positions moving charged -> hydrophobic from subunit to assembly
        c2h = sum(1 for r in rr if r["best_subunit"] in CHARGED
                  and r["best_neighbourhood"] in HYDROPHOBIC)
        h2c = sum(1 for r in rr if r["best_subunit"] in HYDROPHOBIC
                  and r["best_neighbourhood"] in CHARGED)
        blk[grp] = {"n": len(rr), "charged_to_hydrophobic": c2h,
                    "hydrophobic_to_charged": h2c,
                    "net": c2h - h2c}
        print(f"{m:5s} {grp:14s} n={len(rr):3d}  charged->hydrophobic {c2h:3d}  "
              f"hydrophobic->charged {h2c:3d}  net {c2h-h2c:+d}")
    i, n = blk["interface"], blk["non_interface"]
    # is the charged->hydrophobic shift enriched at interfaces?
    table = [[i["charged_to_hydrophobic"], i["n"] - i["charged_to_hydrophobic"]],
             [n["charged_to_hydrophobic"], n["n"] - n["charged_to_hydrophobic"]]]
    odds, pv = fisher_exact(table, alternative="greater")
    blk["fisher_interface_enrichment"] = {"odds_ratio": float(odds), "p": float(pv)}
    print(f"      Fisher, charged->hydrophobic enriched at interface: "
          f"OR={odds:.2f} p={pv:.3g}\n")
    out[m] = blk

Path("results/tmv_chemistry.json").write_text(json.dumps(out, indent=2, default=float))
print("wrote results/tmv_chemistry.json")
