"""Registered in notes/tmv_heuristic_baseline_plan.md."""
import json, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from scipy.stats import hypergeom
from asmctx.structure import fetch, load_assembly, neighbourhood
from asmctx.structure.interface import classify
from benchmark_stratified import pick_target

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
d = pd.read_csv("results/tmv_landscape/landscape_all_2907.csv")
path = fetch("6sae", "data/structures", fmt="cif")
asm = load_assembly(path); target, n_nb = pick_target(asm)
cls = classify(path, neighbourhood(asm, target, n_nb))
dr = dict(zip(map(int, cls.resids), map(float, cls.rasa_alone - cls.rasa_complex)))
d["dburial"] = d.resid.map(dr)
d["h"] = d.dburial * (d.wt.map(KD) - d.mut.map(KD))
d["model_score"] = (d.s_sub_mpnn - d.s_asm_mpnn + d.s_sub_mif - d.s_asm_mif) / 2

rho = spearmanr(d.h, d.model_score).correlation
rng = np.random.default_rng(0); ids = d.resid.unique(); grp = {r: np.where(d.resid.to_numpy() == r)[0] for r in ids}
h, m = d.h.to_numpy(), d.model_score.to_numpy(); vals = []
for _ in range(20000):
    sel = np.concatenate([grp[r] for r in rng.choice(ids, len(ids))])
    vals.append(spearmanr(h[sel], m[sel]).correlation)
ci = [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]

top_h = set(d.nlargest(95, "h").index); s1 = set(d[d.set1].index)
ov = len(top_h & s1); null = 95 * 95 / len(d)
p = float(hypergeom.sf(ov - 1, len(d), 95, 95))
top_m = set(d.nlargest(95, "model_score").index)
out = {"rho_h_vs_model": float(rho), "rho_ci_low": ci[0], "rho_ci_high": ci[1],
       "top95_overlap_with_set1": ov, "overlap_fraction": ov / 95, "overlap_null_expected": null,
       "hypergeom_p": p, "top95_model_overlap_with_set1": len(top_m & s1),
       "set1_median_h_percentile": float((d.h.rank(pct=True)[d.set1]).median())}
print(json.dumps(out, indent=1))
json.dump(out, open("results/tmv_heuristic_baseline.json", "w"), indent=2)
