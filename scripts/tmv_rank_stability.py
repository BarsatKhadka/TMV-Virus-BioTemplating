"""POST HOC (not registered): is the continuous ranking steadier than the hard-cutoff sets?"""
import json
import pandas as pd
from scipy.stats import spearmanr
A = pd.read_csv("results/tmv_landscape/landscape_all_2907.csv").set_index("mutation")
B = pd.read_csv("results/tmv_landscape_4udv/landscape_all_2907.csv").set_index("mutation").loc[A.index]
out = {}
for col, name in (("set1_rank_score", "disruption score"), ("set2_rank_score", "preservation score"), ("set3_rank_score", "Pd compatibility score")):
    rho = spearmanr(A[col], B[col]).correlation
    n = {"set1_rank_score": 95, "set2_rank_score": 99, "set3_rank_score": 37}[col]
    ov = len(set(A[col].nlargest(n).index) & set(B[col].nlargest(n).index))
    out[col] = {"spearman_6sae_vs_4udv": float(rho), "top_n": n, "top_n_overlap": ov, "top_n_overlap_fraction": ov / n}
    print(f"{name}: rho {rho:+.3f}; top-{n} overlap {ov}/{n}")
json.dump(out, open("results/tmv_rank_stability.json", "w"), indent=2)
