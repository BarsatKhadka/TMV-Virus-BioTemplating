"""The ablation that decides the claim: does the SUBUNIT context carry
information the complex context does not?

If a head on complex-only features matches a head on both, then this is mere
recalibration of the complex likelihood and says nothing about assembly
context. If both beats complex-only, the comparison between what a residue
looks like alone and in the assembly is itself the signal.
"""
import json, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np
from scipy.stats import spearmanr
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.model_selection import GroupKFold
from asmctx.analysis.stats import cluster_bootstrap_values

rows = json.load(open("results/skempi_features.json"))
pdb = np.array([r["pdb"] for r in rows])
y = -np.array([r["ddg"] for r in rows], dtype=float)
A = np.array([r["lp_sub"] for r in rows], dtype=float)
B = np.array([r["lp_cpx"] for r in rows], dtype=float)
wt_i = np.array([r["wt_i"] for r in rows]); mt_i = np.array([r["mut_i"] for r in rows])
N = len(rows)

def oh(ix):
    Z = np.zeros((len(ix), 20)); Z[np.arange(len(ix)), ix] = 1.0
    return Z
ID = np.c_[oh(wt_i), oh(mt_i)]

SETS = {
    "identity only (no structure) ": ID,
    "complex vector + identity    ": np.c_[B, ID],
    "subunit vector + identity    ": np.c_[A, ID],
    "BOTH vectors + identity      ": np.c_[A, B, ID],
    "BOTH + difference + identity ": np.c_[A, B, B - A, ID],
}

def evaluate(pred):
    vals, cl = [], []
    for p in sorted(set(pdb)):
        m = pdb == p
        if m.sum() < 10:
            continue
        r = spearmanr(pred[m], y[m]).correlation
        if np.isfinite(r):
            vals.append(float(r)); cl.append(p)
    return cluster_bootstrap_values(vals, cl, n_boot=20000, seed=0)

gkf = GroupKFold(n_splits=10)
print("grouped 10-fold CV by complex, gradient boosting\n")
res = {}
for nm, X in SETS.items():
    oof = np.full(N, np.nan)
    for tr, te in gkf.split(X, y, groups=pdb):
        m = GradientBoostingRegressor(n_estimators=200, max_depth=3,
                                      learning_rate=0.05, subsample=0.8,
                                      random_state=0).fit(X[tr], y[tr])
        oof[te] = m.predict(X[te])
    st = evaluate(oof); res[nm] = st
    print(f"  {nm} rho {st['mean']:+.4f} [{st['ci_low']:+.4f}, {st['ci_high']:+.4f}]")

c = res["complex vector + identity    "]["mean"]
b = res["BOTH vectors + identity      "]["mean"]
d = res["BOTH + difference + identity "]["mean"]
i = res["identity only (no structure) "]["mean"]
print(f"\n  structure adds over identity alone : {c - i:+.4f}")
print(f"  subunit context adds over complex   : {b - c:+.4f}")
print(f"  explicit difference term adds       : {d - b:+.4f}")
json.dump({k.strip(): v for k, v in res.items()},
          open("results/skempi_head_ablation.json", "w"), indent=2, default=float)
print("\nwrote results/skempi_head_ablation.json")
