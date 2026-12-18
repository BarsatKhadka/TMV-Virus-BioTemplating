"""Does a light head over both contexts beat the raw inverse-folding log-odds?

Section 3.6 found recovery and drho moving in opposite directions: the models
optimise p(sequence | structure), which is not the ranking we want. This asks
whether the information is present but mis-combined, by fitting small models on
SKEMPI ddG.

Guards against the ways this could fool us:
  * GROUPED CV by complex -- a complex is never in train and test together, so
    no model can memorise a protein's ddG scale.
  * Spearman is rank-invariant, so a one-feature linear model scores EXACTLY
    the raw feature. Any gain must come from combining features, and the
    one-feature row is printed to prove the pipeline is honest.
  * Evaluation is per-complex Spearman with the same cluster bootstrap the
    paper uses everywhere else, not pooled across complexes (which would let
    between-complex ddG scale differences inflate the correlation).
"""
from __future__ import annotations
import json, sys
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.model_selection import GroupKFold
from asmctx.analysis.stats import cluster_bootstrap_values

rows = json.load(open("results/skempi_features.json"))
print(f"{len(rows)} mutations over {len({r['pdb'] for r in rows})} complexes")

pdb = np.array([r["pdb"] for r in rows])
ddg = np.array([r["ddg"] for r in rows], dtype=float)
y = -ddg                                   # positive = less destabilising
loc = np.array([r["loc"] for r in rows])
A = np.array([r["lp_sub"] for r in rows], dtype=float)   # (N,20)
B = np.array([r["lp_cpx"] for r in rows], dtype=float)
wt_i = np.array([r["wt_i"] for r in rows])
mt_i = np.array([r["mut_i"] for r in rows])
N = len(rows)

def logodds(M):
    return M[np.arange(N), mt_i] - M[np.arange(N), wt_i]

lo_sub, lo_cpx = logodds(A), logodds(B)

def onehot(ix, k=20):
    Z = np.zeros((len(ix), k)); Z[np.arange(len(ix)), ix] = 1.0
    return Z

FEATS = {
    "raw subunit log-odds        ": lo_sub[:, None],
    "raw complex log-odds        ": lo_cpx[:, None],
    "both + difference           ": np.c_[lo_sub, lo_cpx, lo_cpx - lo_sub],
    "both + diff + wt/mut identity": np.c_[lo_sub, lo_cpx, lo_cpx - lo_sub,
                                           onehot(wt_i), onehot(mt_i)],
    "full log-prob vectors       ": np.c_[A, B, B - A, onehot(wt_i), onehot(mt_i)],
}

def evaluate(pred):
    """Per-complex Spearman of prediction against y, cluster-bootstrapped."""
    vals, cl = [], []
    for p in sorted(set(pdb)):
        m = pdb == p
        if m.sum() < 10:
            continue
        r = spearmanr(pred[m], y[m]).correlation
        if np.isfinite(r):
            vals.append(float(r)); cl.append(p)
    st = cluster_bootstrap_values(vals, cl, n_boot=20000, seed=0)
    return st, vals

print("\nbaselines (no fitting):")
for nm, f in (("subunit log-odds", lo_sub), ("complex log-odds", lo_cpx)):
    st, v = evaluate(f)
    print(f"  {nm:22s} rho {st['mean']:+.4f} "
          f"[{st['ci_low']:+.4f}, {st['ci_high']:+.4f}]  n={len(v)}")

gkf = GroupKFold(n_splits=min(10, len(set(pdb))))
print(f"\ngrouped {gkf.get_n_splits()}-fold CV by complex (no leakage):")
results = {}
for nm, X in FEATS.items():
    for mdl_nm, mk in (("ridge", lambda: Ridge(alpha=1.0)),
                       ("gbdt ", lambda: GradientBoostingRegressor(
                           n_estimators=200, max_depth=3, learning_rate=0.05,
                           subsample=0.8, random_state=0))):
        oof = np.full(N, np.nan)
        for tr, te in gkf.split(X, y, groups=pdb):
            m = mk().fit(X[tr], y[tr])
            oof[te] = m.predict(X[te])
        st, v = evaluate(oof)
        results[(nm, mdl_nm)] = st
        print(f"  {mdl_nm} {nm} rho {st['mean']:+.4f} "
              f"[{st['ci_low']:+.4f}, {st['ci_high']:+.4f}]")

base = evaluate(lo_cpx)[0]["mean"]
print(f"\nbest vs raw complex log-odds ({base:+.4f}):")
for (nm, mdl), st in sorted(results.items(), key=lambda kv: -kv[1]["mean"])[:4]:
    print(f"  {mdl} {nm} {st['mean']:+.4f}   delta {st['mean']-base:+.4f}")
json.dump({f"{k[1]}|{k[0]}": v for k, v in results.items()},
          open("results/skempi_head.json", "w"), indent=2, default=float)
print("\nwrote results/skempi_head.json")
