"""Does homomer status still predict leak after interface exposure is held fixed?

Leak tracks the fraction of target positions with a foreign neighbour
('touched'), so that is the variable to control. The groups do not differ in it
(p=0.64), but n=24 is small enough that matching on medians is not enough.
"""
import json, itertools
import numpy as np
from scipy.stats import rankdata, spearmanr, mannwhitneyu

o = json.load(open("results/leak_confound.json"))
leak = np.array([r["leak"] for r in o])
touch = np.array([r["touched"] for r in o])
ishom = np.array([r["kind"] == "homomer" for r in o], float)

def partial_spearman(x, y, z):
    """Spearman of x,y controlling z, on ranks via residualisation."""
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    def resid(a, b):
        b1 = np.c_[np.ones_like(b), b]
        return a - b1 @ np.linalg.lstsq(b1, a, rcond=None)[0]
    ex, ey = resid(rx, rz), resid(ry, rz)
    return spearmanr(ex, ey)

rho, p = partial_spearman(ishom, leak, touch)
print(f"partial Spearman, leak vs homomer-status controlling interface exposure")
print(f"  rho = {rho:+.3f}   p = {p:.4f}")
rho0, p0 = spearmanr(ishom, leak)
print(f"  (uncontrolled: rho = {rho0:+.3f}, p = {p0:.4f})")

# Exact permutation of the group label, stratified so each resample keeps the
# observed interface-exposure split: pair systems by touched rank and swap
# within pairs. This holds exposure fixed by construction.
order = np.argsort(touch)
pairs = [order[i:i+2] for i in range(0, len(order), 2)]
obs = np.median(leak[ishom == 1]) - np.median(leak[ishom == 0])
rng = np.random.default_rng(0)
cnt = 0; N = 20000
for _ in range(N):
    lab = ishom.copy()
    for pr in pairs:
        if len(pr) == 2 and rng.random() < 0.5:
            lab[pr[0]], lab[pr[1]] = lab[pr[1]], lab[pr[0]]
    if len(set(lab)) < 2:
        continue
    d = np.median(leak[lab == 1]) - np.median(leak[lab == 0])
    if d >= obs:
        cnt += 1
print(f"\nexposure-stratified permutation (swap labels within exposure-matched pairs)")
print(f"  observed median difference {obs:+.4f}")
print(f"  one-sided p = {cnt/N:.4f} over {N} resamples")

# And with the two in-register fibrils removed, controlling exposure too.
keep = leak < 0.5
rho2, p2 = partial_spearman(ishom[keep], leak[keep], touch[keep])
print(f"\nfibrils removed (n={keep.sum()}), exposure controlled:")
print(f"  partial rho = {rho2:+.3f}  p = {p2:.4f}")
