"""Rank-based comparison. The homomer distribution is bimodal with two extreme
points, so means and their permutation test are dominated by those two."""
import json, itertools
import numpy as np
from scipy.stats import mannwhitneyu

d = json.load(open("results/sequence_leak.json"))["rows"]
a = np.array([r["leak"] for r in d if r["kind"] == "homomer"])
b = np.array([r["leak"] for r in d if r["kind"] == "heteromer"])

print(f"homomer   n={len(a)} median {np.median(a):+.4f}  IQR "
      f"[{np.percentile(a,25):+.3f},{np.percentile(a,75):+.3f}]")
print(f"heteromer n={len(b)} median {np.median(b):+.4f}  IQR "
      f"[{np.percentile(b,25):+.3f},{np.percentile(b,75):+.3f}]")

u, p = mannwhitneyu(a, b, alternative="greater")
wins = sum(1 for x in a for y in b if x > y)
ties = sum(1 for x in a for y in b if x == y)
print(f"\nMann-Whitney U={u:.1f}  one-sided p={p:.5f}")
print(f"  homomer > heteromer in {wins}/{len(a)*len(b)} pairs "
      f"({wins/(len(a)*len(b)):.1%}), ties {ties}")

# Robustness: drop the two fibril outliers entirely.
keep = np.sort(a)[:-2]
u2, p2 = mannwhitneyu(keep, b, alternative="greater")
print(f"\nDROPPING the two in-register fibrils (leaks {np.sort(a)[-2:]}):")
print(f"  homomer n={len(keep)} median {np.median(keep):+.4f}")
print(f"  Mann-Whitney one-sided p={p2:.5f}")
print(f"  -> effect {'SURVIVES' if p2 < 0.05 else 'does NOT survive'} removal")

# Permutation on the MEDIAN, insensitive to the outliers' magnitude
pool = np.concatenate([a, b]); n = len(a)
obs = np.median(a) - np.median(b)
cnt = tot = 0
for idx in itertools.combinations(range(len(pool)), n):
    m = np.zeros(len(pool), bool); m[list(idx)] = True
    if np.median(pool[m]) - np.median(pool[~m]) >= obs:
        cnt += 1
    tot += 1
print(f"\npermutation on the MEDIAN difference ({obs:+.4f}): p={cnt/tot:.5f} "
      f"over {tot} splits")
