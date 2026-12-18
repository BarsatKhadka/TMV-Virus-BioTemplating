"""Exact permutation test on the leak result. n=3 vs n=3, so no asymptotics."""
import json, itertools
import numpy as np

d = json.load(open("results/sequence_leak.json"))
rows = d["rows"]
hom = [r for r in rows if r["kind"] == "homomer"]
het = [r for r in rows if r["kind"] == "heteromer"]

print("leak as a FRACTION of the gain from revealing neighbour sequence")
print("(cond_true - cond_scrambled) / (cond_true - uncond_context)\n")
for grp, name in ((hom, "homomer"), (het, "heteromer")):
    fr = []
    for r in grp:
        gain = r["rec_cond_true"] - r["rec_uncond_context"]
        f = r["leak"] / gain if gain > 1e-9 else float("nan")
        fr.append(f)
        print(f"  {r['pdb']} ({name:9s}) leak={r['leak']:+.3f} "
              f"gain={gain:+.3f}  fraction={f:5.1%}")
    print(f"  -> mean fraction {np.nanmean(fr):5.1%}\n")

a = np.array([r["leak"] for r in hom])
b = np.array([r["leak"] for r in het])
obs = a.mean() - b.mean()
pool = np.concatenate([a, b])
n = len(a)
diffs = []
for idx in itertools.combinations(range(len(pool)), n):
    m = np.zeros(len(pool), bool); m[list(idx)] = True
    diffs.append(pool[m].mean() - pool[~m].mean())
diffs = np.array(diffs)
p_one = (diffs >= obs).mean()
print(f"observed homomer - heteromer: {obs:+.4f}")
print(f"exact permutation, all {len(diffs)} splits")
print(f"  one-sided p = {p_one:.3f}  (floor at n=3 vs 3 is {1/len(diffs):.3f})")
print(f"  separation: min homomer {a.min():+.3f} vs max heteromer {b.max():+.3f}"
      f"  -> {'COMPLETE' if a.min() > b.max() else 'overlapping'}")
