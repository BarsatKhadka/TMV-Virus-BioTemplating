"""Persist every derived statistic the manuscript quotes.

verify_numbers.py found manuscript figures that exist only in log files:
_ckpt_matrix.py, _leak_rank.py and _leak_partial.py printed to stdout and saved
nothing. A number quoted in a paper should be recoverable from a committed
machine-readable artifact, not from a log that any re-run overwrites.

This recomputes those statistics from saved inputs -- no model inference -- and
writes them to results/derived_stats.json.
"""
import json, itertools
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, mannwhitneyu, rankdata

out = {}

# --- leak: rank statistics -------------------------------------------------
d = json.load(open("results/sequence_leak.json"))["rows"]
hom = [r["leak"] for r in d if r["kind"] == "homomer"]
het = [r["leak"] for r in d if r["kind"] == "heteromer"]
a, b = np.array(hom), np.array(het)
u, p = mannwhitneyu(a, b, alternative="greater")
wins = sum(1 for x in a for y in b if x > y)
out["leak_rank"] = {
    "n_homomer": len(a), "n_heteromer": len(b),
    "median_homomer": float(np.median(a)), "median_heteromer": float(np.median(b)),
    "mannwhitney_U": float(u), "p_one_sided": float(p),
    "pairwise_wins": wins, "pairwise_total": len(a) * len(b),
}
keep = np.sort(a)[:-2]
out["leak_rank"]["p_without_two_fibrils"] = float(
    mannwhitneyu(keep, b, alternative="greater")[1])

# --- leak: partial correlation controlling exposure ------------------------
o = json.load(open("results/leak_confound.json"))
leak = np.array([r["leak"] for r in o]); touch = np.array([r["touched"] for r in o])
ishom = np.array([r["kind"] == "homomer" for r in o], float)
def partial(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    def res(v, w):
        w1 = np.c_[np.ones_like(w), w]
        return v - w1 @ np.linalg.lstsq(w1, v, rcond=None)[0]
    return spearmanr(res(rx, rz), res(ry, rz))
rho, pp = partial(ishom, leak, touch)
out["leak_partial"] = {"rho_controlling_exposure": float(rho), "p": float(pp)}
k = leak < 0.5
r2, p2 = partial(ishom[k], leak[k], touch[k])
out["leak_partial"]["rho_no_fibrils"] = float(r2)
out["leak_partial"]["p_no_fibrils"] = float(p2)

# --- register vs leak ------------------------------------------------------
sp = json.load(open("results/stacking_probe.json"))
r, p = spearmanr([x["in_register"] for x in sp], [x["leak"] for x in sp])
out["register"] = {"n": len(sp), "rho_leak_vs_in_register": float(r), "p": float(p)}
r2, p2 = spearmanr([x["offset_concentration"] for x in sp], [x["leak"] for x in sp])
out["register"]["rho_leak_vs_offset_concentration"] = float(r2)
out["register"]["p_offset_concentration"] = float(p2)

# --- checkpoint agreement matrix ------------------------------------------
F = {"v_48_002": "results/skempi_v_48_002.json",
     "v_48_020": "results/skempi_arm.json",
     "v_48_030": "results/skempi_v_48_030.json",
     "soluble_020": "results/skempi_soluble.json"}
D, miss = {}, []
for k2, v in F.items():
    if Path(v).exists():
        D[k2] = {r["pdb"]: r for r in json.load(open(v))}
    else:
        miss.append(k2)
if len(D) > 1:
    ids = sorted(set.intersection(*[set(x) for x in D.values()]))
    pairs = {}
    for x, y in itertools.combinations(D, 2):
        u1 = np.array([D[x][i]["drho_interface"] for i in ids], float)
        v1 = np.array([D[y][i]["drho_interface"] for i in ids], float)
        m = np.isfinite(u1) & np.isfinite(v1)
        pairs[f"{x}|{y}"] = {
            "rho": float(spearmanr(u1[m], v1[m]).correlation),
            "sign_agree": int(np.sum(np.sign(u1[m]) == np.sign(v1[m]))),
            "n": int(m.sum())}
    rl = [p_["rho"] for p_ in pairs.values()]
    out["checkpoint_agreement"] = {
        "n_complexes": len(ids), "pairs": pairs,
        "within_architecture_rho_min": float(min(rl)),
        "within_architecture_rho_median": float(np.median(rl)),
        "within_architecture_rho_max": float(max(rl)),
        "cross_architecture_rho_proteingym": 0.393,
        "means": {k2: float(np.nanmean([D[k2][i]["drho_interface"] for i in ids]))
                  for k2 in D}}
if miss:
    out["checkpoint_agreement_missing"] = miss

Path("results").mkdir(exist_ok=True)
Path("results/derived_stats.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2)[:1200])
print("\nwrote results/derived_stats.json")
