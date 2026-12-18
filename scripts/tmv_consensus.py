"""Four-structure consensus candidate sets. Rule frozen in notes/tmv_consensus_plan.md."""
import json
from pathlib import Path
import pandas as pd
DIRS = {"6sae": "results/tmv_landscape", "4udv": "results/tmv_landscape_4udv",
        "2tmv": "results/tmv_landscape_2tmv", "6rlp": "results/tmv_landscape_6rlp"}
OUT = Path("results/tmv_consensus"); OUT.mkdir(exist_ok=True)
dfs = {k: pd.read_csv(f"{v}/landscape_all_2907.csv") for k, v in DIRS.items()}
for k, d in dfs.items():
    d["key"] = d.resid.astype(str) + "_" + d.mut
    print(k, len(d), "mutations")
# wild type must agree wherever a (resid, mut) is scored
wt = pd.concat([d[["key", "wt"]].assign(s=k) for k, d in dfs.items()])
bad = set(wt.groupby("key").wt.nunique()[lambda s: s > 1].index)
print("dropped for wild-type disagreement across structures:", len(bad))
summary = {"n_structures": len(dfs), "dropped_wt_disagreement": len(bad), "per_structure": {k: len(d) for k, d in dfs.items()}}
ref = dfs["6sae"]
for k in (1, 2, 3):
    rows = []
    for key in ref.key:
        if key in bad: continue
        flags, scores = [], []
        for s, d in dfs.items():
            r = d[d.key == key]
            if r.empty: continue
            flags.append(bool(r.iloc[0][f"set{k}"]))
            if flags[-1]: scores.append(float(r.iloc[0][f"set{k}_rank_score"]))
        if sum(flags) >= 3:
            b = ref[ref.key == key].iloc[0]
            rows.append({"mutation": b.mutation, "resid": int(b.resid), "wt": b.wt, "mut": b.mut, "loc": b["loc"],
                         "n_structures_scored": len(flags), "n_structures_qualifying": sum(flags),
                         "mean_rank_score": sum(scores) / len(scores), "in_6sae_set": bool(b[f"set{k}"]),
                         "literature_retaining": bool(b.literature_retaining)})
    c = pd.DataFrame(rows).sort_values("mean_rank_score", ascending=False) if rows else pd.DataFrame()
    c.to_csv(OUT / f"consensus_set{k}.csv", index=False)
    summary[f"set{k}"] = {"consensus_n": len(c), "all4": int((c.n_structures_qualifying == 4).sum()) if len(c) else 0,
                          "exactly3": int((c.n_structures_qualifying == 3).sum()) if len(c) else 0,
                          "positions": int(c.resid.nunique()) if len(c) else 0,
                          "sizes_per_structure": {s: int(d[f"set{k}"].sum()) for s, d in dfs.items()},
                          "literature_retaining_in_set": int(c.literature_retaining.sum()) if len(c) else 0}
    print(k, summary[f"set{k}"])
json.dump(summary, open("results/tmv_consensus_summary.json", "w"), indent=2)
