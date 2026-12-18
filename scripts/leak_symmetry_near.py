"""near1 / near5 distance-matched mask arms. Frozen in notes/leak_symmetry_near_plan.md."""
import json, sys, time, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
import numpy as np
import leak_symmetry as L
from asmctx.structure import fetch, load_assembly, neighbourhood
from sequence_leak import recovery

SYS = ["8kf4", "9euu", "8cg3", "6x8o", "3a5t", "5app"]

def nearest_sets(ctx, eq, E_idx, n):
    n_t = len(ctx.target); sets = []
    for i in range(n_t):
        eqi = n_t + int(eq[i]) if eq[i] >= 0 else -1
        cand = [int(j) for j in E_idx[i] if n_t <= j < 2 * n_t and j != eqi]   # E_idx is distance-ordered
        sets.append(cand[:n])
    return sets

scorer = L.make_scorer()
prev = {r["pdb"]: r for r in json.load(open("results/leak_symmetry.json"))["rows"] if "failed" not in r}
spec = {s["pdb"]: s for s in json.load(open("results/leak_symmetry_screen.json"))["order"]}
rows = []
for pdb in SYS:
    ts = time.time()
    asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
    ctx = neighbourhood(asm, spec[pdb]["chain"], 1); seq = ctx.target.seq; eq = L.equivalence(ctx)
    _, E_idx = L.masked_conditional(scorer, ctx, [[] for _ in seq])
    out = {"pdb": pdb, "class": spec[pdb]["class"], **{k: prev[pdb][k] for k in ("rec_uncond", "rec_true", "rec_sym", "rec_rand5")}}
    for name, n in (("near1", 1), ("near5", 5)):
        lp, _ = L.masked_conditional(scorer, ctx, nearest_sets(ctx, eq, E_idx, n))
        out[f"rec_{name}"] = recovery(lp, seq)
    gain = out["rec_true"] - out["rec_uncond"]
    for k in ("sym", "rand5", "near1", "near5"):
        out[f"f_{k}"] = (out[f"rec_{k}"] - out["rec_uncond"]) / gain if gain >= 0.10 else None
    out["seconds"] = time.time() - ts; rows.append(out)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items()}, flush=True)
    json.dump(rows, open("results/leak_symmetry_near.json", "w"), indent=2)
