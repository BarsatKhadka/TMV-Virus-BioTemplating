"""Audit: does the matched decoy of decoy_control.py preserve how many foreign residues
sit in each target residue's 48-nearest-neighbour graph (the quantity eviction depends on)?
Uses the SAME target and context construction as decoy_control.run_one."""
import json, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
import numpy as np
from asmctx.structure import fetch, load_assembly, neighbourhood, rank_neighbours
from asmctx.structure.knn import foreign_intrusion
from decoy_control import make_matched_decoy, min_heavy_distance, MAX_RESIDUES

rows = json.load(open("results/decoy_control_matched.json"))
out = []
for r in rows:
    try:
        asm = load_assembly(fetch(r["pdb_id"], "data/structures", fmt="cif"))
        best, n_nb = None, -1
        for cid in asm.chain_ids[: min(len(asm), 30)]:
            n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
            if n > n_nb: best, n_nb = cid, n
        ctx = neighbourhood(asm, best, min(n_nb, 4))
        if ctx.n_residues > MAX_RESIDUES: ctx = neighbourhood(asm, best, 1)
        nd = min_heavy_distance(ctx)
        a = foreign_intrusion(ctx, 48)
        bs = [foreign_intrusion(make_matched_decoy(ctx, s, nd), 48) for s in (11, 22, 33)]
        out.append({"DMS_id": r["DMS_id"], "native_mean": float(a.mean()), "decoy_mean": float(np.mean([b.mean() for b in bs])),
                    "native_frac_any": float((a > 0).mean()), "decoy_frac_any": float(np.mean([(b > 0).mean() for b in bs]))})
        print(r["DMS_id"][:30], "%.2f -> %.2f" % (out[-1]["native_mean"], out[-1]["decoy_mean"]), flush=True)
    except Exception as e:
        print(r["DMS_id"][:30], "ERR", type(e).__name__, str(e)[:60], flush=True)
s = {k: float(np.mean([o[k] for o in out])) for k in ("native_mean", "decoy_mean", "native_frac_any", "decoy_frac_any")}
s["n"] = len(out); s["n_decoy_lower"] = int(sum(o["decoy_mean"] < o["native_mean"] for o in out))
print(json.dumps(s)); json.dump({"summary": s, "rows": out}, open("results/decoy_slot_audit.json", "w"), indent=2)
