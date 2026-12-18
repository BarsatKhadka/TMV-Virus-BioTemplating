"""Frozen consistency check against published TMV coat-protein mutants.
Criterion and limits: notes/tmv_literature_plan.md (committed before this ran)."""
import json
import sys
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
from pathlib import Path

from asmctx.structure import fetch, load_assembly, neighbourhood, subunit
from asmctx.types import Mutation
from benchmark_stratified import pick_target

CRITERION = [("E", 50, "Q"), ("E", 50, "R"), ("D", 77, "R"), ("D", 77, "N")]
DESCRIPTIVE = [("S", 3, "C"), ("T", 103, "C"), ("T", 158, "K")]

path = fetch("6sae", "data/structures", fmt="cif")
asm = load_assembly(path)
target, n_nb = pick_target(asm)
chain = asm.chain(target)
ctxs = {"subunit": subunit(asm, target), "neighbourhood": neighbourhood(asm, target, n_nb)}
print(f"6SAE target {target}, {n_nb} contacting neighbours, {len(chain)} residues; "
      f"author numbering {int(chain.resids.min())}-{int(chain.resids.max())}")

from asmctx.scoring import ProteinMPNNScorer
from asmctx.scoring.mif import MIFScorer
scorers = {"mpnn": ProteinMPNNScorer("/root/ProteinMPNN", "v_48_020", mode="unconditional", device="cpu"),
           "mif": MIFScorer(device="cpu")}

out = {}
for name, sc in scorers.items():
    lps = {k: sc.log_probs(c) for k, c in ctxs.items()}
    rows = []
    for group, muts in (("criterion", CRITERION), ("descriptive", DESCRIPTIVE)):
        for wt, resid, mt in muts:
            m = Mutation(target, resid, wt, mt)
            try:
                s_sub = sc.score_mutation(lps["subunit"], chain, m)
                s_ctx = sc.score_mutation(lps["neighbourhood"], chain, m)
            except (ValueError, KeyError) as e:
                rows.append({"mutation": f"{wt}{resid}{mt}", "group": group, "error": str(e)})
                continue
            rows.append({"mutation": f"{wt}{resid}{mt}", "group": group,
                         "s_subunit": s_sub, "s_neighbourhood": s_ctx,
                         "context_minus_subunit": s_ctx - s_sub})
    out[name] = rows
    print(f"\n{name.upper()}")
    for r in rows:
        if "error" in r:
            print(f"  {r['mutation']:7s} [{r['group']:11s}] NOT SCORED: {r['error'][:90]}")
        else:
            print(f"  {r['mutation']:7s} [{r['group']:11s}] subunit {r['s_subunit']:+.3f}  "
                  f"assembly {r['s_neighbourhood']:+.3f}  diff {r['context_minus_subunit']:+.3f}")

verdict = {}
for name, rows in out.items():
    crit = [r for r in rows if r["group"] == "criterion"]
    scored = [r for r in crit if "error" not in r]
    pos = sum(r["context_minus_subunit"] > 0 for r in scored)
    fails = len(scored) - pos
    verdict[name] = {"n_scored": len(scored), "n_positive": pos,
                     "result": ("NOT TESTABLE" if len(scored) < 4 else
                                "FALSIFIED" if fails >= 3 else
                                "ALL FOUR POSITIVE" if pos == 4 else "MIXED (not falsified)")}
    print(f"\nfrozen criterion, {name}: {pos}/{len(scored)} positive -> {verdict[name]['result']}")
Path("results/tmv_literature.json").write_text(json.dumps({"rows": out, "verdict": verdict}, indent=2, default=float))
