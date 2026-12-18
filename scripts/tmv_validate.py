"""Score a user-supplied TMV coat-protein mutant list (data/tmv_mutants/*.csv).
Columns: wt,resid,mut,label,source   label in {disruptive, retaining}.
The criterion must be written to notes/ and committed BEFORE running this on real data.
Reports, per model, the AUC of (s_neighbourhood - s_subunit) for separating disruptive
from retaining mutants, plus the AUC of s_neighbourhood alone."""
import csv, json, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
from pathlib import Path
from scipy.stats import mannwhitneyu
from asmctx.structure import fetch, load_assembly, neighbourhood, subunit
from asmctx.types import Mutation
from benchmark_stratified import pick_target

src = Path(sys.argv[1])
rows = list(csv.DictReader(src.open()))
labs = {r["label"] for r in rows}
assert labs <= {"disruptive", "retaining"}, labs
path = fetch("6sae", "data/structures", fmt="cif")
asm = load_assembly(path); target, n_nb = pick_target(asm); chain = asm.chain(target)
ctxs = {"subunit": subunit(asm, target), "neighbourhood": neighbourhood(asm, target, n_nb)}
from asmctx.scoring import ProteinMPNNScorer
from asmctx.scoring.mif import MIFScorer
scorers = {"mpnn": ProteinMPNNScorer("/root/ProteinMPNN", "v_48_020", mode="unconditional", device="cpu"),
           "mif": MIFScorer(device="cpu")}
out = {}
for name, sc in scorers.items():
    lps = {k: sc.log_probs(c) for k, c in ctxs.items()}
    res = []
    for r in rows:
        m = Mutation(target, int(r["resid"]), r["wt"], r["mut"])
        try:
            a = sc.score_mutation(lps["subunit"], chain, m); b = sc.score_mutation(lps["neighbourhood"], chain, m)
        except (ValueError, KeyError) as e:
            res.append({**r, "error": str(e)}); continue
        res.append({**r, "s_sub": a, "s_ctx": b, "diff": b - a})
    ok = [x for x in res if "error" not in x]
    d = [x["diff"] for x in ok if x["label"] == "disruptive"]; k = [x["diff"] for x in ok if x["label"] == "retaining"]
    stat = {"n_disruptive": len(d), "n_retaining": len(k), "n_unscored": len(res) - len(ok)}
    if len(d) >= 3 and len(k) >= 3:
        u = mannwhitneyu(d, k, alternative="two-sided")
        stat.update(auc_diff_disruptive_gt_retaining=u.statistic / (len(d) * len(k)), p=u.pvalue)
    else:
        stat["note"] = "fewer than 3 per class: not testable, rows only"
    out[name] = {"rows": res, "stats": stat}
    print(name, stat)
Path("results/tmv_validate.json").write_text(json.dumps(out, indent=2, default=float))
