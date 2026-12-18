"""Why was each candidate assay skipped?

benchmark_stratified.run() returns None through six paths without saying which.
Three are pre-registered curation (no contacting neighbour; identity/coverage/
variant-count filters) and must not be touched. Three are technical (assay
absent from the reference table, structure fetch/parse failure, interface
classification failure). This separates them so the technical ones can be
assessed for recovery. It changes no filter and scores nothing.
"""
import sys, warnings, collections
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
sys.path.insert(0, "scripts")
import pandas as pd
from asmctx.structure import fetch, load_assembly, subunit, neighbourhood
from asmctx.structure.interface import classify
from asmctx.data.proteingym import map_assay_to_chain, reference_table
from benchmark_stratified import pick_target, MIN_IDENTITY, MIN_FRACTION

sets = pd.read_csv("results/study_sets.csv")
prim = sets[sets.study_set.isin(["primary_homomer", "secondary_heteromer"])]
ref = reference_table()

reasons = collections.Counter()
detail = []
for _, r in prim.iterrows():
    dms, pdb = r.DMS_id, r.pdb_id
    meta = ref[ref.DMS_id == dms]
    if meta.empty:
        reasons["TECH: absent from reference table"] += 1
        detail.append((dms, pdb, "absent_from_reference")); continue
    meta = meta.iloc[0]
    try:
        path = fetch(pdb, "data/structures", fmt="cif"); asm = load_assembly(path)
    except Exception as ex:
        reasons["TECH: structure fetch/parse"] += 1
        detail.append((dms, pdb, f"structure:{type(ex).__name__}")); continue
    target, n_nb = pick_target(asm)
    if target is None or n_nb < 1:
        reasons["CURATION: no contacting neighbour"] += 1
        detail.append((dms, pdb, "no_neighbour")); continue
    chain = asm.chain(target)
    try:
        variants, rep = map_assay_to_chain(dms, meta.target_seq, chain)
    except Exception as ex:
        reasons["TECH: mapping raised"] += 1
        detail.append((dms, pdb, f"mapping:{type(ex).__name__}")); continue
    frac = rep.n_variants_mapped / max(rep.n_variants_total, 1)
    if rep.identity < MIN_IDENTITY or frac < MIN_FRACTION or len(variants) < 50:
        reasons["CURATION: identity/coverage/count"] += 1
        detail.append((dms, pdb,
            f"filter:id={rep.identity:.2f},frac={frac:.2f},n={len(variants)}")); continue
    ctx = neighbourhood(asm, target, n_nb)
    if ctx.n_residues > 7000:
        ctx = neighbourhood(asm, target, min(n_nb, 4))
    try:
        classify(str(path), ctx)
    except Exception as ex:
        reasons["TECH: classify raised"] += 1
        detail.append((dms, pdb, f"classify:{type(ex).__name__}")); continue
    reasons["would score"] += 1

print("=== skip reasons over {} candidates ===".format(len(prim)))
for k, v in reasons.most_common():
    print(f"  {v:3d}  {k}")
print("\n=== technical failures, candidates for recovery ===")
for dms, pdb, why in detail:
    if not why.startswith(("no_neighbour", "filter:")):
        print(f"  {dms[:44]:44s} {pdb}  {why}")
