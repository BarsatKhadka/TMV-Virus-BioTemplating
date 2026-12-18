"""Pick additional small homomers and heteromers for the expanded leak test.

Cost is one decoder pass per target residue per decoding order, so chain length
drives runtime directly. Cap at 250 residues and require exactly one contacting
neighbour at k=1.
"""
import sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import pandas as pd
from asmctx.structure import fetch, load_assembly, rank_neighbours

sets = pd.read_csv("results/study_sets.csv")
already = {"6sae","9r5x","6ezm","1brs","1ay7","3hfm","1m4h"}

out = {"homomer": [], "heteromer": []}
for kind, study in (("homomer","primary_homomer"),
                    ("heteromer","secondary_heteromer")):
    for pdb in sets[sets.study_set==study].pdb_id.dropna().unique():
        pdb = str(pdb).lower()
        if pdb in already or len(out[kind]) >= 9:
            continue
        try:
            asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
        except Exception:
            continue
        if len(asm.chain_ids) < 2:
            continue
        best, nb = None, 0
        for c in asm.chain_ids[:12]:
            n = sum(1 for _,_,k in rank_neighbours(asm,c) if k>0)
            if n > nb:
                best, nb = c, n
        if best is None or nb < 1:
            continue
        L = len(asm.chain(best))
        if not (60 <= L <= 250):
            continue
        out[kind].append((pdb, L, nb))
        print(f"  {kind:9s} {pdb}  L={L:3d} neighbours={nb}", flush=True)

print("\nSYSTEMS = [")
for pdb,_,_ in out["homomer"]:
    print(f'    ("{pdb}", "homomer"),')
for pdb,_,_ in out["heteromer"]:
    print(f'    ("{pdb}", "heteromer"),')
print("]")
