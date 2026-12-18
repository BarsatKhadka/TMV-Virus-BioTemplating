"""Do any Tsuboyama domains have their OWN structure in an oligomeric assembly?

That is the only clean form of prediction 1: the structure IS the assayed
construct (so identity is ~1.0), but its biological assembly is oligomeric,
while the experiment measured the domain alone.
"""
import re, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src")
import pandas as pd
from asmctx.structure import fetch, load_assembly, rank_neighbours

sets = pd.read_csv("results/study_sets.csv")
dom = sets[sets.study_set == "control_isolated_domain"]

def encoded(dms_id):
    tail = dms_id.split("_")[-1]
    if len(tail) == 4 and re.search(r"[A-Za-z]", tail) and tail[0].isdigit():
        return tail.lower()
    return None

cands = [(r.DMS_id, encoded(r.DMS_id)) for _, r in dom.iterrows()]
cands = [(d, p) for d, p in cands if p]
print(f"{len(cands)} of {len(dom)} assays encode their own PDB id\n")

oligo, mono, failed = [], [], []
for dms, pdb in cands:
    try:
        asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
    except Exception as e:
        failed.append((dms, pdb, type(e).__name__)); continue
    n = len(asm.chain_ids)
    if n < 2:
        mono.append((dms, pdb, n)); continue
    best = max(asm.chain_ids[:12],
               key=lambda c: sum(1 for _,_,k in rank_neighbours(asm,c) if k>0))
    nb = sum(1 for _,_,k in rank_neighbours(asm,best) if k>0)
    (oligo if nb >= 1 else mono).append((dms, pdb, n, nb) if nb>=1 else (dms,pdb,n))

print(f"OLIGOMERIC assembly with a contacting neighbour: {len(oligo)}")
for d,p,n,nb in oligo:
    print(f"   {d[:46]:46s} {p}  chains={n} contacting={nb}")
print(f"\nmonomeric / no contact: {len(mono)}")
print(f"load failed: {len(failed)}")
for d,p,e in failed[:5]:
    print(f"   {d[:40]:40s} {p} {e}")
