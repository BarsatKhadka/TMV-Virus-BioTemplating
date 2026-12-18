import pandas as pd, re
ref = pd.read_csv("/root/pg/DMS_substitutions.csv")
best = pd.read_csv("results/assembly_map_best.csv")
m = best.merge(ref[["DMS_id","pdb_file","region_mutated","selection_assay"]], on="DMS_id", how="left")

tsu = m.DMS_id.str.contains("Tsuboyama")
print("=== Tsuboyama assays by assigned assembly_class ===")
print(m[tsu].assembly_class.value_counts().to_string())
print()
hom = m[m.assembly_class=="homomer"]
print(f"homomer set: {len(hom)}, of which Tsuboyama: {int(hom.DMS_id.str.contains('Tsuboyama').sum())}")
print()
print("=== Tsuboyama assays wrongly in the homomer set ===")
bad = hom[hom.DMS_id.str.contains("Tsuboyama")]
print(bad[["DMS_id","pdb_id","oligomeric_count","seq_len","coverage"]].to_string(index=False))
print()
# How small are Tsuboyama constructs?
print("Tsuboyama seq_len:", ref[ref.DMS_id.str.contains("Tsuboyama")].seq_len.describe()[["count","mean","min","max"]].to_dict())
print()
# PDB id encoded in DMS_id suffix (digit + 3 alnum, must contain a letter)
pat = re.compile(r"_([1-9][A-Za-z0-9]{3})$")
def enc(s):
    mm = pat.search(s)
    if not mm: return None
    c = mm.group(1)
    return c if any(ch.isalpha() for ch in c) else None
ref["encoded_pdb"] = ref.DMS_id.map(enc)
print("assays with a real PDB id encoded in DMS_id:", int(ref.encoded_pdb.notna().sum()))
print("  all Tsuboyama?", bool(ref[ref.encoded_pdb.notna()].DMS_id.str.contains("Tsuboyama").all()))
