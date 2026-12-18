import pandas as pd, re
ref = pd.read_csv("/root/pg/DMS_substitutions.csv")
r = ref[ref.DMS_id == "ARGR_ECOLI_Tsuboyama_2023_1AOY"].iloc[0]
print("DMS_id   :", r.DMS_id)
print("pdb_file :", r.pdb_file)
print("pdb_range:", r.pdb_range)
print("seq_len  :", r.seq_len)
print("region   :", r.region_mutated)
print("target_seq:", r.target_seq)
print()
# How many assays encode a PDB id in their name?
pat = re.compile(r"_([0-9][A-Za-z0-9]{3})$")
hits = ref[ref.DMS_id.str.contains(pat)]
print(f"assays whose DMS_id ends in a PDB-like code: {len(hits)} / {len(ref)}")
print("  e.g.", hits.DMS_id.head(5).tolist())
print()
# Does pdb_file ever name a real PDB entry rather than the UniProt model?
print("distinct pdb_file patterns:")
print(ref.pdb_file.str.replace(r'\.pdb$','',regex=True).str.len().describe().to_string())
print()
tsu = ref[ref.DMS_id.str.contains("Tsuboyama")]
print(f"Tsuboyama assays: {len(tsu)}")
print(tsu[["DMS_id","pdb_file","seq_len"]].head(4).to_string(index=False))
