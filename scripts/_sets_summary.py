import pandas as pd
s = pd.read_csv("results/study_sets.csv")
print("=== study_set counts ===")
print(s.study_set.value_counts().to_string())
print()
for name in ["primary_homomer","secondary_heteromer","control_monomer","control_isolated_domain"]:
    g = s[s.study_set==name]
    if g.empty: continue
    print(f"--- {name}: {len(g)} assays, {g.accession.nunique()} distinct accessions ---")
    print("   endpoints:", g.coarse_selection_type.value_counts().to_dict())
print()
het = s[s.study_set=="secondary_heteromer"]
hom = s[s.study_set=="primary_homomer"]
mono = s[s.study_set=="control_monomer"]
print("potential clusters if combined:")
print("  homomer only          :", hom.accession.nunique())
print("  homomer + heteromer   :", pd.concat([hom,het]).accession.nunique())
print("  all three             :", pd.concat([hom,het,mono]).accession.nunique())
