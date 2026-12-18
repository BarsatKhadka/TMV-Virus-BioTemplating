"""Freeze the held-out assay list BEFORE scoring it.

The whole value of a confirmatory test is that the set and the criteria are
fixed before any outcome is visible. This writes the manifest; nothing here
computes a delta-rho.
"""
import json
import pandas as pd

d = pd.read_csv("results/study_sets.csv")
scored = {x["DMS_id"] for x in json.load(open("results/benchmark_combined.json"))}
un = d[(~d.DMS_id.isin(scored)) & (d.usable == True)
       & (d.study_set.isin(["primary_homomer", "secondary_heteromer"]))]
cols = ["DMS_id", "pdb_id", "study_set", "coarse_selection_type",
        "oligomeric_count", "coverage", "n_singles"]
un[cols].sort_values("DMS_id").to_csv("results/heldout_manifest.csv", index=False)
print(f"froze {len(un)} held-out assays -> results/heldout_manifest.csv")
print(un.coarse_selection_type.value_counts().to_string())
