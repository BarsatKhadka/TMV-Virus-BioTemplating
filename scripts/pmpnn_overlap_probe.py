import json, sys, pandas as pd
L = pd.read_csv(sys.argv[1], usecols=["CHAINID","DEPOSITION","CLUSTER","SPLIT"])
L["pdb"] = L.CHAINID.str.split("_").str[0].str.lower()
L["SPLIT"]=L.SPLIT.fillna("NA").astype(str)
print(L.SPLIT.value_counts().to_dict(), L.pdb.nunique(), "entries")
rows = json.load(open("results/skempi_cycle.json"))
ids = [r["pdb"] for r in rows]
g = L.groupby("pdb").SPLIT.agg(lambda s: sorted(set(s)))
for p in ids: print(p, g.get(p, "ABSENT"), end=" | ")
