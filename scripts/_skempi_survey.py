"""Survey SKEMPI 2.0 before any prediction is frozen. Metadata only: counts,
coverage and feasibility. No scoring, no outcome statistics."""
import sys, collections
import pandas as pd, numpy as np

df = pd.read_csv(sys.argv[1], sep=";", low_memory=False)
print(f"rows: {len(df)}")
df["n_mut"] = df["Mutation(s)_cleaned"].astype(str).str.count(",") + 1
single = df[df.n_mut == 1].copy()
print(f"single mutations: {len(single)}")

for c in ("Affinity_mut_parsed", "Affinity_wt_parsed"):
    single[c] = pd.to_numeric(single[c], errors="coerce")
ok = single.dropna(subset=["Affinity_mut_parsed", "Affinity_wt_parsed"])
ok = ok[(ok.Affinity_mut_parsed > 0) & (ok.Affinity_wt_parsed > 0)]
print(f"with usable Kd pair: {len(ok)}")

ok["pdb"] = ok["#Pdb"].str.split("_").str[0]
print(f"distinct complexes: {ok.pdb.nunique()}")
vc = ok.groupby("pdb").size().sort_values(ascending=False)
print(f"complexes with >=20 single mutations: {(vc>=20).sum()}")
print(f"complexes with >=30 single mutations: {(vc>=30).sum()}")
print(f"  top: {list(vc.head(8).items())}")

print("\ninterface location labels (SKEMPI's own Levy classification):")
loc = collections.Counter(str(x).split(",")[0].strip()
                          for x in ok["iMutation_Location(s)"])
for k, v in loc.most_common():
    print(f"  {k:6s} {v:5d}  ({v/len(ok):5.1%})")

T = pd.to_numeric(ok["Temperature"].astype(str).str.extract(r"(\d+)")[0],
                  errors="coerce").fillna(298.0)
ddg = (0.0019872 * T * np.log(ok.Affinity_mut_parsed.values /
                              ok.Affinity_wt_parsed.values))
print(f"\nddG(binding) kcal/mol: n={len(ddg)} "
      f"mean {np.nanmean(ddg):+.2f} sd {np.nanstd(ddg):.2f} "
      f"range [{np.nanmin(ddg):+.1f}, {np.nanmax(ddg):+.1f}]")
print(f"  destabilising (>0): {(ddg>0).mean():.1%}")
big = vc[vc >= 20].index.tolist()
print(f"\ncandidate complexes (>=20 muts): {len(big)}")
print("  " + ", ".join(big[:24]))
