"""Scratch probe: what is ProteinGym's UniProt_ID, and do the APIs accept it?"""

import json
import urllib.request

import pandas as pd

UA = {"User-Agent": "asmctx/0.1"}


def get(url):
    try:
        req = urllib.request.Request(url, headers=UA)
        return json.loads(urllib.request.urlopen(req, timeout=30).read())
    except Exception as e:
        return {"ERR": repr(e)}


df = pd.read_csv("/root/pg/DMS_substitutions.csv")
print("UniProt_ID samples:", df.UniProt_ID.head(6).tolist())
print()

for name in ["A4_HUMAN", "A0A140D2T1_ZIKV", "BLAT_ECOLX"]:
    url = (
        "https://rest.uniprot.org/uniprotkb/search?"
        f"query=id:{name}&fields=accession,id&format=json&size=1"
    )
    r = get(url)
    res = r.get("results", []) if isinstance(r, dict) else []
    acc = res[0].get("primaryAccession") if res else None
    print(f"{name:20s} -> accession {acc}   (raw: {str(r)[:90]})")

print()
for acc in ["P05067", "P62593"]:
    r = get(f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{acc}")
    hits = r.get(acc, []) if isinstance(r, dict) else []
    print(f"PDBe best_structures {acc}: {len(hits)} hits")
    if hits:
        keys = ["pdb_id", "chain_id", "resolution", "unp_start", "unp_end",
                "experimental_method"]
        print("   first:", {k: hits[0].get(k) for k in keys})
    elif isinstance(r, dict) and "ERR" in r:
        print("   ERR:", r["ERR"][:120])

print()
r = get("https://data.rcsb.org/rest/v1/core/assembly/1m40/1")
if isinstance(r, dict) and "ERR" not in r:
    print("RCSB assembly 1m40/1 keys:", sorted(r.keys())[:8])
    print("  rcsb_assembly_info:", json.dumps(r.get("rcsb_assembly_info", {}))[:220])
    print("  pdbx_struct_assembly:", json.dumps(r.get("pdbx_struct_assembly", {}))[:220])
else:
    print("RCSB probe failed:", r)
