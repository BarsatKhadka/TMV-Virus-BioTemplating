"""How was each analysed biological assembly assigned?

The limitation list said assemblies were "author-assigned, unverified against
ProtCAD", and ProtCAD is down (HTTP 521). Every mmCIF records provenance for
each assembly in _pdbx_struct_assembly.details: author_defined_assembly,
software_defined_assembly (PISA), or author_and_software_defined_assembly. The
last means an independent software prediction agrees with the authors. That is
a partial substitute for ProtCAD and it is readable offline.
"""
import json
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, "src")

def details(cif: Path) -> dict[str, str]:
    t = cif.read_text(errors="ignore")
    out = {}
    m = re.search(r"loop_\s*\n((?:_pdbx_struct_assembly\.\w+\s*\n)+)(.*?)(?=\n#|\nloop_|\n_)", t, re.S)
    if m:
        cols = [c.strip().split(".")[1] for c in m.group(1).strip().splitlines()]
        for line in m.group(2).strip().splitlines():
            parts = line.split(None, len(cols) - 1)
            if len(parts) == len(cols):
                d = dict(zip(cols, parts))
                out[d["id"]] = d.get("details", "?").strip("'\" ")
        return out
    for k in re.finditer(r"_pdbx_struct_assembly\.(id|details)\s+(\S.*)", t):
        pass
    mm = re.search(r"_pdbx_struct_assembly\.details\s+('?[\w ]+'?)", t)
    mi = re.search(r"_pdbx_struct_assembly\.id\s+(\S+)", t)
    if mm and mi:
        out[mi.group(1)] = mm.group(1).strip("'")
    return out

pdbs = set()
for f in ("results/benchmark_combined.json",):
    pdbs |= {r["pdb_id"].lower() for r in json.load(open(f))}
pdbs |= {r["pdb"].lower() for r in json.load(open("results/skempi_arm.json"))}

res, rows = Counter(), []
for pdb in sorted(pdbs):
    cif = Path("data/structures") / f"{pdb}.cif"
    if not cif.exists():
        res["file not cached"] += 1
        continue
    d = details(cif)
    first = d.get("1", next(iter(d.values()), "unknown")).strip()
    res[first] += 1
    rows.append({"pdb": pdb, "assembly1_details": first, "n_assemblies": len(d)})

print(f"{len(pdbs)} structures analysed")
for k, v in res.most_common():
    print(f"  {v:3d}  {k}")
Path("results/assembly_provenance.json").write_text(json.dumps(
    {"counts": dict(res), "rows": rows}, indent=2))
print("wrote results/assembly_provenance.json")
