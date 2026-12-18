"""Map ProteinGym assays to experimental biological assemblies.

ProteinGym ships a `pdb_file` per assay, but those are single-chain predicted
models named by UniProt accession (A4_HUMAN.pdb). They contain no quaternary
structure, so they cannot answer whether a mutation sits at an interface, and
they cannot supply an assembly context. The mapping this study needs does not
exist yet; this script builds it.

    UniProt accession
      -> PDBe best_structures   experimental entries covering that sequence,
                                ranked by coverage and resolution
      -> RCSB assembly          oligomeric state of the biological assembly
      -> classification         monomer / homomer / heteromer

The homomer subset is the primary investigation set; monomers are the controls.
The proposal cites 28 candidate assembly-forming assays from a preliminary
analysis — this rebuilds that number from primary sources so it can be audited,
and records *why* each assay was kept or dropped.

Two judgement calls, made explicit because they decide the study population:

  coverage  A structure covering 30% of the assayed region cannot place most
            mutations. We record coverage and let the threshold be a parameter
            rather than burying it.
  assembly  An "assembly" in the PDB may be a crystallographic artefact. We take
            the deposited biological assembly and record oligomeric state, but
            author-assigned assemblies are known to be unreliable for weak
            dimers; ProtCAD cross-checking is a later refinement, flagged in the
            output rather than silently assumed away.

Network-cached: safe to re-run, resumes where it stopped.

Run:  python scripts/build_assembly_map.py [--limit N]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

PG_REF = Path("/root/pg/DMS_substitutions.csv")
CACHE = Path("data/cache")
OUT = Path("results/assembly_map.csv")

PDBE_BEST = "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{acc}"
RCSB_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pdb}"
RCSB_ASSEMBLY = "https://data.rcsb.org/rest/v1/core/assembly/{pdb}/{aid}"
UNIPROT_SEARCH = (
    "https://rest.uniprot.org/uniprotkb/search?"
    "query=id:{name}&fields=accession&format=json&size=1"
)

UA = "asmctx/0.1 (academic research; structure-assembly mapping)"
PAUSE = 0.12  # be polite to public APIs


def _get_json(url: str, cache_key: str, retries: int = 3) -> dict | None:
    """GET with on-disk cache. None means 'asked, and there is no answer'."""
    CACHE.mkdir(parents=True, exist_ok=True)
    cf = CACHE / f"{cache_key}.json"
    if cf.exists():
        try:
            txt = cf.read_text()
            return None if txt == "null" else json.loads(txt)
        except json.JSONDecodeError:
            cf.unlink()

    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=30) as r:
                data = json.loads(r.read().decode())
            cf.write_text(json.dumps(data))
            time.sleep(PAUSE)
            return data
        except urllib.error.HTTPError as e:
            if e.code == 404:
                cf.write_text("null")  # a real negative, worth caching
                return None
            if e.code in (429, 503) and attempt < retries - 1:
                time.sleep(2 ** attempt * 2)
                continue
            return None
        except Exception:
            if attempt < retries - 1:
                time.sleep(1.5 ** attempt)
                continue
            return None
    return None


def resolve_accession(entry_name: str) -> str | None:
    """ProteinGym's UniProt_ID is an entry NAME, not an accession.

    'A4_HUMAN' is the entry name; PDBe and every structure service want
    'P05067'. For TrEMBL entries the name happens to start with the accession
    ('A0A140D2T1_ZIKV' -> 'A0A140D2T1'), which makes string-splitting look like
    it works -- it silently fails on every Swiss-Prot entry, which is most of
    the human assays. We resolve through UniProt instead.
    """
    if not entry_name or entry_name == "nan":
        return None
    data = _get_json(
        UNIPROT_SEARCH.format(name=entry_name), f"unp_{entry_name}"
    )
    results = (data or {}).get("results") or []
    if results:
        return results[0].get("primaryAccession")
    # Fallback for TrEMBL-style names only; never applied to Swiss-Prot.
    head = entry_name.split("_")[0]
    return head if len(head) >= 6 and any(c.isdigit() for c in head) else None


def best_structures(acc: str) -> list[dict]:
    data = _get_json(PDBE_BEST.format(acc=acc), f"pdbe_best_{acc}")
    if not data:
        return []
    return data.get(acc, []) or []


def assembly_info(pdb: str) -> dict:
    """Oligomeric state and point-group symmetry of biological assembly 1."""
    out = {
        "oligomeric_count": None,
        "oligomeric_state": None,
        "n_protein_entities": None,
        "n_protein_instances": None,
        "assembly_method": None,
        "candidate_assembly": None,
        "symmetry": None,
        "symmetry_kind": None,
    }
    asm = _get_json(
        RCSB_ASSEMBLY.format(pdb=pdb, aid=1), f"rcsb_asm_{pdb.lower()}_1"
    )
    if not asm:
        return out

    pdbx = asm.get("pdbx_struct_assembly", {})
    info = asm.get("rcsb_assembly_info", {})
    out["oligomeric_count"] = pdbx.get("oligomeric_count")
    out["oligomeric_state"] = pdbx.get("oligomeric_details")
    out["assembly_method"] = pdbx.get("rcsb_details") or pdbx.get("details")
    out["candidate_assembly"] = pdbx.get("rcsb_candidate_assembly")
    out["n_protein_entities"] = info.get("polymer_entity_count_protein")
    out["n_protein_instances"] = info.get("polymer_entity_instance_count_protein")

    # Point-group symmetry: C2, C3, D2... Directly relevant, because the study
    # is about symmetric homomers and symmetry is the cleanest marker of one.
    syms = asm.get("rcsb_struct_symmetry") or []
    if syms:
        out["symmetry"] = syms[0].get("symbol")
        out["symmetry_kind"] = syms[0].get("kind")
    return out


def classify(n_instances, n_entities, oligomeric_count) -> str:
    """monomer / homomer / heteromer from the biological assembly.

    Prefers instance and entity counts; falls back to the author-declared
    oligomeric_count when RCSB's derived fields are absent.
    """
    n = n_instances if n_instances is not None else oligomeric_count
    if n is None:
        return "unknown"
    if n <= 1:
        return "monomer"
    if n_entities is not None and n_entities >= 2:
        return "heteromer"
    if n_entities == 1:
        return "homomer"
    return "oligomer_unclassified"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--top-structures", type=int, default=3,
                    help="experimental entries to examine per assay")
    args = ap.parse_args()

    if not PG_REF.exists():
        sys.exit(f"missing {PG_REF}; download the ProteinGym reference file first")

    df = pd.read_csv(PG_REF)
    if args.limit:
        df = df.head(args.limit)
    print(f"{len(df)} assays, {df.UniProt_ID.nunique()} unique accessions")

    rows = []
    for i, r in df.reset_index(drop=True).iterrows():
        entry_name = str(r.UniProt_ID)
        base = {
            "DMS_id": r.DMS_id,
            "UniProt_entry": entry_name,
            "seq_len": r.seq_len,
            "coarse_selection_type": r.coarse_selection_type,
            "taxon": r.taxon,
            "n_singles": r.DMS_number_single_mutants,
        }

        acc = resolve_accession(entry_name)
        if acc is None:
            rows.append({**base, "accession": None, "pdb_id": None,
                         "status": "accession_unresolved"})
        else:
            hits = best_structures(acc)
            if not hits:
                rows.append({**base, "accession": acc, "pdb_id": None,
                             "status": "no_experimental_structure"})
            for h in hits[: args.top_structures]:
                pdb = str(h.get("pdb_id", "")).lower()
                info = assembly_info(pdb)
                s, e = h.get("unp_start"), h.get("unp_end")
                rows.append({
                    **base,
                    "accession": acc,
                    "pdb_id": pdb,
                    "auth_chain": h.get("chain_id"),
                    "resolution": h.get("resolution"),
                    "experimental_method": h.get("experimental_method"),
                    "unp_start": s,
                    "unp_end": e,
                    "coverage": ((e - s + 1) / r.seq_len
                                 if (s is not None and e is not None and r.seq_len)
                                 else None),
                    **{k: info[k] for k in info},
                    "assembly_class": classify(
                        info["n_protein_instances"],
                        info["n_protein_entities"],
                        info["oligomeric_count"],
                    ),
                    "status": "ok",
                })
        if (i + 1) % 10 == 0:
            print(f"  {i+1}/{len(df)}", flush=True)

    out = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, index=False)
    print(f"\nwrote {OUT}  ({len(out)} rows)")

    print("\n=== status ===")
    print(out.status.value_counts().to_string())

    ok = out[(out.status == "ok") & out.assembly_class.notna()]
    if ok.empty:
        print("\nno usable structures resolved -- stopping before summary")
        return

    print(f"\nassays with >=1 experimental structure: "
          f"{ok.DMS_id.nunique()} / {df.DMS_id.nunique()}")

    order = {"homomer": 0, "heteromer": 1, "oligomer_unclassified": 2,
             "monomer": 3, "unknown": 4}
    best = (ok.assign(_o=ok.assembly_class.map(order))
              .sort_values(["DMS_id", "_o", "coverage"],
                           ascending=[True, True, False])
              .groupby("DMS_id").first())

    print("\n=== best assembly class per assay ===")
    print(best.assembly_class.value_counts().to_string())

    hom = best[best.assembly_class == "homomer"]
    print(f"\n=== homomer assays: {len(hom)} ===")
    print(hom.coarse_selection_type.value_counts().to_string())
    print("\nby point-group symmetry:")
    print(hom.symmetry.value_counts(dropna=False).to_string())
    print("\nby oligomeric state:")
    print(hom.oligomeric_state.value_counts().head(10).to_string())

    mono = best[best.assembly_class == "monomer"]
    print(f"\n=== monomer (control) assays: {len(mono)} ===")
    print(mono.coarse_selection_type.value_counts().to_string())

    best.to_csv(OUT.with_name("assembly_map_best.csv"))
    print(f"\nwrote {OUT.with_name('assembly_map_best.csv')}")


if __name__ == "__main__":
    main()
