"""Quality filters on the assembly map, and the study sets they define.

Running the raw map found 49 homomer assays. Eleven of them were wrong, and the
way they were wrong is instructive enough to encode as a rule rather than a
one-off correction.

THE EXPERIMENTAL CONSTRUCT DECIDES THE STRUCTURAL REPRESENTATION
-----------------------------------------------------------------
Tsuboyama et al. (2023) measured the folding stability of *isolated* domains,
37-72 residues each, expressed on their own. ARGR_ECOLI_Tsuboyama_2023_1AOY is
a 69-residue DNA-binding domain. Mapping it to 1xxa -- full-length ArgR, a
hexamer -- is not merely a worse structure, it answers a different question:
the experiment never had five neighbouring subunits present, so scoring the
variant inside a hexamer models a molecule that was not measured.

A context representation is only valid if the assembly it depicts existed in
the experiment. That is the principle; these are the filters that enforce it.

  coverage       The assayed region must be most of the structure's modelled
                 span. coverage = (unp_end - unp_start + 1) / seq_len, so
                 values far above 1 mean the structure dwarfs the construct.
                 UBR5_HUMAN scored 48.3. Rejected above COVERAGE_MAX.

  isolated       Assays known to use excised domains (the Tsuboyama series)
  domain         are routed to the control set regardless of what their parent
                 protein does in vivo.

  low coverage   A structure covering a fraction of the assayed region cannot
                 place most mutations. Rejected below COVERAGE_MIN.

Run:  python scripts/curate_homomers.py
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

REF = Path("/root/pg/DMS_substitutions.csv")
MAP = Path("results/assembly_map_best.csv")
OUT = Path("results/study_sets.csv")

COVERAGE_MAX = 1.5   # structure may not greatly exceed the assayed construct
COVERAGE_MIN = 0.70  # structure must place most assayed positions

# Series known to assay excised domains rather than the native protein.
ISOLATED_DOMAIN_SERIES = ("Tsuboyama",)

PDB_IN_NAME = re.compile(r"_([1-9][A-Za-z0-9]{3})$")


def encoded_pdb(dms_id: str) -> str | None:
    """PDB id encoded in the assay name, when there is a real one.

    Tsuboyama ids end in the source PDB ('..._1AOY'). A trailing year
    ('..._2019') matches the same shape, so a letter is required.
    """
    m = PDB_IN_NAME.search(dms_id)
    if not m:
        return None
    code = m.group(1)
    return code.lower() if any(c.isalpha() for c in code) else None


def main() -> None:
    ref = pd.read_csv(REF)
    m = pd.read_csv(MAP)
    m = m.merge(
        ref[["DMS_id", "region_mutated", "selection_assay", "pdb_range"]],
        on="DMS_id", how="left",
    )

    m["isolated_domain"] = m.DMS_id.str.contains("|".join(ISOLATED_DOMAIN_SERIES))
    m["encoded_pdb"] = m.DMS_id.map(encoded_pdb)
    m["coverage"] = pd.to_numeric(m.coverage, errors="coerce")

    reasons = []
    for _, r in m.iterrows():
        if r.isolated_domain:
            reasons.append("isolated_domain_construct")
        elif pd.isna(r.coverage):
            reasons.append("no_coverage")
        elif r.coverage > COVERAGE_MAX:
            reasons.append(f"structure_exceeds_construct({r.coverage:.1f}x)")
        elif r.coverage < COVERAGE_MIN:
            reasons.append(f"low_coverage({r.coverage:.2f})")
        else:
            reasons.append("")
    m["reject_reason"] = reasons
    m["usable"] = m.reject_reason == ""

    def study_set(r):
        if r.isolated_domain:
            return "control_isolated_domain"
        if not r.usable:
            return "excluded"
        if r.assembly_class == "homomer":
            return "primary_homomer"
        if r.assembly_class == "monomer":
            return "control_monomer"
        if r.assembly_class == "heteromer":
            return "secondary_heteromer"
        return "excluded"

    m["study_set"] = m.apply(study_set, axis=1)

    print("=== study sets ===")
    print(m.study_set.value_counts().to_string())
    print()

    print("=== rejections among assays mapped to homomers ===")
    hom_raw = m[m.assembly_class == "homomer"]
    print(f"raw homomer assignments: {len(hom_raw)}")
    print(hom_raw.reject_reason.replace("", "kept").value_counts().to_string())
    print()

    prim = m[m.study_set == "primary_homomer"].copy()
    prim["oligomeric_count"] = pd.to_numeric(prim.oligomeric_count, errors="coerce")
    print(f"=== PRIMARY HOMOMER SET: {len(prim)} assays ===")
    print(prim.coarse_selection_type.value_counts().to_string())
    print()
    print("subunit counts:")
    print(prim.oligomeric_count.value_counts().sort_index().to_string())
    print()
    big = prim[prim.oligomeric_count >= 6].sort_values(
        "oligomeric_count", ascending=False)
    print(f"=== testable for non-monotonicity (>=6 subunits): {len(big)} ===")
    cols = ["DMS_id", "pdb_id", "oligomeric_count", "symmetry",
            "coarse_selection_type", "n_singles", "coverage"]
    print(big[cols].to_string(index=False, max_colwidth=36))
    print()
    print(f"total single mutants in primary set: {int(prim.n_singles.sum()):,}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    m.to_csv(OUT, index=False)
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
