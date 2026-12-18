"""Loading ProteinGym assays and mapping them onto structures.

The residue mapping is the dangerous step in this whole project. An assay
numbers mutations against its own `target_seq`; a PDB numbers residues however
the depositor chose, often with a construct offset, missing termini and
internal gaps. Those two numbering schemes agree by coincidence more often than
by rule, and when they disagree the pipeline does not crash -- it scores the
wrong residues and returns a plausible, slightly-too-low correlation.

That failure is invisible in every downstream plot. So the mapping here is
built by sequence alignment rather than arithmetic, and every mapped position
is checked: the residue the assay calls wild type must be the residue the
structure actually has. Positions that fail are dropped and counted, never
coerced.

ProteinGym mutant syntax: 'A26G' for a single, 'A26G:L31P' for a multiple,
with positions 1-based into `target_seq`.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from ..types import Chain, Mutation, Variant

PG_ROOT = Path("/root/pg")
DMS_DIR = PG_ROOT / "DMS_ProteinGym_substitutions"
REFERENCE = PG_ROOT / "DMS_substitutions.csv"


@dataclass(frozen=True)
class MappingReport:
    """What the structure mapping actually achieved. Printed, never hidden."""

    assay_id: str
    n_variants_total: int
    n_variants_mapped: int
    n_positions_assayed: int
    n_positions_mapped: int
    n_wt_mismatch: int
    n_outside_structure: int
    identity: float

    def summary(self) -> str:
        return (
            f"{self.assay_id}: {self.n_variants_mapped}/{self.n_variants_total} "
            f"variants, {self.n_positions_mapped}/{self.n_positions_assayed} "
            f"positions (identity {self.identity:.1%}, "
            f"{self.n_wt_mismatch} wt-mismatch, "
            f"{self.n_outside_structure} outside structure)"
        )


def reference_table() -> pd.DataFrame:
    return pd.read_csv(REFERENCE)


def load_assay(dms_id: str) -> pd.DataFrame:
    """One assay's measurements. Columns: mutant, DMS_score, DMS_score_bin."""
    path = DMS_DIR / f"{dms_id}.csv"
    if not path.exists():
        raise FileNotFoundError(f"no assay file at {path}")
    return pd.read_csv(path)


def parse_mutant(token: str) -> list[tuple[str, int, str]]:
    """'A26G:L31P' -> [('A', 26, 'G'), ('L', 31, 'P')]."""
    out = []
    for part in str(token).split(":"):
        part = part.strip()
        if len(part) < 3:
            raise ValueError(f"unparseable mutation {part!r}")
        wt, mut = part[0], part[-1]
        pos = int(part[1:-1])
        out.append((wt, pos, mut))
    return out


def align_sequences(target_seq: str, chain_seq: str) -> dict[int, int]:
    """Map 1-based target_seq positions to 0-based chain indices.

    Global alignment with BLOSUM62 rather than an offset calculation, because
    structures routinely have internal gaps that no single offset can absorb.
    """
    import biotite.sequence as seq
    import biotite.sequence.align as align

    a = seq.ProteinSequence(target_seq.replace("X", "A"))
    b = seq.ProteinSequence(chain_seq.replace("X", "A"))
    matrix = align.SubstitutionMatrix.std_protein_matrix()
    alns = align.align_optimal(a, b, matrix, gap_penalty=(-10, -1), terminal_penalty=False)
    trace = alns[0].trace

    mapping: dict[int, int] = {}
    for ia, ib in trace:
        if ia >= 0 and ib >= 0:
            mapping[int(ia) + 1] = int(ib)
    return mapping


def map_assay_to_chain(
    dms_id: str,
    target_seq: str,
    chain: Chain,
    df: pd.DataFrame | None = None,
    *,
    score_column: str = "DMS_score",
) -> tuple[list[Variant], MappingReport]:
    """Build Variants addressed in the chain's author numbering.

    A variant is kept only if *every* one of its substitutions maps to a
    resolved residue whose structural identity matches the assay's wild type.
    Partially-mapped multi-mutants are dropped rather than scored on a subset,
    because a partial score is not comparable with a complete one.
    """
    if df is None:
        df = load_assay(dms_id)

    mapping = align_sequences(target_seq, chain.seq)
    matched = sum(
        1 for p, i in mapping.items()
        if p <= len(target_seq) and target_seq[p - 1] == chain.seq[i]
    )
    identity = matched / max(len(mapping), 1)

    variants: list[Variant] = []
    assayed_positions: set[int] = set()
    mapped_positions: set[int] = set()
    n_mismatch = 0
    n_outside = 0

    for _, row in df.iterrows():
        try:
            subs = parse_mutant(row["mutant"])
        except ValueError:
            continue

        muts: list[Mutation] = []
        ok = True
        for wt, pos, mut in subs:
            assayed_positions.add(pos)
            idx = mapping.get(pos)
            if idx is None or not chain.resolved[idx]:
                n_outside += 1
                ok = False
                continue
            if chain.seq[idx] != wt:
                n_mismatch += 1
                ok = False
                continue
            mapped_positions.add(pos)
            muts.append(
                Mutation(
                    chain_id=chain.chain_id,
                    resid=int(chain.resids[idx]),
                    wt=wt,
                    mut=mut,
                    icode=str(chain.icodes[idx]),
                )
            )
        if ok and muts:
            variants.append(
                Variant(
                    mutations=tuple(muts),
                    value=float(row[score_column]),
                    variant_id=str(row["mutant"]),
                )
            )

    report = MappingReport(
        assay_id=dms_id,
        n_variants_total=len(df),
        n_variants_mapped=len(variants),
        n_positions_assayed=len(assayed_positions),
        n_positions_mapped=len(mapped_positions),
        n_wt_mismatch=n_mismatch,
        n_outside_structure=n_outside,
        identity=identity,
    )
    return variants, report


def score_variants(scorer, log_probs, chain: Chain, variants: list[Variant]):
    """(scores, values) arrays aligned to `variants`, NaN where unscorable."""
    scores = np.full(len(variants), np.nan)
    values = np.array([v.value for v in variants], dtype=float)
    for i, v in enumerate(variants):
        try:
            scores[i] = scorer.score_variant(log_probs, chain, v)
        except (KeyError, ValueError):
            pass
    return scores, values
