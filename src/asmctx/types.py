"""Core data types.

Design invariant that the whole study rests on:

    The target chain's coordinates, sequence and residue order are *bit-identical*
    across every context representation derived from the same parent assembly.

Every context is produced by *selecting chains from one already-parsed assembly*.
Nothing is ever re-parsed, re-ordered or re-superposed per context. If you find
yourself writing code that rebuilds the target chain, stop: that is precisely the
pipeline artefact the `identical_input` control exists to catch.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Iterable, Sequence

import numpy as np

# Backbone atom order used everywhere. Both ProteinMPNN and ESM-IF1 expect
# N, CA, C, O in this order; do not permute.
BACKBONE_ATOMS: tuple[str, ...] = ("N", "CA", "C", "O")
N_IDX, CA_IDX, C_IDX, O_IDX = 0, 1, 2, 3

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Common modified residues mapped to their parent.
    "MSE": "M", "SEC": "U", "PYL": "O", "HSD": "H", "HSE": "H", "HSP": "H",
    "CSO": "C", "PTR": "Y", "SEP": "S", "TPO": "T", "KCX": "K", "LLP": "K",
}


@dataclass(frozen=True)
class Chain:
    """One polypeptide chain with backbone coordinates.

    coords: (L, 4, 3) float64, atom order N/CA/C/O. NaN marks an unresolved atom.
    seq:    length-L one-letter sequence, 'X' for anything unmapped.
    resids: (L,) int author residue numbers (may be non-contiguous).
    icodes: (L,) insertion codes, '' when absent. Needed to address residues
            unambiguously in antibodies and other insertion-coded structures.
    """

    chain_id: str
    seq: str
    coords: np.ndarray
    resids: np.ndarray
    icodes: np.ndarray

    def __post_init__(self) -> None:
        L = len(self.seq)
        if self.coords.shape != (L, 4, 3):
            raise ValueError(
                f"chain {self.chain_id}: coords shape {self.coords.shape} "
                f"does not match sequence length {L} (expected ({L}, 4, 3))"
            )
        if self.resids.shape != (L,) or self.icodes.shape != (L,):
            raise ValueError(
                f"chain {self.chain_id}: resids/icodes length does not match "
                f"sequence length {L}"
            )

    def __len__(self) -> int:
        return len(self.seq)

    @property
    def ca(self) -> np.ndarray:
        """(L, 3) CA coordinates. May contain NaN."""
        return self.coords[:, CA_IDX, :]

    @property
    def resolved(self) -> np.ndarray:
        """(L,) bool — residues with a usable CA."""
        return ~np.isnan(self.coords[:, CA_IDX, :]).any(axis=-1)

    def index_of(self, resid: int, icode: str = "") -> int:
        """Row index for an author residue number. Raises if absent/ambiguous."""
        hits = np.flatnonzero((self.resids == resid) & (self.icodes == icode))
        if len(hits) == 0:
            raise KeyError(
                f"residue {resid}{icode!r} not present in chain {self.chain_id}"
            )
        if len(hits) > 1:
            raise KeyError(
                f"residue {resid}{icode!r} is ambiguous in chain {self.chain_id} "
                f"({len(hits)} matches) — structure has duplicate numbering"
            )
        return int(hits[0])

    def fingerprint(self) -> str:
        """Stable hash of the chain's identity-defining content.

        Used by the identical-input control to prove a target chain survived
        context construction untouched. Covers sequence, coordinates (NaN-aware)
        and residue numbering.
        """
        import hashlib

        h = hashlib.sha256()
        h.update(self.seq.encode())
        # tobytes() on a NaN-containing array is deterministic because we never
        # produce signalling NaNs; np.nan has one bit pattern here.
        h.update(np.ascontiguousarray(self.coords, dtype=np.float64).tobytes())
        h.update(np.ascontiguousarray(self.resids, dtype=np.int64).tobytes())
        h.update("|".join(self.icodes.tolist()).encode())
        return h.hexdigest()


@dataclass(frozen=True)
class Assembly:
    """A parsed biological assembly: the single source of truth for one system.

    All context representations are chain-subsets of this object.
    """

    source_id: str  # e.g. "6SAE" or "6SAE:assembly1"
    chains: tuple[Chain, ...]

    def __post_init__(self) -> None:
        ids = [c.chain_id for c in self.chains]
        if len(set(ids)) != len(ids):
            dupes = sorted({i for i in ids if ids.count(i) > 1})
            raise ValueError(f"{self.source_id}: duplicate chain ids {dupes}")

    def __len__(self) -> int:
        return len(self.chains)

    def chain(self, chain_id: str) -> Chain:
        for c in self.chains:
            if c.chain_id == chain_id:
                return c
        raise KeyError(
            f"chain {chain_id!r} not in {self.source_id} "
            f"(have: {[c.chain_id for c in self.chains]})"
        )

    @property
    def chain_ids(self) -> tuple[str, ...]:
        return tuple(c.chain_id for c in self.chains)


@dataclass(frozen=True)
class ContextStructure:
    """An assembly subset presented to a model.

    The target chain is always `chains[0]`. Models must score only the target.
    `label` records provenance, e.g. 'sub', 'min', 'asm:6', 'asm:6/scrambled'.
    """

    source_id: str
    target_chain: str
    chains: tuple[Chain, ...]
    label: str

    def __post_init__(self) -> None:
        if not self.chains:
            raise ValueError("ContextStructure needs at least the target chain")
        if self.chains[0].chain_id != self.target_chain:
            raise ValueError(
                f"target chain {self.target_chain!r} must be chains[0], "
                f"got {self.chains[0].chain_id!r}. The scorers rely on this."
            )

    @property
    def target(self) -> Chain:
        return self.chains[0]

    @property
    def neighbours(self) -> tuple[Chain, ...]:
        return self.chains[1:]

    @property
    def n_chains(self) -> int:
        return len(self.chains)

    @property
    def n_residues(self) -> int:
        return sum(len(c) for c in self.chains)

    def with_label(self, label: str) -> "ContextStructure":
        return replace(self, label=label)


@dataclass(frozen=True)
class Mutation:
    """A single substitution, addressed in author numbering on the target chain.

    `wt` is asserted against the structure at build time — a silent
    off-by-one in residue numbering is the most common way this kind of study
    produces confident nonsense, so we never trust the mapping implicitly.
    """

    chain_id: str
    resid: int
    wt: str
    mut: str
    icode: str = ""

    def __str__(self) -> str:
        return f"{self.wt}{self.resid}{self.icode}{self.mut}"


@dataclass(frozen=True)
class Variant:
    """One measured variant: one or more substitutions plus its assay value."""

    mutations: tuple[Mutation, ...]
    value: float
    variant_id: str = ""

    def __str__(self) -> str:
        return self.variant_id or ":".join(str(m) for m in self.mutations)


def seq_from_resnames(resnames: Iterable[str]) -> str:
    return "".join(THREE_TO_ONE.get(r.upper(), "X") for r in resnames)


def as_str_array(values: Sequence[str]) -> np.ndarray:
    """Insertion codes as a fixed-width unicode array, blanks normalised."""
    cleaned = [("" if v is None else str(v).strip()) for v in values]
    return np.array(cleaned, dtype="<U4")
