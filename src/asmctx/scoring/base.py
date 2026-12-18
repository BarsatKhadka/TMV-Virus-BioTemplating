"""The scoring contract.

A scorer turns a `ContextStructure` into per-position amino-acid log-probabilities
over the *target chain only*, and nothing else. Mutation effects are then read off
those log-probs. Keeping it to this shape buys three things that matter:

1. One forward pass per (structure, context, model) scores every single mutant at
   every position. The unit of compute is the structure, not the variant. This is
   why a 2.46M-variant benchmark costs a few hundred passes.

2. The mutation-scoring arithmetic lives in one place, so it is provably identical
   across contexts. Delta-rho can then only reflect the structural input, which is
   the entire point of the study.

3. Scorers stay swappable and testable without a GPU.

CONTEXT PARITY
--------------
A scorer must consume neighbour chains as *structure*. Whether it also sees their
*sequence* is a property we control and report, never an accident:

    SequenceExposure.NONE  - neighbour sequences invisible (ProteinMPNN
                             unconditional, ESM-IF1) -- the primary protocol.
    SequenceExposure.FULL  - neighbour sequences visible (ProteinMPNN
                             conditional) -- the deliberate leak arm.

In a homomer the neighbour carries the identical residue at the homologous
position, so FULL lets a model copy rather than reason. That is not a nuisance to
be hidden; it is a quantity to be measured, which is why it is in the type system.
"""

from __future__ import annotations

import abc
from dataclasses import dataclass, field
from enum import Enum

import numpy as np

from ..types import ContextStructure, Mutation, Variant

# Canonical amino-acid ordering. ProteinMPNN's native alphabet, reused everywhere
# so scorers can be compared index-by-index without silent reordering.
ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
AA_TO_IDX = {a: i for i, a in enumerate(ALPHABET)}


class SequenceExposure(str, Enum):
    NONE = "none"
    FULL = "full"


@dataclass(frozen=True)
class LogProbs:
    """Per-position log-probabilities over the target chain.

    values: (L_target, 21) natural-log probabilities, rows summing to ~1.
    """

    values: np.ndarray
    model: str
    context_label: str
    source_id: str
    target_chain: str
    exposure: SequenceExposure
    meta: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.values.ndim != 2 or self.values.shape[1] != len(ALPHABET):
            raise ValueError(
                f"log-probs must be (L, {len(ALPHABET)}), got {self.values.shape}"
            )

    def at(self, pos: int, aa: str) -> float:
        try:
            return float(self.values[pos, AA_TO_IDX[aa]])
        except KeyError:
            raise KeyError(f"{aa!r} is not in the alphabet {ALPHABET}") from None


class Scorer(abc.ABC):
    """Base class. Subclasses implement `log_probs` and declare their exposure."""

    name: str
    exposure: SequenceExposure
    knn_k: int

    @abc.abstractmethod
    def log_probs(self, ctx: ContextStructure) -> LogProbs:
        """Target-chain log-probabilities under this structural context."""

    def score_mutation(self, lp: LogProbs, chain: "object", mut: Mutation) -> float:
        """Log-odds of the substitution: log p(mut) - log p(wt), at that site.

        The wild-type identity is checked against the structure rather than
        trusted. A residue-numbering offset between an assay table and a PDB is
        the single most common way a study like this produces confident
        nonsense, and it is silent unless asserted.
        """
        pos = chain.index_of(mut.resid, mut.icode)
        observed = chain.seq[pos]
        if observed != mut.wt:
            raise ValueError(
                f"wild-type mismatch at {mut.chain_id}:{mut.resid}{mut.icode} -- "
                f"assay says {mut.wt!r}, structure has {observed!r}. "
                f"Residue numbering is misaligned; do not score this system "
                f"until the mapping is fixed."
            )
        return lp.at(pos, mut.mut) - lp.at(pos, mut.wt)

    def score_variant(self, lp: LogProbs, chain: "object", variant: Variant) -> float:
        """Additive over sites for multi-mutants.

        Additivity is an approximation and it is wrong in exactly the cases this
        study cares about (coupled interface residues). It is used anyway because
        it is applied *identically* in every context, so it cannot by itself
        create a Delta-rho. Where multi-mutants dominate an assay, prefer a model
        that scores the full mutant sequence; `supports_full_sequence` says so.
        """
        return float(
            sum(self.score_mutation(lp, chain, m) for m in variant.mutations)
        )

    @property
    def supports_full_sequence(self) -> bool:
        return False

    def describe(self) -> dict:
        return {
            "model": self.name,
            "exposure": self.exposure.value,
            "knn_k": self.knn_k,
        }


def entropy(lp: LogProbs) -> np.ndarray:
    """(L,) per-position Shannon entropy in nats, over the 20 standard residues."""
    v = lp.values[:, :20]
    p = np.exp(v)
    p = p / np.clip(p.sum(axis=1, keepdims=True), 1e-12, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(1.0) * -(p * np.log(np.clip(p, 1e-12, None))).sum(axis=1)


def wt_recovery(lp: LogProbs, seq: str) -> float:
    """Fraction of positions where the argmax residue is the wild type.

    A cheap sanity check with a known expected range: ProteinMPNN recovers
    roughly 40-50% on single chains and more in assemblies. A value near 5%
    means the structure, alphabet or indexing is wrong, and it catches that
    before any correlation is computed.
    """
    pred = np.argmax(lp.values[:, :20], axis=1)
    hits = sum(1 for i, a in enumerate(seq) if a in AA_TO_IDX and pred[i] == AA_TO_IDX[a])
    return hits / max(len(seq), 1)
