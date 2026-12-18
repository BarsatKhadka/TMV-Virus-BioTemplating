"""ESM-IF1 scoring.

ESM-IF1 is an encoder-decoder: a GVP-GNN + Transformer encoder over backbone
*coordinates*, and an autoregressive Transformer decoder over the target
sequence. Encoder and decoder lengths are independent, which is what makes the
complex setup work -- the encoder sees every chain's geometry while the decoder
only ever emits the target chain.

NO SEQUENCE LEAK, BY CONSTRUCTION
---------------------------------
Nothing in the input path carries a neighbour's residue identity. `coords` is
geometry; the only sequence supplied is the target's own. In a homomer -- where
every neighbour holds the identical residue at the homologous position -- that
guarantee is the difference between measuring structural reasoning and measuring
self-copying. ProteinMPNN reaches the same place only when run with
`unconditional_probs`; here it is unavoidable. The two models are therefore
directly comparable under the primary protocol.

THREE CONVENTION DIFFERENCES FROM ProteinMPNN
----------------------------------------------
Each would silently corrupt results if carried across:

  atoms     ESM-IF1 takes N, CA, C only (L x 3 x 3). ProteinMPNN takes
            N, CA, C, O. We slice; we do not reorder.
  missing   ESM-IF1 expects NaN for unresolved residues and derives its own
            padding mask from them. ProteinMPNN wants zeros plus an explicit
            mask. Passing zeros here would place phantom atoms at the origin.
  chains    ESM-IF1 separates chains with 10 rows of NaN padding rather than a
            residue-index jump.

SCORING
-------
One teacher-forced pass over the wild-type sequence yields
p(s_i | s_<i^WT, X) at every position, so every single mutant is scored from a
single forward pass.

This is the WT-marginal approximation: the autoregressive prefix is held at
wild type rather than at the mutant. It is an approximation, and it is applied
*identically* in every structural context, so it cannot by itself produce a
Delta-rho. Only the structure changes between contexts. Where an assay is
dominated by multi-mutants, `score_full_sequence` does the exact thing at one
forward pass per variant.
"""

from __future__ import annotations

import numpy as np

from ..types import ContextStructure
from .base import ALPHABET, LogProbs, Scorer, SequenceExposure

ESM_IF1_K = 30
PAD_BETWEEN_CHAINS = 10


def _install_biotite_shim() -> None:
    """Alias `filter_backbone`, which biotite 1.x renamed.

    fair-esm 2.0.0 (2022) imports `biotite.structure.filter_backbone` at module
    load. Biotite 1.x renamed it to `filter_peptide_backbone` with identical
    behaviour -- the N, CA and C atoms of amino acids -- so the alias is exact,
    not a guess.

    Aliasing beats pinning biotite back to 0.x, which would mean validating the
    structure loader a second time against an older API. Nothing in our path
    calls it: we build coordinates ourselves and never use esm's PDB reader.
    """
    import biotite.structure as bs

    if not hasattr(bs, "filter_backbone"):
        bs.filter_backbone = bs.filter_peptide_backbone  # type: ignore[attr-defined]


class ESMIF1Scorer(Scorer):
    """ESM-IF1 inverse-folding scorer. Structure-only context, always."""

    name = "esm_if1"
    exposure = SequenceExposure.NONE
    knn_k = ESM_IF1_K

    def __init__(self, device: str = "cpu", *, padding_length: int = PAD_BETWEEN_CHAINS):
        self.device_str = device
        self.padding_length = padding_length
        self._model = None

    def _load(self) -> None:
        if self._model is not None:
            return
        _install_biotite_shim()
        import esm
        import torch

        model, alphabet = esm.pretrained.esm_if1_gvp4_t16_142M_UR50()
        model = model.eval().to(torch.device(self.device_str))
        # Inference only: dropout would make scores stochastic and manufacture a
        # Delta-rho out of sampling noise.
        for p in model.parameters():
            p.requires_grad_(False)

        from esm.inverse_folding.util import CoordBatchConverter

        self._torch = torch
        self._device = torch.device(self.device_str)
        self._model = model
        self._alphabet = alphabet
        self._converter = CoordBatchConverter(alphabet)
        # Column indices of our 21-letter alphabet inside ESM's vocabulary.
        self._cols = [alphabet.get_idx(a) for a in ALPHABET]

    def _concat_coords(self, ctx: ContextStructure) -> np.ndarray:
        """Target chain first, then each neighbour behind NaN padding.

        Mirrors esm.inverse_folding.multichain_util._concatenate_coords, but
        built from our own chain ordering so the target block is guaranteed to
        lead -- the same invariant the rest of the pipeline relies on.
        """
        pad = np.full((self.padding_length, 3, 3), np.nan, dtype=np.float32)
        parts: list[np.ndarray] = [np.asarray(ctx.target.coords[:, :3, :], dtype=np.float32)]
        for chain in ctx.neighbours:
            parts.append(pad)
            parts.append(np.asarray(chain.coords[:, :3, :], dtype=np.float32))
        return np.concatenate(parts, axis=0)

    def log_probs(self, ctx: ContextStructure) -> LogProbs:
        self._load()
        torch = self._torch

        all_coords = self._concat_coords(ctx)
        seq = ctx.target.seq
        n_target = len(seq)

        batch = [(all_coords, None, seq)]
        coords, confidence, _strs, tokens, padding_mask = self._converter(
            batch, device=self._device
        )

        # tokens = [cls, s_0, ..., s_{L-1}, eos]; the decoder is fed all but the
        # last, so logits[..., i] predicts tokens[i+1] = s_i. Position i of the
        # logits therefore lines up with residue i with no further offset.
        prev_output_tokens = tokens[:, :-1]
        with torch.no_grad():
            logits, _extra = self._model.forward(
                coords, padding_mask, confidence, prev_output_tokens
            )

        # logits: (B, vocab, L_dec). Normalise over the vocabulary axis.
        full = torch.log_softmax(logits.float(), dim=1)
        sel = full[0, self._cols, :n_target]  # (21, L_target)
        values = sel.transpose(0, 1).cpu().numpy().astype(np.float64)

        if values.shape != (n_target, len(ALPHABET)):
            raise RuntimeError(
                f"expected ({n_target}, {len(ALPHABET)}) log-probs, got {values.shape}"
            )

        # Renormalise across our 21 letters so rows are a proper distribution.
        # ProteinMPNN already softmaxes over exactly these 21, so this makes the
        # two models numerically comparable. It cannot affect mutation scores:
        # a shared log-normaliser cancels in log p(mut) - log p(wt).
        values = values - _logsumexp(values, axis=1, keepdims=True)

        return LogProbs(
            values=values,
            model=self.name,
            context_label=ctx.label,
            source_id=ctx.source_id,
            target_chain=ctx.target_chain,
            exposure=self.exposure,
            meta={
                "n_chains": ctx.n_chains,
                "n_residues_input": int(all_coords.shape[0]),
                "padding_length": self.padding_length,
                "scoring": "wt_marginal",
            },
        )

    @property
    def supports_full_sequence(self) -> bool:
        return True

    def score_full_sequence(self, ctx: ContextStructure, sequence: str) -> float:
        """Exact average log-likelihood of `sequence` on the target chain.

        One forward pass per sequence, so this is the expensive path. Use it for
        multi-mutant assays where additivity over WT-marginal terms is the weak
        link, and for spot-checking that the cheap path ranks variants the same
        way.
        """
        self._load()
        torch = self._torch
        if len(sequence) != len(ctx.target):
            raise ValueError(
                f"sequence length {len(sequence)} != target chain length "
                f"{len(ctx.target)}"
            )

        all_coords = self._concat_coords(ctx)
        batch = [(all_coords, None, sequence)]
        coords, confidence, _s, tokens, padding_mask = self._converter(
            batch, device=self._device
        )
        prev_output_tokens = tokens[:, :-1]
        target = tokens[:, 1:]
        with torch.no_grad():
            logits, _ = self._model.forward(
                coords, padding_mask, confidence, prev_output_tokens
            )
            loss = torch.nn.functional.cross_entropy(
                logits, target, reduction="none"
            )[0]
        keep = (target[0] != self._alphabet.padding_idx).float()
        return float(-(loss * keep).sum() / keep.sum())


def _logsumexp(a: np.ndarray, axis: int, keepdims: bool = False) -> np.ndarray:
    m = np.max(a, axis=axis, keepdims=True)
    out = m + np.log(np.sum(np.exp(a - m), axis=axis, keepdims=True))
    return out if keepdims else np.squeeze(out, axis=axis)
