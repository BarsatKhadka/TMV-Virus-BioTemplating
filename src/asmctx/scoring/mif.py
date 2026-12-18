"""MIF (Masked Inverse Folding) scorer -- a third architecture.

Why it is worth having: ProteinMPNN propagates messages over a capped
48-neighbour graph and ESM-IF1 applies global attention over a GVP encoder.
MIF is a third design -- a GNN over a k = 20 graph of Cb distances, dihedrals
and angles, with no sequence input needed when every position is masked.

Three properties matter for this project:

  * k = 20 is the smallest neighbour budget of the three models, so the
    capacity/displacement account of section 3.4 predicts the largest foreign
    intrusion here.
  * `process_coords` is purely geometric and carries NO chain information, so
    concatenated chains form inter-chain edges by distance alone. Unlike
    ProteinMPNN there is no chain encoding and unlike ESM-IF1 no padding
    break, which is a real difference to report rather than hide: dihedrals
    spanning a chain boundary are computed between non-bonded residues.
  * Masking every position gives p(aa | structure), the analogue of
    ProteinMPNN's `unconditional_probs`, so no homomer sequence leak
    (section 3.8) can enter.
"""
from __future__ import annotations

import numpy as np
import torch

from ..types import ContextStructure
from .base import ALPHABET, LogProbs, Scorer, SequenceExposure


class MIFScorer(Scorer):
    """Structure-only MIF log-probabilities over the target chain."""

    model_name = "mif"
    exposure = SequenceExposure.NONE

    def __init__(self, device: str = "cpu") -> None:
        from sequence_models.pretrained import load_model_and_alphabet

        self._device = device
        self._model, self._collater = load_model_and_alphabet("mif")
        self._model = self._model.to(device).eval()
        tok = self._collater.sequence_collater.tokenizer
        self._tok = tok
        # mask token: every position is masked so the readout is structural
        self._mask_char = getattr(tok, "mask", "#")

    def _coords(self, ctx: ContextStructure) -> dict:
        """N/CA/C for the whole context, target chain first.

        Chain order must match the sequence passed to the collater: the graph
        and the token array are indexed by the same positions.
        """
        N, CA, C = [], [], []
        for ch in ctx.chains:
            N.append(ch.coords[:, 0, :])
            CA.append(ch.coords[:, 1, :])
            C.append(ch.coords[:, 2, :])
        return {"N": np.concatenate(N), "CA": np.concatenate(CA),
                "C": np.concatenate(C)}

    def log_probs(self, ctx: ContextStructure) -> LogProbs:
        from sequence_models.pdb_utils import process_coords

        co = self._coords(ctx)
        n_total = len(co["CA"])
        dist, omega, theta, phi = process_coords(co)
        # The collater's node-feature path calls torch.diagonal, so the
        # geometry must arrive as tensors; process_coords returns numpy.
        dist, omega, theta, phi = (
            torch.from_numpy(np.asarray(x, dtype=np.float32))
            for x in (dist, omega, theta, phi))
        seq = self._mask_char * n_total
        batch = [(seq, dist, omega, theta, phi)]
        src, nodes, edges, connections, edge_mask = self._collater(batch)
        with torch.no_grad():
            logits = self._model(src.to(self._device), nodes.to(self._device),
                                 edges.to(self._device),
                                 connections.to(self._device),
                                 edge_mask.to(self._device), result="logits")
        lp = torch.log_softmax(logits.float(), dim=-1)[0].cpu().numpy()

        # map MIF's vocabulary onto the project alphabet
        n_target = len(ctx.chains[0])
        out = np.full((n_target, len(ALPHABET)), -np.inf, dtype=np.float64)
        for j, aa in enumerate(ALPHABET):
            idx = self._tok.tokenize([aa])[0] if hasattr(self._tok, "tokenize") else None
            if idx is None:
                continue
            k = int(idx)
            if 0 <= k < lp.shape[-1]:
                out[:, j] = lp[:n_target, k]
        # renormalise over the 20 canonical residues
        m = np.isfinite(out[:, :20])
        z = np.logaddexp.reduce(np.where(m, out[:, :20], -np.inf), axis=1,
                                keepdims=True)
        out[:, :20] = out[:, :20] - z
        return LogProbs(values=out, model=self.model_name,
                        context_label=ctx.label, source_id=ctx.source_id,
                        target_chain=ctx.target_chain, exposure=self.exposure,
                        meta={"k_neighbours": 20, "n_context": n_total})
