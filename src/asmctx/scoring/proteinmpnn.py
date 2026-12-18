"""ProteinMPNN scoring.

Two deliberate departures from the way ProteinMPNN is normally driven.

1. NO PDB ROUND-TRIP.
   The usual path is parse_PDB() on a file written to disk. PDB format stores
   coordinates to three decimals, so writing a structure out and reading it back
   *changes the numbers*. Across contexts that truncation is a difference in the
   input that has nothing to do with assembly, and it is exactly the artefact the
   identical-input control exists to detect. We build tensors straight from the
   in-memory `ContextStructure`, so the target chain's coordinates reaching the
   model are the same float64 values in every context, bit for bit.

2. NO tied_featurize().
   That helper derives chain identity by slicing the last character of keys like
   'seq_chain_A', which silently assumes single-character chain ids -- our
   symmetry-expanded labels ('A_2') would break it -- and it orders chains
   internally in a way we would have to reverse-engineer to slice the target back
   out. We construct X / mask / residue_idx / chain_encoding directly, which is a
   few lines, puts the target chain first by construction, and removes a whole
   class of silent misalignment.

The model fields we build are the complete input to `unconditional_probs`:

    X                   (B, L, 4, 3)  backbone N, CA, C, O
    mask                (B, L)        1 for usable residues
    residue_idx         (B, L)        position index, +100 jump between chains
    chain_encoding_all  (B, L)        1-based chain label

WHY unconditional_probs IS THE RIGHT PRIMARY PROTOCOL
-----------------------------------------------------
`unconditional_probs` zeroes the sequence embedding before decoding: h_S is an
explicit zeros tensor, so no residue identity -- target or neighbour -- reaches
the network. The output is p(s_i | X), structure only.

That matters here more than it would for hetero-complexes. In a homomer every
neighbour chain carries the *same residue* at the homologous position, so any
protocol that reveals neighbour sequence lets the model copy the answer instead
of reasoning from structure, and the resulting Delta-rho would measure copying.
Running structure-only makes ProteinMPNN directly comparable to ESM-IF1, whose
encoder is coordinate-only by construction. The sequence-visible arm is then a
separate, deliberate measurement rather than a confound.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from ..types import ContextStructure
from .base import ALPHABET, LogProbs, Scorer, SequenceExposure

PROTEINMPNN_K = 48
# Chain separation in residue_idx. ProteinMPNN's relative positional encoding
# saturates well below this, so a 100-step gap reads as "different chain".
CHAIN_GAP = 100


def _sequence_indices(ctx: ContextStructure) -> np.ndarray:
    """Alphabet indices for every residue in the context, target chain first.

    Chain order must match `_as_tensors` exactly -- the sequence tensor and the
    coordinate tensor are indexed by the same positions, so any disagreement
    silently pairs a residue's coordinates with another residue's identity.
    Both functions iterate `ctx.chains` in order, which `ContextStructure`
    guarantees starts with the target.

    Unknown residues map to 'X'. In ProteinMPNN's 21-letter alphabet that is
    the last index, which is also what it uses for masked positions.
    """
    lookup = {c: i for i, c in enumerate(ALPHABET)}
    unknown = lookup["X"]
    seq = "".join(c.seq for c in ctx.chains)
    return np.array([[lookup.get(aa, unknown) for aa in seq]], dtype=np.int64)


def _as_tensors(ctx: ContextStructure):
    """ContextStructure -> (X, mask, residue_idx, chain_encoding) as numpy.

    Chain order is `ctx.chains`, target first. Residues whose CA is unresolved
    get mask 0 and their coordinates zeroed: ProteinMPNN pushes masked residues
    to the far end of the neighbour ranking via the distance mask, so zeros
    never enter the graph, but NaN would poison it.
    """
    X_parts, mask_parts, ridx_parts, chain_parts = [], [], [], []
    cursor = 0
    for c_i, chain in enumerate(ctx.chains):
        L = len(chain)
        coords = np.array(chain.coords, dtype=np.float32)
        valid = chain.resolved & ~np.isnan(coords).any(axis=(1, 2))
        coords = np.nan_to_num(coords, nan=0.0)

        X_parts.append(coords)
        mask_parts.append(valid.astype(np.float32))
        ridx_parts.append(np.arange(cursor, cursor + L, dtype=np.int64))
        chain_parts.append(np.full(L, c_i + 1, dtype=np.int64))
        cursor += L + CHAIN_GAP

    return (
        np.concatenate(X_parts, axis=0)[None],
        np.concatenate(mask_parts, axis=0)[None],
        np.concatenate(ridx_parts, axis=0)[None],
        np.concatenate(chain_parts, axis=0)[None],
    )


class ProteinMPNNScorer(Scorer):
    """ProteinMPNN inverse-folding scorer.

    mode='unconditional' is the primary protocol: structure-only, deterministic,
    and free of the homomer sequence leak. mode='conditional' is the leak arm and
    is intentionally not enabled until verified against the checkout's source --
    see `conditional_log_probs`.
    """

    name = "proteinmpnn"
    knn_k = PROTEINMPNN_K

    def __init__(
        self,
        repo_dir: str | Path,
        weights: str = "v_48_020",
        *,
        mode: str = "unconditional",
        device: str = "cpu",
        backbone_noise: float = 0.0,
        k_override: int | None = None,
    ) -> None:
        if mode not in ("unconditional", "conditional"):
            raise ValueError(f"unknown mode {mode!r}")
        self.repo_dir = Path(repo_dir)
        self.weights = weights
        self.mode = mode
        self.device_str = device
        self.backbone_noise = backbone_noise
        # k only sets how many nearest neighbours each residue sees; no learned
        # weight depends on it, so the same checkpoint can be run at other k.
        # Values away from the training k are off-distribution, which is the
        # reason this is a deliberate opt-in and not a default.
        self.k_override = k_override
        self.exposure = (
            SequenceExposure.NONE if mode == "unconditional" else SequenceExposure.FULL
        )
        self._model = None
        self._torch = None

    def _load(self):
        if self._model is not None:
            return
        import torch

        if str(self.repo_dir) not in sys.path:
            sys.path.insert(0, str(self.repo_dir))
        try:
            from protein_mpnn_utils import ProteinMPNN  # type: ignore
        except ImportError as exc:
            raise ImportError(
                f"Could not import protein_mpnn_utils from {self.repo_dir}. "
                "Clone https://github.com/dauparas/ProteinMPNN and pass repo_dir."
            ) from exc

        ckpt_path = self.repo_dir / "vanilla_model_weights" / f"{self.weights}.pt"
        if not ckpt_path.exists():
            alt = list(self.repo_dir.rglob(f"{self.weights}.pt"))
            if not alt:
                raise FileNotFoundError(f"weights {self.weights}.pt not found")
            ckpt_path = alt[0]

        device = torch.device(self.device_str)
        ckpt = torch.load(str(ckpt_path), map_location=device, weights_only=False)

        # backbone_noise must be 0 at inference. ProteinMPNN adds Gaussian noise
        # to coordinates when augment_eps > 0; non-zero here would make scores
        # stochastic and manufacture a Delta-rho out of nothing.
        model = ProteinMPNN(
            ca_only=False,
            num_letters=21,
            node_features=128,
            edge_features=128,
            hidden_dim=128,
            num_encoder_layers=3,
            num_decoder_layers=3,
            augment_eps=self.backbone_noise,
            k_neighbors=(self.k_override if self.k_override is not None
                         else ckpt["num_edges"]),
        )
        model.load_state_dict(ckpt["model_state_dict"])
        model.to(device).eval()

        self._torch = torch
        self._device = device
        self._model = model
        self._ckpt_meta = {
            "num_edges": int(ckpt["num_edges"]),
            "noise_level": ckpt.get("noise_level"),
        }
        if self.k_override is None and int(ckpt["num_edges"]) != PROTEINMPNN_K:
            # Not fatal, but the k-NN displacement analysis is parameterised by
            # this number, so a mismatch must not pass unnoticed.
            import warnings

            warnings.warn(
                f"checkpoint uses k={ckpt['num_edges']}, not {PROTEINMPNN_K}; "
                "pass the same k to asmctx.structure.knn.displacement",
                stacklevel=2,
            )

    def log_probs(self, ctx: ContextStructure) -> LogProbs:
        if self.mode == "conditional":
            return self.conditional_log_probs(ctx)
        self._load()
        torch = self._torch

        X, mask, ridx, chain_enc = _as_tensors(ctx)
        t = lambda a, d: torch.as_tensor(a, dtype=d, device=self._device)  # noqa: E731

        with torch.no_grad():
            out = self._model.unconditional_probs(
                t(X, torch.float32),
                t(mask, torch.float32),
                t(ridx, torch.long),
                t(chain_enc, torch.long),
            )
        values = out[0].cpu().numpy().astype(np.float64)

        n_target = len(ctx.target)
        values = values[:n_target]  # target is chains[0], so it leads the tensor
        if values.shape[0] != n_target:
            raise RuntimeError(
                f"expected {n_target} target rows, got {values.shape[0]}"
            )

        return LogProbs(
            values=values,
            model=self.name,
            context_label=ctx.label,
            source_id=ctx.source_id,
            target_chain=ctx.target_chain,
            exposure=self.exposure,
            meta={
                "weights": self.weights,
                "mode": self.mode,
                "n_chains": ctx.n_chains,
                "n_residues_input": ctx.n_residues,
                "backbone_noise": self.backbone_noise,
                **self._ckpt_meta,
            },
        )

    def conditional_log_probs(
        self, ctx: ContextStructure, *, n_orders: int = 8, seed: int = 0
    ) -> LogProbs:
        """The sequence-visible arm: p(s_i | s_-i, X). Verified against source.

        ProteinMPNN's `conditional_probs` loops over every position flagged in
        chain_M and, for each, forces that position to decode **last** -- so it
        is predicted with every other residue revealed, neighbour chains
        included. That is the maximal-leak setting, and it is what we want to
        measure rather than avoid.

        Two things were pinned down against the checkout before using it:

        * **chain_M marks the positions to be predicted, not the positions to
          be revealed.** We flag only the target chain. Getting this backwards
          would reveal the target residue to itself and produce a spectacular,
          worthless result.
        * **The decoding order is randomised by `randn`.** The target position
          is always last, so it always sees everything, but its neighbours'
          internal representations still depend on their own order. Scores are
          therefore stochastic, and we average over `n_orders` seeded draws.
          The same seeds are used for every context, so order variance cannot
          by itself create a Delta-rho.

        WHY THIS MATTERS FOR HOMOMERS SPECIFICALLY
        In a homomer, every neighbour chain carries the *identical* residue at
        the homologous position. Revealing neighbour sequence therefore hands
        the model the answer by symmetry, and a gain measured this way is
        copying rather than structural reasoning. In a heteromer no such
        correspondence exists. The difference between the two is the quantity
        `scripts/sequence_leak.py` measures.
        """
        self._load()
        torch = self._torch

        X, mask, ridx, chain_enc = _as_tensors(ctx)
        S = _sequence_indices(ctx)

        n_target = len(ctx.target)
        chain_M = np.zeros_like(mask)
        chain_M[0, :n_target] = 1.0  # predict the target chain only

        t = lambda a, d: torch.as_tensor(a, dtype=d, device=self._device)  # noqa: E731
        Xt = t(X, torch.float32)
        maskt = t(mask, torch.float32)
        ridxt = t(ridx, torch.long)
        cet = t(chain_enc, torch.long)
        St = t(S, torch.long)
        cmt = t(chain_M, torch.float32)

        acc = None
        with torch.no_grad():
            for i in range(n_orders):
                g = torch.Generator(device="cpu").manual_seed(seed + i)
                randn = torch.randn(cmt.shape, generator=g).to(self._device)
                lp = self._model.conditional_probs(
                    Xt, St, maskt, cmt, ridxt, cet, randn
                )
                p = torch.exp(lp[0, :n_target].float())
                acc = p if acc is None else acc + p

        probs = (acc / n_orders).cpu().numpy().astype(np.float64)
        probs = np.clip(probs, 1e-12, None)
        probs = probs / probs.sum(axis=1, keepdims=True)
        values = np.log(probs)

        return LogProbs(
            values=values,
            model=self.name,
            context_label=ctx.label,
            source_id=ctx.source_id,
            target_chain=ctx.target_chain,
            exposure=SequenceExposure.FULL,
            meta={
                "weights": self.weights,
                "mode": "conditional",
                "n_orders": n_orders,
                "seed": seed,
                "n_chains": ctx.n_chains,
                "n_residues_input": ctx.n_residues,
            },
        )
