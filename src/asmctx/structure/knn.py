"""k-nearest-neighbour displacement.

Both models encode a residue from a fixed-size neighbour graph:

    ProteinMPNN   k = 48   (the '48' in the v_48_020 weights)
    ESM-IF1       k = 30   (GVP-GNN encoder top_k)

The graph is capped. So when neighbouring chains enter the input, foreign
residues do not simply *add* information -- they compete for slots and push the
target's own intra-chain neighbours out. Adding context subtracts context.

There is an exact identity here worth stating, because it makes the metric
sharp rather than hand-wavy. Within the target chain the distance ordering is
unchanged by adding neighbours. So the own-chain members of the context k-NN
are precisely the top (k - n_foreign) of the subunit k-NN:

    retained(i) = k - n_foreign(i)        whenever len(target) >= k

The whole displacement effect is therefore carried by one quantity,
`n_foreign` -- how many foreign residues intrude into each target residue's
graph. It is pure geometry, costs nothing to compute, and gives a per-residue
prediction of where context can change a score *at all*: a residue with
n_foreign = 0 is seen identically in both contexts, so any score difference it
shows is pipeline noise, not assembly context.

TWO CHANNELS, NOT ONE
---------------------
An earlier version of this module claimed that a residue with n_foreign = 0
receives a "provably identical" input in both contexts, and could therefore
serve as a geometric noise floor. Measurement refuted that
(`scripts/control_identical_input.py`, TMV 6SAE, ProteinMPNN v_48_020):

    at k = 1, the 53 residues with n_foreign = 0 still moved by up to
    0.584 nats, against a 4.685 nat maximum across all residues.

The k-NN graph is only the *first hop*. ProteinMPNN runs three encoder layers
of message passing, so a residue's effective receptive field is roughly three
hops and foreign context reaches residues that never touch a foreign neighbour
directly. Assembly context therefore arrives through two channels:

    direct   -- foreign residues inside the residue's own k-NN (n_foreign)
    indirect -- foreign influence relayed through its own-chain neighbours

`n_foreign` measures the direct channel exactly. Residues with n_foreign = 0
isolate the indirect channel, which is what `indirect_only_positions` returns.
Neither is a noise floor. The noise floor is separately known to be exactly
zero: `unconditional_probs` at backbone_noise = 0 is bitwise deterministic, so
any score difference between contexts is signal.
"""

from __future__ import annotations

import numpy as np

from ..types import ContextStructure

PROTEINMPNN_K = 48
ESM_IF1_K = 30


def _stacked_ca(ctx: ContextStructure) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """CA coordinates of every chain, concatenated target-first.

    Returns (ca, is_target, resolved) where all three are indexed identically
    and `ca` rows for unresolved residues are NaN.
    """
    ca = np.concatenate([c.ca for c in ctx.chains], axis=0)
    is_target = np.concatenate(
        [
            np.full(len(c), i == 0, dtype=bool)
            for i, c in enumerate(ctx.chains)
        ]
    )
    resolved = np.concatenate([c.resolved for c in ctx.chains], axis=0)
    return ca, is_target, resolved


def foreign_intrusion(ctx: ContextStructure, k: int) -> np.ndarray:
    """(L_target,) count of foreign residues in each target residue's k-NN.

    Self is excluded from the graph. Unresolved residues are excluded as
    neighbours and reported as -1 as queries.
    """
    ca, is_target, resolved = _stacked_ca(ctx)
    n_target = len(ctx.target)

    out = np.full(n_target, -1, dtype=np.int64)
    usable = np.flatnonzero(resolved)
    if len(usable) == 0:
        return out

    pool = ca[usable]
    pool_is_target = is_target[usable]

    for i in range(n_target):
        if not resolved[i]:
            continue
        d2 = ((pool - ca[i]) ** 2).sum(-1)
        # Exclude self: it is the unique zero-distance entry at its own index.
        self_pos = np.flatnonzero(usable == i)
        if len(self_pos):
            d2[self_pos[0]] = np.inf
        kk = min(k, int(np.isfinite(d2).sum()))
        if kk <= 0:
            out[i] = 0
            continue
        nn = np.argpartition(d2, kk - 1)[:kk]
        out[i] = int((~pool_is_target[nn]).sum())
    return out


def displacement(
    subunit_ctx: ContextStructure,
    context_ctx: ContextStructure,
    k: int,
) -> dict[str, np.ndarray]:
    """Per-target-residue k-NN displacement between two contexts.

    Returns:
      n_foreign        foreign residues intruding into the k-NN under context
      retained         own-chain neighbours surviving from the subunit graph
      retained_frac    retained / k_effective
      k_effective      graph size actually available (< k for short chains)
      sees_context     bool, n_foreign > 0 -- the residue's input differs at all
    """
    if subunit_ctx.target_chain != context_ctx.target_chain:
        raise ValueError("contexts must share a target chain")
    if subunit_ctx.n_chains != 1:
        raise ValueError(
            f"subunit_ctx must hold exactly one chain, got {subunit_ctx.n_chains}"
        )

    n_foreign = foreign_intrusion(context_ctx, k)
    resolved = subunit_ctx.target.resolved
    n_resolved_own = int(resolved.sum())
    k_eff = np.where(resolved, min(k, max(n_resolved_own - 1, 0)), 0).astype(np.int64)

    retained = np.where(n_foreign >= 0, k_eff - np.maximum(n_foreign, 0), -1)
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(k_eff > 0, retained / np.maximum(k_eff, 1), np.nan)
    frac = np.where(n_foreign >= 0, frac, np.nan)

    return {
        "n_foreign": n_foreign,
        "retained": retained,
        "retained_frac": frac,
        "k_effective": k_eff,
        "sees_context": n_foreign > 0,
    }


def indirect_only_positions(
    subunit_ctx: ContextStructure,
    context_ctx: ContextStructure,
    k: int,
) -> np.ndarray:
    """Target residues with no foreign residue in their own k-NN graph.

    These are NOT a noise floor -- see the module docstring; measurement showed
    they still move by a sizeable fraction of the full effect. What they are is
    the clean probe for the *indirect* channel: whatever assembly context does
    to these residues, it did without a single foreign neighbour in their own
    graph, so it arrived by multi-hop message passing.

    Comparing their score shift against that of residues with n_foreign > 0
    separates the two channels without needing any extra forward passes.
    """
    d = displacement(subunit_ctx, context_ctx, k)
    return np.flatnonzero(d["n_foreign"] == 0)
