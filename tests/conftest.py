"""Synthetic fixtures.

Tests run offline against built structures rather than downloaded PDBs so the
invariants are checked deterministically and without network.
"""

from __future__ import annotations

import numpy as np
import pytest

from asmctx.types import Assembly, Chain, as_str_array


def make_chain(
    chain_id: str,
    n_res: int = 60,
    offset: np.ndarray | None = None,
    seed: int = 0,
    missing: tuple[int, ...] = (),
) -> Chain:
    """A compact pseudo-folded chain: a noisy helix wound into a globule."""
    rng = np.random.default_rng(seed)
    t = np.arange(n_res)
    # Helix of radius 5 A, rise 1.5 A, ~3.6 residues/turn.
    ca = np.stack(
        [
            5.0 * np.cos(2 * np.pi * t / 3.6),
            5.0 * np.sin(2 * np.pi * t / 3.6),
            1.5 * t,
        ],
        axis=-1,
    )
    ca = ca + rng.normal(0, 0.15, ca.shape)
    coords = np.zeros((n_res, 4, 3), dtype=np.float64)
    coords[:, 1, :] = ca
    # Plausible offsets for N, C, O relative to CA.
    coords[:, 0, :] = ca + np.array([-1.2, 0.3, -0.4])
    coords[:, 2, :] = ca + np.array([1.1, 0.5, 0.4])
    coords[:, 3, :] = ca + np.array([1.4, 1.5, 0.9])
    if offset is not None:
        coords = coords + offset

    for m in missing:
        coords[m, :, :] = np.nan

    seq = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=n_res))
    return Chain(
        chain_id=chain_id,
        seq=seq,
        coords=coords,
        resids=np.arange(1, n_res + 1, dtype=np.int64),
        icodes=as_str_array([""] * n_res),
    )


@pytest.fixture
def ring_assembly() -> Assembly:
    """Six chains on a ring: each touches its two ring neighbours.

    Stands in for a cyclic homomer. Chain order around the ring is A..F, so
    A's true spatial neighbours are B and F -- which catches code that assumes
    neighbours are adjacent in chain-ID order.
    """
    chains = []
    # Radius 16 puts ring-adjacent chains ~16 A apart centre-to-centre, so with
    # a helix radius of 5 their closest CA-CA approach is ~6 A (a contact) while
    # next-nearest chains sit ~28 A apart (not a contact). Only B and F touch A.
    radius = 16.0
    for i, cid in enumerate("ABCDEF"):
        ang = 2 * np.pi * i / 6
        off = np.array([radius * np.cos(ang), radius * np.sin(ang), 0.0])
        chains.append(make_chain(cid, n_res=60, offset=off, seed=i))
    return Assembly(source_id="RING", chains=tuple(chains))


@pytest.fixture
def isolated_pair() -> Assembly:
    """Two chains far apart -- no contacts at all."""
    a = make_chain("A", offset=np.array([0.0, 0.0, 0.0]), seed=1)
    b = make_chain("B", offset=np.array([400.0, 0.0, 0.0]), seed=2)
    return Assembly(source_id="FAR", chains=(a, b))
