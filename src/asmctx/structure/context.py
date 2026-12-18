"""Building the three structural representations.

    subunit(a, t)        -> target chain alone
    minimal(a, t)        -> target + chains it actually contacts
    neighbourhood(a,t,k) -> target + k nearest chains

Every builder *selects* from one parsed `Assembly` and reuses the `Chain`
objects by reference. No builder constructs, copies or transforms the target
chain, which is what makes the `identical_input` control a real test rather
than a formality: if a builder ever rebuilt the target, the fingerprint would
move and the control would fail.

Chain selection uses CA-CA distance. That is a backbone proxy and it is
deliberate -- we only keep backbone atoms, because that is all either model
consumes. The proxy is coarse but chain selection is a coarse decision. For the
*residue-level* interface classification that the primary analysis stratifies
on, see `interface.py`, which loads full atoms and computes buried surface area.
"""

from __future__ import annotations

import numpy as np

from ..types import Assembly, Chain, ContextStructure

# CA-CA distance below which two residues are called a contact. Side-chain
# contact is conventionally ~5 A heavy-atom; 10 A between CA atoms is the usual
# backbone-only stand-in.
CA_CONTACT_CUTOFF = 10.0


def _pairwise_min_distance(a: Chain, b: Chain) -> float:
    """Minimum CA-CA distance between two chains. inf if either has no CA."""
    xa, xb = a.ca[a.resolved], b.ca[b.resolved]
    if len(xa) == 0 or len(xb) == 0:
        return float("inf")
    d2 = ((xa[:, None, :] - xb[None, :, :]) ** 2).sum(-1)
    return float(np.sqrt(d2.min()))


def _contact_count(a: Chain, b: Chain, cutoff: float) -> int:
    """Number of residue pairs within `cutoff` (CA-CA)."""
    xa, xb = a.ca[a.resolved], b.ca[b.resolved]
    if len(xa) == 0 or len(xb) == 0:
        return 0
    d2 = ((xa[:, None, :] - xb[None, :, :]) ** 2).sum(-1)
    return int((d2 <= cutoff * cutoff).sum())


def rank_neighbours(
    assembly: Assembly,
    target_chain: str,
    *,
    cutoff: float = CA_CONTACT_CUTOFF,
) -> list[tuple[str, float, int]]:
    """Rank all non-target chains by proximity to the target.

    Returns [(chain_id, min_ca_distance, n_contacts), ...] sorted by distance
    ascending, chain_id breaking ties so the order is fully deterministic.

    For a helical virus this ranking -- not sequential chain numbering -- is what
    finds the real neighbours. TMV's axial partners are ~16 and ~17 subunits away
    in chain order but immediately adjacent in space; any code that takes
    "the next few chain IDs" silently builds the wrong neighbourhood.
    """
    target = assembly.chain(target_chain)
    rows = []
    for c in assembly.chains:
        if c.chain_id == target_chain:
            continue
        d = _pairwise_min_distance(target, c)
        n = _contact_count(target, c, cutoff) if np.isfinite(d) else 0
        rows.append((c.chain_id, d, n))
    rows.sort(key=lambda r: (r[1], r[0]))
    return rows


def _build(
    assembly: Assembly,
    target_chain: str,
    neighbour_ids: list[str],
    label: str,
) -> ContextStructure:
    target = assembly.chain(target_chain)
    chains = [target] + [assembly.chain(cid) for cid in neighbour_ids]
    return ContextStructure(
        source_id=assembly.source_id,
        target_chain=target_chain,
        chains=tuple(chains),
        label=label,
    )


def subunit(assembly: Assembly, target_chain: str) -> ContextStructure:
    """The target chain alone -- the baseline every Delta-rho is measured against."""
    return _build(assembly, target_chain, [], "sub")


def minimal(
    assembly: Assembly,
    target_chain: str,
    *,
    cutoff: float = CA_CONTACT_CUTOFF,
    min_contacts: int = 1,
) -> ContextStructure:
    """Target plus every chain making at least `min_contacts` contacts with it."""
    ranked = rank_neighbours(assembly, target_chain, cutoff=cutoff)
    ids = [cid for cid, _, n in ranked if n >= min_contacts]
    return _build(assembly, target_chain, ids, "min")


def neighbourhood(
    assembly: Assembly,
    target_chain: str,
    k: int,
    *,
    cutoff: float = CA_CONTACT_CUTOFF,
    require_contact: bool = True,
) -> ContextStructure:
    """Target plus its `k` nearest chains.

    `k=0` reproduces `subunit` exactly -- that identity is the cheapest form of
    the identical-input control and is asserted in the test suite.

    With `require_contact`, chains making no contact are not added even if `k`
    has not been reached; padding a neighbourhood with distant chains adds
    residues that cannot inform the target but *can* displace its k-NN graph.
    """
    if k < 0:
        raise ValueError("k must be >= 0")
    ranked = rank_neighbours(assembly, target_chain, cutoff=cutoff)
    if require_contact:
        ranked = [r for r in ranked if r[2] > 0]
    ids = [cid for cid, _, _ in ranked[:k]]
    return _build(assembly, target_chain, ids, f"asm:{k}")


def full_assembly(assembly: Assembly, target_chain: str) -> ContextStructure:
    """Target plus every other chain, nearest first."""
    ranked = rank_neighbours(assembly, target_chain)
    ids = [cid for cid, _, _ in ranked]
    return _build(assembly, target_chain, ids, f"asm:all({len(ids)})")


def ladder(
    assembly: Assembly,
    target_chain: str,
    ks: list[int],
    *,
    cutoff: float = CA_CONTACT_CUTOFF,
) -> list[ContextStructure]:
    """Neighbourhoods of increasing size -- the neighbourhood-size control.

    Successive contexts are nested: the chains in `asm:k` are a prefix of those
    in `asm:k+1`, so any trend is a response to added structure and not to a
    changed selection.
    """
    return [neighbourhood(assembly, target_chain, k, cutoff=cutoff) for k in sorted(ks)]
