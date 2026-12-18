"""Residue-level interface classification by buried solvent-accessible area.

This supplies the study's primary stratification variable, and the reason it has
to exist is a power argument rather than a descriptive one. If a fifth of an
assay's mutated positions touch an interface, assembly context can only move a
fifth of the ranks, and a global per-assay Spearman delta dilutes a real effect
toward zero. Reporting "no effect" from that is the most likely way this project
reaches a wrong conclusion. Stratifying by interface position is the fix.

Chain selection elsewhere in the package uses CA-CA distance, which is a
deliberate backbone proxy -- coarse, but chain selection is coarse. Residue
classification is not coarse, so here we load *all* atoms and compute real
buried surface area.

CLASSIFICATION (Levy 2010, J Mol Biol 403:660)
----------------------------------------------
Using relative accessible surface area (rASA) of a residue alone and in complex:

    interior   rASA_alone  < 0.25,  drASA ~ 0    buried before assembly
    surface    rASA_alone >= 0.25,  drASA ~ 0    exposed, stays exposed
    support    rASA_alone  < 0.25,  drASA  > 0   buried, under the interface
    core       rASA_alone >= 0.25,  rASA_complex < 0.25   becomes buried
    rim        rASA_alone >= 0.25,  rASA_complex >= 0.25  partly covered

`support`, `core` and `rim` together are the interface. Keeping them apart
matters: core and rim respond differently to mutation, and lumping them is a
known way to blur an interface signal.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..types import Assembly, ContextStructure

# Theoretical maximum ASA per residue, Tien et al. 2013 (PLoS ONE 8:e80635),
# Gly-X-Gly tripeptide. Theoretical rather than empirical values are used so
# rASA cannot exceed 1 for unusual conformations.
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
    "X": 200.0,
}

BURIED_CUTOFF = 0.25  # Levy's rASA threshold
DRASA_EPS = 0.01      # below this, call the change nil rather than interface


@dataclass(frozen=True)
class InterfaceProfile:
    """Per-residue interface description for one target chain."""

    resids: np.ndarray
    rasa_alone: np.ndarray
    rasa_complex: np.ndarray
    drasa: np.ndarray
    category: np.ndarray  # interior | surface | support | core | rim

    @property
    def is_interface(self) -> np.ndarray:
        return np.isin(self.category, ("support", "core", "rim"))

    def summary(self) -> dict[str, int]:
        vals, counts = np.unique(self.category, return_counts=True)
        return dict(zip(vals.tolist(), counts.tolist()))


def _atom_array_for(path: str, chain_ids: list[str], model: int = 1):
    """Full-atom AtomArray restricted to the named chains.

    Chain labels here are the symmetry-expanded ones produced by `load.py`
    ('A', 'A_2', ...), so expansion is redone with the same segmentation rule
    to keep labels consistent between the two code paths.
    """
    import biotite.structure as struc
    import biotite.structure.io.pdbx as pdbx

    from pathlib import Path

    from .load import _open_pdbx, _segment_chains

    f = _open_pdbx(Path(path))
    try:
        atoms = pdbx.get_assembly(f, model=model, altloc="first")
    except Exception:
        atoms = pdbx.get_structure(f, model=model, altloc="first")

    atoms = atoms[struc.filter_amino_acids(atoms) & (atoms.element != "H")]

    keep = np.zeros(len(atoms), dtype=bool)
    labels = np.empty(len(atoms), dtype=object)
    for label, idx in _segment_chains(atoms):
        labels[idx] = label
        if label in chain_ids:
            keep[idx] = True
    sub = atoms[keep]
    sub.set_annotation("asm_label", labels[keep].astype(str))
    return sub


def _residue_sasa(atoms) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per-residue SASA. Returns (labels, resids, sasa)."""
    import biotite.structure as struc

    atom_sasa = struc.sasa(atoms, vdw_radii="Single", point_number=200)
    atom_sasa = np.nan_to_num(atom_sasa, nan=0.0)

    starts = struc.get_residue_starts(atoms, add_exclusive_stop=True)
    n = len(starts) - 1
    labels = np.empty(n, dtype=object)
    resids = np.zeros(n, dtype=np.int64)
    out = np.zeros(n, dtype=np.float64)
    for i in range(n):
        lo, hi = int(starts[i]), int(starts[i + 1])
        labels[i] = str(atoms.asm_label[lo])
        resids[i] = int(atoms.res_id[lo])
        out[i] = float(atom_sasa[lo:hi].sum())
    return labels.astype(str), resids, out


def classify(
    path: str,
    ctx: ContextStructure,
    *,
    model: int = 1,
) -> InterfaceProfile:
    """Classify target-chain residues given the context's chain selection.

    `path` is the structure file the context's Assembly came from. SASA needs
    side chains, which the backbone-only `Chain` objects do not carry, so the
    file is re-read here. The target chain's *identity* still comes from the
    context, so the two paths cannot drift apart silently.
    """
    target_label = ctx.target_chain
    all_labels = [c.chain_id for c in ctx.chains]

    alone = _atom_array_for(path, [target_label], model=model)
    complexed = _atom_array_for(path, all_labels, model=model)

    la, ra, sa = _residue_sasa(alone)
    lc, rc, sc = _residue_sasa(complexed)

    sel = lc == target_label
    lc, rc, sc = lc[sel], rc[sel], sc[sel]

    # Align on author residue id; a structure can legitimately lack residues the
    # sequence has, so we intersect rather than assume equal lengths.
    common = np.intersect1d(ra, rc)
    ia = np.searchsorted(ra, common)
    ic = np.searchsorted(rc, common)

    seq = ctx.target.seq
    resid_to_pos = {int(r): i for i, r in enumerate(ctx.target.resids)}
    maxasa = np.array([
        MAX_ASA.get(seq[resid_to_pos[int(r)]], MAX_ASA["X"])
        if int(r) in resid_to_pos else MAX_ASA["X"]
        for r in common
    ])

    rasa_alone = np.clip(sa[ia] / maxasa, 0.0, 1.5)
    rasa_cplx = np.clip(sc[ic] / maxasa, 0.0, 1.5)
    drasa = rasa_alone - rasa_cplx

    cat = np.empty(len(common), dtype=object)
    for i in range(len(common)):
        a, c, d = rasa_alone[i], rasa_cplx[i], drasa[i]
        if d <= DRASA_EPS:
            cat[i] = "interior" if a < BURIED_CUTOFF else "surface"
        elif a < BURIED_CUTOFF:
            cat[i] = "support"
        elif c < BURIED_CUTOFF:
            cat[i] = "core"
        else:
            cat[i] = "rim"

    return InterfaceProfile(
        resids=common,
        rasa_alone=rasa_alone,
        rasa_complex=rasa_cplx,
        drasa=drasa,
        category=cat.astype(str),
    )
