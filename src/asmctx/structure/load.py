"""Parsing structures into `Assembly` objects.

Two ways in:

  load_structure(path)  -- the deposited coordinates, as-is.
  load_assembly(path)   -- the *biological* assembly, symmetry operators applied.

They differ, and the difference matters. For TMV (6SAE/6SAG) the deposited model
is a short helical segment; which chains you get, and how many, decides whether an
"assembly neighbourhood" contains the real axial contacts or only lateral ones.
Always check `Assembly.chain_ids` before trusting a neighbourhood.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np

from ..types import (
    BACKBONE_ATOMS,
    THREE_TO_ONE,
    Assembly,
    Chain,
    as_str_array,
    seq_from_resnames,
)


def _segment_chains(atoms) -> list[tuple[str, np.ndarray]]:
    """Split an AtomArray into contiguous chain segments.

    Biological-assembly expansion emits several copies of the same chain_id as
    separate contiguous blocks. Segmenting on contiguous runs recovers them
    without depending on a `sym_id` annotation that older biotite lacks.

    Returns [(unique_label, atom_indices), ...] in file order.
    """
    import biotite.structure as struc

    starts = struc.get_chain_starts(atoms, add_exclusive_stop=True)
    segments: list[tuple[str, np.ndarray]] = []
    seen: dict[str, int] = {}
    for i in range(len(starts) - 1):
        lo, hi = int(starts[i]), int(starts[i + 1])
        raw = str(atoms.chain_id[lo])
        seen[raw] = seen.get(raw, 0) + 1
        label = raw if seen[raw] == 1 else f"{raw}_{seen[raw]}"
        segments.append((label, np.arange(lo, hi)))
    return segments


def _chain_from_atoms(atoms, label: str) -> Chain | None:
    """Build a Chain from one contiguous polypeptide segment."""
    import biotite.structure as struc

    res_starts = struc.get_residue_starts(atoms, add_exclusive_stop=True)
    n_res = len(res_starts) - 1
    if n_res == 0:
        return None

    coords = np.full((n_res, 4, 3), np.nan, dtype=np.float64)
    resnames: list[str] = []
    resids = np.zeros(n_res, dtype=np.int64)
    icodes: list[str] = []
    atom_slot = {name: i for i, name in enumerate(BACKBONE_ATOMS)}

    for r in range(n_res):
        lo, hi = int(res_starts[r]), int(res_starts[r + 1])
        resnames.append(str(atoms.res_name[lo]))
        resids[r] = int(atoms.res_id[lo])
        icodes.append(str(atoms.ins_code[lo]))
        for a in range(lo, hi):
            slot = atom_slot.get(str(atoms.atom_name[a]))
            if slot is not None:
                coords[r, slot, :] = atoms.coord[a]

    seq = seq_from_resnames(resnames)
    return Chain(
        chain_id=label,
        seq=seq,
        coords=coords,
        resids=resids,
        icodes=as_str_array(icodes),
    )


def _filter_polypeptide(atoms):
    """Keep standard + recognised modified amino acids, drop waters/ligands."""
    import biotite.structure as struc

    known = np.isin(atoms.res_name, list(THREE_TO_ONE.keys()))
    try:
        aa = struc.filter_amino_acids(atoms)
    except Exception:  # pragma: no cover - biotite version differences
        aa = np.zeros(len(atoms), dtype=bool)
    keep = known | aa
    # Backbone atoms only; side chains are unused by both models.
    keep &= np.isin(atoms.atom_name, list(BACKBONE_ATOMS))
    return atoms[keep]


def _assemble(atoms, source_id: str, min_residues: int) -> Assembly:
    atoms = _filter_polypeptide(atoms)
    if len(atoms) == 0:
        raise ValueError(f"{source_id}: no polypeptide backbone atoms found")

    chains: list[Chain] = []
    for label, idx in _segment_chains(atoms):
        chain = _chain_from_atoms(atoms[idx], label)
        if chain is None:
            continue
        if len(chain) < min_residues:
            continue
        chains.append(chain)

    if not chains:
        raise ValueError(
            f"{source_id}: every chain fell below min_residues={min_residues}"
        )
    return Assembly(source_id=source_id, chains=tuple(chains))


def _open_pdbx(path: Path):
    import biotite.structure.io.pdbx as pdbx

    if path.suffix in (".bcif", ".bin"):
        return pdbx.BinaryCIFFile.read(str(path))
    return pdbx.CIFFile.read(str(path))


def load_structure(
    path: str | Path,
    *,
    model: int = 1,
    min_residues: int = 20,
) -> Assembly:
    """Load deposited coordinates (no symmetry expansion)."""
    path = Path(path)
    source_id = path.stem.upper()

    if path.suffix.lower() == ".pdb":
        from biotite.structure.io.pdb import PDBFile

        atoms = PDBFile.read(str(path)).get_structure(model=model, altloc="first")
    else:
        import biotite.structure.io.pdbx as pdbx

        f = _open_pdbx(path)
        atoms = pdbx.get_structure(f, model=model, altloc="first")

    return _assemble(atoms, source_id, min_residues)


def load_assembly(
    path: str | Path,
    *,
    assembly_id: str | None = None,
    model: int = 1,
    min_residues: int = 20,
) -> Assembly:
    """Load the biological assembly, applying deposited symmetry operators.

    `assembly_id=None` takes the first assembly defined in the file. Falls back
    to the deposited coordinates (with a warning) when the file defines none.
    """
    path = Path(path)
    source_id = f"{path.stem.upper()}:asm{assembly_id or '1'}"

    if path.suffix.lower() == ".pdb":
        warnings.warn(
            f"{path.name}: PDB-format assembly expansion is unreliable; "
            "use mmCIF/BinaryCIF for biological assemblies.",
            stacklevel=2,
        )
        return load_structure(path, model=model, min_residues=min_residues)

    import biotite.structure.io.pdbx as pdbx

    f = _open_pdbx(path)
    try:
        atoms = pdbx.get_assembly(
            f, assembly_id=assembly_id, model=model, altloc="first"
        )
    except Exception as exc:
        warnings.warn(
            f"{path.name}: no biological assembly applied ({exc}); "
            "falling back to deposited coordinates.",
            stacklevel=2,
        )
        return load_structure(path, model=model, min_residues=min_residues)

    return _assemble(atoms, source_id, min_residues)


def fetch(pdb_id: str, dest_dir: str | Path, *, fmt: str = "bcif") -> Path:
    """Download a structure from RCSB into `dest_dir`. Returns the local path."""
    import urllib.request

    pdb_id = pdb_id.lower()
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    suffix = {"bcif": ".bcif", "cif": ".cif", "pdb": ".pdb"}[fmt]
    dest = dest_dir / f"{pdb_id}{suffix}"
    if dest.exists() and dest.stat().st_size > 0:
        return dest

    url = {
        "bcif": f"https://models.rcsb.org/{pdb_id}.bcif",
        "cif": f"https://files.rcsb.org/download/{pdb_id}.cif",
        "pdb": f"https://files.rcsb.org/download/{pdb_id}.pdb",
    }[fmt]
    req = urllib.request.Request(url, headers={"User-Agent": "asmctx/0.1"})
    with urllib.request.urlopen(req, timeout=60) as r, open(dest, "wb") as out:
        out.write(r.read())
    return dest
