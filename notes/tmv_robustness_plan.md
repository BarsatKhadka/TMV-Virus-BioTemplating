# Are the TMV landscape and set 1 stable to the target chain? — frozen before running

Reviewer attack: everything in §3.18 comes from one chain (`A_18`) of one structure.
A different but symmetry-equivalent chain should give the same landscape; if it does
not, the result depends on arbitrary choices (chain, end effects, numerical noise).

Test 1 (chain): rerun `tmv_landscape.py` on a second chain with the same number of
contacting neighbours (a symmetry-equivalent subunit of the rod), identical settings,
into `results/tmv_landscape_chainB/`.
Test 2 (structure): if a second TMV coat-protein entry is available from the PDB with
≥ 0.90 sequence identity to the 6SAE chain, rerun on it the same way. Entry ids are
taken from the structure's own metadata, not from memory; an entry that fails the
identity check is not used.

Quantities: Spearman of Δ (mean over models) over the 2,907 mutations between the two
runs; Jaccard of set 1; Jaccard of set 3; fraction of set-1 positions shared.

Frozen reading: **stable** if Δ Spearman ≥ 0.90 and set-1 Jaccard ≥ 0.70. Below that,
the sets are reported as sensitive to the choice and §3.18 is revised to say so.
A numerical-noise floor is not subtracted; thread count is pinned to 4.

## Result, test 1 (chain) — appended after the run
Second chain `A_21` (6 contacting neighbours, 153 residues). Δ Spearman 0.99998; set 1,
set 2 and set 3 identical (Jaccard 1.0; 95/99/37 mutations); verdict **STABLE** by the
frozen rule. **This is a weak test and is reported as one:** the rod is a symmetry
expansion, so equivalent chains are the same coordinates up to a rigid motion, and
identical sets are expected. It rules out chain-specific bugs and numerical noise at
this level; it is not independent evidence. Test 2 (a second TMV entry) is pending.
