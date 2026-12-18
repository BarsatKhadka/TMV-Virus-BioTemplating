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

## Result, test 2 (independent structure 4UDV) — appended after the run
4UDV (identical 153-residue chain, positional identity 1.000, 6 contacting neighbours,
target `A_18`), same pipeline and thresholds. Δ Spearman 0.790 (MPNN 0.761, MIF 0.720);
set 1 Jaccard 0.286 (95 vs 139 mutations, 52 shared; 0.478 of positions shared);
set 2 Jaccard 0.194; set 3 Jaccard 0.492. Verdict by the frozen rule (Δ ρ ≥ 0.90 and
set-1 Jaccard ≥ 0.70): **SENSITIVE**. The candidate sets depend on which experimental
model of the same protein is used. Cross-model agreement and set sizes in 4UDV are
otherwise similar to 6SAE (Δ agreement +0.580 vs +0.545).

Post hoc, not registered (`scripts/tmv_rank_stability.py`): the continuous scores are
steadier than the cut-off sets — Spearman +0.790 (disruption), +0.810 (preservation),
+0.810 (Pd) between structures — but the top-N lists still overlap only 53/95, 31/99
and 6/37. Consequence: hard-cutoff lists must not be presented as a stable shortlist;
a consensus (members of both structures) is the defensible reading, and it is smaller
(set 1: 52 mutations).
