# Consensus candidate sets across four TMV structures — frozen before running

Motivation: §3.18 found the candidate sets unstable between 6SAE and 4UDV (set-1 Jaccard
0.286). A mutation that meets a set's rule in several independent experimental models of
the same protein is a more defensible shortlist than one that meets it in one.

Structures: 6SAE and 4UDV (already scored), plus 2TMV and 6RLP (positional sequence
identity to the 6SAE chain 1.000 and 1.000 by the earlier probe; 2TMV target chain `P_18`
with 8 contacting neighbours, 6RLP chain `B` with 4; neither was chosen after seeing any
landscape output). Same pipeline, thresholds and rules as `notes/tmv_landscape_plan.md`,
unchanged; only the structure varies (`TMV_PDB`, `TMV_OUT`).

Rule (frozen): a mutation is a **consensus member of set k** if it satisfies set k's
rule in at least 3 of the 4 structures; the wild-type residue must match across the
structures in which it is scored (mutations whose author-numbered wild type differs are
dropped and counted). Rank by the mean of the set's rank score over the structures in
which it qualifies.

Reported: sizes of the consensus sets, the number of mutations that qualify in 4/4 and
in exactly 3/4, per-position concentration, and how many consensus set-1 members were
also in the 6SAE-only set-1. No validity claim: consensus across models of one protein
reduces dependence on one model's coordinates, not on the two scoring models, and none of
it is experimentally validated. Literature check outcome (falsified) is unchanged.
