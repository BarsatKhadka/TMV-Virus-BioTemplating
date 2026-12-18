# TMV 6SAE single-mutation landscape — definitions frozen before running

Scope: all 153 × 19 = 2,907 single substitutions on target chain `A_18` of 6SAE,
ProteinMPNN `v_48_020` and MIF, **unconditional** (no homomer sequence leak, §3.8),
three representations: isolated subunit, pair (target + nearest neighbour),
full neighbourhood (target + 6 contacting neighbours). No model is retrained; the
same scorers and contexts as `scripts/tmv_application.py` are run once more because
that script stored only per-position summaries, not the matrices needed per mutation.

## Quantities (per model M, representation R)
s_R(i, a) = log p_R(a at i) − log p_R(wt at i), the log-likelihood ratio.
Δ(i, a) = s_assembly − s_subunit.  Agreement = Spearman(M1, M2) over the 2,907
mutations (cluster bootstrap by position, 153 clusters, seed 0, 20000 resamples)
and sign agreement. Interface class and rASA in the assembly come from
`structure.interface.classify` (same classifier as the rest of the paper).
Pd-coordinating residue = D, C, T, E (ACS Omega 10.1021/acsomega.4c01391).

## Candidate sets (rules frozen now)
1. **Selective disruption:** s_subunit > 0 AND s_assembly < 0 in BOTH models.
   Rank: mean over models of (s_subunit − s_assembly), descending.
2. **Assembly preservation:** s > 0 in all three representations in BOTH models.
   Rank: the minimum of the six values, descending.
3. **Pd functionalisation:** mutant ∈ {D,C,T,E}, wild type ∉ {D,C,T,E}, rASA in
   the assembly ≥ 0.25, and s_assembly > −1.0 in BOTH models (within one nat of
   neutral = "compatible"; the threshold is a choice made here, not fitted).
   Rank: mean s_assembly, descending. A strict subset (s_assembly > 0 in both) is
   reported alongside.

## Control added to set 1 (registered as a column, not a filter)
The §3.2 matched decoy (seeds 11, 22, 33; closest approach restored) is built from
the full neighbourhood and scored identically. Δ_decoy is the same quantity with
the wrong interface; **specific Δ = Δ − Δ_decoy**. A set-1 candidate whose Δ is
reproduced by the decoy reflects the presence of foreign backbone, not the
interface. Reported: how many set-1 candidates keep Δ_specific < 0 in both models.

## What this is and is not
- Computational candidate rankings from a static structure and two inverse-folding
  models. **No experimental validation exists for any candidate.**
- The one registered check against literature (§3.14: E50Q, E50R, D77R, D77N) was
  **falsified** (2/4 and 1/4 in the predicted direction) and every mutant in the
  sources keeps or improves assembly. Those four are tagged in the table. Nothing
  here has been shown to predict assembly disruption; set 1 is a hypothesis list.
- Mutations at one position are not independent; all intervals cluster by position.
- Set 3 uses a likelihood under the assembled structure as "compatibility", which
  is not a measurement of metal binding, folding or yield.
