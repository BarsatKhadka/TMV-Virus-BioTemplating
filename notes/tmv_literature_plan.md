# TMV literature check — frozen before scoring

Sources (user-supplied, kept out of git in `data/literature/`):
- Lee, Basnayake Pussepitiyalage, Lee, Loesch-Fries, Harris, Hemmati, Solomon.
  *Engineering Tobacco Mosaic Virus and Its Virus-Like-Particles for Synthesis of
  Biotemplated Nanomaterials* (Biotechnology Journal review).
- Basnayake Pussepitiyalage, Chou, Harris, Loesch-Fries, Hemmati. *Electroless
  Deposition of Noble Metals on Rod-Shape Plant Viruses in Various Aqueous Metal
  Precursor Solutions*, ACS Omega, doi 10.1021/acsomega.4c01391.
- A third file supplied, `PIIS2162253124001677.pdf`, is a review of virus and
  VLP gene-therapy delivery to the brain and contains no TMV coat-protein data;
  it is not used.

## What the sources report (read, not inferred)
Caspar carboxylate cluster: neutralising a negative charge (E50Q) or reversing it
(E50R, D77R) produces longer virions that self-assemble without RNA; E50Q/D77N
rescues VLP assembly in *E. coli* without RNA and restores pH resistance close to
wild-type virions. Cys/Lys substitutions S3C, T103C, T158K are reported to improve
metal nucleation. TMV2Cys adds two cysteines at positions 2 and 3 (insertions).
Pd mineralisation proceeds through Asp, Cys, Thr and Glu side chains.

## Limits, stated first
Every substitution reported is assembly-retaining or assembly-enhancing. The
sources contain **no assembly-disrupting mutant**, so this set cannot validate a
predictor of disruption, which is what the group's slides ask for. n = 4
single substitutions in the testable set; a one-sided sign test on four cannot
reach p < 0.05 (minimum 0.0625). This is a **consistency check**, not a test.

## Criterion (frozen)
For E50Q, E50R, D77R and D77N on `6sae` (author numbering; the wild-type residue
is asserted against the structure), score s = log p(mutant) − log p(wild type)
at that position in the isolated-subunit and the full-neighbourhood contexts,
ProteinMPNN `v_48_020` and MIF, unconditional mode.

> **Predicted:** s(neighbourhood) − s(subunit) > 0 for all four substitutions in
> both models, i.e. assembly context makes the literature-stabilising
> substitution look more favourable than the isolated subunit does.
>
> **Falsified if:** the difference is ≤ 0 for a majority (≥ 3 of 4) in either
> model.

Mechanism assumed: E50 and D77 form the carboxylate pair whose repulsion
destabilises the rod; only the assembled context contains the partner.

S3C, T103C, T158K are scored and reported descriptively, with no criterion.

## Correction folded in from the literature
§3.14 called a position "palladium-ligating" if the preferred residue was in
H/C/D/E/M. The Pd paper names Asp, Cys, Thr and Glu. The set is changed to D/C/T/E
and the candidate count recomputed; this is a post hoc change made because a source
corrected the criterion, and is reported as such.

## Result (appended after the run)

**The frozen criterion is falsified.** s(assembly) − s(subunit) is positive for 2 of
4 Caspar-cluster substitutions in ProteinMPNN and 1 of 4 in MIF; three or more of
four failed in MIF, which is the stated falsification condition. Wild-type residues
at E50 and D77 matched the structure, so this is not a numbering offset.

| | E50Q | E50R | D77R | D77N |
|---|---|---|---|---|
| ProteinMPNN diff | +0.504 | +2.305 | −0.527 | −0.458 |
| MIF diff | −0.703 | +0.652 | −1.611 | −1.385 |

S3C and T103C are descriptive and show no consistent direction. T158K could not be
scored: the modelled chain ends at residue 153.

Reading it: the assumed mechanism (only the assembled context contains the partner
of the repelling carboxylate pair) is not supported by either model, and a likelihood
difference is not a stability prediction in any case. n = 4 and no disruptive mutant
in the sources, so this neither supports nor undermines the disruption predictor the
group's slides describe; it simply fails to reproduce the published direction.

Correction from the literature: the Pd-ligand set was H/C/D/E/M and is now D/C/T/E,
as named in the ACS Omega paper. Candidate count 32 → 35.
