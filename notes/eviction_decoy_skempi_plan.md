# Eviction cost on SKEMPI via matched decoys — frozen before running

Motivation: §3.15 notes that the k-sweep cannot tell eviction of a residue's own
neighbours from plain loss of context. A post hoc reading of the existing
ProteinGym decoy control (§3.2) gives decoy-minus-subunit interface Δρ = +0.0007
[−0.0032, +0.0046], i.e. no detectable eviction cost there. That reading was not
registered and covers one arm. This note registers the same test on SKEMPI.

## Design
`skempi_arm.py --decoy`: for each complex, score (i) the isolated subunit,
(ii) the native complex context, (iii) the distance-matched decoy of the same
context (`decoy_control.make_matched_decoy`, seeds 11, 22, 33 averaged, target
closest-approach distance restored to the native value). ProteinMPNN `v_48_020`,
unconditional, k = 48, the existing 45-complex SKEMPI set and interface classes.
Cluster bootstrap by PDB, seed 0, 20000 resamples. Quantity: per-complex
interface Δρ_decoy = ρ(decoy) − ρ(subunit).

## Predictions (frozen)
H_evict (displacement is a real cost): interface Δρ_decoy < 0, upper CI bound < 0.
H_info (benefit is information needing the correct face; eviction ≈ 0): Δρ_decoy
CI includes zero or is positive.
Second test, as in §3.2: native − decoy interface Δρ > 0, CI excluding zero.

> **Falsified (eviction cost):** Δρ_decoy CI includes zero.
> **Falsified (face specificity):** native − decoy CI includes zero or is ≤ 0.

## Stated in advance
- A decoy is not an uninformative input; spurious contacts could mask a real cost.
  A null here bounds eviction cost from below only as far as decoys are neutral.
- Complexes whose native Δρ is already ≈ 0 contribute little; reported as is.
- Result is reported whatever it shows, and the §3.15 text is revised to match.

## Result (appended after the run)
44 complexes. Native − decoy +0.1911 [+0.1247, +0.2582], 37/44 positive: face
specificity **held**. Decoy − subunit −0.0077 [−0.0244, +0.0079]: the eviction-cost
prediction is **not supported** (interval includes zero); a cost up to ~0.024
(13 % of the native +0.1834) is not excluded. Reported as is.
