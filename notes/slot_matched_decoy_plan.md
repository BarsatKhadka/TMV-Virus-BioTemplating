# Slot-matched decoy: re-testing face specificity and eviction cost — frozen before running

Why: `notes/adversarial_review.md` H7 found that the §3.2 matched decoy matches only the
closest heavy-atom distance and puts far fewer foreign residues into each target
residue's 48-neighbour graph than the native assembly does. Confirmed on 5kua with the
real context construction: native 10.88 foreign slots per residue, old decoy 4.02,
fraction of residues with ≥1 foreign neighbour 0.776 vs 0.503. So (i) the "no eviction
cost" conclusions of §3.15 are not valid as written, and (ii) "native > decoy" is
confounded with the *amount* of foreign context. This re-test removes that confound.

Decoy: `scripts/decoy_slot_matched.py` — each neighbour chain is rotated, placed so the
native heavy-atom closest approach is restored, and the candidate (120 tried, seeds 11,
22, 33) whose Cα–Cα contact density with the target matches the native chain's is kept.

## Validity criterion (frozen)
Per arm, mean over assays/complexes of (foreign slots in decoy) / (foreign slots in
native) must be ≥ 0.80 for the result to be interpreted. Otherwise the arm is reported
as "decoy not matched" and nothing is concluded about eviction or face specificity.

## Predictions (frozen)
P1 face specificity: native − decoy interface Δρ > 0 with the cluster-bootstrap
interval excluding zero. Falsified if it includes zero.
P2 eviction cost: decoy − subunit interface Δρ < 0, interval excluding zero.
Not supported if it includes zero; the interval is then reported as the bound.
Arms: ProteinGym (`decoy_control.py --slot`, the 36 scored assays, ProteinMPNN k=48,
unconditional) and SKEMPI (`skempi_arm.py --decoy --slot`, 44 complexes). Clusters:
UniProt for ProteinGym; **protein-level clusters for SKEMPI (see
`notes/adversarial_review.md` H2)** in addition to the per-complex clustering used
before. Seed 0, 20000 resamples. Result is reported whatever it shows, and the §3.2 /
§3.15 text revised to match.
