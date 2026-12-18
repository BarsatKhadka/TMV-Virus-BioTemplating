# Distance-matched control for the symmetry mask — frozen before running

Open issue (manuscript §3.8, `notes/adversarial_review.md`, agent report): symmetry-masked
recovery (0.06, 0.07, 0.20 on the three in-register stacks) fell BELOW the structure-only
level (0.29–0.38), and the random control (5 random non-equivalent residues) is not
distance-matched, because the equivalent residue is the nearest neighbour. Hypothesis A:
the effect is specific to hiding the symmetry copy. Hypothesis B: it is produced by the
unknown token X placed on any very close neighbour (out of distribution for the model).

New arms (same decoder, orders and seeds as `leak_symmetry.py`):
- `near1`: for position i, set X on the single NEAREST non-equivalent neighbour-chain
  residue (nearest by the graph's own distance order). Dose-matched (1 residue) and
  distance-matched to `sym`.
- `near5`: the five nearest non-equivalent residues (5× the dose).
Systems: the six in_register and adjacent_register systems of the frozen list (8kf4,
9euu, 8cg3, 6x8o, 3a5t, 5app). No other system is added.

Quantity: residual fraction f = (R_arm − R_unc) / (R_true − R_unc), as in the original plan.

## Frozen reading
- If f_near1 ≥ 0.60 for the in-register systems (median) while f_sym ≤ 0.30 (reported in
  `results/leak_symmetry_analysis.json`): the collapse is **specific to the symmetry copy**
  (Hypothesis A).
- If median f_near1 ≤ 0.30: the collapse is not specific; X on any close neighbour does it
  (Hypothesis B), and the §3.8 symmetry-mask result is withdrawn as evidence of copying.
- In between: partial; reported as such.
