# Symmetry-aware masking control for the homomer sequence leak (FROZEN before scoring)

Code: `scripts/leak_symmetry.py`. Results: `results/leak_symmetry.json`,
`results/leak_symmetry_analysis.json`. Systems/classes: `results/leak_symmetry_screen.json`
(geometry only, produced by `leak_symmetry.py screen` before any scoring).

## What is new

The permutation test in section 3.8 destroys neighbour sequence everywhere. The
field-relevant control is narrower: hide ONLY the neighbour residue that is the
symmetry copy of the target position, keep the rest of the neighbour sequence.
ProteinMPNN `conditional_probs` takes one sequence for all positions, so
`masked_conditional` re-implements it with a per-position sequence (target
position decodes last, sees everything except its own residue and its masked
set; masked residues carry the unknown token X). Verified before use:
with nothing masked it reproduces `ProteinMPNNScorer.conditional_log_probs`
(max |dP| = 3.7e-07, 1m4h, L=385, 2 orders; PARITY PASS).

## Arms (k = 1, same chain choice as sequence_leak.py)

- `uncond`: `scorer.log_probs(ctx)`, structure only.
- `true`: all neighbour sequence visible.
- `sym`: for position i, the neighbour residue with the same author resid+icode
  and same amino acid as i (the symmetry copy) is set to X. Nothing else hidden.
- `rand5`: for position i, 5 random neighbour-chain residues that are in i's
  48-NN graph and are NOT the equivalent of i are set to X (5x the masking dose
  of `sym`; seed 12345). Tests that any collapse is specific to the equivalent
  residue and not to masking per se.
Recovery = argmax accuracy over target positions; 3 decoding orders, seeds 0-2.

## Geometric classification (from coordinates only, fixed before scoring)

For the target chain, take positions whose nearest CA in the neighbour chain is
< 10 A (need >= 10). reg0 = fraction whose nearest neighbour residue IS the
symmetry-equivalent of i (same index offset zero); reg1 = fraction whose nearest
neighbour residue is within +-1 of the equivalent of i.

- `in_register`: reg0 >= 0.50
- `adjacent_register`: reg0 < 0.50 and reg1 >= 0.50
- `non_register`: reg1 < 0.50
Eligibility: neighbour chain is a symmetry copy (>= 90% of target residues have
an equivalent, same-letter partner), L <= 260 (CPU cost), >= 10 close positions.

## Systems (frozen order; screen of all 290 cached assemblies)

- in_register (3): 8kf4, 9euu, 8cg3
- adjacent_register (3): 6x8o, 3a5t, 5app
- non_register (29): 7b67 3zrt 2ghj 1gri 3bdn 1ktz 6rlp 7bqf 9hjc 6sae 1pin 1nd4
  1xxa 3b0f 2tmv 1ei7 6ezm 1per 5kua 11bg 4udv 3j06 8qa4 9sjp 5ibp 4jup 2g3o 5v6z 10rt

Skipped (254, reasons in `leak_symmetry_screen.json`): 114 single-chain cached
assemblies, 111 not a symmetry copy (heteromers, partner fraction <= 0.11, plus
1lp1 at 0.75), 26 L > 260, 3 with < 10 close positions. No system is dropped
after scoring begins; a wall-time budget (75 min) only stops starting new
systems, and unstarted ones are listed under `not_reached`. Only three
in-register systems exist among cached structures; the class is therefore
small (n = 3), and no more were fetched.

## Prediction (frozen)

Per system with gain G = R_true - R_unc >= 0.10 define residual fractions
f_sym = (R_sym - R_unc)/G and f_rand = (R_rand5 - R_unc)/G.

**In-register class.** Masking only the symmetry-equivalent residue collapses
recovery toward the unconditional level, and masking 5 random non-equivalent
visible residues does not:
- P1: median f_sym <= 0.30.
- P2: median f_rand >= 0.80.
- P3: f_sym < f_rand in every in-register system.

**Falsification (in-register):** the prediction is falsified if median f_sym >
0.50, or median f_rand < 0.50, or f_sym >= f_rand in any in-register system.
Between (P1/P2 missed but not falsified) is reported as partial support. A
result of f_sym near 1 (copying is not carried by the equivalent residue, e.g.
the model reads neighbours i+-1 instead) is a contrary result and will be
reported as such.

**Secondary (not part of falsification, same direction expected):**
adjacent_register: median f_sym < median f_rand. non_register: median drop
(R_true - R_sym) is smaller than in the in-register class and median
drop_sym > drop_rand5.

## Statistics

Per-class mean drop_sym = R_true - R_sym, drop_rand5, and their paired
difference, with `asmctx.analysis.stats.cluster_bootstrap_values` (clusters =
UniProt entry from study_sets.csv, else the PDB id; 5000 resamples). With 3
in-register systems the interval has at most 3 clusters and is reported but
cannot carry inferential weight; the median-fraction rules above are the
decision criteria. No threshold changes after results.

## Provenance note (added by the lead when committing)
This plan was committed to git only after the results existed, so git cannot show it
preceded them. File modification times do: plan 16:35, scoring script 16:42, results
17:51, and the plan was not modified afterwards. That is weaker evidence than a
commit made before the run and is reported as such.
