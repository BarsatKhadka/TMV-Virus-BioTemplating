# Prediction 7: both clauses falsified; the diagnostic survives in weaker form

Frozen at commit `442eb6a` before the four systems were added to the script.

## Measured

| pdb | in_register (screen) | offset | uncond | cond_true | leak | 7a (>+0.118) |
|-----|---------------------|--------|--------|-----------|------|--------------|
| 8kf4 | 1.000 | 0 | 0.294 | **1.000** | **+0.853** | PASS |
| 5app | 0.877 | +1 | 0.142 | 0.283 | +0.106 | **FAIL** |
| 3a5t | 0.786 | +1 | 0.290 | 0.645 | +0.355 | PASS |
| 6x8o | 0.619 | 0 | 0.231 | 0.385 | +0.212 | PASS |

## 7a: FALSIFIED

The criterion was that **all four** exceed +0.118. `5app` reached +0.106. Three
of four passed; the stated criterion required four. It is a narrow miss
(0.012 below threshold) and it is still a miss. Recorded as falsified rather
than rephrased as "three of four confirmed", which is what the frozen wording
exists to prevent.

## 7b: FALSIFIED

The criterion was that both offset-0 systems exceed both offset-+1 systems.
`3a5t` (offset +1) reached +0.355, above `6x8o` (offset 0) at +0.212. My
mechanistic story — that copying needs the neighbour's residue *i*, so offset +1
supplies the wrong residue and should confer little — does not survive. The
model evidently exploits a neighbour sequence that is merely *locally* aligned,
not exactly aligned, which is unsurprising in hindsight: it sees the whole
neighbour chain, not only the single nearest residue.

## What did hold, and it is the useful part

`8kf4` has `in_register` = 1.000 and returned **cond_true = 1.000** — perfect
sequence recovery, every position, with the neighbour's sequence visible;
collapsing to 0.147 when scrambled. **The extreme case is now 3 for 3**
(`8cg3` 0.989 -> +0.820; `9euu` 0.984 -> +0.779; `8kf4` 1.000 -> +0.853).

Across all 28 measured systems the association also strengthened:

```
leak vs in_register            rho = +0.783   p < 0.0001   (was +0.654 at n=24)
leak vs offset concentration   rho = +0.251   p = 0.20     (still nothing)
```

## The corrected claim for S3.9

`in_register` is a reliable **red flag at the top of its range** and not a
quantitative predictor in the middle. Near 1.0, conditional scoring is
transcription (3/3, recovery 0.98-1.00). Between 0.6 and 0.9 the leak ranges
from +0.106 to +0.355 with no usable ordering, and offset sign does not explain
the spread. The paper must say "high `in_register` means distrust the numbers",
not "`in_register` predicts how much leaks".

The amendment contemplated in the pre-registration — redefining the diagnostic
on offset-0 fraction instead of |offset| <= 1 — is **not** made, because 7b's
failure is evidence against exactly that redefinition.

## A methodological wrinkle to disclose

The four systems were selected using `_register_screen.py`, which scans up to
eight chains and reports the highest-scoring one. The leak was then measured on
the chain chosen by `sequence_leak.py`'s own `pick_target`. For `3a5t` these
differ, so its recomputed values are `in_register` = 0.714 and offset −1 rather
than 0.786 and +1. The selection numbers in the frozen prediction are the
screen's; the analysis numbers are the probe's. This does not change either
verdict, and it is a real inconsistency between two scripts that should agree.
