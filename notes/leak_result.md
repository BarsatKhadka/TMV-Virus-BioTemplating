# The homomer sequence leak, measured

`scripts/sequence_leak.py`, ProteinMPNN conditional scoring, k = 1. Guard
passed before any number was produced: changing the residue at position *i*
moved the distribution at *i* by **0.000e+00** and moved it elsewhere by
**0.795 nats** — the conditional is blind to its own answer while genuinely
reading sequence.

## Result

| system | kind | uncond | cond (true seq) | cond (permuted seq) | **leak** |
|--------|------|--------|-----------------|---------------------|----------|
| 6sae (TMV) | homomer | 0.464 | 0.641 | 0.562 | **+0.078** |
| 9r5x | homomer | 0.518 | 0.626 | 0.547 | **+0.079** |
| 6ezm | homomer | 0.387 | 0.462 | 0.427 | **+0.035** |
| 1brs | heteromer | 0.620 | 0.694 | 0.667 | +0.028 |
| 1ay7 | heteromer | 0.448 | 0.562 | 0.531 | +0.031 |
| 3hfm | heteromer | 0.430 | 0.533 | 0.519 | +0.014 |

Permuting a neighbour's sequence leaves every atom in place and preserves its
amino-acid composition. It destroys only the correspondence between positions.

```
homomer   mean leak +0.0644
heteromer mean leak +0.0243
difference          +0.0401
```

**As a fraction of everything revealing neighbour sequence buys:**

| | leak / gain |
|---|---|
| homomers | **54.8 %** (44.4, 73.0, 46.9) |
| heteromers | **26.1 %** (37.5, 27.3, 13.6) |

Over half the apparent benefit of complex-conditioned scoring on a homomer is
the model copying the identical residue from the neighbouring subunit, not
structural reasoning. On heteromers, where no such correspondence exists, it is
about a quarter — and that residual is legitimate: a partner's sequence really
does inform interface residues.

## Statistical status: suggestive, not established

Exact permutation over all 20 splits of 6 systems:

```
observed difference  +0.0401
one-sided p          0.050
floor at 3 vs 3      0.050
separation           COMPLETE (min homomer +0.035 > max heteromer +0.031)
```

The separation is perfect and the p-value is **at the floor this design can
produce** — 3 versus 3 cannot do better than 1/20. That cuts both ways: the
result is as extreme as the experiment allows, and the experiment allows very
little.

Against the frozen criterion in `notes/preregistration.md` (prediction 5:
"falsified if the difference is negative or its interval includes zero"), the
direction holds and the difference is positive, but **a 95 % interval cannot be
meaningfully formed from three systems per group**. Prediction 5 is therefore
recorded as **supported in direction, not established** — the design was
underpowered by construction, which should have been obvious when it was
specified.

Cost is why it is small: conditional scoring runs one decoder pass per target
position, ~17 s per decoding order at k = 1, and this ran 3 orders × (1 true +
2 permuted) per system on CPU. Twenty systems per group is affordable on a GPU
and would settle it.

## Why it matters

Hsu et al. and Shanker et al. evaluated complex-conditioned inverse folding on
**heterocomplexes**. Homo-oligomers were never examined, and they are where the
symmetry makes neighbour sequence an answer key. Complex-conditioned ProteinMPNN
likelihoods are currently used to design homo-oligomers; this says roughly half
of the apparent gain there is copying.

The practical recommendation follows directly and does not depend on the
p-value: **for homo-oligomers, score with `unconditional_probs`**, which zeroes
the sequence embedding and makes the leak impossible by construction. That is
what every Δρ result in this paper uses.

## Relation to the main result

The main benchmark is unaffected: it is unconditional throughout, so no leak
can enter it. This measures a *different* scoring mode that practitioners use,
and explains why that mode looks better than it is on homomers.

---

# Update: the separation did not survive more systems

The expanded run (resume-enabled; stopped by host memory pressure after adding
three homomers) now gives **6 homomers versus 3 heteromers**.

| system | kind | leak | leak / gain |
|--------|------|------|-------------|
| 6sae (TMV) | homomer | +0.078 | 44.4 % |
| 9r5x | homomer | +0.079 | 73.0 % |
| 6ezm | homomer | +0.035 | 46.9 % |
| **5kua** | homomer | **+0.012** | **28.6 %** |
| 5v6z | homomer | +0.067 | 38.6 % |
| 1gri | homomer | +0.078 | 53.2 % |
| 1brs | heteromer | +0.028 | 37.5 % |
| 1ay7 | heteromer | +0.031 | 27.3 % |
| 3hfm | heteromer | +0.014 | 13.6 % |

```
difference   +0.0342   (was +0.0401 at 3 v 3)
one-sided p   0.060    (floor is now 0.012, so this is a genuine p-value)
separation   OVERLAPPING: min homomer +0.012 < max heteromer +0.031
```

**The complete separation reported at 3 versus 3 was partly luck.** `5kua`
breaks it. That was the stated risk when the expansion was launched — three
systems per group is precisely the regime where a clean pattern is most likely
to be an accident — and the expansion is what exposed it.

Note what did *not* change: the direction, and the fraction of the conditional
gain attributable to copying (homomers 47.4 %, heteromers 26.1 %, still
roughly a factor of two). What changed is that the groups now overlap and
p = 0.060 does not clear a conventional threshold.

### Why 5kua is low, and why that is not an excuse

`5kua` is the 26-subunit pilin filament whose unconditional recovery is only
0.242 — far below every other system here, because the pilin N-terminal helix
is only packed in the assembled filament. Its *total* gain from neighbour
sequence is correspondingly small (+0.043), so a small absolute leak follows
almost mechanically.

As a fraction it is 28.6 %, which sits inside the heteromer range rather than
the homomer range. One could argue it is atypical. One could equally argue that
helical polymers — the class TMV belongs to — simply leak less, which would
matter directly for the application. **With one such system there is no way to
tell, and excluding it after seeing that it is inconvenient would be the
clearest possible case of what this project has tried to avoid.** It stays in.

### Current status of prediction 5

Still **supported in direction, not established** — the same verdict as before,
now for a better reason. Previously the p-value was uninformative because it
was pinned at its floor; now it is informative and reads 0.060.

The nine heteromer systems selected for the expansion have not yet been
measured. A balanced test at roughly 12 versus 12 remains the right experiment
and is the one that would settle this. Until it runs, §3.8 must not claim the
homomer excess is established.

---

# Final: balanced at 12 v 12, the effect is established

The run completed: **12 homomers, 12 heteromers**.

```
homomer   median +0.0783   IQR [+0.048, +0.100]
heteromer median +0.0269   IQR [+0.012, +0.035]
Mann-Whitney one-sided p = 0.00305
homomer > heteromer in 120/144 pairs (83.3%), zero ties
```

## My own trajectory on this, recorded plainly

| n | difference | verdict I gave |
|---|---|---|
| 3 v 3 | +0.0401, p at floor 0.050 | "supported in direction, not established" |
| 6 v 3 | +0.0342, p = 0.060, overlapping | "the separation was partly luck" |
| **12 v 12** | **median +0.0514, p = 0.0031** | **established** |

I was wrong twice, in opposite directions. At 3 v 3 the clean separation was
over-read; at 6 v 3 I predicted the effect would dissolve and said so. Both
errors came from reading partial, *imbalanced* results — the 6 v 3 set was
nine homomers short of a fair comparison. Only the balanced design settled it.
The lesson is the reordering commit's: an interrupted experiment's partial
state can be actively misleading, not merely noisy.

## The extreme cases

Two homomers behave qualitatively differently:

```
8cg3  uncond 0.382 -> cond_true 0.989 -> scrambled 0.169   leak +0.820
9euu  uncond 0.344 -> cond_true 0.984 -> scrambled 0.205   leak +0.779
```

Near-perfect recovery with neighbour sequence visible, collapsing below the
unconditional baseline when it is permuted. Both have `touched` = **1.000**
(every target position has a foreign neighbour) and ~**24 of 48** neighbour
slots foreign — the signature of an in-register stacked assembly, where the
homologous residue of the adjacent subunit is a nearest neighbour. For these,
"recovery" under conditional scoring is almost entirely transcription.

## Robustness — the result is not the outliers, and not interface size

The obvious objection is that homomers and heteromers came from different
curated study sets and might differ in interface exposure, which would give
more positions able to copy. Measured (`scripts/_leak_confound.py`):

| | homomer | heteromer | two-sided p |
|---|---|---|---|
| fraction of positions touched | 0.566 | 0.500 | **0.644** |
| mean foreign slots where touched | 10.48 | 8.84 | 0.312 |
| chain length | 206 | 129 | 0.175 |

The groups are matched. Controlling exposure anyway
(`scripts/_leak_partial.py`):

```
partial Spearman, leak vs homomer status | exposure   rho +0.488  p 0.0156
exposure-stratified permutation (swap within matched pairs) p 0.0083
both fibrils removed                                        p 0.0096
both fibrils removed AND exposure controlled   rho +0.478  p 0.0244
permutation on the median difference                        p 0.0090
```

Every variant resolves. The effect is neither an outlier artifact nor an
interface-size artifact.

## A dose-response, which is the mechanistic part

Leak tracks the opportunity to copy:

```
all systems   leak vs fraction touched   rho +0.443  p 0.030
all systems   leak vs foreign slot depth rho +0.477  p 0.018
homomers only leak vs fraction touched   rho +0.718  p 0.009
leak vs chain length                     rho +0.003  p 0.990
```

More positions with a foreign neighbour means more leak; chain length is
irrelevant. That is what a copying mechanism predicts and what an artifact of
set composition does not.

## Status

**Prediction 5 is confirmed.** Homomers leak about 2.9x the heteromer median,
the difference survives outlier removal and exposure control, and it shows a
dose-response in the variable the mechanism names.

Heteromers still leak (+0.027 median): a partner's sequence genuinely informs
interface residues. The homomer excess on top of that is the symmetry copying.

The recommendation is unchanged but now rests on evidence rather than caution:
**score homo-oligomers with `unconditional_probs`.** Every delta-rho in this
paper does.

---

# A cheap structural predictor of leak risk

The question the 12 v 12 result raised: is near-total copying general to helical
polymers, or specific to something narrower? `scripts/_stacking_probe.py` tests
it without any model inference. For each target position, find the nearest
foreign CA and ask whether it is the *homologous* position of a symmetry copy
(sequence-index offset 0 or +/-1).

```
9euu   in_register 0.984   dominant offset   0   leak +0.779
8cg3   in_register 0.989   dominant offset   0   leak +0.820
---------------------------------------------------------------
3bdn   in_register 0.105   offset  +2            leak +0.118
6ezm   in_register 0.130   offset -27            leak +0.035
6sae   in_register 0.119   offset  +1            leak +0.078   <- TMV
5kua   in_register 0.000   offset -24            leak +0.012
(every remaining system: in_register <= 0.130, leak <= 0.118)

leak vs in_register             rho = +0.654   p = 0.0005
leak vs offset_concentration    rho = -0.170   p = 0.43  (no relation)
```

**The split is bimodal, not graded.** Exactly the two systems whose nearest
foreign neighbour is the same sequence index show catastrophic leak; everything
else, including every other homomer, sits below +0.12. Of the two metrics
tried, only `in_register` predicts; offset concentration does not, so a rigid
single-offset geometry is not sufficient - the offset has to be *zero*.

## Why this is useful

`in_register` is computed from coordinates in seconds, with no inference. It is
therefore a **pre-flight check**: before scoring an assembly with
`conditional_probs`, measure it. High means the model will largely transcribe
rather than predict, and the resulting numbers should not be trusted.

## What it says about TMV

TMV's helical symmetry places the nearest foreign residue at offset **+1**, not
0, giving `in_register` = 0.119 and a mid-range leak of +0.078. The pilin
filament `5kua` is at offset -24 and leaks +0.012. **Near-total copying is not a
property of helical polymers**; it belongs to offset-zero in-register stacking,
the amyloid-like case. The helical rise and twist that make TMV a virus rather
than a fibril are what protect it here.

This also retires the concern raised in the previous section: the two extreme
systems are not a hidden class that might include TMV. They are structurally
identifiable and TMV is not among them.
