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
