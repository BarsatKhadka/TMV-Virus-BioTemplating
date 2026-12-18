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
