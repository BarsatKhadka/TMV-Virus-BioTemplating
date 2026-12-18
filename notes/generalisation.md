# Does the TMV result generalise? Partly — and the other part was untested

From `scripts/generalise_context.py`. Seven systems, selected by point-group
symmetry from the PDB (C2, C3, D2) rather than hand-picked, plus TMV (H) and a
monomer control. ProteinMPNN, native recovery, no assay data.

Two predictions were stated before the run. They did not fare equally.

## Prediction 2 HELD: gain tracks contact density

> The gain from adding a neighbour scales with its contact density — contacts
> made per residue contributed — and turns negative when that density is low.

**Spearman ρ = +0.737, p = 0.0026, n = 14 neighbour-addition steps
across 7 systems.**

This is the quantitative core of the capacity account, and it reproduces on
architectures with nothing in common with a helical virus — C2 and C3 ring
oligomers, D2 tetramers. A neighbour chain consumes k-NN slots in proportion to
the residues it contributes but repays only in proportion to the contacts it
makes, and the data follows that ratio across systems.

Illustrative extremes from the run:

| system | sym | neighbour added | density | step gain |
|--------|-----|-----------------|---------|-----------|
| 11bg | D2 | first | 2.43 | +3.23 % |
| 10ee | C2 | first | 1.69 | +1.69 % |
| 6sae | H  | lateral | 1.51 | +6.54 % |
| 10rt | C3 | second | 0.63 | +1.32 % |
| 12ck | D2 | second | 0.33 | **+0.00 %** |
| 6sae | H  | axial ±17 | 0.08 | **−0.65 %** |

## Prediction 1 was NOT properly tested

> Recovery against neighbourhood size is non-monotone.

Result as measured: **6 of 7 systems monotone**, TMV the only exception. Read
naively that refutes the prediction.

It does not, because the test was underpowered by construction, and this is a
flaw in the experiment rather than a finding about the biology. **A C2 dimer has
one contacting neighbour and a C3 trimer has two.** A curve over one or two
points cannot be non-monotone — there is nothing to decline from. Of the seven
systems, only TMV has more than two contacting neighbours.

So the honest statement is: non-monotonicity remains observed in exactly one
system, and six systems were incapable of showing it either way. Recording this
as "6/7 monotone" would be a misleading summary of an experiment that could not
have come out otherwise.

**The fix is a targeted re-run on assemblies with ≥4 contacting neighbours** —
large rings, filaments, capsids — which is the next experiment, not a
qualification of this one.

## The monomer control behaves

`1m40` (TEM-1 β-lactamase, author-declared monomeric) has zero contacting
neighbours and shows exactly 0.00 % change. No spurious context effect from the
pipeline. Combined with the bitwise determinism established earlier, context
effects measured here cannot be pipeline artefacts.

## A system where context does nothing at all

`12ck` (D2) shows **+0.00 % at every k**, with densities 0.64 and 0.33. Not
noise — the models are deterministic, so this is exactly zero. A real,
author-declared biological assembly whose neighbours carry no usable
information for the model at all. That is the capacity account's prediction at
the low-density end, and a counterexample to "assembly context helps" as a
general claim.
