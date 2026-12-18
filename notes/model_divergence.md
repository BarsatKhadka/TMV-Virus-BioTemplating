# The two models diverge, and the contact-density law is ProteinMPNN-only

From `scripts/large_assemblies.py --model {mpnn,esmif}`, same eight systems,
same contexts, same code path. Only the model differs.

| | ProteinMPNN | ESM-IF1 |
|---|---|---|
| non-monotone | 6/8 | **7/8** |
| peak at k=0 (subunit best) | 0/8 | **4/8** |
| median decline from peak | 0.00 % | **2.75 %** |
| max decline | 1.31 % | **13.04 %** |
| contexts below the subunit baseline | 2 | **33** |
| neighbour-additions that hurt | 9 | **24** |
| **contact density vs step gain** | **ρ = +0.624, p = 2.8e-6** | **ρ = +0.109, p = 0.47** |

## The headline claim has to be narrowed

The contact-density relationship was called the strongest result in this
project. It is **ProteinMPNN-specific**. Under ESM-IF1 the same measurement on
the same systems gives ρ = +0.109 at p = 0.47 — no relationship at all.

Any statement of the form "the benefit of a neighbour scales with its contact
density" must carry the model with it. The mechanism is not a property of
assembly context; it is a property of how ProteinMPNN consumes it.

## Why the architectures should differ, and do

ProteinMPNN encodes each residue from a **capped 48-neighbour graph** with
purely local message passing. Context is a zero-sum resource there, so a
neighbour's value is its contacts per slot consumed. That is the capacity
account, and it holds.

ESM-IF1 puts a **Transformer encoder with global attention** on top of its GVP
graph. There is no fixed slot budget to compete for, so the capacity account
makes no prediction — and none is observed.

What ESM-IF1 shows instead is **systematic degradation**. On the closest TMV
analogue, `5kua` (26-subunit pilin filament), *every* context scores below the
isolated subunit, falling to **−13.0 %**. ProteinMPNN on the same system gained
+5.6 %. The two models do not merely differ in magnitude; they point in
opposite directions.

The likely cause is training distribution. ESM-IF1 was trained on **single
chains**. Multichain input is supplied by concatenating coordinates with ten
rows of NaN padding between chains — a construct the model never saw in
training. Hsu et al. and Shanker et al. report that it generalises to
complexes, but those were heterocomplexes of modest size. **That reported
generalisation does not appear to extend to large homomeric assemblies**, which
is a practical caution worth publishing on its own: people are using
complex-conditioned ESM-IF1 likelihoods for design.

## Combined with the first real delta-rho, the picture is negative

The only curated assay scored so far (`AMIE_PSEAE_Wrenbeck_2017`, 6170 of 6227
variants cleanly mapped at 99.4 % identity) gives, under ProteinMPNN:

| context | ρ | Δρ | 95 % CI |
|---------|---|----|---------|
| sub | 0.3617 | — | baseline |
| asm:1 | 0.3280 | −0.0337 | [−0.0451, −0.0221] |
| asm:2 | 0.3150 | −0.0467 | [−0.0591, −0.0348] |
| asm:4 | 0.3127 | −0.0490 | [−0.0630, −0.0360] |

Every interval excludes zero. Assembly context makes agreement with the
experiment monotonically **worse** — while native recovery on the same system
*improved* by +6.76 %.

**Recovery and assay agreement are anticorrelated here.** That was flagged as a
risk when recovery was introduced as a proxy; it is now demonstrated. No
recovery-based result in this project forecasts Δρ, including every result in
`notes/context_response.md`, `notes/generalisation.md` and
`notes/non_monotonicity.md`. They stand as statements about native sequence
recovery and nothing more.

## Where this leaves the study

The proposal anticipated five outcomes. The evidence so far points at
**Case 1** (individual subunits perform better) and **Case 3** (results depend
on the experimental endpoint), not Case 2. That is a publishable answer — a
well-supported negative with a mechanism for one model and a training-
distribution explanation for the other — but it is the opposite of the
direction the TMV application was hoping for, and the TMV arm should be
re-planned around it rather than against it.
