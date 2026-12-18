# Pre-registration of confirmatory tests

**Frozen before the confirmatory data are scored.** The git commit containing
this file timestamps it. Nothing below may be revised after the corresponding
run; if a prediction fails, it is reported failed.

## Why this exists

The interface result (§3.2 of the manuscript) was pre-registered and is
confirmatory. Everything else — the assembly-size reversal, the endpoint
dependence, the homomer/heteromer comparison — was examined *after* seeing the
global null. Roughly ten subgroup tests were run, so at 95 % one false positive
is expected by chance alone. Those findings are currently hypothesis-generating
and the manuscript says so.

A post hoc finding becomes a result when it is stated in advance, with a
falsification criterion, and then tested on data not used to generate it. That
is what this file does.

---

## Prediction 1 — the isolated-domain control

**The sharpest test available, and it uses real assay data.**

The 61 Tsuboyama (2023) assays measure folding stability of **isolated
domains**, 37–72 residues, expressed alone. Several of their UniProt entries
have oligomeric structures in the PDB. Those assemblies are real for the
full-length protein and **were not present in the experiment**.

If the interface effect reflects genuine physics that the assay is sensitive
to, it must *not* appear where the assembly did not exist when the
measurements were made. If it appears anyway, the effect is an artefact of
structure selection rather than of assembly.

> **Predicted:** interface Δρ on the isolated-domain set is indistinguishable
> from zero, and reliably smaller than the +0.0299 observed on the primary set.
>
> **Falsified if:** interface Δρ on this set is positive with a 95 % cluster
> bootstrap interval excluding zero. That outcome would undermine §3.2 and
> must be reported as undermining it.

Threshold: a point estimate above +0.015 with an interval excluding zero counts
as failure, whatever the primary set shows.

## Prediction 2 — the monomer negative control

33 assays whose biological assembly is monomeric. No neighbouring chain exists,
so `neighbourhood(k)` can only return the subunit itself.

> **Predicted:** Δρ is **exactly** 0.000 for every monomer assay that produces
> a context, and the pipeline reports no contacting neighbour for the rest.
>
> **Falsified if:** any monomer assay yields |Δρ| > 1e-9.

This is a pipeline validation, not a scientific claim. A non-zero value would
mean context is being constructed where none exists, which would invalidate
every Δρ in the study. It is listed first among the runs to perform.

## Prediction 3 — the assembly-size reversal

Observed post hoc: interface Δρ +0.024 (dimers), +0.066 (3–5), −0.017 (6+).

Unlike the other subgroups this was **predicted from architecture before being
measured**: ProteinMPNN draws each residue's representation from a capped
48-neighbour graph, so foreign residues displace own-chain neighbours, and the
displaced fraction grows with assembly size.

> **Predicted, on assays not in the present 40:** interface Δρ for assemblies
> of ≥ 6 subunits is lower than for 3–5 subunits, with the paired difference's
> 95 % interval excluding zero.
>
> **Falsified if:** the 6+ stratum is greater than or equal to the 3–5 stratum,
> or the difference's interval includes zero.

Requires assays beyond the current ProteinGym homomer/heteromer sets — from
SKEMPI 2.0, or ProteinGym assays whose assemblies were excluded here on
mapping quality and can be rescued with better structure selection. **Not
testable on data already used**, and will not be claimed as confirmed until it
is.

## Prediction 4 — endpoint dependence

Observed post hoc: Activity +0.048 [+0.022, +0.077]; OrganismalFitness +0.014;
others underpowered.

Proposed mechanism: in oligomeric enzymes the active site frequently lies at a
subunit interface, so activity assays are sensitive to exactly the residues
assembly context informs.

> **Predicted:** on held-out assays, interface Δρ for Activity exceeds that for
> OrganismalFitness, interval on the difference excluding zero.
>
> **Falsified if:** the ordering reverses, or the interval includes zero.

A stronger version, worth testing if structures permit: within Activity assays,
interface Δρ is larger for enzymes whose catalytic residues are within 10 Å of
a subunit interface than for those where they are not. This predicts *which*
activity assays benefit, not merely that they do, and would convert a
correlation into a mechanism.

## Prediction 5 — the homomer sequence leak

Currently unmeasured with a surviving artifact (§3.8). The design and its guard
are validated.

> **Predicted:** permuting neighbour-chain sequence while holding coordinates
> fixed reduces native recovery more in homomers than in heteromers, with the
> homomer-minus-heteromer difference positive.
>
> **Falsified if:** the difference is negative or its interval includes zero.

Rationale: in a homomer the neighbour carries the identical residue at the
homologous position, so neighbour sequence encodes the answer by symmetry. In a
heteromer it does not. The single unreproduced TMV observation (leak +0.078)
is **not** evidence for this prediction and is excluded from its test.

---

## Analysis plan, fixed in advance

- Spearman ρ; Δρ = ρ_context − ρ_subunit, paired within assay.
- 95 % cluster bootstrap over UniProt accession, 5000 resamples, seed 0,
  via `cluster_bootstrap_values` (tested in `tests/test_cluster_bootstrap.py`).
- Interface = support ∪ core ∪ rim (Levy 2010); a variant's stratum is the most
  interface-like class among its mutated positions.
- Assay inclusion: alignment identity ≥ 0.90, ≥ 50 % of variants mappable,
  ≥ 50 mapped variants. Exclusions recorded with reasons.
- No p-values against a no-effect null; the interval is the inference.
- Predictions 1–5 are tested **once**. No re-specification after seeing
  results.

## Multiplicity

Five predictions. At 95 % per test, the probability of at least one false
positive under a global null is ~23 %. Predictions 1 and 2 are controls where
the predicted outcome is *null*, so a false positive there is a failure
signal rather than a finding. For predictions 3–5 the directional claims are
treated as a family: if only one of the three survives, it is reported as
suggestive, not established.

---

# Addendum, frozen after prediction 1 proved untestable

## Prediction 1 is withdrawn as untestable, not revised

Probing all 61 isolated-domain assays (`scripts/_probe_encoded.py`): every one
encodes its own PDB id, and of those **exactly 1 of 61** (`SPA_STAAU` /
`1lp1`) has a biological assembly with a contacting neighbour. The other 60 are
monomeric.

This is structural, not bad luck: Tsuboyama et al. selected small,
independently-folding domains, and such domains overwhelmingly resolve as
monomers. n = 1 cannot test anything.

Prediction 1 is therefore recorded as **untestable with available data**. Its
criterion is NOT relaxed to manufacture a verdict, and the earlier 7-cluster
attempt (+0.0460 [−0.0213, +0.1177]) stands in the record as attempted and
uninformative.

## Prediction 6 — decoy neighbour placement (NEW, frozen before running)

The question prediction 1 was meant to answer still matters: **is the interface
effect driven by the correct assembly geometry, or by the mere presence of
foreign backbone near the target?** If any nearby chain helps, the result is
about model input statistics rather than about assembly.

Design. For each assay in the primary set, score the target three ways with
the target chain bit-identical throughout:

```
subunit   target alone
native    target + its true contacting neighbours
decoy     the SAME neighbour chains, each rigidly rotated about the
          target's centroid by a random rotation, so they present a
          non-native face at a comparable distance
```

The decoy preserves exactly: the number of foreign residues, their amino-acid
composition, their internal geometry, and their approximate distance. It
destroys only the native interface. Three decoy seeds per assay, identical
seeds across assays.

> **Predicted:** interface Δρ under `native` exceeds interface Δρ under
> `decoy`, and the paired difference (native − decoy) has a 95 % cluster
> bootstrap interval excluding zero.
>
> **Falsified if:** the interval includes zero, or decoy ≥ native. Either
> outcome means the measured benefit does not require the correct interface,
> and manuscript §3.2 must be restated as an effect of foreign-backbone
> presence rather than of assembly context.

Secondary, not a falsification criterion: decoy Δρ is expected to be ≤ 0, since
a non-physical neighbour should mislead rather than inform.

Caveat stated in advance: a rotated chain may clash with the target. Clashes
are physically meaningless but the model still sees coordinates, so `decoy` is
a test of *geometric specificity*, not a physically realistic alternative
assembly. Mean minimum heavy-atom distance is reported per assay so the reader
can judge how severe the clashes are.

Analysis plan is unchanged from the main pre-registration. Tested once.

---

# Prediction 7 (added after §3.9; frozen before measurement)

`in_register` was found retrospectively on 24 systems, where it separated two
catastrophic leakers from 22 others. A retrospective separator is a hypothesis.
This freezes a prospective test.

A coordinate-only screen of 98 assemblies (`results/register_screen.json`, no
model inference) found six with `in_register` > 0.5. Two already have measured
leaks (`8cg3` 0.989 -> +0.820; `9euu` 0.984 -> +0.779). **Four are unmeasured:**

| pdb | in_register | dominant offset | chains | L |
|-----|-------------|-----------------|--------|---|
| 8kf4 | 1.000 | **0** | 6 | 34 |
| 5app | 0.877 | **+1** | 3 | 127 |
| 3a5t | 0.786 | **+1** | 2 | 93 |
| 6x8o | 0.619 | **0** | 4 | 26 |

## The predictions

**7a (the main claim).** All four exceed +0.118, the largest leak observed
among the 22 low-register systems. *Falsified if any of the four falls at or
below +0.118.*

**7b (the sharper claim).** Offset matters, not merely register fraction. The
two offset-**0** systems (`8kf4`, `6x8o`) exceed the two offset-**+1** systems
(`5app`, `3a5t`). The reasoning: copying residue *i* requires the neighbour's
residue *i*, and an offset of +1 supplies residue *i*-1 instead. TMV itself sits
at offset +1 with `in_register` = 0.119 and leaks only +0.078, so offset +1 may
confer little advantage even when the register fraction is high. *Falsified if
either offset-+1 system exceeds either offset-0 system.*

7b is the riskier prediction and the one worth having. If 7a holds but 7b fails,
`in_register` is the right diagnostic and my mechanistic story about offset is
wrong. If both hold, the diagnostic should be defined on offset-0 fraction
rather than |offset| <= 1, and the paper's definition in §3.9 needs amending.

**Measurement is identical to §3.8**: `scripts/sequence_leak.py`, k = 1,
3 decoding orders, 2 scramble seeds, same guard. No parameter is tuned for
these systems.

---

# Prediction 8 (SKEMPI 2.0 arm; frozen before any scoring code exists)

The proposal specified SKEMPI 2.0 as a second arm and it was never built. It is
the independent test the ProteinGym arm cannot supply: a different data source,
a different endpoint (binding ΔΔG rather than fitness), and a different
selection of proteins.

**Survey, metadata only** (`scripts/_skempi_survey.py`, no scoring):
4956 single mutations with usable Kd pairs across 319 complexes; 60 complexes
carry >= 20 and 41 carry >= 30. SKEMPI's own Levy labels give COR 43.5 %,
RIM 22.6 %, SUP 13.7 % (interface = 79.8 %) against SUR 12.7 % and INT 7.6 %
(non-interface = 20.3 %), so the interface contrast is testable. ΔΔG has
mean +1.00 kcal/mol, sd 1.73, and is destabilising in 75.2 % of cases.

**Sign convention.** ΔΔG > 0 is destabilising. Model log-likelihood is higher
for more favourable residues. We therefore report ρ against **−ΔΔG**, so a
positive ρ means the model ranks mutations correctly, matching the ProteinGym
arm where higher fitness is better. Δρ = ρ(complex) − ρ(monomer).

## The predictions

**8a.** Interface Δρ (COR ∪ SUP ∪ RIM) is positive with a cluster-bootstrap
95 % CI excluding zero. *Falsified if the CI includes zero or the mean is
negative.*

**8b (the risky one).** Interface Δρ on SKEMPI **exceeds +0.10**, more than
three times the ProteinGym fitness estimate of +0.0299. Reasoning: binding
affinity is a property of the complex and cannot be read from the monomer at
all, whereas organismal fitness is dominated by folding stability, which the
monomer already carries. If assembly context matters anywhere, it should matter
most where the measured quantity *is* the interaction. *Falsified if interface
Δρ <= +0.10.*

**8c.** Non-interface Δρ (SUR ∪ INT) is flat, with a CI containing zero, as in
the ProteinGym arm. *Falsified if its CI excludes zero in either direction.*

## Stated consequences, in advance

- 8a and 8c holding would mean the paper's central claim - a position-specific
  interface effect, flat elsewhere - replicates on an independent dataset with a
  different endpoint. That is the strongest available answer to the objection
  that the effect is an artifact of ProteinGym or of fitness assays.
- 8b failing while 8a holds would mean the effect is real but **not** amplified
  by a binding endpoint, which would contradict the mechanistic account in
  §4.1 and should be reported as such.
- 8a failing would be the most serious outcome in this project: it would mean
  the ProteinGym interface result does not generalise, and §3.2 would need to be
  reframed as dataset-specific.

**Analysis is fixed now**: ProteinMPNN `unconditional_probs` (no sequence leak),
additive multi-mutant handling not needed since only single mutations are used,
cluster bootstrap by complex (not by mutation), 20000 resamples, seed 0. Minimum
20 usable mutations per complex. No filter will be changed after scoring begins.
