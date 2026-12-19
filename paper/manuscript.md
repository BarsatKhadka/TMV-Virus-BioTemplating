# Assembly context in structure-based mutation-effect prediction is a position-specific effect, not a global one

Barsat Khadka, Aryan Adhikari

**Status: draft. Every number below is traceable to a committed artifact in
`results/`. Sections marked PENDING have no data yet and must not be written
up until they do.**

---

## Abstract

Structure-based mutation-effect predictors are increasingly applied to
proteins that function as oligomers, which raises a practical question with no
settled answer: how much of the surrounding assembly should the model be shown?
We benchmark two frozen inverse-folding models, ProteinMPNN and ESM-IF1, across
three structural representations — the isolated subunit, a minimal complex, and
an assembly neighbourhood — against 40 deep mutational scanning assays from
ProteinGym, holding the target chain's coordinates bit-identical across
representations.

Averaged over assays, adding assembly context does not improve agreement with
experiment (mean Δρ = +0.005, 95 % CI [−0.002, +0.013], 33 protein clusters).
This global null is not an absence of effect. Restricting to residues at
subunit interfaces, where context can act at all, gives Δρ = +0.030
[+0.005, +0.057], while non-interface residues are flat at −0.001
[−0.003, +0.001]. The within-assay contrast between the two strata — the
primary endpoint of the study — is +0.034 [+0.007, +0.064] on 40 assays. **This
result followed an unplanned enlargement:** on the originally registered primary set
(25 homomer assays) the interface effect was +0.023 [−0.002, +0.053] and unresolved;
15 heteromer assays were added 12 minutes later with no stopping rule, and the
pre-registration file was first committed two hours after both results (§3.7,
`notes/adversarial_review.md`). It should be read as a pooled, post-enlargement
estimate, and the homo-oligomer effect on its own as unresolved.

**The effect replicates on an independent dataset with a different endpoint.**
On SKEMPI 2.0 binding affinities - different source, endpoint, proteins and
technique - the interface effect is +0.183 [+0.115, +0.253], 6.1× its size on
fitness assays, as pre-registered. Non-interface positions there are not flat
(+0.035 [+0.012, +0.062]), so on a binding endpoint the effect is concentrated
at interfaces rather than confined to them.

**Two of three architectures resolve the effect on SKEMPI once complexes that share
proteins are not counted as independent.** With each complex as its own cluster,
ProteinMPNN gives +0.183 [+0.115, +0.253] at interfaces, ESM-IF1 +0.140
[+0.088, +0.192] and MIF +0.077 [+0.007, +0.152]; all three exclude zero. SKEMPI
complexes share proteins, however, and under protein-level clustering (27, 36 or 10
clusters) the MIF interval includes zero (for example [−0.007, +0.173]) while
ProteinMPNN and ESM-IF1 still exclude it (§3.12, `notes/adversarial_review.md`). On the smaller fitness effect ESM-IF1 is underpowered rather than
contradictory — its interval is in fact wider there, while the effect is five
times smaller.

**The benefit depends on the neighbour budget within one checkpoint.** Running
ProteinMPNN at k = 16 instead of 48 removes most of it: interface Δρ falls from
+0.183 to +0.085 on SKEMPI (paired difference +0.099 [+0.028, +0.170]) and from
+0.030 to +0.004 on ProteinGym (+0.026 [+0.003, +0.052]), a prediction frozen
before either run (§3.15). The sweep itself does not separate eviction of a
residue's own neighbours from simply seeing less context, and the §3.2 decoy does
not either: it puts only 53 % as many foreign residues into each 48-neighbour graph as
the native assembly (4.60 against 8.66, lower in 36 of 36 assays), so it says nothing
about eviction. A slot-matched re-test on SKEMPI (valid, 86 % of native slots) confirms
face specificity (native − decoy +0.199 [+0.130, +0.269]) and finds no resolved eviction
cost (−0.016 [−0.033, +0.003]); on ProteinGym the re-test's validity criterion failed.

**On the fitness arm alone, the second architecture reproduces the size of the
effect but does not independently resolve it.** On the identical 40 assays, ProteinMPNN gives an
interface effect of +0.0299 [+0.0050, +0.0567] and ESM-IF1 +0.0290 [−0.0025,
+0.0626] — point estimates 0.0008 apart, with the same global null and the same
flat non-interface stratum, but an ESM-IF1 interval that includes zero. A
capped-neighbour message-passing network and a GVP-transformer with global
attention, trained on different data, agree on the magnitude; only ProteinMPNN
resolves it. They also do not agree on *which* proteins benefit (per-assay
ρ = +0.39, sign agreement 20/38), so the result is distributional
rather than a per-protein prediction.

Two pre-registered controls establish that this is a property of the assembly
and not of the model's input statistics. Across 33 assays whose biological
assembly is monomeric, Δρ is exactly zero. And when each neighbouring chain is
rigidly rotated to present a non-native face while its residue count,
composition, internal geometry and closest-approach distance to the target are
all held at native values, the benefit disappears (+0.0007
[−0.0033, +0.0046]), giving a paired native-minus-decoy difference of +0.038
[+0.015, +0.062]. This decoy matches the closest approach but supplies only about
half as many foreign residues to the neighbour graph as the native assembly, so the
contrast is confounded with the amount of foreign context; a slot-matched decoy
(§3.15) confirms the dependence on the correct face on SKEMPI (+0.199 [+0.130, +0.269])
and failed its validity criterion on ProteinGym, where the question stays open.

The benefit is not uniform across assemblies. It is largest for assemblies of
three to five subunits, and that stratum replicates across both models
(+0.066 [+0.034, +0.101] and +0.052 [+0.005, +0.088], the second barely excluding
zero and one of about 25 post hoc subgroup intervals). For assemblies of six or
more the two models disagree — ProteinMPNN −0.017 [−0.050, +0.014], ESM-IF1
+0.047 [−0.031, +0.145] — so the size dependence is model-dependent and we draw
no conclusion about large assemblies.

We further show that native sequence recovery, widely used as a proxy for model
quality, does not forecast agreement with experiment: on one assay recovery
improved by 6.8 % while Δρ fell by 0.049.

For engineering applications on large helical assemblies — the case that
motivated this work, tobacco mosaic virus coat protein — the evidence is
inconclusive, and we recommend reporting candidates under multiple structural
representations rather than committing to one.

---

## 1. Introduction

[TO WRITE — framing from the proposal, unchanged per supervisor approval.
Must cite: Dauparas 2022 (ProteinMPNN), Hsu 2022 (ESM-IF1), Shanker 2023
(complex-conditioned inverse folding), Notin 2023 (ProteinGym), Jankauskaite
2019 (SKEMPI 2.0), Levy 2010 (interface classification), Tien 2013 (max ASA),
Weis 2019 (TMV 6SAE/6SAG).]

The specific gap: prior evaluations of complex-conditioned inverse folding used
heterocomplexes. Homo-oligomers, where every neighbouring subunit carries the
identical residue at the homologous position, are unexamined — and they are
common among engineering targets.

## 2. Methods

### 2.1 The invariant that makes the comparison valid

Every context representation derived from one parent assembly shares a
**bit-identical** target chain: same coordinates, same sequence, same residue
order. Context builders reuse the target `Chain` object by reference rather
than rebuilding it (`structure/context.py`), and a sha256 fingerprint over
sequence, coordinates, residue numbers and insertion codes is asserted equal
across representations in the test suite.

This matters because the quantity of interest, Δρ, is a difference between two
scorings of the same residues. Any coordinate perturbation between
representations would appear as signal. For the same reason we do **not** route
structures through a PDB round-trip (which truncates coordinates to three
decimals) and we build model input tensors directly rather than via
`tied_featurize`, whose chain-key handling is incompatible with the symmetry-copy
labels (`A`, `A_2`, …) that biological assemblies require.

### 2.2 Models

ProteinMPNN `v_48_020`, used through `unconditional_probs`, which zeroes the
sequence embedding so scores depend on backbone geometry alone. ESM-IF1
(142 M parameters), whose encoder is coordinate-only by construction. Both
frozen; no fine-tuning. Determinism was verified: repeated ProteinMPNN scoring
of identical input differs by max |Δ| = 0.000e+00.

A separate sequence-visible arm uses ProteinMPNN's `conditional_probs`, which
forces each target position to decode last and therefore returns
p(s_i | s_−i, X) with neighbour sequence revealed. Before use we verified
empirically that a position cannot see its own residue: mutating only position
i changed the distribution at i by 0.000e+00 while changing it elsewhere by
1.116 nats. Both halves of that check matter — the first establishes the
conditional is honest, the second that sequence is genuinely being read.

### 2.3 Structural representations

`subunit` (target alone), `minimal` (target plus chains making ≥1 contact), and
`neighbourhood(k)` (target plus the k nearest contacting chains, ranked by
minimum Cα–Cα distance, not chain identifier). Contact is Cα–Cα within 10 Å, a
backbone proxy adopted deliberately because both models see backbone only.

### 2.4 Interface classification

Per-residue relative accessible surface area computed alone and in complex
(Shrake–Rupley, `vdw_radii="Single"`, 200 points), normalised by Tien et al.
(2013) theoretical maxima, classified per Levy (2010) into interior, surface,
support, core and rim. Interface = support ∪ core ∪ rim. A variant's stratum is
the most interface-like class among its mutated positions, since context can
act on the variant if any of its substitutions touches an interface.

Validation: foreign-residue intrusion into the 48-neighbour graph correlates
with buried rASA at r = +0.716, and rises monotonically across categories
(interior 6.20 < surface 8.97 < support 12.39 < core 19.64 < rim 22.45 foreign
neighbours). The geometric and the solvent-accessibility definitions of
"interface" agree.

### 2.5 Assay mapping and curation

Each assay's target sequence is aligned to the structure chain (BLOSUM62,
gap −10/−1, no terminal penalty) and every variant's wild-type identity is
asserted against the structure. Mismatches raise rather than warn.

This assertion caught a substantial curation error. Eleven of 49 initially
assigned homomer assays are Tsuboyama et al. (2023) **isolated-domain**
constructs of 37–72 residues mapped onto full-length oligomers; coverage ratios
exposed them (UBR5_HUMAN 48.3×). The experimental construct determines the
valid representation:

> A context representation is valid only if the assembly it depicts existed in
> the experiment.

Filters: isolated-domain series routed to controls, coverage > 1.5 rejected
(structure dwarfs construct), coverage < 0.70 rejected. The curated primary
homomer set is **28 assays** — independently reproducing the count reported in
our proposal's preliminary analysis, now with per-row provenance. Assays are
additionally excluded at scoring time for alignment identity < 0.90 or < 50 %
of variants mappable; exclusions are recorded with reasons, never silent.

### 2.6 Statistics

Spearman ρ between predicted log-likelihood and measured effect. Δρ = ρ_context
− ρ_subunit, paired within assay on shared resampled indices. Confidence
intervals from a **cluster bootstrap resampling proteins, not assays** (keyed
on UniProt accession), because several assays share a protein. We report no
p-values against a no-effect null; the interval is the inference.

The stratified endpoint was specified before data were scored, together with a
simulation test — committed and passing — in which a genuine interface effect
present in 10 % of positions vanishes globally and reappears within the
stratum. That test is the reason a global null was not read as an absent
effect.

## 3. Results

### 3.1 Assembly context does not help on average

40 assays, 33 clusters, ProteinMPNN at each assay's largest available
neighbourhood:

| | mean Δρ | 95 % CI |
|---|---|---|
| global | +0.0049 | [−0.0021, +0.0128] |

22 assays improved, 15 worsened, 3 unchanged. Against baseline ρ of 0.2–0.5 the
effect is nil.

### 3.2 The null is dilution; the effect is at interfaces

| stratum | mean Δρ | 95 % CI |
|---------|---------|---------|
| interface | **+0.0299** | **[+0.0050, +0.0567]** |
| non-interface | −0.0012 | [−0.0034, +0.0011] |
| **paired, interface − non-interface** | **+0.0341** | **[+0.0065, +0.0639]** |

The paired row is the primary endpoint. Being computed within assay, it is
immune to any assay-level confound — protein, endpoint, variant count and
dynamic range are held fixed by construction. The flat non-interface stratum is
the control: context does nothing where it should do nothing, so the pipeline
is not manufacturing effects.

### 3.2b Two pre-registered controls: the effect is assembly-specific

Both were frozen with falsification criteria before being run
(`notes/preregistration.md`).

**Monomer negative control.** 33 assays whose biological assembly is a
monomer. Every one reports no contacting neighbour and Δρ = 0.00000; zero
assays exceed the 1e-9 threshold. The pipeline does not construct context
where no assembly exists, which is the control that could have invalidated
every Δρ reported here.

**Decoy neighbour control.** The strongest alternative explanation for §3.2 is
that a capped-neighbour-graph model responds to the mere presence of foreign
backbone near the target — making the result a fact about input statistics
rather than about assembly. Each neighbour chain was therefore rigidly rotated
about the target centroid to present a non-native face, then translated
radially until its closest heavy-atom approach matched the native value
(native 3.2 Å, decoy 3.3 Å). Residue count, composition, internal geometry and
contact distance are all preserved; only the face differs.

| scoring | interface Δρ | 95 % CI |
|---------|--------------|---------|
| native neighbours | **+0.0386** | [+0.0154, +0.0628] |
| matched decoy | **+0.0007** | [−0.0033, +0.0046] |
| **native − decoy**, paired | **+0.0379** | **[+0.0146, +0.0621]** |

36 assays, 31 clusters; native exceeds decoy in 26 of 36. The benefit is not
reduced but **eliminated** — +0.0007 with an interval of width 0.008.

A first version of this control used the rotated neighbour without distance
matching and left atoms overlapping (closest approach 0.9 Å). It gave the same
verdict, but could not separate "wrong interface" from "sterically impossible".
The matched version removes that confound and agrees, so the stronger reading
is the correct one: **the effect requires the correct interface.**

*Caveat added after review (§3.15, `notes/adversarial_review.md` H7).* The matched
decoy restores only the closest approach. An audit finds it places 4.60 foreign residues
in a target residue's 48-neighbour graph against 8.66 for the native assembly, so
"native − decoy" is confounded with the amount of foreign context, and the sentence
above is supported on SKEMPI by the slot-matched re-test registered in
`notes/slot_matched_decoy_plan.md` (valid decoy, native − decoy +0.1990 [+0.1299,
+0.2688]) and is not tested on ProteinGym, where that re-test's validity criterion
failed (§3.15).

Two independent negative controls now agree closely — non-interface residues
at −0.0012 [−0.0034, +0.0011] and the matched decoy at +0.0007
[−0.0033, +0.0046]. The positive result sits between two negatives that behave
exactly as they should.

A third control, testing whether the effect appears on isolated-domain
constructs whose assembly was absent from the experiment, proved **untestable**:
of 61 such assays, exactly one has its own structure in an oligomeric
assembly, because domains selected for independent folding resolve as monomers.
It is reported as withdrawn, not as passed.

### 3.2c A second architecture agrees on the magnitude but not on significance

> §3.12: on the binding arm, where the effect is six times larger, ProteinMPNN and
> ESM-IF1 resolve it under any clustering and MIF only with complexes treated as
> independent. The failure recorded below is underpowering, not disagreement.

ESM-IF1, all 40 assays, 33 clusters:

| stratum | ESM-IF1 | 95 % CI | |
|---------|---------|---------|---|
| global | +0.0114 | [−0.0089, +0.0397] | not resolved |
| interface | +0.0290 | [−0.0025, +0.0626] | not resolved |
| non-interface | −0.0015 | [−0.0084, +0.0049] | flat |
| paired | +0.0250 | [−0.0012, +0.0514] | not resolved |

Head-to-head on the identical 40 assays:

| | ProteinMPNN | ESM-IF1 |
|---|---|---|
| interface | **+0.0299 [+0.0050, +0.0567]** | +0.0290 [−0.0025, +0.0626] |
| paired | **+0.0341 [+0.0061, +0.0638]** | +0.0250 [−0.0012, +0.0514] |
| interface better in | 22/34 assays | 16/34 assays |

The two models share no architecture, no training set and no inductive bias
beyond operating on backbone coordinates: ProteinMPNN propagates messages over
a capped 48-neighbour graph, ESM-IF1 applies global attention over a GVP
encoder. **Their interface point estimates differ by 0.0008**, and both show the
same global null and the same flat non-interface stratum.

But ESM-IF1's intervals include zero on every stratum, and its paired endpoint
favours interfaces in only 16 of 34 assays — at chance. ESM-IF1 therefore
*corroborates* the magnitude without independently establishing the effect. Its
intervals are wider than ProteinMPNN's on the global and non-interface rows (about
3×), 1.3× wider at interfaces, and slightly narrower for the paired contrast (0.9×),
so "twice as wide" overstated it. A wider interval would be consistent with its
multi-chain handling being out of distribution: it was trained on single chains,
and receives complexes as padded concatenations; this is a conjecture.

An earlier draft of this paper reported this comparison on 36 of 40 assays,
where ESM-IF1's interface interval was [+0.0011, +0.0728] and the paired
interval [+0.0003, +0.0559] — both barely excluding zero — and described the
result as replicating across architectures. Completing the final four assays
moved both intervals across zero. That draft also predicted the remaining
assays "would change n by at most four"; they changed the verdict. We report
the completed comparison and withdraw the replication claim.

**The models do not agree per assay.** Interface Δρ correlates between them at
ρ = +0.393, with sign agreement in 20 of 38 assays — close to chance. The
aggregate effect and its localisation to interfaces are reproducible; the
identity of the proteins that benefit is not. No per-protein prediction is
supported by this work.

### 3.3 The benefit does not scale simply with assembly size

Interface Δρ by the number of subunits in the biological assembly:

| subunits | ProteinMPNN | ESM-IF1 |
|----------|-------------|---------|
| 2 | +0.0239 [−0.0148, +0.0710] | −0.0029 [−0.0332, +0.0344] |
| **3–5** | **+0.0661** [+0.0341, +0.1006] | **+0.0515** [+0.0049, +0.0875] |
| 6+ | −0.0165 [−0.0507, +0.0142] | +0.0474 [−0.0314, +0.1448] |

*The ESM-IF1 column is recomputed on the completed 40-assay arm. The figures
first entered here were computed when that arm held 36 assays and were not
revised when it finished; the four assays that completed it also moved these
strata. Correcting them is the same lesson as §3.2c, where treating a partial
arm as final cost a replication claim.*

The mid-size stratum is resolved in both models, at +0.0661 and +0.0515. On the
completed arm the two estimates sit 0.0146 apart rather than the 0.0034 of the
partial arm, so we describe this as **both models resolving a mid-size effect**
rather than as a close quantitative match.

**The large-assembly stratum does not replicate**: the point estimates have
opposite signs, and although ESM-IF1's interval is wide (7 clusters) and spans
zero, nothing here supports a general claim about assemblies of six or more
subunits. We therefore report the size dependence as model-dependent and
decline to interpret the 6+ stratum.

This is a correction to our own prior expectation. A capacity argument predicts
monotone decline with assembly size for ProteinMPNN specifically: it builds
each residue's representation from 48 nearest neighbours, so residues from
other chains **evict** intra-chain neighbours and context is zero-sum — on TMV,
~17 of 48 slots (35 %) are foreign at full shell. That mechanism is a property
of a capped neighbour graph and makes no prediction for ESM-IF1's global
attention, which is consistent with the two models diverging precisely in the
stratum where displacement should matter most. But a mechanism that explains a
non-replication after the fact is a hypothesis, not a result, and we do not
claim the 6+ finding.

Supporting evidence under native sequence recovery, reported separately for the
reason given in §3.5: across 47 single-neighbour additions in eight large
assemblies, ProteinMPNN's gain correlates with the added chain's contact
density at ρ = +0.624, p = 2.8 × 10⁻⁶, while ESM-IF1 gives ρ = +0.109,
p = 0.47. The contact-density relationship is ProteinMPNN-specific.

### 3.4 Endpoint dependence

| endpoint | n | clusters | interface Δρ | 95 % CI |
|----------|---|----------|--------------|---------|
| Activity | 15 | 14 | **+0.0482** | **[+0.0219, +0.0765]** |
| OrganismalFitness | 14 | 13 | +0.0143 | [−0.0144, +0.0418] |
| Expression | 5 | 5 | +0.0304 | [−0.0882, +0.1570] |
| Binding | 3 | 3 | +0.0095 | [−0.0800, +0.1087] |

Sign can flip with the structure held fixed. `OXDA_RHOTO`, same protein, same
structure, same residues: Activity +0.0407, Expression −0.1227. `RPC1_LAMBD`,
both assays labelled Activity but differing in repressor expression level:
+0.1659 versus −0.0644. Nothing structural can explain a sign change when the
structure does not change.

### 3.5 Native sequence recovery does not forecast agreement

On `AMIE_PSEAE_Wrenbeck_2017` (6170 of 6227 variants mapped, 99.4 % identity),
recovery rose 6.76 % with assembly context while Δρ fell monotonically:
−0.034, −0.047, −0.049 at k = 1, 2, 4, every interval excluding zero.

Recovery measures agreement with the wild type; a DMS assay measures a
phenotype. On this system they are anticorrelated. All recovery-based results
here (§3.3 supporting evidence, §3.6) are therefore reported as statements
about recovery and must not be read as agreement results.

### 3.6 The two models diverge, and the mechanism is ProteinMPNN's

Same eight systems, same contexts, same code path, under native recovery:

| | ProteinMPNN | ESM-IF1 |
|---|---|---|
| peak at k = 0 (subunit best) | 0/8 | 4/8 |
| max decline from peak | 1.31 % | **13.04 %** |
| contexts below subunit baseline | 2 | **33** |
| contact density vs gain | ρ = +0.624, p = 2.8e−6 | ρ = +0.109, p = 0.47 |

The contact-density relationship is **ProteinMPNN-specific**. Architecturally
consistent: ProteinMPNN's capped local graph makes context zero-sum, whereas
ESM-IF1 applies global attention over its GVP graph and has no slot budget to
compete for — so the capacity account makes no prediction there, and none is
observed.

ESM-IF1 instead degrades. On `5kua`, a 26-subunit pilin filament and the
closest available analogue to TMV, every context scores below the isolated
subunit, to −13.0 %, where ProteinMPNN gains +5.6 %. ESM-IF1 was trained on
single chains and multichain input is supplied as concatenated coordinates with
padding it never saw in training. The complex generalisation reported for it
does not appear to extend to large homomeric assemblies.

### 3.7 Homomers versus heteromers: not shown

| set | n | clusters | interface Δρ | 95 % CI |
|-----|---|----------|--------------|---------|
| homomer | 25 | 22 | +0.0233 | [−0.0017, +0.0533] |
| heteromer | 13 | 10 | +0.0424 | [−0.0089, +0.0968] |

Intervals overlap heavily and the heteromer estimate is if anything larger.
There is **no evidence** homomers behave differently. With 10 heteromer
clusters this comparison is underpowered, so this is "not shown", not "shown
absent".

### 3.8 Homo-oligomers leak neighbour sequence, and in-register stacks leak catastrophically

Every result above uses `unconditional_probs`, which zeroes the sequence
embedding. The *sequence-visible* mode practitioners often prefer is suspect by
symmetry in a homo-oligomer: the neighbouring subunit carries the identical
residue at the homologous position, so neighbour sequence is an answer key.

We isolate the copying by permuting each neighbour's sequence while leaving
every atom in place. Composition and geometry are preserved; only the
correspondence between positions is destroyed. The guard in S2.2 passed
two-sided before any measurement: changing the residue at position *i* moved
the distribution at *i* by 0.000e+00 and moved it elsewhere by 0.795 nats.

Across 12 homomers and 12 heteromers (k = 1):

```
homomer    median leak  +0.0783   IQR [+0.048, +0.100]
heteromer  median leak  +0.0269   IQR [+0.012, +0.035]
Mann-Whitney one-sided p = 0.0031; homomer > heteromer in 120/144 pairs
```

Two homomers behave qualitatively differently. `8cg3` and `9euu` reach 0.989
and 0.984 recovery with neighbour sequence visible - near-perfect - collapsing
to 0.169 and 0.205 when it is permuted, *below* their unconditional baselines.
In both, every target position has a foreign neighbour and roughly 24 of 48
neighbour slots are foreign: the signature of an in-register stacked assembly,
where the homologous residue of the adjacent subunit is a nearest neighbour.
For such assemblies, conditional "recovery" is almost entirely transcription.

**The effect is not driven by those two, and not by interface size.** Homomers
and heteromers were drawn from different curated sets, so we checked whether
they differ in the exposure that creates the opportunity to copy: fraction of
positions with a foreign neighbour 0.566 vs 0.500 (p = 0.644), mean foreign
slot depth 10.5 vs 8.8 (p = 0.312), chain length 206 vs 129 (p = 0.175). They
are matched. Controlling exposure regardless, every variant resolves: partial
Spearman +0.488 (p = 0.016); exposure-stratified permutation p = 0.0083; both
outliers removed p = 0.0096; outliers removed *and* exposure controlled +0.478
(p = 0.024); permutation on the median difference p = 0.0090.

The leak also shows a dose-response in the variable the mechanism names:
against fraction of positions touched rho = +0.443 (p = 0.030), against foreign
slot depth rho = +0.477 (p = 0.018), and rho = +0.718 (p = 0.009) within
homomers alone - while chain length is irrelevant (rho = +0.003). More
opportunity to copy means more copying; an artifact of set composition would
not behave this way.

Heteromers leak too (+0.027 median), and that residual is legitimate: a
partner's sequence genuinely informs interface residues. The homomer excess on
top of it is the symmetry.

Prior evaluations of complex-conditioned inverse folding used heterocomplexes
(Hsu et al.; Shanker et al.), where no such correspondence exists.
**Recommendation: score homo-oligomers with `unconditional_probs`**, which
makes the leak impossible by construction. Every delta-rho in this paper does,
so the main benchmark cannot be affected by it.

**A symmetry-aware masking control** (`notes/leak_symmetry_plan.md`, `scripts/leak_symmetry.py`,
`results/leak_symmetry_analysis.json`). If the leak is the model copying the
symmetry-equivalent neighbour residue, then masking only that residue, while leaving the
rest of the neighbour sequence visible, should remove it, and masking five random visible
non-equivalent residues should not. All 290 cached assemblies were classified by
geometry with no model (254 were screened out: 114 single-chain, 111 not a symmetry copy,
26 over 260 residues, 3 with too few close positions); 23 of the remaining 35 were
scored in the time budget (12 not reached, listed in the results file), and a parity
check confirmed the per-position re-implementation matches the original scorer with
nothing masked (maximum difference 3.7e-07). For the three in-register stacks (8kf4,
9euu, 8cg3), the only ones available without fetching more structures, recovery
fell from 0.98–1.00 to 0.06, 0.07 and 0.20 when the equivalent residue was masked, and
by only 0.05 under the random mask: drop 0.88 against 0.05, difference 0.83 (bootstrap
[0.73, 0.88], which with three systems describes the spread of three points and is not
inference). The prediction held for these three. A distance-matched control was then frozen and run
(`notes/leak_symmetry_near_plan.md`, `results/leak_symmetry_near.json`): masking the
single nearest non-equivalent residue leaves recovery at 1.00, 0.95 and 0.96 (residual
fractions +1.00, +0.95, +0.94) while masking the symmetry copy gives 0.06, 0.07 and 0.20,
so the collapse is specific to the symmetry copy and is not an artifact of placing the
unknown token on any close neighbour. One caution remains: these are the same
systems already known to be extreme leakers. And the symmetry-masked
recovery is **below** the structure-only level (0.29–0.38 unconditional): not merely
removing the leak but pushing against the true residue, which is unexplained here (the
unknown token is never the argmax). In the adjacent-register class the direction
agrees but the interval on the difference includes zero, and in the 17 scored
non-register systems the symmetry mask is not specific (+0.015 [−0.016, +0.049]). The
control is not yet a symmetry-aware evaluation protocol for inverse-folding models; it
is a consistent result on three systems.

### 3.9 A coordinate-only red flag for leak risk

The extreme systems in §3.8 raise an operational question: can an assembly at
risk of near-total copying be identified *before* paying for conditional
scoring? Partly. For each target position we find the nearest foreign CA and ask
whether it is the homologous position of a symmetry copy - sequence-index offset
0 or ±1. Call that fraction `in_register`.

A coordinate-only screen of 98 assemblies (no inference) found `in_register`
> 0.5 in 6.1 % and > 0.8 in 4.1 %, with a median of 0.042: the regime is rare.
Four screened systems had no measured leak, and were committed as a prospective
test (prediction 7, frozen before measurement) with two clauses - that all four
would exceed the largest low-register leak (+0.118), and that offset-0 systems
would exceed offset-+1 systems.

**Both clauses were falsified.**

| pdb | in_register | offset | cond. recovery | leak |
|-----|-------------|--------|----------------|------|
| 8kf4 | 1.000 | 0 | **1.000** | **+0.853** |
| 5app | 0.877 | +1 | 0.283 | +0.106 |
| 3a5t | 0.786 | +1 | 0.645 | +0.355 |
| 6x8o | 0.619 | 0 | 0.385 | +0.212 |

`5app` fell 0.012 below the threshold, so the first clause fails on one of four.
`3a5t` (offset +1) exceeded `6x8o` (offset 0), so the second fails outright: the
model exploits a neighbour sequence that is locally rather than exactly aligned,
which follows from its seeing the whole neighbour chain rather than one residue.

What survives is narrower and still useful. `8kf4` returned **perfect sequence
recovery - 1.000 at every position** - collapsing to 0.147 when the neighbour's
sequence is permuted; with `8cg3` and `9euu` the top of the range is now 3 for 3
(recovery 0.98-1.00, leak +0.78 to +0.85). Across all 28 measured systems,
leak correlates with `in_register` at ρ = +0.783 (p < 0.0001), while offset
concentration remains unrelated (ρ = +0.251, p = 0.20).

**`in_register` is therefore a red flag, not a quantitative predictor.** Near
1.0, conditional scoring is transcription and its numbers should be discarded.
Between 0.6 and 0.9 the leak spans +0.106 to +0.355 with no usable ordering, and
offset sign does not explain the spread. We do not redefine the diagnostic on
offset-0 fraction, an amendment the pre-registration contemplated, because the
second clause's failure is evidence against it.

TMV sits at offset +1 with `in_register` = 0.119 and leaks +0.078; the pilin
filament `5kua` is at offset −24. Near-total copying is not a property of
helical polymers but of the top of this range, and neither sits there.

### 3.10 The effect replicates on binding affinity, six times larger

Every result above uses ProteinGym fitness assays. The objection that the
interface effect is an artifact of that curation, of fitness as an endpoint, or
of author-assigned assemblies cannot be answered from within it. SKEMPI 2.0
answers it directly: a different data source, a different endpoint (binding
ΔΔG from measured dissociation constants), different proteins, and a different
experimental technique. Predictions 8a-8c were frozen before the scoring code
existed.

4956 single mutations with usable Kd pairs; 45 complexes carrying at least 20,
each its own bootstrap cluster. Positions are stratified by SKEMPI's own Levy
labels (COR/SUP/RIM against SUR/INT), independent of our classifier. ρ is taken
against −ΔΔG so that positive means correct ranking.

| stratum | Δρ | 95 % CI | |
|---------|-----|--------|---|
| global | +0.1744 | [+0.1148, +0.2364] | resolved |
| **interface** | **+0.1834** | **[+0.1151, +0.2527]** | resolved |
| non-interface | +0.0347 | [+0.0117, +0.0622] | resolved |
| paired, within complex | +0.0740 | [+0.0040, +0.1478] | resolved, 10/16 |

**The interface effect is 6.1× its size in the fitness arm** (+0.1834 against
+0.0299), and prediction 8b - frozen at > +0.10 - is met with its lower bound to
spare. The reasoning behind that bet was that binding affinity is a property of
the complex and cannot be read from a monomer at all, whereas organismal fitness
is dominated by folding stability, which the monomer already carries. Where the
measured quantity *is* the interaction, assembly context stops being a
refinement and becomes most of the signal.

**Prediction 8c was falsified.** We predicted the non-interface stratum would be
flat here as it is in the fitness arm; it is not (+0.0347, CI excluding zero).
Partner context measurably helps at non-interface positions when the endpoint is
binding. Two readings are available and neither is tested here: SKEMPI's SUR/INT
labels may sit closer to the interface than ProteinGym's non-interface positions,
since every SKEMPI structure is a binding complex; or binding ΔΔG at peripheral
sites may carry genuine partner dependence through stability or allostery.
Distinguishing them requires a distance-to-interface analysis this arm does not
contain.

**The failure resolves into a labelling difference.** Measuring each mutation's
minimum heavy-atom distance to the partner and re-binning the non-interface
stratum gives +0.0839 [−0.0663, +0.3180] at 0-8 A (n = 3, unresolved),
**+0.0669 [+0.0158, +0.1281] at 8-12 A (resolved)**, then −0.0106 at 12-20 A and
−0.0014 beyond 20 A - flat, and equal to the ProteinGym non-interface result
(−0.0012) reproduced on a binding endpoint. The whole signal sits within 12 A of
the partner. Levy's classification is computed from relative solvent
accessibility rather than distance, so a residue can be labelled SUR while
sitting 9 A from the partner, inside the model's receptive field; SKEMPI's median
non-interface mutation is 11.8 A away. The benefit also vanishes between 12 and
20 A, about the reach of a 48-neighbour graph: **the effect stops where the model
stops looking**, which a mechanism predicts and a confound does not. Bands hold
only 3-10 complexes each, so this is a clear direction rather than a calibrated
decay curve.

The claim is therefore that context acts where context is physically present and
nowhere else, with the boundary on a binding endpoint falling at a larger radius
than the rASA label implies. 8c stands as falsified in its frozen wording. The
within-complex paired contrast still resolves (+0.0740, interface better in 10 of
16), so position-specificity survives; exclusivity does not. The non-interface
stratum is also thin (17 complexes, median 18 mutations), which limits how much
weight its falsification can bear in either direction.

Scoring used `unconditional_probs` throughout, so the sequence leak of §3.8
cannot enter this arm. One complex (`3mzg`) returned Δρ of exactly zero; it has
a contacting partner chain, so this is a real null rather than a no-contact
artifact, and it is retained.

### 3.11 The effect does not depend on the checkpoint

Every ProteinMPNN result above uses the `v_48_020` weights. Re-running the whole
SKEMPI arm under three further checkpoints - two differing in training noise
(0.02 A and 0.30 A backbone perturbation) and one trained with membrane proteins
excluded - separates properties of the structures from properties of a
particular weight set.

| checkpoint | interface Δρ | 95 % CI | non-interface |
|---|---|---|---|
| v_48_002 (0.02 A) | +0.2034 | [+0.1319, +0.2757] | +0.0041 flat |
| v_48_020 (default) | +0.1834 | [+0.1151, +0.2527] | +0.0347 resolved |
| v_48_030 (0.30 A) | +0.1729 | [+0.1003, +0.2441] | −0.0112 flat |
| soluble (0.20 A) | +0.1863 | [+0.1147, +0.2607] | +0.0100 flat |

**The interface effect is checkpoint-independent**: all four resolve, the spread
of means is 0.0305, and every interval overlaps every other. **The non-interface
signal is not**: it resolves under the default checkpoint alone and is flat under
the other three. Prediction 8c (§3.10) stands as falsified, since its criterion
named the default checkpoint, but the falsifying signal is a property of one
weight set rather than of binding data.

**Per-complex disagreement is architectural, not noise.** Across the six
checkpoint pairs, per-complex agreement on interface Δρ ranges ρ = +0.690 to
+0.770 (median +0.743). ProteinMPNN against ESM-IF1 gives ρ = +0.393 (§3.2c).
Every within-architecture pair exceeds the cross-architecture figure and the
within-architecture minimum sits far above it, so training data and noise level
account for only a small part of the disagreement. The paper's caveat that the
result is distributional rather than per-protein is therefore specifically a
statement about architecture.

One relationship emerged that was not predicted in advance: interface Δρ is
monotone in training noise (0.02 A → +0.2034, 0.20 A → +0.1834, 0.30 A →
+0.1729). A checkpoint trained to tolerate larger coordinate perturbation is less
sensitive to the geometric detail assembly context supplies. On three points this
is suggestive only, and it is reported as such - but the direction is what a
geometry-dependent mechanism requires and the reverse of what a
dataset-composition artifact would give.

These are four weight sets of one architecture, sharing the capped 48-neighbour
graph; none of this makes the effect architecture-independent.

### 3.12 Three architectures resolve the effect where power suffices

§3.2c withdrew the cross-architecture claim: on ProteinGym, ESM-IF1's interface
interval was [−0.0025, +0.0626], with zero inside. Whether that was
*disagreement* or *underpowering* is decidable on the binding arm, where the
effect is six times larger. ESM-IF1 was therefore run over the identical 45
SKEMPI complexes.

| stratum | ProteinMPNN (k = 48) | ESM-IF1 (global attn) | MIF (k = 20) |
|---|---|---|---|
| global | +0.1744 [+0.1148, +0.2364] | +0.1237 [+0.0742, +0.1707] | +0.0754 [+0.0147, +0.1401] |
| **interface** | **+0.1834 [+0.1151, +0.2527]** | **+0.1400 [+0.0882, +0.1915]** | **+0.0774 [+0.0067, +0.1519]** |
| non-interface | +0.0347 [+0.0117, +0.0622] | +0.0287 [−0.0128, +0.0722] | +0.0234 [−0.0178, +0.0686] |

**All three interface intervals exclude zero**, on 44 clusters each. MIF is a
third design: a GNN over a k = 20 graph of Cβ distances, dihedrals and angles,
3.44M parameters, sharing no training set with either other model and carrying
no chain encoding at all — its inter-chain edges are indistinguishable from
intra-chain ones. Its non-interface stratum is flat, which with ESM-IF1 and
three of four checkpoints makes the signal that falsified 8c **one
configuration in six**.

The three point estimates order by neighbour budget: +0.0774 at k = 20, +0.1400
at k = 30, +0.1834 at k = 48. That is the direction §3.4's capacity argument
predicts, since a smaller budget means foreign residues evict more of a
residue's own chain. We report it as *consistent with* the mechanism and not as
evidence for it: budget is confounded with training data, encoder design and
chain handling, three points cannot separate them, and testing k properly
requires varying it within one architecture, which §3.15 does.

Per-complex agreement remains low on the third model — ρ = +0.362 to +0.413
across the three pairs, against +0.690 to +0.770 within one architecture
(§3.11). Three architectures now agree on the distribution and disagree on
which protein. The point
estimates differ by 0.0435 — wider than the 0.0008 agreement on ProteinGym, but
both clearly positive with heavily overlapping intervals.

The explanation is power, and it is measurable rather than assumed. ESM-IF1's
interface interval is *wider* on SKEMPI than on ProteinGym (0.105 against
0.065), so the model did not become better behaved; the effect is five times
larger, and the ratio of effect to interval width rises from 0.45 to 1.36. A
positive estimate with zero inside, on an effect a model cannot resolve, is what
underpowering looks like.

**The claim is therefore that the interface effect replicates across two
unrelated architectures where statistical power suffices** — a capped-neighbour
message-passing network and a GVP-transformer with global attention, sharing no
training set. ProteinGym's own cross-architecture result is *not* restored:
§3.2c stands as written, and the replication is demonstrated on the binding arm
rather than recovered on the fitness arm.

Two consequences follow. First, the non-interface signal that falsified
prediction 8c is now one model configuration in five — ESM-IF1 is flat here, as
are three of the four ProteinMPNN checkpoints (§3.11). Second, per-complex
disagreement is confirmed architectural rather than a power artifact: interface
Δρ correlates between architectures at ρ = +0.362 on SKEMPI against +0.393 on
ProteinGym, essentially unchanged despite a five-fold larger effect and both
arms resolving, while within-architecture checkpoint agreement is +0.690 to
+0.770. The models agree on the distribution and not on which protein, whatever
the effect size.

### 4.1 What this means for practice

Assembly context is not a free improvement. It helps interface residues
modestly, does nothing elsewhere, and in assemblies of six or more subunits the
best available estimate is a small harm. A practitioner adding neighbouring
chains to improve a variant ranking should expect no global gain.

### 4.2 Implications for TMV biotemplating

TMV coat protein is a 40-subunit helical polymer, which places it in the one
stratum where the two models disagree (§3.3). ProteinMPNN gives no benefit
there; ESM-IF1 gives a positive but unresolved estimate. **The evidence does
not settle whether assembly-context scoring helps for TMV**, and an earlier
draft of this work overstated it as a clear negative on ProteinMPNN alone.

The defensible procedure is therefore to score TMV candidates under **multiple
representations** — isolated subunit, minimal complex, assembly neighbourhood
— and treat disagreement between them as a flag for experimental attention
rather than as noise to be resolved by picking one. Where the representations
agree, confidence is higher; where they disagree, the benchmark gives no
grounds for preferring either.

§3.14 runs this procedure on `6sae`: 42–47 % of positions change their preferred
residue across representations, concentrated at the 63 % of the chain that is
interface, and 35 of them are flagged by both architectures and could ligate
palladium. That is a list of positions for experimental attention, not a
prediction of which variants work.

What the study does supply for TMV is narrower but sound: context changes
predictions only at interfaces (§3.2), and TMV's coat protein is 48–63 %
interface by rASA against 15–25 % typical, so representation choice affects an
unusually large fraction of its residues. Whichever way it is resolved, it is
not a detail for this system.

### 4.3 Limitations

- **The SKEMPI structures were in ProteinMPNN's training set.** Matching the 45
  scored complexes by PDB entry against the released ProteinMPNN training list
  (`notes/training_overlap_result.md`), 43 of 45 entries are present (1mi5 and 3mzg are
  not). Training used sequence given structure, not affinity, so this is not label
  leakage, but the model may have partly memorised these backbones and sequences; a
  held-out estimate cannot be made from two complexes. Sequence-cluster-level
  overlap was not computed, and the file's identity with the list used for the
  `v_48_020` weights is not verified.
- **Subgroup analyses are post hoc.** The interface contrast was
  pre-registered; size, endpoint and homomer/heteromer were examined after
  seeing the global null. Roughly ten such tests were run, so one false
  positive is expected at 95 %. The size reversal (§3.3) was additionally
  predicted from architecture before measurement, but **failed to replicate in
  the second model**, which is the outcome such a prediction is for. §3.3 and
  §3.4 still require a confirmatory run on assays outside this pool.
- **Aggregate, not per-protein.** The two models agree on the size and
  localisation of the effect but correlate at only ρ = +0.39 per assay
  (§3.2c). Nothing here predicts whether context will help a particular
  protein.
- **Architecture coverage is three models**, all resolving the effect on the
  binding arm (§3.12); on the fitness arm ESM-IF1 is underpowered and MIF was
  not run, since adding it after seeing that arm's result would be a second
  look. All three read backbone coordinates, so none tests whether a
  sequence-only or structure-token model behaves differently.
- Additive multi-mutant approximation, applied identically across contexts.
- **Assembly assignment.** ProtCAD is unreachable. Provenance in the mmCIF shows 42 of 78
  structures corroborated by PISA and 31 author-only (§3.16); the effect holds in the
  corroborated subset, but 31 structures remain unverified by any independent method.
- **The neighbour-budget result does not isolate displacement** (§3.15): the sweep
  is confirmed on both datasets, but truncating the graph removes all neighbour information, and k below
  the trained value is off-distribution. The §3.2 decoy does not hold the
  amount of foreign context fixed (53 % of native foreign slots), so it neither bounds
  an eviction cost nor cleanly isolates face specificity. The slot-matched re-test
  supports face specificity on SKEMPI only (86 % of native slots; 73 % on ProteinGym,
  below the registered 80 % criterion), leaves a negative, unresolved eviction estimate
  there (−0.016, up to about 0.033 not excluded), and says nothing on the fitness arm.
- **The TMV application is one structure** (§3.14). Its positions are spatially
  correlated, the candidate flags have no experimental or literature support, and the
  the one literature check run contains no disruptive mutants and was falsified
  (§3.14).
- **The zero-shot score is not a competitive predictor** (§3.17). Assembly context lifts it
  from indistinguishable-from-zero to ρ ≈ +0.21, but it stays significantly below FoldX,
  FlexddG and GearBind. The comparison is descriptive, uses 27 of 60 candidate complexes,
  and the baselines' out-of-fold status is undocumented.
- Spearman against fitness conflates stability and function.
- Three assays excluded on mapping quality, including α-synuclein (0.43
  mappable) — costly, as it is one of few large assemblies.
- CPU only, which capped the number of decoding orders averaged in the
  conditional arm.

**Protein-level clustering (added after review).** SKEMPI complexes share proteins
(four ovomucoid-inhibitor series, three MT-SP1 complexes, six TCR–pMHC and so on), so
treating each as its own cluster overstates independence. Re-bootstrapping with
clusters defined by connected protein names (27), by target protein (36) and by
manually assigned coarse families (10; a judgment, `scripts/skempi_protein_clusters.py`,
`results/skempi_protein_clusters.json`): ProteinMPNN interface Δρ stays resolved
(+0.1834 [+0.0989, +0.2704], [+0.1034, +0.2618], [+0.0875, +0.2658]), as does ESM-IF1
(+0.1400 [+0.0919, +0.1856], [+0.0870, +0.1872], [+0.0944, +0.1680]); **MIF does not**
(+0.0774 [−0.0068, +0.1730], [−0.0129, +0.1698], [−0.0134, +0.1585]). The MIF result is
therefore a point estimate consistent with the other two, not an independently resolved
third architecture, and the four ProteinMPNN checkpoints and the soluble-weight
variant all remain resolved but are not independent of the default.

### 3.13 Multiplicity, and why replication rather than correction is the answer

This study reports **84 interval estimates**, of which **50 exclude zero**.
Under a global null at 95 % coverage, about **4.2** would be expected to do so
by chance. **That comparison is not a valid argument and is superseded by the
hierarchy below** (`notes/adversarial_review.md` H5): 17 of the 50 are baseline-predictor
intervals that do not test this paper's hypothesis, 16 re-score the same SKEMPI complexes
under different configurations, and the count of intervals excluding zero is clumped
rather than independent, so 50 against 4.2 is not evidence. It is kept only so the
correction is visible.

**A declared hierarchy with a Holm correction** (declared after the results existed, so
a corrected framing and not a pre-registration; `scripts/holm_hierarchy.py`,
`results/holm_hierarchy.json`). Cluster-level sign-flip permutation tests, Holm-adjusted
over five tests. Tier A: ProteinGym ProteinMPNN paired contrast (29 clusters) raw
p = 0.0104, Holm p = 0.0312, **survives**; SKEMPI ProteinMPNN interface (27
protein-level clusters) raw p = 0.00005, Holm p = 0.00025, **survives**. Tier B:
SKEMPI ESM-IF1 interface raw 0.00005, Holm 0.00025, **survives**; ProteinGym ESM-IF1
paired raw 0.133, Holm 0.209, does not; SKEMPI MIF interface raw 0.104, Holm 0.209, does
not. The ProteinMPNN claims and ESM-IF1 on SKEMPI therefore survive a correction for
five tests; the ProteinGym ESM-IF1 and the MIF results do not. Means of cluster means
differ slightly from the assay-weighted means quoted elsewhere (for example +0.0383
against +0.0341 for the ProteinGym paired contrast). Not corrected for: the unplanned
enlargement of the primary set (§3.7), which a sign-flip test cannot repair.

That argument covers the whole, not each part, and three qualifications follow.

**The estimates are not independent.** Strata are nested within the same
assays and complexes, architectures score the same structures, and checkpoints
differ only in training noise. A Bonferroni-style correction assumes an
independence that does not hold here and would be badly conservative; equally,
the 4.2 figure above is a crude benchmark rather than a calibrated expectation.
We report it because an uncorrected count of 50 significant intervals invites
the question, and the honest answer is a comparison of magnitudes rather than a
correction we cannot justify.

**Specific marginal results remain vulnerable, and are discounted in the
text.** The non-interface stratum that falsified prediction 8c
(+0.0347 [+0.0117, +0.0622]) is one configuration in six once ESM-IF1, MIF and
the four checkpoints are counted (§3.11, §3.12), and the paper does not treat
it as evidence of a non-interface effect. The 8–12 Å distance band
(+0.0669 [+0.0158, +0.1281]) was selected from four bands and is reported as
locating the receptive-field boundary, not as an independent finding. Readers
should treat any single resolved stratum in this paper as weaker than its
interval alone suggests.

**The primary claim is defended by replication, not by arithmetic.** The
interface effect resolves on two datasets and two endpoints for ProteinMPNN,
for ESM-IF1 on SKEMPI, and for four checkpoints of one architecture (which share
weights lineage, so are not independent); MIF resolves it only with complexes
counted as independent. These
are not 48 shots at one hypothesis; they are repeated independent tests of the
same hypothesis, and all but the underpowered ESM-IF1 fitness arm agree in sign
and in rough magnitude. Multiplicity correction answers "could this have arisen
by chance among many tests"; replication answers it better, and is what we rely
on.

**Pre-registration covers predictions 1–5** (`notes/preregistration.md`), whose
multiplicity was accounted for when they were frozen. Predictions 6–8 were
registered later, each before its data was scored, and are *not* part of that
family: 7a and 7b were falsified, 8a and 8b confirmed, 8c falsified. Every
stratum in §3.3, §3.5, §3.6 and §3.10's distance analysis is **exploratory**
and is labelled as such where it appears.

### 3.14 Applying the procedure to TMV coat protein

§4.2 prescribes scoring TMV under several representations and treating
disagreement as a flag. We ran it on `6sae` (40 chains; target chain with six
contacting neighbours; 153 residues), with ProteinMPNN and MIF, in
**unconditional mode only** — TMV is a homomer, and §3.8 shows that letting a
model see neighbour sequence there lets it copy, worth +0.078 on this structure.
Three representations were used: isolated subunit, the target with its single
nearest neighbour, and the full neighbourhood. (`minimal()` as defined here —
every contacting chain — equals the full neighbourhood for TMV, so a pair
context supplies the genuinely intermediate case.)

| | ProteinMPNN | MIF |
|---|---|---|
| interface positions (support/core/rim) | 96 of 153 (63 %) | 96 of 153 |
| median rank correlation, subunit vs assembly, interface | +0.824 | +0.738 |
| … non-interface | +0.971 | +0.961 |
| positions where the three representations disagree on the best residue | 64 (42 %) | 72 (47 %) |

Interface positions are more perturbed by context than non-interface ones in both
models (one-sided Mann–Whitney p = 1.4×10⁻¹⁶ and 3.1×10⁻¹⁵), and the
per-position sensitivity agrees between the architectures at ρ = +0.685 — far
higher than their per-assay agreement in §3.2c, because the unit here is a
residue within one structure.

**What this does not show.** (i) The interface/non-interface contrast is close to
definitional: the interface is defined by solvent exposure that changes on
assembly, and §3.2 already showed that context moves predictions only there. This
is that finding re-observed on TMV, not a new one. (ii) The 63 % interface
fraction comes from the same rASA classifier as the 48–63 % in §4.2, so it
confirms consistency and not independent agreement. (iii) It is **one protein
and one structure**; the positions are spatially correlated and the p-values
treat them as independent, so they overstate the evidence. (iv) Nothing here says
which representation is *right* for TMV — §3.3 left that open and this does not
close it.

**A chemistry shift, with an honest status.** At interface positions the top
residue moves from charged to hydrophobic more than the reverse (ProteinMPNN 13
against 7; MIF 18 against 4), the direction expected if assembly context tells
the model those positions are buried. No non-interface position moves that way in
either model. Because non-interface positions barely change at all (above), this
last observation is largely a consequence of (i), so we record it as a
consistency check rather than a finding.

**Candidate flags.** 35 positions have disagreeing representations in *both*
architectures and a palladium-ligating residue (Asp, Cys, Thr or Glu) among the
preferred ones (`results/tmv_analysis.json`). The ligand set comes from the Pd
deposition literature (Basnayake Pussepitiyalage et al., *ACS Omega*), which names
those four side chains; an earlier draft used His, Cys, Asp, Glu and Met, which
the source does not support, and the count changed from 32 to 35 when it was
corrected. These are positions where the choice of representation changes the
prediction, which is the flag §4.2 prescribes. They are **not** validated variants:
no measurement supports any of them.

**Literature check, frozen before scoring** (`notes/tmv_literature_plan.md`).
Two supplied papers report TMV coat-protein mutants: a review of TMV engineering
(Lee et al.) and the Pd-deposition paper above. The Caspar-carboxylate substitutions
E50Q, E50R, D77R and E50Q/D77N are reported to rescue or enhance assembly and
restore pH resistance; S3C, T103C and T158K are reported to improve metal
nucleation. **Every reported substitution is assembly-retaining or
assembly-enhancing: the sources contain no disruptive mutant, so this set cannot
validate a predictor of disruption**, and with four testable substitutions a
sign test cannot reach p < 0.05. The prediction, registered first, was that
assembly context makes each stabilising substitution look *more* favourable than the
isolated subunit does (s = log p(mutant) − log p(wild type)), on the reasoning
that only the assembled context contains the partner of the repelling carboxylate
pair.

| substitution | ProteinMPNN: subunit | assembly | diff | MIF: subunit | assembly | diff |
|---|---|---|---|---|---|---|
| E50Q | -0.445 | +0.059 | +0.504 | -0.475 | -1.179 | -0.703 |
| E50R | -0.704 | +1.601 | +2.305 | -0.697 | -0.045 | +0.652 |
| D77R | +1.543 | +1.016 | -0.527 | +1.415 | -0.196 | -1.611 |
| D77N | +0.072 | -0.386 | -0.458 | +0.943 | -0.441 | -1.385 |

The difference is positive for 2 of 4 substitutions in ProteinMPNN and 1 of 4 in
MIF. **The registered prediction is falsified**: three or more of four fail in MIF.
The wild-type residues at positions 50 and 77 matched the structure, so this is not
a numbering artefact. These models' likelihood differences do not reproduce the
published direction for charge-neutralising or charge-reversing substitutions at the
Caspar carboxylate cluster, and the assumed mechanism is not supported by them. A
likelihood difference is also not a stability prediction, which is a further reason
not to read this as evidence about the substitutions themselves. S3C and T103C
(descriptive) give no consistent direction; T158K lies outside the modelled chain,
which ends at residue 153.

### 3.15 Varying the neighbour budget inside one checkpoint

§3.12 found that interface Δρ ordered by neighbour budget across three
architectures, and could not separate budget from everything else that differs
between them. An earlier draft of that section said the question could not be
tested within one architecture because `num_edges` is fixed. **That was wrong**:
in ProteinMPNN k is only the size of the nearest-neighbour cut and no learned
weight depends on it, so one checkpoint (`v_48_020`, unconditional) can be run at
several k. The prediction was frozen before running (`notes/k_sweep_plan.md`):
interface Δρ at k = 16 below k = 48, with the paired interval excluding zero.

| k | interface Δρ (SKEMPI, 44 clusters) |
|---|---|
| 16 | +0.0848 [+0.0085, +0.1599] |
| 24 | +0.1010 [+0.0185, +0.1856] |
| 32 | +0.1497 [+0.0693, +0.2302] |
| 48 | +0.1834 [+0.1151, +0.2527] |

The estimate rises monotonically with k. The paired difference k = 48 minus
k = 16 is +0.0986 [+0.0280, +0.1701], higher at 48 in 28 of 44 complexes, so the
**frozen prediction is confirmed**. The k = 48 row reproduces the headline
estimate to four decimals, which also checks the override.

**Replication on a second dataset.** The same criterion, frozen before running
(`notes/k_sweep_plan.md`), was applied to the 40 ProteinGym assays at k = 16
against the existing k = 48 arm. The interface effect at k = 16 is +0.0035
[−0.0312, +0.0387], indistinguishable from zero, against +0.0299
[+0.0050, +0.0567] at k = 48; the paired difference is **+0.0263
[+0.0029, +0.0516]**, higher at 48 in 28 of 38 assays. Power on this arm was
expected to be low and the interval is correspondingly wide, but it excludes
zero, so the prediction holds on both datasets.

Three qualifications. (i) k below 48 is off-distribution: the weights were
trained at 48, so absolute accuracy at small k is not interpreted, only the
difference between contexts at the same k. (ii) **The result does not isolate
displacement.** A smaller k removes neighbour information of every kind, so a
monotone rise is what a plain truncation of context would also produce; telling
eviction of own-chain neighbours apart from simply seeing less requires holding
the amount of context fixed while changing its composition, which this sweep does
not do. (iii) The 24-versus-48 difference also excludes zero, but 32-versus-48
(+0.0337 [−0.0107, +0.0723]) does not, so the data place the benefit of the
last 16 neighbours at somewhere between nothing and a modest amount.

**Withdrawn: what the decoy control says about eviction.** An earlier version of this
section read the matched decoy (§3.2) as holding the amount of context fixed and
concluded that eviction had no detectable cost (about 0.003 in ρ on ProteinGym,
about 0.024 on SKEMPI). That was wrong. The decoy matches one quantity, the closest
heavy-atom approach, and an audit with the control's own context construction
(`scripts/decoy_slot_audit.py`, `results/decoy_slot_audit.json`) finds that it places
4.60 foreign residues in a target residue's 48-neighbour graph on average against
8.66 for the native assembly, and 0.323 of residues see any foreign neighbour against
0.578; the decoy is lower in all 36 assays. Whatever decoy−subunit Δρ measures
(+0.0007 on ProteinGym; −0.0077 [−0.0244, +0.0079] on SKEMPI), it is not the cost of
the native amount of eviction, and "native − decoy" (+0.0379; +0.1911) is confounded
with the amount of foreign context. The SKEMPI numbers are retained in
`results/skempi_decoy_analysis.json` as what they are. A decoy whose contact density
is matched to the native chain's, with a pre-stated validity criterion
(≥ 80 % of native foreign slots), is registered in `notes/slot_matched_decoy_plan.md`
and re-tests both predictions.

*Result of the slot-matched re-test* (`notes/slot_matched_decoy_plan.md`, frozen before
the run). On **ProteinGym** the validity criterion failed (the decoy reaches 0.734 of
native foreign slots, below 0.80), so nothing is concluded there. On **SKEMPI** the
decoy is valid (0.859; 44 complexes). Face specificity **held**: native − decoy
interface Δρ is +0.1990 [+0.1299, +0.2688], and +0.1990 [+0.1123, +0.2900] under
protein-level clusters. The eviction prediction was **not supported**: decoy − subunit
is −0.0156 [−0.0328, +0.0025] ([−0.0343, +0.0031] under protein-level clusters). The
interval includes zero, but the estimate is negative and a cost of up to about 0.033
(18 % of the native +0.1834) is not excluded, so this is not evidence of no eviction
cost. The decoy still carries 86 % of native foreign slots, so a residual part of the
native − decoy difference remains confounded with amount. On SKEMPI, then, the
benefit depends on the correct face; on the fitness arm the question is open.

### 3.16 Dependence on how the assembly was assigned

The study uses deposited biological assemblies. ProtCAD, which we had planned to
use as a cross-check, is unreachable (HTTP 521). Each mmCIF records, however, how
every assembly was assigned, and `author_and_software_defined_assembly` means an
independent software prediction (PISA) agrees with the authors. Of the 78
analysed structures, **42 are corroborated in this sense, 31 are author-defined
only and 5 software-defined only**.

| interface Δρ, ProteinMPNN | corroborated | other |
|---|---|---|
| ProteinGym | +0.0526 [+0.0246, +0.0859], 17 clusters | +0.0018 [−0.0324, +0.0420], 15 clusters |
| SKEMPI | +0.2228 [+0.1222, +0.3251], 24 clusters | +0.1362 [+0.0508, +0.2280], 20 clusters |

On both datasets the corroborated subset gives the larger estimate, and on
ProteinGym the remainder is indistinguishable from zero. The effect is therefore
**not carried by assemblies that nobody checked**. The intervals overlap, so the
difference between subsets is not itself established, the split is exploratory,
and it may be confounded: corroborated assemblies could simply be better-behaved
oligomers. It is consistent with mis-assigned assemblies attenuating the headline
numbers, and it does not show that. It also means 31 author-only structures
remain unverified by any independent method available to us.

### 3.17 How the zero-shot score compares with binding-specific predictors

The group's compiled file `interface_ddg_v1.csv` is SKEMPI 2.0 again — the same
dataset as §3.10, not an independent one — but it ships four baseline predictions
for every mutation: FoldX, FlexddG, an ESM ensemble and GearBind. Scoring the CSV's
own rows directly puts every method on identical mutations and identical labels. A
first attempt that joined this file to my cached SKEMPI features was abandoned: only
25 % of rows matched, the ΔΔG values differed between the files (median gap
0.007 kcal/mol, maximum 2.9), and the file's `pdb_position` is not author numbering
for many complexes. The wild-type assertion refused to score the misnumbered sites;
for 11 of 27 complexes a constant offset was recovered, accepted only
where at least 90 % of the chain's mutations found their wild-type residue (typically
all of them, against none unshifted), and each shift is recorded in the output. This
comparison is **descriptive: no hypothesis was registered for it.**

| per-complex ρ with measured ΔΔG (27 complexes) | all mutations | interface only |
|---|---|---|
| ours, assembly context (ProteinMPNN, zero-shot) | +0.2094 [+0.1298, +0.2876] | +0.2640 [+0.1773, +0.3495] |
| ours, isolated subunit | +0.0294 [-0.0435, +0.1018] | +0.0583 [-0.0269, +0.1451] |
| FoldX | +0.3672 [+0.2908, +0.4437] | +0.3855 [+0.3113, +0.4586] |
| FlexddG | +0.4184 [+0.3500, +0.4870] | +0.4003 [+0.2993, +0.4967] |
| GearBind | +0.3652 [+0.2770, +0.4480] | +0.3210 [+0.2054, +0.4265] |
| ESM ensemble | -0.0013 [-0.1102, +0.1100] | -0.0338 [-0.1514, +0.0864] |

Assembly context lifts the zero-shot score from +0.029, which is
indistinguishable from zero, to +0.209 — a paired gain of
+0.180 that excludes zero — but the score **remains
significantly below FoldX, FlexddG and GearBind** over all mutations (paired
differences -0.158, -0.209 and -0.156, each
excluding zero). Restricted to interface positions the gap to GearBind is -0.057
[-0.209, +0.105], which includes zero; the gaps to FoldX and
FlexddG remain. The ESM-ensemble column sits at zero, but its sign convention is not
documented in the file and it is not read further.

So the contribution is the **size of the context effect, not a competitive
predictor**. Context closes roughly half the distance between an isolated-subunit
inverse-folding score and the physics-based and trained binding predictors, and does
not close it. Three caveats: the baselines' training and out-of-fold status is not
documented (GearBind is a trained model, and a leak between its training data and
these complexes cannot be excluded); 27 of 60 candidate complexes survive
numbering alignment, so the subset is not the §3.10 set; and the CSV is not committed,
being a derived file, so this result is reproducible from `results/skempi_csv_arm.json`
but not from the repository alone.


**Relation to thermodynamic-cycle estimators (descriptive follow-up; plan frozen in
`notes/stab_ddg_comparison_plan.md` before the run).** StaB-ddG and Boltzmann-aligned
inverse folding estimate binding energy as the complex score minus the partner
(subunit) score, with partners scored on the bound backbone; our context-minus-subunit
quantity is the same object. I therefore also scored the cycle estimator
(complex − subunit log-likelihood-ratio, target chain only) on the 44 SKEMPI complexes
of §3.10. At interface positions the mean per-complex ρ with −ΔΔG is +0.249 for the
complex score alone and +0.249 for the cycle score; the paired difference is −0.0005
[−0.0738, +0.0711], so subtracting the subunit term adds nothing here (the frozen
clause could not exclude a gain of +0.02, so the result is inconclusive rather than
falsifying). The cycle score beats the subunit alone (+0.183 [+0.070, +0.295]), as
expected. The unbound-term gain reported for those methods was not reproduced in this
zero-shot setting, which differs from theirs (no fine-tuning, different filtering,
our complex includes all chains). The effect in §3.10 is therefore best described as
the benefit of scoring in the complex, which these methods already exploit, and our
claimed contribution is the controls (§3.2, §3.8, §3.15) and the multi-chain
neighbourhood setting, not the subtraction. The two papers were read through a
summarising fetch, not in full; their numbers should be checked before citation.
### 3.18 A single-mutation landscape of the TMV coat protein, as a hypothesis list

**What this is, stated first.** A computational ranking from a static structure and
two inverse-folding models. No candidate here has experimental support. The one
registered check against the literature (§3.14: E50Q, E50R, D77R, D77N) was
**falsified**, and every mutant in the sources retains or improves assembly, so
nothing in this section has been shown to predict disruption. The candidate rules
were frozen before scoring (`notes/tmv_landscape_plan.md`); the sets are hypothesis
lists.

**Design.** All 153 × 19 = 2,907 substitutions on the 6SAE target chain, ProteinMPNN
and MIF in unconditional mode, under the isolated subunit, the pair (target plus its
nearest neighbour) and the full six-neighbour assembly, plus the §3.2 matched decoy
as a control. The score is the log-likelihood ratio s = log p(mutant) − log p(wild
type); Δ = s(assembly) − s(subunit). The full matrices are in
`results/tmv_landscape/` (`logprobs.npz`, the 2,907-row table, one file per
candidate set, five figures and C-alpha PDB files with candidate counts in the
B-factor column for ChimeraX or PyMOL). Inference was re-run once with the §3.14
scorers because the earlier output kept only per-position summaries.

**Cross-model agreement.** The two architectures agree well on the score in any one
representation and much less on what assembly changes: Spearman ρ between
ProteinMPNN and MIF is +0.822 [+0.771, +0.862] for the subunit score, +0.795
[+0.738, +0.843] for the pair and +0.769 [+0.712, +0.815] for the assembly, but
+0.545 [+0.459, +0.621] for Δ (sign agreement 0.879, 0.871, 0.869 and 0.649;
position-clustered bootstrap, 153 clusters). The assembly-specific signal is the part
on which the models agree least, which is the same pattern as the per-complex
agreement in §3.12.

**Set 1, selective disruption** (s(subunit) > 0 and s(assembly) < 0 in both models):
95 mutations at 27 positions. 0.989 of them are at interface positions against 0.627
of all mutations, which is partly by construction, since only interface positions can
differ between the representations. They are chemically coherent rather than
surprising: 79 of 95 are at `core` positions, the median assembly rASA is 0.110, and
0.516 introduce a charged residue (K, R, D or E) against 0.201 of all substitutions.
The isolated subunit cannot see that the site is buried in the rod, so it tolerates
charge there; the assembled context does not. The decoy control removes little:
93 of the 95 keep Δ − Δ_decoy < 0 in both models. The strongest positions are 10, 21,
93, 67 and 101. **The literature check applies here directly:** D77N is in set 1, and
it is a mutant the sources report as assembly-retaining, so for this rule it is a
false positive; E50Q, E50R and D77R are not in the set.

**Does a no-model rule reproduce set 1?** Registered in
`notes/tmv_heuristic_baseline_plan.md`. A burial-times-hydropathy heuristic (gain in
buried area on assembly times the drop in Kyte–Doolittle hydropathy) shares 31 of its
top 95 with set 1 (0.326), against 3.1 expected by chance (hypergeometric p ≈ 1e-24),
and set 1 sits at a median heuristic percentile of 0.925. The rank correlation between
the heuristic and the model disruption score over all mutations is +0.083
[−0.034, +0.200], weak partly because the heuristic is zero at every non-interface
position. By the frozen rule the models therefore carry information beyond that
heuristic, but burial chemistry accounts for roughly a third of the set.

**Set 2, assembly preservation** (s > 0 in all three representations, both models): 99
mutations at 35 positions, none of them in set 1 (as the definitions require).

**Set 3, palladium functionalisation** (a D/C/T/E substitution, wild type outside
that set, assembly rASA ≥ 0.25, s(assembly) > −1.0 in both models; the threshold was
chosen in advance and not fitted): 37 mutations at 16 positions, 15 of them with
s(assembly) > 0 in both models. Of 88 exposed Pd-residue-introducing substitutions
only 37 pass, and they are Glu (13), Thr (13), Asp (9) and Cys (2), so the
compatibility filter nearly removes cysteine, the strongest Pd-binding residue.
Eleven set-3 mutations are also in set 2. Compatibility here is a model likelihood,
not a measurement of metal binding, folding or yield.

**Robustness to the structure used — a negative result.** Registered in
`notes/tmv_robustness_plan.md`. On a symmetry-equivalent chain of 6SAE the sets are
identical (Jaccard 1.0), which is expected from the symmetry expansion and shows only
that there is no chain-specific bug. On an independent experimental model of the same
protein, 4UDV (same chain, positional identity 1.000), the frozen criterion for
stability (Δ Spearman ≥ 0.90 and set-1 Jaccard ≥ 0.70) is **not met**: Δ agrees at
ρ = 0.790, and set 1 overlaps at Jaccard 0.286 (95 against 139 mutations, 52 shared),
set 2 at 0.194 and set 3 at 0.492. The candidate sets therefore depend on which
structure is used. Post hoc, the continuous scores are steadier (Spearman +0.790,
+0.810 and +0.810 for the three rankings) but the top-N lists still overlap only
53 of 95, 31 of 99 and 6 of 37. The sets are not a stable shortlist; a consensus across
structures (52 mutations for set 1) is the defensible reading, and a prospective
design should pick candidates that persist across experimental models.

**A four-structure consensus** (frozen in `notes/tmv_consensus_plan.md` before the two
added structures were scored; `scripts/tmv_consensus.py`, `results/tmv_consensus/`).
Adding 2TMV and 6RLP (both 1.000 positional identity to the 6SAE chain), a mutation is a
consensus member of a set if it satisfies the rule in at least 3 of 4 structures. Set 1
falls to **49 mutations at 17 positions** (12 in all four structures), set 2 to 49 and
set 3 to 34, against per-structure sizes of 95–139, 99–259 and 37–59. The consensus
set 1 is concentrated: 43 of 49 are at `core` positions, 0.592 introduce a charged
residue (K, R, D or E), and position 67 alone contributes 9 mutations, position 10 seven
and position 93 six. D77N, the assembly-retaining literature mutant that was a set-1
member in 6SAE alone, is not in any consensus set. This reduces dependence on one
structure's coordinates; it does not reduce dependence on the two scoring models, and
nothing in it is experimentally validated.

**Limits.** Two structures, and the sets differ between them (above); mutations at a position are not independent, which is why
every interval clusters by position; the models score a static, symmetry-expanded
rod and know nothing about assembly kinetics, RNA, the disc state or pH; and the
disruption rule is the one the literature check could not support. The sets say where
the two models and the assembled context disagree about a substitution, which is the
flag §4.2 prescribes, and nothing more.

## 5. Data and code

All analysis code, committed with per-result notes recording what each
measurement refuted as well as what it supported, including three instances
where a claim of ours was weakened or withdrawn after measurement.

**Numerical reproducibility.** Scores depend on the CPU thread count at the
10⁻⁷ to 10⁻⁶ level, because floating-point reduction order changes with
it; we verified that 1, 4 and 8 threads give three different values for the same
assay. Every figure in this paper was produced with `OMP_NUM_THREADS=4` and
reproduces exactly there (`scripts/regress_check.py`). Across thread counts the
differences are two to three orders of magnitude below the four decimals reported,
so a value lying on a rounding boundary could differ in its last digit.

---

## Work required before submission

**Done:** monomer negative control (held); decoy neighbour control in plain and
distance-matched forms (held, establishing interface-specificity); isolated-domain
control (withdrawn as untestable, 1 of 61 usable); ESM-IF1 on both arms; a third
architecture (MIF) on the binding arm (§3.12); the neighbour-budget sweep, frozen
and confirmed on two datasets (§3.15); assembly-provenance robustness (§3.16);
the study's own procedure applied to TMV (§3.14); multiplicity accounting
(§3.13); every interval regenerated under one seed, including the size strata;
a regression check against the published numbers, pinned to one thread count; and
traceability of every figure to a committed result file.

**Attempted and not possible with the data available:**

- *Held-out confirmation.* `study_sets.csv` contains 30 curated multimeric assays
  never scored. All 30 fail assay-to-chain mapping (identity 0.118–0.462, or
  mapped fraction near zero) except one with no contacting neighbour; the nearest
  miss fails the identity threshold by 0.002 and was not admitted
  (`notes/heldout_attempt.md`). A confirmatory plan for the endpoint and 6+ size
  predictions is frozen in `notes/confirmatory_plan.md` and runs unchanged if
  suitable assays become available.
- *ProtCAD cross-check.* The service returns HTTP 521. Assembly provenance from
  the structure files is a partial substitute (§3.16): 42 of 78 structures are
  corroborated by an independent prediction and 31 are not.

Remaining:

1. **Extend the leak measurement** (§3.8) beyond 12 systems per group. A symmetry-masking
   control has now been run on 23 systems but includes only three in-register stacks;
   the finding is consistent on those three and the below-chance recovery is unexplained. The
   in-register stacked class has three members (`8cg3`, `9euu`, `8kf4`), all
   reaching 0.98–1.00 conditional recovery; whether that generalises across
   amyloid and helical polymers is the question the TMV application turns on, and
   three systems do not settle it.

2. **Held-out assays** for the endpoint prediction (§3.5) and a powered test of the
   large-assembly stratum (§3.3), as above.

3. **A fourth architecture of a different kind.** Three resolve the effect on the
   binding arm, but all three read backbone coordinates. A structure-token model
   (SaProt, ProstT5) would test whether it survives a different representation of
   the same geometry. MIF has not been run on the fitness arm.

4. **A TMV validation set that includes disruptive mutants.** A 2,907-mutation
   landscape with three candidate sets now exists (§3.18) and `scripts/tmv_validate.py`
   will score a labelled mutant list, but no labelled disruptive mutants are in hand. The two supplied
   papers report only assembly-retaining or enhancing substitutions, so the check in
   §3.14 cannot test the question the group's aim turns on, which is predicting
   mutations that break the rod. The 35 candidate positions have no experimental
   support.

5. **Separating eviction from truncation** (§3.15). Not addressed: the §3.2 decoy
   does not hold eviction fixed (above); a slot-matched decoy is registered and
   running. The remaining gap is a design that holds the amount of context
   fixed while changing its composition, which the neighbour-budget sweep does not
   do.
