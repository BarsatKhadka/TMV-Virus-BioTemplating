# The primary endpoint resolves: context helps at interfaces, nowhere else

40 assays (25 homomer + 15 heteromer), 33 clusters, ProteinMPNN. The heteromer
set was added because the homomer-only run was underpowered by the study's own
power estimate (~36 clusters needed, 22 available) -- not because the result
was unwelcome. The power calculation was made and recorded *before* this run.

## Result

| stratum | mean Δρ | 95 % CI | resolved |
|---------|---------|---------|----------|
| global | +0.0049 | [−0.0021, +0.0128] | no |
| **interface** | **+0.0299** | **[+0.0048, +0.0567]** | **yes** |
| non-interface | −0.0012 | [−0.0034, +0.0011] | no |
| **paired, interface − non-interface** | **+0.0341** | **[+0.0065, +0.0639]** | **yes** |

The paired row is the primary endpoint and the one that carries the weight.
It is computed *within* each assay, so it cannot be explained by any
assay-level confound -- protein, endpoint, variant count, dynamic range are all
held fixed. Within the same experiment, interface residues gain from assembly
context and non-interface residues do not.

**The global null was an artefact of dilution, exactly as pre-registered.**
`analysis/stats.py` carried a passing test simulating this before any real data
was scored: a genuine interface effect vanishing globally and reappearing in
the stratum. That is what happened. The non-interface stratum sitting flat at
−0.0012 with a tight interval is the control that makes it credible -- the
pipeline does not manufacture effects where none should exist.

## The finding that matters most for TMV is a negative one

Interface Δρ split by assembly size:

| subunits | n | clusters | interface Δρ | 95 % CI |
|----------|---|----------|--------------|---------|
| 2 (dimer) | 15 | 14 | +0.0239 | [−0.0142, +0.0717] |
| **3–5** | 14 | 11 | **+0.0661** | **[+0.0341, +0.1012]** |
| **6+** | 9 | 7 | **−0.0165** | [−0.0504, +0.0142] |

The benefit is concentrated in mid-sized assemblies and **is absent, with a
negative point estimate, in assemblies of six or more subunits**.

TMV is a 40-subunit helical polymer. It sits in the one size class where
assembly context shows no benefit. This is consistent with the ProteinMPNN
capacity account (`structure/knn.py`): in a large assembly foreign residues
flood the capped 48-neighbour graph and displace the target's own structural
context faster than they add information. The mechanism predicted this, and the
benchmark agrees.

**So the honest recommendation for the TMV arm is not to use assembly-context
scoring.** That is the opposite of the application's hope, and it is the
best-supported statement in the project.

## Endpoint

| endpoint | n | clusters | interface Δρ | 95 % CI |
|----------|---|----------|--------------|---------|
| **Activity** | 15 | 14 | **+0.0482** | **[+0.0219, +0.0765]** |
| OrganismalFitness | 14 | 13 | +0.0143 | [−0.0144, +0.0418] |
| Expression | 5 | 5 | +0.0304 | [−0.0882, +0.1570] |
| Binding | 3 | 3 | +0.0095 | [−0.0800, +0.1087] |

Activity carries the effect. Plausibly because in oligomeric enzymes the active
site frequently sits at a subunit interface, so the residues the assay is most
sensitive to are exactly the ones context informs.

## Homomers are NOT detectably different from heteromers

| set | n | clusters | interface Δρ | 95 % CI |
|-----|---|----------|--------------|---------|
| homomer | 25 | 22 | +0.0233 | [−0.0017, +0.0533] |
| heteromer | 13 | 10 | +0.0424 | [−0.0081, +0.0960] |

Neither resolves alone; the intervals overlap heavily. **There is no evidence
that homomers behave differently from heteromers**, and the heteromer point
estimate is if anything larger. The proposal's homomer-specific framing is not
supported by this evidence -- though with 10 heteromer clusters the comparison
is itself underpowered, so this is "not shown", not "shown absent".

## Multiple comparisons -- read the subgroups cautiously

The interface/non-interface contrast was pre-registered and is the primary
endpoint. Everything below it -- size, endpoint, homomer/heteromer -- is a
subgroup analysis conducted after seeing the global null. Roughly ten such
tests were run; at 95 % one false positive is expected by chance. The size and
Activity results should be treated as **hypothesis-generating**, with the
specific prediction (large assemblies do not benefit; activity assays benefit
most) stated in advance of a confirmatory run on held-out assays.

The one subgroup claim that carries independent weight is the 6+ result,
because it was predicted by the capacity mechanism before being measured,
rather than found by searching strata.

## Correction

An earlier note described `RPC1_LAMBD` high- versus low-expression as an
*endpoint* sign flip. The reference table labels both as Activity; they differ
in the repressor's expression level, an assay **condition**, not an endpoint
category. The sign flip under identical structure is real (+0.166 vs −0.064)
and the point it illustrates stands, but the description was wrong.
`OXDA_RHOTO` is a genuine endpoint flip: Activity +0.0407, Expression −0.1227.
