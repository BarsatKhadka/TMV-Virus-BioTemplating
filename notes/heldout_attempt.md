# The held-out confirmatory test: attempted, and not possible

## What I claimed, and why it was wrong

I recorded the ProteinGym pool as "exhausted by design", then challenged that
claim on the grounds that `results/study_sets.csv` holds 194 screened assays
against the 40 scored, with 30 marked `usable` and carrying no `reject_reason`.
I froze a confirmatory plan on those 30 and scored them.

**All 30 skip.** The `usable` column records that the *structure* passed
screening — resolution, assembly method, oligomeric annotation. It says nothing
about whether the assay's sequence maps onto the structure's chain, which is a
separate gate (`MIN_IDENTITY = 0.90`, `MIN_FRACTION = 0.50`, at least 50 mapped
variants). I read a structural flag as an assay flag.

```
27  identity 0.118-0.462, or mapped fraction near 0
 1  MK01_HUMAN_Brenan_2016 -- no contacting neighbour chain
 3  near-misses, below
```

The original record was right and my correction of it was wrong. These 30 are
precisely the "29 curation, 1 no contacting neighbour" that `_skip_diagnose.py`
had already counted; I rediscovered its result and misread it as new data.

## The three near-misses, and why they stay out

```
AICDA_HUMAN_Gajula_2014_3cycles   identity 0.898   misses MIN_IDENTITY by 0.002
MTHR_HUMAN_Weile_2021             frac 0.348       misses MIN_FRACTION by 0.152
SYUA_HUMAN_Newberry_2020          frac 0.433       misses MIN_FRACTION by 0.067
```

AICDA fails by two thousandths. Lowering `MIN_IDENTITY` to 0.89 would admit it.
**It stays out.** The thresholds were fixed before any result was seen, and
moving one after seeing which assay it excludes is the fabrication this project
already considered and rejected when ESM-IF1 was short of power. The reasoning
does not change because the margin is small — it is *worse* when the margin is
small, because a two-thousandth move looks harmless and buys exactly the assay
you wanted.

It also would not work: admitting AICDA yields one Activity assay, which cannot
power a comparison against OrganismalFitness. The honest refusal and the useless
outcome agree, which is convenient here and would not always be.

## Status of the two tests

Both remain **untestable on available data**, as originally recorded:

- **Prediction 4 (endpoint dependence)** — needs held-out Activity and
  OrganismalFitness assays. None exist outside the analysed pool.
- **The 6+ size stratum** — the 15 large assemblies in the manifest all fail
  assay-to-chain mapping, so the published stratum still rests on 7 clusters.

`notes/confirmatory_plan.md` is kept as written. It is a frozen plan for data
that does not exist yet, which is the correct state for it to be in: if assays
arrive, the test runs as specified without a chance to tune it to them.

## What the attempt did produce

`benchmark_stratified.py` had six `return None` paths and printed a bare
"skipped". Every skip now carries its reason. This is the third script in this
project to hide its skips — after `benchmark_stratified.py` itself earlier and
`skempi_arm.py` — and the diagnosis above was readable only because the reasons
were added. A silent skip turns missing data into an invisible null, and exit
code 0 with "nothing scored" is the fourth time this session a job reported
success while doing nothing.
