# Confirmatory analysis plan — frozen before scoring

**Status: written and committed before any held-out assay was scored.** The
manifest `results/heldout_manifest.csv` fixes the set. No Δρ for any assay in it
exists at the time of writing.

## Why this set is genuinely held out

The paper's ProteinGym arm scored 40 assays. `results/study_sets.csv` holds 194
screened assays, of which **30 are curated, marked `usable`, carry no
`reject_reason`, and were never scored**. I had previously described the pool as
"exhausted by design"; that claim was wrong, and checking it rather than
repeating it is what found these. They satisfy the pre-registration's
requirement that confirmatory tests use assays outside the analysed pool.

Composition: OrganismalFitness 16, Activity 6, Expression 5, Binding 3; by size,
6+ 15, 3–5 9, dimer 6.

## Test 1 — Prediction 4 (endpoint dependence), as frozen

Quoted from `notes/preregistration.md`:

> **Predicted:** on held-out assays, interface Δρ for Activity exceeds that for
> OrganismalFitness, interval on the difference excluding zero.
>
> **Falsified if:** the ordering reverses, or the interval includes zero.

Primary endpoint: difference of mean interface Δρ, Activity minus
OrganismalFitness, with a cluster bootstrap over UniProt clusters, seed 0,
20000 resamples. Model: ProteinMPNN `v_48_020`, the primary configuration,
same pipeline as the original arm.

**Power is marginal and stated in advance: 6 Activity assays against 16.** A
wide interval that includes zero will be reported as *underpowered*, not as
falsification, and the distinction is drawn here rather than after seeing the
result — which is precisely the discipline §3.2c's withdrawal taught. The
falsification clause binds only on a *reversed ordering*.

## Test 2 — The 6+ size stratum, newly predicted

§3.3 declined to interpret the large-assembly stratum and labelled it
exploratory, so no frozen prediction existed. One is registered now, while the
held-out data is unscored:

> **Predicted:** ProteinMPNN interface Δρ in the 6+ stratum is negative on the
> held-out assays (point estimate below zero), consistent with the −0.0165
> observed in the analysed pool and with the capacity argument that foreign
> residues evict intra-chain neighbours from a capped 48-neighbour graph.
>
> **Falsified if:** the point estimate is positive, and decisively so if its
> interval also excludes zero.

The held-out set contributes 15 assemblies at 6+ against the 9 assays and 7
clusters the published stratum rests on, so this is the powered test §3.3 said
was needed.

## Committed in advance

- Both tests run on ProteinMPNN `v_48_020` only. ESM-IF1 and MIF are not run
  here; adding architectures after seeing a result would be a second look.
- Every assay in the manifest that scores is reported. Assays that fail to
  score are reported with their reason, as in `_skip_diagnose.py`.
- No assay is removed from the manifest after scoring begins — the error
  explicitly avoided with `5kua` in §3.8.
- Results are written whatever they show, including a null or a reversal.
