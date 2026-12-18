# ESM-IF1 replicates the main result — and breaks one of its corollaries

The ESM-IF1 Δρ benchmark was stopped by host memory pressure at assay 63 of 70,
having flushed **36 completed assays across 30 clusters** — comparable to the
36 ProteinMPNN scored. The resume machinery added for exactly this reason is
why the run is analysable at all; two earlier attempts were truncated at 5/28
and 9/70 with nothing saved.

## The main result replicates

| stratum | ESM-IF1 | 95 % CI | excludes 0 |
|---------|---------|---------|------------|
| global | +0.0152 | [−0.0060, +0.0461] | no |
| **interface** | **+0.0357** | **[+0.0011, +0.0728]** | **yes** |
| non-interface | −0.0019 | [−0.0090, +0.0047] | no |
| **paired, interface − non-interface** | **+0.0282** | **[+0.0003, +0.0559]** | **yes** |

Head-to-head on the same 36 assays:

| | ProteinMPNN | ESM-IF1 |
|---|---|---|
| global | +0.0058 [−0.0021, +0.0148] | +0.0152 [−0.0060, +0.0461] |
| **interface** | **+0.0347** [+0.0093, +0.0627] | **+0.0357** [+0.0011, +0.0728] |

**+0.0347 versus +0.0357.** Two architecturally unrelated models — a capped
48-neighbour message-passing network and a GVP-transformer with global
attention, trained on different data — give interface effects that agree to
within 0.001, with the same global null and the same flat non-interface
stratum.

This is the strongest result in the project. The pattern can now be stated as a
property of **structure-based inverse folding**, not of one model, which is
what §4.3 previously listed as the first blocking limitation.

## But the models agree in aggregate, not case by case

Per-assay interface Δρ correlates between models at only **ρ = +0.422**, and
the two agree on the *sign* in just **19 of 34** assays — barely above chance.

So the models agree on *how much* assembly context helps on average and on
*where* (interfaces, not elsewhere), while disagreeing substantially about
*which proteins* benefit. Any claim of the form "context will help this
protein" is not supported; the result is distributional.

## The size reversal does NOT replicate — correcting a strong claim

Interface Δρ by assembly size:

| subunits | ProteinMPNN | ESM-IF1 |
|----------|-------------|---------|
| 2 | +0.0239 [−0.0142, +0.0717] | −0.0020 [−0.0361, +0.0408] |
| 3–5 | **+0.0661** [+0.0341, +0.1012] | **+0.0627** [+0.0215, +0.0938] |
| **6+** | **−0.0165** [−0.0504, +0.0142] | **+0.0530** [−0.0351, +0.1526] |

The 3–5 result replicates almost exactly (+0.066 vs +0.063, both resolved).
**The 6+ result does not.** ProteinMPNN gives −0.017; ESM-IF1 gives +0.053 —
opposite signs. ESM-IF1's interval is wide (n = 8, spanning zero), so this is
not a resolved contradiction, but it is certainly not a replication.

### What this does to the TMV recommendation

Earlier notes said plainly that TMV sits in the size class where assembly
context shows no benefit, and that the TMV arm should therefore not use
assembly-context scoring. **That claim was ProteinMPNN-specific and must be
weakened.** The correct statement is:

> The absence of benefit in assemblies of six or more subunits is observed
> under ProteinMPNN and is not reproduced under ESM-IF1, where the point
> estimate is positive but unresolved (n = 8 clusters). The size dependence is
> therefore model-dependent, and no confident recommendation for or against
> assembly-context scoring on large helical assemblies is warranted from this
> evidence.

This also sits awkwardly with ESM-IF1's native-recovery behaviour, which
degrades badly on large assemblies (−13.0 % on the 26-mer pilin filament). A
model whose recovery collapses on large assemblies shows a positive Δρ there.
That is the recovery/Δρ dissociation of §3.5 appearing again, in the opposite
direction, and it is further reason to distrust recovery as a proxy.

## Status

Prediction 3 of the pre-registration (the size reversal) is **not confirmed**
and is now known to be model-dependent. It must not be presented as a general
finding. The interface result, by contrast, is strengthened from
single-model to cross-model.

Four assays remain unscored (the run was killed at 63/70); completing them
would change n from 36 to at most 40 and is unlikely to move the aggregate.
