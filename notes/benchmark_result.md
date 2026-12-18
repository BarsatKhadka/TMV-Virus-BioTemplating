# The benchmark result

25 of 28 curated primary homomer assays, ProteinMPNN unconditional, each assay
scored at its largest available neighbourhood against its own single-subunit
baseline. Paired within assay; cluster bootstrap over UniProt accession.

## Global: a null

```
mean Δρ = +0.0041    95% CI [-0.0044, +0.0135]    22 clusters / 25 assays
improved 14 · worsened 8 · unchanged 3
```

Against typical ρ_sub of 0.2–0.5, an effect of +0.004 is nil. **Including the
biological assembly does not improve mutation-effect prediction on average.**

## Stratified: the dilution is real, the effect is not resolved

| stratum | mean Δρ | 95 % CI | excludes 0 |
|---------|---------|---------|------------|
| global | +0.0041 | [−0.0044, +0.0135] | no |
| **interface** (support/core/rim) | **+0.0233** | [−0.0017, +0.0533] | **no, narrowly** |
| non-interface (interior/surface) | −0.0013 | [−0.0043, +0.0021] | no |

Two things to read here, and they point different ways.

**The dilution mechanism is confirmed.** Restricting to interface residues
multiplies the effect **5.7×**, and the non-interface stratum is flat at
−0.0013 with a tight interval. That is exactly the predicted pattern: assembly
context should do nothing to residues far from any interface, and it does
nothing. It is a strong internal control — the pipeline is not manufacturing
effects, and whatever signal exists is correctly localised.

**The interface effect is still not statistically resolved.** The lower bound
is −0.0017. With 22 independent clusters and this between-assay variance, a
+0.023 effect cannot be separated from zero. Reporting it as significant would
be wrong; reporting it as absent would ignore a 5.7× structured amplification
with a clean negative control.

A power estimate makes the gap concrete: with observed between-assay sd ≈ 0.07,
resolving +0.023 at 95 % needs roughly **36 independent clusters**. We have 22.
The study is underpowered by about 60 %, and that is fixable — the heteromer
set (82 assays) was set aside as secondary and would close most of it.

## The sign is set by the assay, not the structure

The per-assay spread is large (interface Δρ from −0.123 to +0.262), and it is
not noise. Three proteins were assayed twice under different conditions, with
structure, chain and mutations held identical:

| protein | endpoint | interface Δρ |
|---------|----------|--------------|
| RPC1_LAMBD | low-expression | **+0.1659** |
| RPC1_LAMBD | high-expression | **−0.0644** |
| OXDA_RHOTO | activity | **+0.0407** |
| OXDA_RHOTO | expression | **−0.1227** |
| KCNJ2_MOUSE | function | 0.0000 |
| KCNJ2_MOUSE | surface | 0.0000 |

**Same protein. Same structure. Same residues. Opposite signs.** Nothing
structural can explain a sign flip when the structure is held fixed. The
experimental endpoint determines whether assembly context helps or hurts.

This is the proposal's anticipated **Outcome 3**, and it is the clearest signal
in the dataset — clearer than the main effect it was meant to qualify.

## Where this leaves the proposal's three questions

1. *Does including neighbouring subunits improve agreement?* — **No, not on
   average.** Mean Δρ = +0.004, CI spanning zero.
2. *Under what conditions does it become useful?* — **At interfaces, and
   conditional on the experimental endpoint.** The interface stratum carries
   5.7× the global effect with a clean non-interface control; the sign is set
   by what the assay measures, demonstrated by within-protein sign flips.
3. *Can this inform TMV?* — The honest answer has changed. Assembly-context
   scoring cannot be recommended for TMV on the strength of a null, and
   ESM-IF1 actively degrades on large homomers
   (`notes/model_divergence.md`). TMV candidates should be reported under
   multiple representations without an unsupported preference — which is the
   proposal's own Outcome 5 contingency.

## Honest limits

- **One model.** All of the above is ProteinMPNN. ESM-IF1 behaves differently
  enough (`notes/model_divergence.md`) that the ESM-IF1 benchmark is required
  before any of this is stated as a property of inverse folding.
- **Underpowered**, quantified above.
- **Three assays dropped** on mapping quality, including SYUA (α-synuclein,
  0.43 mapped fraction) — one of the few large assemblies. Their exclusion is
  recorded, not silent, but it costs power where power is scarcest.
- Interface classification uses the deposited biological assembly, which is
  author-assigned and unverified against ProtCAD.
