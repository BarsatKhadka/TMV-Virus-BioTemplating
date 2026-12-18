# Paper outline — what is established, what is pending

Working title: **Assembly context in structure-based mutation-effect
prediction is a position-specific effect, not a global one**

The proposal's headline question is unchanged, per the supervisor's approval.
The mechanism work enters as additional analyses, as agreed.

## The claim

Adding neighbouring subunits to a structure-based predictor does not improve
mutation-effect prediction overall. That global null is not an absence of
effect — it is dilution. The effect is real, confined to interface residues,
and its size depends on how much assembly is added and what the experiment
measures.

## Status of every claim

| # | Claim | Evidence | Status |
|---|-------|----------|--------|
| 1 | Global Δρ is null | +0.0049 [−0.0021, +0.0128], 33 clusters | **established** |
| 2 | Interface Δρ is positive | +0.0299 [+0.0048, +0.0567] | **established** |
| 3 | Paired interface − non-interface | +0.0341 [+0.0065, +0.0639] | **established (primary endpoint)** |
| 4 | Non-interface is flat | −0.0012 [−0.0034, +0.0011] | **established (control)** |
| 5 | No benefit at 6+ subunits | −0.0165 [−0.0504, +0.0142] | mechanism-predicted, subgroup |
| 6 | Activity assays carry the effect | +0.0482 [+0.0219, +0.0765] | subgroup, post hoc |
| 7 | Homomers ≠ heteromers | overlapping CIs | **not shown** (underpowered) |
| 8 | Contact density predicts gain (MPNN) | ρ=+0.624, p=2.8e−6, n=47 | established, **recovery only** |
| 9 | Contact density fails for ESM-IF1 | ρ=+0.109, p=0.47 | established, **recovery only** |
| 10 | ESM-IF1 degrades on large homomers | 33 contexts below baseline, max −13.0 % | established, **recovery only** |
| 11 | Recovery ⊥ Δρ | AMIE: recovery +6.8 %, Δρ −0.049 | **established** |
| 12 | Conditional path is correctly blind | self-leak guard: 0.000e+00 at probe, 1.116 elsewhere | **established** |
| 13 | Homomer sequence leak | — | **running** |
| 14 | ESM-IF1 Δρ benchmark | — | **pending** |

Claims 8–10 are recovery-based and claim 11 shows recovery does not forecast
Δρ. They are reported as statements about native sequence recovery and must not
be read as agreement results. This is stated in the paper, not buried.

## Figures

1. **Δρ by stratum** — global / interface / non-interface, with CIs. The
   headline. Shows the null and its resolution in one panel.
2. **Paired within-assay scatter** — interface Δρ vs non-interface Δρ, one
   point per assay, diagonal reference. Shows the primary endpoint directly.
3. **Δρ vs assembly size** — the TMV-relevant negative.
4. **Two-model divergence** — recovery curves vs k for ProteinMPNN and ESM-IF1
   on the same systems, with the 5kua panel highlighted (opposite directions).
5. **Mechanism** — foreign intrusion vs buried rASA (r = +0.716), and gain vs
   contact density, both labelled ProteinMPNN-only.
6. **Sequence leak** — recovery under true vs scrambled neighbour sequence,
   homomer vs heteromer. (pending claim 13)

## What the paper must not claim

- That assembly context helps. It does not, globally.
- That the interface effect is large. It is +0.03 Spearman on a baseline of
  0.2–0.5 — real, reproducible, and small.
- That the subgroup findings (size, endpoint) are confirmed. They are post hoc
  on ~10 tests. Only claim 5 has a prior mechanistic prediction.
- That any of this is a property of inverse folding in general. Two models
  diverge sharply; everything is ProteinMPNN unless stated.
- That homomers are special. Not shown.

## What is genuinely novel

1. **The dilution result itself** — a pre-registered demonstration that a
   global null on this benchmark is an artefact of averaging over positions
   where no effect is possible. The simulation test was committed before the
   data were scored.
2. **The size reversal, predicted from architecture** — the capacity account
   says a capped neighbour graph makes context zero-sum, so benefit should
   vanish in large assemblies. It does.
3. **The model divergence** — complex-conditioned ESM-IF1 degrades on large
   homomeric assemblies, against its reported complex generalisation. People
   use these likelihoods for design now.
4. **The homomer leak quantification** (pending) — whether complex-conditioned
   scoring on homo-oligomers is copying across the symmetry. Previously
   unexamined because prior work used heterocomplexes.

## The TMV arm, rewritten

The application motivated the study and the study's answer is unfavourable to
it. TMV is a 40-subunit helical polymer, in the size class where context shows
no benefit (claim 5), with the model that degrades most there (claim 10).

The honest arm is therefore: score TMV candidates under the **isolated
subunit**, report assembly-context scores alongside without preference, and
state that the benchmark does not support using them. The carboxylate-switch
residues and the S3C/TMV1cys positive control still anchor the biology.

A null that redirects an application away from a method that would not have
worked is a useful result, and it is the one the evidence supports.

## Honest limits, to appear in the paper

- Single structure per assay; author-assigned biological assemblies,
  unverified against ProtCAD.
- Additive multi-mutant approximation (applied identically across contexts).
- Spearman on a fitness readout conflates stability and function.
- 10-Å Cα contact cutoff is a backbone proxy.
- ESM-IF1 multichain input uses NaN padding it never saw in training — this is
  the standard practice being evaluated, not a flaw introduced here, but it
  bounds what claim 10 means.
- No GPU; all CPU, which limited the number of decoding orders averaged.
