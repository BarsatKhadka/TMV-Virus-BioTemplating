# Curating the study sets — and an independent arrival at 28

From `scripts/curate_homomers.py`. The raw map (`notes/assembly_map.md`)
produced 49 homomer assays. Eleven were wrong, and the way they were wrong is a
principle worth stating rather than a bug worth patching.

## The experimental construct decides the structural representation

`ARGR_ECOLI_Tsuboyama_2023_1AOY` assays a **69-residue isolated DNA-binding
domain**. The map paired it with `1xxa`, full-length ArgR, a hexamer. That is
not a worse structure — it answers a different question. Tsuboyama et al.
expressed these domains on their own, so five neighbouring subunits were never
present. Scoring the variant inside a hexamer models a molecule nobody measured.

> A context representation is valid only if the assembly it depicts existed in
> the experiment.

The first end-to-end benchmark run caught this loudly rather than silently:
**35 / 1287 variants mapped, 2 / 69 positions, 25 % alignment identity.** The
wild-type assertion in `score_mutation` and the `MappingReport` audit exist for
precisely this, and they earned their place — without them the run would have
returned a plausible ρ = −0.32 computed on two residues.

## Filters

| filter | rule | rejected |
|--------|------|----------|
| isolated-domain construct | Tsuboyama series routed to controls | 11 |
| structure exceeds construct | coverage > 1.5 | — |
| low coverage | coverage < 0.70 | 10 |

`coverage` = (unp_end − unp_start + 1) / seq_len. Values far above 1 mean the
structure dwarfs the assayed construct: `UBR5_HUMAN` scored **48.3**,
`TNKS2_HUMAN` 6.5, `PIN1_HUMAN` 4.2. All are excised domains.

## Study sets

| set | assays |
|-----|--------|
| **primary homomer** | **28** |
| control: isolated domain | 11 |
| control: monomer | — |
| secondary: heteromer | — |

**The curated primary set is 28 assays — the exact number the proposal reports
from its own preliminary analysis.** Two independent derivations, one manual
and one from primary sources, landing on the same count is meaningful mutual
validation: the proposal's figure was sound, and this pipeline reproduces it
with per-row provenance.

Endpoints: Activity 13, OrganismalFitness 10, Expression 3, Stability 1,
Binding 1. Total single mutants: **95,765**.

Subunit counts: 14 dimers, 1 trimer, 6 tetramers, 1 pentamer, 2 hexamers, and
the four large assemblies (18, 24, 26, 60).

## The six systems that can test non-monotonicity

All at coverage 1.0:

| assay | PDB | subunits | symmetry | endpoint | singles |
|-------|-----|----------|----------|----------|---------|
| CAPSD_AAV2S_Sinai_2021 | 6e9d | 60 | I | OrganismalFitness | 532 |
| A0A1I9GEU1_NEIME_Kennouche_2019 | 5kua | 26 | **H** | Activity | 922 |
| HIS7_YEAST_Pokusaeva_2019 | 6ezm | 24 | O | OrganismalFitness | 168 |
| SYUA_HUMAN_Newberry_2020 | 9euu | 18 | C2 | OrganismalFitness | 2497 |
| A4_HUMAN_Seuma_2022 | 8kf4 | 6 | **H** | Stability | 796 |
| AMIE_PSEAE_Wrenbeck_2017 | 9r5x | 6 | D3 | Activity | 6227 |

## Correction to the earlier non-monotonicity run

`notes/non_monotonicity.md` tested eight systems, two of which these filters now
exclude: **1xxa** (isolated-domain construct) and **2cge** (coverage 0.571).
Both were counted in the 6/8 non-monotone figure.

Restricted to systems that survive curation, the count is **5 of 6
non-monotone** (6sae, 6e9d, 5kua, 6ezm, 9r5x non-monotone; 9euu monotone) —
marginally stronger than reported, but on a smaller base. The contact-density
correlation must be recomputed on the valid subset before it is quoted again;
the ρ = +0.624 figure includes steps from both excluded systems.
