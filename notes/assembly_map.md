# ProteinGym → biological assembly map

From `scripts/build_assembly_map.py`. 217 assays resolved through UniProt →
PDBe best_structures → RCSB biological assembly. Output in
`results/assembly_map.csv` (565 candidate structures) and
`assembly_map_best.csv` (one preferred structure per assay).

ProteinGym's own `pdb_file` column is a single-chain predicted model named by
UniProt accession. It carries no quaternary structure, so this mapping did not
previously exist and is itself a deliverable.

## Yield

| | assays |
|---|---|
| with ≥1 experimental structure | 194 / 217 |
| **homomer** (primary set) | **49** |
| monomer (control set) | 63 |
| heteromer | 82 |
| no experimental structure | 22 |
| accession unresolvable | 1 |

**49 homomer assays, against the 28 cited in the proposal.** The larger number
comes from resolving entry names to accessions properly and from taking the
best of up to three candidate structures per assay rather than one. Every row
records its provenance, so the set is auditable rather than asserted.

Total single mutants in the homomer set: **162,209**.

## The composition changes what is testable

| subunits | assays |
|----------|--------|
| 2 (dimer) | **25** |
| 3 | 3 |
| 4 | 10 |
| 5 | 1 |
| 6 | 6 |
| 18, 24, 26, 60 | 4 |

**Half the homomer set is dimers.** A dimer has exactly one contacting
neighbour, so it yields a single neighbour-addition step. That is enough to
test whether context helps and whether the gain tracks contact density, but it
is arithmetically incapable of showing a non-monotone curve.

This splits the study cleanly, and the split should be stated in advance:

- **Primary, n = 49.** Does context help, and does the gain scale with contact
  density? Testable across the whole homomer set.
- **Secondary, n = 10.** Is the response non-monotone? Only assemblies with
  ≥ 6 subunits can answer it.

## The ten large assemblies — and three of them are helical

| DMS assay | PDB | subunits | symmetry | endpoint | singles |
|-----------|-----|----------|----------|----------|---------|
| CAPSD_AAV2S_Sinai_2021 | 6e9d | 60 | **I** | OrganismalFitness | 532 |
| A0A1I9GEU1_NEIME_Kennouche_2019 | 5kua | 26 | **H** | Activity | 922 |
| HIS7_YEAST_Pokusaeva_2019 | 6ezm | 24 | O | OrganismalFitness | 168 |
| SYUA_HUMAN_Newberry_2020 | 9euu | 18 | C2 | OrganismalFitness | 2497 |
| A4_HUMAN_Seuma_2022 | 8kf4 | 6 | **H** | Stability | 796 |
| AMIE_PSEAE_Wrenbeck_2017 | 9r5x | 6 | D3 | Activity | 6227 |
| ARGR_ECOLI_Tsuboyama_2023_1AOY | 1xxa | 6 | D3 | Stability | 1287 |
| HSP82_YEAST_Flynn_2019 | 2cge | 6 | D3 | OrganismalFitness | 13294 |
| HSP82_YEAST_Mishra_2016 | 2cge | 6 | D3 | OrganismalFitness | 4323 |
| HSP82_YEAST_Cote-Hammarlof_2020 | 2cge | 6 | D3 | OrganismalFitness | 2252 |

Two findings here matter beyond bookkeeping.

**The AAV capsid is present** (6e9d, 60-mer, icosahedral) — the Ogden et al.
study the proposal already cites, now with a biological assembly attached.

**The benchmark contains helical polymers with real DMS data.** `5kua` is a
26-subunit helical filament (type IV pilin) and `8kf4` a 6-subunit helical
assembly; `9euu` is an 18-subunit fibril. The proposal states that no
systematic TMV mutation dataset exists and treats the TMV arm as unvalidated
extrapolation. These systems are the structural analogue — helical polymers of
identical subunits with axial and lateral interfaces — and they *do* have
measured mutational data. **The TMV application can be validated against
helical systems of the same class rather than against globular dimers.** That
materially strengthens the weakest part of the proposal.

## Caveats carried forward

- The three HSP82 assays share one structure (2cge) at **0.571 coverage** — the
  structure covers 57 % of the assayed region. They also share a protein, so
  they are one cluster, not three samples: exactly the non-independence the
  cluster bootstrap exists for.
- `ARGR_ECOLI` coverage is 1.116, i.e. the structure extends past the assayed
  construct. Residue mapping must be checked, not assumed.
- Author-assigned biological assemblies are known to be unreliable for weak
  dimers. ProtCAD cross-checking remains a pending refinement; the current
  assignments are recorded with `assembly_method` and `candidate_assembly` so
  the question can be revisited without re-running the mapping.
