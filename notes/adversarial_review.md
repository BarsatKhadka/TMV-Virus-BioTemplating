# Adversarial review (hostile statistical reviewer)

Scope: paper/manuscript.md, notes/preregistration.md, notes/traceability.md, results/*.json, git history (read-only).
Recompute scripts live in the session scratchpad (not in the repo):
`pg.py` (ProteinGym), `sk.py` (SKEMPI), `dec.py` (decoy foreign-slot count), `sel.py` (curation survival), `num.py` (verify_numbers coincidences), `m.py` (multiplicity list).
All use `cluster_bootstrap_values`, 20000 resamples, seed 0, i.e. the paper's own estimator.

Severity key: FATAL = the headline claim as worded does not stand; MAJOR = a reviewer will demand a new analysis; MINOR = fix wording/number.

---

## H1. The ProteinGym "primary endpoint" was unresolved on the registered primary set and became resolved only after a data-dependent enlargement. FATAL (for the pre-registration wording and the homomer framing)

Evidence
- `git show 0e4d723` (2026-12-17 21:14): 25 of 28 primary homomer assays, interface +0.0233 [-0.0017, +0.0533], "NOT resolved". The note states a power estimate (~36 clusters needed, 22 available) and that "the heteromer set ... was set aside as secondary and would close most of it".
- `git show 52f4619` (21:26, 12 minutes later): 15 heteromers added, 40 assays, interface +0.0299 [+0.0050, +0.0567] "RESOLVED". No stopping rule was registered; the extension was chosen after seeing the interval.
- The code docstring of the "primary endpoint" (`5a03fc5:src/asmctx/analysis/stats.py`, l.27-28) is `stratified_drho`, the interface-stratum Δρ. The paired interface-minus-non-interface contrast that the manuscript calls "the pre-registered primary endpoint" (l.28, l.218) appears nowhere in a dated plan. `notes/preregistration.md` (first commit 36c24f9, 23:27, two hours after both results) lists predictions 1-5 only; none is the interface endpoint. The file asserts "The interface result was pre-registered" without frozen text.
- results/ was git-ignored until 65b5766 (2026-12-18 16:26), so no committed artifact timestamps the order of results.
- Recomputed (pg.py), each is the paper's estimator:
  - homomer only (the proposal's stated gap, 25 assays, 22 clusters): interface +0.0233 [-0.0019, +0.0534]; paired +0.0250 [-0.0031, +0.0570]. Both include zero.
  - heteromer only: interface +0.0424 [-0.0089, +0.0968].
- Manuscript §1 says the gap is homo-oligomers; the abstract and §3.2 report the pooled result; §3.7 shows the homomer interval includes zero but frames it as "not shown" for a difference. The homo-oligomer interface effect itself is unresolved.

Closable by computation? Partly. The sequence of looks cannot be undone. Test: report homomer-only as the primary, pooled as exploratory; or a group-sequential / alpha-spending correction for two looks (25 then 40 assays). Honest framing is "pooled homo+hetero, unplanned enlargement".

## H2. Dependence / clustering

Recomputed.

ProteinGym (clusters = UniProt, 33):
- Merge assays from the same paper/lab (Weile 2017: CALM1/TPK1/UBC9; Roychowdhury 2020: CASP3/CASP7; plus same-protein pairs): 30 clusters. Interface +0.0299 [+0.0039, +0.0571]; paired +0.0341 [+0.0045, +0.0649]. Still excludes zero, lower bounds drop by 0.001.
- Fragile to influence rather than clustering: drop the top 2 clusters (NUD15 +0.262, CASP3 +0.164): +0.0197 [-0.0026, +0.0423]. Includes zero. Drop top 3: [-0.0055, +0.0377].
- Sign-flip permutation on cluster means: interface p = 0.023, paired p = 0.025 (t = 2.3). The headline is a p~0.02 result on ~30 clusters, with no correction for H1.

SKEMPI (the paper treats each of 45 complexes as its own cluster, `skempi_arm.py`; l.541):
- Complexes obviously share proteins: four OMTKY3 series (1cho, 1ppf, 1r0r, 3sgb: same ~205 mutations, same target chain), three MT-SP1 complexes, BPTI x2, TEM-1/BLIP x4, six TCR-pMHC, hGH/PRLR, two Fasciculin, etc.
- Name-connected components (27 clusters), target-protein clusters (36), manual family clusters (10: protease-inhibitor 11 complexes, antibody-antigen 9, cytokine-receptor 8, TCR-pMHC 6, BLIP 4 ...):

| arm | per-complex (paper) | 27 components | 36 target prot. | 10 families |
|---|---|---|---|---|
| MPNN interface | +0.1834 [+0.1151,+0.2527] | [+0.0989,+0.2704] | [+0.1034,+0.2618] | [+0.0863,+0.2666] |
| ESM-IF1 interface | +0.1400 [+0.0882,+0.1915] | [+0.0919,+0.1856] | [+0.0870,+0.1872] | [+0.0948,+0.1678] |
| **MIF interface** | +0.0774 [+0.0067,+0.1519] | **[-0.0068,+0.1730]** | **[-0.0129,+0.1698]** | **[-0.0146,+0.1580]** |
| MPNN paired | +0.0740 [+0.0040,+0.1478] | [+0.0028,+0.1525] | [+0.0039,+0.1498] | [+0.0122,+0.1722] |

- "All three architectures exclude zero" (abstract, §3.12) fails for MIF under any protein-level clustering. This is the third architecture the paper uses as evidence of cross-architecture generality.
- MPNN survives (family sign-flip p = 0.015, 10 families; dropping OMTKY3 x4 gives +0.1572 [+0.0854, +0.2186]; dropping OMTKY3 + BPTI + MT-SP1 gives +0.1378 [+0.0737, +0.2005]). So the SKEMPI MPNN effect is not a clustering artefact; the MIF and checkpoint "replications" are partly pseudo-replication on the same ~27 independent proteins.
- Severity: MAJOR (FATAL for the MIF claim as worded). Closed by the above recompute; the paper should adopt protein-level clusters as the primary SKEMPI analysis.

## H3. Interface-specificity (the title claim) is not replicated by the paired contrast outside default MPNN

`results/multiplicity.json` paired rows, SKEMPI (16 complexes with both strata):
- MPNN v020 +0.0740 [+0.0040,+0.1478]; v002 +0.1344 [+0.0475,+0.2231]; v030 +0.1338 [+0.0210,+0.2496]
- soluble +0.0539 [-0.0320,+0.1409]; ESM-IF1 +0.1095 [-0.0024,+0.2161]; **MIF -0.0455 [-0.1407,+0.0526]** (negative point estimate).
- Non-interface SKEMPI is positive in 5 of 6 configurations (+0.035, +0.004, -0.011, +0.010, +0.029, +0.023) with widths of 0.09-0.12 on 17 complexes. The text says the 8c falsifying signal is "one configuration in six/five". That is a significance-counting argument; the point estimates are mutually consistent with a +0.03 non-interface effect. Under 10-family clustering the paired contrast for v030 also includes zero ([-0.0222,+0.2462]).
- The "position-specific, not global" claim therefore rests on the ProteinGym paired contrast (H1 caveats) and on 3 of 6 SKEMPI MPNN configurations that share weights and graph. Severity: MAJOR. Closing test: pre-specified paired contrast on a larger interface/non-interface complex set (SKEMPI non-interface stratum has only 17 complexes, median 18 mutations; the paper itself concedes it is thin).

## H4. Training-set overlap / leakage

What the repo addresses: nothing. `grep` of notes/ and paper/ finds only "ESM-IF1 trained on single chains". No mention of ProteinMPNN's PDB training window (<= 2021-08-02, clusters at 30% identity, biological assemblies included) or ESM-IF1's CATH 4.3 + AF2 data. Limitations (§4.3) do not list it. §3.17 flags GearBind leakage only.

Recomputed (sk.py, pg.py, deposition dates from data/structures/*.cif):
- All 45 SKEMPI structures were deposited 1981-2014 (0 after 2021-08-02): the entire SKEMPI arm, which carries the 6.1x amplification and the three-architecture claim, lies inside the ProteinMPNN training window, many with close homologues of their partners (antibodies, TCRs, proteases, lysozyme). ProteinMPNN was trained on complexes, so Δρ may partly measure memorised native interfaces, not generalisation.
- ProteinGym: 22 of 38 interface-scored assays deposited <= 2021-08-02, 16 after. Interface Δρ pre +0.0262 [-0.0051,+0.0633] vs post +0.0349 [-0.0041,+0.0709]; paired pre +0.0325 [-0.0031,+0.0739], post +0.0363 [-0.0090,+0.0762]. No sign the effect needs the training window, but neither subset alone excludes zero (power), and date is a weak proxy for the 30%-identity cluster overlap that matters.
- The ESM-IF1 CATH/AF2 overlap and MIF training sets are not checked at all.

Closable? Yes. Test: (a) download the ProteinMPNN training cluster list (training data release `list.csv`) and drop every assay/complex with a chain in a training cluster at <=30% identity to any partner, rerun the primary contrasts; (b) a post-2021-08 complex set (e.g. new SAbDab/PDBbind-CN entries, or the 16 post-cutoff ProteinGym structures) as a prespecified holdout; (c) for ESM-IF1, CATH 4.3 S40 domain list overlap. Severity: MAJOR (FATAL for the SKEMPI arm as "independent replication" until (a)/(b) are done).

Related: SKEMPI "subunit" is the chain extracted from the bound structure, carrying bound-state conformation, and the Levy labels used for stratification come from the same bound complex; the interface Δρ on binding ddG with ρ_sub ~ 0.03 is close to "a model that sees the partner can rank binding mutations", which is near-definitional (§3.17 shows ρ_sub = +0.029). The paper calls it a replication of the same hypothesis; a reviewer will call it a different, easier one.

## H5. Multiplicity argument (`results/multiplicity.json`) is unsound; a primary/secondary hierarchy would survive only barely

- 84 intervals, 50 exclude zero (recounted from the JSON): 17 of the 50 are `csv_baselines` rows (FoldX, FlexddG, GearBind ρ > 0, and their paired differences) which are not tests of this paper's hypothesis; 16 are the same 44 SKEMPI complexes re-scored under 6 configurations x 4 strata; 6 are the k-sweep of one model. The distinct hypotheses behind the 50 number about 8.
- "4.2 expected under a global null" counts chance coverage failures of independent intervals, which is not the null that matters: with strongly correlated replicates, the count of excluding intervals is clumped (one chance finding contributes many). "50 is an order of magnitude beyond expectation" is therefore not evidence.
- The list is the set of intervals the authors chose to save, not the set of looks: heteromer enlargement (H1), ~10 subgroup splits, distance bands (4 bands, the one chosen 8-12 A), 8c, size strata (6), endpoint strata (4) are in; the leak tests, the first 36-assay ESM-IF1 look, the 1xxa/2cge withdrawal and the k-sweep choices are partly out.
- Hierarchy test: pre-specify primary = ProteinGym MPNN paired contrast (cluster sign-flip p = 0.025, 30 clusters), secondary = SKEMPI MPNN interface (p << 0.001; family-level p = 0.015). Holm over {PG-MPNN, SKEMPI-MPNN} passes. Holm over {PG-MPNN, PG-ESM, SKEMPI-MPNN, SKEMPI-ESM, SKEMPI-MIF} passes marginally for PG-MPNN (0.023-0.025 vs alpha/2 = 0.025) and fails for PG-ESM and (at protein level, H2) MIF. Verdict: the MPNN claims survive a two-test hierarchy, the cross-architecture claims do not.
- Closable: replace §3.13 by a table of pre-declared tests with Holm/Hochberg across them, and delete the 4.2/50 comparison. MAJOR.

## H6. "Unresolved effect" vs "evidence of no effect": sentences that conflate them (manuscript line numbers)

1. l.209-210 "Against baseline rho of 0.2-0.5 the effect is nil" (global CI [-0.0021,+0.0128]; the upper bound equals a third of the interface effect). Unresolved, not nil.
2. l.253 "The benefit is not reduced but eliminated" and abstract l.69 "vanishes entirely" (+0.0007 [-0.0033,+0.0046]). The decoy is not an uninformative input: see H7.
3. l.50, l.760, l.1198 "finds no detectable eviction cost" / "a bound of about 0.003" is a bound on a quantity the decoy does not isolate (H7); on SKEMPI the interval permits 0.024.
4. l.222-223 "context does nothing where it should do nothing"; l.705 "does nothing elsewhere": SKEMPI non-interface is positive/resolved in one config and point-positive in five of six.
5. l.609-612 / 659 / 693 "flat" for SKEMPI non-interface (e.g. v002 [-0.0263,+0.0378], MIF [-0.0178,+0.0686], ESM [-0.0128,+0.0722] on 17 complexes). Intervals this wide cannot establish flatness; no equivalence margin is stated anywhere.
6. l.712 "ProteinMPNN gives no benefit [on 6+]" (-0.0165 [-0.0507,+0.0142], 7 clusters), and l.705 "in assemblies of six or more the best available estimate is a small harm", versus l.346 "decline to interpret the 6+ stratum". Internal contradiction.
7. l.64-66 "Δρ is exactly zero" on 33 monomer assays is used as evidence that the effect "is a property of the assembly and not of the model's input statistics". With no neighbour, context equals subunit by construction (`preregistration.md` itself calls it "a pipeline validation, not a scientific claim"); it cannot discriminate any alternative.
8. l.58-59, abstract l.53-62 "agree on the magnitude": ESM-IF1 and MPNN are compared by point estimates 0.0008 apart; ESM's interval is [-0.0025,+0.0626] and no equivalence test is run. "Corroborates" is claimed from a result the paper itself calls unresolved.
9. l.678-683 "A positive estimate with zero inside ... is what underpowering looks like": equally what a null looks like; the power argument uses the effect-to-width ratio measured on the same data.
10. l.616-619 "the interface effect is checkpoint-independent": the four checkpoints share weights lineage, architecture and graph; "every interval overlaps every other" is not equivalence.
11. l.595-597 "a real null rather than a no-contact artifact" for 3mzg (drho exactly 0.000). Three ProteinGym assays (KCNJ2 x2, DLG4; l.209 "3 unchanged") are also exactly 0.0000 with 3-69% interface fraction, which for a model with a 48-neighbour graph needs an explanation (silent context failure?) and is not given; they enter the mean as zeros.

## H7. The decoy control does not hold "amount of context" or eviction fixed (so §3.15's eviction conclusion is invalid)

The matched decoy matches one number: the closest heavy-atom approach (`decoy_control.py` l.107-124). §3.15 (l.950-961) nonetheless states the decoys "displace a residue's own-chain neighbours exactly as much as the native neighbours do".

Recomputed (dec.py: `foreign_intrusion(ctx, 48)` on native vs matched decoy, seed 11, 36 assays; target chain approximated as first chain):
- Mean foreign residues in a target residue's 48-NN: native 8.63 vs decoy 4.69.
- Fraction of target residues with at least one foreign neighbour: native 0.572 vs decoy 0.340.
- Extreme cases: 6e9d 14.9 -> 1.9; 7ocy 7.2 -> 0.4; 8rb1 3.5 -> 0.3; 1gri 6.5 -> 1.0.

So the decoy inserts about half the eviction of the native assembly. A decoy Δρ of ~0 with a width of 0.008 is what "most residues see nothing different" predicts; it neither shows face-specificity cleanly nor bounds an eviction cost. The "bound ~0.003 on eviction" is not a bound. Severity: MAJOR. Closing test: decoy chosen to match the per-residue foreign-slot count (and ideally the contact density profile) of native, e.g. place rotated copies by optimisation until `foreign_intrusion` histograms agree; or a shuffled-assignment decoy (swap neighbours from another complex with matched slot counts). Same machinery as the existing script; no new model class.

## H8. Numbers that do not match their cited file (verify_numbers only checks that a number exists anywhere)

- Abstract l.76-79 reports the ESM-IF1 3-5 stratum as +0.063 [+0.022, +0.094] and 6+ as +0.053 [-0.035, +0.153]. These are the superseded 36-assay values; the corrected values in §3.3 and `results/intervals.json` / multiplicity.json are +0.0515 [+0.0049, +0.0875] and +0.0474 [-0.0314, +0.1448]. The mid-size ESM-IF1 interval now barely excludes zero (lower bound 0.005, and one of ~25 post hoc subgroup intervals).
- `num.py` shows why the check passed: each of 0.063, 0.022, 0.094, 0.053, 0.035, 0.153 matches 6-44 unrelated cells in results/*.json at the 3-decimal tolerance (e.g. 0.063 matches `proteingym_esmif/interface/ci_high` 0.0626). "176/176" therefore verifies nothing about sentence-level correctness; traceability.md concedes this but does not warn that the abstract is affected.
- §3.2c l.301-306 "ESM-IF1's intervals are roughly twice as wide as ProteinMPNN's": from the table, widths are interface 0.0651 vs 0.0517 (1.26x), paired 0.0526 vs 0.0577 (0.91x, ESM narrower), non-interface 3.0x, global 3.2x. False for the two endpoint rows the sentence is used to explain.
- Same MPNN paired row is [+0.0065, +0.0639] (§3.2, l.218) and [+0.0061, +0.0638] (§3.2c, l.292); the abstract gives [+0.007, +0.064]; `intervals.json` gives +0.00607. (Paired lower bound is 0.006.)
- §3.8 reports Mann-Whitney p = 0.0031 and 120/144 for 12 v 12, while `results/derived_stats.json` leak_rank holds the 16 v 12 analysis (p = 0.00045, 168/192) and the partial Spearman +0.488 quoted in the same paragraph comes from the 28-system analysis. The paragraph mixes two sample definitions.
- §3.12 "ratio ... rises from 0.45 to 1.38": from the stated intervals, 0.1400 / 0.1033 = 1.36.
- Closable by computation: bind each manuscript number to a named JSON field (traceability.md l.121 proposes it); regenerate abstract from intervals.json.

## H9. Curation selection effects (MIN_IDENTITY 0.90 / MIN_FRACTION 0.50)

Recomputed (sel.py on results/study_sets.csv):
- 194 screened; 70 candidates (28 primary homomer, 42 heteromer); 40 scored. Survival: homomer 25 of 28, heteromer 15 of 42 (36%), monomer controls n/a. All 27 heteromer failures and the one with no contacting neighbour are curation rejects (notes/pool_exhausted.md).
- Survivors vs non-survivors among usable assays: median oligomeric count 3 vs 2, median n_singles 1864 vs 2695, Expression 5 of 16 survive vs OrganismalFitness 14 of 43 (no strong endpoint skew); 16 author_defined survive of 50 vs 23 of 52 author+software (PISA-corroborated survive more).
- The survival filter operates on sequence-to-chain alignment identity, which selects full-length constructs with a deposited structure of the same sequence (and picks `pick_target` = the chain with most neighbours), so survivors are enriched for assays where the experimental construct equals the structure. This is defensible but is not independent of assembly quality: PISA-corroborated structures are over-represented among survivors (23/52 vs 16/50), and §3.16 shows the ProteinGym effect lives in the corroborated subset (+0.0526) and is 0.0018 in the remainder.
- Effect-size selection cannot be computed from existing results (non-survivors were never scored), and the only threshold sensitivity run is the single AICDA near-miss (identity 0.898), refused. Whether survival correlates with Δρ is unknowable without scoring a sample of rejects with the failed-mapping subset realigned.
- Also: stratum minimum n = 30 removes assays with ~100% interface (A4, F7YBW8 x2; CAPSD 99%) from the paired endpoint (n = 34 of 40), so the paired contrast is computed on a mixed-stratum subpopulation; a second assay-level selection step not mentioned in §3.2.
- Closing test: threshold sweep (identity 0.7/0.8/0.9, fraction 0.3/0.5) with realigned structure chains, and a Heckman-style comparison of observable covariates (n_singles, endpoint, resolution, assembly method) between scored and rejected assays; report interface Δρ vs threshold. Severity: MAJOR (unquantified; the paper's own PISA split already shows the effect depends on assembly quality).

## Smaller items

- Percentile bootstrap on ~30 cluster means (non-studentised); sign-flip tests give p~0.02-0.025 for both headline ProteinGym rows. Report them alongside. MINOR.
- Unit of analysis: unweighted mean over assays regardless of size (63 variants to 496k variants). Log-n-weighted mean +0.0262. MINOR.
- §3.4 endpoint effect (Activity +0.0482) is one of the ~25 post hoc subgroup intervals; Prediction 4 (held-out confirmation) is untestable (heldout_attempt.md). Not carried into the abstract; fine.
- Predictions 1, 3, 4 of the preregistration were never tested, 2 is tautological; the manuscript's "pre-registered controls" wording credits two controls, one of which cannot fail.
- ProteinGym structure "37lu" (assay NPC1 x2) has a deposition date 2026-07-25 and a non-PDB-format id; both assays drop out of the interface analysis (NaN) so no effect on headlines, but check the provenance.

## Ranking (what to fix first)

1. H1 + H2: pre-registration chronology and the homomer-only null; protein-level clustering kills "all three architectures exclude zero".
2. H4: training-window overlap (all SKEMPI in-window).
3. H7: decoy does not match foreign-slot density; eviction conclusion unsupported.
4. H3/H5: paired contrast and multiplicity; correct the framework before submission.
5. H8: stale abstract numbers that the checker passes by coincidence.
