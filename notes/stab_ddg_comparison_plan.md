# Plan: relate our context score to the thermodynamic-cycle estimators (frozen before any run)

Status: PLAN ONLY. No scoring has been run for this note. Written from the search
summaries/fetches of two papers (read via a summarising fetch, not the full text; verify
against the papers before citing):
- StaB-ddG (arXiv 2507.05502): b(s_AB) = f(s_AB) - f(s_A) - f(s_B), f = ProteinMPNN log p(s | backbone);
  partner terms scored on the SAME bound-complex backbone; reports per-interface Spearman 0.45 on SKEMPI
  (cluster-level split, 201 complexes after filtering); zero-shot ProteinMPNN version competitive.
- Boltzmann-aligned inverse folding (arXiv 2410.09543): BA-Cycle unsupervised, per-structure Spearman 0.3201
  vs 0.2741 without the unbound term; unbound state = independent chains, p(S_A|X_A) p(S_B|X_B).

## Why this matters to us (reviewer objection, stated up front)
Our TMV score s_asm - s_sub and our SKEMPI "context minus subunit" quantity are the same object these
papers use as an unsupervised binding-energy estimator. Our SKEMPI interface effect (delta rho ~ +0.18)
may therefore be a restatement of a known thermodynamic-cycle effect, not a new finding. The novelty claim
must be restricted to what they do not test: (i) assemblies beyond one binding partner (neighbourhood vs
minimal complex), (ii) homomeric symmetry leak controls, (iii) decoy/slot controls, (iv) the fitness arm.

## Test (frozen)
On the same SKEMPI complexes already used, per complex with >= MIN_MUT mutations:
  E_cycle(m) = [log p_cmplx(mut) - log p_cmplx(wt)] - [log p_sub(mut) - log p_sub(wt)]   (target chain only)
  vs our existing ranking by complex score alone, and by subunit score alone.
Report per-complex Spearman with -ddG for E_cycle, complex-only, subunit-only; cluster bootstrap over
protein-level clusters (results/skempi_protein_clusters.json). Unconditional/leak handling as in our arm.
Prediction A: E_cycle rho >= complex-only rho (the cycle term helps), as they report.
Falsified if E_cycle - complex-only is <= 0 with the 95% interval excluding a gain of +0.02.
Prediction B (what makes us different): the TMV/assembly gain over the pair is concentrated at
interface positions; report stratified by Levy class as before.
Do not tune anything after seeing results. Missing: their partner-term mutates only the target chain; we
follow that (partner chain sequence unchanged).

## Not done / caveats
- Not yet run: needs per-mutation scores rerun (our results/skempi_arm.json holds per-complex summaries only).
- Their training/fine-tuning (Megascale, SKEMPI folds) is not reproduced; we compare only the zero-shot form.

## Result (run after the plan was committed at a2fd0e6; scripts/skempi_arm.py gained output-only fields rho_cycle*, scoring untouched; scripts/cycle_analysis.py)
Headline reproduced first (44 complexes, interface delta rho +0.1834 [+0.1151,+0.2527]).
Mean per-complex interface rho with -ddG: subunit +0.066, complex-only +0.249, cycle (complex - subunit) +0.249.
- cycle - complex-only: -0.0005 [-0.0738,+0.0711] (44 complexes, pdb clusters). No gain.
- Frozen falsification clause (interval must exclude a gain of +0.02 for falsification): the interval includes +0.02, so
  Prediction A is NOT falsified but is NOT supported either: the data cannot tell zero from a small gain. Reported as null/inconclusive.
- cycle - subunit: +0.1829 [+0.0700,+0.2945]: the cycle estimator also beats the subunit alone, as expected.
Reading: with the target-chain-only cycle, subtracting the subunit score adds nothing over the complex score alone on
SKEMPI interfaces. The StaB-ddG / Boltzmann-aligned gain from the unbound term was not reproduced in this zero-shot setting
(different filtering, no fine-tuning, our complex = all chains; not a refutation of their results).
Prediction B (Levy-stratified) not run separately; interface subset is the Prediction-B stratum reported above.
