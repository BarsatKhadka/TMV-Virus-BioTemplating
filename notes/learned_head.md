# Can context be made helpful? A learned head, and the baseline that deflates it

§3.6 found recovery rising while Δρ fell: the inverse-folding objective is
misaligned with mutation-effect ranking. SKEMPI supplies 2651 labelled binding
ΔΔG values over 46 complexes, so the question becomes testable — is the
information present but mis-combined?

All evaluation is **per-complex Spearman with grouped 10-fold CV by complex**,
so no complex is ever in train and test together, and the cluster bootstrap is
the one used everywhere else in the paper.

## Pipeline honesty check

Spearman is rank-invariant, so a one-feature linear model must score *exactly*
the raw feature. It does: ridge on the complex log-odds returned **+0.2099**,
bit-identical to the unfitted baseline. The pipeline is not leaking.

## The headline, before the control

```
raw subunit log-odds (zero-shot)   +0.0409 [-0.0251, +0.1079]   not resolved
raw complex log-odds (zero-shot)   +0.2099 [+0.1331, +0.2838]
gbdt, full log-prob vectors        +0.3524 [+0.2899, +0.4107]   delta +0.1425
```

A 68 % relative improvement over the zero-shot likelihood. Reported alone, this
would say "context features make inverse folding substantially better at ΔΔG".

## The control that changes the story

```
identity only (NO structure)       +0.2277 [+0.1617, +0.2919]
complex vector + identity          +0.2946 [+0.2320, +0.3552]
subunit vector + identity          +0.1616 [+0.0848, +0.2372]
BOTH vectors + identity            +0.3189 [+0.2597, +0.3771]
BOTH + difference + identity       +0.3524 [+0.2899, +0.4107]

structure adds over identity alone  +0.0669
subunit context adds over complex   +0.0244
explicit difference term adds       +0.0334
```

**A model given only the substitution identity — which amino acid becomes which,
no coordinates whatsoever — reaches +0.2277 and beats the zero-shot
inverse-folding likelihood (+0.2099).** Most of what the head learns is
substitution propensity: prolines break things, charge reversals at interfaces
cost affinity, glycine is tolerated. None of that needs a structure.

Structure contributes +0.0669 on top. Within that, comparing the two contexts
contributes about +0.058 (+0.0244 from having the subunit vector at all,
+0.0334 from an explicit difference term).

## The honest conclusion

Three statements, in descending order of confidence:

1. **The dominant learnable signal in SKEMPI ΔΔG is amino-acid identity, not
   structure.** Any paper claiming a structural method helps here must clear
   +0.2277, and the zero-shot likelihood does not.
2. **Assembly context does add signal as a feature, and it is small.** The
   subunit/complex comparison is worth roughly +0.058 Spearman — real,
   reproducible under grouped CV, and an order below the identity baseline.
3. **A supervised head on both contexts does beat the zero-shot likelihood**
   (+0.3524 against +0.2099), but this is a different and easier problem: it
   needs ΔΔG labels, whereas the paper's main result is zero-shot. The
   comparison is informative about where information sits, not a drop-in
   replacement.

I nearly reported the +0.1425 as a context result. It is mostly not. The
identity baseline is the single most important number here and it exists only
because the ablation was run.

## What this says about making context helpful

The likelihood is the wrong read-out. The models do extract interface geometry
(§3.4's decoy control proves it) but convert it into p(sequence | structure),
which is not monotone in ΔΔG. Combining both contexts recovers part of the gap.
The remaining headroom is mostly not structural at all, which argues that the
next gain comes from *better targets* (ΔΔG-supervised training) rather than
*more context*.
