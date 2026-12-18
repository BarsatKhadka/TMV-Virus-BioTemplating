# SKEMPI 2.0 arm: the interface effect replicates, six times larger

Pre-registered as prediction 8 at commit `53a2fe1`, before `scripts/skempi_arm.py`
existed. 45 complexes scored, each its own bootstrap cluster.

```
global          +0.1744  [+0.1148, +0.2364]   excludes zero
INTERFACE       +0.1834  [+0.1151, +0.2527]   excludes zero
non-interface   +0.0347  [+0.0117, +0.0622]   excludes zero
paired, within  +0.0740  [+0.0040, +0.1478]   excludes zero, 10/16
```

## Verdicts

**8a CONFIRMED.** Interface Δρ positive, CI clear of zero, 44 clusters.

**8b CONFIRMED** — the risky clause. Predicted > +0.10 on the reasoning that
binding affinity is a property of the complex and cannot be read from a monomer,
whereas fitness is dominated by folding stability that the monomer already
carries. Measured **+0.1834, or 6.1x the fitness arm's +0.0299**, with the CI's
lower bound (+0.1151) also clearing the threshold.

**8c FALSIFIED.** Predicted the non-interface stratum would be flat as it is in
the fitness arm. It is not: +0.0347 [+0.0117, +0.0622] excludes zero. Partner
context measurably helps at non-interface positions too when the endpoint is
binding.

## What 8c's failure means, kept separate from the guessing

The clause failed as written, and that is the record. Two post-hoc readings are
available and neither is tested here: SKEMPI's SUR/INT labels may sit closer to
the interface than ProteinGym's non-interface positions do, since every SKEMPI
structure is a binding complex; or binding ΔΔG at peripheral sites may carry
genuine partner dependence through stability or allostery. Distinguishing them
needs a distance-to-interface analysis that is not in this arm.

Two things temper how much weight the falsification carries:
- the non-interface stratum is thin (17 complexes, median 18 mutations against
  the interface stratum's much larger counts);
- the effect is five times smaller than the interface effect, so the
  *concentration* at interfaces survives even though *exclusivity* does not.

The paired within-complex contrast is the cleanest statement: +0.0740
[+0.0040, +0.1478], interface better in 10 of 16. **The effect is concentrated
at interfaces, not confined to them.** The fitness arm's stronger claim —
non-interface exactly flat — does not generalise to a binding endpoint.

## Why this arm matters most

It is the independent test the ProteinGym pool structurally cannot provide:
different data source, different endpoint, different proteins, different
experimental technique. The objection that the interface effect is an artifact
of ProteinGym curation, of fitness assays, or of author-assigned assemblies is
answered directly.

It also partly repairs what completing ESM-IF1 cost. The effect no longer rests
on one dataset. It still rests on one architecture.

## Checks

`3mzg` returned Δρ of exactly 0.0000 on all three strata. Checked: it has one
contacting chain, so this is a real measurement of no effect rather than a
no-contact artifact, and it is retained. No other complex returned an exact
zero.

Scoring used `unconditional_probs` throughout, so no sequence leak (§3.8) can
enter this arm either.
