# Pre-registered controls: one clean pass, one uninformative test

Run from `scripts/controls.py` against the predictions frozen in
`notes/preregistration.md`.

## Prediction 2 — monomer negative control: **HELD, cleanly**

33 assays whose biological assembly is a monomer.

```
assays with |Delta-rho| > 1e-9 : 0 / 33
VERDICT: HELD
```

Every one reports `no_contacting_neighbour` and Δρ = 0.00000 exactly. The
pipeline builds no context where no assembly exists, so it is not fabricating
the effect measured elsewhere. This was the control that could have invalidated
every Δρ in the study, and it passes without qualification.

## Prediction 1 — isolated-domain control: **not falsified, but uninformative**

```
isolated-domain interface Delta-rho  +0.0460 [-0.0213, +0.1177]   7 clusters
primary set                          +0.0299 [+0.0048, +0.0567]  22 clusters
VERDICT (by the frozen criterion): not falsified
```

**This is not a pass, and reporting it as one would be dishonest.**

The frozen criterion was "positive with a 95 % interval excluding zero". The
interval includes zero, so the criterion does not fire. But the prediction had
a second clause — *reliably below the primary set's +0.0299* — and that clause
**fails**. The point estimate on domains where the assembly was **absent from
the experiment** is **higher** than on the real assemblies.

Two reasons this test came out weak, both structural rather than excuses:

1. **Only 10 of 61 assays scored, and 7 carried interface strata.** Most
   Tsuboyama assays map to PDB entries that *are* the isolated domain — often
   NMR structures of the fragment alone (`2JVD`, `1E0L`, `1TUD`). Those
   correctly report no contacting neighbour and Δρ = 0. That is the curation
   working, but it leaves almost no informative cases.
2. **Many failed on alignment identity** (0.22–0.38). A 37–72 residue domain
   aligned against a full-length oligomer gives poor global identity, and the
   quality filter rejects it — again correct, again costly.

So the design that was described as "the sharpest test available" is, in
practice, **underpowered to the point of being uninformative**: 7 clusters
cannot separate +0.046 from zero or from +0.030.

### What this means for the manuscript

Section 3.2 is **neither confirmed nor refuted** by this control. It must be
reported that way. The honest statement is:

> A control testing whether the interface effect appears on constructs whose
> assembly was absent from the experiment was attempted and proved
> underpowered (7 clusters). Its point estimate was not lower than the primary
> set's, so it provides no reassurance that the effect is assembly-driven
> rather than an artefact of structure selection. A properly powered version
> requires isolated-domain assays whose proteins have genuinely oligomeric
> structures and acceptable alignment identity.

One case worth flagging rather than burying: `SQSTM_MOUSE_Tsuboyama_2023_2RRU`
gives interface Δρ = **+0.0805** on a domain assayed alone. A single assay
proves nothing, but it is exactly the pattern that would appear if the effect
were driven by structure selection rather than by assembly.

### Making it informative

The test is salvageable and should be run before submission:

- Relax the global-identity filter to **local** identity over the aligned
  window, which is the right measure for a domain-to-full-length alignment and
  would rescue most of the 0.22–0.38 rejections.
- Select, among those, only assays whose PDB entry has `oligomeric_count >= 2`
  **and** where the assayed domain sits at a subunit interface in the
  full-length structure — the only configuration where the prediction has
  teeth.

Until then Prediction 1 is recorded as **attempted, underpowered, unresolved**
— not as held.
