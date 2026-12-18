# Context response on TMV: both models are non-monotone

From `scripts/context_response.py` and `scripts/context_robustness.py`.
No assay data involved — the readout is native sequence recovery, which asks
whether a model *uses* the neighbouring subunits rather than merely reacts to
them.

## Result

Mean over 6 interior target chains with complete six-neighbour shells.
Both models are bitwise deterministic, so there is no run-to-run noise.

| k | chains | ProteinMPNN Δrecovery | ESM-IF1 Δrecovery | chains improved (MPNN / IF1) |
|---|--------|----------------------|-------------------|------------------------------|
| 0 | 1      | —                    | —                 | baseline                     |
| 1 | 2      | +6.21 %              | +0.54 %           | 6/6 · 4/6                    |
| 2 | 3      | **+11.76 %**         | **+1.96 %**       | 6/6 · 6/6                    |
| 4 | 5      | +11.11 %             | +0.87 %           | 6/6 · 5/6                    |
| 6 | 7      | +10.46 %             | **−1.42 %**       | 6/6 · **0/6**                |

Absolute recovery: ProteinMPNN 41.2 % → 52.9 % peak; ESM-IF1 52.5 % → 54.5 %
peak. The ESM-IF1 baseline matches the ~51 % single-chain recovery reported by
Hsu et al., so the pipeline is calibrated against a published number.

**Neither model improves monotonically. 0/6 chains in either model.**
Both peak at k = 2 (ProteinMPNN 6/6, ESM-IF1 5/6). ESM-IF1 at the full shell is
worse than the isolated subunit in **every** chain tested.

## Which neighbours help, and which hurt

The peak at k = 2 is not an arbitrary number. From `notes/tmv_topology.md`, the
neighbours enter in a fixed order, and k = 2 is exactly the two **lateral**
partners — the axial ones are still outside:

| step | neighbours added | Δop | contacts each | contacts per residue added | ΔΔrecovery (MPNN) |
|------|------------------|-----|---------------|----------------------------|-------------------|
| k=2  | lateral pair     | ±1  | 231           | **1.51**                   | +11.76 %          |
| k=4  | axial pair       | ±16 | 77            | 0.50                       | −0.65 %           |
| k=6  | axial pair       | ±17 | 23            | **0.15**                   | −0.65 %           |

Each neighbour chain adds the same 153 residues, but they do not carry the same
information. The tight lateral interface delivers 1.51 contacts per added
residue and buys a large gain. The axial partners deliver 0.50 and 0.15 — and
each *costs* recovery.

This is the capacity account making a quantitative prediction and the data
agreeing: a neighbour chain consumes k-NN slots in proportion to the residues it
contributes, but repays only in proportion to the contacts it makes. Below some
information density per slot, a genuine, biologically real neighbour is a net
loss. **"Use the biological assembly" is not a safe default.**

## Two channels behave differently

Mean absolute per-residue log-prob shift, split by whether a residue has any
foreign neighbour inside its own k-NN graph:

| model | k | direct | indirect | ratio |
|-------|---|--------|----------|-------|
| ProteinMPNN | 1 | 0.288 | 0.048 | 6.0× |
| ProteinMPNN | 2 | 0.384 | 0.064 | 6.0× |
| ESM-IF1     | 1 | 1.093 | 0.384 | 2.8× |
| ESM-IF1     | 2 | 1.330 | 0.548 | 2.4× |

The direct channel dominates in both, but far less so in ESM-IF1. That fits the
architectures: ProteinMPNN is local message passing over a k-NN graph, whereas
ESM-IF1 puts a Transformer encoder with global attention on top of its GVP
graph, so context reaches distant residues without needing graph slots. It also
predicts ESM-IF1 should be *less* capacity-limited than ProteinMPNN — which
makes its larger relative degradation at k = 6 the more interesting puzzle, and
a thing to explain rather than report.

## What this does not establish

**These six chains are not six independent samples.** They are symmetry copies
from one helix, and the ProteinMPNN standard deviation of exactly 0.00 % at
k ≥ 2 proves it — interior subunits are structurally identical. Effective n is
close to 1. TMV remains a single system.

**Recovery is not assay agreement.** A model can recover the native residue
better while ranking mutants no better. The benchmark join is what tests that,
and nothing here substitutes for it.

What the result does justify is a sharp, pre-registered hypothesis to carry
into the benchmark: *the benefit of a neighbour chain scales with its contact
density per residue contributed, and turns negative below a threshold.* That is
falsifiable on ProteinGym, and it was derived before the assay data was touched.
