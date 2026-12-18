# Varying the neighbour budget inside one architecture — frozen before running

§3.12 reports that interface Δρ orders by neighbour budget across three
architectures (k = 20, 30, 48 → +0.077, +0.140, +0.183) and says the ordering
cannot be tested within one architecture because `num_edges` is fixed. **That
was wrong.** In ProteinMPNN k is only the size of the nearest-neighbour cut; no
weight depends on it, so one checkpoint can be run at several k.

## Design
`v_48_020`, unconditional, SKEMPI complexes as in `skempi_arm.py`, k ∈
{16, 24, 32, 48}. k = 64 is excluded: the weights were never trained above 48.

## Prediction (frozen)
The displacement account says foreign residues evict a residue's own-chain
neighbours when the graph is capped, so a smaller k should leave less net
benefit from context.

> **Predicted:** interface Δρ at k = 16 is below interface Δρ at k = 48, with the
> cluster-bootstrap interval on the paired difference (k = 48 minus k = 16)
> excluding zero.
>
> **Falsified if:** the difference is ≤ 0, or its interval includes zero.

## Stated in advance
- Running below the training k is off-distribution. The model may degrade for
  reasons unrelated to context, so absolute ρ at small k is not interpreted;
  only the *difference between contexts at the same k* (Δρ) is, since both
  contexts are degraded equally.
- A pass supports the mechanism within one architecture. It does not make the
  cross-architecture ordering a mechanistic result, because that ordering
  remains confounded.
- Result is reported whatever it shows.

## Result (appended after the run)

Prediction **confirmed**: k=48 minus k=16 = +0.0986 [+0.0280, +0.1701], higher at
48 in 28/44 complexes. Interface Δρ by k: +0.0848, +0.1010, +0.1497, +0.1834.
The k=48 run reproduces the headline +0.1834 to four decimals.

It does not isolate displacement: truncating the graph removes all neighbour
information, so a monotone rise is also what simple loss of context predicts.
Separating the two would need the amount of context held fixed while its
composition changes.

## Replication on ProteinGym — frozen before running

The SKEMPI sweep above is one dataset. The same test is registered for the
ProteinGym arm (the 40 analysed assays, `v_48_020`, unconditional), k = 16
against the existing k = 48 results in `results/benchmark_combined.json`.

> **Predicted:** interface Δρ at k = 16 is below that at k = 48, paired by assay,
> cluster bootstrap seed 0, 20000 resamples.
>
> **Falsified if:** the paired difference (k48 − k16) has a negative point
> estimate. A positive estimate whose interval includes zero is reported as
> **underpowered, not as a replication**, and not as a failure.

Power is stated in advance as low: the ProteinGym interface effect is +0.030
against +0.183 on SKEMPI, so a difference between k values is a fraction of that
on 32 clusters. A resolved result would be a genuine out-of-sample confirmation;
an unresolved positive one would be uninformative and will be reported as such.
