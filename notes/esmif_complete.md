# ESM-IF1 completed at 40/40, and it withdraws the replication claim

The four outstanding assays were scored. They changed the verdict.

## Head-to-head, identical 40 assays

| | ProteinMPNN | ESM-IF1 |
|---|---|---|
| global | +0.0049 [−0.0023, +0.0131] | +0.0114 [−0.0089, +0.0397] |
| **interface** | **+0.0299 [+0.0050, +0.0567]** | +0.0290 [−0.0025, +0.0626] |
| non-interface | −0.0012 [−0.0034, +0.0011] | −0.0015 [−0.0084, +0.0049] |
| **paired** | **+0.0341 [+0.0061, +0.0638]** | +0.0250 [−0.0012, +0.0514] |
| interface better in | 22/34 | **16/34** |

Point estimates differ by **0.0008** at interfaces. Every ESM-IF1 interval
includes zero.

## What changed, and what I got wrong

At 36 assays ESM-IF1 read interface +0.0357 **[+0.0011, +0.0728]** and paired
+0.0282 **[+0.0003, +0.0559]** — both excluding zero by a margin of 0.001 and
0.0003 respectively. On that basis the manuscript said the result replicated
across architectures, and the limitations section predicted the remaining four
assays "would change n by at most four."

They changed the verdict. Both intervals now cross zero. A lower bound of
+0.0003 was never evidence of anything; I treated a razor-thin exclusion as a
replication, which is precisely the error the pre-registration was supposed to
prevent, and the four missing assays were listed as a coverage footnote rather
than as the open question they actually were.

## The honest reading

ESM-IF1 **corroborates the magnitude and does not establish the effect**. Two
models sharing no architecture, training set or inductive bias beyond backbone
coordinates land 0.0008 apart on the interface estimate, with matching global
nulls and matching flat non-interface strata. That agreement is real and worth
reporting. But ESM-IF1's intervals are about twice as wide on the same
clusters, and its paired endpoint favours interfaces in 16 of 34 assays — at
chance.

The width is consistent with the architecture note already in the paper:
ESM-IF1 was trained on single chains and receives complexes as padded
concatenations, so its context responses are noisier. §3.7 measured the same
thing from the other direction (33 contexts below baseline, to −13.0% on the
pilin filament).

## Consequence

The paper now rests its primary claim on **ProteinMPNN alone**, with ESM-IF1 as
corroboration of magnitude. That is a weaker paper than the one I described an
hour ago, and it is the one the data supports. A third architecture, or a
better-powered ESM-IF1 arm, is what would make "architecture-independent"
sayable.

Per-assay agreement also fell slightly on completion: ρ = +0.393 (was +0.422),
sign agreement 20/38 (was 19/34). The effect remains distributional, not
per-protein.
