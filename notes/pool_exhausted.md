# The assay pool is exhausted by design, not by accident

ESM-IF1 fails to resolve the interface effect (§3.2c) and the obvious remedy is
more assays. `scripts/_skip_diagnose.py` asks whether any exist, by separating
the six paths through which `benchmark_stratified.run()` returns `None`.

```
over 70 candidates (primary_homomer + secondary_heteromer):

  40  would score
  29  CURATION: identity / coverage / variant-count filters
   1  CURATION: no contacting neighbour
   0  TECHNICAL failures of any kind
```

**No assay is recoverable.** There are no fetch failures, no parse failures, no
mapping exceptions, no interface-classification failures. Every exclusion is a
pre-registered curation criterion operating as specified.

## Why this matters in both directions

*Against the paper:* n = 40 is the ceiling for this pool. ESM-IF1 cannot be
better-powered here, so "a better-powered ESM-IF1 arm" is not work that can be
done with ProteinGym assays mapped to author-assigned assemblies. It needs a
different data source.

*For the paper:* the 40 is principled rather than incidental. A reviewer asking
"why 40 of 70?" gets a complete account with no residue of technical loss, and
the filters were frozen in `notes/preregistration.md` before scoring. The
tempting move — relax `MIN_IDENTITY` or `MIN_FRACTION` until ESM-IF1's interval
clears zero — is available, cheap, and would be fabrication. It is recorded here
as considered and rejected.

## The 29 are not noise either

29 of 70 candidates fail identity, coverage or count. That rate is itself worth
reporting: mapping ProteinGym assays onto author-assigned biological assemblies
fails outright for over 40 % of nominally eligible homomeric and heteromeric
assays. Most are the Tsuboyama isolated-domain constructs and short synthetic
series already characterised in `notes/curation.md`. Anyone building this
benchmark should budget for that attrition rather than discovering it late.

## What is actually left

Strengthening the architecture claim requires a **third model**, not more
assays. ProteinMPNN variants share weights and inductive bias, so they would not
be independent. A genuinely independent third arm (MIF-ST, SaProt, ProstT5)
means a new install and a new scoring path, which is a scoped piece of work
rather than an overnight run.
