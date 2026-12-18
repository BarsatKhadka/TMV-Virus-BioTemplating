# Prediction 6: the interface effect requires the correct geometry

Frozen at commit 5d94644 before `scripts/decoy_control.py` existed. Run once.

## Result

36 assays, 31 clusters, ProteinMPNN. Target chain bit-identical across all
three scorings.

| scoring | interface Δρ | 95 % CI | excludes 0 |
|---------|--------------|---------|------------|
| **native** neighbours | **+0.0386** | [+0.0154, +0.0628] | **yes** |
| **decoy** (rotated) | −0.0057 | [−0.0176, +0.0046] | no |
| **native − decoy** (paired) | **+0.0443** | **[+0.0218, +0.0679]** | **yes** |

native > decoy in **27 of 36** assays.

**VERDICT: HELD.**

## What this rules out

The strongest alternative explanation for manuscript §3.2 was that a
capped-neighbour-graph model responds to the mere *presence* of foreign
backbone near the target — in which case the finding would be about model input
statistics, not about assembly, and would not generalise to anything.

The decoy holds constant the number of foreign residues, their composition,
each neighbour's internal geometry, and its distance from the target centroid.
It changes only which face is presented. The benefit disappears: −0.0057, an
interval covering zero, and a slightly negative point estimate consistent with
the pre-registered secondary expectation that a non-physical neighbour misleads
rather than informs.

So the interface effect is **specific to the native geometry**. That is the
question a reviewer would ask first, and it now has a pre-registered answer.

## The caveat, which was stated in advance and does bite

Mean closest heavy-atom approach: **native 3.2 Å, decoy 0.9 Å.**

0.9 Å is not a contact, it is atoms occupying the same space. The decoys are
sterically impossible. The control therefore does **not** cleanly separate two
explanations:

1. the benefit requires the *correct interface* (the intended reading), and
2. the benefit merely requires a *physically possible* structure, with the
   decoy destroyed by clashes rather than by being non-native.

Both are consistent with the data. The result rules out "any nearby foreign
backbone helps", which was the live worry, but it does not establish
interface-specificity against the weaker alternative of
structural-plausibility.

This was written into the pre-registration before the run, and it is reported
rather than quietly dropped. **§3.2 may be stated as requiring correct
geometry; it may not yet be stated as requiring the correct interface
specifically.**

## The refinement that would separate them

A clash-free decoy: rotate as now, then translate the neighbour radially
outward until its minimum heavy-atom distance to the target matches the native
value (~3.2–4 Å). That preserves composition, count and contact distance while
still presenting a non-native face, and removes steric impossibility as a
confound. If the benefit still vanishes, interface-specificity is established.

Worth running before submission; it is cheap, reuses this script, and would
convert a good control into a decisive one.
