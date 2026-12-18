# The interface effect does not depend on the checkpoint; the 8c signal does

ProteinMPNN ships soluble-trained weights — membrane proteins excluded from
training — alongside the vanilla set used throughout the paper. Re-running the
whole SKEMPI arm under that checkpoint tests whether the effect is a property
of the structures or of the particular model that scored them.

**This is a weight-set robustness check, not a third architecture, and is not
claimed as one.** Both checkpoints are ProteinMPNN: same message-passing graph,
same k = 48, same inductive bias.

| stratum | vanilla | soluble | difference | per-complex ρ |
|---------|---------|---------|------------|---------------|
| global | +0.1744 | +0.1918 | 0.0174 | +0.786 (38/45) |
| **interface** | **+0.1834** | **+0.1863** | **0.0029** | **+0.770 (34/44)** |
| non-interface | +0.0347 | +0.0100 | 0.0247 | +0.443 (10/17) |

Soluble checkpoint intervals: global [+0.1317, +0.2550], interface
[+0.1147, +0.2607], non-interface [−0.0084, +0.0305].

## Three findings

**1. The interface effect is robust to training data.** The two checkpoints,
trained on different datasets, land **0.0029 apart** and agree per complex at
ρ = +0.770 with 34 of 44 signs matching. The effect is a property of the
structures, not of a checkpoint.

**2. The 8c-falsifying signal is not robust.** Under the soluble checkpoint the
non-interface stratum is **flat** — +0.0100 [−0.0084, +0.0305], CI containing
zero — which is what prediction 8c predicted. Per-complex agreement in that
stratum is only ρ = +0.443 with 10 of 17 signs matching, barely better than
chance.

**8c remains falsified.** The pre-registration named the default checkpoint and
the analysis was frozen; a second checkpoint is a robustness check, not a
do-over, and the criterion is not rewritten because a later run was kinder. What
can be said is that the falsifying signal is weak and checkpoint-dependent,
which together with the distance analysis (confined within 12 Å) makes it a
marginal proximity effect rather than a phenomenon.

**3. Per-complex disagreement is architectural, not noise.** This is the useful
inference. Agreement between checkpoints of the *same* architecture is ρ = +0.770;
agreement between ProteinMPNN and ESM-IF1 (§3.2c) is ρ = +0.393. Since the
former bounds how much per-complex variation is attributable to training
randomness and data, the gap locates the remaining disagreement in the
architecture itself. The paper's standing caveat — that the result is
distributional rather than per-protein — is therefore specifically about
architecture, not about model noise.

## What it does not show

Nothing here makes the effect architecture-independent. Completing ESM-IF1
withdrew that claim and this does not restore it: both checkpoints share the
capped 48-neighbour graph, so both share whatever bias that imposes. A genuine
third architecture remains the open item.


---

# Extended to four checkpoints

Two further vanilla checkpoints differing in training noise (0.02 A and 0.30 A
backbone perturbation against the default's 0.20 A) were run over the same 45
complexes.

| checkpoint | interface | non-interface |
|---|---|---|
| v_48_002 (0.02 A) | +0.2034 [+0.1319, +0.2757] | +0.0041 flat |
| v_48_020 (default) | +0.1834 [+0.1151, +0.2527] | +0.0347 **resolved** |
| v_48_030 (0.30 A) | +0.1729 [+0.1003, +0.2441] | -0.0112 flat |
| soluble_020 | +0.1863 [+0.1147, +0.2607] | +0.0100 flat |

**Interface: robust.** All four resolve; the spread of means is 0.0305 and every
interval overlaps every other heavily.

**Non-interface: the 8c signal is one checkpoint in four.** Only the
pre-registered default resolves; the other three give +0.0041, -0.0112 and
+0.0100. 8c stays falsified - the criterion named that checkpoint and is not
rewritten - but the falsifying signal is now shown to be an artifact of a single
weight set rather than a property of binding data.

## The architectural-vs-noise inference, now on six pairs

```
v_48_002 vs v_48_020      rho +0.736   sign 38/44
v_48_002 vs v_48_030      rho +0.690   sign 35/44
v_48_002 vs soluble_020   rho +0.751   sign 34/44
v_48_020 vs v_48_030      rho +0.745   sign 34/44
v_48_020 vs soluble_020   rho +0.770   sign 34/44
v_48_030 vs soluble_020   rho +0.741   sign 34/44

within-architecture:  min +0.690, median +0.743, max +0.770
cross-architecture (ProteinMPNN vs ESM-IF1):      +0.393
```

**Every within-architecture pair exceeds the cross-architecture figure**, and the
within-architecture minimum (+0.690) sits far above it. Training data and noise
level therefore account for at most a small part of the per-complex
disagreement; the rest is the architecture. The paper's standing caveat is a
statement about architecture, established on six pairs rather than one.

## A free prediction, confirmed

Effect size is monotone in training noise:

```
0.02 A -> +0.2034
0.20 A -> +0.1834
0.30 A -> +0.1729
```

A checkpoint trained to tolerate larger coordinate perturbation is less
sensitive to the geometric detail that assembly context supplies, so the context
benefit shrinks. This was not predicted in advance and rests on three points, so
it is suggestive rather than established - but the direction is what a
geometry-dependent mechanism requires, and it is the opposite of what a
dataset-composition artifact would produce.
