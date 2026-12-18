# Cross-architecture replication, restored where power suffices

§3.2c withdrew the claim that the interface effect replicates across
architectures: on ProteinGym, ESM-IF1's interface interval was
[−0.0025, +0.0626] — zero inside. The SKEMPI arm, where the effect is six times
larger, tests whether that was disagreement or underpowering.

## Both architectures resolve it on SKEMPI

| stratum | ProteinMPNN | ESM-IF1 |
|---|---|---|
| global | +0.1744 [+0.1148, +0.2364] | **+0.1237 [+0.0742, +0.1707]** |
| **interface** | **+0.1834 [+0.1151, +0.2527]** | **+0.1400 [+0.0882, +0.1915]** |
| non-interface | +0.0347 [+0.0117, +0.0622] | +0.0287 [−0.0128, +0.0722] flat |

Identical 45 complexes, 44 interface clusters each. **Both intervals exclude
zero.** Point estimates differ by 0.0435 — not the 0.0008 agreement seen on
ProteinGym, but both clearly positive with heavily overlapping intervals.

## It was power, and the numbers say so

```
                      ESM-IF1 interface   interval width   effect / width
ProteinGym            +0.0290             0.0651           0.45
SKEMPI                +0.1400             0.1049           1.38
```

ESM-IF1's interval is **wider** on SKEMPI (0.105 against 0.065), so it did not
become a better-behaved model. The effect is simply five times larger, and the
ratio of effect to interval width goes from 0.45 to 1.38. A positive estimate
with zero inside, on an effect it could not resolve, is what underpowering looks
like — and that is what §3.2c reported.

## The restored claim, stated carefully

**The interface effect replicates across two unrelated architectures where
statistical power suffices.** On ProteinGym, ProteinMPNN resolves it and ESM-IF1
is underpowered at an effect/width ratio of 0.45. On SKEMPI, both resolve.

What is *not* restored: ProteinGym's own cross-architecture claim. That arm's
ESM-IF1 interval includes zero and §3.2c stands as written. The replication is
demonstrated on the binding arm, not retrospectively recovered on the fitness
arm.

## Two further things this settles

**8c was a ProteinMPNN weight-set artifact.** ESM-IF1's non-interface stratum is
flat (+0.0287, CI containing zero), as are three of the four ProteinMPNN
checkpoints. The resolved +0.0347 under `v_48_020` is now one configuration in
five. 8c remains falsified in its frozen wording, but nothing beyond that single
weight set supports a non-flat non-interface stratum.

**Per-complex disagreement is confirmed architectural.** Interface Δρ correlates
between the architectures at ρ = +0.362 on SKEMPI, against +0.393 on ProteinGym
— essentially unchanged despite a five-fold larger effect and both arms now
resolving. Within-architecture checkpoint agreement is +0.690 to +0.770. The
models agree on the *distribution* and not on *which protein*, and that holds
whether or not the effect is large enough for both to resolve. The caveat is
structural, not a power artifact.
