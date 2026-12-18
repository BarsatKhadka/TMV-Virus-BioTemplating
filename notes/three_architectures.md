# Three architectures, all resolving the interface effect

MIF (Masked Inverse Folding) was added as a genuine third design after I
established that `sequence-models` installs cleanly and the model is 3.44M
parameters — 40x lighter than ESM-IF1. I had asserted twice that a third
architecture was out of reach; checking rather than repeating the claim showed
otherwise, which is the third time this session that an assertion of
infeasibility did not survive being tested.

## Result, identical 45 SKEMPI complexes

| model | design | neighbours | interface Δρ |
|---|---|---|---|
| ProteinMPNN | message passing | k = 48 | **+0.1834 [+0.1151, +0.2527]** |
| ESM-IF1 | GVP + global attention | k = 30 nominal | **+0.1400 [+0.0882, +0.1915]** |
| MIF | GNN on Cb geometry | k = 20 | **+0.0774 [+0.0067, +0.1519]** |

**All three exclude zero.** They share no training set, no neighbour budget and
no inductive bias beyond operating on backbone coordinates. The interface effect
is a property of the structures.

## Non-interface, the 8c stratum

```
ProteinMPNN  +0.0347   resolved
ESM-IF1      +0.0287   flat
MIF          +0.0234   flat
```

Similar magnitudes, but only ProteinMPNN's resolves. With the four checkpoints
of §3.11, the non-flat non-interface stratum is now **one configuration in six**.

## Effect size orders by neighbour budget

```
k = 20  (MIF)          +0.0774
k = 30  (ESM-IF1)      +0.1400
k = 48  (ProteinMPNN)  +0.1834
```

This is the direction the capacity/displacement account of §3.4 predicts: a
smaller neighbour budget means foreign residues evict more of a residue's own
chain, so less net benefit survives. It is a striking ordering and it must be
read carefully. **Neighbour budget is confounded with every other architectural
difference** — training data, encoder design, chain handling — and three points
cannot separate k from design. MIF additionally carries no chain encoding at
all, so its inter-chain edges are indistinguishable from intra-chain ones and
dihedrals spanning a chain break are computed between non-bonded residues.

The ordering is therefore consistent with the mechanism and is not evidence for
it. Testing k properly means varying k within one architecture, which the
checkpoints cannot do because `num_edges` is fixed by the trained weights.

## Per-complex agreement stays low

```
ProteinMPNN vs ESM-IF1   rho +0.362   sign 33/44
ProteinMPNN vs MIF       rho +0.413   sign 25/44
ESM-IF1     vs MIF       rho +0.367   sign 30/44
```

Against within-architecture checkpoint agreement of +0.690 to +0.770 (§3.11).
Three architectures now agree on the distribution and disagree on which protein,
at the same magnitude as the original pair. The paper's distributional caveat is
confirmed on a third model rather than being an artifact of one comparison.
