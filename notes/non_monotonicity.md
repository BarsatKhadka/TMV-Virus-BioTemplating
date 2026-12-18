# Non-monotonicity, tested properly

From `scripts/large_assemblies.py` (ProteinMPNN, unconditional). Eight systems,
each with ≥ 4 contacting neighbours — the only configuration in which the
question is answerable. Seven of the eight are the ProteinGym homomer assays
with ≥ 6 subunits; TMV is the reference the prediction came from.

| PDB | nb | baseline | peak k | peak Δ | final Δ | decline | monotone |
|-----|----|----------|--------|--------|---------|---------|----------|
| 6sae TMV | 6 | 41.2 % | 2 | +11.76 % | +10.46 % | 1.31 % | **No** |
| 6e9d AAV2 capsid | 7 | 39.2 % | 7 | +8.43 % | +8.43 % | 0.00 % | **No** |
| 5kua pilin filament | 8 | 21.7 % | 6 | +5.59 % | +4.97 % | 0.62 % | **No** |
| 6ezm HIS7 | 5 | 37.3 % | 4 | +2.83 % | +2.36 % | 0.47 % | **No** |
| 9euu α-synuclein | 8 | 32.8 % | 7 | +11.48 % | +11.48 % | 0.00 % | Yes |
| 9r5x amidase | 4 | 46.5 % | 4 | +6.76 % | +6.76 % | 0.00 % | **No** |
| 1xxa ArgR | 4 | 40.8 % | 4 | +16.90 % | +16.90 % | 0.00 % | Yes |
| 2cge Hsp90 | 5 | 44.2 % | 4 | +2.22 % | +2.22 % | 0.00 % | **No** |

## What is supported, and how strongly

**Contact density predicts the gain. ρ = +0.624, p = 2.8 × 10⁻⁶, n = 47 steps.**
This is now measured on the actual benchmark systems rather than PDB proxies,
and it is the strongest claim in the project. Together with the earlier
independent run (ρ = +0.737, p = 0.003, n = 14 on symmetry-selected systems),
the relationship has reproduced on two disjoint sets.

**The response is non-monotone: 6 of 8 systems.** Nine individual
neighbour-additions *reduced* recovery, spread across six systems:

| system | k | step |
|--------|---|------|
| 6sae | 3 | −1.31 % |
| 6sae | 5 | −1.31 % |
| 5kua | 3 | −1.24 % |
| 5kua | 7 | −0.62 % |
| 6ezm | 2 | −0.47 % |
| 6ezm | 5 | −0.47 % |
| 2cge | 2 | −0.49 % |
| 9r5x | 2 | −0.29 % |
| 6e9d | 1 | −0.20 % |

Adding a genuine, biologically real neighbouring subunit makes the model worse
in six of eight large assemblies. That is the capacity account's cost side,
and it is not a TMV peculiarity.

## What is NOT supported — the claim has to be weakened

TMV suggested a strong reading: that the full assembly is substantially worse
than a partial one. Across eight systems that does not hold.

**Median decline from peak to full shell: 0.00 %. Maximum: 1.31 % (TMV).**

And only two contexts anywhere scored *below* the isolated subunit, both
marginally: 6e9d at k=1 (−0.20 %) and 2cge at k=2 (−0.49 %).

So the honest statement is narrower than the TMV result implied:

> Adding neighbours in order of proximity produces local declines in most
> large assemblies, and individual neighbours frequently hurt. But the full
> contacting shell usually lands at or very near the optimum, so "include
> everything" is rarely far wrong — it is simply not guaranteed to be right,
> and which neighbours pay is predictable in advance from contact density.

That is a weaker claim than "the biological assembly is the wrong input", and
it is the one the data supports. TMV's ESM-IF1 result (full shell 1.42 % *below*
the isolated subunit) remains the strongest negative observed and is
model-specific; the ESM-IF1 run across these eight systems is what will show
whether that generalises.

## Incidental observations worth following up

**5kua baseline recovery is 21.7 %**, far below every other system and below
ProteinMPNN's usual 40–50 %. Type IV pilin has a long N-terminal helix that is
only packed within the filament, so an isolated subunit is a fold the model
cannot read. This is the clearest case in the set of a protein whose structure
is *defined* by its assembly — and it is the closest structural analogue to TMV
in the whole benchmark.

**1xxa gains +16.90 %**, the largest in the set, on a 71-residue domain in a
hexamer. Small domain, large relative interface.

**8kf4 was skipped**: its chain is 34 residues, below the script's 50-residue
floor. Amyloid-β is legitimately that short and the floor should be lowered to
include it rather than silently dropping a benchmark system.
