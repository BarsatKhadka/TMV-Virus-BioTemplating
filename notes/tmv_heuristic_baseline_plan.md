# Does a no-model heuristic reproduce set 1? — frozen before running

Reviewer attack: set 1 (§3.18) is 79/95 `core`, 52 % charge-introducing, median
rASA 0.11. Perhaps "buried at the interface, hydrophobic → polar/charged" explains
it and the models add nothing.

Heuristic (no model): h(i,a) = Δrasa_i × [KD(wt_i) − KD(a)], Δrasa = rasa_alone −
rasa_complex (burial gained on assembly), KD = Kyte–Doolittle hydropathy. Large h =
a position that becomes buried in the rod and loses hydrophobicity.

Tests (all on the same 2,907 mutations):
 (a) Spearman between h and the model disruption score (mean over models of
     s_sub − s_asm), cluster bootstrap by position, seed 0, 20000 resamples;
 (b) overlap of the top-95 by h with set 1 (95), against the hypergeometric null
     (expected 95·95/2907 = 3.1);
 (c) the fraction of set 1 that h ranks below the median among exposed-to-buried
     positions (what the heuristic misses).

Frozen reading: the models add information beyond the heuristic only if overlap in
(b) is clearly below complete (top-95 overlap < 80 %) AND (a) is below 0.8. Either
outcome is reported: high overlap means set 1 is explained by chemistry and is
retitled "burial-chemistry candidates"; low overlap means the models carry
additional signal, which is still unvalidated.

## Result (appended after the run)
ρ(h, model disruption score) = +0.083 [−0.034, +0.200]. Top-95 by h shares 31/95
(0.326) with set 1 against 3.1 expected by chance (hypergeometric p ≈ 1e-24); set 1's
median h percentile is 0.925. By the frozen rule (overlap < 80 % and ρ < 0.8) the
models carry information beyond the burial-hydrophobicity heuristic, but the
heuristic accounts for roughly a third of set 1 and set 1 sits in the top ~8 % of it,
so "chemically coherent" stands. Caveat: h is zero at every non-interface position,
which produces many ties and makes the all-mutation ρ a weak summary; the overlap is
the more informative number. Still unvalidated experimentally.
