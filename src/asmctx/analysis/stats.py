"""Agreement with experiment, and honest uncertainty on it.

The headline quantity is a paired difference in Spearman correlation:

    rho_c   = spearman(score under context c, measured effect)
    drho_c  = rho_c - rho_subunit

Three things make the uncertainty on that harder than it looks, and each has a
specific remedy here.

1. ASSAYS ARE NOT INDEPENDENT.
   ProteinGym's 217 assays cover 186 accessions, and the repeats are not random:
   several assays measure the same protein, and homologues recur. Bootstrapping
   over assays as if they were independent would understate the interval,
   perhaps badly. `cluster_bootstrap` resamples *clusters* (protein, family),
   which is the standard fix and the one a reviewer will expect.

2. THE PAIRING IS THE POINT.
   Both contexts score the same variants of the same protein. Comparing two
   independently-estimated correlations throws that away and inflates the
   variance. Every interval here is computed on the paired difference, with the
   same resampled rows used for both contexts.

3. DILUTION.
   If a fifth of an assay's mutated positions touch an interface, context can
   only move a fifth of the ranks and a global drho is diluted toward zero.
   `stratified_drho` computes the difference within interface strata, which is
   the study's primary endpoint. The global value is reported alongside it, as
   a secondary, because it is what a reader will compare against other work.

One thing this module deliberately does not do is compute a p-value against a
null of "no effect". With a handful of effectively independent systems that
number would be more decorative than informative. Intervals, effect sizes and
the proportion of systems moving in each direction carry the argument.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import stats


@dataclass(frozen=True)
class AssayScores:
    """Scores for one assay under several contexts, aligned to measurements.

    scores: context label -> (n_variants,) model score
    y:      (n_variants,) measured effect
    strata: (n_variants,) optional per-variant label, e.g. interface class
    cluster: grouping key for the cluster bootstrap (protein or family)
    """

    assay_id: str
    y: np.ndarray
    scores: dict[str, np.ndarray]
    strata: np.ndarray | None = None
    cluster: str = ""
    meta: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        n = len(self.y)
        for label, s in self.scores.items():
            if len(s) != n:
                raise ValueError(
                    f"{self.assay_id}: context {label!r} has {len(s)} scores "
                    f"for {n} measurements"
                )
        if self.strata is not None and len(self.strata) != n:
            raise ValueError(f"{self.assay_id}: strata length != n variants")


def spearman(x: np.ndarray, y: np.ndarray) -> float:
    """Spearman rho, NaN-safe. Returns nan when it is not estimable."""
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3:
        return float("nan")
    xs, ys = x[ok], y[ok]
    if np.all(xs == xs[0]) or np.all(ys == ys[0]):
        return float("nan")
    return float(stats.spearmanr(xs, ys).statistic)


def drho(a: AssayScores, context: str, baseline: str = "sub") -> float:
    return spearman(a.scores[context], a.y) - spearman(a.scores[baseline], a.y)


def paired_variant_bootstrap(
    a: AssayScores,
    context: str,
    baseline: str = "sub",
    *,
    n_boot: int = 2000,
    seed: int = 0,
) -> tuple[float, float, float]:
    """Within-assay interval on drho, resampling variants.

    The same resampled variant indices score both contexts, so the pairing is
    preserved and only the difference is bootstrapped.

    This quantifies "how sure are we about this assay", not "does this
    generalise". For the latter see `cluster_bootstrap`.
    """
    rng = np.random.default_rng(seed)
    n = len(a.y)
    obs = drho(a, context, baseline)
    out = np.empty(n_boot)
    sc, sb, y = a.scores[context], a.scores[baseline], a.y
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        out[b] = spearman(sc[idx], y[idx]) - spearman(sb[idx], y[idx])
    lo, hi = np.nanpercentile(out, [2.5, 97.5])
    return obs, float(lo), float(hi)


def cluster_bootstrap(
    assays: list[AssayScores],
    context: str,
    baseline: str = "sub",
    *,
    n_boot: int = 5000,
    seed: int = 0,
) -> dict:
    """Across-assay interval on mean drho, resampling clusters not assays.

    Assays sharing a cluster key (same protein, or same family) move together
    in every resample. With many assays on few proteins this widens the
    interval substantially -- correctly so, because the effective sample size
    is the number of distinct systems, not the number of assays.
    """
    rng = np.random.default_rng(seed)
    per = np.array([drho(a, context, baseline) for a in assays])
    keys = [a.cluster or a.assay_id for a in assays]
    uniq = sorted(set(keys))
    by_cluster = {k: np.flatnonzero([kk == k for kk in keys]) for k in uniq}

    obs = float(np.nanmean(per))
    boots = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.choice(len(uniq), len(uniq), replace=True)
        idx = np.concatenate([by_cluster[uniq[p]] for p in pick])
        boots[b] = np.nanmean(per[idx])
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])

    finite = per[np.isfinite(per)]
    return {
        "context": context,
        "baseline": baseline,
        "mean_drho": obs,
        "ci_low": float(lo),
        "ci_high": float(hi),
        "n_assays": len(assays),
        "n_clusters": len(uniq),
        "n_improved": int((finite > 0).sum()),
        "n_worsened": int((finite < 0).sum()),
        "median_drho": float(np.nanmedian(per)),
        "per_assay": {a.assay_id: float(d) for a, d in zip(assays, per)},
    }


def cluster_bootstrap_values(
    values: list[float],
    clusters: list[str],
    *,
    n_boot: int = 5000,
    seed: int = 0,
) -> dict:
    """Cluster bootstrap over already-computed per-assay statistics.

    `cluster_bootstrap` requires every assay to share a context label, which
    fails the moment assays have different neighbourhood sizes -- a 60-mer
    capsid has 'asm:8' where a dimer has 'asm:1'. Comparing "each assay's
    largest available neighbourhood" is the meaningful comparison, so the
    per-assay value is computed first and resampled here.
    """
    rng = np.random.default_rng(seed)
    v_all = np.asarray(values, dtype=float)
    cl_all = list(clusters)

    # Drop non-finite entries before forming clusters, rather than relying on
    # nanmean later. A cluster whose every value is NaN would otherwise still
    # be resampled and contribute nothing, so that draw would silently rest on
    # fewer clusters than intended -- and when a draw selected only such
    # clusters, nanmean of an empty slice returned NaN with a warning.
    keep = np.isfinite(v_all)
    v = v_all[keep]
    cl = [c for c, k in zip(cl_all, keep) if k]

    uniq = sorted(set(cl))
    by = {k: np.flatnonzero([c == k for c in cl]) for k in uniq}
    if not uniq:
        nan = float("nan")
        return {"mean": nan, "median": nan, "ci_low": nan, "ci_high": nan,
                "n": 0, "n_clusters": 0,
                "n_improved": 0, "n_worsened": 0, "n_unchanged": 0}

    # v holds only finite values now, so plain mean/percentile are correct and
    # a NaN appearing here would be a real bug rather than missing data.
    boots = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.choice(len(uniq), len(uniq), replace=True)
        idx = np.concatenate([by[uniq[p]] for p in pick])
        boots[b] = v[idx].mean()
    lo, hi = np.percentile(boots, [2.5, 97.5])
    finite = v
    return {
        "mean": float(v.mean()),
        "median": float(np.median(v)),
        "ci_low": float(lo),
        "ci_high": float(hi),
        "n": len(v),
        "n_clusters": len(uniq),
        "n_improved": int((finite > 0).sum()),
        "n_worsened": int((finite < 0).sum()),
        "n_unchanged": int((finite == 0).sum()),
    }


def stratified_drho(
    a: AssayScores,
    context: str,
    baseline: str = "sub",
    *,
    min_n: int = 10,
) -> dict[str, dict]:
    """drho computed separately within each stratum. The primary endpoint.

    Strata with fewer than `min_n` usable variants are reported with their count
    and a nan rather than dropped silently -- a stratum vanishing is itself
    information about the assay, and hiding it would bias which systems appear
    to carry the effect.
    """
    if a.strata is None:
        raise ValueError(f"{a.assay_id} has no strata assigned")

    out: dict[str, dict] = {}
    for s in sorted(set(a.strata.tolist())):
        m = a.strata == s
        n = int(m.sum())
        if n < min_n:
            out[str(s)] = {"n": n, "drho": float("nan"), "reason": "too_few"}
            continue
        sub = AssayScores(
            assay_id=f"{a.assay_id}|{s}",
            y=a.y[m],
            scores={k: v[m] for k, v in a.scores.items()},
            cluster=a.cluster,
        )
        out[str(s)] = {
            "n": n,
            "drho": drho(sub, context, baseline),
            "rho_baseline": spearman(sub.scores[baseline], sub.y),
            "rho_context": spearman(sub.scores[context], sub.y),
        }
    return out


def dilution_factor(a: AssayScores, interface_strata=("support", "core", "rim")) -> float:
    """Fraction of measured variants that sit at an interface.

    The quantity that decides whether a global drho can show anything at all.
    An assay where this is 0.05 cannot move its global correlation much however
    real the effect, and should be read through its strata or not at all.
    """
    if a.strata is None:
        return float("nan")
    return float(np.isin(a.strata, interface_strata).mean())
