"""Tests for the bootstrap that produces the paper's headline interval.

The central claim -- interface Delta-rho = +0.0299 [+0.0048, +0.0567] -- is
whatever `cluster_bootstrap_values` returns. It was written mid-analysis and
the result was reported before it had a single test. These are the checks that
should have come first.

The properties tested are the ones that would silently corrupt the result:
resampling the wrong axis, mishandling NaN, or ignoring cluster structure --
each of which produces a plausible interval rather than an error.
"""

from __future__ import annotations

import numpy as np
import pytest

from asmctx.analysis.stats import cluster_bootstrap_values


def test_point_estimate_is_the_plain_mean():
    """Resampling must not shift the centre."""
    v = [0.1, -0.2, 0.3, 0.05, -0.15, 0.22]
    out = cluster_bootstrap_values(v, [f"c{i}" for i in range(len(v))])
    assert out["mean"] == pytest.approx(float(np.mean(v)))
    assert out["median"] == pytest.approx(float(np.median(v)))


def test_interval_brackets_the_mean():
    v = [0.02, 0.05, 0.01, 0.07, 0.03, 0.06, 0.04, 0.05]
    out = cluster_bootstrap_values(v, [f"c{i}" for i in range(len(v))])
    assert out["ci_low"] < out["mean"] < out["ci_high"]


def test_clustering_widens_the_interval():
    """The reason the paper resamples proteins and not assays.

    Same 24 numbers. As 24 independent clusters the interval reflects 24
    observations; as 3 clusters of 8 correlated repeats it must reflect 3.
    Treating repeated assays of one protein as independent would make the
    interval too narrow and could manufacture significance.
    """
    rng = np.random.default_rng(0)
    base = [0.00, 0.05, 0.10]
    v, tight, loose = [], [], []
    for i, b in enumerate(base):
        for j in range(8):
            v.append(b + rng.normal(0, 0.002))
            tight.append(f"c{i}")          # 3 clusters
            loose.append(f"c{i}_{j}")      # 24 clusters

    few = cluster_bootstrap_values(v, tight, n_boot=4000)
    many = cluster_bootstrap_values(v, loose, n_boot=4000)

    assert few["n_clusters"] == 3
    assert many["n_clusters"] == 24
    width_few = few["ci_high"] - few["ci_low"]
    width_many = many["ci_high"] - many["ci_low"]
    assert width_few > 2 * width_many, (
        f"clustered interval {width_few:.4f} should be much wider than "
        f"unclustered {width_many:.4f}")


def test_nan_values_are_dropped_not_propagated():
    """A NaN assay must not turn the whole interval into NaN."""
    v = [0.1, float("nan"), 0.2, 0.15, float("nan"), 0.12]
    out = cluster_bootstrap_values(v, [f"c{i}" for i in range(len(v))])
    assert np.isfinite(out["mean"])
    assert np.isfinite(out["ci_low"]) and np.isfinite(out["ci_high"])
    assert out["mean"] == pytest.approx(np.mean([0.1, 0.2, 0.15, 0.12]))


def test_counts_exclude_nan_and_sum_correctly():
    v = [0.1, -0.2, 0.0, float("nan"), 0.3]
    out = cluster_bootstrap_values(v, [f"c{i}" for i in range(len(v))])
    assert out["n_improved"] == 2      # 0.1, 0.3
    assert out["n_worsened"] == 1      # -0.2
    assert out["n_unchanged"] == 1     # 0.0
    assert out["n_improved"] + out["n_worsened"] + out["n_unchanged"] == 4


def test_interval_has_approximately_nominal_coverage():
    """The property that makes a 95 % interval mean anything.

    An earlier version of this test drew ONE null sample and asserted its
    interval covered zero. That is not a property of the method: with 40
    draws a sample mean lands ~3 SE from zero often enough, and seed 7 does
    exactly that, so the interval correctly excluded zero and the test failed
    for being wrong. Coverage is a statement about repeated sampling, so it
    has to be measured over repeated samples.
    """
    hits = 0
    trials = 240
    for s in range(trials):
        rng = np.random.default_rng(s)
        v = rng.normal(0.0, 0.05, 40).tolist()
        out = cluster_bootstrap_values(v, [f"c{i}" for i in range(40)],
                                       n_boot=600, seed=s)
        if out["ci_low"] <= 0.0 <= out["ci_high"]:
            hits += 1
    coverage = hits / trials
    # Percentile bootstrap is approximate; it should not be far off nominal
    # in either direction. Too low means false positives in the paper, too
    # high means the interval is uninformative.
    assert 0.88 <= coverage <= 0.99, f"coverage {coverage:.3f}"


def test_clear_effect_interval_excludes_zero():
    """A real effect must be detected, or the null above means nothing."""
    rng = np.random.default_rng(7)
    v = (0.2 + rng.normal(0, 0.02, 40)).tolist()
    out = cluster_bootstrap_values(v, [f"c{i}" for i in range(40)],
                                   n_boot=4000)
    assert out["ci_low"] > 0


def test_deterministic_for_a_fixed_seed():
    """Two runs of the paper's analysis must give the same interval."""
    v = [0.01, 0.04, -0.02, 0.08, 0.03, 0.05, 0.02, -0.01]
    cl = [f"c{i}" for i in range(len(v))]
    a = cluster_bootstrap_values(v, cl, n_boot=2000, seed=3)
    b = cluster_bootstrap_values(v, cl, n_boot=2000, seed=3)
    assert a["ci_low"] == b["ci_low"] and a["ci_high"] == b["ci_high"]


def test_resamples_clusters_not_observations():
    """Unequal cluster sizes must not be silently rebalanced.

    One cluster holding 20 of 22 observations should dominate: resampling 2
    clusters means the small cluster is often absent entirely, so the interval
    must reach close to the big cluster's own mean.
    """
    v = [1.0] * 20 + [0.0] * 2
    cl = ["big"] * 20 + ["small"] * 2
    out = cluster_bootstrap_values(v, cl, n_boot=4000)
    assert out["n_clusters"] == 2
    # Drawing 2 clusters with replacement gives {big,big} ~25% of the time,
    # which yields exactly 1.0.
    assert out["ci_high"] == pytest.approx(1.0, abs=1e-9)


def test_single_cluster_gives_a_degenerate_interval():
    """With one protein there is no between-cluster information."""
    v = [0.1, 0.2, 0.3, 0.4]
    out = cluster_bootstrap_values(v, ["only"] * 4, n_boot=500)
    assert out["n_clusters"] == 1
    assert out["ci_low"] == pytest.approx(out["ci_high"])
    assert out["ci_low"] == pytest.approx(float(np.mean(v)))
