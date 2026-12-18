"""Tests for the statistics layer.

The properties checked here are the ones that, if broken, would produce a
confident wrong answer rather than an obvious crash: pairing, cluster
non-independence, and the dilution effect that motivates stratifying at all.
"""

from __future__ import annotations

import numpy as np
import pytest

from asmctx.analysis.stats import (
    AssayScores,
    cluster_bootstrap,
    dilution_factor,
    drho,
    paired_variant_bootstrap,
    spearman,
    stratified_drho,
)


def make_assay(
    assay_id="a", n=200, signal_sub=0.3, signal_asm=0.6, seed=0, cluster="", strata=None
):
    """Assay where the assembly context genuinely correlates better."""
    rng = np.random.default_rng(seed)
    y = rng.normal(size=n)
    sub = signal_sub * y + rng.normal(size=n)
    asm = signal_asm * y + rng.normal(size=n)
    return AssayScores(
        assay_id=assay_id, y=y,
        scores={"sub": sub, "asm": asm},
        cluster=cluster, strata=strata,
    )


class TestSpearman:
    def test_perfect_monotone(self):
        x = np.arange(50.0)
        assert spearman(x, x ** 3) == pytest.approx(1.0)
        assert spearman(x, -(x ** 3)) == pytest.approx(-1.0)

    def test_nan_safe(self):
        x = np.array([1.0, 2.0, np.nan, 4.0, 5.0])
        y = np.array([2.0, 4.0, 6.0, np.nan, 10.0])
        assert np.isfinite(spearman(x, y))

    def test_degenerate_returns_nan(self):
        assert np.isnan(spearman(np.ones(10), np.arange(10.0)))
        assert np.isnan(spearman(np.arange(2.0), np.arange(2.0)))


class TestDrho:
    def test_detects_a_real_improvement(self):
        a = make_assay()
        assert drho(a, "asm") > 0

    def test_zero_when_contexts_identical(self):
        a = make_assay()
        a.scores["copy"] = a.scores["sub"].copy()
        assert drho(a, "copy") == pytest.approx(0.0, abs=1e-12)


class TestPairing:
    def test_pairing_narrows_the_interval(self):
        """Paired resampling must beat treating the contexts as independent."""
        rng = np.random.default_rng(1)
        n = 300
        y = rng.normal(size=n)
        shared = rng.normal(size=n)  # correlated noise, the reason pairing helps
        a = AssayScores(
            assay_id="p", y=y,
            scores={
                "sub": 0.4 * y + shared,
                "asm": 0.5 * y + shared,
            },
        )
        _, lo, hi = paired_variant_bootstrap(a, "asm", n_boot=800, seed=0)
        paired_width = hi - lo

        rng2 = np.random.default_rng(2)
        widths = []
        for _ in range(400):
            i1 = rng2.integers(0, n, n)
            i2 = rng2.integers(0, n, n)  # independent resamples: pairing broken
            widths.append(
                spearman(a.scores["asm"][i1], y[i1])
                - spearman(a.scores["sub"][i2], y[i2])
            )
        unpaired_width = np.percentile(widths, 97.5) - np.percentile(widths, 2.5)
        assert paired_width < unpaired_width


class TestClusterBootstrap:
    def test_clustering_widens_the_interval(self):
        """Ten assays on two proteins must not look like ten independent ones."""
        assays_clustered, assays_independent = [], []
        for i in range(10):
            cl = "P1" if i < 5 else "P2"
            assays_clustered.append(
                make_assay(f"a{i}", seed=i // 5, cluster=cl)  # same seed per cluster
            )
            assays_independent.append(make_assay(f"b{i}", seed=100 + i, cluster=f"C{i}"))

        c = cluster_bootstrap(assays_clustered, "asm", n_boot=2000, seed=0)
        ind = cluster_bootstrap(assays_independent, "asm", n_boot=2000, seed=0)
        assert c["n_clusters"] == 2
        assert ind["n_clusters"] == 10
        assert (c["ci_high"] - c["ci_low"]) > (ind["ci_high"] - ind["ci_low"])

    def test_counts_direction_of_movement(self):
        assays = [make_assay(f"a{i}", seed=i, cluster=f"c{i}") for i in range(8)]
        r = cluster_bootstrap(assays, "asm", n_boot=500, seed=0)
        assert r["n_improved"] + r["n_worsened"] == 8
        assert r["n_improved"] >= 6  # asm genuinely carries more signal


class TestStratification:
    def test_recovers_effect_hidden_by_dilution(self):
        """The core motivation: a real interface effect invisible globally."""
        rng = np.random.default_rng(3)
        n = 600
        y = rng.normal(size=n)
        strata = np.array(["surface"] * n, dtype=object)
        iface = rng.choice(n, 60, replace=False)  # only 10% at an interface
        strata[iface] = "core"

        sub = 0.35 * y + rng.normal(size=n)
        asm = sub.copy()
        # Context helps only where there IS an interface.
        asm[iface] = 0.9 * y[iface] + 0.3 * rng.normal(size=len(iface))

        a = AssayScores("dilute", y, {"sub": sub, "asm": asm},
                        strata=strata.astype(str))

        global_d = drho(a, "asm")
        strat = stratified_drho(a, "asm")
        assert strat["core"]["drho"] > global_d * 3, (
            f"stratified {strat['core']['drho']:.3f} should far exceed "
            f"global {global_d:.3f}"
        )
        assert abs(strat["surface"]["drho"]) < 0.02

    def test_small_strata_reported_not_dropped(self):
        rng = np.random.default_rng(4)
        n = 100
        strata = np.array(["surface"] * n, dtype=object)
        strata[:3] = "core"
        a = make_assay(n=n, strata=strata.astype(str))
        s = stratified_drho(a, "asm", min_n=10)
        assert s["core"]["n"] == 3
        assert np.isnan(s["core"]["drho"])
        assert s["core"]["reason"] == "too_few"

    def test_dilution_factor(self):
        strata = np.array(["surface"] * 90 + ["core"] * 10)
        a = make_assay(n=100, strata=strata)
        assert dilution_factor(a) == pytest.approx(0.10)


class TestValidation:
    def test_length_mismatch_rejected(self):
        with pytest.raises(ValueError, match="scores for"):
            AssayScores("x", np.zeros(10), {"sub": np.zeros(9)})

    def test_missing_strata_raises(self):
        with pytest.raises(ValueError, match="no strata"):
            stratified_drho(make_assay(), "asm")
