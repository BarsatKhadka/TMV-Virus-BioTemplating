"""The invariants the whole study rests on.

If any of these fail, no downstream Delta-rho means anything.
"""

from __future__ import annotations

import numpy as np
import pytest

from asmctx.structure import context as ctxmod
from asmctx.structure import knn


class TestTargetIsUntouched:
    """Invariant 1: the target chain is bit-identical across every context."""

    def test_fingerprint_stable_across_contexts(self, ring_assembly):
        contexts = [
            ctxmod.subunit(ring_assembly, "A"),
            ctxmod.minimal(ring_assembly, "A"),
            ctxmod.neighbourhood(ring_assembly, "A", 1),
            ctxmod.neighbourhood(ring_assembly, "A", 2),
            ctxmod.full_assembly(ring_assembly, "A"),
        ]
        prints = {c.label: c.target.fingerprint() for c in contexts}
        assert len(set(prints.values())) == 1, (
            f"target chain changed between contexts: {prints}"
        )

    def test_coordinates_are_the_same_object(self, ring_assembly):
        # Not merely equal -- the same array. A copy is a chance to differ.
        sub = ctxmod.subunit(ring_assembly, "A")
        asm = ctxmod.full_assembly(ring_assembly, "A")
        assert sub.target.coords is asm.target.coords

    def test_target_is_always_first(self, ring_assembly):
        for cid in ring_assembly.chain_ids:
            c = ctxmod.full_assembly(ring_assembly, cid)
            assert c.chains[0].chain_id == cid


class TestContextSelection:
    def test_k0_is_exactly_subunit(self, ring_assembly):
        sub = ctxmod.subunit(ring_assembly, "A")
        k0 = ctxmod.neighbourhood(ring_assembly, "A", 0)
        assert k0.n_chains == sub.n_chains == 1
        assert k0.target.fingerprint() == sub.target.fingerprint()

    def test_ring_neighbours_are_spatial_not_alphabetical(self, ring_assembly):
        """A's neighbours must be B and F, not B and C."""
        two = ctxmod.neighbourhood(ring_assembly, "A", 2)
        assert {c.chain_id for c in two.neighbours} == {"B", "F"}

    def test_neighbourhoods_are_nested(self, ring_assembly):
        prev: set[str] = set()
        for k in range(0, 5):
            ids = {c.chain_id for c in ctxmod.neighbourhood(ring_assembly, "A", k).neighbours}
            assert prev <= ids, f"k={k} is not a superset of k={k-1}"
            prev = ids

    def test_minimal_excludes_noncontacting(self, isolated_pair):
        m = ctxmod.minimal(isolated_pair, "A")
        assert m.n_chains == 1, "a chain 400 A away is not a binding partner"

    def test_require_contact_caps_neighbourhood(self, isolated_pair):
        n = ctxmod.neighbourhood(isolated_pair, "A", 5, require_contact=True)
        assert n.n_chains == 1
        n_pad = ctxmod.neighbourhood(isolated_pair, "A", 5, require_contact=False)
        assert n_pad.n_chains == 2

    def test_ranking_is_deterministic(self, ring_assembly):
        a = ctxmod.rank_neighbours(ring_assembly, "A")
        b = ctxmod.rank_neighbours(ring_assembly, "A")
        assert a == b


class TestKnnDisplacement:
    def test_subunit_against_itself_has_no_intrusion(self, ring_assembly):
        sub = ctxmod.subunit(ring_assembly, "A")
        d = knn.displacement(sub, sub, k=48)
        assert (d["n_foreign"] == 0).all()
        assert not d["sees_context"].any()

    def test_distant_chain_does_not_intrude(self, isolated_pair):
        sub = ctxmod.subunit(isolated_pair, "A")
        far = ctxmod.neighbourhood(isolated_pair, "A", 1, require_contact=False)
        assert far.n_chains == 2
        d = knn.displacement(sub, far, k=48)
        assert (d["n_foreign"] == 0).all(), (
            "a chain 400 A away displaced the k-NN graph -- the metric is wrong"
        )

    def test_contacting_chains_do_intrude(self, ring_assembly):
        sub = ctxmod.subunit(ring_assembly, "A")
        asm = ctxmod.neighbourhood(ring_assembly, "A", 2)
        d = knn.displacement(sub, asm, k=48)
        assert d["sees_context"].any(), "ring neighbours should enter some k-NN graphs"

    def test_retention_identity_holds(self, ring_assembly):
        """retained == k_eff - n_foreign, the identity the module claims."""
        sub = ctxmod.subunit(ring_assembly, "A")
        asm = ctxmod.full_assembly(ring_assembly, "A")
        d = knn.displacement(sub, asm, k=48)
        ok = d["n_foreign"] >= 0
        assert np.array_equal(
            d["retained"][ok], d["k_effective"][ok] - d["n_foreign"][ok]
        )
        assert (d["retained_frac"][ok] <= 1.0 + 1e-9).all()
        assert (d["retained_frac"][ok] >= -1e-9).all()

    def test_intrusion_grows_with_neighbourhood(self, ring_assembly):
        sub = ctxmod.subunit(ring_assembly, "A")
        totals = []
        for k in [0, 1, 2, 5]:
            asm = ctxmod.neighbourhood(ring_assembly, "A", k, require_contact=False)
            d = knn.displacement(sub, asm, k=48)
            totals.append(int(np.maximum(d["n_foreign"], 0).sum()))
        assert totals == sorted(totals), f"intrusion not monotone in k: {totals}"

    def test_indirect_only_positions_see_nothing(self, ring_assembly):
        sub = ctxmod.subunit(ring_assembly, "A")
        asm = ctxmod.full_assembly(ring_assembly, "A")
        idx = knn.indirect_only_positions(sub, asm, k=48)
        d = knn.displacement(sub, asm, k=48)
        assert (d["n_foreign"][idx] == 0).all()

    def test_smaller_k_means_less_intrusion(self, ring_assembly):
        """ESM-IF1 (k=30) should be displaced no more than ProteinMPNN (k=48)."""
        sub = ctxmod.subunit(ring_assembly, "A")
        asm = ctxmod.full_assembly(ring_assembly, "A")
        d30 = knn.displacement(sub, asm, k=knn.ESM_IF1_K)
        d48 = knn.displacement(sub, asm, k=knn.PROTEINMPNN_K)
        a = np.maximum(d30["n_foreign"], 0).sum()
        b = np.maximum(d48["n_foreign"], 0).sum()
        assert a <= b


class TestMissingResidues:
    def test_unresolved_residues_are_handled(self):
        from asmctx.types import Assembly
        from conftest import make_chain

        a = make_chain("A", missing=(0, 5, 59), seed=3)
        b = make_chain("B", offset=np.array([18.0, 0.0, 0.0]), seed=4)
        asm = Assembly(source_id="GAP", chains=(a, b))

        sub = ctxmod.subunit(asm, "A")
        full = ctxmod.full_assembly(asm, "A")
        assert sub.target.resolved.sum() == len(a) - 3

        d = knn.displacement(sub, full, k=48)
        assert (d["n_foreign"][[0, 5, 59]] == -1).all()
        assert np.isnan(d["retained_frac"][[0, 5, 59]]).all()


class TestValidation:
    def test_target_must_be_first(self, ring_assembly):
        from asmctx.types import ContextStructure

        with pytest.raises(ValueError, match="must be chains\\[0\\]"):
            ContextStructure(
                source_id="x",
                target_chain="A",
                chains=(ring_assembly.chain("B"), ring_assembly.chain("A")),
                label="bad",
            )

    def test_unknown_chain_raises(self, ring_assembly):
        with pytest.raises(KeyError):
            ctxmod.subunit(ring_assembly, "Z")

    def test_duplicate_chain_ids_rejected(self, ring_assembly):
        from asmctx.types import Assembly

        a = ring_assembly.chain("A")
        with pytest.raises(ValueError, match="duplicate chain ids"):
            Assembly(source_id="dup", chains=(a, a))

    def test_residue_lookup_by_author_numbering(self, ring_assembly):
        c = ring_assembly.chain("A")
        assert c.index_of(1) == 0
        assert c.index_of(60) == 59
        with pytest.raises(KeyError, match="not present"):
            c.index_of(999)
