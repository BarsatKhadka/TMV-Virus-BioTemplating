"""Slot-matched decoy: like decoy_control.make_matched_decoy (random rotation about the
target centroid, then pushed out until the native closest approach is restored) but the
rotation is CHOSEN from n_try candidates so that each neighbour chain's contact density
with the target (number of target-CA / chain-CA pairs within CONTACT A) matches the native
chain's. The previous decoy matched only the closest heavy-atom distance and was found
(notes/adversarial_review.md H7) to put fewer foreign residues in the 48-NN graphs."""
import dataclasses
import numpy as np
from decoy_control import random_rotation

CONTACT = 10.0


def _ca(ch):
    return np.asarray(ch.coords)[:, 1, :]


def _pairs(t_ca, o_ca):
    d = np.linalg.norm(t_ca[:, None, :] - o_ca[None, :, :], axis=-1)
    return int((d < CONTACT).sum())


def _push(moved, axis, centre, tree, target, iters):
    """Translate along `axis` until the closest approach to the target atoms (KD-tree
    over all backbone atoms, exact nearest distance) equals `target`."""
    pts = moved[np.isfinite(moved).all(axis=1)]

    def closest(s):
        return float(tree.query(pts + axis * s + centre)[0].min())
    lo, hi = 0.0, 1.0
    while closest(hi) < target and hi < 400.0:
        hi *= 2.0
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if closest(mid) < target else (lo, mid)
    return hi


def make_slot_matched_decoy(ctx, seed, target_dist, n_try=120):
    """Each candidate rotation is placed EXACTLY (heavy-atom closest approach = native),
    then the candidate whose C-alpha contact density with the target matches the native
    chain's is kept."""
    from scipy.spatial import cKDTree
    rng = np.random.default_rng(seed)
    tgt = ctx.chains[0]
    tc = np.asarray(tgt.coords)
    t_all = tc.reshape(-1, 3); t_all = t_all[np.isfinite(t_all).all(axis=1)]
    tree = cKDTree(t_all)
    t_ca = _ca(tgt); t_ca = t_ca[np.isfinite(t_ca).all(axis=1)]
    centre = np.nanmean(tc.reshape(-1, 3), axis=0)
    new = [tgt]
    for ch in ctx.chains[1:]:
        c_ca = _ca(ch); c_ca = c_ca[np.isfinite(c_ca).all(axis=1)]
        native = _pairs(t_ca, c_ca)
        shape = ch.coords.shape
        flat = ch.coords.reshape(-1, 3) - centre
        best = None
        for _ in range(n_try):
            rot = random_rotation(rng)
            moved = flat @ rot.T
            cen = np.nanmean(moved, axis=0); axis = cen / (np.linalg.norm(cen) + 1e-9)
            s = _push(moved, axis, centre, tree, target_dist, 22)
            placed = moved + axis * s + centre
            pc = placed.reshape(shape)[:, 1, :]
            gap = abs(_pairs(t_ca, pc[np.isfinite(pc).all(axis=1)]) - native)
            if best is None or gap < best[0]:
                best = (gap, placed)
        new.append(dataclasses.replace(ch, coords=best[1].reshape(shape)))
    return dataclasses.replace(ctx, chains=tuple(new))
