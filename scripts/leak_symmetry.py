"""Symmetry-aware masking control for the homomer sequence leak.

Plan, prediction and classification rule: notes/leak_symmetry_plan.md (frozen
before the `run` mode was executed).

Modes
  screen   geometry only, no model. Classifies every cached assembly and writes
           results/leak_symmetry_screen.json (the frozen systems list/order).
  run      scores the systems in that list under a wall-time budget and writes
           results/leak_symmetry.json after every system (resumable).
  parity   checks that the per-position-mask decoder reproduces
           ProteinMPNNScorer.conditional_log_probs when nothing is masked.
  analyse  cluster-bootstrap summary of results/leak_symmetry.json.

Arms for each system (k = 1: target + its nearest contacting chain)
  uncond   p(s_i | X)                       structure only (no sequence)
  true     p(s_i | s_-i, X)                 all neighbour sequence visible
  sym      same, but for target position i the neighbour residue that is
           symmetry-equivalent to i (same author resid+icode, same amino acid in
           the neighbouring copy) is set to the unknown token X; every other
           neighbour residue stays visible
  rand5    same, but for position i, 5 random *graph-visible* neighbour-chain
           residues that are NOT equivalent to i are masked (dose control: five
           times as many residues masked as in `sym`)
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")

from asmctx.scoring import ProteinMPNNScorer  # noqa: E402
from asmctx.scoring.base import ALPHABET  # noqa: E402
from asmctx.scoring.proteinmpnn import _as_tensors, _sequence_indices  # noqa: E402
from asmctx.structure import fetch, load_assembly, neighbourhood, rank_neighbours  # noqa: E402

from sequence_leak import N_ORDERS as _ORIG_N_ORDERS  # noqa: E402,F401  (reuse helpers)
from sequence_leak import recovery, self_leak_guard  # noqa: E402

MPNN_REPO = "/root/ProteinMPNN"
SCREEN = Path("results/leak_symmetry_screen.json")
OUT = Path("results/leak_symmetry.json")

# ---- constants frozen in notes/leak_symmetry_plan.md ----
MAX_L = 260                 # cost cap on target chain length (decoder cost ~ L^2)
CLOSE_A = 10.0              # CA-CA contact distance, same as the earlier probes
MIN_CLOSE = 10              # min positions within CLOSE_A to classify
MIN_MATCH = 0.90            # fraction of target residues with an equivalent partner
REG_THRESHOLD = 0.50        # in-register iff offset-zero fraction >= this
N_RAND = 5                  # residues masked per position in the dose control
RAND_SEED = 12345
N_ORDERS = 3                # decoding orders per scoring (see plan)
BATCH = 8                   # positions decoded together (does not change maths)
WALL_BUDGET_S = 75 * 60     # no new system is started after this
MIN_GAIN = 0.10             # systems with R_true - R_unc below this: no ratio
UNK = ALPHABET.index("X")


# ----------------------------------------------------------------- geometry
def equivalence(ctx):
    """For each target index i, the index of its symmetry-equivalent residue in
    the neighbour chain (same author resid+icode and same letter), else -1."""
    tgt, nb = ctx.chains[0], ctx.chains[1]
    key = {}
    for j, (r, ic) in enumerate(zip(nb.resids.tolist(), nb.icodes.tolist())):
        key[(int(r), str(ic))] = j
    eq = np.full(len(tgt), -1, dtype=int)
    for i, (r, ic) in enumerate(zip(tgt.resids.tolist(), tgt.icodes.tolist())):
        j = key.get((int(r), str(ic)))
        if j is not None and tgt.seq[i] == nb.seq[j] and tgt.seq[i] != "X":
            eq[i] = j
    return eq


def geometry(ctx):
    """Offset-zero register fraction, from coordinates only."""
    tgt, nb = ctx.chains[0], ctx.chains[1]
    eq = equivalence(ctx)
    match = float((eq >= 0).mean())
    tc, nc = tgt.coords[:, 1, :], nb.coords[:, 1, :]
    ok_t = np.isfinite(tc).all(1)
    ok_n = np.isfinite(nc).all(1)
    d = np.full((len(tc), len(nc)), np.inf)
    d[np.ix_(ok_t, ok_n)] = np.linalg.norm(
        tc[ok_t][:, None, :] - nc[ok_n][None, :, :], axis=-1)
    nearest = np.argmin(d, axis=1)
    mind = d[np.arange(len(tc)), nearest]
    close = np.isfinite(mind) & (mind < CLOSE_A)
    if close.sum() < MIN_CLOSE:
        return {"match": match, "n_close": int(close.sum()), "reg0": None}
    reg0 = float((eq[close] == nearest[close]).mean())
    # +/-1 register (helical stacks): nearest foreign residue is equivalent of i+-1
    reg1 = float(np.mean([(abs(nearest[i] - eq[i]) <= 1) if eq[i] >= 0 else False
                          for i in np.flatnonzero(close)]))
    return {"match": match, "n_close": int(close.sum()), "reg0": reg0, "reg1": reg1}


def pick_chain(asm):
    best, best_n = None, -1
    for cid in asm.chain_ids[:20]:
        n = sum(1 for _, _, c in rank_neighbours(asm, cid) if c > 0)
        if n > best_n:
            best, best_n = cid, n
    return best, best_n


def screen():
    pdbs = sorted(p.stem for p in Path("data/structures").glob("*.cif"))
    rows, skipped = [], []
    for pdb in pdbs:
        try:
            asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
        except Exception as e:
            skipped.append({"pdb": pdb, "reason": f"load failed {type(e).__name__}"})
            continue
        if len(asm.chain_ids) < 2:
            skipped.append({"pdb": pdb, "reason": "single chain in assembly"})
            continue
        try:
            best, best_n = pick_chain(asm)
            if best is None or best_n < 1:
                skipped.append({"pdb": pdb, "reason": "no contacting neighbour"})
                continue
            ctx = neighbourhood(asm, best, 1)
            if len(ctx.chains) < 2:
                skipped.append({"pdb": pdb, "reason": "no contacting neighbour"})
                continue
            L = len(ctx.target)
            g = geometry(ctx)
        except Exception as e:
            skipped.append({"pdb": pdb, "reason": f"screen failed {type(e).__name__}"})
            continue
        if g["match"] < MIN_MATCH:
            skipped.append({"pdb": pdb, "reason": f"not a symmetry copy "
                            f"(equivalent-partner fraction {g['match']:.2f})"})
            continue
        if g["reg0"] is None:
            skipped.append({"pdb": pdb, "reason": f"fewer than {MIN_CLOSE} close positions"})
            continue
        if L > MAX_L:
            skipped.append({"pdb": pdb, "reason": f"L={L} > {MAX_L} (CPU cost cap)"})
            continue
        if g["reg0"] >= REG_THRESHOLD:
            cls = "in_register"
        elif g["reg1"] >= REG_THRESHOLD:
            cls = "adjacent_register"
        else:
            cls = "non_register"
        rows.append({"pdb": pdb, "chain": best, "L": L, "n_chains": ctx.n_chains,
                     "class": cls, **g})
    # frozen order: in-register, then adjacent-register (each by ascending L), then non-register by md5(pdb)
    ir = sorted([r for r in rows if r["class"] == "in_register"], key=lambda r: r["L"])
    adj = sorted([r for r in rows if r["class"] == "adjacent_register"], key=lambda r: r["L"])
    nr = sorted([r for r in rows if r["class"] == "non_register"],
                key=lambda r: hashlib.md5(r["pdb"].encode()).hexdigest())
    order = list(ir) + list(adj) + list(nr)
    SCREEN.parent.mkdir(parents=True, exist_ok=True)
    SCREEN.write_text(json.dumps({"order": order, "skipped": skipped}, indent=2))
    print(f"eligible {len(rows)} (in_register {len(ir)}, non_register {len(nr)}); "
          f"skipped {len(skipped)}")
    for r in ir:
        print("IN-REG", r["pdb"], r["L"], f"reg0={r['reg0']:.3f}", f"reg1={r['reg1']:.3f}")


# ------------------------------------------------------------ masked decoder
def masked_conditional(scorer, ctx, mask_sets, *, n_orders=N_ORDERS, seed=0):
    """ProteinMPNN conditional_probs with a different set of neighbour residues
    hidden (set to X) for each target position.

    mask_sets[i] = list of global tensor indices whose sequence token is
    replaced by X while target position i is scored. Everything else is a line
    for line copy of ProteinMPNN.conditional_probs (target position decodes
    last and sees all other residues), batched over target positions.
    """
    scorer._load()
    torch = scorer._torch
    model = scorer._model
    dev = scorer._device
    X, mask, ridx, cenc = _as_tensors(ctx)
    S = _sequence_indices(ctx)
    n_t = len(ctx.target)
    N = X.shape[1]
    t = lambda a, d: torch.as_tensor(a, dtype=d, device=dev)  # noqa: E731
    Xt, maskt, ridxt, cet, St = (t(X, torch.float32), t(mask, torch.float32),
                                 t(ridx, torch.long), t(cenc, torch.long),
                                 t(S, torch.long))
    chain_M = np.zeros_like(mask)
    chain_M[0, :n_t] = 1.0
    chain_M = chain_M * mask
    todo = [int(i) for i in np.flatnonzero(chain_M[0] == 1)]
    acc = torch.zeros((n_t, 21))
    with torch.no_grad():
        E, E_idx = model.features(Xt, maskt, ridxt, cet)
        h_V_enc = torch.zeros((1, N, E.shape[-1]), device=dev)
        h_E = model.W_e(E)
        mask_attend = maskt.unsqueeze(-1) * _gather_nodes(torch, maskt.unsqueeze(-1), E_idx).squeeze(-1)
        for layer in model.encoder_layers:
            h_V_enc, h_E = layer(h_V_enc, h_E, E_idx, maskt, mask_attend)
        h_EX_encoder = _cat(torch, torch.zeros((1, N, h_V_enc.shape[-1]), device=dev), h_E, E_idx)
        h_EXV_encoder = _cat(torch, h_V_enc, h_EX_encoder, E_idx)
        K = E_idx.shape[-1]
        ar = torch.ones(N, N, device=dev)
        lower = (1 - torch.triu(ar))
        for o in range(n_orders):
            g = torch.Generator(device="cpu").manual_seed(seed + o)
            randn = torch.randn(maskt.shape, generator=g).to(dev)
            for s0 in range(0, len(todo), BATCH):
                idxs = todo[s0:s0 + BATCH]
                B = len(idxs)
                Sb = St.expand(B, -1).clone()
                for b, i in enumerate(idxs):
                    ms = mask_sets[i]
                    if len(ms):
                        Sb[b, ms] = UNK
                h_S = model.W_s(Sb)
                h_ES = _cat(torch, h_S, h_E.expand(B, -1, -1, -1), E_idx.expand(B, -1, -1))
                mab = []
                for i in idxs:
                    om = torch.zeros(N, device=dev)
                    om[i] = 1.0
                    order = torch.argsort((om[None,] + 0.0001) * torch.abs(randn))
                    perm = torch.nn.functional.one_hot(order, num_classes=N).float()
                    back = torch.einsum('ij, biq, bjp->bqp', lower, perm, perm)
                    mab.append(torch.gather(back, 2, E_idx).unsqueeze(-1))
                mab = torch.cat(mab, 0)                       # (B,N,K,1)
                mask_1D = maskt.view(1, N, 1, 1)
                mask_bw = mask_1D * mab
                mask_fw = mask_1D * (1.0 - mab)
                h_EXV_fw = mask_fw * h_EXV_encoder            # (B,N,K,3H)
                h_V = h_V_enc.expand(B, -1, -1).clone()
                mB = maskt.expand(B, -1)
                for layer in model.decoder_layers:
                    h_ESV = _cat(torch, h_V, h_ES, E_idx.expand(B, -1, -1))
                    h_ESV = mask_bw * h_ESV + h_EXV_fw
                    h_V = layer(h_V, h_ESV, mB)
                lp = torch.log_softmax(model.W_out(h_V), dim=-1)
                for b, i in enumerate(idxs):
                    acc[i] += torch.exp(lp[b, i].float()).cpu()
    probs = (acc / n_orders).numpy().astype(np.float64)
    probs = np.clip(probs, 1e-12, None)
    probs /= probs.sum(1, keepdims=True)
    return np.log(probs), E_idx[0].cpu().numpy()


def _gather_nodes(torch, nodes, E_idx):
    B, N, K = E_idx.shape
    flat = E_idx.reshape(B, -1).unsqueeze(-1).expand(-1, -1, nodes.size(2))
    return torch.gather(nodes, 1, flat).view(B, N, K, -1)


def _cat(torch, h_nodes, h_neighbors, E_idx):
    return torch.cat([h_neighbors, _gather_nodes(torch, h_nodes, E_idx)], -1)


def build_mask_sets(ctx, eq, E_idx, kind, seed):
    n_t = len(ctx.target)
    rng = np.random.default_rng(seed)
    sets, n_vis = [], []
    for i in range(n_t):
        if kind == "sym":
            sets.append([n_t + int(eq[i])] if eq[i] >= 0 else [])
            n_vis.append(int(eq[i] >= 0 and (n_t + eq[i]) in set(E_idx[i].tolist())))
        else:
            eqi = n_t + int(eq[i]) if eq[i] >= 0 else -1
            cand = [int(j) for j in E_idx[i] if n_t <= j < 2 * n_t and j != eqi]
            pick = list(rng.choice(cand, size=min(N_RAND, len(cand)), replace=False)) if cand else []
            sets.append([int(p) for p in pick])
            n_vis.append(len(pick))
    return sets, n_vis


# ---------------------------------------------------------------------- run
def make_scorer():
    return ProteinMPNNScorer(MPNN_REPO, "v_48_020", mode="unconditional", device="cpu")


def parity():
    scorer = make_scorer()
    asm = load_assembly(fetch("1m4h", "data/structures", fmt="cif"))
    best, _ = pick_chain(asm)
    ctx = neighbourhood(asm, best, 1)
    ref = scorer.conditional_log_probs(ctx, n_orders=N_ORDERS, seed=0).values
    mine, _ = masked_conditional(scorer, ctx, [[] for _ in range(len(ctx.target))])
    d = float(np.abs(np.exp(ref) - np.exp(mine)).max())
    print(f"parity max |dP| = {d:.3e} (L={len(ctx.target)})")
    print("PARITY", "PASS" if d < 1e-4 else "FAIL")


def run():
    scorer = make_scorer()
    order = json.loads(SCREEN.read_text())["order"]
    rows, guard = [], None
    if OUT.exists():
        prev = json.loads(OUT.read_text())
        rows, guard = prev.get("rows", []), prev.get("guard")
    done = {r["pdb"] for r in rows}
    not_reached = []
    t0 = time.time()
    for spec in order:
        pdb = spec["pdb"]
        if pdb in done:
            continue
        if time.time() - t0 > WALL_BUDGET_S:
            not_reached.append(pdb)
            continue
        asm = load_assembly(fetch(pdb, "data/structures", fmt="cif"))
        ctx = neighbourhood(asm, spec["chain"], 1)
        seq = ctx.target.seq
        eq = equivalence(ctx)
        ts = time.time()
        try:
            if guard is None:
                guard = self_leak_guard(scorer, ctx)
                print("guard", guard, flush=True)
                if not guard["passes"]:
                    print("GUARD FAILED"); return
            r_unc = recovery(scorer.log_probs(ctx).values, seq)
            lp_true, E_idx = masked_conditional(scorer, ctx, [[] for _ in seq])
            r_true = recovery(lp_true, seq)
            sets, vis = build_mask_sets(ctx, eq, E_idx, "sym", 0)
            lp_sym, _ = masked_conditional(scorer, ctx, sets)
            r_sym = recovery(lp_sym, seq)
            sets_r, nr = build_mask_sets(ctx, eq, E_idx, "rand", RAND_SEED)
            lp_r, _ = masked_conditional(scorer, ctx, sets_r)
            r_rand = recovery(lp_r, seq)
        except Exception as e:
            import traceback; traceback.print_exc()
            rows.append({"pdb": pdb, "failed": f"{type(e).__name__}: {e}"})
            continue
        row = {**spec, "n_residues": len(seq),
               "rec_uncond": r_unc, "rec_true": r_true, "rec_sym": r_sym,
               "rec_rand5": r_rand,
               "frac_equiv_graph_visible": float(np.mean(vis)),
               "mean_rand_masked": float(np.mean(nr)),
               "seconds": time.time() - ts}
        rows.append(row)
        print(f"{pdb} {spec['class']:12s} L={len(seq):3d} unc={r_unc:.3f} "
              f"true={r_true:.3f} sym={r_sym:.3f} rand5={r_rand:.3f} "
              f"({row['seconds']:.0f}s)", flush=True)
        OUT.write_text(json.dumps({"guard": guard, "rows": rows,
                                   "not_reached": not_reached}, indent=2))
    OUT.write_text(json.dumps({"guard": guard, "rows": rows,
                               "not_reached": not_reached}, indent=2))
    print("not reached in time budget:", not_reached)


# ------------------------------------------------------------------ analyse
def analyse():
    from asmctx.analysis.stats import cluster_bootstrap_values
    import pandas as pd
    d = json.loads(OUT.read_text())
    rows = [r for r in d["rows"] if "failed" not in r]
    sets = pd.read_csv("results/study_sets.csv")
    u = {str(p).lower(): str(e) for p, e in zip(sets.pdb_id, sets.UniProt_entry)}
    out = {"guard": d.get("guard"), "not_reached": d.get("not_reached"),
           "failed": [r for r in d["rows"] if "failed" in r], "classes": {}}
    for cls in ("in_register", "adjacent_register", "non_register"):
        rs = [r for r in rows if r["class"] == cls]
        if not rs:
            continue
        cl = [u.get(r["pdb"], r["pdb"]) for r in rs]
        gain = np.array([r["rec_true"] - r["rec_uncond"] for r in rs])
        dsym = np.array([r["rec_true"] - r["rec_sym"] for r in rs])
        drand = np.array([r["rec_true"] - r["rec_rand5"] for r in rs])
        ok = gain >= MIN_GAIN
        f_sym = np.where(ok, (np.array([r["rec_sym"] - r["rec_uncond"] for r in rs])) / np.where(ok, gain, 1), np.nan)
        f_rand = np.where(ok, (np.array([r["rec_rand5"] - r["rec_uncond"] for r in rs])) / np.where(ok, gain, 1), np.nan)
        blk = {"n": len(rs), "pdbs": [r["pdb"] for r in rs],
               "n_with_gain_ge_0.10": int(ok.sum()),
               "drop_sym": cluster_bootstrap_values(dsym.tolist(), cl),
               "drop_rand5": cluster_bootstrap_values(drand.tolist(), cl),
               "drop_sym_minus_rand5": cluster_bootstrap_values((dsym - drand).tolist(), cl),
               "residual_fraction_sym": cluster_bootstrap_values(
                   [x for x in f_sym.tolist()], cl),
               "residual_fraction_rand5": cluster_bootstrap_values(
                   [x for x in f_rand.tolist()], cl),
               "per_system": [{"pdb": r["pdb"], "unc": r["rec_uncond"], "true": r["rec_true"],
                               "sym": r["rec_sym"], "rand5": r["rec_rand5"],
                               "f_sym": None if np.isnan(f) else float(f),
                               "f_rand5": None if np.isnan(g) else float(g)}
                              for r, f, g in zip(rs, f_sym, f_rand)]}
        out["classes"][cls] = blk
        print(cls, "n", len(rs),
              "median f_sym", float(np.nanmedian(f_sym)) if ok.any() else None,
              "median f_rand5", float(np.nanmedian(f_rand)) if ok.any() else None)
        print("  drop_sym", {k: blk["drop_sym"][k] for k in ("mean", "ci_low", "ci_high", "n_clusters")})
        print("  drop_rand5", {k: blk["drop_rand5"][k] for k in ("mean", "ci_low", "ci_high")})
        print("  sym-rand5", {k: blk["drop_sym_minus_rand5"][k] for k in ("mean", "ci_low", "ci_high")})
    Path("results/leak_symmetry_analysis.json").write_text(json.dumps(out, indent=2))


# ---------------------------------------------------- post hoc diagnostics
def diagnose():
    """POST HOC (not in the frozen plan): what does the sym arm predict?"""
    scorer = make_scorer()
    spec = json.loads(SCREEN.read_text())["order"]
    res = []
    for sp in [x for x in spec if x["class"] == "in_register"]:
        asm = load_assembly(fetch(sp["pdb"], "data/structures", fmt="cif"))
        ctx = neighbourhood(asm, sp["chain"], 1)
        seq, nbseq = ctx.target.seq, ctx.chains[1].seq
        eq = equivalence(ctx)
        sets, _ = build_mask_sets(ctx, eq, None if False else np.zeros((len(seq), 1), int), "sym", 0)
        lp, _ = masked_conditional(scorer, ctx, sets)
        am = lp.argmax(1)
        idx = {c: i for i, c in enumerate(ALPHABET)}
        ok = [i for i, a in enumerate(seq) if a in idx and a != "X"]
        frac_x = float(np.mean([am[i] == UNK for i in ok]))
        def nbr(i, d):
            j = eq[i] + d
            return idx.get(nbseq[j], -1) if eq[i] >= 0 and 0 <= j < len(nbseq) else -2
        f_p1 = float(np.mean([am[i] == nbr(i, 1) for i in ok]))
        f_m1 = float(np.mean([am[i] == nbr(i, -1) for i in ok]))
        lp2 = lp.copy(); lp2[:, UNK] = -np.inf
        am2 = lp2.argmax(1)
        rec_noX = float(np.mean([am2[i] == idx[seq[i]] for i in ok]))
        r = {"pdb": sp["pdb"], "argmax_is_X": frac_x, "argmax_eq_nb_i+1": f_p1,
             "argmax_eq_nb_i-1": f_m1, "recovery_sym_dropX": rec_noX}
        print(r, flush=True); res.append(r)
    Path("results/leak_symmetry_diagnose.json").write_text(json.dumps(res, indent=2))


def seqclusters():
    """POST HOC: how many unique proteins among the scored systems."""
    d = json.loads(OUT.read_text())
    uniq = {}
    for r in d["rows"]:
        if "failed" in r:
            continue
        asm = load_assembly(fetch(r["pdb"], "data/structures", fmt="cif"))
        sq = neighbourhood(asm, r["chain"], 1).target.seq
        uniq.setdefault(sq[:40] + str(len(sq)), []).append(r["pdb"])
    print({k: v for k, v in uniq.items() if len(v) > 1}, len(uniq), "unique of",
          sum(len(v) for v in uniq.values()))


if __name__ == "__main__":
    {"screen": screen, "run": run, "parity": parity, "analyse": analyse, "diagnose": diagnose, "seqclusters": seqclusters}[sys.argv[1]]()
