"""TMV 6SAE single-mutation landscape. Definitions: notes/tmv_landscape_plan.md
(committed before this ran). Computational rankings only; nothing here is validated."""
import json
import sys
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from asmctx.structure import fetch, load_assembly, neighbourhood, subunit
from asmctx.structure.interface import classify
from asmctx.scoring.base import ALPHABET
from asmctx.analysis.stats import cluster_bootstrap_values
from benchmark_stratified import pick_target
from decoy_control import make_matched_decoy, min_heavy_distance

AA = ALPHABET[:20]
PD = set("DCTE")
IFACE = {"support", "core", "rim"}
RASA_MIN, COMPAT = 0.25, -1.0
LIT = {("E", 50, "Q"), ("E", 50, "R"), ("D", 77, "R"), ("D", 77, "N")}
import os
PDB = os.environ.get("TMV_PDB", "6sae")
OUT = Path(os.environ.get("TMV_OUT", "results/tmv_landscape")); OUT.mkdir(parents=True, exist_ok=True)

path = fetch(PDB, "data/structures", fmt="cif")
asm = load_assembly(path)
target, n_nb = pick_target(asm)
if os.environ.get("TMV_ALT") == "1":
    # a different subunit with the same number of contacting neighbours
    from asmctx.structure import rank_neighbours
    same = [c for c in asm.chain_ids[:40]
            if c != target and sum(1 for _, _, k in rank_neighbours(asm, c) if k > 0) == n_nb]
    assert same, "no symmetry-equivalent chain found"
    target = same[len(same) // 2]
chain = asm.chain(target)
L = len(chain)
print(f"target {target}, {n_nb} neighbours, {L} residues", flush=True)
ctxs = {"sub": subunit(asm, target), "pair": neighbourhood(asm, target, 1),
        "asm": neighbourhood(asm, target, n_nb)}
nd = min_heavy_distance(ctxs["asm"])
decoys = [make_matched_decoy(ctxs["asm"], s, nd) for s in (11, 22, 33)]

from asmctx.scoring import ProteinMPNNScorer
from asmctx.scoring.mif import MIFScorer
scorers = {"mpnn": ProteinMPNNScorer("/root/ProteinMPNN", "v_48_020", mode="unconditional", device="cpu"),
           "mif": MIFScorer(device="cpu")}

lp = {}
for m, sc in scorers.items():
    for r, c in ctxs.items():
        lp[(m, r)] = np.asarray(sc.log_probs(c).values)[:, :20]
        print(f"  {m} {r} done", flush=True)
    lp[(m, "decoy")] = np.mean([np.asarray(sc.log_probs(d).values)[:, :20] for d in decoys], axis=0)
    print(f"  {m} decoy done", flush=True)
np.savez_compressed(OUT / "logprobs.npz", **{f"{m}_{r}": v for (m, r), v in lp.items()})

cls = classify(path, ctxs["asm"])
loc = dict(zip(map(int, cls.resids), map(str, cls.category)))
rasa = dict(zip(map(int, cls.resids), map(float, cls.rasa_complex)))

rows = []
for i in range(L):
    wt, resid = chain.seq[i], int(chain.resids[i])
    if wt not in AA:
        continue
    w = AA.index(wt)
    for j, a in enumerate(AA):
        if j == w:
            continue
        d = {"resid": resid, "wt": wt, "mut": a, "mutation": f"{wt}{resid}{a}",
             "loc": loc.get(resid), "interface": loc.get(resid) in IFACE,
             "rasa_assembly": rasa.get(resid),
             "pd_introduced": (a in PD) and (wt not in PD),
             "literature_retaining": (wt, resid, a) in LIT}
        for m in scorers:
            for r in ("sub", "pair", "asm", "decoy"):
                d[f"s_{r}_{m}"] = float(lp[(m, r)][i, j] - lp[(m, r)][i, w])
            d[f"delta_{m}"] = d[f"s_asm_{m}"] - d[f"s_sub_{m}"]
            d[f"delta_decoy_{m}"] = d[f"s_decoy_{m}"] - d[f"s_sub_{m}"]
            d[f"delta_specific_{m}"] = d[f"delta_{m}"] - d[f"delta_decoy_{m}"]
        rows.append(d)
df = pd.DataFrame(rows)
assert len(df) == 153 * 19 or len(df) == L * 19, len(df)
M = ("mpnn", "mif")
df["delta_mean"] = df[[f"delta_{m}" for m in M]].mean(axis=1)
df["delta_specific_mean"] = df[[f"delta_specific_{m}" for m in M]].mean(axis=1)
df["sign_agree_delta"] = np.sign(df.delta_mpnn) == np.sign(df.delta_mif)

# ---- frozen candidate rules ----
s1 = (df.s_sub_mpnn > 0) & (df.s_sub_mif > 0) & (df.s_asm_mpnn < 0) & (df.s_asm_mif < 0)
df["set1"] = s1
df["set1_rank_score"] = (df.s_sub_mpnn - df.s_asm_mpnn + df.s_sub_mif - df.s_asm_mif) / 2
df["set1_specific"] = s1 & (df.delta_specific_mpnn < 0) & (df.delta_specific_mif < 0)
allpos = np.ones(len(df), bool)
for m in M:
    for r in ("sub", "pair", "asm"):
        allpos &= (df[f"s_{r}_{m}"] > 0).to_numpy()
df["set2"] = allpos
df["set2_rank_score"] = df[[f"s_{r}_{m}" for m in M for r in ("sub", "pair", "asm")]].min(axis=1)
df["pd_exposed"] = df.rasa_assembly >= RASA_MIN
s3 = df.pd_introduced & df.pd_exposed & (df.s_asm_mpnn > COMPAT) & (df.s_asm_mif > COMPAT)
df["set3"] = s3
df["set3_strict"] = s3 & (df.s_asm_mpnn > 0) & (df.s_asm_mif > 0)
df["set3_rank_score"] = df[["s_asm_mpnn", "s_asm_mif"]].mean(axis=1)

df.to_csv(OUT / "landscape_all_2907.csv", index=False)
for name, col, sc in (("set1_selective_disruption", "set1", "set1_rank_score"),
                      ("set2_assembly_preservation", "set2", "set2_rank_score"),
                      ("set3_pd_functionalisation", "set3", "set3_rank_score")):
    sub = df[df[col]].sort_values(sc, ascending=False)
    sub.to_csv(OUT / f"{name}.csv", index=False)
    print(f"{name}: {len(sub)} mutations at {sub.resid.nunique()} positions", flush=True)

# ---- agreement statistics (cluster bootstrap by position) ----
stats = {"n_mutations": int(len(df)), "n_positions": int(df.resid.nunique())}
def boot_rho(x, y, cl, n=20000, seed=0):
    rng = np.random.default_rng(seed)
    cl = np.asarray(cl); ids = np.unique(cl)
    idx = {c: np.where(cl == c)[0] for c in ids}
    xs, ys = np.asarray(x), np.asarray(y)
    vals = []
    for _ in range(n):
        pick = rng.choice(ids, len(ids))
        sel = np.concatenate([idx[c] for c in pick])
        vals.append(spearmanr(xs[sel], ys[sel]).correlation)
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]
cl = df.resid.to_numpy()
agree = {}
for q in ("s_sub", "s_pair", "s_asm", "delta"):
    a, b = df[f"{q}_mpnn"], df[f"{q}_mif"]
    rho = float(spearmanr(a, b).correlation)
    agree[q] = {"rho": rho, "ci": boot_rho(a, b, cl, n=2000),
                "sign_agreement": float((np.sign(a) == np.sign(b)).mean())}
    print(f"agreement {q}: rho {rho:+.3f} {agree[q]['ci']} sign {agree[q]['sign_agreement']:.3f}", flush=True)
stats["agreement_mpnn_vs_mif"] = agree
stats["sets"] = {k: int(df[k].sum()) for k in ("set1", "set1_specific", "set2", "set3", "set3_strict")}
stats["set_overlap"] = {"set1_and_set3": int((df.set1 & df.set3).sum()),
                        "set2_and_set3": int((df.set2 & df.set3).sum()),
                        "set1_and_set2": int((df.set1 & df.set2).sum())}
stats["set1_interface_fraction"] = float(df[df.set1].interface.mean()) if df.set1.any() else None
stats["baseline_interface_fraction"] = float(df.interface.mean())
stats["literature"] = df[df.literature_retaining][["mutation", "delta_mpnn", "delta_mif", "set1", "set2"]].to_dict("records")
(OUT / "summary.json").write_text(json.dumps(stats, indent=2, default=float))
print(json.dumps(stats["sets"]), json.dumps(stats["set_overlap"]), flush=True)
