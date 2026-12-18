"""Figures and structure files for the TMV landscape (results/tmv_landscape/)."""
import sys
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "scripts")
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from asmctx.scoring.base import ALPHABET
from asmctx.structure import fetch, load_assembly
from benchmark_stratified import pick_target

D = Path("results/tmv_landscape"); F = D / "figures"; F.mkdir(exist_ok=True)
df = pd.read_csv(D / "landscape_all_2907.csv")
AA = ALPHABET[:20]
# Okabe-Ito: colourblind-safe, validated for categorical use
BLUE, ORANGE, GREEN, VERM, GREY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#999999"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150, "savefig.dpi": 300, "pdf.fonttype": 42})

def save(fig, name):
    fig.savefig(F / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(F / f"{name}.png", bbox_inches="tight", dpi=130)


resids = sorted(df.resid.unique())
iface = df.drop_duplicates("resid").set_index("resid").interface.reindex(resids).to_numpy()
wt = df.drop_duplicates("resid").set_index("resid").wt.reindex(resids).to_numpy()

# 1. heatmaps of assembly-minus-subunit score
fig, axs = plt.subplots(2, 1, figsize=(11, 5.2), sharex=True)
for ax, m, name in zip(axs, ("mpnn", "mif"), ("ProteinMPNN", "MIF")):
    mat = np.full((20, len(resids)), np.nan)
    for r in df.itertuples():
        mat[AA.index(r.mut), resids.index(r.resid)] = getattr(r, f"delta_{m}")
    im = ax.imshow(mat, aspect="auto", cmap="PuOr", vmin=-3, vmax=3, interpolation="nearest")
    ax.set_yticks(range(20)); ax.set_yticklabels(AA, fontsize=5)
    ax.set_ylabel(name); ax.spines[:].set_visible(False)
    for j, (i_, w) in enumerate(zip(iface, wt)):
        if i_:
            ax.plot(j, -1.2, "s", color=BLUE, ms=1.6, clip_on=False)
axs[-1].set_xticks(range(0, len(resids), 10)); axs[-1].set_xticklabels(resids[::10])
axs[-1].set_xlabel("residue (author numbering); blue squares = interface positions")
cb = fig.colorbar(im, ax=axs, shrink=0.8, pad=0.01)
cb.set_label("Δ = s(assembly) − s(subunit), log-likelihood ratio\n(purple: assembly more favourable; orange: less)")
save(fig, "heatmap_delta"); plt.close(fig)

# 2. monomer vs assembly scatter
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.5), sharex=True, sharey=True)
for ax, m, name in zip(axs, ("mpnn", "mif"), ("ProteinMPNN", "MIF")):
    for flag, col, lab in ((False, GREY, "non-interface"), (True, BLUE, "interface")):
        s = df[df.interface == flag]
        ax.scatter(s[f"s_sub_{m}"], s[f"s_asm_{m}"], s=3, alpha=0.35, color=col, label=lab, rasterized=True)
    h = df[df.set1]
    ax.scatter(h[f"s_sub_{m}"], h[f"s_asm_{m}"], s=14, color=VERM, label="set 1 (both models)", zorder=3)
    lit = df[df.literature_retaining]
    ax.scatter(lit[f"s_sub_{m}"], lit[f"s_asm_{m}"], s=26, marker="D", facecolor="none",
               edgecolor="k", label="literature (assembly-retaining)", zorder=4)
    ax.axhline(0, color="k", lw=0.4); ax.axvline(0, color="k", lw=0.4)
    lim = [min(df[f"s_sub_{m}"].min(), df[f"s_asm_{m}"].min()), max(df[f"s_sub_{m}"].max(), df[f"s_asm_{m}"].max())]
    ax.plot(lim, lim, color="k", lw=0.4, ls=":")
    rho = spearmanr(df[f"s_sub_{m}"], df[f"s_asm_{m}"]).correlation
    ax.set_title(f"{name}  (ρ = {rho:+.3f}, 2,907 mutations)", fontsize=8)
    ax.set_xlabel("s(subunit)")
axs[0].set_ylabel("s(assembly)"); axs[1].legend(fontsize=6, frameon=False, markerscale=2)
save(fig, "scatter_subunit_vs_assembly"); plt.close(fig)

# 3. cross-model agreement
fig, axs = plt.subplots(1, 3, figsize=(9.2, 3.0))
for ax, q, lab in zip(axs, ("s_sub", "s_asm", "delta"),
                      ("s(subunit)", "s(assembly)", "Δ = assembly − subunit")):
    ax.scatter(df[f"{q}_mpnn"], df[f"{q}_mif"], s=2.5, alpha=0.3, color=BLUE, rasterized=True)
    ax.axhline(0, color="k", lw=0.4); ax.axvline(0, color="k", lw=0.4)
    rho = spearmanr(df[f"{q}_mpnn"], df[f"{q}_mif"]).correlation
    ax.set_title(f"{lab}: ρ = {rho:+.3f}", fontsize=8)
    ax.set_xlabel("ProteinMPNN"); ax.set_ylabel("MIF")
save(fig, "cross_model_agreement"); plt.close(fig)

# 4. candidate counts along the chain
fig, axs = plt.subplots(3, 1, figsize=(10, 4.6), sharex=True)
for ax, col, c, lab in zip(axs, ("set1", "set2", "set3"), (VERM, GREEN, ORANGE),
                           ("set 1: selective disruption", "set 2: assembly preservation", "set 3: Pd functionalisation")):
    cnt = df[df[col]].groupby("resid").size().reindex(resids).fillna(0)
    ax.bar(range(len(resids)), cnt.to_numpy(), color=c, width=0.9)
    ax.set_ylabel("mutations"); ax.set_title(lab, fontsize=7, loc="left")
    for j, i_ in enumerate(iface):
        if i_:
            ax.plot(j, -0.35, "s", color=BLUE, ms=1.6, clip_on=False)
axs[-1].set_xticks(range(0, len(resids), 10)); axs[-1].set_xticklabels(resids[::10])
axs[-1].set_xlabel("residue; blue squares = interface positions")
save(fig, "candidates_along_chain"); plt.close(fig)

# 5. structural map (C-alpha trace) + coloured PDB files for ChimeraX / PyMOL
path = fetch("6sae", "data/structures", fmt="cif")
asm = load_assembly(path); target, _ = pick_target(asm); chain = asm.chain(target)
ca = np.asarray(chain.coords)[:, 1, :]
rid = [int(x) for x in chain.resids]
fig = plt.figure(figsize=(10, 3.6))
for k, (col, c, lab) in enumerate((("set1", VERM, "set 1"), ("set2", GREEN, "set 2"), ("set3", ORANGE, "set 3"))):
    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    cnt = df[df[col]].groupby("resid").size()
    n = np.array([cnt.get(r, 0) for r in rid])
    ax.plot(*ca.T, color=GREY, lw=0.8)
    s = ax.scatter(*ca.T, c=n, cmap="magma_r", s=8 + 6 * n, vmin=0, vmax=max(n.max(), 1))
    ax.set_title(f"{lab}: mutations per position", fontsize=7); ax.set_axis_off()
    fig.colorbar(s, ax=ax, shrink=0.55, pad=0.0)
save(fig, "structure_map"); plt.close(fig)
for col in ("set1", "set2", "set3"):
    cnt = df[df[col]].groupby("resid").size()
    lines = []
    for k, (r, xyz) in enumerate(zip(rid, ca), 1):
        b = float(cnt.get(r, 0))
        lines.append("ATOM  %5d  CA  %3s A%4d    %8.3f%8.3f%8.3f  1.00%6.2f           C" %
                     (k, "ALA", r, xyz[0], xyz[1], xyz[2], b))
    (D / f"calpha_{col}_bfactor.pdb").write_text("\n".join(lines) + "\nEND\n")
print("figures:", sorted(p.name for p in F.glob("*.*")))
