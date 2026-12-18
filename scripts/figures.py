"""Manuscript figures, built only from committed result artifacts.

Nothing here recomputes a model. Every value is read from results/*.json so a
figure can never disagree with the number in the text.

Colour: slots 1 and 2 of the dataviz reference palette, used unchanged
(#257de0 blue, #f47230 orange). The validator ships as a node script and node
is not installed here, so rather than invent a palette that cannot be checked,
these are taken as-is from the reference instance, whose documentation states
the first three slots clear the all-pairs gates. Only two series ever appear in
one panel.

Figure conventions, per the method: one axis per panel, recessive grid and
spines, thin marks, direct labels instead of a legend wherever two series can
be named at well-separated ends, and value text in neutral ink rather than the
series colour.

Run:  PYTHONPATH=src python scripts/figures.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import sys  # noqa: E402
sys.path.insert(0, "src")
from asmctx.analysis.stats import cluster_bootstrap_values  # noqa: E402

RES = Path("results")
FIG = Path("paper/figures")

BLUE = "#257de0"
ORANGE = "#f47230"
INK = "#191919"
INK2 = "#666666"
GRID = "#d8d8d8"

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "axes.edgecolor": INK2,
    "axes.linewidth": 0.6,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.frameon": False,
})


def recess(ax, grid_axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(True, axis=grid_axis, color=GRID, linewidth=0.5, alpha=0.9)
    ax.set_axisbelow(True)


def load_combined() -> pd.DataFrame:
    df = pd.DataFrame(json.load(open(RES / "benchmark_combined.json")))
    sets = pd.read_csv(RES / "study_sets.csv")[
        ["DMS_id", "study_set", "oligomeric_count"]]
    return df.merge(sets, on="DMS_id", how="left")


def boot(values, clusters):
    """Cluster bootstrap over a (values, clusters) pair, index-safe.

    Both arguments arrive as columns of a grouped subset, so their pandas
    index is non-contiguous and does not start at zero. Aligning them by
    position requires discarding the index explicitly -- masking one with a
    boolean built from the other raises on mismatched indices.
    """
    pair = pd.DataFrame({
        "v": pd.Series(list(values), dtype="float64"),
        "c": pd.Series([str(c) for c in clusters], dtype="object"),
    }).dropna(subset=["v"])
    if len(pair) < 3:
        return None
    return cluster_bootstrap_values(pair.v.tolist(), pair.c.tolist(),
                                   n_boot=5000)


# ---------------------------------------------------------------- figure 1
def fig1(df):
    """Delta-rho by stratum. The headline: a global null that resolves."""
    rows = [
        ("Global\n(all variants)", df.drho_global),
        ("Interface\n(support/core/rim)", df.drho_interface),
        ("Non-interface\n(interior/surface)", df.drho_noninterface),
    ]
    stats = [(lab, boot(v, df.cluster)) for lab, v in rows]
    stats = [(l, s) for l, s in stats if s]

    fig, ax = plt.subplots(figsize=(5.6, 2.5))
    ys = np.arange(len(stats))[::-1]
    for y, (lab, s) in zip(ys, stats):
        resolved = s["ci_low"] > 0 or s["ci_high"] < 0
        ax.plot([s["ci_low"], s["ci_high"]], [y, y],
                color=BLUE, linewidth=2, solid_capstyle="round",
                alpha=1.0 if resolved else 0.45)
        ax.plot([s["mean"]], [y], "o", color=BLUE, markersize=8,
                markeredgecolor="white", markeredgewidth=1.4,
                alpha=1.0 if resolved else 0.45, zorder=3)
        ax.text(s["ci_high"] + 0.004, y,
                f"{s['mean']:+.4f}  [{s['ci_low']:+.3f}, {s['ci_high']:+.3f}]"
                + ("  ✓" if resolved else ""),
                va="center", ha="left", fontsize=7.5,
                color=INK if resolved else INK2)
    ax.axvline(0, color=INK, linewidth=0.8, zorder=1)
    ax.set_yticks(ys)
    ax.set_yticklabels([l for l, _ in stats], fontsize=8)
    ax.set_xlabel(r"$\Delta\rho$  (assembly context $-$ isolated subunit)")
    ax.set_xlim(-0.03, 0.115)
    ax.set_title("Assembly context helps only at interfaces", loc="left",
                 color=INK)
    recess(ax)
    fig.savefig(FIG / "fig1_strata.png")
    plt.close(fig)
    return stats


# ---------------------------------------------------------------- figure 2
def fig2(df):
    """The primary endpoint, shown per assay: paired within-assay contrast."""
    # Form: a dumbbell, one row per assay, rather than a scatter against the
    # diagonal. Non-interface Delta-rho spans about +/-0.02 while interface
    # spans +/-0.26, so an equal-aspect scatter -- which the diagonal
    # reference line requires to be honest -- collapses every point into a
    # vertical stripe. That asymmetry IS the result, so the figure should
    # display it on a single shared axis instead of fighting it.
    d = (df.dropna(subset=["drho_interface", "drho_noninterface"])
           .assign(diff=lambda t: t.drho_interface - t.drho_noninterface)
           .sort_values("diff"))

    fig, ax = plt.subplots(figsize=(5.4, 5.0))
    ys = np.arange(len(d))
    ax.hlines(ys, d.drho_noninterface, d.drho_interface,
              color=GRID, linewidth=1.4, zorder=1)
    ax.scatter(d.drho_noninterface, ys, s=26, color=ORANGE, zorder=3,
               edgecolor="white", linewidth=0.8, label="non-interface")
    ax.scatter(d.drho_interface, ys, s=26, color=BLUE, zorder=3,
               edgecolor="white", linewidth=0.8, label="interface")
    ax.axvline(0, color=INK, linewidth=0.8, zorder=2)

    n_above = int((d["diff"] > 0).sum())
    ax.set_yticks(ys)
    ax.set_yticklabels([i[:26] for i in d.DMS_id], fontsize=5.6)
    ax.set_xlabel(r"$\Delta\rho$  (assembly context $-$ isolated subunit)")
    ax.set_ylim(-1, len(d))
    ax.set_title("Within each assay, context moves interface residues only",
                 loc="left", color=INK)
    ax.legend(loc="lower right", fontsize=7.5, markerscale=1.1)
    # Upper left: the top rows are all positive, so that corner is empty.
    # At lower right it collided with the legend.
    ax.text(0.02, 0.985,
            f"interface larger in {n_above}/{len(d)} assays",
            transform=ax.transAxes, va="top", ha="left", fontsize=7.5,
            color=INK2)
    recess(ax, grid_axis="x")
    ax.tick_params(axis="y", length=0)
    fig.savefig(FIG / "fig2_paired.png")
    plt.close(fig)
    return n_above, len(d)


# ---------------------------------------------------------------- figure 3
def fig3(df):
    """The TMV-relevant negative: benefit reverses in large assemblies."""
    df = df.copy()
    df["size"] = pd.cut(df.oligomeric_count, [1, 2, 5, 1000],
                        labels=["2 (dimer)", "3–5", "6+"])
    out = []
    for lab, g in df.groupby("size", observed=True):
        s = boot(g.drho_interface, g.cluster)
        if s:
            out.append((lab, s, len(g.drho_interface.dropna())))

    fig, ax = plt.subplots(figsize=(4.6, 2.9))
    xs = np.arange(len(out))
    for x, (lab, s, n) in zip(xs, out):
        resolved = s["ci_low"] > 0 or s["ci_high"] < 0
        ax.plot([x, x], [s["ci_low"], s["ci_high"]], color=BLUE,
                linewidth=2, solid_capstyle="round",
                alpha=1.0 if resolved else 0.45)
        ax.plot([x], [s["mean"]], "o", color=BLUE, markersize=8,
                markeredgecolor="white", markeredgewidth=1.4,
                alpha=1.0 if resolved else 0.45, zorder=3)
        ax.text(x, s["ci_high"] + 0.006, f"{s['mean']:+.3f}",
                ha="center", fontsize=7.5, color=INK)
    ax.axhline(0, color=INK, linewidth=0.8)
    # Placed below zero between the last two groups: that region is empty,
    # whereas the earlier position overlapped the tick labels.
    ax.annotate("TMV sits here\n(40 subunits)", xy=(2, -0.019),
                xytext=(1.30, -0.047), fontsize=7.5, color=INK2,
                ha="center", va="top",
                arrowprops=dict(arrowstyle="->", color=INK2, linewidth=0.7,
                                shrinkA=2, shrinkB=4))
    ax.set_xticks(xs)
    # n folded into the tick label; as separate text it collided with the
    # second line of the "2 (dimer)" label.
    ax.set_xticklabels([f"{l}\nn={n}" for l, _, n in out])
    ax.set_xlabel("subunits in the biological assembly")
    ax.set_ylabel(r"interface $\Delta\rho$")
    ax.set_xlim(-0.6, len(out) - 0.4)
    ax.set_ylim(-0.075, 0.118)
    ax.set_title("The benefit reverses in large assemblies", loc="left",
                 color=INK)
    recess(ax, grid_axis="y")
    fig.savefig(FIG / "fig3_size.png")
    plt.close(fig)
    return out


# ---------------------------------------------------------------- figure 4
def fig4():
    """Two models, same systems, opposite directions."""
    a = {d["pdb"]: d for d in json.load(open(RES / "large_assemblies.json"))}
    b = {d["pdb"]: d for d in
         json.load(open(RES / "large_assemblies_esmif.json"))}
    shared = [p for p in a if p in b]
    show = [p for p in ("5kua", "6sae", "6ezm", "9euu") if p in shared]
    if not show:
        show = shared[:4]

    fig, axes = plt.subplots(1, len(show), figsize=(2.3 * len(show), 2.6),
                             sharey=True)
    axes = np.atleast_1d(axes)
    for ax, pdb in zip(axes, show):
        for src, colour, name in ((a, BLUE, "ProteinMPNN"),
                                  (b, ORANGE, "ESM-IF1")):
            rows = src[pdb]["rows"]
            ks = [r["k"] for r in rows]
            dv = [100 * r["d_recovery"] for r in rows]
            ax.plot(ks, dv, "-o", color=colour, linewidth=1.6, markersize=3.6,
                    markeredgecolor="white", markeredgewidth=0.7, label=name)
        ax.axhline(0, color=INK, linewidth=0.8)
        ax.set_title(pdb, loc="left", fontsize=9, color=INK)
        ax.set_xlabel("neighbour chains $k$")
        recess(ax, grid_axis="y")
    axes[0].set_ylabel("change in native recovery (%)")

    # Direct labels on the first panel, at well-separated ends, in place of a
    # legend: the two curves diverge there, which is the panel's whole point.
    r0 = a[show[0]]["rows"]
    axes[0].text(r0[-1]["k"], 100 * r0[-1]["d_recovery"] + 1.6, "ProteinMPNN",
                 color=BLUE, fontsize=7.5, ha="right", fontweight="bold")
    r1 = b[show[0]]["rows"]
    # Offset upward: below its own final point the label landed on the axis.
    axes[0].text(r1[-1]["k"], 100 * r1[-1]["d_recovery"] + 1.6, "ESM-IF1",
                 color=ORANGE, fontsize=7.5, ha="right", fontweight="bold")

    fig.suptitle("Native sequence recovery vs added context "
                 "(NOT agreement with experiment)",
                 x=0.005, y=1.04, ha="left", fontsize=9.5, color=INK)
    # Leaves room between the suptitle and the per-panel titles, which
    # otherwise overlap.
    fig.subplots_adjust(top=0.80)
    fig.savefig(FIG / "fig4_models.png")
    plt.close(fig)
    return show


# ---------------------------------------------------------------- figure 5
def fig5():
    """Contact density predicts gain for ProteinMPNN only."""
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.9), sharey=True)
    for ax, (fname, colour, name) in zip(axes, (
            ("large_assemblies.json", BLUE, "ProteinMPNN"),
            ("large_assemblies_esmif.json", ORANGE, "ESM-IF1"))):
        data = json.load(open(RES / fname))
        x, y = [], []
        for d in data:
            for r in d["rows"]:
                cd, sg = r.get("contact_density"), r.get("step_gain")
                if cd is not None and sg is not None:
                    x.append(cd)
                    y.append(100 * sg)
        x, y = np.array(x), np.array(y)
        ax.scatter(x, y, s=26, color=colour, alpha=0.8, edgecolor="white",
                   linewidth=0.8, zorder=3)
        if len(x) > 2:
            from scipy.stats import spearmanr
            rho, p = spearmanr(x, y)
            # No regression line. The reported statistic is Spearman, a rank
            # correlation; an least-squares line would imply a linear claim
            # that is not being made and would let the single high-density
            # point appear to drive the association, which rank correlation
            # is specifically robust against.
            ax.text(0.04, 0.06,
                    f"$\\rho$ = {rho:+.3f}\np = {p:.1e}\nn = {len(x)}",
                    transform=ax.transAxes, va="bottom", fontsize=7.5,
                    color=INK,
                    bbox=dict(facecolor="white", edgecolor="none",
                              alpha=0.85, pad=2.5))
        ax.axhline(0, color=INK, linewidth=0.8)
        ax.set_title(name, loc="left", fontsize=9, color=INK)
        ax.set_xlabel("contact density of the added chain\n"
                      "(contacts per residue contributed)")
        recess(ax, grid_axis="both")
    axes[0].set_ylabel("step gain in recovery (%)")
    fig.suptitle("The contact-density law is ProteinMPNN-specific",
                 x=0.005, y=1.04, ha="left", fontsize=9.5, color=INK)
    fig.subplots_adjust(top=0.82)
    fig.savefig(FIG / "fig5_mechanism.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 6
def fig6(df_main):
    """The decoy control: the effect requires the correct interface."""
    path = RES / "decoy_control_matched.json"
    if not path.exists():
        print("fig6 skipped: no matched decoy results")
        return None
    d = pd.DataFrame(json.load(open(path)))

    rows = [
        ("Non-interface residues\n(no assembly contact)",
         df_main.drho_noninterface, df_main.cluster, ORANGE),
        ("Interface, decoy neighbour\n(non-native face, matched distance)",
         d.drho_interface_decoy, d.cluster, ORANGE),
        ("Interface, native neighbour",
         d.drho_interface_native, d.cluster, BLUE),
    ]
    stats = [(lab, boot(v, c), col) for lab, v, c, col in rows]
    stats = [(l, s, c) for l, s, c in stats if s]

    fig, ax = plt.subplots(figsize=(6.0, 2.7))
    ys = np.arange(len(stats))[::-1]
    for y, (lab, s, col) in zip(ys, stats):
        resolved = s["ci_low"] > 0 or s["ci_high"] < 0
        ax.plot([s["ci_low"], s["ci_high"]], [y, y], color=col, linewidth=2,
                solid_capstyle="round", alpha=1.0 if resolved else 0.55)
        ax.plot([s["mean"]], [y], "o", color=col, markersize=8,
                markeredgecolor="white", markeredgewidth=1.4,
                alpha=1.0 if resolved else 0.55, zorder=3)
        ax.text(s["ci_high"] + 0.004, y,
                f"{s['mean']:+.4f}" + ("  ✓" if resolved else ""),
                va="center", ha="left", fontsize=7.5,
                color=INK if resolved else INK2)
    ax.axvline(0, color=INK, linewidth=0.8)
    ax.set_yticks(ys)
    ax.set_yticklabels([l for l, _, _ in stats], fontsize=7)
    ax.set_xlabel(r"$\Delta\rho$  (context $-$ isolated subunit)")
    ax.set_xlim(-0.02, 0.085)
    ax.set_title("The benefit requires the correct interface", loc="left",
                 color=INK)
    recess(ax)
    fig.savefig(FIG / "fig6_decoy.png")
    plt.close(fig)
    return stats


# ---------------------------------------------------------------- figure 7
def fig7(df_mpnn):
    """Cross-model replication: the paper's strongest claim."""
    path = RES / "benchmark_stratified_esmif.json"
    if not path.exists():
        print("fig7 skipped: no ESM-IF1 results")
        return None
    e = pd.DataFrame(json.load(open(path)))
    shared = set(e.DMS_id) & set(df_mpnn.DMS_id)
    m = df_mpnn[df_mpnn.DMS_id.isin(shared)]
    e = e[e.DMS_id.isin(shared)]

    strata = [("Global", "drho_global"),
              ("Interface", "drho_interface"),
              ("Non-interface", "drho_noninterface")]
    fig, ax = plt.subplots(figsize=(5.8, 2.9))

    for si, (lab, col) in enumerate(strata):
        for off, (src, colour, name) in enumerate(
                ((m, BLUE, "ProteinMPNN"), (e, ORANGE, "ESM-IF1"))):
            s = boot(src[col], src.cluster)
            if not s:
                continue
            y = si * 1.0 + (0.16 if off == 0 else -0.16)
            resolved = s["ci_low"] > 0 or s["ci_high"] < 0
            ax.plot([s["ci_low"], s["ci_high"]], [y, y], color=colour,
                    linewidth=2, solid_capstyle="round",
                    alpha=1.0 if resolved else 0.5,
                    label=name if si == 0 else None)
            ax.plot([s["mean"]], [y], "o", color=colour, markersize=7,
                    markeredgecolor="white", markeredgewidth=1.3,
                    alpha=1.0 if resolved else 0.5, zorder=3)
            ax.text(s["ci_high"] + 0.004, y,
                    f"{s['mean']:+.4f}" + ("  ✓" if resolved else ""),
                    va="center", ha="left", fontsize=7, color=INK2)

    ax.axvline(0, color=INK, linewidth=0.8)
    ax.set_yticks(range(len(strata)))
    ax.set_yticklabels([l for l, _ in strata], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel(r"$\Delta\rho$  (assembly context $-$ isolated subunit)")
    ax.set_xlim(-0.02, 0.105)
    ax.set_title("Two unrelated architectures, the same answer", loc="left",
                 color=INK)
    ax.legend(loc="lower right", fontsize=7.5)
    recess(ax)
    fig.savefig(FIG / "fig7_cross_model.png")
    plt.close(fig)
    return len(shared)


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    df = load_combined()
    print(f"loaded {len(df)} assays, {df.cluster.nunique()} clusters")

    s = fig1(df)
    print("fig1 strata:")
    for lab, st in s:
        print(f"   {lab.splitlines()[0]:16s} {st['mean']:+.4f} "
              f"[{st['ci_low']:+.4f},{st['ci_high']:+.4f}]")
    print("fig2 paired: interface larger in %d/%d" % fig2(df))
    print("fig3 size:")
    for lab, st, n in fig3(df):
        print(f"   {lab.splitlines()[0]:8s} n={n:2d} {st['mean']:+.4f} "
              f"[{st['ci_low']:+.4f},{st['ci_high']:+.4f}]")
    print("fig4 systems:", fig4())
    fig5()
    n7 = fig7(df)
    if n7:
        print(f"fig7 cross-model: {n7} shared assays")
    s6 = fig6(df)
    if s6:
        print("fig6 decoy:")
        for lab, st, _ in s6:
            print(f"   {lab.splitlines()[0]:34s} {st['mean']:+.4f} "
                  f"[{st['ci_low']:+.4f},{st['ci_high']:+.4f}]")
    print("\nwrote:")
    for p in sorted(FIG.glob("*.png")):
        print(f"   {p}  ({p.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
