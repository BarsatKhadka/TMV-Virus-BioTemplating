"""Recompute and persist every confidence interval the manuscript quotes.

verify_numbers.py, once its tolerance followed the precision quoted, reduced the
unmatched set to 16 figures -- all of them CI bounds. The bootstrap intervals
are the paper's load-bearing numbers and they existed only in log files, because
the benchmark scripts print them and store only per-assay values.

This recomputes each interval from the committed per-assay and per-complex
records, using the same cluster bootstrap, and writes them to
results/intervals.json. Any disagreement with the manuscript is a transcription
error worth finding.
"""
import json, sys
from pathlib import Path
sys.path.insert(0, "src")
import numpy as np
from asmctx.analysis.stats import cluster_bootstrap_values

def ci(values, clusters):
    st = cluster_bootstrap_values(list(values), list(clusters),
                                  n_boot=20000, seed=0)
    return {"mean": st["mean"], "ci_low": st["ci_low"], "ci_high": st["ci_high"],
            "n": st["n"], "n_clusters": st["n_clusters"]}

out = {}

ARMS = {
    "proteingym_mpnn": ("results/benchmark_combined.json", "cluster"),
    "proteingym_esmif": ("results/benchmark_stratified_esmif.json", "cluster"),
    "skempi_mpnn_v020": ("results/skempi_arm.json", "pdb"),
    "skempi_mpnn_v002": ("results/skempi_v_48_002.json", "pdb"),
    "skempi_mpnn_v030": ("results/skempi_v_48_030.json", "pdb"),
    "skempi_mpnn_soluble": ("results/skempi_soluble.json", "pdb"),
    "skempi_esmif": ("results/skempi_esmif.json", "pdb"),
    "skempi_mif": ("results/skempi_mif.json", "pdb"),
}
for arm, (path, ckey) in ARMS.items():
    if not Path(path).exists():
        out[arm] = {"status": "not yet run"}
        continue
    rows = json.loads(Path(path).read_text())
    if not rows:
        out[arm] = {"status": "empty"}
        continue
    block = {"n_units": len(rows)}
    for key, label in (("drho_global", "global"),
                       ("drho_interface", "interface"),
                       ("drho_noninterface", "non_interface")):
        v = [r.get(key) for r in rows]
        c = [r.get(ckey) for r in rows]
        keep = [(x, y) for x, y in zip(v, c)
                if x is not None and np.isfinite(x)]
        if len(keep) >= 3:
            block[label] = ci([x for x, _ in keep], [y for _, y in keep])
    # paired, within unit
    pv, pc = [], []
    for r in rows:
        a, b = r.get("drho_interface"), r.get("drho_noninterface")
        if a is not None and b is not None and np.isfinite(a) and np.isfinite(b):
            pv.append(a - b); pc.append(r.get(ckey))
    if len(pv) >= 3:
        block["paired"] = ci(pv, pc)
        block["paired"]["interface_better"] = int(sum(1 for x in pv if x > 0))
    out[arm] = block

Path("results/intervals.json").write_text(json.dumps(out, indent=2, default=float))
for arm, b in out.items():
    if "status" in b:
        print(f"{arm}: {b['status']}")
        continue
    i = b.get("interface", {})
    print(f"{arm}: interface {i.get('mean', float('nan')):+.4f} "
          f"[{i.get('ci_low', float('nan')):+.4f}, "
          f"{i.get('ci_high', float('nan')):+.4f}]  "
          f"{i.get('n_clusters', 0)}cl")
print("\nwrote results/intervals.json")


# ---------------------------------------------------------------------------
# Subgroup intervals. verify_numbers.py's last 10 unmatched figures were all
# subgroup CI bounds -- endpoint strata, size strata, homomer vs heteromer, and
# the SKEMPI distance bands -- computed in analysis scripts that printed without
# saving. Recomputed here from the same committed inputs.
# ---------------------------------------------------------------------------
def _subgroups() -> None:
    import pandas as pd
    sub = {}

    rows = json.loads(Path("results/benchmark_combined.json").read_text())
    # endpoint strata
    ep = {}
    for key in sorted({r["endpoint"] for r in rows if r.get("endpoint")}):
        sel = [r for r in rows if r.get("endpoint") == key
               and r.get("drho_interface") is not None
               and np.isfinite(r["drho_interface"])]
        if len(sel) >= 3:
            ep[key] = ci([r["drho_interface"] for r in sel],
                         [r["cluster"] for r in sel])
    sub["proteingym_mpnn_by_endpoint"] = ep

    # homomer vs heteromer, via the curated study sets
    try:
        sets = pd.read_csv("results/study_sets.csv")
        kind = dict(zip(sets.DMS_id, sets.study_set))
    except Exception:
        kind = {}
    hk = {}
    for label, want in (("homomer", "primary_homomer"),
                        ("heteromer", "secondary_heteromer")):
        sel = [r for r in rows if kind.get(r["DMS_id"]) == want
               and r.get("drho_interface") is not None
               and np.isfinite(r["drho_interface"])]
        if len(sel) >= 3:
            hk[label] = ci([r["drho_interface"] for r in sel],
                           [r["cluster"] for r in sel])
    sub["proteingym_mpnn_by_assembly_kind"] = hk

    # SKEMPI non-interface by distance band
    dpath = Path("results/skempi_distance.json")
    if dpath.exists():
        from scipy.stats import spearmanr
        dd = json.loads(dpath.read_text())
        non = [r for r in dd if r["loc"] in ("SUR", "INT")]
        bands = {}
        for lo, hi in ((0, 8), (8, 12), (12, 20), (20, 10 ** 9)):
            vals, cl = [], []
            for p in sorted({r["pdb"] for r in non}):
                m = [r for r in non if r["pdb"] == p and lo <= r["dist"] < hi]
                if len(m) < 8:
                    continue
                y = -np.array([r["ddg"] for r in m])
                a = spearmanr([r["lo_sub"] for r in m], y).correlation
                b = spearmanr([r["lo_cpx"] for r in m], y).correlation
                if np.isfinite(a) and np.isfinite(b):
                    vals.append(float(b - a)); cl.append(p)
            if len(vals) >= 3:
                bands[f"{lo}-{hi if hi < 10**9 else 'inf'}A"] = ci(vals, cl)
        sub["skempi_noninterface_by_distance"] = bands

    cur = json.loads(Path("results/intervals.json").read_text())
    cur["subgroups"] = sub
    Path("results/intervals.json").write_text(
        json.dumps(cur, indent=2, default=float))
    for k, v in sub.items():
        print(f"\n{k}:")
        for kk, vv in v.items():
            print(f"  {kk:14s} {vv['mean']:+.4f} "
                  f"[{vv['ci_low']:+.4f}, {vv['ci_high']:+.4f}]  "
                  f"{vv['n_clusters']}cl")


_subgroups()
