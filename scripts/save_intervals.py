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
