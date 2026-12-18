"""Re-score a few analysed assays and require bit-identical delta-rho.

The unit tests cover src/asmctx. They do not cover the benchmark scripts'
contracts, and this project has changed `run()` in benchmark_stratified.py -
adding skip reasons and a manifest filter - after its headline numbers were
published. A change there that silently perturbed scoring would not fail any
test; it would just quietly disagree with the paper.

Usage:
    python scripts/regress_check.py [n_assays]

Re-scores the first n analysed assays into a scratch file and compares every
delta-rho against results/benchmark_combined.json at 1e-9. Any difference is a
regression, because nothing in those edits should move a number.
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
tmp = Path(tempfile.gettempdir()) / "regress_check.json"
if tmp.exists():
    tmp.unlink()

cmd = [sys.executable, "scripts/benchmark_stratified.py", "--sets",
       "primary_homomer", "--limit", str(n), "--out", str(tmp),
       "--model", "mpnn"]
# Scores depend on the CPU thread count at the 1e-7 to 1e-6 level, because
# floating-point reduction order changes with it (verified: 1, 4 and 8 threads
# give three different values). The published numbers were produced at 4 threads,
# so the check pins that. Without it a clean change fails and a real one could
# hide behind the noise.
import os
env = dict(os.environ, OMP_NUM_THREADS="4", PYTHONPATH="src")
subprocess.run(cmd, check=True, capture_output=True, env=env)

new = {r["DMS_id"]: r for r in json.loads(tmp.read_text())}
old = {r["DMS_id"]: r for r in
       json.loads(Path("results/benchmark_combined.json").read_text())}
bad = 0
for k, v in new.items():
    if k not in old:
        print(f"{k}: not in committed results")
        bad += 1
        continue
    for f in ("drho_global", "drho_interface", "drho_noninterface"):
        a, b = v.get(f), old[k].get(f)
        if a is None or b is None:
            continue
        if abs(a - b) > 1e-9:
            print(f"MISMATCH {k} {f}: {a:+.9f} vs {b:+.9f}")
            bad += 1
    if not bad:
        print(f"{k[:40]:40s} reproduces exactly")

print(f"\nregression: {'PASS' if bad == 0 and new else 'FAIL'} "
      f"({len(new)} assays re-scored)")
sys.exit(1 if bad or not new else 0)
