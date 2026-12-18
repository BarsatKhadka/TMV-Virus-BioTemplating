"""Cross-check every statistic in the manuscript against the committed results.

The manuscript is written by hand from script output, so a transcription slip
is silent and survives every test in the repo. This extracts signed four-decimal
figures from the prose and asks whether each appears in some results JSON,
within a tolerance that allows for rounding.

It cannot prove a number is in the right sentence -- only that it exists
somewhere in the measured record. A figure it cannot find is either a
transcription error or a value computed in an analysis script whose output was
never saved, and both are worth knowing before submission.
"""
import json, re, sys
from pathlib import Path

TOL = 5e-5
man = Path("paper/manuscript.md").read_text(encoding="utf-8")

# every signed 3-or-4 decimal number in the prose
found = set()
for m in re.finditer(r"[+−-]\s?0\.\d{3,4}", man):
    t = m.group(0).replace("−", "-").replace(" ", "")
    try:
        found.add(round(float(t), 4))
    except ValueError:
        pass
print(f"{len(found)} distinct signed decimals in the manuscript")

pool = []
def harvest(o):
    if isinstance(o, dict):
        for v in o.values():
            harvest(v)
    elif isinstance(o, list):
        for v in o:
            harvest(v)
    elif isinstance(o, (int, float)):
        try:
            pool.append(float(o))
        except Exception:
            pass

files = sorted(Path("results").glob("*.json"))
for f in files:
    try:
        harvest(json.loads(f.read_text()))
    except Exception:
        continue
print(f"{len(pool)} numeric values across {len(files)} results files")

pool_r = {round(v, 4) for v in pool}
missing = []
for v in sorted(found):
    if v in pool_r or -v in pool_r:
        continue
    if any(abs(v - p) < TOL or abs(-v - p) < TOL for p in pool):
        continue
    missing.append(v)

print(f"\n{len(found) - len(missing)}/{len(found)} trace to a results file")
if missing:
    print("\nnot found in any results JSON (check these by hand):")
    for v in missing:
        ctx = []
        for m in re.finditer(re.escape(f"{v:+.4f}".replace("+", "")), man):
            s = max(0, m.start() - 60)
            ctx.append(" ".join(man[s:m.end() + 20].split())[-80:])
        print(f"  {v:+.4f}  {ctx[0] if ctx else '(context not located)'}")
