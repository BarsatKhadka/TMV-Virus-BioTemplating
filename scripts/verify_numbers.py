"""Cross-check every statistic in the manuscript against the committed results.

The manuscript is written by hand from script output, so a transcription slip is
silent and survives every test in the repo. This extracts signed decimals from
the prose and asks whether each appears in some results JSON.

Tolerance follows the precision QUOTED: a figure written to three decimals is
matched to 5e-4, one written to four decimals to 5e-5. An earlier version used
5e-5 throughout and reported 38 unmatched numbers, most of which were
three-decimal correlations that do match at their own precision -- a false alarm
created by the checker, not by the manuscript.

It cannot prove a number sits in the right sentence, only that it exists in the
measured record. Anything it cannot find is a transcription error, or a value
computed in a script whose output was never saved; both are worth knowing.
"""
import json, re, sys
from pathlib import Path

man = Path("paper/manuscript.md").read_text(encoding="utf-8")

quoted = {}
for m in re.finditer(r"[+−-]\s?0\.(\d{3,4})", m_str := man):
    t = m.group(0).replace("−", "-").replace(" ", "")
    dp = len(m.group(1))
    try:
        v = float(t)
    except ValueError:
        continue
    quoted.setdefault(round(v, dp), max(quoted.get(round(v, dp), 0), dp))
print(f"{len(quoted)} distinct signed decimals in the manuscript")

pool = []
def harvest(o):
    if isinstance(o, dict):
        for v in o.values():
            harvest(v)
    elif isinstance(o, list):
        for v in o:
            harvest(v)
    elif isinstance(o, (int, float)) and not isinstance(o, bool):
        pool.append(float(o))

files = sorted(Path("results").glob("*.json"))
for f in files:
    try:
        harvest(json.loads(f.read_text()))
    except Exception:
        continue
pool = [p for p in pool if abs(p) < 1e6]
print(f"{len(pool)} numeric values across {len(files)} results files")

missing = []
for v, dp in sorted(quoted.items()):
    tol = 5 * 10 ** (-(dp + 1))
    if any(abs(v - p) <= tol or abs(-v - p) <= tol for p in pool):
        continue
    missing.append((v, dp))

ok = len(quoted) - len(missing)
print(f"\n{ok}/{len(quoted)} trace to a results file "
      f"({ok/len(quoted):.0%}), matched at the precision quoted")
if missing:
    print("\nunmatched -- inspect each:")
    for v, dp in missing:
        pat = f"{v:+.{dp}f}".replace("+", "[+]?").replace("-", "[-−]")
        ctx = ""
        for mm in re.finditer(pat, man):
            s = max(0, mm.start() - 70)
            ctx = " ".join(man[s:mm.end() + 25].split())
            break
        print(f"  {v:+.{dp}f} ({dp}dp)  ...{ctx[-85:]}")
