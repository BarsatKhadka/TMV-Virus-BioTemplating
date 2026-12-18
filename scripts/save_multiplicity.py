"""Count every interval estimate the paper reports, and how many resolve.

Section 3.13 answers the multiplicity question with a comparison of magnitudes:
22 resolved intervals against ~2.4 expected under a global null. Those counts
have to come from an artifact like every other figure, not from prose.
"""
import json
from pathlib import Path

iv = json.loads(Path("results/intervals.json").read_text())
total = resolved = 0
leaves = []

def walk(d, path=""):
    global total, resolved
    if isinstance(d, dict):
        if "ci_low" in d and "ci_high" in d:
            total += 1
            ex = d["ci_low"] > 0 or d["ci_high"] < 0
            resolved += bool(ex)
            leaves.append({"path": path, "mean": d.get("mean"),
                           "ci_low": d["ci_low"], "ci_high": d["ci_high"],
                           "excludes_zero": bool(ex)})
            return
        for k, v in d.items():
            walk(v, f"{path}/{k}")

walk(iv)
out = {"n_intervals": total, "n_excluding_zero": resolved,
       "expected_false_positives_global_null": round(total * 0.05, 1),
       "note": "Estimates are NOT independent: strata nest within the same "
               "assays, architectures score the same structures, checkpoints "
               "differ only in training noise. The expectation is a crude "
               "benchmark, not a calibrated null.",
       "intervals": leaves}
Path("results/multiplicity.json").write_text(json.dumps(out, indent=2, default=float))
print(f"intervals={total}  excluding zero={resolved}  "
      f"expected under global null={total*0.05:.1f}")
print("wrote results/multiplicity.json")
