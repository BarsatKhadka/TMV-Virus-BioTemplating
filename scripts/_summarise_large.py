import json
rs = json.load(open("results/large_assemblies_esmif.json"))
hdr = "{:6s} {:>5s} {:>7s} {:>7s} {:>8s} {:>8s} {:>8s} {:>5s}".format(
    "pdb", "n_nb", "base", "peak_k", "peak", "final", "decline", "mono")
print(hdr); print("-" * len(hdr))
for r in rs:
    d = [x["d_recovery"] for x in r["rows"]]
    print("{:6s} {:5d} {:7.1%} {:7d} {:+8.2%} {:+8.2%} {:+8.2%} {:>5s}".format(
        r["pdb"], r["n_neighbours"], r["baseline"], r["peak_k"],
        max(d), d[-1], r["decline_from_peak"], str(r["monotone"])))
neg = [(r["pdb"], x["k"], x["d_recovery"]) for r in rs for x in r["rows"]
       if x["d_recovery"] < -1e-9]
print()
print("contexts scoring BELOW the isolated subunit:")
print("  ", neg if neg else "none")
dips = [(r["pdb"], x["k"], x["step_gain"]) for r in rs for x in r["rows"]
        if x["step_gain"] < -1e-9]
print("negative single steps (a neighbour that HURT):", len(dips))
for p, k, g in dips:
    print(f"   {p} k={k} {g:+.2%}")
