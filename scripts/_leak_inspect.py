import json
d = json.load(open("results/sequence_leak.json"))["rows"]
print("pdb    kind       L   uncond   true    scram    leak    spread")
for r in sorted(d, key=lambda x: -x["leak"]):
    print("{:6s} {:10s} {:4d} {:7.3f} {:7.3f} {:7.3f} {:+7.3f} {:7.3f}".format(
        r["pdb"], r["kind"], r["n_residues"], r["rec_uncond_context"],
        r["rec_cond_true"], r["rec_cond_scrambled"], r["leak"],
        r["scrambled_spread"]))
