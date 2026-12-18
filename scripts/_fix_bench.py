import pathlib
p = pathlib.Path("scripts/benchmark_all.py")
s = p.read_text()
s = s.replace(
"from asmctx.analysis import AssayScores, cluster_bootstrap, spearman  # noqa: E402",
"from asmctx.analysis import AssayScores, spearman  # noqa: E402\nfrom asmctx.analysis.stats import cluster_bootstrap_values  # noqa: E402")
s = s.replace(
"""    cb = cluster_bootstrap([a for a, _ in assays],
                           context=assays[0][1]["full_label"], n_boot=3000)
    print(f"\\ncluster bootstrap on the full shell:")
    print(f"  mean drho {cb['mean_drho']:+.4f}  "
          f"95% CI [{cb['ci_low']:+.4f}, {cb['ci_high']:+.4f}]  "
          f"clusters={cb['n_clusters']}")""",
"""    clusters = [a.cluster for a, _ in assays]
    vals = [r["drho_full"] for _, r in assays]
    cb = cluster_bootstrap_values(vals, clusters, n_boot=5000)
    print("\\ncluster bootstrap, each assay at its largest neighbourhood:")
    print(f"  mean drho {cb['mean']:+.4f}  "
          f"95% CI [{cb['ci_low']:+.4f}, {cb['ci_high']:+.4f}]")
    print(f"  median {cb['median']:+.4f}   clusters={cb['n_clusters']} "
          f"(assays={cb['n']})")
    print(f"  improved {cb['n_improved']}  worsened {cb['n_worsened']}  "
          f"unchanged {cb['n_unchanged']}")
    ci_excludes_zero = (cb['ci_low'] > 0) or (cb['ci_high'] < 0)
    print(f"  CI excludes zero: {ci_excludes_zero}")""")
p.write_text(s)
print("patched benchmark_all.py")
