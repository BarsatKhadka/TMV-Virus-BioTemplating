# ProteinMPNN training-set overlap with the SKEMPI complexes (descriptive, not a hypothesis test)

Source: `list_with_split.csv` from the RosettaCommons/ProteinMPNN Hugging Face dataset (172 MB; columns CHAINID,
DEPOSITION, RESOLUTION, HASH, CLUSTER, SEQUENCE, SPLIT; downloaded to the git-ignored `data/proteinmpnn_split/`).
It lists 535,768 chains from 157,887 PDB entries, all labelled `train` (one row has no label). Validation/test
cluster files are not in it. Whether this exact file is the list used for the v_48_020 weights is not verified;
the PDB biounit snapshot (2021-08-02) matches the repository's training data description.

Result (scripts/pmpnn_overlap_probe.py, log results/logs/pmpnn_overlap.txt), by PDB entry id only:
**43 of the 45 SKEMPI complexes scored in results/skempi_cycle.json have the same PDB entry in the training list**;
1mi5 and 3mzg are absent. So the earlier "inside the training date window" statement is strengthened to direct entry
overlap for 43/45. Held-out interface delta-rho cannot be computed from the 2 absent complexes.

What this does and does not show: it shows ProteinMPNN saw these structures (in some cases possibly as a different
biounit/chain set). It does not show leakage of binding labels, since training used sequence given structure, not
affinity. Cluster-level overlap (sequence similarity to training clusters, which is the stricter test) was NOT computed:
it needs sequence clustering of our complexes against the CLUSTER ids, not attempted here.
