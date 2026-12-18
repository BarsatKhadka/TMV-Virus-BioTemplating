#!/bin/bash
# One job per k; each writes its own result file. Verify the artifact, not the exit code.
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
for K in 16 24 32 48; do
  echo "=== k=$K ==="
  OMP_NUM_THREADS=4 PYTHONPATH=src /root/tmv-env/bin/python -u scripts/skempi_arm.py \
    --model mpnn --k "$K" --out "results/skempi_k${K}.json" 2>&1 | grep -E "model=|=== |INTERFACE|mean " 
  ls -la "results/skempi_k${K}.json" 2>&1 | tail -1
done
