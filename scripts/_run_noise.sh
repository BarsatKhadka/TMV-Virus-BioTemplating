#!/usr/bin/env bash
# Two more ProteinMPNN checkpoints on the SKEMPI arm, sequentially.
# In a script file, not inline in `wsl bash -lc '...'`, because loop variables
# and $-expansions come back empty through that path -- see notes/running_jobs.md.
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating" || exit 1
export OMP_NUM_THREADS=6 PYTHONPATH=src
for w in v_48_002 v_48_030; do
  echo "=== ${w} ==="
  /root/tmv-env/bin/python -u scripts/skempi_arm.py \
      --weights "${w}" --out "results/skempi_${w}.json" 2>&1 | tail -12
done
