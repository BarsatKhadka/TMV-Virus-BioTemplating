#!/bin/bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
export OMP_NUM_THREADS=4 PYTHONPATH=src:scripts
for P in 2tmv 6rlp; do
  TMV_PDB=$P TMV_OUT=results/tmv_landscape_$P /root/tmv-env/bin/python -u scripts/tmv_landscape.py 2>&1 | grep -E "target|set[123]_|Error|assert" | tail -6
done
