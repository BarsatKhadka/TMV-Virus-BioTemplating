#!/bin/bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
OMP_NUM_THREADS=4 PYTHONPATH=src /root/tmv-env/bin/python -u scripts/benchmark_stratified.py \
  --sets primary_homomer,secondary_heteromer --k 16 --out results/benchmark_k16.json \
  --model mpnn 2>&1 | grep -E "sets=|iface=|SKIP|=== "
ls -la results/benchmark_k16.json 2>&1 | tail -1
