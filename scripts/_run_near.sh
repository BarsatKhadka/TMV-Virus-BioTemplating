#!/bin/bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
OMP_NUM_THREADS=4 PYTHONPATH=src:scripts /root/tmv-env/bin/python -u scripts/leak_symmetry_near.py 2>&1 | tail -12
