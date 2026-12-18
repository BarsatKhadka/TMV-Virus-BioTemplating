#!/bin/bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
TMV_PDB=4udv TMV_OUT=results/tmv_landscape_4udv OMP_NUM_THREADS=2 PYTHONPATH=src:scripts /root/tmv-env/bin/python -u scripts/tmv_landscape.py 2>&1 | grep -E "target|set[123]|agreement|Error|assert" | tail -15
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating" && /root/tmv-env/bin/python scripts/tmv_robustness.py results/tmv_landscape results/tmv_landscape_4udv structure 2>&1 | tail -40
