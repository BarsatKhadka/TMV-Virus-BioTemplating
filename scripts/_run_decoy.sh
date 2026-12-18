#!/bin/bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
OMP_NUM_THREADS=4 PYTHONPATH=src:scripts /root/tmv-env/bin/python -u scripts/skempi_arm.py --model mpnn --decoy 2>&1 | grep -E "model=|INTERFACE|mean |skipped|failed|Error" | tail -40
ls -la results/skempi_decoy.json
