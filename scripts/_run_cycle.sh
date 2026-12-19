#!/bin/bash
source /root/tmv-env/bin/activate
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
OMP_NUM_THREADS=4 python scripts/skempi_arm.py --out results/skempi_cycle.json > results/logs/skempi_cycle.log 2>&1
