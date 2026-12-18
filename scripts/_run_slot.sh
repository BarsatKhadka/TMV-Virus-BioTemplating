#!/bin/bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
export OMP_NUM_THREADS=3 PYTHONPATH=src:scripts
/root/tmv-env/bin/python -u scripts/skempi_arm.py --model mpnn --decoy --slot 2>&1 | grep -E "INTERFACE|mean |skipped|Error" | tail -8 > results/logs/skempi_slot.log
/root/tmv-env/bin/python -u scripts/decoy_control.py --slot 2>&1 | tail -14 > results/logs/proteingym_slot.log
ls -la results/skempi_decoy_slot.json results/decoy_control_slot.json
