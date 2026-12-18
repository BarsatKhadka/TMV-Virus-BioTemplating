#!/bin/bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating"
TMV_ALT=1 TMV_OUT=results/tmv_landscape_chainB OMP_NUM_THREADS=4 PYTHONPATH=src:scripts /root/tmv-env/bin/python -u scripts/tmv_landscape.py 2>&1 | grep -E "target|set[123]|agreement|Error|assert" | tail -15
