#!/usr/bin/env bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating" || exit 1
mkdir -p results/logs
rm -f results/logs/leak.log
setsid env OMP_NUM_THREADS=6 PYTHONPATH=src /root/tmv-env/bin/python -u \
  scripts/sequence_leak.py > results/logs/leak.log 2>&1 < /dev/null &
echo "launched pid=$!"
