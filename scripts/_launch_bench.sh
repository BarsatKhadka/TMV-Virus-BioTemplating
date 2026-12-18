#!/usr/bin/env bash
# Launch the long benchmarks detached, so no outer timeout can truncate them.
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating" || exit 1
mkdir -p results/logs
nohup env OMP_NUM_THREADS=6 PYTHONPATH=src /root/tmv-env/bin/python -u \
  scripts/benchmark_stratified.py --model esmif \
  > results/logs/esmif.log 2>&1 &
echo "esmif pid $!"
nohup env OMP_NUM_THREADS=6 PYTHONPATH=src /root/tmv-env/bin/python -u \
  scripts/benchmark_stratified.py --model mpnn \
  --sets primary_homomer,secondary_heteromer \
  --out results/benchmark_combined.json \
  > results/logs/combined.log 2>&1 &
echo "combined pid $!"
sleep 3
echo "running: $(ps -eo pid,cmd | grep -c '[b]enchmark_stratified')"
