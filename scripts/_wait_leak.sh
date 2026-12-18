#!/usr/bin/env bash
cd "/mnt/c/Users/Barsat Khadka/Documents/TMV-Virus-Biotemplating" || exit 1
for i in $(seq 1 60); do
  if ! pgrep -f "[s]equence_leak.py" > /dev/null 2>&1; then
    echo "=== finished after ~$((i * 30))s ==="
    cat results/logs/leak.log
    exit 0
  fi
  sleep 30
done
echo "=== still running after 30 min, partial log ==="
cat results/logs/leak.log
