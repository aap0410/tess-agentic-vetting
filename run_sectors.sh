#!/bin/bash
# Autopilot: QLP FFI transit search, northern sectors 14 to 26, 5000 targets each
cd ~/tess
for s in 20 14 15 16 17 18 19 21 22 23 24 25 26; do
  nice -n 15 .venv/bin/python tess_search.py --sector $s --max-targets 5000 --workers 3 > logs_s$s.txt 2>&1
  echo "sector $s done $(date)"
done
