#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONPATH="../..${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
python cohort.py
python -c 'import json; print("\n".join(f"{a} {c}" for row in json.load(open("cohort.json")) for a,c in row))' > points.txt
g++ -O3 -march=native -fopenmp scan.cpp -o scan
./scan < points.txt
sha256sum -c SHA256SUMS
python verify_pilot.py
python analyze.py
