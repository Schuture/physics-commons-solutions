#!/bin/bash
# Run from project root. Pilot time is a single-epoch limit for this diagnostic.
set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for spec in 3-2-1 3-2-5/3 3-3-5/3 4-2-5/3 5-3-5/3; do
    IFS=- read -r m q a <<< "$spec"
    ./files/python submission/code/pilot_moments.py --m "$m" --q "$q" --alpha "$a" --dps 130 --deltas .01 1e-4 1e-6 1e-10
done
