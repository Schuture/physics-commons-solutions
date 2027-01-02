#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for spec in 3-2-3 4-3-5 5-2-7 6-3-9; do
  IFS=- read -r m q j <<< "$spec"
  ./files/python submission/code/pilot_moments.py --m "$m" --q "$q" --alpha 5/3 --target "$j" --dps 170 --deltas 1e-4 1e-8 1e-12
done
