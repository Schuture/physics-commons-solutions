#!/usr/bin/env bash
# Prepare an independent starting field. Only the last field is used in CL.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exe="${1:?supply an executable}"
dest="${2:?supply the output directory}"
work="$dest/hot_B"
mkdir -p "$work"
start=(--hot)
for seed in 1102 1103 1104 1105; do
    if [[ ! -e "$work/$seed.done" ]]; then
        "$exe" --mode hmc --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0.30 --hmc-md 6 --hmc-dt 0.045 \
            --hmc-meas 2 "${start[@]}" --therm 0 --steps 20 --seed "$seed" \
            --save-cfg "$work/$seed.bin" --out "$work/$seed.csv" > "$work/$seed.log"
        [[ -s "$work/$seed.bin" && $(wc -l < "$work/$seed.csv") -eq 11 ]]
        head -1 "$work/$seed.log"
        touch "$work/$seed.done"
    fi
    start=(--load-cfg "$work/$seed.bin")
done
cp "$work/1105.bin" "$dest/start_B.bin"
