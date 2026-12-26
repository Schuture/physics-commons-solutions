#!/usr/bin/env bash
# Recreate the finite-density reference, independent HMC run and corrected CL tests.
# Arguments are the executable path and a fresh destination for generated files.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exe="${1:?supply a compiled su3_kcl executable}"
dest="${2:?supply a fresh output directory}"
mkdir -- "$dest"
hmc=(--mode hmc --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --hmc-md 6 --hmc-dt 0.045 --hmc-meas 2)

# Recreate the mu=0 field used for stream A.
"$exe" "${hmc[@]}" --mu 0 --hot --therm 60 --steps 120 --seed 101 \
    --save-cfg "$dest/cfg101.bin" --out "$dest/hmc_mu0.csv" > "$dest/hmc_mu0.log"
"$exe" "${hmc[@]}" --mu 0.30 --load-cfg "$dest/cfg101.bin" --therm 30 --steps 180 --seed 102 \
    --save-cfg "$dest/start_A.bin" --out "$dest/hmc_mu030_A.csv" > "$dest/hmc_mu030_A.log"
# B is an independent hot initialization at mu a = 0.30.
"$exe" "${hmc[@]}" --mu 0.30 --hot --therm 100 --steps 180 --seed 1102 \
    --save-cfg "$dest/start_B.bin" --out "$dest/hmc_mu030_B.csv" > "$dest/hmc_mu030_B.log"

# Record from step zero to make both starting conditions visible. The analysis
# reports the 200-step cut and split histories separately.
for tag in A B; do
    bash "$(dirname "${BASH_SOURCE[0]}")/run_corrected.sh" "$exe" "$dest" "$tag"
done
