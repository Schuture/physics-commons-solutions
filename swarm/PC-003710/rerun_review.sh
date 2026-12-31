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
# Use a separate hot start for B. These HMC steps only prepare the field.
bash "$(dirname "${BASH_SOURCE[0]}")/prepare_B.sh" "$exe" "$dest"

# Check the legacy scalar stream against the first archived measurements.
"$exe" --mode cl --kernel scalar --c1 0,0.20 --c2 0,-0.20 --c3 0.15,0 --c4 0.15,0 \
    --stepper rk2-legacy --force-schur --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0.30 \
    --load-cfg "$dest/cfg101.bin" --therm 200 --therm-eps 0.002 --steps 20 --eps 0.002 \
    --meas 10 --cool 10 --max-U 50 --seed 503 \
    --out "$dest/legacy_prefix.csv" > "$dest/legacy_prefix.log"

# Record from step zero to make both starting conditions visible. The analysis
# reports the 200-step cut and split histories separately.
for kernel in sc_poly sc_codd; do
    for tag in A B; do
        bash "$(dirname "${BASH_SOURCE[0]}")/run_corrected.sh" "$exe" "$dest" "$tag" "$dest" "$kernel"
    done
done

# Corrected-sign zero-density controls on 4^4 matching the archived w2_mu000 cadence.
"$exe" --mode cl --kernel scalar --c1 0,0.20 --c2 0,-0.20 --c3 0.15,0 --c4 0.15,0 \
    --stepper rk2 --force-schur --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0 \
    --load-cfg "$dest/start_A.bin" --therm 100 --steps 800 --eps 0.002 --meas 10 \
    --cool 0 --seed 8503 --out "$dest/cl_mu0_sc_poly.csv" > "$dest/cl_mu0_sc_poly.log"
"$exe" --mode cl --kernel scalar --c1 0,0.25 --c2 0,-0.25 --c3 0,0 --c4 0,0 \
    --stepper rk2 --force-schur --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0 \
    --load-cfg "$dest/start_A.bin" --therm 100 --steps 800 --eps 0.002 --meas 10 \
    --cool 0 --seed 8603 --out "$dest/cl_mu0_sc_codd.csv" > "$dest/cl_mu0_sc_codd.log"
