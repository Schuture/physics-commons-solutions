#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export TMPDIR="$PWD/.tmp"
mkdir -p work/data

BIN="./work/sim_glass2d_v4"

JOBS="$PWD/work/batch1_jobs.txt"
cat > "$JOBS" << 'EOJ'
--model IPL12 --N 4096 --Tp 0.25 --nconf 10 --seed0 20000 --eq_sweeps 800 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL12_N4096_T025
--model IPL12 --N 4096 --Tp 0.20 --nconf 10 --seed0 21000 --eq_sweeps 900 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL12_N4096_T020
--model IPL12 --N 4096 --Tp 0.14 --nconf 10 --seed0 22000 --eq_sweeps 1000 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL12_N4096_T014
--model IPL12 --N 4096 --Tp 0.101 --nconf 10 --seed0 23000 --eq_sweeps 1200 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL12_N4096_T101
--model IPL12 --N 4096 --Tp 0.07 --nconf 10 --seed0 24000 --eq_sweeps 1400 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL12_N4096_T070
--model IPL12 --N 4096 --Tp 0.05 --nconf 10 --seed0 25000 --eq_sweeps 1600 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL12_N4096_T050
--model IPL12 --N 4096 --Tp 0.03 --nconf 10 --seed0 26000 --eq_sweeps 2000 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL12_N4096_T030
--model IPL8 --N 4096 --Tp 0.20 --nconf 10 --seed0 40000 --eq_sweeps 800 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL8_N4096_T020
--model IPL8 --N 4096 --Tp 0.12 --nconf 10 --seed0 41000 --eq_sweeps 1000 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL8_N4096_T012
--model IPL8 --N 4096 --Tp 0.06 --nconf 10 --seed0 42000 --eq_sweeps 1400 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL8_N4096_T006
--model IPL6 --N 4096 --Tp 0.15 --nconf 10 --seed0 60000 --eq_sweeps 800 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL6_N4096_T015
--model IPL6 --N 4096 --Tp 0.08 --nconf 10 --seed0 61000 --eq_sweeps 1000 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL6_N4096_T008
--model IPL6 --N 4096 --Tp 0.04 --nconf 10 --seed0 62000 --eq_sweeps 1400 --do_phm 0 --do_lanczos 1 --lanczos_steps 600 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --out work/data/b1_IPL6_N4096_T004
--model KALJ --N 4096 --Tp 1.00 --nconf 4 --seed0 70000 --eq_sweeps 500 --do_phm 0 --gam_wmax 3.2 --gam_dw 0.04 --do_lanczos 1 --lanczos_steps 500 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --ftol 1e-10 --out work/data/b1_KALJ_N4096_T100
--model KALJ --N 4096 --Tp 0.65 --nconf 4 --seed0 71000 --eq_sweeps 600 --do_phm 0 --gam_wmax 3.2 --gam_dw 0.04 --do_lanczos 1 --lanczos_steps 500 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --ftol 1e-10 --out work/data/b1_KALJ_N4096_T065
--model KALJ --N 4096 --Tp 0.45 --nconf 4 --seed0 72000 --eq_sweeps 800 --do_phm 0 --gam_wmax 3.2 --gam_dw 0.04 --do_lanczos 1 --lanczos_steps 500 --do_pw 1 --do_dos_trace 1 --dos_traces 4 --ftol 1e-10 --out work/data/b1_KALJ_N4096_T045
--model IPL12 --N 1024 --Tp 0.25 --nconf 60 --seed0 10000 --eq_sweeps 800 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL12_N1024_T025_fet
--model IPL12 --N 1024 --Tp 0.20 --nconf 60 --seed0 11000 --eq_sweeps 900 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL12_N1024_T020_fet
--model IPL12 --N 1024 --Tp 0.14 --nconf 60 --seed0 12000 --eq_sweeps 1000 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL12_N1024_T014_fet
--model IPL12 --N 1024 --Tp 0.101 --nconf 60 --seed0 13000 --eq_sweeps 1200 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL12_N1024_T101_fet
--model IPL12 --N 1024 --Tp 0.07 --nconf 60 --seed0 14000 --eq_sweeps 1400 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL12_N1024_T070_fet
--model IPL12 --N 1024 --Tp 0.05 --nconf 60 --seed0 15000 --eq_sweeps 1600 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL12_N1024_T050_fet
--model IPL12 --N 1024 --Tp 0.03 --nconf 60 --seed0 16000 --eq_sweeps 2000 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL12_N1024_T030_fet
--model IPL8 --N 1024 --Tp 0.20 --nconf 60 --seed0 30000 --eq_sweeps 800 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL8_N1024_T020_fet
--model IPL8 --N 1024 --Tp 0.12 --nconf 60 --seed0 31000 --eq_sweeps 1000 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL8_N1024_T012_fet
--model IPL8 --N 1024 --Tp 0.06 --nconf 60 --seed0 32000 --eq_sweeps 1400 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL8_N1024_T006_fet
--model IPL6 --N 1024 --Tp 0.15 --nconf 60 --seed0 50000 --eq_sweeps 800 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL6_N1024_T015_fet
--model IPL6 --N 1024 --Tp 0.08 --nconf 60 --seed0 51000 --eq_sweeps 1000 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL6_N1024_T008_fet
--model IPL6 --N 1024 --Tp 0.04 --nconf 60 --seed0 52000 --eq_sweeps 1400 --do_phm 0 --do_lanczos 0 --do_pw 1 --out work/data/b1_IPL6_N1024_T004_fet
--model KALJ --N 1024 --Tp 1.00 --nconf 20 --seed0 80000 --eq_sweeps 500 --do_phm 0 --do_lanczos 0 --do_pw 1 --ftol 1e-10 --out work/data/b1_KALJ_N1024_T100_fet
--model KALJ --N 1024 --Tp 0.65 --nconf 20 --seed0 81000 --eq_sweeps 600 --do_phm 0 --do_lanczos 0 --do_pw 1 --ftol 1e-10 --out work/data/b1_KALJ_N1024_T065_fet
--model KALJ --N 1024 --Tp 0.45 --nconf 20 --seed0 82000 --eq_sweeps 800 --do_phm 0 --do_lanczos 0 --do_pw 1 --ftol 1e-10 --out work/data/b1_KALJ_N1024_T045_fet
--model IPL12 --N 1024 --Tp 0.25 --nconf 30 --seed0 10000 --eq_sweeps 800 --do_phm 1 --omega_max 1.2 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL12_N1024_T025_phm
--model IPL12 --N 1024 --Tp 0.20 --nconf 30 --seed0 11000 --eq_sweeps 900 --do_phm 1 --omega_max 1.2 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL12_N1024_T020_phm
--model IPL12 --N 1024 --Tp 0.14 --nconf 30 --seed0 12000 --eq_sweeps 1000 --do_phm 1 --omega_max 1.3 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL12_N1024_T014_phm
--model IPL12 --N 1024 --Tp 0.101 --nconf 30 --seed0 13000 --eq_sweeps 1200 --do_phm 1 --omega_max 1.4 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL12_N1024_T101_phm
--model IPL12 --N 1024 --Tp 0.07 --nconf 30 --seed0 14000 --eq_sweeps 1400 --do_phm 1 --omega_max 1.5 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL12_N1024_T070_phm
--model IPL12 --N 1024 --Tp 0.05 --nconf 30 --seed0 15000 --eq_sweeps 1600 --do_phm 1 --omega_max 1.6 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL12_N1024_T050_phm
--model IPL12 --N 1024 --Tp 0.03 --nconf 30 --seed0 16000 --eq_sweeps 2000 --do_phm 1 --omega_max 1.8 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL12_N1024_T030_phm
--model IPL8 --N 1024 --Tp 0.20 --nconf 30 --seed0 30000 --eq_sweeps 800 --do_phm 1 --omega_max 1.1 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL8_N1024_T020_phm
--model IPL8 --N 1024 --Tp 0.12 --nconf 30 --seed0 31000 --eq_sweeps 1000 --do_phm 1 --omega_max 1.2 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL8_N1024_T012_phm
--model IPL8 --N 1024 --Tp 0.06 --nconf 30 --seed0 32000 --eq_sweeps 1400 --do_phm 1 --omega_max 1.3 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL8_N1024_T006_phm
--model IPL6 --N 1024 --Tp 0.15 --nconf 30 --seed0 50000 --eq_sweeps 800 --do_phm 1 --omega_max 1.0 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL6_N1024_T015_phm
--model IPL6 --N 1024 --Tp 0.08 --nconf 30 --seed0 51000 --eq_sweeps 1000 --do_phm 1 --omega_max 1.1 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL6_N1024_T008_phm
--model IPL6 --N 1024 --Tp 0.04 --nconf 30 --seed0 52000 --eq_sweeps 1400 --do_phm 1 --omega_max 1.2 --do_lanczos 0 --do_pw 0 --out work/data/b1_IPL6_N1024_T004_phm
--model KALJ --N 1024 --Tp 1.00 --nconf 10 --seed0 80000 --eq_sweeps 500 --do_phm 1 --omega_max 2.0 --do_lanczos 0 --do_pw 0 --ftol 1e-10 --out work/data/b1_KALJ_N1024_T100_phm
--model KALJ --N 1024 --Tp 0.65 --nconf 10 --seed0 81000 --eq_sweeps 600 --do_phm 1 --omega_max 2.0 --do_lanczos 0 --do_pw 0 --ftol 1e-10 --out work/data/b1_KALJ_N1024_T065_phm
--model KALJ --N 1024 --Tp 0.45 --nconf 10 --seed0 82000 --eq_sweeps 800 --do_phm 1 --omega_max 2.0 --do_lanczos 0 --do_pw 0 --ftol 1e-10 --out work/data/b1_KALJ_N1024_T045_phm
EOJ
cat "$JOBS" | grep -v KALJ > "$JOBS.ipl"
cat "$JOBS" | grep KALJ > "$JOBS.kalj"
cat "$JOBS.ipl" "$JOBS.kalj" | xargs -P 3 -I {} bash -c "$BIN {}"
echo "BATCH 1 ALL DONE $(date)"
