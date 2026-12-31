#!/usr/bin/env bash
# Exact command lines for generating base_E3_Ra150.bin and every CSV in data/.
# Run from inside this folder after compiling: gcc -O3 -march=native -std=gnu11 -o dynamo dynamo.c -lopenblas -lm
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p data tmp

merge_stages() {
  python3 -c 'import sys,pandas as pd; d1=pd.read_csv(sys.argv[1]); d2=pd.read_csv(sys.argv[2]); ts=float(d1.t.iloc[-1]); d2=d2.iloc[1:].copy(); d2["t"]+=ts; pd.concat([d1,d2],ignore_index=True).to_csv(sys.argv[3],index=False,float_format="%.8g")' "$1" "$2" "$3"
}

# --- base_E3_Ra150 ---
# Deterministic L=24 spinup generating data/base_E3_Ra150.bin and data/spinup_E3_Ra150.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init dipole --amp-B0 1.5 --amp-T0 0.05 --seed 42 --dt 6e-5 --tmax 1.5 --diag-every 100 --save-every 12500 --save-file data/base_E3_Ra150.bin --out-csv data/spinup_E3_Ra150.csv

# --- resample_base_L31 ---
# Exact Chebyshev barycentric + spectral resampling of data/base_E3_Ra150.bin to L=31, Nr=33
python3 resample_bin.py data/base_E3_Ra150.bin tmp/base_E3_Ra150_L31.bin 31 31 33

# --- ctrl_Ra150_A0 ---
# Matched unpulsed L=24 control from data/base_E3_Ra150.bin (extended through t=1.80)
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --dt 7e-5 --tmax 1.80 --diag-every 50 --out-csv data/ctrl_Ra150_A0.csv

# --- conv_L31_ctrl ---
# Matched unpulsed L=31 control from tmp/base_E3_Ra150_L31.bin
./dynamo --Lmax 31 --Mmax 31 --Nr 33 --Ntheta 48 --Nphi 128 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file tmp/base_E3_Ra150_L31.bin --dt 6e-5 --tmax 0.90 --diag-every 50 --out-csv data/conv_L31_ctrl.csv

# --- p_A3_tp0p5 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.041 --pulse-amp 45 --pulse-rwidth 0.15 --dt 7e-05 --tmax 0.14 --diag-every 50 --save-file tmp/_p_A3_tp0p5_stage1.bin --out-csv tmp/_p_A3_tp0p5_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.81 --diag-every 40 --init restart --init-file tmp/_p_A3_tp0p5_stage1.bin --out-csv tmp/_p_A3_tp0p5_s2.csv
merge_stages tmp/_p_A3_tp0p5_s1.csv tmp/_p_A3_tp0p5_s2.csv data/p_A3_tp0p5.csv

# --- p_A3_tp1p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.082 --pulse-amp 45 --pulse-rwidth 0.15 --dt 4.2e-05 --tmax 0.18 --diag-every 50 --save-file tmp/_p_A3_tp1p0_stage1.bin --out-csv tmp/_p_A3_tp1p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.77 --diag-every 40 --init restart --init-file tmp/_p_A3_tp1p0_stage1.bin --out-csv tmp/_p_A3_tp1p0_s2.csv
merge_stages tmp/_p_A3_tp1p0_s1.csv tmp/_p_A3_tp1p0_s2.csv data/p_A3_tp1p0.csv

# --- p_A6_tp0p5 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.041 --pulse-amp 90 --pulse-rwidth 0.15 --dt 4e-05 --tmax 0.15 --diag-every 100 --save-file tmp/_p_A6_tp0p5_stage1.bin --out-csv tmp/_p_A6_tp0p5_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.8 --diag-every 40 --init restart --init-file tmp/_p_A6_tp0p5_stage1.bin --out-csv tmp/_p_A6_tp0p5_s2.csv
merge_stages tmp/_p_A6_tp0p5_s1.csv tmp/_p_A6_tp0p5_s2.csv data/p_A6_tp0p5.csv

# --- p_A6_tp1p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.082 --pulse-amp 90 --pulse-rwidth 0.15 --dt 4e-05 --tmax 0.18 --diag-every 100 --save-file tmp/_p_A6_tp1p0_stage1.bin --out-csv tmp/_p_A6_tp1p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 1.02 --diag-every 50 --init restart --init-file tmp/_p_A6_tp1p0_stage1.bin --out-csv tmp/_p_A6_tp1p0_s2.csv
merge_stages tmp/_p_A6_tp1p0_s1.csv tmp/_p_A6_tp1p0_s2.csv data/p_A6_tp1p0.csv

# --- p_A6_tp2p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.164 --pulse-amp 90 --pulse-rwidth 0.15 --dt 4e-05 --tmax 0.26 --diag-every 100 --save-file tmp/_p_A6_tp2p0_stage1.bin --out-csv tmp/_p_A6_tp2p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.74 --diag-every 40 --init restart --init-file tmp/_p_A6_tp2p0_stage1.bin --out-csv tmp/_p_A6_tp2p0_s2.csv
merge_stages tmp/_p_A6_tp2p0_s1.csv tmp/_p_A6_tp2p0_s2.csv data/p_A6_tp2p0.csv

# --- p_A6_tp4p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.328 --pulse-amp 90 --pulse-rwidth 0.15 --dt 4e-05 --tmax 0.41 --diag-every 100 --save-file tmp/_p_A6_tp4p0_stage1.bin --out-csv tmp/_p_A6_tp4p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 0.0001 --tmax 0.74 --diag-every 40 --init restart --init-file tmp/_p_A6_tp4p0_stage1.bin --out-csv tmp/_p_A6_tp4p0_s2.csv
merge_stages tmp/_p_A6_tp4p0_s1.csv tmp/_p_A6_tp4p0_s2.csv data/p_A6_tp4p0.csv

# --- p_A12_tp0p5 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.041 --pulse-amp 180 --pulse-rwidth 0.15 --dt 3e-05 --tmax 0.15 --diag-every 100 --save-file tmp/_p_A12_tp0p5_stage1.bin --out-csv tmp/_p_A12_tp0p5_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.8 --diag-every 40 --init restart --init-file tmp/_p_A12_tp0p5_stage1.bin --out-csv tmp/_p_A12_tp0p5_s2.csv
merge_stages tmp/_p_A12_tp0p5_s1.csv tmp/_p_A12_tp0p5_s2.csv data/p_A12_tp0p5.csv

# --- p_A12_tp1p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.082 --pulse-amp 180 --pulse-rwidth 0.15 --dt 2.5e-05 --tmax 0.18 --diag-every 160 --save-file tmp/_p_A12_tp1p0_stage1.bin --out-csv tmp/_p_A12_tp1p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 1.02 --diag-every 50 --init restart --init-file tmp/_p_A12_tp1p0_stage1.bin --out-csv tmp/_p_A12_tp1p0_s2.csv
merge_stages tmp/_p_A12_tp1p0_s1.csv tmp/_p_A12_tp1p0_s2.csv data/p_A12_tp1p0.csv

# --- p_A12_tp2p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.164 --pulse-amp 180 --pulse-rwidth 0.15 --dt 3e-05 --tmax 0.27 --diag-every 100 --save-file tmp/_p_A12_tp2p0_stage1.bin --out-csv tmp/_p_A12_tp2p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 0.0001 --tmax 0.83 --diag-every 40 --init restart --init-file tmp/_p_A12_tp2p0_stage1.bin --out-csv tmp/_p_A12_tp2p0_s2.csv
merge_stages tmp/_p_A12_tp2p0_s1.csv tmp/_p_A12_tp2p0_s2.csv data/p_A12_tp2p0.csv

# --- p_A12_tp4p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.328 --pulse-amp 180 --pulse-rwidth 0.15 --dt 3e-05 --tmax 0.44 --diag-every 100 --save-file tmp/_p_A12_tp4p0_stage1.bin --out-csv tmp/_p_A12_tp4p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.91 --diag-every 40 --init restart --init-file tmp/_p_A12_tp4p0_stage1.bin --out-csv tmp/_p_A12_tp4p0_s2.csv
merge_stages tmp/_p_A12_tp4p0_s1.csv tmp/_p_A12_tp4p0_s2.csv data/p_A12_tp4p0.csv

# --- p_A12_tp8p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.656 --pulse-amp 180 --pulse-rwidth 0.15 --dt 3e-05 --tmax 0.74 --diag-every 150 --save-file tmp/_p_A12_tp8p0_stage1.bin --out-csv tmp/_p_A12_tp8p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 0.0001 --tmax 0.96 --diag-every 40 --init restart --init-file tmp/_p_A12_tp8p0_stage1.bin --out-csv tmp/_p_A12_tp8p0_s2.csv
merge_stages tmp/_p_A12_tp8p0_s1.csv tmp/_p_A12_tp8p0_s2.csv data/p_A12_tp8p0.csv

# --- p_A24_tp0p5 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.041 --pulse-amp 360 --pulse-rwidth 0.15 --dt 2e-05 --tmax 0.15 --diag-every 150 --save-file tmp/_p_A24_tp0p5_stage1.bin --out-csv tmp/_p_A24_tp0p5_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 4.9e-05 --tmax 0.85 --diag-every 40 --init restart --init-file tmp/_p_A24_tp0p5_stage1.bin --out-csv tmp/_p_A24_tp0p5_s2.csv
merge_stages tmp/_p_A24_tp0p5_s1.csv tmp/_p_A24_tp0p5_s2.csv data/p_A24_tp0p5.csv

# --- p_A24_tp1p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.082 --pulse-amp 360 --pulse-rwidth 0.15 --dt 2e-05 --tmax 0.19 --diag-every 150 --save-file tmp/_p_A24_tp1p0_stage1.bin --out-csv tmp/_p_A24_tp1p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.86 --diag-every 40 --init restart --init-file tmp/_p_A24_tp1p0_stage1.bin --out-csv tmp/_p_A24_tp1p0_s2.csv
merge_stages tmp/_p_A24_tp1p0_s1.csv tmp/_p_A24_tp1p0_s2.csv data/p_A24_tp1p0.csv

# --- p_A24_tp2p0 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.164 --pulse-amp 360 --pulse-rwidth 0.15 --dt 2e-05 --tmax 0.27 --diag-every 150 --save-file tmp/_p_A24_tp2p0_stage1.bin --out-csv tmp/_p_A24_tp2p0_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.88 --diag-every 40 --init restart --init-file tmp/_p_A24_tp2p0_stage1.bin --out-csv tmp/_p_A24_tp2p0_s2.csv
merge_stages tmp/_p_A24_tp2p0_s1.csv tmp/_p_A24_tp2p0_s2.csv data/p_A24_tp2p0.csv

# --- p_A48_tp0p5 ---
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file data/base_E3_Ra150.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.041 --pulse-amp 720 --pulse-rwidth 0.15 --dt 1.5e-05 --tmax 0.15 --diag-every 200 --save-file tmp/_p_A48_tp0p5_stage1.bin --out-csv tmp/_p_A48_tp0p5_s1.csv
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 7e-05 --tmax 0.85 --diag-every 40 --init restart --init-file tmp/_p_A48_tp0p5_stage1.bin --out-csv tmp/_p_A48_tp0p5_s2.csv
merge_stages tmp/_p_A48_tp0p5_s1.csv tmp/_p_A48_tp0p5_s2.csv data/p_A48_tp0p5.csv

# --- conv_L31_A6_tp1p0 ---
./dynamo --Lmax 31 --Mmax 31 --Nr 33 --Ntheta 48 --Nphi 128 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file tmp/base_E3_Ra150_L31.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.082 --pulse-amp 90 --pulse-rwidth 0.15 --dt 2.4e-05 --tmax 0.18 --diag-every 100 --save-file tmp/_conv_L31_A6_tp1p0_stage1.bin --out-csv tmp/_conv_L31_A6_tp1p0_s1.csv
./dynamo --Lmax 31 --Mmax 31 --Nr 33 --Ntheta 48 --Nphi 128 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 6e-05 --tmax 0.72 --diag-every 50 --init restart --init-file tmp/_conv_L31_A6_tp1p0_stage1.bin --out-csv tmp/_conv_L31_A6_tp1p0_s2.csv
merge_stages tmp/_conv_L31_A6_tp1p0_s1.csv tmp/_conv_L31_A6_tp1p0_s2.csv data/conv_L31_A6_tp1p0.csv

# --- conv_L31_A12_tp1p0 ---
./dynamo --Lmax 31 --Mmax 31 --Nr 33 --Ntheta 48 --Nphi 128 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --init restart --init-file tmp/base_E3_Ra150_L31.bin --pulse-mode vol --pulse-shape tophat --pulse-t0 0.05 --pulse-dur 0.082 --pulse-amp 180 --pulse-rwidth 0.15 --dt 2.5e-05 --tmax 0.18 --diag-every 160 --save-file tmp/_conv_L31_A12_tp1p0_stage1.bin --out-csv tmp/_conv_L31_A12_tp1p0_s1.csv
./dynamo --Lmax 31 --Mmax 31 --Nr 33 --Ntheta 48 --Nphi 128 --eta 0.35 --E 1e-3 --Ra 150 --Pr 1 --Pm 5 --dt 6e-05 --tmax 0.72 --diag-every 50 --init restart --init-file tmp/_conv_L31_A12_tp1p0_stage1.bin --out-csv tmp/_conv_L31_A12_tp1p0_s2.csv
merge_stages tmp/_conv_L31_A12_tp1p0_s1.csv tmp/_conv_L31_A12_tp1p0_s2.csv data/conv_L31_A12_tp1p0.csv

# --- c0_L24 ---
# Christensen et al. (2001) Case 0 hydrodynamic benchmark (m_sym=4, L=24)
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 100 --Pr 1 --Pm 5 --m-sym 4 --init bench0 --dt 1e-4 --tmax 1.6 --diag-every 200 --out-csv data/c0_L24.csv

# --- c1_tw1_L24_fin ---
# Christensen et al. (2001) Case 1 MHD benchmark (m_sym=4, L=24, continued to traveling wave)
./dynamo --Lmax 24 --Mmax 24 --Nr 25 --Ntheta 36 --Nphi 64 --eta 0.35 --E 1e-3 --Ra 100 --Pr 1 --Pm 5 --m-sym 4 --init bench1 --amp-B0 2.0 --dt 1e-4 --tmax 4.0 --diag-every 500 --save-file tmp/c1_tw1_L24.bin --out-csv data/c1_tw1_L24_fin.csv

# --- c1_tw1_L31_conv ---
# Christensen et al. (2001) Case 1 refinement check at L=31, Nr=33
python3 resample_bin.py tmp/c1_tw1_L24.bin tmp/c1_tw1_L31.bin 31 31 33
./dynamo --Lmax 31 --Mmax 31 --Nr 33 --Ntheta 48 --Nphi 128 --eta 0.35 --E 1e-3 --Ra 100 --Pr 1 --Pm 5 --m-sym 4 --init restart --init-file tmp/c1_tw1_L31.bin --dt 1e-4 --tmax 0.50 --diag-every 250 --out-csv data/c1_tw1_L31_conv.csv
