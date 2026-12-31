#!/usr/bin/env bash
# Reproduce all compilation, simulations, and analytical/statistical checks for PC-001351.
# Runs on <= 2 CPU cores with single-threaded BLAS/OpenMP.
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$DIR"
mkdir -p data

echo "=== 1. Compile sim_janus.cpp ==="
g++ -O3 -march=native -std=c++17 -Wall -o sim_janus sim_janus.cpp -lm

echo "=== 2. Verify force kernels (cell-list vs exact 3x3 images vs 2D-FFT 3D-slab Ewald) ==="
./sim_janus --N 200 --phi 0.09 --kappa 0.35 --rc 24 --test_forces 1 --seed 7
./sim_janus --N 200 --phi 0.09 --kappa 0.35 --exact_images 1 --test_forces 1 --seed 7
./sim_janus --N 200 --phi 0.09 --kappa 0.35 --slab_H 400 --fft_M 128 --test_forces 1 --seed 7

if [ "${1:-analyze}" = "all" ]; then
  echo "=== 3. Run full Batch 1 (calibrated Ginot & Theurkauff curves) ==="
  rm -f data/batch1_main.jsonl
  cat << 'EOF' | xargs -P 2 -I{} bash -c "./sim_janus {} >> data/batch1_main.jsonl"
--N 1000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 35 --dt 8e-4 --seed 1 --out_prefix data/ginot_base_s1 --dump_clusters 1
--N 1000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 35 --dt 8e-4 --seed 2 --out_prefix data/ginot_base_s2
--N 1000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 35 --dt 8e-4 --seed 3 --out_prefix data/ginot_base_s3
--N 1000 --phi 0.09 --Pe 13.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --seed 1 --out_prefix data/ginot_v18
--N 1000 --phi 0.09 --Pe 25.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --seed 1 --out_prefix data/ginot_v35
--N 1000 --phi 0.09 --Pe 37.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 8e-4 --seed 1 --out_prefix data/ginot_v51
--N 1000 --phi 0.05 --Pe 0.0  --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 20 --t_run 25 --dt 1e-3 --seed 1
--N 1000 --phi 0.05 --Pe 7.3  --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 1000 --phi 0.05 --Pe 14.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 1000 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --seed 1 --out_prefix data/theurk_v30_s1
--N 1000 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 29.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 1000 --phi 0.05 --Pe 43.6 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 1000 --phi 0.05 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 800  --phi 0.01 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 800  --phi 0.03 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 800  --phi 0.09 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 800  --phi 0.15 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 800  --phi 0.25 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 800  --phi 0.35 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
EOF

  echo "=== 4. Run full Batch 2 (ablations & convergence) ==="
  rm -f data/batch2_ablations.jsonl data/batch2_convergence.jsonl
  cat << 'EOF' | xargs -P 2 -I{} bash -c "./sim_janus {} >> data/batch2_ablations.jsonl"
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --kappa 0.20 --rc 22 --t_eq 20 --t_run 25 --dt 8e-4 --seed 1 --out_prefix data/abl_mips_phi09
--N 600 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --kappa 0.20 --rc 22 --t_eq 20 --t_run 25 --dt 1e-3 --seed 1
--N 600 --phi 0.35 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1 --out_prefix data/lim_pure_mips
--N 600 --phi 0.05 --Pe 0.0  --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --eps_vdw_kT 4.0 --t_eq 20 --t_run 25 --dt 1e-3 --seed 1
--N 600 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --eps_vdw_kT 4.0 --t_eq 20 --t_run 25 --dt 1e-3 --seed 1
--N 600 --phi 0.05 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --eps_vdw_kT 4.0 --t_eq 20 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.05 --Pe 0.0  --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --eps_vdw_kT 2.0 --t_eq 20 --t_run 25 --dt 1e-3 --seed 1
--N 600 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --eps_vdw_kT 2.0 --t_eq 20 --t_run 25 --dt 1e-3 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.00 --slab_H 150 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1 --out_prefix data/abl_unscreened
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r 0.000 --kappa 0.20 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1 --out_prefix data/abl_notorque
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.030 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1 --out_prefix data/abl_ar030
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.150 --kappa 0.20 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1 --out_prefix data/abl_strongtorque_k20
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.150 --kappa 0.10 --rc 26 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1 --out_prefix data/abl_strongtorque_k10
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --beta_dep 0.25 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1 --out_prefix data/abl_fueldep25
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --beta_dep 0.50 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1 --out_prefix data/abl_fueldep50
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --Lambda_c 0.0 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1 --out_prefix data/abl_Lc0
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --Lambda_c -1.0 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1 --out_prefix data/abl_Lcm1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.12 --rc 26 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.35 --rc 20 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.60 --rc 18 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 0.0 --alpha_r 0.000 --hi_sq 1 --beta_sq 2.0 --rc 20 --t_eq 20 --t_run 20 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --hi_sq 1 --beta_sq -2.0 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --hi_sq 1 --beta_sq 2.0 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_osm 1.0 --alpha_r -0.025 --kappa 0.25 --rc 22 --t_eq 25 --t_run 20 --dt 8e-4 --seed 1
EOF

  cat << 'EOF' | xargs -P 2 -I{} bash -c "./sim_janus {} >> data/batch2_convergence.jsonl"
--N 400  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 30 --dt 8e-4 --seed 1
--N 400  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 30 --dt 8e-4 --seed 2
--N 400  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 30 --dt 8e-4 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 30 --dt 8e-4 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 30 --dt 8e-4 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 30 --t_run 30 --dt 8e-4 --seed 3
--N 2000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1 --out_prefix data/conv_N2000
--N 2000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 2000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 4000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 20 --t_run 20 --dt 1e-3 --seed 1 --out_prefix data/conv_N4000
--N 4000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 20 --t_run 20 --dt 1e-3 --seed 2
--N 4000 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 20 --t_run 20 --dt 1e-3 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1.6e-3 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1.6e-3 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1.6e-3 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 4e-4 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 4e-4 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 4e-4 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 2e-4 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 2e-4 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 2e-4 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 14 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 14 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 14 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 18 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 18 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 18 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 30 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 30 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 30 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --hard_core 0 --K_rep 2500 --t_eq 25 --t_run 25 --dt 2e-4 --seed 1
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --hard_core 0 --K_rep 2500 --t_eq 25 --t_run 25 --dt 2e-4 --seed 2
--N 600  --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --hard_core 0 --K_rep 2500 --t_eq 25 --t_run 25 --dt 2e-4 --seed 3
EOF

  echo "=== 5. Run full Batch 3 (alpha_t & h/a sensitivity, recalibration, and 3-seed phi=0.05 speed confirmation) ==="
  rm -f data/batch3_sensitivity.jsonl data/batch3_speed_seeds.jsonl
  cat << 'EOF' | xargs -P 2 -I{} bash -c "./sim_janus {} >> data/batch3_sensitivity.jsonl"
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.333 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.333 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.333 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.500 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.500 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.500 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.500 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.500 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.500 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.025 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.05 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.05 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.05 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.50 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.50 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 1.50 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 2.00 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 2.00 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.000 --alpha_r -0.025 --kappa 0.20 --h 2.00 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.025 --kappa 0.35 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.025 --kappa 0.35 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.025 --kappa 0.35 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.075 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.075 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.000 --alpha_r -0.075 --kappa 0.20 --h 1.15 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.005 --kappa 0.05 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.005 --kappa 0.05 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.005 --kappa 0.05 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.10 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.10 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.10 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.010 --kappa 0.075 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.010 --kappa 0.075 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.010 --kappa 0.075 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.006 --kappa 0.075 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.006 --kappa 0.075 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.006 --kappa 0.075 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.085 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.085 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.085 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.088 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 1
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.088 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 600 --phi 0.09 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 1.000 --alpha_r -0.012 --kappa 0.088 --h 1.15 --slab_H 400 --fft_M 64 --fft_stride 5 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
EOF

  cat << 'EOF' | xargs -P 2 -I{} bash -c "./sim_janus {} >> data/batch3_speed_seeds.jsonl"
--N 1000 --phi 0.05 --Pe 0.0  --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 20 --t_run 25 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 0.0  --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 20 --t_run 25 --dt 1e-3 --seed 3
--N 1000 --phi 0.05 --Pe 7.3  --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 7.3  --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 3
--N 1000 --phi 0.05 --Pe 14.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 14.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 3
--N 1000 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --seed 3
--N 1000 --phi 0.05 --Pe 29.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 29.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 3
--N 1000 --phi 0.05 --Pe 43.6 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 1000 --phi 0.05 --Pe 43.6 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 1000 --phi 0.05 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 2
--N 1000 --phi 0.05 --Pe 62.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 25 --dt 8e-4 --seed 3
--N 1000 --phi 0.05 --Pe 7.3  --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 1000 --phi 0.05 --Pe 7.3  --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 7.3  --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 3
--N 1000 --phi 0.05 --Pe 14.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 1000 --phi 0.05 --Pe 14.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 14.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 3
--N 1000 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 1000 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 3
--N 1000 --phi 0.05 --Pe 29.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 1
--N 1000 --phi 0.05 --Pe 29.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 2
--N 1000 --phi 0.05 --Pe 29.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 3.0 --alpha_r -0.025 --kappa 0.35 --rc 22 --t_eq 25 --t_run 25 --dt 1e-3 --seed 3
EOF

  rm -f data/batch3_persist.jsonl
  cat << 'EOF' | xargs -P 2 -I{} bash -c "./sim_janus {} >> data/batch3_persist.jsonl"
--N 1000 --phi 0.05 --Pe 0.0  --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 20 --t_run 30 --dt 1e-3 --sample_dt 0.15 --kin_lag 0.125 --seed 1 --out_prefix data/pers_v0
--N 1000 --phi 0.05 --Pe 7.3  --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --sample_dt 0.15 --kin_lag 0.125 --seed 1 --out_prefix data/pers_v1
--N 1000 --phi 0.05 --Pe 14.5 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --sample_dt 0.15 --kin_lag 0.125 --seed 1 --out_prefix data/pers_v2
--N 1000 --phi 0.05 --Pe 21.8 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --sample_dt 0.15 --kin_lag 0.125 --seed 1 --out_prefix data/pers_v3
--N 1000 --phi 0.05 --Pe 29.1 --d_eff 2.6 --cl_rc 3.1 --alpha_t 2.0 --alpha_r -0.025 --kappa 0.20 --rc 22 --t_eq 25 --t_run 30 --dt 1e-3 --sample_dt 0.15 --kin_lag 0.125 --seed 1 --out_prefix data/pers_v4
EOF
fi

echo "=== 6. Run analytical & statistical verification ==="
python3 analyze_results.py
