#!/usr/bin/env bash
# Reproduce all PC-004468 numerical results on 1 CPU core (< 3 GB RAM).
# Usage:
#   bash submission/PC-004468/reproduce.sh           # full suite (~35 min)
#   bash submission/PC-004468/reproduce.sh --quick   # fast smoke test (~30 s)
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
OUT="${OUT_DIR:-$REPO_ROOT/.tmp/PC-004468/repro}"
mkdir -p "$OUT/suite"

gcc -O3 -mavx2 -mfma -Wall -Wextra "$SCRIPT_DIR/dmft_cm.c" -o "$OUT/dmft_cm" -llapack -lblas -lm
gcc -O3 -mavx2 -mfma -Wall -Wextra "$SCRIPT_DIR/rlg_sim.c" -o "$OUT/rlg_sim" -lm

echo "=== 1. Standalone exact unit checks ==="
python3 "$SCRIPT_DIR/verify_unit.py"

if [[ "${1:-}" == "--quick" ]]; then
  echo "=== Quick smoke test (phi_MB=2.0 & 6.0, T=10, dt=0.2, naive vs CM) ==="
  "$OUT/dmft_cm" mode=naive factor=raw_eigh chi_cv=0 phi=2.0 tmax=10.0 dt=0.2 nmc=64 hmin=-8 hmax=3.0 nh=220 max_iter=20 tol=1e-4 verbose=0 out="$OUT/suite/naive_p1_h30"
  "$OUT/dmft_cm" mode=cm factor=corr_eigh chi_cv=1 phi=2.0 tmax=10.0 dt=0.2 nmc=4096 max_iter=25 aa=5 tol=1e-4 verbose=0 out="$OUT/suite/cm_p1_t10"
  "$OUT/dmft_cm" mode=cm factor=corr_eigh chi_cv=1 phi=6.0 tmax=10.0 dt=0.2 nmc=4096 max_iter=25 aa=5 tol=1e-4 verbose=0 out="$OUT/suite/cm_p3_t10"
  python3 "$SCRIPT_DIR/verify_unit.py" --lastrow "$OUT/suite/cm_p1_t10_lastrow.dat" --one-time "$OUT/suite/cm_p1_t10_1t.dat"
  exit 0
fi

echo "=== 2. Naive vs CM (T=10, dt=0.2) ==="
for p_mb in 2.0 6.0; do
  tag=$([[ "$p_mb" == "2.0" ]] && echo "p1" || echo "p3")
  "$OUT/dmft_cm" mode=naive factor=raw_eigh chi_cv=0 phi=$p_mb tmax=10.0 dt=0.2 nmc=64 hmin=-8 hmax=1.6 nh=192 max_iter=20 tol=1e-4 verbose=0 out="$OUT/suite/naive_${tag}_h16"
  "$OUT/dmft_cm" mode=naive factor=raw_eigh chi_cv=0 phi=$p_mb tmax=10.0 dt=0.2 nmc=64 hmin=-8 hmax=3.0 nh=220 max_iter=20 tol=1e-4 verbose=0 out="$OUT/suite/naive_${tag}_h30"
  "$OUT/dmft_cm" mode=naive factor=raw_eigh chi_cv=0 phi=$p_mb tmax=10.0 dt=0.2 nmc=64 hmin=-8 hmax=5.0 nh=260 max_iter=20 tol=1e-4 verbose=0 out="$OUT/suite/naive_${tag}_h50"
  "$OUT/dmft_cm" mode=cm factor=corr_eigh chi_cv=1 phi=$p_mb tmax=10.0 dt=0.2 nmc=16384 max_iter=30 aa=5 tol=1e-5 verbose=0 out="$OUT/suite/cm_${tag}_t10"
done

echo "=== 3. Uniform dt convergence at T=20 ==="
for dt in 0.4 0.2 0.1 0.05; do
  "$OUT/dmft_cm" phi=2.0 tmax=20.0 grid=uniform dt=$dt nmc=16384 block_dmax=0.10 f_adapt=0 chi_cv=1 max_iter=25 aa=5 tol=2e-4 verbose=0 out="$OUT/suite/dt_p1_${dt}"
  "$OUT/dmft_cm" phi=6.0 tmax=20.0 grid=uniform dt=$dt nmc=16384 block_dmax=0.10 f_adapt=0 chi_cv=1 max_iter=25 aa=5 tol=2e-4 verbose=0 out="$OUT/suite/dt_p3_${dt}"
done

echo "=== 4. T=50 ablations, nmc convergence, and 4-seed error bars ==="
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 chi_cv=1 max_iter=30 aa=5 tol=3e-4 verbose=0 out="$OUT/v2_p6_fa1"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=0 chi_cv=1 max_iter=30 aa=5 tol=3e-4 verbose=0 out="$OUT/v2_p6_fa0"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.0 f_adapt=0 chi_cv=1 max_iter=30 aa=5 tol=3e-4 verbose=0 out="$OUT/cv_p6_16k_row"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=0 chi_cv=0 max_iter=30 aa=5 tol=3e-4 verbose=0 out="$OUT/chk_p6_t50_16k"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 factor=piv_chol f_adapt=1 chi_cv=1 max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/abl_pchol"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 corr_tol=1e-6 f_adapt=1 chi_cv=1 max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/abl_ctol6"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 corr_tol=1e-9 f_adapt=1 chi_cv=1 max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/abl_ctol9"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 corr_tol=1e-14 f_adapt=1 chi_cv=1 max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/abl_ctol14"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.05 f_adapt=1 chi_cv=1 max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/abl_blk05"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.20 f_adapt=1 chi_cv=1 max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/abl_blk20"
"$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 u_pad=1.0 f_adapt=1 chi_cv=1 max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/abl_upad1"
for nmc in 2048 4096 8192 16384 32768; do
  "$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=$nmc block_dmax=0.10 f_adapt=1 chi_cv=1 max_iter=25 aa=5 tol=2e-4 verbose=0 out="$OUT/suite/nmc_p3_${nmc}"
done
for sd in 42 99 137 271; do
  "$OUT/dmft_cm" phi=2.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 chi_cv=1 seed=$sd max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/seed_p1_t50_${sd}"
  "$OUT/dmft_cm" phi=6.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 chi_cv=1 seed=$sd max_iter=25 aa=5 tol=3e-4 verbose=0 out="$OUT/suite/seed_p3_t50_${sd}"
done

echo "=== 5. Long-time production runs across jamming (T=100, 200, 350) ==="
"$OUT/dmft_cm" phi=2.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=0 chi_cv=1 max_iter=30 aa=5 tol=3e-4 verbose=0 out="$OUT/cv_p2_16k"
"$OUT/dmft_cm" phi=2.0 tmax=100.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=20 aa=5 load="$OUT/cv_p2_16k_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/prod_p1_t100"
"$OUT/dmft_cm" phi=4.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 max_iter=25 aa=5 tol=5e-4 verbose=0 out="$OUT/p20_t50"
"$OUT/dmft_cm" phi=4.0 tmax=100.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=25 aa=5 load="$OUT/p20_t50_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/prod_p2_t100"
"$OUT/dmft_cm" phi=4.0 tmax=200.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=15 aa=5 load="$OUT/prod_p2_t100_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/prod_p2_t200"
"$OUT/dmft_cm" phi=5.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=25 aa=5 tol=5e-4 verbose=0 out="$OUT/p25_t50"
"$OUT/dmft_cm" phi=5.0 tmax=100.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=20 aa=5 load="$OUT/p25_t50_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/p25_t100"
"$OUT/dmft_cm" phi=5.0 tmax=200.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=18 aa=5 load="$OUT/p25_t100_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/p25_t200"
"$OUT/dmft_cm" phi=6.0 tmax=100.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=20 aa=5 load="$OUT/v2_p6_fa1_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/prod_p3_t100"
"$OUT/dmft_cm" phi=6.0 tmax=200.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=20 aa=5 load="$OUT/prod_p3_t100_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/prod_p3_t200_8k"
"$OUT/dmft_cm" phi=6.0 tmax=200.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=12 aa=5 load="$OUT/prod_p3_t200_8k_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/prod_p3_t200"
"$OUT/dmft_cm" phi=6.0 tmax=200.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=16384 block_dmax=0.10 f_adapt=1 skip_R=1 chi_cv=1 seed=99 max_iter=12 aa=5 load="$OUT/prod_p3_t200_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/suite/seed_p3_t200_99"
"$OUT/dmft_cm" phi=6.0 tmax=350.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=12 aa=5 load="$OUT/prod_p3_t200_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/prod_p3_t350"
"$OUT/dmft_cm" phi=8.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=25 aa=5 tol=5e-4 verbose=0 out="$OUT/p40_t50"
"$OUT/dmft_cm" phi=8.0 tmax=100.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=20 aa=5 load="$OUT/p40_t50_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/p40_t100"
"$OUT/dmft_cm" phi=8.0 tmax=200.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=18 aa=5 load="$OUT/p40_t100_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/p40_t200"
"$OUT/dmft_cm" phi=10.0 tmax=50.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=25 aa=5 tol=5e-4 verbose=0 out="$OUT/p50_t50"
"$OUT/dmft_cm" phi=10.0 tmax=100.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=0.5 nmc=8192 block_dmax=0.10 f_adapt=1 skip_R=1 max_iter=20 aa=5 load="$OUT/p50_t50_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/p50_t100"

echo "=== 6. dt_max convergence at T=50 (phi_RLG=5.0) and T=100 (phi_RLG=1.0, 3.0) ==="
"$OUT/dmft_cm" phi=10.0 tmax=50.0 grid=graded dt0=0.05 t_lin=2.0 alpha_grid=0.05 dt_max=0.25 nmc=8192 block_dmax=0.10 f_adapt=1 chi_cv=1 max_iter=20 aa=5 load="$OUT/p50_t50_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/suite/dt_p5_t50_025"
"$OUT/dmft_cm" phi=6.0 tmax=100.0 grid=graded dt0=0.1 t_lin=2.0 alpha_grid=0.05 dt_max=1.0 nmc=8192 block_dmax=0.10 f_adapt=1 chi_cv=1 max_iter=20 aa=5 load="$OUT/prod_p3_t100_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/suite/dt_p3_t100_100"
"$OUT/dmft_cm" phi=6.0 tmax=100.0 grid=graded dt0=0.05 t_lin=2.0 alpha_grid=0.05 dt_max=0.25 nmc=8192 block_dmax=0.10 f_adapt=1 chi_cv=1 max_iter=15 aa=5 load="$OUT/prod_p3_t100_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/suite/dt_p3_t100_025"
"$OUT/dmft_cm" phi=2.0 tmax=100.0 grid=graded dt0=0.05 t_lin=2.0 alpha_grid=0.05 dt_max=0.25 nmc=8192 block_dmax=0.10 f_adapt=1 chi_cv=1 max_iter=15 aa=5 load="$OUT/prod_p1_t100_ckpt.bin" tol=5e-4 verbose=0 out="$OUT/suite/dt_p1_t100_025"

echo "=== 7. Finite-d RLG comparison ==="
for d in 5 8 12 16 20; do
  "$OUT/rlg_sim" d=$d phi=1.0 A=7.0 tmax=50.0 dt=0.02 nsamp=120 out="$OUT/rlg_p1_d${d}.dat"
done
for d in 5 8 12 16; do
  "$OUT/rlg_sim" d=$d phi=3.0 A=8.0 tmax=50.0 dt=0.02 nsamp=80 out="$OUT/rlg_p3_d${d}.dat"
done

echo "=== 8. Summary tables & MP check ==="
python3 "$SCRIPT_DIR/verify_unit.py" --lastrow "$OUT/prod_p1_t100_lastrow.dat" --one-time "$OUT/prod_p1_t100_1t.dat"
python3 "$SCRIPT_DIR/analyze_suite.py" "$OUT"
