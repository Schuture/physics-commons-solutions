#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
WORK="${WORK:-${TMPDIR:-$DIR/.repro_tmp}/pc007193_repro}"
mkdir -p "$WORK"

echo "=== 1. Analytical, 1D planar GL, & Beltrami theory checks ==="
python3 "$DIR/analytic_checks.py" > "$WORK/analytic_checks.log"
python3 "$DIR/boojum_theory.py" > "$WORK/boojum_theory.log"
python3 "$DIR/planar_gl_sheet.py" --csv "$WORK/planar_gl_sheet.csv" > "$WORK/planar_gl_sheet.log"
cat "$WORK/analytic_checks.log"
tail -n 22 "$WORK/boojum_theory.log"
cat "$WORK/planar_gl_sheet.log"

echo "=== 2. Compile C++ GL solvers ==="
g++ -O3 -std=c++17 -o "$WORK/gl_cyl" "$DIR/gl_cyl.cpp"
g++ -O3 -std=c++17 -o "$WORK/gl_3d" "$DIR/gl_3d.cpp"
g++ -O3 -std=c++17 -o "$WORK/gl_3d_su3" "$DIR/gl_3d_su3.cpp"

echo "=== 3. Finite-difference gradient checks (gl_3d & gl_3d_su3) ==="
"$WORK/gl_3d" --Nx 9 --Ny 9 --Nz 9 --a 0.7 --grad_check 1
"$WORK/gl_3d_su3" --Nx 7 --Ny 7 --Nz 7 --a 0.8 --grad_check 1

if [[ "${FULL:-0}" == "1" ]]; then
  echo "=== 4. Full 2D cylindrical suites (gl_cyl) ==="
  : > "$WORK/cyl_R_bc2.jsonl"
  : > "$WORK/cyl_R_bc1.jsonl"
  for R in 8 12 16 24 32 48; do
    Nr=$((4 * R))
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 1.0 --gs 1.5 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_R_bc2.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 1.0 --gs 1.5 --bc_had 1 --kappa_H 0.001 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_R_bc1.jsonl"
  done
  : > "$WORK/cyl_suites.jsonl"
  for g in "48 49" "64 65" "96 97" "128 129"; do
    set -- $g
    "$WORK/gl_cyl" --Nr $1 --Nz $2 --R 16 --Lz 16 --w 1.0 --gs 1.5 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_suites.jsonl"
  done
  for w in 0.25 0.5 1.0 2.0 4.0; do
    "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w $w --gs 1.5 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_suites.jsonl"
    "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w $w --gs 1.5 --bc_had 1 --kappa_H 0.001 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_suites.jsonl"
  done
  for gs in 0.5 1.0 1.5 2.0 3.0 4.0; do
    "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 1.0 --gs $gs --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_suites.jsonl"
    "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 1.0 --gs $gs --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 1 --n3 1 --n0 3 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_suites.jsonl"
  done
  for kH in 0.0001 0.001 0.01 0.1 0.5 1.0 5.0 50.0; do
    "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 1.0 --gs 1.5 --bc_had 1 --kappa_H $kH --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_suites.jsonl"
  done
  for combo in "0.0 0.0 0.0" "0.302822 0.0 0.0" "0.6 0.0 0.0" "0.0 0.25 0.0" "0.302822 0.25 0.0" "0.302822 0.25 0.08"; do
    set -- $combo
    for vv in "1 0 0" "0 1 0" "0 0 1"; do
      set -- $combo $vv
      "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 1.0 --gs 1.5 --e $1 --eps_s $2 --eps_I $3 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 $4 --n2 $5 --n3 $6 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_suites.jsonl"
    done
  done
  for R in 12 16 24 32; do
    Nr=$((4 * R))
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 0.1 --gs 1.5 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_w01.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 129 --R $R --Lz 16 --w 0.1 --gs 1.5 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_w01_Nz129.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 129 --R $R --Lz 16 --w 0.1 --gs 1.5 --bc_had 1 --kappa_H 0.001 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_w01_Nz129.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 0.5 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 0 --n2 0 --n3 0 --n0 0 --np -1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_proton.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 0.5 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --np -2 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_proton.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 0.5 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --np 2 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_proton.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 0.5 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --np 0 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_proton.jsonl"
  done
  "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 0.25 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 0 --n2 0 --n3 0 --n0 0 --np -1 --max_iter 6000 --gtol 1e-7 --out "$WORK/proton_P1" >> "$WORK/cyl_extra.jsonl"
  "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 0.5 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 0 --n2 1 --n3 0 --n0 1 --np 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_extra.jsonl"
  "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 0.5 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 0 --n2 1 --n3 0 --n0 1 --np -1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_extra.jsonl"
  "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 0.5 --gs 2.0 --e 0.302822 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --np -2 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_extra.jsonl"
  "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 0.5 --gs 2.0 --e 0.302822 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --np 2 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_extra.jsonl"
  "$WORK/gl_cyl" --Nr 64 --Nz 65 --R 16 --Lz 16 --w 0.5 --gs 2.0 --e 0.302822 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 0 --n2 0 --n3 0 --n0 0 --np -1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_extra.jsonl"

  echo "=== 5. Full 3D Cartan & SU(3)_C suites ==="
  : > "$WORK/gl3d_suites.jsonl"
  for m in "23 23 19 0.9" "29 29 25 0.7" "37 37 31 0.55" "45 45 39 0.45"; do
    set -- $m
    "$WORK/gl_3d" --ic ref      --Nx $1 --Ny $2 --Nz $3 --a $4 --w 1.0 --gs 1.5 --bc_had 2 --Rv 3.0 --max_iter 1500 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
    if [[ "$1" == "29" ]]; then
      "$WORK/gl_3d" --ic straight --Nx $1 --Ny $2 --Nz $3 --a $4 --w 1.0 --gs 1.5 --bc_had 2 --Rv 3.0 --max_iter 1500 --gtol 1e-4 --out "$WORK/dbg_str" >> "$WORK/gl3d_suites.jsonl"
    else
      "$WORK/gl_3d" --ic straight --Nx $1 --Ny $2 --Nz $3 --a $4 --w 1.0 --gs 1.5 --bc_had 2 --Rv 3.0 --max_iter 1500 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
    fi
    "$WORK/gl_3d" --ic boojum   --Nx $1 --Ny $2 --Nz $3 --a $4 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 3 --pin_r 0.0 --Rv 3.0 --max_iter 1500 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
  done
  "$WORK/gl_3d" --ic straight --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 1 --kappa_H 0.01 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 --out "$WORK/dbg_bcn" >> "$WORK/gl3d_suites.jsonl"
  for nxy in 23 29 35 41; do
    "$WORK/gl_3d" --ic ref      --Nx $nxy --Ny $nxy --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --Rv 3.0 --max_iter 1500 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
    "$WORK/gl_3d" --ic straight --Nx $nxy --Ny $nxy --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --Rv 3.0 --max_iter 1500 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
    "$WORK/gl_3d" --ic boojum   --Nx $nxy --Ny $nxy --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 3 --pin_r 0.0 --Rv 3.0 --max_iter 1500 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
  done
  for Rv in 2.0 3.0 4.0 5.0; do
    "$WORK/gl_3d" --ic straight --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --Rv $Rv --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
    "$WORK/gl_3d" --ic boojum   --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 3 --pin_r 0.0 --Rv $Rv --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
    "$WORK/gl_3d" --ic boojum   --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 3 --pin_r $Rv --Rv $Rv --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
    "$WORK/gl_3d" --ic abelian  --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 1 --Rv $Rv --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
  done
  "$WORK/gl_3d" --ic straight --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --compact 1 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --compact 1 --pin_waist 3 --pin_r 0.0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_suites.jsonl"
  : > "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 --out "$WORK/rel_boojum_29" >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --compact 1 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 1 --kappa_H 0.01 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 0 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic straight --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --eps_s 0.25 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --eps_s 0.25 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 2500 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.0 --max_iter 2500 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 4.0 --max_iter 2500 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 5.0 --max_iter 2500 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 0.35 --gs 0.4 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 2500 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --L_bend 2.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic abelian  --Nx 35 --Ny 35 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 2500 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 23 --Ny 23 --Nz 19 --a 0.9 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 1500 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 37 --Ny 37 --Nz 31 --a 0.55 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  : > "$WORK/gl3d_unzip_traj.jsonl"
  for it in 0 5 15 30 60 120 250 500 1400; do
    "$WORK/gl_3d" --ic boojum --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter $it --gtol 1e-4 >> "$WORK/gl3d_unzip_traj.jsonl"
  done
  for pr in 0.0 1.5 3.0 4.5; do
    "$WORK/gl_3d" --ic boojum --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 1 --kappa_H 0.01 --pin_waist 3 --pin_r $pr --Rv 3.0 --max_iter 4000 --gtol 1e-4 >> "$WORK/gl3d_bc1.jsonl"
  done
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 3 --pin_r 0.0 --Rv 3.0 --max_iter 1500 --gtol 1e-4 --out "$WORK/pin3_r0" >> "$WORK/gl3d_suites.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 0.35 --gs 1.5 --bc_had 2 --pin_waist 3 --pin_r 3.0 --Rv 3.0 --max_iter 1500 --gtol 1e-4 --out "$WORK/pin3_r3" >> "$WORK/gl3d_suites.jsonl"
  "$WORK/gl_3d" --ic straight --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 4000 --gtol 1e-5 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum   --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 4000 --gtol 1e-5 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic straight  --Nx 21 --Ny 21 --Nz 17 --a 0.8 --w 1.0 --gs 1.5 --bc_had 2 --compact 1 --pin_waist 0 --Rv 2.5 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum    --Nx 21 --Ny 21 --Nz 17 --a 0.8 --w 1.0 --gs 1.5 --bc_had 2 --compact 1 --pin_waist 0 --Rv 2.5 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic single_c1 --Nx 29 --Ny 29 --Nz 25 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 1500 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic straight  --Nx 29 --Ny 29 --Nz 13 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d" --ic boojum    --Nx 29 --Ny 29 --Nz 13 --a 0.7 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --L_bend 3.0 --max_iter 2000 --gtol 1e-4 >> "$WORK/gl3d_released.jsonl"
  "$WORK/gl_3d_su3" --ic straight --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 800 --out "$WORK/su3_str_21" >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic boojum   --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 2 --pin_waist 1 --Rv 2.5 --noise 0.05 --max_iter 800 >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic boojum   --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 800 --out "$WORK/su3_rel_21" >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic straight --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.0  --max_iter 800 >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic straight --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 0.6 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 1000 >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic boojum   --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 0.6 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 1000 >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic straight --Nx 25 --Ny 25 --Nz 21 --a 0.7 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 1000 --out "$WORK/su3_str_25" >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic boojum   --Nx 25 --Ny 25 --Nz 21 --a 0.7 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 1000 --out "$WORK/su3_rel_25" >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic boojum   --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.15 --max_iter 1000 >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic boojum   --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --L_bend 2.0 --noise 0.05 --max_iter 1000 >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic straight --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 1 --kappa_H 0.01 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 1000 >> "$WORK/su3_check.jsonl"
  "$WORK/gl_3d_su3" --ic boojum   --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 1 --kappa_H 0.01 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 1000 >> "$WORK/su3_check.jsonl"
  for R in 12 16 24 32; do
    Nr=$((4 * R))
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 1.0 --gs 3.0 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_kappa_gl.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 1.0 --gs 3.0 --bc_had 1 --kappa_H 0.001 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_kappa_gl.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 0.5 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --np -2 --max_iter 20000 --gtol 1e-6 >> "$WORK/cyl_proton_20k.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 65 --R $R --Lz 16 --w 0.5 --gs 1.5 --e 0.6 --use_p 1 --mp2_H -1.0 --mp2_Q 2.0 --bc_had 2 --bc_cfl 2 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --np 2 --max_iter 20000 --gtol 1e-6 >> "$WORK/cyl_proton_20k.jsonl"
  done
  for R in 16 24 32 48; do
    Nr=$((2 * R))
    "$WORK/gl_cyl" --Nr $Nr --Nz 97 --R $R --Lz 24 --w 1.0 --gs 0.5 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_kappa_gl.jsonl"
    "$WORK/gl_cyl" --Nr $Nr --Nz 97 --R $R --Lz 24 --w 1.0 --gs 0.5 --bc_had 1 --kappa_H 0.001 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7 >> "$WORK/cyl_kappa_gl.jsonl"
  done
else
  echo "=== 4. Fast smoke spot-checks (pass FULL=1 for full suite) ==="
  "$WORK/gl_cyl" --Nr 48 --Nz 49 --R 16 --Lz 16 --w 1.0 --gs 1.5 --bc_had 2 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7
  "$WORK/gl_cyl" --Nr 48 --Nz 49 --R 16 --Lz 16 --w 1.0 --gs 1.5 --bc_had 1 --kappa_H 0.001 --bc_cfl 0 --match_rhos 1 --n1 1 --n2 0 --n3 0 --n0 1 --max_iter 6000 --gtol 1e-7
  "$WORK/gl_3d" --ic straight --Nx 23 --Ny 23 --Nz 19 --a 0.9 --w 1.0 --gs 1.5 --bc_had 2 --Rv 3.0 --max_iter 1500 --gtol 1e-4
  "$WORK/gl_3d" --ic boojum   --Nx 23 --Ny 23 --Nz 19 --a 0.9 --w 1.0 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 3.0 --max_iter 1500 --gtol 1e-4
  "$WORK/gl_3d_su3" --ic straight --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.0 --max_iter 400
  "$WORK/gl_3d_su3" --ic boojum   --Nx 21 --Ny 21 --Nz 17 --a 0.8 --gs 1.5 --bc_had 2 --pin_waist 0 --Rv 2.5 --noise 0.05 --max_iter 500
fi
echo "DONE."
