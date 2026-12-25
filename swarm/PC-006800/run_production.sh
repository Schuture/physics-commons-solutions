#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export TMPDIR=.tmp/PC-006800

mkdir -p .tmp/PC-006800 submission/PC-006800/data
gcc -O3 -Wall -Wextra submission/PC-006800/sphere_mc.c -lm -o .tmp/PC-006800/sphere_mc_v2
gcc -O3 -Wall -Wextra submission/PC-006800/torus_ewald_mc.c -lm -o .tmp/PC-006800/torus_ewald_mc_v2

MS=.tmp/PC-006800/sphere_mc_v2
MT=.tmp/PC-006800/torus_ewald_mc_v2
OUT=submission/PC-006800/data

# 1. Benchmarks & Controls
: > "$OUT/benchmarks.jsonl"
$MS sym 50 50 1e-4 400 8000 2 20 1001 0 0.316227766 -0.316227766 >> "$OUT/benchmarks.jsonl"
# Herland 2012 (arXiv:1111.0135) eta=2e-3 (na2=0.00254648) Q2^2=3 (screening) and Q2^2=6 (insulating)
for Np in 50 100 200; do
  nm=4000; st=2; th=400
  if [ "$Np" -eq 100 ]; then nm=2000; th=300; fi
  if [ "$Np" -eq 200 ]; then nm=1000; th=250; fi
  $MS sym $Np $Np 0.00254648 $th $nm $st 20 $((1100+Np)) 0 1.7320508 -1.7320508 >> "$OUT/benchmarks.jsonl"
  $MS sym $Np $Np 0.00254648 $th $nm $st 20 $((1200+Np)) 0 2.4494897 -2.4494897 >> "$OUT/benchmarks.jsonl"
done
# Ergodicity / initial-state / rebind-ON-vs-OFF checks at na2=1e-2 and 1e-4
for init in 0 1 2; do
  $MS 1 40 60 1e-2 400 3000 2 20 $((1300+init)) $init >> "$OUT/benchmarks.jsonl"
  $MS 2 60 30 1e-2 400 3000 2 20 $((1310+init)) $init >> "$OUT/benchmarks.jsonl"
done
$MS 1 40 60 1e-2 800 3000 2 20 1320 0 0 0 1.8 0 1 1 >> "$OUT/benchmarks.jsonl"
$MS 2 60 30 1e-2 800 3000 2 20 1321 0 0 0 1.6666667 0 1 1 >> "$OUT/benchmarks.jsonl"
$MS 1 40 60 1e-6 400 3000 2 20 1330 2 >> "$OUT/benchmarks.jsonl"
$MS 2 60 30 1e-6 400 3000 2 20 1331 2 >> "$OUT/benchmarks.jsonl"

# 2. Density Scan (16 densities from 1e-8 to 0.65)
: > "$OUT/density_scan.jsonl"
for na2 in 1e-8 1e-6 1e-5 1e-4 3e-4 1e-3 3e-3 1e-2 0.03 0.05 0.1 0.2 0.3 0.4 0.5 0.65; do
  $MS 1 40 60 $na2 400 3000 2 20 2001 0 >> "$OUT/density_scan.jsonl"
  $MS 2 60 30 $na2 400 3000 2 20 2002 0 >> "$OUT/density_scan.jsonl"
done

# 3. Finite-Size Scaling (with one size beyond: N=800 / N=720)
: > "$OUT/fss.jsonl"
for na2 in 1e-6 1e-4 1e-2 0.1 0.4; do
  for N in 50 100 200 400 800; do
    n1=$((N * 2 / 5)); n2=$((N * 3 / 5))
    th=400; nm=4000; st=2
    if [ "$N" -eq 200 ]; then th=300; nm=2500; fi
    if [ "$N" -eq 400 ]; then th=250; nm=1200; fi
    if [ "$N" -eq 800 ]; then th=200; nm=600; fi
    $MS 1 $n1 $n2 $na2 $th $nm $st 20 $((3000+N)) 0 >> "$OUT/fss.jsonl"
  done
  for N in 45 90 180 360 720; do
    n1=$((N * 2 / 3)); n2=$((N / 3))
    th=400; nm=4000; st=2
    if [ "$N" -eq 180 ]; then th=300; nm=2500; fi
    if [ "$N" -eq 360 ]; then th=250; nm=1200; fi
    if [ "$N" -eq 720 ]; then th=200; nm=600; fi
    $MS 2 $n1 $n2 $na2 $th $nm $st 20 $((4000+N)) 0 >> "$OUT/fss.jsonl"
  done
done

# 4. Effective Continuum Plasmas Comparison (na2 = 1e-8, 1e-6, 1e-4)
: > "$OUT/effective_compare.jsonl"
for na2 in 1e-8 1e-6 1e-4; do
  $MS asym 40 20 $na2 400 4000 2 20 5001 0 0.7745966692 -1.5491933385 >> "$OUT/effective_compare.jsonl"
  $MS sym  30 30 $na2 400 4000 2 20 5002 0 -1.2909944487 1.2909944487 >> "$OUT/effective_compare.jsonl"
done
for mult in 2 4; do
  $MS asym $((40*mult)) $((20*mult)) 1e-6 300 $((2500/mult+500)) 2 20 $((5100+mult)) 0 0.7745966692 -1.5491933385 >> "$OUT/effective_compare.jsonl"
  $MS sym  $((30*mult)) $((30*mult)) 1e-6 300 $((2500/mult+500)) 2 20 $((5200+mult)) 0 -1.2909944487 1.2909944487 >> "$OUT/effective_compare.jsonl"
done

# 5. Independent Torus Ewald Cross-Check
: > "$OUT/torus_ewald.jsonl"
$MT check 4 6 0.01 1 1 1 1 1 >> "$OUT/torus_ewald.jsonl"
$MT sym 50 50 0.00254648 300 1500 2 15 6001 1.7320508 -1.7320508 >> "$OUT/torus_ewald.jsonl"
$MT sym 50 50 0.00254648 300 1500 2 15 6002 2.4494897 -2.4494897 >> "$OUT/torus_ewald.jsonl"
$MT sym 100 100 0.00254648 200 600 2 12 6003 2.4494897 -2.4494897 >> "$OUT/torus_ewald.jsonl"
for na2 in 1e-6 1e-2 0.1; do
  $MT 1 40 60 $na2 300 1500 2 15 6101 >> "$OUT/torus_ewald.jsonl"
  $MT 1 80 120 $na2 200 600 2 12 6102 >> "$OUT/torus_ewald.jsonl"
  $MT 2 60 30 $na2 300 1500 2 15 6201 >> "$OUT/torus_ewald.jsonl"
  $MT 2 120 60 $na2 200 600 2 12 6202 >> "$OUT/torus_ewald.jsonl"
done
$MT asym 40 20 1e-6 300 1500 2 15 6301 0.7745966692 -1.5491933385 >> "$OUT/torus_ewald.jsonl"
$MT sym  30 30 1e-6 300 1500 2 15 6302 -1.2909944487 1.2909944487 >> "$OUT/torus_ewald.jsonl"
echo "ALL PRODUCTION RUNS COMPLETE"
