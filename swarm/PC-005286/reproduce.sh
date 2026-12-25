#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

MODE="${1:-fast}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

echo "[1/3] Compiling C++17 codes with -O3..."
g++ -O3 -std=c++17 -Wall voronoi.cpp -o voronoi
g++ -O3 -std=c++17 -Wall voronoi_ext.cpp -o voronoi_ext
g++ -O3 -std=c++17 -Wall fiber2d.cpp -o fiber2d

echo "[2/3] Running exact analytical/FD/Delaunay/thermodynamic self-test..."
./voronoi selftest

if [[ "$MODE" == "--all" ]]; then
  echo "[2b] Full regeneration requested (this takes ~110 min single-threaded)..."
  mkdir -p data_regen
  ./voronoi --N 64 --p0 3.84 --nseeds 30 --seed0 1 --dg 5e-3 --gmax 0.7 --ftol 1e-12 --bisect 20 --dgpost 5e-3 --maxiter 60000 --out data_regen/vor_p384_N64.csv
  ./voronoi --N 144 --p0 3.84 --nseeds 24 --seed0 1 --dg 5e-3 --gmax 0.6 --ftol 1e-12 --bisect 20 --dgpost 5e-3 --maxiter 60000 --out data_regen/vor_p384_N144.csv
  ./voronoi --N 256 --p0 3.84 --nseeds 20 --seed0 1 --dg 5e-3 --gmax 0.6 --ftol 1e-12 --bisect 20 --dgpost 5e-3 --maxiter 60000 --out data_regen/vor_p384_N256.csv
  ./voronoi --N 400 --p0 3.84 --nseeds 18 --seed0 1 --dg 5e-3 --gmax 0.6 --ftol 1e-12 --bisect 20 --dgpost 5e-3 --maxiter 60000 --out data_regen/vor_p384_N400.csv
  ./voronoi --N 625 --p0 3.84 --nseeds 14 --seed0 1 --dg 5e-3 --gmax 0.6 --ftol 1e-12 --bisect 20 --dgpost 5e-3 --maxiter 60000 --out data_regen/vor_p384_N625.csv
  ./voronoi --N 1024 --p0 3.84 --nseeds 10 --seed0 1 --dg 5e-3 --gmax 0.55 --ftol 1e-12 --bisect 18 --dgpost 5e-3 --maxiter 60000 --out data_regen/vor_p384_N1024.csv
  ./voronoi --N 1600 --p0 3.84 --nseeds 5 --seed0 1 --dg 5e-3 --gmax 0.50 --ftol 1e-12 --bisect 18 --dgpost 5e-3 --maxiter 60000 --out data_regen/vor_p384_N1600.csv
  ./voronoi --N 144 --p0 3.82 --nseeds 8 --seed0 1 --dg 3e-3 --gmax 0.5 --ftol 1e-12 --bisect 16 --dgpost 3e-3 --maxiter 30000 --out data_regen/vor_p382_N144.csv
  ./voronoi --N 400 --p0 3.82 --nseeds 5 --seed0 1 --dg 3e-3 --gmax 0.45 --ftol 1e-12 --bisect 16 --dgpost 3e-3 --maxiter 30000 --out data_regen/vor_p382_N400.csv
  ./voronoi --N 144 --p0 3.90 --nseeds 6 --seed0 1 --dg 5e-3 --gmax 0.85 --ftol 1e-12 --bisect 16 --dgpost 5e-3 --maxiter 30000 --out data_regen/vor_p390_N144.csv
  ./voronoi --N 400 --p0 3.90 --nseeds 4 --seed0 1 --dg 5e-3 --gmax 0.80 --ftol 1e-12 --bisect 16 --dgpost 5e-3 --maxiter 30000 --out data_regen/vor_p390_N400.csv
  ./voronoi --N 144 --p0 3.84 --init hyper --nseeds 8 --seed0 1 --dg 5e-3 --gmax 0.6 --ftol 1e-12 --bisect 16 --dgpost 5e-3 --maxiter 30000 --out data_regen/vor_p384_hyper_N144.csv
  ./voronoi --N 400 --p0 3.84 --init hyper --nseeds 4 --seed0 1 --dg 5e-3 --gmax 0.6 --ftol 1e-12 --bisect 16 --dgpost 5e-3 --maxiter 30000 --out data_regen/vor_p384_hyper_N400.csv
  ./voronoi --N 400 --p0 3.84 --nseeds 3 --seed0 1 --dg 1e-3 --gmax 0.5 --ftol 1e-13 --bisect 20 --probe 2e-6 --dgpost 2e-3 --maxiter 40000 --out data_regen/vor_conv_N400.csv
  ./voronoi_ext --mode sk --N 400 --p0 3.84 --nseeds 8 --seed0 1 --dg 5e-3 --ftol 1e-12 --bisect 18 --out data_regen/ext_sk_N400.csv
  ./voronoi_ext --mode sk --N 1024 --p0 3.84 --nseeds 3 --seed0 1 --dg 5e-3 --ftol 1e-12 --bisect 18 --out data_regen/ext_sk_N1024.csv
  ./voronoi_ext --mode hyst --N 400 --p0 3.84 --nseeds 4 --seed0 1 --dg 5e-3 --ftol 1e-12 --bisect 18 --out data_regen/ext_hyst_N400.csv
  ./voronoi_ext --mode twostep --N 144 --p0 3.84 --nseeds 4 --seed0 1 --dg 5e-3 --ftol 1e-12 --bisect 16 --out data_regen/ext_twostep_N144.csv
  ./fiber2d --W 14 --z 3.3 --nseeds 12 --seed0 1 --dg 5e-3 --ftol 1e-12 --out data_regen/fib_z33_W14.csv
  ./fiber2d --W 20 --z 3.3 --nseeds 10 --seed0 1 --dg 5e-3 --ftol 1e-12 --out data_regen/fib_z33_W20.csv
  ./fiber2d --W 28 --z 3.3 --nseeds 2 --seed0 1 --dg 5e-3 --ftol 1e-12 --out data_regen/fib_z33_W28.csv
  DATA_DIR=data_regen
else
  DATA_DIR=data
fi

echo "[3/3] Reproducing summary.json, figures, and extended diagnostics from $DATA_DIR..."
python3 make_figures_and_summary.py "$DATA_DIR" results
python3 analyze_ext.py "$DATA_DIR/ext_sk_N400.csv" "$DATA_DIR/ext_sk_N1024.csv" "$DATA_DIR/ext_hyst_N400.csv" "$DATA_DIR/ext_twostep_N144.csv"
echo "Done."
