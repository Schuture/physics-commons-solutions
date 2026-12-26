#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
OUT="./.tmp/dynamo_repro_p3876"
mkdir -p "$OUT"
echo "[1/3] Compiling dynamo.c and running 5 analytical/conservation selftests..."
gcc -O3 -march=native -std=gnu11 -o "$OUT/dynamo" "$DIR/dynamo.c" -lopenblas -lm
"$OUT/dynamo" --selftest
echo "[2/3] Checking Earth rapid-freezing timescales & Stefan-number energetics..."
python3 "$DIR/earth_ic_physics.py"
echo "[3/3] Checking archived Case 0/1 & pulse-grid scaling summary..."
python3 -c "
import pandas as pd, numpy as np
c0 = pd.read_csv('$DIR/data/c0_L24.csv')
c1 = pd.read_csv('$DIR/data/c1_tw1_L24_fin.csv')
p  = pd.read_csv('$DIR/data/pulse_grid_summary.csv')
print(f'Case 0 final: Ek={c0.Ekin.iloc[-1]:.4f} (ref 58.35)')
print(f'Case 1 final: Ek={c1.Ekin.iloc[-1]:.4f} (ref 30.773), Em={c1.Emag.iloc[-1]:.2f} (ref 626.4)')
r2_I = np.corrcoef(np.log(p.I), p.fdip_min)[0,1]**2
r2_R = np.corrcoef(np.log(p.Rol_max), p.fdip_min)[0,1]**2
r2_M = np.corrcoef(np.log(p.M_min), p.fdip_min)[0,1]**2
print(f'R^2(log I, fdip_min)={r2_I:.4f} vs R^2(log Rol_max)={r2_R:.4f} vs R^2(log M_min)={r2_M:.4f}')
print(f'Pulse g10_pk range: [{p.g10_pk.min():.3f}, {p.g10_pk.max():.3f}] vs Em_pk: [{p.Em_pk.min():.2f}, {p.Em_pk.max():.2f}]')
"
echo "Done. Full 3D MHD rerun uses run_sweep.py with dynamo binary above (see solution.md)."
