#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
OUT="${TMPDIR:-./.tmp}/dynamo_repro_p3876"
mkdir -p "$OUT"
echo "[1/4] Compiling dynamo.c and running 5 analytical/conservation selftests..."
gcc -O3 -march=native -std=gnu11 -o "$OUT/dynamo" "$DIR/dynamo.c" -lopenblas -lm
"$OUT/dynamo" --selftest
echo "[2/4] Checking Earth rapid-freezing timescales & Stefan-number energetics..."
python3 "$DIR/earth_ic_physics.py"
echo "[3/4] Recomputing summary tables, regressions, grid convergence, and figures from data/..."
python3 "$DIR/analyze_p3876.py" "$DIR/data"
python3 "$DIR/make_p3876_figs.py" "$DIR/data" "$DIR/figures"
echo "[4/4] Checking Christensen et al. (2001) benchmarks and key L=24 vs L=31 diagnostics..."
python3 -c "
import json, os, pandas as pd
d = '$DIR/data'
c0 = pd.read_csv(os.path.join(d, 'c0_L24.csv'))
c1 = pd.read_csv(os.path.join(d, 'c1_tw1_L24_fin.csv'))
c1_31 = pd.read_csv(os.path.join(d, 'c1_tw1_L31_conv.csv'))
conv = pd.read_csv(os.path.join(d, 'grid_convergence_summary.csv'))
ptab = pd.read_csv(os.path.join(d, 'pulse_grid_summary.csv'))
st = json.load(open(os.path.join(d, 'fit_stats.json')))
print(f'Case 0 final: Ek={c0.Ekin.iloc[-1]:.4f} (ref 58.35)')
print(f'Case 1 L=24:  Ek={c1.Ekin.iloc[-1]:.4f}, Em={c1.Emag.iloc[-1]:.2f} | L=31: Ek={c1_31.Ekin.iloc[-1]:.4f}, Em={c1_31.Emag.iloc[-1]:.2f} (ref 30.773, 626.4)')
print(f'Pulse fit (N={st[\"n_pulses\"]}): fdip_min ~ {st[\"c0\"]:.3f} * I^({st[\"exponent_I\"]:.4f}), log-lin R^2={st[\"r2_logI_lin\"]:.4f}, Ic={st[\"Ic_fit\"]:.2f} (boot 95% CI {st[\"Ic_boot_ci95\"]})')
print(f'g10_pk range: {st[\"g10_pk_range\"]}, Em_pk range: {st[\"Em_pk_range\"]}')
print(f'Deepest L=24 sag: {st[\"g10_sag_min\"]:.4f} ({st[\"g10_sag_min_run\"]} at t={st[\"g10_sag_min_t\"]:.4f}) | interior sag minima: {st[\"n_sag_interior\"]}/{st[\"n_pulses\"]} (still declining: {st[\"non_interior_runs\"]}) | L=31 I=12 interior={st[\"l31_I12_sag_interior\"]}')
print(conv[['case','grid','Ek_amp','Em_pk','g10_pk','g10_at_060','g10_sag','t_sag','g10_end','sag_interior','fdip_min']].to_string(index=False))
"
echo "Done. Exact per-run simulation commands are in data/run_commands.json and run_all_commands.sh."
