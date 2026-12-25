#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
MODE="${1:---smoke}"
OUT_DIR="${2:-$SCRIPT_DIR/../../.tmp/PC-003556/repro}"
mkdir -p "$OUT_DIR"

gcc -O3 -Wall -Wextra "$SCRIPT_DIR/dmft_eq_solver.c" -lm -o "$OUT_DIR/dmft_eq_solver"

if [[ "$MODE" == "--smoke" ]]; then
  echo "=== [1/4] Exact dilute-limit C solver check (phi=0.01, T_g=inf) ==="
  "$OUT_DIR/dmft_eq_solver" 0.01 inf 0.05 4.0 16000 42 0.0 "$OUT_DIR/dilute_phi001_Tinf.csv" 2
  python3 - "$OUT_DIR/dilute_phi001_Tinf.csv" <<'EOF'
import csv, sys, numpy as np
rows = list(csv.DictReader(open(sys.argv[1])))
t = np.array([float(r["t"]) for r in rows])
e = np.array([float(r["e"]) for r in rows])
p = np.array([float(r["p"]) for r in rows])
mc0 = np.array([float(r["MC_t0"]) for r in rows])
print(f"  max|e - 0.005*e^(-2t)|  = {np.max(np.abs(e - 0.005*np.exp(-2*t))):.3e}")
print(f"  max|p - 0.005*e^(-t)|   = {np.max(np.abs(p - 0.005*np.exp(-t))):.3e}")
print(f"  max|MC0 - 0.01*e^(-t)|  = {np.max(np.abs(mc0 - 0.01*np.exp(-t))):.3e}")
EOF

  echo "=== [2/4] Short equilibrated-IC DMFT run (phi=25, T_g=0.50, t_max=4.0, dt=0.05) ==="
  "$OUT_DIR/dmft_eq_solver" 25.0 0.50 0.05 4.0 4000 42 0.0 "$OUT_DIR/smoke_phi25_Tg050.csv" 1

  echo "=== [3/4] Static RS state-following quick check ==="
  python3 - "$SCRIPT_DIR" <<'EOF'
import sys, numpy as np
sys.path.insert(0, sys.argv[1])
import static_state_following as ssf
phi_hs, D_hs = ssf.phi_d_and_Delta(0.0, n_gl=64)
r = ssf.solve_branches(25.0, 0.50, n_gl=64)[0]
lim = ssf.exact_large_phi_limits(n_gl=64)
print(f"  HS phi_d(0)={phi_hs:.10f}, Delta_d(0)={D_hs:.10f}")
print(f"  RS(25, 0.50): e={r['e_inf']:.6f} p={r['p_inf']:.6f} c={r['c_inf']:.5f} Dr={0.5*r['A']:.6f} chi={r['chi']:.5f} lR={r['lam_R']:.5f} lm={r['lam_minus']:.5f}")
print(f"  Exact phi->inf: T_X^hi/T_d={lim['T_X_hi_over_T_d_inf']:.8f}, gap={lim['gap_inf']:.8f}, tau_J={lim['tau_J']:.8f}")
EOF

  echo "=== [4/4] Re-summarize packaged DMFT data ==="
  python3 "$SCRIPT_DIR/summarize_dmft.py" "$SCRIPT_DIR/data/dmft" "$OUT_DIR/dmft_summary_check.json"
  echo "SMOKE_OK"
elif [[ "$MODE" == "--full" ]]; then
  echo "=== Full static state-following calculation ==="
  python3 "$SCRIPT_DIR/static_state_following.py" "$OUT_DIR"

  echo "=== Full DMFT suite ==="
  BIN="$OUT_DIR/dmft_eq_solver"
  "$BIN" 0.01 inf 0.05 5.0 16000 42 0.0 "$OUT_DIR/dilute_phi001_Tinf.csv" 2
  # Convergence at phi=25, T_g=0.50, t_max=12
  "$BIN" 25.0 0.50 0.10 12.0 4000 42 0.0 "$OUT_DIR/v2_dt010.csv" 1
  "$BIN" 25.0 0.50 0.05 12.0 4000 42 0.0 "$OUT_DIR/v2_dt005_s42.csv" 1
  "$BIN" 25.0 0.50 0.05 12.0 4000 43 0.0 "$OUT_DIR/v2_dt005_s43.csv" 1
  "$BIN" 25.0 0.50 0.05 12.0 16000 42 0.0 "$OUT_DIR/v2_dt005_mc16k.csv" 1
  "$BIN" 25.0 0.50 0.025 12.0 4000 42 0.0 "$OUT_DIR/v2_dt0025_phi25_Tg050.csv" 1
  # phi=25 upper sweep
  for Tg in 0.90 1.05 1.12 1.18 1.25 1.35 1.50; do
    "$BIN" 25.0 "$Tg" 0.05 12.0 4000 42 0.0 "$OUT_DIR/exp1_phi25_Tg${Tg}.csv" 1
  done
  # phi=50 upper sweeps & checks
  for Tg in 1.0 2.0 2.5 2.70 2.83 2.95 3.15; do
    "$BIN" 50.0 "$Tg" 0.03 7.5 4000 42 0.0 "$OUT_DIR/exp2_phi50_Tg${Tg}.csv" 1
  done
  for Tg in 2.50 2.70 2.83 2.95 3.15; do
    "$BIN" 50.0 "$Tg" 0.04 12.0 4000 42 0.0 "$OUT_DIR/exp6_phi50_Tg${Tg}_dt004_t12.csv" 1
  done
  "$BIN" 50.0 3.15 0.03 7.5 4000 42 2.0 "$OUT_DIR/check_hpad2_phi50_Tg315.csv" 1
  "$BIN" 50.0 2.00 0.04 6.0 4000 42 0.0 "$OUT_DIR/check_dt004_phi50_Tg200.csv" 1
  "$BIN" 50.0 2.00 0.02 6.0 4000 42 0.0 "$OUT_DIR/check_dt002_phi50_Tg200.csv" 1
  "$BIN" 50.0 2.00 0.04 6.0 16000 42 0.0 "$OUT_DIR/check_mc16k_phi50_Tg200.csv" 1
  "$BIN" 50.0 2.00 0.04 6.0 4000 42 0.0 "$OUT_DIR/check_nc2_phi50_Tg200.csv" 2
  # phi=25 lower re-entrant sweeps
  for Tg in 0.001 0.002 0.00268 0.0033 0.005 0.015 0.05; do
    "$BIN" 25.0 "$Tg" 0.08 20.0 4000 42 0.0 "$OUT_DIR/exp3_phi25_Tg${Tg}.csv" 1
  done
  for Tg in 0.002 0.00268 0.0033 0.005; do
    "$BIN" 25.0 "$Tg" 0.15 45.0 4000 42 0.0 "$OUT_DIR/exp5_phi25_Tg${Tg}_t45.csv" 1
  done
  # phi=15 sweep & phi=10 below phi_c
  for Tg in 0.005 0.015 0.15 0.50; do
    "$BIN" 15.0 "$Tg" 0.08 20.0 4000 42 0.0 "$OUT_DIR/exp6_phi15_Tg${Tg}.csv" 1
  done
  for Tg in 0.010 0.020 0.0282 0.040 0.080 0.150 0.250; do
    "$BIN" 10.0 "$Tg" 0.10 25.0 4000 42 0.0 "$OUT_DIR/exp4_phi10_Tg${Tg}.csv" 1
  done
  python3 "$SCRIPT_DIR/summarize_dmft.py" "$OUT_DIR" "$OUT_DIR/dmft_summary.json"
  echo "FULL_OK"
else
  echo "Usage: $0 [--smoke|--full] [out_dir]" >&2
  exit 1
fi
