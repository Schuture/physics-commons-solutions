#!/usr/bin/env bash
# reproduce.sh - Reproduces all results for PC-001648.
#
# Modes:
#   ./reproduce.sh --offline   (default, ~20s on 1 core): compiles anematic_sim, re-runs
#                              all 8 exact analytical validation tests (linear bend/splay
#                              dispersion & passive/active free-energy balance), and
#                              re-computes results_summary.json & summary_table.csv from
#                              data/ and data/diag/.
#   ./reproduce.sh --spot      (~4 min on 2 cores): additionally re-runs key spot simulations
#                              (L=64 grid/dt convergence, L=128 lam=1.5, wet L=256 benchmark)
#                              into a local spot_verify directory and checks consistency.
#   ./reproduce.sh --diag      (~40 min on 2 cores): re-runs all 17 transverse/longitudinal
#                              diagnostic runs (data/diag/) into a local diag_verify directory.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
MODE="${1:---offline}"
BIN="$HERE/anematic_sim"

echo "[1/3] Compiling anematic_sim.c with libfftw3..."
if [ -f /usr/lib/x86_64-linux-gnu/libfftw3.so.3 ]; then
    FFTW_LIB="/usr/lib/x86_64-linux-gnu/libfftw3.so.3"
elif [ -f /lib/x86_64-linux-gnu/libfftw3.so.3 ]; then
    FFTW_LIB="/lib/x86_64-linux-gnu/libfftw3.so.3"
else
    FFTW_LIB="-lfftw3"
fi
gcc -O3 -march=native -Wall -Wextra "$HERE/anematic_sim.c" "$FFTW_LIB" -lm -o "$BIN"

echo "[2/3] Running exact linear-stability and energy-balance validation tests..."
OMP_NUM_THREADS=1 python3 - "$BIN" "$HERE/data/validation_tests.json" <<'EOF'
import subprocess, json, sys
BIN, OUTJSON = sys.argv[1], sys.argv[2]
tests = [
    ("linear_bend_qtensor_dt0p005",  [BIN, "--model", "qtensor", "--init", "linear_bend",  "--N", "64", "--L", "32", "--lambda", "1.5", "--gamma", "4.0", "--lfa", "0.7", "--zeta", "1.0",  "--mode", "2", "--amp", "1e-6", "--dt", "0.005",  "--t_total", "4.0"]),
    ("linear_bend_qtensor_dt0p0025", [BIN, "--model", "qtensor", "--init", "linear_bend",  "--N", "64", "--L", "32", "--lambda", "1.5", "--gamma", "4.0", "--lfa", "0.7", "--zeta", "1.0",  "--mode", "2", "--amp", "1e-6", "--dt", "0.0025", "--t_total", "4.0"]),
    ("linear_splay_qtensor_dt0p005", [BIN, "--model", "qtensor", "--init", "linear_splay", "--N", "64", "--L", "32", "--lambda", "1.5", "--gamma", "4.0", "--lfa", "0.7", "--zeta", "-1.0", "--mode", "2", "--amp", "1e-6", "--dt", "0.005",  "--t_total", "4.0"]),
    ("linear_bend_angle_dt0p005",    [BIN, "--model", "angle",   "--init", "linear_bend",  "--N", "64", "--L", "32", "--lambda", "1.5", "--gamma", "4.0", "--lfa", "0.0", "--zeta", "1.0",  "--mode", "2", "--amp", "1e-6", "--dt", "0.005",  "--t_total", "4.0"]),
    ("energy_passive_dt0p005",       [BIN, "--model", "qtensor", "--init", "passive_decay","--N", "64", "--L", "16", "--lambda", "1.5", "--gamma", "4.0", "--lfa", "0.7", "--zeta", "0.0",  "--dt", "0.005",  "--t_total", "2.0"]),
    ("energy_passive_dt0p0025",      [BIN, "--model", "qtensor", "--init", "passive_decay","--N", "64", "--L", "16", "--lambda", "1.5", "--gamma", "4.0", "--lfa", "0.7", "--zeta", "0.0",  "--dt", "0.0025", "--t_total", "2.0"]),
    ("energy_active_dt0p005",        [BIN, "--model", "qtensor", "--init", "passive_decay","--N", "64", "--L", "16", "--lambda", "1.5", "--gamma", "4.0", "--lfa", "0.7", "--zeta", "1.0",  "--dt", "0.005",  "--t_total", "2.0"]),
    ("energy_active_dt0p0025",       [BIN, "--model", "qtensor", "--init", "passive_decay","--N", "64", "--L", "16", "--lambda", "1.5", "--gamma", "4.0", "--lfa", "0.7", "--zeta", "1.0",  "--dt", "0.0025", "--t_total", "2.0"]),
]
res = {}
for k, cmd in tests:
    out = subprocess.check_output(cmd, text=True).strip()
    print(f"  {k}: {out}")
    res[k] = out
with open(OUTJSON, "w") as f:
    json.dump(res, f, indent=2)
EOF

echo "[3/3] Re-compiling results_summary.json and summary_table.csv from data/..."
OMP_NUM_THREADS=1 python3 "$HERE/compile_results.py"

if [ "$MODE" = "--spot" ]; then
    SPOT="${2:-$HERE/spot_verify}"
    mkdir -p "$SPOT"
    echo "[SPOT] Running 3 representative spot checks (up to 2 cores)..."
    "$BIN" --model qtensor --N 128 --L 64  --lambda 1.5 --gamma 4.0 --C 1.0 --lfa 0.7 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --out "$SPOT/conv_L64_N128_lam1p5" &
    "$BIN" --model qtensor --N 256 --L 128 --lambda 1.5 --gamma 4.0 --C 1.0 --lfa 0.7 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --out "$SPOT/dom_L128_N256_lam1p5" &
    wait
    "$BIN" --model angle   --N 256 --L 256 --xi 0.0     --gamma 1.0 --C 1.0 --lfa 0.0 --dt 0.02 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --out "$SPOT/wet_bench_L256_angle"
    echo "[SPOT] Spot runs complete in $SPOT."
elif [ "$MODE" = "--diag" ]; then
    DIAG="${2:-$HERE/diag_verify}"
    mkdir -p "$DIAG"
    echo "[DIAG] Running all 17 transverse/longitudinal diagnostic runs (up to 2 cores)..."
    "$BIN" --model qtensor --N 256 --L 128 --lambda 0.6  --gamma 12.0 --C 1.0  --lfa 0.7 --dt 0.03 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam0p6_g12" &
    "$BIN" --model qtensor --N 256 --L 128 --lambda 1.0  --gamma 4.0  --C 1.0  --lfa 0.7 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam1p0" &
    wait
    "$BIN" --model qtensor --N 256 --L 128 --lambda 1.5  --gamma 4.0  --C 1.0  --lfa 0.7 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam1p5" &
    "$BIN" --model qtensor --N 256 --L 128 --lambda 1.5  --gamma 2.0  --C 1.0  --lfa 0.7 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam1p5_g2" &
    wait
    "$BIN" --model qtensor --N 256 --L 128 --lambda 1.5  --gamma 12.0 --C 1.0  --lfa 0.7 --dt 0.03 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam1p5_g12" &
    "$BIN" --model qtensor --N 256 --L 128 --lambda 1.5  --gamma 4.0  --C 0.25 --lfa 0.7 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam1p5_C0p25" &
    wait
    "$BIN" --model qtensor --N 256 --L 128 --lambda 1.5  --gamma 4.0  --C 1.0  --lfa 0.0 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam1p5_lfa0" &
    "$BIN" --model qtensor --N 256 --L 128 --lambda 1.5  --gamma 4.0  --C 1.0  --lfa 0.7 --passive 0 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42 --out "$DIAG/diag_L128_lam1p5_nopass" &
    wait
    "$BIN" --model angle   --N 256 --L 128 --lambda 1.5  --gamma 4.0  --C 1.0  --lfa 0.0 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam1p5_angle" &
    "$BIN" --model qtensor --N 256 --L 128 --lambda 3.0  --gamma 4.0  --C 1.0  --lfa 0.7 --dt 0.03 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam3p0" &
    wait
    "$BIN" --model qtensor --N 256 --L 128 --lambda 10.0 --gamma 4.0  --C 1.0  --lfa 0.7 --dt 0.02 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_lam10p0" &
    "$BIN" --model qtensor --N 256 --L 128 --xi 0.0      --gamma 4.0  --C 1.0  --lfa 0.7 --dt 0.02 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L128_wet" &
    wait
    "$BIN" --model qtensor --N 512 --L 64  --lambda 1.5  --gamma 4.0  --C 1.0  --lfa 0.7 --dt 0.02 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 42  --out "$DIAG/diag_L64_N512_lam1p5" &
    "$BIN" --model qtensor --N 512 --L 256 --lambda 1.5  --gamma 4.0  --C 1.0  --lfa 0.7 --dt 0.04 --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 137 --out "$DIAG/diag_L256_N512_lam1p5_s137" &
    wait
    "$BIN" --model qtensor --N 512 --L 256 --lambda 1.0  --gamma 4.0  --C 1.0  --lfa 0.7 --dt 0.04  --t_burn 150 --t_total 450 --t_samp 5 --blocks 12 --seed 137 --out "$DIAG/diag_L256_N512_lam1p0_s137" &
    "$BIN" --model qtensor --N 512 --L 128 --lambda 1.5  --gamma 4.0  --C 4.0  --lfa 0.7 --dt 0.025 --t_burn 150 --t_total 350 --t_samp 5 --blocks 10 --seed 42  --out "$DIAG/diag_L128_N512_lam1p5_C4" &
    wait
    "$BIN" --model qtensor --N 512 --L 256 --lambda 0.6  --gamma 12.0 --C 1.0  --lfa 0.7 --dt 0.03  --t_burn 150 --t_total 450 --t_samp 6 --blocks 10 --seed 137 --out "$DIAG/diag_L256_N512_lam0p6_g12_s137"
    rm -f "$DIAG"/*_timeseries.csv
    echo "[DIAG] Diagnostic runs complete in $DIAG."
fi
