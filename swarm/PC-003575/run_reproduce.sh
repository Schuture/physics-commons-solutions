#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

MODE="${1:-full}"
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${OUT_DIR:-$DIR/repro_out}"
mkdir -p "$OUT"

echo "Compiling solvers into $OUT ..."
g++ -O3 -std=c++17 "$DIR/gd_prod.cpp" -o "$OUT/gd_prod"
g++ -O3 -std=c++17 "$DIR/bp_prod.cpp" -o "$OUT/bp_prod"
g++ -O3 -std=c++17 "$DIR/planted_aqs.cpp" -o "$OUT/planted_aqs"
g++ -O3 -std=c++17 "$DIR/exact_1site_sat.cpp" -o "$OUT/exact_1site_sat"
g++ -O3 -std=c++17 "$DIR/modelH_exact.cpp" -o "$OUT/modelH_exact"
g++ -O3 -std=c++17 "$DIR/diag_mechanisms.cpp" -o "$OUT/diag_mechanisms"
g++ -O3 -std=c++17 "$DIR/eq_pt_conv_and_slider.cpp" -o "$OUT/eq_pt_conv_and_slider"
g++ -O3 -std=c++17 "$DIR/gd_theta_scan.cpp" -o "$OUT/gd_theta_scan"

if [[ "$MODE" == "--smoke" ]]; then
  echo "=== Smoke reproduction (~15s) ==="
  "$OUT/gd_prod" fss 4 2.00 1 3 2000
  "$OUT/gd_prod" raw 2000 4 3.50 1 3 "$OUT/smoke_R_q4_c3.50"
  python3 "$DIR/analyze_raw.py" "$OUT"/smoke_R_q4_c3.50_*.txt
  python3 "$DIR/check_theory.py" "$OUT/smoke_R_q4_c3.50_F_chain.txt"
  "$OUT/bp_prod" 20 5 1000 40 70.0
  "$OUT/bp_prod" 20 5 1000 40 76.0
  "$OUT/exact_1site_sat" 100 3 2.70 1 3 400 2
  "$OUT/modelH_exact" 400 3 3.0 4.95 2 1000 2 "$OUT/smoke_H_q3_c4.95" 1
  python3 "$DIR/check_modelH_peak.py" "$OUT/smoke_H_q3_c4.95_G_actv.txt"
  "$OUT/planted_aqs" 500 20 62.0 1 "$OUT/smoke_P_q20_c62" 100
  echo "SMOKE_OK"
  exit 0
fi

echo "=== Full reproduction (~25 min, 1 CPU core) ==="
# 1. Rapid-quench GD FSS (Model R & H, N=2k, 8k, 32k, 64k) + PR(N) + raw MLE dumps
for c in 1.55 1.65 1.75 1.85 2.00 2.30 2.80 3.50; do
  "$OUT/gd_prod" fss 4 "$c" 1 20 2000 8000 32000 | tee -a "$OUT/gd_fss.log"
done
for c in 1.65 1.85 2.30 3.50; do
  "$OUT/gd_prod" fss 4 "$c" 0 15 2000 8000 32000 | tee -a "$OUT/gd_fss.log"
done
"$OUT/gd_prod" fss 4 1.55 1 10 64000 | tee -a "$OUT/gd_fss.log"
"$OUT/gd_prod" fss 4 1.60 1 10 32000 64000 | tee -a "$OUT/gd_fss.log"
for c in 1.65 1.75 2.00; do
  "$OUT/gd_prod" fss 4 "$c" 1 10 64000 | tee -a "$OUT/gd_fss.log"
done
python3 "$DIR/fit_gd_scaling.py" "$OUT/gd_fss.log"
"$OUT/gd_prod" pr 4 2.50 1 8 2000 8000 32000
"$OUT/gd_prod" pr 4 2.15 1 10 4000 16000 32000
for c in 2.00 2.40 2.80 3.50; do
  "$OUT/gd_prod" raw 16000 4 "$c" 1 15 "$OUT/raw_R_q4_c${c}"
done
for c in 12 16; do
  "$OUT/gd_prod" raw 4000 20 "$c" 1 10 "$OUT/raw_R_q20_c${c}"
done

# 2. Theta scaling & dense c->inf limit
"$OUT/gd_theta_scan"

# 3. Diagnostics: FIRE vs OD slider artifact, cosine vs arc-length, chain-length vs force, hcMC slider test & PT check
"$OUT/diag_mechanisms"
"$OUT/eq_pt_conv_and_slider"

# 4. 1RSB m=1 BP population dynamics
for c in 68 70 72 74 76 78 80 82 84; do "$OUT/bp_prod" 20 5 5000 120 "$c"; done
for c in 66 68 70 72 74 76 78 80; do "$OUT/bp_prod" 20 10 4000 120 "$c"; done
for c in 36 39 42 45 48; do "$OUT/bp_prod" 14 5 5000 120 "$c"; done
for c in 2.2 2.4 2.6 2.8 3.2; do "$OUT/bp_prod" 4 10 5000 120 "$c"; done

# 5. Quietly-planted RFOT state-following AQS compression
"$OUT/planted_aqs" 2000 20 62.0 10 "$OUT/raw_P_q20_c62_N2k" 200
"$OUT/planted_aqs" 4000 20 62.0 5 "$OUT/raw_P_q20_c62_N4k" 200
"$OUT/planted_aqs" 2000 20 66.0 5 "$OUT/raw_P_q20_c66_N2k" 200

# 6. Model H crystal branch & non-integer q=3.5
"$OUT/modelH_exact" 2000 3 3.0 4.95 10 4000 3 "$OUT/raw_H_q3_c4.95" 1
"$OUT/modelH_exact" 1000 4 4.0 9.50 10 4000 3 "$OUT/raw_H_q4_c9.50" 1
for c in 4.4 4.8 5.2; do "$OUT/modelH_exact" 1000 3 3.5 "$c" 10 4000 3; done

# 7. Exact 1-site SA ground states & Model R threshold brackets
for c in 2.4 2.7 3.0 3.3 3.6 4.0 4.5; do "$OUT/exact_1site_sat" 200 3 "$c" 1 15 2000 3; done
"$OUT/exact_1site_sat" 400 3 3.60 1 15 2000 3 "$OUT/raw_GS_R_q3_c3.60"
for c in 4.6 5.0 5.4 5.8 6.2 6.8 7.5; do "$OUT/exact_1site_sat" 200 4 "$c" 1 15 2000 3; done
"$OUT/exact_1site_sat" 400 4 6.50 1 15 2000 3 "$OUT/raw_GS_R_q4_c6.50"
for c in 60 62 64 66 68 72 75 85 95; do "$OUT/exact_1site_sat" 200 20 "$c" 1 5 1000 2; done
"$OUT/exact_1site_sat" 200 20 72.0 1 5 1000 2 "$OUT/raw_GS_R_q20_c72"

# 8. Statistical analyses
python3 "$DIR/analyze_raw.py" "$OUT"/raw_*.txt
python3 "$DIR/check_theory.py" "$OUT/raw_R_q4_c3.50_F_chain.txt"
python3 "$DIR/check_modelH_peak.py" "$OUT/raw_H_q3_c4.95_G_actv.txt" "$OUT/raw_H_q4_c9.50_G_actv.txt"
echo "FULL_DONE"
