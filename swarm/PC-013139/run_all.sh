#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

# Reproduces all PC-013139 outputs from scratch (uses 2 CPU workers by default; set WORKERS=1 for single-core).
WORKERS="${WORKERS:-2}"
DIR="$(cd "$(dirname "$0")" && pwd)"
TMP_DIR="${PC_TMP_DIR:-${DIR}/../.tmp/PC-013139}"
export PC_TMP_DIR="${TMP_DIR}"
mkdir -p "${TMP_DIR}/configs" "${TMP_DIR}/excitations" "${DIR}/data" "${DIR}/figures"

# 1. Compile C++ poly-IPL10 shared library
g++ -O3 -march=native -std=c++17 -shared -fPIC -o "${DIR}/libpolyipl.so" "${DIR}/polyipl.cpp"

# 2. Stage 1: Swap-MC equilibration, equilibrium MD, and reheating MD (N=500)
python3 "${DIR}/stage1_eq_md.py" --mode eq --N 500 --seeds 0,1,2,3,4,5 \
  --temps 0.70,0.65,0.60,0.54,0.50,0.47,0.45,0.40,0.35,0.30 \
  --n_eq 1800 --n_check 1200 --workers "${WORKERS}"
python3 "${DIR}/stage1_eq_md.py" --mode md --N 500 --seeds 0,1,2,3,4,5 \
  --md_temps 0.70:40,0.65:80,0.60:200,0.54:800,0.50:3000 --workers "${WORKERS}"
python3 "${DIR}/stage1_eq_md.py" --mode reheat --N 500 --seeds 0,1,2,3 --workers "${WORKERS}" \
  --reheat_plan "0.65:0.60:260:1,0.65:0.65:120:1,0.65:0.70:60:1,0.65:0.75:40:1,0.60:0.60:450:1,0.60:0.65:180:1,0.60:0.70:90:1,0.60:0.75:50:1,0.54:0.60:1000:1,0.54:0.65:380:1,0.54:0.70:180:1,0.54:0.75:90:1,0.50:0.62:1400:1,0.50:0.66:650:1,0.50:0.70:320:1,0.50:0.76:140:1,0.45:0.66:1600:1,0.45:0.70:750:1,0.45:0.76:340:1,0.45:0.82:160:1,0.40:0.70:1800:1,0.40:0.76:800:1,0.40:0.82:380:1,0.40:0.90:180:1,0.35:0.75:2200:1,0.35:0.82:950:1,0.35:0.90:420:1,0.35:1.00:200:1,0.30:0.80:2200:1,0.30:0.88:950:1,0.30:0.96:420:1,0.30:1.05:200:1"

# 3. Stage 2: ASEER + CI-NEB + analytic-Hv Dimer + exact LDL^T Hessian (N=500, 4 seeds x 8 T)
python3 "${DIR}/stage2_aseer_hessian.py" --N 500 \
  --temps 0.70,0.60,0.54,0.50,0.45,0.40,0.35,0.30 --seeds 0,1 \
  --max_pairs 150 --max_exc 140 --save_full_n 35 --workers "${WORKERS}" --out_suffix N500_s01
python3 "${DIR}/stage2_aseer_hessian.py" --N 500 \
  --temps 0.70,0.60,0.54,0.50,0.45,0.40,0.35,0.30 --seeds 2,3 \
  --max_pairs 150 --max_exc 140 --save_full_n 35 --workers "${WORKERS}" --out_suffix N500_s23

# Merge s01 + s23 and filter near-saddle outlier configs (n_elem >= 25)
python3 - <<PY
import json
d1 = json.load(open("${DIR}/data/excitations_N500_s01.json"))
d2 = json.load(open("${DIR}/data/excitations_N500_s23.json"))
merged = {"summaries": d1["summaries"] + d2["summaries"], "records": d1["records"] + d2["records"]}
json.dump(merged, open("${DIR}/data/excitations_N500.json", "w"))
good = set((s["T"], s["seed"]) for s in merged["summaries"] if s["n_elem"] >= 25)
clean = {"summaries": [s for s in merged["summaries"] if s["n_elem"] >= 25],
         "records": [r for r in merged["records"] if (r["T"], r["seed"]) in good]}
json.dump(clean, open("${DIR}/data/excitations_N500_clean.json", "w"))
PY

# 4. N=1000 finite-size convergence check
python3 "${DIR}/stage1_eq_md.py" --mode eq --N 1000 --seeds 0,1 \
  --temps 0.60,0.45,0.30 --n_eq 1000 --n_check 700 --workers "${WORKERS}"
python3 "${DIR}/stage2_aseer_hessian.py" --N 1000 \
  --temps 0.60,0.45,0.30 --seeds 0,1 \
  --max_pairs 65 --max_exc 60 --save_full_n 8 --workers "${WORKERS}" --out_suffix N1000
python3 "${DIR}/n1000_check.py" --seeds 2,3 --temps 0.50,0.30 --workers "${WORKERS}" \
  --out excitations_N1000_t050_t030.json
python3 "${DIR}/n1000_check.py" --seeds 2,3 --temps 0.40 --eq_temps 0.60,0.50,0.45,0.40 --workers "${WORKERS}" \
  --out excitations_N1000_t040.json
python3 "${DIR}/n1000_check.py" --seeds 4,5 --temps 0.50,0.40 --eq_temps 0.60,0.50,0.45,0.40 --workers "${WORKERS}" \
  --out excitations_N1000_t050_t040_s45.json

# 5. Stage 3 & Stage 4: Anharmonic US+WHAM + direct MD validation + analysis + figures
python3 "${DIR}/make_stage3_jobs.py" --suite prod_N500 --out_json "${TMP_DIR}/prod_N500_jobs.json"
python3 "${DIR}/stage3_anharmonic.py" --jobs_json "${TMP_DIR}/prod_N500_jobs.json" --out anh_N500_prod.json --workers "${WORKERS}"
python3 "${DIR}/stage3_anharmonic.py" --jobs_json "${TMP_DIR}/stage3_cv0_clean.json" --out anh_N500_cv0_clean.json --workers "${WORKERS}"
python3 "${DIR}/t045_anh_check.py" --seeds 0,1,2,3 --n_pick 10 --r_cage 0.72 --workers "${WORKERS}" \
  --out anh_N500_T045.json
python3 "${DIR}/direct_rate_check.py" --tag N500_T0.50_s0 --exc_idx 17 \
  --temps 0.35,0.45,0.50,0.60 --n_traj 250 --out direct_rate_e17.json
python3 "${DIR}/bc_diagnostic.py" --n_traj 150 --workers "${WORKERS}" --out bc_diagnostic_N500.json
python3 "${DIR}/t040_bc_diagnostic.py" --n_traj 150 --workers "${WORKERS}" --out bc_diagnostic_T040_N500.json
python3 "${DIR}/stage4_analyze.py" --N 500 --exc_file "${DIR}/data/excitations_N500_clean.json" \
  --out analysis_N500_clean.json --master_out master_metrics_N500.json
python3 "${DIR}/make_figures.py"
echo "Done."
