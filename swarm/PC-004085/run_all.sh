#!/usr/bin/env bash
# Single-core end-to-end reproduction script for PC-004085.
# Usage: bash submission/PC-004085/run_all.sh [TMP_DIR]
# Expects cached open datasets in TMP_DIR (default: .tmp/PC-004085):
#   - data/palmer/multmovie_data.mat   (from github.com/sepalmer/predictive-coarse-graining)
#   - data/gin/20220208_60MEA_marmoset_right_n1/  (GIN doi:10.12751/g-node.ejk8kx)
#   - data/gin/20210115_252MEA_mouse_left_half_ventral/  (GIN doi:10.12751/g-node.ejk8kx)
#   - data/gin/recreateBinaryWhiteNoiseStimulus.cpp  (github.com/gollischlab/RecreateWhiteNoiseStimuliWithMatlab)
# Total wall time on 1 CPU core: ~24 min (or ~2 s for theory_bounds.py alone).
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
TMP_DIR="${1:-${REPO_ROOT}/.tmp/PC-004085}"

MARM_DIR="${TMP_DIR}/data/gin/20220208_60MEA_marmoset_right_n1"
MOUS_DIR="${TMP_DIR}/data/gin/20210115_252MEA_mouse_left_half_ventral"
SAL_MAT="${TMP_DIR}/data/palmer/multmovie_data.mat"

# 1. Exact analytical theory & Monte Carlo verification
python3 "${SCRIPT_DIR}/theory_bounds.py"

# 2. Exact C binary white-noise stimulus generator (compile if missing)
if [[ ! -x "${TMP_DIR}/gen_wn" ]]; then
  gcc -O3 -o "${TMP_DIR}/gen_wn" "${SCRIPT_DIR}/gen_wn.c"
fi
if [[ ! -f "${TMP_DIR}/wn_marmoset_frozen.bin" ]]; then
  "${TMP_DIR}/gen_wn" 67 50 1400 -10000 "${TMP_DIR}/wn_marmoset_frozen.bin"
fi
if [[ ! -f "${TMP_DIR}/wn_mouse_frozen.bin" ]]; then
  "${TMP_DIR}/gen_wn" 160 120 1200 -10000 "${TMP_DIR}/wn_mouse_frozen.bin"
fi

# 3. Salamander activity-PIB audit (Durian et al. 2026 exact dataset)
python3 "${SCRIPT_DIR}/analyze_salamander_activity.py" "${SAL_MAT}"

# 4. Marmoset zero-shot benchmark (linear + nonlinear PIB, STA geometry, Act vs Stim PIB)
python3 "${SCRIPT_DIR}/run_retina_pib.py" \
  --data_dir "${MARM_DIR}" \
  --wn_bin "${TMP_DIR}/wn_marmoset_frozen.bin" \
  --out_json "${SCRIPT_DIR}/marmoset_G6_L8_results.json" \
  --grid_sz 6 --step_px 16 --L 8 --dt_main 6 --n_train 40000 --run_nl --nl_epochs 10 --seed 0

# 5. Mouse zero-shot cross-species replication
python3 "${SCRIPT_DIR}/run_retina_pib.py" \
  --data_dir "${MOUS_DIR}" \
  --wn_bin "${TMP_DIR}/wn_mouse_frozen.bin" \
  --out_json "${SCRIPT_DIR}/mouse_G6_L8_results.json" \
  --grid_sz 6 --step_px 8 --L 8 --dt_main 6 --smooth_sta 1.0 --n_train 40000 --run_nl --nl_epochs 10 --seed 0

# 6. Marmoset causal mechanism ablations (noise, lag shift, reg, horizon, rectified beh, single-frame)
python3 "${SCRIPT_DIR}/run_mechanism_ablations.py" \
  --data_dir "${MARM_DIR}" \
  --wn_bin "${TMP_DIR}/wn_marmoset_frozen.bin" \
  --out_json "${SCRIPT_DIR}/marmoset_ablations.json" \
  --grid_sz 6 --step_px 16 --L 8 --n_train 40000

# 7. Convergence, target-definition, and matched-locality behavioral controls (both species)
python3 "${SCRIPT_DIR}/run_convergence_and_controls.py" \
  --data_dir "${MARM_DIR}" \
  --wn_bin "${TMP_DIR}/wn_marmoset_frozen.bin" \
  --out_json "${SCRIPT_DIR}/marmoset_convergence_controls.json" \
  --step_base 16 --smooth_sta 0.0

python3 "${SCRIPT_DIR}/run_convergence_and_controls.py" \
  --data_dir "${MOUS_DIR}" \
  --wn_bin "${TMP_DIR}/wn_mouse_frozen.bin" \
  --out_json "${SCRIPT_DIR}/mouse_convergence_controls.json" \
  --step_base 8 --smooth_sta 1.0

# 8. True-dynamic 2D+t 1/f^2 natural-texture & rare looming predator benchmark
python3 "${SCRIPT_DIR}/run_dynamic_loom_test.py"

# 9. Regenerate all 4 figures
python3 "${SCRIPT_DIR}/make_figures.py"
