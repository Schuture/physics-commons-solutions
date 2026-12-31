#!/usr/bin/env bash
# Reproduce validation, analysis, CSVs, and figures for PC-005927.
# Usage:
#   bash reproduce.sh             # fast: compile, run analytical theory_check.py, re-run analysis if cached outputs exist
#   bash reproduce.sh --slippage  # re-run time-resolved m=1 slippage drive/scale check (~11 min on 2 cores) + analysis
#   bash reproduce.sh --revision  # re-run revision control/extended runs + slippage check + analysis
#   bash reproduce.sh --full      # re-run original suite + revision suite + slippage check + all analyses
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$DIR/.." && pwd)"
cd "$DIR"

g++ -O3 -march=native -fopenmp -std=c++17 pic2d_fast.cpp -o pic2d_fast

if [[ "${1:-}" == "--full" ]]; then
  echo "Re-running original simulation suite into $ROOT/.tmp/pc005927/ ..."
  TMP="$ROOT/.tmp/pc005927"
  mkdir -p "$TMP/t_disp_clean" "$TMP/t_ion_long" "$TMP/val_gauss_1d" "$TMP/val_gauss_2d_tsc" "$TMP/val_gauss_2d_cic"
  ./pic2d_fast --Nx 128 --Ny 1 --Lx 32 --mi_me 1 --vthe 0.10 --aniso_e 4.0 --aniso_i 4.0 --shear_mode 0 --ppc 2048 --t_end 40 --diag_dt 2 --spec_dt 2 --order 2 --seed_by_aniso 0.008 --seed_k_mode 4 --seed_ey_ratio 0.07465 --out "$TMP/t_disp_clean"
  ./pic2d_fast --Nx 128 --Ny 1 --Lx 32 --mi_me 25 --vthe 0.15 --Ti_Te 1.0 --u_beam_i 0.09 --shear_mode 0 --ppc 2048 --t_end 700 --diag_dt 10 --spec_dt 20 --order 2 --out "$TMP/t_ion_long"
  ./pic2d_fast --Nx 64 --Ny 1 --Lx 32 --mi_me 25 --vthe 0.25 --aniso_e 2.0 --shear_mode 0 --ppc 256 --t_end 20 --diag_dt 2 --spec_dt 20 --order 2 --dump_gauss 1 --out "$TMP/val_gauss_1d"
  ./pic2d_fast --Nx 32 --Ny 32 --Lx 16 --Ly 16 --mi_me 25 --vthe 0.25 --aniso_e 2.0 --shear_mode 0 --ppc 64 --t_end 20 --diag_dt 2 --spec_dt 20 --order 2 --dump_gauss 1 --out "$TMP/val_gauss_2d_tsc"
  ./pic2d_fast --Nx 32 --Ny 32 --Lx 16 --Ly 16 --mi_me 25 --vthe 0.25 --aniso_e 2.0 --shear_mode 0 --ppc 64 --t_end 20 --diag_dt 2 --spec_dt 20 --order 1 --dump_gauss 1 --out "$TMP/val_gauss_2d_cic"
  bash "$DIR/scripts/run_exp1_ext.sh"
  bash "$DIR/scripts/run_batch2.sh"
  bash "$DIR/scripts/run_batch3.sh"
  mkdir -p "$TMP/exp5_polish"
  ./pic2d_fast --Nx 64 --Ny 64 --Lx 64 --Ly 64 --mi_me 1 --vthe 0.25 --Ti_Te 1.0 --S0 0.2 --ppc 48 --order 2 --t_end 350 --diag_dt 10 --spec_dt 25 --out "$TMP/exp5_polish/pair2d_L64_S0.2"
  ./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 --beta_e_seed 0.02 --k_seed_de 0.30 --ppc 48 --order 2 --t_end 800 --diag_dt 16 --spec_dt 40 --out "$TMP/exp5_polish/ei2d_S0.5_seed0.02"
  ./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 --damp_B_until 180 --ppc 48 --order 2 --t_end 800 --diag_dt 16 --spec_dt 40 --out "$TMP/exp5_polish/ei2d_S0.5_damp180"
  ./pic2d_fast --Nx 64 --Ny 64 --Lx 64 --Ly 64 --mi_me 64 --vthe 0.25 --Ti_Te 1.0 --a0 0.0003764955 --ppc 32 --order 2 --t_end 2048 --diag_dt 32 --spec_dt 128 --out "$TMP/exp5_polish/ei2d_mu64_Ldi8_a24.7"
  ./pic2d_fast --Nx 100 --Ny 100 --Lx 100 --Ly 100 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 --ppc 24 --order 2 --t_end 2000 --diag_dt 40 --spec_dt 100 --dump_fields 1 --out "$TMP/exp5_polish/ei2d_m25_Ldi20_S0.5"
fi

if [[ "${1:-}" == "--revision" || "${1:-}" == "--full" ]]; then
  echo "Running revision simulation suite into $ROOT/.tmp/rev/ ..."
  bash "$DIR/scripts/run_revision.sh" "$ROOT/.tmp/rev"
fi

if [[ "${1:-}" == "--slippage" || "${1:-}" == "--revision" || "${1:-}" == "--full" ]]; then
  echo "Running m=1 slippage time-resolved drive/scale diagnostics into $ROOT/.tmp/rev2_slip/ ..."
  bash "$DIR/scripts/run_slippage_check.sh" "$ROOT/.tmp/rev2_slip"
fi

python3 theory_check.py
if [[ -d "$ROOT/.tmp/pc005927" ]]; then
  python3 analyze_all.py
fi
if [[ -d "$ROOT/.tmp/rev" ]]; then
  python3 analyze_revision.py
fi
if [[ -d "$ROOT/.tmp/rev2_slip" ]]; then
  python3 analyze_slippage_check.py "$ROOT/.tmp/rev2_slip"
elif [[ -f "$DIR/data/rev2_m1_slippage_scan.csv" ]]; then
  python3 analyze_slippage_check.py --from-csv
fi
echo "Done. Outputs in $DIR/data/ and $DIR/figures/"
