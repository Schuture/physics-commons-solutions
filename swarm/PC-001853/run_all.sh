#!/usr/bin/env bash
# Single-core simulation and analysis. Run from this directory or use a path.
# The full run writes to "$TMP/results" without replacing the archived tables.
# bash run_all.sh --quick      synthetic check and three short trajectories
# bash run_all.sh --fixture    synthetic check only
# bash run_all.sh --recount [T]   replay saved seed counts (optionally one T)
# bash run_all.sh              full production runs, controls, export and audit
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP="${TMPDIR_PC1853:-.tmp/PC-001853}"
mkdir -p "$TMP"
TMP="$(cd "$TMP" && pwd)"
export TMPDIR_PC1853="$TMP" PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-$TMP/mpl}"
case "${1:-}" in
  ""|--quick|--fixture|--recount) ;;
  *) echo "usage: bash run_all.sh [--quick|--fixture|--recount [T]]" >&2; exit 2 ;;
esac

g++ -O3 -march=native -std=c++17 -Wall -Wextra "$ROOT/analyze_excitations.cpp" -o "$TMP/analyze_excitations"
python3 "$ROOT/test_switch_off.py" "$TMP/analyze_excitations"
if [ "${1:-}" = "--fixture" ]; then exit 0; fi

g++ -O3 -march=native -std=c++17 -Wall -Wextra "$ROOT/sim_2d_swap.cpp" -o "$TMP/sim_2d_swap"
g++ -O3 -march=native -std=c++17 -Wall -Wextra "$ROOT/control_cb_esh.cpp" -o "$TMP/control_cb_esh"

SIM="$TMP/sim_2d_swap"
ANA="$TMP/analyze_excitations"
CTL="$TMP/control_cb_esh"

if [ "${1:-}" = "--recount" ]; then
  args=(--rerun "$TMP")
  if [ "$#" -gt 1 ]; then args+=(--temperature "$2"); fi
  python3 "$ROOT/seed_check.py" "${args[@]}"
  exit 0
fi

if [ "${1:-}" = "--quick" ]; then
  echo "[quick] Running 3-T smoke check (T=0.25, 0.15, 0.115; N=1000, 1 seed each)..."
  OUT="$TMP/quick_main.txt"; > "$OUT"; > "$TMP/quick_ctrl.txt"
  for spec in "0.250 20000 30" "0.150 40000 60" "0.115 60000 120"; do
    set -- $spec; T=$1; PS=$2; EQ=$3
    TR="$TMP/tr_quick.bin"
    "$SIM" --N 1000 --T $T --dt 0.01 --seed 2001 --eq_cycles $EQ --eq_md 100 \
      --swap_mult 12 --warm_steps 1000 --prod_steps $PS --frame_every 200 \
      --is_every 10 --out "$TR" --cb_log 1 --stat "$TMP/quick_cb_${T}.csv"
    "$ANA" --traj "$TR" --tag both --w_list 2,5,10 --a_list 0.20,0.30 \
      --r_list 2.5,5.0 --k_list 1 --b_half 1 --w_pers 2 \
      --do_pair 1 --pair_w 10 --pair_a 0.30 --do_is 1 --is_a 0.25 --do_cells 1 >> "$OUT"
    "$CTL" --traj "$TR" --is_a 0.25 >> "$TMP/quick_ctrl.txt"
    rm -- "$TR"
  done
  python3 "$ROOT/summarize_results.py" "$OUT" --label CR --meta_substr "a=0.20_R=2.50_K=1" --dtw 10
  python3 "$ROOT/summarize_results.py" "$TMP/quick_ctrl.txt" --label CBFIX --meta_substr "cthr=0.70_R=2.50_K=1" --dtw 20
  exit 0
fi

# Block 1: 11-T production sweep (61 independent trajectories, N=1000, dt=0.01)
OUT="$TMP/prod_main.txt"; META="$TMP/prod_main_meta.txt"; SENS="$TMP/prod_sens.txt"
> "$OUT"; > "$META"; > "$SENS"
while IFS=, read -r T PS EQ NS NIS _; do
  [ "$T" != T ] || continue
  for S in $(seq 1 $NS); do
    ISEV=0; DOIS=0; if [ "$S" -le "$NIS" ]; then ISEV=10; DOIS=1; fi
    TR="$TMP/tr_prod.bin"
    "$SIM" --N 1000 --T $T --dt 0.01 --seed $((2000 + S)) \
      --eq_cycles $EQ --eq_md 100 --swap_mult 12 --warm_steps 1000 \
      --prod_steps $PS --frame_every 200 --is_every $ISEV \
      --out "$TR" --cb_log 1 --stat "$TMP/cb_T${T}_s${S}.csv" >> "$META"
    "$ANA" --traj "$TR" --tag both --w_list 1,2,5,10,20,50,100 \
      --a_list 0.15,0.20,0.30,0.40,0.50 \
      --r_list 1.5,2.0,2.5,3.5,5.0,8.0,12.0,15.0 \
      --k_list 1,2,4 --b_half 1 --w_pers 2 \
      --do_pair 1 --pair_w 10 --pair_a 0.30 \
      --do_is $DOIS --is_a 0.25 --do_cells 1 >> "$OUT"
    if [ "$S" -le 2 ]; then
      "$ANA" --traj "$TR" --tag cr --w_list 2,5,10,20 --a_list 0.20,0.30,0.40 \
        --r_list 2.5,5.0 --k_list 1 --b_half 1 --w_pers 0 --do_pair 1 --pair_w 20 --pair_a 0.20 >> "$SENS"
      "$ANA" --traj "$TR" --tag cr --w_list 2,5,10 --a_list 0.20,0.30,0.40 \
        --r_list 2.5,5.0 --k_list 1 --b_half 0 --w_pers 2 >> "$SENS"
      "$ANA" --traj "$TR" --tag cr --w_list 2,5,10 --a_list 0.20,0.30,0.40 \
        --r_list 2.5,5.0 --k_list 1 --b_half 2 --w_pers 2 >> "$SENS"
    fi
    rm -- "$TR"
  done
done < "$ROOT/protocol.csv"

# Block 2: Finite-size scaling (N=400..4000), dt convergence, long tau_alpha
COUT="$TMP/prod_conv.txt"; CMETA="$TMP/prod_conv_meta.txt"; DTXT="$TMP/prod_dt.txt"
> "$COUT"; > "$CMETA"; > "$DTXT"
for spec in \
  "0.150 400 120000 60 6 10" \
  "0.150 2000 120000 60 3 10" \
  "0.150 4000 100000 50 2 0" \
  "0.115 400 200000 150 6 10" \
  "0.115 2000 160000 120 2 10" \
  "0.115 4000 120000 100 1 0"
do
  set -- $spec; T=$1; N=$2; PS=$3; EQ=$4; NS=$5; ISEV=$6
  DOIS=0; if [ "$ISEV" -gt 0 ]; then DOIS=1; fi
  RLIST="1.5,2.0,2.5,3.5,5.0,8.0"
  if [ "$N" -ge 1000 ]; then RLIST="1.5,2.0,2.5,3.5,5.0,8.0,12.0,15.0"; fi
  if [ "$N" -ge 2000 ]; then RLIST="1.5,2.0,2.5,3.5,5.0,8.0,12.0,15.0,20.0"; fi
  if [ "$N" -ge 4000 ]; then RLIST="1.5,2.0,2.5,3.5,5.0,8.0,12.0,15.0,20.0,28.0"; fi
  for S in $(seq 1 $NS); do
    TR="$TMP/tr_conv.bin"
    "$SIM" --N $N --T $T --dt 0.01 --seed $((3000 + 10*N + S)) \
      --eq_cycles $EQ --eq_md 100 --swap_mult 12 --warm_steps 1000 \
      --prod_steps $PS --frame_every 200 --is_every $ISEV --out "$TR" --cb_log 0 >> "$CMETA"
    "$ANA" --traj "$TR" --tag both --w_list 2,5,10,20 --a_list 0.20,0.30,0.40 \
      --r_list "$RLIST" --k_list 1,2 --b_half 1 --w_pers 2 \
      --do_pair 1 --pair_w 10 --pair_a 0.30 --do_is $DOIS --is_a 0.25 >> "$COUT"
    rm -- "$TR"
  done
done
for dt_spec in "0.01 100000 200" "0.005 200000 400"; do
  set -- $dt_spec; DT=$1; PS=$2; FE=$3
  for S in 1 2 3; do
    TR="$TMP/tr_dt.bin"
    "$SIM" --N 1000 --T 0.150 --dt $DT --seed $((5000 + S)) \
      --eq_cycles 60 --eq_md 100 --swap_mult 12 --warm_steps 1000 \
      --prod_steps $PS --frame_every $FE --is_every 0 --out "$TR" --cb_log 0 >> "$CMETA"
    "$ANA" --traj "$TR" --tag both --w_list 2,5,10 --a_list 0.20,0.30,0.40 \
      --r_list 2.0,2.5,3.5,5.0 --k_list 1 --b_half 1 --w_pers 2 >> "$DTXT"
    rm -- "$TR"
  done
done
for spec in \
  "0.300 20000 30 4" "0.250 30000 30 4" "0.200 50000 40 4" \
  "0.170 80000 50 4" "0.150 200000 60 4" "0.135 400000 80 3" "0.125 600000 100 3"
do
  set -- $spec; T=$1; PS=$2; EQ=$3; NS=$4
  for S in $(seq 1 $NS); do
    "$SIM" --N 1000 --T $T --dt 0.01 --seed $((6000 + S)) \
      --eq_cycles $EQ --eq_md 100 --swap_mult 12 --warm_steps 1000 \
      --prod_steps $PS --frame_every $PS --is_every 0 \
      --cb_log 1 --stat "$TMP/tau_T${T}_s${S}.csv" >> "$CMETA"
  done
done

# Block 3: Scaled CB + Eshelby persistent-vs-reversing recoil + within-slice KICK control
CTRL="$TMP/ctrl_cb_esh.txt"; > "$CTRL"
> "$TMP/ctrl_meta.txt"
while IFS=, read -r T PS EQ _ _ NS; do
  [ "$T" != T ] && [ "$NS" -gt 0 ] || continue
  for S in $(seq 1 $NS); do
    TR="$TMP/tr_ctrl.bin"
    "$SIM" --N 1000 --T $T --dt 0.01 --seed $((7000 + S)) \
      --eq_cycles $EQ --eq_md 100 --swap_mult 12 --warm_steps 1000 \
      --prod_steps $PS --frame_every 200 --is_every 10 --out "$TR" --cb_log 0 >> "$TMP/ctrl_meta.txt"
    "$CTL" --traj "$TR" --is_a 0.25 >> "$CTRL"
    rm -- "$TR"
  done
done < "$ROOT/protocol.csv"

python3 "$ROOT/export_data_and_figs.py"
echo "ALL DONE."
