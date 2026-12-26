#!/usr/bin/env bash
# Single-core reproduction. All new simulation files go to a separate build directory.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mode="${1:---quick}"
case "$mode" in
  --quick|--analysis|--review|--all) ;;
  *) echo "usage: bash reproduce.sh [--analysis|--quick|--review|--all]" >&2; exit 2 ;;
esac

# Work from the distributed inputs except when rebuilding raw simulations.
unset PC007930_DATA_ROOT
if [[ "$mode" != "--analysis" ]]; then
  BUILD="${PC007930_TMP:-$HERE/.tmp/reproduce}"
  mkdir -p "$BUILD"
  BUILD="$(cd "$BUILD" && pwd)"
  export PC007930_TMP="$BUILD"
  export TMPDIR="$BUILD"
fi

if [[ "$mode" == "--all" ]]; then
  # These scripts use the same 03/03b split and strain windows as the archives.
  bash "$HERE/run_epm_prod.sh"
  bash "$HERE/finish_epm_prod.sh"
  bash "$HERE/run_window_check.sh" "$BUILD/epm2d" "$BUILD/raw/epm_data/06_window_check.txt"
  bash "$HERE/run_glass2d_part1.sh"
  bash "$HERE/run_glass2d_part2.sh"
  export PC007930_DATA_ROOT="$BUILD/raw"
  echo "Analyzing freshly simulated data in $PC007930_DATA_ROOT"
elif [[ "$mode" != "--analysis" ]]; then
  gcc -O3 -march=native "$HERE/epm2d.c" -lm -o "$BUILD/epm2d"
  gcc -O3 -march=native "$HERE/glass2d.c" -lm -o "$BUILD/glass2d"
  "$BUILD/epm2d" mode=kernel_test L=64 > "$BUILD/kernel.txt"
  "$BUILD/epm2d" mode=kernel_test L=128 >> "$BUILD/kernel.txt"
  head -n 2 "$HERE/epm_data/01_convergence.txt" | diff -u - "$BUILD/kernel.txt"
  cat "$BUILD/kernel.txt"
  "$BUILD/glass2d" mode=check_grad seed=42
  if [[ "$mode" == "--review" ]]; then
    python3 "$HERE/replay_check.py" --binary "$BUILD/epm2d" --samples "$BUILD/replay_samples.csv"
    cmp "$HERE/epm_data/replay_samples.csv" "$BUILD/replay_samples.csv"
    python3 "$HERE/rerun_startup.py" "$BUILD/epm2d" --review
    bash "$HERE/run_window_check.sh" "$BUILD/epm2d" "$BUILD/windows.txt"
    diff -u <(sed -E 's/ elapsed=[^ ]+//g' "$HERE/epm_data/06_window_check.txt") \
            <(sed -E 's/ elapsed=[^ ]+//g' "$BUILD/windows.txt")
  else
    python3 "$HERE/rerun_startup.py" "$BUILD/epm2d"
  fi
fi

python3 "$HERE/analyze_epm.py"
python3 "$HERE/analyze_glass.py"
if [[ "$mode" != "--all" ]]; then
  python3 "$HERE/replay_check.py"
  python3 "$HERE/verify_revision.py"
  python3 "$HERE/tables.py" --check
fi
echo "REPRODUCE OK ($mode)"
