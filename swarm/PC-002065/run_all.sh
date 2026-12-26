#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python3 "$DIR/script1_susceptibility_and_nogo.py"
python3 "$DIR/script2_selfconsistent_phase_diagram.py"
python3 "$DIR/script3_thermal_conductivity.py"
python3 "$DIR/script4_rpa_spin_resonance_and_selection_rules.py"
