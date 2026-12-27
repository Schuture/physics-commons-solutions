#!/usr/bin/env bash
# Reproduces all 22 PIC runs (4 force-free recon + 16 same-Bg controls + 2 strong-Bg Harris recon)
# Usage: bash run_all_pic.sh [outdir_base] [n_parallel]
set -euo pipefail
BASE="${1:-runs}"
NPAR="${2:-2}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${BASE}/pic2d"
mkdir -p "${BASE}"
g++ -O3 -std=c++17 -fopenmp -march=native -funroll-loops "${SCRIPT_DIR}/pic2d.cpp" -o "${BIN}"

COMMON="--mi 25 --wpe_wce 1.5 --beta_e 0.4 --ti_te 1.0 --Lx_di 16 --Lz_di 8 --dx 0.5 --ppc 64 --smooth 0 --avg_steps 80 --diag_every 40"

cat <<EOF | xargs -P "${NPAR}" -I{} bash -c 'OMP_NUM_THREADS=1 eval "{}"'
${BIN} ${COMMON} --mode recon --eq ff --bg 0.5 --t_end 20.0 --snap_dt 2.0 --outdir ${BASE}/ff_bg05 && touch ${BASE}/ff_bg05/DONE
${BIN} ${COMMON} --mode recon --eq ff --bg 1.0 --t_end 16.0 --snap_dt 2.0 --outdir ${BASE}/ff_bg1 && touch ${BASE}/ff_bg1/DONE
${BIN} ${COMMON} --mode recon --eq ff --bg 2.0 --t_end 22.0 --snap_dt 2.0 --outdir ${BASE}/ff_bg2 && touch ${BASE}/ff_bg2/DONE
${BIN} ${COMMON} --mode recon --eq ff --bg 4.0 --t_end 24.0 --snap_dt 2.0 --outdir ${BASE}/ff_bg4 && touch ${BASE}/ff_bg4/DONE
${BIN} ${COMMON} --mode recon --eq harris --nb 0.2 --bg 2.0 --t_end 20.0 --snap_dt 2.0 --outdir ${BASE}/ha_bg2 && touch ${BASE}/ha_bg2/DONE
${BIN} ${COMMON} --mode recon --eq harris --nb 0.2 --bg 4.0 --t_end 22.0 --snap_dt 2.0 --outdir ${BASE}/ha_bg4 && touch ${BASE}/ha_bg4/DONE
${BIN} ${COMMON} --mode eq_ctrl    --eq ff --bg 0.5 --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_eq_bg05 && touch ${BASE}/ctrl_eq_bg05/DONE
${BIN} ${COMMON} --mode wave_ctrl  --eq ff --bg 0.5 --wave_amp 0.15 --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_wave_bg05 && touch ${BASE}/ctrl_wave_bg05/DONE
${BIN} ${COMMON} --mode shear_ctrl --eq ff --bg 0.5 --wave_amp 2.0  --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_shear_bg05 && touch ${BASE}/ctrl_shear_bg05/DONE
${BIN} ${COMMON} --mode thin_ctrl  --eq ff --bg 0.5 --delta_de 2.0  --t_end 7.5 --snap_dt 2.5 --outdir ${BASE}/ctrl_thin_bg05 && touch ${BASE}/ctrl_thin_bg05/DONE
${BIN} ${COMMON} --mode eq_ctrl    --eq ff --bg 1.0 --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_eq_bg1 && touch ${BASE}/ctrl_eq_bg1/DONE
${BIN} ${COMMON} --mode wave_ctrl  --eq ff --bg 1.0 --wave_amp 0.15 --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_wave_bg1 && touch ${BASE}/ctrl_wave_bg1/DONE
${BIN} ${COMMON} --mode shear_ctrl --eq ff --bg 1.0 --wave_amp 2.0  --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_shear_bg1 && touch ${BASE}/ctrl_shear_bg1/DONE
${BIN} ${COMMON} --mode thin_ctrl  --eq ff --bg 1.0 --delta_de 2.0  --t_end 7.5 --snap_dt 2.5 --outdir ${BASE}/ctrl_thin_bg1 && touch ${BASE}/ctrl_thin_bg1/DONE
${BIN} ${COMMON} --mode eq_ctrl    --eq ff --bg 2.0 --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_eq_bg2 && touch ${BASE}/ctrl_eq_bg2/DONE
${BIN} ${COMMON} --mode wave_ctrl  --eq ff --bg 2.0 --wave_amp 0.15 --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_wave_bg2 && touch ${BASE}/ctrl_wave_bg2/DONE
${BIN} ${COMMON} --mode shear_ctrl --eq ff --bg 2.0 --wave_amp 2.0  --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_shear_bg2 && touch ${BASE}/ctrl_shear_bg2/DONE
${BIN} ${COMMON} --mode thin_ctrl  --eq ff --bg 2.0 --delta_de 2.0  --t_end 7.5 --snap_dt 2.5 --outdir ${BASE}/ctrl_thin_bg2 && touch ${BASE}/ctrl_thin_bg2/DONE
${BIN} ${COMMON} --mode eq_ctrl    --eq ff --bg 4.0 --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_eq_bg4 && touch ${BASE}/ctrl_eq_bg4/DONE
${BIN} ${COMMON} --mode wave_ctrl  --eq ff --bg 4.0 --wave_amp 0.15 --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_wave_bg4 && touch ${BASE}/ctrl_wave_bg4/DONE
${BIN} ${COMMON} --mode shear_ctrl --eq ff --bg 4.0 --wave_amp 2.0  --t_end 9.0 --snap_dt 3.0 --outdir ${BASE}/ctrl_shear_bg4 && touch ${BASE}/ctrl_shear_bg4/DONE
${BIN} ${COMMON} --mode thin_ctrl  --eq ff --bg 4.0 --delta_de 2.0  --t_end 7.5 --snap_dt 2.5 --outdir ${BASE}/ctrl_thin_bg4 && touch ${BASE}/ctrl_thin_bg4/DONE
EOF
echo "All 22 PIC runs complete in ${BASE}"
