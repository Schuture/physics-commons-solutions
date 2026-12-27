#!/usr/bin/env bash
set -euo pipefail
# End-to-end 1-core reproduction script for PC-003918.
# Usage:
#   bash run_all.sh --fast   # compile, selftest, and regenerate figures from saved JSONs (~10 s)
#   bash run_all.sh          # full end-to-end simulation + analysis + figures (~45-55 min on 1 core)

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SRC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK_DIR="${WORK_DIR:-$SRC_DIR/work_repro}"
mkdir -p "$WORK_DIR/prod" "$WORK_DIR/results" "$WORK_DIR/figures"

echo "[1/5] Compiling C++ simulators..."
g++ -O3 -march=native -std=c++17 -Wall -Wextra -DUSE_CBLAS "$SRC_DIR/rfm_sim.cpp" -lopenblas -o "$WORK_DIR/rfm_sim"
g++ -O3 -march=native -std=c++17 -Wall -Wextra -DUSE_CBLAS "$SRC_DIR/rfm_fast.cpp" -lopenblas -o "$WORK_DIR/rfm_fast"
g++ -O3 -march=native -std=c++17 -Wall -Wextra -DUSE_CBLAS "$SRC_DIR/spring_sim.cpp" -lopenblas -o "$WORK_DIR/spring_sim"

echo "[2/5] Running exact machine-precision selftests..."
"$WORK_DIR/rfm_sim" --selftest
"$WORK_DIR/rfm_fast" --selftest
"$WORK_DIR/spring_sim" --selftest

if [[ "${1:-}" == "--fast" ]]; then
  echo "[fast] Regenerating figures from saved JSON results in $SRC_DIR/results/..."
  PYTHONPATH="$SRC_DIR" python3 "$SRC_DIR/make_figures.py" "$SRC_DIR/results" "$WORK_DIR/figures" "$WORK_DIR/prod"
  echo "FAST CHECK DONE. Figures written to $WORK_DIR/figures/"
  exit 0
fi

echo "[3/5] Running FSS 2D diamond RFN (L=16,24,32,48,64), sweeps, controls, DFBM, and 2D spring network..."
"$WORK_DIR/rfm_sim" --mode dump --L 16 --dist weibull --k 1.0 --T 0.05 --ifrac 0.85 --n 1000 --seed 10000 --out "$WORK_DIR/prod/fss_L16_w1_T0.05_f0.85"
"$WORK_DIR/rfm_sim" --mode dump --L 24 --dist weibull --k 1.0 --T 0.05 --ifrac 0.85 --n 1000 --seed 10000 --out "$WORK_DIR/prod/fss_L24_w1_T0.05_f0.85"
"$WORK_DIR/rfm_sim" --mode dump --L 32 --dist weibull --k 1.0 --T 0.05 --ifrac 0.85 --n 1200 --seed 10000 --out "$WORK_DIR/prod/fss_L32_w1_T0.05_f0.85"
"$WORK_DIR/rfm_fast" --mode dump --L 48 --dist weibull --k 1.0 --T 0.05 --ifrac 0.85 --n 600 --seed 10000 --out "$WORK_DIR/prod/fss_L48_w1_T0.05_f0.85"
"$WORK_DIR/rfm_fast" --mode dump --L 64 --dist weibull --k 1.0 --T 0.05 --ifrac 0.85 --iload 11.1941 --n 250 --seed 10000 --out "$WORK_DIR/prod/fss_L64_w1_T0.05_f0.85"
"$WORK_DIR/rfm_fast" --mode dump --L 64 --dist weibull --k 1.0 --T 0.05 --ifrac 0.85 --iload 11.1941 --n 250 --seed 20000 --out "$WORK_DIR/prod/fss_L64_w1_T0.05_f0.85_ext"

for f in 0.60 0.70 0.80; do
  "$WORK_DIR/rfm_sim" --mode dump --L 32 --dist weibull --k 1.0 --T 0.05 --ifrac "$f" --n 400 --seed 20000 --out "$WORK_DIR/prod/load_f${f}"
done
for T in 0.01 0.02 0.10 0.20; do
  "$WORK_DIR/rfm_sim" --mode dump --L 32 --dist weibull --k 1.0 --T "$T" --ifrac 0.85 --n 400 --seed 21000 --out "$WORK_DIR/prod/temp_T${T}"
done
for k in 0.5 2.0 4.0 100.0; do
  "$WORK_DIR/rfm_sim" --mode dump --L 32 --dist weibull --k "$k" --T 0.05 --ifrac 0.85 --n 400 --seed 22000 --out "$WORK_DIR/prod/dis_wk${k}"
done
"$WORK_DIR/rfm_sim" --mode dump --L 32 --dist lognormal --k 1.5 --T 0.05 --ifrac 0.85 --n 500 --seed 23000 --out "$WORK_DIR/prod/ln1.5_L32"
"$WORK_DIR/rfm_fast" --mode dump --L 48 --dist lognormal --k 1.5 --T 0.05 --ifrac 0.85 --n 200 --seed 23000 --out "$WORK_DIR/prod/ln1.5_L48"
"$WORK_DIR/rfm_sim" --mode dump --L 32 --dist weibull --k 1.0 --T 0.05 --ifrac 0.85 --sample-ip 1 --n 500 --seed 24000 --out "$WORK_DIR/prod/ctrl_sampleIp"
"$WORK_DIR/rfm_sim" --mode dump --L 32 --dist weibull --k 1.0 --eta 0.05 --T 0.05 --ifrac 0.85 --n 500 --seed 25000 --out "$WORK_DIR/prod/ctrl_eta0.05"
"$WORK_DIR/rfm_sim" --mode dump --model dfbm --L 32 --dist weibull --k 1.0 --eta 0.0 --T 0.05 --ifrac 0.85 --n 500 --seed 26000 --out "$WORK_DIR/prod/dfbm_eta0"
"$WORK_DIR/rfm_sim" --mode dump --model dfbm --L 32 --dist weibull --k 1.0 --eta 0.05 --T 0.05 --ifrac 0.85 --n 500 --seed 26000 --out "$WORK_DIR/prod/dfbm_eta0.05"
"$WORK_DIR/spring_sim" --mode dump --L 16 --k 1.0 --T 0.05 --ffrac 0.80 --n 300 --seed 30000 --out "$WORK_DIR/prod/sp_L16_k1_T0.05_f0.80"
"$WORK_DIR/spring_sim" --mode dump --L 24 --k 1.0 --T 0.05 --ffrac 0.80 --n 250 --seed 30000 --out "$WORK_DIR/prod/sp_L24_k1_T0.05_f0.80"
"$WORK_DIR/spring_sim" --mode dump --L 32 --k 1.0 --T 0.05 --ffrac 0.80 --n 250 --seed 30000 --out "$WORK_DIR/prod/sp_L32_k1_T0.05_f0.80"

echo "[4/5] Running avalanche MLE/KS/LLR fits and GroupKFold ML analyses..."
cd "$WORK_DIR"
for L in 16 24 32 48 64; do
  PYTHONPATH="$SRC_DIR" python3 "$SRC_DIR/analyze_v2.py" "prod/fss_L${L}_w1_T0.05_f0.85" "results/fss_L${L}_hgb.json" hgb
done
PYTHONPATH="$SRC_DIR" python3 "$SRC_DIR/deep_diag.py"
PYTHONPATH="$SRC_DIR" python3 "$SRC_DIR/count_decomp.py" "prod" "results/count_decomp_fss.json"
PYTHONPATH="$SRC_DIR" python3 "$SRC_DIR/l64_ext_check.py" "prod" "results/fss_L64_n500_check.json"
PYTHONPATH="$SRC_DIR" python3 "$SRC_DIR/model_crosscheck.py" "prod/fss_L16_w1_T0.05_f0.85" "results/model_crosscheck_L16.json"
PYTHONPATH="$SRC_DIR" python3 -c "
import json, numpy as np, analyze_v2 as av, deep_diag as dd, fit_powerlaw as fp
sw = json.load(open('results/sweeps_controls.json'))
ckeys = ['dis_wk100.0', 'ln1.5_L32', 'ln1.5_L48', 'ctrl_sampleIp', 'ctrl_eta0.05', 'dfbm_eta0', 'dfbm_eta0.05']
json.dump({k: sw[k] for k in ckeys if k in sw}, open('results/controls_ln15.json', 'w'), indent=2)
pl_out, ccdf_out = {}, {}
for L in [16, 24, 32, 48, 64]:
    meta, evs, _, _, _, _ = av.load_dataset(f'prod/fss_L{L}_w1_T0.05_f0.85', has_bonds=False)
    s_all, s_early, s_mid, s_late = [], [], [], []
    for row in meta.itertuples(index=False):
        if row.imm_fail == 1 or row.ev_count <= 1: continue
        sl = evs[int(row.ev_offset):int(row.ev_offset)+int(row.ev_count)-1]
        s = sl['s']; fr = sl['t'] / row.t_fail
        s_all.append(s); s_early.append(s[fr < 0.5]); s_mid.append(s[(fr >= 0.5) & (fr < 0.9)]); s_late.append(s[fr >= 0.9])
    sa = np.concatenate(s_all)
    r = fp.analyze_avalanches(sa, xmin_candidates=(1, 2, 3, 4, 5))
    r2 = fp.fit_discrete_pl(sa, 2)
    pl_out[str(L)] = dict(n_aval=int(len(sa)), smax=int(sa.max()), f_gt1=float((sa>1).mean()), n_ge10=int((sa>=10).sum()), n_ge30=int((sa>=30).sum()),
                          best=r, xmin2=r2, early=fp.analyze_avalanches(np.concatenate(s_early), (1,2,3)), late=fp.analyze_avalanches(np.concatenate(s_late), (2,3,4,5)))
    sv, cnt = np.unique(sa, return_counts=True)
    ccdf_out[str(L)] = dict(s=sv.tolist(), ccdf=(np.cumsum(cnt[::-1])[::-1]/len(sa)).tolist(), n_aval=int(len(sa)))
json.dump(pl_out, open('results/fss_avalanche_pl.json', 'w'), indent=2)
json.dump(ccdf_out, open('results/fss_aval_ccdf.json', 'w'))
sp_out = {}
for L in [16, 24, 32]:
    pref = f'prod/sp_L{L}_k1_T0.05_f0.80'
    pl = dd.eval_avalanche_pl(pref)
    d = av.build_event_table(pref, has_space=True)
    ok = d['meta'][(d['meta'].imm_fail==0)&(d['meta'].ev_count>1)]
    fsets = {k: av.FEATURE_SETS[k] for k in ['BASE_LT','COUNT','TIMING','AVAL_ONLY','AVAL','SPACE_ONLY','SPACE_NORM','COUNT+SPACE_NORM','HIST_NO_V','MACRO_V_STAT','MACRO_V','FULL']}
    rs, oofs = dd.eval_fast_hgb(d['X'], d['y_log'], d['sid'], fsets)
    ds = av.build_event_table(pref, shuffle_space=True, has_space=True)
    rsh, oofs_sh = dd.eval_fast_hgb(ds['X'], ds['y_log'], ds['sid'], {'BASE_LT':[0,1,2], 'SPACE_ONLY':av.FEATURE_SETS['SPACE_ONLY'], 'HIST_NO_V':av.FEATURE_SETS['HIST_NO_V']})
    sh_d, sh_se = av.paired_r2_diff_se(d['y_log'], d['sid'], oofs['SPACE_ONLY'], oofs_sh['SPACE_ONLY'], seed=42, n_boot=800)
    sh_hd, sh_hse = av.paired_r2_diff_se(d['y_log'], d['sid'], oofs['HIST_NO_V'], oofs_sh['HIST_NO_V'], seed=42, n_boot=800)
    sp_out[f'L={L}'] = dict(L=L, n_ok=int(len(ok)), n_total=int(len(d['meta'])), nth_mean=float(ok.n_thermal.mean()),
                            nbrok_mean=float(ok.n_total.mean()), avalanche=pl, results=rs,
                            shuf_diff_space_only=float(sh_d), shuf_diff_space_only_se=float(sh_se),
                            shuf_diff_hist_no_v=float(sh_hd), shuf_diff_hist_no_v_se=float(sh_hse),
                            rank_persistence=av.rank_persistence(d, js=(1,5,10)))
json.dump(sp_out, open('results/spring_summary.json', 'w'), indent=2)
"

echo "[5/5] Generating figures..."
PYTHONPATH="$SRC_DIR" python3 "$SRC_DIR/make_figures.py" "$WORK_DIR/results" "$WORK_DIR/figures" "$WORK_DIR/prod"
echo "FULL REPRODUCTION DONE in $WORK_DIR"
