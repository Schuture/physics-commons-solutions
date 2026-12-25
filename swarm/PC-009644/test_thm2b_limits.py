#!/usr/bin/env python3
"""Part F: Verify Theorem 2B boundary conditions & breaking cases.
1. Test Theorem 2B on the 2D spatial E/I LIF network (bal_g4.0, delay=1 ms,
   inhibitory negative feedback causing non-Markovian negative ACF lobes).
2. Compute exact causal filter transfer gain |H(z = m^-1)| (and z = m^-1
   evaluation of sum_j h_j m^j) for syn_40, bp_causal_0.1_200, and
   bp_causal_4_40 across m in [0.85, 0.995] to quantify DC-zero attenuation.
3. Also verify exact Part E2 zero-phase anti-causal leakage across pop_A,
   sub_640, and raster64 at m=0.00, plus Part D exact LIF DCC/sub_64 details.
"""
import json
import os
import shutil
import subprocess
import sys
import numpy as np
from scipy import signal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_transfer as at
from run_partE_followup import xcorr_asym

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

RES = os.path.abspath("submission/PC-009644/results")
TMP = os.path.abspath(".tmp/PC-009644/partF")
BIN_LIF = os.path.abspath(".tmp/PC-009644/sim_lif2d")
OUT = os.path.join(RES, "partF_thm2b_limits.json")


def eval_causal_H_at_minv(filt_name, m_val, dt_ms=2.0, n_imp=4000):
    """Evaluate H(z=m^-1) = sum_{j>=0} h_j m^j using impulse response."""
    imp = np.zeros(n_imp, dtype=np.float64)
    imp[0] = 1.0
    if filt_name.startswith("syn_"):
        tau_ms = float(filt_name.split("_")[1])
        a = np.exp(-dt_ms / tau_ms)
        h = signal.lfilter([1.0 - a], [1.0, -a], imp)
    elif filt_name.startswith("bp_causal_"):
        _, _, fl, fh = filt_name.split("_")
        nyq = 500.0 / dt_ms
        sos = signal.butter(2, [float(fl) / nyq, float(fh) / nyq], btype="bandpass", output="sos")
        h = signal.sosfilt(sos, imp)
    else:
        return 1.0
    js = np.arange(n_imp, dtype=np.float64)
    return float(np.sum(h * (m_val ** js)))


def main():
    os.makedirs(TMP, exist_ok=True)
    out = {}

    # 1. Pure DC sanity check of fixed apply_filter_1d
    dc = np.full(50000, 80.0, dtype=np.float64)
    dc_checks = {}
    for fn in ["syn_10", "syn_20", "syn_40", "bp_0.1_200", "bp_causal_0.1_200", "bp_4_40", "bp_causal_4_40", "synbp_10_0.1_200"]:
        y = at.apply_filter_1d(dc, fn, dt_ms=2.0)
        dc_checks[fn] = dict(var=float(np.var(y)), max_abs_dev=float(np.max(np.abs(y - y.mean()))))
    out["dc_checks"] = dc_checks
    print("DC=80 filter checks:", {k: round(v["var"], 12) for k, v in dc_checks.items()})

    # 2. Exact causal gain H(m^-1) table
    h_tab = {}
    for fn in ["syn_40", "bp_causal_0.1_200", "bp_causal_4_40"]:
        h_tab[fn] = {f"{m:.3f}": eval_causal_H_at_minv(fn, m, dt_ms=2.0) for m in [0.0, 0.85, 0.90, 0.95, 0.98, 0.99, 0.995]}
    out["H_at_minv"] = h_tab
    print("H(m^-1):", h_tab)

    # 3. Theorem 2B failure test on sim_lif2d bal_g4.0 (60 s, delay=1 ms, non-Markovian negative lobes!)
    lif_dir = os.path.join(TMP, "lif_bal_g4")
    if os.path.exists(lif_dir):
        shutil.rmtree(lif_dir)
    os.makedirs(lif_dir, exist_ok=True)
    res = subprocess.run([
        BIN_LIF, "--Lg", "100", "--JE", "0.5", "--g", "4.0", "--rate_ext", "600.0",
        "--J_ext", "1.2", "--dt", "0.5", "--T_ms", "60000", "--burn_ms", "2000",
        "--run_perturb", "0", "--seed", "101", "--out", lif_dir,
    ], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(res.stderr)
    meta = json.load(open(os.path.join(lif_dir, "meta.json")))
    n_rec = meta["n_rec"]
    dt = meta["dt_rec_ms"]
    pop_A = np.fromfile(os.path.join(lif_dir, "pop_A.i32"), dtype=np.int32).astype(np.float64)
    spk_1r = np.fromfile(os.path.join(lif_dir, "spk_lfp_sum.f32"), dtype=np.float32).reshape(n_rec, 4)[:, 3].astype(np.float64)
    abs_1r = np.fromfile(os.path.join(lif_dir, "abs_lfp_sum.f32"), dtype=np.float32).reshape(n_rec, 4)[:, 3].astype(np.float64)
    nf = 3.0 / np.sqrt(n_rec)
    ac_pop, _ = at.compute_acf(pop_A, max_lag=40)
    neg_idx = np.where(ac_pop < 0)[0]
    first_neg_lag = int(neg_idx[0]) if len(neg_idx) > 0 else -1
    pop_mr = at.fit_mr_estimator(ac_pop, dt_ms=dt, k_min=1, k_max=30, noise_floor=nf)["m_hat"]
    lif_xc = {"pop_A_mr30": pop_mr, "pop_A_first_neg_lag": first_neg_lag, "pop_A_first_neg_ms": first_neg_lag * dt}
    for lname, arr in [("spk_1r", spk_1r), ("abs_1r", abs_1r)]:
        for fn in ["none", "syn_40"]:
            lf = at.apply_filter_1d(arr, fn, dt_ms=dt)
            xc = xcorr_asym(pop_A, lf, max_lag=30)
            xc_neg = xc[:31][::-1]  # index j = lag -j
            mr_n = at.fit_mr_estimator(xc_neg, dt_ms=dt, k_min=1, k_max=30, noise_floor=nf)["m_hat"]
            lif_xc[f"{lname}__{fn}"] = dict(
                mr_neg=mr_n,
                xc_neg_0_to_5=[round(float(xc_neg[j]), 4) for j in range(6)],
            )
    out["lif2d_thm2b_break"] = lif_xc
    print("LIF2D bal_g4.0 Thm 2B test:", json.dumps(lif_xc, indent=2))
    shutil.rmtree(lif_dir)

    # 4. Exact Part D DCC & sub_64 diagnostics + Part E2 zero-phase leakage summary
    D = json.load(open(os.path.join(RES, "partD_lif2d.json")))
    d_diag = {}
    for r in D:
        d_diag[r["tag"]] = dict(
            pop_A_mr30=r["spikes"]["pop_A"]["mr_m_30"],
            sub_64_mr30=r["spikes"]["sub_64"]["mr_m_30"],
            sub_64_r2=r["spikes"]["sub_64"]["mr_r2_30"],
            dcc_spk_1r=r["lfp_thr"]["spike_lfp"]["unscreened_1r"]["bp01_200_3SD"].get("dcc"),
            dcc_abs_1r=r["lfp_thr"]["abs_curr"]["unscreened_1r"]["bp01_200_3SD"].get("dcc"),
            dcc_net_1r=r["lfp_thr"]["net_curr"]["unscreened_1r"]["bp01_200_3SD"].get("dcc"),
            dcc_spk_tile=r["lfp_thr"]["spike_lfp"]["no_overlap"]["bp01_200_3SD"].get("dcc"),
            dcc_abs_tile=r["lfp_thr"]["abs_curr"]["no_overlap"]["bp01_200_3SD"].get("dcc"),
            dcc_net_tile=r["lfp_thr"]["net_curr"]["no_overlap"]["bp01_200_3SD"].get("dcc"),
        )
    out["partD_diagnostics"] = d_diag

    E2 = json.load(open(os.path.join(RES, "partE_followup.json")))["thm2b_xcorr"]
    e2_m0 = [r for r in E2 if r["m"] == 0.0][0]["bp_0.1_200"]
    out["e2_m0_zerophase_leakage"] = {
        s: dict(xc_m1=e2_m0[s]["xc_m1"], xc_0=e2_m0[s]["xc_0"]) for s in ["pop_A", "sub_640", "raster64"]
    }
    print("E2 m=0 zero-phase leakage:", out["e2_m0_zerophase_leakage"])

    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()
