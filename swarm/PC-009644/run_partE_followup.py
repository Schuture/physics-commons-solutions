#!/usr/bin/env python3
"""Part E follow-up.

E1 uses separate trials for held-out step responses.
E2 fits negative-lag, positive-lag and field autocorrelation decays.
Spike readouts are the population, 64 grid sites and 640 random neurons.
"""
import json
import os
import shutil
import subprocess
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_transfer as at

from project_paths import RESULTS, WORK

BIN = os.path.join(WORK, "sim_branching")
TMP = os.path.join(WORK, "partE")
OUT = os.path.join(RESULTS, "partE_followup.json")

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"


def xcorr_asym(s, y, max_lag=60):
    """Return cross-correlation r(k) = corr(s[t], y[t+k]) for k = -max_lag..+max_lag."""
    s = np.asarray(s, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    s = s - s.mean()
    y = y - y.mean()
    denom = np.sqrt(np.dot(s, s) * np.dot(y, y))
    if denom <= 1e-24:
        return np.zeros(2 * max_lag + 1)
    n = len(s)
    nfft = 1 << int(np.ceil(np.log2(2 * n)))
    fs = np.fft.rfft(s, n=nfft)
    fy = np.fft.rfft(y, n=nfft)
    cc = np.fft.irfft(np.conj(fs) * fy, n=nfft)  # cc[k] = sum_t s[t] y[t+k]
    pos = cc[:max_lag + 1] / np.arange(n, n - max_lag - 1, -1)
    neg = cc[nfft - max_lag:nfft] / np.arange(n - max_lag, n)
    # Normalization matches Pearson corr at lag 0
    scale = denom / n
    return np.concatenate([neg, pos]) / scale


def run_cmd(tag, args):
    d = os.path.join(TMP, tag)
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d, exist_ok=True)
    t0 = time.time()
    r = subprocess.run([BIN] + args + ["--out", d], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr)
    print(f"[E {tag}] {time.time()-t0:.1f}s | {r.stderr.strip().splitlines()[-1]}", flush=True)
    return d


def main():
    os.makedirs(TMP, exist_ok=True)
    os.makedirs(RESULTS, exist_ok=True)
    out = {"high_snr_perturb": [], "thm2b_xcorr": []}

    # E1: High-SNR held-out global step perturbation
    # A step of 0.001*(1-m) per neuron adds 50% of the baseline rate
    # in the linear steady-state calculation.
    for m, Ton, Toff, ntr in [
        (0.85, 150, 150, 800),
        (0.90, 200, 200, 800),
        (0.95, 300, 300, 800),
        (0.98, 500, 500, 800),
        (0.99, 800, 800, 800),
        (0.995, 1000, 1000, 600),
    ]:
        dh = 0.0010 * (1.0 - m)
        d = run_cmd(f"E1_m{m:.3f}", [
            "--mode", "lattice", "--Lg", "200", "--m", str(m),
            "--rate", "1.0", "--dt", "2.0", "--T", "2000", "--burn", "5000",
            "--save_raster", "0", "--save_lfp", "0",
            "--run_perturb", "1", "--n_trials", str(ntr),
            "--T_pre", "100", "--T_on", str(Ton), "--T_off", str(Toff),
            "--dh", f"{dh:.8f}", "--seed", "1001",
        ])
        meta = json.load(open(os.path.join(d, "meta.json")))
        Tp = meta["T_pre"]
        dt = meta["dt_ms"]
        knames = meta["kern_names"]
        kid_1r = knames.index("unscreened_1r")
        kid_no = knames.index("no_overlap")
        pA = np.fromfile(os.path.join(d, "p_glob_A.f64"), dtype=np.float64)
        pS64 = np.fromfile(os.path.join(d, "p_glob_sub64.f64"), dtype=np.float64)
        pl = np.fromfile(os.path.join(d, "p_glob_lfp_sum.f64"), dtype=np.float64).reshape(Tp + Ton + Toff, len(knames))
        tr_1r = pl[:, kid_1r]
        tr_no = pl[:, kid_no]
        # The E1 traces used a 2000-step constant pad, then zero filter states
        # at the start of the pad. At a 0.1 Hz low edge, a transient remains.
        # The validation targets are the unfiltered population responses.
        pad = np.full(2000, tr_1r[:Tp].mean())
        full_1r = np.concatenate([pad, tr_1r])
        tr_syn20 = at.apply_filter_1d(full_1r, "syn_20", dt_ms=dt, initial="zero")[2000:]
        tr_bp01 = at.apply_filter_1d(full_1r, "bp_causal_0.1_200", dt_ms=dt, initial="zero")[2000:]
        tr_bp1 = at.apply_filter_1d(full_1r, "bp_causal_1_100", dt_ms=dt, initial="zero")[2000:]
        tr_bp4 = at.apply_filter_1d(full_1r, "bp_causal_4_40", dt_ms=dt, initial="zero")[2000:]
        # Measure the late response in the second half of the step
        res_A = at.analyze_perturbation_trace(pA, Tp, Ton, dt, dh=dh)
        res_1r = at.analyze_perturbation_trace(tr_1r, Tp, Ton, dt, dh=dh)
        res_no = at.analyze_perturbation_trace(tr_no, Tp, Ton, dt, dh=dh)
        res_syn = at.analyze_perturbation_trace(tr_syn20, Tp, Ton, dt, dh=dh)
        res_bp01 = at.analyze_perturbation_trace(tr_bp01, Tp, Ton, dt, dh=dh)
        res_bp1 = at.analyze_perturbation_trace(tr_bp1, Tp, Ton, dt, dh=dh)
        res_bp4 = at.analyze_perturbation_trace(tr_bp4, Tp, Ton, dt, dh=dh)
        res_s64 = at.analyze_perturbation_trace(pS64, Tp, Ton, dt, dh=dh)
        # Localized pulse RMS spread
        pLA = np.fromfile(os.path.join(d, "p_loc_A.f64"), dtype=np.float64)
        pLr2 = np.fromfile(os.path.join(d, "p_loc_r2.f64"), dtype=np.float64)
        dLA = float(np.mean(pLA[Tp + Ton // 2:Tp + Ton]) - np.mean(pLA[:Tp]))
        dr2 = float(np.mean(pLr2[Tp + Ton // 2:Tp + Ton]) - np.mean(pLr2[:Tp]))
        rms_loc = float(np.sqrt(max(0.0, dr2 / max(dLA, 1e-6))))
        th_rms = float(np.sqrt(2.0 * 0.2 ** 2 + 2.0 * (0.3 ** 2) * m / (1.0 - m)))
        out["high_snr_perturb"].append(dict(
            m=m, dh=dh, Ton=Ton, n_trials=ntr, tau_true=-dt / np.log(m),
            pop_A=res_A, sub64=res_s64, lfp_1r_none=res_1r, lfp_no_none=res_no,
            lfp_1r_syn20=res_syn, lfp_1r_bp01=res_bp01, lfp_1r_bp1=res_bp1, lfp_1r_bp4=res_bp4,
            loc_rms_meas=rms_loc, loc_rms_th=th_rms,
        ))
        shutil.rmtree(d)

    out["thm2b_xcorr"], out["thm2b_xcorr_steady"] = negative_lag_runs()

    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {OUT}", flush=True)


def negative_lag_runs():
    """Repeat the five E2 simulations separately from the E1 step trials."""
    os.makedirs(TMP, exist_ok=True)
    results, steady_results = [], []
    for m in [0.00, 0.85, 0.90, 0.95, 0.99]:
        d = run_cmd(f"E2_m{m:.2f}", [
            "--mode", "lattice", "--Lg", "200", "--m", str(m),
            "--rate", "1.0", "--dt", "2.0", "--T", "250000", "--burn", "5000",
            "--save_raster", "1", "--save_lfp", "0", "--run_perturb", "0", "--seed", "1101",
        ])
        meta = json.load(open(os.path.join(d, "meta.json")))
        dt = meta["dt_ms"]
        kid_1r = meta["kern_names"].index("unscreened_1r")
        pop = np.fromfile(os.path.join(d, "pop_A.i32"), dtype=np.int32).astype(np.float64)
        rc = np.fromfile(os.path.join(d, "raster64.u8"), dtype=np.uint8).reshape(meta["T_steps"], 64).sum(axis=1).astype(np.float64)
        sub640 = np.fromfile(os.path.join(d, "sub_counts.i32"), dtype=np.int32).reshape(meta["T_steps"], len(meta["sub_sizes"]))[:, meta["sub_sizes"].index(640)].astype(np.float64)
        lfp_sum = np.fromfile(os.path.join(d, "lfp_sum.f32"), dtype=np.float32).reshape(meta["T_steps"], len(meta["kern_names"]))
        lfp_1r = lfp_sum[:, kid_1r].astype(np.float64)

        # The archived E2 table used zero filter states. Keep that series
        # and compare the default steady initialization on the same traces.
        inputs = (m, dt, pop, rc, sub640, lfp_1r)
        results.append(fit_cross_correlations(*inputs, initial="zero"))
        steady_results.append(fit_cross_correlations(*inputs, initial="steady"))
        shutil.rmtree(d)
    return results, steady_results


def fit_cross_correlations(m, dt, pop, rc, sub640, lfp_1r, *, initial):
    """Fit the two primary filters and retain the original E2 controls."""
    names = ("syn_40", "bp_causal_4_40")
    if initial == "zero":
        names = ("none", "syn_20", "syn_40", "bp_causal_0.1_200", "bp_0.1_200", "bp_causal_4_40")
    max_lag = 50
    nf = 3.0 / np.sqrt(len(pop))
    row = {"m": m}
    for fname in names:
        lf = at.apply_filter_1d(lfp_1r, fname, dt_ms=dt, initial=initial)
        ac_lfp, _ = at.compute_acf(lf, max_lag=max_lag)
        mr_lfp = at.fit_mr_estimator(ac_lfp, dt_ms=dt, k_min=1, k_max=30, noise_floor=nf)["m_hat"]
        res_f = {"lfp_auto_mr30": mr_lfp}
        for sname, sarr in [("pop_A", pop), ("sub_640", sub640), ("raster64", rc)]:
            xc = xcorr_asym(sarr, lf, max_lag=max_lag)
            # Negative lags: k = 0, -1, -2, ..., -max_lag (LFP precedes spikes!)
            xc_neg = xc[:max_lag + 1][::-1]  # index j corresponds to lag -j
            # Positive lags: k = 0, +1, +2, ... (spikes precede LFP -> contains causal filter!)
            xc_pos = xc[max_lag:]
            # Fit MR on lags 0..30 (or 1..30) of negative-lag xcorr!
            mr_neg = at.fit_mr_estimator(xc_neg, dt_ms=dt, k_min=1, k_max=30, noise_floor=nf)["m_hat"]
            mr_neg_k0 = at.fit_mr_estimator(xc_neg, dt_ms=dt, k_min=0, k_max=30, noise_floor=nf)["m_hat"]
            mr_pos = at.fit_mr_estimator(xc_pos, dt_ms=dt, k_min=1, k_max=30, noise_floor=nf)["m_hat"]
            res_f[sname] = dict(
                xc_m1=float(xc_neg[1]), xc_0=float(xc_neg[0]), xc_p1=float(xc_pos[1]),
                xc_m5=float(xc_neg[5]), xc_p5=float(xc_pos[5]),
                mr_neg=mr_neg, mr_neg_k0=mr_neg_k0, mr_pos=mr_pos,
            )
        row[fname] = res_f
    return row


if __name__ == "__main__":
    main()
