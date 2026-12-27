#!/usr/bin/env python3
"""Cross-model verification on 2D spatial E/I LIF spiking network (sim_lif2d).

Compares criticality signatures across:
  - Full population spikes (pop_A)
  - Subsampled spikes (64, 256, 1024, 4096 random + 64 closest E neurons)
  - Volume-conducted spike LFP (no_overlap, screened_0.50, screened_1.00, unscreened_1r)
  - Biophysical absolute synaptic current LFP: |I_E| + |I_I| (Mazzoni et al. proxy)
  - Biophysical signed net synaptic current LFP: I_E - |I_I| (E/I cancellation)
across subcritical (inhibition-dominated), balanced/near-critical, and
excitation-dominated regimes, plus dt convergence (0.5 ms vs 0.25 ms) and
held-out global step perturbation prediction!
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

BIN = os.path.join(WORK, "sim_lif2d")
TMP_ROOT = os.path.join(WORK, "lif_runs")
OUT_PATH = os.path.join(RESULTS, "partD_lif2d.json")

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"


def run_lif(tag, args_list):
    d = os.path.join(TMP_ROOT, tag)
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d, exist_ok=True)
    t0 = time.time()
    res = subprocess.run([BIN] + args_list + ["--out", d], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"sim_lif2d failed ({tag}): {res.stderr}")
    print(f"[LIF {tag}] {time.time()-t0:.1f}s | {res.stderr.strip().splitlines()[-1]}", flush=True)
    return d


def analyze_lif(d):
    meta = json.load(open(os.path.join(d, "meta.json")))
    n_rec = meta["n_rec"]
    NE = meta["NE"]
    dt = meta["dt_rec_ms"]
    knames = meta["kern_names"]

    pop_A = np.fromfile(os.path.join(d, "pop_A.i32"), dtype=np.int32)
    sub_counts = np.fromfile(os.path.join(d, "sub_counts.i32"), dtype=np.int32).reshape(n_rec, 4)
    raster64 = np.fromfile(os.path.join(d, "raster64.u8"), dtype=np.uint8).reshape(n_rec, NE)
    tot_absI = np.fromfile(os.path.join(d, "tot_absI.f32"), dtype=np.float32)
    tot_netI = np.fromfile(os.path.join(d, "tot_netI.f32"), dtype=np.float32)
    spk_sum = np.fromfile(os.path.join(d, "spk_lfp_sum.f32"), dtype=np.float32).reshape(n_rec, 4)
    abs_sum = np.fromfile(os.path.join(d, "abs_lfp_sum.f32"), dtype=np.float32).reshape(n_rec, 4)
    net_sum = np.fromfile(os.path.join(d, "net_lfp_sum.f32"), dtype=np.float32).reshape(n_rec, 4)
    lfp_full = np.fromfile(os.path.join(d, "lfp_full.f32"), dtype=np.float32).reshape(3, 2, n_rec, NE)

    rec = {"meta": meta}

    # Spikes
    spk = {"pop_A": at.second_order_suite(pop_A.astype(np.float64), dt_ms=dt)}
    # Check CV_ISI across 64 recorded E neurons
    cvis = []
    for k in range(NE):
        ts = np.where(raster64[:, k] > 0)[0] * dt
        if len(ts) >= 10:
            isi = np.diff(ts)
            cvis.append(float(np.std(isi) / np.mean(isi)))
    spk["cv_isi_mean"] = float(np.mean(cvis)) if cvis else np.nan
    for idx, sz in enumerate(meta["sub_sizes"]):
        spk[f"sub_{sz}"] = at.second_order_suite(sub_counts[:, idx].astype(np.float64), dt_ms=dt)
    rc = raster64.sum(axis=1)
    spk["raster64"] = at.second_order_suite(rc.astype(np.float64), dt_ms=dt)
    s_sp, d_sp, p_sp = at.extract_avalanches_from_counts(rc, bin_factor=2)
    spk["raster64"]["aval_4ms"] = at.avalanche_metrics(s_sp, d_sp, p_sp, s_range=(2, 64), d_range=(2, 25))
    # Mean-ISI adaptive bin width on raster64
    mean_isi = (len(rc) * dt) / max(1.0, float(rc.sum()))
    bf_isi = max(1, int(round(mean_isi / dt)))
    s_i, d_i, p_i = at.extract_avalanches_from_counts(rc, bin_factor=bf_isi)
    spk["raster64"]["aval_meanISI"] = at.avalanche_metrics(s_i, d_i, p_i, s_range=(2, 64), d_range=(2, 25))
    spk["raster64"]["mean_isi_ms"] = mean_isi
    spk["raster64"]["pair_corr"], spk["raster64"]["nn_corr"] = at.pair_corr_stats(raster64.astype(np.float64))
    rec["spikes"] = spk

    # Total currents (ground truth f=1)
    rec["tot_absI"] = at.second_order_suite(tot_absI.astype(np.float64), dt_ms=dt)
    rec["tot_netI"] = at.second_order_suite(tot_netI.astype(np.float64), dt_ms=dt)

    # Continuous LFP across 3 biophysical proxies x 4 kernels x filters (none, bp_0.1_200, bp_4_40)
    lfp_cont = {}
    for lname, arr in [("spike_lfp", spk_sum), ("abs_curr", abs_sum), ("net_curr", net_sum)]:
        ld = {}
        for kid, kname in enumerate(knames):
            x = arr[:, kid].astype(np.float64)
            fd = {}
            for fn in ["none", "bp_0.1_200", "bp_4_40"]:
                xf = at.apply_filter_1d(x, fn, dt_ms=dt)
                fd[fn] = at.second_order_suite(xf, dt_ms=dt)
            ld[kname] = fd
        lfp_cont[lname] = ld
    rec["lfp_cont"] = lfp_cont

    # Thresholded LFP avalanches & pair correlations for no_overlap (fk=0) and unscreened_1r (fk=1)
    lfp_thr = {}
    lfp_pair = {}
    for ti, lname in enumerate(["spike_lfp", "abs_curr", "net_curr"]):
        td = {}
        pd = {}
        for fk, kname in enumerate(["no_overlap", "unscreened_1r"]):
            V = lfp_full[ti, fk].astype(np.float64)
            mc0, nn0 = at.pair_corr_stats(V)
            V_bp = at.apply_filter_1d(V, "bp_0.1_200", dt_ms=dt)
            mc1, nn1 = at.pair_corr_stats(V_bp)
            pd[kname] = dict(none_mean=mc0, none_nn=nn0, bp01_200_mean=mc1, bp01_200_nn=nn1)
            ev = at.lfp_to_events(V_bp, theta=3.0, method="peak_exc")
            ec = ev.sum(axis=1)
            ss, dd, pp = at.extract_avalanches_from_counts(ec, bin_factor=2)
            am = at.avalanche_metrics(ss, dd, pp, s_range=(2, 64), d_range=(2, 25))
            am["second_order"] = at.second_order_suite(ec.astype(np.float64), dt_ms=dt)
            am["ev_pair_corr"], am["ev_nn_corr"] = at.pair_corr_stats(ev.astype(np.float64))
            # Also 2SD check for net_curr/abs_curr
            ev2 = at.lfp_to_events(V_bp, theta=2.0, method="peak_exc")
            s2, d2, p2 = at.extract_avalanches_from_counts(ev2.sum(axis=1), bin_factor=2)
            td[kname] = {
                "bp01_200_3SD": am,
                "bp01_200_2SD": at.avalanche_metrics(s2, d2, p2, s_range=(2, 64), d_range=(2, 25)),
            }
        lfp_thr[lname] = td
        lfp_pair[lname] = pd
    rec["lfp_thr"] = lfp_thr
    rec["lfp_pair"] = lfp_pair

    # Perturbation
    if meta.get("run_perturb", 0):
        b_pre, b_on = meta["b_pre"], meta["b_on"]
        d_re = meta["d_rate_ext"]
        pt = {}
        for nm in ["p_A", "p_sub64", "p_abs_tot", "p_net_tot", "p_abs_1r", "p_net_1r", "p_spk_1r", "p_spk_no"]:
            tr = np.fromfile(os.path.join(d, f"{nm}.f64"), dtype=np.float64)
            pt[nm] = at.analyze_perturbation_trace(tr, b_pre, b_on, dt, dh=d_re)
            if nm in ("p_abs_1r", "p_net_1r", "p_spk_1r"):
                pad = np.full(2000, tr[:b_pre].mean())
                full_tr = np.concatenate([pad, tr])
                # Reproduce the archived, padded step diagnostic. The 0.1 Hz
                # high-pass transient extends into the response window.
                tr_bp = at.apply_filter_1d(full_tr, "bp_causal_0.1_200", dt_ms=dt,
                                           initial="zero")[2000:]
                pt[f"{nm}_bp01"] = at.analyze_perturbation_trace(tr_bp, b_pre, b_on, dt, dh=d_re)
        rec["perturb"] = pt
    return rec


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    os.makedirs(TMP_ROOT, exist_ok=True)
    # The default parameters match the archived Part D runs.
    configs_json = os.environ.get("LIF_CONFIGS", "")
    if configs_json:
        configs = json.loads(configs_json)
    else:
        configs = [
            # (tag, JE, g, rate_ext, dt, T_ms, n_trials, d_rate_ext)
            ("poisson_null", 0.0, 4.0, 620.0, 0.5, 100000, 60, 30.0),
            ("subcrit_g6.0", 0.5, 6.0, 660.0, 0.5, 100000, 60, 30.0),
            ("bal_g4.0", 0.5, 4.0, 600.0, 0.5, 100000, 60, 30.0),
            ("exc_g3.5", 0.5, 3.5, 580.0, 0.5, 100000, 60, 30.0),
            ("exc_g3.0", 0.5, 3.0, 555.0, 0.5, 100000, 60, 30.0),
            ("strong_g3.5", 0.8, 3.5, 550.0, 0.5, 100000, 60, 30.0),
            ("bal_g4.0_dt025", 0.5, 4.0, 600.0, 0.25, 60000, 0, 30.0),
        ]
    results = []
    for tag, JE, g, re, dt, T_ms, n_tr, d_re in configs:
        d = run_lif(tag, [
            "--Lg", "100", "--JE", str(JE), "--g", str(g), "--rate_ext", str(re),
            "--J_ext", "1.2", "--dt", str(dt), "--T_ms", str(T_ms), "--burn_ms", "2000",
            "--run_perturb", "1" if n_tr > 0 else "0", "--n_trials", str(max(1, n_tr)),
            "--d_rate_ext", str(d_re), "--seed", "101",
        ])
        rec = analyze_lif(d)
        rec["tag"] = tag
        results.append(rec)
        shutil.rmtree(d)
        with open(OUT_PATH, "w") as f:
            json.dump(results, f, indent=2)
    print(f"Saved {OUT_PATH} ({len(results)} runs)", flush=True)


if __name__ == "__main__":
    main()
