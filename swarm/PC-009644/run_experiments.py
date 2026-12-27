#!/usr/bin/env python3
"""Master runner for PC-009644 experiments on 1 CPU core.

Runs the C++ sim_branching simulator across:
  Part A: Main m-sweep (0.00, 0.85, 0.90, 0.95, 0.98, 0.99, 0.995) with multiple seeds
  Part B: Limiting cases (full-span array, dE sweep, low-rate 0.1 Hz isolated avalanches,
          quenched random-gas replica, bi-exponential degeneracy demo)
  Part C: Convergence tables (L = 10/20/40/60 mm, T = 25k..400k, dt = 1/2/4 ms)

Saves compact JSON summaries (and small selected plot/check arrays in NPZ) into
results/, and deletes large raw binary dumps in .tmp/PC-009644/
immediately after each run.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_transfer as at
import theory

from project_paths import RESULTS as OUT_ROOT, WORK

BIN = os.path.join(WORK, "sim_branching")
TMP_ROOT = os.path.join(WORK, "runs")

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"


def run_sim(tag, args_list):
    run_dir = os.path.join(TMP_ROOT, tag)
    if os.path.exists(run_dir):
        shutil.rmtree(run_dir)
    os.makedirs(run_dir, exist_ok=True)
    cmd = [BIN] + args_list + ["--out", run_dir]
    t0 = time.time()
    res = subprocess.run(cmd, capture_output=True, text=True)
    dt_wall = time.time() - t0
    if res.returncode != 0:
        print(f"[FAIL] {tag}: {res.stderr}", file=sys.stderr)
        raise RuntimeError(f"sim_branching failed for {tag}")
    print(f"[SIM {tag}] {dt_wall:.1f}s | {res.stderr.strip().splitlines()[-1]}", flush=True)
    return run_dir


def cleanup_run(run_dir):
    if os.path.exists(run_dir):
        shutil.rmtree(run_dir)


def analyze_single_run(run_dir, full_filter_sweep=False, save_traces=False):
    run = at.load_run(run_dir)
    meta = run["meta"]
    Lg = meta["Lg"]
    N = meta["N"]
    m = meta["m_target"]
    s_bar = meta["s_bar"]
    dt = meta["dt_ms"]
    NE = meta["NE"]
    ex, ey = run["ex"], run["ey"]
    kern_names = meta["kern_names"]
    full_kids = meta["full_kids"]

    rec = {"meta": meta}

    # 1. Spikes: ground-truth pop_A + nested subsampled counts + raster64
    spk = {}
    pop = run["pop_A"].astype(np.float64)
    spk["pop_A"] = at.second_order_suite(pop, dt_ms=dt)
    _, C_th, r_th = theory.exact_subsampled_spike_acf(Lg, m, s_bar, 1.0, max_lag=120, dt_ms=dt)
    spk["pop_A"]["th_var"] = float(C_th[0])
    spk["pop_A"]["th_mr_30"] = at.fit_mr_estimator(r_th, dt_ms=dt, k_min=1, k_max=30)["m_hat"]
    spk["pop_A"]["th_mr_80"] = at.fit_mr_estimator(r_th, dt_ms=dt, k_min=1, k_max=80)["m_hat"]
    spk["pop_A"]["th_mr_del15"] = at.fit_mr_estimator(r_th, dt_ms=dt, k_min=15, k_max=80)["m_hat"]
    spk["pop_A"]["th_tau_int"] = at.compute_tau_int(r_th, dt_ms=dt, k_max=120)

    # Also evaluate thresholded pop_A avalanches (mean + 0SD, mean + 1SD)
    # Wait: standard zero-bin on pop_A only works when rate is low (empty bins exist).
    s_p, d_p, pr_p = at.extract_avalanches_from_counts(run["pop_A"], bin_factor=1, threshold=0)
    spk["pop_A_aval_raw"] = at.avalanche_metrics(s_p, d_p, pr_p, s_range=(2, 200), d_range=(2, 60))
    thr_pop = int(round(np.mean(pop)))
    s_pt, d_pt, pr_pt = at.extract_avalanches_from_counts(run["pop_A"], bin_factor=1, threshold=thr_pop)
    spk["pop_A_aval_mean_thr"] = at.avalanche_metrics(s_pt, d_pt, pr_pt, s_range=(2, 200), d_range=(2, 60))

    for idx_s, sz in enumerate(meta["sub_sizes"]):
        f = sz / N
        sc = run["sub_counts"][:, idx_s].astype(np.float64)
        key = f"sub_{sz}"
        spk[key] = at.second_order_suite(sc, dt_ms=dt)
        _, C_th, r_th = theory.exact_subsampled_spike_acf(Lg, m, s_bar, f, max_lag=120, dt_ms=dt)
        spk[key]["f"] = f
        spk[key]["th_var"] = float(C_th[0])
        spk[key]["th_mr_30"] = at.fit_mr_estimator(r_th, dt_ms=dt, k_min=1, k_max=30)["m_hat"]
        spk[key]["th_mr_80"] = at.fit_mr_estimator(r_th, dt_ms=dt, k_min=1, k_max=80)["m_hat"]
        spk[key]["th_mr_del15"] = at.fit_mr_estimator(r_th, dt_ms=dt, k_min=15, k_max=80)["m_hat"]
        spk[key]["th_tau_int"] = at.compute_tau_int(r_th, dt_ms=dt, k_max=120)
        # Avalanches on subsampled count (bin 4 ms -> bin_factor = max(1, round(4/dt)))
        bf = max(1, int(round(4.0 / dt)))
        ss, dd, pp = at.extract_avalanches_from_counts(run["sub_counts"][:, idx_s], bin_factor=bf)
        spk[key]["aval_4ms"] = at.avalanche_metrics(ss, dd, pp, s_range=(2, max(64, min(200, sz))), d_range=(2, 30))

    if "raster64" in run:
        rc = run["raster64"].sum(axis=1)
        spk["raster64_grid"] = at.second_order_suite(rc.astype(np.float64), dt_ms=dt)
        mc, nnc = at.pair_corr_stats(run["raster64"].astype(np.float64))
        spk["raster64_grid"]["pair_corr"] = mc
        spk["raster64_grid"]["nn_corr"] = nnc
        bf = max(1, int(round(4.0 / dt)))
        ss, dd, pp = at.extract_avalanches_from_counts(rc, bin_factor=bf)
        spk["raster64_grid"]["aval_4ms"] = at.avalanche_metrics(ss, dd, pp, s_range=(2, 64), d_range=(2, 25))
        # Bin-width sweep for spikes at full_filter_sweep
        if full_filter_sweep:
            bs = {}
            for dt_bin in [2, 4, 8, 16]:
                bf2 = max(1, int(round(dt_bin / dt)))
                ss2, dd2, pp2 = at.extract_avalanches_from_counts(rc, bin_factor=bf2)
                bs[str(dt_bin)] = at.avalanche_metrics(ss2, dd2, pp2, s_range=(2, 64), d_range=(2, 25))
            spk["raster64_grid"]["aval_bins"] = bs
    rec["spikes"] = spk

    # 2. Continuous LFP across all 11 kernels (unfiltered + key filters) + linear covariance predictions
    lfp_cont = {}
    if full_filter_sweep:
        filt_list = ["none", "syn_5", "syn_10", "syn_20", "syn_40", "bp_0.1_200", "bp_1_100", "bp_4_40", "bp_30_100", "synbp_10_0.1_200"]
    else:
        filt_list = ["none", "syn_10", "syn_20", "bp_0.1_200", "bp_4_40", "synbp_10_0.1_200"]

    # Skip heavy 2D FFT for Lg > 400 unless key kernels (Lg=600 FFT takes ~0.05s, totally fine!)
    for kid, kname in enumerate(kern_names):
        x_raw = run["lfp_sum"][:, kid].astype(np.float64)
        kfn = theory.make_kernel_fn(kname, meta["dE_mm"], meta["d0_mm"])
        g_grid = None
        if meta["mode"] == "lattice":
            g_grid = theory.spatial_kernel_sum_grid(Lg, ex, ey, kfn, meta["dN_mm"])
        entry = {}
        for fn in filt_list:
            xf = at.apply_filter_1d(x_raw, fn, dt_ms=dt)
            st = at.second_order_suite(xf, dt_ms=dt)
            if g_grid is not None and fn in ("none", "syn_5", "syn_10", "syn_20", "syn_40", "bp_0.1_200", "bp_1_100", "bp_4_40", "bp_30_100", "synbp_10_0.1_200"):
                try:
                    if fn == "none":
                        _, Ct, rt = theory.exact_lfp_acf(Lg, m, s_bar, g_grid, max_lag=120, dt_ms=dt)
                    elif fn.startswith("syn_"):
                        ts = float(fn.split("_")[1])
                        _, Ct, rt = theory.exact_lfp_acf(Lg, m, s_bar, g_grid, max_lag=120, dt_ms=dt, tau_syn_ms=ts)
                    elif fn.startswith("bp_"):
                        _, fl, fh = fn.split("_")
                        _, Ct, rt = theory.exact_bandpass_acf(Lg, m, s_bar, g_grid, float(fl), float(fh), dt_ms=dt, max_lag=120)
                    elif fn.startswith("synbp_"):
                        _, ts, fl, fh = fn.split("_")
                        _, Ct, rt = theory.exact_bandpass_acf(Lg, m, s_bar, g_grid, float(fl), float(fh), dt_ms=dt, max_lag=120, tau_syn_ms=float(ts))
                    st["th_var"] = float(Ct[0])
                    st["th_acf_1"] = float(rt[1])
                    st["th_acf_15"] = float(rt[15])
                    st["th_mr_30"] = at.fit_mr_estimator(rt, dt_ms=dt, k_min=1, k_max=30)["m_hat"]
                    st["th_mr_80"] = at.fit_mr_estimator(rt, dt_ms=dt, k_min=1, k_max=80)["m_hat"]
                    st["th_mr_del15"] = at.fit_mr_estimator(rt, dt_ms=dt, k_min=15, k_max=80)["m_hat"]
                    st["th_tau_int"] = at.compute_tau_int(rt, dt_ms=dt, k_max=120)
                except Exception as e:
                    st["th_err"] = str(e)
            entry[fn] = st
        lfp_cont[kname] = entry
    rec["lfp_cont"] = lfp_cont

    # 3. Single-electrode continuous LFP check (mean across 4 central electrodes) + pair corr + thresholded LFP avalanches!
    lfp_thr = {}
    lfp_pair = {}
    lfp_single_e = {}
    if "lfp_full" in run:
        bf = max(1, int(round(4.0 / dt)))
        center_es = [27, 28, 35, 36]
        for fk, kid in enumerate(full_kids):
            kname = kern_names[kid]
            V = run["lfp_full"][fk].astype(np.float64)
            # Pair correlations unfiltered & bp_0.1_200
            mc0, nn0 = at.pair_corr_stats(V)
            V_bp = at.apply_filter_1d(V, "bp_0.1_200", dt_ms=dt)
            mc_bp, nn_bp = at.pair_corr_stats(V_bp)
            lfp_pair[kname] = dict(none_mean=mc0, none_nn=nn0, bp01_200_mean=mc_bp, bp01_200_nn=nn_bp,
                                   th_poisson_mean=meta["kern_pair_corr0"][kid], th_poisson_nn=meta["kern_diag_corr_nn"][kid])

            # Single-electrode MR (unfiltered, averaged across 4 central electrodes)
            mrs = []
            for e in center_es:
                a_e, _ = at.compute_acf(V[:, e], max_lag=80)
                mrs.append(at.fit_mr_estimator(a_e, dt_ms=dt, k_min=1, k_max=30)["m_hat"])
            lfp_single_e[kname] = dict(mr_30_mean=float(np.nanmean(mrs)))

            # Baseline thresholded LFP events (PMC9733887: bp_0.1_200, 3 SD, peak_exc, 4 ms bins)
            ev = at.lfp_to_events(V_bp, theta=3.0, method="peak_exc")
            ec = ev.sum(axis=1)
            ss, dd, pp = at.extract_avalanches_from_counts(ec, bin_factor=bf)
            d_base = at.avalanche_metrics(ss, dd, pp, s_range=(2, 64), d_range=(2, 25))
            d_base["second_order"] = at.second_order_suite(ec.astype(np.float64), dt_ms=dt)
            em, enn = at.pair_corr_stats(ev.astype(np.float64))
            d_base["ev_pair_corr"] = em
            d_base["ev_nn_corr"] = enn
            d_base["ev_rate_per_ch_hz"] = float(ev.mean() * (1000.0 / dt))
            k_res = {"bp_0.1_200__peak_exc__3.0__4ms": d_base}

            # Also unfiltered 3SD (isolates pure spatial overlap without bandpass!)
            ev_n = at.lfp_to_events(V, theta=3.0, method="peak_exc")
            ec_n = ev_n.sum(axis=1)
            ss_n, dd_n, pp_n = at.extract_avalanches_from_counts(ec_n, bin_factor=bf)
            d_none = at.avalanche_metrics(ss_n, dd_n, pp_n, s_range=(2, 64), d_range=(2, 25))
            d_none["second_order"] = at.second_order_suite(ec_n.astype(np.float64), dt_ms=dt)
            k_res["none__peak_exc__3.0__4ms"] = d_none

            if full_filter_sweep and kname in ("no_overlap", "screened_0.50", "screened_2.00", "unscreened_1r", "gauss_0.50"):
                # Filter sensitivity
                for fn in ["syn_10", "syn_20", "bp_1_100", "bp_4_40", "bp_30_100", "synbp_10_0.1_200"]:
                    Vf = at.apply_filter_1d(V, fn, dt_ms=dt)
                    evf = at.lfp_to_events(Vf, theta=3.0, method="peak_exc")
                    ecf = evf.sum(axis=1)
                    sf, df_, pf = at.extract_avalanches_from_counts(ecf, bin_factor=bf)
                    dm = at.avalanche_metrics(sf, df_, pf, s_range=(2, 64), d_range=(2, 25))
                    dm["second_order"] = at.second_order_suite(ecf.astype(np.float64), dt_ms=dt)
                    k_res[f"{fn}__peak_exc__3.0__4ms"] = dm
                # Threshold & method sensitivity on bp_0.1_200
                for th in [1.5, 2.0, 4.0]:
                    ev_t = at.lfp_to_events(V_bp, theta=th, method="peak_exc")
                    s_t, d_t, p_t = at.extract_avalanches_from_counts(ev_t.sum(axis=1), bin_factor=bf)
                    k_res[f"bp_0.1_200__peak_exc__{th}__4ms"] = at.avalanche_metrics(s_t, d_t, p_t, s_range=(2, 64), d_range=(2, 25))
                ev_c = at.lfp_to_events(V_bp, theta=3.0, method="thr_cross")
                s_c, d_c, p_c = at.extract_avalanches_from_counts(ev_c.sum(axis=1), bin_factor=bf)
                k_res["bp_0.1_200__thr_cross__3.0__4ms"] = at.avalanche_metrics(s_c, d_c, p_c, s_range=(2, 64), d_range=(2, 25))
                # Bin width sweep on bp_0.1_200 3SD peak_exc
                for dt_bin in [2, 8, 16]:
                    bf2 = max(1, int(round(dt_bin / dt)))
                    s_b, d_b, p_b = at.extract_avalanches_from_counts(ec, bin_factor=bf2)
                    k_res[f"bp_0.1_200__peak_exc__3.0__{dt_bin}ms"] = at.avalanche_metrics(s_b, d_b, p_b, s_range=(2, 64), d_range=(2, 25))
                # Also check mean-ISI adaptive bin width!
                mean_isi_ms = (len(ec) * dt) / max(1.0, float(ec.sum()))
                bf_isi = max(1, int(round(mean_isi_ms / dt)))
                s_i, d_i, p_i = at.extract_avalanches_from_counts(ec, bin_factor=bf_isi)
                di = at.avalanche_metrics(s_i, d_i, p_i, s_range=(2, 64), d_range=(2, 25))
                di["mean_isi_ms"] = mean_isi_ms
                di["bf_isi"] = bf_isi
                k_res["bp_0.1_200__peak_exc__3.0__meanISI"] = di
            lfp_thr[kname] = k_res

    rec["lfp_pair"] = lfp_pair
    rec["lfp_single_e"] = lfp_single_e
    rec["lfp_thr"] = lfp_thr

    # 4. Held-out perturbation analysis
    if meta.get("run_perturb", 0):
        Tp = meta["T_pre"]
        Ton = meta["T_on"]
        dh = meta["dh_glob"]
        pt = {}
        pt["glob_pop_A"] = at.analyze_perturbation_trace(run["p_glob_A"], Tp, Ton, dt, dh=dh)
        pt["glob_sub64"] = at.analyze_perturbation_trace(run["p_glob_sub64"], Tp, Ton, dt, dh=dh)
        pt["glob_sub640"] = at.analyze_perturbation_trace(run["p_glob_sub640"], Tp, Ton, dt, dh=dh)
        for kid, kname in enumerate(kern_names):
            tr_raw = run["p_glob_lfp_sum"][:, kid]
            pt[f"glob_lfp_none_{kname}"] = at.analyze_perturbation_trace(tr_raw, Tp, Ton, dt, dh=dh)
            if kname in ("no_overlap", "screened_0.50", "unscreened_1r"):
                # Causal synaptic and bandpass on perturbation response! (pad pre-baseline smoothly)
                pad = np.full(2000, tr_raw[:Tp].mean())
                full_tr = np.concatenate([pad, tr_raw])
                tr_syn = at.apply_filter_1d(full_tr, "syn_20", dt_ms=dt)[2000:]
                pt[f"glob_lfp_syn20_{kname}"] = at.analyze_perturbation_trace(tr_syn, Tp, Ton, dt, dh=dh)
                # Causal bandpass (real hardware AC coupling!)
                tr_bp = at.apply_filter_1d(full_tr, "bp_causal_0.1_200", dt_ms=dt)[2000:]
                pt[f"glob_lfp_bp01_{kname}"] = at.analyze_perturbation_trace(tr_bp, Tp, Ton, dt, dh=dh)
                tr_bp1 = at.apply_filter_1d(full_tr, "bp_causal_1_100", dt_ms=dt)[2000:]
                pt[f"glob_lfp_bp1_{kname}"] = at.analyze_perturbation_trace(tr_bp1, Tp, Ton, dt, dh=dh)
                tr_bp4 = at.apply_filter_1d(full_tr, "bp_causal_4_40", dt_ms=dt)[2000:]
                pt[f"glob_lfp_bp4_{kname}"] = at.analyze_perturbation_trace(tr_bp4, Tp, Ton, dt, dh=dh)

        # Localized Gaussian pulse spatial spread analysis
        cx = 0.5 * (ex[0] + ex[-1])
        cy = 0.5 * (ey[0] + ey[-1])
        r_elec = np.sqrt((ex - cx) ** 2 + (ey - cy) ** 2)
        p_loc_A = run["p_loc_A"]
        base_A = np.mean(p_loc_A[:Tp])
        dA = p_loc_A - base_A
        late_dA = float(np.mean(dA[Tp + Ton // 2:Tp + Ton]))
        late_r2_tot = float(np.mean(run["p_loc_r2"][Tp + Ton // 2:Tp + Ton]))
        base_r2_tot = float(np.mean(run["p_loc_r2"][:Tp]))
        rms_spread = float(np.sqrt(max(0.0, (late_r2_tot - base_r2_tot) / max(late_dA, 1e-6))))
        # Exact analytical steady-state variance <r^2> of 2D Gaussian pulse + branching diffusion:
        #   <r^2> = 2 * w_stim^2 + 2 * sigma^2 * m / (1 - m)
        th_rms = float(np.sqrt(2.0 * 0.2 ** 2 + 2.0 * (meta["sigma_mm"] ** 2) * m / max(1e-6, 1.0 - m)))
        pt["loc_pop_A"] = dict(late_dA=late_dA, rms_spread_mm=rms_spread, th_rms_spread_mm=th_rms)
        # Electrode-space apparent RMS spread for each full kernel
        loc_rms = {}
        for fk, kid in enumerate(full_kids):
            kname = kern_names[kid]
            E = run["p_loc_lfp_e"][fk]  # (Tp_tot, NE)
            eb = E[:Tp].mean(axis=0)
            de = np.maximum(0.0, E[Tp + Ton // 2:Tp + Ton].mean(axis=0) - eb)
            sde = de.sum()
            if sde > 1e-9:
                loc_rms[kname] = float(np.sqrt(np.sum(de * r_elec ** 2) / sde))
            else:
                loc_rms[kname] = np.nan
        pt["loc_lfp_rms_mm"] = loc_rms
        rec["perturb"] = pt

        if save_traces:
            os.makedirs(OUT_ROOT, exist_ok=True)
            np.savez_compressed(
                os.path.join(OUT_ROOT, f"traces_m{m:.3f}.npz"),
                ex=ex, ey=ey,
                p_glob_A=run["p_glob_A"],
                p_glob_sub64=run["p_glob_sub64"],
                p_glob_lfp_sum=run["p_glob_lfp_sum"],
                p_loc_A=run["p_loc_A"],
                p_loc_lfp_e=run["p_loc_lfp_e"],
            )

    return rec


def length_convergence():
    """Filter and detect on each full run, then analyze five nested prefixes."""
    # C2: Simulation length T convergence (single T=400k run sliced!)
    c2 = []
    for m in [0.95, 0.99]:
        tag = f"C2_T400k_m{m:.2f}"
        rdir = run_sim(tag, [
            "--mode", "lattice", "--Lg", "200", "--m", str(m),
            "--T", "400000", "--burn", "5000", "--run_perturb", "0", "--seed", "801",
            "--save_kernels_idx", "7",  # only the unscreened 1/r channels are needed
        ])
        run = at.load_run(rdir)
        meta = run["meta"]
        kid_1r = meta["kern_names"].index("unscreened_1r")
        fk_1r = meta["full_kids"].index(kid_1r)
        V_1r_bp = at.apply_filter_1d(run["lfp_full"][fk_1r].astype(np.float64), "bp_0.1_200", dt_ms=2.0)
        ev_1r = at.lfp_to_events(V_1r_bp, theta=3.0, method="peak_exc").sum(axis=1)
        rc = run["raster64"].sum(axis=1)
        for T_sub in [25000, 50000, 100000, 200000, 400000]:
            pop_s = run["pop_A"][:T_sub].astype(np.float64)
            sub64_s = run["sub_counts"][:T_sub, 0].astype(np.float64)
            lfp_s = run["lfp_sum"][:T_sub, kid_1r].astype(np.float64)
            # Preserve the original C2/C3 causal-filter startup for this MR column.
            lfp_syn = at.apply_filter_1d(lfp_s, "syn_20", dt_ms=2.0, initial="zero")
            s_sp, d_sp, p_sp = at.extract_avalanches_from_counts(rc[:T_sub], bin_factor=2)
            s_lf, d_lf, p_lf = at.extract_avalanches_from_counts(ev_1r[:T_sub], bin_factor=2)
            # Retain the ingredients of both predictions for independent checks.
            fields = ("alpha", "tau", "gamma_fit", "gamma_pred", "dcc", "n_gamma_D", "n_aval")
            sp = at.avalanche_metrics(s_sp, d_sp, p_sp)
            lf = at.avalanche_metrics(s_lf, d_lf, p_lf)
            c2.append(dict(
                m=m, seed=meta["seed"], T_steps=T_sub, T_sec=T_sub * 0.002,
                pop_mr30=at.second_order_suite(pop_s, dt_ms=2.0)["mr_m_30"],
                sub64_mr30=at.second_order_suite(sub64_s, dt_ms=2.0)["mr_m_30"],
                lfp1r_none_mr30=at.second_order_suite(lfp_s, dt_ms=2.0)["mr_m_30"],
                lfp1r_syn20_mr30=at.second_order_suite(lfp_syn, dt_ms=2.0)["mr_m_30"],
                lfp1r_none_dfa_long=at.second_order_suite(lfp_s, dt_ms=2.0)["dfa_long"],
                **{f"spk_aval_{key}": sp.get(key) for key in fields},
                **{f"lfp_aval_{key}": lf.get(key) for key in fields},
            ))
        cleanup_run(rdir)
    return c2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["A", "B", "C", "C2", "all"], default="all")
    args = ap.parse_args()
    os.makedirs(OUT_ROOT, exist_ok=True)
    os.makedirs(TMP_ROOT, exist_ok=True)

    if args.part == "C2":
        # Refresh only the length study in an existing set of compact results.
        path = os.path.join(OUT_ROOT, "partC_convergence.json")
        with open(path) as f:
            results_C = json.load(f)
        results_C["T_conv"] = length_convergence()
        with open(path, "w") as f:
            json.dump(results_C, f, indent=2)
        return

    if args.part in ("A", "all"):
        print("\n================ PART A: MAIN m-SWEEP ================", flush=True)
        ms_cfg = [
            (0.00, [11, 12, 13], 300, 300, True),
            (0.85, [21, 22],     300, 300, False),
            (0.90, [31, 32],     300, 300, False),
            (0.95, [41, 42, 43], 300, 300, True),
            (0.98, [51, 52],     400, 400, False),
            (0.99, [61, 62, 63], 500, 500, True),
            (0.995,[71, 72],     600, 600, False),
        ]
        results_A = []
        for m, seeds, Ton, Toff, full_sw in ms_cfg:
            for si, sd in enumerate(seeds):
                tag = f"A_m{m:.3f}_s{sd}"
                rdir = run_sim(tag, [
                    "--mode", "lattice", "--Lg", "200", "--m", str(m),
                    "--rate", "1.0", "--dt", "2.0", "--T", "150000", "--burn", "5000",
                    "--n_trials", "120", "--T_pre", "100", "--T_on", str(Ton), "--T_off", str(Toff),
                    "--dh", "-1", "--seed", str(sd),
                ])
                rec = analyze_single_run(rdir, full_filter_sweep=(full_sw and si == 0),
                                         save_traces=(si == 0 and m in (0.90, 0.95, 0.99)))
                rec["tag"] = tag
                results_A.append(rec)
                cleanup_run(rdir)
                # Incremental save!
                with open(os.path.join(OUT_ROOT, "partA_msweep.json"), "w") as f:
                    json.dump(results_A, f, indent=2)
        print(f"Saved partA_msweep.json ({len(results_A)} runs)", flush=True)

    if args.part in ("B", "all"):
        print("\n================ PART B: LIMITING CASES & CONTROLS ================", flush=True)
        results_B = {}

        # B1: full-span array (dE = L/8 = 2.5 mm)
        b1 = []
        for m in [0.00, 0.95, 0.99]:
            tag = f"B1_fullspan_m{m:.2f}"
            rdir = run_sim(tag, [
                "--mode", "lattice", "--Lg", "200", "--m", str(m), "--array_span", "full",
                "--T", "120000", "--burn", "5000", "--n_trials", "80", "--dh", "-1", "--seed", "201",
            ])
            b1.append(analyze_single_run(rdir, full_filter_sweep=False))
            cleanup_run(rdir)
        results_B["full_span"] = b1

        # B2: electrode spacing dE sweep
        b2 = []
        for m in [0.00, 0.95]:
            for dE in [0.2, 0.5, 1.0, 2.0]:
                tag = f"B2_dE{dE:.1f}_m{m:.2f}"
                rdir = run_sim(tag, [
                    "--mode", "lattice", "--Lg", "200", "--m", str(m), "--dE", str(dE),
                    "--T", "100000", "--burn", "5000", "--run_perturb", "0", "--seed", "301",
                ])
                b2.append(analyze_single_run(rdir, full_filter_sweep=False))
                cleanup_run(rdir)
        results_B["dE_sweep"] = b2

        # B3: low-drive isolated avalanches (rate = 0.1 Hz)
        b3 = []
        for m in [0.00, 0.90, 0.95, 0.99]:
            tag = f"B3_lowrate_m{m:.2f}"
            rdir = run_sim(tag, [
                "--mode", "lattice", "--Lg", "200", "--m", str(m), "--rate", "0.1",
                "--T", "250000", "--burn", "5000", "--run_perturb", "0", "--seed", "401",
            ])
            b3.append(analyze_single_run(rdir, full_filter_sweep=False))
            cleanup_run(rdir)
        results_B["low_rate"] = b3

        # B4: random-position control with fixed neighborhoods (N=40k, target K=1000)
        b4 = []
        for m in [0.00, 0.95, 0.99]:
            tag = f"B4_quenched_m{m:.2f}"
            rdir = run_sim(tag, [
                "--mode", "quenched_rg", "--Lg", "200", "--m", str(m), "--K_rg", "1000",
                "--T", "100000", "--burn", "5000", "--n_trials", "60", "--dh", "-1", "--seed", "501",
            ])
            b4.append(analyze_single_run(rdir, full_filter_sweep=False))
            cleanup_run(rdir)
        results_B["quenched_rg"] = b4

        # B5: bi-exponential (m, a) <-> (a, m) permutation degeneracy test!
        # Pole pair: {p1, p2} = {0.90, exp(-2/10)=0.81873075}
        # Run 1: m = 0.90, filter = syn_10  (a = 0.81873075)
        # Run 2: m = 0.81873075, filter = syn_18.98244 (a = 0.90)
        p_slow, p_fast = 0.90, float(np.exp(-2.0 / 10.0))
        tau_slow_ms = -2.0 / np.log(p_slow)
        b5 = {}
        for label, m_v, tau_v in [("m_slow__syn_fast", p_slow, 10.0), ("m_fast__syn_slow", p_fast, tau_slow_ms)]:
            tag = f"B5_{label}"
            rdir = run_sim(tag, [
                "--mode", "lattice", "--Lg", "200", "--m", f"{m_v:.6f}",
                "--T", "200000", "--burn", "5000", "--run_perturb", "0", "--save_raster", "0", "--save_lfp", "0",
                "--seed", "601",
            ])
            run = at.load_run(rdir)
            pop = run["pop_A"].astype(np.float64)
            kid_1r = run["meta"]["kern_names"].index("unscreened_1r")
            lfp_raw = run["lfp_sum"][:, kid_1r].astype(np.float64)
            lfp_f = at.apply_filter_1d(lfp_raw, f"syn_{tau_v:.6f}", dt_ms=2.0)
            acf_lfp, _ = at.compute_acf(lfp_f, max_lag=60)
            # Spike-to-LFP cross-correlation at lags -20..+20 (negative lag = LFP leads; positive = spike leads!)
            sp_c = pop - pop.mean()
            lf_c = lfp_f - lfp_f.mean()
            denom = np.sqrt(np.dot(sp_c, sp_c) * np.dot(lf_c, lf_c))
            xcorr = {}
            for lag in [-20, -15, -10, -5, -2, -1, 0, 1, 2, 5, 10, 15, 20]:
                if lag >= 0:
                    xcorr[str(lag)] = float(np.dot(sp_c[:len(sp_c)-lag], lf_c[lag:]) / denom)
                else:
                    L_ = -lag
                    xcorr[str(lag)] = float(np.dot(sp_c[L_:], lf_c[:len(lf_c)-L_]) / denom)
            b5[label] = dict(
                m=m_v, tau_syn_ms=tau_v, a=float(np.exp(-2.0/tau_v)),
                lfp_acf_lags=[float(acf_lfp[k]) for k in [0, 1, 2, 5, 10, 15, 20, 30, 40]],
                lfp_mr_30=at.fit_mr_estimator(acf_lfp, dt_ms=2.0, k_min=1, k_max=30)["m_hat"],
                lfp_biexp=at.fit_biexp_mr(acf_lfp, dt_ms=2.0, k_min=1, k_max=60),
                spike_lfp_xcorr=xcorr,
            )
            cleanup_run(rdir)
        results_B["biexp_degeneracy"] = b5

        with open(os.path.join(OUT_ROOT, "partB_controls.json"), "w") as f:
            json.dump(results_B, f, indent=2)
        print("Saved partB_controls.json", flush=True)

    if args.part in ("C", "all"):
        print("\n================ PART C: CONVERGENCE TABLES ================", flush=True)
        results_C = {}

        # C1: System size L convergence (Lg = 100, 200, 400, 600 => L = 10, 20, 40, 60 mm!)
        c1 = []
        for m in [0.95, 0.99]:
            for Lg, T_s, n_tr in [(100, 100000, 80), (200, 100000, 80), (400, 80000, 40), (600, 50000, 0)]:
                tag = f"C1_Lg{Lg}_m{m:.2f}"
                rdir = run_sim(tag, [
                    "--mode", "lattice", "--Lg", str(Lg), "--m", str(m),
                    "--T", str(T_s), "--burn", "5000", "--run_perturb", "1" if n_tr > 0 else "0",
                    "--n_trials", str(max(1, n_tr)), "--dh", "-1", "--seed", "701",
                ])
                c1.append(analyze_single_run(rdir, full_filter_sweep=False))
                cleanup_run(rdir)
                with open(os.path.join(OUT_ROOT, "partC_convergence.json"), "w") as f:
                    json.dump({"L_conv": c1}, f, indent=2)
        results_C["L_conv"] = c1

        results_C["T_conv"] = length_convergence()


        # C3: Time step dt convergence holding tau_net = 40 ms and tau_syn = 20 ms fixed!
        c3 = []
        tau_net_phys = 40.0
        for dt_ms in [1.0, 2.0, 4.0]:
            m_dt = float(np.exp(-dt_ms / tau_net_phys))
            T_steps = int(round(200000.0 / dt_ms)) # 200 s physical
            tag = f"C3_dt{dt_ms:.1f}"
            rdir = run_sim(tag, [
                "--mode", "lattice", "--Lg", "200", "--m", f"{m_dt:.6f}",
                "--rate", "1.0", "--dt", str(dt_ms), "--T", str(T_steps), "--burn", str(int(5000 / dt_ms)),
                "--run_perturb", "0", "--seed", "901",
            ])
            run = at.load_run(rdir)
            meta = run["meta"]
            kid_1r = meta["kern_names"].index("unscreened_1r")
            pop_s = run["pop_A"].astype(np.float64)
            lfp_s = run["lfp_sum"][:, kid_1r].astype(np.float64)
            lfp_syn = at.apply_filter_1d(lfp_s, "syn_20", dt_ms=dt_ms, initial="zero")
            # Fit MR over physical lag window 4..60 ms!
            k_min = max(1, int(round(4.0 / dt_ms)))
            k_max = int(round(60.0 / dt_ms))
            def mr_phys(x):
                ac, _ = at.compute_acf(x, max_lag=k_max + 5)
                return at.fit_mr_estimator(ac, dt_ms=dt_ms, k_min=k_min, k_max=k_max)
            mp = mr_phys(pop_s)
            ml = mr_phys(lfp_s)
            msyn = mr_phys(lfp_syn)
            # Theoretical syn20 MR over same physical lag window
            kfn = theory.make_kernel_fn("unscreened_1r", meta["dE_mm"], meta["d0_mm"])
            g = theory.spatial_kernel_sum_grid(meta["Lg"], run["ex"], run["ey"], kfn, meta["dN_mm"])
            _, _, r_th = theory.exact_lfp_acf(meta["Lg"], m_dt, meta["s_bar"], g, max_lag=k_max + 5, dt_ms=dt_ms, tau_syn_ms=20.0)
            mth = at.fit_mr_estimator(r_th, dt_ms=dt_ms, k_min=k_min, k_max=k_max)
            c3.append(dict(
                dt_ms=dt_ms, m_dt=m_dt, tau_net_phys=tau_net_phys, T_steps=T_steps,
                pop_tau_ms=mp["tau_ms"], lfp1r_none_tau_ms=ml["tau_ms"],
                lfp1r_syn20_tau_ms=msyn["tau_ms"], th_lfp1r_syn20_tau_ms=mth["tau_ms"],
                pop_mr_m=mp["m_hat"], lfp1r_none_mr_m=ml["m_hat"], lfp1r_syn20_mr_m=msyn["m_hat"],
            ))
            cleanup_run(rdir)
        results_C["dt_conv"] = c3

        with open(os.path.join(OUT_ROOT, "partC_convergence.json"), "w") as f:
            json.dump(results_C, f, indent=2)
        print("Saved partC_convergence.json", flush=True)


if __name__ == "__main__":
    main()
