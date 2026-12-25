#!/usr/bin/env python3
"""Deep-dive verification & mechanism suite for PC-002132:
1. dt convergence (0.1, 0.05, 0.025, 0.0125 ms) & jitter=0 vs 1 on SI_slow_c400_g5_e080_J04
2. Fixed-eps vs fixed-C and shot-noise check (g=6.0, eta=0.75, J=0.4, maxRe=1.171*)
3. Canonical Fig 8D N=32000 dt-refinement (dt=0.015 vs 0.025)
4. Sampling fraction f sensitivity & bin-width multiplier sensitivity
5. Multi-seed (5 seeds) error bars at N=16000 for star SI_slow regime
6. Perturbation relaxation times (deep SI vs near-boundary vs AI)
7. High-resolution waveform + slow-rate vs time-varying-Poisson vs LIF decomposition
   + pure-flank (excluding bump) vs full-range crackling test + P(S|T) collapse + shape collapse
   at N=32000, N=64000, and N=128000 (one factor of 2 beyond N=64000!)
"""
import json
import os
import sys
import numpy as np

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, "data")
sys.path.insert(0, DIR)
import run_experiments as rexp
import avalanche_stats as avs
import analyze_runs as ar
import exact_theory as et


def waveform_and_decomposition(prefix, meta, n_bins_phase=40, seed=0):
    """Extract cycle-averaged firing-rate waveform, compare LIF vs time-varying inhomogeneous Poisson
    vs constant-rate slow-rate mixture drawn from the exact empirical rho(lambda), test flank-only
    vs full-range crackling relation, test P(S|T) scaling, and compute avalanche shape collapse!
    """
    pop = np.fromfile(prefix + "_pop_all.bin", dtype=np.uint32).astype(np.float64)
    dt_pop = meta["dt_pop"]
    avS = np.fromfile(prefix + "_avS.bin", dtype=np.int32)
    avT = np.fromfile(prefix + "_avT.bin", dtype=np.int32)
    spks = np.fromfile(prefix + "_rec_spikes.bin", dtype=np.float64)
    lam_ts = pop / max(1e-12, float(np.mean(pop)))

    # 1. Peak oscillation frequency and empirical rate distribution
    pa = ar.analyze_psd_and_ac(pop, dt_pop)
    f0 = pa.get("f_peak_hz", 22.0)

    # 2. Pure constant-rate slow-rate mixture from empirical lam_ts (ignores intra-avalanche variation!)
    rng = np.random.default_rng(seed)
    p0 = np.exp(-lam_ts)
    p1 = 1.0 - p0
    starts = p0 * p1
    probs = starts / np.sum(starts)
    n_mc = min(200000, max(50000, len(avS) * 4))
    idx = rng.choice(len(lam_ts), size=n_mc, p=probs)
    ls = lam_ts[idx]
    p0s = np.exp(-ls)
    T_sr = rng.geometric(np.clip(p0s, 1e-12, 1.0))
    mu_x = np.where(ls > 1e-6, ls / np.maximum(1e-12, 1.0 - p0s), 1.0)
    var_x = np.where(ls > 1e-6, mu_x * (1.0 + ls - mu_x), 0.0)
    S_sr = np.empty(n_mc, dtype=np.int32)
    fast = (T_sr >= 15) & (T_sr * mu_x >= 60)
    S_sr[fast] = np.maximum(T_sr[fast], np.round(rng.normal(T_sr[fast] * mu_x[fast],
                                                          np.sqrt(np.maximum(1e-9, T_sr[fast] * var_x[fast]))))).astype(np.int32)
    for i in np.where(~fast)[0]:
        li, Ti = float(ls[i]), int(T_sr[i])
        if li < 1e-4:
            S_sr[i] = Ti
        else:
            tot = 0; rem = Ti
            while rem > 0:
                x = rng.poisson(li, size=max(4, int(rem / max(0.05, 1.0 - np.exp(-li)) + 3)))
                pos = x[x > 0]
                take = min(rem, len(pos))
                tot += int(np.sum(pos[:take]))
                rem -= take
            S_sr[i] = tot

    # 3. Full time-varying inhomogeneous Poisson surrogate at exact dt_pop resolution!
    scale = meta["n_rec"] / float(meta["N"])
    S_tv, T_tv, dt_tv = avs.inhomogeneous_poisson_surrogate(pop * scale, dt_pop, seed=seed + 11)

    # 4. Separate flank vs coherent-burst peak (locate local minimum of log-binned PDF above x=5!)
    def find_dip_and_peak(arr, x_lo=5):
        c, pdf, mc, sl = avs.local_log_slope(arr, n_bins=20)
        c = np.array(c); pdf = np.array(pdf); mc = np.array(mc); sl = np.array(sl)
        # Find where slope first turns negative (entering burst peak!)
        neg = np.where((mc >= x_lo) & (sl < 0.0))[0]
        if len(neg) == 0:
            return {"has_bump": False, "dip_x": None, "peak_x": None, "centers": c.tolist(), "pdf": pdf.tolist()}
        i_dip = int(neg[0])
        dip_x = float(c[i_dip])
        # Peak is local max after dip
        after = np.where(c >= dip_x)[0]
        peak_x = float(c[after[int(np.argmax(pdf[after]))]]) if len(after) > 0 else None
        return {"has_bump": True, "dip_x": dip_x, "peak_x": peak_x, "centers": c.tolist(), "pdf": pdf.tolist()}

    bump_S = find_dip_and_peak(avS, x_lo=6)
    bump_T = find_dip_and_peak(avT, x_lo=3)

    # 5. Pure-flank crackling test (strictly BELOW the bump dip!) vs full-range crackling test
    t_dip = int(round(bump_T["dip_x"])) if bump_T["has_bump"] else int(np.percentile(avT, 95))
    t_q995 = int(np.percentile(avT, 99.5))
    crk_flank = avs.crackling_test(avS, avT, t_min=2, t_max=max(8, min(t_dip, t_q995)), min_cnt=20, n_boot=250, seed=seed)
    crk_full = avs.crackling_test(avS, avT, t_min=2, t_max=max(10, t_q995), min_cnt=20, n_boot=250, seed=seed)
    crk_sr = avs.crackling_test(S_sr, T_sr, t_min=2, t_max=max(10, min(t_q995, int(np.percentile(T_sr, 99.5)))), min_cnt=20, n_boot=200, seed=seed)
    crk_tv = avs.crackling_test(S_tv, T_tv, t_min=2, t_max=max(10, min(t_q995, int(np.percentile(T_tv, 99.5)))), min_cnt=20, n_boot=200, seed=seed)

    # Pure-flank discrete PL fits (on [2, dip_x]) with Vuong LLR vs Exp and LogNorm!
    s_dip = int(round(bump_S["dip_x"])) if bump_S["has_bump"] else int(np.percentile(avS, 95))
    flank_S = avs.compare_distributions(avS, xmin=2, xmax=max(10, s_dip))
    flank_T = avs.compare_distributions(avT, xmin=2, xmax=max(6, t_dip))
    # Also check strict-KS window [2, s_dip] vs pure-flank slope of S_sr and S_tv!
    sr_flank_S = avs.fit_discrete_pl(S_sr, xmin=2, xmax=max(10, s_dip))
    tv_flank_S = avs.fit_discrete_pl(S_tv, xmin=2, xmax=max(10, s_dip))
    sr_flank_T = avs.fit_discrete_pl(T_sr, xmin=2, xmax=max(6, t_dip))
    tv_flank_T = avs.fit_discrete_pl(T_tv, xmin=2, xmax=max(6, t_dip))

    # 6. Conditional distribution P(S|T) collapse (Chan, Kok, Ching PRX Life 2025 Eq. 23)
    # Test if (S / <S|T>) collapses across T in [5, 10, 20, 40] (where cnt >= 40)
    pst_summary = {}
    for T_tgt in [4, 8, 16, 32, 64]:
        # allow +-10% window for large T
        lo = T_tgt if T_tgt <= 10 else int(round(T_tgt * 0.9))
        hi = T_tgt if T_tgt <= 10 else int(round(T_tgt * 1.1))
        sel = avS[(avT >= lo) & (avT <= hi)].astype(np.float64)
        if len(sel) >= 40:
            mu = float(np.mean(sel)); sd = float(np.std(sel, ddof=1))
            pst_summary[str(T_tgt)] = {
                "n": int(len(sel)), "mean": mu, "cv": sd / mu,
                "skew": float(np.mean(((sel - mu) / (sd + 1e-12)) ** 3)),
                "q10_norm": float(np.percentile(sel / mu, 10)),
                "q50_norm": float(np.percentile(sel / mu, 50)),
                "q90_norm": float(np.percentile(sel / mu, 90)),
            }

    # 7. Shape collapse across T in [8, min(50, q99)]
    t_q99 = int(np.percentile(avT, 99))
    sc_full = ar.shape_collapse_error(spks, meta["dt_bin"], T_range=(8, max(16, min(50, t_q99))))
    sc_flank = ar.shape_collapse_error(spks, meta["dt_bin"], T_range=(5, max(12, min(t_dip, t_q99))))

    # 8. Cycle-averaged burst profile via phase from peak-frequency bandpass/argmax
    # Compute autocorrelation-aligned burst template (average 200 ms centered on local rate maxima)
    win_half = int(round(40.0 / dt_pop))
    # Smooth pop with 1 ms Gaussian kernel to find burst peaks
    ker_x = np.arange(-int(3 / dt_pop), int(3 / dt_pop) + 1) * dt_pop
    ker = np.exp(-0.5 * (ker_x / 1.0) ** 2); ker /= ker.sum()
    sm = np.convolve(lam_ts, ker, mode="same")
    thresh = np.percentile(sm, 90)
    peaks = []
    min_sep = int(round(25.0 / dt_pop))
    i = win_half
    while i < len(sm) - win_half:
        if sm[i] >= thresh and sm[i] == np.max(sm[i - 5:i + 6]):
            peaks.append(i)
            i += min_sep
        else:
            i += 1
    if len(peaks) >= 10:
        segs = np.array([lam_ts[p - win_half:p + win_half + 1] for p in peaks[:200]])
        tmpl = np.mean(segs, axis=0)
        tmpl_t = np.arange(-win_half, win_half + 1) * dt_pop
        tmpl_out = {"t_ms": tmpl_t[::2].tolist(), "lam": tmpl[::2].tolist(), "n_peaks": int(len(peaks[:200]))}
    else:
        tmpl_out = {}

    # Strip huge T_vals except for crk_full & crk_tv & crk_sr
    for d in [crk_flank]:
        d.pop("T_vals", None); d.pop("mean_S", None); d.pop("cnt_S", None)

    return {
        "meta": meta, "psd": pa,
        "bump_S": bump_S, "bump_T": bump_T,
        "flank_S_fit": flank_S, "flank_T_fit": flank_T,
        "sr_flank_S": sr_flank_S, "tv_flank_S": tv_flank_S,
        "sr_flank_T": sr_flank_T, "tv_flank_T": tv_flank_T,
        "crk_flank": crk_flank, "crk_full": crk_full,
        "crk_slow_rate_const": crk_sr, "crk_time_varying_poisson": crk_tv,
        "P_S_given_T": pst_summary,
        "shape_collapse_full": sc_full, "shape_collapse_flank": sc_flank,
        "burst_template": tmpl_out,
        "surr_hist": {
            "S_sr": avs.local_log_slope(S_sr, 18),
            "S_tv": avs.local_log_slope(S_tv, 18),
            "T_sr": avs.local_log_slope(T_sr, 16),
            "T_tv": avs.local_log_slope(T_tv, 16),
        },
        "real_hist": {
            "S": avs.local_log_slope(avS, 18),
            "T": avs.local_log_slope(avT, 16),
        },
        "rate_quantiles": {
            "q05": float(np.percentile(lam_ts, 5)), "q50": float(np.percentile(lam_ts, 50)),
            "q95": float(np.percentile(lam_ts, 95)), "q99": float(np.percentile(lam_ts, 99)),
            "max": float(np.max(lam_ts)), "cv": float(np.std(lam_ts)),
            "frac_zero": float(np.mean(pop == 0)),
        },
    }


def main():
    rexp.compile_sim()
    out = {}

    # 1. Exact waveform + slow-rate vs TV-Poisson decomposition at N=32000 & N=64000 (+ N=128000!)
    print("=== 1. Mechanism Decomposition (J=0.4, g=5.0, eta=0.80, D=1.8, CE=400, f=0.02) ===")
    decomp = []
    for N, T_rec, dt in [(16000, 14000, 0.025), (32000, 10000, 0.025), (64000, 8000, 0.015)]:
        tag = f"dd_j04_N{N}"
        prefix, meta = rexp.run_sim(tag, N=N, CE=400, g=5.0, eta=0.80, J=0.4, D=1.8,
                                    dt=dt, T_warm=2500, T_rec=T_rec, frac=0.02, seed=1,
                                    dt_pop=0.1, save_pop=1, save_spikes=1, jitter=1)
        res = waveform_and_decomposition(prefix, meta, seed=1)
        rexp.cleanup_prefix(prefix)
        decomp.append(res)
        cf = res["crk_full"]; cfl = res["crk_flank"]
        csr = res["crk_slow_rate_const"]; ctv = res["crk_time_varying_poisson"]
        print(f"  N={N:5d} dt={dt} dtB/dt={meta['dt_bin']/dt:.1f} n={meta['n_av']} | "
              f"bumpS={res['bump_S'].get('dip_x')}/{res['bump_S'].get('peak_x')} "
              f"bumpT={res['bump_T'].get('dip_x')}/{res['bump_T'].get('peak_x')} | "
              f"flank S a={res['flank_S_fit'].get('pl_alpha',np.nan):.2f}(ks={res['flank_S_fit'].get('pl_ks',np.nan):.3f},Rln={res['flank_S_fit'].get('R_pl_vs_ln',np.nan):.1f}) "
              f"T a={res['flank_T_fit'].get('pl_alpha',np.nan):.2f}(ks={res['flank_T_fit'].get('pl_ks',np.nan):.3f},Rln={res['flank_T_fit'].get('R_pl_vs_ln',np.nan):.1f})", flush=True)
        print(f"    Crackling FULL : g={cf.get('gamma_wls',np.nan):.3f} {np.round(cf.get('gamma_ci95',[]),3)} pred={cf.get('gamma_pred',np.nan):.3f} ok={cf.get('consistent_95')}")
        print(f"    Crackling FLANK: g={cfl.get('gamma_wls',np.nan):.3f} {np.round(cfl.get('gamma_ci95',[]),3)} pred={cfl.get('gamma_pred',np.nan):.3f} ok={cfl.get('consistent_95')}")
        print(f"    Const-rate SR  : g={csr.get('gamma_wls',np.nan):.3f} pred={csr.get('gamma_pred',np.nan):.3f} flank_aS={res['sr_flank_S']['alpha']:.2f} flank_aT={res['sr_flank_T']['alpha']:.2f}")
        print(f"    Time-vary TV   : g={ctv.get('gamma_wls',np.nan):.3f} pred={ctv.get('gamma_pred',np.nan):.3f} flank_aS={res['tv_flank_S']['alpha']:.2f} flank_aT={res['tv_flank_T']['alpha']:.2f}")
        print(f"    ShapeCollapse  : full g={res['shape_collapse_full'].get('gamma_collapse')} err={res['shape_collapse_full'].get('min_err',np.nan):.4f} | "
              f"flank g={res['shape_collapse_flank'].get('gamma_collapse')} err={res['shape_collapse_flank'].get('min_err',np.nan):.4f}", flush=True)
    out["decomp_J04"] = decomp
    with open(os.path.join(DATA, "deep_dive.json"), "w") as f:
        json.dump(out, f, indent=1)

    # 2. One size BEYOND N=64000: N=128000 for star regime (J=0.4, g=5.0, eta=0.80, f=0.02, dt=0.01, T=3000 ms)!
    print("=== 2. N=128000 check (one step beyond N=64000!) ===")
    prefix, meta = rexp.run_sim("dd_j04_N128000", N=128000, CE=400, g=5.0, eta=0.80, J=0.4, D=1.8,
                                dt=0.01, T_warm=2500, T_rec=3000, frac=0.02, seed=1,
                                dt_pop=0.1, save_pop=1, save_spikes=1, jitter=1)
    # Save histogram for figure
    hdir = os.path.join(DATA, "fss_histograms")
    os.makedirs(hdir, exist_ok=True)
    _avS = np.fromfile(prefix + "_avS.bin", dtype=np.int32)
    _avT = np.fromfile(prefix + "_avT.bin", dtype=np.int32)
    np.savez_compressed(os.path.join(hdir, "SI_slow_c400_g5_e080_J04_N128000.npz"),
                        S_vals=np.unique(_avS, return_counts=True)[0],
                        S_cnts=np.unique(_avS, return_counts=True)[1],
                        T_vals=np.unique(_avT, return_counts=True)[0],
                        T_cnts=np.unique(_avT, return_counts=True)[1])
    res128 = waveform_and_decomposition(prefix, meta, seed=1)
    rec128 = rexp.compact_run_record(prefix, meta, M_match=3000, n_boot_csn=40, do_surrogate=False, seed=1)
    rexp.cleanup_prefix(prefix)
    out["N128000_J04"] = {"decomp": res128, "compact": rec128}
    with open(os.path.join(DATA, "deep_dive.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"  N=128000: r={meta['rate_all']:.2f} cv={meta['cv_rec']:.3f} chi={meta['chi']:.3f} "
          f"dtB/dt={meta['dt_bin']/0.01:.1f} n={meta['n_av']} wall={meta['wall_sec']:.1f}s | "
          f"S_q999={rec128['S']['matched_q']['q999']:.0f} S_xc={rec128['S']['cmp_x2']['tpl_xc']:.0f} "
          f"S_w={rec128['S']['win_x2_ks03']['decades_ks']:.2f}/{rec128['S']['win_x2_ks03']['decades_strict']:.2f}d | "
          f"T_q999={rec128['T']['matched_q']['q999']:.1f} T_xc={rec128['T']['cmp_x2']['tpl_xc']:.1f} "
          f"bumpS={res128['bump_S'].get('dip_x')}/{res128['bump_S'].get('peak_x')} "
          f"bumpT={res128['bump_T'].get('dip_x')}/{res128['bump_T'].get('peak_x')} | "
          f"crk_full g={res128['crk_full'].get('gamma_wls',np.nan):.3f} pr={res128['crk_full'].get('gamma_pred',np.nan):.3f} ok={res128['crk_full'].get('consistent_95')}", flush=True)

    # 3. Truly deep SI_slow (g=6.0, eta=0.75, J=0.4, D=1.8, CE=400, maxRe=1.171* — far from Hopf!)
    print("=== 3. Deep SI_slow far from Hopf (g=6.0, eta=0.75, J=0.4, D=1.8, maxRe=1.171*) ===")
    deep_g6 = []
    for N, T_rec, dt in [(4000, 25000, 0.05), (8000, 18000, 0.05), (16000, 12000, 0.025), (32000, 8000, 0.025)]:
        prefix, meta = rexp.run_sim(f"dd_g6_N{N}", N=N, CE=400, g=6.0, eta=0.75, J=0.4, D=1.8,
                                    dt=dt, T_warm=2500, T_rec=T_rec, frac=0.04, seed=1,
                                    dt_pop=0.2, save_pop=1, jitter=1)
        rec = rexp.compact_run_record(prefix, meta, M_match=5000, n_boot_csn=40, do_surrogate=True, seed=1)
        rexp.cleanup_prefix(prefix)
        deep_g6.append(rec)
        if not rec["skipped"]:
            m = rec["meta"]; ck = rec["crackling_main"]
            print(f"  g=6 e=0.75 N={N:5d}: r={m['rate_all']:.2f} cv={m['cv_rec']:.2f} chi={m['chi']:.3f} "
                  f"lam_cv={rec['pop_rate_quantiles']['cv']:.2f} "
                  f"S[q999={rec['S']['matched_q']['q999']:.0f} w={rec['S']['win_x2_ks03']['decades_strict']:.2f}d] "
                  f"T[q999={rec['T']['matched_q']['q999']:.1f} w={rec['T']['win_x2_ks03']['decades_strict']:.2f}d] "
                  f"g={ck.get('gamma_wls',np.nan):.2f} p={ck.get('gamma_pred',np.nan):.2f} ok={ck.get('consistent_95')}", flush=True)
    out["deep_SI_g6_e075_J04"] = deep_g6
    with open(os.path.join(DATA, "deep_dive.json"), "w") as f:
        json.dump(out, f, indent=1)

    # 4. Canonical Fig 8D N=32000 dt-refinement (resolve dt_bin/dt=4.3 check!)
    print("=== 4. Canon Fig 8D N=32000 dt-refinement ===")
    c8d = []
    for dt in [0.025, 0.0125]:
        prefix, meta = rexp.run_sim(f"dd_c8d_dt{dt}", N=32000, CE=1000, g=4.5, eta=0.90, J=0.1, D=1.5,
                                    dt=dt, T_warm=2000, T_rec=6000, frac=0.05, seed=1,
                                    dt_pop=0.2, save_pop=1, jitter=1)
        rec = rexp.compact_run_record(prefix, meta, M_match=5000, n_boot_csn=40, do_surrogate=True, seed=1)
        rexp.cleanup_prefix(prefix)
        c8d.append(rec)
        print(f"  Fig8D N=32000 dt={dt}: r={meta['rate_all']:.2f} chi={meta['chi']:.3f} dtB/dt={meta['dt_bin']/dt:.1f} "
              f"S_w={rec['S']['win_x2_ks03']['decades_ks']:.2f}/{rec['S']['win_x2_ks03']['decades_strict']:.2f}d "
              f"T_w={rec['T']['win_x2_ks03']['decades_ks']:.2f}/{rec['T']['win_x2_ks03']['decades_strict']:.2f}d "
              f"g={rec['crackling_main'].get('gamma_wls',np.nan):.3f} p={rec['crackling_main'].get('gamma_pred',np.nan):.3f}", flush=True)
    out["canon_fig8d_N32k_dt"] = c8d

    # 5. dt convergence, jitter, sampling fraction, bin multiplier on star SI_slow (J=0.4, g=5.0, eta=0.80)
    print("=== 5. dt convergence (N=16000, J=0.4, f=0.02) ===")
    dt_conv = []
    for dt in [0.1, 0.05, 0.025, 0.0125]:
        prefix, meta = rexp.run_sim(f"dd_dt_{dt}", N=16000, CE=400, g=5.0, eta=0.80, J=0.4, D=1.8,
                                    dt=dt, T_warm=2000, T_rec=10000, frac=0.02, seed=1,
                                    dt_pop=0.2, save_pop=1, jitter=1)
        rec = rexp.compact_run_record(prefix, meta, M_match=2500, n_boot_csn=0, do_surrogate=False, seed=1)
        rexp.cleanup_prefix(prefix)
        dt_conv.append(rec)
        print(f"  dt={dt:6.4f}: r={meta['rate_all']:.3f} cv={meta['cv_rec']:.3f} chi={meta['chi']:.3f} "
              f"S_q999={rec['S']['matched_q']['q999']:.1f} T_q999={rec['T']['matched_q']['q999']:.1f} "
              f"S_a={rec['S']['cmp_x2']['tpl_alpha']:.3f} T_a={rec['T']['cmp_x2']['tpl_alpha']:.3f} "
              f"g={rec['crackling_main'].get('gamma_wls',np.nan):.3f}", flush=True)
    out["dt_conv_J04"] = dt_conv

    print("=== 6. Jitter 0 vs 1 & sampling fraction f & bin multiplier (N=16000, J=0.4) ===")
    jits = []
    for jit in [0, 1]:
        prefix, meta = rexp.run_sim(f"dd_jit_{jit}", N=16000, CE=400, g=5.0, eta=0.80, J=0.4, D=1.8,
                                    dt=0.05, T_warm=2000, T_rec=10000, frac=0.02, seed=1, jitter=jit)
        rec = rexp.compact_run_record(prefix, meta, M_match=2500, n_boot_csn=0, do_surrogate=False, seed=1)
        rexp.cleanup_prefix(prefix)
        jits.append(rec)
        print(f"  jitter={jit}: S_q999={rec['S']['matched_q']['q999']:.1f} T_q999={rec['T']['matched_q']['q999']:.1f} g={rec['crackling_main'].get('gamma_wls',np.nan):.3f}", flush=True)
    out["jitter_J04"] = jits

    fracs = []
    for fval in [0.01, 0.02, 0.05, 0.1, 0.25, 0.5]:
        dt = 0.02 if fval >= 0.1 else 0.025
        if fval >= 0.25:
            dt = 0.0125
        prefix, meta = rexp.run_sim(f"dd_f_{fval}", N=8000, CE=400, g=5.0, eta=0.80, J=0.4, D=1.8,
                                    dt=dt, T_warm=2000, T_rec=10000, frac=fval, seed=1, jitter=1)
        rec = rexp.compact_run_record(prefix, meta, M_match=1500, n_boot_csn=0, do_surrogate=False, seed=1)
        rexp.cleanup_prefix(prefix)
        fracs.append(rec)
        print(f"  f={fval:.2f}: dtB={meta['dt_bin']:.4f}ms S_q999={rec['S']['matched_q']['q999']:.1f} "
              f"T_q999={rec['T']['matched_q']['q999']:.1f} S_w={rec['S']['win_x2_ks03']['decades_strict']:.2f}d "
              f"g={rec['crackling_main'].get('gamma_wls',np.nan):.3f}", flush=True)
    out["frac_sens_J04"] = fracs

    base_dtB = fracs[1]["meta"]["dt_bin"]
    bmults = []
    for mult in [0.5, 1.0, 2.0, 4.0]:
        prefix, meta = rexp.run_sim(f"dd_bm_{mult}", N=16000, CE=400, g=5.0, eta=0.80, J=0.4, D=1.8,
                                    dt=0.025, T_warm=2000, T_rec=10000, frac=0.02, seed=1,
                                    dt_bin_override=base_dtB * 0.5 * mult, jitter=1)
        rec = rexp.compact_run_record(prefix, meta, M_match=2000, n_boot_csn=0, do_surrogate=False, seed=1)
        rexp.cleanup_prefix(prefix)
        rec["bin_mult"] = mult
        bmults.append(rec)
        print(f"  bin_mult={mult:.1f}: S_a={rec['S']['cmp_x2']['tpl_alpha']:.3f} S_xc={rec['S']['cmp_x2']['tpl_xc']:.0f} "
              f"T_a={rec['T']['cmp_x2']['tpl_alpha']:.3f} T_xc={rec['T']['cmp_x2']['tpl_xc']:.1f} "
              f"g={rec['crackling_main'].get('gamma_wls',np.nan):.3f}", flush=True)
    out["bin_mult_J04"] = bmults

    # 6. Multi-seed error bars (5 seeds at N=16000, J=0.4)
    print("=== 7. 5-seed error bars at N=16000 (J=0.4) ===")
    ms = []
    for sd in [1, 2, 3, 4, 5]:
        prefix, meta = rexp.run_sim(f"dd_ms_{sd}", N=16000, CE=400, g=5.0, eta=0.80, J=0.4, D=1.8,
                                    dt=0.025, T_warm=2000, T_rec=10000, frac=0.02, seed=sd,
                                    dt_pop=0.2, save_pop=1, jitter=1)
        rec = rexp.compact_run_record(prefix, meta, M_match=2500, n_boot_csn=40, do_surrogate=False, seed=sd)
        rexp.cleanup_prefix(prefix)
        ms.append(rec)
        print(f"  s={sd}: r={meta['rate_all']:.3f} chi={meta['chi']:.3f} S_q999={rec['S']['matched_q']['q999']:.1f} "
              f"T_q999={rec['T']['matched_q']['q999']:.1f} S_w={rec['S']['win_x2_ks03']['decades_strict']:.2f}d "
              f"g={rec['crackling_main'].get('gamma_wls',np.nan):.3f} p={rec['crackling_main'].get('gamma_pred',np.nan):.3f} ok={rec['crackling_main'].get('consistent_95')}", flush=True)
    out["multiseed_N16000_J04"] = ms
    with open(os.path.join(DATA, "deep_dive.json"), "w") as f:
        json.dump(out, f, indent=1)

    # 7. Perturbation relaxation times (confirm NO critical slowing down!)
    print("=== 8. Perturbation relaxation times ===")
    pert_pts = [
        ("SI_J04_g5_e080", 400, 5.0, 0.80, 0.4, 1.8),
        ("SI_deep_g6_e075_J04", 400, 6.0, 0.75, 0.4, 1.8),
        ("SI_canon_g45_e085", 1000, 4.5, 0.85, 0.1, 1.5),
        ("SI_canon_g45_e090", 1000, 4.5, 0.90, 0.1, 1.5),
        ("SI_fast_g6_e40", 1000, 6.0, 4.00, 0.1, 1.5),
        ("AI_g5_e15", 1000, 5.0, 1.50, 0.1, 1.5),
    ]
    rels = []
    for pname, CE, g, eta, J, D in pert_pts:
        first_sil = []; post_traces = []; pre_means = []
        for tr in range(8):
            prefix, meta = rexp.run_sim(f"dd_rel_{pname}_{tr}", N=8000, CE=CE, g=g, eta=eta, J=J, D=D,
                                        dt=0.05, T_warm=1500, T_rec=1500, frac=0.05, seed=200 + tr,
                                        dt_pop=0.5, save_pop=1, perturb_t=800.0, perturb_dur=50.0, perturb_deta=1.5)
            pop = np.fromfile(prefix + "_pop_all.bin", dtype=np.uint32).astype(np.float64)
            rexp.cleanup_prefix(prefix)
            pre = pop[400:1600]
            post = pop[1700:2000]  # 150 ms after end (850..1000 ms)
            pre_means.append(float(np.mean(pre)))
            post_traces.append(post)
            z = np.where(post == 0)[0]
            if len(z) > 0:
                first_sil.append(float(z[0] * 0.5))
        mpost = np.mean(post_traces, axis=0)
        mpre = float(np.mean(pre_means))
        spre = float(np.std(mpost[-100:])) + 1e-6
        t_settle = 150.0
        for i in range(len(mpost) - 20):
            if np.all(np.abs(mpost[i:i + 20] - mpre) <= max(2.0 * spre, 0.25 * mpre)):
                t_settle = i * 0.5
                break
        rels.append({
            "name": pname, "g": g, "eta": eta, "CE": CE, "J": J, "D": D,
            "mean_first_silence_ms": float(np.mean(first_sil)) if first_sil else None,
            "n_with_silence": len(first_sil), "t_settle_ms": float(t_settle),
            "pre_mean": mpre, "post_0_40ms": mpost[:80].tolist(),
        })
        print(f"  relax {pname:22s}: first_sil={np.mean(first_sil) if first_sil else np.nan:5.2f}ms ({len(first_sil)}/8) settle={t_settle:5.1f}ms", flush=True)
    out["relaxation"] = rels

    with open(os.path.join(DATA, "deep_dive.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("Saved deep_dive.json")


if __name__ == "__main__":
    main()
