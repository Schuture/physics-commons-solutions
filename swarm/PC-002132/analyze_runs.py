#!/usr/bin/env python3
"""Full statistical analysis of a brunel_sim run:
- Stationarity (half-1 vs half-2 rate, CV, avalanche quantiles)
- Population PSD peak frequency, Q-factor, autocorrelation decay time
- Historical discrete MLE/observed-value CDF/normalized LLR on [xmin, inf) and truncated windows [xmin, xmax]
- CSN bootstrap goodness-of-fit p-value (for best xmin and fixed xmin=2,3)
- Fixed-M matched quantiles + TPL exponential cutoff x_c
- Local logarithmic slope curves
- Crackling relation test with block-bootstrap 95% CI
- Shape collapse error across durations
- Inhomogeneous-Poisson surrogate matched to recorded population rate r(t)
"""
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import avalanche_stats as avs


def analyze_psd_and_ac(pop_all, dt_pop_ms):
    x = np.asarray(pop_all, dtype=np.float64)
    n = len(x)
    if n < 64 or x.mean() <= 0:
        return {}
    xm = x - x.mean()
    var = float(np.var(xm))
    if var <= 0:
        return {}
    # Welch-like averaged PSD across 8 segments (or 4)
    nseg = max(1, min(8, n // 1024))
    seglen = n // nseg
    win = np.hanning(seglen)
    psd_acc = None
    for k in range(nseg):
        seg = xm[k * seglen:(k + 1) * seglen] * win
        p = np.abs(np.fft.rfft(seg)) ** 2
        psd_acc = p if psd_acc is None else psd_acc + p
    psd = psd_acc / nseg
    freqs = np.fft.rfftfreq(seglen, d=dt_pop_ms * 1e-3)
    # Exclude DC
    mask = freqs >= 2.0
    fm = freqs[mask]
    pm = psd[mask]
    idx = int(np.argmax(pm))
    f_peak = float(fm[idx])
    p_peak = float(pm[idx])
    p_med = float(np.median(pm))
    peak_snr = p_peak / max(1e-30, p_med)
    # Autocorrelation up to 200 ms
    max_lag = min(n // 4, int(round(200.0 / dt_pop_ms)))
    f_x = np.fft.rfft(xm, n=2 * n)
    ac_full = np.fft.irfft(f_x * np.conj(f_x))[:max_lag]
    ac = ac_full / max(1e-30, ac_full[0])
    lags_ms = np.arange(max_lag) * dt_pop_ms
    # Envelope decay time (first lag where |ac| stays < 1/e, or first lag where ac < 1/e)
    below = np.where(ac < np.exp(-1.0))[0]
    tau_ac_first = float(lags_ms[below[0]]) if len(below) > 0 else float(lags_ms[-1])
    # Zero crossing
    zc = np.where(ac < 0.0)[0]
    tau_zc = float(lags_ms[zc[0]]) if len(zc) > 0 else float(lags_ms[-1])
    # CV of population rate (at dt_pop_ms)
    cv_pop = float(np.sqrt(var) / x.mean())
    frac_zero = float(np.mean(x == 0))
    return {
        "f_peak_hz": f_peak,
        "psd_peak_over_median": peak_snr,
        "tau_ac_1e_ms": tau_ac_first,
        "tau_ac_zero_ms": tau_zc,
        "cv_pop": cv_pop,
        "frac_zero_pop": frac_zero,
        "ac_lags_ms": lags_ms[::max(1, max_lag // 80)].tolist(),
        "ac_vals": ac[::max(1, max_lag // 80)].tolist(),
    }


def shape_collapse_error(rec_spikes_ms, dt_bin_ms, T_range=(10, 40), gamma_grid=None):
    """Compute normalized avalanche shape collapse error vs gamma (Friedman et al. 2012)."""
    if gamma_grid is None:
        gamma_grid = np.linspace(0.8, 2.6, 37)
    bins = np.floor(rec_spikes_ms / dt_bin_ms).astype(np.int64)
    ubins, cnts = np.unique(bins, return_counts=True)
    splits = np.where(np.diff(ubins) > 1)[0] + 1
    starts = np.concatenate([[0], splits])
    ends = np.concatenate([splits, [len(ubins)]])
    av_T = ends - starts
    # Group profiles by duration T in T_range (bins with >= 30 occurrences)
    profs = {}
    for s, e, T in zip(starts, ends, av_T):
        if T_range[0] <= T <= T_range[1]:
            profs.setdefault(int(T), []).append(cnts[s:e])
    keep_T = sorted([T for T, lst in profs.items() if len(lst) >= 30])
    if len(keep_T) < 4:
        return {"ok": False, "n_T": len(keep_T)}
    # Pick up to 12 evenly spaced durations
    if len(keep_T) > 12:
        idx = np.unique(np.linspace(0, len(keep_T) - 1, 12).astype(int))
        keep_T = [keep_T[i] for i in idx]
    grid_u = np.linspace(0.05, 0.95, 25)
    interp_profs = []
    for T in keep_T:
        mean_prof = np.mean(np.vstack(profs[T]), axis=0)
        u = (np.arange(T) + 0.5) / T
        interp_profs.append(np.interp(grid_u, u, mean_prof))
    interp_profs = np.vstack(interp_profs)  # (K, 25)
    T_arr = np.array(keep_T, dtype=np.float64)[:, None]
    errs = []
    for g in gamma_grid:
        scaled = interp_profs / (T_arr ** (g - 1.0))
        # Normalized variance across T (span-normalized!)
        var_u = np.var(scaled, axis=0)
        span = (np.max(scaled) - np.min(scaled)) ** 2 + 1e-18
        errs.append(float(np.mean(var_u) / span))
    errs = np.array(errs)
    bi = int(np.argmin(errs))
    return {
        "ok": True,
        "T_used": keep_T,
        "gamma_collapse": float(gamma_grid[bi]),
        "min_err": float(errs[bi]),
    }


def analyze_run(prefix, M_match=20000, n_boot_csn=100, do_surrogate=True, seed=0):
    with open(prefix + "_summary.json") as f:
        meta = json.load(f)
    avS = np.fromfile(prefix + "_avS.bin", dtype=np.int32)
    avT = np.fromfile(prefix + "_avT.bin", dtype=np.int32)
    out = {"meta": meta}

    # Stationarity check (half 1 vs half 2 of avalanches)
    mid = len(avS) // 2
    out["stationarity"] = {
        "rate_all_ratio_h2_h1": meta["rate_all_h2"] / max(1e-12, meta["rate_all_h1"]),
        "rate_rec_ratio_h2_h1": meta["rate_rec_h2"] / max(1e-12, meta["rate_rec_h1"]),
        "cv_rec_h1": meta["cv_rec_h1"], "cv_rec_h2": meta["cv_rec_h2"],
        "S_q99_h1": float(np.percentile(avS[:mid], 99)),
        "S_q99_h2": float(np.percentile(avS[mid:], 99)),
        "T_q99_h1": float(np.percentile(avT[:mid], 99)),
        "T_q99_h2": float(np.percentile(avT[mid:], 99)),
    }

    for name, arr in [("S", avS), ("T", avT)]:
        # Matched quantiles
        mq = avs.matched_quantiles(arr, M=M_match, n_sub=20, seed=seed)
        # Pure discrete PL with CSN xmin selection
        csn = avs.csn_select_xmin(arr, min_tail=min(500, max(100, len(arr) // 10)))
        cmp_csn = avs.compare_distributions(arr, xmin=csn["xmin"]) if csn else {}
        p_csn = np.nan
        if csn and n_boot_csn > 0:
            # Cap sample used for bootstrap speed? No, exact on csn tail if <= 30000, else subsample?
            # Actually CSN test power grows with n; note explicitly if subsampled
            tail = arr[arr >= csn["xmin"]]
            if len(tail) > 25000:
                rng = np.random.default_rng(seed)
                tail_s = tail[rng.choice(len(tail), 25000, replace=False)]
                f_s = avs.fit_discrete_pl(tail_s, xmin=csn["xmin"])
                p_csn = avs.csn_bootstrap_pvalue(tail_s, csn["xmin"], f_s["alpha"], f_s["ks"], n_boot=n_boot_csn, seed=seed)
            else:
                p_csn = avs.csn_bootstrap_pvalue(tail, csn["xmin"], csn["alpha"], csn["ks"], n_boot=n_boot_csn, seed=seed)
        # Fixed xmin=2 and xmin=3 comparisons (incl. TPL cutoff!)
        cmp_x2 = avs.compare_distributions(arr, xmin=2)
        cmp_x3 = avs.compare_distributions(arr, xmin=3)
        # Truncated PL window scans
        win_x2_03 = avs.find_pl_window(arr, xmin=2, ks_thresh=0.03)
        win_x2_05 = avs.find_pl_window(arr, xmin=2, ks_thresh=0.05)
        # Also window starting at xmin=3 (avoids T=1,2 discretization effects)
        win_x3_03 = avs.find_pl_window(arr, xmin=3, ks_thresh=0.03)
        # Local slope
        c, pdf, mc, sl = avs.local_log_slope(arr, n_bins=16)
        out[name] = {
            "matched_q": mq,
            "csn_best": csn,
            "csn_p_boot": p_csn,
            "cmp_csn": cmp_csn,
            "cmp_x2": cmp_x2,
            "cmp_x3": cmp_x3,
            "win_x2_ks03": win_x2_03,
            "win_x2_ks05": win_x2_05,
            "win_x3_ks03": win_x3_03,
            "local_slope": {"centers": c, "pdf": pdf, "mid_c": mc, "slopes": sl},
        }

    # Crackling relation over multiple windows (shows scale dependence!)
    t_q99 = int(np.percentile(avT, 99))
    t_q995 = int(np.percentile(avT, 99.5))
    t_xc = out["T"]["cmp_x2"].get("tpl_xc", np.nan)
    crk_main = avs.crackling_test(avS, avT, t_min=2, t_max=max(10, min(t_q995, int(t_xc) if np.isfinite(t_xc) else t_q995)),
                                  min_cnt=25, n_boot=250, seed=seed)
    crk_bulk = avs.crackling_test(avS, avT, t_min=2, t_max=max(10, min(25, t_q99)),
                                  min_cnt=25, n_boot=200, seed=seed)
    crk_mid = avs.crackling_test(avS, avT, t_min=5, t_max=max(15, t_q995),
                                 min_cnt=25, n_boot=200, seed=seed)
    out["crackling_main"] = crk_main
    out["crackling_bulk_2_25"] = crk_bulk
    out["crackling_mid_5_q995"] = crk_mid

    # PSD / autocorr
    pop_all_path = prefix + "_pop_all.bin"
    pop_rec_path = prefix + "_pop_rec.bin"
    if os.path.exists(pop_all_path):
        pop_all = np.fromfile(pop_all_path, dtype=np.uint32)
        out["psd_all"] = analyze_psd_and_ac(pop_all, meta["dt_pop"])
        if do_surrogate:
            # Inhomogeneous Poisson surrogate matched to population rate r_all(t) scaled to n_rec!
            scale = meta["n_rec"] / float(meta["N"])
            surS, surT, sur_dt = avs.inhomogeneous_poisson_surrogate(pop_all * scale, meta["dt_pop"], seed=seed + 17)
            if len(surS) >= 500:
                s_mq = avs.matched_quantiles(surS, M=M_match, n_sub=15, seed=seed)
                t_mq = avs.matched_quantiles(surT, M=M_match, n_sub=15, seed=seed)
                s_tpl = avs.fit_discrete_tpl(surS, xmin=2)
                t_tpl = avs.fit_discrete_tpl(surT, xmin=2)
                s_w = avs.find_pl_window(surS, xmin=2, ks_thresh=0.03)
                t_w = avs.find_pl_window(surT, xmin=2, ks_thresh=0.03)
                s_crk = avs.crackling_test(surS, surT, t_min=2,
                                           t_max=max(10, int(np.percentile(surT, 99.5))),
                                           min_cnt=25, n_boot=150, seed=seed)
                out["surrogate_inhom_poisson"] = {
                    "n_av": int(len(surS)), "dt_bin": float(sur_dt),
                    "S_mq": s_mq, "T_mq": t_mq,
                    "S_tpl": s_tpl, "T_tpl": t_tpl,
                    "S_win_ks03": s_w, "T_win_ks03": t_w,
                    "crackling": {k: v for k, v in s_crk.items() if k not in ("T_vals", "mean_S", "cnt_S")},
                }
    if os.path.exists(pop_rec_path):
        pop_rec = np.fromfile(pop_rec_path, dtype=np.uint32)
        out["psd_rec"] = analyze_psd_and_ac(pop_rec, meta["dt_pop"])

    spk_path = prefix + "_rec_spikes.bin"
    if os.path.exists(spk_path):
        spks = np.fromfile(spk_path, dtype=np.float64)
        out["shape_collapse"] = shape_collapse_error(spks, meta["dt_bin"],
                                                     T_range=(max(5, 8), max(20, min(60, t_q99))))
    return out


if __name__ == "__main__":
    prefix = sys.argv[1]
    res = analyze_run(prefix, M_match=20000, n_boot_csn=80, do_surrogate=True)
    # Compact print
    m = res["meta"]
    print(f"=== {prefix} | N={m['N']} CE={m['CE']} g={m['g']} eta={m['eta']} J={m['J']} D={m['D']} f={m['frac']} dt={m['dt']} ===")
    print(f"  rate={m['rate_all']:.3f}Hz cv_rec={m['cv_rec']:.3f} chi={m['chi']:.3f} fano1={m['fano1_all']:.1f} sil1={m['silent1_all']:.3f} dt_bin={m['dt_bin']:.4f}ms n_av={m['n_av']}")
    if "psd_all" in res and res["psd_all"]:
        pa = res["psd_all"]
        print(f"  PSD peak={pa['f_peak_hz']:.1f}Hz SNR={pa['psd_peak_over_median']:.1f} tau_ac={pa['tau_ac_1e_ms']:.2f}ms cv_pop={pa['cv_pop']:.2f}")
    for nm in ["S", "T"]:
        d = res[nm]
        c = d["csn_best"]
        cm = d["cmp_csn"]
        x2 = d["cmp_x2"]
        w = d["win_x2_ks03"]
        print(f"  {nm}: q99={d['matched_q']['q99']:.1f} q999={d['matched_q']['q999']:.1f} | "
              f"CSN xmin={c['xmin']} a={c['alpha']:.3f} ks={c['ks']:.4f} p={d['csn_p_boot']:.3f} R(exp/ln)={cm['R_pl_vs_exp']:.1f}/{cm['R_pl_vs_ln']:.1f} | "
              f"TPL(x>=2) a={x2['tpl_alpha']:.3f} xc={x2['tpl_xc']:.1f} | "
              f"win(ks<=0.03) ks=[2,{w['xmax_ks']}]({w['decades_ks']:.2f}d) st=[2,{w['xmax_strict']}]({w['decades_strict']:.2f}d)")
    ck = res["crackling_main"]
    if ck["ok"]:
        print(f"  Crackling [{ck['t_min']},{ck['t_max']}]: gamma={ck['gamma_wls']:.3f} {np.round(ck['gamma_ci95'],3)} "
              f"alpha={ck['alpha_T']:.3f} tau={ck['tau_S']:.3f} pred={ck['gamma_pred']:.3f} "
              f"diff={ck['diff']:.3f} {np.round(ck['diff_ci95'],3)} ok95={ck['consistent_95']} R2={ck['r2_wls']:.4f}")
    if "surrogate_inhom_poisson" in res:
        su = res["surrogate_inhom_poisson"]
        print(f"  Surrogate inhom-Poisson: n_av={su['n_av']} dt_bin={su['dt_bin']:.4f}ms "
              f"S_q999={su['S_mq']['q999']:.1f} T_q999={su['T_mq']['q999']:.1f} "
              f"S_a={su['S_tpl']['alpha']:.3f} xc={su['S_tpl']['xc']:.1f} "
              f"T_a={su['T_tpl']['alpha']:.3f} xc={su['T_tpl']['xc']:.1f}")
        sck = su["crackling"]
        if sck.get("ok"):
            print(f"  Surr crackling: gamma={sck['gamma_wls']:.3f} pred={sck['gamma_pred']:.3f} diff={sck['diff']:.3f} ok95={sck['consistent_95']}")
    if "shape_collapse" in res and res["shape_collapse"].get("ok"):
        sc = res["shape_collapse"]
        print(f"  Shape collapse: gamma={sc['gamma_collapse']:.2f} min_err={sc['min_err']:.4f}")
