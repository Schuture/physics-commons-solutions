#!/usr/bin/env python3
"""
Fully profile-optimized analytic 2D ACF additive-mixture envelope & 28-orbit paired
LOEO-CV Wilcoxon test on observed detNone data (eliminating both fixed (5 deg, 3 deg, 6 h)
and fixed tau_tm assumptions), plus tau_tm-free C_rev(14-28 hr) ratio check across
all 8 static spatial/mapping-error models.
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import wilcoxon

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

from analyze_pc007145_v2 import agg_enc, build_pair_stats, clean_json, corr_mat, prepare_df
from analytic_and_turnaround_tests import exact_static_ou_exp
from synthetic_validation import generate_series


def fit_profile_alpha(th_v, dt_v, c_v, w_v, alpha_s, sig_cap=3.0, tf_cap=0.6, c0_bounds=(-0.03, 0.15)):
    """Freely optimize ALL 8 nuisance params (Af, tf, Am, dth0 in [3,10], sig<=sig_cap, Terr in [0.5,48], tp in [0.8,20], c0)."""
    if alpha_s <= 1e-12:
        # Pure temporal_2comp (no static term)
        def obj0(p):
            Af, tf, Am, tp, c0 = p
            pr = Af * np.exp(-dt_v / tf) + Am * np.exp(-dt_v / tp) + c0
            return float(np.sum(w_v * (c_v - pr) ** 2))
        b0 = [(0.0, 1.2), (0.05, tf_cap), (0.0, 1.2), (0.8, 20.0), c0_bounds]
        best = None
        for tp0 in (2.0, 4.0, 7.0):
            res = minimize(obj0, [0.4, 0.4, 0.35, tp0, 0.0], method="L-BFGS-B", bounds=b0)
            if best is None or res.fun < best.fun:
                best = res
        Af, tf, Am, tp, c0 = best.x
        return float(best.fun), np.array([Af, tf, Am, 5.0, sig_cap, 6.0, tp, c0], dtype=np.float64)

    def obj(p):
        Af, tf, Am, dth0, sig, Terr, tp, c0 = p
        Ks = exact_static_ou_exp(th_v, dt_v, dth0, sig, Terr)
        pr = Af * np.exp(-dt_v / tf) + Am * (alpha_s * Ks + (1.0 - alpha_s) * np.exp(-dt_v / tp)) + c0
        return float(np.sum(w_v * (c_v - pr) ** 2))

    bounds = [
        (0.0, 1.2), (0.05, tf_cap), (0.0, 1.2),
        (3.0, 10.0), (0.1, sig_cap), (0.5, 48.0),
        (0.8, 20.0), c0_bounds,
    ]
    best = None
    for d0, te0 in ((3.0, 4.0), (5.0, 12.0), (10.0, 24.0)):
        res = minimize(obj, [0.4, 0.4, 0.35, d0, sig_cap * 0.95, te0, 3.8, 0.0], method="L-BFGS-B", bounds=bounds)
        if best is None or res.fun < best.fun:
            best = res
    return float(best.fun), best.x.astype(np.float64)


def eval_profile_pred(x, th, dt, alpha_s):
    Af, tf, Am, dth0, sig, Terr, tp, c0 = x
    if alpha_s <= 1e-12:
        return Af * np.exp(-dt / tf) + Am * np.exp(-dt / tp) + c0
    Ks = exact_static_ou_exp(th, dt, dth0, sig, Terr)
    return Af * np.exp(-dt / tf) + Am * (alpha_s * Ks + (1.0 - alpha_s) * np.exp(-dt / tp)) + c0


def run_profile_for_sigcap(args_tuple):
    peN, el, sig_cap, alphas = args_tuple
    agN = agg_enc(peN, el)
    cN = corr_mat(agN["sp2"], agN["sxx2"], agN["syy2"], agN["cnt2"], min_cnt=120)
    with np.errstate(invalid="ignore", divide="ignore"):
        thN = agN["sth2"] / agN["cnt2"]
        dtN = agN["sdt2"] / agN["cnt2"]
    m = np.isfinite(cN) & np.isfinite(thN) & np.isfinite(dtN) & (agN["cnt2"] > 0)
    th_v, dt_v, c_v, w_v = thN[m], dtN[m], cN[m], agN["cnt2"][m] / np.sum(agN["cnt2"][m])
    ss_tot = float(np.sum(w_v * (c_v - np.sum(w_v * c_v)) ** 2))

    # Pre-aggregate 28 LOEO folds
    folds = []
    for hold in el:
        tr = [e for e in el if e != hold]
        atr = agg_enc(peN, tr)
        ate = agg_enc(peN, [hold])
        ctr = corr_mat(atr["sp2"], atr["sxx2"], atr["syy2"], atr["cnt2"], min_cnt=120)
        cte = corr_mat(ate["sp2"], ate["sxx2"], ate["syy2"], ate["cnt2"], min_cnt=15)
        with np.errstate(invalid="ignore", divide="ignore"):
            thtr = atr["sth2"] / atr["cnt2"]; dttr = atr["sdt2"] / atr["cnt2"]
            thte = ate["sth2"] / ate["cnt2"]; dtte = ate["sdt2"] / ate["cnt2"]
        mtr = np.isfinite(ctr) & np.isfinite(thtr) & np.isfinite(dttr) & (atr["cnt2"] > 0)
        mte = np.isfinite(cte) & np.isfinite(thte) & np.isfinite(dtte)
        if mte.sum() >= 5:
            folds.append((
                int(hold),
                thtr[mtr], dttr[mtr], ctr[mtr], atr["cnt2"][mtr] / atr["cnt2"][mtr].sum(),
                thte[mte], dtte[mte], cte[mte], ate["cnt2"][mte],
            ))

    rows = []
    mse_by_alpha = {}
    for alpha_s in alphas:
        sse_full, x_full = fit_profile_alpha(th_v, dt_v, c_v, w_v, alpha_s, sig_cap=sig_cap)
        r2 = float(1.0 - sse_full / ss_tot)
        rmse = float(np.sqrt(sse_full))

        orb_mse = []
        tot_sse = 0.0
        tot_w = 0.0
        for _, thtr, dttr, ctr, wtr, thte, dtte, cte, wte in folds:
            _, xf = fit_profile_alpha(thtr, dttr, ctr, wtr, alpha_s, sig_cap=sig_cap)
            pr = eval_profile_pred(xf, thte, dtte, alpha_s)
            sse_e = float(np.sum(wte * (cte - pr) ** 2))
            w_e = float(np.sum(wte))
            orb_mse.append(sse_e / w_e)
            tot_sse += sse_e
            tot_w += w_e
        orb_mse = np.array(orb_mse)
        mse_by_alpha[alpha_s] = orb_mse
        loeo_rmse = float(np.sqrt(tot_sse / tot_w))

        if alpha_s <= 1e-12:
            n_worse = 0
            p_wilc = 1.0
            jack_max_p = 1.0
            jack_worst_enc = None
            p_min_ep = 1.0
            p_max_ep = 1.0
        else:
            diff = orb_mse - mse_by_alpha[0.0]
            n_worse = int(np.sum(diff > 0.0))
            _, pw = wilcoxon(diff, alternative="greater")
            p_wilc = float(pw)
            # Leave-one-orbit-out jackknife on the Wilcoxon test (drop single most influential orbit)
            fold_encs = [f[0] for f in folds]
            jp_list = []
            for drop_i in range(len(diff)):
                d_sub = np.delete(diff, drop_i)
                _, p_sub = wilcoxon(d_sub, alternative="greater")
                jp_list.append((float(p_sub), int(fold_encs[drop_i])))
            jack_max_p, jack_worst_enc = max(jp_list, key=lambda x: x[0])
            # Solar-minimum (E01-E12) vs solar-maximum (E13-E28) splits
            m_min = np.array([e <= 12 for e in fold_encs])
            m_max = ~m_min
            p_min_ep = float(wilcoxon(diff[m_min], alternative="greater")[1]) if m_min.sum() >= 6 else None
            p_max_ep = float(wilcoxon(diff[m_max], alternative="greater")[1]) if m_max.sum() >= 6 else None

        names = ["Af", "tf", "Am", "dth0", "sig_phi", "T_err", "tp", "c0"]
        row = {
            "sig_cap_deg": float(sig_cap),
            "alpha_s_meso": float(alpha_s),
            "f_stat_equiv_at_045": float(0.45 * alpha_s),
            "w_r2": r2,
            "w_rmse": rmse,
            "loeo_rmse": loeo_rmse,
            "n_orbits": int(len(orb_mse)),
            "n_orbits_worse_than_0": n_worse,
            "wilcoxon_p_worse_than_0": p_wilc,
            "jackknife_max_p": float(jack_max_p),
            "jackknife_most_influential_enc": jack_worst_enc,
            "wilcoxon_p_E01_E12": p_min_ep,
            "wilcoxon_p_E13_E28": p_max_ep,
            "params": dict(zip(names, map(float, x_full))),
        }
        rows.append(row)
        print(
            f"  [sig<={sig_cap:3.1f}] alpha_s={alpha_s:5.3f} (f~{0.45*alpha_s*100:4.1f}%): "
            f"R2={r2:.4f} LOEO={loeo_rmse:.4f} | worse={n_worse:2d}/{len(orb_mse)} "
            f"p={p_wilc:.4g} (jack_max={jack_max_p:.4g} drop E{jack_worst_enc or 0:02d}; "
            f"E01-12={p_min_ep if p_min_ep is not None else -1:.3g}, E13-28={p_max_ep if p_max_ep is not None else -1:.3g})",
            flush=True,
        )
    return sig_cap, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=".tmp/pc007145/psp_10min_patch_E01_E28.csv.gz")
    ap.add_argument("--analysis", default="analysis_results.json")
    ap.add_argument("--mix", default="mixture_sensitivity_results.json")
    ap.add_argument("--out-json", default="profile_loeo_mixture_results.json")
    args = ap.parse_args()
    t0 = time.time()

    df = prepare_df(pd.read_csv(args.data))
    peN, _ = build_pair_stats(df, col="lz_pk_rn", sigma_det_hr=None, dt_min_hr=0.33, dt_max_hr=14.0, stride=2)
    el = sorted(peN.keys())
    alphas = [0.0, 2.0 / 9.0, 1.0 / 3.0, 4.0 / 9.0, 5.0 / 9.0, 2.0 / 3.0, 7.0 / 9.0, 8.0 / 9.0, 1.0]

    print("[profile-loeo] Running fully profile-optimized 28-orbit LOEO-CV Wilcoxon tests (sig<=3 & sig<=6 deg)...", flush=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        res_list = list(pool.map(run_profile_for_sigcap, [(peN, el, 3.0, alphas), (peN, el, 6.0, alphas)]))
    profiles = {f"sig_le_{int(sc)}deg": rows for sc, rows in res_list}

    # Tau-free C_rev(14-28 h) non-negative-covariance ratio check across all 8 static models
    an = json.load(open(args.analysis))
    mix = json.load(open(args.mix))
    uc = an["undetrended_corotation"]
    crev_enc_hi = float([r for r in uc["revisit_encsub"] if r["dt_lo_hr"] == 14.0][0]["c_near_ci95"][1])
    crev_no_hi = float([r for r in uc["revisit_nosub"] if r["dt_lo_hr"] == 14.0][0]["c_near_ci95"][1])
    tau_free_rows = []
    for c in mix["cells"]:
        if c["f_stat_total"] >= 0.449 and c["grid"] in ("tau_sweep", "model_sweep"):
            if c["grid"] == "tau_sweep" and abs(c["tau_tm_hr"] - 2.5) > 1e-6:
                continue
            cr_med = float(c["c_rev_14_28"]["med"])
            alpha_enc = min(crev_enc_hi / cr_med, 1.0)
            alpha_no = min(crev_no_hi / cr_med, 1.0)
            tau_free_rows.append({
                "static_model": c["static_model"],
                "c_rev_pure_45_med": cr_med,
                "alpha_s_ratio_encsub": alpha_enc,
                "f_stat_ratio_encsub": 0.45 * alpha_enc,
                "alpha_s_ratio_nosub": alpha_no,
                "f_stat_ratio_nosub": 0.45 * alpha_no,
            })
    print("\n[tau-free C_rev ratio] (C_rev_95hi_enc=+0.0618, no-sub=+0.0724):", flush=True)
    for r in tau_free_rows:
        print(
            f"  {r['static_model']:16s}: C_rev(45%)={r['c_rev_pure_45_med']:+.3f} -> "
            f"enc-sub f<={100*r['f_stat_ratio_encsub']:4.1f}% ({100*r['alpha_s_ratio_encsub']:4.1f}% meso) | "
            f"no-sub f<={100*r['f_stat_ratio_nosub']:4.1f}% ({100*r['alpha_s_ratio_nosub']:4.1f}% meso)",
            flush=True,
        )

    # Synthetic mirror-image calibration check on 0%, 50%, 100% static mesoscale (sig_cap=3 deg, alpha_s in {0, 0.444, 1})
    print("\n[syn-cal] Running synthetic mirror-image calibration of 28-orbit profile LOEO Wilcoxon test...", flush=True)
    cols_keep = ["enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff",
                 "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr", "VR_kms"]
    df_s = df[cols_keep].copy()
    enc_groups = {int(e): g.index.values for e, g in df_s.groupby("enc")}
    syn_cal = []
    for lbl, f_st, seed in [
        ("syn_0pct_static", 0.00, 4101),
        ("syn_50pct_static", 0.225, 4102),
        ("syn_100pct_static", 0.45, 4103),
    ]:
        rng = np.random.default_rng(seed)
        df_s["y_sim"] = generate_series(
            df_s, enc_groups, 5.0, np.inf, kernel="exp", phi_jitter_deg=3.0, T_err_hr=6.0,
            sb_ar_frac=0.30, sb_ar_tau_hr=0.4, white_frac=0.25,
            mix_tm_frac=max(0.45 - f_st, 0.0), mix_tm_tau_hr=2.5, rng=rng,
        )
        pe_s, _ = build_pair_stats(df_s, col="y_sim", sigma_det_hr=None, dt_min_hr=0.33, dt_max_hr=14.0, stride=2)
        el_s = sorted(pe_s.keys())
        _, srows = run_profile_for_sigcap((pe_s, el_s, 3.0, [0.0, 4.0 / 9.0, 1.0]))
        syn_cal.append({
            "case": lbl, "true_f_stat_total": f_st, "true_alpha_s_meso": f_st / 0.45,
            "rows": srows,
        })

    out = {
        "profile_loeo_wilcoxon": profiles,
        "synthetic_mirror_calibration_sig3": syn_cal,
        "tau_free_crev_ratio": {
            "obs_crev_14_28_ci95_hi_encsub": crev_enc_hi,
            "obs_crev_14_28_ci95_hi_nosub": crev_no_hi,
            "models": tau_free_rows,
        },
    }
    with open(args.out_json, "w") as f:
        json.dump(clean_json(out), f, indent=2)
    print(f"\n[done] Wrote {args.out_json} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
