#!/usr/bin/env python3
"""
Exact continuous-space-time synthetic forward-model recovery, combined static-pattern
controls (mapping error + short-lag fluctuations), adversarial kernel/breaking-point
tests, static-fraction mixture bounds, and discrete-patch controls for PC-007145.

Evaluated directly on the real PSP E01-E28 trajectories (r = 9.85-74.3 Rs, exact HCS/gap
masks, stride=2, min_cnt=120 matching analyze_pc007145_v2.py) under BOTH:
  - det20 (sigma_det = 20 hr rolling Gaussian high-pass, matching original baseline)
  - detNone (radial normalization + encounter mean only, no rolling time detrending),
    plus same-longitude turnaround revisits (|dth| < 1.5 deg, dt = 14-28 hr) and
    mid-separation spatial sign check C_far (|dth| in [3.8, 7.0] deg, dt in [1.25, 3.1] hr).
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd

from analyze_pc007145_v2 import (
    agg_enc,
    build_pair_stats,
    clean_json,
    compute_revisit_curve,
    corr_mat,
    detect_patches,
    extract_corot_bands,
    fit_2d_global,
    prepare_df,
)

RS_KM = 6.957e5
R_SS_RS = 2.5
OMEGA_CARR_DEG_PER_HR = (360.0 / 25.38) / 24.0


def sample_rff(x_deg, t_hr, dth0, tau0, kernel="exp", n_feat=300, rng=None):
    k = (rng.standard_cauchy(n_feat) / dth0) if (kernel == "exp" and np.isfinite(dth0)) else (
        rng.normal(0.0, np.sqrt(2.0) / dth0, n_feat) if (kernel == "gauss" and np.isfinite(dth0)) else np.zeros(n_feat)
    )
    w = (rng.standard_cauchy(n_feat) / tau0) if (kernel == "exp" and np.isfinite(tau0)) else (
        rng.normal(0.0, np.sqrt(2.0) / tau0, n_feat) if (kernel == "gauss" and np.isfinite(tau0)) else np.zeros(n_feat)
    )
    k = np.clip(k, -20.0, 20.0)
    w = np.clip(w, -20.0, 20.0)
    ph = rng.uniform(0.0, 2.0 * np.pi, n_feat)
    y = np.zeros(len(x_deg), dtype=np.float64)
    amp = np.sqrt(2.0 / n_feat)
    for i in range(0, len(x_deg), 250):
        arg = x_deg[i:i + 250, None] * k[None, :] + t_hr[i:i + 250, None] * w[None, :] + ph[None, :]
        y[i:i + 250] = amp * np.sum(np.cos(arg), axis=1)
    return y


def sample_rff_2d(x_deg, y_deg, dth0, n_feat=300, rng=None):
    """2D isotropic exponential field exp(-r / dth0) via exact radial Fourier inverse CDF."""
    p = rng.uniform(0.0, 0.995, n_feat)
    kr = np.clip(np.sqrt((1.0 - p) ** (-2) - 1.0) / dth0, 0.0, 20.0)
    ang = rng.uniform(0.0, 2.0 * np.pi, n_feat)
    kx, ky = kr * np.cos(ang), kr * np.sin(ang)
    ph = rng.uniform(0.0, 2.0 * np.pi, n_feat)
    out = np.zeros(len(x_deg), dtype=np.float64)
    amp = np.sqrt(2.0 / n_feat)
    for i in range(0, len(x_deg), 250):
        arg = x_deg[i:i + 250, None] * kx[None, :] + y_deg[i:i + 250, None] * ky[None, :] + ph[None, :]
        out[i:i + 250] = amp * np.sum(np.cos(arg), axis=1)
    return out


def sample_bandpass(x_deg, lam0, sig_lnk=0.35, n_feat=300, rng=None):
    """Oscillatory/bandpass supergranular cell network centered at wavelength lam0 (no k->0 power)."""
    k0 = 2.0 * np.pi / lam0
    k = k0 * np.exp(rng.normal(0.0, sig_lnk, n_feat)) * rng.choice([-1.0, 1.0], n_feat)
    ph = rng.uniform(0.0, 2.0 * np.pi, n_feat)
    y = np.zeros(len(x_deg), dtype=np.float64)
    amp = np.sqrt(2.0 / n_feat)
    for i in range(0, len(x_deg), 250):
        y[i:i + 250] = amp * np.sum(np.cos(x_deg[i:i + 250, None] * k[None, :] + ph[None, :]), axis=1)
    return y


def sample_powerlaw_1d(x_deg, beta=0.9, kmin=2.0 * np.pi / 60.0, kmax=2.0 * np.pi / 0.3, n_feat=300, rng=None):
    """Static scale-free spatial field with P(k) ~ |k|^{-beta}."""
    u = rng.uniform(np.log(kmin), np.log(kmax), n_feat)
    k = np.exp(u) * rng.choice([-1.0, 1.0], n_feat)
    wt = np.abs(k) ** (0.5 * (1.0 - beta))
    wt = wt / np.sqrt(np.mean(wt ** 2))
    ph = rng.uniform(0.0, 2.0 * np.pi, n_feat)
    y = np.zeros(len(x_deg), dtype=np.float64)
    amp = np.sqrt(2.0 / n_feat)
    for i in range(0, len(x_deg), 250):
        y[i:i + 250] = amp * np.sum(wt[None, :] * np.cos(x_deg[i:i + 250, None] * k[None, :] + ph[None, :]), axis=1)
    return y


def ou_proc(n, dt_hr, sigma, tau_hr, rng):
    if sigma <= 0:
        return np.zeros(n)
    phi = np.exp(-dt_hr / tau_hr)
    s_in = sigma * np.sqrt(max(1.0 - phi * phi, 0.0))
    out = np.zeros(n)
    out[0] = rng.normal(0.0, sigma)
    e = rng.normal(0.0, s_in, n)
    for i in range(1, n):
        out[i] = phi * out[i - 1] + e[i]
    return out


def generate_series(df_base, enc_groups, dth0, tau0, kernel="exp",
                    ball_sig_v=0.0, emp_dv=False, phi_jitter_deg=0.0, lat_jitter_deg=0.0,
                    T_err_hr=6.0, sb_ar_frac=0.0, sb_ar_tau_hr=0.4, white_frac=0.0,
                    mix_tm_frac=0.0, mix_tm_tau_hr=2.5, non_gauss=None, rng=None):
    """Generate one synthetic realization along real PSP E01-E28 trajectories."""
    ys = np.full(len(df_base), np.nan, dtype=np.float64)
    t_all = df_base["t_hr"].values.astype(np.float64)
    lat_all = df_base["lat_deg"].values.astype(np.float64)
    phi_all = df_base["phi_eff"].values.astype(np.float64)
    r_all = df_base["r_rs"].values.astype(np.float64)
    vbg_all = df_base["vbg24_kms"].values.astype(np.float64)
    vr_all = df_base["VR_kms"].values.astype(np.float64)

    for _, idx in enc_groups.items():
        t = t_all[idx]
        lat = lat_all[idx]
        phi_obs = phi_all[idx]
        r_rs = r_all[idx]
        vbg = vbg_all[idx]
        vr = vr_all[idx]
        ok = np.isfinite(phi_obs) & np.isfinite(lat)
        n_ok = int(ok.sum())
        if n_ok < 40:
            continue
        x_true = np.cos(np.radians(lat[ok])) * phi_obs[ok]
        y_lat_true = lat[ok].copy()

        if emp_dv:
            vb_ok = np.where(np.isfinite(vbg[ok]) & (vbg[ok] > 150.0), vbg[ok], 350.0)
            sgn = rng.choice([-1.0, 1.0])
            dv = np.where(np.isfinite(vr[ok]), vr[ok] - vb_ok, 0.0) * sgn
            v_true = np.clip(vb_ok + dv, 150.0, 900.0)
            dphi_err = OMEGA_CARR_DEG_PER_HR * (r_rs[ok] - R_SS_RS) * RS_KM / 3600.0 * (1.0 / v_true - 1.0 / vb_ok)
            x_true = x_true + np.cos(np.radians(lat[ok])) * dphi_err
        elif ball_sig_v > 0:
            dv = ou_proc(n_ok, 1.0 / 6.0, ball_sig_v, T_err_hr, rng)
            vb_ok = np.where(np.isfinite(vbg[ok]) & (vbg[ok] > 150.0), vbg[ok], 350.0)
            v_true = np.clip(vb_ok + dv, 150.0, 900.0)
            dphi_err = OMEGA_CARR_DEG_PER_HR * (r_rs[ok] - R_SS_RS) * RS_KM / 3600.0 * (1.0 / v_true - 1.0 / vb_ok)
            x_true = x_true + np.cos(np.radians(lat[ok])) * dphi_err

        if phi_jitter_deg > 0:
            x_true = x_true + ou_proc(n_ok, 1.0 / 6.0, phi_jitter_deg, T_err_hr, rng)
        if lat_jitter_deg > 0:
            y_lat_true = y_lat_true + ou_proc(n_ok, 1.0 / 6.0, lat_jitter_deg, T_err_hr, rng)

        f_sig = max(1.0 - sb_ar_frac - white_frac - mix_tm_frac, 0.0)
        y_tot = np.zeros(n_ok, dtype=np.float64)
        if f_sig > 0:
            if kernel in ("exp", "gauss"):
                y_ok = sample_rff(x_true, t[ok], dth0, tau0, kernel=kernel, n_feat=300, rng=rng)
            elif kernel == "exp2d":
                y_ok = sample_rff_2d(x_true, y_lat_true, dth0, n_feat=300, rng=rng)
            elif kernel == "bandpass":
                y_ok = sample_bandpass(x_true, dth0, sig_lnk=0.35, n_feat=300, rng=rng)
            elif kernel == "powerlaw":
                y_ok = sample_powerlaw_1d(x_true, beta=0.9, n_feat=300, rng=rng)
            else:
                raise ValueError(kernel)
            if non_gauss == "relu2":
                y_ok = np.maximum(y_ok + 0.3, 0.0) ** 2
            y_ok = (y_ok - np.mean(y_ok)) / max(np.std(y_ok), 1e-9)
            y_tot = y_tot + np.sqrt(f_sig) * y_ok
        if mix_tm_frac > 0:
            yt = ou_proc(n_ok, 1.0 / 6.0, 1.0, mix_tm_tau_hr, rng)
            y_tot = y_tot + np.sqrt(mix_tm_frac) * yt
        if sb_ar_frac > 0:
            ar = ou_proc(n_ok, 1.0 / 6.0, 1.0, sb_ar_tau_hr, rng)
            y_tot = y_tot + np.sqrt(sb_ar_frac) * ar
        if white_frac > 0:
            y_tot = y_tot + np.sqrt(white_frac) * rng.normal(0.0, 1.0, n_ok)
        ys[idx[ok]] = y_tot
    return ys


def revisit_14_28_fast(df_sim, enc_groups, col="y_sim"):
    """Fast un-detrended (enc-mean only) same-longitude (|dth|<1.5 deg) revisit correlation at 14-28 hr."""
    sp = sx = sy = cn = 0.0
    for _, idx in enc_groups.items():
        sub = df_sim.iloc[idx]
        hc = sub["hcs_clean"].values.astype(bool)
        y = np.where(~hc, sub[col].values.astype(np.float64), np.nan)
        ok = np.isfinite(y) & np.isfinite(sub["phi_eff"].values) & np.isfinite(sub["lat_deg"].values)
        if ok.sum() < 100:
            continue
        ys = np.where(ok, (y - np.mean(y[ok])) / max(np.std(y[ok]), 1e-9), np.nan)
        hcs_cs = np.concatenate([[0], np.cumsum(hc.astype(np.int32))])
        si = np.arange(0, len(sub), 3)
        t = sub["t_hr"].values[si]
        phi = sub["phi_eff"].values[si]
        lat = sub["lat_deg"].values[si]
        ys_s = ys[si]
        ok_s = np.isfinite(ys_s)
        for lag in range(28, min(len(t), 58)):
            dt = t[lag:] - t[:-lag]
            m = ok_s[:-lag] & ok_s[lag:] & ((hcs_cs[si[lag:] + 1] - hcs_cs[si[:-lag]]) == 0) & (dt >= 14.0) & (dt < 28.0)
            if not m.any():
                continue
            dphi = phi[lag:][m] - phi[:-lag][m]
            dlat = lat[lag:][m] - lat[:-lag][m]
            cosl = np.cos(np.radians(0.5 * (lat[lag:][m] + lat[:-lag][m])))
            mn = np.sqrt((cosl * dphi) ** 2 + dlat ** 2) < 1.5
            if mn.any():
                a, b = ys_s[:-lag][m][mn], ys_s[lag:][m][mn]
                sp += (a * b).sum(); sx += (a * a).sum(); sy += (b * b).sum(); cn += mn.sum()
    return float(sp / np.sqrt(sx * sy)) if cn >= 200 else np.nan


def run_acf_scenario(df_base, enc_groups, name, group, dth0, tau0, kernel="exp", n_real=8,
                     ball_sig_v=0.0, emp_dv=False, phi_jitter_deg=0.0, lat_jitter_deg=0.0,
                     T_err_hr=6.0, sb_ar_frac=0.0, sb_ar_tau_hr=0.4, white_frac=0.0,
                     mix_tm_frac=0.0, mix_tm_tau_hr=2.5, non_gauss=None,
                     save_revisit_curve=False, seed=1234, rlm_hi=0.35307, cfar_lo=0.11807):
    rng = np.random.default_rng(seed)
    cols_keep = ["enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff",
                 "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr", "VR_kms"]
    df_sim = df_base[cols_keep].copy()

    keys_rec = [
        "dth0_20", "tau0_20", "r2_m_20", "r2_t_20", "r2_s_20", "rmse_m_20", "rmse_s_20", "rmse_t_20",
        "dth0_N", "tau0_N", "r2_m_N", "r2_t_N", "r2_s_N",
        "c_sh_N", "c_me_N", "c_lo_N", "r_lo_me_N", "c_far_N", "c_min_sp_N", "c_rev_14_28",
    ]
    rec = {k: [] for k in keys_rec}
    rev_curves = []

    for _ in range(n_real):
        df_sim["y_sim"] = generate_series(
            df_sim, enc_groups, dth0, tau0, kernel=kernel,
            ball_sig_v=ball_sig_v, emp_dv=emp_dv, phi_jitter_deg=phi_jitter_deg,
            lat_jitter_deg=lat_jitter_deg, T_err_hr=T_err_hr,
            sb_ar_frac=sb_ar_frac, sb_ar_tau_hr=sb_ar_tau_hr, white_frac=white_frac,
            mix_tm_frac=mix_tm_frac, mix_tm_tau_hr=mix_tm_tau_hr, non_gauss=non_gauss, rng=rng,
        )
        # det20
        pe20, _ = build_pair_stats(df_sim, col="y_sim", sigma_det_hr=20.0, dt_min_hr=0.33, dt_max_hr=14.0, stride=2)
        ag20 = agg_enc(pe20, sorted(pe20.keys()))
        c20 = corr_mat(ag20["sp2"], ag20["sxx2"], ag20["syy2"], ag20["cnt2"], min_cnt=120)
        with np.errstate(invalid="ignore", divide="ignore"):
            th20 = ag20["sth2"] / ag20["cnt2"]; dt20 = ag20["sdt2"] / ag20["cnt2"]
        fm20 = fit_2d_global(th20, dt20, c20, ag20["cnt2"], model="mixed_exp")
        fs20 = fit_2d_global(th20, dt20, c20, ag20["cnt2"], model="spatial_exp")
        ft20 = fit_2d_global(th20, dt20, c20, ag20["cnt2"], model="temporal_exp")

        # detNone
        peN, _ = build_pair_stats(df_sim, col="y_sim", sigma_det_hr=None, dt_min_hr=0.33, dt_max_hr=14.0, stride=2)
        agN = agg_enc(peN, sorted(peN.keys()))
        cN = corr_mat(agN["sp2"], agN["sxx2"], agN["syy2"], agN["cnt2"], min_cnt=120)
        with np.errstate(invalid="ignore", divide="ignore"):
            thN = agN["sth2"] / agN["cnt2"]; dtN = agN["sdt2"] / agN["cnt2"]
        fmN = fit_2d_global(thN, dtN, cN, agN["cnt2"], model="mixed_exp")
        fsN = fit_2d_global(thN, dtN, cN, agN["cnt2"], model="spatial_exp")
        ftN = fit_2d_global(thN, dtN, cN, agN["cnt2"], model="temporal_exp")
        bdN = extract_corot_bands(agN, min_cnt=120)

        if save_revisit_curve:
            rc = compute_revisit_curve(df_sim, col="y_sim", enc_sub=True, B_boot=0, stride=3)
            rev_curves.append([r["c_near"] for r in rc])
            crev = rc[5]["c_near"] if rc[5]["c_near"] is not None else np.nan
        else:
            crev = revisit_14_28_fast(df_sim, enc_groups, col="y_sim")

        rec["dth0_20"].append(fm20["params"]["dth0"]); rec["tau0_20"].append(fm20["params"]["tau0"])
        rec["r2_m_20"].append(fm20["w_r2"]); rec["r2_t_20"].append(ft20["w_r2"]); rec["r2_s_20"].append(fs20["w_r2"])
        rec["rmse_m_20"].append(fm20["w_rmse"]); rec["rmse_s_20"].append(fs20["w_rmse"]); rec["rmse_t_20"].append(ft20["w_rmse"])
        rec["dth0_N"].append(fmN["params"]["dth0"]); rec["tau0_N"].append(fmN["params"]["tau0"])
        rec["r2_m_N"].append(fmN["w_r2"]); rec["r2_t_N"].append(ftN["w_r2"]); rec["r2_s_N"].append(fsN["w_r2"])
        rec["c_sh_N"].append(bdN["c_sh"]); rec["c_me_N"].append(bdN["c_me"]); rec["c_lo_N"].append(bdN["c_lo"])
        rec["r_lo_me_N"].append(bdN["r_lo_me"]); rec["c_far_N"].append(bdN["c_far"]); rec["c_min_sp_N"].append(bdN["c_min_sp"])
        rec["c_rev_14_28"].append(crev)

    def summ(k):
        a = np.array([x for x in rec[k] if np.isfinite(x)])
        if len(a) == 0:
            return {"med": None, "iqr": [None, None], "min": None, "max": None}
        return {
            "med": float(np.median(a)),
            "iqr": [float(np.percentile(a, 25)), float(np.percentile(a, 75))],
            "min": float(np.min(a)),
            "max": float(np.max(a)),
        }

    out = {
        "scenario": name,
        "group": group,
        "kernel": kernel,
        "true_dth0": None if not np.isfinite(dth0) else float(dth0),
        "true_tau0": None if not np.isfinite(tau0) else float(tau0),
        "n_real": int(n_real),
        "cfg": {
            "ball_sig_v": ball_sig_v, "emp_dv": emp_dv, "phi_jitter_deg": phi_jitter_deg,
            "lat_jitter_deg": lat_jitter_deg, "T_err_hr": T_err_hr,
            "sb_ar_frac": sb_ar_frac, "sb_ar_tau_hr": sb_ar_tau_hr, "white_frac": white_frac,
            "mix_tm_frac": mix_tm_frac, "mix_tm_tau_hr": mix_tm_tau_hr, "non_gauss": non_gauss,
        },
        "d_rmse_sp_minus_mx_20_med": float(np.median(np.array(rec["rmse_s_20"]) - np.array(rec["rmse_m_20"]))),
        "d_rmse_tm_minus_mx_20_med": float(np.median(np.array(rec["rmse_t_20"]) - np.array(rec["rmse_m_20"]))),
        "frac_rlm_le_ci95": float(np.mean(np.array(rec["r_lo_me_N"]) <= rlm_hi)),
        "frac_cfar_ge_ci95": float(np.mean(np.array(rec["c_far_N"]) >= cfar_lo)),
        "frac_both_in_obs_ci": float(np.mean((np.array(rec["r_lo_me_N"]) <= rlm_hi) & (np.array(rec["c_far_N"]) >= cfar_lo))),
    }
    for k in keys_rec:
        out[k] = summ(k)
    for k in ("tau0_20", "r2_t_20", "r2_t_N", "c_me_N", "c_lo_N", "r_lo_me_N", "c_far_N", "c_rev_14_28"):
        out[f"raw_{k}"] = [None if not np.isfinite(x) else float(x) for x in rec[k]]
    if save_revisit_curve and rev_curves:
        rc_arr = np.array(rev_curves, dtype=np.float64)
        out["revisit_curve_near_med"] = [float(np.nanmedian(rc_arr[:, j])) for j in range(rc_arr.shape[1])]
        out["revisit_curve_near_iqr"] = [
            [float(np.nanpercentile(rc_arr[:, j], 25)), float(np.nanpercentile(rc_arr[:, j], 75))]
            for j in range(rc_arr.shape[1])
        ]

    print(
        f"  {name:28s} (N={n_real:2d}): det20[t={out['tau0_20']['med']:4.2f} R2t={out['r2_t_20']['med']:.3f}] | "
        f"detN[R2t={out['r2_t_N']['med']:.3f} Cme={out['c_me_N']['med']:.2f} Clo={out['c_lo_N']['med']:+.3f} "
        f"Rlm={out['r_lo_me_N']['med']:.2f} Crev={out['c_rev_14_28']['med']:+.3f} Cfar={out['c_far_N']['med']:+.3f}] "
        f"pass={out['frac_both_in_obs_ci']:.2f}"
    )
    return out


def run_discrete_controls(df_base, enc_groups, n_real=12):
    """Multi-realization discrete-patch controls addressing Review Point 2 (both det12 and detNone)."""
    cols_keep = ["enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff",
                 "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr", "VR_kms"]
    df_sim = df_base[cols_keep].copy()
    ve = np.array([0.0, 0.2, 0.4, 0.7, 1.3, 2.5, 6.0])

    specs = [
        ("sp5_clean",        dict(dth0=5.0, tau0=np.inf)),
        ("sp5_n50_nojit",    dict(dth0=5.0, tau0=np.inf, sb_ar_frac=0.50, sb_ar_tau_hr=0.4)),
        ("sp5_jit2_n45",     dict(dth0=5.0, tau0=np.inf, phi_jitter_deg=2.0, sb_ar_frac=0.45, sb_ar_tau_hr=0.4)),
        ("sp5_jit3_n50",     dict(dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.50, sb_ar_tau_hr=0.4)),
        ("sp5_V50_n50",      dict(dth0=5.0, tau0=np.inf, ball_sig_v=50.0, sb_ar_frac=0.50, sb_ar_tau_hr=0.4)),
        ("sp3_jit2_n45",     dict(dth0=3.0, tau0=np.inf, phi_jitter_deg=2.0, sb_ar_frac=0.45, sb_ar_tau_hr=0.4)),
        ("sp10_jit3_n50",    dict(dth0=10.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.50, sb_ar_tau_hr=0.4)),
        ("sp5_jit3_ar40_w25",dict(dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25)),
    ]
    out_list = []
    for s_idx, (nm, kw) in enumerate(specs):
        rng = np.random.default_rng(7000 + s_idx * 97)
        rec12 = {"n": [], "dur": [], "fwhm": [], "cad": [], "bin_dur": [], "bin_fwhm": [], "bin_cad": []}
        recN = {"n": [], "dur": [], "fwhm": [], "cad": [], "slow": [], "fast": []}
        for _ in range(n_real):
            df_sim["y_sim"] = generate_series(df_sim, enc_groups, rng=rng, **kw)
            p12 = detect_patches(df_sim, col="y_sim", sigma_sm_min=20.0, sigma_det_hr=12.0, z_thr=0.50)
            pN = detect_patches(df_sim, col="y_sim", sigma_sm_min=20.0, sigma_det_hr=None, z_thr=0.50)
            rec12["n"].append(len(p12))
            rec12["dur"].append(float(p12["dur_hr"].median()))
            rec12["fwhm"].append(float(p12["fwhm_hr"].median()))
            rec12["cad"].append(float(p12["cad_hr"].median()))
            bd, bf, bc = [], [], []
            for iv in range(len(ve) - 1):
                sl = p12[(p12["vss_dhr"] >= ve[iv]) & (p12["vss_dhr"] < ve[iv + 1])]
                bd.append(float(sl["dur_hr"].median()) if len(sl) else np.nan)
                bf.append(float(sl["fwhm_hr"].median()) if len(sl) else np.nan)
                bc.append(float(sl["cad_hr"].median()) if len(sl) and sl["cad_hr"].notna().any() else np.nan)
            rec12["bin_dur"].append(bd); rec12["bin_fwhm"].append(bf); rec12["bin_cad"].append(bc)

            recN["n"].append(len(pN))
            recN["dur"].append(float(pN["dur_hr"].median()))
            recN["fwhm"].append(float(pN["fwhm_hr"].median()))
            recN["cad"].append(float(pN["cad_hr"].median()))
            recN["slow"].append(float(pN[pN["vss_dhr"] < 0.2]["dur_hr"].median()))
            recN["fast"].append(float(pN[pN["vss_dhr"] > 1.3]["dur_hr"].median()))

        def sm(arr):
            a = np.array(arr, dtype=np.float64)
            return {"med": float(np.nanmedian(a)), "iqr": [float(np.nanpercentile(a, 25)), float(np.nanpercentile(a, 75))]}

        bd_a = np.array(rec12["bin_dur"]); bf_a = np.array(rec12["bin_fwhm"]); bc_a = np.array(rec12["bin_cad"])
        row = {
            "scenario": nm, "n_real": int(n_real),
            "det12": {
                "n_med": float(np.median(rec12["n"])),
                "dur_hr": sm(rec12["dur"]), "fwhm_hr": sm(rec12["fwhm"]), "cad_hr": sm(rec12["cad"]),
                "by_vss_dur_med": [float(np.nanmedian(bd_a[:, j])) for j in range(bd_a.shape[1])],
                "by_vss_fwhm_med": [float(np.nanmedian(bf_a[:, j])) for j in range(bf_a.shape[1])],
                "by_vss_cad_med": [float(np.nanmedian(bc_a[:, j])) for j in range(bc_a.shape[1])],
            },
            "detNone": {
                "n_med": float(np.median(recN["n"])),
                "dur_hr": sm(recN["dur"]), "fwhm_hr": sm(recN["fwhm"]), "cad_hr": sm(recN["cad"]),
                "slow_lt02_dur_hr": sm(recN["slow"]), "fast_gt13_dur_hr": sm(recN["fast"]),
            },
        }
        out_list.append(row)
        print(
            f"  [disc] {nm:18s} (N={n_real:2d}): det12[dur={row['det12']['dur_hr']['med']:.2f}, "
            f"fwhm={row['det12']['fwhm_hr']['med']:.2f}, cad={row['det12']['cad_hr']['med']:.2f}] | "
            f"detN[dur={row['detNone']['dur_hr']['med']:.2f}, fwhm={row['detNone']['fwhm_hr']['med']:.2f}, "
            f"cad={row['detNone']['cad_hr']['med']:.2f}]"
        )
    return out_list


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=".tmp/pc007145/psp_10min_patch_E01_E28.csv.gz")
    ap.add_argument("--analysis", default="analysis_results.json")
    ap.add_argument("--out-json", default="synthetic_results.json")
    ap.add_argument("--n-real", type=int, default=8)
    ap.add_argument("--n-real-core", type=int, default=12)
    args = ap.parse_args()
    t0 = time.time()

    df = prepare_df(pd.read_csv(args.data))
    enc_groups = {int(e): g.index.values for e, g in df.groupby("enc")}

    obs_dth0, obs_tau0 = 15.6, 2.01
    obs_rlm_hi, obs_cfar_lo = 0.35307, 0.11807
    if os.path.exists(args.analysis):
        an = json.load(open(args.analysis))
        p = an["fits_2d"]["mixed_exp"]["params"]
        obs_dth0 = min(max(p["dth0"], 1.5), 30.0)
        obs_tau0 = min(max(p["tau0"], 0.8), 15.0)
        uc = an.get("undetrended_corotation", {}).get("det_comparison", {}).get("detNone", {}).get("boot_ci95", {})
        if "r_lo_me" in uc and "c_far" in uc:
            obs_rlm_hi = float(uc["r_lo_me"]["ci95_hi"])
            obs_cfar_lo = float(uc["c_far"]["ci95_lo"])
        print(f"[init] Observed mixed_exp (dth0={obs_dth0:.2f} deg, tau0={obs_tau0:.2f} hr); CI95 bounds rlm<={obs_rlm_hi:.4f}, cfar>={obs_cfar_lo:.4f}")

    nr = args.n_real
    nc = args.n_real_core

    scenarios = [
        # 1. Single-perturbation & reference baselines
        dict(name="pure_spatial_3deg",        group="baseline", dth0=3.0,  tau0=np.inf, n_real=nr, seed=1),
        dict(name="pure_spatial_5deg",        group="baseline", dth0=5.0,  tau0=np.inf, n_real=nr, seed=2),
        dict(name="pure_spatial_10deg",       group="baseline", dth0=10.0, tau0=np.inf, n_real=nr, seed=3),
        dict(name="pure_temporal_1.6hr",      group="baseline", dth0=np.inf, tau0=1.6,  n_real=nr, seed=4),
        dict(name="mixed_5deg_1.6hr",         group="baseline", dth0=5.0,  tau0=1.6,    n_real=nr, seed=6),
        dict(name="mixed_obs_exp",            group="baseline", dth0=obs_dth0, tau0=obs_tau0, n_real=nr, seed=16),
        dict(name="pure_sp5_ballV50",         group="single_err", dth0=5.0, tau0=np.inf, ball_sig_v=50.0, n_real=nr, seed=9),
        dict(name="pure_sp5_phiJit3.0",       group="single_err", dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, n_real=nr, seed=12),
        dict(name="pure_sp5_SBnoise035",      group="single_err", dth0=5.0, tau0=np.inf, sb_ar_frac=0.35, sb_ar_tau_hr=0.35, n_real=nr, seed=13),

        # 2. Combined static-pattern controls (Review Point 1 core suite, N=12)
        dict(name="comb_sp3_jit2_n45",        group="combined_static", dth0=3.0,  tau0=np.inf, phi_jitter_deg=2.0, sb_ar_frac=0.45, sb_ar_tau_hr=0.4, n_real=nc, seed=101),
        dict(name="comb_sp5_jit2_n45",        group="combined_static", dth0=5.0,  tau0=np.inf, phi_jitter_deg=2.0, sb_ar_frac=0.45, sb_ar_tau_hr=0.4, n_real=nc, seed=102),
        dict(name="comb_sp5_jit3_n50",        group="combined_static", dth0=5.0,  tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.50, sb_ar_tau_hr=0.4, n_real=nc, seed=103),
        dict(name="comb_sp10_jit3_n50",       group="combined_static", dth0=10.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.50, sb_ar_tau_hr=0.4, n_real=nc, seed=104),
        dict(name="comb_sp3_V50_n45",         group="combined_static", dth0=3.0,  tau0=np.inf, ball_sig_v=50.0,    sb_ar_frac=0.45, sb_ar_tau_hr=0.4, n_real=nc, seed=105),
        dict(name="comb_sp5_V50_n50",         group="combined_static", dth0=5.0,  tau0=np.inf, ball_sig_v=50.0,    sb_ar_frac=0.50, sb_ar_tau_hr=0.4, n_real=nc, seed=106),
        dict(name="comb_sp10_V50_n50",        group="combined_static", dth0=10.0, tau0=np.inf, ball_sig_v=50.0,    sb_ar_frac=0.50, sb_ar_tau_hr=0.4, n_real=nc, seed=107),
        # Amplitude-matched combined controls (+ <10 min white noise so C_sh, C_me match data)
        dict(name="comb_sp5_jit3_ar40_w25",   group="combined_ampmatch", dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nc, save_revisit_curve=True, seed=108),
        dict(name="comb_sp5_V50_ar40_w25",    group="combined_ampmatch", dth0=5.0, tau0=np.inf, ball_sig_v=50.0,    sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nc, save_revisit_curve=True, seed=109),
        dict(name="comb_sp3_jit3_ar40_w20",   group="combined_ampmatch", dth0=3.0, tau0=np.inf, phi_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.20, n_real=nc, save_revisit_curve=True, seed=110),
        dict(name="comb_sp5_empDV_ar40_w25",  group="combined_ampmatch", dth0=5.0, tau0=np.inf, emp_dv=True,        sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nc, seed=111),

        # 3. Adversarial alternative kernels & breaking-point mapping errors
        dict(name="adv_gau5_jit3_ar40_w25",   group="adv_monotonic", dth0=5.0, tau0=np.inf, kernel="gauss",    phi_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=201),
        dict(name="adv_2D_sp5_jit3_ar40_w20", group="adv_monotonic", dth0=5.0, tau0=np.inf, kernel="exp2d",    phi_jitter_deg=3.0, lat_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.20, n_real=nr, seed=202),
        dict(name="adv_2D_sp3_jit3_ar40_w20", group="adv_monotonic", dth0=3.0, tau0=np.inf, kernel="exp2d",    phi_jitter_deg=3.0, lat_jitter_deg=3.0, sb_ar_frac=0.40, sb_ar_tau_hr=0.4, white_frac=0.20, n_real=nr, seed=203),
        dict(name="adv_pl09_jit3_ar35_w25",   group="adv_monotonic", dth0=5.0, tau0=np.inf, kernel="powerlaw", phi_jitter_deg=3.0, sb_ar_frac=0.35, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=204),
        dict(name="adv_exp5_jit6_T6_ar35w25", group="adv_extreme",   dth0=5.0, tau0=np.inf, phi_jitter_deg=6.0, T_err_hr=6.0, sb_ar_frac=0.35, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=205),
        dict(name="adv_exp5_jit10_T18_a35w25",group="adv_extreme",   dth0=5.0, tau0=np.inf, phi_jitter_deg=10.0, T_err_hr=18.0, sb_ar_frac=0.35, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=206),
        dict(name="adv_exp5_V100_T4_a35w25",  group="adv_extreme",   dth0=5.0, tau0=np.inf, ball_sig_v=100.0,   T_err_hr=4.0, sb_ar_frac=0.35, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=207),
        dict(name="adv_exp5_j3_ar50_tau0.8",  group="adv_extreme",   dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, T_err_hr=6.0, sb_ar_frac=0.50, sb_ar_tau_hr=0.8, white_frac=0.20, n_real=nr, seed=208),
        # Bandpass oscillatory static supergranular cell networks
        dict(name="adv_bp10_j3_T6_ar35w25",   group="adv_bandpass",  dth0=10.0, tau0=np.inf, kernel="bandpass", phi_jitter_deg=3.0, T_err_hr=6.0,  sb_ar_frac=0.35, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=209),
        dict(name="adv_bp10_j3_T12_ar30w25",  group="adv_bandpass",  dth0=10.0, tau0=np.inf, kernel="bandpass", phi_jitter_deg=3.0, T_err_hr=12.0, sb_ar_frac=0.30, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=210),
        dict(name="adv_bp10_relu2_j3_T12",    group="adv_bandpass",  dth0=10.0, tau0=np.inf, kernel="bandpass", non_gauss="relu2", phi_jitter_deg=3.0, T_err_hr=12.0, sb_ar_frac=0.30, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=211),

        # 4. Mixture static-fraction sweep (f_stat of exp5+3deg jit + f_tm of tau=2.5h + 0.30 ar0.4 + 0.25 white)
        dict(name="mix_fstat00_tm2.5",        group="mixture_bound", dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, mix_tm_frac=0.45, mix_tm_tau_hr=2.5, sb_ar_frac=0.30, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, save_revisit_curve=True, seed=301),
        dict(name="mix_fstat10_tm2.5",        group="mixture_bound", dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, mix_tm_frac=0.35, mix_tm_tau_hr=2.5, sb_ar_frac=0.30, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, save_revisit_curve=True, seed=302),
        dict(name="mix_fstat15_tm2.5",        group="mixture_bound", dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, mix_tm_frac=0.30, mix_tm_tau_hr=2.5, sb_ar_frac=0.30, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, save_revisit_curve=True, seed=303),
        dict(name="mix_fstat20_tm2.5",        group="mixture_bound", dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, mix_tm_frac=0.25, mix_tm_tau_hr=2.5, sb_ar_frac=0.30, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, save_revisit_curve=True, seed=304),
        dict(name="mix_fstat30_tm2.5",        group="mixture_bound", dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, mix_tm_frac=0.15, mix_tm_tau_hr=2.5, sb_ar_frac=0.30, sb_ar_tau_hr=0.4, white_frac=0.25, n_real=nr, seed=305),
    ]

    print(f"[acf-controls] Running {len(scenarios)} synthetic ACF control scenarios (stride=2, min_cnt=120)...")
    acf_res = [run_acf_scenario(df, enc_groups, rlm_hi=obs_rlm_hi, cfar_lo=obs_cfar_lo, **sc) for sc in scenarios]

    print(f"\n[discrete-controls] Running 8 discrete-patch control scenarios (N={nc} each, det12 + detNone)...")
    disc_res = run_discrete_controls(df, enc_groups, n_real=nc)

    out = {
        "obs_ci_bounds": {"r_lo_me_ci95_hi": obs_rlm_hi, "c_far_ci95_lo": obs_cfar_lo},
        "acf_controls": acf_res,
        "discrete_controls": disc_res,
    }
    with open(args.out_json, "w") as f:
        json.dump(clean_json(out), f, indent=2)
    print(f"[done] Wrote {args.out_json} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
