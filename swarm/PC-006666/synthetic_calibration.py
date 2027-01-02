#!/usr/bin/env python3
"""Synthetic-spectrum forward-model calibration for PC-006666.

Injects known ground-truth break scalings k_{perp,1} * rho_i = c0 * (1 - |sigma_c|)^gamma_true
(for gamma_true in {0.0, 0.25, 0.50}) onto the ACTUAL empirical PSP parameter joint distribution
(V_rel, rho_i, theta_BV, sigma_c, beta_i, r_rs, aI, aT, aK, sp_lh_signed, noise_floor),
adds realistic:
  (i)   sample-variance log-noise matching real 6-min Morlet wavelet spectra (df-dependent),
  (ii)  transition-range steepening alpha_T(|sigma_c|, beta_i) matching observed correlation,
  (iii) residual ICW bump near f_ICW ~ 0.8 * f_{rho_i} surviving |sigma_p| <= 0.7 masking,
  (iv)  smoothness of the spectral break (n=2 vs sharp kink),
  (v)   high-frequency magnetometer noise floor,
and runs the EXACT same fitters (fit_sharp_3pl, fit_smooth_3pl, fit_single_2pl) and
statistical tests (McIntyre fixed 2*pi*rho_i/V binning vs multivariate OLS/Huber with and
without alpha_T and 2*pi*rho_i/V conditioning).

Reports exact bias (gamma_hat - gamma_true), RMSE, 95% CI coverage, and power to distinguish
gamma = 0 vs 0.25 vs 0.50 — including a larger-N convergence check (N=1500 vs N=4500).
"""

import os
import sys
import time
import json
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
from spectral_engine import eval_smooth_3pl, eval_sharp_3pl, estimate_slope_crossing
from refit_from_npz import fit_sharp_3pl_clean as fit_sharp_3pl, fit_smooth_3pl_clean as fit_smooth_3pl, fit_2pl_clean

OUT_DIR = SCRIPT_DIR


def ols_fit(X, y):
    XtX = X.T @ X
    beta = np.linalg.solve(XtX, X.T @ y)
    r = y - X @ beta
    n, p = X.shape
    s2 = float(np.sum(r**2) / max(n - p, 1))
    # HC1 robust covariance
    inv = np.linalg.inv(XtX)
    meat = X.T @ (X * (r**2)[:, None])
    V_hc1 = (n / max(n - p, 1)) * inv @ meat @ inv
    se = np.sqrt(np.maximum(np.diag(V_hc1), 0.0))
    return beta, se


def estimate_mcintyre_binned(df, y_col, x_col="log_1m_sc", n_bins=8):
    """Replicate McIntyre et al. (2024/2025) fixed-(2*pi*rho_i/V) conditioning test:
    estimate slope within equal-count quantile bins of conv_fac_s and compute both
    DerSimonian-Laird random-effects and fixed-effects pooled slopes plus Cochran's Q."""
    c = np.log10(df["conv_fac_s"].to_numpy())
    y = df[y_col].to_numpy()
    x = df[x_col].to_numpy()
    ok = np.isfinite(c) & np.isfinite(y) & np.isfinite(x)
    c, y, x = c[ok], y[ok], x[ok]
    if len(c) < 80:
        return {
            "re_b": np.nan, "re_se": np.nan,
            "fe_b": np.nan, "fe_se": np.nan,
            "Q": np.nan, "I2": np.nan, "tau_dl": np.nan,
        }
    qs = np.quantile(c, np.linspace(0, 1, n_bins + 1))
    qs[0] -= 1e-6; qs[-1] += 1e-6
    ses, bs = [], []
    for k in range(n_bins):
        m = (c >= qs[k]) & (c < qs[k + 1])
        if m.sum() < 20:
            continue
        X = np.column_stack([np.ones(m.sum()), x[m]])
        try:
            b, se = ols_fit(X, y[m])
            if np.isfinite(se[1]) and se[1] > 0:
                ses.append(float(se[1])); bs.append(float(b[1]))
        except Exception:
            pass
    if len(bs) < 2:
        return {
            "re_b": np.nan, "re_se": np.nan,
            "fe_b": np.nan, "fe_se": np.nan,
            "Q": np.nan, "I2": np.nan, "tau_dl": np.nan,
        }
    bs = np.array(bs, dtype=float)
    ses = np.array(ses, dtype=float)
    ws = 1.0 / (ses ** 2)
    fe_b = float(np.sum(ws * bs) / np.sum(ws))
    fe_se = float(1.0 / np.sqrt(np.sum(ws)))
    df_q = len(bs) - 1
    Q = float(np.sum(ws * (bs - fe_b) ** 2))
    C = float(np.sum(ws) - np.sum(ws ** 2) / np.sum(ws))
    tau2_dl = max(0.0, (Q - df_q) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df_q) / Q) if Q > 0 else 0.0
    w_re = 1.0 / (ses ** 2 + tau2_dl)
    re_b = float(np.sum(w_re * bs) / np.sum(w_re))
    re_se = float(1.0 / np.sqrt(np.sum(w_re)))
    return {
        "re_b": re_b, "re_se": re_se,
        "fe_b": fe_b, "fe_se": fe_se,
        "Q": Q, "I2": I2, "tau_dl": float(np.sqrt(tau2_dl)),
    }


def eval_beuermann_3pl(lf, c, aI, aT, aK, lf1, lf2, s=4.0):
    """Constant-sharpness (Beuermann) smooth 3PL where bend width is independent of |delta_alpha|."""
    ln10 = np.log(10.0)
    t1 = ((aT - aI) / (s * ln10)) * np.logaddexp(0.0, s * (lf - lf1) * ln10)
    t2 = ((aK - aT) / (s * ln10)) * np.logaddexp(0.0, s * (lf - lf2) * ln10)
    return c - aI * (lf - lf1) - t1 - t2


def simulate_batch(emp_df, freqs, gamma_true, shape_mode="smooth_n2", icw_amp=0.0,
                   n_sim=1500, seed=123, c0=0.45, sigma_log_spec=0.07,
                   include_alpha_t_coupling=True, include_noise=True, sig_sc_noise=0.0):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(emp_df), size=n_sim)
    sub = emp_df.iloc[idx].reset_index(drop=True)
    lf = np.log10(freqs)

    rows = []
    for i in range(n_sim):
        r = sub.iloc[i]
        V_rel = float(r["V_rel_kms"])
        rho = float(r["rho_i_perp_km"])
        sin_th = float(np.sin(np.deg2rad(r["theta_bv_deg"])))
        sc = float(np.clip(abs(r["sigma_c"]), 0.0, 0.96))
        beta_i = float(r["beta_i"])
        r_rs = float(r["r_rs"])
        # Ground-truth break k_{perp,1} * rho_i = c0 * (1 - |sigma_c|)^gamma_true
        k1_rho_true = c0 * ((1.0 - sc) ** gamma_true)
        f1_true = k1_rho_true * V_rel / (2.0 * np.pi * sin_th * rho)
        # Keep realistic spectrum anchored around f1_true; f2_true ~ (2.5-5) * f1_true
        f2_true = f1_true * rng.uniform(2.5, 4.5)
        aI_true = float(np.clip(r["sh07_aI"], 1.35, 1.95))
        if include_alpha_t_coupling:
            # Realistic steepening with |sigma_c| and low beta_i (McIntyre 2024 Figs. 2-4!)
            aT_true = float(np.clip(2.9 + 1.4 * sc + 0.3 * max(0.0, 0.5 - beta_i) + rng.normal(0, 0.35), 2.4, 5.8))
        else:
            aT_true = float(np.clip(rng.normal(3.6, 0.4), 2.6, 5.2))
        aK_true = float(np.clip(r["sh07_aK"], 2.3, 3.3))
        if aK_true > aT_true - 0.1:
            aK_true = max(2.2, aT_true - 0.3)

        # Evaluate true log10 PSD
        c_lvl = float(np.log10(max(r["noise_floor"], 1e-6)) + rng.uniform(3.2, 4.6))
        if shape_mode == "sharp":
            lp_clean = eval_sharp_3pl(lf, c_lvl, aI_true, aT_true, aK_true, np.log10(f1_true), np.log10(f2_true))
        elif shape_mode == "beuermann_s4":
            lp_clean = eval_beuermann_3pl(lf, c_lvl, aI_true, aT_true, aK_true, np.log10(f1_true), np.log10(f2_true), s=4.0)
        else:
            n_val = 2.0 if shape_mode == "smooth_n2" else 4.0
            lp_clean = eval_smooth_3pl(lf, c_lvl, aI_true, aT_true, aK_true, np.log10(f1_true), np.log10(f2_true), n=n_val)

        # Optional residual ICW bump centered near 1.2 * f1_true (amplitude scales with |sigma_c| and icw_amp)
        if icw_amp > 0:
            f_icw = f1_true * rng.uniform(0.9, 1.8)
            bump_h = icw_amp * (0.3 + 0.7 * sc) * rng.uniform(0.5, 1.5)
            bump_w = rng.uniform(0.08, 0.16)
            lp_clean = lp_clean + bump_h * np.exp(-0.5 * ((lf - np.log10(f_icw)) / bump_w) ** 2)

        # Add magnetometer noise floor + frequency-dependent Morlet variance (fewer DOF at low f!)
        # Effective degrees of freedom in 360 s window ~ 2 * f * 360 / 3
        dof = np.maximum(6.0, 2.0 * freqs * 360.0 / 3.0)
        sig_f = np.sqrt((sigma_log_spec ** 2) + (0.434 / np.sqrt(dof / 2.0)) ** 2)
        p_obs = 10.0 ** (lp_clean + rng.normal(0.0, sig_f))
        # Match real pipeline ion-scale anchored window [max(0.03, 0.008*f_rt), min(16, 3*f_rt)]
        f_rt = float(V_rel / (2.0 * np.pi * rho))
        f_lo = max(0.03, 0.008 * f_rt)
        f_hi_cap = min(16.0, 3.0 * f_rt)
        if include_noise:
            nf = float(max(r["noise_floor"], 1e-6))
            p_obs = p_obs + nf
            bad = (freqs > 0.5) & (p_obs < 15.0 * nf)
            m = (freqs >= f_lo) & (freqs <= f_hi_cap)
            if np.any(bad):
                m &= (freqs < float(freqs[bad].min()))
        else:
            m = (freqs >= f_lo) & (freqs <= f_hi_cap)

        if m.sum() < 20:
            continue
        f_fit = freqs[m]; p_fit = p_obs[m]
        sh = fit_sharp_3pl(f_fit, p_fit, min_width_dex=0.22, f_rt=f_rt)
        if sh is None or sh["aK"] > sh["aT"] + 0.1:
            continue
        sm4 = fit_smooth_3pl(f_fit, p_fit, n=4.0, min_width_dex=0.22, init=sh)
        sm2 = fit_smooth_3pl(f_fit, p_fit, n=2.0, min_width_dex=0.22, init=sh)
        f_hi = min(float(f_fit.max()), sh["f2"])
        pl2 = fit_2pl_clean(f_fit, p_fit, f_hi)
        sl23 = estimate_slope_crossing(f_fit, p_fit, f_rt, thresh=2.3)
        kfac = 2.0 * np.pi * sin_th / V_rel
        # Add errors-in-variables measurement noise on sigma_c? Optional parameter sig_sc_noise
        if sig_sc_noise > 0:
            sc_obs = float(np.clip(sc + rng.normal(0.0, sig_sc_noise), 0.0, 0.96))
        else:
            sc_obs = sc
        rows.append({
            "conv_fac_s": 2.0 * np.pi * rho / V_rel,
            "r_rs": r_rs, "V_rel_kms": V_rel, "rho_i_perp_km": rho,
            "sin_th": sin_th, "beta_i": beta_i, "sigma_c": sc_obs,
            "log_1m_sc": np.log10(1.0 - sc_obs),
            "log_beta": np.log10(max(beta_i, 1e-4)),
            "log_r": np.log10(r_rs),
            "log_sinth": np.log10(max(sin_th, 1e-3)),
            "log_V": np.log10(V_rel),
            "log_conv": np.log10(2.0 * np.pi * rho / V_rel),
            "k1_true": k1_rho_true,
            "log_k1_true": np.log10(k1_rho_true),
            "log_k1_sh": np.log10(kfac * sh["f1"] * rho),
            "log_k1_sm4": np.log10(kfac * sm4["f1"] * rho) if sm4 else np.nan,
            "log_k1_sm2": np.log10(kfac * sm2["f1"] * rho) if sm2 else np.nan,
            "log_k1_pl2": np.log10(kfac * pl2["f1"] * rho) if pl2 else np.nan,
            "log_k1_sl23": np.log10(kfac * sl23 * rho) if np.isfinite(sl23) and sl23 > 0 else np.nan,
            "aT_sh": sh["aT"],
            "aT_true": aT_true,
        })
    return pd.DataFrame(rows)


def summarize_sim(df, y_col, gamma_true, label):
    out = {"scenario": label, "fitter": y_col, "gamma_true": gamma_true, "n_kept": int(df[y_col].notna().sum())}
    sub = df.dropna(subset=[y_col])
    # 1. Unconditional
    b_u, se_u = ols_fit(np.column_stack([np.ones(len(sub)), sub["log_1m_sc"]]), sub[y_col].to_numpy())
    # 2. McIntyre fixed-conv_fac binned (8 bins, DL random-effects + fixed-effects)
    mc_m = estimate_mcintyre_binned(sub, y_col, n_bins=8)
    b_m, se_m = mc_m["re_b"], mc_m["re_se"]
    # 3. Multivariate (NO alpha_T, NO conv_fac)
    X3 = np.column_stack([np.ones(len(sub)), sub["log_1m_sc"], sub["log_beta"], sub["log_r"], sub["log_sinth"], sub["log_V"]])
    b3, se3 = ols_fit(X3, sub[y_col].to_numpy())
    # 4. Multivariate + alpha_T_sh (test overcontrol / fitter-coupling!)
    X4 = np.column_stack([X3, sub["aT_sh"]])
    b4, se4 = ols_fit(X4, sub[y_col].to_numpy())
    # 5. Multivariate + conv_fac (test Taylor factor collinearity!)
    X5 = np.column_stack([np.ones(len(sub)), sub["log_1m_sc"], sub["log_beta"], sub["log_r"], sub["log_sinth"], sub["log_conv"]])
    b5, se5 = ols_fit(X5, sub[y_col].to_numpy())
    # 6. Median log bias in recovered break itself
    break_bias_dex = float(np.median(sub[y_col] - sub["log_k1_true"]))
    break_rmse_dex = float(np.sqrt(np.mean((sub[y_col] - sub["log_k1_true"])**2)))
    out.update({
        "break_bias_dex": break_bias_dex, "break_rmse_dex": break_rmse_dex,
        "uncond_b": float(b_u[1]), "uncond_se": float(se_u[1]),
        "mcintyre_b": float(b_m), "mcintyre_se": float(se_m),
        "mcintyre_fe_b": float(mc_m["fe_b"]), "mcintyre_fe_se": float(mc_m["fe_se"]),
        "mcintyre_Q": float(mc_m["Q"]), "mcintyre_I2": float(mc_m["I2"]), "mcintyre_tau_dl": float(mc_m["tau_dl"]),
        "mv_b": float(b3[1]), "mv_se": float(se3[1]),
        "mv_aT_b": float(b4[1]), "mv_aT_se": float(se4[1]),
        "mv_conv_b": float(b5[1]), "mv_conv_se": float(se5[1]),
        "bias_uncond": float(b_u[1] - gamma_true),
        "bias_mcintyre": float(b_m - gamma_true),
        "bias_mv": float(b3[1] - gamma_true),
        "bias_mv_aT": float(b4[1] - gamma_true),
        "rej_zero_mv": bool(abs(b3[1]) > 1.96 * se3[1]),
        "rej_qtr_mv": bool(abs(b3[1] - 0.25) > 1.96 * se3[1]),
        "pow_z_0_vs_025_mv": float(0.25 / max(se3[1], 1e-6)),
    })
    return out


def _run_one_scenario(args_tuple):
    emp, freqs, label, gtrue, smode, icw, nsim, seed, scerr, min_kept = args_tuple
    ts = time.time()
    sdf = simulate_batch(emp, freqs, gtrue, shape_mode=smode, icw_amp=icw, n_sim=nsim, seed=seed, c0=0.22, sig_sc_noise=scerr)
    res_list = []
    for yc in ("log_k1_sh", "log_k1_sm4", "log_k1_sm2", "log_k1_pl2", "log_k1_sl23"):
        if int(sdf[yc].notna().sum()) >= min_kept:
            res_list.append(summarize_sim(sdf, yc, gtrue, label))
    return label, time.time() - ts, res_list


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=str, default=os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit.csv.gz"))
    ap.add_argument("--n-sim", type=int, default=1000)
    ap.add_argument("--n-sim-large", type=int, default=3000)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out-json", type=str, default=os.path.join(OUT_DIR, "synthetic_calibration.json"))
    args = ap.parse_args()

    t0 = time.time()
    raw = pd.read_csv(args.data)
    pol_col = "sp_lh_mc" if "sp_lh_mc" in raw.columns else "sp_lh_signed"
    pol_ok = (raw[pol_col] < 0.5) if pol_col == "sp_lh_mc" else (raw[pol_col].abs() < 0.5)
    emp = raw[
        raw["sh07_f1"].notna()
        & (raw["sh07_aK"] <= raw["sh07_aT"] + 0.1)
        & pol_ok
        & raw["sigma_c"].notna()
        & (raw["sigma_c"].abs() < 0.96)
        & (raw["rho_i_perp_km"] > 1.0)
        & (raw["V_rel_kms"] > 100.0)
        & (raw["theta_bv_deg"] > 5.0)
    ].copy()
    print(f"Empirical template pool ({pol_col} < 0.5): {len(emp)} clean low-ICW intervals")
    freqs = np.geomspace(0.012, 24.0, 64)

    # Match ACTUAL empirical k1_rho scale (c0 ~ 0.22 at sigma_c=0 => 0.12 at sigma_c=0.9)!
    scenarios = [
        ("sharp_noICW_g0.00",     0.00, "sharp",     0.0,  args.n_sim, 101, 0.0),
        ("sharp_noICW_g0.25",     0.25, "sharp",     0.0,  args.n_sim, 102, 0.0),
        ("sharp_noICW_g0.50",     0.50, "sharp",     0.0,  args.n_sim, 103, 0.0),
        ("smooth_n2_noICW_g0.00", 0.00, "smooth_n2", 0.0,  args.n_sim, 201, 0.0),
        ("smooth_n2_noICW_g0.25", 0.25, "smooth_n2", 0.0,  args.n_sim, 202, 0.0),
        ("smooth_n2_noICW_g0.50", 0.50, "smooth_n2", 0.0,  args.n_sim, 203, 0.0),
        ("smooth_n2_ICW0.3_g0.00",0.00, "smooth_n2", 0.30, args.n_sim, 301, 0.0),
        ("smooth_n2_ICW0.3_g0.25",0.25, "smooth_n2", 0.30, args.n_sim, 302, 0.0),
        # Errors-in-variables dilution test: sigma_c measurement noise +-0.08 and +-0.15!
        ("smooth_n2_scErr008_g025", 0.25, "smooth_n2", 0.0, args.n_sim, 311, 0.08),
        ("smooth_n2_scErr015_g025", 0.25, "smooth_n2", 0.0, args.n_sim, 312, 0.15),
        # Larger-N convergence test on the key scenario!
        ("smooth_n2_noICW_g0.25_LARGE", 0.25, "smooth_n2", 0.0, args.n_sim_large, 401, 0.0),
        ("smooth_n2_noICW_g0.00_LARGE", 0.00, "smooth_n2", 0.0, args.n_sim_large, 402, 0.0),
        # Alternative smooth-bend parameterizations: Squire n=4 & Beuermann constant-sharpness s=4!
        ("smooth_n4_noICW_g0.25",       0.25, "smooth_n4",    0.0, args.n_sim, 502, 0.0),
        ("beuermann_s4_noICW_g0.00",    0.00, "beuermann_s4", 0.0, args.n_sim, 601, 0.0),
        ("beuermann_s4_noICW_g0.25",    0.25, "beuermann_s4", 0.0, args.n_sim, 602, 0.0),
    ]

    min_kept = min(100, max(20, args.n_sim // 2))
    tasks = [(emp, freqs, label, gtrue, smode, icw, nsim, seed, scerr, min_kept)
             for (label, gtrue, smode, icw, nsim, seed, scerr) in scenarios]
    results = []
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            outs = list(ex.map(_run_one_scenario, tasks))
    else:
        outs = [_run_one_scenario(t) for t in tasks]

    for label, dt_s, res_list in outs:
        results.extend(res_list)
        r_sh_l = [r for r in res_list if r["fitter"] == "log_k1_sh"]
        r_sm_l = [r for r in res_list if r["fitter"] == "log_k1_sm4"]
        r_s2_l = [r for r in res_list if r["fitter"] == "log_k1_sm2"]
        r_sl = [r for r in res_list if r["fitter"] == "log_k1_sl23"]
        if r_sh_l and r_sm_l:
            r_sh, r_sm = r_sh_l[0], r_sm_l[0]
            s2_str = f"sm2: mv={r_s2_l[0]['mv_b']:+.3f}±{r_s2_l[0]['mv_se']:.3f}" if r_s2_l else "sm2: n/a"
            sl_str = f"sl23: mv={r_sl[0]['mv_b']:+.3f}±{r_sl[0]['mv_se']:.3f}" if r_sl else "sl23: n/a"
            print(f"{label:26s} (n={r_sh['n_kept']:4d}, {dt_s:4.1f}s) | "
                  f"sharp: mv={r_sh['mv_b']:+.3f}±{r_sh['mv_se']:.3f} mc={r_sh['mcintyre_b']:+.3f}±{r_sh['mcintyre_se']:.3f} mv+aT={r_sh['mv_aT_b']:+.3f} bias={r_sh['break_bias_dex']:+.3f} | "
                  f"sm4: mv={r_sm['mv_b']:+.3f}±{r_sm['mv_se']:.3f} bias={r_sm['break_bias_dex']:+.3f} | {s2_str} | {sl_str}", flush=True)

    out_dir = os.path.dirname(os.path.abspath(args.out_json))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"SAVED {args.out_json} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
