#!/usr/bin/env python3
"""
Module 1 for PC-003180: Analytical PTA Timing-Model & Finite-Baseline
Spectral-Leakage Transmission Matrix W_k(f; T_obs), Equal-Baseline Gaussian KL Bias Analysis,
Sign-Reversing Infrared-Cutoff Bifurcation, and Physical-Turnover Quadrature Amplification.

Key findings verified within the idealized equal-baseline Gaussian-KL model:
  1. Exact quadratic spin-down projection P_perp = G G^T produces an exact continuous-frequency
     transmission kernel W_k(f; T_obs) with IR screening W_k(f) ~ (f T_obs)^6 as f -> 0+ and
     asymptotic cubic-Legendre sub-fundamental leakage scaling ~ k^{-2} across bins k = 1..N_f.
  2. In a naive post-fit periodogram (ignoring inter-frequency covariance after P_perp),
     bin 1 loses 90.8% of its variance while sub-fundamental k^{-2} leakage swamps high bins
     (R_14 = 94.3), severely flattening the apparent slope from 4.333 to 1.98 (Delta_gamma = -2.35).
  3. In the exact G-projected enterprise Gaussian likelihood C_std = G^T F Phi F^T G + sigma_w^2 I,
     exact Gaussian KL divergence minimization shows a sign-reversing bifurcation controlled by
     the infrared cutoff ratio x_IR = f_min * T_obs:
       - Regime I (Unbroken continuous power law, x_IR <= 0.30): spectral leakage causes tiny
         STEEPENING (Delta_gamma > 0 for both NG15 16.03 yr 14f and EPTA DR2new 10.3 yr 9f),
         NOT flattening! Extending the basis to sub-fundamental modes down to 1/(3T) shifts gamma
         downward in direction consistent with Ferranti+2026 (2511.21933 Sec. 3.1.3: -0.12 +/- 0.14).
       - Regime II (IR-truncated / sparse / turned-over spectrum, x_IR in [0.5, 1.0]): standard
         midpoint quadrature S(1/T)/T overpredicts bin-1 power, causing strong artificial
         FLATTENING up to Delta_gamma ~ -0.80 (DR2new) and -0.57 (NG15 14f) at x_IR = 1.0.
  4. Physical-turnover quadrature amplification: even for a smooth environmental turnover
     S(f) = [1 + (f_env/f)^{10/3}]^{-1}, standard enterprise adds an extra flattening bias of
     Delta_gamma_quad ~ -0.14 (EPTA DR2new) and -0.07 (NG15 14f) at f_env = 2 nHz.
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

BASE_DIR = Path(__file__).resolve().parent
YEAR_S = 365.25 * 86_400.0
F_YR = 1.0 / YEAR_S


def build_timing_and_fourier_bases(T_obs_yr, n_toa=160, n_f=14, include_annual=False, sub_fund_factors=()):
    T_s = T_obs_yr * YEAR_S
    u = np.linspace(-1.0, 1.0, n_toa)
    t = 0.5 * T_s * u

    cols = [np.ones(n_toa), u, u**2]
    if include_annual:
        cols.append(np.cos(2.0 * math.pi * t / YEAR_S))
        cols.append(np.sin(2.0 * math.pi * t / YEAR_S))
    M = np.column_stack(cols)
    U, _, _ = np.linalg.svd(M, full_matrices=True)
    G = U[:, M.shape[1]:]

    freqs_sub = np.array([fac / T_s for fac in sub_fund_factors], dtype=float)
    freqs_std = np.arange(1, n_f + 1, dtype=float) / T_s
    freqs = np.concatenate([freqs_sub, freqs_std])

    F_cols = []
    for fj in freqs:
        F_cols.append(np.cos(2.0 * math.pi * fj * t))
        F_cols.append(np.sin(2.0 * math.pi * fj * t))
    F = np.column_stack(F_cols)

    if len(freqs_sub) == 0:
        df = np.full(len(freqs), 1.0 / T_s)
    else:
        edges = np.zeros(len(freqs) + 1)
        edges[0] = 0.5 * freqs[0]
        edges[1:-1] = 0.5 * (freqs[:-1] + freqs[1:])
        edges[-1] = freqs[-1] + 0.5 / T_s
        df = np.diff(edges)
    return t, T_s, G, F, freqs, df


def psd_power_law(f_hz, A_yr, gamma):
    return (A_yr**2 / (12.0 * math.pi**2)) * ((f_hz / F_YR)**(-gamma)) * (YEAR_S**3)


def true_postfit_covariance(t, G, A_yr, gamma, sigma_w_s, f_min_over_T=1e-3, f_max_over_T=60.0,
                            n_fquad=2500, f_env_hz=0.0, kappa_env=10.0 / 3.0):
    T_s = float(t[-1] - t[0])
    f_min = f_min_over_T / T_s
    f_max = f_max_over_T / T_s
    n1 = n_fquad // 3
    n2 = n_fquad - n1
    f1 = np.geomspace(f_min, max(2.0 / T_s, f_min * 1.05), n1, endpoint=False)
    f2 = np.linspace(max(2.0 / T_s, f_min * 1.05), f_max, n2)
    f_grid = np.concatenate([f1, f2])
    df = np.diff(f_grid)
    w_f = np.zeros_like(f_grid)
    w_f[0], w_f[-1] = 0.5 * df[0], 0.5 * df[-1]
    w_f[1:-1] = 0.5 * (df[:-1] + df[1:])

    S_f = psd_power_law(f_grid, A_yr, gamma)
    if f_env_hz > 0.0:
        S_f = S_f / (1.0 + (f_env_hz / f_grid)**kappa_env)
    weights = w_f * S_f

    n_g = G.shape[1]
    C_red = np.zeros((n_g, n_g), dtype=float)
    chunk = 250
    for i0 in range(0, len(f_grid), chunk):
        fc = f_grid[i0:i0 + chunk]
        wc = weights[i0:i0 + chunk]
        phase = 2.0 * math.pi * t[:, None] * fc[None, :]
        Gc = G.T @ np.cos(phase)
        Gs = G.T @ np.sin(phase)
        C_red += (Gc * wc[None, :]) @ Gc.T + (Gs * wc[None, :]) @ Gs.T

    C_G = C_red + (sigma_w_s**2) * np.eye(n_g)
    return 0.5 * (C_G + C_G.T), f_grid, w_f


def compute_transmission_kernel(t, T_s, G, n_f=14):
    n_toa = len(t)
    P_perp = G @ G.T
    f_eval = np.concatenate([
        np.geomspace(1e-3 / T_s, 0.999 / T_s, 400),
        np.linspace(1.0 / T_s, (n_f + 4.0) / T_s, 1200),
    ])
    df_eval = np.diff(f_eval)
    w_eval = np.zeros_like(f_eval)
    w_eval[0], w_eval[-1] = 0.5 * df_eval[0], 0.5 * df_eval[-1]
    w_eval[1:-1] = 0.5 * (df_eval[:-1] + df_eval[1:])

    W = np.zeros((n_f, len(f_eval)), dtype=float)
    phase_f = 2.0 * math.pi * t[:, None] * f_eval[None, :]
    cos_f = P_perp @ np.cos(phase_f)
    sin_f = P_perp @ np.sin(phase_f)
    for k in range(1, n_f + 1):
        fk = k / T_s
        ck = np.cos(2.0 * math.pi * fk * t)
        sk = np.sin(2.0 * math.pi * fk * t)
        c_proj = (ck @ cos_f)**2 + (ck @ sin_f)**2
        s_proj = (sk @ cos_f)**2 + (sk @ sin_f)**2
        W[k - 1] = (2.0 / (n_toa**2)) * (c_proj + s_proj)
    return f_eval, w_eval, W


def fit_kl_power_law_bias(C_G_true, G, F, freqs, df, sigma_w_s, A_init, gamma_init=4.333):
    GF = G.T @ F
    n_g = GF.shape[0]
    inv_w2 = 1.0 / (sigma_w_s**2)
    GF_T_GF = GF.T @ GF
    GF_T_Ctrue_GF = GF.T @ C_G_true @ GF
    tr_Ctrue = float(np.trace(C_G_true))
    sign_t, logdet_true = np.linalg.slogdet(C_G_true)
    assert sign_t > 0

    def kl_obj(params):
        log10_A, gamma = params
        if gamma < 0.2 or gamma > 7.5 or log10_A < -17.5 or log10_A > -12.0:
            return 1e12
        A = 10.0**log10_A
        phi_1d = psd_power_law(freqs, A, gamma) * df
        phi = np.repeat(phi_1d, 2)
        if np.any(phi <= 0) or np.any(~np.isfinite(phi)):
            return 1e12
        Sigma = np.diag(1.0 / phi) + inv_w2 * GF_T_GF
        try:
            L = np.linalg.cholesky(Sigma)
        except np.linalg.LinAlgError:
            return 1e12
        logdet_model = n_g * math.log(sigma_w_s**2) + float(np.sum(np.log(phi))) + 2.0 * float(np.sum(np.log(np.diag(L))))
        X = np.linalg.solve(L.T, np.linalg.solve(L, GF_T_Ctrue_GF))
        tr_term = inv_w2 * tr_Ctrue - (inv_w2**2) * float(np.trace(X))
        return 0.5 * (logdet_model + tr_term - logdet_true - n_g)

    res = minimize(kl_obj, x0=[math.log10(A_init), gamma_init], method="Nelder-Mead",
                   options={"xatol": 1e-7, "fatol": 1e-10, "maxiter": 2500})
    log10_A_hat, gamma_hat = float(res.x[0]), float(res.x[1])
    return {
        "log10_A_hat": log10_A_hat,
        "A_hat": 10.0**log10_A_hat,
        "gamma_hat": gamma_hat,
        "delta_gamma": gamma_hat - gamma_init,
        "kl_div": float(res.fun),
    }


def validate_kl_with_mc(C_G_true, G, F, freqs, df, sigma_w_s, A_true, gamma_true, n_pulsars=25, n_reals=40, seed=2026):
    rng = np.random.default_rng(seed)
    L_true = np.linalg.cholesky(C_G_true)
    n_g = C_G_true.shape[0]
    GF = G.T @ F
    inv_w2 = 1.0 / (sigma_w_s**2)
    GF_T_GF = GF.T @ GF
    gammas, logAs = [], []
    for _ in range(n_reals):
        Z = rng.standard_normal((n_g, n_pulsars))
        R = L_true @ Z
        C_emp = (R @ R.T) / n_pulsars
        GF_T_Cemp_GF = GF.T @ C_emp @ GF
        tr_Cemp = float(np.trace(C_emp))

        def nll(params):
            log10_A, gam = params
            if gam < 0.5 or gam > 7.5 or log10_A < -17.0 or log10_A > -12.0:
                return 1e12
            phi = np.repeat(psd_power_law(freqs, 10.0**log10_A, gam) * df, 2)
            Sigma = np.diag(1.0 / phi) + inv_w2 * GF_T_GF
            try:
                L = np.linalg.cholesky(Sigma)
            except np.linalg.LinAlgError:
                return 1e12
            ld = n_g * math.log(sigma_w_s**2) + float(np.sum(np.log(phi))) + 2.0 * float(np.sum(np.log(np.diag(L))))
            X = np.linalg.solve(L.T, np.linalg.solve(L, GF_T_Cemp_GF))
            return 0.5 * (ld + inv_w2 * tr_Cemp - (inv_w2**2) * float(np.trace(X)))

        opt = minimize(nll, x0=[math.log10(A_true), gamma_true], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-7})
        logAs.append(float(opt.x[0]))
        gammas.append(float(opt.x[1]))
    return {
        "n_pulsars": n_pulsars, "n_reals": n_reals,
        "mean_gamma_MC": float(np.mean(gammas)), "sem_gamma_MC": float(np.std(gammas, ddof=1) / math.sqrt(n_reals)),
        "med_gamma_MC": float(np.median(gammas)), "std_gamma_MC": float(np.std(gammas, ddof=1)),
        "mean_log10A_MC": float(np.mean(logAs)),
    }


def fit_heterogeneous_baseline_kl(T_list_yr, T_max_yr, n_f, sigma_w_s, A_true, gamma_true,
                                  x_ir=1e-3, cadence_per_yr=10.0, n_fquad=1500):
    """
    Exact multi-pulsar heterogeneous-baseline Gaussian KL leakage bias on a global
    enterprise frequency grid f_k = k / T_max (k = 1..n_f). Each pulsar p has its own
    span T_p <= T_max and quadratic spin-down projection G_p; independent per-pulsar
    KL divergences sum directly.
    """
    T_max_s = T_max_yr * YEAR_S
    freqs = np.arange(1, n_f + 1, dtype=float) / T_max_s
    df = np.full(n_f, 1.0 / T_max_s)
    pulsars = []
    for Tp in T_list_yr:
        Tp_s = Tp * YEAR_S
        n_toa = max(30, int(round(Tp * cadence_per_yr)))
        u = np.linspace(-1.0, 1.0, n_toa)
        t = 0.5 * Tp_s * u
        M = np.column_stack([np.ones(n_toa), u, u**2])
        U, _, _ = np.linalg.svd(M, full_matrices=True)
        G = U[:, 3:]
        F_cols = []
        for fj in freqs:
            F_cols.append(np.cos(2.0 * math.pi * fj * t))
            F_cols.append(np.sin(2.0 * math.pi * fj * t))
        F = np.column_stack(F_cols)
        C_true, _, _ = true_postfit_covariance(
            t, G, A_true, gamma_true, sigma_w_s,
            f_min_over_T=x_ir * (Tp / T_max_yr), f_max_over_T=60.0 * (Tp / T_max_yr),
            n_fquad=n_fquad,
        )
        GF = G.T @ F
        n_g = GF.shape[0]
        sign_t, ld_t = np.linalg.slogdet(C_true)
        assert sign_t > 0
        pulsars.append((GF.T @ GF, GF.T @ C_true @ GF, float(np.trace(C_true)), ld_t, n_g))

    inv_w2 = 1.0 / (sigma_w_s**2)

    def kl_obj(params):
        log10_A, gamma = params
        if gamma < 0.2 or gamma > 7.5 or log10_A < -17.5 or log10_A > -12.0:
            return 1e12
        phi = np.repeat(psd_power_law(freqs, 10.0**log10_A, gamma) * df, 2)
        if np.any(phi <= 0) or np.any(~np.isfinite(phi)):
            return 1e12
        inv_phi = np.diag(1.0 / phi)
        sum_lp = float(np.sum(np.log(phi)))
        tot = 0.0
        for GF_T_GF, GF_T_C_GF, tr_C, ld_t, n_g in pulsars:
            Sig = inv_phi + inv_w2 * GF_T_GF
            try:
                L = np.linalg.cholesky(Sig)
            except np.linalg.LinAlgError:
                return 1e12
            ld_m = n_g * math.log(sigma_w_s**2) + sum_lp + 2.0 * float(np.sum(np.log(np.diag(L))))
            X = np.linalg.solve(L.T, np.linalg.solve(L, GF_T_C_GF))
            tot += 0.5 * (ld_m + inv_w2 * tr_C - (inv_w2**2) * float(np.trace(X)) - ld_t - n_g)
        return tot

    res = minimize(kl_obj, x0=[math.log10(A_true), gamma_true], method="Nelder-Mead",
                   options={"xatol": 1e-6, "fatol": 1e-9, "maxiter": 2500})
    return {
        "T_list_yr": list(T_list_yr), "T_max_yr": T_max_yr, "N_f": n_f,
        "sigma_w_us": sigma_w_s * 1e6, "x_ir": x_ir,
        "log10_A_hat": float(res.x[0]), "gamma_hat": float(res.x[1]),
        "delta_gamma": float(res.x[1] - gamma_true), "kl_div": float(res.fun),
    }


def run():
    A_true = 2.1e-15
    gamma_true = 13.0 / 3.0

    # 1. Exact Transmission Kernel W_k(f; T_obs=16.03 yr) + Naive Periodogram Bias
    print("=== 1. EXACT SPECTRAL TRANSMISSION KERNEL W_k(f; T_obs=16.03 yr) ===")
    t16, Ts16, G16, F16, freqs16, df16 = build_timing_and_fourier_bases(16.03, n_toa=160, n_f=14)
    f_ev, w_ev, W16 = compute_transmission_kernel(t16, Ts16, G16, n_f=14)
    S_ev = psd_power_law(f_ev, A_true, gamma_true)
    sub_mask = f_ev < (1.0 / Ts16)
    kernel_rows = []
    rho2_posts = []
    for k in range(14):
        fk = (k + 1) / Ts16
        rho2_true = psd_power_law(fk, A_true, gamma_true) / Ts16
        rho2_post = float(np.sum(w_ev * S_ev * W16[k]))
        rho2_sub = float(np.sum(w_ev[sub_mask] * S_ev[sub_mask] * W16[k, sub_mask]))
        rho2_posts.append(rho2_post)
        kernel_rows.append({
            "bin": k + 1, "f_nHz": fk * 1e9, "rho2_true": rho2_true, "rho2_post": rho2_post,
            "ratio_post_over_true": rho2_post / rho2_true,
            "frac_sub_fundamental": rho2_sub / rho2_post,
            "k2_Psub": ((k + 1)**2) * rho2_sub,
        })
    rho2_posts = np.array(rho2_posts)
    gamma_per_5f = float(-np.polyfit(np.log(freqs16[:5]), np.log(rho2_posts[:5]), 1)[0])
    gamma_per_14f = float(-np.polyfit(np.log(freqs16), np.log(rho2_posts), 1)[0])
    print(f"  Bin 1 suppression R_1={kernel_rows[0]['ratio_post_over_true']:.4f}, Bin 14 leakage R_14={kernel_rows[13]['ratio_post_over_true']:.2f}")
    print(f"  Naive post-fit periodogram slope: 5f gamma={gamma_per_5f:.4f} (d_g={gamma_per_5f-gamma_true:+.4f}), 14f gamma={gamma_per_14f:.4f} (d_g={gamma_per_14f-gamma_true:+.4f})")

    # 2. Convergence Check over (n_toa, n_fquad, f_min*T) holding white-noise PSD S_w = 2 sigma_w^2 T / N_toa FIXED
    print("\n=== 2. CONVERGENCE OF EXACT KL BIAS (T=10.3 yr EPTA DR2new, N_f=9, fixed S_w at N_toa=160, sig_w=0.3 us) ===")
    conv_rows = []
    for n_toa, n_fq, fmin in [(100, 1000, 1e-2), (160, 2000, 1e-3), (240, 3000, 1e-4), (320, 4000, 1e-4)]:
        sw_c = 0.3e-6 * math.sqrt(n_toa / 160.0)
        t_c, _, G_c, F_c, fr_c, df_c = build_timing_and_fourier_bases(10.3, n_toa=n_toa, n_f=9)
        C_c, _, _ = true_postfit_covariance(t_c, G_c, A_true, gamma_true, sw_c, f_min_over_T=fmin, n_fquad=n_fq)
        fit_c = fit_kl_power_law_bias(C_c, G_c, F_c, fr_c, df_c, sw_c, A_true, gamma_true)
        conv_rows.append({"n_toa": n_toa, "n_fquad": n_fq, "fmin_T": fmin, "sigma_w_us": sw_c * 1e6, **fit_c})
        print(f"  N_toa={n_toa:3d} (sig_w={sw_c*1e6:.3f}us), N_fq={n_fq:4d}, f_min*T={fmin:5.0e}: gamma_KL={fit_c['gamma_hat']:.5f} (d_g={fit_c['delta_gamma']:+.5f})")

    # 3. PTA Baselines & Sub-Fundamental Modes (Unbroken Power Law)
    print("\n=== 3. EXACT KL BIAS ACROSS PTA BASELINES (UNBROKEN f^{-13/3} POWER LAW) ===")
    scenarios = [
        ("EPTA_5yr_lowWN",     5.0,   5, 0.2e-6, False, ()),
        ("EPTA_DR2new_10yr",  10.3,   9, 0.3e-6, False, ()),
        ("EPTA_DR2new_0.1us", 10.3,   9, 0.1e-6, False, ()),
        ("EPTA_DR2new_1.0us", 10.3,   9, 1.0e-6, False, ()),
        ("EPTA_DR2new_sub13", 10.3,   9, 0.3e-6, False, (1.0 / 3.0, 2.0 / 3.0)),
        ("EPTA_DR2new_sub14", 10.3,   9, 0.3e-6, False, (0.25, 0.5)),
        ("NG15_16yr_5f",      16.03,  5, 0.3e-6, False, ()),
        ("NG15_16yr_14f",     16.03, 14, 0.3e-6, False, ()),
        ("NG15_16yr_14f_ann", 16.03, 14, 0.3e-6, True,  ()),
        ("NG15_16yr_sub14",   16.03, 14, 0.3e-6, False, (0.25, 0.5)),
        ("EPTA_DR2full_25yr",     24.8,  14, 0.5e-6, False, ()),
        ("EPTA_DR2full_25yr_24f", 24.8,  24, 0.5e-6, False, ()),
        ("IPTA_DR3_30yr",         30.0,  20, 0.2e-6, False, ()),
    ]
    scen_results = {}
    for name, Tyr, nf, sw, ann, subf in scenarios:
        n_t = 160
        t_s, _, G_s, F_s, fr_s, df_s = build_timing_and_fourier_bases(Tyr, n_toa=n_t, n_f=nf, include_annual=ann, sub_fund_factors=subf)
        C_s, _, _ = true_postfit_covariance(t_s, G_s, A_true, gamma_true, sw, f_min_over_T=1e-3, n_fquad=2000)
        fit_s = fit_kl_power_law_bias(C_s, G_s, F_s, fr_s, df_s, sw, A_true, gamma_true)
        scen_results[name] = {"T_yr": Tyr, "N_f": nf, "sigma_w_us": sw * 1e6, "annual": ann, "sub_fund": list(subf), **fit_s}
        print(f"  {name:20s} (T={Tyr:5.2f}y, Nf={nf:2d}): gamma_KL={fit_s['gamma_hat']:.4f} (d_g={fit_s['delta_gamma']:+.4f}), A_KL={fit_s['A_hat']*1e15:.3f}e-15")

    # 4. Sign-Reversing IR Cutoff Bifurcation x_IR = f_min * T_obs
    print("\n=== 4. SIGN-REVERSING IR-CUTOFF BIFURCATION x_IR = f_min * T_obs ===")
    ir_bifurcation = {}
    for label, Tyr, nf in [("EPTA_DR2new_10yr", 10.3, 9), ("NG15_16yr_5f", 16.03, 5), ("NG15_16yr_14f", 16.03, 14)]:
        t_b, _, G_b, F_b, fr_b, df_b = build_timing_and_fourier_bases(Tyr, n_toa=160, n_f=nf)
        rows = []
        for xir in [1e-3, 0.1, 0.3, 0.5, 0.7, 0.85, 1.0]:
            C_b, _, _ = true_postfit_covariance(t_b, G_b, A_true, gamma_true, 0.3e-6, f_min_over_T=xir, n_fquad=2000)
            fb = fit_kl_power_law_bias(C_b, G_b, F_b, fr_b, df_b, 0.3e-6, A_true, gamma_true)
            rows.append({"f_min_T": xir, **fb})
        ir_bifurcation[label] = rows
        print(f"  {label:18s}: d_g(x=1e-3)={rows[0]['delta_gamma']:+.4f}, d_g(x=0.5)={rows[3]['delta_gamma']:+.4f}, d_g(x=0.7)={rows[4]['delta_gamma']:+.4f}, d_g(x=1.0)={rows[6]['delta_gamma']:+.4f}")

    # 5. Physical Environmental Turnover Quadrature Amplification (Continuous vs Binned Enterprise)
    print("\n=== 5. PHYSICAL-TURNOVER QUADRATURE AMPLIFICATION ===")
    turnover_amp = {}
    for label, Tyr, nf in [("EPTA_DR2new_10yr", 10.3, 9), ("NG15_16yr_14f", 16.03, 14)]:
        t_a, _, G_a, F_a, fr_a, df_a = build_timing_and_fourier_bases(Tyr, n_toa=160, n_f=nf)
        GF_a = G_a.T @ F_a
        rows = []
        for f_env_nHz in [0.0, 1.0, 2.0, 3.0, 5.0]:
            C_cont, _, _ = true_postfit_covariance(t_a, G_a, A_true, gamma_true, 0.3e-6, f_min_over_T=1e-3,
                                                   n_fquad=2000, f_env_hz=f_env_nHz * 1e-9, kappa_env=10.0 / 3.0)
            f_cont = fit_kl_power_law_bias(C_cont, G_a, F_a, fr_a, df_a, 0.3e-6, A_true, gamma_true)
            S_bin = psd_power_law(fr_a, A_true, gamma_true)
            if f_env_nHz > 0.0:
                S_bin = S_bin / (1.0 + ((f_env_nHz * 1e-9) / fr_a)**(10.0 / 3.0))
            phi_bin = np.repeat(S_bin * df_a, 2)
            C_bin = (GF_a * phi_bin[None, :]) @ GF_a.T + ((0.3e-6)**2) * np.eye(G_a.shape[1])
            f_bin = fit_kl_power_law_bias(C_bin, G_a, F_a, fr_a, df_a, 0.3e-6, A_true, gamma_true)
            rows.append({
                "f_env_nHz": f_env_nHz,
                "gamma_cont_KL": f_cont["gamma_hat"],
                "gamma_binned_KL": f_bin["gamma_hat"],
                "extra_quad_bias": f_cont["gamma_hat"] - f_bin["gamma_hat"],
            })
        turnover_amp[label] = rows
        print(f"  {label:18s}: " + " | ".join(f"f_env={r['f_env_nHz']:.0f}nHz: {r['extra_quad_bias']:+.4f}" for r in rows))

    # 6. Direct Time-Domain Monte Carlo Validation
    print("\n=== 6. TIME-DOMAIN MONTE CARLO VALIDATION (25 pulsars x 40 arrays) ===")
    mc_val = {}
    for label, Tyr, nf, sw in [("EPTA_DR2new_10yr", 10.3, 9, 0.3e-6), ("NG15_16yr_14f", 16.03, 14, 0.3e-6)]:
        t_m, _, G_m, F_m, fr_m, df_m = build_timing_and_fourier_bases(Tyr, n_toa=160, n_f=nf)
        C_m, _, _ = true_postfit_covariance(t_m, G_m, A_true, gamma_true, sw, f_min_over_T=1e-3, n_fquad=2000)
        mc = validate_kl_with_mc(C_m, G_m, F_m, fr_m, df_m, sw, A_true, gamma_true, n_pulsars=25, n_reals=40)
        mc_val[label] = mc
        kl_g = scen_results[label]["gamma_hat"]
        print(f"  {label:18s}: KL={kl_g:.4f} vs MC mean={mc['mean_gamma_MC']:.4f} +/- {mc['sem_gamma_MC']:.4f} (med={mc['med_gamma_MC']:.4f})")

    # 7. Heterogeneous Pulsar Baseline Sensitivity Check (global enterprise grid f_k = k / T_max)
    print("\n=== 7. HETEROGENEOUS-BASELINE KL LEAKAGE SENSITIVITY CHECK ===")
    het_results = {}
    for hlbl, Tlist, Tmax, nf, sw, xir in [
        ("NG15_het_unbroken",        [4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.03], 16.03, 14, 0.3e-6, 1e-3),
        ("NG15_het_xIR1",            [4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.03], 16.03, 14, 0.3e-6, 1.0),
        ("EPTA_DR2full_het_unbroken", [10.3, 14.0, 18.0, 21.0, 24.8],          24.8,  24, 0.5e-6, 1e-3),
        ("EPTA_DR2full_het_xIR1",     [10.3, 14.0, 18.0, 21.0, 24.8],          24.8,  24, 0.5e-6, 1.0),
    ]:
        hr = fit_heterogeneous_baseline_kl(Tlist, Tmax, nf, sw, A_true, gamma_true, x_ir=xir)
        het_results[hlbl] = hr
        print(f"  {hlbl:28s}: gamma_KL={hr['gamma_hat']:.4f} (d_g={hr['delta_gamma']:+.4f}), KL={hr['kl_div']:.5f}")

    out = {
        "transmission_kernel_NG15": kernel_rows,
        "naive_periodogram_NG15": {"gamma_5f": gamma_per_5f, "gamma_14f": gamma_per_14f,
                                   "delta_gamma_5f": gamma_per_5f - gamma_true, "delta_gamma_14f": gamma_per_14f - gamma_true},
        "convergence": conv_rows,
        "scenarios": scen_results,
        "ir_cutoff_bifurcation": ir_bifurcation,
        "turnover_quadrature_amplification": turnover_amp,
        "mc_validation": mc_val,
        "heterogeneous_baselines": het_results,
    }
    with open(BASE_DIR / "spectral_leakage_results.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    run()
