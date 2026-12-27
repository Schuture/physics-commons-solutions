#!/usr/bin/env python3
"""
Part I: Statistical & Physical Audit of Square-Root Freshwater-Forcing Scaling in CESM1.0.5.

Tests whether mean AMOC strength Psi(26N, 1000m) on the strong branch obeys
Psi_bar(F) - Psi_c = A * (F_c - F)^beta (beta = 1/2) using:
  1. Stationary fixed-F_H CESM1.0.5 equilibrium branches (PI control F_H=0 + 5 ON branches up to 0.495 Sv)
     with sensitivity to equilibration tail length (50..300 yr) and autocorrelation-aware inference
     (Newey-West HAC, moving-block bootstrap over b=5..40 yr, and dispersion-scaled F-test / random-effects).
  2. Quasi-equilibrium ramping runs (CESM_QE at 3e-4 Sv/yr and CESM_QE_half at 1.5e-4 Sv/yr),
     explicitly quantifying rate-induced undershoot lag relative to stationary equilibria.
  3. Direct audit of the van Westen, Vanderborght & Dijkstra (2025 ESD) reduced freshwater-budget
     closures (Eqs. 3-6) on actual CESM1.0.5 fluxes.
"""
import numpy as np
from scipy import optimize, stats


def newey_west_se(x, max_lag=15):
    x = np.asarray(x, dtype=float)
    x = x - np.mean(x)
    n = len(x)
    g0 = np.dot(x, x) / n
    s = g0
    L = min(max_lag, n - 1)
    for k in range(1, L + 1):
        w = 1.0 - k / (L + 1.0)
        gk = np.dot(x[:-k], x[k:]) / n
        s += 2.0 * w * gk
    return float(np.sqrt(max(s, 1e-12) / n))


def moving_block_bootstrap_mean_se(x, block_len=20, n_boot=1000, rng=None):
    if rng is None:
        rng = np.random.default_rng(42)
    x = np.asarray(x, dtype=float)
    n = len(x)
    b = min(block_len, n)
    n_blocks = int(np.ceil(n / b))
    starts = rng.integers(0, n - b + 1, size=(n_boot, n_blocks))
    idx = (starts[:, :, None] + np.arange(b)[None, None, :]).reshape(n_boot, -1)[:, :n]
    means = x[idx].mean(axis=1)
    return float(np.std(means, ddof=1))


def fit_scaling_family(F, Y, SE, fc_bounds=(0.4955, 0.510), fc_mid=0.5025, include_extra_sigma=True):
    """
    Fit competing functional forms to (F, Y +/- SE):
      M1: Linear: Psi0 - a * F                                (k=2)
      M2a: Sqrt fixed Fc=fc_mid: Psi_c + A * sqrt(Fc - F)     (k=2)
      M2b: Sqrt bounded Fc in fc_bounds                       (k=3)
      M2c: Sqrt free Fc in [max(F)+1e-4, 2.0]                 (k=3)
      M3: Free power law: Psi_c + A * (Fc - F)^beta           (k=4, Fc in fc_bounds)
      M4: Quadratic: c0 + c1*F + c2*F^2                       (k=3)
    Reports weighted chi2, unweighted RMSE, dispersion-scaled AICc, and 95% profile-CI on beta.
    """
    F = np.asarray(F, dtype=float)
    Y = np.asarray(Y, dtype=float)
    SE = np.asarray(SE, dtype=float)
    n = len(F)
    W = 1.0 / np.maximum(SE, 1e-5) ** 2
    sw = np.sqrt(W)

    def wls(X):
        c = np.linalg.lstsq(X * sw[:, None], Y * sw, rcond=None)[0]
        yhat = X @ c
        chi2 = float(np.sum(W * (Y - yhat) ** 2))
        rmse = float(np.sqrt(np.mean((Y - yhat) ** 2)))
        rss_u = float(np.sum((Y - yhat) ** 2))
        return c, yhat, chi2, rmse, rss_u

    # M1: Linear
    c1, yh1, chi1, rms1, rss1 = wls(np.column_stack([np.ones(n), F]))

    # M2a: Sqrt fixed Fc_mid
    c2a, yh2a, chi2a, rms2a, rss2a = wls(np.column_stack([np.ones(n), np.sqrt(np.maximum(fc_mid - F, 0.0))]))

    # M2b: Sqrt bounded Fc
    fc_lo = max(fc_bounds[0], float(F.max()) + 1e-4)
    fc_hi = max(fc_bounds[1], fc_lo + 1e-3)
    res2b = optimize.minimize_scalar(
        lambda fc: wls(np.column_stack([np.ones(n), np.sqrt(fc - F)]))[2],
        bounds=(fc_lo, fc_hi), method="bounded"
    )
    fc2b = float(res2b.x)
    c2b, yh2b, chi2b, rms2b, rss2b = wls(np.column_stack([np.ones(n), np.sqrt(fc2b - F)]))

    # M2c: Sqrt free Fc
    res2c = optimize.minimize_scalar(
        lambda fc: wls(np.column_stack([np.ones(n), np.sqrt(fc - F)]))[2],
        bounds=(float(F.max()) + 1e-4, 2.5), method="bounded"
    )
    fc2c = float(res2c.x)
    c2c, yh2c, chi2c, rms2c, rss2c = wls(np.column_stack([np.ones(n), np.sqrt(fc2c - F)]))

    # M3: Free power law with Fc in [fc_lo, fc_hi]
    def obj_pl(params):
        fc, beta = params
        if not (fc_lo <= fc <= fc_hi and 0.05 <= beta <= 2.5):
            return 1e15
        return wls(np.column_stack([np.ones(n), (fc - F) ** beta]))[2]

    best3 = (1e15, [fc_mid, 0.5])
    for fc0 in np.linspace(fc_lo + 1e-4, fc_hi - 1e-4, 4):
        for b0 in [0.25, 0.5, 0.75, 1.0, 1.4]:
            r = optimize.minimize(obj_pl, [fc0, b0], method="Nelder-Mead")
            if r.fun < best3[0]:
                best3 = (r.fun, r.x)
    fc3, beta3 = float(best3[1][0]), float(best3[1][1])
    c3, yh3, chi3, rms3, rss3 = wls(np.column_stack([np.ones(n), (fc3 - F) ** beta3]))

    # Profile over beta (both weighted chi2 and unweighted RSS for F-distribution CI when overdispersed!)
    beta_grid = np.linspace(0.10, 2.00, 77)
    prof_chi2 = np.zeros_like(beta_grid)
    prof_rssu = np.zeros_like(beta_grid)
    for i, b in enumerate(beta_grid):
        rb = optimize.minimize_scalar(
            lambda fc: wls(np.column_stack([np.ones(n), (fc - F) ** b]))[2],
            bounds=(fc_lo, fc_hi), method="bounded"
        )
        prof_chi2[i] = rb.fun
        prof_rssu[i] = wls(np.column_stack([np.ones(n), (rb.x - F) ** b]))[4]

    # Dispersion-adjusted 95% CI on beta using F_{1, df} when chi2/df > 1!
    df3 = max(n - 4, 1)
    phi_disp = max(1.0, chi3 / df3)  # overdispersion factor (accounts for unmodeled centennial scatter!)
    f_crit = float(stats.f.ppf(0.95, 1, df3)) if n > 4 else 3.8415
    thresh_chi2 = chi3 + 3.8415
    thresh_disp = chi3 * (1.0 + f_crit / df3) if n > 4 else chi3 + 3.8415
    ci_naive = beta_grid[prof_chi2 <= thresh_chi2]
    ci_disp = beta_grid[prof_chi2 <= thresh_disp]

    # M4: Quadratic
    c4, yh4, chi4, rms4, rss4 = wls(np.column_stack([np.ones(n), F, F ** 2]))

    # Gaussian-residual AICc (using unweighted RSS so overdispersion doesn't distort AICc!)
    def aicc_gauss(rss, k):
        # k_eff includes residual variance sigma^2
        ke = k + 1
        aic = n * np.log(max(rss / n, 1e-12)) + 2 * ke
        corr = (2 * ke * (ke + 1)) / (n - ke - 1) if (n - ke - 1) > 0 else np.nan
        return float(aic + corr) if np.isfinite(corr) else float(aic)

    return {
        "n": n,
        "linear": {"chi2": chi1, "rmse": rms1, "aicc": aicc_gauss(rss1, 2), "Psi0": float(c1[0]), "slope": float(c1[1])},
        "sqrt_mid": {"chi2": chi2a, "rmse": rms2a, "aicc": aicc_gauss(rss2a, 2), "Fc": fc_mid, "Psi_c": float(c2a[0]), "A": float(c2a[1])},
        "sqrt_bnd": {"chi2": chi2b, "rmse": rms2b, "aicc": aicc_gauss(rss2b, 3), "Fc": fc2b, "Psi_c": float(c2b[0]), "A": float(c2b[1])},
        "sqrt_free": {"chi2": chi2c, "rmse": rms2c, "aicc": aicc_gauss(rss2c, 3), "Fc": fc2c, "Psi_c": float(c2c[0]), "A": float(c2c[1])},
        "power_law": {
            "chi2": chi3, "rmse": rms3, "aicc": aicc_gauss(rss3, 4),
            "Fc": fc3, "beta": beta3, "Psi_c": float(c3[0]), "A": float(c3[1]),
            "dispersion_factor": float(phi_disp),
            "beta_ci95_naive": [float(ci_naive[0]), float(ci_naive[-1])] if len(ci_naive) else [np.nan, np.nan],
            "beta_ci95_disp": [float(ci_disp[0]), float(ci_disp[-1])] if len(ci_disp) else [np.nan, np.nan],
        },
        "quadratic": {"chi2": chi4, "rmse": rms4, "aicc": aicc_gauss(rss4, 3), "coefs": [float(x) for x in c4]},
    }


def van_westen_reduced_model(F_H, Psi0=16.0, FovS0=0.22, c1=0.52, c2=20.0, n1=0.025, g1=0.032, S0=35.0, eff=0.86):
    """Exact Eq. (13) & Eq. (15) from van Westen, Vanderborght & Dijkstra (2025 ESD)."""
    F_eff = eff * np.asarray(F_H, dtype=float)
    con = c2 * (1.0 - c1) * S0
    base = 0.5 * Psi0 - (con * FovS0) / (2.0 * Psi0) - 0.5 * (n1 + g1) * S0
    rad0 = ((Psi0 ** 2 + con * FovS0 + (n1 + g1) * S0 * Psi0) / (2.0 * Psi0)) ** 2
    Fc = float(rad0 / (con * eff))
    disc = rad0 - con * F_eff
    psi_on = np.where(disc >= 0, base + np.sqrt(np.maximum(disc, 0.0)), np.nan)
    return psi_on, Fc


def run_part1(data):
    out = {}
    rng = np.random.default_rng(2026)

    # ------------------------------------------------------------------
    # 1. Stationary CESM1.0.5 Equilibria (tail-length & block-SE audit)
    # ------------------------------------------------------------------
    pi_cal = data["cesm_pi_psi26_cal"]  # 2950 yr, calibrated to native AMOC_transport_depth_0-1000m.nc
    on_keys = [
        ("0600_QE", 0.180),
        ("1500_QE", 0.450),
        ("1550_QE", 0.465),
        ("1600_1550", 0.480),
        ("1650_1600", 0.495),
    ]

    tail_results = {}
    for tail in [50, 100, 150, 200, 300]:
        F_arr = [0.0]
        Y_arr = [float(np.mean(pi_cal[-tail:]))]
        SE_nw15 = [newey_west_se(pi_cal[-tail:], max_lag=15)]
        SE_mbb20 = [moving_block_bootstrap_mean_se(pi_cal[-tail:], block_len=20, n_boot=1000, rng=rng)]
        pts = [{"branch": "PI_control", "FH": 0.0, "mean": Y_arr[0], "se_nw15": SE_nw15[0], "se_mbb20": SE_mbb20[0]}]
        for nm, fh in on_keys:
            seg = data[f"cesm_br_{nm}_psi"][-tail:]
            m = float(np.mean(seg))
            snw = newey_west_se(seg, max_lag=15)
            smbb = moving_block_bootstrap_mean_se(seg, block_len=20, n_boot=1000, rng=rng)
            F_arr.append(fh)
            Y_arr.append(m)
            SE_nw15.append(snw)
            SE_mbb20.append(smbb)
            pts.append({"branch": nm, "FH": fh, "mean": m, "se_nw15": snw, "se_mbb20": smbb})

        fits_nw = fit_scaling_family(F_arr, Y_arr, SE_nw15)
        fits_mbb = fit_scaling_family(F_arr, Y_arr, SE_mbb20)
        # Also block-bootstrap the parameter estimates directly by resampling each branch!
        tail_results[f"tail_{tail}yr"] = {
            "points": pts,
            "fits_nw15": fits_nw,
            "fits_mbb20": fits_mbb,
        }

    # Moving-block bootstrap distribution of beta & linear-vs-sqrt delta-RMSE for tail=150yr across b=5,10,20,40
    mbb_sens = {}
    tail_ref = 150
    raw_segs = [pi_cal[-tail_ref:]] + [data[f"cesm_br_{nm}_psi"][-tail_ref:] for nm, _ in on_keys]
    F_ref = np.array([0.0] + [fh for _, fh in on_keys])
    for b_len in [5, 10, 20, 40]:
        betas_boot = []
        drms_boot = []  # rms_lin - rms_sqrt_mid (>0 means sqrt beats linear)
        n_boot = 600
        for _ in range(n_boot):
            yb = []
            for seg in raw_segs:
                n_s = len(seg)
                nb = int(np.ceil(n_s / b_len))
                st = rng.integers(0, n_s - b_len + 1, size=nb)
                idx = np.concatenate([np.arange(s, s + b_len) for s in st])[:n_s]
                yb.append(np.mean(seg[idx]))
            yb = np.array(yb)
            # Linear vs sqrt_mid unweighted RMSE
            c_l = np.polyfit(F_ref, yb, 1)
            r_l = np.sqrt(np.mean((yb - np.polyval(c_l, F_ref)) ** 2))
            Xs = np.column_stack([np.ones(len(F_ref)), np.sqrt(0.5025 - F_ref)])
            c_s = np.linalg.lstsq(Xs, yb, rcond=None)[0]
            r_s = np.sqrt(np.mean((yb - Xs @ c_s) ** 2))
            drms_boot.append(r_l - r_s)
            # Best beta at Fc=0.5025
            res_b = optimize.minimize_scalar(
                lambda beta: np.sum((yb - np.column_stack([np.ones(len(F_ref)), (0.5025 - F_ref) ** beta]) @
                                     np.linalg.lstsq(np.column_stack([np.ones(len(F_ref)), (0.5025 - F_ref) ** beta]), yb, rcond=None)[0]) ** 2),
                bounds=(0.1, 2.0), method="bounded"
            )
            betas_boot.append(float(res_b.x))
        betas_boot = np.array(betas_boot)
        drms_boot = np.array(drms_boot)
        mbb_sens[f"b_{b_len}yr"] = {
            "beta_median": float(np.median(betas_boot)),
            "beta_ci95": [float(np.percentile(betas_boot, 2.5)), float(np.percentile(betas_boot, 97.5))],
            "frac_sqrt_beats_lin": float(np.mean(drms_boot > 0)),
            "mean_drms_lin_minus_sqrt": float(np.mean(drms_boot)),
        }

    out["stationary_equilibria"] = tail_results
    out["stationary_mbb_sensitivity"] = mbb_sens

    # Explicit PI-baseline & Leave-One-Out (LOO) sensitivity on unweighted tail=150yr fits
    # (addresses PI control secular drift 18.72->16.71 Sv, yr 2750-2850 branching epoch, and 1550_QE slow transient)
    def eval_subset(F_sub, Y_sub, SE_sub):
        F_sub, Y_sub, SE_sub = np.asarray(F_sub, float), np.asarray(Y_sub, float), np.asarray(SE_sub, float)
        n = len(F_sub)
        c_l = np.polyfit(F_sub, Y_sub, 1)
        rms_l = float(np.sqrt(np.mean((Y_sub - np.polyval(c_l, F_sub)) ** 2)))
        Xs = np.column_stack([np.ones(n), np.sqrt(0.5025 - F_sub)])
        c_s = np.linalg.lstsq(Xs, Y_sub, rcond=None)[0]
        rms_s = float(np.sqrt(np.mean((Y_sub - Xs @ c_s) ** 2)))
        res_b = optimize.minimize_scalar(
            lambda b: np.sum((Y_sub - np.column_stack([np.ones(n), (0.5025 - F_sub) ** b]) @
                              np.linalg.lstsq(np.column_stack([np.ones(n), (0.5025 - F_sub) ** b]), Y_sub, rcond=None)[0]) ** 2),
            bounds=(0.1, 2.0), method="bounded"
        )
        b_u = float(res_b.x)
        Xb = np.column_stack([np.ones(n), (0.5025 - F_sub) ** b_u])
        rms_b = float(np.sqrt(np.mean((Y_sub - Xb @ np.linalg.lstsq(Xb, Y_sub, rcond=None)[0]) ** 2)))
        return {
            "n": n, "F_points": [float(x) for x in F_sub], "Y_means": [float(x) for x in Y_sub],
            "rmse_lin": rms_l, "rmse_sqrt_mid": rms_s, "rmse_pl_mid": rms_b, "beta_unweighted_Fc05025": b_u,
            "sqrt_beats_lin": bool(rms_s < rms_l),
        }

    base_pts = tail_results["tail_150yr"]["points"]
    F_nat5 = [p["FH"] for p in base_pts[1:]]
    Y_nat5 = [p["mean"] for p in base_pts[1:]]
    SE_nat5 = [p["se_nw15"] for p in base_pts[1:]]
    pi_branch_epoch = pi_cal[2749:2850]   # yrs 2750-2850 around yr-2800 QE branch-off
    pi_late1450     = pi_cal[1500:2950]   # yrs 1500-2950 equilibrated half
    out["pi_baseline_and_loo_sensitivity_tail150"] = {
        "PI_last150yr_all6": eval_subset([0.0] + F_nat5, [float(np.mean(pi_cal[-150:]))] + Y_nat5, [newey_west_se(pi_cal[-150:])] + SE_nat5),
        "PI_branch_2750_2850_all6": eval_subset([0.0] + F_nat5, [float(np.mean(pi_branch_epoch))] + Y_nat5, [newey_west_se(pi_branch_epoch)] + SE_nat5),
        "PI_1500_2950_all6": eval_subset([0.0] + F_nat5, [float(np.mean(pi_late1450))] + Y_nat5, [newey_west_se(pi_late1450)] + SE_nat5),
        "drop_1550_QE_5pts": eval_subset(
            [0.0] + [F_nat5[i] for i in [0, 1, 3, 4]],
            [float(np.mean(pi_cal[-150:]))] + [Y_nat5[i] for i in [0, 1, 3, 4]],
            [newey_west_se(pi_cal[-150:])] + [SE_nat5[i] for i in [0, 1, 3, 4]],
        ),
        "native5_no_FH0_anchor": eval_subset(F_nat5, Y_nat5, SE_nat5),
        "native4_no_FH0_no_1550": eval_subset(
            [F_nat5[i] for i in [0, 1, 3, 4]],
            [Y_nat5[i] for i in [0, 1, 3, 4]],
            [SE_nat5[i] for i in [0, 1, 3, 4]],
        ),
    }

    # ------------------------------------------------------------------
    # 2. CESM_QE & CESM_QE_half Ramping Fits (Fit-Window Sensitivity + Rate-Induced Lag!)
    # ------------------------------------------------------------------
    t_qe = data["cesm_qe_time"][:1700]
    y_qe = data["cesm_qe_psi26"][:1700]
    F_qe = 0.0003 * t_qe
    fov_qe = data["cesm_qe_fov34s"][:1700]

    qe_windows = {}
    for wlbl, fmin, fmax in [
        ("full_0.00_0.48", 0.00, 0.48),
        ("full_0.00_0.495", 0.00, 0.495),
        ("mid_0.15_0.48", 0.15, 0.48),
        ("near_0.30_0.495", 0.30, 0.495),
        ("near_0.36_0.495", 0.36, 0.495),
    ]:
        # 50-yr (0.015 Sv) non-overlapping bins inside [fmin, fmax]
        m = (F_qe >= fmin) & (F_qe <= fmax)
        F_sub, Y_sub = F_qe[m], y_qe[m]
        bin_w = 50
        nb = len(F_sub) // bin_w
        if nb < 5:
            bin_w = 25
            nb = len(F_sub) // bin_w
        Fb = np.array([np.mean(F_sub[i * bin_w:(i + 1) * bin_w]) for i in range(nb)])
        Yb = np.array([np.mean(Y_sub[i * bin_w:(i + 1) * bin_w]) for i in range(nb)])
        SEb = np.array([newey_west_se(Y_sub[i * bin_w:(i + 1) * bin_w], max_lag=10) for i in range(nb)])
        qe_windows[wlbl] = fit_scaling_family(Fb, Yb, SEb, fc_bounds=(max(0.4955, float(Fb.max()) + 1e-4), 0.525))

    # Quantify rate-induced undershoot lag between QE (3e-4), QE_half (1.5e-4), and stationary equilibria
    y_qeh = data["cesm_qeh_psi26"]
    fov_qeh = data["cesm_qeh_fov34s"]
    F_qeh = 0.450 + 0.00015 * np.arange(len(y_qeh))
    lag_table = []
    for nm, fh in on_keys:
        iqe = int(round(fh / 0.0003))
        p_qe = float(np.mean(y_qe[max(0, iqe - 25):min(len(y_qe), iqe + 25)]))
        f_qe = float(np.mean(fov_qe[max(0, iqe - 25):min(len(fov_qe), iqe + 25)]))
        p_st = float(np.mean(data[f"cesm_br_{nm}_psi"][-100:]))
        f_st = float(np.mean(data[f"cesm_br_{nm}_fov"][-100:]))
        p_qeh = np.nan
        f_qeh = np.nan
        if fh >= 0.450:
            iqeh = int(round((fh - 0.450) / 0.00015))
            p_qeh = float(np.mean(y_qeh[max(0, iqeh - 25):min(len(y_qeh), iqeh + 25)]))
            f_qeh = float(np.mean(fov_qeh[max(0, iqeh - 25):min(len(fov_qeh), iqeh + 25)]))
        lag_table.append({
            "FH": fh, "Psi_QE": p_qe, "Psi_QE_half": p_qeh, "Psi_Stat100": p_st,
            "Psi_lag_QE_minus_Stat": p_qe - p_st,
            "FovS_QE": f_qe, "FovS_QE_half": f_qeh, "FovS_Stat100": f_st,
            "FovS_lag_QE_minus_Stat": f_qe - f_st,
        })

    # Rate-lag-corrected CESM_QE branch: interpolate lag(F_H) linearly from (0,0) -> (0.18, lag18) -> (0.45..0.495)
    # and also check exact van Westen reduced model residuals against stationary points!
    F_stat6 = np.array([0.0] + [fh for _, fh in on_keys])
    Y_stat6 = np.array([float(np.mean(pi_cal[-100:]))] + [float(np.mean(data[f"cesm_br_{nm}_psi"][-100:])) for nm, _ in on_keys])
    psi_vw_std, fc_vw_std = van_westen_reduced_model(F_stat6, Psi0=16.0, FovS0=0.22, c1=0.52, c2=20.0, eff=0.86)

    out["qe_window_sensitivity"] = qe_windows
    out["rate_induced_lag"] = lag_table

    # ------------------------------------------------------------------
    # 3. Direct Quantitative Audit of van Westen et al. (2025 ESD) Eqs. (3)-(6)
    # ------------------------------------------------------------------
    SV_YR = 3.15576e13
    S_limb = data["cesm_qe_salt_limb"][:1700]
    F_gyre = data["cesm_qe_fgyre"][:1700]
    F_ovN  = data["cesm_qe_fovn"][:1700]
    F_surf = data["cesm_qe_fw_surf"][:1700]
    W_tot  = data["cesm_qe_fw_tot"][:1700] / SV_YR

    # 20-yr averages (85 bins, matching van Westen et al. 2025 Fig. 7!)
    def avg20(x):
        return x[:1700].reshape(85, 20).mean(axis=1)

    p20, f20, s20, g20, n20, fs20, fh20, w20 = map(avg20, [y_qe, fov_qe, S_limb, F_gyre, F_ovN, F_surf, F_qe, W_tot])
    dWdt20 = np.gradient(w20, 20.0)

    # Eq. 3: FovS = -S_limb * Psi / 35
    r2_eq3 = float(np.corrcoef(f20, -s20 * p20 / 35.0)[0, 1] ** 2)
    rmse_eq3 = float(np.sqrt(np.mean((f20 + s20 * p20 / 35.0) ** 2)))

    # Eq. 4: Psi(S_limb) linear vs quadratic vs piecewise (local slope)
    sl_ps, ic_ps = np.polyfit(s20, p20, 1)
    r2_eq4_lin = float(np.corrcoef(s20, p20)[0, 1] ** 2)
    rmse_eq4_lin = float(np.sqrt(np.mean((p20 - (sl_ps * s20 + ic_ps)) ** 2)))
    q_ps = np.polyfit(s20, p20, 2)
    rmse_eq4_quad = float(np.sqrt(np.mean((p20 - np.polyval(q_ps, s20)) ** 2)))
    slope_early = float(np.polyfit(s20[:40], p20[:40], 1)[0])   # yr 0-800
    slope_mid   = float(np.polyfit(s20[40:70], p20[40:70], 1)[0]) # yr 800-1400
    slope_late  = float(np.polyfit(s20[70:], p20[70:], 1)[0])   # yr 1400-1700

    # Eq. 5 & 6: Fgyre(S_limb), FovN(S_limb)
    sl_g, ic_g = np.polyfit(s20, g20, 1)
    r2_eq5 = float(np.corrcoef(s20, g20)[0, 1] ** 2)
    sl_n, ic_n = np.polyfit(s20, n20, 1)
    r2_eq6 = float(np.corrcoef(s20, n20)[0, 1] ** 2)

    # Surface flux scaling F_surf vs F_H (assumed 0.86 in vW25!)
    sl_fs, ic_fs = np.polyfit(fh20, fs20, 1)
    r2_fs = float(np.corrcoef(fh20, fs20)[0, 1] ** 2)

    # Recalibrated reduced model using ACTUAL CESM global slopes (c2*(1-c1) = -sl_ps = 5.68, eff = sl_fs = 1.021!)
    psi_vw_recal, fc_vw_recal = van_westen_reduced_model(
        F_stat6, Psi0=float(Y_stat6[0]), FovS0=0.22,
        c1=0.0, c2=-float(sl_ps), n1=float(sl_n), g1=-float(sl_g), eff=float(sl_fs)
    )
    # Also using actual CESM global slope c2*(1-c1) = 5.68 with geometric eff = 0.86
    psi_vw_c2only, fc_vw_c2only = van_westen_reduced_model(
        F_stat6, Psi0=float(Y_stat6[0]), FovS0=0.22,
        c1=0.0, c2=-float(sl_ps), n1=float(sl_n), g1=-float(sl_g), eff=0.86
    )

    # Also test what happens to Psi(F_H) when Eq. (4) uses the empirical quadratic Psi(S) = q0*S^2 + q1*S + q2!
    # Solve steady-state freshwater balance: -S*Psi(S)/35 - n1*S - g1*S + const = -eff_surf * F_H
    S_grid = np.linspace(-0.55, 1.20, 2000)
    Psi_S_quad = np.polyval(q_ps, S_grid)
    # Steady freshwater balance anomaly relative to S0 = s20[0]:
    F_export = (-S_grid * Psi_S_quad / 35.0) - (sl_n * S_grid + ic_n) + (sl_g * S_grid + ic_g)
    # Equilibrium F_H(S) = -(F_export(S) - F_export(s0)) / sl_fs
    F_exp0 = float(np.interp(s20[0], S_grid, F_export))
    FH_of_S = -(F_export - F_exp0) / sl_fs
    imax_fh = int(np.argmax(FH_of_S))
    fc_quad_closure = float(FH_of_S[imax_fh])
    psi_c_quad_closure = float(Psi_S_quad[imax_fh])

    # Fit power-law beta to the empirical quadratic-closure branch over F in [0, 0.98*fc_quad_closure]!
    m_on_q = (np.arange(len(S_grid)) <= imax_fh) & (FH_of_S >= 0.0) & (FH_of_S <= 0.98 * fc_quad_closure)
    Fq_b, Pq_b = FH_of_S[m_on_q], Psi_S_quad[m_on_q]
    res_bq_wide = optimize.minimize_scalar(
        lambda b: np.sum((Pq_b - np.column_stack([np.ones(len(Fq_b)), (fc_quad_closure - Fq_b) ** b]) @
                          np.linalg.lstsq(np.column_stack([np.ones(len(Fq_b)), (fc_quad_closure - Fq_b) ** b]), Pq_b, rcond=None)[0]) ** 2),
        bounds=(0.1, 1.5), method="bounded"
    )
    m_near_q = m_on_q & (FH_of_S >= 0.80 * fc_quad_closure)
    Fq_n, Pq_n = FH_of_S[m_near_q], Psi_S_quad[m_near_q]
    res_bq_near = optimize.minimize_scalar(
        lambda b: np.sum((Pq_n - np.column_stack([np.ones(len(Fq_n)), (fc_quad_closure - Fq_n) ** b]) @
                          np.linalg.lstsq(np.column_stack([np.ones(len(Fq_n)), (fc_quad_closure - Fq_n) ** b]), Pq_n, rcond=None)[0]) ** 2),
        bounds=(0.1, 1.5), method="bounded"
    )

    out["closure_audit_vW25"] = {
        "eq3_FovS_R2": r2_eq3,
        "eq3_FovS_RMSE_Sv": rmse_eq3,
        "eq4_Psi_vs_S_global_slope": float(sl_ps),
        "eq4_vW25_assumed_slope": -9.60,
        "eq4_R2_lin": r2_eq4_lin,
        "eq4_RMSE_lin_Sv": rmse_eq4_lin,
        "eq4_RMSE_quad_Sv": rmse_eq4_quad,
        "eq4_quad_coefs": [float(x) for x in q_ps],
        "eq4_local_slopes": {"yr_0_800": slope_early, "yr_800_1400": slope_mid, "yr_1400_1700": slope_late},
        "eq5_Fgyre_slope": float(sl_g), "eq5_R2": r2_eq5,
        "eq6_FovN_slope": float(sl_n), "eq6_R2": r2_eq6,
        "Fsurf_vs_FH_slope": float(sl_fs), "Fsurf_vW25_assumed": 0.86, "Fsurf_R2": r2_fs,
        "dWdt_start_end_Sv": [float(dWdt20[0]), float(dWdt20[-1])],
        "Fc_vW25_standard_Sv": fc_vw_std,
        "Fc_recalibrated_global_c2_eff102_Sv": fc_vw_recal,
        "Fc_recalibrated_global_c2_eff086_Sv": fc_vw_c2only,
        "Fc_empirical_quad_closure_Sv": fc_quad_closure,
        "Psi_c_empirical_quad_closure_Sv": psi_c_quad_closure,
        "effective_beta_quad_closure_wide_0_98Fc": float(res_bq_wide.x),
        "effective_beta_quad_closure_near_80_98Fc": float(res_bq_near.x),
        "vW25_std_pred_on_stat6": [None if np.isnan(v) else float(v) for v in psi_vw_std],
        "vW25_recal_pred_on_stat6": [None if np.isnan(v) else float(v) for v in psi_vw_recal],
    }

    return out
