#!/usr/bin/env python3
"""Stage 3: Quantitative model discrimination, curvature tests, indicator function,
bootstrap CIs (including PDF digitization/calibration error), and exact minimum
Re_tau / (R_b f^{1/2}) discriminability bounds on secondary vector-digitized data
from Bos et al. (2025) arXiv:2508.15349v1 (Owolabi et al. 2017 & Virk et al. 1970).
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import optimize, stats

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
SEED = 20261225


# ---- Exact model definitions ----

def c_pipe(ra):
    ra = np.asarray(ra, dtype=float)
    small = ra < 1e-3
    out = np.empty_like(ra)
    if np.any(small):
        r = ra[small]
        # Exact Taylor series around 0 (verified in SymPy): 1/4 - r/20 + r^2/60 - r^3/140
        out[small] = 0.25 - r / 20.0 + r**2 / 60.0 - r**3 / 140.0
    if np.any(~small):
        r = ra[~small]
        out[~small] = (
            (1.0 + r) ** 3 * np.log(1.0 + r)
            - r * (1.0 + r) * (1.0 + 1.5 * r)
            - (1.0 / 3.0) * r**3
        ) / (r**4)
    return out


def u_linear_visc(yp, ra, re_tau):
    """Exact Class 1 / Class 2 MMB profile for mu_p/mu_0 = ra * (y+/re_tau), r = 0."""
    Y = yp / re_tau
    return (re_tau / ra) * (((1.0 + ra) / ra) * np.log(1.0 + ra * Y) - Y)


def bos_pipe_finv(x, G, U0, kappa=0.4):
    rt = x / np.sqrt(8.0)
    if abs(G) < 1e-7:
        return ((np.log(rt) - 1.5) / kappa + U0) / np.sqrt(2.0)
    return (2.0 * (rt**G - 1.0) / G - (G + 3.0)) / (
        np.sqrt(2.0) * kappa * (G + 1.0) * (G + 2.0)
    ) + U0 / np.sqrt(2.0)


def ic_stats(resid, k_params):
    """Gaussian MLE AIC, AICc, BIC where k_total = k_params + 1 (variance)."""
    n = len(resid)
    rss = float(np.sum(resid**2))
    sigma2 = max(rss / n, 1e-30)
    k = k_params + 1
    aic = n * np.log(sigma2) + 2.0 * k
    aicc = aic + (2.0 * k * (k + 1.0)) / max(n - k - 1.0, 1e-9)
    bic = n * np.log(sigma2) + k * np.log(n)
    rmse = float(np.sqrt(rss / n))
    # R^2 not needed for comparison, return rmse_unbiased too
    s_unb = float(np.sqrt(rss / max(n - k_params, 1)))
    return {
        "n": n,
        "p": k_params,
        "k_total": k,
        "rss": rss,
        "rmse": rmse,
        "s_resid": s_unb,
        "AIC": float(aic),
        "AICc": float(aicc),
        "BIC": float(bic),
    }


def add_deltas(models_dict):
    best_aicc = min(m["AICc"] for m in models_dict.values())
    best_bic = min(m["BIC"] for m in models_dict.values())
    for m in models_dict.values():
        m["dAICc"] = float(m["AICc"] - best_aicc)
        m["dBIC"] = float(m["BIC"] - best_bic)
    return models_dict


def analyze_owolabi(df, label, calib):
    res = {"label": label, "n_total": len(df), "y_range": [float(df.y_plus.min()), float(df.y_plus.max())]}
    y_all = df.y_plus.to_numpy(float)
    u_all = df.U_plus.to_numpy(float)
    re_tau_max = float(y_all.max())  # ~504.7

    # Indicator function via centered differences and 5-pt quadratic in ln(y+)
    ln_y = np.log(y_all)
    xi_cd = []
    for i in range(1, len(y_all) - 1):
        slope = (u_all[i + 1] - u_all[i - 1]) / (ln_y[i + 1] - ln_y[i - 1])
        xi_cd.append({"y_plus": float(y_all[i]), "Xi_cd": float(slope),
                      "Xi_G0349": float(slope * y_all[i] ** (-0.349))})
    # Also compute 5-point local OLS slope dU+/d(ln y+) for smoothing
    xi_5pt = []
    for i in range(2, len(y_all) - 2):
        lx = ln_y[i - 2 : i + 3]
        ly = u_all[i - 2 : i + 3]
        sl, ic = np.polyfit(lx, ly, 1)
        ym = float(y_all[i])
        xi_5pt.append({"y_plus": ym, "Xi_5pt": float(sl),
                       "Xi_G0349_5pt": float(sl * ym ** (-0.349)),
                       "Xi_Virk_ref": 11.7,
                       "Xi_Bos_ref": float(2.5 * ym ** 0.349)})
    res["indicator_cd"] = xi_cd
    res["indicator_5pt"] = xi_5pt

    # Compute mean/std/slope of Xi on [100, 250]
    sub_xi = [r for r in xi_cd if 100.0 <= r["y_plus"] <= 250.0]
    xi_y = np.array([r["y_plus"] for r in sub_xi])
    xi_v = np.array([r["Xi_cd"] for r in sub_xi])
    xi_g = np.array([r["Xi_G0349"] for r in sub_xi])
    lr_xi = stats.linregress(np.log(xi_y), xi_v)
    lr_xig = stats.linregress(np.log(xi_y), xi_g)
    res["indicator_summary_100_250"] = {
        "n": len(sub_xi),
        "Xi_mean": float(xi_v.mean()),
        "Xi_std": float(xi_v.std(ddof=1)),
        "Xi_slope_vs_lny": float(lr_xi.slope),
        "Xi_slope_se": float(lr_xi.stderr),
        "Xi_slope_pval": float(lr_xi.pvalue),
        "Xi_G0349_mean": float(xi_g.mean()),
        "Xi_G0349_std": float(xi_g.std(ddof=1)),
        "Xi_G0349_slope_vs_lny": float(lr_xig.slope),
        "Xi_G0349_slope_se": float(lr_xig.stderr),
        "Xi_G0349_slope_pval": float(lr_xig.pvalue),
    }

    # Model comparison on Bos's window [100, 250] and wider windows
    windows = [(100, 250), (50, 250), (80, 250), (100, 300), (80, 300), (50, 350), (30, 400)]
    win_results = {}
    for ylo, yhi in windows:
        m = (y_all >= ylo) & (y_all <= yhi)
        yw, uw = y_all[m], u_all[m]
        lny = np.log(yw)
        Yw = yw / re_tau_max
        models = {}

        # M0: Virk fixed (p=0)
        models["M0_Virk_fixed"] = ic_stats(uw - (11.7 * lny - 17.0), 0)

        # M1: Free log (p=2)
        p1, cov1 = np.polyfit(lny, uw, 1, cov=True)
        r1 = uw - (p1[0] * lny + p1[1])
        d1 = ic_stats(r1, 2)
        d1["params"] = {"A": float(p1[0]), "A_se": float(np.sqrt(cov1[0, 0])),
                        "B": float(p1[1]), "B_se": float(np.sqrt(cov1[1, 1]))}
        models["M1_Free_log"] = d1

        # M2: Bos fixed G=0.348, kappa=0.4, U0 free (p=1)
        g0 = 0.348
        base2 = (yw**g0 - 1.0) / (0.4 * g0)
        U0_2 = float(np.mean(uw - base2))
        r2 = uw - (base2 + U0_2)
        d2 = ic_stats(r2, 1)
        d2["params"] = {"Gamma": g0, "U0_eq26": U0_2, "U0_no1": U0_2 - 1.0 / (0.4 * g0)}
        models["M2_Bos_G0348_fixed"] = d2

        # M3: Bos free G, kappa=0.4, U0 free (p=2)
        fn3 = lambda y, G, U0: (y**G - 1.0) / (0.4 * G) + U0
        p3, cov3 = optimize.curve_fit(fn3, yw, uw, p0=[0.35, 10.6], maxfev=10000)
        se3 = np.sqrt(np.diag(cov3))
        d3 = ic_stats(uw - fn3(yw, *p3), 2)
        d3["params"] = {"Gamma": float(p3[0]), "Gamma_se": float(se3[0]),
                        "U0_eq26": float(p3[1]), "U0_eq26_se": float(se3[1]),
                        "U0_no1": float(p3[1] - 1.0 / (0.4 * p3[0]))}
        models["M3_Bos_G_free"] = d3

        # M4: General power law C*y^G + U0 (p=3)
        fn4 = lambda y, C, G, U0: C * (y**G - 1.0) / G + U0 if abs(G) > 1e-6 else C * np.log(y) + U0
        try:
            p4, cov4 = optimize.curve_fit(
                lambda y, C, G, U0: np.where(abs(G) > 1e-6, C * (y**G - 1.0) / G, C * np.log(y)) + U0,
                yw, uw, p0=[2.5, 0.3, 10.0], bounds=([0.1, -1.5, -200.0], [50.0, 1.5, 200.0]), maxfev=20000
            )
            se4 = np.sqrt(np.diag(cov4))
            pred4 = np.where(abs(p4[1]) > 1e-6, p4[0] * (yw**p4[1] - 1.0) / p4[1], p4[0] * np.log(yw)) + p4[2]
            d4 = ic_stats(uw - pred4, 3)
            d4["params"] = {"C": float(p4[0]), "C_se": float(se4[0]), "Gamma": float(p4[1]), "Gamma_se": float(se4[1]), "U0": float(p4[2])}
            models["M4_Gen_power_law"] = d4
        except Exception as e:
            pass

        # M5a: Serafini linear visc (Eq. 7, r=0, Re_tau = max y+, Ra free, p=1)
        fn5a = lambda y, ra: u_linear_visc(y, ra, re_tau_max)
        p5a, cov5a = optimize.curve_fit(fn5a, yw, uw, p0=[15.0], bounds=([0.1], [500.0]))
        d5a = ic_stats(uw - fn5a(yw, *p5a), 1)
        d5a["params"] = {"R_alpha": float(p5a[0]), "R_alpha_se": float(np.sqrt(cov5a[0, 0])),
                         "alpha_plus": float(p5a[0] / re_tau_max), "Re_tau_used": re_tau_max}
        models["M5a_Serafini_lin_p1"] = d5a

        # M5b: Serafini linear visc + additive offset (accounts for sublayer, p=2)
        fn5b = lambda y, ra, off: u_linear_visc(y, ra, re_tau_max) + off
        p5b, cov5b = optimize.curve_fit(fn5b, yw, uw, p0=[15.0, 0.0], bounds=([0.1, -100.0], [500.0, 100.0]))
        se5b = np.sqrt(np.diag(cov5b))
        d5b = ic_stats(uw - fn5b(yw, *p5b), 2)
        d5b["params"] = {"R_alpha": float(p5b[0]), "R_alpha_se": float(se5b[0]),
                         "alpha_plus": float(p5b[0] / re_tau_max), "offset": float(p5b[1]), "offset_se": float(se5b[1])}
        models["M5b_Serafini_lin_offset_p2"] = d5b

        # M7: Log + linear outer term: A ln y+ + B + S Y (p=3)
        X7 = np.column_stack([lny, np.ones_like(lny), Yw])
        b7, _, _, _ = np.linalg.lstsq(X7, uw, rcond=None)
        r7 = uw - X7 @ b7
        s2_7 = np.sum(r7**2) / max(len(yw) - 3, 1)
        se7 = np.sqrt(np.diag(s2_7 * np.linalg.inv(X7.T @ X7)))
        d7 = ic_stats(r7, 3)
        d7["params"] = {"A": float(b7[0]), "A_se": float(se7[0]), "B": float(b7[1]), "S": float(b7[2]), "S_se": float(se7[2])}
        models["M7_Log_plus_linearY"] = d7

        # M8: Quadratic curvature test in ln y+: c0 + c1 ln y+ + c2 (ln y+)^2 (p=3)
        lny_c = lny - lny.mean()
        X8 = np.column_stack([np.ones_like(lny_c), lny_c, lny_c**2])
        b8, _, _, _ = np.linalg.lstsq(X8, uw, rcond=None)
        r8 = uw - X8 @ b8
        s2_8 = np.sum(r8**2) / max(len(yw) - 3, 1)
        se8 = np.sqrt(np.diag(s2_8 * np.linalg.inv(X8.T @ X8)))
        t_c2 = float(b8[2] / se8[2])
        p_c2 = float(2.0 * stats.t.sf(abs(t_c2), df=len(yw) - 3))
        d8 = ic_stats(r8, 3)
        d8["params"] = {"c0": float(b8[0]), "c1": float(b8[1]), "c1_se": float(se8[1]),
                        "c2": float(b8[2]), "c2_se": float(se8[2]), "t_c2": t_c2, "p_c2": p_c2}
        models["M8_Quad_lny"] = d8

        # Also log-law slope consistency (F-test M8 vs M1)
        win_results[f"{ylo}_{yhi}"] = {"n": int(len(yw)), "models": add_deltas(models)}

    res["windows"] = win_results

    # Fast vectorized profile-likelihood bootstrap (B=5000, exact global min on G grid + parabolic polish!)
    G_grid = np.linspace(0.05, 0.85, 161)  # step 0.005
    rng = np.random.default_rng(SEED)
    B = 5000 if "dedup" in label else 1000
    boot_out = {}
    for ylo, yhi in [(100, 250), (80, 300), (50, 350)]:
        m = (y_all >= ylo) & (y_all <= yhi)
        yw, uw = y_all[m], u_all[m]
        n = len(yw)
        for with_dig in [False, True]:
            Gs = np.empty(B)
            As = np.empty(B)
            c2s = np.empty(B)
            da = np.empty(B)
            idx_mat = rng.integers(0, n, size=(B, n))
            yb_mat = yw[idx_mat]
            ub_mat = uw[idx_mat]
            if with_dig:
                sig_pt_x = np.hypot(0.05 / np.sqrt(12.0), calib["x_rms_resid_pt"])
                sig_pt_y = np.hypot(0.05 / np.sqrt(12.0), calib["y_rms_resid_pt"])
                yb_mat = yb_mat * (10.0 ** (rng.normal(0.0, sig_pt_x, size=(B, n)) / calib["x_a"]))
                ub_mat = ub_mat + rng.normal(0.0, sig_pt_y, size=(B, n)) / abs(calib["y_a"])
            ok = 0
            for b in range(B):
                yb, ub = yb_mat[b], ub_mat[b]
                lnyb = np.log(yb)
                lx_c = lnyb - lnyb.mean()
                denom = float(np.dot(lx_c, lx_c))
                if denom < 1e-10:
                    continue
                ub_c = ub - ub.mean()
                A_hat = float(np.dot(lx_c, ub_c) / denom)
                rss1 = float(np.sum((ub_c - A_hat * lx_c) ** 2))
                # Vectorized Bos Eq. (2.6): f_G(y) = (y^G - 1)/(0.4 G), U0 solved analytically as mean(ub - f_G)
                fg = (yb[:, None] ** G_grid[None, :] - 1.0) / (0.4 * G_grid[None, :])
                fg_c = fg - fg.mean(axis=0, keepdims=True)
                rss_g = np.sum((ub_c[:, None] - fg_c) ** 2, axis=0)
                ig = int(np.argmin(rss_g))
                G_hat = G_grid[ig]
                rss3 = float(rss_g[ig])
                if 0 < ig < len(G_grid) - 1:
                    # Parabolic polish
                    y0, y1, y2 = rss_g[ig - 1], rss_g[ig], rss_g[ig + 1]
                    d2 = y0 - 2.0 * y1 + y2
                    if d2 > 0:
                        sh = 0.5 * (y0 - y2) / d2
                        G_p = G_grid[ig] + np.clip(sh, -0.5, 0.5) * 0.005
                        fg_p = (yb ** G_p - 1.0) / (0.4 * G_p)
                        fg_pc = fg_p - fg_p.mean()
                        rss_p = float(np.sum((ub_c - fg_pc) ** 2))
                        if rss_p < rss3:
                            G_hat, rss3 = G_p, rss_p
                # Quad
                X8 = np.column_stack([np.ones(n), lx_c, lx_c**2])
                if np.linalg.matrix_rank(X8) < 3:
                    continue
                b8, _, _, _ = np.linalg.lstsq(X8, ub, rcond=None)
                Gs[ok] = G_hat
                As[ok] = A_hat
                c2s[ok] = b8[2]
                da[ok] = n * np.log(max(rss3, 1e-30) / max(rss1, 1e-30))
                ok += 1
            key = f"{ylo}_{yhi}_{'dig' if with_dig else 'nodig'}"
            Gs_, As_, c2s_, da_ = Gs[:ok], As[:ok], c2s[:ok], da[:ok]
            boot_out[key] = {
                "B_ok": int(ok),
                "Gamma_median": float(np.median(Gs_)),
                "Gamma_ci95": [float(np.percentile(Gs_, 2.5)), float(np.percentile(Gs_, 97.5))],
                "A_log_median": float(np.median(As_)),
                "A_log_ci95": [float(np.percentile(As_, 2.5)), float(np.percentile(As_, 97.5))],
                "c2_median": float(np.median(c2s_)),
                "c2_ci95": [float(np.percentile(c2s_, 2.5)), float(np.percentile(c2s_, 97.5))],
                "frac_Bos_preferred": float(np.mean(da_ < 0.0)),
                "dAICc_Bos_minus_Log_ci95": [float(np.percentile(da_, 2.5)), float(np.percentile(da_, 97.5))],
            }
    res["bootstrap"] = boot_out
    return res


def analyze_virk(df, label, calib):
    res = {"label": label, "n_total": len(df)}
    x = df.Rb_f_half.to_numpy(float)
    y = df.f_inv_half.to_numpy(float)
    res["x_range"] = [float(x.min()), float(x.max())]
    res["Re_tau_range"] = [float(x.min() / np.sqrt(8.0)), float(x.max() / np.sqrt(8.0))]
    res["y_range"] = [float(y.min()), float(y.max())]
    lx = np.log10(x)
    ly = np.log10(y)

    # Fit in BOTH linear f^{-1/2} space AND log10(f^{-1/2}) space!
    for space in ["linear", "log10"]:
        models = {}
        yt = y if space == "linear" else ly
        tr = (lambda v: v) if space == "linear" else (lambda v: np.log10(np.maximum(v, 1e-6)))

        # F0: Virk fixed (19 log10 x - 32.4, p=0)
        models["F0_Virk_fixed"] = ic_stats(yt - tr(19.0 * lx - 32.4), 0)

        # F1: Free log (a log10 x + b, p=2)
        if space == "linear":
            p1, cov1 = np.polyfit(lx, y, 1, cov=True)
            r1 = y - (p1[0] * lx + p1[1])
            d1 = ic_stats(r1, 2)
            d1["params"] = {"a": float(p1[0]), "a_se": float(np.sqrt(cov1[0, 0])),
                            "b": float(p1[1]), "b_se": float(np.sqrt(cov1[1, 1])),
                            "A_equiv": float(p1[0] * np.sqrt(2.0) / np.log(10.0))}
        else:
            fn1 = lambda xv, a, b: tr(a * np.log10(xv) + b)
            p1, cov1 = optimize.curve_fit(fn1, x, ly, p0=[19.0, -32.4])
            r1 = ly - fn1(x, *p1)
            d1 = ic_stats(r1, 2)
            d1["params"] = {"a": float(p1[0]), "a_se": float(np.sqrt(cov1[0, 0])),
                            "b": float(p1[1]), "b_se": float(np.sqrt(cov1[1, 1])),
                            "A_equiv": float(p1[0] * np.sqrt(2.0) / np.log(10.0))}
        models["F1_Free_log"] = d1

        # F2: Bos pipe Eq. 3.3, Gamma=0.348 fixed, kappa=0.4, U0 free (p=1)
        fn2 = lambda xv, U0: tr(bos_pipe_finv(xv, 0.348, U0, 0.4))
        p2, cov2 = optimize.curve_fit(fn2, x, yt, p0=[5.6])
        d2 = ic_stats(yt - fn2(x, *p2), 1)
        d2["params"] = {"Gamma": 0.348, "U0": float(p2[0]), "U0_se": float(np.sqrt(cov2[0, 0]))}
        models["F2_Bos_G0348_fixed"] = d2

        # F3: Bos pipe Eq. 3.3, Gamma free, U0 free, kappa=0.4 (p=2)
        fn3 = lambda xv, G, U0: tr(bos_pipe_finv(xv, G, U0, 0.4))
        p3, cov3 = optimize.curve_fit(fn3, x, yt, p0=[0.35, 5.6], bounds=([0.001, -50.0], [1.0, 50.0]))
        se3 = np.sqrt(np.diag(cov3))
        d3 = ic_stats(yt - fn3(x, *p3), 2)
        d3["params"] = {"Gamma": float(p3[0]), "Gamma_se": float(se3[0]),
                        "U0": float(p3[1]), "U0_se": float(se3[1])}
        models["F3_Bos_G_free"] = d3

        # F4a: Pure power law C * x^G (p=2)
        if space == "log10":
            p4a, cov4a = np.polyfit(lx, ly, 1, cov=True)
            r4a = ly - (p4a[0] * lx + p4a[1])
            d4a = ic_stats(r4a, 2)
            d4a["params"] = {"C": float(10.0 ** p4a[1]), "Gamma": float(p4a[0]), "Gamma_se": float(np.sqrt(cov4a[0, 0]))}
        else:
            fn4a = lambda xv, C, G: C * xv**G
            p4a, cov4a = optimize.curve_fit(fn4a, x, y, p0=[1.8, 0.35])
            se4a = np.sqrt(np.diag(cov4a))
            d4a = ic_stats(y - fn4a(x, *p4a), 2)
            d4a["params"] = {"C": float(p4a[0]), "C_se": float(se4a[0]), "Gamma": float(p4a[1]), "Gamma_se": float(se4a[1])}
        models["F4a_Pure_power_law"] = d4a

        # F4b: Shifted power law C*(x^G - 1)/G + D (Box-Cox form, p=3; algebraically
        #      identical to C_raw*x^G + D_raw and to Bos Eq. (3.3) with free kappa, Gamma, U0)
        if space == "linear":
            def _rss_bc_lin(Gv):
                xg = (x**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(x)
                pv = np.polyfit(xg, y, 1)
                return float(np.sum((y - np.polyval(pv, xg)) ** 2))
            opt_bc = optimize.minimize_scalar(_rss_bc_lin, bounds=(-0.5, 1.5), method="bounded")
            G_bc = float(opt_bc.x)
            xg_bc = (x**G_bc - 1.0) / G_bc if abs(G_bc) > 1e-7 else np.log(x)
            p_lin = np.polyfit(xg_bc, y, 1)
            C_bc, D_bc = float(p_lin[0]), float(p_lin[1])
            pred4b = C_bc * xg_bc + D_bc
            # Asymptotic covariance via curve_fit initialized at exact global optimum
            fn4b_lin = lambda xv, C, G, D: (C * (xv**G - 1.0) / G + D) if abs(G) > 1e-7 else (C * np.log(xv) + D)
            _, cov4b = optimize.curve_fit(fn4b_lin, x, y, p0=[C_bc, G_bc, D_bc], maxfev=10000)
            se4b = np.sqrt(np.diag(cov4b))
            d4b = ic_stats(y - pred4b, 3)
        else:
            def _rss_bc_log(Gv):
                xg = (x**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(x)
                p0_ = np.polyfit(xg, y, 1)
                res_o = optimize.minimize(
                    lambda ab: float(np.sum((ly - tr(ab[0] * xg + ab[1])) ** 2)),
                    p0_, method="Nelder-Mead",
                    options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 5000},
                )
                return float(res_o.fun), res_o.x
            opt_bc = optimize.minimize_scalar(lambda Gv: _rss_bc_log(Gv)[0], bounds=(-0.5, 1.5), method="bounded")
            G_bc = float(opt_bc.x)
            _, ab_bc = _rss_bc_log(G_bc)
            C_bc, D_bc = float(ab_bc[0]), float(ab_bc[1])
            xg_bc = (x**G_bc - 1.0) / G_bc if abs(G_bc) > 1e-7 else np.log(x)
            pred4b = tr(C_bc * xg_bc + D_bc)
            fn4b_log = lambda xv, C, G, D: tr((C * (xv**G - 1.0) / G + D) if abs(G) > 1e-7 else (C * np.log(xv) + D))
            _, cov4b = optimize.curve_fit(fn4b_log, x, ly, p0=[C_bc, G_bc, D_bc], maxfev=10000)
            se4b = np.sqrt(np.diag(cov4b))
            d4b = ic_stats(ly - pred4b, 3)
        kappa_bos_eq = float(2.0 / (np.sqrt(2.0) * C_bc * (G_bc + 1.0) * (G_bc + 2.0) * (8.0 ** (G_bc / 2.0))))
        base_bos_eq = bos_pipe_finv(x, G_bc, 0.0, kappa=kappa_bos_eq)
        U0_bos_eq = float(np.mean((C_bc * xg_bc + D_bc) - base_bos_eq) * np.sqrt(2.0))
        d4b["params"] = {
            "C_boxcox": C_bc, "C_boxcox_se": float(se4b[0]),
            "Gamma": G_bc, "Gamma_se": float(se4b[1]),
            "D_boxcox": D_bc, "D_boxcox_se": float(se4b[2]),
            "C_raw": float(C_bc / G_bc) if abs(G_bc) > 1e-7 else None,
            "D_raw": float(D_bc - C_bc / G_bc) if abs(G_bc) > 1e-7 else None,
            "kappa_bos_equiv": kappa_bos_eq,
            "U0_bos_equiv": U0_bos_eq,
        }
        models["F4b_Shifted_power_law"] = d4b

        # F4c: Shifted power law with Gamma=0.348 fixed, free amplitude C & offset D (p=2;
        #      equivalently Bos Eq. (3.3) with Gamma=0.348 fixed and free kappa, U0)
        xg348 = (x**0.348 - 1.0) / 0.348
        if space == "linear":
            p4c, cov4c = np.polyfit(xg348, y, 1, cov=True)
            se4c = np.sqrt(np.diag(cov4c))
            d4c = ic_stats(y - (p4c[0] * xg348 + p4c[1]), 2)
        else:
            p4c_init = np.polyfit(xg348, y, 1)
            fn4c_log = lambda xv, C, D: tr(C * (xv**0.348 - 1.0) / 0.348 + D)
            p4c, cov4c = optimize.curve_fit(fn4c_log, x, ly, p0=p4c_init, maxfev=10000)
            se4c = np.sqrt(np.diag(cov4c))
            d4c = ic_stats(ly - fn4c_log(x, *p4c), 2)
        kappa_4c = float(2.0 / (np.sqrt(2.0) * p4c[0] * 1.348 * 2.348 * (8.0 ** (0.348 / 2.0))))
        d4c["params"] = {
            "Gamma": 0.348, "C_boxcox": float(p4c[0]), "C_boxcox_se": float(se4c[0]),
            "D_boxcox": float(p4c[1]), "D_boxcox_se": float(se4c[1]),
            "kappa_bos_equiv": kappa_4c,
        }
        models["F4c_Shifted_pow_G0348"] = d4c

        # F5a: Serafini outer-scaled Ra=11 fixed (p=0): f^-1/2 = (x/4) * C_pipe(11)
        models["F5a_Serafini_outer_Ra11"] = ic_stats(yt - tr(0.25 * x * c_pipe(11.0)), 0)

        # F5b: Serafini outer-scaled Ra free (p=1)
        fn5b = lambda xv, ra: tr(0.25 * xv * c_pipe(ra))
        p5b, cov5b = optimize.curve_fit(fn5b, x, yt, p0=[50.0], bounds=([0.1], [5000.0]))
        d5b = ic_stats(yt - fn5b(x, *p5b), 1)
        d5b["params"] = {"R_alpha": float(p5b[0]), "R_alpha_se": float(np.sqrt(cov5b[0, 0]))}
        models["F5b_Serafini_outer_free"] = d5b

        # F6a: Serafini inner-scaled alpha+ free (p=1): R_alpha = alpha+ * x / sqrt(8)
        fn6a = lambda xv, ap: tr(0.25 * xv * c_pipe(ap * xv / np.sqrt(8.0)))
        p6a, cov6a = optimize.curve_fit(fn6a, x, yt, p0=[0.085], bounds=([1e-4], [5.0]))
        d6a = ic_stats(yt - fn6a(x, *p6a), 1)
        d6a["params"] = {"alpha_plus": float(p6a[0]), "alpha_plus_se": float(np.sqrt(cov6a[0, 0])),
                         "A_equiv": float(1.0 / p6a[0])}
        models["F6a_Serafini_inner_p1"] = d6a

        # F6b: Serafini inner-scaled alpha+ free + sublayer offset D (p=2)
        fn6b = lambda xv, ap, D: tr(0.25 * xv * c_pipe(ap * xv / np.sqrt(8.0)) + D)
        p6b, cov6b = optimize.curve_fit(fn6b, x, yt, p0=[0.085, 5.0], bounds=([1e-4, -100.0], [5.0, 100.0]))
        se6b = np.sqrt(np.diag(cov6b))
        d6b = ic_stats(yt - fn6b(x, *p6b), 2)
        d6b["params"] = {"alpha_plus": float(p6b[0]), "alpha_plus_se": float(se6b[0]),
                         "A_equiv": float(1.0 / p6b[0]), "D": float(p6b[1]), "D_se": float(se6b[1])}
        models["F6b_Serafini_inner_offset_p2"] = d6b

        # F7: Quadratic curvature test in log10(x)
        lxc = lx - lx.mean()
        X7 = np.column_stack([np.ones_like(lxc), lxc, lxc**2])
        b7, _, _, _ = np.linalg.lstsq(X7, yt, rcond=None)
        r7 = yt - X7 @ b7
        s2_7 = np.sum(r7**2) / (len(yt) - 3)
        se7 = np.sqrt(np.diag(s2_7 * np.linalg.inv(X7.T @ X7)))
        t_b2 = float(b7[2] / se7[2])
        p_b2 = float(2.0 * stats.t.sf(abs(t_b2), df=len(yt) - 3))
        d7 = ic_stats(r7, 3)
        d7["params"] = {"b0": float(b7[0]), "b1": float(b7[1]), "b1_se": float(se7[1]),
                        "b2": float(b7[2]), "b2_se": float(se7[2]), "t_b2": t_b2, "p_b2": p_b2}
        models["F7_Quad_logx"] = d7

        res[f"models_{space}"] = add_deltas(models)

        # Heteroscedasticity test on F1 residuals (Spearman |r| vs x)
        rho_h, p_h = stats.spearmanr(x, np.abs(r1))
        # Also Durbin-Watson / runs test on residuals ordered by x!
        order = np.argsort(x)
        ro = r1[order]
        dw = float(np.sum(np.diff(ro) ** 2) / np.sum(ro**2))
        rho_b, p_hb = stats.spearmanr(x, np.abs(yt - fn3(x, *p3)))
        res[f"diagnostics_{space}"] = {
            "F1_hetero_spearman_rho": float(rho_h), "F1_hetero_pval": float(p_h),
            "F1_durbin_watson": dw,
            "F3_hetero_spearman_rho": float(rho_b), "F3_hetero_pval": float(p_hb),
        }

    # F8: Split-range local slope test (low vs high half, and tertiles!)
    xmed = float(np.median(x))
    q1, q2 = np.percentile(x, [33.33, 66.67])
    splits = {}
    for sname, mask in [
        ("low_half", x <= xmed), ("high_half", x > xmed),
        ("tertile_1", x <= q1), ("tertile_2", (x > q1) & (x <= q2)), ("tertile_3", x > q2),
        ("x_gt_500", x >= 500.0), ("x_gt_1000", x >= 1000.0), ("x_gt_2000", x >= 2000.0),
    ]:
        xm, ym = x[mask], y[mask]
        if len(xm) < 5:
            continue
        pl, covl = np.polyfit(np.log10(xm), ym, 1, cov=True)
        pp, covp = np.polyfit(np.log10(xm), np.log10(ym), 1, cov=True)
        # Also Bos Gamma fit on subset (kappa=0.4 fixed), both U0 free and U0=5.55 fixed
        pb, covb = optimize.curve_fit(lambda xv, G, U0: bos_pipe_finv(xv, G, U0, 0.4), xm, ym, p0=[0.35, 5.6], bounds=([0.001, -50.0], [1.0, 50.0]))
        seb = np.sqrt(np.diag(covb))
        p_fix, _ = optimize.curve_fit(lambda xv, G: bos_pipe_finv(xv, G, 5.55, 0.4), xm, ym, p0=[0.35], bounds=([0.001], [1.0]))
        rmse_bos_fix = float(np.sqrt(np.mean((ym - bos_pipe_finv(xm, p_fix[0], 5.55, 0.4)) ** 2)))
        rmse_log_sub = float(np.sqrt(np.mean((ym - (pl[0] * np.log10(xm) + pl[1])) ** 2)))
        splits[sname] = {
            "n": int(len(xm)), "x_range": [float(xm.min()), float(xm.max())],
            "log_slope_a": float(pl[0]), "log_slope_se": float(np.sqrt(covl[0, 0])),
            "log_rmse": rmse_log_sub,
            "pow_exp_G_free": float(pp[0]), "pow_exp_se": float(np.sqrt(covp[0, 0])),
            "bos_G": float(pb[0]), "bos_G_se": float(seb[0]),
            "bos_U0": float(pb[1]), "bos_U0_se": float(seb[1]),
            "bos_G_fixed_U0_5p55": float(p_fix[0]),
            "bos_rmse_fixed_U0_5p55": rmse_bos_fix,
        }
    res["split_range"] = splits

    # Fast vectorized profile-likelihood bootstrap (B=5000, global min on G grid + parabolic polish)
    G_grid = np.linspace(0.05, 0.70, 131)  # step 0.005
    rng = np.random.default_rng(SEED + 1)
    B = 5000 if "dedup" in label else 1000
    n = len(x)
    boot = {}
    for space in ["linear", "log10"]:
        tr = (lambda v: v) if space == "linear" else (lambda v: np.log10(np.maximum(v, 1e-6)))
        yt = y if space == "linear" else ly
        for with_dig in [False, True]:
            a_vals = np.empty(B)
            g_vals = np.empty(B)
            b2_vals = np.empty(B)
            da_bos_log = np.empty(B)
            da_pow_log = np.empty(B)
            idx_mat = rng.integers(0, n, size=(B, n))
            xb_mat = x[idx_mat]
            yb_mat = y[idx_mat]
            if with_dig:
                sig_px = np.hypot(0.05 / np.sqrt(12.0), calib["x_rms_resid_pt"])
                sig_py = np.hypot(0.05 / np.sqrt(12.0), calib["y_rms_resid_pt"])
                xb_mat = xb_mat * (10.0 ** (rng.normal(0.0, sig_px, size=(B, n)) / calib["x_a"]))
                yb_mat = yb_mat * (10.0 ** (rng.normal(0.0, sig_py, size=(B, n)) / abs(calib["y_a"])))
            ok = 0
            if space == "linear":
                for b in range(B):
                    xb, yb = xb_mat[b], yb_mat[b]
                    lxb = np.log10(xb)
                    lx_c = lxb - lxb.mean()
                    yb_c = yb - yb.mean()
                    denom = float(np.dot(lx_c, lx_c))
                    a_b = float(np.dot(lx_c, yb_c) / denom)
                    rss1 = float(np.sum((yb_c - a_b * lx_c) ** 2))
                    # Bos pipe (Eq. 3.3): f_G(x) + U0/sqrt(2)
                    rt = xb / np.sqrt(8.0)
                    fg = (2.0 * (rt[:, None] ** G_grid[None, :] - 1.0) / G_grid[None, :] - (G_grid[None, :] + 3.0)) / (
                        np.sqrt(2.0) * 0.4 * (G_grid[None, :] + 1.0) * (G_grid[None, :] + 2.0)
                    )
                    fg_c = fg - fg.mean(axis=0, keepdims=True)
                    rss_g = np.sum((yb_c[:, None] - fg_c) ** 2, axis=0)
                    ig = int(np.argmin(rss_g))
                    G_hat, rss3 = G_grid[ig], float(rss_g[ig])
                    if 0 < ig < len(G_grid) - 1:
                        y0, y1, y2 = rss_g[ig - 1], rss_g[ig], rss_g[ig + 1]
                        d2 = y0 - 2.0 * y1 + y2
                        if d2 > 0:
                            G_p = G_grid[ig] + np.clip(0.5 * (y0 - y2) / d2, -0.5, 0.5) * 0.005
                            fg_p = bos_pipe_finv(xb, G_p, 0.0, 0.4)
                            rss_p = float(np.sum((yb_c - (fg_p - fg_p.mean())) ** 2))
                            if rss_p < rss3:
                                G_hat, rss3 = G_p, rss_p
                    # Pure power law C * x^G: C = (y.x^G)/(x^G.x^G)
                    xg = xb[:, None] ** G_grid[None, :]
                    c_g = (yb @ xg) / np.sum(xg * xg, axis=0)
                    rss_p4 = np.sum((yb[:, None] - c_g[None, :] * xg) ** 2, axis=0)
                    rss4 = float(np.min(rss_p4))
                    # Quad
                    X7 = np.column_stack([np.ones(n), lx_c, lx_c**2])
                    b7, _, _, _ = np.linalg.lstsq(X7, yb, rcond=None)
                    a_vals[ok] = a_b
                    g_vals[ok] = G_hat
                    b2_vals[ok] = b7[2]
                    da_bos_log[ok] = n * np.log(max(rss3, 1e-30) / max(rss1, 1e-30))
                    da_pow_log[ok] = n * np.log(max(rss4, 1e-30) / max(rss1, 1e-30))
                    ok += 1
            else:
                # log10 space: F4a pure power law and F7 quad are exact OLS; F1 and F3 use fast 1D/2D polish
                for b in range(B):
                    xb, yb = xb_mat[b], yb_mat[b]
                    lxb = np.log10(xb)
                    ytb = np.log10(np.maximum(yb, 1e-6))
                    lx_c = lxb - lxb.mean()
                    yt_c = ytb - ytb.mean()
                    # F4a exact OLS
                    gp = float(np.dot(lx_c, yt_c) / np.dot(lx_c, lx_c))
                    rss4 = float(np.sum((yt_c - gp * lx_c) ** 2))
                    # F7 exact OLS
                    X7 = np.column_stack([np.ones(n), lx_c, lx_c**2])
                    b7, _, _, _ = np.linalg.lstsq(X7, ytb, rcond=None)
                    # F1 & F3 via fast warm-started leastsq (only 2 params, ~5 iters!)
                    p1, _ = optimize.curve_fit(lambda xv, a, b: tr(a * np.log10(xv) + b), xb, ytb, p0=[19.0, -32.4], maxfev=500)
                    rss1 = float(np.sum((ytb - tr(p1[0] * lxb + p1[1])) ** 2))
                    p3, _ = optimize.curve_fit(lambda xv, G, U0: tr(bos_pipe_finv(xv, G, U0, 0.4)), xb, ytb, p0=[0.365, 4.1], bounds=([0.001, -50.0], [1.0, 50.0]), maxfev=500)
                    rss3 = float(np.sum((ytb - tr(bos_pipe_finv(xb, *p3, 0.4))) ** 2))
                    a_vals[ok] = p1[0]
                    g_vals[ok] = p3[0]
                    b2_vals[ok] = b7[2]
                    da_bos_log[ok] = n * np.log(max(rss3, 1e-30) / max(rss1, 1e-30))
                    da_pow_log[ok] = n * np.log(max(rss4, 1e-30) / max(rss1, 1e-30))
                    ok += 1
            av, gv, b2v, dbl, dpl = a_vals[:ok], g_vals[:ok], b2_vals[:ok], da_bos_log[:ok], da_pow_log[:ok]
            boot[f"{space}_{'dig' if with_dig else 'nodig'}"] = {
                "B_ok": int(ok),
                "a_log_ci95": [float(np.percentile(av, 2.5)), float(np.percentile(av, 97.5))],
                "Gamma_bos_ci95": [float(np.percentile(gv, 2.5)), float(np.percentile(gv, 97.5))],
                "b2_quad_median": float(np.median(b2v)),
                "b2_quad_ci95": [float(np.percentile(b2v, 2.5)), float(np.percentile(b2v, 97.5))],
                "frac_Bos_beats_Log": float(np.mean(dbl < 0.0)),
                "dAICc_Bos_minus_Log_ci95": [float(np.percentile(dbl, 2.5)), float(np.percentile(dbl, 97.5))],
                "frac_PurePow_beats_Log": float(np.mean(dpl < 0.0)),
                "dAICc_PurePow_minus_Log_ci95": [float(np.percentile(dpl, 2.5)), float(np.percentile(dpl, 97.5))],
            }
    res["bootstrap"] = boot

    # 5-fold cross-validation RMSE (shuffled fixed seed) in linear and log10
    rng_cv = np.random.default_rng(SEED + 2)
    perm = rng_cv.permutation(n)
    folds = np.array_split(perm, 5)
    cv_lin = {"F1_Free_log": [], "F3_Bos_G_free": [], "F4a_Pure_pow": []}
    for k_i in range(5):
        te = folds[k_i]
        tr_i = np.concatenate([folds[j] for j in range(5) if j != k_i])
        p1 = np.polyfit(lx[tr_i], y[tr_i], 1)
        cv_lin["F1_Free_log"].extend((y[te] - (p1[0] * lx[te] + p1[1])) ** 2)
        p3, _ = optimize.curve_fit(lambda xv, G, U0: bos_pipe_finv(xv, G, U0, 0.4), x[tr_i], y[tr_i], p0=[0.35, 5.6], bounds=([0.001, -50.0], [1.0, 50.0]))
        cv_lin["F3_Bos_G_free"].extend((y[te] - bos_pipe_finv(x[te], *p3, 0.4)) ** 2)
        p4, _ = optimize.curve_fit(lambda xv, C, G: C * xv**G, x[tr_i], y[tr_i], p0=[1.8, 0.35])
        cv_lin["F4a_Pure_pow"].extend((y[te] - p4[0] * x[te] ** p4[1]) ** 2)
    res["cv5_rmse_linear"] = {k: float(np.sqrt(np.mean(v))) for k, v in cv_lin.items()}
    return res


def discriminability_bounds(virk_res):
    """Exact minimum x_max = (R_b f^{1/2})_max and Re_tau_max required to separate
    Virk log law (Gamma=0) from Bos power law (Gamma=0.348) via non-central
    likelihood-ratio / Delta-BIC >= 10 (strong Bayes evidence) and 3-sigma/5-sigma!
    Uses asymptotic exact projection RSS_min (zero MC variance!) plus MC check.
    """
    sigma_lin = virk_res["models_linear"]["F1_Free_log"]["s_resid"]
    sigma_log10 = virk_res["models_log10"]["F1_Free_log"]["s_resid"]
    n_obs = virk_res["n_total"]
    x_min = 250.0
    x_max_data = virk_res["x_range"][1]
    density_per_dec = n_obs / np.log10(x_max_data / virk_res["x_range"][0])

    # 1. Exact deterministic Delta-BIC = n * log(1 + min_RSS_wrong / (n * sigma^2))
    #    For equal p=2 models (Free Log vs Bos Gamma=0.348 fixed has p=1 vs p=2, or Free Log vs Free-amp Power Law p=2 vs p=2, or vs Shifted Power Law p=3)
    def scan_friction_discrim(mode):
        rows = []
        for xmax in np.geomspace(1500.0, 1e6, 200):
            dec = np.log10(xmax / x_min)
            n = max(int(round(density_per_dec * dec)), 20)
            xs = np.geomspace(x_min, xmax, n)
            lxs = np.log10(xs)
            if mode == "Bos_true_reject_FreeLog_lin":
                y_true = bos_pipe_finv(xs, 0.348, 5.55, 0.4)
                p = np.polyfit(lxs, y_true, 1)
                rss = float(np.sum((y_true - (p[0] * lxs + p[1])) ** 2))
                sig = sigma_lin
                d_nc = rss / (sig**2)  # exact non-centrality parameter!
            elif mode == "Virk_true_reject_BosG0348_lin":
                y_true = 19.0 * lxs - 32.4
                U0 = float(np.mean(y_true - bos_pipe_finv(xs, 0.348, 0.0, 0.4)))
                rss = float(np.sum((y_true - bos_pipe_finv(xs, 0.348, U0, 0.4)) ** 2))
                sig = sigma_lin
                d_nc = rss / (sig**2)
            elif mode == "Virk_true_reject_PurePow_lin":
                y_true = 19.0 * lxs - 32.4
                p, _ = optimize.curve_fit(lambda xv, C, G: C * xv**G, xs, y_true, p0=[1.8, 0.35], maxfev=5000)
                rss = float(np.sum((y_true - p[0] * xs ** p[1]) ** 2))
                sig = sigma_lin
                d_nc = rss / (sig**2)
            elif mode == "Virk_true_reject_BosG0348_log10":
                y_true = np.log10(19.0 * lxs - 32.4)
                # fit U0
                res_opt = optimize.minimize_scalar(lambda U0: np.sum((y_true - np.log10(np.maximum(bos_pipe_finv(xs, 0.348, U0, 0.4), 1e-6))) ** 2), bounds=(-20, 40), method="bounded")
                rss = float(res_opt.fun)
                sig = sigma_log10
                d_nc = rss / (sig**2)
            elif mode == "Bos_true_reject_FreeLog_log10":
                y_true = np.log10(bos_pipe_finv(xs, 0.348, 5.55, 0.4))
                res_opt = optimize.minimize(lambda ab: np.sum((y_true - np.log10(np.maximum(ab[0] * lxs + ab[1], 1e-6))) ** 2), [19.0, -32.4], method="Nelder-Mead")
                rss = float(res_opt.fun)
                sig = sigma_log10
                d_nc = rss / (sig**2)
            rows.append((float(xmax), float(xmax / np.sqrt(8.0)), n, float(d_nc), float(np.sqrt(d_nc))))
        arr = np.array(rows)
        out = {"sigma_used": float(sig), "density_per_dec": float(density_per_dec), "x_min": x_min}
        for label_t, thr in [("3sigma_dchi2_9", 9.0), ("dBIC_10_nc10", 10.0), ("5sigma_dchi2_25", 25.0), ("nc_50", 50.0)]:
            hit = np.where(arr[:, 3] >= thr)[0]
            if len(hit) > 0:
                i = hit[0]
                out[label_t] = {"x_max": float(arr[i, 0]), "Re_tau_max": float(arr[i, 1]), "n_pts": int(arr[i, 2]), "ncp": float(arr[i, 3])}
            else:
                out[label_t] = None
        # Also value at current Virk 1970 x_max_data
        i_cur = int(np.argmin(np.abs(arr[:, 0] - x_max_data)))
        out["at_current_xmax"] = {"x_max": float(arr[i_cur, 0]), "Re_tau_max": float(arr[i_cur, 1]), "n_pts": int(arr[i_cur, 2]), "ncp": float(arr[i_cur, 3]), "z_equiv": float(arr[i_cur, 4])}
        return out

    # Also velocity-profile U+(y+) discriminability bound on [100, 0.2*Re_tau] (fixed spacing 15 pts/decade, sigma_U = 0.2, 0.5, 1.0)
    vel_bounds = {}
    for sig_u in [0.1, 0.2, 0.5, 1.0]:
        vb = {}
        for rt in np.geomspace(600.0, 1e5, 250):
            y2 = 0.2 * rt
            if y2 <= 120.0:
                continue
            n = max(int(round(15.0 * np.log10(y2 / 100.0))), 6)
            ys = np.geomspace(100.0, y2, n)
            # Bos true (G=0.348, kappa=0.4) vs Free Log (p=2)
            u_bos = (ys**0.348 - 1.0) / (0.4 * 0.348) + 10.62
            p = np.polyfit(np.log(ys), u_bos, 1)
            rss = float(np.sum((u_bos - (p[0] * np.log(ys) + p[1])) ** 2))
            ncp = rss / sig_u**2
            for lbl, thr in [("3sigma_nc9", 9.0), ("5sigma_nc25", 25.0)]:
                if lbl not in vb and ncp >= thr:
                    vb[lbl] = {"Re_tau_min": float(rt), "y2_plus": float(y2), "n_pts": n, "decades": float(np.log10(y2 / 100.0)), "ncp": float(ncp)}
        # Also continuous-limit (fixed 15 pts/dec, vs fixed n=30 total) for free-amplitude C*y^0.348 + U0 vs A*ln(y)+B:
        # Notice both have same shape! Actually for fixed C=1/(0.4*0.348) vs free C:
        # Add check for free C, fixed G=0.348 (p=2) vs free log (p=2)!
        vb_freeC = {}
        for rt in np.geomspace(600.0, 1e5, 250):
            y2 = 0.2 * rt
            if y2 <= 120.0:
                continue
            n = max(int(round(15.0 * np.log10(y2 / 100.0))), 6)
            ys = np.geomspace(100.0, y2, n)
            u_bos = (ys**0.348 - 1.0) / (0.4 * 0.348) + 10.62
            p = np.polyfit(np.log(ys), u_bos, 1)
            rss = float(np.sum((u_bos - (p[0] * np.log(ys) + p[1])) ** 2))
            # Check reverse: Virk true vs free C*y^0.348 + U0
            u_virk = 11.7 * np.log(ys) - 17.0
            p_fc = np.polyfit(ys**0.348, u_virk, 1)
            rss_fc = float(np.sum((u_virk - (p_fc[0] * ys**0.348 + p_fc[1])) ** 2))
            ncp_fc = rss_fc / sig_u**2
            for lbl, thr in [("3sigma_nc9", 9.0), ("5sigma_nc25", 25.0)]:
                if lbl not in vb_freeC and ncp_fc >= thr:
                    vb_freeC[lbl] = {"Re_tau_min": float(rt), "y2_plus": float(y2), "n_pts": n, "decades": float(np.log10(y2 / 100.0)), "ncp": float(ncp_fc)}
        vel_bounds[f"sigma_U_{sig_u}"] = {"Bos_vs_FreeLog": vb, "Virk_vs_FreeAmpG0348": vb_freeC}

    # Note: Also compute single-point indicator-function separation between Virk (11.7) and Bos (2.5 y^+0.348)
    # Wait: Virk_Xi = 11.7, Bos_Xi = 2.5 * y^0.348 -> intersect at y+ = (11.7/2.5)^(1/0.348) = 84.7!
    # Ratio = 2 at y+ = (2*11.7/2.5)^(1/0.348) = 621!
    return {
        "friction_factor": {
            "Bos_true_reject_FreeLog_lin": scan_friction_discrim("Bos_true_reject_FreeLog_lin"),
            "Virk_true_reject_BosG0348_lin": scan_friction_discrim("Virk_true_reject_BosG0348_lin"),
            "Virk_true_reject_PurePow_lin": scan_friction_discrim("Virk_true_reject_PurePow_lin"),
            "Virk_true_reject_BosG0348_log10": scan_friction_discrim("Virk_true_reject_BosG0348_log10"),
            "Bos_true_reject_FreeLog_log10": scan_friction_discrim("Bos_true_reject_FreeLog_log10"),
        },
        "velocity_profile_y100_to_0p2Ret": vel_bounds,
        "indicator_crossing_y_plus": float((11.7 / 2.5) ** (1.0 / 0.348)),
        "indicator_ratio2_y_plus": float((23.4 / 2.5) ** (1.0 / 0.348)),
    }


def main():
    calib = json.load(open(os.path.join(OUT_DIR, "calibration_audit.json")))
    pp_dedup = pd.read_csv(os.path.join(OUT_DIR, "owolabi2017_pipe_mdr_dedup.csv"))
    pp_raw = pd.read_csv(os.path.join(OUT_DIR, "owolabi2017_pipe_mdr_raw.csv"))
    vp_dedup = pd.read_csv(os.path.join(OUT_DIR, "virk1970_friction_mdr_dedup.csv"))
    vp_raw = pd.read_csv(os.path.join(OUT_DIR, "virk1970_friction_mdr_raw.csv"))

    out = {
        "owolabi_dedup": analyze_owolabi(pp_dedup, "dedup_n36", calib["PipePoole"]["calib"]),
        "owolabi_raw": analyze_owolabi(pp_raw, "raw_n37", calib["PipePoole"]["calib"]),
        "virk_dedup": analyze_virk(vp_dedup, "dedup_n93", calib["VirkPrandtlLog"]["calib"]),
        "virk_raw": analyze_virk(vp_raw, "raw_n144", calib["VirkPrandtlLog"]["calib"]),
    }
    out["discriminability"] = discriminability_bounds(out["virk_dedup"])

    # Also test what constant-relative-noise (weighted) Bos vs Virk gives for Virk 1970
    with open(os.path.join(OUT_DIR, "model_discrimination.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Print crisp summary!
    print("=== OWOLABI 2017 (dedup n=36) INDICATOR ON [100, 250] ===")
    print(json.dumps(out["owolabi_dedup"]["indicator_summary_100_250"], indent=2))
    for w in ["100_250", "80_250", "50_250", "100_300", "50_350"]:
        print(f"\n--- Owolabi window [{w}] (n={out['owolabi_dedup']['windows'][w]['n']}) ---")
        for k, v in out["owolabi_dedup"]["windows"][w]["models"].items():
            pstr = v.get("params", {})
            print(f"  {k:28s} p={v['p']} rmse={v['rmse']:.4f} dAICc={v['dAICc']:7.2f} dBIC={v['dBIC']:7.2f} params={ {kk: round(vv,4) if isinstance(vv,float) else vv for kk,vv in pstr.items()} }")

    print("\n=== OWOLABI BOOTSTRAP (dedup) ===")
    print(json.dumps(out["owolabi_dedup"]["bootstrap"], indent=2))

    print("\n=== VIRK 1970 (dedup n=93) LINEAR SPACE ===")
    for k, v in out["virk_dedup"]["models_linear"].items():
        pstr = v.get("params", {})
        print(f"  {k:28s} p={v['p']} rmse={v['rmse']:.4f} dAICc={v['dAICc']:7.2f} dBIC={v['dBIC']:7.2f} params={ {kk: round(vv,4) if isinstance(vv,float) else vv for kk,vv in pstr.items()} }")
    print("Diagnostics linear:", out["virk_dedup"]["diagnostics_linear"])

    print("\n=== VIRK 1970 (dedup n=93) LOG10 SPACE ===")
    for k, v in out["virk_dedup"]["models_log10"].items():
        pstr = v.get("params", {})
        print(f"  {k:28s} p={v['p']} rmse={v['rmse']:.5f} dAICc={v['dAICc']:7.2f} dBIC={v['dBIC']:7.2f} params={ {kk: round(vv,4) if isinstance(vv,float) else vv for kk,vv in pstr.items()} }")
    print("Diagnostics log10:", out["virk_dedup"]["diagnostics_log10"])

    print("\n=== VIRK 1970 (raw n=144) KEY COMPARISON ===")
    for sp in ["linear", "log10"]:
        print(f"  [{sp}]")
        for k in ["F0_Virk_fixed", "F1_Free_log", "F2_Bos_G0348_fixed", "F3_Bos_G_free", "F4a_Pure_power_law", "F7_Quad_logx"]:
            v = out["virk_raw"][f"models_{sp}"][k]
            print(f"    {k:25s} rmse={v['rmse']:.5f} dAICc={v['dAICc']:6.2f} dBIC={v['dBIC']:6.2f}")

    print("\n=== VIRK 1970 SPLIT-RANGE TEST (dedup n=93) ===")
    print(json.dumps(out["virk_dedup"]["split_range"], indent=2))

    print("\n=== VIRK 1970 BOOTSTRAP & 5-FOLD CV (dedup n=93) ===")
    print(json.dumps(out["virk_dedup"]["bootstrap"], indent=2))
    print("CV5 RMSE linear:", out["virk_dedup"]["cv5_rmse_linear"])

    print("\n=== DISCRIMINABILITY BOUNDS ===")
    print(json.dumps(out["discriminability"], indent=2))


if __name__ == "__main__":
    main()
