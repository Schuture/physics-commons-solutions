#!/usr/bin/env python3
"""Additional diagnostics:
1. Full Owolabi (2017) discrete indicator profile Xi(y+).
2. Virk (1970) high-Re subset tests (x >= 500, 1000, 1500, 2000) to test
   whether Bos Eq. (3.3) wins at high Re even if low-Re sublayer is excluded.
3. Exact quadratic curvature b2 predicted by Bos (G=0.348) vs observed b2
   in both linear and log10 spaces, plus Virk's predicted log-log curvature!
4. Robust (Huber / IRLS / trimmed) fits on Virk (1970) and unconstrained F4b.
5. Exact Serafini shifted continuous Virk viscosity plateau Re_tau requirement.
6. Also check Serafini Virk-fit on Owolabi [100,250] and exact raw vs dedup comparison.
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import optimize, stats
from model_discrimination import bos_pipe_finv, ic_stats, add_deltas

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    pp = pd.read_csv(os.path.join(OUT_DIR, "owolabi2017_pipe_mdr_dedup.csv"))
    vp = pd.read_csv(os.path.join(OUT_DIR, "virk1970_friction_mdr_dedup.csv"))
    out = {}

    # 1. Full Owolabi indicator function
    y = pp.y_plus.to_numpy(float)
    u = pp.U_plus.to_numpy(float)
    lny = np.log(y)
    xi_rows = []
    for i in range(1, len(y) - 1):
        sl = (u[i + 1] - u[i - 1]) / (lny[i + 1] - lny[i - 1])
        xi_rows.append({
            "y_plus": float(y[i]), "Y": float(y[i] / y[-1]),
            "U_plus": float(u[i]), "Xi_cd": float(sl),
            "Xi_Bos_ref": float(2.5 * y[i] ** 0.349),
            "Xi_G0349": float(sl * y[i] ** (-0.349)),
        })
    out["owolabi_indicator_full"] = xi_rows
    print("=== OWOLABI (2017) DISCRETE INDICATOR FUNCTION (dedup n=36, R_tau=504.7) ===")
    print("  y+      Y      U+      Xi_cd   Bos_ref   Xi/y+^0.349")
    for r in xi_rows:
        print(f" {r['y_plus']:6.1f}  {r['Y']:.3f}  {r['U_plus']:6.2f}  {r['Xi_cd']:6.2f}   {r['Xi_Bos_ref']:6.2f}    {r['Xi_G0349']:.3f}")

    # Also check Owolabi [100,250] log vs Bos residuals point by point + 2-segment check
    m = (y >= 100) & (y <= 250)
    yw, uw = y[m], u[m]
    p_log = np.polyfit(np.log(yw), uw, 1)
    p_bos, _ = optimize.curve_fit(lambda yv, G, U0: (yv**G - 1)/(0.4*G) + U0, yw, uw, p0=[0.35, 10.6])
    r_log = uw - (p_log[0]*np.log(yw) + p_log[1])
    r_bos = uw - ((yw**p_bos[0] - 1)/(0.4*p_bos[0]) + p_bos[1])
    print("\n=== OWOLABI [100,250] POINT RESIDUALS (data - model) ===")
    print("  y+     U+     r_log    r_bos")
    for yv, uv, rl, rb in zip(yw, uw, r_log, r_bos):
        print(f" {yv:6.1f} {uv:6.2f} {rl:+7.3f} {rb:+7.3f}")

    # 2. Virk 1970 high-Re subsets (both linear and log10)
    x = vp.Rb_f_half.to_numpy(float)
    f = vp.f_inv_half.to_numpy(float)
    lx = np.log10(x)
    lf = np.log10(f)
    hi_res = {}
    print("\n=== VIRK 1970 HIGH-Re SUBSETS (dedup) ===")
    for xmin in [190, 400, 500, 750, 1000, 1500, 2000]:
        mk = x >= xmin
        xm, fm, lxm, lfm = x[mk], f[mk], lx[mk], lf[mk]
        if len(xm) < 10:
            continue
        row = {"n": int(len(xm)), "x_range": [float(xm.min()), float(xm.max())]}
        for sp in ["linear", "log10"]:
            tr = (lambda v: v) if sp == "linear" else (lambda v: np.log10(np.maximum(v, 1e-6)))
            yt = fm if sp == "linear" else lfm
            md = {}
            md["F0_Virk"] = ic_stats(yt - tr(19.0 * lxm - 32.4), 0)
            if sp == "linear":
                p1, cov1 = np.polyfit(lxm, fm, 1, cov=True)
                md["F1_Free_log"] = ic_stats(fm - (p1[0]*lxm + p1[1]), 2)
                md["F1_Free_log"]["a"] = float(p1[0])
                md["F1_Free_log"]["a_se"] = float(np.sqrt(cov1[0, 0]))
                p4 = np.polyfit(lxm, lfm, 1)  # init
                p4, _ = optimize.curve_fit(lambda xv, C, G: C * xv**G, xm, fm, p0=[10**p4[1], p4[0]], maxfev=5000)
                md["F4a_PurePow"] = ic_stats(fm - p4[0]*xm**p4[1], 2)
                md["F4a_PurePow"]["Gamma"] = float(p4[1])
            else:
                p1, cov1 = optimize.curve_fit(lambda xv, a, b: tr(a*np.log10(xv)+b), xm, yt, p0=[19.5, -34.0], maxfev=5000)
                md["F1_Free_log"] = ic_stats(yt - tr(p1[0]*lxm + p1[1]), 2)
                md["F1_Free_log"]["a"] = float(p1[0])
                md["F1_Free_log"]["a_se"] = float(np.sqrt(cov1[0, 0]))
                p4, cov4 = np.polyfit(lxm, yt, 1, cov=True)
                md["F4a_PurePow"] = ic_stats(yt - (p4[0]*lxm + p4[1]), 2)
                md["F4a_PurePow"]["Gamma"] = float(p4[0])
            p2, _ = optimize.curve_fit(lambda xv, U0: tr(bos_pipe_finv(xv, 0.348, U0, 0.4)), xm, yt, p0=[5.6])
            md["F2_Bos_G0348"] = ic_stats(yt - tr(bos_pipe_finv(xm, 0.348, p2[0], 0.4)), 1)
            p3, cov3 = optimize.curve_fit(lambda xv, G, U0: tr(bos_pipe_finv(xv, G, U0, 0.4)), xm, yt, p0=[0.33, 6.0], bounds=([0.001, -50.0], [1.0, 50.0]))
            md["F3_Bos_free"] = ic_stats(yt - tr(bos_pipe_finv(xm, p3[0], p3[1], 0.4)), 2)
            md["F3_Bos_free"]["Gamma"] = float(p3[0])
            md["F3_Bos_free"]["Gamma_se"] = float(np.sqrt(cov3[0, 0]))
            # F4c: Gamma=0.348 fixed, free amplitude & offset (equivalently free kappa, U0 in Bos Eq. 3.3)
            xg348 = (xm**0.348 - 1.0) / 0.348
            if sp == "linear":
                p4c = np.polyfit(xg348, fm, 1)
                md["F4c_Shifted_G0348"] = ic_stats(fm - (p4c[0] * xg348 + p4c[1]), 2)
            else:
                p4c0 = np.polyfit(xg348, fm, 1)
                p4c, _ = optimize.curve_fit(lambda xv, C, D: tr(C * (xv**0.348 - 1.0) / 0.348 + D), xm, yt, p0=p4c0, maxfev=5000)
                md["F4c_Shifted_G0348"] = ic_stats(yt - tr(p4c[0] * xg348 + p4c[1]), 2)
            # F4b: Free amplitude, offset, AND exponent (Box-Cox shifted power law)
            if sp == "linear":
                opt4b = optimize.minimize_scalar(
                    lambda Gv: float(np.sum((fm - np.polyval(np.polyfit((xm**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(xm), fm, 1), (xm**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(xm))) ** 2)),
                    bounds=(-0.5, 1.0), method="bounded",
                )
                G4b = float(opt4b.x)
                xg4b = (xm**G4b - 1.0) / G4b if abs(G4b) > 1e-7 else np.log(xm)
                p4b = np.polyfit(xg4b, fm, 1)
                md["F4b_Shifted_free"] = ic_stats(fm - np.polyval(p4b, xg4b), 3)
                md["F4b_Shifted_free"]["Gamma"] = G4b
            else:
                def _r4b_l(Gv):
                    xg_ = (xm**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(xm)
                    p0_ = np.polyfit(xg_, fm, 1)
                    ro = optimize.minimize(lambda ab: float(np.sum((yt - tr(ab[0] * xg_ + ab[1])) ** 2)), p0_, method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-11, "maxiter": 4000})
                    return float(ro.fun), ro.x
                opt4b = optimize.minimize_scalar(lambda Gv: _r4b_l(Gv)[0], bounds=(-0.5, 1.0), method="bounded")
                G4b = float(opt4b.x)
                _, ab4b = _r4b_l(G4b)
                xg4b = (xm**G4b - 1.0) / G4b if abs(G4b) > 1e-7 else np.log(xm)
                md["F4b_Shifted_free"] = ic_stats(yt - tr(ab4b[0] * xg4b + ab4b[1]), 3)
                md["F4b_Shifted_free"]["Gamma"] = G4b
            # Quad test
            lxc = lxm - lxm.mean()
            X7 = np.column_stack([np.ones_like(lxc), lxc, lxc**2])
            b7, _, _, _ = np.linalg.lstsq(X7, yt, rcond=None)
            r7 = yt - X7 @ b7
            s2 = np.sum(r7**2) / (len(yt) - 3)
            se7 = np.sqrt(np.diag(s2 * np.linalg.inv(X7.T @ X7)))
            md["F7_Quad"] = {"b2": float(b7[2]), "b2_se": float(se7[2]),
                             "t": float(b7[2]/se7[2]), "p": float(2*stats.t.sf(abs(b7[2]/se7[2]), len(yt)-3))}
            # delta AICc/BIC relative to F1_Free_log
            row[sp] = {
                "F0_dAICc_vs_F1": float(md["F0_Virk"]["AICc"] - md["F1_Free_log"]["AICc"]),
                "F2_dAICc_vs_F1": float(md["F2_Bos_G0348"]["AICc"] - md["F1_Free_log"]["AICc"]),
                "F3_dAICc_vs_F1": float(md["F3_Bos_free"]["AICc"] - md["F1_Free_log"]["AICc"]),
                "F4a_dAICc_vs_F1": float(md["F4a_PurePow"]["AICc"] - md["F1_Free_log"]["AICc"]),
                "F4b_dAICc_vs_F1": float(md["F4b_Shifted_free"]["AICc"] - md["F1_Free_log"]["AICc"]),
                "F4b_Gamma": md["F4b_Shifted_free"]["Gamma"],
                "F4c_dAICc_vs_F1": float(md["F4c_Shifted_G0348"]["AICc"] - md["F1_Free_log"]["AICc"]),
                "F2_dBIC_vs_F1": float(md["F2_Bos_G0348"]["BIC"] - md["F1_Free_log"]["BIC"]),
                "F3_dBIC_vs_F1": float(md["F3_Bos_free"]["BIC"] - md["F1_Free_log"]["BIC"]),
                "F1_a": md["F1_Free_log"]["a"], "F1_a_se": md["F1_Free_log"]["a_se"],
                "F3_Gamma": md["F3_Bos_free"]["Gamma"], "F3_Gamma_se": md["F3_Bos_free"]["Gamma_se"],
                "F4a_Gamma": md["F4a_PurePow"]["Gamma"],
                "F7_quad": md["F7_Quad"],
                "F1_rmse": md["F1_Free_log"]["rmse"], "F3_rmse": md["F3_Bos_free"]["rmse"],
            }
        hi_res[f"x_ge_{xmin}"] = row
        rl, rg = row["linear"], row["log10"]
        print(f"  x>={xmin:4d} (n={row['n']:2d}): LIN dAICc(F2-F1)={rl['F2_dAICc_vs_F1']:+6.2f} dAICc(F3-F1)={rl['F3_dAICc_vs_F1']:+6.2f} a={rl['F1_a']:.2f}+/-{rl['F1_a_se']:.2f} G_bos={rl['F3_Gamma']:.3f}+/-{rl['F3_Gamma_se']:.3f} b2={rl['F7_quad']['b2']:+.2f}+/-{rl['F7_quad']['b2_se']:.2f}")
        print(f"                 LOG dAICc(F2-F1)={rg['F2_dAICc_vs_F1']:+6.2f} dAICc(F3-F1)={rg['F3_dAICc_vs_F1']:+6.2f} dAICc(F4a-F1)={rg['F4a_dAICc_vs_F1']:+6.2f} b2={rg['F7_quad']['b2']:+.3f}+/-{rg['F7_quad']['b2_se']:.3f} (t={rg['F7_quad']['t']:+.2f})")
    out["virk_high_Re_subsets"] = hi_res

    # 3. Exact expected quadratic curvature b2 under Bos (G=0.348) vs Virk (19 log10 x - 32.4)!
    lxc = lx - lx.mean()
    X7 = np.column_stack([np.ones_like(lxc), lxc, lxc**2])
    # Linear space
    b_obs_lin = np.linalg.lstsq(X7, f, rcond=None)[0]
    r_obs_lin = f - X7 @ b_obs_lin
    se_lin = np.sqrt(np.diag((np.sum(r_obs_lin**2)/(len(f)-3)) * np.linalg.inv(X7.T @ X7)))
    y_bos_lin = bos_pipe_finv(x, 0.348, 5.55, 0.4)
    b_bos_lin = np.linalg.lstsq(X7, y_bos_lin, rcond=None)[0]
    # Log10 space
    b_obs_log = np.linalg.lstsq(X7, lf, rcond=None)[0]
    r_obs_log = lf - X7 @ b_obs_log
    se_log = np.sqrt(np.diag((np.sum(r_obs_log**2)/(len(f)-3)) * np.linalg.inv(X7.T @ X7)))
    y_virk_log = np.log10(19.0 * lx - 32.4)
    b_virk_log = np.linalg.lstsq(X7, y_virk_log, rcond=None)[0]
    y_bos_log = np.log10(bos_pipe_finv(x, 0.348, 5.55, 0.4))
    b_bos_log = np.linalg.lstsq(X7, y_bos_log, rcond=None)[0]

    curv = {
        "linear_space": {
            "observed_b2": float(b_obs_lin[2]), "observed_b2_se": float(se_lin[2]),
            "Virk_predicted_b2": 0.0,
            "Bos_G0348_predicted_b2": float(b_bos_lin[2]),
            "z_obs_vs_Virk": float(b_obs_lin[2] / se_lin[2]),
            "z_obs_vs_Bos": float((b_obs_lin[2] - b_bos_lin[2]) / se_lin[2]),
        },
        "log10_space": {
            "observed_b2": float(b_obs_log[2]), "observed_b2_se": float(se_log[2]),
            "PurePow_predicted_b2": 0.0,
            "Bos_G0348_predicted_b2": float(b_bos_log[2]),
            "Virk_predicted_b2": float(b_virk_log[2]),
            "z_obs_vs_PurePow": float(b_obs_log[2] / se_log[2]),
            "z_obs_vs_Bos": float((b_obs_log[2] - b_bos_log[2]) / se_log[2]),
            "z_obs_vs_Virk": float((b_obs_log[2] - b_virk_log[2]) / se_log[2]),
        },
    }
    out["curvature_benchmark"] = curv
    print("\n=== CURVATURE BENCHMARK (OBSERVED vs VIRK vs BOS G=0.348) ===")
    print(json.dumps(curv, indent=2))

    # 4. Robust Huber loss check on Virk (1970) (protects against any single outlier point!)
    def huber_fit(fn, p0, y_obs, delta=1.35):
        # IRLS / scipy least_squares soft_l1
        res = optimize.least_squares(lambda p: (y_obs - fn(p)) / delta, p0, loss="huber", f_scale=1.0)
        resid = y_obs - fn(res.x)
        # Pseudo-Huber loss sum
        absr = np.abs(resid)
        h_loss = float(np.sum(np.where(absr <= delta, 0.5 * resid**2, delta * (absr - 0.5 * delta))))
        return res.x, h_loss, float(np.median(absr) * 1.4826), float(np.sqrt(np.mean(resid**2)))

    # Scale delta to 1.35 * MAD_scale of F1
    p1_ols = np.polyfit(lx, f, 1)
    mad_f1 = float(np.median(np.abs(f - (p1_ols[0]*lx + p1_ols[1]))) * 1.4826)
    p1_h, h1, m1, rm1 = huber_fit(lambda p: p[0]*lx + p[1], p1_ols, f, delta=1.35*mad_f1)
    p3_h, h3, m3, rm3 = huber_fit(lambda p: bos_pipe_finv(x, p[0], p[1], 0.4), [0.35, 5.6], f, delta=1.35*mad_f1)
    p4_h, h4, m4, rm4 = huber_fit(lambda p: p[0]*x**p[1], [1.9, 0.36], f, delta=1.35*mad_f1)
    robust = {
        "delta_huber": 1.35 * mad_f1,
        "F1_Free_log": {"a": float(p1_h[0]), "b": float(p1_h[1]), "huber_loss": h1, "mad_sigma": m1, "rmse": rm1},
        "F3_Bos_G_free": {"G": float(p3_h[0]), "U0": float(p3_h[1]), "huber_loss": h3, "mad_sigma": m3, "rmse": rm3},
        "F4a_PurePow": {"C": float(p4_h[0]), "G": float(p4_h[1]), "huber_loss": h4, "mad_sigma": m4, "rmse": rm4},
    }
    # Also test unconstrained F4b_Shifted_power_law convergence to Gamma -> 0!
    f4b_vals = {}
    for G_fix in [0.35, 0.348, 0.20, 0.10, 0.05, 0.01, 0.001, 1e-5]:
        xg = (x**G_fix - 1.0) / G_fix
        p = np.polyfit(xg, f, 1)
        rss = float(np.sum((f - (p[0]*xg + p[1]))**2))
        f4b_vals[str(G_fix)] = {"rss": rss, "rmse": float(np.sqrt(rss/len(f))), "C": float(p[0]), "D": float(p[1])}
    # Check Gamma = 0 exactly (log):
    p0 = np.polyfit(np.log(x), f, 1)
    rss0 = float(np.sum((f - (p0[0]*np.log(x) + p0[1]))**2))
    f4b_vals["0_exact_log"] = {"rss": rss0, "rmse": float(np.sqrt(rss0/len(f))), "C": float(p0[0]), "D": float(p0[1])}
    # And negative Gamma!
    for G_fix in [-0.05, -0.10, -0.20]:
        xg = (x**G_fix - 1.0) / G_fix
        p = np.polyfit(xg, f, 1)
        rss = float(np.sum((f - (p[0]*xg + p[1]))**2))
        f4b_vals[str(G_fix)] = {"rss": rss, "rmse": float(np.sqrt(rss/len(f))), "C": float(p[0]), "D": float(p[1])}
    # Best G in profile likelihood of C*(x^G - 1)/G + D:
    res_g = optimize.minimize_scalar(
        lambda G: float(np.sum((f - np.polyval(np.polyfit((x**G-1)/G if abs(G)>1e-6 else np.log(x), f, 1), (x**G-1)/G if abs(G)>1e-6 else np.log(x)))**2)),
        bounds=(-0.5, 0.8), method="bounded"
    )
    # 95% profile-likelihood CI for G (chi2_1 = 3.841):
    s2_mle = res_g.fun / len(f)
    def prof_d2(G):
        xg = (x**G - 1.0) / G if abs(G) > 1e-6 else np.log(x)
        rss = float(np.sum((f - np.polyval(np.polyfit(xg, f, 1), xg))**2))
        return len(f) * np.log(rss / res_g.fun) - 3.841459
    g_lo = optimize.brentq(prof_d2, -0.5, res_g.x)
    g_hi = optimize.brentq(prof_d2, res_g.x, 0.8)
    out["robust_huber"] = robust
    out["shifted_power_law_profile_G"] = f4b_vals
    out["profile_CI_Gamma_free_amp_linear"] = {
        "G_mle": float(res_g.x), "ci95": [float(g_lo), float(g_hi)],
        "dchi2_at_G0": float(len(f) * np.log(rss0 / res_g.fun)),
        "dchi2_at_G0348": float(len(f) * np.log(f4b_vals["0.348"]["rss"] / res_g.fun)),
        "dchi2_at_G035": float(len(f) * np.log(f4b_vals["0.35"]["rss"] / res_g.fun)),
    }
    # Nonparametric bootstrap (B=5000, seed 20261235) for free-amplitude/offset Box-Cox Gamma (linear)
    rng_f4b = np.random.default_rng(20261235)
    B_f4b = 5000
    G_grid_b = np.linspace(-0.20, 0.40, 241)
    Gs_b = np.empty(B_f4b)
    n_f = len(x)
    idx_b = rng_f4b.integers(0, n_f, size=(B_f4b, n_f))
    for b_i in range(B_f4b):
        xb, fb = x[idx_b[b_i]], f[idx_b[b_i]]
        fc = fb - fb.mean()
        ff = float(np.dot(fc, fc))
        xgb = np.where(
            np.abs(G_grid_b[None, :]) > 1e-7,
            (xb[:, None] ** G_grid_b[None, :] - 1.0) / np.where(np.abs(G_grid_b[None, :]) > 1e-7, G_grid_b[None, :], 1.0),
            np.log(xb)[:, None],
        )
        xgbc = xgb - xgb.mean(axis=0, keepdims=True)
        rss_b = ff - ((fc @ xgbc) ** 2) / np.sum(xgbc * xgbc, axis=0)
        ig = int(np.argmin(rss_b))
        gh = G_grid_b[ig]
        if 0 < ig < len(G_grid_b) - 1:
            y0, y1, y2 = rss_b[ig - 1], rss_b[ig], rss_b[ig + 1]
            d2 = y0 - 2.0 * y1 + y2
            if d2 > 0:
                gh = G_grid_b[ig] + np.clip(0.5 * (y0 - y2) / d2, -0.5, 0.5) * 0.0025
        Gs_b[b_i] = gh
    out["bootstrap_Gamma_free_amp_linear"] = {
        "B": B_f4b, "seed": 20261235,
        "G_median": float(np.median(Gs_b)),
        "ci95": [float(np.percentile(Gs_b, 2.5)), float(np.percentile(Gs_b, 97.5))],
        "frac_G_le_0": float(np.mean(Gs_b <= 0.0)),
        "frac_G_ge_0348": float(np.mean(Gs_b >= 0.348)),
    }
    print("\n=== ROBUST HUBER & PROFILE LIKELIHOOD FOR FREE-AMPLITUDE C*(x^G-1)/G + D ===")
    print(json.dumps(robust, indent=2))
    print("Profile MLE & 95% CI:", json.dumps(out["profile_CI_Gamma_free_amp_linear"], indent=2))
    # Also exact profile likelihood CI for Gamma on log10 space!
    def prof_rss_log10(G):
        if abs(G) < 1e-6:
            xg = np.log(x)
        else:
            xg = (x**G - 1.0) / G
        p_init = np.polyfit(xg, f, 1)
        res_o = optimize.minimize(lambda ab: float(np.sum((lf - np.log10(np.maximum(ab[0]*xg + ab[1], 1e-6)))**2)), p_init, method="Nelder-Mead")
        return float(res_o.fun)
    res_gl = optimize.minimize_scalar(prof_rss_log10, bounds=(-0.4, 0.5), method="bounded")
    def prof_d2_l(G):
        return len(f) * np.log(prof_rss_log10(G) / res_gl.fun) - 3.841459
    gl_lo = optimize.brentq(prof_d2_l, -0.4, res_gl.x)
    gl_hi = optimize.brentq(prof_d2_l, res_gl.x, 0.5)
    out["profile_CI_Gamma_free_amp_log10"] = {
        "G_mle": float(res_gl.x), "ci95": [float(gl_lo), float(gl_hi)],
        "dchi2_at_G0": float(len(f) * np.log(prof_rss_log10(0.0) / res_gl.fun)),
        "dchi2_at_G0348": float(len(f) * np.log(prof_rss_log10(0.348) / res_gl.fun)),
    }
    print("Profile MLE & 95% CI (log10):", json.dumps(out["profile_CI_Gamma_free_amp_log10"], indent=2))

    # 5. Also compute exact Serafini shifted continuous Virk viscosity plateau Re_tau requirement
    shifted_req = {}
    for eps in [0.10, 0.05, 0.02, 0.01]:
        # mu_eff/mu_0 = max(1, y+/11.7) -> Xi = 11.7(1-Y) on [11.7, eps*Re_tau]
        # 1 decade: eps*Re_tau >= 117 -> Re_tau >= 117/eps
        shifted_req[str(eps)] = {"Re_tau_1_decade_from_11p7": 117.0 / eps, "Re_tau_1_decade_from_30": 300.0 / eps}
    out["shifted_virk_plateau_Re_tau_reqs"] = shifted_req

    # 6. Closure-free MMB stress budget on Owolabi (2017) (r + p_s = 1 - Y - dU+/dy+)
    rt_ow = float(y[-1])
    Y_ow = y / rt_ow
    budget_3pt = []
    for i in range(1, len(y) - 1):
        xi_v = float((u[i + 1] - u[i - 1]) / (lny[i + 1] - lny[i - 1]))
        dudy = xi_v / float(y[i])
        tot = 1.0 - float(Y_ow[i])
        budget_3pt.append({
            "y_plus": float(y[i]), "Y": float(Y_ow[i]), "Xi": xi_v,
            "dU_dy": dudy, "r_plus_ps": tot - dudy,
            "visc_frac": dudy / tot if tot > 1e-6 else None,
        })
    budget_5pt = []
    for i in range(2, len(y) - 2):
        sl5, _ = np.polyfit(lny[i - 2 : i + 3], u[i - 2 : i + 3], 1)
        dudy = float(sl5) / float(y[i])
        tot = 1.0 - float(Y_ow[i])
        budget_5pt.append({
            "y_plus": float(y[i]), "Y": float(Y_ow[i]), "Xi_5pt": float(sl5),
            "dU_dy": dudy, "r_plus_ps": tot - dudy,
            "visc_frac": dudy / tot if tot > 1e-6 else None,
        })
    pk3 = max(budget_3pt, key=lambda r: r["r_plus_ps"])
    pk5 = max(budget_5pt, key=lambda r: r["r_plus_ps"])
    sub3 = [r for r in budget_3pt if 100.0 <= r["y_plus"] <= 250.0]
    sub5 = [r for r in budget_5pt if 100.0 <= r["y_plus"] <= 250.0]
    out["owolabi_mmb_stress_budget"] = {
        "R_tau": rt_ow,
        "peak_3pt": pk3, "peak_5pt": pk5,
        "window_100_250_3pt": {
            "visc_frac_range": [min(r["visc_frac"] for r in sub3), max(r["visc_frac"] for r in sub3)],
            "r_plus_ps_range": [min(r["r_plus_ps"] for r in sub3), max(r["r_plus_ps"] for r in sub3)],
        },
        "window_100_250_5pt": {
            "visc_frac_range": [min(r["visc_frac"] for r in sub5), max(r["visc_frac"] for r in sub5)],
            "r_plus_ps_range": [min(r["r_plus_ps"] for r in sub5), max(r["r_plus_ps"] for r in sub5)],
        },
        "newtonian_ref_visc_frac_y100": float((2.5 / 100.0) / (1.0 - 100.0 / rt_ow)),
        "newtonian_ref_visc_frac_y250": float((2.5 / 250.0) / (1.0 - 250.0 / rt_ow)),
        "profile_3pt": budget_3pt,
        "profile_5pt": budget_5pt,
    }
    # Bulk integration audit of Owolabi (2017) vs Virk (1970) and Bos Eq. (3.3)
    y0_ow = np.concatenate([[0.0], Y_ow])
    u0_ow = np.concatenate([[0.0], u])
    Ub_ow = float(2.0 * np.trapezoid((1.0 - y0_ow) * u0_ow, y0_ow))
    finv_ow = Ub_ow / np.sqrt(2.0)
    x_ow = float(np.sqrt(8.0) * rt_ow)
    finv_virk_ow = float(19.0 * np.log10(x_ow) - 32.4)
    finv_bos_ow_0349 = float(bos_pipe_finv(x_ow, 0.349, 10.62, 0.4))
    finv_bos_ow_fit = float(bos_pipe_finv(x_ow, float(p_bos[0]), float(p_bos[1]), 0.4))
    out["owolabi_bulk_integral_audit"] = {
        "R_tau": rt_ow, "x_Rb_f_half": x_ow,
        "Ub_plus_owolabi": Ub_ow, "finv_owolabi": finv_ow,
        "finv_virk_at_x": finv_virk_ow,
        "diff_finv_owolabi_minus_virk": finv_ow - finv_virk_ow,
        "diff_Ub_owolabi_minus_virk": (finv_ow - finv_virk_ow) * np.sqrt(2.0),
        "finv_bos_G0349_U0_10p62": finv_bos_ow_0349,
        "Ub_bos_G0349_U0_10p62": finv_bos_ow_0349 * np.sqrt(2.0),
        "finv_bos_fitted": finv_bos_ow_fit,
        "Ub_bos_fitted": finv_bos_ow_fit * np.sqrt(2.0),
        "mean_U_minus_Virk_100_250": float(np.mean(uw - (11.7 * np.log(yw) - 17.0))),
    }

    # 7. Exact F4b profile-likelihood 95% CIs on high-Re subsets (dedup) and raw n=144
    def f4b_profile_summary(xv, fv):
        nv = len(xv)
        lxv = np.log10(xv)
        s1v = ic_stats(fv - np.polyval(np.polyfit(lxv, fv, 1), lxv), 2)
        def _rg(Gv):
            xg_ = (xv**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(xv)
            return float(np.sum((fv - np.polyval(np.polyfit(xg_, fv, 1), xg_)) ** 2))
        opt_ = optimize.minimize_scalar(_rg, bounds=(-0.8, 1.2), method="bounded")
        Gm_, rmin_ = float(opt_.x), float(opt_.fun)
        xgm_ = (xv**Gm_ - 1.0) / Gm_ if abs(Gm_) > 1e-7 else np.log(xv)
        s4bv = ic_stats(fv - np.polyval(np.polyfit(xgm_, fv, 1), xgm_), 3)
        s4cv = ic_stats(fv - np.polyval(np.polyfit((xv**0.348 - 1.0) / 0.348, fv, 1), (xv**0.348 - 1.0) / 0.348), 2)
        lo_ = optimize.brentq(lambda Gv: nv * np.log(_rg(Gv) / rmin_) - 3.841459, -1.5, Gm_)
        hi_ = optimize.brentq(lambda Gv: nv * np.log(_rg(Gv) / rmin_) - 3.841459, Gm_, 1.5)
        return {
            "n": nv, "G_mle": Gm_, "ci95": [float(lo_), float(hi_)],
            "dAICc_F4b_vs_F1": float(s4bv["AICc"] - s1v["AICc"]),
            "dAICc_F4c_vs_F1": float(s4cv["AICc"] - s1v["AICc"]),
            "dchi2_at_G0": float(nv * np.log(_rg(0.0) / rmin_)),
            "dchi2_at_G0348": float(nv * np.log(_rg(0.348) / rmin_)),
        }

    vp_raw = pd.read_csv(os.path.join(OUT_DIR, "virk1970_friction_mdr_raw.csv"))
    xr, fr = vp_raw.Rb_f_half.to_numpy(float), vp_raw.f_inv_half.to_numpy(float)
    out["virk_F4b_profile_subsets"] = {
        "dedup_x_ge_500": f4b_profile_summary(x[x >= 500.0], f[x >= 500.0]),
        "dedup_x_ge_1000": f4b_profile_summary(x[x >= 1000.0], f[x >= 1000.0]),
        "raw_all_n144": f4b_profile_summary(xr, fr),
        "raw_x_ge_500": f4b_profile_summary(xr[xr >= 500.0], fr[xr >= 500.0]),
        "raw_x_ge_1000": f4b_profile_summary(xr[xr >= 1000.0], fr[xr >= 1000.0]),
    }

    # 8. Non-i.i.d. robustness on dedup n=93: wild (Rademacher) bootstrap + K-bin aggregated fits
    xg_mle = (x ** res_g.x - 1.0) / res_g.x
    p_mle = np.polyfit(xg_mle, f, 1)
    yhat_mle = np.polyval(p_mle, xg_mle)
    res_mle = f - yhat_mle
    rng_w = np.random.default_rng(20261240)
    B_w = 5000
    xg_all_w = np.where(
        np.abs(G_grid_b[None, :]) > 1e-7,
        (x[:, None] ** G_grid_b[None, :] - 1.0) / np.where(np.abs(G_grid_b[None, :]) > 1e-7, G_grid_b[None, :], 1.0),
        np.log(x)[:, None],
    )
    xgc_w = xg_all_w - xg_all_w.mean(axis=0, keepdims=True)
    den_w = np.sum(xgc_w * xgc_w, axis=0)
    Gs_w = np.empty(B_w)
    for b_i in range(B_w):
        w_sign = rng_w.choice([-1.0, 1.0], size=len(x))
        fb_w = yhat_mle + w_sign * res_mle
        fc_w = fb_w - fb_w.mean()
        rss_w = float(np.dot(fc_w, fc_w)) - ((fc_w @ xgc_w) ** 2) / den_w
        ig = int(np.argmin(rss_w))
        gh = G_grid_b[ig]
        if 0 < ig < len(G_grid_b) - 1:
            y0, y1, y2 = rss_w[ig - 1], rss_w[ig], rss_w[ig + 1]
            d2 = y0 - 2.0 * y1 + y2
            if d2 > 0:
                gh = G_grid_b[ig] + np.clip(0.5 * (y0 - y2) / d2, -0.5, 0.5) * 0.0025
        Gs_w[b_i] = gh
    bins_out = {}
    for K_bin in [8, 10, 12, 15, 20]:
        edges = np.geomspace(x.min() * 0.999, x.max() * 1.001, K_bin + 1)
        bx, bf = [], []
        for ii in range(K_bin):
            mk_b = (x >= edges[ii]) & (x < edges[ii + 1])
            if np.sum(mk_b) > 0:
                bx.append(float(np.exp(np.mean(np.log(x[mk_b])))))
                bf.append(float(np.mean(f[mk_b])))
        bins_out[f"K_{K_bin}"] = f4b_profile_summary(np.array(bx), np.array(bf))
    out["virk_non_iid_robustness"] = {
        "wild_bootstrap_rademacher": {
            "B": B_w, "seed": 20261240,
            "G_median": float(np.median(Gs_w)),
            "ci95": [float(np.percentile(Gs_w, 2.5)), float(np.percentile(Gs_w, 97.5))],
            "frac_G_le_0": float(np.mean(Gs_w <= 0.0)),
            "frac_G_ge_0348": float(np.mean(Gs_w >= 0.348)),
        },
        "log_spaced_bin_means": bins_out,
    }

    # 9. Finite-Re viscous-sublayer degeneracy check: a*log10(x) + b + c/x vs F4b
    X_sub = np.column_stack([lx, np.ones_like(lx), 1.0 / x])
    b_sub = np.linalg.lstsq(X_sub, f, rcond=None)[0]
    r_sub = f - X_sub @ b_sub
    s2_sub = float(np.sum(r_sub ** 2)) / (len(f) - 3)
    se_sub = np.sqrt(np.diag(s2_sub * np.linalg.inv(X_sub.T @ X_sub)))
    t_sub = float(b_sub[2] / se_sub[2])
    st_sub_lin = ic_stats(r_sub, 3)
    st_f1_lin = ic_stats(f - np.polyval(np.polyfit(lx, f, 1), lx), 2)
    fn_sub_log = lambda xv, a, bb, c: np.log10(np.maximum(a * np.log10(xv) + bb + c / xv, 1e-6))
    pl_sub, covl_sub = optimize.curve_fit(fn_sub_log, x, lf, p0=b_sub)
    sel_sub = np.sqrt(np.diag(covl_sub))
    st_sub_log = ic_stats(lf - fn_sub_log(x, *pl_sub), 3)
    p1l_ref, _ = optimize.curve_fit(lambda xv, a, bb: np.log10(np.maximum(a * np.log10(xv) + bb, 1e-6)), x, lf, p0=[19.5, -33.7])
    st_f1_log = ic_stats(lf - np.log10(p1l_ref[0] * lx + p1l_ref[1]), 2)
    out["virk_log_plus_sublayer_degeneracy"] = {
        "linear": {
            "a": float(b_sub[0]), "a_se": float(se_sub[0]),
            "b": float(b_sub[1]), "b_se": float(se_sub[1]),
            "c": float(b_sub[2]), "c_se": float(se_sub[2]),
            "t_c": t_sub, "p_c": float(2.0 * stats.t.sf(abs(t_sub), len(f) - 3)),
            "rmse": st_sub_lin["rmse"],
            "dAICc_vs_F1": float(st_sub_lin["AICc"] - st_f1_lin["AICc"]),
        },
        "log10": {
            "a": float(pl_sub[0]), "a_se": float(sel_sub[0]),
            "b": float(pl_sub[1]), "b_se": float(sel_sub[1]),
            "c": float(pl_sub[2]), "c_se": float(sel_sub[2]),
            "rmse": st_sub_log["rmse"],
            "dAICc_vs_F1": float(st_sub_log["AICc"] - st_f1_log["AICc"]),
        },
        "class2_theoretical_c_range": [float(np.sqrt(8.0) * 96.79584727662649), float(np.sqrt(8.0) * 145.19377091493973)],
    }

    # 10. 2D (kappa, Gamma) profile-likelihood ridge for Bos Eq. (3.3) on dedup n=93 (linear)
    ridge = []
    for Gv in [0.0, 0.001, 0.057654, 0.10, 0.130355, 0.20, 0.30, 0.348, 0.40]:
        xg_ = (x**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(x)
        p_ = np.polyfit(xg_, f, 1)
        rss_fk = float(np.sum((f - np.polyval(p_, xg_)) ** 2))
        k_opt = float(2.0 / (np.sqrt(2.0) * p_[0] * (Gv + 1.0) * (Gv + 2.0) * (8.0 ** (Gv / 2.0))))
        base04 = bos_pipe_finv(x, Gv, 0.0, 0.4)
        U0_04 = float(np.mean(f - base04) * np.sqrt(2.0))
        rss_04 = float(np.sum((f - bos_pipe_finv(x, Gv, U0_04, 0.4)) ** 2))
        ridge.append({
            "Gamma": Gv, "kappa_opt": k_opt,
            "dchi2_free_kappa": float(len(f) * np.log(rss_fk / res_g.fun)),
            "U0_kappa04": U0_04,
            "dchi2_kappa04": float(len(f) * np.log(rss_04 / res_g.fun)),
        })
    out["bos_eq33_kappa_gamma_ridge"] = ridge

    # 11. Errors-in-variables-free implicit regression against Re_b = x * f^(-1/2)
    #     Eliminates shared-f correlation between x = Re_b f^(1/2) and y = f^(-1/2)
    Re_b = x * f
    def _solve_imp(Reb, g_fn, dg_fn, y0):
        yv = y0.copy()
        for _ in range(12):
            xv = Reb / yv
            step = (yv - g_fn(xv)) / (1.0 + (Reb / (yv * yv)) * dg_fn(xv))
            yv = np.maximum(yv - step, 1.0)
            if np.max(np.abs(step)) < 1e-12:
                break
        return yv
    def _dbos(xv, Gv, kap=0.4):
        rt = xv / np.sqrt(8.0)
        return (2.0 * (rt ** (Gv - 1.0)) / np.sqrt(8.0)) / (np.sqrt(2.0) * kap * (Gv + 1.0) * (Gv + 2.0))
    eiv_out = {"Re_b_range": [float(Re_b.min()), float(Re_b.max())]}
    for tname, tr_fn in [("finv_of_Reb", lambda v: v), ("log10_f_of_Reb", lambda v: -2.0 * np.log10(v))]:
        yt_e = tr_fn(f)
        # F0 Virk fixed
        y0_e = _solve_imp(Re_b, lambda xv: 19.0 * np.log10(xv) - 32.4, lambda xv: 19.0 / (np.log(10.0) * xv), f)
        s0_e = ic_stats(yt_e - tr_fn(y0_e), 0)
        # F1 Free log
        r1_e = optimize.minimize(
            lambda ab: float(np.sum((yt_e - tr_fn(_solve_imp(Re_b, lambda xv: ab[0] * np.log10(xv) + ab[1], lambda xv: ab[0] / (np.log(10.0) * xv), f))) ** 2)),
            [19.8, -34.5], method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-12},
        )
        y1_e = _solve_imp(Re_b, lambda xv: r1_e.x[0] * np.log10(xv) + r1_e.x[1], lambda xv: r1_e.x[0] / (np.log(10.0) * xv), f)
        s1_e = ic_stats(yt_e - tr_fn(y1_e), 2)
        # F3 Bos (kappa=0.4 fixed)
        r3_e = optimize.minimize(
            lambda gu: float(np.sum((yt_e - tr_fn(_solve_imp(Re_b, lambda xv: bos_pipe_finv(xv, max(gu[0], 1e-4), gu[1], 0.4), lambda xv: _dbos(xv, max(gu[0], 1e-4), 0.4), f))) ** 2)),
            [0.35, 5.5], method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-12},
        )
        y3_e = _solve_imp(Re_b, lambda xv: bos_pipe_finv(xv, r3_e.x[0], r3_e.x[1], 0.4), lambda xv: _dbos(xv, r3_e.x[0], 0.4), f)
        s3_e = ic_stats(yt_e - tr_fn(y3_e), 2)
        # F4b profile over Gamma & F4c at Gamma=0.348
        def _rss4b_e(Gv):
            xg0_ = (x**Gv - 1.0) / Gv if abs(Gv) > 1e-6 else np.log(x)
            p0_ = np.polyfit(xg0_, f, 1)
            rc_ = optimize.minimize(
                lambda cd: float(np.sum((yt_e - tr_fn(_solve_imp(Re_b, lambda xv: cd[0] * ((xv**Gv - 1.0) / Gv if abs(Gv) > 1e-6 else np.log(xv)) + cd[1], lambda xv: cd[0] * (xv ** (Gv - 1.0)), f))) ** 2)),
                p0_, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-11},
            )
            return float(rc_.fun), rc_.x
        og_e = optimize.minimize_scalar(lambda Gv: _rss4b_e(Gv)[0], bounds=(-0.15, 0.35), method="bounded", options={"xatol": 1e-5})
        Gm_e = float(og_e.x)
        rmin_e, cdm_e = _rss4b_e(Gm_e)
        r348_e, _ = _rss4b_e(0.348)
        glo_e = optimize.brentq(lambda Gv: len(f) * np.log(_rss4b_e(Gv)[0] / rmin_e) - 3.841459, -0.15, Gm_e, xtol=1e-4)
        ghi_e = optimize.brentq(lambda Gv: len(f) * np.log(_rss4b_e(Gv)[0] / rmin_e) - 3.841459, Gm_e, 0.35, xtol=1e-4)
        s4b_e = ic_stats(np.sqrt(rmin_e / len(f)) * np.ones(len(f)), 3)
        s4c_e = ic_stats(np.sqrt(r348_e / len(f)) * np.ones(len(f)), 2)
        eiv_out[tname] = {
            "F0_dAICc_vs_F1": float(s0_e["AICc"] - s1_e["AICc"]),
            "F1_rmse": s1_e["rmse"], "F1_a": float(r1_e.x[0]), "F1_b": float(r1_e.x[1]),
            "F3_rmse": s3_e["rmse"], "F3_Gamma": float(r3_e.x[0]), "F3_U0": float(r3_e.x[1]),
            "F3_dAICc_vs_F1": float(s3_e["AICc"] - s1_e["AICc"]),
            "F4c_dAICc_vs_F1": float(s4c_e["AICc"] - s1_e["AICc"]),
            "F4b_rmse": s4b_e["rmse"], "F4b_Gamma": Gm_e,
            "F4b_ci95": [float(glo_e), float(ghi_e)],
            "F4b_kappa_equiv": float(2.0 / (np.sqrt(2.0) * cdm_e[0] * (Gm_e + 1.0) * (Gm_e + 2.0) * (8.0 ** (Gm_e / 2.0)))),
            "F4b_dAICc_vs_F1": float(s4b_e["AICc"] - s1_e["AICc"]),
            "F4b_dchi2_at_G0": float(len(f) * np.log(s1_e["rss"] / rmin_e)),
            "F4b_dchi2_at_G0348": float(len(f) * np.log(r348_e / rmin_e)),
        }
    out["virk_eiv_free_Reb_fits"] = eiv_out

    # 12. Contiguous 5-block CV (ordered by x) & forward high-Re extrapolation on Virk (1970)
    ord_x = np.argsort(x)
    xs_o, fs_o = x[ord_x], f[ord_x]
    def _fit_pred_models(xtr, ytr, xte):
        lxtr, lxte = np.log10(xtr), np.log10(xte)
        pr = {"F0_Virk_fixed": 19.0 * lxte - 32.4}
        pr["F1_Free_log"] = np.polyval(np.polyfit(lxtr, ytr, 1), lxte)
        p3_, _ = optimize.curve_fit(lambda xv, Gv, U0v: bos_pipe_finv(xv, Gv, U0v, 0.4), xtr, ytr, p0=[0.35, 5.6], bounds=([0.001, -50.0], [1.0, 50.0]), maxfev=10000)
        pr["F3_Bos_k04"] = bos_pipe_finv(xte, p3_[0], p3_[1], 0.4)
        p4c_ = np.polyfit((xtr**0.348 - 1.0) / 0.348, ytr, 1)
        pr["F4c_G0348_freeCD"] = np.polyval(p4c_, (xte**0.348 - 1.0) / 0.348)
        og_ = optimize.minimize_scalar(
            lambda Gv: float(np.sum((ytr - np.polyval(np.polyfit((xtr**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(xtr), ytr, 1), (xtr**Gv - 1.0) / Gv if abs(Gv) > 1e-7 else np.log(xtr))) ** 2)),
            bounds=(-0.5, 1.0), method="bounded",
        )
        Gb_ = float(og_.x)
        xg_tr = (xtr**Gb_ - 1.0) / Gb_ if abs(Gb_) > 1e-7 else np.log(xtr)
        xg_te = (xte**Gb_ - 1.0) / Gb_ if abs(Gb_) > 1e-7 else np.log(xte)
        pr["F4b_Free_pow"] = np.polyval(np.polyfit(xg_tr, ytr, 1), xg_te)
        return pr, Gb_
    blks = np.array_split(np.arange(len(xs_o)), 5)
    sq_blk = {k: [] for k in ["F0_Virk_fixed", "F1_Free_log", "F3_Bos_k04", "F4c_G0348_freeCD", "F4b_Free_pow"]}
    Gs_blk = []
    for bi in range(5):
        te_i = blks[bi]
        tr_i = np.concatenate([blks[j] for j in range(5) if j != bi])
        prs, gb_ = _fit_pred_models(xs_o[tr_i], fs_o[tr_i], xs_o[te_i])
        Gs_blk.append(gb_)
        for k, pv_ in prs.items():
            sq_blk[k].extend((fs_o[te_i] - pv_) ** 2)
    extrap = {}
    for sp_x in [1000.0, 1500.0, 2000.0]:
        mtr = xs_o < sp_x
        mte = xs_o >= sp_x
        prs, gtr_ = _fit_pred_models(xs_o[mtr], fs_o[mtr], xs_o[mte])
        extrap[f"train_lt_{int(sp_x)}"] = {
            "n_train": int(np.sum(mtr)), "n_test": int(np.sum(mte)), "F4b_Gamma_train": gtr_,
            "models": {
                k: {"rmse": float(np.sqrt(np.mean((fs_o[mte] - pv_) ** 2))), "mean_bias": float(np.mean(fs_o[mte] - pv_))}
                for k, pv_ in prs.items()
            },
        }
    out["virk_block_cv_and_extrapolation"] = {
        "contiguous_5block_cv_rmse": {k: float(np.sqrt(np.mean(v))) for k, v in sq_blk.items()},
        "contiguous_5block_F4b_Gammas": Gs_blk,
        "forward_extrapolation": extrap,
    }

    # 13. Vuong (1989) non-nested LR & Clarke sign tests + finite-sample parametric bootstrap calibration
    def _vuong_clarke(rA, rB):
        n_ = len(rA)
        s2A, s2B = float(np.mean(rA**2)), float(np.mean(rB**2))
        d_ll = -0.5 * (np.log(2.0 * np.pi * s2A) + (rA**2) / s2A) + 0.5 * (np.log(2.0 * np.pi * s2B) + (rB**2) / s2B)
        lr_ = float(np.sum(d_ll))
        zv_ = float(lr_ / (np.sqrt(n_) * float(np.std(d_ll, ddof=1))))
        npos_ = int(np.sum(d_ll > 0.0))
        return {
            "LR": lr_, "Z_vuong": zv_, "p_vuong": float(2.0 * stats.norm.sf(abs(zv_))),
            "clarke_n_favor_A": npos_, "n": n_, "p_clarke": float(stats.binomtest(npos_, n_, 0.5).pvalue),
        }
    p1_lin = np.polyfit(lx, f, 1); r1_lin = f - np.polyval(p1_lin, lx)
    p3_lin, _ = optimize.curve_fit(lambda xv, Gv, U0v: bos_pipe_finv(xv, Gv, U0v, 0.4), x, f, p0=[0.35, 5.6], bounds=([0.001, -50.0], [1.0, 50.0]))
    r3_lin = f - bos_pipe_finv(x, *p3_lin, 0.4)
    xg348_f = (x**0.348 - 1.0) / 0.348
    p4c_lin = np.polyfit(xg348_f, f, 1); r4c_lin = f - np.polyval(p4c_lin, xg348_f)
    p1_lg, _ = optimize.curve_fit(lambda xv, av, bv: np.log10(np.maximum(av * np.log10(xv) + bv, 1e-6)), x, lf, p0=[19.5, -33.7])
    r1_lg = lf - np.log10(p1_lg[0] * lx + p1_lg[1])
    p3_lg, _ = optimize.curve_fit(lambda xv, Gv, U0v: np.log10(np.maximum(bos_pipe_finv(xv, Gv, U0v, 0.4), 1e-6)), x, lf, p0=[0.36, 4.1], bounds=([0.001, -50.0], [1.0, 50.0]))
    r3_lg = lf - np.log10(bos_pipe_finv(x, *p3_lg, 0.4))
    p4c_lg, _ = optimize.curve_fit(lambda xv, Cv, Dv: np.log10(np.maximum(Cv * (xv**0.348 - 1.0) / 0.348 + Dv, 1e-6)), x, lf, p0=p4c_lin)
    r4c_lg = lf - np.log10(p4c_lg[0] * xg348_f + p4c_lg[1])

    rng_pb = np.random.default_rng(20261250)
    B_pb = 2000
    G_grid_pb = np.linspace(-0.30, 0.60, 361)
    xg_pb = np.where(
        np.abs(G_grid_pb[None, :]) > 1e-7,
        (x[:, None] ** G_grid_pb[None, :] - 1.0) / np.where(np.abs(G_grid_pb[None, :]) > 1e-7, G_grid_pb[None, :], 1.0),
        np.log(x)[:, None],
    )
    xgc_pb = xg_pb - xg_pb.mean(axis=0, keepdims=True)
    den_pb = np.sum(xgc_pb * xgc_pb, axis=0)
    pb_cal = {}
    for hkey, mu_h, s_h, g_h, obs_dc in [
        ("H0_Gamma_0", np.polyval(p1_lin, lx), float(np.sqrt(np.sum(r1_lin**2) / (len(f) - 2))), 0.0, out["profile_CI_Gamma_free_amp_linear"]["dchi2_at_G0"]),
        ("H0_Gamma_0p348", np.polyval(p4c_lin, xg348_f), float(np.sqrt(np.sum(r4c_lin**2) / (len(f) - 2))), 0.348, out["profile_CI_Gamma_free_amp_linear"]["dchi2_at_G0348"]),
    ]:
        ih = int(np.argmin(np.abs(G_grid_pb - g_h)))
        dcs = np.empty(B_pb)
        for bi in range(B_pb):
            yb_ = mu_h + rng_pb.normal(0.0, s_h, size=len(f))
            yc_ = yb_ - yb_.mean()
            rss_v = float(np.dot(yc_, yc_)) - ((yc_ @ xgc_pb) ** 2) / den_pb
            dcs[bi] = len(f) * np.log(rss_v[ih] / float(np.min(rss_v)))
        pb_cal[hkey] = {
            "B": B_pb, "seed": 20261250,
            "crit95_boot": float(np.percentile(dcs, 95.0)),
            "obs_dchi2": float(obs_dc),
            "p_boot": float(np.mean(dcs >= obs_dc)),
        }
    out["virk_vuong_clarke_and_calibration"] = {
        "linear_F1_vs_F3": _vuong_clarke(r1_lin, r3_lin),
        "linear_F1_vs_F4c": _vuong_clarke(r1_lin, r4c_lin),
        "log10_F1_vs_F3": _vuong_clarke(r1_lg, r3_lg),
        "log10_F1_vs_F4c": _vuong_clarke(r1_lg, r4c_lg),
        "parametric_bootstrap_calibration": pb_cal,
    }

    with open(os.path.join(OUT_DIR, "extra_checks.json"), "w") as f_out:
        json.dump(out, f_out, indent=2)


if __name__ == "__main__":
    main()
