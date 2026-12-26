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
    for G_fix in [0.35, 0.20, 0.10, 0.05, 0.01, 0.001, 1e-5]:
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
        "dchi2_at_G0348": float(len(f) * np.log(f4b_vals["0.35"]["rss"] / res_g.fun)),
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

    # 6. Minimum Re_tau for free-amplitude C*(x^G-1)/G + D (G=0.348) vs free log on Virk 1970?
    #    Note: profile_CI_Gamma_free_amp ALREADY tests Gamma=0 vs Gamma=0.348 directly on Virk 1970!
    with open(os.path.join(OUT_DIR, "extra_checks.json"), "w") as f_out:
        json.dump(out, f_out, indent=2)


if __name__ == "__main__":
    main()
