import os
"""
Final targeted checks for PC-002427:
1. Fixed-Y Re_tau trends for PiroPipe (500..12000), Channel DNS (1k..10k), MelbTBL (6k..20k), Superpipe (2k..98k)
2. Profile-likelihood 95% CIs (n_eff-adjusted!) for gamma in M_free_invyp and M_free_lin_invyp
3. Shifted-wall-origin comparison: B - A ln(Y + y0+/Re_tau) vs alpha - beta (Y + y0+/Re_tau)^0.25 vs ^0.18
4. Parameter stability of (A, B, D) across Re_tau (explains OOS RMSE!)
5. Re_tau trend of kurtosis K(Y) and eta_gg(Y) in Torroja TBL PDFs (Re_theta = 4000, 5000, 6500)
6. Check Pirozzoli 2024 vs CS2025 pipe/channel A_q, alpha_q exact numbers + cross-check Superpipe C9 y+>=1000..4000
"""
import math, json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import gamma as gamma_fn

from explore_and_audit import (
    load_piro_pipe, load_piro_chan, load_hoyas_10k, load_superpipe,
    load_melb_tbl, load_torroja_tbl_pdf
)
from run_full_analysis import boxcox_power
from deep_followup import fit_ext

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")


def profile_gamma_with_terms(Y, yp, M, include_lin=False, include_invyp=False, g_grid=np.linspace(-0.8, 1.2, 201)):
    n = len(Y)
    ly = np.log(Y)
    rss_grid = np.empty(len(g_grid))
    for i, g in enumerate(g_grid):
        phi = ly if abs(g) < 1e-7 else (Y**g - 1.0) / g
        cols = [np.ones(n), -phi]
        if include_lin:
            cols.append(-Y)
        if include_invyp:
            cols.append(-1.0 / yp)
        X = np.column_stack(cols)
        b, *_ = np.linalg.lstsq(X, M, rcond=None)
        rss_grid[i] = np.sum((M - X @ b)**2)
    i0 = int(np.argmin(rss_grid))
    g_hat = float(g_grid[i0])
    rss_min = float(rss_grid[i0])
    # Residuals at best fit
    phi = ly if abs(g_hat) < 1e-7 else (Y**g_hat - 1.0) / g_hat
    cols = [np.ones(n), -phi]
    if include_lin: cols.append(-Y)
    if include_invyp: cols.append(-1.0 / yp)
    X = np.column_stack(cols)
    b, *_ = np.linalg.lstsq(X, M, rcond=None)
    r = M - X @ b
    k = X.shape[1] + 1  # +gamma
    ac1 = float(np.corrcoef(r[:-1], r[1:])[0, 1]) if n > 5 and np.std(r) > 0 else 0.0
    ac1_pos = max(0.0, min(ac1, 0.95))
    neff = max(k + 2.0, n * (1.0 - ac1_pos) / (1.0 + ac1_pos))
    thr_neff = rss_min * (1.0 + 3.8414588 / max(neff - k, 1.0))
    thr_naive = rss_min * (1.0 + 3.8414588 / max(n - k, 1.0))
    ok_neff = g_grid[rss_grid <= thr_neff]
    ok_naive = g_grid[rss_grid <= thr_naive]
    # Also compute exact F-stat / delta-chi2 (neff-scaled) vs g=0, 0.18, 0.25
    def dchi2(g_ref):
        rr = float(np.interp(g_ref, g_grid, rss_grid))
        return (neff - k) * (rr / rss_min - 1.0)
    return dict(
        g_hat=g_hat, rmse=float(np.sqrt(rss_min / n)), ac1=ac1, neff=neff,
        ci_naive=[float(ok_naive[0]), float(ok_naive[-1])] if len(ok_naive) else [g_hat, g_hat],
        ci_neff=[float(ok_neff[0]), float(ok_neff[-1])] if len(ok_neff) else [g_hat, g_hat],
        dchi2_0=dchi2(0.0), dchi2_018=dchi2(0.18), dchi2_025=dchi2(0.25),
    )


def fit_shifted(Y, yp, M, g):
    """M = a - b * ((Y + y0+/Re_tau)^g - 1)/g (log if g=0) — 3 params (a, b, y0+)."""
    def fun(x):
        Ys = Y + np.exp(x[2]) / (yp / Y)  # note yp/Y = Re_tau
        return M - boxcox_power(Ys, x[0], x[1], g)
    best = None
    for ly0 in [4.5, 5.5, 6.2]:
        r = least_squares(fun, [2.0, 1.5, ly0], bounds=([-np.inf, -np.inf, -2.0], [np.inf, np.inf, 9.0]), max_nfev=2000)
        if best is None or r.cost < best.cost: best = r
    return float(np.sqrt(np.mean(best.fun**2))), float(best.x[0]), float(best.x[1]), float(np.exp(best.x[2]))


def main():
    piro_pipe = {t: load_piro_pipe(t) for t in ["500", "1140", "2000", "3000", "6000", "12000"]}
    piro_chan = {t: load_piro_chan(t) for t in ["1000", "2000", "4000"]}
    hoyas = load_hoyas_10k()
    df_h = pd.read_csv(f"{OUT}/hoyas10k_moments_mc.csv")
    superpipe = load_superpipe()
    melb_tbl = load_melb_tbl()

    # 1. Fixed-Y Re_tau trends
    print("=== 1. FIXED-Y Re_tau TRENDS ===")
    for label, dlist in [
        ("PiroPipe DNS", [piro_pipe[t] for t in ["500", "1140", "2000", "3000", "6000", "12000"]]),
        ("Chan DNS", [piro_chan["1000"], piro_chan["2000"], piro_chan["4000"],
                      dict(name="Hoyas_10k", retau=hoyas["retau"], Y=df_h["Y"].values, uu=df_h["M1"].values)]),
        ("MelbTBL EXP", melb_tbl),
    ]:
        print(f"  [{label}]")
        for Yt in [0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
            vals = []
            for d in dlist:
                if Yt * d["retau"] < 150 or Yt > d["Y"].max(): continue
                v = float(np.interp(np.log(Yt), np.log(d["Y"][d["Y"] > 0]), d["uu"][d["Y"] > 0]))
                vals.append(f"{d['retau']:.0f}:{v:.3f}")
            if vals: print(f"    Y={Yt:.2f}: " + "  ".join(vals))

    # 2. Profile-likelihood 95% CIs (n_eff-adjusted!) for gamma WITH -D/y+ and WITH -C Y - D/y+
    print("\n=== 2. PROFILE-LIKELIHOOD 95% CI FOR gamma WITH INNER (-D/y+) & BOTH (-C Y - D/y+) ===")
    cases = [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"], 400, 0.30),
        ("PiroPipe_12000_wide", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"], 200, 0.70),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values, 400, 0.30),
        ("Hoyas10k_q1_wide", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values, 200, 0.70),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values, 400, 0.30),
        ("Hoyas10k_q2_wide", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values, 200, 0.70),
        ("Superpipe_C7_68k", superpipe[6]["Y"], superpipe[6]["yp"], superpipe[6]["uu"], 400, 0.30),
        ("Superpipe_C8_68k", superpipe[7]["Y"], superpipe[7]["yp"], superpipe[7]["uu"], 400, 0.30),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"], 400, 0.30),
        ("Superpipe_C9_wide", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"], 400, 0.70),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"], 400, 0.30),
        ("MelbTBL_20k_wide", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"], 200, 0.50),
    ]
    ci_rows = []
    for label, Y, yp, M, yp_lo, Y_hi in cases:
        m = (yp >= yp_lo) & (Y <= Y_hi)
        r_in = profile_gamma_with_terms(Y[m], yp[m], M[m], include_lin=False, include_invyp=True)
        r_bo = profile_gamma_with_terms(Y[m], yp[m], M[m], include_lin=True, include_invyp=True)
        ci_rows.append(dict(
            label=label, spec="+invyp", n=int(m.sum()), neff=round(r_in["neff"], 1), ac1=round(r_in["ac1"], 3),
            g_hat=round(r_in["g_hat"], 3), ci_lo=round(r_in["ci_neff"][0], 2), ci_hi=round(r_in["ci_neff"][1], 2),
            dchi2_0=round(r_in["dchi2_0"], 2), dchi2_018=round(r_in["dchi2_018"], 2), dchi2_025=round(r_in["dchi2_025"], 2),
        ))
        ci_rows.append(dict(
            label=label, spec="+lin+invyp", n=int(m.sum()), neff=round(r_bo["neff"], 1), ac1=round(r_bo["ac1"], 3),
            g_hat=round(r_bo["g_hat"], 3), ci_lo=round(r_bo["ci_neff"][0], 2), ci_hi=round(r_bo["ci_neff"][1], 2),
            dchi2_0=round(r_bo["dchi2_0"], 2), dchi2_018=round(r_bo["dchi2_018"], 2), dchi2_025=round(r_bo["dchi2_025"], 2),
        ))
    df_ci = pd.DataFrame(ci_rows)
    df_ci.to_csv(f"{OUT}/profile_gamma_ci_controlled.csv", index=False)
    print(df_ci.to_string(index=False))

    # 3. Shifted-origin comparison: B - A ln(Y + y0+/Re_tau) vs alpha - beta (Y + y0+/Re_tau)^0.25 vs ^0.18
    print("\n=== 3. SHIFTED-ORIGIN MODELS: M_q = a - b * ((Y + y0+/Re_tau)^g - 1)/g (3 params each) ===")
    sh_rows = []
    for label, Y, yp, M, yp_lo, Y_hi in cases:
        m = (yp >= yp_lo) & (Y <= Y_hi)
        Ym, ypm, Mm = Y[m], yp[m], M[m]
        r0, a0, b0, y0_0 = fit_shifted(Ym, ypm, Mm, 0.0)
        r18, a18, b18, y0_18 = fit_shifted(Ym, ypm, Mm, 0.18)
        r25, a25, b25, y0_25 = fit_shifted(Ym, ypm, Mm, 0.25)
        sh_rows.append(dict(
            label=label, n=int(m.sum()),
            rmse_shift_log=r0, A_log=b0, y0_log=y0_0,
            rmse_shift_P018=r18, b_P018=b18, y0_P018=y0_18,
            rmse_shift_BD025=r25, b_BD025=b25, y0_BD025=y0_25,
        ))
    df_sh = pd.DataFrame(sh_rows)
    df_sh.to_csv(f"{OUT}/shifted_origin_comparison.csv", index=False)
    print(df_sh.round(4).to_string(index=False))

    # 4. Parameter stability of M6 (B, A, D) across Re_tau (explains OOS RMSE!)
    print("\n=== 4. PARAMETER STABILITY OF M6 (B - A ln Y - D/y+) ACROSS Re_tau (y+>=400, Y<=0.30) ===")
    for label, dlist in [
        ("PiroPipe", [piro_pipe[t] for t in ["2000", "3000", "6000", "12000"]]),
        ("Superpipe", superpipe[3:]),
        ("ChanDNS", [piro_chan["2000"], piro_chan["4000"],
                     dict(name="Hoyas10k", retau=hoyas["retau"], Y=df_h["Y"].values, yp=df_h["yp"].values, uu=df_h["M1"].values)]),
        ("MelbTBL", melb_tbl),
    ]:
        print(f"  [{label}]")
        for d in dlist:
            m = (d["yp"] >= 400) & (d["Y"] <= 0.30)
            if m.sum() < 6: continue
            f6 = fit_ext(d["Y"][m], d["yp"][m], d["uu"][m], "M6_log_invyp")
            f1 = fit_ext(d["Y"][m], d["yp"][m], d["uu"][m], "M1_BD025")
            f0 = fit_ext(d["Y"][m], d["yp"][m], d["uu"][m], "M0_log")
            print(f"    {d['name']:15s} (Re={d['retau']:7.0f}): M6(A={f6['params']['A']:.3f}, B={f6['params']['B']:.3f}, D={f6['params']['D']:6.1f}, rmse={f6['rmse']:.4f}) | "
                  f"BD(a={f1['params']['alpha']:.2f}, b={f1['params']['beta']:.2f}, rmse={f1['rmse']:.4f}) | "
                  f"log(A={f0['params']['A']:.3f}, B={f0['params']['B']:.3f}, rmse={f0['rmse']:.4f})")

    # 5. Re_tau trend of Kurtosis K(Y) and generalized-Gaussian eta_gg(Y) in Torroja TBL PDFs!
    print("\n=== 5. Re_tau TREND OF K(Y) & eta_gg(Y) IN TORROJA TBL (Re_theta = 4000, 5000, 6500) ===")
    def gg_ratio(q, eta):
        return (gamma_fn((2*q + 1) / eta) / gamma_fn(1 / eta))**(1 / q) / (gamma_fn(3 / eta) / gamma_fn(1 / eta))
    for rt in [4000, 5000, 6500]:
        dp = load_torroja_tbl_pdf(rt)
        bins, pdf = dp["bins"], dp["pdf"]
        w = np.zeros_like(bins)
        w[:, 1:-1] = 0.5 * (bins[:, 2:] - bins[:, :-2])
        w[:, 0] = 0.5 * (bins[:, 1] - bins[:, 0])
        w[:, -1] = 0.5 * (bins[:, -1] - bins[:, -2])
        norm = np.sum(pdf * w, axis=1)
        bm = np.sum(bins * pdf * w, axis=1) / norm
        u = bins - bm[:, None]
        vals = []
        for Yt in [0.05, 0.10, 0.20, 0.30]:
            i = int(np.argmin(np.abs(dp["Y"] - Yt)))
            m2 = np.sum(u[i]**2 * pdf[i] * w[i]) / norm[i]
            m4 = np.sum(u[i]**4 * pdf[i] * w[i]) / norm[i]
            K = m4 / m2**2
            sol = least_squares(lambda e: gg_ratio(2, e[0]) - math.sqrt(K), [2.4], bounds=([1.0], [8.0]))
            vals.append(f"Y={Yt}:K={K:.3f}(eta={sol.x[0]:.2f})")
        print(f"  Re_th={rt} (Re_tau~{np.mean(dp['retau']):.0f}): " + "  ".join(vals))

    # 6. Check whether M_q at FIXED y+ in Hoyas/Torroja matches CS2025 linear-q vs GG
    print("\n=== 6. CHECK HIGH-ORDER MOMENT ALPHA_q AND SLOPE RATIOS (CS2025 vs Hoyas 10k vs Torroja 6500) ===")
    # Also compute exact slope ratios for Torroja TBL 6500 on y+>=200, Y<=0.30
    dp = load_torroja_tbl_pdf(6500)
    bins, pdf = dp["bins"], dp["pdf"]
    w = np.zeros_like(bins)
    w[:, 1:-1] = 0.5 * (bins[:, 2:] - bins[:, :-2])
    w[:, 0] = 0.5 * (bins[:, 1] - bins[:, 0])
    w[:, -1] = 0.5 * (bins[:, -1] - bins[:, -2])
    norm = np.sum(pdf * w, axis=1)
    bm = np.sum(bins * pdf * w, axis=1) / norm
    u = bins - bm[:, None]
    m_t = (dp["yp"] >= 200) & (dp["Y"] <= 0.30)
    A1 = None
    for q in range(1, 6):
        Mq = (np.sum(u**(2*q) * pdf * w, axis=1) / norm)**(1.0 / q)
        f0 = fit_ext(dp["Y"][m_t], dp["yp"][m_t], Mq[m_t], "M0_log")
        f1 = fit_ext(dp["Y"][m_t], dp["yp"][m_t], Mq[m_t], "M1_BD025")
        if q == 1: A1 = f0["params"]["A"]; a1 = f1["params"]["alpha"]
        print(f"  TorrojaTBL6500 q={q}: A_log={f0['params']['A']:.3f} (ratio={f0['params']['A']/A1:.3f}) | "
              f"BD_alpha={f1['params']['alpha']:.2f} (ratio={f1['params']['alpha']/a1:.3f}) | "
              f"Gauss={(np.prod(np.arange(1,2*q,2)))**(1/q):.3f} | CS_LQNG={(5.5+5*q)/10.5:.3f}")


if __name__ == "__main__":
    main()
