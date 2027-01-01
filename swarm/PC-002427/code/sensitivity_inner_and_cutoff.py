"""
Systematic sensitivity audit for PC-002427 (Review Round 1, Point 3):
1. Sensitivity of fitted Box-Cox exponent gamma to inner-correction form:
   - None (2-param Box-Cox)
   - -D / (y+)^p for p in {0.5, 1.0, 1.5, 2.0}
   - Shifted origin a - b * ((Y + y0+/Re_tau)^gamma - 1) / gamma (free gamma)
   across PiroPipe 12k, Hoyas 10k (q=1,2), Superpipe C6-C9, MelbTBL 20k (Y <= 0.30, y+ >= 400 and y+ >= 1000).
2. Sensitivity of fitted gamma to lower cutoff y+_min in {200, 300, 400, 600, 800, 1000, 1200, 1500, 2000, 3000}
   at fixed Y <= 0.30 (with none, -D/y+, and -D/y+^2).
3. Complete Re_tau trajectory of gamma_hat (with 95% n_eff-adjusted CIs) across ALL 19 profiles
   (PiroPipe, PiroChan, TorrojaChan, Hoyas10k, MelbTBL, Superpipe C4-C9) to test monotonicity.
4. Planted-truth check of inner-term misspecification (planting true log + D/y+^2 and true BD + D/y+^2
   and fitting with -D/y+ vs -D/y+^2).
"""
import os, math
import numpy as np
import pandas as pd
import sympy as sp
from scipy.optimize import least_squares, minimize_scalar, brentq
from scipy.special import gamma as gamma_fn
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from explore_and_audit import (
    load_piro_pipe, load_piro_pipe_tke, load_piro_chan, load_torroja_chan,
    load_hoyas_10k, load_superpipe, load_melb_tbl, load_torroja_tbl_pdf
)
from run_full_analysis import boxcox_power, local_derivatives_logY

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
FIG_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def profile_gamma_power_inner(Y, yp, M, inner_pow=None, include_lin=False, g_grid=np.linspace(-0.8, 1.2, 1001)):
    """
    Profile-likelihood fit of:
      M(Y, y+) = a - b * (Y^g - 1)/g  [- C * Y]  [- D / (y+)^inner_pow]
    Returns continuous g_hat, n_eff-adjusted 95% CI, RMSEs at g=0, 0.18, 0.25, g_hat, and structural dchi2.
    """
    n = len(Y)
    ly = np.log(Y)
    def rss_of_g(g):
        phi = ly if abs(g) < 1e-7 else (Y**g - 1.0) / g
        cols = [np.ones(n), -phi]
        if include_lin:
            cols.append(-Y)
        if inner_pow is not None:
            cols.append(-(yp ** (-inner_pow)))
        X = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(X, M, rcond=None)
        return float(np.sum((M - X @ beta) ** 2))

    rss_grid = np.array([rss_of_g(g) for g in g_grid])
    i0 = int(np.argmin(rss_grid))
    lo_b = g_grid[max(0, i0 - 2)]
    hi_b = g_grid[min(len(g_grid) - 1, i0 + 2)]
    opt = minimize_scalar(rss_of_g, bounds=(lo_b, hi_b), method="bounded")
    g_hat = float(opt.x)
    rss_min = float(min(opt.fun, rss_grid[i0]))

    # Fit at best g_hat for parameters and residual autocorrelation
    def eval_at(g):
        phi = ly if abs(g) < 1e-7 else (Y**g - 1.0) / g
        cols = [np.ones(n), -phi]
        if include_lin:
            cols.append(-Y)
        if inner_pow is not None:
            cols.append(-(yp ** (-inner_pow)))
        X = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(X, M, rcond=None)
        r = M - X @ beta
        return beta, r, float(np.sqrt(np.mean(r**2))), float(np.sum(r**2)), X.shape[1]

    beta, r, rmse_best, _, n_lin = eval_at(g_hat)
    k = n_lin + 1  # linear params + gamma
    ac1 = float(np.corrcoef(r[:-1], r[1:])[0, 1]) if n > 5 and np.std(r) > 0 else 0.0
    ac1_pos = max(0.0, min(ac1, 0.95))
    neff = max(k + 2.0, n * (1.0 - ac1_pos) / (1.0 + ac1_pos))
    thr_neff = rss_min * (1.0 + 3.8414588 / max(neff - k, 1.0))
    ok = g_grid[rss_grid <= thr_neff]
    ci_lo, ci_hi = (float(ok[0]), float(ok[-1])) if len(ok) else (g_hat, g_hat)

    _, _, rmse_0, rss_0, _ = eval_at(0.0)
    _, _, rmse_018, rss_018, _ = eval_at(0.18)
    _, _, rmse_025, rss_025, _ = eval_at(0.25)

    def dchi2(rss_ref):
        return (neff - k) * (rss_ref / rss_min - 1.0)

    out = dict(
        n=n, neff=neff, ac1=ac1, k=k,
        g_hat=g_hat, ci_lo=ci_lo, ci_hi=ci_hi,
        rmse_best=rmse_best, rmse_0=rmse_0, rmse_018=rmse_018, rmse_025=rmse_025,
        dchi2_0=dchi2(rss_0), dchi2_018=dchi2(rss_018), dchi2_025=dchi2(rss_025),
        a=float(beta[0]), b=float(beta[1]),
        D=float(beta[-1]) if inner_pow is not None else 0.0,
    )
    return out


def fit_shifted_free_gamma(Y, yp, M):
    """4-parameter shifted-origin Box-Cox: M = a - b * ((Y + y0+/Re_tau)^g - 1)/g."""
    retau = yp / Y
    def fun(x):
        Ys = Y + np.exp(x[3]) / retau
        return M - boxcox_power(Ys, x[0], x[1], x[2])
    best = None
    for g0 in [0.0, 0.15, 0.25]:
        for ly0 in [4.5, 5.8, 6.5]:
            r = least_squares(
                fun, [2.0, 1.5, g0, ly0],
                bounds=([-np.inf, -np.inf, -1.0, -2.0], [np.inf, np.inf, 1.5, 9.0]),
                max_nfev=3000,
            )
            if best is None or r.cost < best.cost:
                best = r
    return dict(
        g_hat=float(best.x[2]),
        y0_plus=float(np.exp(best.x[3])),
        b=float(best.x[1]),
        rmse=float(np.sqrt(np.mean(best.fun**2))),
    )


def dlnY_weights(Y):
    """Trapezoidal quadrature weights in t = ln(Y), normalized to mean 1."""
    t = np.log(Y)
    w = np.zeros_like(t)
    w[1:-1] = 0.5 * (t[2:] - t[:-2])
    w[0] = 0.5 * (t[1] - t[0])
    w[-1] = 0.5 * (t[-1] - t[-2])
    return w / np.mean(w)


def fit_gamma_weighted(Y, yp, M, inner_pow=None, weights=None, g_grid=np.linspace(-0.8, 1.2, 401)):
    """Weighted least squares profile fit for M = a - b*(Y^g-1)/g [- D/(y+)^p]."""
    n = len(Y)
    ly = np.log(Y)
    sw = np.ones(n) if weights is None else np.sqrt(weights)

    def rss_of_g(g):
        phi = ly if abs(g) < 1e-7 else (Y**g - 1.0) / g
        cols = [np.ones(n), -phi]
        if inner_pow is not None:
            cols.append(-(yp ** (-inner_pow)))
        X = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(X * sw[:, None], M * sw, rcond=None)
        return float(np.sum(((M - X @ beta) * sw) ** 2))

    rss_grid = np.array([rss_of_g(g) for g in g_grid])
    i0 = int(np.argmin(rss_grid))
    opt = minimize_scalar(rss_of_g, bounds=(g_grid[max(0, i0 - 2)], g_grid[min(len(g_grid) - 1, i0 + 2)]), method="bounded")
    g_hat = float(opt.x)

    def eval_at(g):
        phi = ly if abs(g) < 1e-7 else (Y**g - 1.0) / g
        cols = [np.ones(n), -phi]
        if inner_pow is not None:
            cols.append(-(yp ** (-inner_pow)))
        X = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(X * sw[:, None], M * sw, rcond=None)
        r = M - X @ beta
        return float(np.sqrt(np.sum((r * sw) ** 2) / np.sum(sw ** 2)))

    return dict(g_hat=g_hat, wrmse=eval_at(g_hat), wrmse_0=eval_at(0.0), wrmse_25=eval_at(0.25))


def main():
    piro_pipe = {t: load_piro_pipe(t) for t in ["2000", "3000", "6000", "12000"]}
    piro_chan = {t: load_piro_chan(t) for t in ["2000", "4000"]}
    torroja_chan = {t: load_torroja_chan(t) for t in ["2000", "4200"]}
    hoyas = load_hoyas_10k()
    df_h = pd.read_csv(f"{OUT}/hoyas10k_moments_mc.csv")
    superpipe = load_superpipe()
    melb_tbl = load_melb_tbl()

    # 1. Inner-term sensitivity on y+ >= 400, Y <= 0.30
    print("=== 1. INNER-CORRECTION SENSITIVITY (y+ >= 400, Y <= 0.30) ===")
    key_datasets = [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"]),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values),
        ("Superpipe_C7_68k", superpipe[6]["Y"], superpipe[6]["yp"], superpipe[6]["uu"]),
        ("Superpipe_C8_68k", superpipe[7]["Y"], superpipe[7]["yp"], superpipe[7]["uu"]),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"]),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"]),
    ]
    inner_rows = []
    for label, Y, yp, M in key_datasets:
        m = (yp >= 400.0) & (Y <= 0.30) & np.isfinite(M)
        Ym, ypm, Mm = Y[m], yp[m], M[m]
        for spec, ipow in [("none", None), ("-D/yp^0.5", 0.5), ("-D/yp", 1.0), ("-D/yp^1.5", 1.5), ("-D/yp^2", 2.0)]:
            r = profile_gamma_power_inner(Ym, ypm, Mm, inner_pow=ipow)
            inner_rows.append(dict(
                dataset=label, spec=spec, n=r["n"], neff=round(r["neff"], 1), ac1=round(r["ac1"], 3),
                g_hat=round(r["g_hat"], 3), ci_lo=round(r["ci_lo"], 3), ci_hi=round(r["ci_hi"], 3),
                rmse_0=round(r["rmse_0"], 5), rmse_018=round(r["rmse_018"], 5),
                rmse_025=round(r["rmse_025"], 5), rmse_best=round(r["rmse_best"], 5),
                dchi2_0=round(r["dchi2_0"], 2), dchi2_018=round(r["dchi2_018"], 2), dchi2_025=round(r["dchi2_025"], 2),
                D=round(r["D"], 2),
            ))
        # Also shifted-origin free gamma
        sh = fit_shifted_free_gamma(Ym, ypm, Mm)
        inner_rows.append(dict(
            dataset=label, spec="shifted_origin_free", n=int(len(Ym)), neff=np.nan, ac1=np.nan,
            g_hat=round(sh["g_hat"], 3), ci_lo=np.nan, ci_hi=np.nan,
            rmse_0=np.nan, rmse_018=np.nan, rmse_025=np.nan, rmse_best=round(sh["rmse"], 5),
            dchi2_0=np.nan, dchi2_018=np.nan, dchi2_025=np.nan, D=round(sh["y0_plus"], 1),
        ))
    df_inner = pd.DataFrame(inner_rows)
    df_inner.to_csv(f"{OUT}/sensitivity_inner_term.csv", index=False)
    print(df_inner[["dataset", "spec", "n", "g_hat", "ci_lo", "ci_hi", "rmse_0", "rmse_018", "rmse_025", "rmse_best", "dchi2_0", "dchi2_025"]].to_string(index=False))

    # 2. Cutoff y+_min sensitivity at Y <= 0.30
    print("\n=== 2. CUTOFF y+_min SENSITIVITY (Y <= 0.30) ===")
    cut_rows = []
    for label, Y, yp, M in key_datasets:
        cuts = [200, 300, 400, 600, 800, 1000, 1200, 1500]
        if "Superpipe" in label:
            cuts += [2000, 3000]
        for yp_lo in cuts:
            m = (yp >= yp_lo) & (Y <= 0.30) & np.isfinite(M)
            if np.sum(m) < 7:
                continue
            Ym, ypm, Mm = Y[m], yp[m], M[m]
            dec = math.log10(Ym.max() / Ym.min())
            for spec, ipow in [("none", None), ("-D/yp", 1.0), ("-D/yp^2", 2.0)]:
                r = profile_gamma_power_inner(Ym, ypm, Mm, inner_pow=ipow)
                cut_rows.append(dict(
                    dataset=label, yp_min=yp_lo, n=r["n"], dec=round(dec, 2), spec=spec,
                    g_hat=round(r["g_hat"], 3), ci_lo=round(r["ci_lo"], 3), ci_hi=round(r["ci_hi"], 3),
                    D=round(r["D"], 2),
                    rmse_0=round(r["rmse_0"], 5), rmse_018=round(r["rmse_018"], 5),
                    rmse_025=round(r["rmse_025"], 5), rmse_best=round(r["rmse_best"], 5),
                    dchi2_0=round(r["dchi2_0"], 2), dchi2_025=round(r["dchi2_025"], 2),
                ))
    df_cut = pd.DataFrame(cut_rows)
    df_cut.to_csv(f"{OUT}/sensitivity_yp_cutoff.csv", index=False)
    for ds in ["PiroPipe_12000", "Hoyas10k_q1", "Hoyas10k_q2", "Superpipe_C8_68k", "Superpipe_C9_98k", "MelbTBL_20k"]:
        print(f"\n  [{ds}] (Y <= 0.30):")
        sub = df_cut[(df_cut["dataset"] == ds) & (df_cut["yp_min"].isin([200, 400, 600, 800, 1000, 1200, 1500, 2000, 3000]))]
        print(sub[["yp_min", "n", "dec", "spec", "g_hat", "ci_lo", "ci_hi", "rmse_0", "rmse_025", "rmse_best"]].to_string(index=False))

    # 3. Complete Re_tau trajectory across ALL 19 profiles (y+ >= 400, Y <= 0.30)
    print("\n=== 3. FULL Re_tau TRAJECTORY OF g_hat (y+ >= 400, Y <= 0.30) ===")
    all_profs = [
        ("pipe_DNS", "PiroPipe_2000", piro_pipe["2000"]["retau"], piro_pipe["2000"]["Y"], piro_pipe["2000"]["yp"], piro_pipe["2000"]["uu"]),
        ("pipe_DNS", "PiroPipe_3000", piro_pipe["3000"]["retau"], piro_pipe["3000"]["Y"], piro_pipe["3000"]["yp"], piro_pipe["3000"]["uu"]),
        ("pipe_DNS", "PiroPipe_6000", piro_pipe["6000"]["retau"], piro_pipe["6000"]["Y"], piro_pipe["6000"]["yp"], piro_pipe["6000"]["uu"]),
        ("pipe_DNS", "PiroPipe_12000", piro_pipe["12000"]["retau"], piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"]),
        ("pipe_EXP", "Superpipe_C4", superpipe[3]["retau"], superpipe[3]["Y"], superpipe[3]["yp"], superpipe[3]["uu"]),
        ("pipe_EXP", "Superpipe_C5", superpipe[4]["retau"], superpipe[4]["Y"], superpipe[4]["yp"], superpipe[4]["uu"]),
        ("pipe_EXP", "Superpipe_C6", superpipe[5]["retau"], superpipe[5]["Y"], superpipe[5]["yp"], superpipe[5]["uu"]),
        ("pipe_EXP", "Superpipe_C7", superpipe[6]["retau"], superpipe[6]["Y"], superpipe[6]["yp"], superpipe[6]["uu"]),
        ("pipe_EXP", "Superpipe_C8", superpipe[7]["retau"], superpipe[7]["Y"], superpipe[7]["yp"], superpipe[7]["uu"]),
        ("pipe_EXP", "Superpipe_C9", superpipe[8]["retau"], superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"]),
        ("chan_DNS", "PiroChan_2000", piro_chan["2000"]["retau"], piro_chan["2000"]["Y"], piro_chan["2000"]["yp"], piro_chan["2000"]["uu"]),
        ("chan_DNS", "TorrojaChan_2000", torroja_chan["2000"]["retau"], torroja_chan["2000"]["Y"], torroja_chan["2000"]["yp"], torroja_chan["2000"]["uu"]),
        ("chan_DNS", "PiroChan_4000", piro_chan["4000"]["retau"], piro_chan["4000"]["Y"], piro_chan["4000"]["yp"], piro_chan["4000"]["uu"]),
        ("chan_DNS", "TorrojaChan_4200", torroja_chan["4200"]["retau"], torroja_chan["4200"]["Y"], torroja_chan["4200"]["yp"], torroja_chan["4200"]["uu"]),
        ("chan_DNS", "Hoyas10k_q1", hoyas["retau"], df_h["Y"].values, df_h["yp"].values, df_h["M1"].values),
        ("tbl_EXP", "MelbTBL_6k", melb_tbl[0]["retau"], melb_tbl[0]["Y"], melb_tbl[0]["yp"], melb_tbl[0]["uu"]),
        ("tbl_EXP", "MelbTBL_10k", melb_tbl[1]["retau"], melb_tbl[1]["Y"], melb_tbl[1]["yp"], melb_tbl[1]["uu"]),
        ("tbl_EXP", "MelbTBL_14k", melb_tbl[2]["retau"], melb_tbl[2]["Y"], melb_tbl[2]["yp"], melb_tbl[2]["uu"]),
        ("tbl_EXP", "MelbTBL_20k", melb_tbl[3]["retau"], melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"]),
    ]
    traj_rows = []
    for grp, label, retau, Y, yp, M in all_profs:
        m = (yp >= 400.0) & (Y <= 0.30) & np.isfinite(M)
        if np.sum(m) < 6:
            continue
        Ym, ypm, Mm = Y[m], yp[m], M[m]
        r0 = profile_gamma_power_inner(Ym, ypm, Mm, inner_pow=None)
        r1 = profile_gamma_power_inner(Ym, ypm, Mm, inner_pow=1.0)
        r2 = profile_gamma_power_inner(Ym, ypm, Mm, inner_pow=2.0)
        traj_rows.append(dict(
            group=grp, label=label, retau=round(retau, 1), n=int(np.sum(m)),
            dec=round(math.log10(Ym.max() / Ym.min()), 2),
            g_none=round(r0["g_hat"], 3), ci_none=f"[{r0['ci_lo']:.2f},{r0['ci_hi']:.2f}]",
            g_invyp=round(r1["g_hat"], 3), ci_invyp=f"[{r1['ci_lo']:.2f},{r1['ci_hi']:.2f}]",
            g_invyp2=round(r2["g_hat"], 3), ci_invyp2=f"[{r2['ci_lo']:.2f},{r2['ci_hi']:.2f}]",
        ))
    df_traj = pd.DataFrame(traj_rows)
    df_traj.to_csv(f"{OUT}/retau_gamma_trajectory.csv", index=False)
    print(df_traj.to_string(index=False))

    # 4. Planted-truth test for inner-term misspecification (-D/yp^2 vs -D/yp)!
    print("\n=== 4. PLANTED-TRUTH MISSPECIFICATION CHECK (fit with -D/yp vs -D/yp^2 on y+>=400, Y<=0.30) ===")
    pt_rows = []
    grids = [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"]),
        ("Hoyas10k", df_h["Y"].values, df_h["yp"].values),
        ("Superpipe_C9", superpipe[8]["Y"], superpipe[8]["yp"]),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"]),
    ]
    plants = {
        "log_plus_invyp": lambda Y, yp: 1.15 - 1.35 * np.log(Y) - 450.0 / yp,
        "log_plus_invyp2": lambda Y, yp: 1.15 - 1.35 * np.log(Y) - 1.8e5 / (yp**2),
        "BD025_plus_invyp": lambda Y, yp: 10.3 - 9.6 * Y**0.25 - 400.0 / yp,
        "BD025_plus_invyp2": lambda Y, yp: 10.3 - 9.6 * Y**0.25 - 1.6e5 / (yp**2),
    }
    for pname, fn in plants.items():
        for gname, Y, yp in grids:
            m = (yp >= 400.0) & (Y <= 0.30)
            Ym, ypm = Y[m], yp[m]
            Mm = fn(Ym, ypm)
            r1 = profile_gamma_power_inner(Ym, ypm, Mm, inner_pow=1.0)
            r2 = profile_gamma_power_inner(Ym, ypm, Mm, inner_pow=2.0)
            pt_rows.append(dict(
                planted=pname, grid=gname,
                g_fit_invyp=round(r1["g_hat"], 3), rmse_invyp=round(r1["rmse_best"], 5),
                g_fit_invyp2=round(r2["g_hat"], 3), rmse_invyp2=round(r2["rmse_best"], 5),
            ))
    df_ptm = pd.DataFrame(pt_rows)
    df_ptm.to_csv(f"{OUT}/planted_inner_misspec.csv", index=False)
    print(df_ptm.to_string(index=False))

    # 5. DNS grid-weighting sensitivity (native OLS vs d(ln Y)-quadrature WLS vs 25 log-spaced pts)
    print("\n=== 5. DNS GRID-WEIGHTING SENSITIVITY (native vs d(ln Y) quadrature vs 25 log-spaced pts) ===")
    gw_rows = []
    for label, Y, yp, M in [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"]),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values),
    ]:
        for yp_lo in [400, 1000]:
            m = (yp >= yp_lo) & (Y <= 0.30)
            Ym, ypm, Mm = Y[m], yp[m], M[m]
            w_ln = dlnY_weights(Ym)
            Y_eq = np.geomspace(Ym.min(), Ym.max(), 25)
            yp_eq = Y_eq * (ypm[0] / Ym[0])
            M_eq = np.interp(np.log(Y_eq), np.log(Ym), Mm)
            for sp_name, ipow in [("none", None), ("-D/yp", 1.0), ("-D/yp^2", 2.0)]:
                rn = fit_gamma_weighted(Ym, ypm, Mm, ipow, weights=None)
                rw = fit_gamma_weighted(Ym, ypm, Mm, ipow, weights=w_ln)
                re_ = fit_gamma_weighted(Y_eq, yp_eq, M_eq, ipow, weights=None)
                gw_rows.append(dict(
                    dataset=label, yp_min=yp_lo, n=int(len(Ym)),
                    wt_ratio_max_min=round(float(w_ln.max() / w_ln.min()), 2),
                    spec=sp_name,
                    g_native=round(rn["g_hat"], 3), rmse_native=round(rn["wrmse"], 5),
                    g_dlnY=round(rw["g_hat"], 3), wrmse_dlnY=round(rw["wrmse"], 5),
                    g_25log=round(re_["g_hat"], 3),
                ))
    df_gw = pd.DataFrame(gw_rows)
    df_gw.to_csv(f"{OUT}/sensitivity_grid_weighting.csv", index=False)
    print(df_gw.to_string(index=False))

    # 6. 2D (y+_min, Y_max) cutoff grid across key pipe, channel, TBL datasets
    print("\n=== 6. 2D (y+_min, Y_max) CUTOFF SENSITIVITY ===")
    c2_rows = []
    for label, Y, yp, M in [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"]),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"]),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"]),
    ]:
        for yp_lo in [400, 600, 1000]:
            for Y_hi in [0.15, 0.20, 0.25, 0.30, 0.40, 0.50]:
                m = (yp >= yp_lo) & (Y <= Y_hi) & np.isfinite(M)
                if np.sum(m) < 7:
                    continue
                Ym, ypm, Mm = Y[m], yp[m], M[m]
                c2_rows.append(dict(
                    dataset=label, yp_min=yp_lo, Y_max=Y_hi, n=int(len(Ym)),
                    dec=round(math.log10(Ym.max() / Ym.min()), 2),
                    g_none=round(fit_gamma_weighted(Ym, ypm, Mm, None)["g_hat"], 3),
                    g_invyp=round(fit_gamma_weighted(Ym, ypm, Mm, 1.0)["g_hat"], 3),
                    g_invyp2=round(fit_gamma_weighted(Ym, ypm, Mm, 2.0)["g_hat"], 3),
                ))
    df_c2 = pd.DataFrame(c2_rows)
    df_c2.to_csv(f"{OUT}/sensitivity_2d_cutoff.csv", index=False)
    print(df_c2[df_c2["Y_max"].isin([0.15, 0.20, 0.30, 0.40])].to_string(index=False))

    # 7. Exact per-mantissa ULP rounding audit & MC-weighted q=3 inner-term sensitivity (Hoyas 10k)
    print("\n=== 7. HOYAS 10k q=3 EXACT-ULP ROUNDING & MC-WEIGHTED INNER-TERM SENSITIVITY ===")
    H = hoyas["H"]
    m_cols = H[:, 2:8]
    exps = np.where(m_cols > 0, np.floor(np.log10(np.maximum(m_cols, 1e-300))), -300.0)
    half_ulp = 0.5 * (10.0 ** (exps - 8.0))  # exact half-ULP for %.8e (9 sig figs)
    rng = np.random.default_rng(20261225)
    c6_exact = np.empty((400, len(H)))
    for s in range(400):
        pert = m_cols + rng.uniform(-1.0, 1.0, size=m_cols.shape) * half_ulp
        m1, m2, m3, m4, m5, m6 = [pert[:, j] for j in range(6)]
        c6_exact[s] = m6 - 6*m5*m1 + 15*m4*m1**2 - 20*m3*m1**3 + 15*m2*m1**4 - 5*m1**6
    sig_M3_exact = np.std(np.cbrt(np.maximum(c6_exact, 1e-30)), axis=0)
    m3 = (df_h["yp"] >= 400.0) & (df_h["Y"] <= 0.30) & (df_h["rel_sig_M3_pct"] < 2.0)
    w_mc3 = 1.0 / (sig_M3_exact[m3] ** 2)
    q3_rows = []
    for sp_name, ipow in [("none", None), ("-D/yp^0.5", 0.5), ("-D/yp", 1.0), ("-D/yp^1.5", 1.5), ("-D/yp^2", 2.0)]:
        rq = fit_gamma_weighted(df_h["Y"].values[m3], df_h["yp"].values[m3], df_h["M3"].values[m3], ipow, weights=w_mc3)
        q3_rows.append(dict(
            spec=sp_name, n=int(m3.sum()),
            g_hat=round(rq["g_hat"], 3),
            wrmse_best=round(rq["wrmse"], 5),
            wrmse_log=round(rq["wrmse_0"], 5),
            wrmse_BD=round(rq["wrmse_25"], 5),
        ))
    df_q3 = pd.DataFrame(q3_rows)
    df_q3.to_csv(f"{OUT}/hoyas10k_q3_exact_ulp_sensitivity.csv", index=False)
    print(df_q3.to_string(index=False))

    # 8. Physical D >= 0 constraint check across y+_min cutoffs
    print("\n=== 8. PHYSICAL D >= 0 CONSTRAINT vs UNCONSTRAINED D (Y <= 0.30) ===")
    dc_rows = []
    for label, Y, yp, M in [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"]),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values),
        ("Superpipe_C8_68k", superpipe[7]["Y"], superpipe[7]["yp"], superpipe[7]["uu"]),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"]),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"]),
    ]:
        for yp_lo in [400, 800, 1000, 1200]:
            m = (yp >= yp_lo) & (Y <= 0.30) & np.isfinite(M)
            if m.sum() < 7:
                continue
            Ym, ypm, Mm = Y[m], yp[m], M[m]
            for ip in [1.0, 2.0]:
                ru = fit_gamma_D_constrained(Ym, ypm, Mm, inner_pow=ip, D_nonneg=False)
                rc = fit_gamma_D_constrained(Ym, ypm, Mm, inner_pow=ip, D_nonneg=True)
                dc_rows.append(dict(
                    dataset=label, yp_min=yp_lo, inner_pow=ip, n=int(m.sum()),
                    g_unconst=round(ru["g_hat"], 3), ci_u_lo=round(ru["ci_lo"], 2), ci_u_hi=round(ru["ci_hi"], 2),
                    D_unconst=round(ru["D"], 1),
                    g_Dge0=round(rc["g_hat"], 3), ci_c_lo=round(rc["ci_lo"], 2), ci_c_hi=round(rc["ci_hi"], 2),
                    D_Dge0=round(rc["D"], 1), D_active=bool(ru["D"] < 0.0),
                ))
    df_dc = pd.DataFrame(dc_rows)
    df_dc.to_csv(f"{OUT}/sensitivity_D_constrained.csv", index=False)
    print(df_dc[df_dc["yp_min"].isin([400, 1000])].to_string(index=False))

    # 9. Within-profile split-window out-of-interval extrapolation
    print("\n=== 9. WITHIN-PROFILE SPLIT-WINDOW EXTRAPOLATION (y+ >= 400, Y <= 0.30) ===")
    cv_rows = []
    for label, Y, yp, M, Y_split in [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"], 0.12),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values, 0.12),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"], 0.05),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"], 0.08),
    ]:
        m_all = (yp >= 400.0) & (Y <= 0.30) & np.isfinite(M)
        m_in = m_all & (Y <= Y_split)
        m_out = m_all & (Y > Y_split)
        for direction, tr, te in [("inner_to_outer", m_in, m_out), ("outer_to_inner", m_out, m_in)]:
            row = dict(dataset=label, Y_split=Y_split, direction=direction, n_tr=int(tr.sum()), n_te=int(te.sum()))
            for mname, g, ip in [
                ("log_2p", 0.0, None), ("P018_2p", 0.18, None), ("BD_2p", 0.25, None),
                ("log_invyp", 0.0, 1.0), ("P018_invyp", 0.18, 1.0), ("BD_invyp", 0.25, 1.0),
                ("log_invyp2", 0.0, 2.0), ("BD_invyp2", 0.25, 2.0),
            ]:
                Ytr, yptr, Mtr = Y[tr], yp[tr], M[tr]
                Yte, ypte, Mte = Y[te], yp[te], M[te]
                phi_tr = np.log(Ytr) if g == 0.0 else (Ytr**g - 1.0) / g
                phi_te = np.log(Yte) if g == 0.0 else (Yte**g - 1.0) / g
                Xtr = np.column_stack([np.ones(len(Ytr)), -phi_tr] + ([-(yptr**(-ip))] if ip else []))
                Xte = np.column_stack([np.ones(len(Yte)), -phi_te] + ([-(ypte**(-ip))] if ip else []))
                b, *_ = np.linalg.lstsq(Xtr, Mtr, rcond=None)
                row[mname] = round(float(np.sqrt(np.mean((Mte - Xte @ b) ** 2))), 5)
            cv_rows.append(row)
    df_cv = pd.DataFrame(cv_rows)
    df_cv.to_csv(f"{OUT}/sensitivity_split_window_cv.csv", index=False)
    print(df_cv.to_string(index=False))

    # 10. Nonparametric pair bootstrap (400 resamples) on experimental profiles (y+ >= 400, Y <= 0.30)
    print("\n=== 10. PAIR BOOTSTRAP (400 resamples) ON EXPERIMENTAL PROFILES ===")
    rng_b = np.random.default_rng(12345)
    boot_rows = []
    gg_b = np.linspace(-0.8, 1.0, 91)
    for label, Y, yp, M in [
        ("Superpipe_C8_68k", superpipe[7]["Y"], superpipe[7]["yp"], superpipe[7]["uu"]),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"]),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"]),
    ]:
        m = (yp >= 400.0) & (Y <= 0.30) & np.isfinite(M)
        Ym, ypm, Mm = Y[m], yp[m], M[m]
        n = len(Ym)
        for spc, ip in [("none", None), ("-D/yp", 1.0), ("-D/yp^2", 2.0)]:
            g_boots = []
            for _ in range(400):
                idx = rng_b.integers(0, n, size=n)
                if len(np.unique(idx)) < 5:
                    continue
                Yb, ypb, Mb = Ym[idx], ypm[idx], Mm[idx]
                lyb = np.log(Yb)
                rss_b = []
                for g in gg_b:
                    phi = lyb if abs(g) < 1e-7 else (Yb**g - 1.0) / g
                    X = np.column_stack([np.ones(n), -phi] + ([-(ypb**(-ip))] if ip else []))
                    bb, *_ = np.linalg.lstsq(X, Mb, rcond=None)
                    rss_b.append(float(np.sum((Mb - X @ bb) ** 2)))
                g_boots.append(gg_b[int(np.argmin(rss_b))])
            lo, med, hi = np.percentile(g_boots, [2.5, 50.0, 97.5])
            boot_rows.append(dict(dataset=label, spec=spc, n=n, boot_med=round(float(med), 3),
                                  boot_ci_lo=round(float(lo), 3), boot_ci_hi=round(float(hi), 3)))
    df_boot = pd.DataFrame(boot_rows)
    df_boot.to_csv(f"{OUT}/bootstrap_exp_ci.csv", index=False)
    print(df_boot.to_string(index=False))

    # 11. Alternative literature inner-crossover forms & continuous (p, gamma) ridge width (y+ >= 400, Y <= 0.30)
    print("\n=== 11. ALTERNATIVE INNER-CROSSOVER FORMS & CONTINUOUS (p, gamma) RIDGE ===")
    alt_forms = [
        ("pow_0.25", lambda x: x ** (-0.25)),
        ("log_invyp", lambda x: np.log(x) / x),
        ("pow_1.0", lambda x: x ** (-1.0)),
        ("pow_2.0", lambda x: x ** (-2.0)),
        ("pade_200", lambda x: 1.0 / (1.0 + (x / 200.0) ** 2)),
        ("exp_300", lambda x: np.exp(-x / 300.0)),
        ("exp_200", lambda x: np.exp(-x / 200.0)),
        ("exp_150", lambda x: np.exp(-x / 150.0)),
    ]
    alt_rows = []
    for label, Y, yp, M in [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"]),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"]),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"]),
    ]:
        m = (yp >= 400.0) & (Y <= 0.30) & np.isfinite(M)
        Ym, ypm, Mm = Y[m], yp[m], M[m]
        for fname, bfn in alt_forms:
            ra = profile_gamma_general_basis(Ym, ypm, Mm, basis_fn=bfn)
            alt_rows.append(dict(
                dataset=label, form=fname, n=int(m.sum()),
                g_hat=round(ra["g_hat"], 3), ci_lo=round(ra["ci_lo"], 3), ci_hi=round(ra["ci_hi"], 3),
                rmse_best=round(ra["rmse_best"], 5), rmse_0=round(ra["rmse_0"], 5),
                rmse_025=round(ra["rmse_025"], 5), D=round(ra["D"], 2),
            ))
    df_alt = pd.DataFrame(alt_rows)
    df_alt.to_csv(f"{OUT}/sensitivity_alt_inner_forms.csv", index=False)
    print(df_alt[df_alt["form"].isin(["log_invyp", "pade_200", "exp_200", "exp_150"])].to_string(index=False))

    # Continuous 2D (p, gamma) ridge sweep across p in [0.25, 4.0] (y+ >= 400, Y <= 0.30)
    p_grid = np.linspace(0.25, 4.0, 76)
    g_coarse = np.linspace(-0.8, 1.2, 201)
    ridge_rows = []
    for label, Y, yp, M in [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"]),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"]),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"]),
    ]:
        m = (yp >= 400.0) & (Y <= 0.30) & np.isfinite(M)
        Ym, ypm, Mm = Y[m], yp[m], M[m]
        gs, rmses = [], []
        for p in p_grid:
            rw = fit_gamma_weighted(Ym, ypm, Mm, inner_pow=float(p), weights=None, g_grid=g_coarse)
            gs.append(rw["g_hat"]); rmses.append(rw["wrmse"])
        gs, rmses = np.array(gs), np.array(rmses)
        imin = int(np.argmin(rmses))
        rmin = float(rmses[imin])
        ok15 = gs[rmses <= 1.5 * rmin]
        ok20 = gs[rmses <= 2.0 * rmin]
        ridge_rows.append(dict(
            dataset=label, p_best=round(float(p_grid[imin]), 2), g_best=round(float(gs[imin]), 3),
            rmse_min=round(rmin, 5),
            g_1p5x_lo=round(float(ok15.min()), 3), g_1p5x_hi=round(float(ok15.max()), 3),
            g_2p0x_lo=round(float(ok20.min()), 3), g_2p0x_hi=round(float(ok20.max()), 3),
        ))
    df_ridge = pd.DataFrame(ridge_rows)
    df_ridge.to_csv(f"{OUT}/sensitivity_2d_pgamma_ridge.csv", index=False)
    print("\n  Continuous 2D (p, gamma) ridge summary (p in [0.25, 4.0]):")
    print(df_ridge.to_string(index=False))

    # 12. Hoyas P10k.txt vs H_U1_Moments.txt consistency check on gamma_hat
    print("\n=== 12. HOYAS P10k.txt vs H_U1_Moments.txt SENSITIVITY CHECK ===")
    P = hoyas["P"]
    YP, ypP, uuP = P[:, 0], P[:, 1], P[:, 3] ** 2
    hp_rows = []
    for yp_lo in [400, 1000]:
        mH = (df_h["yp"].values >= yp_lo) & (df_h["Y"].values <= 0.30)
        mP = (ypP >= yp_lo) & (YP <= 0.30)
        for sp_name, ipow in [("none", None), ("-D/yp", 1.0), ("-D/yp^2", 2.0)]:
            rH = profile_gamma_power_inner(df_h["Y"].values[mH], df_h["yp"].values[mH], df_h["M1"].values[mH], inner_pow=ipow)
            rP = profile_gamma_power_inner(YP[mP], ypP[mP], uuP[mP], inner_pow=ipow)
            hp_rows.append(dict(
                yp_min=yp_lo, spec=sp_name,
                g_H_U1=round(rH["g_hat"], 3), ci_H=f"[{rH['ci_lo']:.2f},{rH['ci_hi']:.2f}]",
                g_P10k=round(rP["g_hat"], 3), ci_P=f"[{rP['ci_lo']:.2f},{rP['ci_hi']:.2f}]",
                diff=round(rH["g_hat"] - rP["g_hat"], 4),
            ))
    df_hp = pd.DataFrame(hp_rows)
    df_hp.to_csv(f"{OUT}/sensitivity_hoyas_p10k_check.csv", index=False)
    print(df_hp.to_string(index=False))

    # 13. Torroja TBL Re_theta = 4000, 5000, 6500 q=1..5 kurtosis & eta_gg + CS25 empirical (alpha_q, beta_q) check
    print("\n=== 13. TORROJA TBL Re_theta=4000..6500 KURTOSIS & CS25 EMPIRICAL (alpha_q, beta_q) AUDIT ===")
    def gg_ratio(q, eta):
        return (gamma_fn((2 * q + 1) / eta) / gamma_fn(1 / eta)) ** (1 / q) / (gamma_fn(3 / eta) / gamma_fn(1 / eta))

    lq_rows = []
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
        for Yt in [0.10, 0.20]:
            i = int(np.argmin(np.abs(dp["Y"] - Yt)))
            Mq = np.array([(np.sum(u[i] ** (2 * q) * pdf[i] * w[i]) / norm[i]) ** (1.0 / q) for q in range(1, 6)])
            rat = Mq / Mq[0]
            sol = least_squares(lambda e: [gg_ratio(q, e[0]) - rat[q - 1] for q in [2, 3, 4, 5]], [2.4], bounds=([1.0], [8.0]))
            eta = float(sol.x[0])
            pred = Mq[0] * np.array([gg_ratio(q, eta) for q in range(1, 6)])
            lq_rows.append(dict(
                source=f"TorrojaTBL_{rt}", retau=round(float(np.mean(dp["retau"])), 1), Y=round(float(dp["Y"][i]), 3),
                M2_M1=round(float(rat[1]), 4), M3_M1=round(float(rat[2]), 4),
                M4_M1=round(float(rat[3]), 4), M5_M1=round(float(rat[4]), 4),
                K=round(float(rat[1] ** 2), 3), eta_gg=round(eta, 3),
                rmse_gg=round(float(np.sqrt(np.mean((Mq - pred) ** 2))), 4),
            ))
    # CS25 Sec. 3 empirical (alpha_q, beta_q) fits evaluated at Y = 0.10 (TBL: (9.7,9.3), (15.2,14.1); Pipe: (10.2,9.8), (16.0,15.0))
    Y01 = 0.10 ** 0.25
    for sname, a1, b1, a2, b2 in [("CS25_emp_TBL", 9.7, 9.3, 15.2, 14.1), ("CS25_emp_Pipe", 10.2, 9.8, 16.0, 15.0)]:
        r21 = (a2 - b2 * Y01) / (a1 - b1 * Y01)
        lq_rows.append(dict(
            source=sname, retau=np.nan, Y=0.10,
            M2_M1=round(r21, 4), M3_M1=np.nan, M4_M1=np.nan, M5_M1=np.nan,
            K=round(r21 ** 2, 3), eta_gg=np.nan, rmse_gg=np.nan,
        ))
    df_lq = pd.DataFrame(lq_rows)
    df_lq.to_csv(f"{OUT}/audit_lqng_retheta_and_cs25.csv", index=False)
    print(df_lq.to_string(index=False))

    # 14. MC noise-propagation uncertainty on experimental local gamma_eff(Y) (Superpipe C9 & MelbTBL 20k)
    print("\n=== 14. EXPERIMENTAL LOCAL gamma_eff(Y) MC NOISE UNCERTAINTY ===")
    rng_g = np.random.default_rng(2026)
    gmc_rows = []
    for ds_name, d, sig_noise, Y_targets in [
        ("Superpipe_C9", superpipe[8], 0.0425, [0.05, 0.07, 0.10, 0.14, 0.20, 0.27]),
        ("MelbTBL_20k", melb_tbl[3], 0.0220, [0.07, 0.11, 0.16, 0.30, 0.36, 0.54]),
    ]:
        m = (d["yp"] >= 150.0) & (d["Y"] <= 0.85)
        Yd, Md = d["Y"][m], d["uu"][m]
        for h in [0.35, 0.50]:
            _, _, g0 = local_derivatives_logY(Yd, Md, win_frac=h)
            g_draws = np.empty((300, len(Yd)))
            for s in range(300):
                _, _, g_draws[s] = local_derivatives_logY(Yd, Md + rng_g.normal(0.0, sig_noise, len(Yd)), win_frac=h)
            sig_g = np.nanstd(g_draws, axis=0)
            for Yt in Y_targets:
                i = int(np.argmin(np.abs(Yd - Yt)))
                gmc_rows.append(dict(
                    dataset=ds_name, h=h, sigma_noise=sig_noise,
                    Y=round(float(Yd[i]), 3), yp=round(float(Yd[i] * d["retau"]), 1),
                    gamma_eff=round(float(g0[i]), 3), sig_mc_1s=round(float(sig_g[i]), 3),
                ))
    df_gmc = pd.DataFrame(gmc_rows)
    df_gmc.to_csv(f"{OUT}/gamma_eff_exp_mc_uncertainty.csv", index=False)
    print(df_gmc.to_string(index=False))

    # 15. Offset-free slope-space DNS sensitivity (-dM/d(ln Y) = b Y^g - d(inner)/d(ln Y))
    print("\n=== 15. OFFSET-FREE SLOPE-SPACE DNS SENSITIVITY ===")
    ss_rows = []
    for label, Y, yp, M in [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"]),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values),
    ]:
        for yp_lo in [400, 1000]:
            m = (yp >= yp_lo) & (Y <= 0.30) & np.isfinite(M)
            Ym, ypm, Mm = Y[m], yp[m], M[m]
            for itype in ["none", "p1", "p2", "exp200"]:
                rs = slope_space_fit(Ym, ypm, Mm, inner_type=None if itype == "none" else itype)
                ss_rows.append(dict(
                    dataset=label, yp_min=yp_lo, inner_type=itype, n=rs["n"],
                    g_hat=round(rs["g_hat"], 3), rmse_best=round(rs["rmse"], 5),
                    rmse_log=round(rs["rmse_0"], 5), rmse_BD=round(rs["rmse_25"], 5),
                ))
    df_ss = pd.DataFrame(ss_rows)
    df_ss.to_csv(f"{OUT}/sensitivity_slope_space.csv", index=False)
    print(df_ss.to_string(index=False))

    # 16. Feasible AR(1) Prais-Winsten GLS on experimental profiles (y+ >= 400, Y <= 0.30)
    print("\n=== 16. FEASIBLE AR(1) PRAIS-WINSTEN GLS ON EXPERIMENTAL PROFILES ===")
    gls_rows = []
    for label, d in [
        ("Superpipe_C7_68k", superpipe[6]),
        ("Superpipe_C8_68k", superpipe[7]),
        ("Superpipe_C9_98k", superpipe[8]),
        ("MelbTBL_20k", melb_tbl[3]),
    ]:
        m = (d["yp"] >= 400.0) & (d["Y"] <= 0.30) & np.isfinite(d["uu"])
        Ym, ypm, Mm = d["Y"][m], d["yp"][m], d["uu"][m]
        for sp_name, ip in [("none", None), ("-D/yp", 1.0), ("-D/yp^2", 2.0)]:
            rg = gls_ar1_profile_gamma(Ym, ypm, Mm, inner_pow=ip)
            gls_rows.append(dict(
                dataset=label, spec=sp_name, n=rg["n"], rho=round(rg["rho"], 3),
                g_gls=round(rg["g_hat"], 3), ci_lo=round(rg["ci_lo"], 2), ci_hi=round(rg["ci_hi"], 2),
            ))
    df_gls = pd.DataFrame(gls_rows)
    df_gls.to_csv(f"{OUT}/sensitivity_gls_ar1.csv", index=False)
    print(df_gls.to_string(index=False))

    # 17. Direct DNS budget audit of CS26 viscous diffusion vs production (|D_nu+ / P+|)
    print("\n=== 17. DIRECT DNS BUDGET AUDIT OF VISCOUS DIFFUSION vs PRODUCTION (|D_nu+ / P+|) ===")
    vd_rows = []
    _, arr12 = load_piro_pipe_tke("12000")
    Y12_b = arr12[:, 0] / piro_pipe["12000"]["retau"]
    for Yt in [0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
        i = int(np.argmin(np.abs(Y12_b - Yt)))
        vd_rows.append(dict(
            dataset="PiroPipe_12000_TKE", Y=round(float(Y12_b[i]), 3), yp=round(float(arr12[i, 0]), 1),
            P_plus=float(arr12[i, 1]), eps_plus=float(arr12[i, 2]), Dnu_plus=float(arr12[i, 3]),
            abs_Dnu_over_P=float(abs(arr12[i, 3]) / abs(arr12[i, 1])),
        ))
    Puu, Pvv, Pww = hoyas["Puu"], hoyas["Pvv"], hoyas["Pww"]
    Pk = 0.5 * (Puu[:, 3] + Pvv[:, 3] + Pww[:, 3])
    epsk = -0.5 * (Puu[:, 2] + Pvv[:, 2] + Pww[:, 2])
    Dnuk = 0.5 * (Puu[:, 7] + Pvv[:, 7] + Pww[:, 7])
    for Yt in [0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
        i = int(np.argmin(np.abs(Puu[:, 0] - Yt)))
        vd_rows.append(dict(
            dataset="Hoyas10k_TKE", Y=round(float(Puu[i, 0]), 3), yp=round(float(Puu[i, 1]), 1),
            P_plus=float(Pk[i]), eps_plus=float(epsk[i]), Dnu_plus=float(Dnuk[i]),
            abs_Dnu_over_P=float(abs(Dnuk[i]) / abs(Pk[i])),
        ))
        vd_rows.append(dict(
            dataset="Hoyas10k_uu", Y=round(float(Puu[i, 0]), 3), yp=round(float(Puu[i, 1]), 1),
            P_plus=float(Puu[i, 3]), eps_plus=float(-Puu[i, 2]), Dnu_plus=float(Puu[i, 7]),
            abs_Dnu_over_P=float(abs(Puu[i, 7]) / abs(Puu[i, 3])),
        ))
    df_vd = pd.DataFrame(vd_rows)
    df_vd.to_csv(f"{OUT}/audit_viscous_diffusion_dns.csv", index=False)
    for ds_v in ["PiroPipe_12000_TKE", "Hoyas10k_TKE", "Hoyas10k_uu"]:
        s = df_vd[df_vd["dataset"] == ds_v]["abs_Dnu_over_P"]
        print(f"  {ds_v:20s} (Y in [0.02,0.50]): |Dnu/P| in [{s.min():.2e}, {s.max():.2e}]")

    # 18. Fixed-Y Re_tau -> inf Richardson extrapolation (PiroPipe 6k -> 12k, Y in [0.05, 0.30])
    print("\n=== 18. FIXED-Y RICHARDSON EXTRAPOLATION (PiroPipe 6k -> 12k, Y in [0.05, 0.30]) ===")
    Y_ext = np.geomspace(0.05, 0.30, 60)
    M6 = np.interp(Y_ext, piro_pipe["6000"]["Y"], piro_pipe["6000"]["uu"])
    M12 = np.interp(Y_ext, piro_pipe["12000"]["Y"], piro_pipe["12000"]["uu"])
    r_Re = piro_pipe["12000"]["retau"] / piro_pipe["6000"]["retau"]
    ri_rows = []
    rw0 = fit_gamma_weighted(Y_ext, Y_ext * piro_pipe["12000"]["retau"], M12, inner_pow=None)
    ri_rows.append(dict(
        extrap="raw_PiroPipe_12000", p_richardson=np.nan,
        g_hat=round(rw0["g_hat"], 3), rmse_best=round(rw0["wrmse"], 5),
        rmse_log=round(rw0["wrmse_0"], 5), rmse_BD=round(rw0["wrmse_25"], 5),
        M_at_005=round(float(M12[0]), 3), M_at_030=round(float(M12[-1]), 3),
    ))
    for p_ex in [0.25, 0.5, 1.0, 1.5, 2.0]:
        rp = r_Re ** p_ex
        M_inf = (rp * M12 - M6) / (rp - 1.0)
        rw = fit_gamma_weighted(Y_ext, Y_ext * piro_pipe["12000"]["retau"], M_inf, inner_pow=None)
        ri_rows.append(dict(
            extrap=f"Richardson_p={p_ex:.2f}", p_richardson=p_ex,
            g_hat=round(rw["g_hat"], 3), rmse_best=round(rw["wrmse"], 5),
            rmse_log=round(rw["wrmse_0"], 5), rmse_BD=round(rw["wrmse_25"], 5),
            M_at_005=round(float(M_inf[0]), 3), M_at_030=round(float(M_inf[-1]), 3),
        ))
    df_rich = pd.DataFrame(ri_rows)
    df_rich.to_csv(f"{OUT}/fixed_Y_richardson_extrap.csv", index=False)
    print(df_rich.to_string(index=False))

    # 19. Exact SymPy continuum inner-term collinearity & VIF(z = p*W) theorem
    print("\n=== 19. EXACT SYMPY CONTINUUM INNER-TERM COLLINEARITY THEOREM (z = p * W) ===")
    u_s, z_s = sp.symbols("u z", positive=True)
    L0, L1, L2 = sp.Integer(1), u_s, u_s ** 2 - sp.Rational(1, 12)
    f_s = sp.exp(-z_s * (u_s + sp.Rational(1, 2)))
    ip_s = lambda a, b: sp.integrate(a * b, (u_s, -sp.Rational(1, 2), sp.Rational(1, 2)))
    c0_s = sp.simplify(ip_s(f_s, L0) / ip_s(L0, L0))
    c1_s = sp.simplify(ip_s(f_s, L1) / ip_s(L1, L1))
    c2_s = sp.simplify(ip_s(f_s, L2) / ip_s(L2, L2))
    f_perp_s = f_s - c0_s * L0 - c1_s * L1
    R2_s = sp.simplify((c2_s ** 2 * ip_s(L2, L2)) / ip_s(f_perp_s, f_perp_s))
    vif_s = sp.simplify(1 / (1 - R2_s))
    print("  Small-z Taylor expansion: VIF(z) =", sp.series(vif_s, z_s, 0, 4))
    R2_fn = sp.lambdify(z_s, R2_s, "numpy")
    vif_fn = sp.lambdify(z_s, vif_s, "numpy")

    vif_rows = []
    for case, p_val, W_val in [
        ("Hoyas10k_yp1000_p1", 1.0, math.log(0.30 / (1000.0 / 10049.3))),
        ("PiroPipe12k_yp1000_p1", 1.0, math.log(0.30 / (1000.0 / 12054.6))),
        ("Hoyas10k_yp400_p1", 1.0, math.log(0.30 / (400.0 / 10049.3))),
        ("PiroPipe12k_yp400_p1", 1.0, math.log(0.30 / (400.0 / 12054.6))),
        ("Hoyas10k_yp400_p2", 2.0, math.log(0.30 / (400.0 / 10049.3))),
        ("PiroPipe12k_yp400_p2", 2.0, math.log(0.30 / (400.0 / 12054.6))),
        ("SuperpipeC9_yp400_p1", 1.0, math.log(0.2674 / 0.0044)),
        ("SuperpipeC9_yp400_p2", 2.0, math.log(0.2674 / 0.0044)),
    ]:
        zv = p_val * W_val
        r2v = float(R2_fn(zv))
        sv = math.sqrt(float(vif_fn(zv)))
        vif_rows.append(dict(
            case=case, p=p_val, W=round(W_val, 3), z_pW=round(zv, 3),
            R2_collin=round(r2v, 4), sqrt_VIF=round(sv, 2),
        ))
    # Also compute updated 3-sigma Re_tau_min with unknown -D/(y+)^p (neff=20, sig/c1=0.02, y+>=400, Y<=0.30)
    for comp, dg in [("log_vs_BD025", 0.25), ("log_vs_P018", 0.18), ("P018_vs_BD025", 0.07)]:
        for p_val in [1.0, 2.0]:
            Wp = brentq(lambda W: 3.0 * math.sqrt(720.0 * float(vif_fn(p_val * W))) * 0.02 / (math.sqrt(20.0) * W ** 2) - dg, 0.5, 12.0)
            Rep = (400.0 / 0.30) * math.exp(Wp)
            vif_rows.append(dict(
                case=f"3sig_{comp}_p{int(p_val)}", p=p_val, W=round(Wp, 3), z_pW=round(p_val * Wp, 3),
                R2_collin=round(float(R2_fn(p_val * Wp)), 4),
                sqrt_VIF=round(math.sqrt(float(vif_fn(p_val * Wp))), 2),
                Retau_min_3sig=round(Rep, 0),
            ))
    df_vif = pd.DataFrame(vif_rows)
    df_vif.to_csv(f"{OUT}/inner_term_collinearity_vif.csv", index=False)
    print(df_vif.to_string(index=False))

    # 20. Generate Fig 4 visualizing inner-term sensitivity, y+_min cutoff sensitivity, and Re_tau trajectory
    make_fig4(df_inner, df_cut, df_traj)


def slope_space_fit(Y, yp, M, inner_type=None, g_grid=np.linspace(-0.8, 1.2, 1001)):
    """Offset-free slope-space fit: -dM/d(ln Y) = b Y^g - d(inner)/d(ln Y)."""
    ly = np.log(Y)
    S = -(np.diff(M) / np.diff(ly))
    Ym = np.sqrt(Y[:-1] * Y[1:])
    ypm = np.sqrt(yp[:-1] * yp[1:])
    if inner_type is None:
        u_in = None
    elif inner_type == "p1":
        u_in = -(ypm ** (-1.0))
    elif inner_type == "p2":
        u_in = -(ypm ** (-2.0))
    elif inner_type == "exp200":
        u_in = -(ypm / 200.0) * np.exp(-ypm / 200.0)
    else:
        raise ValueError(inner_type)

    def rss_of_g(g):
        cols = [Ym ** g] if u_in is None else [Ym ** g, u_in]
        X = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(X, S, rcond=None)
        return float(np.sum((S - X @ beta) ** 2))

    rss_grid = np.array([rss_of_g(g) for g in g_grid])
    i0 = int(np.argmin(rss_grid))
    opt = minimize_scalar(rss_of_g, bounds=(g_grid[max(0, i0 - 2)], g_grid[min(len(g_grid) - 1, i0 + 2)]), method="bounded")
    g_hat = float(opt.x)

    def rmse_at(g):
        cols = [Ym ** g] if u_in is None else [Ym ** g, u_in]
        X = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(X, S, rcond=None)
        return float(np.sqrt(np.mean((S - X @ beta) ** 2)))

    return dict(g_hat=g_hat, rmse=rmse_at(g_hat), rmse_0=rmse_at(0.0), rmse_25=rmse_at(0.25), n=int(len(Ym)))


def gls_ar1_profile_gamma(Y, yp, M, inner_pow=1.0, g_grid=np.linspace(-0.8, 1.2, 1001)):
    """Two-step feasible AR(1) Prais-Winsten GLS profile-likelihood fit."""
    n = len(Y)
    ly = np.log(Y)
    u_in = None if inner_pow is None else -(yp ** (-inner_pow))

    def ols_res(g):
        phi = ly if abs(g) < 1e-7 else (Y ** g - 1.0) / g
        X = np.column_stack([np.ones(n), -phi] + ([u_in] if u_in is not None else []))
        b, *_ = np.linalg.lstsq(X, M, rcond=None)
        return M - X @ b

    rss0 = np.array([np.sum(ols_res(g) ** 2) for g in g_grid])
    r0 = ols_res(g_grid[int(np.argmin(rss0))])
    rho = float(np.corrcoef(r0[:-1], r0[1:])[0, 1]) if n > 5 and np.std(r0) > 0 else 0.0
    rho = max(0.0, min(rho, 0.90))

    def whiten(v):
        out = np.empty_like(v)
        out[0] = math.sqrt(1.0 - rho ** 2) * v[0]
        out[1:] = v[1:] - rho * v[:-1]
        return out

    Mw = whiten(M)

    def gls_rss(g):
        phi = ly if abs(g) < 1e-7 else (Y ** g - 1.0) / g
        X = np.column_stack([np.ones(n), -phi] + ([u_in] if u_in is not None else []))
        Xw = np.column_stack([whiten(X[:, j]) for j in range(X.shape[1])])
        b, *_ = np.linalg.lstsq(Xw, Mw, rcond=None)
        return float(np.sum((Mw - Xw @ b) ** 2))

    grss = np.array([gls_rss(g) for g in g_grid])
    i0 = int(np.argmin(grss))
    opt = minimize_scalar(gls_rss, bounds=(g_grid[max(0, i0 - 2)], g_grid[min(len(g_grid) - 1, i0 + 2)]), method="bounded")
    g_hat = float(opt.x)
    rss_min = float(min(opt.fun, grss[i0]))
    k = 3 if u_in is None else 4
    thr = rss_min * (1.0 + 3.8414588 / max(n - k, 1))
    ok = g_grid[grss <= thr]
    ci = (float(ok[0]), float(ok[-1])) if len(ok) else (g_hat, g_hat)
    return dict(rho=rho, g_hat=g_hat, ci_lo=ci[0], ci_hi=ci[1], n=n)


def profile_gamma_general_basis(Y, yp, M, basis_fn=None, g_grid=np.linspace(-0.8, 1.2, 1001)):
    """Profile-likelihood fit of M = a - b*(Y^g-1)/g [- D*basis_fn(yp)]."""
    n = len(Y)
    ly = np.log(Y)
    u_in = None if basis_fn is None else basis_fn(yp)

    def rss_of_g(g):
        phi = ly if abs(g) < 1e-7 else (Y ** g - 1.0) / g
        cols = [np.ones(n), -phi] if u_in is None else [np.ones(n), -phi, -u_in]
        X = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(X, M, rcond=None)
        return float(np.sum((M - X @ beta) ** 2))

    rss_grid = np.array([rss_of_g(g) for g in g_grid])
    i0 = int(np.argmin(rss_grid))
    opt = minimize_scalar(rss_of_g, bounds=(g_grid[max(0, i0 - 2)], g_grid[min(len(g_grid) - 1, i0 + 2)]), method="bounded")
    g_hat = float(opt.x)
    rss_min = float(min(opt.fun, rss_grid[i0]))

    def eval_at(g):
        phi = ly if abs(g) < 1e-7 else (Y ** g - 1.0) / g
        cols = [np.ones(n), -phi] if u_in is None else [np.ones(n), -phi, -u_in]
        X = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(X, M, rcond=None)
        r = M - X @ beta
        return beta, r, float(np.sqrt(np.mean(r ** 2))), X.shape[1]

    beta, r, rmse_best, n_lin = eval_at(g_hat)
    k = n_lin + 1
    ac1 = float(np.corrcoef(r[:-1], r[1:])[0, 1]) if n > 5 and np.std(r) > 0 else 0.0
    ac1_pos = max(0.0, min(ac1, 0.95))
    neff = max(k + 2.0, n * (1.0 - ac1_pos) / (1.0 + ac1_pos))
    thr = rss_min * (1.0 + 3.8414588 / max(neff - k, 1.0))
    ok = g_grid[rss_grid <= thr]
    ci = (float(ok[0]), float(ok[-1])) if len(ok) else (g_hat, g_hat)
    _, _, rmse_0, _ = eval_at(0.0)
    _, _, rmse_025, _ = eval_at(0.25)
    return dict(
        g_hat=g_hat, ci_lo=ci[0], ci_hi=ci[1],
        rmse_best=rmse_best, rmse_0=rmse_0, rmse_025=rmse_025,
        D=float(beta[2]) if u_in is not None else 0.0,
    )


def fit_gamma_D_constrained(Y, yp, M, inner_pow=1.0, D_nonneg=True, g_grid=np.linspace(-0.8, 1.2, 1001)):
    """Fit M = a - b*(Y^g-1)/g - D/(y+)^p with optional physical constraint D >= 0."""
    n = len(Y)
    ly = np.log(Y)
    u_in = -(yp ** (-inner_pow))

    def solve_lin(g):
        phi = ly if abs(g) < 1e-7 else (Y**g - 1.0) / g
        X = np.column_stack([np.ones(n), -phi, u_in])
        beta, *_ = np.linalg.lstsq(X, M, rcond=None)
        if D_nonneg and beta[2] < 0.0:
            b2, *_ = np.linalg.lstsq(X[:, :2], M, rcond=None)
            beta = np.array([b2[0], b2[1], 0.0])
        r = M - X @ beta
        return beta, float(np.sum(r**2))

    rss_grid = np.array([solve_lin(g)[1] for g in g_grid])
    i0 = int(np.argmin(rss_grid))
    opt = minimize_scalar(lambda g: solve_lin(g)[1],
                          bounds=(g_grid[max(0, i0 - 2)], g_grid[min(len(g_grid) - 1, i0 + 2)]),
                          method="bounded")
    g_hat = float(opt.x)
    beta, rss_min = solve_lin(g_hat)
    phi = ly if abs(g_hat) < 1e-7 else (Y**g_hat - 1.0) / g_hat
    r = M - (beta[0] - beta[1] * phi + beta[2] * u_in)
    ac1 = float(np.corrcoef(r[:-1], r[1:])[0, 1]) if n > 5 and np.std(r) > 0 else 0.0
    ac1_pos = max(0.0, min(ac1, 0.95))
    k = 4 if beta[2] > 0 else 3
    neff = max(k + 2.0, n * (1.0 - ac1_pos) / (1.0 + ac1_pos))
    thr = rss_min * (1.0 + 3.8414588 / max(neff - k, 1.0))
    ok = g_grid[rss_grid <= thr]
    ci = (float(ok[0]), float(ok[-1])) if len(ok) else (g_hat, g_hat)
    return dict(g_hat=g_hat, ci_lo=ci[0], ci_hi=ci[1], D=float(beta[2]))


def make_fig4(df_inner, df_cut, df_traj):
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel (a): gamma_hat vs inner-term exponent p on y+ >= 400, Y <= 0.30
    ax = axes[0]
    p_map = [("-D/yp^0.5", 0.5), ("-D/yp", 1.0), ("-D/yp^1.5", 1.5), ("-D/yp^2", 2.0), ("none", 2.7)]
    specs_plot = [
        ("PiroPipe_12000", "Pipe DNS 12k", "C0", "o", -0.06),
        ("Hoyas10k_q1", "Chan DNS 10k (q=1)", "C1", "s", -0.02),
        ("Superpipe_C9_98k", "Superpipe C9 (98k)", "C0", "^", 0.02),
        ("MelbTBL_20k", "MelbTBL 20k", "C2", "D", 0.06),
    ]
    for ds, lab, col, mk, dx in specs_plot:
        s = df_inner[df_inner["dataset"] == ds]
        xs, ys, elo, ehi = [], [], [], []
        for sp_name, xval in p_map:
            row = s[s["spec"] == sp_name].iloc[0]
            xs.append(xval + dx)
            ys.append(row["g_hat"])
            elo.append(max(0.0, row["g_hat"] - row["ci_lo"]))
            ehi.append(max(0.0, row["ci_hi"] - row["g_hat"]))
        ls = "--" if "Superpipe" in ds else "-"
        ax.errorbar(xs, ys, yerr=[elo, ehi], color=col, marker=mk, ls=ls, lw=1.5, ms=4.5, capsize=2.5, label=lab)
    ax.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax.axhline(0.18, color="purple", ls="--", lw=0.9, alpha=0.8)
    ax.axhline(0.25, color="red", ls="--", lw=1.0, alpha=0.85, label=r"$\gamma=0.25$ (BD)")
    ax.set_xticks([0.5, 1.0, 1.5, 2.0, 2.7])
    ax.set_xticklabels([r"$p=0.5$", r"$p=1$", r"$p=1.5$", r"$p=2$", "none"])
    ax.set_ylim(-0.32, 0.52)
    ax.set_xlabel(r"Inner term $-D/(y^+)^p$ ($y^+\geq 400, Y\leq 0.30$)")
    ax.set_ylabel(r"Fitted $\hat{\gamma}$ (95% $n_{\mathrm{eff}}$ CI)")
    ax.set_title("(a) Inner-term sensitivity")
    ax.legend(fontsize=7.0, loc="upper left")
    ax.grid(alpha=0.3)

    # Panel (b): DNS gamma_hat vs y+_min cutoff at Y <= 0.30
    ax = axes[1]
    cut_specs = [
        ("PiroPipe_12000", "-D/yp", "Pipe 12k ($-D/y^+$)", "C0", "o", "-"),
        ("PiroPipe_12000", "-D/yp^2", "Pipe 12k ($-D/y^{+2}$)", "C0", "o", "--"),
        ("Hoyas10k_q1", "-D/yp", "Chan 10k ($-D/y^+$)", "C1", "s", "-"),
        ("Hoyas10k_q1", "-D/yp^2", "Chan 10k ($-D/y^{+2}$)", "C1", "s", "--"),
        ("Hoyas10k_q1", "none", "Chan 10k (none)", "C1", "x", ":"),
    ]
    for ds, sp_name, lab, col, mk, ls in cut_specs:
        s = df_cut[(df_cut["dataset"] == ds) & (df_cut["spec"] == sp_name) & (df_cut["yp_min"] <= 1500)].sort_values("yp_min")
        ax.plot(s["yp_min"], s["g_hat"], color=col, marker=mk, ls=ls, lw=1.5, ms=4, label=lab)
    ax.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax.axhline(0.25, color="red", ls="--", lw=1.0, alpha=0.85)
    ax.axvline(400, color="k", ls=":", lw=0.8, alpha=0.6)
    ax.axvline(1000, color="k", ls=":", lw=0.8, alpha=0.6)
    ax.set_ylim(-0.68, 0.62)
    ax.set_xlabel(r"Lower cutoff $y^+_{\min}$ ($Y \leq 0.30$)")
    ax.set_ylabel(r"Fitted $\hat{\gamma}$")
    ax.set_title(r"(b) DNS $y^+_{\min}$ cutoff sensitivity")
    ax.legend(fontsize=7.0, loc="lower left")
    ax.grid(alpha=0.3)

    # Panel (c): Re_tau trajectory across all 19 profiles (-D/y+ and -D/y+^2)
    ax = axes[2]
    s_pp = df_traj[df_traj["group"] == "pipe_DNS"].sort_values("retau")
    ax.plot(s_pp["retau"], s_pp["g_invyp"], color="C0", marker="o", ls="-", lw=1.5, ms=4.5, label=r"Pipe DNS ($-D/y^+$)")
    s_sp = df_traj[df_traj["group"] == "pipe_EXP"].sort_values("retau")
    ax.plot(s_sp["retau"], s_sp["g_invyp"], color="C0", marker="^", ls="--", lw=1.5, ms=4.5, label=r"Superpipe ($-D/y^+$)")
    ax.plot(s_sp["retau"], s_sp["g_invyp2"], color="C3", marker="v", ls=":", lw=1.4, ms=4, label=r"Superpipe ($-D/y^{+2}$)")
    s_ch_p = df_traj[df_traj["label"].isin(["PiroChan_2000", "PiroChan_4000", "Hoyas10k_q1"])].sort_values("retau")
    ax.plot(s_ch_p["retau"], s_ch_p["g_invyp"], color="C1", marker="s", ls="-", lw=1.5, ms=4.5, label=r"Chan DNS Piro+Hoyas ($-D/y^+$)")
    s_ch_t = df_traj[df_traj["label"].isin(["TorrojaChan_2000", "TorrojaChan_4200"])].sort_values("retau")
    ax.plot(s_ch_t["retau"], s_ch_t["g_invyp"], color="C1", marker="s", mfc="none", ls="--", lw=1.2, ms=5.0, label=r"Chan DNS Torroja ($-D/y^+$)")
    s_tbl = df_traj[df_traj["group"] == "tbl_EXP"].sort_values("retau")
    ax.plot(s_tbl["retau"], s_tbl["g_invyp"], color="C2", marker="D", ls="-", lw=1.5, ms=4.5, label=r"MelbTBL ($-D/y^+$)")
    ax.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax.axhline(0.25, color="red", ls="--", lw=1.0, alpha=0.85)
    ax.set_xscale("log")
    ax.set_ylim(-0.35, 1.15)
    ax.set_xlabel(r"$Re_\tau$")
    ax.set_ylabel(r"Fitted $\hat{\gamma}$ ($y^+ \geq 400, Y \leq 0.30$)")
    ax.set_title(r"(c) Non-monotonic $Re_\tau$ trajectory")
    ax.legend(fontsize=6.8, loc="upper right")
    ax.grid(alpha=0.3, which="both")

    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}/fig4_inner_and_cutoff_sensitivity.png", dpi=150)
    plt.close(fig)
    print(f"\nSaved {FIG_DIR}/fig4_inner_and_cutoff_sensitivity.png")


if __name__ == "__main__":
    main()
