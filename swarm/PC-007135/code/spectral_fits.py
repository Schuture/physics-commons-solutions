"""Objective spectral-break and power-law fitting for PC-007135 electron spectra.

Implements four complementary, reproducible diagnostics on final electron energy spectra dN/dE:
  1. Piecewise continuous broken power law (BPL) on [E_a, E_hi] (default [4, 45] Te0, hist >= 1.5),
     fitted by both unweighted log-OLS and Poisson-weighted least squares (WLS), with 500-draw
     Poisson bootstrap uncertainties on the break energy E_b and slopes (p1, p2), plus sensitivity
     scans over E_hi in {30, 35, 40, 45, 50} Te0 and E_a in {3, 4, 5, 6} Te0.
  2. Exponentially cut-off single power law (1PL+cut) vs broken power law with exponential cutoff
     (BPL+cut) over [4, 100] Te0 (hist >= 0.5), objectively testing whether a sharp spectral break
     exists or the spectrum rolls over gradually.
  3. Sliding lower-bound pure power-law scan over [E_lo, 45] Te0 for E_lo in {4..20} Te0,
     reporting p(E_lo), log-RMSE, and Poisson reduced chi^2.
  4. Cold-upstream-subtracted excess spectrum dN_exc/dE = dN/dE - alpha * dN_0/dE and nonthermal
     energy fractions f_E(>= E_thr) at multiple thresholds.
"""
import argparse
import json
import os
import numpy as np
import pandas as pd
from scipy.optimize import minimize


def bin_weight_for_run(run_name: str) -> float:
    # Simulation macroparticle weight w_loc = dx * dz / ppc (dx = dz = 0.5 d_e)
    if "Lx38" in run_name:
        return 0.25 / 16.0
    if "gate" in run_name:
        return 0.25 / 25.0
    return 0.25 / 20.0


def fit_bpl_grid(lx, ly, sig_ly, eb_grid):
    """Find global optimum piecewise continuous broken power law over eb_grid."""
    best_ols = (1e18, None)
    best_wls = (1e18, None)
    W = 1.0 / sig_ly
    for eb_try in eb_grid:
        lnEb = np.log(eb_try)
        if np.sum(lx < lnEb) < 3 or np.sum(lx >= lnEb) < 4:
            continue
        X = np.column_stack([
            np.ones_like(lx),
            -np.minimum(0.0, lx - lnEb),
            -np.maximum(0.0, lx - lnEb),
        ])
        co, _, _, _ = np.linalg.lstsq(X, ly, rcond=None)
        res_o = ly - X @ co
        rmse_o = float(np.sqrt(np.mean(res_o ** 2)))
        if rmse_o < best_ols[0]:
            best_ols = (rmse_o, {
                "Eb": float(eb_try), "lnA": float(co[0]),
                "p1": float(co[1]), "p2": float(co[2]),
                "log_rmse": rmse_o,
            })

        cw, _, _, _ = np.linalg.lstsq(X * W[:, None], ly * W, rcond=None)
        res_w = ly - X @ cw
        dof = max(1, len(lx) - 4)
        chi2r = float(np.sum((res_w / sig_ly) ** 2) / dof)
        if chi2r < best_wls[0]:
            best_wls = (chi2r, {
                "Eb": float(eb_try), "lnA": float(cw[0]),
                "p1": float(cw[1]), "p2": float(cw[2]),
                "chi2_red": chi2r,
                "log_rmse": float(np.sqrt(np.mean(res_w ** 2))),
            })
    return best_ols[1], best_wls[1]


def fit_bpl_bootstrap(eb_m, N_bin, dl, w_loc, eb_grid, n_boot=500, seed=12345):
    """Poisson bootstrap over macroparticle counts in each energy bin."""
    rng = np.random.default_rng(seed)
    lx = np.log(eb_m)
    ebs_ols, p1s_ols, p2s_ols = [], [], []
    ebs_wls, p1s_wls, p2s_wls = [], [], []
    for _ in range(n_boot):
        N_draw = np.maximum(1, rng.poisson(N_bin))
        y_draw = (N_draw * w_loc) / (eb_m * dl)
        ly_draw = np.log(y_draw)
        sig_draw = 1.0 / np.sqrt(N_draw)
        bo, bw = fit_bpl_grid(lx, ly_draw, sig_draw, eb_grid)
        if bo is not None:
            ebs_ols.append(bo["Eb"]); p1s_ols.append(bo["p1"]); p2s_ols.append(bo["p2"])
        if bw is not None:
            ebs_wls.append(bw["Eb"]); p1s_wls.append(bw["p1"]); p2s_wls.append(bw["p2"])
    return {
        "ols_Eb_std": float(np.std(ebs_ols, ddof=1)),
        "ols_Eb_q16": float(np.percentile(ebs_ols, 16)),
        "ols_Eb_q84": float(np.percentile(ebs_ols, 84)),
        "ols_p2_std": float(np.std(p2s_ols, ddof=1)),
        "wls_Eb_std": float(np.std(ebs_wls, ddof=1)),
        "wls_Eb_q16": float(np.percentile(ebs_wls, 16)),
        "wls_Eb_q84": float(np.percentile(ebs_wls, 84)),
        "wls_p2_std": float(np.std(p2s_wls, ddof=1)),
    }


def analyze_spectrum_file(csv_path: str, run_name: str, n_boot: int = 500):
    sp = pd.read_csv(csv_path)
    eb = np.array([float(c) for c in sp.columns[1:]])
    dl = float(np.log(eb[1] / eb[0]))
    h0 = sp.iloc[0, 1:].values.astype(float)
    hf = sp.iloc[-1, 1:].values.astype(float)
    t_end = float(sp.iloc[-1, 0])
    f0 = h0 / (eb * dl)
    ff = hf / (eb * dl)
    w_loc = bin_weight_for_run(run_name)

    # Cold upstream core fraction alpha in [0.1, 1.0] Te0
    m_cold = (eb >= 0.1) & (eb <= 1.0)
    alpha = float(np.sum(ff[m_cold] * f0[m_cold]) / np.sum(f0[m_cold] ** 2))
    f_exc = ff - alpha * f0

    # Nonthermal energy and number fractions above key thresholds
    E_tot = float(np.sum(hf * eb))
    N_tot = float(np.sum(hf))
    fracs = {}
    for thr in [5, 8, 10, 12, 14, 15, 16, 18, 20, 25]:
        fracs[f"fE_ge_{thr}"] = float(np.sum((hf * eb)[eb >= thr]) / E_tot)
        fracs[f"fN_ge_{thr}"] = float(np.sum(hf[eb >= thr]) / N_tot)

    # 1. Primary BPL on [4, 45] Te0 (hist >= 1.5)
    m_bpl = (eb >= 4.0) & (eb <= 45.0) & (hf >= 1.5)
    lx = np.log(eb[m_bpl])
    ly = np.log(ff[m_bpl])
    N_bin = hf[m_bpl] / w_loc
    sig_ly = 1.0 / np.sqrt(np.maximum(1.0, N_bin))
    eb_grid = np.linspace(6.0, 26.0, 201)
    bpl_ols, bpl_wls = fit_bpl_grid(lx, ly, sig_ly, eb_grid)
    boot = fit_bpl_bootstrap(eb[m_bpl], N_bin, dl, w_loc, np.linspace(6.0, 26.0, 101), n_boot=n_boot)

    # Compare with single power law on exact same [4, 45] Te0 domain
    X1 = np.column_stack([np.ones_like(lx), -lx])
    c1_o, _, _, _ = np.linalg.lstsq(X1, ly, rcond=None)
    rmse_1pl_ols = float(np.sqrt(np.mean((ly - X1 @ c1_o) ** 2)))
    W = 1.0 / sig_ly
    c1_w, _, _, _ = np.linalg.lstsq(X1 * W[:, None], ly * W, rcond=None)
    chi2r_1pl_wls = float(np.sum(((ly - X1 @ c1_w) / sig_ly) ** 2) / max(1, len(lx) - 2))

    # Sensitivity across E_hi in {30, 35, 40, 45, 50} and E_a in {3, 4, 5, 6}
    sens_ehi = {}
    for ehi in [30.0, 35.0, 40.0, 45.0, 50.0]:
        ms = (eb >= 4.0) & (eb <= ehi) & (hf >= 1.5)
        if ms.sum() < 8:
            continue
        bo, bw = fit_bpl_grid(np.log(eb[ms]), np.log(ff[ms]),
                              1.0 / np.sqrt(np.maximum(1.0, hf[ms] / w_loc)), eb_grid)
        sens_ehi[str(int(ehi))] = {
            "actual_Ehi": float(eb[ms][-1]),
            "ols_Eb": bo["Eb"], "ols_p1": bo["p1"], "ols_p2": bo["p2"], "ols_rmse": bo["log_rmse"],
            "wls_Eb": bw["Eb"], "wls_p1": bw["p1"], "wls_p2": bw["p2"], "wls_chi2r": bw["chi2_red"],
        }

    sens_ea = {}
    for ea in [3.0, 4.0, 5.0, 6.0]:
        ms = (eb >= ea) & (eb <= 45.0) & (hf >= 1.5)
        if ms.sum() < 8:
            continue
        grid_a = np.linspace(max(ea + 2.0, 6.0), 26.0, 201)
        bo, bw = fit_bpl_grid(np.log(eb[ms]), np.log(ff[ms]),
                              1.0 / np.sqrt(np.maximum(1.0, hf[ms] / w_loc)), grid_a)
        sens_ea[str(int(ea))] = {
            "ols_Eb": bo["Eb"], "ols_p1": bo["p1"], "ols_p2": bo["p2"],
            "wls_Eb": bw["Eb"], "wls_p1": bw["p1"], "wls_p2": bw["p2"],
        }

    # 2. 1PL+cut vs BPL+cut over [4, 100] Te0 (hist >= 0.5)
    mc = (eb >= 4.0) & (eb <= 100.0) & (hf >= 0.5)
    lxc, lyc, Ec_arr = np.log(eb[mc]), np.log(ff[mc]), eb[mc]
    sigc = 1.0 / np.sqrt(np.maximum(1.0, hf[mc] / w_loc))
    Wc = 1.0 / sigc
    X1c = np.column_stack([np.ones_like(lxc), -lxc, -Ec_arr])
    c1c, _, _, _ = np.linalg.lstsq(X1c * Wc[:, None], lyc * Wc, rcond=None)
    chi2_1plc = float(np.sum(((lyc - X1c @ c1c) / sigc) ** 2) / max(1, len(lxc) - 3))
    rmse_1plc = float(np.sqrt(np.mean((lyc - X1c @ c1c) ** 2)))
    one_pl_cut = {
        "E_hi": float(Ec_arr[-1]),
        "p": float(c1c[1]),
        "Ec": float(1.0 / c1c[2]) if c1c[2] > 1e-9 else None,
        "chi2_red": chi2_1plc,
        "log_rmse": rmse_1plc,
    }
    best_bplc = (1e18, None)
    for eb_try in eb_grid:
        lnEb = np.log(eb_try)
        if np.sum(lxc < lnEb) < 3 or np.sum(lxc >= lnEb) < 5:
            continue
        Xb = np.column_stack([
            np.ones_like(lxc),
            -np.minimum(0.0, lxc - lnEb),
            -np.maximum(0.0, lxc - lnEb),
            -Ec_arr,
        ])
        cb, _, _, _ = np.linalg.lstsq(Xb * Wc[:, None], lyc * Wc, rcond=None)
        if cb[3] < 0:
            continue
        chi2b = float(np.sum(((lyc - Xb @ cb) / sigc) ** 2) / max(1, len(lxc) - 5))
        if chi2b < best_bplc[0]:
            best_bplc = (chi2b, {
                "Eb": float(eb_try), "p1": float(cb[1]), "p2": float(cb[2]),
                "Ec": float(1.0 / cb[3]) if cb[3] > 1e-9 else None,
                "chi2_red": chi2b,
                "log_rmse": float(np.sqrt(np.mean((lyc - Xb @ cb) ** 2))),
            })

    # 3. Sliding E_lo pure power-law scan over [E_lo, 45] Te0 (hist >= 1.0)
    sliding = []
    for elo in [4, 6, 8, 10, 12, 14, 16, 18, 20]:
        ms = (eb >= elo) & (eb <= 45.0) & (hf >= 1.0)
        if ms.sum() < 4:
            continue
        lxs, lys = np.log(eb[ms]), np.log(ff[ms])
        sigs = 1.0 / np.sqrt(np.maximum(1.0, hf[ms] / w_loc))
        Ws = 1.0 / sigs
        Xs = np.column_stack([np.ones_like(lxs), -lxs])
        co, _, _, _ = np.linalg.lstsq(Xs, lys, rcond=None)
        cw, _, _, _ = np.linalg.lstsq(Xs * Ws[:, None], lys * Ws, rcond=None)
        sliding.append({
            "E_lo": int(elo), "n_bins": int(ms.sum()), "E_hi": float(eb[ms][-1]),
            "p_ols": float(co[1]), "rmse_ols": float(np.sqrt(np.mean((lys - Xs @ co) ** 2))),
            "p_wls": float(cw[1]), "chi2_red": float(np.sum(((lys - Xs @ cw) / sigs) ** 2) / max(1, len(lxs) - 2)),
        })

    # Fixed reference windows
    ref_windows = {}
    for lo, hi in [(3, 12), (4, 12), (10, 40), (12, 40), (14, 40), (16, 40), (16, 50)]:
        ms = (eb >= lo) & (eb <= hi) & (hf > 0)
        if ms.sum() >= 3:
            lxs, lys = np.log(eb[ms]), np.log(ff[ms])
            sl, ic = np.polyfit(lxs, lys, 1)
            pred = sl * lxs + ic
            r2 = float(1.0 - np.sum((lys - pred) ** 2) / np.sum((lys - lys.mean()) ** 2))
            ref_windows[f"{lo}_{hi}"] = {
                "p": float(-sl), "R2": r2, "log_rmse": float(np.sqrt(np.mean((lys - pred) ** 2))),
            }

    # 5. Exact Poisson-likelihood model selection (1PL+cut vs BPL+cut), SBPL, and Clauset-KS test
    N_c = hf[mc] / w_loc
    def poisson_deviance_bic(N_obs, mu_pred, k):
        mu = np.maximum(1e-30, mu_pred)
        nz = N_obs > 0
        G2 = float(2.0 * np.sum(np.where(nz, N_obs * np.log(np.maximum(1e-30, N_obs) / mu), 0.0) - (N_obs - mu)))
        return G2, float(G2 + k * np.log(len(N_obs)))

    def nll_1plc_p(par):
        lnC, p_v, invEc = par
        if invEc < 0:
            return 1e12
        mu = np.exp(lnC + (1.0 - p_v) * lxc - invEc * Ec_arr)
        return float(np.sum(mu - N_c * np.log(np.maximum(1e-30, mu))))
    r1p = minimize(nll_1plc_p, [np.log(N_c[0]) + 1.5 * lxc[0], 1.8, 0.04],
                   method="Nelder-Mead", options={"maxiter": 4000})
    mu1p = np.exp(r1p.x[0] + (1.0 - r1p.x[1]) * lxc - r1p.x[2] * Ec_arr)
    G2_1plc, BIC_1plc = poisson_deviance_bic(N_c, mu1p, 3)

    best_bp = (1e18, None)
    for eb_try in np.linspace(7.0, 22.0, 31):
        lnEb = np.log(eb_try)
        u1 = np.minimum(0.0, lxc - lnEb)
        u2 = np.maximum(0.0, lxc - lnEb)
        def nll_bp(par):
            lnC, p1_v, p2_v, invEc = par
            if invEc < 0 or p1_v < 0 or p2_v < 0:
                return 1e12
            mu = np.exp(lnC + lxc - p1_v * u1 - p2_v * u2 - invEc * Ec_arr)
            return float(np.sum(mu - N_c * np.log(np.maximum(1e-30, mu))))
        rbp = minimize(nll_bp, [np.log(max(1.0, np.interp(eb_try, Ec_arr, N_c))) - lnEb, 1.8, 2.8, 0.02],
                       method="Nelder-Mead", options={"maxiter": 2500})
        mubp = np.exp(rbp.x[0] + lxc - rbp.x[1] * u1 - rbp.x[2] * u2 - rbp.x[3] * Ec_arr)
        G2_b, BIC_b = poisson_deviance_bic(N_c, mubp, 5)
        if G2_b < best_bp[0]:
            best_bp = (G2_b, {"Eb": float(eb_try), "G2": G2_b, "BIC": BIC_b,
                              "p1": float(rbp.x[1]), "p2": float(rbp.x[2]),
                              "Ec": float(1.0 / rbp.x[3]) if rbp.x[3] > 1e-9 else None})
    poisson_bic_cmp = {
        "one_pl_cut_G2": G2_1plc, "one_pl_cut_BIC": BIC_1plc,
        "bpl_cut_G2": best_bp[1]["G2"], "bpl_cut_BIC": best_bp[1]["BIC"],
        "bpl_cut_Eb": best_bp[1]["Eb"],
        "delta_BIC_1plc_minus_bplc": float(BIC_1plc - best_bp[1]["BIC"]),
    }

    # Smoothly broken power law (SBPL) on [4, 45] Te0
    Es_s, Ns_s = eb[m_bpl], N_bin
    def nll_sbpl(par):
        lnC, lnEb, p1_v, p2_v, lns = par
        s_v = np.exp(lns)
        if s_v < 0.5 or s_v > 30.0 or lnEb < np.log(6.0) or lnEb > np.log(26.0) or p2_v <= p1_v:
            return 1e12
        x = np.log(Es_s) - lnEb
        lp = -np.logaddexp(s_v * p1_v * x, s_v * p2_v * x) / s_v
        mu = np.exp(lnC + np.log(Es_s) + lp)
        return float(np.sum(mu - Ns_s * np.log(np.maximum(1e-30, mu))))
    rsb = minimize(nll_sbpl, [np.log(Ns_s[len(Ns_s) // 2]) - np.log(14.0), np.log(14.0), 1.7, 3.0, np.log(5.0)],
                   method="Nelder-Mead", options={"maxiter": 6000})
    sbpl_4_45 = {
        "Eb": float(np.exp(rsb.x[1])), "s": float(np.exp(rsb.x[4])),
        "p1": float(rsb.x[2]), "p2": float(rsb.x[3]),
    }

    # Clauset-Shalizi-Newman (2009) binned-CDF KS test on truncated power law [E_lo, 45] Te0
    edges_lo = eb * np.exp(-0.5 * dl)
    edges_hi = eb * np.exp(+0.5 * dl)
    ks_scan = []
    for elo_idx in range(len(eb)):
        if eb[elo_idx] < 5.5 or eb[elo_idx] > 22.0:
            continue
        mks = (np.arange(len(eb)) >= elo_idx) & (eb <= 45.0) & (hf >= 1.0)
        if mks.sum() < 6:
            continue
        N_m = hf[mks] / w_loc
        lo_m, hi_m = edges_lo[mks], edges_hi[mks]
        Ea_k, Eb_k = lo_m[0], hi_m[-1]
        def nll_ks(p_arr):
            pv = p_arr[0]
            q = 1.0 - pv
            probs = (np.log(hi_m / lo_m) / np.log(Eb_k / Ea_k)) if abs(q) < 1e-6 else (hi_m ** q - lo_m ** q) / (Eb_k ** q - Ea_k ** q)
            return float(-np.sum(N_m * np.log(np.maximum(1e-30, probs))))
        rks = minimize(nll_ks, [2.8], bounds=[(1.1, 6.0)])
        p_hat = float(rks.x[0])
        q = 1.0 - p_hat
        probs = (hi_m ** q - lo_m ** q) / (Eb_k ** q - Ea_k ** q)
        D_ks = float(np.max(np.abs(np.cumsum(N_m) / np.sum(N_m) - np.cumsum(probs))))
        D_crit = float(1.36 / np.sqrt(np.sum(N_m)))
        ks_scan.append({"E_lo": float(eb[elo_idx]), "p_mle": p_hat, "D_ks": D_ks, "D_crit_005": D_crit, "N_tot": int(np.sum(N_m))})
    ks_pass = next((x for x in ks_scan if x["D_ks"] <= x["D_crit_005"]), None)
    ks_min = min(ks_scan, key=lambda x: x["D_ks"]) if ks_scan else None

    # Local 5-bin slope profile across [2, 65] Te0
    loc_E, loc_p, loc_exc_frac = [], [], []
    for i in range(2, len(eb) - 2):
        if 1.8 <= eb[i] <= 70.0 and np.all(ff[i - 2:i + 3] > 0):
            sl = -np.polyfit(np.log(eb[i - 2:i + 3]), np.log(ff[i - 2:i + 3]), 1)[0]
            loc_E.append(float(eb[i]))
            loc_p.append(float(sl))
            loc_exc_frac.append(float(f_exc[i] / ff[i]))

    return {
        "run": run_name,
        "t_end": t_end,
        "alpha_cold_core": alpha,
        "nonthermal_fracs": fracs,
        "bpl_4_45": {
            "E_hi_actual": float(eb[m_bpl][-1]),
            "n_bins": int(m_bpl.sum()),
            "ols": bpl_ols,
            "wls": bpl_wls,
            "bootstrap": boot,
            "single_pl_rmse_ols": rmse_1pl_ols,
            "single_pl_chi2r_wls": chi2r_1pl_wls,
        },
        "sens_Ehi": sens_ehi,
        "sens_Ea": sens_ea,
        "one_pl_cut_4_100": one_pl_cut,
        "bpl_cut_4_100": best_bplc[1],
        "poisson_bic": poisson_bic_cmp,
        "sbpl_4_45": sbpl_4_45,
        "clauset_ks_45": {"first_pass_005": ks_pass, "min_D": ks_min},
        "sliding_pure_pl": sliding,
        "ref_windows": ref_windows,
        "local_slope_profile": {"E_Te": loc_E, "p_loc": loc_p, "exc_frac": loc_exc_frac},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="submission/data")
    ap.add_argument("--n-boot", type=int, default=500)
    args = ap.parse_args()

    runs = ["ff_bg00", "ff_bg02", "ff_bg05", "ff_bg10", "ff_bg20",
            "conv_bg02_ms0", "conv_bg02_Lx38", "conv_bg02_beta08"]
    out = {}
    rows = []
    for r in runs:
        path = os.path.join(args.data_dir, f"{r}_spectra.csv")
        if not os.path.exists(path):
            continue
        res = analyze_spectrum_file(path, r, n_boot=args.n_boot)
        out[r] = res
        bo = res["bpl_4_45"]["ols"]
        bw = res["bpl_4_45"]["wls"]
        bt = res["bpl_4_45"]["bootstrap"]
        ehi_ols = [v["ols_Eb"] for v in res["sens_Ehi"].values()]
        ehi_wls = [v["wls_Eb"] for v in res["sens_Ehi"].values()]
        bplc = res["bpl_cut_4_100"]
        one_c = res["one_pl_cut_4_100"]
        rows.append({
            "run": r,
            "alpha_cold": res["alpha_cold_core"],
            "p_3_12": res["ref_windows"]["3_12"]["p"],
            "p_12_40": res["ref_windows"]["12_40"]["p"],
            "p_16_40": res["ref_windows"]["16_40"]["p"],
            "bpl_ols_Eb": bo["Eb"], "bpl_ols_Eb_se": bt["ols_Eb_std"],
            "bpl_ols_p1": bo["p1"], "bpl_ols_p2": bo["p2"], "bpl_ols_rmse": bo["log_rmse"],
            "single_pl_rmse": res["bpl_4_45"]["single_pl_rmse_ols"],
            "bpl_wls_Eb": bw["Eb"], "bpl_wls_Eb_se": bt["wls_Eb_std"],
            "bpl_wls_p1": bw["p1"], "bpl_wls_p2": bw["p2"], "bpl_wls_chi2r": bw["chi2_red"],
            "single_pl_chi2r": res["bpl_4_45"]["single_pl_chi2r_wls"],
            "Eb_ols_Ehi30_50_min": min(ehi_ols), "Eb_ols_Ehi30_50_max": max(ehi_ols),
            "Eb_wls_Ehi30_50_min": min(ehi_wls), "Eb_wls_Ehi30_50_max": max(ehi_wls),
            "one_pl_cut_chi2r": one_c["chi2_red"], "one_pl_cut_Ec": one_c["Ec"],
            "bpl_cut_Eb": bplc["Eb"] if bplc else np.nan,
            "bpl_cut_chi2r": bplc["chi2_red"] if bplc else np.nan,
            "bpl_cut_Ec": bplc["Ec"] if bplc else np.nan,
            "poisson_dBIC_1plc_vs_bplc": res["poisson_bic"]["delta_BIC_1plc_minus_bplc"],
            "sbpl_Eb": res["sbpl_4_45"]["Eb"],
            "ks_pass005_Elo": res["clauset_ks_45"]["first_pass_005"]["E_lo"] if res["clauset_ks_45"]["first_pass_005"] else np.nan,
            "ks_pass005_p": res["clauset_ks_45"]["first_pass_005"]["p_mle"] if res["clauset_ks_45"]["first_pass_005"] else np.nan,
        })
        print(f"{r:16s} | p[3,12]={res['ref_windows']['3_12']['p']:.2f} p[16,40]={res['ref_windows']['16_40']['p']:.2f} | "
              f"BPL_OLS Eb={bo['Eb']:4.1f}±{bt['ols_Eb_std']:.1f} ({bo['p1']:.2f}->{bo['p2']:.2f}, rmse {bo['log_rmse']:.4f} vs 1PL {res['bpl_4_45']['single_pl_rmse_ols']:.4f}) | "
              f"WLS Eb={bw['Eb']:4.1f}±{bt['wls_Eb_std']:.1f} (Ehi30-50: O {min(ehi_ols):.1f}-{max(ehi_ols):.1f}, W {min(ehi_wls):.1f}-{max(ehi_wls):.1f}) | "
              f"1PL+cut chi2r={one_c['chi2_red']:5.2f} -> BPL+cut {bplc['chi2_red']:4.2f} (Eb={bplc['Eb']:.1f})")

    with open(os.path.join(args.data_dir, "spectral_fits.json"), "w") as f:
        json.dump(out, f, indent=2)
    pd.DataFrame(rows).to_csv(os.path.join(args.data_dir, "spectral_fits.csv"), index=False)
    print("Saved spectral_fits.json and spectral_fits.csv in", args.data_dir)


if __name__ == "__main__":
    main()
