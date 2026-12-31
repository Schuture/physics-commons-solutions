#!/usr/bin/env python3
"""Module 1: Quantitative Aging vs Delayed-Memoryless Analysis for PC-010778.

Tests whether Mukund et al. (2025) Table 1 / Fig. 2(b,c) aging survival curves
(Weibull k = 5.9-9.5 at Re = 600-630) can be explained by:
  (M2) delayed-memoryless decay S(t) = min(1, exp(-(t-t0)/tau_mem)),
  (M4) phenomenological Gompertz hazard h(t) = h0 * exp(alpha*t) (compared with Weibull),
  (PDE) full 1D Fokker-Planck advection-diffusion-decay PDE using Xu & Song (2022) +
        Wu & Song (2026) h(L, Re) and Mukund et al. (2025) Fig. 1 ensemble-averaged
        total-length rate g(Re) as an illustrative effective drift proxy,
  (MC-jump) piecewise-deterministic drift + Poisson tail-chipping Monte Carlo
            calibrated to Wu & Song (2026) Fig. 1(a) L(t) at Re=640,
versus intrinsic aging (e.g., LSC spin-down / slowing tip speed v(t)).

Also tests Wu & Song (2026) Fig. 3(a)/4(a) length-capped survival curves
for non-exponentiality (Weibull k != 1) via exact right-censored MLE.

Outputs:
  data/aging_results.json
  fig_aging_analysis.png
"""
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.special import log_ndtr
from scipy.stats import chi2, norm, t as t_dist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "data" / "extracted_data_clean.json").read_text())
OUT_JSON = HERE / "data" / "aging_results.json"


# ---------------------------------------------------------------------------
# 1. Calibrate h(L, Re) = 1 / tau(L, Re) from Xu & Song (2022) + Wu & Song (2026)
# ---------------------------------------------------------------------------
def fit_tau_L_Re():
    """Fit length- and Re-dependent lifetime models to length-capped DNS data."""
    xs_pts = DATA["xu_song_2022_fig4"]["points"]
    ws3b = DATA["wu_song_2026_fig3b"]["points"]
    ws4b = DATA["wu_song_2026_fig4b"]["points"]

    # Build two consistent datasets:
    # (A) Primary combined: Wu & Song 2026 Fig. 3(b) + Fig. 4(b) (Re=630,670) + Xu & Song 2022 Fig. 4 (non-duplicate)
    # Note discrepancy at (Re=655, L=54): WS26=3057 vs XS22=1972; (660, 54): 7690 vs 7213; (660, 69): 15750 vs 16317.
    def make_dataset(prefer_ws26=True):
        rows = []
        # Wu & Song 2026 Fig 4b (saturated points: use exact L from Fig 3b/text)
        ws_L_map = {630: 155.6, 640: 155.6, 655: 140.0, 660: 140.0, 670: 110.0}
        for p in ws4b:
            lo, hi = p["ci95_lo"], p["ci95_hi"]
            sig_ln = (math.log(hi) - math.log(lo)) / (2.0 * 1.959964)
            rows.append((p["Re_nom"], ws_L_map[p["Re_nom"]], p["tau"], sig_ln, "WS26_4b"))
        # Wu & Song 2026 Fig 3b (skip duplicates of Fig 4b)
        skip_3b = {(640, 155.57), (655, 140.0), (660, 140.0)}
        for p in ws3b:
            if (p["Re"], round(p["L"], 2)) in skip_3b:
                continue
            if not prefer_ws26 and (p["Re"], round(p["L"])) in {(655, 54), (660, 54), (660, 69)}:
                continue
            sig_ln = (math.log(p["ci95_hi"]) - math.log(p["ci95_lo"])) / (2.0 * 1.959964)
            rows.append((p["Re"], p["L"], p["tau"], sig_ln, "WS26_3b"))
        # Xu & Song 2022 Fig 4
        for p in xs_pts:
            if prefer_ws26 and (p["Re_nom"], p["L"]) in {(655, 54), (660, 54), (660, 69)}:
                continue
            sig_ln = (math.log(p["ci95_hi"]) - math.log(p["ci95_lo"])) / (2.0 * 1.959964)
            rows.append((p["Re_nom"], float(p["L"]), p["tau"], sig_ln, "XS22_4"))
        return rows

    results = {}
    for tag, pref in [("prefer_WS26", True), ("prefer_XS22", False)]:
        rows = make_dataset(pref)
        Re = np.array([r[0] for r in rows], dtype=float)
        L = np.array([r[1] for r in rows], dtype=float)
        y = np.log(np.array([r[2] for r in rows], dtype=float))
        sig = np.array([r[3] for r in rows], dtype=float)
        w = 1.0 / (sig ** 2)

        # Model S1: saturating exponential deficit: ln tau = a + b*(Re-655) - c * exp(-(L - 54)/Ls)
        def nll_s1(th):
            a, b, c, Ls = th
            if Ls <= 1.0 or Ls > 200.0 or c < 0:
                return 1e12
            pred = a + b * (Re - 655.0) - c * np.exp(-(L - 54.0) / Ls)
            return 0.5 * float(np.sum(w * (y - pred) ** 2))

        res_s1 = minimize(nll_s1, [9.6, 0.14, 1.8, 25.0], method="Nelder-Mead",
                          options={"maxiter": 20000, "xatol": 1e-9, "fatol": 1e-10})
        a, b, c, Ls = res_s1.x
        pred_s1 = a + b * (Re - 655.0) - c * np.exp(-(L - 54.0) / Ls)
        chi2_s1 = float(np.sum(w * (y - pred_s1) ** 2))
        dof_s1 = len(rows) - 4

        # Model S2: hinge-linear saturation: ln tau = a + b*(Re-655) - max(0, Lc - L)/Ls
        def nll_s2(th):
            a2, b2, Lc, Ls2 = th
            if Ls2 <= 1.0 or Ls2 > 100.0 or Lc < 50 or Lc > 180:
                return 1e12
            pred = a2 + b2 * (Re - 655.0) - np.maximum(0.0, Lc - L) / Ls2
            return 0.5 * float(np.sum(w * (y - pred) ** 2))

        res_s2 = minimize(nll_s2, [9.6, 0.14, 105.0, 20.0], method="Nelder-Mead",
                          options={"maxiter": 20000, "xatol": 1e-9, "fatol": 1e-10})
        a2, b2, Lc, Ls2 = res_s2.x
        pred_s2 = a2 + b2 * (Re - 655.0) - np.maximum(0.0, Lc - L) / Ls2
        chi2_s2 = float(np.sum(w * (y - pred_s2) ** 2))

        # Model S3: additive separable with interaction? Check Xu & Song fixed-Re slopes directly!
        # Also fit pure L-slope on short bands (L <= 85) with free per-Re intercepts (no Re-slope assumption!)
        # For fixed Re in {655, 660, 665}, compute exact d(ln tau)/dL
        # Using WS26 or XS22 short pairs
        local_slopes = []
        for Re_val, L_lo, L_hi in [(665, 38, 54), (660, 54, 69), (655, 54, 69), (655, 54, 85), (655, 69, 85), (640, 93.34, 124.46)]:
            p_lo = [r for r in rows if abs(r[0] - Re_val) < 0.5 and abs(r[1] - L_lo) < 1.0]
            p_hi = [r for r in rows if abs(r[0] - Re_val) < 0.5 and abs(r[1] - L_hi) < 1.0]
            if p_lo and p_hi:
                sl = (math.log(p_hi[0][2]) - math.log(p_lo[0][2])) / (p_hi[0][1] - p_lo[0][1])
                se = math.sqrt(p_lo[0][3] ** 2 + p_hi[0][3] ** 2) / (p_hi[0][1] - p_lo[0][1])
                local_slopes.append({
                    "Re": Re_val, "L_pair": [L_lo, L_hi],
                    "dln_tau_dL": round(sl, 4), "se": round(se, 4),
                    "Ls_eff": round(1.0 / sl, 2) if sl > 0 else None,
                })

        # Model S4: smooth Re-dependent shift? Fit Xu & Song L in {38, 54, 69} alone: ln tau = a + b*(Re-660) + s*L
        mask_xs = (L <= 75)
        X_xs = np.column_stack([np.ones(np.sum(mask_xs)), Re[mask_xs] - 660.0, L[mask_xs] - 54.0])
        W_xs = np.diag(w[mask_xs])
        beta_xs = np.linalg.solve(X_xs.T @ W_xs @ X_xs, X_xs.T @ W_xs @ y[mask_xs])
        cov_xs = np.linalg.inv(X_xs.T @ W_xs @ X_xs)
        pred_xs = X_xs @ beta_xs
        chi2_xs = float(np.sum(w[mask_xs] * (y[mask_xs] - pred_xs) ** 2))
        dof_xs = int(np.sum(mask_xs)) - 3
        phi_xs = max(1.0, chi2_xs / max(dof_xs, 1))
        se_s_nom = math.sqrt(cov_xs[2, 2])
        se_s_q = se_s_nom * math.sqrt(phi_xs)
        t_crit_xs = float(t_dist.ppf(0.975, max(dof_xs, 1)))

        # Extrapolate tau_sat(Re) to Re = 600, 620, 630 from S1 and from WS26 Fig 4b printed exp fit
        extrap = {}
        for Re_t in [600, 620, 630, 640, 655, 660, 670]:
            extrap[str(Re_t)] = {
                "S1_sat": round(math.exp(a + b * (Re_t - 655.0)), 2),
                "S2_sat": round(math.exp(a2 + b2 * (Re_t - 655.0)), 2),
                "WS26_exp_guide": round(math.exp(0.13671 * Re_t - 80.1794), 2),
                "S1_L38": round(math.exp(a + b * (Re_t - 655.0) - c * math.exp(-(38.0 - 54.0) / Ls)), 3),
            }

        # Free per-Re intercept check (removes cross-Re linear slope confounding in S1/S2)
        unique_Re = sorted(set(Re.tolist()))
        R_mat = np.column_stack([(Re == rv).astype(float) for rv in unique_Re])
        W_all = np.diag(w)
        best_s1_free = (1e18, None)
        for Ls_g in np.linspace(5.0, 50.0, 181):
            Xf = np.column_stack([R_mat, -np.exp(-(L - 54.0) / Ls_g)])
            bf = np.linalg.solve(Xf.T @ W_all @ Xf, Xf.T @ W_all @ y)
            c2f = float(np.sum(w * (y - Xf @ bf) ** 2))
            if bf[-1] > 0 and c2f < best_s1_free[0]:
                best_s1_free = (c2f, (float(Ls_g), float(bf[-1])))
        Ls_f, c_f = best_s1_free[1]
        best_s2_free = (1e18, None)
        for Lc_g in np.linspace(55.0, 130.0, 151):
            Xf = np.column_stack([R_mat, -np.maximum(0.0, Lc_g - L)])
            bf = np.linalg.solve(Xf.T @ W_all @ Xf, Xf.T @ W_all @ y)
            c2f = float(np.sum(w * (y - Xf @ bf) ** 2))
            if bf[-1] > 0 and c2f < best_s2_free[0]:
                best_s2_free = (c2f, (float(Lc_g), float(1.0 / bf[-1])))

        results[tag] = {
            "n_points": len(rows),
            "S1_exp_deficit": {
                "a": round(float(a), 4), "b": round(float(b), 4),
                "c": round(float(c), 4), "Ls": round(float(Ls), 2),
                "chi2": round(chi2_s1, 2), "dof": dof_s1,
                "p_val": round(float(1.0 - chi2.cdf(chi2_s1, dof_s1)), 5),
                "slope_at_L54": round(float(c / Ls), 4),
                "Ls_eff_at_L54": round(float(Ls / c), 2),
                "slope_at_L38": round(float(c / Ls * math.exp(16.0 / Ls)), 4),
                "Ls_eff_at_L38": round(float(Ls / (c * math.exp(16.0 / Ls))), 2),
                "Ls_eff_by_L": {
                    str(L_q): round(float(Ls / (c * math.exp(-(L_q - 54.0) / Ls))), 1)
                    for L_q in [38, 54, 69, 85, 110, 120, 140, 180, 240]
                },
            },
            "S2_hinge_linear": {
                "a": round(float(a2), 4), "b": round(float(b2), 4),
                "Lc": round(float(Lc), 2), "Ls": round(float(Ls2), 2),
                "chi2": round(chi2_s2, 2), "dof": dof_s1,
                "p_val": round(float(1.0 - chi2.cdf(chi2_s2, dof_s1)), 5),
            },
            "free_Re_intercept_check": {
                "dof": len(rows) - len(unique_Re) - 2,
                "S1_chi2": round(best_s1_free[0], 2), "S1_Ls": round(Ls_f, 2), "S1_c": round(c_f, 4),
                "S1_Ls_eff_at_L54": round(Ls_f / c_f, 2),
                "S1_Ls_eff_at_L110": round(Ls_f / (c_f * math.exp(-(110.0 - 54.0) / Ls_f)), 1),
                "S2_chi2": round(best_s2_free[0], 2), "S2_Lc": round(best_s2_free[1][0], 1),
                "S2_Ls": round(best_s2_free[1][1], 2),
            },
            "short_band_loglinear_L_le_75": {
                "n": int(np.sum(mask_xs)),
                "a_at_660_54": round(float(beta_xs[0]), 4),
                "b_Re": round(float(beta_xs[1]), 4), "se_b": round(float(math.sqrt(cov_xs[1, 1])), 4),
                "s_L": round(float(beta_xs[2]), 4), "se_s": round(float(math.sqrt(cov_xs[2, 2])), 4),
                "Ls_short": round(float(1.0 / beta_xs[2]), 2),
                "Ls_short_ci95": [round(float(1.0 / (beta_xs[2] + 1.96 * se_s_nom)), 2),
                                  round(float(1.0 / (beta_xs[2] - 1.96 * se_s_nom)), 2)],
                "Ls_short_ci95_quasi": [round(float(1.0 / (beta_xs[2] + t_crit_xs * se_s_q)), 2),
                                        round(float(1.0 / (beta_xs[2] - t_crit_xs * se_s_q)), 2)],
                "chi2": round(chi2_xs, 2), "dof": dof_xs,
                "p_val": round(float(1.0 - chi2.cdf(chi2_xs, dof_xs)), 5),
            },
            "local_fixed_Re_slopes": local_slopes,
            "extrapolation_tau": extrap,
        }
    return results


# ---------------------------------------------------------------------------
# 2. Test Wu & Song (2026) length-capped survival curves for k != 1
# ---------------------------------------------------------------------------
def test_wu_song_weibull():
    """Exact right-censored Weibull MLE vs Exponential (k=1) on WS26 survival curves.

    In Wu & Song (2026) Figs. 3(a) and 4(a), each plotted marker (t_i, S_i) records
    an individual decay event with S_i = (N_tot - (i - 1)) / N_tot (starting at S_1 = 1).
    Sorting by (t asc, S desc) recovers every exact post-t0 decay time u_i = t_i - t0
    with zero missing steps, matching all six published Fig. 3(b)/4(b) MLEs to <=0.20%.
    """
    specs = [
        ("wu_song_2026_fig3a", "Re655_L85",  95, 20000.0, 2000.0,  9535.0),
        ("wu_song_2026_fig3a", "Re655_L110", 72, 20000.0, 2000.0, 13960.0),
        ("wu_song_2026_fig3a", "Re655_L140", 78, 20000.0, 2000.0, 14088.1),
        ("wu_song_2026_fig3a", "Re660_L110", 78, 20000.0, 2000.0, 32853.0),
        ("wu_song_2026_fig4a", "Re660_L140", 72, 15000.0, 2000.0, 31172.0),
        ("wu_song_2026_fig4a", "Re670_L110", 99, 15000.0, 2000.0, 50255.9),
    ]
    out = {}
    pooled_series = []
    sum_lrt_6dof = 0.0
    for src, key, N_tot, T_cut, t0, tau_pub in specs:
        pts = np.array(DATA[src]["curves"][key], dtype=float)
        order = np.lexsort((-pts[:, 1], pts[:, 0]))
        pts = pts[order]
        # Verify zero missed or duplicated steps in vector extraction
        k_vals = np.round(pts[:, 1] * N_tot).astype(int)
        jumps = -np.diff(k_vals)
        assert int(np.sum(np.maximum(jumps - 1, 0))) == 0 and int(np.sum(jumps == 0)) == 0, f"Step mismatch on {key}"

        n_pre = int(np.sum(pts[:, 0] <= t0))
        Ns_exact = N_tot - n_pre
        u_events = pts[(pts[:, 0] > t0) & (pts[:, 0] <= T_cut), 0] - t0
        r = len(u_events)
        n_cens = Ns_exact - r
        u_cens = T_cut - t0
        pooled_series.append((key, u_events, r, n_cens, u_cens))

        # Exact right-censored Weibull log-likelihood:
        # ell(k, tau) = sum[ln(k/tau) + (k-1) ln(u_i/tau) - (u_i/tau)^k] - n_cens * (u_cens/tau)^k
        def nll_w(th):
            k, ln_tau = th
            if k <= 0.1 or k > 10.0:
                return 1e12
            tau = math.exp(ln_tau)
            ll = np.sum(math.log(k) - ln_tau + (k - 1.0) * (np.log(u_events) - ln_tau) - (u_events / tau) ** k)
            ll -= n_cens * (u_cens / tau) ** k
            return -float(ll)

        tau_exp = (float(np.sum(u_events)) + n_cens * u_cens) / r
        ll_exp = -nll_w([1.0, math.log(tau_exp)])
        res = minimize(nll_w, [1.0, math.log(tau_exp)], method="Nelder-Mead",
                       options={"xatol": 1e-10, "fatol": 1e-11})
        k_hat, ln_tau_hat = res.x
        ll_w = -res.fun
        lrt = max(2.0 * (ll_w - ll_exp), 0.0)
        pval = float(1.0 - chi2.cdf(lrt, 1))
        sum_lrt_6dof += lrt

        # Profile likelihood 95% CI for k (LRT <= 3.84146)
        def prof_nll_k(k_val):
            tau_k = (float(np.sum(u_events ** k_val)) + n_cens * (u_cens ** k_val)) / r
            ln_tau = math.log(tau_k) / k_val
            return nll_w([k_val, ln_tau])

        target = res.fun + 0.5 * 3.8414588
        ks = np.linspace(0.3, 2.5, 441)
        pn = np.array([prof_nll_k(kv) for kv in ks])
        ok = ks[pn <= target]
        ci_k = [round(float(ok[0]), 3), round(float(ok[-1]), 3)] if len(ok) else [None, None]

        # Nonparametric early-vs-late hazard ratio (midpoint split) and right-censored max |dS|
        mid = 0.5 * u_cens
        r1 = int(np.sum(u_events <= mid))
        S1 = float(np.sum(u_events[u_events <= mid]) + (Ns_exact - r1) * mid)
        r2 = r - r1
        S2 = float(np.sum(u_events[u_events > mid] - mid) + n_cens * (u_cens - mid))
        h1, h2, h0 = r1 / S1, r2 / S2, r / (S1 + S2)
        ll_sep = (r1 * math.log(h1) - r1 if r1 > 0 else 0.0) + (r2 * math.log(h2) - r2 if r2 > 0 else 0.0)
        lrt_hl = max(2.0 * (ll_sep - (r * math.log(h0) - r)), 0.0)
        S_emp_after = (Ns_exact - np.arange(1, r + 1)) / Ns_exact
        ks_d = float(np.max(np.abs(S_emp_after - np.exp(-u_events / tau_exp))))

        out[key] = {
            "source": src, "N_tot": N_tot, "n_pre_t0": n_pre, "Ns_exact": Ns_exact,
            "r_exact": r, "T_cut": T_cut,
            "tau_exp": round(tau_exp, 1), "tau_pub_fig": tau_pub,
            "tau_rel_err_pct": round((tau_exp / tau_pub - 1.0) * 100.0, 3),
            "k_hat": round(float(k_hat), 3),
            "tau_weibull": round(float(math.exp(ln_tau_hat)), 1),
            "k_ci95_profile": ci_k, "LRT_vs_k1": round(lrt, 3), "p_val_vs_k1": round(pval, 4),
            "h_late_over_h_early": round(h2 / max(h1, 1e-12), 2),
            "LRT_early_vs_late": round(lrt_hl, 3),
            "p_early_vs_late": round(float(1.0 - chi2.cdf(lrt_hl, 1)), 4),
            "ks_max_abs_dS": round(ks_d, 4),
        }

    # Pooled common-k MLE across all 6 curves (separate free tau_j per curve, common shape k)
    def pooled_nll(k_val):
        tot = 0.0
        for _, u_ev, r_j, nc_j, uc_j in pooled_series:
            tk = (float(np.sum(u_ev ** k_val)) + nc_j * (uc_j ** k_val)) / r_j
            ln_tau = math.log(tk) / k_val
            tau_v = math.exp(ln_tau)
            ll = np.sum(math.log(k_val) - ln_tau + (k_val - 1.0) * (np.log(u_ev) - ln_tau) - (u_ev / tau_v) ** k_val)
            ll -= nc_j * (uc_j / tau_v) ** k_val
            tot -= float(ll)
        return tot

    res_p = minimize(lambda x: pooled_nll(x[0]), [1.0], method="Nelder-Mead",
                     options={"xatol": 1e-10, "fatol": 1e-11})
    k_pool = float(res_p.x[0])
    lrt_pool = max(2.0 * (pooled_nll(1.0) - res_p.fun), 0.0)
    ks_p = np.linspace(0.7, 1.3, 601)
    pn_p = np.array([pooled_nll(kv) for kv in ks_p])
    ok_p = ks_p[2.0 * (pn_p - res_p.fun) <= 3.8414588]
    sum_lrt_hl = sum(v["LRT_early_vs_late"] for k, v in out.items() if k != "pooled_common_k")
    out["pooled_common_k"] = {
        "total_Ns": int(sum(s[2] + s[3] for s in pooled_series)),
        "total_r": int(sum(s[2] for s in pooled_series)),
        "k_hat": round(k_pool, 3),
        "k_ci95_profile": [round(float(ok_p[0]), 3), round(float(ok_p[-1]), 3)],
        "LRT_common_k_vs_1": round(lrt_pool, 3),
        "p_common_k_vs_1": round(float(1.0 - chi2.cdf(lrt_pool, 1)), 4),
        "global_6dof_LRT": round(sum_lrt_6dof, 3),
        "global_6dof_p": round(float(1.0 - chi2.cdf(sum_lrt_6dof, 6)), 4),
        "global_6dof_early_vs_late_LRT": round(sum_lrt_hl, 3),
        "global_6dof_early_vs_late_p": round(float(1.0 - chi2.cdf(sum_lrt_hl, 6)), 4),
    }

    # Sensitivity check on Re670_L110 including the 26th marker at t=15043.4 (T_cut=15050, r=23)
    pts670 = np.array(DATA["wu_song_2026_fig4a"]["curves"]["Re670_L110"], dtype=float)
    pts670 = pts670[np.lexsort((-pts670[:, 1], pts670[:, 0]))]
    u670_23 = pts670[(pts670[:, 0] > 2000.0) & (pts670[:, 0] <= 15050.0), 0] - 2000.0
    r23, nc23, uc23 = len(u670_23), 96 - len(u670_23), 13050.0
    te23 = (float(np.sum(u670_23)) + nc23 * uc23) / r23
    def nll23(th):
        k, lt = th
        if k <= 0.1 or k > 10.0:
            return 1e12
        tv = math.exp(lt)
        return -float(np.sum(math.log(k) - lt + (k - 1.0) * (np.log(u670_23) - lt) - (u670_23 / tv) ** k) - nc23 * (uc23 / tv) ** k)
    rw23 = minimize(nll23, [1.0, math.log(te23)], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-11})
    lrt23 = max(2.0 * (nll23([1.0, math.log(te23)]) - rw23.fun), 0.0)
    out["Re670_L110_incl_26th_marker_sensitivity"] = {
        "T_cut": 15050.0, "Ns": 96, "r": r23, "tau_exp": round(te23, 1),
        "k_hat": round(float(rw23.x[0]), 3), "p_val_vs_k1": round(float(1.0 - chi2.cdf(lrt23, 1)), 4),
    }

    # Exact finite-sample Type-I right-censored parametric bootstrap (k=1 null, B=4000)
    rng_wb = np.random.default_rng(123)
    B_wb = 4000
    boot_checks = {}
    for key, u_ev, r_j, nc_j, uc_j in pooled_series:
        Ns_j = r_j + nc_j
        tau_j = out[key]["tau_exp"]
        lrt_obs = out[key]["LRT_vs_k1"]
        lrts_b = []
        khs_b = []
        log_uc = math.log(uc_j)
        for _ in range(B_wb):
            u_s = rng_wb.exponential(tau_j, size=Ns_j)
            ev_s = u_s[u_s <= uc_j]
            rr = len(ev_s)
            if rr < 3:
                continue
            nc_s = Ns_j - rr
            te_s = (float(np.sum(ev_s)) + nc_s * uc_j) / rr
            ll_1 = -rr * math.log(te_s) - rr
            kv = 1.0
            log_ev = np.log(ev_s)
            m_log = float(np.mean(log_ev))
            for _ in range(12):
                ek = ev_s ** kv
                uck = uc_j ** kv
                s0 = float(np.sum(ek) + nc_s * uck)
                s1 = float(np.sum(ek * log_ev) + nc_s * uck * log_uc)
                s2 = float(np.sum(ek * (log_ev ** 2)) + nc_s * uck * (log_uc ** 2))
                f_v = 1.0 / kv + m_log - s1 / s0
                df_v = -1.0 / (kv * kv) - (s2 * s0 - s1 * s1) / (s0 * s0)
                step = f_v / df_v
                kv = max(0.15, min(6.0, kv - step))
                if abs(step) < 1e-8:
                    break
            tk = (float(np.sum(ev_s ** kv)) + nc_s * (uc_j ** kv)) / rr
            lt = math.log(tk) / kv
            ll_w = rr * math.log(kv) - rr * kv * lt + (kv - 1.0) * float(np.sum(log_ev)) - rr
            khs_b.append(kv)
            lrts_b.append(max(2.0 * (ll_w - ll_1), 0.0))
        lrts_arr = np.array(lrts_b)
        boot_checks[key] = {
            "B": B_wb,
            "mean_k_hat_under_k1": round(float(np.mean(khs_b)), 3),
            "crit95_LRT": round(float(np.quantile(lrts_arr, 0.95)), 2),
            "p_boot_vs_k1": round(float(np.mean(lrts_arr >= lrt_obs)), 4),
            "p_asym_vs_k1": out[key]["p_val_vs_k1"],
        }
    out["finite_sample_typeI_bootstrap_k1"] = boot_checks
    return out


# ---------------------------------------------------------------------------
# 3. Model comparison on Mukund et al. (2025) Fig. 2(b,c) survival curves
# ---------------------------------------------------------------------------
def interval_multinomial_fit(t_obs, S_obs, N_eff, model_S_fn, bounds, x0,
                             fixed_extra=None, n_starts=6):
    """Exact interval-censored multinomial MLE on empirical survival curve.

    Uses intervals (-inf, t_0], (t_0, t_1], ..., (t_{m-1}, inf) with reconstructed
    integer counts n_j = N * (S_{j-1} - S_j) (sum n_j = N).
    """
    t_obs = np.asarray(t_obs, dtype=float)
    S_obs = np.asarray(S_obs, dtype=float)
    # Ensure monotone non-increasing S_obs
    S_mono = np.minimum.accumulate(np.clip(S_obs, 0.0, 1.0))
    # Reconstruct bin counts
    edges_S = np.concatenate([[1.0], S_mono, [0.0]])
    n_bins = np.maximum(np.round(N_eff * (edges_S[:-1] - edges_S[1:])), 0.0)
    # Ensure total equals round(sum)
    N_tot = float(np.sum(n_bins))

    def nll(th):
        for v, (lo, hi) in zip(th, bounds):
            if v < lo or v > hi:
                return 1e15
        S_pred = np.clip(model_S_fn(t_obs, th), 0.0, 1.0)
        p_edges = np.concatenate([[1.0], S_pred, [0.0]])
        probs = p_edges[:-1] - p_edges[1:]
        if np.any(probs < -1e-12):
            return 1e15
        probs = np.maximum(probs, 1e-15)
        # Only sum over nonzero counts
        m = n_bins > 0
        # Saturated log-likelihood subtracted -> deviance / 2!
        p_sat = np.maximum(n_bins[m] / N_tot, 1e-15)
        return float(np.sum(n_bins[m] * np.log(p_sat / probs[m])))

    best = None
    rng = np.random.default_rng(42)
    starts = [np.array(x0, dtype=float)]
    for _ in range(n_starts - 1):
        s = []
        for x, (lo, hi) in zip(x0, bounds):
            span = min(hi - lo, abs(x) * 0.6 + 1e-2)
            s.append(float(np.clip(x + rng.uniform(-0.5, 0.5) * span, lo + 1e-9, hi - 1e-9)))
        starts.append(np.array(s))

    for s0 in starts:
        r = minimize(nll, s0, method="Nelder-Mead",
                     options={"maxiter": 15000, "xatol": 1e-9, "fatol": 1e-11})
        if best is None or r.fun < best.fun:
            best = r

    k_params = len(x0)
    deviance = 2.0 * float(best.fun)  # G^2 = 2 * sum n_j ln(n_j / (N p_j))
    # Number of active non-empty bins minus 1 minus k_params -> conservative dof
    n_nonempty = int(np.sum(n_bins > 0))
    dof_bins = max(n_nonempty - 1 - k_params, 1)
    # Full bins dof
    dof_full = max(len(t_obs) - k_params, 1)
    S_fit = np.clip(model_S_fn(t_obs, best.x), 0.0, 1.0)
    p_edges = np.concatenate([[1.0], S_fit, [0.0]])
    exp_cnt = N_tot * np.maximum(p_edges[:-1] - p_edges[1:], 1e-15)
    # Pool bins with expected count < 1 for chi2 diagnostic? Report raw G^2 & max |dS|
    max_abs_dS = float(np.max(np.abs(S_fit - S_mono)))
    aic = deviance + 2.0 * k_params
    aicc = aic + 2.0 * k_params * (k_params + 1.0) / max(N_tot - k_params - 1.0, 1.0)
    bic = deviance + k_params * math.log(N_tot)
    return {
        "params": [float(v) for v in best.x],
        "k_params": k_params,
        "N_tot": int(round(N_tot)),
        "G2_deviance": round(deviance, 3),
        "dof_full": dof_full,
        "p_G2_full": round(float(1.0 - chi2.cdf(deviance, dof_full)), 6),
        "dof_nonempty": dof_bins,
        "p_G2_nonempty": round(float(1.0 - chi2.cdf(deviance, dof_bins)), 6),
        "AIC_rel": round(aic, 2),
        "AICc_rel": round(aicc, 2),
        "BIC_rel": round(bic, 2),
        "max_abs_dS": round(max_abs_dS, 4),
        "S_fit": [round(float(v), 5) for v in S_fit],
    }


def analyze_mukund_survival_models():
    """Compare M1 (exp), M2 (delayed-exp), M2b (delayed-exp tau=280 at 630),
    M3 (Weibull), M4 (Gompertz), M5 (delayed-Weibull) on all 4 Mukund curves."""
    comp = DATA["mukund_2025_fig2"]["fig2b_exp_curves_complete"]
    # Append the rightmost Re=630 point at t=3001.0 (verified directly in vector PDF drawing [710])
    c630_pts = list(comp["Re630"]["points"])
    if not any(abs(p["t"] - 3001.0) < 10 for p in c630_pts):
        c630_pts.append({"t": 3001.0, "S": 0.02777, "S_lo": 0.01659, "S_hi": 0.04613})

    dns620_pts = DATA["mukund_2025_fig2"]["fig2c_dns_loc_Re620"]

    datasets = {
        "Exp_Re600": (comp["Re600"]["points"], comp["Re600"]["N_inferred_wilson"] or 202),
        "Exp_Re620": (comp["Re620"]["points"], comp["Re620"]["N_inferred_wilson"] or 201),
        "Exp_Re630": (c630_pts, comp["Re630"]["N_inferred_wilson"] or 503),
        "DNS_loc_Re620": (dns620_pts, DATA["mukund_2025_fig2"]["fig2c_dns_loc_Re620_N_wilson"] or 15),
    }
    # For sensitivity on Exp_Re600/620/630, also run at N=100 (conservative) and N=200/500
    def S_exp(t, th):
        return np.exp(-t / th[0])

    def S_delayed_exp(t, th):
        t0, tau = th
        return np.exp(-np.maximum(t - t0, 0.0) / tau)

    def S_weibull(t, th):
        k, tau = th
        return np.exp(-(t / tau) ** k)

    def S_gompertz(t, th):
        ln_h0, alpha = th
        h0 = np.exp(ln_h0)
        return np.exp(-(h0 / alpha) * np.expm1(np.minimum(alpha * t, 40.0)))

    def S_delayed_weibull(t, th):
        t0, k, tau = th
        u = np.maximum(t - t0, 0.0)
        return np.exp(-(u / tau) ** k)

    results = {}
    for name, (pts, N_eff) in datasets.items():
        t_obs = np.array([p["t"] for p in pts], dtype=float)
        S_obs = np.array([p["S"] for p in pts], dtype=float)
        t_med = float(np.interp(0.5, S_obs[::-1], t_obs[::-1]))
        t_min = float(np.min(t_obs))

        models = {}
        models["M1_exp"] = interval_multinomial_fit(
            t_obs, S_obs, N_eff, S_exp, [(10.0, 20000.0)], [t_med / math.log(2.0)]
        )
        # M2 delayed-exp: sweep t0 grid to guarantee global MLE across non-smooth kink!
        best_m2 = None
        for t0_cand in np.linspace(0.0, t_med * 0.95, 10):
            r_m2 = interval_multinomial_fit(
                t_obs, S_obs, N_eff, S_delayed_exp,
                [(0.0, max(t_obs) * 0.99), (5.0, 10000.0)],
                [float(t0_cand), max(t_med - float(t0_cand), 50.0) / math.log(2.0)], n_starts=3
            )
            if best_m2 is None or r_m2["G2_deviance"] < best_m2["G2_deviance"]:
                best_m2 = r_m2
        models["M2_delayed_exp"] = best_m2
        if name == "Exp_Re630":
            # M2b: delayed-exp with tau_mem FIXED to Wu & Song (2025) value 280.0
            models["M2b_delayed_exp_tau280"] = interval_multinomial_fit(
                t_obs, S_obs, N_eff, lambda t, th: np.exp(-np.maximum(t - th[0], 0.0) / 280.0),
                [(0.0, 2900.0)], [2200.0]
            )
        models["M3_weibull"] = interval_multinomial_fit(
            t_obs, S_obs, N_eff, S_weibull, [(0.5, 30.0), (100.0, 10000.0)], [7.0, t_med * 1.05]
        )
        models["M4_gompertz"] = interval_multinomial_fit(
            t_obs, S_obs, N_eff, S_gompertz, [(-25.0, 0.0), (1e-4, 0.05)], [-12.0, 0.006]
        )
        models["M5_delayed_weibull"] = interval_multinomial_fit(
            t_obs, S_obs, N_eff, S_delayed_weibull,
            [(0.0, t_med * 0.95), (0.5, 25.0), (20.0, 10000.0)],
            [max(t_min * 0.7, 200.0), 4.0, t_med * 0.5]
        )

        # Compute empirical discrete hazard h(t_mid)
        hazards = []
        for i in range(len(t_obs) - 1):
            dt = t_obs[i + 1] - t_obs[i]
            if S_obs[i] > S_obs[i + 1] > 0:
                h = -math.log(S_obs[i + 1] / S_obs[i]) / dt
                hazards.append({"t_mid": round(0.5 * (t_obs[i] + t_obs[i + 1]), 1),
                                "dt": round(dt, 1), "h": round(h, 6), "tau_local": round(1.0 / h, 1)})

        # Exact ΔAICc relative to best model
        min_aicc = min(m["AICc_rel"] for m in models.values())
        for m in models.values():
            m["dAICc"] = round(m["AICc_rel"] - min_aicc, 2)

        # Key parameter interpretation for M4 Gompertz: t_m = (1/alpha) ln(1 + alpha ln2 / h0)
        h0_g = math.exp(models["M4_gompertz"]["params"][0])
        al_g = models["M4_gompertz"]["params"][1]
        tm_g = math.log(1.0 + al_g * math.log(2.0) / h0_g) / al_g
        k_eff_gomp = al_g * tm_g / (1.0 - math.exp(-al_g * tm_g))
        models["M4_gompertz"]["h0"] = h0_g
        models["M4_gompertz"]["alpha"] = al_g
        models["M4_gompertz"]["t_median_implied"] = round(tm_g, 1)
        models["M4_gompertz"]["k_eff_at_median"] = round(k_eff_gomp, 2)

        # Numerical Hessian SE (nominal & dispersion-adjusted) for Gompertz alpha
        def gompertz_alpha_se(t_arr, S_arr, N_val, th_vec, g2_val):
            S_m = np.minimum.accumulate(np.clip(S_arr, 0.0, 1.0))
            ed = np.concatenate([[1.0], S_m, [0.0]])
            nb = np.maximum(np.round(N_val * (ed[:-1] - ed[1:])), 0.0)
            Nt = float(np.sum(nb))
            def nll_g(th):
                Sp = np.clip(S_gompertz(t_arr, th), 0.0, 1.0)
                pe = np.concatenate([[1.0], Sp, [0.0]])
                pr = np.maximum(pe[:-1] - pe[1:], 1e-15)
                m = nb > 0
                ps = np.maximum(nb[m] / Nt, 1e-15)
                return float(np.sum(nb[m] * np.log(ps / pr[m])))
            th0 = np.array(th_vec, dtype=float)
            eps = np.array([1e-4, 1e-6])
            H = np.zeros((2, 2))
            for i in range(2):
                for j in range(2):
                    ei = np.zeros(2); ei[i] = eps[i]
                    ej = np.zeros(2); ej[j] = eps[j]
                    H[i, j] = (nll_g(th0 + ei + ej) - nll_g(th0 + ei - ej)
                               - nll_g(th0 - ei + ej) + nll_g(th0 - ei - ej)) / (4.0 * eps[i] * eps[j])
            cov = np.linalg.inv(H)
            se_nom = math.sqrt(max(float(cov[1, 1]), 0.0))
            phi_g = max(1.0, g2_val / max(len(t_arr) - 2, 1))
            return se_nom, se_nom * math.sqrt(phi_g), phi_g

        se_al_nom, se_al_q, phi_g = gompertz_alpha_se(
            t_obs, S_obs, N_eff, models["M4_gompertz"]["params"], models["M4_gompertz"]["G2_deviance"]
        )
        models["M4_gompertz"]["se_alpha_nominal"] = round(se_al_nom, 5)
        models["M4_gompertz"]["se_alpha_quasi"] = round(se_al_q, 5)
        models["M4_gompertz"]["phi_gompertz"] = round(phi_g, 2)

        # Overdispersion-adjusted QAIC (cancels unknown N_w vs N_s scaling)
        dof_f = models["M3_weibull"]["dof_full"]
        best2_g2 = min(models["M3_weibull"]["G2_deviance"], models["M4_gompertz"]["G2_deviance"])
        phi_best = max(1.0, best2_g2 / dof_f)
        qaic_block = {
            "phi_best2": round(phi_best, 2),
            "dQAIC_M2_minus_best": round((models["M2_delayed_exp"]["G2_deviance"] - best2_g2) / phi_best, 2),
            "dQAIC_M4_minus_M3": round((models["M4_gompertz"]["G2_deviance"] - models["M3_weibull"]["G2_deviance"]) / phi_best, 2),
        }

        # Sensitivity to step-quantum implied N_s and 1-bin shift (Mukund Table 1 alignment)
        step_N_map = {"Exp_Re600": (117, 75.0), "Exp_Re620": (97, 75.0), "Exp_Re630": (108, 300.0)}
        sens_block = {}
        if name in step_N_map:
            N_s, dt_bin = step_N_map[name]
            m2_ns = interval_multinomial_fit(t_obs, S_obs, N_s, S_delayed_exp,
                                             [(0.0, max(t_obs) * 0.99), (5.0, 10000.0)],
                                             models["M2_delayed_exp"]["params"], n_starts=6)
            m3_ns = interval_multinomial_fit(t_obs, S_obs, N_s, S_weibull,
                                             [(0.5, 30.0), (100.0, 10000.0)], models["M3_weibull"]["params"])
            m4_ns = interval_multinomial_fit(t_obs, S_obs, N_s, S_gompertz,
                                             [(-25.0, 0.0), (1e-4, 0.05)], models["M4_gompertz"]["params"])
            _, se_al_ns_q, _ = gompertz_alpha_se(t_obs, S_obs, N_s, m4_ns["params"], m4_ns["G2_deviance"])
            # 1-bin shifted fits (t -> t - dt_bin) at both N_eff and N_s
            t_sh = np.maximum(t_obs - dt_bin, 1.0)
            m2_sh_w = interval_multinomial_fit(t_sh, S_obs, N_eff, S_delayed_exp,
                                               [(0.0, max(t_sh) * 0.99), (5.0, 10000.0)],
                                               [max(models["M2_delayed_exp"]["params"][0] - dt_bin, 0.0),
                                                models["M2_delayed_exp"]["params"][1]], n_starts=6)
            m2_sh_s = interval_multinomial_fit(t_sh, S_obs, N_s, S_delayed_exp,
                                               [(0.0, max(t_sh) * 0.99), (5.0, 10000.0)],
                                               [max(models["M2_delayed_exp"]["params"][0] - dt_bin, 0.0),
                                                models["M2_delayed_exp"]["params"][1]], n_starts=6)
            m3_sh_w = interval_multinomial_fit(t_sh, S_obs, N_eff, S_weibull,
                                               [(0.5, 30.0), (100.0, 10000.0)], [7.0, t_med])
            m3_sh_s = interval_multinomial_fit(t_sh, S_obs, N_s, S_weibull,
                                               [(0.5, 30.0), (100.0, 10000.0)], [7.0, t_med])
            m4_sh_s = interval_multinomial_fit(t_sh, S_obs, N_s, S_gompertz,
                                               [(-25.0, 0.0), (1e-4, 0.05)], models["M4_gompertz"]["params"])
            m4_sh_w = interval_multinomial_fit(t_sh, S_obs, N_eff, S_gompertz,
                                               [(-25.0, 0.0), (1e-4, 0.05)], models["M4_gompertz"]["params"])
            best2_ns = min(m3_ns["G2_deviance"], m4_ns["G2_deviance"])
            phi_ns = max(1.0, best2_ns / dof_f)
            best2_sh_w = min(m3_sh_w["G2_deviance"], m4_sh_w["G2_deviance"])
            phi_sh_w = max(1.0, best2_sh_w / dof_f)
            best2_sh_s = min(m3_sh_s["G2_deviance"], m4_sh_s["G2_deviance"])
            phi_sh_s = max(1.0, best2_sh_s / dof_f)
            sens_block = {
                "N_step_quantum": N_s,
                "dt_bin_shift": dt_bin,
                "at_Ns_M2_G2": m2_ns["G2_deviance"],
                "at_Ns_M3_G2": m3_ns["G2_deviance"],
                "at_Ns_M4_G2": m4_ns["G2_deviance"],
                "at_Ns_M4_alpha": round(m4_ns["params"][1], 5),
                "at_Ns_M4_se_alpha_quasi": round(se_al_ns_q, 5),
                "at_Ns_M4_minus_M3_AICc": round(m4_ns["AICc_rel"] - m3_ns["AICc_rel"], 2),
                "at_Ns_M2_minus_best_AICc": round(m2_ns["AICc_rel"] - min(m3_ns["AICc_rel"], m4_ns["AICc_rel"]), 2),
                "at_Ns_phi_best2": round(phi_ns, 2),
                "at_Ns_dQAIC_M2_minus_best": round((m2_ns["G2_deviance"] - best2_ns) / phi_ns, 2),
                "at_Ns_dQAIC_M4_minus_M3": round((m4_ns["G2_deviance"] - m3_ns["G2_deviance"]) / phi_ns, 2),
                "shifted_1bin_M3_params_at_Nw": [round(x, 3) for x in m3_sh_w["params"]],
                "shifted_1bin_M3_max_dS": m3_sh_w["max_abs_dS"],
                "shifted_1bin_at_Ns_M4_minus_M3_AICc": round(m4_sh_s["AICc_rel"] - m3_sh_s["AICc_rel"], 2),
                "shifted_1bin_at_Nw_M4_minus_M3_AICc": round(m4_sh_w["AICc_rel"] - m3_sh_w["AICc_rel"], 2),
                "shifted_1bin_at_Nw_dQAIC_M2_minus_best": round((m2_sh_w["G2_deviance"] - best2_sh_w) / phi_sh_w, 2),
                "shifted_1bin_at_Ns_dQAIC_M2_minus_best": round((m2_sh_s["G2_deviance"] - best2_sh_s) / phi_sh_s, 2),
                "shifted_1bin_at_Nw_dQAIC_M4_minus_M3": round((m4_sh_w["G2_deviance"] - m3_sh_w["G2_deviance"]) / phi_sh_w, 2),
                "shifted_1bin_at_Ns_dQAIC_M4_minus_M3": round((m4_sh_s["G2_deviance"] - m3_sh_s["G2_deviance"]) / phi_sh_s, 2),
                "shifted_1bin_M4_alpha": round(m4_sh_w["params"][1], 5),
            }

        results[name] = {
            "N_eff": N_eff, "t_obs": t_obs.tolist(), "S_obs": S_obs.tolist(),
            "discrete_hazard": hazards,
            "hazard_ratio_last_to_first_active": round(hazards[-1]["h"] / hazards[0]["h"], 1) if len(hazards) >= 2 else None,
            "models": models,
            "overdispersion_qaic": qaic_block,
            "step_quantum_and_shift_sensitivity": sens_block,
        }
    return results


# ---------------------------------------------------------------------------
# 4. Continuous-time Fokker-Planck PDE & Chipping-Jump MC Model
# ---------------------------------------------------------------------------
def calibrate_L_dynamics_fig1a():
    """Extract upward deterministic drift v+ and Poisson chipping statistics from WS26 Fig 1(a) (Re=640)."""
    ser = np.array(DATA["wu_song_2026_fig1a"]["series"], dtype=float)
    t, L = ser[:, 0], ser[:, 1]
    dt = np.diff(t)
    dL = np.diff(L)
    rates = dL / np.maximum(dt, 1e-9)
    # Upward growth segments (positive slope) vs chipping drops (large negative dL < -15)
    pos = rates > 0.02
    v_up = float(np.median(rates[pos]))
    v_up_mean = float(np.sum(dL[pos]) / np.sum(dt[pos]))
    # Detect distinct downward drop events (dL < -10)
    neg_drops = dL[dL < -10.0]
    total_T = float(t[-1] - t[0])
    lam_chip = float(len(neg_drops) / total_T)
    mean_drop = float(-np.mean(neg_drops)) if len(neg_drops) else 0.0
    return {
        "T_total": round(total_T, 1),
        "L_min": round(float(np.min(L)), 1),
        "L_max": round(float(np.max(L)), 1),
        "L_mean": round(float(np.mean(L)), 1),
        "L_std": round(float(np.std(L)), 1),
        "v_up_median": round(v_up, 4),
        "v_up_weighted_mean": round(v_up_mean, 4),
        "n_drops_gt_10": int(len(neg_drops)),
        "lambda_chip_per_t": round(lam_chip, 5),
        "mean_drop_L": round(mean_drop, 1),
        "implied_drift_balance_v_up_minus_lam_drop": round(v_up_mean - lam_chip * mean_drop, 4),
    }


def solve_fp_survival(L_min, L_max, n_grid, dt, t_end, v_drift, D_diff,
                      h_fn, init_dist="uniform_120_240", cap_L=None,
                      v_time_fn=None):
    """Solve 1D Fokker-Planck advection-diffusion-decay PDE via implicit Euler + upwind.

    dp/dt + d/dL(v(t) p) = D d^2p/dL^2 - h(L) p
    Absorbing BC at L = L_min (instant decay if band collapses below L_min).
    Zero-flux (reflecting) BC at L = L_max (or cap_L).
    """
    L_hi = cap_L if cap_L is not None else L_max
    dL = (L_hi - L_min) / n_grid
    L = L_min + (np.arange(n_grid) + 0.5) * dL

    # Initial distribution p(L, 0)
    if init_dist == "uniform_120_240":
        p = np.where((L >= 120.0) & (L <= 240.0), 1.0, 0.0)
    elif init_dist == "delta_180":
        p = np.exp(-0.5 * ((L - 180.0) / 4.0) ** 2)
    elif init_dist == "normal_180_30":
        p = np.exp(-0.5 * ((L - 180.0) / 30.0) ** 2)
    elif init_dist == "normal_180_15":
        p = np.exp(-0.5 * ((L - 180.0) / 15.0) ** 2)
    elif init_dist == "capped":
        p = np.exp(-0.5 * ((L - min(L_hi - 5.0, 110.0)) / 3.0) ** 2)
    elif init_dist == "normal_220_35":
        p = np.exp(-0.5 * ((L - 220.0) / 35.0) ** 2)
    else:
        raise ValueError(init_dist)
    p = p / (np.sum(p) * dL)

    h = h_fn(L)
    n_steps = int(round(t_end / dt))
    ts = np.zeros(n_steps + 1)
    S = np.zeros(n_steps + 1)
    S[0] = 1.0

    def build_A(v_val):
        # Advection-diffusion operator L_op acting on p (cell-centered FVM)
        # Flux F_{i+1/2} = v*p_upwind - D*(p_{i+1}-p_i)/dL
        # Zero flux at right face (i = n_grid - 1 -> i+1/2); absorbing (p=0) at left face (L=L_min)
        main = np.zeros(n_grid)
        sub = np.zeros(n_grid - 1)   # coefficient of p_{i-1} in row i
        sup = np.zeros(n_grid - 1)   # coefficient of p_{i+1} in row i
        diff = D_diff / (dL * dL)
        if v_val <= 0:
            # Left-moving: upwind for F_{i+1/2} is p_{i+1}, for F_{i-1/2} is p_i
            adv = -v_val / dL  # positive
            # Interior flux balance: -(F_{i+1/2} - F_{i-1/2})/dL
            main -= (adv + 2.0 * diff)
            main[-1] += diff  # zero diffusive flux at right boundary
            # Right face advective flux F_{N-1/2} = 0 (reflecting at L_max)
            main[-1] += 0.0
            sup += (adv + diff)
            sub += diff
            # Left boundary absorbing: F_{-1/2} = v*p_0 - D*(p_0 - 0)/(dL/2)
            main[0] -= diff  # extra dL/2 Dirichlet factor (2*D/dL^2 vs D/dL^2)
            # Right face is strictly reflecting (F_{N-1/2} = 0): already enforced by main[-1] += diff above
        else:
            adv = v_val / dL
            main -= (adv + 2.0 * diff)
            main[-1] += (adv + diff)  # reflecting at L_max
            sub += (adv + diff)
            sup += diff
            main[0] -= diff
        # Matrix for backward Euler: (I - dt*(L_op - diag(h))) p^{n+1} = p^n
        d0 = 1.0 - dt * (main - h)
        dl = -dt * sub
        du = -dt * sup
        return diags([dl, d0, du], [-1, 0, 1], format="csc")

    if v_time_fn is None:
        A = build_A(v_drift)
        for n in range(1, n_steps + 1):
            p = spsolve(A, p)
            p = np.maximum(p, 0.0)
            ts[n] = n * dt
            S[n] = float(np.sum(p) * dL)
    else:
        # Rebuild A every step (or every 10 steps — keep exact per step for small n_steps)
        for n in range(1, n_steps + 1):
            t_cur = (n - 0.5) * dt
            A = build_A(v_time_fn(t_cur))
            p = spsolve(A, p)
            p = np.maximum(p, 0.0)
            ts[n] = n * dt
            S[n] = float(np.sum(p) * dL)
    return ts, S


def fit_weibull_to_curve(ts, S):
    """Fit Weibull S(t) = exp(-(t/tau)^k) on S in [0.02, 0.98] via unweighted log(-log S)."""
    m = (S > 0.02) & (S < 0.98) & (ts > 0)
    if np.sum(m) < 5:
        return {"k": None, "tau": None}
    x = np.log(ts[m])
    y = np.log(-np.log(S[m]))
    k, b = np.polyfit(x, y, 1)
    tau = math.exp(-b / k)
    S_w = np.exp(-(ts[m] / tau) ** k)
    rmse = float(np.sqrt(np.mean((S_w - S[m]) ** 2)))
    return {"k": round(float(k), 3), "tau": round(float(tau), 1), "rmse_S": round(rmse, 4)}


def run_mc_jump_drift(M, seed, Re, h_fn, L_cap=None, v_up=0.075, lam_chip=0.0020,
                      mean_drop=65.0, L_min=30.0, L_max=300.0, dt=2.0, t_end=4000.0,
                      L_init=180.0, L_init_halfwidth=0.0):
    """Exact piecewise-deterministic drift + Poisson chipping jump process MC.

    Between chipping events, dL/dt = v_up (deterministic head growth).
    At rate lam_chip, tail chips off a length ~ Exp(mean_drop) (clipped to >=10).
    At each step, decay occurs with probability 1 - exp(-h(L)*dt) or if L < L_min.
    If L_cap is set, L is clamped to <= L_cap (modelling Wu & Song damping!).
    """
    rng = np.random.default_rng(seed)
    if L_init_halfwidth > 0:
        L = rng.uniform(L_init - L_init_halfwidth, L_init + L_init_halfwidth, size=M)
    else:
        L = np.full(M, L_init, dtype=float)
    if L_cap is not None:
        L = np.minimum(L, L_cap)
    alive = np.ones(M, dtype=bool)
    t_decay = np.full(M, np.inf)
    n_steps = int(round(t_end / dt))
    p_chip = 1.0 - math.exp(-lam_chip * dt)
    for step in range(1, n_steps + 1):
        idx = np.flatnonzero(alive)
        if len(idx) == 0:
            break
        t_now = step * dt
        # Deterministic growth
        L_i = L[idx] + v_up * dt
        if L_cap is not None:
            L_i = np.minimum(L_i, L_cap)
        else:
            L_i = np.minimum(L_i, L_max)
        # Poisson tail chipping
        chip_mask = rng.random(len(idx)) < p_chip
        if np.any(chip_mask):
            drops = np.maximum(rng.exponential(mean_drop, size=int(np.sum(chip_mask))), 10.0)
            L_i[chip_mask] -= drops
        L[idx] = L_i
        # Decay probability
        died = L_i <= L_min
        p_dec = 1.0 - np.exp(-h_fn(np.maximum(L_i, L_min)) * dt)
        died |= (rng.random(len(idx)) < p_dec)
        if np.any(died):
            dead_idx = idx[died]
            alive[dead_idx] = False
            t_decay[dead_idx] = t_now
    ts_grid = np.linspace(0.0, t_end, 401)
    S_grid = np.array([float(np.mean(t_decay > tg)) for tg in ts_grid])
    return ts_grid, S_grid, t_decay


def run_pde_and_mc_experiments(cal_L, fig1a):
    """Run PDE + MC experiments & full grid/dt/MC convergence checks."""
    # Extract calibrated S1 parameters (prefer_WS26)
    s1 = cal_L["prefer_WS26"]["S1_exp_deficit"]
    a, b, c, Ls = s1["a"], s1["b"], s1["c"], s1["Ls"]
    # Also note WS26 Fig 4b printed exp guide & XS22 short-band slope Ls_short
    Ls_short = cal_L["prefer_XS22"]["short_band_loglinear_L_le_75"]["Ls_short"]

    def make_h_fn(Re, tau_sat_override=None, Ls_override=None, model="S1"):
        if model == "S1":
            tau_sat = tau_sat_override if tau_sat_override is not None else math.exp(a + b * (Re - 655.0))
            Ls_u = Ls_override if Ls_override is not None else Ls
            def h(L):
                ln_t = math.log(tau_sat) - c * np.exp(-(L - 54.0) / Ls_u)
                return np.exp(-np.clip(ln_t, -2.0, 20.0))
            return h
        elif model == "hinge":
            s2 = cal_L["prefer_XS22"]["S2_hinge_linear"]
            tau_sat = tau_sat_override if tau_sat_override is not None else math.exp(s2["a"] + s2["b"] * (Re - 655.0))
            Lc = s2["Lc"]
            Ls_u = Ls_override if Ls_override is not None else s2["Ls"]
            def h(L):
                ln_t = math.log(tau_sat) - np.maximum(0.0, Lc - L) / Ls_u
                return np.exp(-np.clip(ln_t, -2.0, 20.0))
            return h

    # 1. PDE grid/dt convergence study at Re=620 (v=-0.093, D=0.3, L0 ~ U(120,240), hinge calibrated)
    # Using tau_sat(620) shifted to test exact PDE convergence independent of extrapolation!
    h_conv = make_h_fn(620, tau_sat_override=5000.0, model="hinge")
    conv_table = []
    ref_ts, ref_S = None, None
    for n_grid, dt in [(200, 2.0), (400, 1.0), (800, 0.5), (1600, 0.25)]:
        ts, S = solve_fp_survival(30.0, 280.0, n_grid, dt, 2500.0, -0.093, 0.3, h_conv, "uniform_120_240")
        w = fit_weibull_to_curve(ts, S)
        conv_table.append({"n_grid": n_grid, "dt": dt, "k": w["k"], "tau": w["tau"],
                           "ts": ts, "S": S})
    ts_ref, S_ref = conv_table[-1]["ts"], conv_table[-1]["S"]
    conv_out = []
    for row in conv_table:
        S_interp = np.interp(ts_ref, row["ts"], row["S"])
        linf = float(np.max(np.abs(S_interp - S_ref)))
        conv_out.append({"n_grid": row["n_grid"], "dt": row["dt"],
                         "k": row["k"], "tau": row["tau"], "Linf_vs_finest": round(linf, 6)})

    # 2. Regime A: Pure calibrated shrinking-band PDE (NO fitted parameters!)
    # Growth rates from Mukund Fig. 1: Re=600 -> -0.140, Re=619 -> -0.093, Re=638 -> -0.014
    # Interpolate Re=630 -> -0.047
    g_map = {600: -0.140, 620: -0.093, 630: -0.047}
    regime_A_pure_extrap = {}
    for Re_val in [600, 620, 630]:
        for init_d in ["uniform_120_240", "delta_180", "normal_180_15"]:
            h_f = make_h_fn(Re_val, model="S1")
            ts, S = solve_fp_survival(30.0, 280.0, 800, 0.5, 3500.0, g_map[Re_val], 0.3, h_f, init_d)
            w = fit_weibull_to_curve(ts, S)
            regime_A_pure_extrap[f"Re{Re_val}_{init_d}"] = {
                "v": g_map[Re_val], "tau_sat_extrap": round(1.0 / float(h_f(np.array([150.0]))[0]), 2),
                "k_eff": w["k"], "tau_eff": w["tau"],
            }

    # 3. Regime A2: What if tau_sat is buffered (say tau_sat = 1e4 so only length-collapse kills it,
    #    isolating pure geometric shrinkage k_eff!)? Also compare against Mukund Table 1!
    regime_A_pure_shrink = {}
    for Re_val in [600, 620, 630]:
        for init_d in ["uniform_120_240", "normal_180_15", "delta_180"]:
            h_f = make_h_fn(Re_val, tau_sat_override=1e5, model="hinge")
            ts, S = solve_fp_survival(30.0, 280.0, 800, 0.5, 4500.0, g_map[Re_val], 0.3, h_f, init_d)
            w = fit_weibull_to_curve(ts, S)
            # Also test with actual Mukund-level bulk delay + XS22 Ls_short=10.5
            regime_A_pure_shrink[f"Re{Re_val}_{init_d}"] = {
                "v": g_map[Re_val], "k_eff": w["k"], "tau_eff": w["tau"],
                "rmse_S": w.get("rmse_S"),
                "S_sample": {str(t_q): round(float(np.interp(t_q, ts, S)), 4) for t_q in [600, 1000, 1200, 1500, 2000, 2500]},
            }

    # 4. Compare pure shrinking + S1 hinge at calibrated D in {0.0, 0.3, 1.0, 3.0} for Re=620
    #    and test drift-speed proxy sensitivity (0.5x..2.0x of |g(620)|)
    diff_sens = {}
    for D_val in [0.0, 0.3, 1.0, 3.0]:
        h_f = make_h_fn(620, tau_sat_override=1e5, model="hinge")
        ts, S = solve_fp_survival(30.0, 280.0, 800, 0.5, 3500.0, -0.093, D_val, h_f, "uniform_120_240")
        w = fit_weibull_to_curve(ts, S)
        diff_sens[f"D_{D_val}"] = {"k_eff": w["k"], "tau_eff": w["tau"]}

    drift_sens = {}
    for mult in [0.5, 1.0, 1.5, 2.0]:
        v_m = -0.093 * mult
        h_f = make_h_fn(620, tau_sat_override=1e5, model="hinge")
        ts, S = solve_fp_survival(30.0, 280.0, 800, 0.5 / mult, 4500.0 / mult, v_m, 0.3, h_f, "uniform_120_240")
        w = fit_weibull_to_curve(ts, S)
        drift_sens[f"v_{mult}x"] = {"v": round(v_m, 4), "k_eff": w["k"], "tau_eff": w["tau"]}

    # Sweep tau_sat across [1e3, 1e4, 1e5, 1e6] under both S1 and S2_hinge at Re=620, D=0.3
    tau_sat_sweep = {}
    for m_lbl, m_key in [("S1", "S1"), ("S2_hinge", "hinge")]:
        rows_sw = {}
        for ts_v in [1e3, 1e4, 1e5, 1e6]:
            h_f = make_h_fn(620, tau_sat_override=ts_v, model=m_key)
            ts, S = solve_fp_survival(30.0, 280.0, 800, 0.5, 4000.0, -0.093, 0.3, h_f, "uniform_120_240")
            w = fit_weibull_to_curve(ts, S)
            rows_sw[f"tau_sat_{int(ts_v)}"] = {"k_eff": w["k"], "tau_eff": w["tau"]}
        tau_sat_sweep[m_lbl] = rows_sw

    # 5. Quantitative residual test on Mukund exp curves: fit (v_eff, tau_bulk) or (t_delay, Ls_eff)
    #    First test: with Mukund Fig. 1 v = g(Re) and Xu & Song Ls_eff=10..18, can shrinking + U(120,240)
    #    match k=5.9-9.5? Check ALSO with LSC slowing drift v(t) = -c*t (accelerating shrinkage as tip slows!)
    comp = DATA["mukund_2025_fig2"]["fig2b_exp_curves_complete"]
    accel_test = {}
    for Re_val, v_end, t_max in [(600, -0.25, 1600.0), (620, -0.20, 2000.0), (630, -0.15, 3200.0)]:
        h_f = make_h_fn(Re_val, tau_sat_override=1e5, model="hinge")
        ts, S = solve_fp_survival(30.0, 280.0, 800, 0.5, t_max, 0.0, 0.3, h_f, "uniform_120_240",
                                  v_time_fn=lambda t, ve=v_end, tm=t_max: ve * (t / tm))
        w = fit_weibull_to_curve(ts, S)
        accel_test[f"Re{Re_val}"] = {"k_eff": w["k"], "tau_eff": w["tau"], "v_end": v_end}

    # 6. Regime B: Length-capped (cap_L = 110) vs Undamped fluctuating band at Re = 640 & 655
    #    using exact piecewise-deterministic drift + Poisson chipping calibrated to WS26 Fig. 1(a)!
    mc_results = {}
    # Calibrate v_up, lam_chip, mean_drop from fig1a (Re=640)
    v_up_cal = fig1a["v_up_weighted_mean"]
    lam_cal = fig1a["lambda_chip_per_t"]
    drop_cal = fig1a["mean_drop_L"]
    for Re_val, tau_sat_val, t_end_val in [(640, 1160.0, 5000.0), (655, 14088.0, 40000.0)]:
        h_f = make_h_fn(Re_val, tau_sat_override=tau_sat_val, model="S1")
        # MC sample-size convergence check on Re=640 capped
        for label, cap in [("capped_110", 110.0), ("undamped", None)]:
            M_runs = 40000 if Re_val == 640 else 15000
            dt_mc = 2.0 if Re_val == 640 else 10.0
            ts_m, S_m, t_dec = run_mc_jump_drift(
                M_runs, 100 + Re_val, Re_val, h_f, L_cap=cap,
                v_up=v_up_cal, lam_chip=lam_cal, mean_drop=drop_cal,
                L_min=30.0, L_max=300.0, dt=dt_mc, t_end=t_end_val,
                L_init=110.0 if cap else 180.0,
            )
            # Fit Weibull on full curve and post-t0 (t0 = 1000 for 640, 2000 for 655)
            w_all = fit_weibull_to_curve(ts_m, S_m)
            t0_cut = 1000.0 if Re_val == 640 else 2000.0
            m_post = ts_m >= t0_cut
            S_post = S_m[m_post] / max(S_m[m_post][0], 1e-12)
            w_post = fit_weibull_to_curve(ts_m[m_post] - t0_cut, S_post)
            # Censored exponential MLE tau after t0
            u = t_dec[t_dec > t0_cut] - t0_cut
            r_ev = int(np.sum(u <= t_end_val - t0_cut))
            S_tot = float(np.sum(np.minimum(u, t_end_val - t0_cut)))
            tau_mle = S_tot / max(r_ev, 1)
            mc_results[f"Re{Re_val}_{label}"] = {
                "M": M_runs, "dt": dt_mc, "tau_sat_input": tau_sat_val,
                "k_all": w_all["k"], "tau_all": w_all["tau"],
                "k_post_t0": w_post["k"], "tau_post_t0": w_post["tau"],
                "tau_mle_post_t0": round(tau_mle, 1),
                "ratio_tau_mle_to_sat": round(tau_mle / tau_sat_val, 3),
                "frac_decayed": round(float(np.mean(np.isfinite(t_dec))), 4),
            }

    # Also run balanced-drift undamped Re=640 (matching Fig. 1(a) mean L=209, zero net drift)
    lam_bal = v_up_cal / drop_cal
    ts_b, S_b, td_b = run_mc_jump_drift(
        40000, 999, 640, make_h_fn(640, tau_sat_override=1160.0, model="S1"), L_cap=None,
        v_up=v_up_cal, lam_chip=lam_bal, mean_drop=drop_cal,
        L_min=30.0, L_max=300.0, dt=2.0, t_end=5000.0, L_init=209.0,
    )
    wb = fit_weibull_to_curve(ts_b, S_b)
    mp = ts_b >= 1000.0
    wb_p = fit_weibull_to_curve(ts_b[mp] - 1000.0, S_b[mp] / max(S_b[mp][0], 1e-12))
    ub = td_b[td_b > 1000.0] - 1000.0
    mc_results["Re640_undamped_balanced_drift"] = {
        "M": 40000, "dt": 2.0, "lam_chip_bal": round(lam_bal, 5), "tau_sat_input": 1160.0,
        "k_all": wb["k"], "tau_all": wb["tau"], "k_post_t0": wb_p["k"],
        "tau_mle_post_t0": round(float(np.sum(np.minimum(ub, 4000.0)) / max(np.sum(ub <= 4000.0), 1)), 1),
    }

    # MC convergence check at Re=640 undamped (M=5k, 20k, 80k) and dt convergence (dt=4, 2, 0.5)
    mc_conv = []
    h_640 = make_h_fn(640, tau_sat_override=1160.0, model="S1")
    for M_c in [5000, 20000, 80000]:
        ts_c, S_c, td_c = run_mc_jump_drift(M_c, 777, 640, h_640, L_cap=None,
                                            v_up=v_up_cal, lam_chip=lam_cal, mean_drop=drop_cal,
                                            dt=2.0, t_end=5000.0, L_init=180.0)
        w_c = fit_weibull_to_curve(ts_c, S_c)
        mc_conv.append({"M": M_c, "k_all": w_c["k"], "tau_all": w_c["tau"],
                        "mean_td_capped5k": round(float(np.mean(np.minimum(td_c, 5000.0))), 1)})

    mc_dt_conv = []
    for dt_c in [4.0, 2.0, 0.5]:
        ts_d, S_d, td_d = run_mc_jump_drift(20000, 777, 640, h_640, L_cap=None,
                                            v_up=v_up_cal, lam_chip=lam_cal, mean_drop=drop_cal,
                                            dt=dt_c, t_end=5000.0, L_init=180.0)
        mp_d = ts_d >= 1000.0
        wp_d = fit_weibull_to_curve(ts_d[mp_d] - 1000.0, S_d[mp_d] / max(S_d[mp_d][0], 1e-12))
        u_d = td_d[td_d > 1000.0] - 1000.0
        tau_mle_d = float(np.sum(np.minimum(u_d, 4000.0)) / max(np.sum(u_d <= 4000.0), 1))
        mc_dt_conv.append({"dt": dt_c, "M": 20000, "k_post_t0": wp_d["k"],
                           "tau_post_t0": wp_d["tau"], "tau_mle_post_t0": round(tau_mle_d, 1)})

    # 0. Strict mass-conservation check for reflecting right BC (h=0, D=3.0, v=-0.093)
    ts_mc0, S_mc0 = solve_fp_survival(30.0, 280.0, 800, 0.5, 500.0, -0.093, 3.0,
                                      lambda L: np.zeros_like(L), "uniform_120_240")
    assert float(np.max(S_mc0)) <= 1.0 + 1e-12, f"Mass created! max S = {np.max(S_mc0)}"
    mass_check = {"S_max": round(float(np.max(S_mc0)), 12), "S_at_500": round(float(S_mc0[-1]), 6)}

    # 1. Pure h=0 absorbing-wall transit control + exact analytical inverse-Gaussian benchmark
    wall_only = {}
    ig_bench = {}
    L0_u = np.linspace(120.0, 240.0, 2001)
    for Re_val in [600, 620, 630]:
        ts_w, S_w = solve_fp_survival(30.0, 280.0, 800, 0.5, 4500.0, g_map[Re_val], 0.3,
                                      lambda L: np.zeros_like(L), "uniform_120_240")
        ww = fit_weibull_to_curve(ts_w, S_w)
        wall_only[f"Re{Re_val}_h0_wall30"] = {"k_eff": ww["k"], "tau_eff": ww["tau"]}
        # Exact closed-form inverse-Gaussian integral over L0 ~ U(120, 240)
        t_col = np.maximum(ts_w, 1e-12)[:, None]
        d_row = (L0_u - 30.0)[None, :]
        sq = np.sqrt(2.0 * 0.3 * t_col)
        v_v = g_map[Re_val]
        S_ig = np.mean(np.clip(
            norm.cdf((d_row + v_v * t_col) / sq) -
            np.exp(np.clip((-v_v * d_row / 0.3) + log_ndtr((-d_row + v_v * t_col) / sq), -700.0, 50.0)),
            0.0, 1.0
        ), axis=1)
        w_ig = fit_weibull_to_curve(ts_w, S_ig)
        ig_bench[f"Re{Re_val}_D0.3"] = {
            "Linf_PDE_vs_exact_IG": round(float(np.max(np.abs(S_w - S_ig))), 5),
            "k_PDE": ww["k"], "k_exact_IG": w_ig["k"],
            "tau_PDE": ww["tau"], "tau_exact_IG": w_ig["tau"],
        }
    # Exact analytical D=0 uniform transit benchmark (strictly scale-invariant in |v|)
    # Sweep collapse threshold L_min in [0, 63.6]h under both log-log curve fit and exact continuous Weibull MLE
    t_u0 = np.linspace(0.0, 3500.0, 7001)
    S_u0 = np.clip((210.0 - 0.093 * t_u0) / 120.0, 0.0, 1.0)
    w_u0 = fit_weibull_to_curve(t_u0, S_u0)
    lmin_bounds = {}
    for Lmin_v in [0.0, 20.0, 30.0, 40.0, 54.0, 63.6]:
        a_u, b_u = 120.0 - Lmin_v, 240.0 - Lmin_v
        tg_u = np.linspace(0.0, 1.5 * b_u, 10000)
        Sg_u = np.clip((b_u - tg_u) / (b_u - a_u), 0.0, 1.0)
        w_ll = fit_weibull_to_curve(tg_u, Sg_u)
        E_lnT = (b_u * math.log(b_u) - a_u * math.log(a_u)) / (b_u - a_u) - 1.0 if a_u > 0 else math.log(b_u) - 1.0
        def _neg_w_mle(kv):
            if kv <= 0.1:
                return 1e12
            E_Tk = (b_u ** (kv + 1.0) - a_u ** (kv + 1.0)) / ((kv + 1.0) * (b_u - a_u))
            return -(math.log(kv) - math.log(E_Tk) + (kv - 1.0) * E_lnT - 1.0)
        k_mle_u = float(minimize(lambda z: _neg_w_mle(z[0]), [w_ll["k"]], method="Nelder-Mead",
                                 options={"xatol": 1e-10}).x[0])
        lmin_bounds[f"Lmin_{Lmin_v:g}h"] = {
            "k_loglog": w_ll["k"], "k_weibull_MLE": round(k_mle_u, 3),
        }
    ig_bench["D0_exact_uniform_transit"] = {
        "k_exact_scale_invariant": w_u0["k"],
        "universal_Lmin_sweep_U120_240": lmin_bounds,
    }

    return {
        "mass_conservation_check_h0_D3": mass_check,
        "pde_convergence": conv_out,
        "exact_analytical_IG_benchmark_h0": ig_bench,
        "regime_A_pure_extrap": regime_A_pure_extrap,
        "regime_A_pure_shrink_high_tausat": regime_A_pure_shrink,
        "pure_h0_absorbing_wall_control": wall_only,
        "diffusion_sensitivity_Re620": diff_sens,
        "drift_speed_proxy_sensitivity_Re620": drift_sens,
        "tau_sat_sweep_S1_vs_S2_Re620": tau_sat_sweep,
        "accelerating_shrinkage_test": accel_test,
        "mc_capped_vs_undamped": mc_results,
        "mc_convergence_Re640_undamped": mc_conv,
        "mc_dt_convergence_Re640_undamped": mc_dt_conv,
    }


def make_figure(cal_L, muk, pde_mc):
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))

    # Panel (a): Length-dependent tau(L, Re) calibration
    ax = axes[0, 0]
    s1 = cal_L["prefer_WS26"]["S1_exp_deficit"]
    L_grid = np.linspace(30, 170, 200)
    colors = {640: "#333333", 650: "#17becf", 655: "#1f77b4", 660: "#d62728", 665: "#9467bd", 670: "#2ca02c", 675: "#8c564b"}
    for p in DATA["xu_song_2022_fig4"]["points"]:
        c = colors.get(p["Re_nom"], "gray")
        ax.errorbar(p["L"], p["tau"], yerr=[[p["tau"] - p["ci95_lo"]], [p["ci95_hi"] - p["tau"]]],
                    fmt="s", ms=5, color=c, alpha=0.8, capsize=2, label=f"XS22 Re={p['Re_nom']}" if p["L"] in (38, 69) and p["Re_nom"] in (650, 665, 670, 675) else None)
    for p in DATA["wu_song_2026_fig3b"]["points"]:
        c = colors.get(p["Re"], "gray")
        ax.errorbar(p["L"], p["tau"], yerr=[[p["tau"] - p["ci95_lo"]], [p["ci95_hi"] - p["tau"]]],
                    fmt="o", ms=5, color=c, capsize=2, label=f"WS26 Re={p['Re']}" if p["L"] > 135 or (p["Re"] == 640 and p["L"] > 150) else None)
    for Re_c in [640, 655, 660]:
        pred = np.exp(s1["a"] + s1["b"] * (Re_c - 655.0) - s1["c"] * np.exp(-(L_grid - 54.0) / s1["Ls"]))
        ax.plot(L_grid, pred, "--", color=colors[Re_c], lw=1.4, alpha=0.85)
    ax.set_yscale("log")
    ax.set_xlabel("Band length $L / h$")
    ax.set_ylabel("Mean lifetime $\\tau$ ($h/U_c$)")
    ax.set_title("(a) Calibrated $\\tau(L, Re)$ (XS22 + WS26)")
    ax.legend(fontsize=7, ncol=2, loc="lower right")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (b): Mukund et al. (2025) Fig 2(b) survival curves vs M2 (delayed-exp), M3 (Weibull), M4 (Gompertz)
    ax = axes[0, 1]
    t_dense = np.linspace(0, 3100, 400)
    col_r = {"Exp_Re600": "#1f77b4", "Exp_Re620": "#ff7f0e", "Exp_Re630": "#d62728"}
    for name, lbl in [("Exp_Re600", "Re=600"), ("Exp_Re620", "Re=620"), ("Exp_Re630", "Re=630")]:
        d = muk[name]
        t_o, S_o = np.array(d["t_obs"]), np.array(d["S_obs"])
        ax.semilogy(t_o, S_o, "o", color=col_r[name], ms=5, label=f"Mukund {lbl}")
        # M3 Weibull
        k_w, tau_w = d["models"]["M3_weibull"]["params"]
        ax.semilogy(t_dense, np.exp(-(t_dense / tau_w) ** k_w), "-", color=col_r[name], lw=1.5, alpha=0.9)
        # M4 Gompertz
        ln_h0, al = d["models"]["M4_gompertz"]["params"]
        ax.semilogy(t_dense, np.exp(-(np.exp(ln_h0) / al) * np.expm1(np.minimum(al * t_dense, 40.0))),
                    "--", color=col_r[name], lw=1.4, alpha=0.8)
        # M2 Delayed-exp (only show for 630 to keep readable)
        if name == "Exp_Re630":
            t0_m = d["models"]["M2b_delayed_exp_tau280"]["params"][0]
            ax.semilogy(t_dense, np.exp(-np.maximum(t_dense - t0_m, 0.0) / 280.0), ":", color="k", lw=1.8,
                        label="Delayed-exp ($\\tau=280$)")
    ax.set_ylim(5e-3, 1.15)
    ax.set_xlim(0, 3100)
    ax.set_xlabel("$t - t_0$ ($h/U_c$)")
    ax.set_ylabel("Survival probability $S(t)$")
    ax.set_title("(b) Mukund Fig. 2(b): Weibull (solid) vs Gompertz (dashed)")
    ax.legend(fontsize=7.5, loc="lower left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (c): Empirical discrete hazard h(t) (log scale) — step vs exponential growth!
    ax = axes[1, 0]
    for name, lbl in [("Exp_Re600", "Re=600"), ("Exp_Re620", "Re=620"), ("Exp_Re630", "Re=630")]:
        d = muk[name]
        hz = d["discrete_hazard"]
        tm = np.array([z["t_mid"] for z in hz])
        hv = np.array([z["h"] for z in hz])
        ax.semilogy(tm, hv, "o-", color=col_r[name], ms=5, lw=1.3, label=f"Empirical {lbl}")
        ln_h0, al = d["models"]["M4_gompertz"]["params"]
        ax.semilogy(tm, np.exp(ln_h0 + al * tm), "--", color=col_r[name], lw=1.0, alpha=0.7)
    ax.axhline(1.0 / 280.0, color="k", ls=":", lw=1.4, label="WS25 Re=630 $1/\\tau=1/280$")
    ax.set_xlabel("$t - t_0$ ($h/U_c$)")
    ax.set_ylabel("Hazard rate $h(t) = -\\mathrm{d}\\ln S / \\mathrm{d}t$")
    ax.set_title("(c) Empirical hazard rises sharply (not constant step)")
    ax.legend(fontsize=7.5, loc="lower right")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (d): Pure shrinking-band Fokker-Planck PDE survival vs Mukund Table 1 k_eff
    ax = axes[1, 1]
    Res = [600, 620, 630]
    k_muk = [5.9, 9.5, 8.1]
    k_u = [pde_mc["regime_A_pure_shrink_high_tausat"][f"Re{r}_uniform_120_240"]["k_eff"] for r in Res]
    k_n = [pde_mc["regime_A_pure_shrink_high_tausat"][f"Re{r}_normal_180_15"]["k_eff"] for r in Res]
    k_d = [pde_mc["regime_A_pure_shrink_high_tausat"][f"Re{r}_delta_180"]["k_eff"] for r in Res]
    k_ac = [pde_mc["accelerating_shrinkage_test"][f"Re{r}"]["k_eff"] for r in Res]
    ax.plot(Res, k_muk, "ko-", ms=8, lw=2, label="Mukund Table 1 (exp)")
    ax.plot(Res, k_u, "s--", lw=1.5, label="PDE const-$v$, $L_0\\sim U(120,240)$")
    ax.plot(Res, k_n, "^--", lw=1.5, label="PDE const-$v$, $L_0\\sim N(180,15^2)$")
    ax.plot(Res, k_d, "d:", lw=1.5, label="PDE const-$v$, $L_0=180$")
    ax.plot(Res, k_ac, "v-.", lw=1.5, label="PDE slowing tip $v(t)=-v_e t/T$")
    ax.axhline(1.0, color="gray", ls=":", lw=1.2, label="Memoryless ($k=1$)")
    ax.set_xlabel("$Re$")
    ax.set_ylabel("Weibull shape $k$")
    ax.set_title("(d) Buffered-PDE $k_{\\mathrm{eff}}$ vs Mukund Table 1")
    ax.set_ylim(0, max(max(k_d), 14) * 1.1)
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(True, alpha=0.25)

    plt.tight_layout()
    plt.savefig(HERE / "fig_aging_analysis.png", dpi=150)
    plt.close()


def main():
    print("1. Fitting tau(L, Re)...")
    cal_L = fit_tau_L_Re()
    print("   WS26-pref S1:", cal_L["prefer_WS26"]["S1_exp_deficit"])
    print("   XS22-pref S1:", cal_L["prefer_XS22"]["S1_exp_deficit"])
    print("   XS22-pref S2:", cal_L["prefer_XS22"]["S2_hinge_linear"])
    print("   XS22 short-band (L<=75):", cal_L["prefer_XS22"]["short_band_loglinear_L_le_75"])
    print("   Extrap tau_sat(Re) [WS26-pref]:", cal_L["prefer_WS26"]["extrapolation_tau"])

    print("\n2. Testing Wu & Song (2026) post-t0 survival curves for Weibull k != 1 (exact event times)...")
    ws_w = test_wu_song_weibull()
    for k, v in ws_w.items():
        if k == "pooled_common_k":
            print(f"   POOLED ({v['total_r']}/{v['total_Ns']}): k_hat={v['k_hat']:.3f} CI95={v['k_ci95_profile']} p(k=1)={v['p_common_k_vs_1']:.4f} | 6-dof LRT={v['global_6dof_LRT']} p={v['global_6dof_p']:.4f}")
        elif k == "Re670_L110_incl_26th_marker_sensitivity":
            print(f"   Re670_L110 (incl. 26th marker, T={v['T_cut']:.0f}, r={v['r']}): tau_exp={v['tau_exp']:.1f} k_hat={v['k_hat']:.3f} p(k=1)={v['p_val_vs_k1']:.4f}")
        elif k == "finite_sample_typeI_bootstrap_k1":
            print("   Finite-sample Type-I bootstrap (B=4000):", {kk: (vv["p_boot_vs_k1"], vv["crit95_LRT"]) for kk, vv in v.items()})
        else:
            print(f"   {k:11s}: Ns={v['Ns_exact']:2d} r={v['r_exact']:2d} tau_exp={v['tau_exp']:7.1f} (pub={v['tau_pub_fig']:7.1f}, {v['tau_rel_err_pct']:+.2f}%) k_hat={v['k_hat']:.3f} CI95={v['k_ci95_profile']} p(k=1)={v['p_val_vs_k1']:.4f}")

    print("\n3. Comparing survival models on Mukund et al. (2025) Fig. 2(b,c)...")
    muk = analyze_mukund_survival_models()
    for name, d in muk.items():
        print(f"   [{name}, N={d['N_eff']}, h_ratio={d['hazard_ratio_last_to_first_active']}x]")
        for mname, m in d["models"].items():
            print(f"     {mname:24s}: G2={m['G2_deviance']:7.2f} (dof={m['dof_full']:2d}, p={m['p_G2_full']:.4f}) dAICc={m['dAICc']:6.2f} max|dS|={m['max_abs_dS']:.4f} params={[round(x,4) for x in m['params']]}")
        mg = d["models"]["M4_gompertz"]
        print(f"     -> M4 Gompertz implied: alpha={mg['alpha']:.5f}/t, t_med={mg['t_median_implied']}, k_eff={mg['k_eff_at_median']}")

    print("\n4. Calibrating Fig. 1(a) L(t) at Re=640...")
    fig1a = calibrate_L_dynamics_fig1a()
    print("  ", fig1a)

    print("\n5. Running Fokker-Planck PDE & chipping-jump MC...")
    pde_mc = run_pde_and_mc_experiments(cal_L, fig1a)
    print("   Mass conservation check (h=0, D=3.0):", pde_mc["mass_conservation_check_h0_D3"])
    print("   PDE convergence:", pde_mc["pde_convergence"])
    print("   Pure h=0 absorbing-wall control:", pde_mc["pure_h0_absorbing_wall_control"])
    print("   Step-quantum & 1-bin shift sensitivity:")
    for nm in ("Exp_Re600", "Exp_Re620", "Exp_Re630"):
        print(f"     {nm}:", muk[nm]["step_quantum_and_shift_sensitivity"])
    print("   Regime A (pure extrap tau_sat):", pde_mc["regime_A_pure_extrap"])
    print("   Regime A (high tau_sat, pure shrink):", {k: (v["k_eff"], v["tau_eff"]) for k, v in pde_mc["regime_A_pure_shrink_high_tausat"].items()})
    print("   Diffusion sensitivity Re=620:", pde_mc["diffusion_sensitivity_Re620"])
    print("   Accelerating shrinkage test:", pde_mc["accelerating_shrinkage_test"])
    print("   MC capped vs undamped:", pde_mc["mc_capped_vs_undamped"])
    print("   MC convergence (M):", pde_mc["mc_convergence_Re640_undamped"])
    print("   MC convergence (dt):", pde_mc["mc_dt_convergence_Re640_undamped"])

    # Diagnostic audit showing why phenomenological Gompertz |g(Re)|/alpha CANNOT be
    # matched to a single DNS hazard length (claim withdrawn):
    #   (1) S1 saturating DNS model has no single hazard length: Ls_eff(L) spans ~4h (L=38)
    #       to ~11.4-11.6h (L=54) to ~336-490h (L=110) and >600h in the 120-240h experimental start range;
    #   (2) Different DNS parameterizations span 6.7-7.1h (S2 hinge below Lc~62-64h), 8.0-8.6h
    #       (short-band log-linear L<=75h), and 15.0-16.5h (S1 saturation e-folding scale, not hazard length);
    #   (3) Mukund et al. (2025) Fig. 1 growth rate g(Re) is an ensemble average of total turbulent
    #       length including shed pieces and new fractured stripes (Methods p. 8), not a single stripe's
    #       constant shrink velocity.
    gomp_diag = {
        "claim_status": "withdrawn_no_single_hazard_length_match",
        "dns_length_scale_summary": {
            "S1_prefer_WS26_Ls_param": cal_L["prefer_WS26"]["S1_exp_deficit"]["Ls"],
            "S1_prefer_XS22_Ls_param": cal_L["prefer_XS22"]["S1_exp_deficit"]["Ls"],
            "S1_prefer_WS26_Ls_eff_by_L": cal_L["prefer_WS26"]["S1_exp_deficit"]["Ls_eff_by_L"],
            "S1_prefer_XS22_Ls_eff_by_L": cal_L["prefer_XS22"]["S1_exp_deficit"]["Ls_eff_by_L"],
            "S2_hinge_prefer_WS26_Ls_below_Lc": cal_L["prefer_WS26"]["S2_hinge_linear"]["Ls"],
            "S2_hinge_prefer_XS22_Ls_below_Lc": cal_L["prefer_XS22"]["S2_hinge_linear"]["Ls"],
            "short_band_L_le_75_prefer_WS26_Ls": cal_L["prefer_WS26"]["short_band_loglinear_L_le_75"]["Ls_short"],
            "short_band_L_le_75_prefer_XS22_Ls": cal_L["prefer_XS22"]["short_band_loglinear_L_le_75"]["Ls_short"],
        },
        "mukund_phenomenological_gompertz_alpha": {
            name: {
                "alpha_fit_Nw": round(muk[name]["models"]["M4_gompertz"]["alpha"], 5),
                "se_alpha_quasi_Nw": round(muk[name]["models"]["M4_gompertz"]["se_alpha_quasi"], 5),
                "alpha_fit_Ns": round(muk[name]["step_quantum_and_shift_sensitivity"]["at_Ns_M4_alpha"], 5),
                "se_alpha_quasi_Ns": round(muk[name]["step_quantum_and_shift_sensitivity"]["at_Ns_M4_se_alpha_quasi"], 5),
                "g_fig1_ensemble_total_length_rate": g_val,
                "caveat": "Mukund Fig. 1 g(Re) is an ensemble-averaged total turbulent length rate including shed pieces and new stripes (Methods p. 8), not one stripe's shrink speed.",
            }
            for name, g_val in [("Exp_Re600", -0.140), ("Exp_Re620", -0.093), ("Exp_Re630", -0.047)]
        },
    }
    print("\n6. DNS length-scale spread vs Mukund phenomenological Gompertz alpha (agreement claim withdrawn):")
    print("   S1 Ls_eff(L) [WS26]:", gomp_diag["dns_length_scale_summary"]["S1_prefer_WS26_Ls_eff_by_L"])
    print("   S1 Ls_eff(L) [XS22]:", gomp_diag["dns_length_scale_summary"]["S1_prefer_XS22_Ls_eff_by_L"])

    out = {
        "tau_L_Re_calibration": cal_L,
        "wu_song_2026_weibull_tests": ws_w,
        "mukund_2025_model_comparison": muk,
        "fig1a_L_dynamics_Re640": fig1a,
        "pde_and_mc": pde_mc,
        "dns_hazard_length_vs_gompertz_diagnostic": gomp_diag,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    make_figure(cal_L, muk, pde_mc)
    print(f"\nSaved {OUT_JSON} and fig_aging_analysis.png")


if __name__ == "__main__":
    main()
