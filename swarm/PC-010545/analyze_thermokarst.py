#!/usr/bin/env python3
"""
PC-010545: Do abrupt thermokarst lake changes produce a pan-Arctic hydrological transition?

Reproducible analysis script covering:
  1. Empirical pan-Arctic synchrony, Cox-process overdispersion, heavy-tail area weighting,
     and cross-region sign-cancellation audit (Chen 2023, Nitze 2018, Nitze 2020, Webb 2026).
  2. Exact analytical theorems and numerical cross-checks:
       - Thm 1: Convolution smoothing & DKW finite-size bound with heavy-tailed weights (N_eff).
       - Thm 2: Survival-hazard cliff PDE/integral under warming pathway T(t) (Damkohler scaling).
       - Thm 3: Cox-process shock finite-variance saturation & transient-vs-window scaling.
       - Thm 4: Branching-process cascade cutoff & Reinken (2026) Eq. (C2) exact moment-closure
                invariant verified against a Fokker-Planck finite-volume PDE solver and Monte Carlo.
  3. Calibrated multi-region pan-Arctic ensemble simulations extending Reinken (2026) TLM
     across Nitze (2018) T1-T4 transects and Chen (2023) size classes under Scenarios 0-4,
     including 2D phase diagrams for slope amplification R(w=0.5 C) >= 2, 3, 5.
  4. Full convergence tables (with one refinement beyond the relied-on setting),
     limiting-case tests, and observational step-detectability power analysis.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analyze_thermokarst.py
"""
import json
import math
import os
import time
import numpy as np
from scipy import stats, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUTDIR = os.path.dirname(os.path.abspath(__file__))
DATA = json.load(open(os.path.join(OUTDIR, "empirical_data.json")))
RNG_SEED = 20261225


# ---------------------------------------------------------------------------
# Utility: Slope amplification metric R(w)
# ---------------------------------------------------------------------------
def slope_amplification(T, A, w=0.5):
    """
    Compute R(w) = max_T |(A(T+w)-A(T))/w| / |(A(T1)-A(T0))/(T1-T0)|
    and R_gross(w) normalized by mean(|dA/dT|) on uniform grid T.
    Also return location T_star of maximum |A(T+w)-A(T)|/w and max local drop.
    """
    T = np.asarray(T, dtype=float)
    A = np.asarray(A, dtype=float)
    dT_tot = T[-1] - T[0]
    net_rate = abs(A[-1] - A[0]) / dT_tot
    if net_rate == 0.0:
        return {"R_w": np.nan, "max_rate": 0.0, "net_rate": 0.0, "T_star": np.nan, "max_drop_frac": 0.0}
    dt_grid = T[1] - T[0]
    k = max(1, int(round(w / dt_grid)))
    w_eff = T[k:] - T[:-k]
    rates = np.abs(A[k:] - A[:-k]) / w_eff
    idx = int(np.argmax(rates))
    drops = (A[:-k] - A[k:]) / A[0] if A[0] > 0 else np.zeros_like(rates)
    dAdT = np.gradient(A, T)
    gross_rate = np.trapezoid(np.abs(dAdT), T) / dT_tot
    return {
        "R_w": float(rates[idx] / net_rate),
        "R_w_gross": float(rates[idx] / gross_rate) if gross_rate > 0 else np.nan,
        "max_rate": float(rates[idx]),
        "net_rate": float(net_rate),
        "gross_rate": float(gross_rate),
        "T_star": float(0.5 * (T[idx] + T[idx + k])),
        "max_drop_frac": float(np.max(drops)),
        "w_eff": float(w_eff[idx]),
    }


def slope_amplification_batch(T, A_batch, w=0.5):
    """Vectorized R(w) for array A_batch of shape (M, n_T)."""
    dt_grid = T[1] - T[0]
    k = max(1, int(round(w / dt_grid)))
    w_eff = T[k] - T[0]
    rates = np.abs(A_batch[:, k:] - A_batch[:, :-k]) / w_eff
    max_rate = np.max(rates, axis=1)
    net_rate = np.abs(A_batch[:, -1] - A_batch[:, 0]) / (T[-1] - T[0])
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(net_rate > 1e-12, max_rate / net_rate, np.nan)
    return R, max_rate, net_rate


# ---------------------------------------------------------------------------
# Pillar 1: Empirical Synchrony, Overdispersion & Sign-Cancellation Audit
# ---------------------------------------------------------------------------
def pillar1_empirical_audit():
    res = {}
    c = DATA["chen_2023"]
    ann = c["annual_2001_2020"]
    n = ann["n_years"]
    mu = ann["mean_count"]
    s = ann["sd_count"]
    b = ann["linear_slope_per_yr"]

    # Check OLS consistency against Chen 2023 reported p=0.08
    Sxx = n * (n**2 - 1) / 12.0  # sum (t - tbar)^2
    SST = (n - 1) * s**2
    SSR_reg = b**2 * Sxx
    SSE = SST - SSR_reg
    s_res_df18 = math.sqrt(SSE / (n - 2))
    se_b = s_res_df18 / math.sqrt(Sxx)
    t_stat = b / se_b
    p_recomp = float(2.0 * stats.t.sf(abs(t_stat), df=n - 2))

    # Cox-process overdispersion (Law of Total Variance: Var(D) = E[Lambda] + Var(Lambda))
    fano_raw = (s**2) / mu
    var_res_df18 = SSE / (n - 2)
    fano_detrended = var_res_df18 / mu
    cv_raw = s / mu
    cv_shock_raw = math.sqrt(max(0.0, s**2 - mu)) / mu
    cv_shock_det = math.sqrt(max(0.0, var_res_df18 - mu)) / mu
    # Check ddof=0 sensitivity
    var_res_ddof0 = ((n * s**2) - SSR_reg) / n
    fano_det_ddof0 = var_res_ddof0 / mu
    cv_shock_det_ddof0 = math.sqrt(max(0.0, var_res_ddof0 - mu)) / mu

    # Exact chi-square 95% CI for residual variance (under approx Gaussian errors, df=18)
    chi_lo = stats.chi2.ppf(0.025, df=n - 2)
    chi_hi = stats.chi2.ppf(0.975, df=n - 2)
    var_ci_lo = SSE / chi_hi
    var_ci_hi = SSE / chi_lo
    cv_shock_ci = [
        math.sqrt(max(0.0, var_ci_lo - mu)) / mu,
        math.sqrt(max(0.0, var_ci_hi - mu)) / mu,
    ]
    fano_ci = [var_ci_lo / mu, var_ci_hi / mu]

    # Sensitivity to unmodeled Landsat coverage variation (CV_cov in 0, 5%, 10%, 15%)
    cov_sens = {}
    for cv_cov in [0.0, 0.05, 0.10, 0.15]:
        v_rem = max(0.0, var_res_df18 - mu - (cv_cov * mu) ** 2)
        cov_sens[f"cv_cov_{int(cv_cov*100)}pct"] = math.sqrt(v_rem) / mu

    # Check if only the ~50% thermokarst subset fluctuates independently
    # Var(D_TK + D_nonTK) = Var(D_TK) + Var(D_nonTK); upper bound if nonTK is Poisson-like
    cv_shock_tk_upper = math.sqrt(max(0.0, var_res_df18 - mu)) / (0.5 * mu)

    # Size-class lower bound on heavy-tail variance inflation (Cauchy-Schwarz)
    sc = c["size_classes"]
    p_sc = np.array([sc["small_1_10_ha"]["count_share"],
                     sc["medium_10_100_ha"]["count_share"],
                     sc["large_gt_100_ha"]["count_share"]])
    w_sc = np.array([sc["small_1_10_ha"]["area_share"],
                     sc["medium_10_100_ha"]["area_share"],
                     sc["large_gt_100_ha"]["area_share"]])
    inflation_lb = float(np.sum(w_sc**2 / p_sc))
    N_eff_ub_chen = c["total_lakes_gt_1ha"] / inflation_lb
    baseline_lambda_2001_2020 = c["drained_2001_2020"] / (c["total_lakes_gt_1ha"] * n)

    # Power-law scaling of size-class hazard h(a) ~ a^(-beta)
    # Approximate geometric midpoints: 3 ha, 31.6 ha, 300 ha
    a_mid = np.array([3.16, 31.6, 300.0])
    h_20yr = np.array([sc["small_1_10_ha"]["lake_wise_density_1984_2020"],
                       sc["medium_10_100_ha"]["lake_wise_density_1984_2020"],
                       sc["large_gt_100_ha"]["lake_wise_density_1984_2020"]])
    beta_slope, _, _, _, _ = stats.linregress(np.log(a_mid), np.log(h_20yr))

    res["chen_2023"] = {
        "Sxx": Sxx,
        "s_res_df18": s_res_df18,
        "se_b": se_b,
        "t_stat": t_stat,
        "p_recomputed": p_recomp,
        "p_reported": ann["linear_slope_p_reported"],
        "poisson_sd": math.sqrt(mu),
        "poisson_cv": 1.0 / math.sqrt(mu),
        "fano_raw": fano_raw,
        "fano_detrended_df18": fano_detrended,
        "fano_detrended_ci95": fano_ci,
        "fano_detrended_ddof0": fano_det_ddof0,
        "cv_raw": cv_raw,
        "cv_shock_raw": cv_shock_raw,
        "cv_shock_detrended_df18": cv_shock_det,
        "cv_shock_detrended_ci95": cv_shock_ci,
        "cv_shock_detrended_ddof0": cv_shock_det_ddof0,
        "cv_shock_if_tk_half_uncorrelated_ub": cv_shock_tk_upper,
        "coverage_artifact_sensitivity": cov_sens,
        "baseline_lambda_yr_2001_2020": baseline_lambda_2001_2020,
        "baseline_lambda_yr_1984_2020_reported_density": sc["overall_lake_wise_density_1984_2020"] / 37.0,
        "size_tail_inflation_lower_bound": inflation_lb,
        "N_eff_upper_bound_if_independent": N_eff_ub_chen,
        "hazard_size_exponent_beta": float(-beta_slope),
    }

    # Nitze 2020 NW Alaska burst & minimum regional CV lemma
    n20 = DATA["nitze_2020"]
    # Baseline 1999-2014 (16 yr) mean = 192 / 10.9 = 17.61 lakes/yr -> 0.382%/yr
    base_count_n20 = n20["drained_count_2018"] / n20["factor_vs_1999_2014_count"]
    base_rate_n20 = base_count_n20 / n20["n_lakes_gt_1ha"]
    # Minimum possible sample CV of 17 years (16 baseline mean=1, plus 1 year at M=10.9)
    M_cnt = n20["factor_vs_1999_2014_count"]
    T_base = 16
    r_mean_17 = (T_base * 1.0 + M_cnt) / (T_base + 1)
    var_min_17 = (T_base * (1.0 - r_mean_17) ** 2 + (M_cnt - r_mean_17) ** 2) / T_base
    cv_reg_min_cnt = math.sqrt(var_min_17) / r_mean_17

    M_area = n20["factor_vs_1999_2014_area"]
    r_mean_17a = (T_base * 1.0 + M_area) / (T_base + 1)
    var_min_17a = (T_base * (1.0 - r_mean_17a) ** 2 + (M_area - r_mean_17a) ** 2) / T_base
    cv_reg_min_area = math.sqrt(var_min_17a) / r_mean_17a

    # Implied K_eff and pairwise correlation rho_bar across range of CV_reg
    K_eff_table = {}
    for label, cv_r in [("low_0.5", 0.5), ("mod_1.0", 1.0), ("n20_area_min", cv_reg_min_area), ("n20_count_min", cv_reg_min_cnt), ("high_2.0", 2.0)]:
        K_eff_table[label] = {
            "cv_reg": float(cv_r),
            "K_eff_from_detrended_cv": float((cv_r / cv_shock_det) ** 2),
            "rho_bar_implied": float((cv_shock_det / cv_r) ** 2),
            "K_eff_if_tk_only_ub": float((cv_r / cv_shock_tk_upper) ** 2),
        }

    # Heavy-tail concentration in Nitze 2020 Table 2
    t2_loss = np.array(n20["top10_2017_2018_loss_ha"])
    t2_tot = n20["drained_area_loss_2018_ha"]
    # Lower bound on sum(a_i^2) using top 10 + uniform remainder across 182 lakes
    rem_182 = t2_tot - np.sum(t2_loss)
    sum_sq_lb = float(np.sum(t2_loss**2) + 182 * (rem_182 / 182.0) ** 2)
    N_eff_ub_n20 = float((t2_tot**2) / sum_sq_lb)
    # Upper bound on sum(a_i^2) if remaining lakes are <= min(top10)=23.2 ha
    n_max_rem = int(rem_182 // t2_loss[-1])
    leftover = rem_182 - n_max_rem * t2_loss[-1]
    sum_sq_ub = float(np.sum(t2_loss**2) + n_max_rem * t2_loss[-1]**2 + leftover**2)
    N_eff_lb_n20 = float((t2_tot**2) / sum_sq_ub)
    # Thermokarst-only (excluding lagoon index 1 = 258.8 ha)
    t2_tk_top4 = float(t2_loss[0] + t2_loss[2] + t2_loss[3] + t2_loss[4])
    res["nitze_2020"] = {
        "base_count_1999_2014_per_yr": base_count_n20,
        "base_lake_wise_rate_per_yr": base_rate_n20,
        "burst_2018_lake_wise_rate": n20["drained_count_2018"] / n20["n_lakes_gt_1ha"],
        "cv_reg_min_count_17yr": cv_reg_min_cnt,
        "cv_reg_min_area_17yr": cv_reg_min_area,
        "K_eff_implied": K_eff_table,
        "top5_loss_ha": float(np.sum(t2_loss[:5])),
        "top5_share_of_1622ha": float(np.sum(t2_loss[:5]) / t2_tot),
        "top4_tk_loss_ha": t2_tk_top4,
        "top10_loss_ha": float(np.sum(t2_loss)),
        "top10_share_of_1622ha": float(np.sum(t2_loss) / t2_tot),
        "N_eff_bounds_192_drained_lakes": [N_eff_lb_n20, N_eff_ub_n20],
        "implied_2017_total_lake_area_km2": n20["total_net_loss_2018_ha"] / (n20["total_net_loss_2018_pct"] / 100.0) / 100.0,
        "top10_1999_2014_sum_ha": float(np.sum(n20["top10_1999_2014_loss_ha"])),
    }

    # Nitze 2018 Table 1 sign-cancellation and gross-to-net turnover
    tr = DATA["nitze_2018"]["transects"]
    def cancel_metrics(subset_keys):
        nets, growths, losses, areas = [], [], [], []
        for tname, td in tr.items():
            for sk in subset_keys:
                nets.append(td[sk]["net_km2"])
                growths.append(td[sk]["growth_km2"])
                losses.append(td[sk]["loss_km2"])
                areas.append(td[sk]["area_2014_km2"])
        nets = np.array(nets)
        tot_net = float(np.sum(nets))
        sum_abs = float(np.sum(np.abs(nets)))
        tot_g = float(np.sum(growths))
        tot_l = float(np.sum(losses))
        tot_a = float(np.sum(areas))
        return {
            "total_area_2014_km2": tot_a,
            "total_net_km2": tot_net,
            "total_net_pct_of_2014": 100.0 * tot_net / tot_a,
            "sum_abs_net_km2": sum_abs,
            "sign_cancellation_ratio": abs(tot_net) / sum_abs if sum_abs > 0 else np.nan,
            "gross_growth_km2": tot_g,
            "gross_loss_km2": tot_l,
            "gross_turnover_km2": tot_g + tot_l,
            "turnover_to_net_ratio": (tot_g + tot_l) / abs(tot_net) if tot_net != 0 else np.nan,
            "annual_loss_rate_pct": 100.0 * (tot_l / tot_a) / 15.0,
            "annual_growth_rate_pct": 100.0 * (tot_g / tot_a) / 15.0,
            "annual_net_rate_pct": 100.0 * (tot_net / tot_a) / 15.0,
        }

    res["nitze_2018"] = {
        "all_transects_overall": cancel_metrics(["overall"]),
        "high_and_med_ice_all_transects": cancel_metrics(["High_ice", "Med_ice"]),
        "permafrost_zones_C_D_S_I": cancel_metrics(["C", "D", "S", "I"]),
        "per_transect_net_pct": {k: v["overall"]["net_pct"] for k, v in tr.items()},
        "per_transect_high_med_ice_share": {
            k: float((v["High_ice"]["area_2014_km2"] + v["Med_ice"]["area_2014_km2"]) / v["overall"]["area_2014_km2"])
            for k, v in tr.items()
        },
        "total_lakes_4transects": int(sum(v["overall"]["n_lakes"] for v in tr.values())),
    }

    # Check Webb 2026 detection floor
    res["webb_2026"] = DATA["webb_2026"]["domain_cv_pct"]

    return res


# ---------------------------------------------------------------------------
# Pillar 2: Analytical Theorems & Exact Verification
# ---------------------------------------------------------------------------
def theorem1_dkw_check():
    """Verify DKW finite-size scaling N^(-1/2) vs heavy-tailed N_eff^(-1/2)."""
    rng = np.random.default_rng(RNG_SEED + 1)
    T_grid = np.linspace(0.0, 4.0, 401)
    mu_c, sig_c = 2.0, 1.0  # Gaussian threshold distribution
    F_true = (stats.norm.cdf(T_grid, mu_c, sig_c) - stats.norm.cdf(0.0, mu_c, sig_c)) / (
        stats.norm.cdf(4.0, mu_c, sig_c) - stats.norm.cdf(0.0, mu_c, sig_c)
    )
    # Exact continuum bound: R_0 <= (T1-T0) * sup f / (F(T1)-F(T0))
    f_max = stats.norm.pdf(mu_c, mu_c, sig_c)
    denom = stats.norm.cdf(4.0, mu_c, sig_c) - stats.norm.cdf(0.0, mu_c, sig_c)
    R0_bound = 4.0 * f_max / denom
    R_true_05 = slope_amplification(T_grid, 1.0 - F_true, w=0.5)["R_w"]

    rows = []
    n_trials = 200
    for N in [100, 1000, 10000, 100000]:
        # Equal weights
        sup_eq = np.empty(n_trials)
        # Heavy-tailed Pareto-like weights (alpha=1.6, capped at 6000x min, matching 1 ha to 6000 ha)
        sup_ht = np.empty(n_trials)
        neff_list = np.empty(n_trials)
        for tr in range(n_trials):
            Tc = rng.normal(mu_c, sig_c, N)
            Tc = Tc[(Tc >= 0.0) & (Tc <= 4.0)]
            if len(Tc) == 0:
                continue
            M_loc = len(Tc)
            # Empirical CDF on grid using searchsorted (fast & exact)
            Tc_sorted = np.sort(Tc)
            idx = np.searchsorted(Tc_sorted, T_grid, side="right")
            F_emp = idx / M_loc
            sup_eq[tr] = np.max(np.abs(F_emp - F_true))

            u = rng.uniform(0, 1, M_loc)
            a = np.minimum((1.0 - u) ** (-1.0 / 1.6), 6000.0)
            w = a / np.sum(a)
            neff_list[tr] = 1.0 / np.sum(w**2)
            # Weighted empirical CDF
            order = np.argsort(Tc)
            w_cum = np.concatenate([[0.0], np.cumsum(w[order])])
            pos = np.searchsorted(Tc[order], T_grid, side="right")
            F_emp_w = w_cum[pos]
            sup_ht[tr] = np.max(np.abs(F_emp_w - F_true))

        # Theoretical DKW 95% bound: sqrt(ln(2/0.05) / (2 * N_eff_eq))
        M_eff_eq = N * denom
        dkw95_eq = math.sqrt(math.log(2.0 / 0.05) / (2.0 * M_eff_eq))
        neff_med = float(np.median(neff_list))
        rows.append({
            "N_drawn": N,
            "N_in_window_approx": float(M_eff_eq),
            "eq_sup_mean": float(np.mean(sup_eq)),
            "eq_sup_q95": float(np.quantile(sup_eq, 0.95)),
            "dkw_95_bound": dkw95_eq,
            "ht_neff_median": neff_med,
            "ht_tail_ratio": float(M_eff_eq / neff_med),
            "ht_sup_mean": float(np.mean(sup_ht)),
            "ht_sup_q95": float(np.quantile(sup_ht, 0.95)),
        })
    # Fit log-log slope of equal-weight sup error vs N
    logN = np.log([r["N_in_window_approx"] for r in rows])
    logE = np.log([r["eq_sup_mean"] for r in rows])
    slope_eq = float(stats.linregress(logN, logE).slope)
    return {"R0_bound_gaussian_sig1": R0_bound, "R_true_w05": R_true_05, "loglog_slope_eq": slope_eq, "table": rows}


def survival_hazard_curve(T_grid, lam0, lam1, dTdt, alpha, g_dist, n_theta=1600, g_params=None, T_c=0.0, truncate_le_Tc=False):
    """
    Exact integral-differential solution of Theorem 2:
      ds/dT = -lambda(alpha*T + theta) / dTdt * s
      lambda(m) = lam0 if m < T_c else lam1
    Here theta is baseline MAAT (deg C) at T = T_grid[0], so m(T) = theta + alpha*(T - T0).
    If truncate_le_Tc=True, condition the Gaussian baseline distribution on permafrost (theta <= T_c).
    For step hazard at m = T_c, the integral int_{T0}^{T} lambda(u) du has an EXACT closed form!
    """
    T0 = T_grid[0]
    if g_dist == "uniform":
        half_w = g_params["half_width"]
        center = g_params["center"]
        u = (np.arange(n_theta) + 0.5) / n_theta
        theta = (center - half_w) + 2.0 * half_w * u
        wt = np.full(n_theta, 1.0 / n_theta)
    elif g_dist == "gaussian":
        mu_m = g_params["mu"]
        sig_m = g_params["sigma"]
        u = (np.arange(n_theta) + 0.5) / n_theta
        if truncate_le_Tc:
            cdf_cap = stats.norm.cdf(T_c, loc=mu_m, scale=sig_m)
            u = u * cdf_cap
        theta = stats.norm.ppf(u, loc=mu_m, scale=sig_m)
        wt = np.full(n_theta, 1.0 / n_theta)
    elif g_dist == "bimodal":
        mu1, s1, mu2, s2, f1 = g_params["mu1"], g_params["s1"], g_params["mu2"], g_params["s2"], g_params["f1"]
        n1 = max(1, int(round(n_theta * f1)))
        n2 = max(1, n_theta - n1)
        u1 = (np.arange(n1) + 0.5) / n1
        u2 = (np.arange(n2) + 0.5) / n2
        if truncate_le_Tc:
            u1 = u1 * stats.norm.cdf(T_c, loc=mu1, scale=s1)
            u2 = u2 * stats.norm.cdf(T_c, loc=mu2, scale=s2)
        theta = np.concatenate([stats.norm.ppf(u1, mu1, s1), stats.norm.ppf(u2, mu2, s2)])
        wt = np.concatenate([np.full(n1, f1 / n1), np.full(n2, (1.0 - f1) / n2)])
    else:
        raise ValueError(g_dist)

    T_cross = T0 + (T_c - theta) / alpha  # shape (n_theta,)
    TT = T_grid[:, None]
    TC = T_cross[None, :]
    dur_below = np.maximum(0.0, np.minimum(TT, TC) - T0)
    dur_above = np.maximum(0.0, TT - np.maximum(T0, TC))
    H = (lam0 * dur_below + lam1 * dur_above) / dTdt
    S = np.exp(-H) @ wt
    return S


def survival_hazard_curve_with_formation(
    T_grid, lam0, lam1, dTdt, alpha, mu_m, sig_m,
    form_ratio=0.0, form_mode="const", n_theta=1600, T_c=0.0, truncate_le_Tc=True
):
    """
    Exact closed-form Theorem 2 extension with lake formation:
      dA_theta / dT = (f(m) - lambda(m) * A_theta) / dTdt,  A_theta(T0) = 1.
    Supports form_mode='const' (f = form_ratio * lam0 everywhere) and
    form_mode='permafrost_only' (f = form_ratio * lam0 for m < T_c, else 0).
    """
    T0 = T_grid[0]
    u = (np.arange(n_theta) + 0.5) / n_theta
    if truncate_le_Tc:
        u = u * stats.norm.cdf(T_c, loc=mu_m, scale=sig_m)
    theta = stats.norm.ppf(u, loc=mu_m, scale=sig_m)
    T_cross = T0 + (T_c - theta) / alpha
    f0 = form_ratio * lam0
    f1 = f0 if form_mode == "const" else 0.0
    TT = T_grid[:, None]
    TC = T_cross[None, :]
    dur0 = np.maximum(0.0, np.minimum(TT, TC) - T0)
    A_below = (1.0 - f0 / lam0) * np.exp(-lam0 * dur0 / dTdt) + (f0 / lam0)
    dur1 = np.maximum(0.0, TT - np.maximum(T0, TC))
    A_start1 = np.where(TC <= T0, 1.0, A_below)
    A_above = (A_start1 - f1 / lam1) * np.exp(-lam1 * dur1 / dTdt) + (f1 / lam1)
    A_mat = np.where(TT <= TC, A_below, A_above)
    return np.mean(A_mat, axis=1)


def theorem2_exact_and_convergence():
    """
    Theorem 2: Survival-hazard cliff analysis + quadrature convergence table (+1 refinement beyond).
    Also tests limiting cases:
      - Constant hazard J=1: R_0 = x / (1 - exp(-x)), x = lam0 * dT_tot / dTdt.
      - Adiabatic narrow limit (sigma -> 0, Da -> inf): R(w) -> dT_tot / w.
    """
    # Benchmark parameters: Nitze 2020-like cliff (lam0=4e-3, lam1=4e-2), alpha=3, dTdt=0.02, Gaussian MAAT(-6, 3)
    dT_tot = 4.0
    lam0_n20 = 4.0e-3
    lam1_n20 = 4.0e-2
    alpha = 3.0
    dTdt = 0.02
    g_p = {"mu": -6.0, "sigma": 3.0}

    # Convergence table (+1 refinement beyond relied-on n_theta=1600, dT=0.01)
    conv_rows = []
    # Reference: ultra-fine n_theta=12800, dT=0.0025
    T_ref = np.linspace(0.0, dT_tot, int(round(dT_tot / 0.0025)) + 1)
    S_ref = survival_hazard_curve(T_ref, lam0_n20, lam1_n20, dTdt, alpha, "gaussian", 12800, g_p)
    R_ref = slope_amplification(T_ref, S_ref, w=0.5)["R_w"]
    S_end_ref = float(S_ref[-1])

    for n_th, dt_T in [(100, 0.05), (400, 0.02), (1600, 0.01), (6400, 0.005)]:
        Tg = np.linspace(0.0, dT_tot, int(round(dT_tot / dt_T)) + 1)
        Sg = survival_hazard_curve(Tg, lam0_n20, lam1_n20, dTdt, alpha, "gaussian", n_th, g_p)
        Rg = slope_amplification(Tg, Sg, w=0.5)["R_w"]
        conv_rows.append({
            "n_theta": n_th,
            "dT_step": dt_T,
            "S_at_4C": float(Sg[-1]),
            "abs_err_S4": abs(float(Sg[-1]) - S_end_ref),
            "R_w05": float(Rg),
            "abs_err_R": abs(float(Rg) - R_ref),
        })

    # Limiting cases
    T_std = np.linspace(0.0, dT_tot, 401)
    # 1. Constant hazard (J=1): exact exponential decay
    lam_const = 0.005
    S_const = survival_hazard_curve(T_std, lam_const, lam_const, dTdt, alpha, "gaussian", 1600, g_p)
    S_exact = np.exp(-lam_const * T_std / dTdt)
    x = lam_const * dT_tot / dTdt
    R0_exact_exp = x / (1.0 - math.exp(-x))
    # 2nd-order one-sided derivative at T=0: (-3 S0 + 4 S1 - S2) / (2 dT)
    dT_s = T_std[1] - T_std[0]
    dSdT_0 = abs(-3.0 * S_const[0] + 4.0 * S_const[1] - S_const[2]) / (2.0 * dT_s)
    R0_num_exp = dSdT_0 / ((S_const[0] - S_const[-1]) / dT_tot)

    # 2. Adiabatic narrow limit: sigma=0.01, lam1=10.0 (Da >> 1), centered at -6 C (crosses at T=2 C)
    S_step = survival_hazard_curve(T_std, 0.0, 10.0, dTdt, alpha, "gaussian", 1600, {"mu": -6.0, "sigma": 0.01})
    R_step = slope_amplification(T_std, S_step, w=0.5)["R_w"]

    # 3. Real-Arctic cases (Chen 2023 baseline vs Nitze 2020 baseline, J=10 cliff)
    cases = []
    for name, l0, J, mu_m, sig_m, dt_r, alp in [
        ("Chen2023_broad_SSP245", 2.44e-4, 10.0, -7.0, 4.0, 0.02, 3.0),
        ("Chen2023_mod_SSP245",   2.44e-4, 10.0, -6.0, 3.0, 0.02, 3.0),
        ("Chen2023_broad_SSP126", 2.44e-4, 10.0, -7.0, 4.0, 0.01, 3.0),
        ("Chen2023_broad_SSP585", 2.44e-4, 10.0, -7.0, 4.0, 0.04, 3.0),
        ("Nitze2020_broad_SSP245", 3.82e-3, 10.9, -7.0, 4.0, 0.02, 3.0),
        ("Nitze2020_mod_SSP245",   3.82e-3, 10.9, -6.0, 3.0, 0.02, 3.0),
        ("Nitze2020_narrow_SSP245",3.82e-3, 10.9, -6.0, 1.0, 0.02, 3.0),
        ("Nitze2020_broad_SSP126", 3.82e-3, 10.9, -7.0, 4.0, 0.01, 3.0),
        ("Nitze2020_broad_SSP585", 3.82e-3, 10.9, -7.0, 4.0, 0.04, 3.0),
        ("Nitze2020_ultra_narrow_slow", 3.82e-3, 10.9, -6.0, 0.5, 0.01, 3.5),
    ]:
        l1 = l0 * J
        S = survival_hazard_curve(T_std, l0, l1, dt_r, alp, "gaussian", 1600, {"mu": mu_m, "sigma": sig_m})
        # Also compute constant-hazard J=1 baseline at same l0 to separate depletion from cliff!
        S_j1 = np.exp(-l0 * T_std / dt_r)
        m_05 = slope_amplification(T_std, S, w=0.5)
        m_025 = slope_amplification(T_std, S, w=0.25)
        m_10 = slope_amplification(T_std, S, w=1.0)
        m_j1 = slope_amplification(T_std, S_j1, w=0.5)
        Da = (l1 - l0) * sig_m / (alp * dt_r)
        cases.append({
            "case": name,
            "lam0": l0, "J": J, "mu_MAAT": mu_m, "sigma_MAAT": sig_m,
            "dTdt": dt_r, "alpha": alp,
            "Da": Da,
            "sigT_equiv_C": sig_m / alp,
            "S_end_4C": float(S[-1]),
            "frac_drained_4C": float(1.0 - S[-1]),
            "R_w025": m_025["R_w"],
            "R_w05": m_05["R_w"],
            "R_w10": m_10["R_w"],
            "R_w05_const_hazard_J1": m_j1["R_w"],
            "T_star_w05": m_05["T_star"],
            "max_drop_frac_w05": m_05["max_drop_frac"],
        })

    # Bimodal test: narrow band (-6 C or -3 C, sigma=0.5 C) vs background (-7 C, sigma=4 C),
    # comparing no-formation (gamma=0) and balanced formation (gamma=1)
    bimodal_curve = []
    Sn_m6_f1 = survival_hazard_curve_with_formation(T_std, 3.82e-3, 3.82e-3 * 10.9, 0.02, 3.0, -6.0, 0.5, form_ratio=1.0, truncate_le_Tc=True)
    Sb_m7_f1 = survival_hazard_curve_with_formation(T_std, 3.82e-3, 3.82e-3 * 10.9, 0.02, 3.0, -7.0, 4.0, form_ratio=1.0, truncate_le_Tc=True)
    for f1 in np.linspace(0.0, 1.0, 21):
        S_bi = survival_hazard_curve(
            T_std, 3.82e-3, 3.82e-3 * 10.9, 0.02, 3.0, "bimodal", 1600,
            {"mu1": -6.0, "s1": 0.5, "mu2": -7.0, "s2": 4.0, "f1": float(f1)}
        )
        S_bi_m3 = survival_hazard_curve(
            T_std, 3.82e-3, 3.82e-3 * 10.9, 0.02, 3.0, "bimodal", 1600,
            {"mu1": -3.0, "s1": 0.5, "mu2": -7.0, "s2": 4.0, "f1": float(f1)}
        )
        S_bi_f1 = float(f1) * Sn_m6_f1 + (1.0 - float(f1)) * Sb_m7_f1
        bimodal_curve.append({
            "f_narrow": float(f1),
            "R_w05": slope_amplification(T_std, S_bi, 0.5)["R_w"],
            "R_w05_m3_noform": slope_amplification(T_std, S_bi_m3, 0.5)["R_w"],
            "R_w05_m6_form1": slope_amplification(T_std, S_bi_f1, 0.5)["R_w"],
            "S_end": float(S_bi[-1]),
        })

    # Also test uniform distribution & compare against exact closed-form adiabatic bound
    # Uniform on [-12, 0], centered at -6 C (half-width 6 C -> std = 6/sqrt(3)=3.46 C)
    S_uni = survival_hazard_curve(T_std, 3.82e-3, 3.82e-3 * 10.9, 0.02, 3.0, "uniform", 1600, {"center": -6.0, "half_width": 6.0})
    R_uni = slope_amplification(T_std, S_uni, 0.5)["R_w"]

    return {
        "convergence": conv_rows,
        "reference": {"n_theta": 12800, "dT_step": 0.0025, "S_at_4C": S_end_ref, "R_w05": float(R_ref)},
        "limiting_cases": {
            "const_hazard_max_abs_err": float(np.max(np.abs(S_const - S_exact))),
            "const_hazard_R0_exact": R0_exact_exp,
            "const_hazard_R0_num": float(R0_num_exp),
            "adiabatic_step_R_w05": float(R_step),
            "adiabatic_step_theory": dT_tot / 0.5,
        },
        "cases": cases,
        "bimodal_sweep": bimodal_curve,
        "uniform_m12_0_R_w05": float(R_uni),
    }


def theorem3_cox_process_shocks(cv_shock_pan=0.217):
    """
    Theorem 3: Finite-variance breakdown of naive lake-level LLN under spatially correlated
    Cox-process weather shocks (iid and AR(1) persistent) across K_eff independent Arctic sectors.
    Shows separation between 1-yr apparent slope |dA/dT| and w=0.5 C warming-window R(w).
    """
    rng = np.random.default_rng(RNG_SEED + 2)
    # 1. Scaling of annual drainage-count CV with N (independent vs K_eff=1 vs K_eff=10)
    lam_base = 2.44e-4  # Chen 2023 annual lake-wise hazard
    cv_reg = 1.0        # regional annual shock CV
    n_years = 2000
    lln_rows = []
    for N in [1000, 10000, 100000, 1000000]:
        # Independent Poisson
        d_ind = rng.poisson(lam_base * N, size=n_years)
        cv_ind = float(np.std(d_ind, ddof=1) / np.mean(d_ind))
        # K_eff = 21 sectors (matches cv_shock_pan ~ 0.217 when cv_reg=1.0)
        K = 21
        # Log-normal positive shocks with mean 1 and CV = cv_reg
        sig_ln = math.sqrt(math.log(1.0 + cv_reg**2))
        mu_ln = -0.5 * sig_ln**2
        M_sec = rng.lognormal(mu_ln, sig_ln, size=(n_years, K))
        M_bar = np.mean(M_sec, axis=1)
        d_cox = rng.poisson(lam_base * N * M_bar)
        cv_cox = float(np.std(d_cox, ddof=1) / np.mean(d_cox))
        # Theory: sqrt(1/(lam*N) + cv_reg^2 / K)
        cv_cox_th = math.sqrt(1.0 / (lam_base * N) + (cv_reg**2) / K)
        lln_rows.append({
            "N": N,
            "cv_indep_sim": cv_ind,
            "cv_indep_theory": 1.0 / math.sqrt(lam_base * N),
            "cv_cox_K21_sim": cv_cox,
            "cv_cox_K21_theory": cv_cox_th,
        })

    # 2. Apparent R(w) due to AR(1) correlated annual shocks along a 0 -> 4 C pathway
    # Total duration = 200 yr at dTdt=0.02 C/yr; baseline annual drainage hazard = 3.82e-3 (Nitze2020)
    # Compare w=0.02 (1 yr), w=0.10 (5 yr), w=0.25 (12.5 yr), w=0.50 (25 yr), w=1.00 (50 yr)
    dTdt = 0.02
    n_yr = 200
    T_yr = np.linspace(0.0, dTdt * n_yr, n_yr + 1)
    M_ens = 2000
    lam0 = 3.82e-3
    # Match pan-Arctic shock CV = cv_shock_pan (or elevated 0.50, 1.00)
    shock_sweep = []
    for cv_pan, phi in [(0.217, 0.0), (0.217, 0.5), (0.217, 0.8), (0.50, 0.0), (0.50, 0.5), (0.50, 0.8), (1.00, 0.0), (1.00, 0.5), (1.00, 0.8)]:
        # Construct AR(1) Gaussian latent g_t with stationary var s_g^2 = log(1 + cv_pan^2), mean -s_g^2/2
        sig_ln = math.sqrt(math.log(1.0 + cv_pan**2))
        mu_ln = -0.5 * sig_ln**2
        g = np.empty((M_ens, n_yr))
        g[:, 0] = rng.normal(mu_ln, sig_ln, size=M_ens)
        innov_sd = sig_ln * math.sqrt(1.0 - phi**2)
        for t in range(1, n_yr):
            g[:, t] = mu_ln + phi * (g[:, t - 1] - mu_ln) + rng.normal(0.0, innov_sd, size=M_ens)
        shock = np.exp(g)
        A = np.ones((M_ens, n_yr + 1))
        for t in range(n_yr):
            A[:, t + 1] = A[:, t] * np.exp(-lam0 * shock[:, t])
        row = {"cv_pan": cv_pan, "phi_ar1": phi}
        for w in [0.02, 0.1, 0.25, 0.5, 1.0]:
            R_arr, _, _ = slope_amplification_batch(T_yr, A, w=w)
            row[f"R_q50_w{w}"] = float(np.median(R_arr))
            row[f"R_q95_w{w}"] = float(np.quantile(R_arr, 0.95))
        # Also report theoretical AR(1) variance inflation factor (1+phi)/(1-phi)
        row["ar1_var_infl"] = (1.0 + phi) / (1.0 - phi)
        shock_sweep.append(row)
    return {"lln_saturation": lln_rows, "ar1_window_sweep": shock_sweep}


def theorem4_cascade_and_reinken_pde():
    """
    Theorem 4:
      (a) Branching-process lateral cascade burst amplification 1/(1-R0) & catchment cutoff.
      (b) Exact moment-closure ODE & Fokker-Planck finite-volume PDE for Reinken (2026) Eq. (C2)
          (no-merging limit, lambda_f = 0, Variant 2), cross-checked against exact closed-form
          invariant A_w(N) = N * [a0_bar + (mu/lambda_d) * ln(N0/N)] and Reinken MC simulations.
    """
    # (a) Branching process (Poisson offspring mean R0) with catchment cap C_max
    rng = np.random.default_rng(RNG_SEED + 3)
    cascade_rows = []
    n_sim = 5000
    for R0 in [0.0, 0.25, 0.5, 0.75, 0.9, 1.0, 1.2]:
        for cap in [20, 200]:
            sizes = np.empty(n_sim, dtype=int)
            for i in range(n_sim):
                active = 1
                tot = 1
                while active > 0 and tot < cap:
                    nxt = int(rng.poisson(R0 * active))
                    tot_next = min(cap, tot + nxt)
                    active = tot_next - tot
                    tot = tot_next
                sizes[i] = tot
            th = (1.0 / (1.0 - R0)) if R0 < 1.0 else np.nan
            cascade_rows.append({
                "R0": R0, "catchment_cap": cap,
                "mean_size": float(np.mean(sizes)),
                "q95_size": float(np.quantile(sizes, 0.95)),
                "prob_hit_cap": float(np.mean(sizes == cap)),
                "theory_uncapped_mean": th,
            })

    # (b) Reinken (2026) Eq. (C2) PDE & exact invariant check (Table 3 params, lambda_f = 0, no merging)
    cal = DATA["reinken_2026"]["table3_calibrated"]
    lam_d = cal["lambda_d_v2"]
    mu = cal["mu"]
    sigma = cal["sigma"]
    A_cell = (DATA["reinken_2026"]["cell_size_km"] * 1e3) ** 2  # 1.6e9 m^2
    N0 = float(DATA["reinken_2026"]["cell_lakes_initialized_2000"])  # 512
    fw0 = DATA["reinken_2026"]["cell_initial_water_frac"]  # 0.16
    Aw0 = fw0 * A_cell
    a0_bar = Aw0 / N0  # 5e5 m^2 = 50 ha

    # Exact ODE (dN/dt = -lam_d * A_w, dA_w/dt = mu * A_w - lam_d * A_w^2 / N) without A_lim cap
    def exact_invariant_Aw(N):
        return N * (a0_bar + (mu / lam_d) * np.log(N0 / N))

    N_peak = N0 * math.exp(lam_d * a0_bar / mu - 1.0)
    Aw_peak = exact_invariant_Aw(N_peak)

    def integrate_moment_ode(T_end, dt):
        n_steps = int(round(T_end / dt))
        t = np.linspace(0.0, T_end, n_steps + 1)
        N = np.empty(n_steps + 1)
        Aw = np.empty(n_steps + 1)
        N[0], Aw[0] = N0, Aw0
        def rhs(nv, av):
            if nv <= 1e-12 or av <= 0.0:
                return 0.0, 0.0
            return -lam_d * av, mu * av - lam_d * (av**2) / nv
        for i in range(n_steps):
            k1n, k1a = rhs(N[i], Aw[i])
            k2n, k2a = rhs(N[i] + 0.5*dt*k1n, Aw[i] + 0.5*dt*k1a)
            k3n, k3a = rhs(N[i] + 0.5*dt*k2n, Aw[i] + 0.5*dt*k2a)
            k4n, k4a = rhs(N[i] + dt*k3n, Aw[i] + dt*k3a)
            N[i+1] = max(0.0, N[i] + (dt/6.0)*(k1n + 2*k2n + 2*k3n + k4n))
            Aw[i+1] = max(0.0, Aw[i] + (dt/6.0)*(k1a + 2*k2a + 2*k3a + k4a))
        return t, N, Aw

    # Direct Fokker-Planck PDE solver in log-area z = ln(a)
    # In z = ln(a), Eq. (C1) with death term -h(t)*n becomes:
    #   dn/dt = -(mu - 0.5*sigma^2) dn/dz + 0.5*sigma^2 d^2n/dz^2 - h(t)*n, where h(t) = lam_d * Aw / N
    # Use Crank-Nicolson (unconditionally stable, O(dt^2, dz^2)) with zero-flux boundaries!
    def solve_fp_pde(T_end, n_z, dt, z_min=6.0, z_max=25.0):
        z = np.linspace(z_min, z_max, n_z)
        dz = z[1] - z[0]
        # Initialize as lognormal centered at a0_bar (spread 0.5 in log area)
        s0 = 0.5
        mu_z0 = math.log(a0_bar) - 0.5 * s0**2
        g = np.exp(-0.5 * ((z - mu_z0) / s0) ** 2)
        # Normalize so integral g dz = N0 and integral e^z g dz = Aw0 exactly
        trap_w = np.ones(n_z) * dz
        trap_w[0] *= 0.5; trap_w[-1] *= 0.5
        g *= N0 / float(np.sum(g * trap_w))
        Aw_init = float(np.sum(np.exp(z) * g * trap_w))
        # Shift z slightly? Better: adjust mu_z0 to match mean e^z = a0_bar
        mu_z0_adj = mu_z0 - math.log(Aw_init / Aw0)
        g = np.exp(-0.5 * ((z - mu_z0_adj) / s0) ** 2)
        g *= N0 / float(np.sum(g * trap_w))

        v = mu - 0.5 * sigma**2
        D = 0.5 * sigma**2
        # Build advection-diffusion tridiagonal matrix L (d n / dt = L n) with zero-flux Robin BCs
        # Flux J = v*n - D*dn/dz; at faces i+1/2: J = v*(n_i+n_{i+1})/2 - D*(n_{i+1}-n_i)/dz
        a_sub = np.zeros(n_z)
        b_diag = np.zeros(n_z)
        c_sup = np.zeros(n_z)
        alpha_p = -v / (2.0 * dz) - D / (dz**2)   # flux from i+1 into i: -J_{i+1/2}/dz
        alpha_0_r = -v / (2.0 * dz) + D / (dz**2)
        for i in range(n_z):
            if i < n_z - 1:
                # -J_{i+1/2}/dz
                b_diag[i] += -v / (2.0 * dz) - D / (dz**2)
                c_sup[i]  += -v / (2.0 * dz) + D / (dz**2)
            if i > 0:
                # +J_{i-1/2}/dz
                a_sub[i]  += +v / (2.0 * dz) + D / (dz**2)
                b_diag[i] += +v / (2.0 * dz) - D / (dz**2)
        # Crank-Nicolson matrices: (I - 0.5*dt*L) g^{n+1} = (I + 0.5*dt*L) g^n
        from scipy.linalg import solve_banded
        def build_ab(factor):
            ab = np.zeros((3, n_z))
            ab[0, 1:] = -factor * c_sup[:-1]
            ab[1, :]  = 1.0 - factor * b_diag
            ab[2, :-1] = -factor * a_sub[1:]
            return ab
        ab_lhs = build_ab(0.5 * dt)
        n_steps = int(round(T_end / dt))
        t_hist = np.linspace(0.0, T_end, n_steps + 1)
        N_hist = np.empty(n_steps + 1)
        Aw_hist = np.empty(n_steps + 1)
        N_hist[0] = float(np.sum(g * trap_w))
        Aw_hist[0] = float(np.sum(np.exp(z) * g * trap_w))
        for k in range(n_steps):
            # Strang-like step: half-step decay, CN adv-diff, half-step decay
            h_cur = lam_d * Aw_hist[k] / max(N_hist[k], 1e-12)
            g_half = g * math.exp(-0.5 * dt * h_cur)
            # RHS = (I + 0.5*dt*L) g_half
            rhs = (1.0 + 0.5 * dt * b_diag) * g_half
            rhs[:-1] += 0.5 * dt * c_sup[:-1] * g_half[1:]
            rhs[1:]  += 0.5 * dt * a_sub[1:] * g_half[:-1]
            g_mid = solve_banded((1, 1), ab_lhs, rhs)
            N_mid = max(float(np.sum(g_mid * trap_w)), 1e-12)
            Aw_mid = max(float(np.sum(np.exp(z) * g_mid * trap_w)), 0.0)
            h_mid = lam_d * Aw_mid / N_mid
            g = g_mid * math.exp(-0.5 * dt * h_mid)
            N_hist[k + 1] = float(np.sum(g * trap_w))
            Aw_hist[k + 1] = float(np.sum(np.exp(z) * g * trap_w))
        return t_hist, N_hist, Aw_hist

    # Run PDE convergence table (+1 refinement beyond relied-on nz=400, dt=0.05) over T=100 yr (uncapped)
    T_end = 100.0
    t_ode, N_ode, Aw_ode = integrate_moment_ode(T_end, 0.01)
    # Verify ODE satisfies exact invariant A_w(N)
    ode_inv_err = float(np.max(np.abs(Aw_ode - exact_invariant_Aw(N_ode))) / Aw0)

    pde_conv = []
    for nz, dt in [(100, 0.2), (200, 0.1), (400, 0.05), (800, 0.025)]:
        tp, Np, Awp = solve_fp_pde(T_end, nz, dt)
        inv_err = float(np.max(np.abs(Awp - exact_invariant_Aw(Np))) / Awp[-1])
        rel_err_Aw100 = abs(float(Awp[-1]) - float(Aw_ode[-1])) / float(Aw_ode[-1])
        rel_err_N100 = abs(float(Np[-1]) - float(N_ode[-1])) / float(N_ode[-1])
        pde_conv.append({
            "n_z": nz, "dt": dt,
            "N_100": float(Np[-1]), "Aw_100_frac": float(Awp[-1] / A_cell),
            "rel_err_N100": rel_err_N100, "rel_err_Aw100": rel_err_Aw100,
            "max_rel_err_exact_invariant": inv_err,
        })

    # Exact time-domain closed-form solution of Eq. (C2) (no-merging, lambda_f=0, Variant 2):
    #   a_bar(t) = a0_bar * exp(mu * t)
    #   N(t) = N0 * exp(-(lam_d * a0_bar / mu) * (exp(mu * t) - 1))
    #   t_peak = (1/mu) * ln(mu / (lam_d * a0_bar))
    t_peak_exact = (1.0 / mu) * math.log(mu / (lam_d * a0_bar))
    N_100_exact = N0 * math.exp(-(lam_d * a0_bar / mu) * (math.exp(mu * 100.0) - 1.0))
    Aw_100_exact = N_100_exact * a0_bar * math.exp(mu * 100.0)

    # Also integrate the full coarsening-collapse curve (T=500 yr) for the ODE
    t_500, N_500, Aw_500 = integrate_moment_ode(500.0, 0.1)
    # Check uncapped peak vs capped at A_lim = 1.0 * A_cell
    idx_pk = int(np.argmax(Aw_500))
    return {
        "cascade_table": cascade_rows,
        "reinken_exact_invariant": {
            "N0": N0, "Aw0_frac": fw0, "a0_bar_m2": a0_bar,
            "mu_over_lambda_d_km2": (mu / lam_d) / 1e6,
            "N_peak": N_peak, "Aw_peak_over_A_cell": Aw_peak / A_cell,
            "t_peak_exact_yr": t_peak_exact,
            "exact_t100_N": N_100_exact, "exact_t100_Aw_frac": Aw_100_exact / A_cell,
            "ode_t100_N": float(N_ode[-1]), "ode_t100_Aw_frac": float(Aw_ode[-1] / A_cell),
            "ode_max_rel_invariant_err": ode_inv_err,
            "ode_500yr_peak_yr": float(t_500[idx_pk]),
            "ode_500yr_peak_Aw_over_A_cell": float(Aw_500[idx_pk] / A_cell),
            "ode_500yr_end_N": float(N_500[-1]),
            "ode_500yr_end_Aw_over_A_cell": float(Aw_500[-1] / A_cell),
        },
        "pde_convergence": pde_conv,
        "ode_500yr_trace": {"t": t_500[::20].tolist(), "N": N_500[::20].tolist(), "Aw_frac": (Aw_500[::20] / A_cell).tolist()},
    }


# ---------------------------------------------------------------------------
# Pillar 3: Reinken TLM Validation + Calibrated Pan-Arctic Ensemble Model
# ---------------------------------------------------------------------------
def simulate_reinken_tlm_cell(params, variant, A_cell, A_lim_frac, T_end, dt, n_ens, init_areas, seed=0, with_merge=True):
    """
    Fast faithful Python implementation of Reinken et al. (2026) TLM (cowniflow/TLM/scripts/model.py)
    supporting both Variant 1 and Variant 2, merging, post-merge fission, and area fraction cap.
    """
    rng = np.random.default_rng(seed)
    lam_f = params["lambda_f"]
    lam_d = params["lambda_d"]
    mu = params["mu"]
    sigma = params["sigma"]
    A_lim = A_lim_frac * A_cell
    n_steps = int(round(T_end / dt))
    fw_all = np.zeros((n_ens, n_steps + 1))
    fd_all = np.zeros((n_ens, n_steps + 1))
    n_all = np.zeros((n_ens, n_steps + 1))
    drain_tot = np.zeros(n_ens)
    a0_new = 10000.0  # 1 ha
    L = math.sqrt(A_cell)

    for e in range(n_ens):
        max_n = len(init_areas) + int(math.ceil(A_cell * T_end * max(lam_f, 0.0) * 1.5)) + 50
        areas = np.zeros(max_n)
        land = np.zeros(max_n)
        xc = rng.uniform(0.0, L, size=max_n)
        yc = rng.uniform(0.0, L, size=max_n)
        active = np.zeros(max_n, dtype=bool)
        if len(init_areas) > 0:
            areas[:len(init_areas)] = init_areas
            active[:len(init_areas)] = True
        next_free = len(init_areas)
        A_drained = 0.0
        merges = []  # (i, j, ai, aj, xi, yi, xj, yj)
        fw_all[e, 0] = np.sum(areas[active]) / A_cell
        n_all[e, 0] = np.sum(active)

        for t in range(1, n_steps + 1):
            act_idx = np.flatnonzero(active)
            # 1. Merge overlapping circles (vectorized distance check)
            if with_merge and len(act_idx) > 1:
                a_act = areas[act_idx]
                r_act = np.sqrt(a_act / math.pi)
                x_act = xc[act_idx]
                y_act = yc[act_idx]
                # Pairwise check (fast for <= 600 lakes)
                dx = x_act[:, None] - x_act[None, :]
                dy = y_act[:, None] - y_act[None, :]
                dist = np.hypot(dx, dy)
                rsum = r_act[:, None] + r_act[None, :]
                ov_i, ov_j = np.where((dist + 0.01 < rsum) & (np.triu(np.ones((len(act_idx), len(act_idx)), dtype=bool), 1)))
                for ii, jj in zip(ov_i, ov_j):
                    i, j = int(act_idx[ii]), int(act_idx[jj])
                    if not (active[i] and active[j]):
                        continue
                    ai, aj = areas[i], areas[j]
                    if aj >= ai:
                        xc[j] = (aj * xc[j] + ai * xc[i]) / (aj + ai)
                        yc[j] = (aj * yc[j] + ai * yc[i]) / (aj + ai)
                        areas[j] = aj + ai
                        areas[i] = 0.0
                        active[i] = False
                        merges.append((i, j, ai, aj, xc[i], yc[i], xc[j], yc[j]))
                    else:
                        xc[i] = (ai * xc[i] + aj * xc[j]) / (ai + aj)
                        yc[i] = (ai * yc[i] + aj * yc[j]) / (ai + aj)
                        areas[i] = ai + aj
                        areas[j] = 0.0
                        active[j] = False
                        merges.append((i, j, ai, aj, xc[i], yc[i], xc[j], yc[j]))
                act_idx = np.flatnonzero(active)

            # 2. GBM expansion / gradual drainage (capped when A_disturbed >= A_lim)
            A_w_prev = float(np.sum(areas[act_idx]))
            A_rel = (A_w_prev + A_drained) if variant == 1 else A_w_prev
            prev_areas = areas.copy()
            if len(act_idx) > 0:
                if A_rel < A_lim:
                    z = rng.normal(0.0, math.sqrt(dt), size=len(act_idx))
                    areas[act_idx] = areas[act_idx] * np.exp((mu - 0.5 * sigma**2) * dt + sigma * z)
                else:
                    # Reinken model.py prohibits growth when >= A_lim (allow shrinking only)
                    z = rng.normal(0.0, math.sqrt(dt), size=len(act_idx))
                    cand = areas[act_idx] * np.exp((mu - 0.5 * sigma**2) * dt + sigma * z)
                    areas[act_idx] = np.minimum(cand, areas[act_idx])

            # 3. Post-merge fission
            if with_merge and merges:
                new_merges = []
                for m in merges:
                    i, j, ai0, aj0, xi0, yi0, xj0, yj0 = m
                    cur = areas[i] + areas[j]
                    if cur == 0.0:
                        continue
                    elif cur < (ai0 + aj0):
                        pi = ai0 / (ai0 + aj0)
                        areas[i] = cur * pi
                        areas[j] = cur * (1.0 - pi)
                        xc[i], yc[i] = xi0, yi0
                        xc[j], yc[j] = xj0, yj0
                        active[i] = areas[i] > 0.0
                        active[j] = areas[j] > 0.0
                    else:
                        new_merges.append(m)
                merges = new_merges
                act_idx = np.flatnonzero(active)

            # 4. Abrupt drainage (Poisson with A_d, uniform lake selection)
            if len(act_idx) > 0 and lam_d > 0.0:
                A_d = (float(np.sum(areas[act_idx])) + A_drained) if variant == 1 else float(np.sum(areas[act_idx]))
                n_dr = min(int(rng.poisson(lam_d * A_d * dt)), len(act_idx))
                if n_dr > 0:
                    chosen = rng.choice(act_idx, size=n_dr, replace=False)
                    areas[chosen] = 0.0
                    active[chosen] = False
                    drain_tot[e] += n_dr

            # Update drained area accounting (matching cowniflow/TLM/scripts/model.py lines 257-295!)
            # Note: in model.py, area_land[t,l] = max(area_land[t-1,l] + (area_water[t-1,l] - area_water[t,l]), 0)
            # Only active/DLB lakes (exclude merged lakes whose area dropped during merging step).
            A_w_now = float(np.sum(areas))
            land_prev_sum = float(np.sum(land))
            # Update land only on lakes that changed via GBM/fission/drainage (not freshly merged slots)
            chg = (prev_areas != areas) | (land > 0.0)
            land_new = np.where(chg, np.maximum(land + (prev_areas - areas), 0.0), land)
            # Ignore lakes that were inactive before AND after (zero area)
            new_w_fresh = float(np.sum(np.where(land == 0.0, np.maximum(areas - prev_areas, 0.0), 0.0)))
            land = land_new
            A_drained = A_drained + float(np.sum(land)) - land_prev_sum
            if variant == 2:
                A_drained -= (A_drained / A_cell) * new_w_fresh
            A_drained = max(0.0, min(A_drained, A_cell - A_w_now))

            # 5. Formation (Poisson with A_f)
            if lam_f > 0.0:
                if variant == 1:
                    A_f = max(0.0, A_lim - min(A_w_now + A_drained, A_lim))
                else:
                    A_f = max(0.0, A_cell - min(A_w_now, A_cell))
                n_fm = int(rng.poisson(lam_f * A_f * dt))
                if n_fm > 0:
                    end_i = min(next_free + n_fm, max_n)
                    areas[next_free:end_i] = a0_new
                    active[next_free:end_i] = True
                    next_free = end_i

            fw_all[e, t] = float(np.sum(areas)) / A_cell
            fd_all[e, t] = A_drained / A_cell
            n_all[e, t] = float(np.sum(active))

    return {
        "fw_mean": np.mean(fw_all, axis=0),
        "fw_sd": np.std(fw_all, axis=0, ddof=1) if n_ens > 1 else np.zeros(n_steps + 1),
        "fd_mean": np.mean(fd_all, axis=0),
        "n_mean": np.mean(n_all, axis=0),
        "drain_mean": float(np.mean(drain_tot)),
        "drain_range": [int(np.min(drain_tot)), int(np.max(drain_tot))],
        "fw_end_range": [float(np.min(fw_all[:, -1])), float(np.max(fw_all[:, -1]))],
        "n_end_range": [int(np.min(n_all[:, -1])), int(np.max(n_all[:, -1]))],
    }


def validate_reinken_tlm():
    """Reproduce Reinken (2026) Table 2 regimes (A,B,C) and Table 3 Eastern Siberia 100-yr ensemble."""
    r26 = DATA["reinken_2026"]
    A_cell = (r26["cell_size_km"] * 1e3) ** 2
    out = {}
    # Table 2 idealized regimes (shorter cell 20x20 km for speed, same rates per m^2; 1000 yr)
    A_ideal = (20e3) ** 2
    for rname, p in r26["table2_regimes"].items():
        sim = simulate_reinken_tlm_cell(p, p["variant"], A_ideal, p["A_lim"], 1000.0, 2.0, 3, np.array([]), seed=11, with_merge=True)
        out[rname] = {
            "fw_start": float(sim["fw_mean"][0]),
            "fw_end_mean": float(sim["fw_mean"][-1]),
            "fw_max_mean": float(np.max(sim["fw_mean"])),
            "fd_end_mean": float(sim["fd_mean"][-1]),
            "n_end_mean": float(sim["n_mean"][-1]),
        }
    # Table 3 Eastern Siberia (512 lakes, fw=0.16, 40x40 km cell, 100 yr, dt=1 yr)
    # Initialize with right-skewed lognormal matching mean=50 ha (5e5 m^2)
    rng_init = np.random.default_rng(RNG_SEED + 4)
    init_a = rng_init.lognormal(math.log(5e5) - 0.5 * 1.0**2, 1.0, size=512)
    init_a *= (0.16 * A_cell) / np.sum(init_a)
    cal = r26["table3_calibrated"]
    for vname, var, ld in [("Table3_v1", 1, cal["lambda_d_v1"]), ("Table3_v2", 2, cal["lambda_d_v2"])]:
        p = {"lambda_f": 0.0, "lambda_d": ld, "mu": cal["mu"], "sigma": cal["sigma"]}
        sim_m = simulate_reinken_tlm_cell(p, var, A_cell, 1.0, 100.0, 1.0, 20, init_a, seed=21 + var, with_merge=True)
        sim_nm = simulate_reinken_tlm_cell(p, var, A_cell, 1.0, 100.0, 1.0, 40, init_a, seed=31 + var, with_merge=False)
        out[vname] = {
            "with_merge_fw100_mean": float(sim_m["fw_mean"][-1]),
            "with_merge_fw100_sd": float(sim_m["fw_sd"][-1]),
            "with_merge_n100_mean": float(sim_m["n_mean"][-1]),
            "with_merge_drain_range": sim_m["drain_range"],
            "with_merge_drain_mean": sim_m["drain_mean"],
            "no_merge_fw100_mean": float(sim_nm["fw_mean"][-1]),
            "no_merge_n100_mean": float(sim_nm["n_mean"][-1]),
            "no_merge_drain_mean": sim_nm["drain_mean"],
            "paper_fw100_mean": r26["cell_final_water_frac_v1_100yr"] if var == 1 else r26["cell_final_water_frac_v2_100yr"],
        }
    return out


DEFAULT_MAAT_SPECS = {
    "T1_Western_Siberia": {"C": (-9.0, 2.5), "D": (-3.5, 1.5), "S": (-1.5, 1.0), "I": (-0.5, 0.8)},
    "T2_Eastern_Siberia": {"C": (-11.5, 2.5), "D": (-4.0, 1.5), "S": (-2.0, 1.0), "I": (-0.5, 0.8)},
    "T3_Alaska":          {"C": (-8.5, 3.0), "D": (-2.5, 1.5), "S": (-1.0, 1.0), "I": (-0.5, 0.8)},
    "T4_Eastern_Canada":  {"C": (-7.5, 2.5), "D": (-3.0, 1.5), "S": (-1.0, 1.0), "I": (0.0, 0.8)},
}
DEFAULT_ZONE_MULT = {"C": 0.7, "D": 2.0, "S": 1.3, "I": 1.0}
DEFAULT_TK_MULT = 2.5


def build_panarctic_population(mode="thermokarst_ice_rich", maat_specs=None, zone_mult=None, tk_mult=None):
    """
    Construct calibrated pan-Arctic lake-sector population from Nitze (2018) Table 1 (T1-T4),
    Chen (2023) size-class shares/hazards, and explicit assumption-labeled baseline MAAT bands
    and zone/thermokarst hazard multipliers.
    """
    tr = DATA["nitze_2018"]["transects"]
    c_sc = DATA["chen_2023"]["size_classes"]
    maat_specs = DEFAULT_MAAT_SPECS if maat_specs is None else maat_specs
    # Size class area shares and annual hazard (from Chen 2023 2001-2020 mean scaled by class ratio)
    lam_pan_20yr = DATA["chen_2023"]["drained_2001_2020"] / (DATA["chen_2023"]["total_lakes_gt_1ha"] * 20.0)
    overall_dens = c_sc["overall_lake_wise_density_1984_2020"]
    size_specs = [
        ("small",  c_sc["small_1_10_ha"]["area_share"],  lam_pan_20yr * c_sc["small_1_10_ha"]["lake_wise_density_1984_2020"] / overall_dens),
        ("medium", c_sc["medium_10_100_ha"]["area_share"], lam_pan_20yr * c_sc["medium_10_100_ha"]["lake_wise_density_1984_2020"] / overall_dens),
        ("large",  c_sc["large_gt_100_ha"]["area_share"], lam_pan_20yr * c_sc["large_gt_100_ha"]["lake_wise_density_1984_2020"] / overall_dens),
    ]
    # Explicit modeling assumptions qualitatively motivated by Chen (2023) Fig. 1h / Fig. 4
    zone_mult = DEFAULT_ZONE_MULT if zone_mult is None else zone_mult
    if tk_mult is None:
        tk_mult = DEFAULT_TK_MULT if mode == "thermokarst_ice_rich" else 1.0

    groups = []
    for tname, td in tr.items():
        # Estimate high+med ice fraction for each transect when filtering to thermokarst-prone lakes
        ice_frac = (td["High_ice"]["area_2014_km2"] + td["Med_ice"]["area_2014_km2"]) / td["overall"]["area_2014_km2"]
        for z in ["C", "D", "S", "I"]:
            az = td[z]["area_2014_km2"]
            if az <= 0:
                continue
            w_z = az * (ice_frac if mode == "thermokarst_ice_rich" else 1.0)
            if w_z <= 0:
                continue
            z_net_ann = (td[z]["net_km2"] / az) / 15.0
            mu_m, sig_m = maat_specs[tname][z]
            for sname, s_share, s_lam in size_specs:
                lam0 = s_lam * zone_mult[z] * tk_mult
                # Observed Nitze (2018) gross annual water-gain rate, clamped to [0, 0.01] yr^-1
                g_ann = max(0.0, min(0.01, (td[z]["growth_km2"] / az) / 15.0))
                groups.append({
                    "transect": tname, "zone": z, "size": sname,
                    "weight": w_z * s_share,
                    "lam0": lam0,
                    "g_ann": g_ann,
                    "z_net_ann": z_net_ann,
                    "mu_MAAT": mu_m, "sigma_MAAT": sig_m,
                })
    wt_sum = sum(g["weight"] for g in groups)
    for g in groups:
        g["weight"] /= wt_sum
    return groups


def _eval_formation_rate(form_mode, form_ratio, m_val, lam0_val, g_orig_val, T_mid=0.0, theta_init=None, J=10.9):
    """Compute area-equivalent lake formation rate f_i (yr^-1) for each stratum."""
    if form_ratio <= 0.0:
        return np.zeros_like(lam0_val)
    if form_mode == "const":
        return form_ratio * lam0_val
    elif form_mode == "permafrost_only":
        return np.where(m_val < 0.0, form_ratio * lam0_val, 0.0)
    elif form_mode == "permafrost_ramp":
        return np.where(m_val < 0.0, form_ratio * lam0_val * (1.0 + 0.5 * T_mid), 0.0)
    elif form_mode == "const_init_balance":
        lam_init = np.where(theta_init < 0.0, lam0_val, lam0_val * J)
        return form_ratio * lam_init
    elif form_mode == "nitze_gain_const":
        return form_ratio * g_orig_val
    elif form_mode == "nitze_gain_pf":
        return np.where(m_val < 0.0, form_ratio * g_orig_val, 0.0)
    raise ValueError(f"Unknown form_mode: {form_mode}")


def panarctic_meanfield_eval(
    groups, T_max=4.0, dTdt=0.02, dt=1.0, alpha=3.0, J=10.9, hazard_scale=10.0,
    include_growth=False, maat_scale=1.0, maat_shift=0.0, n_theta=24,
    force_single_maat=None, form_ratio=0.0, form_mode="const",
    zone_mult_override=None, tk_mult_override=None, truncate_zero=False,
    equalize_transects=False
):
    """Exact mean-field pan-Arctic integrator (matches run_panarctic_ensemble A_mf exactly)."""
    n_warm = int(round((T_max / dTdt) / dt))
    t_arr = np.arange(n_warm + 1) * dt
    T_arr = dTdt * t_arr
    n_g = len(groups)
    n_gt = n_g * n_theta
    lam0_gt = np.empty(n_gt)
    g_gt = np.empty(n_gt)
    g_orig_gt = np.empty(n_gt)
    theta_gt = np.empty(n_gt)
    w_gt = np.empty(n_gt)
    u_mid = (np.arange(n_theta) + 0.5) / n_theta
    z_mid = stats.norm.ppf(u_mid)
    eq_maat = {"C": (-9.0, 2.5), "D": (-3.0, 1.5), "S": (-1.5, 1.0), "I": (-0.5, 0.8)}
    for gi, g in enumerate(groups):
        sl = slice(gi * n_theta, (gi + 1) * n_theta)
        l0 = g["lam0"] * hazard_scale
        if zone_mult_override is not None:
            l0 = l0 / DEFAULT_ZONE_MULT[g["zone"]] * zone_mult_override[g["zone"]]
        if tk_mult_override is not None:
            l0 = l0 / DEFAULT_TK_MULT * tk_mult_override
        lam0_gt[sl] = l0
        g_orig_gt[sl] = g["g_ann"]
        g_gt[sl] = g["g_ann"] if include_growth else 0.0
        if force_single_maat is not None:
            mu_m, sig_m = force_single_maat
        elif equalize_transects:
            mu_m, sig_m = eq_maat[g["zone"]]
            mu_m += maat_shift
            sig_m = max(0.05, sig_m * maat_scale)
        else:
            mu_m = g["mu_MAAT"] + maat_shift
            sig_m = max(0.05, g["sigma_MAAT"] * maat_scale)
        if truncate_zero:
            cdf_cap = stats.norm.cdf(0.0, loc=mu_m, scale=sig_m)
            if cdf_cap < 1e-6:
                theta_gt[sl] = -0.01
            else:
                theta_gt[sl] = stats.norm.ppf(u_mid * cdf_cap, loc=mu_m, scale=sig_m)
        else:
            theta_gt[sl] = mu_m + sig_m * z_mid
        w_gt[sl] = g["weight"] / n_theta

    A_mf = np.empty(n_warm + 1)
    A_mf[0] = 1.0
    if not include_growth:
        alive_mf = np.ones(n_gt)
        for k in range(n_warm):
            T_mid = 0.5 * (T_arr[k] + T_arr[k + 1])
            m_mid = theta_gt + alpha * T_mid
            lam_mid = np.where(m_mid < 0.0, lam0_gt, lam0_gt * J)
            f_mid = _eval_formation_rate(form_mode, form_ratio, m_mid, lam0_gt, g_orig_gt, T_mid, theta_gt, J)
            em = np.exp(-lam_mid * dt)
            alive_mf = alive_mf * em + np.where(lam_mid > 1e-12, (f_mid / lam_mid) * (1.0 - em), f_mid * dt)
            A_mf[k + 1] = float(alive_mf @ w_gt)
    else:
        N_mf = np.ones(n_gt)
        A_s_mf = np.ones(n_gt)
        for k in range(n_warm):
            T_mid = 0.5 * (T_arr[k] + T_arr[k + 1])
            m_mid = theta_gt + alpha * T_mid
            lam_mid = np.where(m_mid < 0.0, lam0_gt, lam0_gt * J)
            f_mid = _eval_formation_rate(form_mode, form_ratio, m_mid, lam0_gt, g_orig_gt, T_mid, theta_gt, J)
            em = np.exp(-lam_mid * dt)
            a_bar = np.where(N_mf > 1e-12, A_s_mf / np.maximum(N_mf, 1e-12), 1.0)
            a_grown = 2.0 / (1.0 + (2.0 / np.clip(a_bar, 1e-9, 1.999999) - 1.0) * np.exp(-g_gt * dt))
            N_surv = N_mf * em
            N_new = np.where(lam_mid > 1e-12, (f_mid / lam_mid) * (1.0 - em), f_mid * dt)
            a_new = 2.0 / (1.0 + 1.0 * np.exp(-0.5 * g_gt * dt))
            N_mf = N_surv + N_new
            A_s_mf = N_surv * a_grown + N_new * a_new
            A_mf[k + 1] = float(A_s_mf @ w_gt)

    m = slope_amplification(T_arr, A_mf, w=0.5)
    a_end = float(A_mf[-1])
    if 0.0 < a_end < 1.0:
        x_m = -math.log(a_end)
        R_depl = slope_amplification(T_arr, np.exp(-x_m * T_arr / T_max), w=0.5)["R_w"]
    else:
        R_depl = 1.0
    return {
        "lam0_weighted_mean": float(lam0_gt @ w_gt),
        "A_max": float(np.max(A_mf)),
        "A_end_4C": a_end,
        "R_w05": m["R_w"],
        "R_gross_w05": m["R_w_gross"],
        "R_matched_depletion_w05": float(R_depl),
        "R_excess_vs_depletion": float(m["R_w"] / R_depl) if R_depl > 0 else np.nan,
        "T_star": m["T_star"],
        "max_drop_frac": m["max_drop_frac"],
    }


def run_panarctic_ensemble(
    groups, N_lakes=20000, M_ens=200, T_max=4.0, dTdt=0.02, dt=1.0, alpha=3.0,
    J=10.9, hazard_scale=1.0, K_eff=21, cv_reg=0.0, phi_ar1=0.0, R0_cascade=0.0,
    R0_rising=False, cascade_cap_frac=0.05, include_growth=False, seed=0, maat_scale=1.0,
    maat_shift=0.0, hold_plateau_yr=0.0, n_theta=16, force_single_maat=None,
    form_ratio=0.0, form_mode="const", truncate_zero=False
):
    """
    Fast, exact stratified multi-region pan-Arctic lake ensemble simulator (calibrated to
    Nitze 2018, Chen 2023, Nitze 2020, Reinken 2026 growth/drainage/formation structure).

    Uses exact Binomial survival + exact continuous-time Poisson-thinning births over
    (group, MAAT-stratum, synoptic-sector) integer lake counts, which is distributionally
    identical to simulating N_lakes individual birth-death lakes while allowing refinement
    all the way to the real Chen (2023) count N_lakes = 5,830,000!
    """
    rng = np.random.default_rng(seed)
    n_warm = int(round((T_max / dTdt) / dt))
    n_plat = int(round(hold_plateau_yr / dt))
    n_steps = n_warm + n_plat
    t_arr = np.arange(n_steps + 1) * dt
    T_arr = np.minimum(T_max, dTdt * t_arr)

    K_active = K_eff if cv_reg > 0.0 or R0_cascade > 0.0 or R0_rising else 1
    # Build stratified cells: (group, theta_bin) for exact mean-field, and x K_active for MC
    n_g = len(groups)
    n_gt = n_g * n_theta
    lam0_gt = np.empty(n_gt)
    g_gt = np.empty(n_gt)
    g_orig_gt = np.empty(n_gt)
    theta_gt = np.empty(n_gt)
    w_gt = np.empty(n_gt)
    u_mid = (np.arange(n_theta) + 0.5) / n_theta
    z_mid = stats.norm.ppf(u_mid)
    for gi, g in enumerate(groups):
        sl = slice(gi * n_theta, (gi + 1) * n_theta)
        lam0_gt[sl] = g["lam0"] * hazard_scale
        g_orig_gt[sl] = g["g_ann"]
        g_gt[sl] = g["g_ann"] if include_growth else 0.0
        if force_single_maat is not None:
            mu_m, sig_m = force_single_maat
        else:
            mu_m = g["mu_MAAT"] + maat_shift
            sig_m = max(0.05, g["sigma_MAAT"] * maat_scale)
        if truncate_zero:
            cdf_cap = stats.norm.cdf(0.0, loc=mu_m, scale=sig_m)
            theta_gt[sl] = stats.norm.ppf(u_mid * cdf_cap, loc=mu_m, scale=sig_m) if cdf_cap >= 1e-6 else -0.01
        else:
            theta_gt[sl] = mu_m + sig_m * z_mid
        w_gt[sl] = g["weight"] / n_theta

    # 1. Exact mean-field curve (N -> inf, zero shocks, zero cascade)
    A_mf = np.empty(n_steps + 1)
    A_mf[0] = 1.0
    if not include_growth:
        alive_mf = np.ones(n_gt)
        for k in range(n_steps):
            T_mid = 0.5 * (T_arr[k] + T_arr[k + 1])
            m_mid = theta_gt + alpha * T_mid
            lam_mid = np.where(m_mid < 0.0, lam0_gt, lam0_gt * J)
            f_mid = _eval_formation_rate(form_mode, form_ratio, m_mid, lam0_gt, g_orig_gt, T_mid, theta_gt, J)
            em = np.exp(-lam_mid * dt)
            alive_mf = alive_mf * em + np.where(lam_mid > 1e-12, (f_mid / lam_mid) * (1.0 - em), f_mid * dt)
            A_mf[k + 1] = float(alive_mf @ w_gt)
    else:
        N_mf = np.ones(n_gt)
        A_s_mf = np.ones(n_gt)
        for k in range(n_steps):
            T_mid = 0.5 * (T_arr[k] + T_arr[k + 1])
            m_mid = theta_gt + alpha * T_mid
            lam_mid = np.where(m_mid < 0.0, lam0_gt, lam0_gt * J)
            f_mid = _eval_formation_rate(form_mode, form_ratio, m_mid, lam0_gt, g_orig_gt, T_mid, theta_gt, J)
            em = np.exp(-lam_mid * dt)
            a_bar = np.where(N_mf > 1e-12, A_s_mf / np.maximum(N_mf, 1e-12), 1.0)
            a_grown = 2.0 / (1.0 + (2.0 / np.clip(a_bar, 1e-9, 1.999999) - 1.0) * np.exp(-g_gt * dt))
            N_surv = N_mf * em
            N_new = np.where(lam_mid > 1e-12, (f_mid / lam_mid) * (1.0 - em), f_mid * dt)
            a_new = 2.0 / (1.0 + 1.0 * np.exp(-0.5 * g_gt * dt))
            N_mf = N_surv + N_new
            A_s_mf = N_surv * a_grown + N_new * a_new
            A_mf[k + 1] = float(A_s_mf @ w_gt)

    # 2. Allocate integer lake counts across (n_gt, K_active) summing to N_lakes
    w_mat = np.broadcast_to(w_gt[:, None] / K_active, (n_gt, K_active)).copy()
    float_cnt = w_mat * N_lakes
    base_cnt = np.floor(float_cnt).astype(np.int64)
    if N_lakes < 5 * n_gt * K_active:
        p_flat = w_mat.ravel()
        p_flat /= p_flat.sum()
        cnt_init = rng.multinomial(N_lakes, p_flat).reshape(n_gt, K_active)
        w_per_lake = np.full((n_gt, K_active), 1.0 / N_lakes)
    else:
        rem = int(N_lakes - base_cnt.sum())
        if rem > 0:
            frac = (float_cnt - base_cnt).ravel()
            top = np.argpartition(frac, -rem)[-rem:]
            base_cnt.ravel()[top] += 1
        cnt_init = base_cnt
        w_per_lake = np.where(cnt_init > 0, w_mat / np.maximum(cnt_init, 1), 0.0)

    nz_gt, nz_sec = np.nonzero(cnt_init)
    n_cells = len(nz_gt)
    lam0_c = lam0_gt[nz_gt]
    g_c = g_gt[nz_gt]
    g_orig_c = g_orig_gt[nz_gt]
    theta_c = theta_gt[nz_gt]
    cnt0_c = cnt_init[nz_gt, nz_sec]
    w_c = w_per_lake[nz_gt, nz_sec]
    need_sec = (R0_cascade > 0.0) or R0_rising
    sec_cell_idx = [np.flatnonzero(nz_sec == s) for s in range(K_active)] if need_sec else None
    sec_tot_init = [int(np.sum(cnt0_c[idx])) for idx in sec_cell_idx] if need_sec else None

    T_mids = 0.5 * (T_arr[:-1] + T_arr[1:])
    if cv_reg > 0.0:
        sig_ln = math.sqrt(math.log(1.0 + cv_reg**2))
        mu_ln = -0.5 * sig_ln**2
        innov_sd = sig_ln * math.sqrt(max(0.0, 1.0 - phi_ar1**2))

    A_ens = np.empty((M_ens, n_steps + 1))
    A_ens[:, 0] = 1.0

    # Exact RNG sequence preserved when form_ratio == 0.0 so original scenarios match bit-for-bit
    chunk = 40
    for m0 in range(0, M_ens, chunk):
        m1 = min(M_ens, m0 + chunk)
        mc = m1 - m0
        alive = np.broadcast_to(cnt0_c, (mc, n_cells)).copy()
        a_bar_mc = np.ones((mc, n_cells)) if include_growth else None
        if cv_reg > 0.0:
            gs = rng.normal(mu_ln, sig_ln, size=(mc, K_active))
            prev_yr = 0
        for k in range(n_steps):
            m_mid = theta_c + alpha * T_mids[k]
            lam_base = np.where(m_mid < 0.0, lam0_c, lam0_c * J)
            if cv_reg > 0.0:
                cur_yr = int(math.floor(0.5 * (t_arr[k] + t_arr[k + 1])))
                if cur_yr > prev_yr:
                    for _ in range(cur_yr - prev_yr):
                        gs = mu_ln + phi_ar1 * (gs - mu_ln) + rng.normal(0.0, innov_sd, size=(mc, K_active))
                    prev_yr = cur_yr
                shock = np.exp(gs)[:, nz_sec]
                lam_eff = lam_base * shock
                p_dr = -np.expm1(-lam_eff * dt)
            else:
                lam_eff = np.broadcast_to(lam_base, (mc, n_cells))
                p_dr = np.broadcast_to(-np.expm1(-lam_base * dt), (mc, n_cells))
            drained = rng.binomial(alive, p_dr)
            alive_surv = alive - drained
            if form_ratio > 0.0:
                f_base = _eval_formation_rate(form_mode, form_ratio, m_mid, lam0_c, g_orig_c, T_mids[k], theta_c, J)
                mu_birth = cnt0_c * np.where(lam_eff > 1e-12, (f_base / lam_eff) * p_dr, f_base * dt)
                births = rng.poisson(mu_birth)
            else:
                births = None

            if include_growth:
                a_grown = 2.0 / (1.0 + (2.0 / np.clip(a_bar_mc, 1e-9, 1.999999) - 1.0) * np.exp(-g_c * dt))
                if births is not None:
                    a_new = 2.0 / (1.0 + 1.0 * np.exp(-0.5 * g_c * dt))
                    alive = alive_surv + births
                    tot_area_c = alive_surv * a_grown + births * a_new
                    a_bar_mc = np.where(alive > 0, tot_area_c / np.maximum(alive, 1), 1.0)
                else:
                    alive = alive_surv
                    a_bar_mc = a_grown
            else:
                alive = alive_surv + births if births is not None else alive_surv

            if need_sec:
                R0_cur = (0.85 * min(1.0, max(0.0, T_mids[k] / 2.0))) if R0_rising else R0_cascade
                if R0_cur > 0.0:
                    for s in range(K_active):
                        sidx = sec_cell_idx[s]
                        if len(sidx) == 0:
                            continue
                        cap_s = max(1, int(cascade_cap_frac * sec_tot_init[s]))
                        n_prim = np.sum(drained[:, sidx], axis=1)
                        nz_m = np.flatnonzero(n_prim > 0)
                        for mm in nz_m:
                            act = int(n_prim[mm])
                            extra = 0
                            while act > 0 and extra < cap_s:
                                nxt = int(rng.poisson(R0_cur * act))
                                extra_new = min(cap_s, extra + nxt)
                                act = extra_new - extra
                                extra = extra_new
                            if extra > 0:
                                cur_sec = alive[mm, sidx]
                                rem_tot = int(np.sum(cur_sec))
                                if rem_tot <= 0:
                                    continue
                                take = min(extra, rem_tot)
                                p_sec = cur_sec / rem_tot
                                extra_vec = rng.multinomial(take, p_sec)
                                alive[mm, sidx] = np.maximum(0, cur_sec - extra_vec)

            if include_growth:
                A_ens[m0:m1, k + 1] = (alive * a_bar_mc) @ w_c
            else:
                A_ens[m0:m1, k + 1] = alive @ w_c

    # Compute R(w) on warming segment ONLY, plus matched-depletion exponential benchmark!
    T_w = T_arr[: n_warm + 1]
    A_mf_w = A_mf[: n_warm + 1]
    A_ens_w = A_ens[:, : n_warm + 1]
    A_mean_w = np.mean(A_ens_w, axis=0)
    m_mf = slope_amplification(T_w, A_mf_w, w=0.5)
    m_mean = slope_amplification(T_w, A_mean_w, w=0.5)
    a_end = float(A_mean_w[-1])
    if 0.0 < a_end < 1.0:
        x_m = -math.log(a_end)
        A_exp_m = np.exp(-x_m * (T_w - T_w[0]) / (T_w[-1] - T_w[0]))
        R_matched_depl = slope_amplification(T_w, A_exp_m, w=0.5)["R_w"]
    else:
        R_matched_depl = 1.0
    R_ens_05, max_rate_05, _ = slope_amplification_batch(T_w, A_ens_w, w=0.5)
    R_ens_025, _, _ = slope_amplification_batch(T_w, A_ens_w, w=0.25)
    R_ens_10, _, _ = slope_amplification_batch(T_w, A_ens_w, w=1.0)
    # Window-scale single-realization gross variation over non-overlapping 0.5 C steps (8 bins across [0, 4] C)
    T_bins = np.linspace(T_w[0], T_w[-1], int(round((T_w[-1] - T_w[0]) / 0.5)) + 1)
    A_bins = np.vstack([np.interp(T_bins, T_w, row) for row in A_ens_w])
    gross_win_rate = np.sum(np.abs(np.diff(A_bins, axis=1)), axis=1) / (T_w[-1] - T_w[0])
    with np.errstate(divide="ignore", invalid="ignore"):
        R_gross_win_05 = np.where(gross_win_rate > 1e-12, max_rate_05 / gross_win_rate, np.nan)

    out = {
        "T_warm": T_w,
        "A_mf_warm": A_mf_w,
        "A_mean_warm": A_mean_w,
        "A_q05_warm": np.quantile(A_ens_w, 0.05, axis=0),
        "A_q95_warm": np.quantile(A_ens_w, 0.95, axis=0),
        "A_max_warm": float(np.max(A_mean_w)),
        "A_end_warm": a_end,
        "A_end_plateau": float(np.mean(A_ens[:, -1])),
        "committed_extra_loss": float(A_mean_w[-1] - np.mean(A_ens[:, -1])),
        "R_mf_w05": m_mf["R_w"],
        "R_gross_mf_w05": m_mf["R_w_gross"],
        "R_mean_w05": m_mean["R_w"],
        "R_gross_mean_w05": m_mean["R_w_gross"],
        "R_matched_depletion_w05": float(R_matched_depl),
        "R_excess_vs_depletion": float(m_mean["R_w"] / R_matched_depl) if R_matched_depl > 0 else np.nan,
        "R_ens_w05_q50": float(np.nanmedian(R_ens_05)),
        "R_ens_w05_q95": float(np.nanquantile(R_ens_05, 0.95)),
        "R_gross_win_w05_q50": float(np.nanmedian(R_gross_win_05)),
        "R_gross_win_w05_q95": float(np.nanquantile(R_gross_win_05, 0.95)),
        "R_gross_win_w05_max": float(np.nanmax(R_gross_win_05)),
        "R_ens_w025_q95": float(np.nanquantile(R_ens_025, 0.95)),
        "R_ens_w10_q95": float(np.nanquantile(R_ens_10, 0.95)),
        "T_star_mf": m_mf["T_star"],
        "max_drop_frac_mf": m_mf["max_drop_frac"],
        "t_all": t_arr,
        "A_mean_all": np.mean(A_ens, axis=0),
    }
    return out


def pillar3_panarctic_simulations(cv_shock_pan):
    groups_tk = build_panarctic_population("thermokarst_ice_rich")
    groups_all = build_panarctic_population("all_lakes")
    # Compute effective baseline MAAT mean & SD of the two populations
    def maat_moments(groups):
        w = np.array([g["weight"] for g in groups])
        m = np.array([g["mu_MAAT"] for g in groups])
        s = np.array([g["sigma_MAAT"] for g in groups])
        mu = float(np.sum(w * m))
        var = float(np.sum(w * (s**2 + (m - mu) ** 2)))
        return mu, math.sqrt(var)

    maat_tk = maat_moments(groups_tk)
    maat_all = maat_moments(groups_all)

    # Note: K_eff = 21 with cv_reg = 1.0 matches pan-Arctic cv_shock_pan ~ 0.218
    cv_reg_match = cv_shock_pan * math.sqrt(21.0)

    # Non-double-counted scale-1 balanced growth+formation population (0.5*g_ann + f = lam0 -> Gamma_0 = 1.0)
    groups_bal1 = [dict(g, g_ann=g["lam0"]) for g in groups_tk]

    scenarios_spec = [
        ("S0_Null_Smooth_Indep",           groups_tk, dict(J=1.0,  hazard_scale=1.0,  cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=True,  maat_scale=1.0)),
        ("S0b_Null_Nitze2020_Rate",        groups_tk, dict(J=1.0,  hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, maat_scale=1.0)),
        ("S1a_0C_Cliff_J10_Chen_TK",       groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, maat_scale=1.0)),
        ("S1b_0C_Cliff_J10_Nitze_TK",      groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, maat_scale=1.0)),
        ("S1c_0C_Cliff_J10_Nitze_All",     groups_all,dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, maat_scale=1.0)),
        ("S1d_0C_Cliff_J10_Nitze_Growth",  groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=True,  maat_scale=1.0)),
        ("S2a_Cox_Shocks_K21_ChenMatched", groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, maat_scale=1.0)),
        ("S2b_Cox_Shocks_K21_Nitze_AR05",  groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=cv_reg_match,  phi_ar1=0.5, R0_cascade=0.0,  include_growth=False, maat_scale=1.0)),
        ("S2c_Cox_Strong_K4_CV1_AR05",     groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=1.0, K_eff=4,  phi_ar1=0.5, R0_cascade=0.0,  include_growth=False, maat_scale=1.0)),
        ("S3_Cascade_R0_07_Calibrated",    groups_tk, dict(J=10.9, hazard_scale=3.0,  cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.7,  cascade_cap_frac=0.05, include_growth=False, maat_scale=1.0)),
        ("S3_Cascade_R0_07_Cap100",        groups_tk, dict(J=10.9, hazard_scale=3.0,  cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.7,  cascade_cap_frac=1.00, include_growth=False, maat_scale=1.0)),
        ("S3b_Cascade_Rising_R0_0_to_085", groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.0,  R0_rising=True, cascade_cap_frac=0.05, include_growth=False, maat_scale=1.0)),
        ("S3b_Cascade_Rising_Cap100",      groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.0,  R0_rising=True, cascade_cap_frac=1.00, include_growth=False, maat_scale=1.0)),
        ("S4_Hyp_NarrowMAAT_015x_Cliff",   groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, maat_scale=0.15, maat_shift=-1.0)),
        ("S4b_Hyp_SlowWarm_Narrow_J50",    groups_tk, dict(J=50.0, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, maat_scale=0.15, maat_shift=-1.0, dTdt=0.01)),
        ("S4c_Hyp_SingleBand_m6_sd05",     groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, force_single_maat=(-6.0, 0.5))),
        # Round 1 additions (lake formation + combined formation/growth; hazard_scale=30 MC check)
        ("S1a_Form1_Const",                groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, form_ratio=1.0, form_mode="const")),
        ("S1a_Growth_Form1_Const",         groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=True,  form_ratio=1.0, form_mode="const")),
        ("S1b_Form05_Const",               groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, form_ratio=0.5, form_mode="const")),
        ("S1b_Form1_Const",                groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, form_ratio=1.0, form_mode="const")),
        ("S1b_Form1_PFOnly",               groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, form_ratio=1.0, form_mode="permafrost_only")),
        ("S1d_Growth_Form1_Const",         groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=True,  form_ratio=1.0, form_mode="const")),
        ("S1d_Growth_Form1_PFOnly",        groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=True,  form_ratio=1.0, form_mode="permafrost_only")),
        ("S2b_Cox_Form1_Growth",           groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=cv_reg_match,  phi_ar1=0.5, R0_cascade=0.0,  include_growth=True,  form_ratio=1.0, form_mode="const")),
        ("S3_Cascade_Form1_Growth",        groups_tk, dict(J=10.9, hazard_scale=3.0,  cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.7,  cascade_cap_frac=0.05, include_growth=True, form_ratio=1.0, form_mode="const")),
        ("S3b_RisingCasc_Form1_Growth",    groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.0,  R0_rising=True, cascade_cap_frac=0.05, include_growth=True, form_ratio=1.0, form_mode="const")),
        ("S3b_RisingCasc_Form1_Cap100",    groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.0,  R0_rising=True, cascade_cap_frac=1.00, include_growth=False, form_ratio=1.0, form_mode="const")),
        ("S4c_Form1_Const",                groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, force_single_maat=(-6.0, 0.5), form_ratio=1.0, form_mode="const")),
        ("S4c_Form1_PFOnly",               groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, force_single_maat=(-6.0, 0.5), form_ratio=1.0, form_mode="permafrost_only")),
        ("S1b_HS30_NoForm",                groups_tk, dict(J=10.9, hazard_scale=30.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False)),
        ("S1b_HS30_Form1_Const",           groups_tk, dict(J=10.9, hazard_scale=30.0, cv_reg=0.0,           phi_ar1=0.0, R0_cascade=0.0,  include_growth=False, form_ratio=1.0, form_mode="const")),
        # Round 2 additions (Point 1: scale-1 growth+form with Cox shocks; balanced total-gain control; uncapped rising cascade + growth)
        ("S1a_Growth_Form1_Cox_AR0",       groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=cv_reg_match,  phi_ar1=0.0, R0_cascade=0.0,  include_growth=True,  form_ratio=1.0, form_mode="const")),
        ("S1a_Growth_Form1_Cox_AR05",      groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=cv_reg_match,  phi_ar1=0.5, R0_cascade=0.0,  include_growth=True,  form_ratio=1.0, form_mode="const")),
        ("S1a_Growth_Form1_PF_Cox_AR05",   groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=cv_reg_match,  phi_ar1=0.5, R0_cascade=0.0,  include_growth=True,  form_ratio=1.0, form_mode="permafrost_only")),
        ("S1a_Form1_Cox_AR05",             groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=cv_reg_match,  phi_ar1=0.5, R0_cascade=0.0,  include_growth=False, form_ratio=1.0, form_mode="const")),
        ("S1a_Growth_Form0_Cox_AR05",      groups_tk, dict(J=10.9, hazard_scale=1.0,  cv_reg=cv_reg_match,  phi_ar1=0.5, R0_cascade=0.0,  include_growth=True,  form_ratio=0.0, form_mode="const")),
        ("S1a_BalTotalGain_Cox_AR05",      groups_bal1, dict(J=10.9, hazard_scale=1.0, cv_reg=cv_reg_match, phi_ar1=0.5, R0_cascade=0.0,  include_growth=True,  form_ratio=0.5, form_mode="const")),
        ("S3b_RisingCasc_Form1_Growth_Cap100", groups_tk, dict(J=10.9, hazard_scale=10.0, cv_reg=cv_reg_match, phi_ar1=0.0, R0_cascade=0.0, R0_rising=True, cascade_cap_frac=1.00, include_growth=True, form_ratio=1.0, form_mode="const")),
    ]

    scen_results = {}
    scen_traces = {}
    for idx, (name, grps, kw) in enumerate(scenarios_spec):
        # Use n_theta=12 for K>1 shock scenarios (checked vs n_theta=24 in convergence table)
        nt_def = 12 if kw.get("cv_reg", 0.0) > 0.0 else 24
        kw_run = dict(N_lakes=12000, M_ens=160, T_max=4.0, dTdt=0.02, dt=1.0, alpha=3.0,
                      hold_plateau_yr=200.0, seed=100 + idx, n_theta=nt_def)
        kw_run.update(kw)
        out = run_panarctic_ensemble(grps, **kw_run)
        scen_results[name] = {k: v for k, v in out.items() if not isinstance(v, np.ndarray)}
        scen_traces[name] = {
            "T_warm": out["T_warm"],
            "A_mean_warm": out["A_mean_warm"],
            "A_q05_warm": out["A_q05_warm"],
            "A_q95_warm": out["A_q95_warm"],
            "t_all": out["t_all"],
            "A_mean_all": out["A_mean_all"],
        }
        print(f"    done {name}: A(4C)={out['A_end_warm']:.3f}, R_mean={out['R_mean_w05']:.3f}, R_95={out['R_ens_w05_q95']:.3f}", flush=True)

    # Convergence check (+1 refinement beyond relied-on N=12000, M=160, dt=1.0, plus real Chen 2023 N=5.83M!)
    conv_abm = []
    for N_c, M_c, dt_c, nt_c in [(2000, 40, 2.0, 6), (6000, 80, 1.0, 8), (12000, 160, 1.0, 12), (24000, 320, 0.5, 16), (5830000, 160, 1.0, 12)]:
        out_c = run_panarctic_ensemble(
            groups_tk, N_lakes=N_c, M_ens=M_c, T_max=4.0, dTdt=0.02, dt=dt_c, alpha=3.0,
            J=10.9, hazard_scale=10.0, K_eff=21, cv_reg=cv_reg_match, phi_ar1=0.0, seed=500, n_theta=nt_c
        )
        conv_abm.append({
            "N_lakes": N_c, "M_ens": M_c, "dt_yr": dt_c, "n_theta": nt_c,
            "A_end_4C": out_c["A_end_warm"],
            "R_mf_w05": out_c["R_mf_w05"],
            "R_mean_w05": out_c["R_mean_w05"],
            "R_ens_w05_q95": out_c["R_ens_w05_q95"],
        })
        print(f"    conv N={N_c}, M={M_c}, dt={dt_c}, nt={nt_c}: R_mean={out_c['R_mean_w05']:.4f}, R_95={out_c['R_ens_w05_q95']:.4f}", flush=True)

    # Convergence check for Poisson-Binomial formation mode (S2b with form_ratio=1.0, +1 refinement & real N)
    conv_form = []
    for N_c, M_c, dt_c, nt_c in [(12000, 160, 1.0, 12), (24000, 320, 0.5, 16), (5830000, 160, 1.0, 12)]:
        out_cf = run_panarctic_ensemble(
            groups_tk, N_lakes=N_c, M_ens=M_c, T_max=4.0, dTdt=0.02, dt=dt_c, alpha=3.0,
            J=10.9, hazard_scale=10.0, K_eff=21, cv_reg=cv_reg_match, phi_ar1=0.0,
            form_ratio=1.0, form_mode="const", seed=510, n_theta=nt_c
        )
        conv_form.append({
            "N_lakes": N_c, "M_ens": M_c, "dt_yr": dt_c, "n_theta": nt_c,
            "A_end_4C": out_cf["A_end_warm"],
            "R_mf_w05": out_cf["R_mf_w05"],
            "R_mean_w05": out_cf["R_mean_w05"],
            "R_ens_w05_q95": out_cf["R_ens_w05_q95"],
        })
        print(f"    conv(form=1) N={N_c}, M={M_c}, dt={dt_c}, nt={nt_c}: R_mean={out_cf['R_mean_w05']:.4f}, R_95={out_cf['R_ens_w05_q95']:.4f}", flush=True)

    # -----------------------------------------------------------------------
    # Extension 1 (Point 1): Mean-field formation-rate sweeps + exact thresholds
    # -----------------------------------------------------------------------
    form_sweep = {}
    fr_grid = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0]
    for s_lbl, s_kw in [
        ("S1a_Chen_TK",       dict(hazard_scale=1.0,  include_growth=False)),
        ("S1b_Nitze_TK",      dict(hazard_scale=10.0, include_growth=False)),
        ("S1d_Nitze_Growth",  dict(hazard_scale=10.0, include_growth=True)),
        ("S4c_SingleBand_m6", dict(hazard_scale=10.0, include_growth=False, force_single_maat=(-6.0, 0.5))),
    ]:
        form_sweep[s_lbl] = {}
        modes = ["const", "permafrost_only", "permafrost_ramp"] if s_lbl == "S1b_Nitze_TK" else ["const", "permafrost_only"]
        for fm in modes:
            rows_fm = []
            for fr in fr_grid:
                r = panarctic_meanfield_eval(groups_tk, form_ratio=fr, form_mode=fm, **s_kw)
                r["form_ratio"] = fr
                rows_fm.append(r)
            form_sweep[s_lbl][fm] = rows_fm
    # Nitze (2018) observed gross-gain formation sensitivity
    nitze_gain_rows = []
    for hs_ng in [1.0, 10.0]:
        for fm_ng in ["nitze_gain_const", "nitze_gain_pf"]:
            for mult_ng in [0.5, 1.0, 2.0]:
                r = panarctic_meanfield_eval(groups_tk, hazard_scale=hs_ng, form_ratio=mult_ng, form_mode=fm_ng)
                r.update({"hazard_scale": hs_ng, "form_mode": fm_ng, "gain_mult": mult_ng})
                nitze_gain_rows.append(r)
    form_sweep["nitze_2018_gain_as_formation"] = nitze_gain_rows
    # Exact R=3 crossing points in form_ratio + exact gamma=1 scaling identity check
    form_sweep["exact_R3_form_ratio_crossings"] = {
        "S4c_m6_const": float(optimize.brentq(lambda f: panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, force_single_maat=(-6.0, 0.5), form_ratio=f, form_mode="const")["R_w05"] - 3.0, 0.0, 1.0)),
        "S4c_m6_pf_only": float(optimize.brentq(lambda f: panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, force_single_maat=(-6.0, 0.5), form_ratio=f, form_mode="permafrost_only")["R_w05"] - 3.0, 0.0, 1.0)),
        "S1b_const": float(optimize.brentq(lambda f: panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, form_ratio=f, form_mode="const")["R_w05"] - 3.0, 1.0, 3.0)),
        "S1b_pf_only": float(optimize.brentq(lambda f: panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, form_ratio=f, form_mode="permafrost_only")["R_w05"] - 3.0, 1.0, 3.5)),
        "S1d_const": float(optimize.brentq(lambda f: panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, include_growth=True, form_ratio=f, form_mode="const")["R_w05"] - 3.0, 1.0, 3.0)),
        "S1d_pf_only": float(optimize.brentq(lambda f: panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, include_growth=True, form_ratio=f, form_mode="permafrost_only")["R_w05"] - 3.0, 1.0, 3.5)),
    }
    # Verify exact gamma=1 identity: R_const == R_pf_only when all strata share J and start at A=1
    _r_c1 = panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, form_ratio=1.0, form_mode="const", truncate_zero=True)["R_w05"]
    _r_p1 = panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, form_ratio=1.0, form_mode="permafrost_only", truncate_zero=True)["R_w05"]
    form_sweep["gamma1_const_vs_pf_identity_abs_diff"] = abs(_r_c1 - _r_p1)
    print("    done formation_rate_sweep + exact crossings", flush=True)

    # -----------------------------------------------------------------------
    # Extension 2 (Point 2): S4c band-center sweep (MF + MC, f=0 and f=1)
    # -----------------------------------------------------------------------
    s4c_center_rows = []
    for idx_m, mu_c in enumerate([-10.0, -8.0, -6.0, -5.0, -4.0, -3.0, -2.0, -1.0]):
        out0 = run_panarctic_ensemble(
            groups_tk, N_lakes=12000, M_ens=160, T_max=4.0, dTdt=0.02, dt=1.0, alpha=3.0,
            J=10.9, hazard_scale=10.0, force_single_maat=(mu_c, 0.5), form_ratio=0.0,
            seed=600 + idx_m, n_theta=24
        )
        out1 = run_panarctic_ensemble(
            groups_tk, N_lakes=12000, M_ens=160, T_max=4.0, dTdt=0.02, dt=1.0, alpha=3.0,
            J=10.9, hazard_scale=10.0, force_single_maat=(mu_c, 0.5), form_ratio=1.0, form_mode="const",
            seed=620 + idx_m, n_theta=24
        )
        s4c_center_rows.append({
            "mu_MAAT_C": mu_c,
            "no_form": {
                "A_end_4C": out0["A_end_warm"], "R_mf_w05": out0["R_mf_w05"],
                "R_mean_w05": out0["R_mean_w05"], "R_ens_w05_q95": out0["R_ens_w05_q95"],
                "R_depl_w05": out0["R_matched_depletion_w05"], "R_exc": out0["R_excess_vs_depletion"],
                "T_star": out0["T_star_mf"],
            },
            "form1_const": {
                "A_end_4C": out1["A_end_warm"], "R_mf_w05": out1["R_mf_w05"],
                "R_mean_w05": out1["R_mean_w05"], "R_ens_w05_q95": out1["R_ens_w05_q95"],
                "T_star": out1["T_star_mf"],
            },
        })
    mu_s4c_crit_mf = float(optimize.brentq(
        lambda m: panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, force_single_maat=(m, 0.5), form_ratio=0.0)["R_w05"] - 3.0,
        -6.0, -3.0
    ))
    s4c_center_sweep = {"mu_crit_R3_no_form_C": mu_s4c_crit_mf, "rows": s4c_center_rows}
    print(f"    done s4c_center_sweep (no-form crosses R=3 at mu={mu_s4c_crit_mf:.2f} C)", flush=True)

    # -----------------------------------------------------------------------
    # Extension 3 (Point 3): Model parameter provenance & sensitivity sweeps
    # -----------------------------------------------------------------------
    hs_sweep = []
    for hs in [0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0]:
        r0 = panarctic_meanfield_eval(groups_tk, hazard_scale=hs, form_ratio=0.0)
        r0_j1 = panarctic_meanfield_eval(groups_tk, J=1.0, hazard_scale=hs, form_ratio=0.0)
        r1c = panarctic_meanfield_eval(groups_tk, hazard_scale=hs, form_ratio=1.0, form_mode="const")
        r1p = panarctic_meanfield_eval(groups_tk, hazard_scale=hs, form_ratio=1.0, form_mode="permafrost_only")
        r1b = panarctic_meanfield_eval(groups_tk, hazard_scale=hs, form_ratio=1.0, form_mode="const_init_balance")
        hs_sweep.append({
            "hazard_scale": hs,
            "lam0_weighted_mean": r0["lam0_weighted_mean"],
            "no_form": r0,
            "no_cliff_J1": r0_j1,
            "form1_const": r1c,
            "form1_pf_only": r1p,
            "form1_init_bal": r1b,
        })
    hs_crit_no_form = float(optimize.brentq(
        lambda h: panarctic_meanfield_eval(groups_tk, hazard_scale=h, form_ratio=0.0)["R_w05"] - 3.0,
        20.0, 50.0
    ))

    tk_sweep = []
    for tkm in [1.0, 1.5, 2.5, 4.0, 5.0]:
        tk_sweep.append({
            "tk_mult": tkm,
            "no_form": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, tk_mult_override=tkm, form_ratio=0.0),
            "form1_const": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, tk_mult_override=tkm, form_ratio=1.0, form_mode="const"),
        })

    zm_variants = [
        ("baseline",  {"C": 0.7, "D": 2.0, "S": 1.3, "I": 1.0}),
        ("uniform",   {"C": 1.0, "D": 1.0, "S": 1.0, "I": 1.0}),
        ("steep_DS",  {"C": 0.5, "D": 3.0, "S": 1.5, "I": 1.0}),
        ("extreme_D", {"C": 0.3, "D": 4.0, "S": 2.0, "I": 1.0}),
        ("C_heavy",   {"C": 1.5, "D": 1.0, "S": 1.0, "I": 1.0}),
    ]
    zm_sweep = []
    for zlbl, zm in zm_variants:
        zm_sweep.append({
            "label": zlbl, "zone_mult": zm,
            "no_form": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, zone_mult_override=zm, form_ratio=0.0),
            "form1_const": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, zone_mult_override=zm, form_ratio=1.0, form_mode="const"),
        })

    maat_shift_sweep = []
    for ms in [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0]:
        maat_shift_sweep.append({
            "maat_shift_C": ms,
            "no_form": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, maat_shift=ms, form_ratio=0.0),
            "form1_const": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, maat_shift=ms, form_ratio=1.0, form_mode="const"),
        })

    maat_scale_sweep = []
    for msc in [0.25, 0.5, 1.0, 1.5, 2.0]:
        maat_scale_sweep.append({
            "maat_scale": msc,
            "no_form": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, maat_scale=msc, form_ratio=0.0),
            "no_form_trunc0": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, maat_scale=msc, form_ratio=0.0, truncate_zero=True),
            "form1_const": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, maat_scale=msc, form_ratio=1.0, form_mode="const"),
        })

    structural_checks = {
        "S1b_baseline": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0),
        "S1b_truncate_zero": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, truncate_zero=True),
        "S1b_equalize_transects": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, equalize_transects=True),
        "S1b_equalize_transects_trunc0": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, equalize_transects=True, truncate_zero=True),
        "compound_warm2C_hs20_no_form": panarctic_meanfield_eval(groups_tk, hazard_scale=20.0, maat_shift=2.0, form_ratio=0.0),
        "compound_warm2C_hs20_form1": panarctic_meanfield_eval(groups_tk, hazard_scale=20.0, maat_shift=2.0, form_ratio=1.0, form_mode="const"),
        "compound_warm2C_narrow05_steepZM_no_form": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, maat_shift=2.0, maat_scale=0.5, zone_mult_override={"C":0.5,"D":3.0,"S":1.5,"I":1.0}, form_ratio=0.0),
        "compound_warm2C_narrow05_steepZM_form1": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, maat_shift=2.0, maat_scale=0.5, zone_mult_override={"C":0.5,"D":3.0,"S":1.5,"I":1.0}, form_ratio=1.0, form_mode="const"),
    }

    c_only_shift_sweep = []
    for dC in [0.0, 2.0, 3.0, 4.0, 5.0]:
        ms_mod = {t: {z: (m + (dC if z == "C" else 0.0), s) for z, (m, s) in zd.items()} for t, zd in DEFAULT_MAAT_SPECS.items()}
        g_mod = build_panarctic_population("thermokarst_ice_rich", maat_specs=ms_mod)
        mu_e, sd_e = maat_moments(g_mod)
        c_only_shift_sweep.append({
            "C_shift_C": dC,
            "eff_MAAT_mean_C": mu_e,
            "eff_MAAT_sd_C": sd_e,
            "no_form": panarctic_meanfield_eval(g_mod, hazard_scale=10.0, form_ratio=0.0),
            "form1_const": panarctic_meanfield_eval(g_mod, hazard_scale=10.0, form_ratio=1.0, form_mode="const"),
        })

    parameter_sensitivity = {
        "model_parameters": {
            "maat_specs_C_mean_sd": DEFAULT_MAAT_SPECS,
            "zone_mult": DEFAULT_ZONE_MULT,
            "tk_mult_ice_rich": DEFAULT_TK_MULT,
            "hazard_scale_scenarios": {"S0_S1a_S2a": 1.0, "S3": 3.0, "S0b_S1b_S1c_S1d_S2b_S2c_S3b_S4": 10.0},
            "growth_rate_clamp_yr": [0.0, 0.01],
            "logistic_area_cap_mult": 2.0,
        },
        "hs_crit_R3_no_form": hs_crit_no_form,
        "hs_crit_lam0_weighted_mean": float(sum(g["weight"] * g["lam0"] * hs_crit_no_form for g in groups_tk)),
        "hazard_scale_sweep": hs_sweep,
        "tk_mult_sweep": tk_sweep,
        "zone_mult_sweep": zm_sweep,
        "maat_shift_sweep": maat_shift_sweep,
        "maat_scale_sweep": maat_scale_sweep,
        "c_only_shift_sweep": c_only_shift_sweep,
        "structural_and_compound": structural_checks,
    }
    print(f"    done parameter_sensitivity (S1b no-form crosses R=3 at hs={hs_crit_no_form:.2f})", flush=True)

    # 2D Phase Diagram A: (sigma_MAAT / alpha, J = lam1/lam0) at Nitze2020 rate (lam0=3.82e-3) and Chen2023 rate (2.44e-4)
    T_pd = np.linspace(0.0, 4.0, 201)
    sigT_vals = np.linspace(0.15, 2.0, 30)  # deg C global equivalent = sigma_MAAT / alpha
    J_vals = np.geomspace(1.0, 100.0, 28)
    alpha_pd = 3.0
    # Compute 2D grids for mu = -6 C (background) plus extra means (-10, -4, -2 C) for R=3 contour overlays
    R_grids_nitze_by_mu = {}
    R_grids_chen_by_mu = {}
    for mu_pd in [-10.0, -6.0, -4.0, -2.0]:
        Rn = np.empty((len(J_vals), len(sigT_vals)))
        Rc = np.empty((len(J_vals), len(sigT_vals)))
        for i, Jv in enumerate(J_vals):
            for j, stv in enumerate(sigT_vals):
                sig_m = stv * alpha_pd
                Sn = survival_hazard_curve(T_pd, 3.82e-3, 3.82e-3 * Jv, 0.02, alpha_pd, "gaussian", 400, {"mu": mu_pd, "sigma": sig_m}, truncate_le_Tc=True)
                Sc = survival_hazard_curve(T_pd, 2.44e-4, 2.44e-4 * Jv, 0.02, alpha_pd, "gaussian", 400, {"mu": mu_pd, "sigma": sig_m}, truncate_le_Tc=True)
                Rn[i, j] = slope_amplification(T_pd, Sn, w=0.5)["R_w"]
                Rc[i, j] = slope_amplification(T_pd, Sc, w=0.5)["R_w"]
        R_grids_nitze_by_mu[str(int(mu_pd))] = Rn
        R_grids_chen_by_mu[str(int(mu_pd))] = Rc
    R_grid_nitze = R_grids_nitze_by_mu["-6"]
    R_grid_chen = R_grids_chen_by_mu["-6"]

    # Exact brentq R=3.0 intercepts on truncate_le_Tc=True (n_theta=1600, dT=0.01) across mu_MAAT AND form_ratio in {0, 1}
    T_ex = np.linspace(0.0, 4.0, 401)
    def R_eval_mu(lam0, Jv, stv, mu_m=-6.0, fr=0.0):
        Sc = survival_hazard_curve_with_formation(
            T_ex, lam0, lam0 * Jv, 0.02, alpha_pd, mu_m, stv * alpha_pd,
            form_ratio=fr, form_mode="const", n_theta=1600, truncate_le_Tc=True
        )
        return slope_amplification(T_ex, Sc, w=0.5)["R_w"]

    exact_bnds = {}
    for lbl, l0 in [("Nitze2020", 3.82e-3), ("Chen2023", 2.44e-4)]:
        max_sigT_J100 = float(optimize.brentq(lambda s: R_eval_mu(l0, 100.0, s, -6.0, 0.0) - 3.0, 0.05, 1.0))
        min_J_s015 = float(optimize.brentq(lambda j: R_eval_mu(l0, j, 0.15, -6.0, 0.0) - 3.0, 1.0, 150.0))
        min_J_s001 = float(optimize.brentq(lambda j: R_eval_mu(l0, j, 0.01, -6.0, 0.0) - 3.0, 1.0, 150.0))
        exact_bnds[lbl] = {
            "mu_MAAT_C": -6.0,
            "max_sigT_at_J100": max_sigT_J100,
            "max_sigMAAT_at_J100": max_sigT_J100 * alpha_pd,
            "min_J_at_sigT_015": min_J_s015,
            "min_J_at_sigT_001": min_J_s001,
            "R_at_sigT_133_J109": float(R_eval_mu(l0, 10.9, 1.3333, -6.0, 0.0)),
            "R_at_sigT_001_J109": float(R_eval_mu(l0, 10.9, 0.01, -6.0, 0.0)),
        }

    mu_sens_bnds = {}
    for lbl, l0 in [("Nitze2020", 3.82e-3), ("Chen2023", 2.44e-4)]:
        rows_mu = []
        for mu_m in [-10.0, -8.0, -6.0, -4.0, -3.0, -2.0, -1.0]:
            for fr in [0.0, 1.0]:
                def _root(fn, a, b):
                    fa, fb = fn(a), fn(b)
                    if fa * fb > 0:
                        return None
                    return float(optimize.brentq(fn, a, b))
                max_st_100 = _root(lambda s: R_eval_mu(l0, 100.0, s, mu_m, fr) - 3.0, 0.01, 5.0)
                max_st_109 = _root(lambda s: R_eval_mu(l0, 10.9, s, mu_m, fr) - 3.0, 0.01, 5.0)
                min_J_015 = _root(lambda j: R_eval_mu(l0, j, 0.15, mu_m, fr) - 3.0, 1.01, 500.0)
                # Check if already >= 3 at J=1.01 (happens when fr=1 and mu <= -8 C!)
                R_at_J101_015 = float(R_eval_mu(l0, 1.01, 0.15, mu_m, fr))
                if max_st_100 is not None:
                    sig_mb = max_st_100 * alpha_pd
                    b_tr = (0.0 - mu_m) / sig_mb
                    _, var_tr = stats.truncnorm.stats(-np.inf, b_tr, loc=mu_m, scale=sig_mb, moments="mv")
                    post_tr_sd_a = float(math.sqrt(float(var_tr)) / alpha_pd)
                else:
                    post_tr_sd_a = None
                rows_mu.append({
                    "mu_MAAT_C": mu_m,
                    "form_ratio": fr,
                    "max_sigT_at_J100": max_st_100,
                    "max_sigMAAT_at_J100": (max_st_100 * alpha_pd) if max_st_100 is not None else None,
                    "post_trunc_sd_over_alpha_at_J100": post_tr_sd_a,
                    "max_sigT_at_J109": max_st_109,
                    "min_J_at_sigT_015": min_J_015,
                    "R_at_J101_sigT015": R_at_J101_015,
                    "R_at_sigT_133_J109": float(R_eval_mu(l0, 10.9, 1.3333, mu_m, fr)),
                    "R_at_sigT_015_J109": float(R_eval_mu(l0, 10.9, 0.15, mu_m, fr)),
                })
        mu_sens_bnds[lbl] = rows_mu
    exact_bnds["mu_sensitivity_R3_boundaries"] = mu_sens_bnds
    # Verify survival_hazard_curve_with_formation matches survival_hazard_curve at fr=0
    _s_old = survival_hazard_curve(T_ex, 3.82e-3, 3.82e-3 * 10.9, 0.02, alpha_pd, "gaussian", 1600, {"mu": -6.0, "sigma": 1.5}, truncate_le_Tc=True)
    _s_new = survival_hazard_curve_with_formation(T_ex, 3.82e-3, 3.82e-3 * 10.9, 0.02, alpha_pd, -6.0, 1.5, form_ratio=0.0, truncate_le_Tc=True)
    exact_bnds["formation_formula_fr0_max_abs_err"] = float(np.max(np.abs(_s_old - _s_new)))
    # Post-truncation moments of N(-6, 4^2) | theta <= 0
    _b_tr = (0.0 - (-6.0)) / 4.0
    _mean_tr, _var_tr = stats.truncnorm.stats(-np.inf, _b_tr, loc=-6.0, scale=4.0, moments="mv")
    exact_bnds["trunc_N_m6_s4_moments"] = {"mean_C": float(_mean_tr), "sd_C": float(np.sqrt(_var_tr)), "sd_over_alpha_C": float(np.sqrt(_var_tr) / alpha_pd)}
    # Exact weighted mean baseline hazards for scenario populations
    wmean_lam0_tk10 = float(sum(g["weight"] * g["lam0"] * 10.0 for g in groups_tk))
    wmean_lam0_all10 = float(sum(g["weight"] * g["lam0"] * 10.0 for g in groups_all))
    exact_bnds["weighted_mean_lam0"] = {
        "tk_ice_rich_hazard_scale10": wmean_lam0_tk10,
        "tk_ice_rich_1_over_lam1_J109_yr": 1.0 / (wmean_lam0_tk10 * 10.9),
        "all_lakes_hazard_scale10": wmean_lam0_all10,
        "Da_narrow_m6_sd05_dT002_a3": (3.82e-3 * 9.9 * 0.5) / (3.0 * 0.02),
        "Da_narrow_m6_sd05_dT001_a35": (3.82e-3 * 9.9 * 0.5) / (3.5 * 0.01),
    }
    print("    done phase_diagram_A + exact brentq bounds", flush=True)

    # 2D Phase Diagram B: (K_eff, phi_ar1) for 95th-percentile R_95(w=0.5 C) with cv_reg=1.0, lam0=3.82e-3
    K_vals = [1, 2, 4, 8, 16, 32]
    phi_vals = [0.0, 0.3, 0.5, 0.7, 0.85]
    R95_grid = np.empty((len(phi_vals), len(K_vals)))
    rng_b = np.random.default_rng(RNG_SEED + 99)
    n_yr = 200; T_yr = np.linspace(0.0, 4.0, n_yr + 1); M_b = 1000
    sig_ln = math.sqrt(math.log(1.0 + 1.0**2))  # cv_reg = 1.0
    mu_ln = -0.5 * sig_ln**2
    lam0_b = 3.82e-3
    for i, phi in enumerate(phi_vals):
        innov_sd = sig_ln * math.sqrt(1.0 - phi**2)
        for j, K in enumerate(K_vals):
            # Shock averaged across K sectors
            g = np.empty((M_b, n_yr, K))
            g[:, 0, :] = rng_b.normal(mu_ln, sig_ln, size=(M_b, K))
            for t in range(1, n_yr):
                g[:, t, :] = mu_ln + phi * (g[:, t - 1, :] - mu_ln) + rng_b.normal(0.0, innov_sd, size=(M_b, K))
            Mbar = np.mean(np.exp(g), axis=2)  # (M_b, n_yr)
            A = np.ones((M_b, n_yr + 1))
            A[:, 1:] = np.exp(-lam0_b * np.cumsum(Mbar, axis=1))
            R_arr, _, _ = slope_amplification_batch(T_yr, A, w=0.5)
            R95_grid[i, j] = float(np.quantile(R_arr, 0.95))

    # -----------------------------------------------------------------------
    # Extension 4: Joint Latin-Hypercube global sensitivity (PRCC), warming/window sweeps,
    # and 24-cell spatial Reinken (2026) TLM pan-Arctic cross-check with 1-ha formation
    # -----------------------------------------------------------------------
    def _lhs(n, d, rng_l):
        out = np.empty((n, d))
        for j in range(d):
            perm = rng_l.permutation(n)
            out[:, j] = (perm + rng_l.uniform(0.0, 1.0, size=n)) / n
        return out

    def _spearman_prcc(X, y):
        p = X.shape[1]
        Xr = np.column_stack([stats.rankdata(X[:, j]) for j in range(p)])
        yr = stats.rankdata(y)
        C = np.corrcoef(np.column_stack([Xr, yr]), rowvar=False)
        P = np.linalg.inv(C)
        prccs = -P[:p, p] / np.sqrt(np.diag(P)[:p] * P[p, p])
        rhos = [float(stats.spearmanr(X[:, j], y).statistic) for j in range(p)]
        return [float(v) for v in prccs], rhos

    def _run_lhs(n_samp, fr_lo, fr_hi, seed_l):
        rng_l = np.random.default_rng(seed_l)
        has_fr = fr_hi > fr_lo
        U = _lhs(n_samp, 8 if has_fr else 7, rng_l)
        p_shift = -2.5 + 5.0 * U[:, 0]
        p_scale = 0.4 + 1.2 * U[:, 1]
        p_zC = 0.4 + 1.1 * U[:, 2]
        p_zD = 1.0 + 2.5 * U[:, 3]
        p_zS = 0.8 + 1.2 * U[:, 4]
        p_zI = 0.5 + 1.0 * U[:, 5]
        p_eff = 10.0 ** (math.log10(2.5) + (math.log10(75.0) - math.log10(2.5)) * U[:, 6])
        p_fr = (fr_lo + (fr_hi - fr_lo) * U[:, 7]) if has_fr else np.full(n_samp, fr_lo)
        R_vals = np.empty(n_samp)
        Rg_vals = np.empty(n_samp)
        for i in range(n_samp):
            jit_specs = {
                tn: {z: (mu0 + float(rng_l.uniform(-1.5, 1.5)), s0) for z, (mu0, s0) in zd.items()}
                for tn, zd in DEFAULT_MAAT_SPECS.items()
            }
            g_i = build_panarctic_population(
                "thermokarst_ice_rich",
                maat_specs=jit_specs,
                zone_mult={"C": float(p_zC[i]), "D": float(p_zD[i]), "S": float(p_zS[i]), "I": float(p_zI[i])},
                tk_mult=1.0,
            )
            r = panarctic_meanfield_eval(
                g_i, hazard_scale=float(p_eff[i]), maat_shift=float(p_shift[i]), maat_scale=float(p_scale[i]),
                form_ratio=float(p_fr[i]), form_mode="const", n_theta=16
            )
            R_vals[i] = r["R_w05"]
            Rg_vals[i] = r["R_gross_w05"]
        names = ["maat_shift", "maat_scale", "z_C", "z_D", "z_S", "z_I", "eff_haz_scale"]
        X = np.column_stack([p_shift, p_scale, p_zC, p_zD, p_zS, p_zI, p_eff])
        if has_fr:
            names.append("form_ratio")
            X = np.column_stack([X, p_fr])
        prccs, rhos = _spearman_prcc(X, R_vals)
        return {
            "n_samples": n_samp,
            "form_ratio_range": [fr_lo, fr_hi],
            "R_quantiles": {
                "q05": float(np.quantile(R_vals, 0.05)), "q25": float(np.quantile(R_vals, 0.25)),
                "q50": float(np.median(R_vals)), "q75": float(np.quantile(R_vals, 0.75)),
                "q95": float(np.quantile(R_vals, 0.95)), "max": float(np.max(R_vals)),
            },
            "Rgross_quantiles": {
                "q05": float(np.quantile(Rg_vals, 0.05)), "q50": float(np.median(Rg_vals)),
                "q95": float(np.quantile(Rg_vals, 0.95)), "max": float(np.max(Rg_vals)),
            },
            "prob_R_ge_3_pct": float(100.0 * np.mean(R_vals >= 3.0)),
            "prob_Rgross_ge_3_pct": float(100.0 * np.mean(Rg_vals >= 3.0)),
            "prcc": dict(zip(names, prccs)),
            "spearman_rho": dict(zip(names, rhos)),
        }

    lhs_global = {
        "LHS_A_no_form":  _run_lhs(400, 0.0, 0.0, 901),
        "LHS_B_form_0_1": _run_lhs(400, 0.0, 1.0, 902),
        "LHS_C_form_1":   _run_lhs(400, 1.0, 1.0, 903),
        "LHS_D_form_0_25": _run_lhs(400, 0.0, 2.5, 904),
    }
    print("    done 400-sample LHS global sensitivity + PRCC", flush=True)

    # Warming-rate, Arctic amplification, and window-width sweeps with & without formation
    warming_window_sens = {"pathway_sweep": [], "window_sweep": []}
    for lbl_w, kw_w in [
        ("SSP126_dT001", dict(dTdt=0.01, alpha=3.0)),
        ("SSP245_dT002", dict(dTdt=0.02, alpha=3.0)),
        ("SSP585_dT004", dict(dTdt=0.04, alpha=3.0)),
        ("alpha_2.0",    dict(dTdt=0.02, alpha=2.0)),
        ("alpha_4.0",    dict(dTdt=0.02, alpha=4.0)),
    ]:
        warming_window_sens["pathway_sweep"].append({
            "label": lbl_w, **kw_w,
            "no_form": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, form_ratio=0.0, **kw_w),
            "form1_const": panarctic_meanfield_eval(groups_tk, hazard_scale=10.0, form_ratio=1.0, form_mode="const", **kw_w),
        })
    for lbl_win, ig_w, fr_w in [("S1b_g0", False, 0.0), ("S1b_g1", False, 1.0), ("S1d_g0", True, 0.0), ("S1d_g1", True, 1.0)]:
        out_w = run_panarctic_ensemble(groups_tk, N_lakes=12000, M_ens=1, hazard_scale=10.0, include_growth=ig_w, form_ratio=fr_w, form_mode="const", seed=77, n_theta=24)
        Tw, Amf = out_w["T_warm"], out_w["A_mf_warm"]
        warming_window_sens["window_sweep"].append({
            "label": lbl_win,
            "R_w025": slope_amplification(Tw, Amf, 0.25)["R_w"],
            "R_w050": slope_amplification(Tw, Amf, 0.50)["R_w"],
            "R_w100": slope_amplification(Tw, Amf, 1.00)["R_w"],
        })

    # 24-cell spatial Reinken (2026) Variant 2 TLM pan-Arctic cross-check (1-ha formation, GBM growth, merging, 0 C cliff)
    def _run_spatial_reinken_warming(cell_maats, lam_f, mu_gbm=0.004, sigma_gbm=0.05, lam_d0=1.674e-10,
                                     J_s=10.9, T_max_s=4.0, dTdt_s=0.02, alpha_s=3.0, dt_s=2.0, n_ens_s=10, seed_s=777):
        rng_s = np.random.default_rng(seed_s)
        A_cell = (20e3) ** 2
        L = 20e3
        n_init = 128
        a0_new = 10000.0
        n_steps = int(round((T_max_s / dTdt_s) / dt_s))
        T_arr = np.arange(n_steps + 1) * dt_s * dTdt_s
        n_cells = len(cell_maats)
        init_a = rng_s.lognormal(math.log(5e5) - 0.5, 1.0, size=n_init)
        init_a *= (0.16 * A_cell) / np.sum(init_a)
        fw_pan = np.zeros((n_ens_s, n_steps + 1))
        tot_formed = np.zeros(n_ens_s)
        tot_drained = np.zeros(n_ens_s)
        for e in range(n_ens_s):
            for theta in cell_maats:
                max_n = n_init + int(math.ceil(A_cell * (T_max_s / dTdt_s) * max(lam_f, 0.0) * 2.0)) + 80
                areas = np.zeros(max_n)
                xc = rng_s.uniform(0.0, L, size=max_n)
                yc = rng_s.uniform(0.0, L, size=max_n)
                active = np.zeros(max_n, dtype=bool)
                areas[:n_init] = init_a
                active[:n_init] = True
                next_free = n_init
                merges = []
                fw_pan[e, 0] += float(np.sum(areas[:n_init])) / A_cell
                for k in range(1, n_steps + 1):
                    T_mid = 0.5 * (T_arr[k - 1] + T_arr[k])
                    lam_d = lam_d0 if (theta + alpha_s * T_mid < 0.0) else lam_d0 * J_s
                    act_idx = np.flatnonzero(active)
                    if len(act_idx) > 1:
                        r_act = np.sqrt(areas[act_idx] / math.pi)
                        dx = xc[act_idx, None] - xc[None, act_idx]
                        dy = yc[act_idx, None] - yc[None, act_idx]
                        ov_i, ov_j = np.where((np.hypot(dx, dy) + 0.01 < r_act[:, None] + r_act[None, :]) &
                                              np.triu(np.ones((len(act_idx), len(act_idx)), dtype=bool), 1))
                        for ii, jj in zip(ov_i, ov_j):
                            i, j = int(act_idx[ii]), int(act_idx[jj])
                            if not (active[i] and active[j]):
                                continue
                            ai, aj = areas[i], areas[j]
                            if aj >= ai:
                                xc[j] = (aj*xc[j] + ai*xc[i])/(aj+ai); yc[j] = (aj*yc[j] + ai*yc[i])/(aj+ai)
                                areas[j] = aj + ai; areas[i] = 0.0; active[i] = False
                                merges.append((i, j, ai, aj, xc[i], yc[i], xc[j], yc[j]))
                            else:
                                xc[i] = (ai*xc[i] + aj*xc[j])/(ai+aj); yc[i] = (ai*yc[i] + aj*yc[j])/(ai+aj)
                                areas[i] = ai + aj; areas[j] = 0.0; active[j] = False
                                merges.append((i, j, ai, aj, xc[i], yc[i], xc[j], yc[j]))
                        act_idx = np.flatnonzero(active)
                    A_w = float(np.sum(areas[act_idx]))
                    if len(act_idx) > 0:
                        z = rng_s.normal(0.0, math.sqrt(dt_s), size=len(act_idx))
                        cand = areas[act_idx] * np.exp((mu_gbm - 0.5*sigma_gbm**2)*dt_s + sigma_gbm*z)
                        areas[act_idx] = cand if A_w < A_cell else np.minimum(cand, areas[act_idx])
                    if merges:
                        new_m = []
                        for m_rec in merges:
                            i, j, ai0, aj0, xi0, yi0, xj0, yj0 = m_rec
                            cur = areas[i] + areas[j]
                            if cur == 0.0:
                                continue
                            elif cur < (ai0 + aj0):
                                pi = ai0 / (ai0 + aj0)
                                areas[i] = cur*pi; areas[j] = cur*(1.0 - pi)
                                xc[i], yc[i] = xi0, yi0; xc[j], yc[j] = xj0, yj0
                                active[i] = areas[i] > 0.0; active[j] = areas[j] > 0.0
                            else:
                                new_m.append(m_rec)
                        merges = new_m
                        act_idx = np.flatnonzero(active)
                    if len(act_idx) > 0:
                        A_w = float(np.sum(areas[act_idx]))
                        n_dr = min(int(rng_s.poisson(lam_d * A_w * dt_s)), len(act_idx))
                        if n_dr > 0:
                            ch = rng_s.choice(act_idx, size=n_dr, replace=False)
                            areas[ch] = 0.0; active[ch] = False
                            tot_drained[e] += n_dr
                    if lam_f > 0.0:
                        A_f = max(0.0, A_cell - float(np.sum(areas[active])))
                        n_fm = int(rng_s.poisson(lam_f * A_f * dt_s))
                        if n_fm > 0:
                            if next_free + n_fm > len(areas):
                                extra = max(n_fm + 50, len(areas))
                                areas = np.concatenate([areas, np.zeros(extra)])
                                xc = np.concatenate([xc, rng_s.uniform(0.0, L, size=extra)])
                                yc = np.concatenate([yc, rng_s.uniform(0.0, L, size=extra)])
                                active = np.concatenate([active, np.zeros(extra, dtype=bool)])
                            areas[next_free:next_free+n_fm] = a0_new
                            active[next_free:next_free+n_fm] = True
                            next_free += n_fm
                            tot_formed[e] += n_fm
                    fw_pan[e, k] += float(np.sum(areas[active])) / A_cell
        fw_pan /= n_cells
        A_norm = fw_pan / fw_pan[:, [0]]
        A_mean = np.mean(A_norm, axis=0)
        m_s = slope_amplification(T_arr, A_mean, w=0.5)
        R_ens_s, _, _ = slope_amplification_batch(T_arr, A_norm, w=0.5)
        return {
            "A_max": float(np.max(A_mean)), "A_end_4C": float(A_mean[-1]),
            "R_mean_w05": m_s["R_w"], "R_gross_mean_w05": m_s["R_w_gross"],
            "R_ens_w05_q95": float(np.nanquantile(R_ens_s, 0.95)),
            "formed_per_cell": float(np.mean(tot_formed) / n_cells),
            "drained_per_cell": float(np.mean(tot_drained) / n_cells),
        }

    grid_th = np.linspace(-18.0, 2.0, 2001)
    cdf_mix = np.zeros_like(grid_th)
    for g in groups_tk:
        cdf_mix += g["weight"] * stats.norm.cdf(grid_th, g["mu_MAAT"], g["sigma_MAAT"])
    u24 = (np.arange(24) + 0.5) / 24.0
    pan_maats_24 = np.interp(u24, cdf_mix, grid_th)
    spatial_tlm_cases = {}
    for lbl_t, maats_t, ld_m, mu_t, lf_t in [
        ("PanArctic_ReinkenT3_lf0",    pan_maats_24, 1.0,  0.0132, 0.0),
        ("PanArctic_ReinkenT3_lf1e-9", pan_maats_24, 1.0,  0.0132, 1e-9),
        ("PanArctic_NitzeRate_lf0",    pan_maats_24, 30.0, 0.004,  0.0),
        ("PanArctic_NitzeRate_lf1e-9", pan_maats_24, 30.0, 0.004,  1e-9),
        ("PanArctic_NitzeRate_lf5e-9", pan_maats_24, 30.0, 0.004,  5e-9),
        ("SingleBand_m6_Nitze_lf0",    np.full(24, -6.0) + stats.norm.ppf(u24) * 0.5, 30.0, 0.004, 0.0),
        ("SingleBand_m3_Nitze_lf0",    np.full(24, -3.0) + stats.norm.ppf(u24) * 0.5, 30.0, 0.004, 0.0),
    ]:
        spatial_tlm_cases[lbl_t] = _run_spatial_reinken_warming(
            maats_t, lam_f=lf_t, mu_gbm=mu_t, sigma_gbm=0.05, lam_d0=1.674e-10 * ld_m, n_ens_s=10, seed_s=777
        )
    for lbl_ts, maats_ts, a_ts, dt_ts in [
        ("PanArctic_NitzeRate_lf1e-9_alpha25",  pan_maats_24,       2.5, 0.02),
        ("PanArctic_NitzeRate_lf1e-9_dT001",    pan_maats_24,       3.0, 0.01),
        ("PanArctic_NitzeRate_lf1e-9_shiftm1C", pan_maats_24 - 1.0, 3.0, 0.02),
    ]:
        spatial_tlm_cases[lbl_ts] = _run_spatial_reinken_warming(
            maats_ts, lam_f=1e-9, mu_gbm=0.004, sigma_gbm=0.05, lam_d0=1.674e-10 * 30.0,
            alpha_s=a_ts, dTdt_s=dt_ts, n_ens_s=10, seed_s=777
        )
    print("    done 24-cell spatial Reinken TLM pan-Arctic cross-check", flush=True)

    # -----------------------------------------------------------------------
    # Extension 5 (Round 2 Points 1 & 2): Scale-1 growth + balanced-formation
    # Cox-shock multi-seed/real-N audit, full assumption & Sec. 8 scope stress
    # tests, Gamma_0 total initial water-gain balance, and 400-sample Sec. 8 LHS
    # -----------------------------------------------------------------------
    u24_g = (np.arange(24) + 0.5) / 24.0
    z24_g = stats.norm.ppf(u24_g)
    w_lam0_1 = float(sum(g["weight"] * g["lam0"] for g in groups_tk))
    w_g_ann = float(sum(g["weight"] * g["g_ann"] for g in groups_tk))
    w_lam_init_1 = float(sum(
        g["weight"] * float(np.mean(np.where(g["mu_MAAT"] + g["sigma_MAAT"] * z24_g < 0.0, g["lam0"], g["lam0"] * 10.9)))
        for g in groups_tk
    ))
    gamma0_summary = {
        "lam0_weighted_mean_hs1": w_lam0_1,
        "lam_init_weighted_mean_hs1_with_warm_tail": w_lam_init_1,
        "g_ann_weighted_mean": w_g_ann,
        "logistic_initial_growth_rate_05g": 0.5 * w_g_ann,
        "configs": {
            "S1a_Form1_NoGrowth":     {"Gamma0_vs_lam0": 1.0, "gain_over_lam_init": w_lam0_1 / w_lam_init_1},
            "S1a_BalTotalGain":       {"Gamma0_vs_lam0": 1.0, "gain_over_lam_init": w_lam0_1 / w_lam_init_1},
            "S1a_Growth_Form0":       {"Gamma0_vs_lam0": (0.5 * w_g_ann) / w_lam0_1, "gain_over_lam_init": (0.5 * w_g_ann) / w_lam_init_1},
            "S1a_Growth_Form1_Const": {"Gamma0_vs_lam0": 1.0 + (0.5 * w_g_ann) / w_lam0_1, "gain_over_lam_init": (w_lam0_1 + 0.5 * w_g_ann) / w_lam_init_1},
            "S1b_Form1_NoGrowth":     {"Gamma0_vs_lam0": 1.0, "gain_over_lam_init": w_lam0_1 / w_lam_init_1},
            "S1d_Growth_Form1_Const": {"Gamma0_vs_lam0": 1.0 + (0.5 * w_g_ann) / (10.0 * w_lam0_1), "gain_over_lam_init": (10.0 * w_lam0_1 + 0.5 * w_g_ann) / (10.0 * w_lam_init_1)},
        },
    }

    # 5a. Multi-seed & real-N Cox-shock audit on S1a_Growth_Form1_Const and PFOnly (Point 1)
    s1a_cox_multiseed = []
    for fm_ms, N_l, seeds_l in [("const", 12000, [117, 200, 300]), ("const", 5830000, [117]), ("permafrost_only", 12000, [117, 200])]:
        for phi_l in [0.0, 0.5]:
            for sd_l in seeds_l:
                o_c = run_panarctic_ensemble(
                    groups_tk, N_lakes=N_l, M_ens=160, T_max=4.0, dTdt=0.02, dt=1.0, alpha=3.0,
                    J=10.9, hazard_scale=1.0, K_eff=21, cv_reg=cv_reg_match, phi_ar1=phi_l,
                    include_growth=True, form_ratio=1.0, form_mode=fm_ms, seed=sd_l, n_theta=12
                )
                s1a_cox_multiseed.append({
                    "form_mode": fm_ms, "N_lakes": N_l, "M_ens": 160, "phi_ar1": phi_l, "seed": sd_l,
                    "A_max_warm": o_c["A_max_warm"], "A_end_warm": o_c["A_end_warm"],
                    "R_mf_w05": o_c["R_mf_w05"], "R_mean_w05": o_c["R_mean_w05"],
                    "R_gross_mean_w05": o_c["R_gross_mean_w05"],
                    "R_ens_w05_q50": o_c["R_ens_w05_q50"], "R_ens_w05_q95": o_c["R_ens_w05_q95"],
                    "R_gross_win_w05_q50": o_c["R_gross_win_w05_q50"],
                    "R_gross_win_w05_q95": o_c["R_gross_win_w05_q95"],
                    "R_gross_win_w05_max": o_c["R_gross_win_w05_max"],
                })
    print("    done S1a_Growth_Form1_Const multi-seed & real-N Cox-shock audit", flush=True)

    # 5b. Mean-field Sec. 8 scope & assumed-parameter stress test across key configs (Point 2)
    stress_configs = [
        ("S1a_Growth_Form1_Const", groups_tk,   dict(hazard_scale=1.0,  include_growth=True,  form_ratio=1.0, form_mode="const")),
        ("S1a_Growth_Form1_PF",    groups_tk,   dict(hazard_scale=1.0,  include_growth=True,  form_ratio=1.0, form_mode="permafrost_only")),
        ("S1a_Growth_Form0",       groups_tk,   dict(hazard_scale=1.0,  include_growth=True,  form_ratio=0.0, form_mode="const")),
        ("S1a_Form1_NoGrowth",     groups_tk,   dict(hazard_scale=1.0,  include_growth=False, form_ratio=1.0, form_mode="const")),
        ("S1a_BalTotalGain",       groups_bal1, dict(hazard_scale=1.0,  include_growth=True,  form_ratio=0.5, form_mode="const")),
        ("S1b_Form1_NoGrowth",     groups_tk,   dict(hazard_scale=10.0, include_growth=False, form_ratio=1.0, form_mode="const")),
        ("S1d_Growth_Form1_Const", groups_tk,   dict(hazard_scale=10.0, include_growth=True,  form_ratio=1.0, form_mode="const")),
        ("S1d_Growth_Form1_PF",    groups_tk,   dict(hazard_scale=10.0, include_growth=True,  form_ratio=1.0, form_mode="permafrost_only")),
    ]
    stress_perts = [
        ("baseline",       dict()),
        ("alpha_2.5",      dict(alpha=2.5)),
        ("alpha_3.5",      dict(alpha=3.5)),
        ("dTdt_0.01",      dict(dTdt=0.01)),
        ("dTdt_0.04",      dict(dTdt=0.04)),
        ("shift_-1C",      dict(maat_shift=-1.0)),
        ("shift_-2C",      dict(maat_shift=-2.0)),
        ("shift_+1C",      dict(maat_shift=+1.0)),
        ("shift_+2C",      dict(maat_shift=+2.0)),
        ("scale_0.5",      dict(maat_scale=0.5)),
        ("scale_0.25",     dict(maat_scale=0.25)),
        ("scale_1.5",      dict(maat_scale=1.5)),
        ("zm_uniform",     dict(zone_mult_override={"C": 1.0, "D": 1.0, "S": 1.0, "I": 1.0})),
        ("zm_steep",       dict(zone_mult_override={"C": 0.5, "D": 3.0, "S": 1.5, "I": 1.0})),
        ("zm_extD",        dict(zone_mult_override={"C": 0.3, "D": 4.0, "S": 2.0, "I": 1.0})),
        ("zm_Cheavy",      dict(zone_mult_override={"C": 1.5, "D": 1.0, "S": 1.0, "I": 1.0})),
        ("tk_1.0",         dict(tk_mult_override=1.0)),
        ("tk_5.0",         dict(tk_mult_override=5.0)),
        ("truncate_zero",  dict(truncate_zero=True)),
        ("eq_transects",   dict(equalize_transects=True)),
        ("a2.5_dT0.01",    dict(alpha=2.5, dTdt=0.01)),
        ("a2.5_shift-1C",  dict(alpha=2.5, maat_shift=-1.0)),
        ("dT0.01_shift-1C",dict(dTdt=0.01, maat_shift=-1.0)),
    ]
    mf_stress_table = {}
    for cname, cgrps, ckw in stress_configs:
        mf_stress_table[cname] = {}
        for pname, pkw in stress_perts:
            kw_e = dict(ckw)
            kw_e.update(pkw)
            mf_stress_table[cname][pname] = panarctic_meanfield_eval(cgrps, **kw_e)

    # Exact brentq R=3 crossings for S1a_Growth_Form1 (const and pf-only)
    s1a_exact_R3_crossings = {}
    for fm_c in ["const", "permafrost_only"]:
        s1a_exact_R3_crossings[fm_c] = {
            "alpha_crit": float(optimize.brentq(lambda a: panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode=fm_c, alpha=a)["R_w05"] - 3.0, 1.5, 3.5)),
            "dTdt_crit": float(optimize.brentq(lambda d: panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode=fm_c, dTdt=d)["R_w05"] - 3.0, 0.005, 0.04)),
            "maat_shift_crit_C": float(optimize.brentq(lambda s: panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode=fm_c, maat_shift=s)["R_w05"] - 3.0, -3.0, 1.0)),
            "maat_scale_crit": float(optimize.brentq(lambda s: panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode=fm_c, maat_scale=s)["R_w05"] - 3.0, 0.25, 1.5)),
            "hazard_scale_crit": float(optimize.brentq(lambda h: panarctic_meanfield_eval(groups_tk, hazard_scale=h, include_growth=True, form_ratio=1.0, form_mode=fm_c)["R_w05"] - 3.0, 0.5, 2.0)),
            "form_ratio_crit": float(optimize.brentq(lambda f: panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=f, form_mode=fm_c)["R_w05"] - 3.0, 0.0, 2.0)),
        }

    # Hazard-scale sweep for Growth + Form1 (showing Gamma_0 and R across hs = 0.6..30)
    gf1_hs_sweep = []
    for hs_g in [0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0]:
        gf1_hs_sweep.append({
            "hazard_scale": hs_g,
            "Gamma0_vs_lam0": 1.0 + (0.5 * w_g_ann) / (hs_g * w_lam0_1),
            "const_base": panarctic_meanfield_eval(groups_tk, hazard_scale=hs_g, include_growth=True, form_ratio=1.0, form_mode="const"),
            "pf_base": panarctic_meanfield_eval(groups_tk, hazard_scale=hs_g, include_growth=True, form_ratio=1.0, form_mode="permafrost_only"),
            "const_a25": panarctic_meanfield_eval(groups_tk, hazard_scale=hs_g, include_growth=True, form_ratio=1.0, form_mode="const", alpha=2.5),
            "const_dT001": panarctic_meanfield_eval(groups_tk, hazard_scale=hs_g, include_growth=True, form_ratio=1.0, form_mode="const", dTdt=0.01),
            "const_shiftm1": panarctic_meanfield_eval(groups_tk, hazard_scale=hs_g, include_growth=True, form_ratio=1.0, form_mode="const", maat_shift=-1.0),
        })

    # 5c. 400-sample joint LHS over FULL Sec. 8 scope (alpha in [2.5,3.5], dTdt in [0.01,0.04]) + MAAT/zone uncertainty
    scale_g_nitze_bal = w_lam0_1 / w_g_ann  # preserves Nitze spatial g_ann pattern with 0.5*g_bar = 0.5*lam0_bar
    def _run_sec8_lhs(hs_fixed, include_growth, form_mode="const", n_samp=400, seed_l=1001, cap_total_gain=False, form_ratio_fixed=1.0):
        rng_l = np.random.default_rng(seed_l)
        U = _lhs(n_samp, 8, rng_l)
        p_shift = -2.0 + 4.0 * U[:, 0]
        p_scale = 0.5 + 1.0 * U[:, 1]
        p_alpha = 2.5 + 1.0 * U[:, 2]
        p_dTdt = 0.01 + 0.03 * U[:, 3]
        p_zC = 0.4 + 1.1 * U[:, 4]
        p_zD = 1.0 + 2.5 * U[:, 5]
        p_zS = 0.8 + 1.2 * U[:, 6]
        p_zI = 0.5 + 1.0 * U[:, 7]
        R_v = np.empty(n_samp)
        Rg_v = np.empty(n_samp)
        for i in range(n_samp):
            g_i = build_panarctic_population(
                "thermokarst_ice_rich",
                zone_mult={"C": float(p_zC[i]), "D": float(p_zD[i]), "S": float(p_zS[i]), "I": float(p_zI[i])},
                tk_mult=DEFAULT_TK_MULT,
            )
            fr_i = form_ratio_fixed
            if cap_total_gain == "uniform":
                for g_rec in g_i:
                    g_rec["g_ann"] = g_rec["lam0"] * hs_fixed
                fr_i = 0.5
            elif cap_total_gain == "nitze_pattern":
                for g_rec in g_i:
                    g_rec["g_ann"] = g_rec["g_ann"] * scale_g_nitze_bal * hs_fixed
                fr_i = 0.5
            r_i = panarctic_meanfield_eval(
                g_i, hazard_scale=hs_fixed, include_growth=include_growth,
                alpha=float(p_alpha[i]), dTdt=float(p_dTdt[i]),
                maat_shift=float(p_shift[i]), maat_scale=float(p_scale[i]),
                form_ratio=fr_i, form_mode=form_mode, n_theta=16
            )
            R_v[i] = r_i["R_w05"]
            Rg_v[i] = r_i["R_gross_w05"]
        names_8 = ["maat_shift", "maat_scale", "alpha", "dTdt", "z_C", "z_D", "z_S", "z_I"]
        X_8 = np.column_stack([p_shift, p_scale, p_alpha, p_dTdt, p_zC, p_zD, p_zS, p_zI])
        prccs_8, rhos_8 = _spearman_prcc(X_8, R_v)
        return {
            "n_samples": n_samp,
            "n_R_ge_3": int(np.sum(R_v >= 3.0)),
            "n_Rgross_ge_3": int(np.sum(Rg_v >= 3.0)),
            "R_quantiles": {
                "q05": float(np.quantile(R_v, 0.05)), "q50": float(np.median(R_v)),
                "q95": float(np.quantile(R_v, 0.95)), "max": float(np.max(R_v)),
            },
            "Rgross_quantiles": {
                "q05": float(np.quantile(Rg_v, 0.05)), "q50": float(np.median(Rg_v)),
                "q95": float(np.quantile(Rg_v, 0.95)), "max": float(np.max(Rg_v)),
            },
            "prob_R_ge_3_pct": float(100.0 * np.mean(R_v >= 3.0)),
            "prob_Rgross_ge_3_pct": float(100.0 * np.mean(Rg_v >= 3.0)),
            "prcc": dict(zip(names_8, prccs_8)),
            "spearman_rho": dict(zip(names_8, rhos_8)),
        }

    sec8_lhs_400 = {
        "S1a_Growth_Form1_Const": _run_sec8_lhs(1.0,  True,  "const",           400, 1001, False,           1.0),
        "S1a_Growth_Form1_PF":    _run_sec8_lhs(1.0,  True,  "permafrost_only", 400, 1002, False,           1.0),
        "S1a_Form1_NoGrowth":     _run_sec8_lhs(1.0,  False, "const",           400, 1003, False,           1.0),
        "S1a_BalTotalGain":       _run_sec8_lhs(1.0,  True,  "const",           400, 1004, "uniform",       0.5),
        "S1a_NitzePatBal":        _run_sec8_lhs(1.0,  True,  "const",           400, 1009, "nitze_pattern", 0.5),
        "S1d_Growth_Form1_Const": _run_sec8_lhs(10.0, True,  "const",           400, 1005, False,           1.0),
        "S1b_Form1_NoGrowth":     _run_sec8_lhs(10.0, False, "const",           400, 1006, False,           1.0),
        "S1a_NoForm":             _run_sec8_lhs(1.0,  False, "const",           400, 1007, False,           0.0),
        "S1b_NoForm":             _run_sec8_lhs(10.0, False, "const",           400, 1008, False,           0.0),
    }

    # 5d. Stochastic Cox-shock (phi=0.5) cross-checks across Sec. 8 scope on balanced total-gain cases
    balanced_cox_scope = {}
    for lbl_bc, grps_bc, kw_bc in [
        ("S1a_Form1_Cox_a25",         groups_tk,   dict(hazard_scale=1.0,  include_growth=False, form_ratio=1.0, alpha=2.5)),
        ("S1a_Form1_Cox_dT001",       groups_tk,   dict(hazard_scale=1.0,  include_growth=False, form_ratio=1.0, dTdt=0.01)),
        ("S1a_Form1_Cox_shiftm1",     groups_tk,   dict(hazard_scale=1.0,  include_growth=False, form_ratio=1.0, maat_shift=-1.0)),
        ("S1a_BalTot_Cox_compound",   groups_bal1, dict(hazard_scale=1.0,  include_growth=True,  form_ratio=0.5, alpha=2.5, dTdt=0.01, maat_shift=-1.0)),
        ("S2b_Form1_Growth_a25",      groups_tk,   dict(hazard_scale=10.0, include_growth=True,  form_ratio=1.0, alpha=2.5)),
        ("S2b_Form1_Growth_dT001",    groups_tk,   dict(hazard_scale=10.0, include_growth=True,  form_ratio=1.0, dTdt=0.01)),
        ("S2b_Form1_Growth_shiftm1",  groups_tk,   dict(hazard_scale=10.0, include_growth=True,  form_ratio=1.0, maat_shift=-1.0)),
        ("S2b_Form1_Growth_scale05",  groups_tk,   dict(hazard_scale=10.0, include_growth=True,  form_ratio=1.0, maat_scale=0.5)),
        ("S2c_K4_Form1_Growth",       groups_tk,   dict(hazard_scale=10.0, include_growth=True,  form_ratio=1.0, K_eff=4, cv_reg=1.0)),
        ("S3b_RisingCasc_Form1_Growth_dT001_AR05", groups_tk, dict(hazard_scale=10.0, include_growth=True, form_ratio=1.0, R0_rising=True, cascade_cap_frac=0.05, dTdt=0.01)),
    ]:
        kw_run_bc = dict(N_lakes=12000, M_ens=160, T_max=4.0, dTdt=0.02, dt=1.0, alpha=3.0,
                         J=10.9, K_eff=21, cv_reg=cv_reg_match, phi_ar1=0.5, form_mode="const",
                         seed=701, n_theta=12)
        kw_run_bc.update(kw_bc)
        o_bc = run_panarctic_ensemble(grps_bc, **kw_run_bc)
        balanced_cox_scope[lbl_bc] = {k: v for k, v in o_bc.items() if not isinstance(v, np.ndarray)}

    # 5e. Exact numerator/denominator decomposition & 2D Sec. 8 scope rectangle (alpha in [2.5,3.5] x dTdt in [0.01,0.04])
    num_denom_decomp = {}
    for lbl_nd, kw_nd in [
        ("baseline", dict()),
        ("alpha_2.5", dict(alpha=2.5)),
        ("dTdt_0.01", dict(dTdt=0.01)),
        ("shift_-1C", dict(maat_shift=-1.0)),
        ("scale_0.5", dict(maat_scale=0.5)),
        ("a2.5_dT0.01", dict(alpha=2.5, dTdt=0.01)),
    ]:
        r_nd = panarctic_meanfield_eval(groups_tk, hazard_scale=1.0, include_growth=True, form_ratio=1.0, form_mode="const", **kw_nd)
        net_rate_nd = abs(1.0 - r_nd["A_end_4C"]) / 4.0
        max_rate_nd = r_nd["R_w05"] * net_rate_nd
        gross_rate_nd = max_rate_nd / r_nd["R_gross_w05"]
        num_denom_decomp[lbl_nd] = {
            "A_max": r_nd["A_max"], "A_end_4C": r_nd["A_end_4C"],
            "net_rate_per_C": net_rate_nd, "max_rate_per_C": max_rate_nd,
            "gross_rate_per_C": gross_rate_nd, "R_w05": r_nd["R_w05"], "R_gross_w05": r_nd["R_gross_w05"],
        }

    groups_nitze_bal = [dict(g, g_ann=g["g_ann"] * scale_g_nitze_bal) for g in groups_tk]
    alphas_2d = np.linspace(2.5, 3.5, 11)
    dTdts_2d = np.linspace(0.01, 0.04, 13)
    sec8_2d_rectangle = {}
    for sh_lbl, sh_v in [("shift_0C", 0.0), ("shift_-1C", -1.0)]:
        sec8_2d_rectangle[sh_lbl] = {}
        for cname_2d, grps_2d, kw_2d in [
            ("S1a_Growth_Form1_Const", groups_tk,        dict(hazard_scale=1.0,  include_growth=True,  form_ratio=1.0, form_mode="const")),
            ("S1a_Growth_Form1_PF",    groups_tk,        dict(hazard_scale=1.0,  include_growth=True,  form_ratio=1.0, form_mode="permafrost_only")),
            ("S1a_Growth_Form0",       groups_tk,        dict(hazard_scale=1.0,  include_growth=True,  form_ratio=0.0, form_mode="const")),
            ("S1a_Form1_NoGrowth",     groups_tk,        dict(hazard_scale=1.0,  include_growth=False, form_ratio=1.0, form_mode="const")),
            ("S1a_BalTotalGain",       groups_bal1,      dict(hazard_scale=1.0,  include_growth=True,  form_ratio=0.5, form_mode="const")),
            ("S1a_NitzePatBal",        groups_nitze_bal, dict(hazard_scale=1.0,  include_growth=True,  form_ratio=0.5, form_mode="const")),
            ("S1b_Form1_NoGrowth",     groups_tk,        dict(hazard_scale=10.0, include_growth=False, form_ratio=1.0, form_mode="const")),
            ("S1b_NoForm",             groups_tk,        dict(hazard_scale=10.0, include_growth=False, form_ratio=0.0, form_mode="const")),
            ("S1d_Growth_Form1_Const", groups_tk,        dict(hazard_scale=10.0, include_growth=True,  form_ratio=1.0, form_mode="const")),
        ]:
            Rm = np.empty((len(alphas_2d), len(dTdts_2d)))
            Rgm = np.empty((len(alphas_2d), len(dTdts_2d)))
            for ia, al_v in enumerate(alphas_2d):
                for idt, dtv in enumerate(dTdts_2d):
                    r2 = panarctic_meanfield_eval(grps_2d, alpha=float(al_v), dTdt=float(dtv), maat_shift=sh_v, n_theta=16, **kw_2d)
                    Rm[ia, idt] = r2["R_w05"]
                    Rgm[ia, idt] = r2["R_gross_w05"]
            sec8_2d_rectangle[sh_lbl][cname_2d] = {
                "n_grid": int(Rm.size),
                "R_min": float(Rm.min()), "R_max": float(Rm.max()),
                "frac_R_ge_3_pct": float(100.0 * np.mean(Rm >= 3.0)),
                "Rgross_max": float(Rgm.max()),
                "frac_Rgross_ge_3_pct": float(100.0 * np.mean(Rgm >= 3.0)),
            }

    scale1_growth_form1_audit = {
        "initial_gain_balance_Gamma0": gamma0_summary,
        "cox_multiseed_and_realN": s1a_cox_multiseed,
        "meanfield_scope_and_assumption_stress": mf_stress_table,
        "exact_R3_crossings": s1a_exact_R3_crossings,
        "growth_form1_hazard_scale_sweep": gf1_hs_sweep,
        "sec8_scope_lhs_400": sec8_lhs_400,
        "balanced_cox_scope_checks": balanced_cox_scope,
        "num_denom_decomposition": num_denom_decomp,
        "sec8_2d_rectangle": sec8_2d_rectangle,
    }
    print("    done Round 2 scale-1 growth+formation audit & 400-sample Sec. 8 LHS", flush=True)

    return {
        "maat_moments": {"thermokarst_ice_rich": maat_tk, "all_lakes": maat_all},
        "cv_reg_matched_K21": cv_reg_match,
        "scenarios": scen_results,
        "abm_convergence": conv_abm,
        "formation_convergence": conv_form,
        "formation_rate_sweep": form_sweep,
        "s4c_center_sweep": s4c_center_sweep,
        "parameter_sensitivity": parameter_sensitivity,
        "lhs_global_sensitivity": lhs_global,
        "warming_window_sensitivity": warming_window_sens,
        "spatial_reinken_panarctic": spatial_tlm_cases,
        "scale1_growth_form1_audit": scale1_growth_form1_audit,
        "phase_diagram_A": {
            "sigT_vals": sigT_vals.tolist(),
            "J_vals": J_vals.tolist(),
            "R_grid_nitze": R_grid_nitze.tolist(),
            "R_grid_chen": R_grid_chen.tolist(),
            "R_grids_nitze_by_mu": {k: v.tolist() for k, v in R_grids_nitze_by_mu.items()},
            "R_grids_chen_by_mu": {k: v.tolist() for k, v in R_grids_chen_by_mu.items()},
            "exact_R3_boundaries": exact_bnds,
        },
        "phase_diagram_B": {
            "K_vals": K_vals,
            "phi_vals": phi_vals,
            "R95_grid": R95_grid.tolist(),
        },
    }, scen_traces


# ---------------------------------------------------------------------------
# Pillar 4: Observational Detectability Power Analysis
# ---------------------------------------------------------------------------
def pillar4_detectability():
    """
    Minimum detectable step change delta_A / A (at 80% power, alpha=0.05 two-sided)
    in a satellite record of total length L years (split L/2 before, L/2 after) using
    exact noncentral-t power and exact finite-sample OLS AR(1) sandwich variance:
      V_ar = (X'X)^{-1} (X' Sigma X) (X'X)^{-1},  Sigma_{ij} = phi^{|i-j|}.
    """
    def nct_ncp(df, alpha_sig=0.05, power_tgt=0.80):
        t_crit = stats.t.ppf(1.0 - alpha_sig / 2.0, df)
        return float(optimize.brentq(
            lambda nc: (1.0 - (stats.nct.cdf(t_crit, df, nc) - stats.nct.cdf(-t_crit, df, nc))) - power_tgt,
            0.5, 6.0
        ))

    def ar1_cov(L, phi):
        idx = np.arange(L)
        return phi ** np.abs(idx[:, None] - idx[None, :])

    rows_area = []
    for prod, cv in [("GSWO", 0.018), ("GLAD", 0.022), ("Sentinel-2", 0.038)]:
        for L in [10, 20, 30, 50, 100]:
            t_vec = np.arange(L, dtype=float)
            step = (t_vec >= L / 2).astype(float)
            # No-trend (df = L - 2)
            nc_nt = nct_ncp(L - 2)
            se_nt = cv * math.sqrt(4.0 / L)
            mde_notrend = nc_nt * se_nt
            # With linear trend (3 regressors [1, t, step] -> df = L - 3)
            X = np.column_stack([np.ones(L), t_vec, step])
            XtX_inv = np.linalg.inv(X.T @ X)
            nc_tr = nct_ncp(L - 3)
            se_tr = cv * math.sqrt(XtX_inv[2, 2])
            mde_trend = nc_tr * se_tr
            # Exact finite-sample OLS AR(1) sandwich variance at phi=0.5 (df = L - 3)
            Sig = ar1_cov(L, 0.5)
            V_ar = XtX_inv @ (X.T @ Sig @ X) @ XtX_inv
            ar_infl = math.sqrt(V_ar[2, 2] / XtX_inv[2, 2])
            mde_trend_ar = mde_trend * ar_infl
            rows_area.append({
                "product": prod, "cv_obs": cv, "L_yr": L,
                "df_trend": L - 3,
                "ar05_finite_sample_infl": float(ar_infl),
                "mde_step_notrend_pct": 100.0 * mde_notrend,
                "mde_step_with_trend_pct": 100.0 * mde_trend,
                "mde_step_trend_ar05_pct": 100.0 * mde_trend_ar,
            })
    # Drainage-count step detectability (Chen 2023 detrended CV=0.218, df = L - 3, exact nct)
    rows_count = []
    cv_cnt = math.sqrt(max(0.0, (19*332**2 - 23**2*665)/18.0)) / 1424.0
    for L in [20, 30, 50, 100]:
        t_vec = np.arange(L, dtype=float)
        step = (t_vec >= L / 2).astype(float)
        X = np.column_stack([np.ones(L), t_vec, step])
        XtX_inv = np.linalg.inv(X.T @ X)
        Sig = ar1_cov(L, 0.5)
        V_ar = XtX_inv @ (X.T @ Sig @ X) @ XtX_inv
        ar_infl = math.sqrt(V_ar[2, 2] / XtX_inv[2, 2])
        mde_trend = nct_ncp(L - 3) * cv_cnt * math.sqrt(XtX_inv[2, 2])
        rows_count.append({
            "L_yr": L, "cv_count_det": cv_cnt,
            "mde_step_with_trend_pct": 100.0 * mde_trend,
            "mde_step_trend_ar05_pct": 100.0 * mde_trend * ar_infl,
        })
    return {"area_step_detectability": rows_area, "drainage_count_step_detectability": rows_count}


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def make_figures(p1, p2, p3, p3_traces, p4):
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

    # Fig 1: Empirical Synchrony & Overdispersion Summary
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    # (a) Chen 2023 dispersion vs Poisson
    ax = axes[0]
    labels = ["Poisson\nnull", "Detrended\n(Chen 2023)", "Raw\n(Chen 2023)"]
    vals = [1.0, p1["chen_2023"]["fano_detrended_df18"], p1["chen_2023"]["fano_raw"]]
    bars = ax.bar(labels, vals, color=["#4c78a8", "#e45756", "#f58518"], width=0.55)
    ci = p1["chen_2023"]["fano_detrended_ci95"]
    ax.errorbar([1], [vals[1]], yerr=[[vals[1]-ci[0]], [ci[1]-vals[1]]], fmt="none", color="k", capsize=5, lw=1.5)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, v + 3, f"{v:.1f}", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("Fano factor $D = \\mathrm{Var}/\\mathrm{Mean}$")
    ax.set_title("(a) Pan-Arctic drainage overdispersion\n(2001–2020, 5.83M lakes)")
    ax.set_ylim(0, max(vals[-1], ci[1]) * 1.15)

    # (b) Nitze 2018 regional net area change (1999-2014)
    ax = axes[1]
    tr_names = ["T1\nW. Siberia", "T2\nE. Siberia", "T3\nAlaska", "T4\nE. Canada"]
    tr_keys = list(DATA["nitze_2018"]["transects"].keys())
    nets = [DATA["nitze_2018"]["transects"][k]["overall"]["net_pct"] for k in tr_keys]
    colors = ["#e45756" if v < 0 else "#54a24b" for v in nets]
    bars = ax.bar(tr_names, nets, color=colors, width=0.55)
    ax.axhline(0, color="k", lw=0.8)
    for b, v in zip(bars, nets):
        yoff = -0.35 if v < 0 else 0.15
        va = "top" if v < 0 else "bottom"
        ax.text(b.get_x() + b.get_width()/2, v + yoff, f"{v:+.2f}%", ha="center", va=va, fontsize=9)
    ax.set_ylabel("Net lake area change 1999–2014 (%)")
    ax.set_title("(b) Cross-region sign cancellation\n(Nitze 2018 Table 1, $\\kappa$ = " + f"{p1['nitze_2018']['all_transects_overall']['sign_cancellation_ratio']:.2f})")
    ax.set_ylim(-6.8, 4.9)

    # (c) Implied K_eff vs regional CV (Cox process)
    ax = axes[2]
    cv_r = np.linspace(0.3, 2.2, 200)
    cv_p = p1["chen_2023"]["cv_shock_detrended_df18"]
    ax.plot(cv_r, (cv_r / cv_p)**2, lw=2, color="#4c78a8", label="All drained lakes ($c_v=0.217$)")
    cv_tk = p1["chen_2023"]["cv_shock_if_tk_half_uncorrelated_ub"]
    ax.plot(cv_r, (cv_r / cv_tk)**2, lw=2, ls="--", color="#e45756", label="TK-only upper bound ($c_v=0.434$)")
    ax.axvline(p1["nitze_2020"]["cv_reg_min_count_17yr"], color="k", ls=":", lw=1.2, label=f"Nitze 2020 min CV ({p1['nitze_2020']['cv_reg_min_count_17yr']:.2f})")
    ax.set_xlabel("Regional annual shock CV")
    ax.set_ylabel("Effective independent sectors $K_{\\mathrm{eff}}$")
    ax.set_title("(c) Implied pan-Arctic $K_{\\mathrm{eff}}$")
    ax.legend(fontsize=8, frameon=False)
    ax.set_ylim(0, 120)
    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "fig1_empirical_synchrony.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Reinken (2026) Eq. (C2) Exact Invariant + Theorem 1 LLN vs Cox Saturation
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    ax = axes[0]
    trc = p3_traces["S1b_0C_Cliff_J10_Nitze_TK"]
    # Plot Theorem 1 & 3 LLN saturation
    lln = np.array([[r["N"], r["cv_indep_sim"], r["cv_cox_K21_sim"], r["cv_cox_K21_theory"]] for r in p3_dummy_lln])
    ax.loglog(lln[:, 0], lln[:, 1], "o-", color="#4c78a8", label="Independent Poisson ($N^{-1/2}$)")
    ax.loglog(lln[:, 0], lln[:, 2], "s-", color="#e45756", label="Cox shocks ($K_{\\mathrm{eff}}=21, \\mathrm{CV}_{\\mathrm{reg}}=1$)")
    ax.loglog(lln[:, 0], lln[:, 3], ":", color="k", label="Theory $\\sqrt{(\\lambda N)^{-1} + \\mathrm{CV}_{\\mathrm{reg}}^2/K}$")
    ax.set_xlabel("Number of lakes $N$")
    ax.set_ylabel("Annual drainage-count CV")
    ax.set_title("(a) Breakdown of naive lake-level LLN")
    ax.legend(fontsize=8, frameon=False)

    ax = axes[1]
    # Reinken exact invariant A_w(N) (uncapped 500 yr)
    t_500 = np.array(p2_reinken_trace["t"])
    aw_500 = np.array(p2_reinken_trace["Aw_frac"])
    ax.plot(t_500, aw_500, lw=2, color="#4c78a8", label="Moment ODE (uncapped)")
    ax.axhline(1.0, color="k", ls=":", lw=1.0, label="$A_{\\mathrm{lim}} = A_{\\mathrm{cell}}$")
    ax.set_xlabel("Time (yr)")
    ax.set_ylabel("Water area / cell area ($A_w/A$)")
    ax.set_title("(b) Reinken (2026) Eq. (C2) coarsening–collapse\n(Table 3 params, $\\lambda_f=0$, no merge)")
    ax.legend(fontsize=8, frameon=False)

    ax = axes[2]
    # Bimodal threshold sweep (-6 C no-form vs -3 C no-form vs -6 C balanced formation)
    f_bi = [d["f_narrow"] for d in p2["bimodal_sweep"]]
    ax.plot(f_bi, [d["R_w05"] for d in p2["bimodal_sweep"]], "o-", ms=3, lw=2, color="#4c78a8", label="$-6\\pm 0.5\\,^\\circ$C ($\\gamma=0$)")
    ax.plot(f_bi, [d["R_w05_m3_noform"] for d in p2["bimodal_sweep"]], "s--", ms=3, lw=1.8, color="#f58518", label="$-3\\pm 0.5\\,^\\circ$C ($\\gamma=0$)")
    ax.plot(f_bi, [d["R_w05_m6_form1"] for d in p2["bimodal_sweep"]], "^-", ms=3, lw=2, color="#e45756", label="$-6\\pm 0.5\\,^\\circ$C ($\\gamma=1$)")
    ax.axhline(2.0, color="gray", ls="--", lw=1)
    ax.axhline(3.0, color="k", ls=":", lw=1.2, label="$\\mathcal{R}=3$ threshold")
    ax.set_xlabel("Fraction of lake area in narrow $\\pm 0.5\\,^\\circ$C band")
    ax.set_ylabel("$\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$")
    ax.set_title("(c) Bimodal clustering threshold\n(Nitze 2020 cliff, $J=10.9$)")
    ax.legend(fontsize=7.6, frameon=False, loc="upper left")
    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "fig2_lln_reinken_bimodal.png"), dpi=160)
    plt.close(fig)

    # Fig 3: 2D Phase Diagrams (A: MAAT spread vs J with mu_MAAT R=3 overlays; B: K_eff vs AR(1) phi)
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.5))
    pdA = p3["phase_diagram_A"]
    X, Y = np.meshgrid(pdA["sigT_vals"], pdA["J_vals"])
    mu_styles = [("-10", "#00b4d8", ":"), ("-6", "cyan", "-"), ("-4", "#ffd166", "--"), ("-2", "lime", "-.")]
    for ax, Z, grids_mu, ttl in [
        (axes[0], np.array(pdA["R_grid_chen"]), pdA["R_grids_chen_by_mu"], "(a) Chen (2023) baseline ($\\mu=-6\\,^\\circ$C shaded)\n($\\lambda_0=2.44\\times 10^{-4}\\,\\mathrm{yr}^{-1}$, $\\theta\\leq 0\\,^\\circ$C)"),
        (axes[1], np.array(pdA["R_grid_nitze"]), pdA["R_grids_nitze_by_mu"], "(b) Nitze (2020) baseline ($\\mu=-6\\,^\\circ$C shaded)\n($\\lambda_0=3.82\\times 10^{-3}\\,\\mathrm{yr}^{-1}$, $\\theta\\leq 0\\,^\\circ$C)"),
    ]:
        cf = ax.contourf(X, Y, Z, levels=np.linspace(1.0, 7.5, 14), cmap="magma_r", extend="max")
        cs2 = ax.contour(X, Y, Z, levels=[2.0], colors=["white"], linewidths=1.2)
        ax.clabel(cs2, fmt="R=2 (-6°C)", fontsize=7.5)
        for mu_k, col_m, ls_m in mu_styles:
            Zm = np.array(grids_mu[mu_k])
            if np.max(Zm) >= 3.0 and np.min(Zm) <= 3.0:
                ax.contour(X, Y, Zm, levels=[3.0], colors=[col_m], linestyles=[ls_m], linewidths=1.8)
            ax.plot([], [], color=col_m, ls=ls_m, lw=1.8, label=f"$\\mathcal{{R}}=3$ ($\\mu={mu_k}\\,^\\circ$C)")
        ax.scatter([1.33], [10.9], s=90, marker="*", color="yellow", edgecolor="k", zorder=5, label="Pan-Arctic est.")
        ax.set_yscale("log")
        ax.set_xlabel("Global-equiv. MAAT spread $\\sigma_{\\mathrm{MAAT}}/\\alpha$ ($^\\circ$C)")
        ax.set_ylabel("Hazard jump $J = \\lambda_1/\\lambda_0$ at $0\\,^\\circ$C")
        ax.set_title(ttl)
        ax.legend(fontsize=7.2, loc="lower right", frameon=True, framealpha=0.88)
        plt.colorbar(cf, ax=ax, label="$\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$ at $\\mu=-6\\,^\\circ$C")

    ax = axes[2]
    pdB = p3["phase_diagram_B"]
    Zb = np.array(pdB["R95_grid"])
    im = ax.imshow(Zb, origin="lower", aspect="auto", cmap="viridis",
                   vmin=1.0, vmax=max(4.5, float(np.max(Zb))))
    ax.set_xticks(range(len(pdB["K_vals"]))); ax.set_xticklabels(pdB["K_vals"])
    ax.set_yticks(range(len(pdB["phi_vals"]))); ax.set_yticklabels(pdB["phi_vals"])
    for i in range(Zb.shape[0]):
        for j in range(Zb.shape[1]):
            ax.text(j, i, f"{Zb[i,j]:.2f}", ha="center", va="center", fontsize=8,
                    color="white" if Zb[i,j] < 3.0 else "black")
    ax.set_xlabel("Independent synoptic sectors $K_{\\mathrm{eff}}$")
    ax.set_ylabel("Shock AR(1) persistence $\\phi$")
    ax.set_title("(c) 95th-pct single-realization $\\mathcal{R}_{95}(0.5\\,^\\circ\\mathrm{C})$\n(Nitze 2020 rate, $\\mathrm{CV}_{\\mathrm{reg}}=1$)")
    plt.colorbar(im, ax=ax, label="$\\mathcal{R}_{95}$")
    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "fig3_panarctic_phase_diagram.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Scenario Warming Curves & Observational Detectability
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.5))
    ax = axes[0]
    plot_scens = [
        ("S0_Null_Smooth_Indep", "S0: Null smooth (growth+drain)", "#4c78a8", "-"),
        ("S1a_0C_Cliff_J10_Chen_TK", "S1a: 0°C cliff (Chen rate, no form.)", "#54a24b", "-"),
        ("S1b_0C_Cliff_J10_Nitze_TK", "S1b: 0°C cliff (Nitze rate, no form.)", "#f58518", "-"),
        ("S1d_Growth_Form1_Const", "S1d+Form: growth + bal. form. ($\\gamma=1$)", "#17becf", "-"),
        ("S2b_Cox_Shocks_K21_Nitze_AR05", "S2b: +Cox shocks ($K=21, \\phi=0.5$)", "#e45756", "--"),
        ("S3b_Cascade_Rising_R0_0_to_085", "S3b: Rising cascade $R_0: 0\\to 0.85$", "#b279a2", ":"),
        ("S4c_Hyp_SingleBand_m6_sd05", "S4c: $-6\\pm 0.5\\,^\\circ$C (no form., $\\mathcal{R}=2.77$)", "#9d755d", "-."),
        ("S4c_Form1_Const", "S4c+Form: $-6\\pm 0.5\\,^\\circ$C ($\\gamma=1$, $\\mathcal{R}=4.28$)", "#333333", "-."),
    ]
    for key, lab, col, ls in plot_scens:
        tr = p3_traces[key]
        ax.plot(tr["T_warm"], tr["A_mean_warm"], lw=1.9, color=col, ls=ls, label=lab)
        if key == "S2b_Cox_Shocks_K21_Nitze_AR05":
            ax.fill_between(tr["T_warm"], tr["A_q05_warm"], tr["A_q95_warm"], color=col, alpha=0.14)
    ax.set_xlabel("Global warming $\\Delta T$ ($^\\circ$C)")
    ax.set_ylabel("Normalized pan-Arctic lake area $A(T)/A_0$")
    ax.set_title("(a) Pan-Arctic trajectories (SSP2-4.5, $0.02\\,^\\circ$C/yr, $\\alpha=3$)")
    ax.legend(fontsize=7.3, frameon=False, loc="lower left")

    ax = axes[1]
    for prod, col in [("GSWO", "#4c78a8"), ("GLAD", "#f58518"), ("Sentinel-2", "#e45756")]:
        sub = [r for r in p4["area_step_detectability"] if r["product"] == prod]
        Ls = [r["L_yr"] for r in sub]
        mde = [r["mde_step_with_trend_pct"] for r in sub]
        mde_ar = [r["mde_step_trend_ar05_pct"] for r in sub]
        ax.plot(Ls, mde, "o-", color=col, lw=2, label=f"{prod} (iid, trend-ctrl)")
        ax.plot(Ls, mde_ar, "s--", color=col, lw=1.2, alpha=0.7, label=f"{prod} ($\\phi=0.5$)")
    ax.axhline(5.0, color="k", ls=":", lw=1.0, label="5% step benchmark")
    ax.set_xlabel("Satellite record length $L$ (yr)")
    ax.set_ylabel("Min. detectable step (%) at 80% power")
    ax.set_title("(b) Step-change detectability floor\n(Webb 2026 product CV)")
    ax.legend(fontsize=7.5, frameon=False, ncol=2)
    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "fig4_trajectories_detectability.png"), dpi=160)
    plt.close(fig)

    # Fig 5: Revision Diagnostics — Formation, S4c Center, Hazard Scale, One-at-a-Time & Joint LHS PRCC Sensitivity
    fig, axes = plt.subplots(2, 3, figsize=(15.8, 8.6))

    # (a) Formation rate ratio gamma sweep
    ax = axes[0, 0]
    fs = p3["formation_rate_sweep"]
    for skey, lab, col, ls in [
        ("S4c_SingleBand_m6", "S4c ($-6\\pm 0.5\\,^\\circ$C, const)", "#e45756", "-"),
        ("S1d_Nitze_Growth",  "S1d (multi-region + growth, const)", "#f58518", "-"),
        ("S1b_Nitze_TK",      "S1b (multi-region Nitze, const)", "#4c78a8", "-"),
        ("S1a_Chen_TK",       "S1a (multi-region Chen, const)", "#54a24b", "-"),
    ]:
        rows = fs[skey]["const"]
        ax.plot([r["form_ratio"] for r in rows], [r["R_w05"] for r in rows], marker="o", lw=2, ms=4, color=col, ls=ls, label=lab)
    rows_pf = fs["S1b_Nitze_TK"]["permafrost_only"]
    ax.plot([r["form_ratio"] for r in rows_pf], [r["R_w05"] for r in rows_pf], "s--", lw=1.5, ms=3.5, color="#4c78a8", alpha=0.75, label="S1b (permafrost-only form.)")
    ax.plot([r["form_ratio"] for r in rows_pf], [r["R_gross_w05"] for r in rows_pf], "^:", lw=1.4, ms=3.5, color="#72b7b2", label="S1b $\\mathcal{R}_{\\mathrm{gross}}$ (pf-only)")
    ax.axhline(3.0, color="k", ls=":", lw=1.2, label="$\\mathcal{R}=3$ threshold")
    ax.axvline(1.0, color="gray", ls="--", lw=0.9)
    ax.set_xlabel("Formation-to-initial-drainage ratio $\\gamma = f/\\lambda_0$")
    ax.set_ylabel("Mean-field $\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$")
    ax.set_title("(a) Sensitivity to lake formation rate $\\gamma$")
    ax.set_ylim(0.8, 7.2)
    ax.legend(fontsize=7.3, frameon=False, loc="upper left")

    # (b) S4c band-center sweep (no formation vs balanced formation)
    ax = axes[0, 1]
    s4c_r = p3["s4c_center_sweep"]["rows"]
    mus = [r["mu_MAAT_C"] for r in s4c_r]
    ax.plot(mus, [r["no_form"]["R_mean_w05"] for r in s4c_r], "o-", lw=2, color="#4c78a8", label="No formation ($\\gamma=0$, MC mean)")
    ax.plot(mus, [r["no_form"]["R_depl_w05"] for r in s4c_r], "s--", lw=1.4, color="#9d755d", label="Matched const-hazard $\\mathcal{R}_{\\mathrm{depl}}$ ($\\gamma=0$)")
    ax.plot(mus, [r["form1_const"]["R_mean_w05"] for r in s4c_r], "^-", lw=2, color="#e45756", label="Balanced formation ($\\gamma=1$, MC mean)")
    ax.axhline(3.0, color="k", ls=":", lw=1.2)
    ax.axvline(-6.0, color="gray", ls="--", lw=0.9)
    ax.text(-6.15, 1.35, "orig. S4c\n($-6\\,^\\circ$C)", ha="right", fontsize=8, color="gray")
    ax.set_xlabel("Single-band centre $\\mu_{\\mathrm{MAAT}}$ ($^\\circ$C, $\\sigma=0.5\\,^\\circ$C, $J=10.9$)")
    ax.set_ylabel("$\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$")
    ax.set_title("(b) Single-band S4c ratio vs band centre $\\mu_{\\mathrm{MAAT}}$")
    ax.set_ylim(1.0, 6.0)
    ax.legend(fontsize=7.5, frameon=False, loc="upper right")

    # (c) Hazard scale sweep on S1b (no formation vs balanced formation vs no-cliff J=1)
    ax = axes[0, 2]
    ps = p3["parameter_sensitivity"]
    hss = [r["hazard_scale"] for r in ps["hazard_scale_sweep"]]
    ax.plot(hss, [r["no_form"]["R_w05"] for r in ps["hazard_scale_sweep"]], "o-", lw=2, color="#e45756", label="S1b, no formation ($J=10.9, \\gamma=0$)")
    ax.plot(hss, [r["no_cliff_J1"]["R_w05"] for r in ps["hazard_scale_sweep"]], "s--", lw=1.5, color="#f58518", label="No cliff ($J=1, \\gamma=0$, pure exp. decay)")
    ax.plot(hss, [r["form1_const"]["R_w05"] for r in ps["hazard_scale_sweep"]], "^-", lw=2, color="#4c78a8", label="S1b + balanced formation ($J=10.9, \\gamma=1$)")
    ax.axhline(3.0, color="k", ls=":", lw=1.2)
    ax.axvline(10.0, color="gray", ls="--", lw=0.9)
    ax.text(10.8, 2.35, "baseline\nscale=10", fontsize=8, color="gray")
    ax.set_xlabel("Hazard scale multiplier on Chen (2023) base rate")
    ax.set_ylabel("Mean-field $\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$")
    ax.set_title("(c) S1b sensitivity to hazard scale ($\\gamma=0$ vs $\\gamma=1$)")
    ax.set_ylim(0.9, 4.0)
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")

    # (d) Assumed-parameter one-at-a-time sensitivity bars on S1b (gamma=0 vs gamma=1)
    ax = axes[1, 0]
    labels_d = [
        "MAAT shift\n$-3$ to $+3\\,^\\circ$C",
        "MAAT spread\n$0.25\\times$ to $2.0\\times$",
        "Zone mult.\n(5 variants)",
        "TK mult.\n$1.0$ to $5.0$",
        "Hazard scale\n$0.5$ to $50$",
    ]
    def _rng(seq, key):
        vals = [r[key]["R_w05"] for r in seq]
        return min(vals), max(vals)
    r0_list = [
        _rng(ps["maat_shift_sweep"], "no_form"),
        _rng(ps["maat_scale_sweep"], "no_form"),
        _rng(ps["zone_mult_sweep"], "no_form"),
        _rng(ps["tk_mult_sweep"], "no_form"),
        _rng(ps["hazard_scale_sweep"], "no_form"),
    ]
    r1_list = [
        _rng(ps["maat_shift_sweep"], "form1_const"),
        _rng(ps["maat_scale_sweep"], "form1_const"),
        _rng(ps["zone_mult_sweep"], "form1_const"),
        _rng(ps["tk_mult_sweep"], "form1_const"),
        _rng(ps["hazard_scale_sweep"], "form1_const"),
    ]
    y_pos = np.arange(len(labels_d))
    for i, ((lo0, hi0), (lo1, hi1)) in enumerate(zip(r0_list, r1_list)):
        ax.barh(i + 0.16, hi0 - lo0, left=lo0, height=0.28, color="#e45756", alpha=0.85, label="No formation ($\\gamma=0$)" if i == 0 else "")
        ax.barh(i - 0.16, hi1 - lo1, left=lo1, height=0.28, color="#4c78a8", alpha=0.85, label="Balanced formation ($\\gamma=1$)" if i == 0 else "")
        ax.text(hi0 + 0.05, i + 0.16, f"{lo0:.2f}–{hi0:.2f}", va="center", fontsize=7.5, color="#b32625")
        ax.text(hi1 + 0.05, i - 0.16, f"{lo1:.2f}–{hi1:.2f}", va="center", fontsize=7.5, color="#264b73")
    ax.axvline(1.489, color="#e45756", ls=":", lw=1.0, alpha=0.6)
    ax.axvline(1.413, color="#4c78a8", ls=":", lw=1.0, alpha=0.6)
    ax.axvline(3.0, color="k", ls=":", lw=1.2)
    ax.set_yticks(y_pos); ax.set_yticklabels(labels_d, fontsize=8.2)
    ax.set_xlabel("Range of S1b mean-field $\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$")
    ax.set_title("(d) One-at-a-time sensitivity ranges on S1b")
    ax.set_xlim(0.9, 4.55)
    ax.legend(fontsize=7.5, frameon=False, loc="lower right")

    # (e) Joint 400-sample LHS Spearman PRCC (regime flip from gamma=0 to gamma=1)
    ax = axes[1, 1]
    lhs = p3["lhs_global_sensitivity"]
    p_keys = ["eff_haz_scale", "maat_scale", "maat_shift", "z_C", "z_D", "z_S", "z_I"]
    p_labs = ["Eff. hazard scale", "MAAT spread", "MAAT shift", "Zone mult. C", "Zone mult. D", "Zone mult. S", "Zone mult. I"]
    yp = np.arange(len(p_keys))
    pr0 = [lhs["LHS_A_no_form"]["prcc"][k] for k in p_keys]
    pr1 = [lhs["LHS_C_form_1"]["prcc"][k] for k in p_keys]
    ax.barh(yp + 0.17, pr0, height=0.30, color="#e45756", alpha=0.85, label="No formation ($\\gamma=0$)")
    ax.barh(yp - 0.17, pr1, height=0.30, color="#4c78a8", alpha=0.85, label="Balanced formation ($\\gamma=1$)")
    ax.axvline(0.0, color="k", lw=0.9)
    ax.set_yticks(yp); ax.set_yticklabels(p_labs, fontsize=8.2)
    ax.set_xlim(-0.85, 0.95)
    ax.set_xlabel("Spearman PRCC with $\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$")
    ax.set_title("(e) Joint LHS parameter drivers ($n=400$)")
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")

    # (f) Joint LHS 5th-95th intervals & P(R>=3) across formation regimes
    ax = axes[1, 2]
    lhs_specs = [
        ("LHS_A_no_form",   "$\\gamma=0$\n(no form.)", "#e45756"),
        ("LHS_B_form_0_1",  "$\\gamma\\in[0,1]$\n(sub-bal.)", "#f58518"),
        ("LHS_C_form_1",    "$\\gamma=1$\n(balanced)", "#4c78a8"),
        ("LHS_D_form_0_25", "$\\gamma\\in[0,2.5]$\n(wide)", "#b279a2"),
    ]
    x_l = np.arange(len(lhs_specs))
    for i, (lk, llab, lcol) in enumerate(lhs_specs):
        d_l = lhs[lk]
        q = d_l["R_quantiles"]
        qg = d_l["Rgross_quantiles"]
        ax.plot([i - 0.12, i - 0.12], [q["q05"], q["q95"]], color=lcol, lw=4.5, solid_capstyle="round", label="$\\mathcal{R}$ (5th–95th)" if i == 0 else "")
        ax.scatter([i - 0.12], [q["q50"]], color="white", edgecolor=lcol, s=42, lw=1.8, zorder=5)
        ax.plot([i + 0.12, i + 0.12], [qg["q05"], qg["q95"]], color="#333333", lw=2.2, ls="--", label="$\\mathcal{R}_{\\mathrm{gross}}$ (5th–95th)" if i == 0 else "")
        ax.scatter([i + 0.12], [qg["q50"]], color="#333333", marker="D", s=26, zorder=5)
        ax.text(i, q["q95"] + 0.13, f"P≥3:\n{d_l['prob_R_ge_3_pct']:.1f}%", ha="center", va="bottom", fontsize=7.5, color=lcol)
    ax.axhline(3.0, color="k", ls=":", lw=1.2)
    ax.set_xticks(x_l); ax.set_xticklabels([s[1] for s in lhs_specs], fontsize=8.2)
    ax.set_ylabel("Joint LHS $\\mathcal{R}(0.5)$ & $\\mathcal{R}_{\\mathrm{gross}}(0.5)$")
    ax.set_title("(f) Joint assumed-parameter uncertainty ($n=400$)")
    ax.set_ylim(0.8, 5.05)
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")

    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "fig5_formation_and_sensitivity.png"), dpi=160)
    plt.close(fig)

    # Fig 6: Round 2 Audit — Scale-1 Growth + Balanced Formation (Gamma_0 = 3.44) vs Balanced Total Gain (Gamma_0 <= 1)
    aud = p3["scale1_growth_form1_audit"]
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.7))

    # (a) Stress tests & Cox shocks on S1a_Growth_Form1_Const vs balanced controls
    ax = axes[0]
    mfs = aud["meanfield_scope_and_assumption_stress"]
    cox_ms = aud["cox_multiseed_and_realN"]
    cox_ar0_max = max(r["R_ens_w05_q95"] for r in cox_ms if r["form_mode"] == "const" and r["N_lakes"] == 12000 and r["phi_ar1"] == 0.0)
    cox_ar05_max = max(r["R_ens_w05_q95"] for r in cox_ms if r["form_mode"] == "const" and r["N_lakes"] == 12000 and r["phi_ar1"] == 0.5)
    cox_ar0_gr = max(r["R_gross_mean_w05"] for r in cox_ms if r["form_mode"] == "const" and r["N_lakes"] == 12000 and r["phi_ar1"] == 0.0)
    cox_ar05_gr = max(r["R_gross_mean_w05"] for r in cox_ms if r["form_mode"] == "const" and r["N_lakes"] == 12000 and r["phi_ar1"] == 0.5)
    case_bars = [
        ("S1a+G+F1 base (MF)",          mfs["S1a_Growth_Form1_Const"]["baseline"]["R_w05"],      mfs["S1a_Growth_Form1_Const"]["baseline"]["R_gross_w05"], "#e45756"),
        ("S1a+G+F1 + Cox ($\\phi=0$, q95)", cox_ar0_max,                                         cox_ar0_gr,                                               "#d62728"),
        ("S1a+G+F1 + Cox ($\\phi=0.5$, q95)", cox_ar05_max,                                      cox_ar05_gr,                                              "#a50f15"),
        ("S1a+G+F1 ($\\alpha=2.5$, MF)", mfs["S1a_Growth_Form1_Const"]["alpha_2.5"]["R_w05"],    mfs["S1a_Growth_Form1_Const"]["alpha_2.5"]["R_gross_w05"], "#e45756"),
        ("S1a+G+F1 ($\\dot T=0.01$, MF)", mfs["S1a_Growth_Form1_Const"]["dTdt_0.01"]["R_w05"],   mfs["S1a_Growth_Form1_Const"]["dTdt_0.01"]["R_gross_w05"], "#e45756"),
        ("S1a+G+F1 ($-1\\,^\\circ$C MAAT, MF)", mfs["S1a_Growth_Form1_Const"]["shift_-1C"]["R_w05"], mfs["S1a_Growth_Form1_Const"]["shift_-1C"]["R_gross_w05"], "#e45756"),
        ("S1a+G+F1 ($0.5\\times$ spread, MF)", mfs["S1a_Growth_Form1_Const"]["scale_0.5"]["R_w05"], mfs["S1a_Growth_Form1_Const"]["scale_0.5"]["R_gross_w05"], "#e45756"),
        ("Bal. total gain ($\\Gamma_0=1$, Cox q95)", p3["scenarios"]["S1a_BalTotalGain_Cox_AR05"]["R_ens_w05_q95"], p3["scenarios"]["S1a_BalTotalGain_Cox_AR05"]["R_gross_mean_w05"], "#4c78a8"),
        ("S2b+G+F1 (scale 10, Cox q95)", p3["scenarios"]["S2b_Cox_Form1_Growth"]["R_ens_w05_q95"], p3["scenarios"]["S2b_Cox_Form1_Growth"]["R_gross_mean_w05"], "#54a24b"),
    ]
    y_b = np.arange(len(case_bars))
    for i, (lb, rv, rgv, col) in enumerate(case_bars):
        ax.barh(i, rv, height=0.58, color=col, alpha=0.85, label="Net $\\mathcal{R}(0.5\\,^\\circ\\mathrm{C})$" if i == 0 else "")
        ax.scatter([rgv], [i], color="black", marker="D", s=30, zorder=5, label="Gross $\\mathcal{R}_{\\mathrm{gross}}(0.5\\,^\\circ\\mathrm{C})$" if i == 0 else "")
        ax.text(rv + 0.06, i, f"{rv:.2f}", va="center", fontsize=8)
    ax.axvline(3.0, color="k", ls=":", lw=1.2)
    ax.set_yticks(y_b); ax.set_yticklabels([c[0] for c in case_bars], fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlim(0.0, 4.4)
    ax.set_xlabel("$\\mathcal{R}(0.5\\,^\\circ\\mathrm{C})$ (bars) vs $\\mathcal{R}_{\\mathrm{gross}}$ (diamonds)")
    ax.set_title("(a) Scale-1 growth+form ($\\Gamma_0=3.44$)\nvs balanced total-gain controls")
    ax.legend(fontsize=7.4, frameon=False, loc="lower right")

    # (b) Growth + Form1 across hazard_scale (showing transition from excess total gain Gamma0 > 1 to balanced)
    ax = axes[1]
    hsw = aud["growth_form1_hazard_scale_sweep"]
    xs = [r["hazard_scale"] for r in hsw]
    ax.semilogx(xs, [r["const_base"]["R_w05"] for r in hsw], "o-", lw=2, ms=4, color="#4c78a8", label="Baseline ($\\alpha=3, \\dot T=0.02$)")
    ax.semilogx(xs, [r["const_a25"]["R_w05"] for r in hsw], "s--", lw=1.7, ms=3.8, color="#f58518", label="$\\alpha=2.5$")
    ax.semilogx(xs, [r["const_dT001"]["R_w05"] for r in hsw], "^-.", lw=1.7, ms=3.8, color="#b279a2", label="$\\dot T=0.01\\,^\\circ$C/yr")
    ax.semilogx(xs, [r["const_shiftm1"]["R_w05"] for r in hsw], "d-", lw=1.8, ms=4, color="#e45756", label="MAAT $-1\\,^\\circ$C")
    ax.semilogx(xs, [r["const_base"]["R_gross_w05"] for r in hsw], "x:", lw=1.5, ms=4, color="#333333", label="Baseline $\\mathcal{R}_{\\mathrm{gross}}$")
    ax.axhline(3.0, color="k", ls=":", lw=1.2)
    ax.axvline(1.0, color="gray", ls="--", lw=0.9)
    ax.axvline(10.0, color="gray", ls=":", lw=0.9)
    ax.text(1.06, 5.42, "scale=1\n($\\Gamma_0=3.44$)", fontsize=7.5, color="gray")
    ax.text(10.6, 3.18, "scale=10\n($\\Gamma_0=1.24$)", fontsize=7.5, color="gray")
    ax.set_xlabel("Hazard scale multiplier (Nitze growth + $\\gamma=1$ form.)")
    ax.set_ylabel("Mean-field $\\mathcal{R}(0.5\\,^\\circ\\mathrm{C})$")
    ax.set_title("(b) Net-cancellation divergence at low\nhazard scale (excess $\\Gamma_0 = 1 + \\bar g/2\\bar\\lambda_0$)")
    ax.set_ylim(1.0, 6.2)
    ax.legend(fontsize=7.3, frameon=False, loc="upper right")

    # (c) Joint 400-sample Sec. 8 scope LHS (alpha, dTdt, MAAT, zone_mult)
    ax = axes[2]
    slhs = aud["sec8_scope_lhs_400"]
    s_specs = [
        ("S1a_Growth_Form1_Const", "hs=1\nG+F1\n(const)", "#e45756"),
        ("S1a_Growth_Form1_PF",    "hs=1\nG+F1\n(pf)",    "#f58518"),
        ("S1a_Form1_NoGrowth",     "hs=1\nF1\nonly",      "#54a24b"),
        ("S1a_BalTotalGain",       "hs=1\n$\\Gamma_0=1$\nG+F", "#4c78a8"),
        ("S1d_Growth_Form1_Const", "hs=10\nG+F1\n(const)", "#72b7b2"),
        ("S1b_Form1_NoGrowth",     "hs=10\nF1\nonly",     "#2f5d8a"),
    ]
    x_s = np.arange(len(s_specs))
    for i, (sk, slab, scol) in enumerate(s_specs):
        d_s = slhs[sk]
        q = d_s["R_quantiles"]
        qg = d_s["Rgross_quantiles"]
        ax.plot([i - 0.14, i - 0.14], [q["q05"], q["q95"]], color=scol, lw=4.5, solid_capstyle="round", label="$\\mathcal{R}$ (5th–95th)" if i == 0 else "")
        ax.scatter([i - 0.14], [q["q50"]], color="white", edgecolor=scol, s=38, lw=1.7, zorder=5)
        ax.plot([i + 0.14, i + 0.14], [qg["q05"], qg["q95"]], color="#333333", lw=2.0, ls="--", label="$\\mathcal{R}_{\\mathrm{gross}}$ (5th–95th)" if i == 0 else "")
        ax.scatter([i + 0.14], [qg["q50"]], color="#333333", marker="D", s=24, zorder=5)
        ax.text(i, min(q["q95"] + 0.18, 6.75), f"{d_s['prob_R_ge_3_pct']:.0f}%", ha="center", va="bottom", fontsize=7.6, color=scol, fontweight="bold")
    ax.axhline(3.0, color="k", ls=":", lw=1.2)
    ax.set_xticks(x_s); ax.set_xticklabels([s[1] for s in s_specs], fontsize=7.6)
    ax.set_ylabel("Joint Sec.-8-scope LHS $\\mathcal{R}(0.5)$ & $\\mathcal{R}_{\\mathrm{gross}}$")
    ax.set_title("(c) Joint LHS over Sec. 8 scope + MAAT/zone\n($n=400$; labels show $P(\\mathcal{R}\\geq 3)$)")
    ax.set_ylim(0.8, 7.3)
    ax.legend(fontsize=7.3, frameon=False, loc="upper right")

    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "fig6_scale1_growth_form_audit.png"), dpi=160)
    plt.close(fig)


# Global handles for figure helper
p3_dummy_lln = None
p2_reinken_trace = None


def main():
    global p3_dummy_lln, p2_reinken_trace
    t0 = time.time()
    print("[1/5] Running Pillar 1: Empirical synchrony & overdispersion audit...")
    p1 = pillar1_empirical_audit()
    cv_det = p1["chen_2023"]["cv_shock_detrended_df18"]

    print("[2/5] Running Pillar 2: Analytical theorems & convergence...")
    t1_dkw = theorem1_dkw_check()
    t2_surv = theorem2_exact_and_convergence()
    t3_cox = theorem3_cox_process_shocks(cv_shock_pan=cv_det)
    t4_cr = theorem4_cascade_and_reinken_pde()
    p3_dummy_lln = t3_cox["lln_saturation"]
    p2_reinken_trace = t4_cr["ode_500yr_trace"]

    print("[3/5] Running Reinken (2026) TLM validation (Table 2 & Table 3)...")
    reinken_val = validate_reinken_tlm()

    print("[4/5] Running Pillar 3: Calibrated pan-Arctic simulations & phase diagrams...")
    p3, p3_traces = pillar3_panarctic_simulations(cv_det)

    print("[5/5] Running Pillar 4: Observational detectability & generating figures...")
    p4 = pillar4_detectability()

    make_figures(p1, t2_surv, p3, p3_traces, p4)

    summary = {
        "runtime_sec": round(time.time() - t0, 2),
        "pillar1_empirical": p1,
        "theorem1_dkw": t1_dkw,
        "theorem2_survival_cliff": t2_surv,
        "theorem3_cox_shocks": t3_cox,
        "theorem4_cascade_and_reinken": {k: v for k, v in t4_cr.items() if k != "ode_500yr_trace"},
        "reinken_tlm_validation": reinken_val,
        "pillar3_panarctic": p3,
        "pillar4_detectability": p4,
    }
    out_json = os.path.join(OUTDIR, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Done in {summary['runtime_sec']} s. Saved {out_json} and fig1-fig6 PNGs.")

    # Print crisp console highlights
    c = p1["chen_2023"]
    print(f"\n--- KEY NUMBERS ---")
    print(f"Chen 2023 OLS check: t={c['t_stat']:.3f}, p={c['p_recomputed']:.4f} (reported 0.08)")
    print(f"Chen 2023 Fano: raw={c['fano_raw']:.2f}, detrended={c['fano_detrended_df18']:.2f} (95% CI {c['fano_detrended_ci95'][0]:.1f}-{c['fano_detrended_ci95'][1]:.1f})")
    print(f"Chen 2023 shock CV: {c['cv_shock_detrended_df18']:.3f} (95% CI {c['cv_shock_detrended_ci95'][0]:.3f}-{c['cv_shock_detrended_ci95'][1]:.3f}), size-tail N/Neff LB={c['size_tail_inflation_lower_bound']:.2f}")
    print(f"Nitze 2018 sign cancellation kappa: all={p1['nitze_2018']['all_transects_overall']['sign_cancellation_ratio']:.3f}, high+med ice={p1['nitze_2018']['high_and_med_ice_all_transects']['sign_cancellation_ratio']:.3f}")
    print(f"Nitze 2020 min 17-yr regional CV: count={p1['nitze_2020']['cv_reg_min_count_17yr']:.3f}, area={p1['nitze_2020']['cv_reg_min_area_17yr']:.3f}, top5 share={p1['nitze_2020']['top5_share_of_1622ha']:.3f}")
    print(f"Thm 2 const-hazard err={t2_surv['limiting_cases']['const_hazard_max_abs_err']:.2e}, adiabatic step R={t2_surv['limiting_cases']['adiabatic_step_R_w05']:.4f} (theory {t2_surv['limiting_cases']['adiabatic_step_theory']:.4f})")
    print(f"Thm 4 Reinken ODE invariant err={t4_cr['reinken_exact_invariant']['ode_max_rel_invariant_err']:.2e}; PDE(800,0.025) err_Aw={t4_cr['pde_convergence'][-1]['rel_err_Aw100']:.2e}")
    print("\nPan-Arctic Scenarios R(w=0.5 C):")
    for k, v in p3["scenarios"].items():
        print(f"  {k:34s} | A(4C)={v['A_end_warm']:.3f} | R_mean={v['R_mean_w05']:.3f} (depl={v['R_matched_depletion_w05']:.3f}, exc={v['R_excess_vs_depletion']:.2f}) | R_95={v['R_ens_w05_q95']:.3f} | commit={v['committed_extra_loss']:.3f}")


if __name__ == "__main__":
    main()
