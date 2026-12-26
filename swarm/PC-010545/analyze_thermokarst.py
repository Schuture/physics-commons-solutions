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
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010545/analyze_thermokarst.py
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

    # Bimodal test: what fraction f_crit in a narrow band (-6 C, sigma=0.5 C) vs background (-7 C, sigma=4 C)
    # is needed for R(w=0.5 C) >= 3.0?
    bimodal_curve = []
    for f1 in np.linspace(0.0, 1.0, 21):
        S_bi = survival_hazard_curve(
            T_std, 3.82e-3, 3.82e-3 * 10.9, 0.02, 3.0, "bimodal", 1600,
            {"mu1": -6.0, "s1": 0.5, "mu2": -7.0, "s2": 4.0, "f1": float(f1)}
        )
        bimodal_curve.append({"f_narrow": float(f1), "R_w05": slope_amplification(T_std, S_bi, 0.5)["R_w"], "S_end": float(S_bi[-1])})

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


def build_panarctic_population(mode="thermokarst_ice_rich"):
    """
    Construct calibrated pan-Arctic lake-sector population from Nitze (2018) Table 1 (T1-T4),
    Chen (2023) size-class shares/hazards, and representative lowland permafrost MAAT bands.
    Returns arrays of transect/class weights, baseline growth drift mu_g, baseline drainage hazard lam0,
    MAAT mean and spread.
    """
    tr = DATA["nitze_2018"]["transects"]
    c_sc = DATA["chen_2023"]["size_classes"]
    # Representative baseline MAAT (deg C) and intra-transect spread (deg C) across T1-T4 lowlands
    # (Anchored to literature ranges: e.g. Nitze 2020 ground temp -3.5 to -0.8 C in NW AK;
    #  continuous Siberia -14 to -6 C; discontinuous W. Siberia -5 to -1 C; E. Canada -8 to +1 C)
    maat_specs = {
        "T1_Western_Siberia": {"C": (-9.0, 2.5), "D": (-3.5, 1.5), "S": (-1.5, 1.0), "I": (-0.5, 0.8)},
        "T2_Eastern_Siberia": {"C": (-11.5, 2.5), "D": (-4.0, 1.5), "S": (-2.0, 1.0), "I": (-0.5, 0.8)},
        "T3_Alaska":          {"C": (-8.5, 3.0), "D": (-2.5, 1.5), "S": (-1.0, 1.0), "I": (-0.5, 0.8)},
        "T4_Eastern_Canada":  {"C": (-7.5, 2.5), "D": (-3.0, 1.5), "S": (-1.0, 1.0), "I": (0.0, 0.8)},
    }
    # Size class area shares and annual hazard (from Chen 2023 2001-2020 mean scaled by class ratio)
    lam_pan_20yr = DATA["chen_2023"]["drained_2001_2020"] / (DATA["chen_2023"]["total_lakes_gt_1ha"] * 20.0)
    overall_dens = c_sc["overall_lake_wise_density_1984_2020"]
    size_specs = [
        ("small",  c_sc["small_1_10_ha"]["area_share"],  lam_pan_20yr * c_sc["small_1_10_ha"]["lake_wise_density_1984_2020"] / overall_dens),
        ("medium", c_sc["medium_10_100_ha"]["area_share"], lam_pan_20yr * c_sc["medium_10_100_ha"]["lake_wise_density_1984_2020"] / overall_dens),
        ("large",  c_sc["large_gt_100_ha"]["area_share"], lam_pan_20yr * c_sc["large_gt_100_ha"]["lake_wise_density_1984_2020"] / overall_dens),
    ]
    # Chen (2023) reports discontinuous / very-likely-TK densities are ~2-3x average
    zone_mult = {"C": 0.7, "D": 2.0, "S": 1.3, "I": 1.0}
    tk_mult = 2.5 if mode == "thermokarst_ice_rich" else 1.0

    groups = []
    for tname, td in tr.items():
        # Estimate high+med ice fraction for each transect when filtering to thermokarst-prone lakes
        ice_frac = (td["High_ice"]["area_2014_km2"] + td["Med_ice"]["area_2014_km2"]) / td["overall"]["area_2014_km2"]
        # Use transect annual net rate to set baseline growth drift mu_g = net_rate + lam_eff
        net_ann = (td["overall"]["net_km2"] / td["overall"]["area_2014_km2"]) / 15.0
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
                # Calibrate growth drift slightly positive/negative from observed Nitze 2018 loss/growth
                # Clamp to physically realistic range [-0.005, +0.005] yr^-1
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


def run_panarctic_ensemble(
    groups, N_lakes=20000, M_ens=200, T_max=4.0, dTdt=0.02, dt=1.0, alpha=3.0,
    J=10.9, hazard_scale=1.0, K_eff=21, cv_reg=0.0, phi_ar1=0.0, R0_cascade=0.0,
    R0_rising=False, cascade_cap_frac=0.05, include_growth=False, seed=0, maat_scale=1.0,
    maat_shift=0.0, hold_plateau_yr=0.0, n_theta=16, force_single_maat=None
):
    """
    Fast, exact stratified multi-region pan-Arctic lake ensemble simulator (calibrated to
    Nitze 2018, Chen 2023, Nitze 2020, Reinken 2026 growth/drainage structure).

    Uses exact Binomial draws over (group, MAAT-stratum, synoptic-sector) integer lake counts,
    which is distributionally identical to simulating N_lakes individual Bernoulli lakes while
    allowing refinement all the way to the real Chen (2023) count N_lakes = 5,830,000!
    """
    rng = np.random.default_rng(seed)
    n_warm = int(round((T_max / dTdt) / dt))
    n_plat = int(round(hold_plateau_yr / dt))
    n_steps = n_warm + n_plat
    t_arr = np.arange(n_steps + 1) * dt
    T_arr = np.minimum(T_max, dTdt * t_arr)

    K_active = K_eff if cv_reg > 0.0 or R0_cascade > 0.0 else 1
    # Build stratified cells: (group, theta_bin) for exact mean-field, and x K_active for MC
    wts_g = np.array([g["weight"] for g in groups])
    n_g = len(groups)
    # Build (n_g * n_theta) cells
    n_gt = n_g * n_theta
    lam0_gt = np.empty(n_gt)
    g_gt = np.empty(n_gt)
    theta_gt = np.empty(n_gt)
    w_gt = np.empty(n_gt)
    u_mid = (np.arange(n_theta) + 0.5) / n_theta
    z_mid = stats.norm.ppf(u_mid)
    for gi, g in enumerate(groups):
        sl = slice(gi * n_theta, (gi + 1) * n_theta)
        lam0_gt[sl] = g["lam0"] * hazard_scale
        g_gt[sl] = g["g_ann"] if include_growth else 0.0
        if force_single_maat is not None:
            mu_m, sig_m = force_single_maat
        else:
            mu_m = g["mu_MAAT"] + maat_shift
            sig_m = max(0.05, g["sigma_MAAT"] * maat_scale)
        theta_gt[sl] = mu_m + sig_m * z_mid
        w_gt[sl] = g["weight"] / n_theta

    # 1. Exact mean-field curve (N -> inf, zero shocks, zero cascade)
    # Aligned exactly with MC: surviving lake fraction decays via exp(-lam*dt),
    # while surviving lake mean area follows exact logistic solution of da/dt = g*a*(1 - a/2).
    A_mf = np.empty(n_steps + 1)
    alive_mf = np.ones(n_gt)
    area_mf = np.ones(n_gt)
    A_mf[0] = 1.0
    for k in range(n_steps):
        T_mid = 0.5 * (T_arr[k] + T_arr[k + 1])
        lam_mid = np.where(theta_gt + alpha * T_mid < 0.0, lam0_gt, lam0_gt * J)
        if include_growth:
            area_mf = 2.0 / (1.0 + (2.0 / area_mf - 1.0) * np.exp(-g_gt * dt))
        alive_mf = alive_mf * np.exp(-lam_mid * dt)
        A_mf[k + 1] = float((alive_mf * area_mf) @ w_gt)

    # 2. Allocate integer lake counts across (n_gt, K_active) summing to N_lakes
    # Exact largest-remainder allocation (or float expected share weights for area normalization)
    w_mat = np.broadcast_to(w_gt[:, None] / K_active, (n_gt, K_active)).copy()
    float_cnt = w_mat * N_lakes
    base_cnt = np.floor(float_cnt).astype(np.int64)
    # Keep per-cell area weight proportional to true stratum weight / cell count when count > 0
    # When N_lakes is small relative to n_gt*K_active, sample multinomially once to avoid empty-rounding bias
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

    # Flatten only nonzero cells for blazing speed!
    nz_gt, nz_sec = np.nonzero(cnt_init)
    n_cells = len(nz_gt)
    lam0_c = lam0_gt[nz_gt]
    g_c = g_gt[nz_gt]
    theta_c = theta_gt[nz_gt]
    cnt0_c = cnt_init[nz_gt, nz_sec]
    w_c = w_per_lake[nz_gt, nz_sec]
    # Precompute sector membership lists (only needed if R0_cascade > 0 or R0_rising)
    need_sec = (R0_cascade > 0.0) or R0_rising
    sec_cell_idx = [np.flatnonzero(nz_sec == s) for s in range(K_active)] if need_sec else None
    sec_tot_init = [int(np.sum(cnt0_c[idx])) for idx in sec_cell_idx] if need_sec else None

    # Precompute crossing mask / base hazard per step
    T_mids = 0.5 * (T_arr[:-1] + T_arr[1:])
    # Cox AR(1) setup
    if cv_reg > 0.0:
        sig_ln = math.sqrt(math.log(1.0 + cv_reg**2))
        mu_ln = -0.5 * sig_ln**2
        innov_sd = sig_ln * math.sqrt(max(0.0, 1.0 - phi_ar1**2))

    A_ens = np.empty((M_ens, n_steps + 1))
    A_ens[:, 0] = 1.0

    if not include_growth:
        # Pure abrupt-drainage ensemble: exact Binomial draws over alive counts!
        # Hold each annual Cox shock constant over each 1-yr calendar interval when dt < 1.0.
        chunk = 40
        for m0 in range(0, M_ens, chunk):
            m1 = min(M_ens, m0 + chunk)
            mc = m1 - m0
            alive = np.broadcast_to(cnt0_c, (mc, n_cells)).copy()
            if cv_reg > 0.0:
                gs = rng.normal(mu_ln, sig_ln, size=(mc, K_active))
                prev_yr = 0
            for k in range(n_steps):
                lam_base = np.where(theta_c + alpha * T_mids[k] < 0.0, lam0_c, lam0_c * J)
                if cv_reg > 0.0:
                    cur_yr = int(math.floor(0.5 * (t_arr[k] + t_arr[k + 1])))
                    if cur_yr > prev_yr:
                        for _ in range(cur_yr - prev_yr):
                            gs = mu_ln + phi_ar1 * (gs - mu_ln) + rng.normal(0.0, innov_sd, size=(mc, K_active))
                        prev_yr = cur_yr
                    shock = np.exp(gs)[:, nz_sec]
                    p_dr = -np.expm1(-lam_base * shock * dt)
                else:
                    p_dr = np.broadcast_to(-np.expm1(-lam_base * dt), (mc, n_cells))
                drained = rng.binomial(alive, p_dr)
                alive -= drained
                if R0_cascade > 0.0 or R0_rising:
                    # If R0_rising, ramp R0(T) smoothly from 0 at T=0 to 0.85 at T=2 C and hold (percolation onset)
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
                A_ens[m0:m1, k + 1] = alive @ w_c
    else:
        # Growth + abrupt drainage: exact logistic mean area per surviving lake (matching A_mf above)
        chunk = 40
        for m0 in range(0, M_ens, chunk):
            m1 = min(M_ens, m0 + chunk)
            mc = m1 - m0
            alive = np.broadcast_to(cnt0_c, (mc, n_cells)).copy()
            area_mult = np.ones(n_cells)
            if cv_reg > 0.0:
                gs = rng.normal(mu_ln, sig_ln, size=(mc, K_active))
                prev_yr = 0
            for k in range(n_steps):
                area_mult = 2.0 / (1.0 + (2.0 / area_mult - 1.0) * np.exp(-g_c * dt))
                lam_base = np.where(theta_c + alpha * T_mids[k] < 0.0, lam0_c, lam0_c * J)
                if cv_reg > 0.0:
                    cur_yr = int(math.floor(0.5 * (t_arr[k] + t_arr[k + 1])))
                    if cur_yr > prev_yr:
                        for _ in range(cur_yr - prev_yr):
                            gs = mu_ln + phi_ar1 * (gs - mu_ln) + rng.normal(0.0, innov_sd, size=(mc, K_active))
                        prev_yr = cur_yr
                    shock = np.exp(gs)[:, nz_sec]
                    p_dr = -np.expm1(-lam_base * shock * dt)
                else:
                    p_dr = np.broadcast_to(-np.expm1(-lam_base * dt), (mc, n_cells))
                alive -= rng.binomial(alive, p_dr)
                A_ens[m0:m1, k + 1] = alive @ (w_c * area_mult)

    # Compute R(w) on warming segment ONLY, plus matched-depletion exponential benchmark!
    T_w = T_arr[: n_warm + 1]
    A_mf_w = A_mf[: n_warm + 1]
    A_ens_w = A_ens[:, : n_warm + 1]
    A_mean_w = np.mean(A_ens_w, axis=0)
    m_mf = slope_amplification(T_w, A_mf_w, w=0.5)
    m_mean = slope_amplification(T_w, A_mean_w, w=0.5)
    # Matched constant-hazard exponential reaching identical A(T_max) / A(0)
    a_end = float(A_mean_w[-1])
    if 0.0 < a_end < 1.0:
        x_m = -math.log(a_end)
        A_exp_m = np.exp(-x_m * (T_w - T_w[0]) / (T_w[-1] - T_w[0]))
        R_matched_depl = slope_amplification(T_w, A_exp_m, w=0.5)["R_w"]
    else:
        R_matched_depl = 1.0
    R_ens_05, _, _ = slope_amplification_batch(T_w, A_ens_w, w=0.5)
    R_ens_025, _, _ = slope_amplification_batch(T_w, A_ens_w, w=0.25)
    R_ens_10, _, _ = slope_amplification_batch(T_w, A_ens_w, w=1.0)

    out = {
        "T_warm": T_w,
        "A_mf_warm": A_mf_w,
        "A_mean_warm": A_mean_w,
        "A_q05_warm": np.quantile(A_ens_w, 0.05, axis=0),
        "A_q95_warm": np.quantile(A_ens_w, 0.95, axis=0),
        "A_end_warm": a_end,
        "A_end_plateau": float(np.mean(A_ens[:, -1])),
        "committed_extra_loss": float(A_mean_w[-1] - np.mean(A_ens[:, -1])),
        "R_mf_w05": m_mf["R_w"],
        "R_mean_w05": m_mean["R_w"],
        "R_matched_depletion_w05": float(R_matched_depl),
        "R_excess_vs_depletion": float(m_mean["R_w"] / R_matched_depl) if R_matched_depl > 0 else np.nan,
        "R_ens_w05_q50": float(np.nanmedian(R_ens_05)),
        "R_ens_w05_q95": float(np.nanquantile(R_ens_05, 0.95)),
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

    # 2D Phase Diagram A: (sigma_MAAT / alpha, J = lam1/lam0) at Nitze2020 rate (lam0=3.82e-3) and Chen2023 rate (2.44e-4)
    T_pd = np.linspace(0.0, 4.0, 201)
    sigT_vals = np.linspace(0.15, 2.0, 30)  # deg C global equivalent = sigma_MAAT / alpha
    J_vals = np.geomspace(1.0, 100.0, 28)
    alpha_pd = 3.0
    R_grid_nitze = np.empty((len(J_vals), len(sigT_vals)))
    R_grid_chen = np.empty((len(J_vals), len(sigT_vals)))
    for i, Jv in enumerate(J_vals):
        for j, stv in enumerate(sigT_vals):
            sig_m = stv * alpha_pd
            # Condition on permafrost at T=0: baseline theta <= 0 C
            Sn = survival_hazard_curve(T_pd, 3.82e-3, 3.82e-3 * Jv, 0.02, alpha_pd, "gaussian", 400, {"mu": -6.0, "sigma": sig_m}, truncate_le_Tc=True)
            Sc = survival_hazard_curve(T_pd, 2.44e-4, 2.44e-4 * Jv, 0.02, alpha_pd, "gaussian", 400, {"mu": -6.0, "sigma": sig_m}, truncate_le_Tc=True)
            R_grid_nitze[i, j] = slope_amplification(T_pd, Sn, w=0.5)["R_w"]
            R_grid_chen[i, j] = slope_amplification(T_pd, Sc, w=0.5)["R_w"]
    # Exact brentq R=3.0 intercepts on truncate_le_Tc=True (n_theta=1600, dT=0.01) + truncated MAAT moments
    T_ex = np.linspace(0.0, 4.0, 401)
    def R_eval(lam0, Jv, stv):
        Sc = survival_hazard_curve(T_ex, lam0, lam0 * Jv, 0.02, alpha_pd, "gaussian", 1600, {"mu": -6.0, "sigma": stv * alpha_pd}, truncate_le_Tc=True)
        return slope_amplification(T_ex, Sc, w=0.5)["R_w"]

    exact_bnds = {}
    for lbl, l0 in [("Nitze2020", 3.82e-3), ("Chen2023", 2.44e-4)]:
        max_sigT_J100 = float(optimize.brentq(lambda s: R_eval(l0, 100.0, s) - 3.0, 0.05, 1.0))
        min_J_s015 = float(optimize.brentq(lambda j: R_eval(l0, j, 0.15) - 3.0, 1.0, 150.0))
        min_J_s001 = float(optimize.brentq(lambda j: R_eval(l0, j, 0.01) - 3.0, 1.0, 150.0))
        exact_bnds[lbl] = {
            "max_sigT_at_J100": max_sigT_J100,
            "max_sigMAAT_at_J100": max_sigT_J100 * alpha_pd,
            "min_J_at_sigT_015": min_J_s015,
            "min_J_at_sigT_001": min_J_s001,
            "R_at_sigT_133_J109": float(R_eval(l0, 10.9, 1.3333)),
            "R_at_sigT_001_J109": float(R_eval(l0, 10.9, 0.01)),
        }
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

    return {
        "maat_moments": {"thermokarst_ice_rich": maat_tk, "all_lakes": maat_all},
        "cv_reg_matched_K21": cv_reg_match,
        "scenarios": scen_results,
        "abm_convergence": conv_abm,
        "phase_diagram_A": {
            "sigT_vals": sigT_vals.tolist(),
            "J_vals": J_vals.tolist(),
            "R_grid_nitze": R_grid_nitze.tolist(),
            "R_grid_chen": R_grid_chen.tolist(),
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
    # Bimodal threshold sweep
    f_bi = [d["f_narrow"] for d in p2["bimodal_sweep"]]
    R_bi = [d["R_w05"] for d in p2["bimodal_sweep"]]
    ax.plot(f_bi, R_bi, "o-", ms=3, lw=2, color="#e45756")
    ax.axhline(2.0, color="gray", ls="--", lw=1, label="$\\mathcal{R}=2$")
    ax.axhline(3.0, color="k", ls=":", lw=1.2, label="$\\mathcal{R}=3$ threshold")
    ax.set_xlabel("Fraction of lake area in narrow $-6\\pm 0.5\\,^\\circ$C band")
    ax.set_ylabel("$\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$")
    ax.set_title("(c) Bimodal clustering threshold\n(Nitze 2020 cliff, $J=10.9$)")
    ax.legend(fontsize=8, frameon=False)
    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "fig2_lln_reinken_bimodal.png"), dpi=160)
    plt.close(fig)

    # Fig 3: 2D Phase Diagrams (A: MAAT spread vs J; B: K_eff vs AR(1) phi)
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3))
    pdA = p3["phase_diagram_A"]
    X, Y = np.meshgrid(pdA["sigT_vals"], pdA["J_vals"])
    for ax, Z, ttl in [
        (axes[0], np.array(pdA["R_grid_chen"]), "(a) Chen (2023) baseline, $\\theta\\leq 0\\,^\\circ$C\n($\\lambda_0=2.44\\times 10^{-4}\\,\\mathrm{yr}^{-1}$)"),
        (axes[1], np.array(pdA["R_grid_nitze"]), "(b) Nitze (2020) baseline, $\\theta\\leq 0\\,^\\circ$C\n($\\lambda_0=3.82\\times 10^{-3}\\,\\mathrm{yr}^{-1}$)"),
    ]:
        cf = ax.contourf(X, Y, Z, levels=np.linspace(1.0, 7.5, 14), cmap="magma_r", extend="max")
        cs = ax.contour(X, Y, Z, levels=[2.0, 3.0, 5.0], colors=["white", "cyan", "lime"], linewidths=1.5)
        ax.clabel(cs, fmt="R=%g", fontsize=8)
        # Mark pan-Arctic estimated box (sigma_MAAT/alpha ~ 1.0-1.6 C, J ~ 10.9)
        ax.scatter([1.33], [10.9], s=90, marker="*", color="yellow", edgecolor="k", zorder=5, label="Pan-Arctic est.")
        ax.set_yscale("log")
        ax.set_xlabel("Global-equiv. MAAT spread $\\sigma_{\\mathrm{MAAT}}/\\alpha$ ($^\\circ$C)")
        ax.set_ylabel("Hazard jump $J = \\lambda_1/\\lambda_0$ at $0\\,^\\circ$C")
        ax.set_title(ttl)
        ax.legend(fontsize=8, loc="upper right", frameon=True)
        plt.colorbar(cf, ax=ax, label="$\\mathcal{R}(w=0.5\\,^\\circ\\mathrm{C})$")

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
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    plot_scens = [
        ("S0_Null_Smooth_Indep", "S0: Null smooth (growth+drain)", "#4c78a8", "-"),
        ("S1a_0C_Cliff_J10_Chen_TK", "S1a: 0°C cliff (Chen rate, TK)", "#54a24b", "-"),
        ("S1b_0C_Cliff_J10_Nitze_TK", "S1b: 0°C cliff (Nitze rate, TK)", "#f58518", "-"),
        ("S2b_Cox_Shocks_K21_Nitze_AR05", "S2b: +Cox shocks ($K=21, \\phi=0.5$)", "#e45756", "--"),
        ("S3b_Cascade_Rising_R0_0_to_085", "S3b: Rising cascade $R_0: 0\\to 0.85$", "#b279a2", ":"),
        ("S4c_Hyp_SingleBand_m6_sd05", "S4c: Single $-6\\pm 0.5\\,^\\circ$C band", "#9d755d", "-."),
    ]
    for key, lab, col, ls in plot_scens:
        tr = p3_traces[key]
        ax.plot(tr["T_warm"], tr["A_mean_warm"], lw=2, color=col, ls=ls, label=lab)
        if key == "S2b_Cox_Shocks_K21_Nitze_AR05":
            ax.fill_between(tr["T_warm"], tr["A_q05_warm"], tr["A_q95_warm"], color=col, alpha=0.15)
    ax.set_xlabel("Global warming $\\Delta T$ ($^\\circ$C)")
    ax.set_ylabel("Normalized pan-Arctic lake area $A(T)/A_0$")
    ax.set_title("(a) Pan-Arctic trajectories (SSP2-4.5, $0.02\\,^\\circ$C/yr, $\\alpha=3$)")
    ax.legend(fontsize=8, frameon=False)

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
    print(f"Done in {summary['runtime_sec']} s. Saved {out_json} and fig1-fig4 PNGs.")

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
