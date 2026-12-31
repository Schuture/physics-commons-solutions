#!/usr/bin/env python3
"""Reproducible numerical verification for PC-007809:
Deriving and relating the distance exponents of urban gravity models.

Single-process execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_urban_gravity.py

Outputs:
  results_data.json (in the same directory as this script)
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy import integrate, optimize, special
from scipy.ndimage import label

# ---------------------------------------------------------------------------
# Experiment 1: Exact lattice normalization, outer-mass fraction, mean step,
#               and Theorem 1 compatibility window.
# ---------------------------------------------------------------------------


def lattice_stats_2d(L: int, gammas: List[float]) -> Dict[str, Dict[str, float]]:
    """Compute exact discrete 2D square-lattice kernel moments within disk r <= L
    using quadrant symmetry (8x? use 4-quadrant axis handling for exactness)."""
    # Positive axes (x in 1..L, y = 0): multiplicity 4
    ax = np.arange(1, L + 1, dtype=np.float64)
    # Strictly positive quadrant (x in 1..L, y in 1..L), filtered to r <= L: mult 4
    # Process in row chunks to keep memory tiny even at L = 2048.
    L2 = float(L * L)
    half_L = 0.5 * L
    half_L2 = half_L * half_L

    Z = np.zeros(len(gammas), dtype=np.float64)
    Z_out = np.zeros(len(gammas), dtype=np.float64)
    R1 = np.zeros(len(gammas), dtype=np.float64)
    R2 = np.zeros(len(gammas), dtype=np.float64)
    gammas_arr = np.array(gammas, dtype=np.float64)

    # Axes contributions (multiplicity 4)
    mask_ax_out = ax >= half_L
    for ig, g in enumerate(gammas_arr):
        w = 4.0 * ax ** (-g)
        Z[ig] += w.sum()
        Z_out[ig] += w[mask_ax_out].sum()
        R1[ig] += (w * ax).sum()
        R2[ig] += (w * ax * ax).sum()

    # Interior of first quadrant (x >= 1, y >= 1, x^2 + y^2 <= L^2), mult 4
    xs_all = np.arange(1, L + 1, dtype=np.float64)
    chunk = 128
    for y0 in range(1, L + 1, chunk):
        y1 = min(L + 1, y0 + chunk)
        ys = np.arange(y0, y1, dtype=np.float64)[:, None]
        # Max x for smallest y in chunk
        xmax = int(math.floor(math.sqrt(max(0.0, L2 - y0 * y0))))
        if xmax < 1:
            continue
        xs = xs_all[:xmax][None, :]
        r2 = xs * xs + ys * ys
        m = r2 <= L2
        r2_v = r2[m]
        r_v = np.sqrt(r2_v)
        m_out = r2_v >= half_L2
        log_r = np.log(r_v)
        for ig, g in enumerate(gammas_arr):
            w = 4.0 * np.exp(-g * log_r)
            Z[ig] += w.sum()
            Z_out[ig] += w[m_out].sum()
            R1[ig] += (w * r_v).sum()
            R2[ig] += (w * r2_v).sum()

    out = {}
    for ig, g in enumerate(gammas):
        out[f"{g:.2f}"] = {
            "Z": float(Z[ig]),
            "F_out": float(Z_out[ig] / Z[ig]),
            "mean_r": float(R1[ig] / Z[ig]),
            "mean_r2": float(R2[ig] / Z[ig]),
        }
    return out


def continuum_F_out(gamma: float, L: float, a: float = 1.0) -> float:
    if abs(gamma - 2.0) < 1e-12:
        return math.log(2.0) / math.log(L / a)
    num = (0.5 * L) ** (2.0 - gamma) - L ** (2.0 - gamma)
    den = a ** (2.0 - gamma) - L ** (2.0 - gamma)
    return float(num / den)


def continuum_mean_r(gamma: float, L: float, a: float = 1.0) -> float:
    if abs(gamma - 2.0) < 1e-12:
        den = math.log(L / a)
    else:
        den = (L ** (2.0 - gamma) - a ** (2.0 - gamma)) / (2.0 - gamma)
    if abs(gamma - 3.0) < 1e-12:
        num = math.log(L / a)
    else:
        num = (L ** (3.0 - gamma) - a ** (3.0 - gamma)) / (3.0 - gamma)
    return float(num / den)


def run_exp1() -> Dict:
    gammas = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5]
    Ls = [64, 128, 256, 512, 1024, 2048]  # 2048 is "one size beyond" 1024
    table = {}
    for L in Ls:
        table[str(L)] = lattice_stats_2d(L, gammas)

    # Continuum asymptotics (with a = 1.0)
    asymp = {}
    for g in gammas:
        asymp[f"{g:.2f}"] = {
            "L1024_F_out_cont": continuum_F_out(g, 1024.0, 1.0),
            "L2048_F_out_cont": continuum_F_out(g, 2048.0, 1.0),
            "F_out_limit": (1.0 - 2.0 ** (g - 2.0)) if g < 2.0 else 0.0,
            "L1024_mean_r_cont": continuum_mean_r(g, 1024.0, 1.0),
            "L2048_mean_r_cont": continuum_mean_r(g, 2048.0, 1.0),
            "mean_r_over_L_limit": ((2.0 - g) / (3.0 - g)) if g < 2.0 else 0.0,
            "Z_converges": g > 2.0,
            "mean_r_converges": g > 3.0,
            "var_r_converges": g > 4.0,
        }

    # Exact compatibility check for 3D window (D_p = 2.14, Molinero & Thurner 2021)
    # and empirical European scaling (Bettencourt & Lobo 2015, Table 1)
    europe_gdp = {
        "France": (1.20, 1.15, 1.26),
        "UK": (1.12, 1.00, 1.25),
        "Spain": (1.13, 0.97, 1.30),
        "Italy": (1.08, 0.82, 1.35),
        "Germany": (1.17, 1.06, 1.28),
        "Europe_pooled": (1.17, 1.11, 1.22),
    }
    europe_area = {
        "France": (0.85, 0.75, 0.95),
        "UK": (0.90, 0.85, 0.95),
        "Spain": (1.09, 0.86, 1.32),
        "Italy": (0.86, 0.68, 1.04),
        "Germany": (0.95, 0.84, 1.06),
        "Europe_pooled": (0.93, 0.88, 0.98),
    }
    D_p_uk = 2.14
    beta_cap_3d = 2.0 - 2.0 / D_p_uk
    compat = {
        "D_p_ref": D_p_uk,
        "beta_super_max_3D_window": beta_cap_3d,
        "D_p_needed_for_Paris_gamma25_beta115": 2.5 / (2.0 - 1.15),
        "nations": {},
        "dimension_free_beta_sum_check": {},
        "setting_i_benchmark_comparison": {
            "note": "Theorem 1 constrains only settings (ii) and (iii) and places no universal bound on setting (i) mobility.",
            "boucherie2025_global_gamma_i": 0.98,
            "boucherie2025_intracity_gamma_i": [0.60, 0.20],
            "beta_super_implied_if_gamma_iii_eq_1_Dp2": 2.0 - 1.0 / 2.0,
            "beta_super_implied_if_gamma_iii_eq_1_Dp214": 2.0 - 1.0 / D_p_uk,
            "beta_super_implied_if_gamma_iii_eq_060_Dp2": 2.0 - 0.60 / 2.0,
            "beta_super_implied_if_gamma_iii_eq_060_Dp214": 2.0 - 0.60 / D_p_uk,
            "hong2019_RoL_note": "In Hong et al. (2019) Eq. (11), surrounding population scales as s_ij ~ r_ij^alpha, so effective D_p = alpha; the three limiting OD regimes give gamma_(i) in {0, D_p, 2*D_p} (none giving empirical 1 < beta < 2 directly, while 2*D_p > 2 overlaps localized setting (ii) and intermediate OD pairs Eq. (24) continuously interpolate across (0, 2*D_p)).",
        },
        "contact_degree_3D_window_check": {
            "Portugal_mobile_Schlapfer2014": {
                "beta": 1.12,
                "beta_ci": [1.11, 1.14],
                "gamma_iii_Dp214": (2.0 - 1.12) * D_p_uk,
                "gamma_iii_Dp214_ci": [(2.0 - 1.14) * D_p_uk, (2.0 - 1.11) * D_p_uk],
                "ci_excludes_3D_window": ((2.0 - 1.11) * D_p_uk) <= 2.0,
                "Dp_min_for_gamma_gt_2_ci_lo": 2.0 / (2.0 - 1.11),
            },
            "UK_landline_Schlapfer2014": {
                "beta_range": [1.08, 1.14],
                "beta_ci_envelope": [1.05, 1.17],
                "gamma_iii_Dp214_ci_envelope": [(2.0 - 1.17) * D_p_uk, (2.0 - 1.05) * D_p_uk],
                "ci_excludes_3D_window": ((2.0 - 1.05) * D_p_uk) <= 2.0,
            },
        },
    }
    for name, (b, lo, hi) in europe_gdp.items():
        g3_pt = (2.0 - b) * D_p_uk
        g3_hi_beta = (2.0 - hi) * D_p_uk
        g3_lo_beta = (2.0 - lo) * D_p_uk
        ci_overlaps_3d = (g3_lo_beta > 2.0) and (g3_hi_beta < D_p_uk)
        overlap_band = [max(2.0, g3_hi_beta), min(D_p_uk, g3_lo_beta)] if ci_overlaps_3d else None
        compat["nations"][name] = {
            "beta_gdp": b,
            "beta_gdp_ci": [lo, hi],
            "gamma_iii_if_Dp2": (2.0 - b) * 2.0,
            "gamma_iii_if_Dp214": g3_pt,
            "gamma_iii_if_Dp214_ci": [g3_hi_beta, g3_lo_beta],
            "Dp_needed_for_gamma25": 2.5 / (2.0 - b),
            "Dp_needed_for_gamma25_ci_lo": 2.5 / (2.0 - lo),
            "Dp_min_for_gamma_gt_2_pt": 2.0 / (2.0 - b),
            "Dp_min_for_gamma_gt_2_ci_lo": 2.0 / (2.0 - lo),
            "in_3D_window_gamma_gt_2": g3_pt > 2.0,
            "beta_low_below_3D_cap": lo < beta_cap_3d,
            "ci_excludes_3D_window": g3_lo_beta <= 2.0,
            "ci_overlaps_3D_window": ci_overlaps_3d,
            "gamma_overlap_with_3D_window": overlap_band,
        }
        ba, la, ha = europe_area[name]
        s_sum = b + ba
        hw_quad = math.hypot(0.5 * (hi - lo), 0.5 * (ha - la))
        compat["dimension_free_beta_sum_check"][name] = {
            "beta_A": ba,
            "beta_A_ci": [la, ha],
            "Dp_from_2_over_betaA": 2.0 / ba,
            "beta_gdp_plus_beta_A": s_sum,
            "quad_95ci": [s_sum - hw_quad, s_sum + hw_quad],
            "worst_case_lower_sum": lo + la,
            "point_in_3D_window_sum_lt_2": s_sum < 2.0,
        }

    return {"gammas": gammas, "Ls": Ls, "lattice": table, "continuum": asymp, "compatibility": compat}


# ---------------------------------------------------------------------------
# Experiment 2: Exact continuous preferential-attachment gravity growth
#               (Hankel transform of exact Bessel CF) + stochastic Yule BRW
# ---------------------------------------------------------------------------


def pa_kernel_P(r: float, gamma: float, a: float = 1.0) -> float:
    """Normalized 2D kernel P(r) = (gamma - 2)/(2 pi) * a^(gamma-2) * (r^2 + a^2)^(-gamma/2)."""
    return ((gamma - 2.0) / (2.0 * math.pi)) * (a ** (gamma - 2.0)) * ((r * r + a * a) ** (-0.5 * gamma))


def pa_char_func(k: float, gamma: float, a: float = 1.0) -> float:
    """Exact 2D Fourier transform of P(r): 2^(1-nu)/Gamma(nu) * (ak)^nu * K_nu(ak), nu=(gamma-2)/2."""
    if k == 0.0:
        return 1.0
    nu = 0.5 * (gamma - 2.0)
    z = a * k
    return float((2.0 ** (1.0 - nu) / special.gamma(nu)) * (z ** nu) * special.kv(nu, z))


def pa_normalized_density_smooth(r: float, t: float, gamma: float, a: float = 1.0,
                                 kmax: float = 40.0, limit: int = 200) -> float:
    """Smooth part of rho(r, t)/M(t) = e^(-t) * [delta(r) + smooth],
    computed via radial Hankel transform of exp(t*(Phat(k)-1)) - exp(-t)."""
    em_t = math.exp(-t)

    def integrand(k: float) -> float:
        ph = pa_char_func(k, gamma, a)
        return (k / (2.0 * math.pi)) * special.j0(k * r) * (math.exp(t * (ph - 1.0)) - em_t)

    # Split into intervals of width ~2*pi/r so each quad call sees ~1 oscillation
    # and converges cleanly to 1e-11 without subdivision warnings.
    if r <= 0.0:
        val, _ = integrate.quad(integrand, 0.0, kmax, epsabs=1e-13, epsrel=1e-10, limit=limit)
        return float(val)
    dk = min(kmax, max(2.0 * math.pi / r, 0.25))
    total = 0.0
    k0 = 0.0
    while k0 < kmax:
        k1 = min(kmax, k0 + dk)
        v, _ = integrate.quad(integrand, k0, k1, epsabs=1e-14, epsrel=1e-10, limit=limit)
        total += v
        if k0 > max(12.0 / a, 2.0 * dk) and abs(v) < 1e-13 * max(1e-30, abs(total)):
            break
        k0 = k1
    return float(total)


def pa_series_density(r: float, t: float, gamma: float, a: float = 1.0, n_terms: int = 40) -> float:
    """Exact cross-check via 2D FFT? Better: direct integral of 2D Gaussian/Laplace?
    Here use asymptotic single-jump series for gamma=3 (exact Poisson convolution!).
    For gamma=3, Phat(k) = exp(-a*k), so P^{*n}(r) is EXACTLY the 2D Cauchy with scale n*a!"""
    if abs(gamma - 3.0) < 1e-12:
        em_t = math.exp(-t)
        s = 0.0
        log_fact = 0.0
        for n in range(1, n_terms + 1):
            log_fact += math.log(n)
            w = math.exp(n * math.log(t) - log_fact - t)
            pn = (n * a) / (2.0 * math.pi * (r * r + (n * a) ** 2) ** 1.5)
            s += w * pn
        return float(s)
    raise ValueError("Closed-form series implemented for gamma=3 exact check")


def run_exp2() -> Dict:
    # 1. Exact check of Hankel transform against closed-form Poisson convolution at gamma = 3
    exact_check_g3 = []
    for t in [4.0, 8.0, 12.0]:
        for r in [20.0, 50.0, 100.0]:
            h_val = pa_normalized_density_smooth(r, t, 3.0, a=1.0, kmax=40.0)
            s_val = pa_series_density(r, t, 3.0, a=1.0, n_terms=60)
            rel_err = abs(h_val - s_val) / s_val
            exact_check_g3.append({"t": t, "r": r, "hankel": h_val, "exact_series": s_val, "rel_err": rel_err})

    # 2. Quadrature cutoff convergence table for gamma = 2.5, t = 12, r = 100
    kmax_conv = []
    ref_val = pa_normalized_density_smooth(100.0, 12.0, 2.5, a=1.0, kmax=80.0, limit=300)
    for kmax in [5.0, 10.0, 20.0, 40.0, 80.0]:
        v = pa_normalized_density_smooth(100.0, 12.0, 2.5, a=1.0, kmax=kmax, limit=300)
        kmax_conv.append({"kmax": kmax, "rho_norm": v, "rel_diff_vs_80": abs(v - ref_val) / ref_val})

    # 2b. Exact 2D isotropic stable density series for x = r / L(t) >= 3,
    #     cross-checked against direct quad Hankel transform at gamma=2.5 and exact Cauchy series at gamma=3.0!
    def c_nu_const(gamma_val: float) -> float:
        nu = 0.5 * (gamma_val - 2.0)
        return float(special.gamma(1.0 - nu) / (nu * special.gamma(nu) * (2.0 ** (2.0 * nu))))

    def stable2d_series(x: float, gamma_val: float, n_terms: int = 35) -> float:
        nu = 0.5 * (gamma_val - 2.0)
        s = 0.0
        for m in range(1, n_terms + 1):
            g_den = special.gamma(-m * nu)
            if not math.isfinite(g_den) or abs(g_den) > 1e300:
                continue
            rg = special.rgamma(-m * nu)
            if rg == 0.0:
                continue
            term = ((-1.0) ** m) / math.gamma(m + 1) * special.gamma(1.0 + m * nu) * rg * ((2.0 / x) ** (2.0 * m * nu))
            s += term
            if m > 5 and abs(term) < 1e-14 * max(1e-300, abs(s)):
                break
        return float(s / (math.pi * x * x))

    def stable2d_density_exact(r_val: float, t_val: float, gamma_val: float, a: float = 1.0) -> float:
        nu = 0.5 * (gamma_val - 2.0)
        L_t = a * (c_nu_const(gamma_val) * t_val) ** (1.0 / (2.0 * nu))
        x = r_val / L_t
        if x >= 4.0:
            return stable2d_series(x, gamma_val) / (L_t * L_t)
        # Direct smooth integral for moderate x
        def integrand_u(u: float) -> float:
            return (u / (2.0 * math.pi)) * special.j0(u * x) * math.exp(-(u ** (2.0 * nu)))
        umax = 25.0 ** (1.0 / (2.0 * nu))
        dk = max(2.0 * math.pi / max(x, 0.5), 0.5)
        tot = 0.0
        u0 = 0.0
        while u0 < umax:
            u1 = min(umax, u0 + dk)
            v, _ = integrate.quad(integrand_u, u0, u1, epsabs=1e-14, epsrel=1e-10, limit=150)
            tot += v
            u0 = u1
        return float(tot / (L_t * L_t))

    # Cross-check stable2d_series vs exact 2D Cauchy at gamma=3.0 (t=12)
    fht_check_g3 = []
    for r_t in [100.0, 200.0, 1000.0, 10000.0]:
        st_v = stable2d_density_exact(r_t, 12.0, 3.0, a=1.0)
        ser_v = pa_series_density(r_t, 12.0, 3.0, a=1.0, n_terms=100)
        fht_check_g3.append({"r": r_t, "stable2d_exact": st_v, "poisson_series": ser_v, "rel_err": abs(st_v - ser_v) / ser_v})

    # Cross-check stable2d_density_exact vs direct Hankel of full Bessel CF at gamma=2.5, t=12, r=100, 400
    fht_check_g25 = []
    for r_t in [100.0, 400.0]:
        q_v = pa_normalized_density_smooth(r_t, 12.0, 2.5, a=1.0, kmax=30.0)
        st_v = stable2d_density_exact(r_t, 12.0, 2.5, a=1.0)
        fht_check_g25.append({"r": r_t, "full_bessel_hankel": q_v, "stable2d_limit": st_v, "rel_diff": abs(q_v - st_v) / q_v})

    # 3. Radial tail convergence rho(r,t) / (t * M(t) * P(r)) -> 1 and slope -> -gamma
    #    Using exact stable2d (for gamma in (2,4)) and exact Poisson series at gamma=3.0
    tail_results = {}
    for g in [2.5, 3.0, 3.5]:
        t = 12.0
        rows = []
        r_list = [50.0, 200.0, 1000.0, 5000.0, 20000.0, 100000.0] if g == 2.5 else [20.0, 100.0, 500.0, 2000.0, 10000.0]
        for r in r_list:
            if abs(g - 3.0) < 1e-12:
                rho_norm = pa_series_density(r, t, g, a=1.0, n_terms=100)
                rho_norm_dr = pa_series_density(r * 1.01, t, g, a=1.0, n_terms=100)
            else:
                rho_norm = stable2d_density_exact(r, t, g, a=1.0)
                rho_norm_dr = stable2d_density_exact(r * 1.01, t, g, a=1.0)
            asymp = t * pa_kernel_P(r, g, a=1.0)
            slope = -(math.log(rho_norm_dr) - math.log(rho_norm)) / math.log(1.01)
            rows.append({
                "r": r,
                "rho_norm": rho_norm,
                "asymp_t_P": asymp,
                "ratio_to_asymp": rho_norm / asymp,
                "local_slope": slope,
            })
        tail_results[f"{g:.2f}"] = rows

    # 4. Exact constant-density urban threshold area A(M) = pi * r_*(M)^2 where rho(r_*, t) = rho_*
    #    Using exact stable2d (for g in {2.3,2.5,2.75,3.5}) and exact Poisson series (g=3.0)!
    area_scaling = {}
    rho_star = 1.0e-5
    for g in [2.3, 2.5, 2.75, 3.0, 3.5]:
        rows = []
        for t in [8.0, 12.0, 16.0, 20.0]:
            dt = 0.25
            def eval_rho_norm(r_val: float, tt: float) -> float:
                if abs(g - 3.0) < 1e-12:
                    return pa_series_density(r_val, tt, g, a=1.0, n_terms=100)
                return stable2d_density_exact(r_val, tt, g, a=1.0)
            def solve_lr(tt: float) -> float:
                ra = (math.exp(tt) * tt * (g - 2.0) / (2.0 * math.pi * rho_star)) ** (1.0 / g)
                lo = math.log(max(2.0, 0.1 * ra))
                hi = math.log(5.0 * ra)
                target = math.log(rho_star) - tt
                while math.log(max(eval_rho_norm(math.exp(lo), tt), 1e-300)) <= target and lo > 0.0:
                    lo -= 1.0
                while math.log(max(eval_rho_norm(math.exp(hi), tt), 1e-300)) >= target and hi < 25.0:
                    hi += 1.0
                return float(optimize.brentq(lambda lr: math.log(max(eval_rho_norm(math.exp(lr), tt), 1e-300)) - target, lo, hi))
            r_as = (math.exp(t) * t * (g - 2.0) / (2.0 * math.pi * rho_star)) ** (1.0 / g)
            lr1 = solve_lr(t - dt)
            lr2 = solve_lr(t + dt)
            lr0 = solve_lr(t)
            beta_A_eff = 2.0 * (lr2 - lr1) / (2.0 * dt)
            gamma_hat = (2.0 / beta_A_eff) * (1.0 + 1.0 / t)
            rows.append({
                "t_lnM": t,
                "M_over_M0": float(math.exp(t)),
                "r_star": float(math.exp(lr0)),
                "r_star_asymp": float(r_as),
                "ratio_rstar_to_asymp": float(math.exp(lr0) / r_as),
                "used_exact_solver": True,
                "beta_A_eff": float(beta_A_eff),
                "beta_A_pred_with_log": float((2.0 / g) * (1.0 + 1.0 / t)),
                "gamma_recovered": float(gamma_hat),
                "rel_err_gamma": float(abs(gamma_hat - g) / g),
            })
        area_scaling[f"{g:.2f}"] = rows

    # 5. Stochastic discrete Yule branching random walk check (gamma = 2.5, a = 1.0)
    #    Use across-trial SE (particles within one tree are strongly correlated!) and
    #    compare against the EXACT random-recursive-tree (RRT) depth-generating density.
    rng = np.random.default_rng(20260709)
    gamma_mc = 2.5
    n_trials = 200
    M_target = 4096
    t_mc = math.log(M_target)
    # Exact RRT depth distribution p_rrt[n] for tree of size M_target
    max_d = 45
    p_sum = np.zeros(max_d, dtype=np.float64)
    p_sum[0] = 1.0
    for k_sz in range(2, M_target + 1):
        p_new = np.zeros(max_d, dtype=np.float64)
        p_new[1:] = p_sum[:-1] / (k_sz - 1.0)
        p_sum += p_new
    p_rrt = p_sum / M_target
    t_eff_H = float(np.sum(np.arange(max_d, dtype=np.float64) * p_rrt))

    def rrt_normalized_density(r_val: float, gamma_val: float, a: float = 1.0, kmax: float = 25.0) -> float:
        nu_v = 0.5 * (gamma_val - 2.0)
        c_g = 2.0 ** (1.0 - nu_v) / special.gamma(nu_v)
        def integrand_rrt(k: float) -> float:
            z = a * k
            ph = 1.0 if z < 1e-12 else float(c_g * (z ** nu_v) * special.kv(nu_v, z))
            return (k / (2.0 * math.pi)) * special.j0(k * r_val) * (float(np.polyval(p_rrt[::-1], ph)) - float(p_rrt[0]))
        dk = max(2.0 * math.pi / r_val, 0.25)
        tot = 0.0
        k0 = 0.0
        while k0 < kmax:
            k1 = min(kmax, k0 + dk)
            v, _ = integrate.quad(integrand_rrt, k0, k1, epsabs=1e-14, epsrel=1e-10, limit=150)
            tot += v
            if k0 > max(12.0, 2.0 * dk) and abs(v) < 1e-13 * max(1e-30, abs(tot)):
                break
            k0 = k1
        return float(tot)

    r_bins = np.geomspace(1.0, 400.0, 25)
    per_trial = np.zeros((n_trials, len(r_bins) - 1), dtype=np.float64)
    for tr in range(n_trials):
        xs = np.zeros(M_target, dtype=np.float64)
        ys = np.zeros(M_target, dtype=np.float64)
        u = rng.random(M_target - 1)
        r_step = np.sqrt((1.0 - u) ** (-2.0 / (gamma_mc - 2.0)) - 1.0)
        ang = rng.uniform(0.0, 2.0 * math.pi, M_target - 1)
        dx = r_step * np.cos(ang)
        dy = r_step * np.sin(ang)
        parents = (rng.random(M_target - 1) * np.arange(1, M_target)).astype(np.int64)
        for k in range(1, M_target):
            p = parents[k - 1]
            xs[k] = xs[p] + dx[k - 1]
            ys[k] = ys[p] + dy[k - 1]
        rr = np.sqrt(xs[1:] ** 2 + ys[1:] ** 2)
        c, _ = np.histogram(rr, bins=r_bins)
        per_trial[tr] = c
    bin_counts = per_trial.sum(axis=0)
    bin_areas = math.pi * (r_bins[1:] ** 2 - r_bins[:-1] ** 2)
    r_mid = np.sqrt(r_bins[1:] * r_bins[:-1])
    rho_mc = per_trial.mean(axis=0) / (M_target * bin_areas)
    se_mc = per_trial.std(axis=0, ddof=1) / (math.sqrt(n_trials) * M_target * bin_areas)
    mc_rows = []
    for rm, val, se_v, cnt in zip(r_mid, rho_mc, se_mc, bin_counts):
        if rm >= 10.0 and rm <= 250.0 and cnt >= 20:
            th_rrt = rrt_normalized_density(float(rm), gamma_mc, a=1.0, kmax=25.0)
            th_eff = pa_normalized_density_smooth(float(rm), t_eff_H, gamma_mc, a=1.0, kmax=30.0)
            asy = t_eff_H * pa_kernel_P(float(rm), gamma_mc, a=1.0)
            mc_rows.append({
                "r_mid": float(rm),
                "total_count": int(cnt),
                "rho_mc_norm": float(val),
                "se_mc_norm": float(se_v),
                "se_rel_across_trials": float(se_v / val),
                "rho_exact_rrt": float(th_rrt),
                "rho_hankel_teff_H": float(th_eff),
                "asymp_teff_P": float(asy),
                "ratio_mc_to_rrt": float(val / th_rrt),
                "ratio_mc_to_teff_H": float(val / th_eff),
                "z_score_vs_rrt": float((val - th_rrt) / se_v),
            })

    # Empirical PA predictions from Bettencourt & Lobo (2015) Table 1
    eu_area = {
        "France": (0.85, 0.75, 0.95, 2.4e6),   # 15 FUAs > 500k, Paris ~11.5M
        "Paris_only_ref": (0.85, 0.75, 0.95, 1.15e7),
        "UK": (0.90, 0.85, 0.95, 2.4e6),
        "Italy": (0.86, 0.68, 1.04, 1.5e6),
        "Germany": (0.95, 0.84, 1.06, 1.5e6),
        "Europe_pooled": (0.93, 0.88, 0.98, 1.5e6),
    }
    emp_pa = {}
    for name, (bA, lo, hi, M_ref) in eu_area.items():
        log_M1 = math.log(M_ref)          # M0 = 1
        log_M100 = math.log(M_ref / 100)  # M0 = 100
        emp_pa[name] = {
            "beta_A": bA,
            "beta_A_ci": [lo, hi],
            "M_ref": M_ref,
            "gamma_asymp": 2.0 / bA,
            "gamma_asymp_ci": [2.0 / hi, 2.0 / lo],
            "gamma_logcorr_M0_1": (2.0 / bA) * (1.0 + 1.0 / log_M1),
            "gamma_logcorr_M0_100": (2.0 / bA) * (1.0 + 1.0 / log_M100),
            "gamma_logcorr_M0_1_ci": [(2.0 / hi) * (1.0 + 1.0 / log_M1), (2.0 / lo) * (1.0 + 1.0 / log_M1)],
        }

    return {
        "exact_check_gamma3": exact_check_g3,
        "fht_check_gamma3": fht_check_g3,
        "fht_check_gamma25": fht_check_g25,
        "kmax_convergence_gamma25": kmax_conv,
        "radial_tail": tail_results,
        "area_scaling": area_scaling,
        "yule_brw_mc_gamma25": {"n_trials": n_trials, "M_target": M_target, "t_lnM": t_mc, "t_eff_H": t_eff_H, "rows": mc_rows},
        "empirical_pa_predictions": emp_pa,
    }


# ---------------------------------------------------------------------------
# Experiment 3: Binary Rybski et al. (2013) Eq. (1) urban expansion simulation
#               via fast 2D FFT convolution + Paris-style MLE recovery test.
# ---------------------------------------------------------------------------


def build_kernel_fft(N: int, gamma: float) -> Tuple[np.ndarray, float]:
    """Build linear-convolution (padded 2N-1) FFT of d^(-gamma) with d(0,0)=0."""
    P = 2 * N
    yy = np.fft.fftfreq(P) * P
    xx = np.fft.fftfreq(P) * P
    # Shift to signed offsets in [-(N-1), N]
    XX, YY = np.meshgrid(xx, yy)
    R2 = XX * XX + YY * YY
    K = np.zeros((P, P), dtype=np.float64)
    m = (np.abs(XX) < N) & (np.abs(YY) < N) & (R2 > 0)
    K[m] = R2[m] ** (-0.5 * gamma)
    Z_center = float(K.sum())
    return np.fft.rfft2(K), Z_center


def conv_field(w: np.ndarray, K_fft: np.ndarray) -> np.ndarray:
    N = w.shape[0]
    P = K_fft.shape[0]
    wp = np.zeros((P, P), dtype=np.float64)
    wp[:N, :N] = w
    out = np.fft.irfft2(np.fft.rfft2(wp) * K_fft, s=(P, P))
    return out[:N, :N]


def simulate_rybski_binary(N: int, gamma: float, max_iter: int = 40, target_p: float = 0.08,
                           seed: int = 123) -> Dict:
    rng = np.random.default_rng(seed)
    K_fft, Z_center = build_kernel_fft(N, gamma)
    ones = np.ones((N, N), dtype=np.float64)
    denom = conv_field(ones, K_fft)
    w = np.zeros((N, N), dtype=np.float64)
    c = N // 2
    w[c, c] = 1.0

    yy, xx = np.ogrid[:N, :N]
    rr = np.sqrt((xx - c) ** 2 + (yy - c) ** 2)
    r_max_dom = 0.5 * (N - 1)

    history = []
    for it in range(1, max_iter + 1):
        num = conv_field(w, K_fft)
        raw_q = np.where(w < 0.5, num / denom, 0.0)
        qmax = float(raw_q.max())
        if qmax <= 0.0:
            break
        q = raw_q / qmax
        # Sample new occupations on vacant cells
        new_occ = (w < 0.5) & (rng.random((N, N)) < q)
        w[new_occ] = 1.0
        occ = w > 0.5
        p_occ = float(occ.mean())
        r_occ = rr[occ]
        # Core radius: radius within which occupation >= 0.5 (binned by integer r)
        r_int = np.floor(rr).astype(np.int64)
        max_b = int(r_max_dom)
        cnt_tot = np.bincount(r_int.ravel(), minlength=max_b + 1)[:max_b + 1]
        cnt_occ = np.bincount(r_int[occ], minlength=max_b + 1)[:max_b + 1]
        u_prof = np.where(cnt_tot > 0, cnt_occ / np.maximum(cnt_tot, 1), 0.0)
        dense_idx = np.where(u_prof >= 0.5)[0]
        r_core = float(dense_idx[-1]) if len(dense_idx) else 0.0
        r_q90 = float(np.quantile(r_occ, 0.90))
        r_mean = float(r_occ.mean())
        history.append({
            "iter": it,
            "mass": int(occ.sum()),
            "p_occ": p_occ,
            "r_core": r_core,
            "r_q90": r_q90,
            "r_mean": r_mean,
            "r_q90_over_L": r_q90 / r_max_dom,
            "outer_mass_frac": float((r_occ >= 0.5 * r_max_dom).mean()),
        })
        if p_occ >= target_p:
            break

    # Final radial profile u(r) in log bins
    occ = w > 0.5
    bins = np.geomspace(1.0, r_max_dom, 20)
    u_bins = []
    for b0, b1 in zip(bins[:-1], bins[1:]):
        m = (rr >= b0) & (rr < b1)
        tot = int(m.sum())
        oc = int((m & occ).sum())
        if tot >= 10 and oc >= 3:
            u_bins.append({
                "r_mid": float(math.sqrt(b0 * b1)),
                "tot": tot,
                "occ": oc,
                "u": float(oc / tot),
            })

    # Fit outer tail slope of u(r) where 0.002 <= u <= 0.25 and r >= 2*r_core (if any)
    tail_pts = [b for b in u_bins if 0.002 <= b["u"] <= 0.25 and b["r_mid"] >= max(3.0, 1.5 * history[-1]["r_core"])]
    tail_slope = None
    if len(tail_pts) >= 3:
        lx = np.log([b["r_mid"] for b in tail_pts])
        ly = np.log([b["u"] for b in tail_pts])
        tail_slope = float(-np.polyfit(lx, ly, 1)[0])

    # Snapshot of one-step MLE on vacant -> occupied transition from step it_snap (optional)
    return {
        "N": N,
        "gamma": gamma,
        "Z_center": Z_center,
        "final_iter": history[-1]["iter"],
        "final_mass": history[-1]["mass"],
        "final_p_occ": history[-1]["p_occ"],
        "final_r_core": history[-1]["r_core"],
        "final_r_q90_over_L": history[-1]["r_q90_over_L"],
        "final_outer_mass_frac": history[-1]["outer_mass_frac"],
        "tail_slope_neg_dlnu_dlnr": tail_slope,
        "u_bins": u_bins,
        "history": history,
    }


def mle_rybski_gamma(w_before: np.ndarray, w_after: np.ndarray, gamma_grid: List[float]) -> Dict:
    """Exact Rybski et al. (2013) Eq. (5) Bernoulli log-likelihood scan."""
    N = w_before.shape[0]
    ones = np.ones((N, N), dtype=np.float64)
    A = (w_before < 0.5) & (w_after > 0.5)
    B = (w_before < 0.5) & (w_after < 0.5)
    scores = []
    for g in gamma_grid:
        K_fft, _ = build_kernel_fft(N, g)
        denom = conv_field(ones, K_fft)
        num = conv_field(w_before, K_fft)
        raw_q = np.where(w_before < 0.5, num / denom, 0.0)
        q = raw_q / float(raw_q.max())
        q = np.clip(q, 1e-15, 1.0 - 1e-15)
        Q = float(np.log(q[A]).sum() + np.log(1.0 - q[B]).sum())
        scores.append({"gamma": float(g), "Q": Q})
    best = max(scores, key=lambda d: d["Q"])
    return {"gamma_mle": best["gamma"], "Q_max": best["Q"], "n_new": int(A.sum()), "n_stay": int(B.sum()), "curve": scores}


def run_exp3() -> Dict:
    # 1. Regime comparison across gamma = 1.5, 2.0, 2.5, 3.0, 3.5, 4.5 at N = 129
    #    (plus average over 3 seeds at N = 129)
    regime_129 = {}
    for g in [1.5, 2.0, 2.5, 3.0, 3.5, 4.5]:
        runs = [simulate_rybski_binary(129, g, max_iter=60, target_p=0.06, seed=100 + s) for s in range(3)]
        tails = [r["tail_slope_neg_dlnu_dlnr"] for r in runs if r["tail_slope_neg_dlnu_dlnr"] is not None]
        regime_129[f"{g:.2f}"] = {
            "mean_final_iter": float(np.mean([r["final_iter"] for r in runs])),
            "mean_r_q90_over_L": float(np.mean([r["final_r_q90_over_L"] for r in runs])),
            "mean_outer_mass_frac": float(np.mean([r["final_outer_mass_frac"] for r in runs])),
            "mean_r_core": float(np.mean([r["final_r_core"] for r in runs])),
            "mean_Z_center": float(runs[0]["Z_center"]),
            "mean_tail_slope": float(np.mean(tails)) if tails else None,
            "n_tail_fits": len(tails),
            "sample_u_bins": runs[0]["u_bins"],
            "sample_history": runs[0]["history"][::max(1, len(runs[0]["history"]) // 8)] + [runs[0]["history"][-1]],
        }

    # 2. Finite-size convergence table at gamma = 1.5 (delocalized) vs 2.5 (Paris) vs 3.5 (local)
    #    N = 65, 129, 257, and ONE SIZE BEYOND: N = 513 (single realization, fast FFT!)
    size_conv = {}
    for g in [1.5, 2.5, 3.5]:
        rows = []
        for N in [65, 129, 257, 513]:
            res = simulate_rybski_binary(N, g, max_iter=80, target_p=0.05, seed=2026)
            # Fit beta_A_eff = d(log pi r_q90^2) / d(log mass) over p in [0.005, 0.05]
            h = [x for x in res["history"] if x["mass"] >= 15]
            if len(h) >= 3:
                lm = np.log([x["mass"] for x in h])
                la = np.log([math.pi * max(x["r_q90"], 1.0) ** 2 for x in h])
                beta_a_q90 = float(np.polyfit(lm, la, 1)[0])
                lc = np.log([math.pi * max(x["r_core"], 1.0) ** 2 for x in h if x["r_core"] >= 2.0])
                lmc = np.log([x["mass"] for x in h if x["r_core"] >= 2.0])
                beta_a_core = float(np.polyfit(lmc, lc, 1)[0]) if len(lc) >= 3 else None
            else:
                beta_a_q90 = None
                beta_a_core = None
            rows.append({
                "N": N,
                "Z_center": res["Z_center"],
                "final_iter": res["final_iter"],
                "final_mass": res["final_mass"],
                "final_p_occ": res["final_p_occ"],
                "r_core": res["final_r_core"],
                "r_q90_over_L": res["final_r_q90_over_L"],
                "outer_mass_frac": res["final_outer_mass_frac"],
                "tail_slope": res["tail_slope_neg_dlnu_dlnr"],
                "beta_A_disc_q90": beta_a_q90,
                "beta_A_disc_core": beta_a_core,
            })
        size_conv[f"{g:.2f}"] = rows

    # 3. Exact Rybski Eq. (5) MLE recovery test on synthetic gamma_true = 2.5 (N = 129)
    rng = np.random.default_rng(77)
    N_mle = 129
    g_true = 2.5
    K_fft, _ = build_kernel_fft(N_mle, g_true)
    ones = np.ones((N_mle, N_mle), dtype=np.float64)
    denom = conv_field(ones, K_fft)
    w = np.zeros((N_mle, N_mle), dtype=np.float64)
    w[N_mle // 2, N_mle // 2] = 1.0
    for _ in range(8):
        rq = np.where(w < 0.5, conv_field(w, K_fft) / denom, 0.0)
        q = rq / float(rq.max())
        w_before = w.copy()
        w[(w < 0.5) & (rng.random((N_mle, N_mle)) < q)] = 1.0
    gamma_grid = [1.8, 2.0, 2.2, 2.4, 2.5, 2.6, 2.8, 3.0, 3.2]
    mle_res = mle_rybski_gamma(w_before, w, gamma_grid)
    mle_res["gamma_true"] = g_true
    mle_res["N"] = N_mle

    return {"regime_N129": regime_129, "size_convergence": size_conv, "mle_recovery": mle_res}


# ---------------------------------------------------------------------------
# Experiment 4: Setting (iii) interaction scaling — Soneira-Peebles fractals,
#               Schlapfer 2021 co-visitation, generalized fractal-street
#               Schlapfer law, and MaxEnt fixed geometric-mean distance.
# ---------------------------------------------------------------------------


def soneira_peebles(eta: int, lam: float, L_depth: int, R0: float, rng: np.random.Generator) -> np.ndarray:
    """Generate eta^L_depth points in 2D with fractal dimension D = ln(eta)/ln(lam)."""
    pts = np.zeros((1, 2), dtype=np.float64)
    rad = R0
    for _ in range(L_depth):
        n = pts.shape[0]
        # Sample eta children uniformly in disk of radius rad around each parent
        rho = rad * np.sqrt(rng.random((n, eta)))
        ang = rng.uniform(0.0, 2.0 * math.pi, (n, eta))
        children = pts[:, None, :] + np.stack([rho * np.cos(ang), rho * np.sin(ang)], axis=-1)
        pts = children.reshape(-1, 2)
        rad /= lam
    return pts


def schlapfer_covis_integral(r: float, r_eps: float = 1.0, R_max: float = 500.0) -> float:
    r"""Exact 2D integral I(r) = int_{B(0, R_max) \ (B(0, r_eps) U B(r e1, r_eps))} |z|^-2 |z - r e1|^-2 d^2z.
    Uses bipolar-free polar coordinates around 0 with angular analytic integration?!
    Wait: int_0^{2pi} dtheta / (s^2 + r^2 - 2 s r cos(theta)) = 2 pi / |s^2 - r^2| (Poisson integral!).
    EXACT 1D reduction excluding disks of radius r_eps around 0 and r e1!"""
    # Exact analytic integral over theta for |z|=s outside the excluded ball around (r,0):
    def theta_int(s: float) -> float:
        if abs(s - r) <= r_eps:
            # Exclude arc where s^2 + r^2 - 2sr cos(theta) < r_eps^2
            arg = (s * s + r * r - r_eps * r_eps) / (2.0 * s * r)
            arg = max(-1.0, min(1.0, arg))
            th0 = math.acos(arg)
            # Antiderivative of 1/(a - b cos t) = (2/sqrt(a^2-b^2)) atan(sqrt((a+b)/(a-b)) tan(t/2))
            a_p = s * s + r * r
            b_p = 2.0 * s * r
            d = abs(s * s - r * r)
            if d < 1e-12:
                # At s=r: 1/(2r^2(1-cos t)) = 1/(4r^2 sin^2(t/2)); int_{th0}^{pi} = cot(th0/2)/(2r^2)
                return 2.0 * (1.0 / math.tan(0.5 * th0)) / (2.0 * r * r)
            fac = math.sqrt((a_p + b_p) / (a_p - b_p))
            # Integrate from th0 to pi (and multiply by 2 for [pi, 2pi-th0])
            ang_val = 0.5 * math.pi - math.atan(fac * math.tan(0.5 * th0))
            return 4.0 * ang_val / d
        else:
            return 2.0 * math.pi / abs(s * s - r * r)

    # Integrate s from r_eps to R_max with breakpoints around r +/- r_eps
    pts = [p for p in [r - r_eps, r, r + r_eps] if r_eps < p < R_max]
    val, _ = integrate.quad(lambda s: theta_int(s) / s, r_eps, R_max, points=pts,
                            epsabs=1e-12, epsrel=1e-9, limit=200)
    return float(val)


def run_exp4() -> Dict:
    # 1. Verify exact Schlapfer co-visitation 2D convolution I(r) ~ (4 pi / r^2) * ln(r / r_eps)
    #    Check the exact factor 4 pi! Near z=0: 2pi * int_{r_eps}^{r} ds/(s r^2) = (2pi/r^2) ln(r/r_eps);
    #    Near z=r e1: same (2pi/r^2) ln(r/r_eps). Sum = (4 pi / r^2) * ln(r / r_eps)!
    covis_rows = []
    R_max_cv = 1000.0
    for r in [10.0, 20.0, 40.0, 80.0, 160.0, 320.0]:
        exact_I = schlapfer_covis_integral(r, r_eps=1.0, R_max=R_max_cv)
        asymp_I = (4.0 * math.pi / (r * r)) * math.log(r / 1.0)
        covis_rows.append({
            "r": r,
            "I_exact": exact_I,
            "asymp_4pi_lnr_over_r2": asymp_I,
            "ratio": exact_I / asymp_I,
        })

    # 2. Verify Y_covis(N) ~ N * [ln(N/N0)]^2 via exact radial integral on uniform 2D disk
    #    and generalized 3D vertical street-network Schlapfer scaling Y ~ N^(2 - D_infra/D_p)!
    gen_schlapfer_rows = []
    D_infra = 1.84
    D_p = 2.14  # Molinero & Thurner (2021) largest UK cities: d_i/d_p = 0.86, d_p = 2.14
    beta_pred_gen = 2.0 - D_infra / D_p
    beta_pred_d2 = 2.0 - 2.0 / D_p
    Ns_gen = [1e4, 3e4, 1e5, 3e5, 1e6, 3e6, 1e7, 3e7]  # 3e7 is beyond typical largest city ~1e7
    # Exact sum over M = R^(D_infra) street cells with C_infra = N / M = N^(1 - D_infra/D_p)
    # Using fixed daily trip budget (normalized by ln(R/r_eps)) vs unnormalized Schlapfer (extra ln R)
    r_eps = 1.0
    # Compute Y_unnorm(N) = M * [C_infra * ln(R/r_eps)]^2 and Y_norm(N) = M * C_infra^2
    # Plus exact discrete-integral check of the pair-sum with K(r) = r^(-gamma) on fractal N(r) = r^(D_p)
    prev_N = None
    prev_Y_pair = None
    prev_Y_schl2d = None
    prev_Y_schl_gen = None
    for N in Ns_gen:
        R = N ** (1.0 / D_p)
        R_2d = N ** 0.5
        # Exact Ribeiro continuum integral for K(r) = r^(-D_infra) on D_p fractal
        Y_pair = N * D_p * (R ** (D_p - D_infra) - r_eps ** (D_p - D_infra)) / (D_p - D_infra)
        # Schlapfer 2D co-visitation (D_infra=2, D_p=2, unnormalized: fixed k_x => N * (ln(R_2d))^2)
        Y_schl2d = N * (math.log(R_2d / r_eps)) ** 2
        # Generalized Schlapfer with fixed k_x/C_infra (unnormalized: extra (ln R)^2 factor)
        M = R ** D_infra
        C_infra = N / M
        Y_schl_gen_unnorm = M * (C_infra * math.log(R / r_eps)) ** 2
        row = {
            "N": N,
            "R_3D": R,
            "Y_pair_Dinfra": Y_pair,
            "Y_schl2d_covis": Y_schl2d,
            "Y_schl_gen_unnorm": Y_schl_gen_unnorm,
            "local_slope_schl2d_analytic": 1.0 + 2.0 / math.log(N),
        }
        if prev_N is not None:
            dlN = math.log(N / prev_N)
            row["slope_pair_Dinfra"] = math.log(Y_pair / prev_Y_pair) / dlN
            row["slope_schl2d"] = math.log(Y_schl2d / prev_Y_schl2d) / dlN
            row["slope_schl_gen_unnorm"] = math.log(Y_schl_gen_unnorm / prev_Y_schl_gen) / dlN
        gen_schlapfer_rows.append(row)
        prev_N, prev_Y_pair, prev_Y_schl2d, prev_Y_schl_gen = N, Y_pair, Y_schl2d, Y_schl_gen_unnorm

    # 3. Direct Soneira-Peebles fractal simulation (D_p = 1.5, eta=2, lam=2^(1/1.5))
    #    Check (a) person-rank rule -> gamma = D_p -> Y ~ N ln N (slope -> 1),
    #          (b) radiation rule -> gamma = 2*D_p -> Y ~ N (slope -> 1),
    #          (c) fixed-gamma = 1.2 < D_p -> Y ~ N^(2 - 1.2/1.5) = N^1.20!
    rng = np.random.default_rng(4242)
    D_sp = 1.5
    lam_sp = 2.0 ** (1.0 / D_sp)
    sp_rows = []
    # Keep R0 growing as N^(1/D_sp) so local nearest-neighbor spacing stays O(1)!
    n_rep = 24
    sample_M = 256  # sample source vertices for exact unbiased mean field estimate at large N
    for L_depth in [7, 8, 9, 10, 11, 12]:  # N = 128 .. 4096 (4096 is one size beyond 2048)
        N = 2 ** L_depth
        R0 = (N / 1.0) ** (1.0 / D_sp)
        k_rank_acc = 0.0
        k_rad_acc = 0.0
        k_long_acc = 0.0
        for rep in range(n_rep):
            pts = soneira_peebles(2, lam_sp, L_depth, R0, rng)
            idx_src = rng.choice(N, size=min(sample_M, N), replace=False)
            for i in idx_src:
                d = np.sqrt(((pts - pts[i]) ** 2).sum(axis=1))
                d = d[d > 0.0]
                ranks = np.arange(1, len(d) + 1, dtype=np.float64)
                k_rank_acc += float((1.0 / ranks).sum())
                k_rad_acc += float((1.0 / ((1.0 + ranks) * (2.0 + ranks))).sum())
                # Long-range gamma = 1.2 < D_p = 1.5 with UV cutoff r >= 1.0 (avoid SP near-coincident blowup)
                d_cut = np.maximum(d, 1.0)
                k_long_acc += float((d_cut ** (-1.2)).sum())
        denom_s = n_rep * min(sample_M, N)
        k_rank = k_rank_acc / denom_s
        k_rad = k_rad_acc / denom_s
        k_long = k_long_acc / denom_s
        sp_rows.append({
            "L_depth": L_depth,
            "N": N,
            "Y_rank": N * k_rank,
            "k_rank": k_rank,
            "k_rad": k_rad,
            "k_long_gamma12": k_long,
            "Y_long_gamma12": N * k_long,
        })
    # Compute local log-log slopes for consecutive N
    for idx in range(1, len(sp_rows)):
        dlN = math.log(sp_rows[idx]["N"] / sp_rows[idx - 1]["N"])
        sp_rows[idx]["slope_Y_rank"] = math.log(sp_rows[idx]["Y_rank"] / sp_rows[idx - 1]["Y_rank"]) / dlN
        sp_rows[idx]["slope_Y_rad"] = math.log((sp_rows[idx]["N"] * sp_rows[idx]["k_rad"]) / (sp_rows[idx - 1]["N"] * sp_rows[idx - 1]["k_rad"])) / dlN
        sp_rows[idx]["slope_Y_long_gamma12"] = math.log(sp_rows[idx]["Y_long_gamma12"] / sp_rows[idx - 1]["Y_long_gamma12"]) / dlN

    # 4. Exact MaxEnt fixed geometric-mean distance choice rule (Choice Rule 4)
    def bernoulli_langevin(x: float) -> float:
        if abs(x) < 1e-6:
            return 0.5 + x / 12.0 - (x ** 3) / 720.0
        if x > 50.0:
            return 1.0 - 1.0 / x
        if x < -50.0:
            return -1.0 / x
        return 1.0 / (1.0 - math.exp(-x)) - 1.0 / x

    maxent_rows = []
    D_me = 2.0
    # Realistic city regime: r1 = 10 m, R = 30 km (R/r1 = 3000, sqrt(r1*R) = 548 m),
    # testing r_g = 1, 2, 3, 5 km (> sqrt(r1*R)!) plus asymptotic convergence over R/r1!
    for r_g_km in [1.0, 2.0, 3.0, 5.0]:
        R_km = 30.0
        r1_km = 0.01
        r_g_over_R = r_g_km / R_km
        L_log = math.log(R_km / r1_km)
        chi = math.log(r_g_km / r1_km) / L_log
        x_sol = optimize.brentq(lambda x: bernoulli_langevin(x) - chi, -30.0, 60.0)
        g_exact = D_me - x_sol / L_log
        g_asymp = D_me - 1.0 / abs(math.log(r_g_over_R))
        q_exp = D_me - g_exact
        eps_r = r1_km / R_km
        phi_exact = (q_exp / (q_exp + 1.0)) * (1.0 - eps_r ** (q_exp + 1.0)) / (1.0 - eps_r ** q_exp)
        # Convergence as R/r1 grows at fixed r_g / R
        conv_R = []
        for R_over_r1 in [1e3, 1e4, 1e5, 1e6]:
            Lc = math.log(R_over_r1)
            chic = math.log(r_g_over_R * R_over_r1) / Lc
            xc = optimize.brentq(lambda x: bernoulli_langevin(x) - chic, -60.0, 60.0)
            conv_R.append({"R_over_r1": R_over_r1, "gamma_exact": float(D_me - xc / Lc)})
        maxent_rows.append({
            "r_g_km": r_g_km,
            "r_g_over_R": float(r_g_over_R),
            "chi_ln_rg_over_ln_R": float(chi),
            "gamma_exact_R30km_r1_10m": float(g_exact),
            "gamma_asymp": float(g_asymp),
            "beta_super_exact": float(2.0 - g_exact / D_me),
            "beta_super_asymp": float(2.0 - g_asymp / D_me),
            "phi_mean_r_over_R": float(phi_exact),
            "gamma_from_phi_asymp": float(D_me - phi_exact / (1.0 - phi_exact)),
            "conv_fixed_ratio": conv_R,
        })
    # Separate constant-r_g collapse test (r_g = 3 km, r1 = 10 m, R growing 20 -> 1000 km)
    const_rg_test = []
    for R_km in [20.0, 50.0, 200.0, 1000.0, 10000.0]:
        Lc = math.log(R_km / 0.01)
        chic = math.log(3.0 / 0.01) / Lc
        xc = optimize.brentq(lambda x: bernoulli_langevin(x) - chic, -80.0, 60.0)
        const_rg_test.append({"R_km": R_km, "chi": float(chic), "gamma": float(D_me - xc / Lc)})

    # 5. MaxEnt with INDEPENDENT empirical commuting distances (Dong et al. 2022, arXiv:2204.12865:
    #    50M smartphone users across 234 Chinese cities, <Cd> = 7.84 +- 0.066 km, Shanghai 8.82 km;
    #    built-up areas from Extended Data Table 2 -> R = sqrt(A/pi)) and exact R_crit where gamma = D_p.
    def maxent_from_mean_r(mean_r_km: float, R_km: float, r1_km: float = 0.05, D_p_val: float = 2.0) -> Tuple[float, float, float]:
        eps = r1_km / R_km
        phi_tgt = mean_r_km / R_km
        def phi_of_q(q: float) -> float:
            if abs(q) < 1e-8:
                return (1.0 - eps) / (-math.log(eps))
            if abs(q + 1.0) < 1e-8:
                return (-math.log(eps)) / (1.0 / eps - 1.0)
            return (q / (q + 1.0)) * (1.0 - eps ** (q + 1.0)) / (1.0 - eps ** q)
        q_sol = optimize.brentq(lambda q: phi_of_q(q) - phi_tgt, -10.0, 25.0)
        g_sol = D_p_val - q_sol
        L_val = math.log(R_km / r1_km)
        chi_val = bernoulli_langevin(q_sol * L_val)
        r_g_val = r1_km * math.exp(chi_val * L_val)
        return float(g_sol), float(r_g_val), float(phi_tgt)

    cities_dong = [
        ("Changsha", 269.0, 7.84),
        ("Chengdu", 690.0, 7.84),
        ("Guangzhou", 1144.0, 7.84),
        ("Shanghai", 2174.0, 8.82),
        ("Beijing", 2598.0, 7.84),
        ("Megacity_R100km", math.pi * 100.0 ** 2, 7.84),
        ("Megacity_R300km", math.pi * 300.0 ** 2, 7.84),
    ]
    maxent_indep = {}
    for Dp_val in [1.67, 2.00, 2.14]:
        rows_d = []
        for cname, area_km2, cd_km in cities_dong:
            R_km = math.sqrt(area_km2 / math.pi)
            gam_s, rg_s, phi_s = maxent_from_mean_r(cd_km, R_km, r1_km=0.05, D_p_val=Dp_val)
            beta_s = (2.0 - gam_s / Dp_val) if gam_s < Dp_val else 1.0
            rows_d.append({
                "city": cname,
                "built_up_area_km2": area_km2,
                "R_eq_km": float(R_km),
                "mean_commute_km": cd_km,
                "phi_mean_over_R": phi_s,
                "r_g_implied_km": rg_s,
                "gamma_exact": gam_s,
                "gamma_asymp": float(Dp_val - phi_s / (1.0 - phi_s)),
                "beta_super_unnorm": float(beta_s),
            })
        maxent_indep[f"Dp_{Dp_val:.2f}"] = rows_d

    maxent_R_crit = []
    for r1_km in [0.01, 0.05, 0.10]:
        R_cr = float(optimize.brentq(lambda R: (R - r1_km) / math.log(R / r1_km) - 7.84, 10.0, 500.0))
        maxent_R_crit.append({"r1_m": r1_km * 1000.0, "mean_commute_km": 7.84, "R_crit_km": R_cr, "A_crit_km2": float(math.pi * R_cr * R_cr)})

    # Sensitivity of Shanghai & Beijing MaxEnt gamma (D_p = 2.0) to UV cutoff r_1 in {10, 50, 200} m
    maxent_r1_sens = {}
    for cname, area_km2, cd_km in [("Shanghai", 2174.0, 8.82), ("Beijing", 2598.0, 7.84)]:
        R_km = math.sqrt(area_km2 / math.pi)
        maxent_r1_sens[cname] = [
            {"r1_m": r1_m, "gamma_exact": maxent_from_mean_r(cd_km, R_km, r1_km=r1_m / 1000.0, D_p_val=2.0)[0]}
            for r1_m in [10.0, 50.0, 200.0]
        ]

    # Exact MaxEnt scaling required for a constant superlinear exponent gamma = 1.76 (D_p = 2.0,
    # matching Schlapfer et al. 2014 Portugal beta = 1.12) across city radii R = 5..100 km (r_1 = 50 m)
    q_const = 2.0 - 1.76
    r1_const = 0.05
    maxent_const_gamma_req = []
    for R_km in [5.0, 10.0, 20.0, 30.0, 50.0, 100.0]:
        eps_c = r1_const / R_km
        phi_c = (q_const / (q_const + 1.0)) * (1.0 - eps_c ** (q_const + 1.0)) / (1.0 - eps_c ** q_const)
        L_c = math.log(R_km / r1_const)
        chi_c = bernoulli_langevin(q_const * L_c)
        rg_c = r1_const * math.exp(chi_c * L_c)
        maxent_const_gamma_req.append({
            "R_km": R_km,
            "required_mean_r_km": float(phi_c * R_km),
            "phi_mean_over_R": float(phi_c),
            "required_r_g_km": float(rg_c),
            "r_g_over_R": float(rg_c / R_km),
        })

    # Empirical contact-distance and contact-scaling benchmarks (primary opened PDFs)
    contact_benchmarks = {
        "Lambiotte_2008_Belgium_mobile": {"observable": "pair-normalized P_d = L_d/N_d (5-100 km)", "gamma_emp": 2.0, "N_users": 2.5e6},
        "Krings_2009_Belgium_intercity": {"observable": "inter-city call intensity L_AB / (P_A P_B) (>10 km)", "gamma_emp": 2.0, "n_cities": 571},
        "Onnela_2011_Europe_mobile": {"observable": "MLE tie probability P(d) (<800 km)", "gamma_voice": 1.58, "dmin_voice_km": 7.1, "gamma_text": 1.49, "dmin_text_km": 4.1, "N_users": 3.4e6},
        "Goldenberg_Levy_2009_FB_email": {
            "observable": "raw link-length PDF f(r) ~ r^(-alpha_f)",
            "alpha_f_fb_ols": 1.03,
            "alpha_f_fb_mle": 1.12,
            "alpha_f_email_mle": 1.20,
            "gamma_pairwise_D2_2": [2.03, 2.12, 2.20],
            "gamma_pairwise_D2_167": [1.03 + 0.67, 1.12 + 0.67, 1.20 + 0.67],
        },
        "Schlapfer_2014_Portugal_UK_contacts": {
            "observable": "cumulative reciprocated contacts K_r ~ N^beta",
            "beta_portugal_stat": 1.12,
            "beta_portugal_ci": [1.11, 1.14],
            "beta_portugal_all_defs": [1.05, 1.15],
            "beta_uk_landline": [1.08, 1.14],
            "gamma_implied_Dp2_pt": (2.0 - 1.12) * 2.0,
            "gamma_implied_Dp214_pt": (2.0 - 1.12) * 2.14,
        },
        "Louf_Barthelemy_2014_US_commuting": {"observable": "daily driven distance per capita L_tot/P (441 US UAs)", "mean_miles": 23.0, "sd_miles": 7.0, "mean_km": 37.0, "scale_invariant": True},
        "Dong_2022_China_commuting": {"observable": "mean geodesic home-work commuting distance <C_d> (234 cities, 50M users)", "mean_km": 7.84, "se_km": 0.0663, "shanghai_km": 8.82, "daqing_km": 8.64, "scale_invariant": True},
    }

    # Finite-span comparison against Schlapfer et al. (2014) Portugal contact-degree scaling
    # over exact empirical city-size range N in [4e3, 5e5] (Lixa -> Lisbon, beta = 1.12 [1.11, 1.14])
    Ns_pt = np.geomspace(4e3, 5e5, 30)
    portugal_span = []
    for N0_pt in [1.0, 4.0, 10.0, 50.0]:
        Y_rk = Ns_pt * np.log(Ns_pt / N0_pt)
        Y_cv = Ns_pt * (np.log(Ns_pt / N0_pt) ** 2)
        rat_rk = math.log(5e5 / N0_pt) / math.log(4e3 / N0_pt)
        portugal_span.append({
            "N0": N0_pt,
            "rank_ols_slope": float(np.polyfit(np.log(Ns_pt), np.log(Y_rk), 1)[0]),
            "rank_k_ratio": float(rat_rk),
            "covis2d_ols_slope": float(np.polyfit(np.log(Ns_pt), np.log(Y_cv), 1)[0]),
            "covis2d_k_ratio": float(rat_rk ** 2),
        })
    portugal_span_summary = {
        "N_range": [4e3, 5e5],
        "empirical_beta_portugal": 1.12,
        "empirical_beta_ci": [1.11, 1.14],
        "empirical_k_ratio_pt": float((5e5 / 4e3) ** 0.12),
        "thm3b_scale_free_slope": 2.0 - 0.86,
        "thm3b_k_ratio": float((5e5 / 4e3) ** 0.14),
        "by_N0": portugal_span,
    }

    # Theorem 3b flux-conservation, measure-normalization, and kernel-independence checks
    # (Explicitly crediting Ribeiro & Rybski 2023 Sec. 2.4.6 Eq. 72 / Sec. 2.5 Eq. 92 for gamma = D_infra
    #  and Molinero & Thurner arXiv:1908.07470 Eq. 5 for beta_super = 2 - d_i/d_p.)
    flux_checks = []
    rs_flux = np.geomspace(1.0, 1000.0, 40)
    fs_flux = np.geomspace(0.05, 5.0, 30)
    for d_inf in [1.67, 1.84, 2.00]:
        # 1. Flux Phi_f(r) = r^(D_infra-1) * (r*f)^(-eta) * (r*f) is r-independent iff eta = D_infra
        f0 = 0.25
        phi_matched = (rs_flux ** (d_inf - 1.0)) * ((rs_flux * f0) ** (-d_inf)) * (rs_flux * f0)
        phi_eucl_eta2 = (rs_flux ** (d_inf - 1.0)) * ((rs_flux * f0) ** (-2.0)) * (rs_flux * f0)
        # 2. Logarithmic cumulative visitors Q_f(R) = int_1^R r^(D_infra-1) * (r*f0)^(-D_infra) dr
        R_test = 500.0
        q_num, _ = integrate.quad(lambda r: (r ** (d_inf - 1.0)) * ((r * f0) ** (-d_inf)), 1.0, R_test, epsabs=1e-14, epsrel=1e-12)
        q_exact = (f0 ** (-d_inf)) * math.log(R_test)
        # 3. Measure-conversion contrast: per unit street measure q_infra ~ (r*f)^(-D_infra)
        #    vs per unit Euclidean ring area q_eucl = q_infra * r^(D_infra-1) / (2*pi*r) ~ r^(-2) * f^(-D_infra)
        q_infra_r = (rs_flux * f0) ** (-d_inf)
        q_eucl_r = q_infra_r * (rs_flux ** (d_inf - 1.0)) / (2.0 * math.pi * rs_flux)
        q_eucl_f = ((10.0 * fs_flux) ** (-d_inf)) * (10.0 ** (d_inf - 1.0)) / (2.0 * math.pi * 10.0)
        flux_checks.append({
            "D_infra": d_inf,
            "flux_matched_rel_spread": float((phi_matched.max() - phi_matched.min()) / phi_matched.mean()),
            "flux_eta2_ratio_r1000_to_r1": float(phi_eucl_eta2[-1] / phi_eucl_eta2[0]),
            "Q_f_R500_rel_err_vs_log": float(abs(q_num - q_exact) / q_exact),
            "q_infra_r_slope": float(-np.polyfit(np.log(rs_flux), np.log(q_infra_r), 1)[0]),
            "q_eucl_r_slope": float(-np.polyfit(np.log(rs_flux), np.log(q_eucl_r), 1)[0]),
            "q_eucl_f_slope": float(-np.polyfit(np.log(fs_flux), np.log(q_eucl_f), 1)[0]),
        })

    # Kernel-independence check of mobile stacked-venue co-visitation Y = sum V_x^2 = M * C_infra^2
    # on a periodic ring of M = 100 venues with C_infra = 5 residents per venue (exact Y = 2500.0)
    M_ring, C_ring = 100, 5.0
    idx_ring = np.arange(M_ring)
    d_ring = np.minimum(idx_ring, M_ring - idx_ring).astype(np.float64)
    d_ring[0] = 1.0
    ring_kernel_indep = []
    for eta_t in [0.5, 1.5, 1.84, 2.0, 3.0]:
        k_w = d_ring ** (-eta_t)
        p_w = k_w / k_w.sum()
        # Incoming visits to each venue x from all M venues each holding C_ring residents
        V_x = np.array([float(np.sum(C_ring * np.roll(p_w, x))) for x in range(M_ring)])
        ring_kernel_indep.append({"eta": eta_t, "Y_sum_Vx2": float(np.sum(V_x ** 2)), "M_Cinfra2": float(M_ring * C_ring * C_ring)})

    # Fractional-D isotropic co-visitation convolution check generalizing Theorem 3a:
    # I_D(r) = int_{|z|,|z-r e1|>=1} |z|^(-D) |z-r e1|^(-D) d mu_D(z) ~ 2 * c_D * r^(-D) * ln(r/r_eps)
    covis_fracD = []
    for D_val in [1.50, 1.84, 2.00]:
        c_D = 2.0 * (math.pi ** (0.5 * D_val)) / special.gamma(0.5 * D_val)
        c_ang = 2.0 * (math.pi ** (0.5 * (D_val - 1.0))) / special.gamma(0.5 * (D_val - 1.0))
        rows_D = []
        for r_v in [20.0, 80.0, 320.0]:
            def _ang(s: float) -> float:
                if abs(s - r_v) < 1.0:
                    arg = max(-1.0, min(1.0, (s * s + r_v * r_v - 1.0) / (2.0 * s * r_v)))
                    th0 = math.acos(arg)
                else:
                    th0 = 0.0
                v_a, _ = integrate.quad(
                    lambda th: (math.sin(th) ** (D_val - 2.0)) * ((s * s + r_v * r_v - 2.0 * s * r_v * math.cos(th)) ** (-0.5 * D_val)),
                    th0, math.pi, epsabs=1e-12, epsrel=1e-9, limit=200
                )
                return c_ang * v_a
            I_v, _ = integrate.quad(lambda s: _ang(s) / s, 1.0, 5000.0, points=[r_v - 1.0, r_v, r_v + 1.0],
                                    epsabs=1e-10, epsrel=1e-6, limit=150)
            asy_v = 2.0 * c_D * (r_v ** (-D_val)) * math.log(r_v)
            rows_D.append({"r": r_v, "I_exact": float(I_v), "asymp_2c_lnr_over_rD": float(asy_v), "ratio": float(I_v / asy_v)})
        covis_fracD.append({"D_infra": D_val, "c_D": float(c_D), "rows": rows_D})

    # Deterministic 2D Sierpinski carpet (D_infra = ln(8)/ln(3) ~ 1.8928) discrete-fractal stress-test
    # of Theorem 3b: (a) Level-6 periodic autocorrelation (729x729, M=262,144) verifying street-site vs
    # Euclidean-ring density slopes, logarithmic Q_f(R) at eta=D_infra vs decay at eta=2.0, and discrete
    # co-visitation I_carpet(r)/ln(r) ~ r^(-D_infra); (b) open-boundary (non-periodic) Sierpinski carpets
    # k=2..5 (M=64..32,768) verifying budget-normalized stacked-venue Y/(M*C_infra^2) kernel independence!
    D_sc = math.log(8.0) / math.log(3.0)
    def _make_carpet(level: int) -> np.ndarray:
        mk = np.ones((1, 1), dtype=np.float64)
        for _ in range(level):
            z = np.zeros_like(mk)
            mk = np.concatenate([
                np.concatenate([mk, mk, mk], axis=1),
                np.concatenate([mk, z, mk], axis=1),
                np.concatenate([mk, mk, mk], axis=1),
            ], axis=0)
        return mk

    mask6 = _make_carpet(6)
    L6 = mask6.shape[0]
    M6 = float(mask6.sum())
    mf6 = np.fft.rfft2(mask6)
    ac6 = np.fft.irfft2(mf6 * np.conj(mf6), s=(L6, L6)) / M6
    c6 = np.round(np.fft.fftfreq(L6) * L6)
    XX6, YY6 = np.meshgrid(c6, c6)
    RR6 = np.sqrt(XX6 * XX6 + YY6 * YY6)
    edges_3 = np.array([3.0, 9.0, 27.0, 81.0, 243.0])
    edges_3_eps = edges_3 - 1e-9
    mids_3 = np.sqrt(edges_3[:-1] * edges_3[1:])
    dr_3 = edges_3[1:] - edges_3[:-1]
    eucl_3 = math.pi * (edges_3[1:] ** 2 - edges_3[:-1] ** 2)
    sel_3 = (RR6 >= edges_3_eps[0]) & (RR6 < edges_3_eps[-1])
    rr_3, ac_3 = RR6[sel_3], ac6[sel_3]
    cnt_3, _ = np.histogram(rr_3, bins=edges_3_eps, weights=ac_3)
    vis_D3, _ = np.histogram(rr_3, bins=edges_3_eps, weights=ac_3 * (rr_3 ** (-D_sc)))
    vis_23, _ = np.histogram(rr_3, bins=edges_3_eps, weights=ac_3 * (rr_3 ** (-2.0)))
    phi_D3 = (vis_D3 / dr_3) * mids_3
    phi_23 = (vis_23 / dr_3) * mids_3

    K6 = np.zeros_like(RR6)
    m_k6 = RR6 >= 1.0 - 1e-9
    K6[m_k6] = RR6[m_k6] ** (-D_sc)
    K6_fft = np.fft.rfft2(K6)
    rng_sc = np.random.default_rng(777)
    occ_idx6 = np.argwhere(mask6 > 0.5)
    picks6 = occ_idx6[rng_sc.choice(len(occ_idx6), size=25, replace=False)]
    I_sum6 = np.zeros(len(mids_3), dtype=np.float64)
    I_cnt6 = np.zeros(len(mids_3), dtype=np.float64)
    idx_L6 = np.arange(L6)
    for cy, cx in picks6:
        dy = (idx_L6 - cy + L6 // 2) % L6 - L6 // 2
        dx = (idx_L6 - cx + L6 // 2) % L6 - L6 // 2
        R_c = np.sqrt(dy[:, None] ** 2 + dx[None, :] ** 2)
        f_i = np.zeros((L6, L6), dtype=np.float64)
        m_fi = (mask6 > 0.5) & (R_c >= 1.0 - 1e-9)
        f_i[m_fi] = R_c[m_fi] ** (-D_sc)
        conv6 = np.fft.irfft2(np.fft.rfft2(f_i) * K6_fft, s=(L6, L6))
        m_occ = (mask6 > 0.5) & (R_c >= edges_3_eps[0]) & (R_c < edges_3_eps[-1])
        ch, _ = np.histogram(R_c[m_occ], bins=edges_3_eps)
        vh, _ = np.histogram(R_c[m_occ], bins=edges_3_eps, weights=conv6[m_occ])
        I_cnt6 += ch
        I_sum6 += vh
    I_mean6 = I_sum6 / I_cnt6
    sl_I_sc = float(-np.polyfit(np.log(mids_3), np.log(I_mean6 / np.log(mids_3)), 1)[0])

    # Open-boundary (non-periodic) Sierpinski carpet stacked-venue co-visitation Y / (M * C_infra^2)
    carpet_open_stacked = []
    for eta_sc in [0.5, 1.5, D_sc, 2.0, 3.0]:
        by_lvl = []
        for k_lvl in [2, 3, 4, 5]:
            mk_k = _make_carpet(k_lvl)
            Lk = mk_k.shape[0]
            Mk = float(mk_k.sum())
            Pk = 1 << (2 * Lk - 1).bit_length()
            ck = np.fft.fftfreq(Pk) * Pk
            Xk, Yk = np.meshgrid(ck, ck)
            R2k = Xk * Xk + Yk * Yk
            Kk = np.zeros((Pk, Pk), dtype=np.float64)
            selk = (np.abs(Xk) < Lk) & (np.abs(Yk) < Lk) & (R2k >= 1.0)
            Kk[selk] = R2k[selk] ** (-0.5 * eta_sc)
            Kk_fft = np.fft.rfft2(Kk)
            mp = np.zeros((Pk, Pk), dtype=np.float64)
            mp[:Lk, :Lk] = mk_k
            Zk = np.fft.irfft2(np.fft.rfft2(mp) * Kk_fft, s=(Pk, Pk))[:Lk, :Lk]
            w_orig = np.zeros((Pk, Pk), dtype=np.float64)
            m_ok = mk_k > 0.5
            Z_occ = Zk[m_ok]
            w_orig[:Lk, :Lk][m_ok] = 1.0 / Z_occ
            Vx = np.fft.irfft2(np.fft.rfft2(w_orig) * Kk_fft, s=(Pk, Pk))[:Lk, :Lk]
            Vx_occ = Vx[m_ok]
            ratio_Y_sc = float(np.sum(Vx_occ ** 2) / Mk)
            z_rat_sc = float(Z_occ.max() / Z_occ.min())
            assert 1.0 - 1e-10 <= ratio_Y_sc <= z_rat_sc + 1e-10
            by_lvl.append({
                "level": k_lvl,
                "M": int(Mk),
                "Y_over_M_Cinfra2": ratio_Y_sc,
                "Zmax_over_Zmin": z_rat_sc,
            })
        lMs_sc = np.log([x["M"] for x in by_lvl[1:]])
        lRs_sc = np.log([x["Y_over_M_Cinfra2"] for x in by_lvl[1:]])
        carpet_open_stacked.append({
            "eta": float(eta_sc),
            "by_level": by_lvl,
            "exponent_drift_k3_to_k5": float(np.polyfit(lMs_sc, lRs_sc, 1)[0]),
        })

    # Open-boundary 2D Vicsek fractal (tree-like 5-of-9 cross, D = ln(5)/ln(3) ~ 1.4650, k=5, M=3125)
    # confirming 1 <= Y/(M*C_infra^2) <= Zmax/Zmin on a strongly branched fractal without periodic boundaries
    D_vic = math.log(5.0) / math.log(3.0)
    mk_v = np.ones((1, 1), dtype=np.float64)
    for _ in range(5):
        zv = np.zeros_like(mk_v)
        mk_v = np.concatenate([
            np.concatenate([zv, mk_v, zv], axis=1),
            np.concatenate([mk_v, mk_v, mk_v], axis=1),
            np.concatenate([zv, mk_v, zv], axis=1),
        ], axis=0)
    Lv = mk_v.shape[0]
    Mv = float(mk_v.sum())
    Pv = 512
    cv = np.fft.fftfreq(Pv) * Pv
    Xv, Yv = np.meshgrid(cv, cv)
    R2v = Xv * Xv + Yv * Yv
    m_ov = mk_v > 0.5
    vicsek_open_stacked = []
    for eta_v in [0.5, D_vic, 2.0, 3.0]:
        Kv = np.zeros((Pv, Pv), dtype=np.float64)
        selv = (np.abs(Xv) < Lv) & (np.abs(Yv) < Lv) & (R2v >= 1.0)
        Kv[selv] = R2v[selv] ** (-0.5 * eta_v)
        Kv_fft = np.fft.rfft2(Kv)
        mpv = np.zeros((Pv, Pv), dtype=np.float64)
        mpv[:Lv, :Lv] = mk_v
        Zv = np.fft.irfft2(np.fft.rfft2(mpv) * Kv_fft, s=(Pv, Pv))[:Lv, :Lv]
        Z_ov = Zv[m_ov]
        wv = np.zeros((Pv, Pv), dtype=np.float64)
        wv[:Lv, :Lv][m_ov] = 1.0 / Z_ov
        Vv_occ = np.fft.irfft2(np.fft.rfft2(wv) * Kv_fft, s=(Pv, Pv))[:Lv, :Lv][m_ov]
        rY_v = float(np.sum(Vv_occ ** 2) / Mv)
        zR_v = float(Z_ov.max() / Z_ov.min())
        assert 1.0 - 1e-10 <= rY_v <= zR_v + 1e-10
        vicsek_open_stacked.append({"eta": float(eta_v), "M": int(Mv), "Y_over_M_Cinfra2": rY_v, "Zmax_over_Zmin": zR_v})

    sierpinski_carpet_check = {
        "D_infra_exact": float(D_sc),
        "level6_L": int(L6),
        "level6_M": int(M6),
        "shells_3adic": [3.0, 9.0, 27.0, 81.0, 243.0],
        "q_infra_slope": float(-np.polyfit(np.log(mids_3), np.log(vis_D3 / cnt_3), 1)[0]),
        "q_eucl_slope": float(-np.polyfit(np.log(mids_3), np.log(vis_D3 / eucl_3), 1)[0]),
        "phi_slope_eta_Dinfra": float(np.polyfit(np.log(mids_3), np.log(phi_D3), 1)[0]),
        "phi_slope_eta_2": float(np.polyfit(np.log(mids_3), np.log(phi_23), 1)[0]),
        "shell_Q_increments_eta_Dinfra": [float(x) for x in vis_D3],
        "shell_Q_increments_eta_2": [float(x) for x in vis_23],
        "discrete_covis_I_over_lnr_slope": sl_I_sc,
        "open_boundary_stacked_venue_kernel_indep": carpet_open_stacked,
        "vicsek_open_boundary_k5_check": {"D_exact": float(D_vic), "rows": vicsek_open_stacked},
    }

    # Molinero & Thurner (arXiv:1908.07470 Table I / Eq. 5) 5-country benchmark vs Bettencourt & Lobo (2015) GDP
    mt_benchmarks = [
        {"country": "UK", "d_i_over_d_p": 0.86, "beta_super_MT_eq5": 2.0 - 0.86, "beta_gdp_BL2015": 1.12, "beta_gdp_ci": [1.00, 1.25]},
        {"country": "France", "d_i_over_d_p": 0.79, "beta_super_MT_eq5": 2.0 - 0.79, "beta_gdp_BL2015": 1.20, "beta_gdp_ci": [1.15, 1.26]},
        {"country": "Germany", "d_i_over_d_p": 0.81, "beta_super_MT_eq5": 2.0 - 0.81, "beta_gdp_BL2015": 1.17, "beta_gdp_ci": [1.06, 1.28]},
        {"country": "Italy", "d_i_over_d_p": 0.81, "beta_super_MT_eq5": 2.0 - 0.81, "beta_gdp_BL2015": 1.08, "beta_gdp_ci": [0.82, 1.35]},
        {"country": "Spain", "d_i_over_d_p": 0.82, "beta_super_MT_eq5": 2.0 - 0.82, "beta_gdp_BL2015": 1.13, "beta_gdp_ci": [0.97, 1.30]},
    ]

    # Dong et al. (2020, arXiv:2002.06740, Fig. 1G-I) empirical Euclidean-ring fitted eta values (1-2 km grid)
    # and exact pooled-OLS rf-collapse masking of q_Eucl(r,f) ~ r^(-2) f^(-D_infra) over r in [1, 40] km, f in {1,2,4,8}
    dong2020_eta_benchmarks = [
        {"city": "Boston", "eta_eucl_ring": 2.08, "se": 0.024, "R2": 0.990, "dr_km": 2.0},
        {"city": "Dakar", "eta_eucl_ring": 1.94, "se": 0.034, "R2": 0.981, "dr_km": 1.0},
        {"city": "Abidjan", "eta_eucl_ring": 2.11, "se": 0.048, "R2": 0.971, "dr_km": 1.0},
    ]
    rs_pool = np.geomspace(1.0, 40.0, 20)
    fs_pool = np.array([1.0, 2.0, 4.0, 8.0])
    vr_pool = float(np.var(np.log(rs_pool)))
    vf_pool = float(np.var(np.log(fs_pool)))
    wf_pool = vf_pool / (vr_pool + vf_pool)
    RR_p, FF_p = np.meshgrid(rs_pool, fs_pool)
    x_pool = np.log((RR_p * FF_p).ravel())
    eucl_pooled_rf_check = []
    for d_inf_p in [1.67, 1.84, D_sc, 2.00]:
        y_pool = np.log((RR_p ** (-2.0)) * (FF_p ** (-d_inf_p))).ravel()
        p_fit = np.polyfit(x_pool, y_pool, 1)
        sl_num = float(-p_fit[0])
        sl_ana = float(2.0 - wf_pool * (2.0 - d_inf_p))
        r2_num = float(1.0 - np.sum((y_pool - np.polyval(p_fit, x_pool)) ** 2) / np.sum((y_pool - y_pool.mean()) ** 2))
        r2_ana = float(((2.0 * vr_pool + d_inf_p * vf_pool) ** 2) / ((vr_pool + vf_pool) * (4.0 * vr_pool + d_inf_p * d_inf_p * vf_pool)))
        assert abs(sl_num - sl_ana) < 1e-12 and abs(r2_num - r2_ana) < 1e-12
        eucl_pooled_rf_check.append({
            "D_infra": float(d_inf_p),
            "w_f": float(wf_pool),
            "eta_pooled_eucl": sl_ana,
            "R2_pooled_eucl": r2_ana,
            "f8_over_f1_offset_at_fixed_rf": float(8.0 ** (2.0 - d_inf_p)),
        })

    return {
        "schlapfer_covis_integral": covis_rows,
        "generalized_schlapfer_3D": {
            "D_infra": D_infra,
            "D_p": D_p,
            "beta_pred_gen": beta_pred_gen,
            "beta_pred_Dinfra2": beta_pred_d2,
            "rows": gen_schlapfer_rows,
        },
        "theorem3b_flux_conservation_check": {
            "by_D_infra": flux_checks,
            "fractal_covisitation_convolution": covis_fracD,
            "sierpinski_carpet_2D_fractal_check": sierpinski_carpet_check,
            "stacked_venue_kernel_independence": ring_kernel_indep,
            "molinero_thurner_eq5_benchmarks": mt_benchmarks,
            "dong2020_empirical_eta_eucl_rings": dong2020_eta_benchmarks,
            "eucl_ring_pooled_rf_ols_masking": eucl_pooled_rf_check,
        },
        "soneira_peebles_D15": {
            "D_p": D_sp,
            "beta_pred_gamma12": 2.0 - 1.2 / D_sp,
            "n_rep": n_rep,
            "rows": sp_rows,
        },
        "maxent_log_cost": maxent_rows,
        "maxent_const_rg_collapse": const_rg_test,
        "maxent_independent_commuting": maxent_indep,
        "maxent_R_crit_dong2022": maxent_R_crit,
        "maxent_r1_sensitivity_Dp2": maxent_r1_sens,
        "maxent_required_scaling_for_const_gamma176": {
            "D_p": 2.0,
            "gamma_target": 1.76,
            "r1_m": 50.0,
            "asymp_phi_limit": float(q_const / (q_const + 1.0)),
            "asymp_rg_over_R_limit": float(math.exp(-1.0 / q_const)),
            "rows": maxent_const_gamma_req,
        },
        "portugal_contact_span_comparison": portugal_span_summary,
        "empirical_contact_benchmarks": contact_benchmarks,
    }


# ---------------------------------------------------------------------------
# Experiment 5: Check Boucherie et al. (2025) SI Eq. (162) piecewise-to-global
#               aggregation and RoL (Hong et al. 2019) vs 1/r incompatibility.
# ---------------------------------------------------------------------------


def run_exp5() -> Dict:
    # Numerically integrate Boucherie et al. (2025) Eq. (158)-(160) with exact continuity:
    #   pi_c(r) = (r/R_c)^(-beta_loc) for r <= R_c, (r/R_c)^(-alpha_loc) for r > R_c
    #   p_hat_c(r) = (r/R_c^2) exp(-r/R_c) for r <= R_c, (e^-1 / R_c^2) * r for r > R_c (m=1)
    #   weight per city = R_c^2 * g(R_c), where g(R_c) ~ R_c^(-tau_R) on [R_min, R_max]
    #   global p(r) = int p_c(r) g(R_c) dR_c  (exact self-consistent denominator!)
    #   global pi(r) = [int pi_c(r) p_c(r) g(R_c) dR_c] / p(r)
    beta_loc = 0.60
    alpha_loc = 2.00
    R_min, R_max = 100.0, 20000.0  # meters (Danish towns ~100 m to Copenhagen ~20 km)
    # Note: in Boucherie Fig. 3f.iv, g(R) ~ R^(-(4-alpha)) = R^(-3.33) with alpha=0.67
    results_tau = {}
    for tau_R in [2.5, 3.0, 3.33, 4.0]:
        def p_c(r: float, Rc: float) -> float:
            if r <= Rc:
                return r * math.exp(-r / Rc)
            return r * math.exp(-1.0)

        def pi_c(r: float, Rc: float) -> float:
            if r <= Rc:
                return (Rc / r) ** beta_loc
            return (Rc / r) ** alpha_loc

        rs = np.geomspace(50.0, 300000.0, 15)
        log_Rs = np.linspace(math.log(R_min), math.log(R_max), 2000)
        Rs = np.exp(log_Rs)
        # g(R) dR = R^(1 - tau_R) d(log R)
        w_R = Rs ** (1.0 - tau_R)
        pis = []
        ps = []
        for r in rs:
            pc_v = np.where(r <= Rs, r * np.exp(-r / Rs), r * math.exp(-1.0))
            pic_v = np.where(r <= Rs, (Rs / r) ** beta_loc, (Rs / r) ** alpha_loc)
            num = float(np.trapezoid(pic_v * pc_v * w_R, log_Rs)) if hasattr(np, "trapezoid") else float(np.trapz(pic_v * pc_v * w_R, log_Rs))
            den = float(np.trapezoid(pc_v * w_R, log_Rs)) if hasattr(np, "trapezoid") else float(np.trapz(pc_v * w_R, log_Rs))
            pis.append(num / den)
            ps.append(den)
        # Local log-log slopes inside city-size band [300, 10000] m and outside [30000, 300000] m
        lrs = np.log(rs)
        lpi = np.log(pis)
        lp = np.log(ps)
        m_mid = (rs >= 300.0) & (rs <= 15000.0)
        m_far = rs >= 30000.0
        results_tau[f"{tau_R:.2f}"] = {
            "slope_pi_mid": float(-np.polyfit(lrs[m_mid], lpi[m_mid], 1)[0]),
            "slope_pi_far": float(-np.polyfit(lrs[m_far], lpi[m_far], 1)[0]),
            "slope_p_mid": float(np.polyfit(lrs[m_mid], lp[m_mid], 1)[0]),
            "slope_p_far": float(np.polyfit(lrs[m_far], lp[m_far], 1)[0]),
        }

    # Exact closed-form check: for self-consistent p(r)~r, weight = R_c^p_wt * g(R_c) ~ R_c^(p_wt - tau_R).
    # In R_min << r << R_max: pi(r) ~ r^(-(tau_R - p_wt + 1)) when beta+1 < tau_R - p_wt + 2 < alpha+1!
    # Also test R^4 pair weighting (p_wt = 4 => w_R = Rs^(3 - tau_R)) vs R^2 building weighting (p_wt = 2)!
    imposed_p_res = {}
    for tau_R in [2.0, 2.5, 3.0, 3.33, 4.0]:
        rs = np.geomspace(300.0, 15000.0, 12)
        log_Rs = np.linspace(math.log(R_min), math.log(R_max), 2000)
        Rs = np.exp(log_Rs)
        w_R = Rs ** (1.0 - tau_R)
        pis_imp = []
        for r in rs:
            pc_v = np.where(r <= Rs, r * np.exp(-r / Rs), r * math.exp(-1.0))
            pic_v = np.where(r <= Rs, (Rs / r) ** beta_loc, (Rs / r) ** alpha_loc)
            num = float(np.trapezoid(pic_v * pc_v * w_R, log_Rs)) if hasattr(np, "trapezoid") else float(np.trapz(pic_v * pc_v * w_R, log_Rs))
            pis_imp.append(num / (r ** (2.0 / 3.0)))
        s_imp = float(-np.polyfit(np.log(rs), np.log(pis_imp), 1)[0])
        imposed_p_res[f"{tau_R:.2f}"] = {"slope_pi_mid_imposed_p_r23": s_imp}

    # Check Eq. (162) literally as written in Boucherie SI (missing R_c^2 inside integral -> weight g(R) dR,
    # plus imposed p(r) ~ r^(2/3))!
    literal_eq162 = {}
    for tau_R in [2.0, 2.5, 3.0, 3.33, 4.0]:
        rs = np.geomspace(300.0, 15000.0, 12)
        log_Rs = np.linspace(math.log(R_min), math.log(R_max), 2000)
        Rs = np.exp(log_Rs)
        w_R_b = Rs ** (1.0 - tau_R)  # R^2 * R^(-tau_R) dR = R^(3-tau_R) dlogR (building-wt); w_R_pair = R^(5-tau_R)
        w_R_lit = Rs ** (1.0 - tau_R)  # already R^2-weighted in results_tau above!
        w_R_pair = Rs ** (3.0 - tau_R)
        pis_pair = []
        ps_pair = []
        for r in rs:
            pc_v = np.where(r <= Rs, r * np.exp(-r / Rs), r * math.exp(-1.0))
            pic_v = np.where(r <= Rs, (Rs / r) ** beta_loc, (Rs / r) ** alpha_loc)
            num = float(np.trapezoid(pic_v * pc_v * w_R_pair, log_Rs)) if hasattr(np, "trapezoid") else float(np.trapz(pic_v * pc_v * w_R_pair, log_Rs))
            den = float(np.trapezoid(pc_v * w_R_pair, log_Rs)) if hasattr(np, "trapezoid") else float(np.trapz(pc_v * w_R_pair, log_Rs))
            pis_pair.append(num / den)
            ps_pair.append(den)
        literal_eq162[f"{tau_R:.2f}"] = {
            "slope_pi_mid_pair_wt_selfcons": float(-np.polyfit(np.log(rs), np.log(pis_pair), 1)[0]),
            "slope_pi_mid_building_wt_imposed_r23": imposed_p_res[f"{tau_R:.2f}"]["slope_pi_mid_imposed_p_r23"],
        }

    # Check RoL (Hong et al. 2019) exact exponents table
    rol_table = []
    for df in [1.5, 1.67, 2.0]:
        for bpop in [1.5, 2.5, 3.0]:
            alpha = df / (bpop - 1.0) if bpop < 2.0 else df
            rol_table.append({
                "d_f": df,
                "beta_pop": bpop,
                "alpha": alpha,
                "gamma_small_small": 2.0 * alpha,
                "gamma_small_large": alpha,
                "gamma_large_any": 0.0,
            })

    return {
        "boucherie_self_consistent_eq158": results_tau,
        "boucherie_imposed_p_r23": imposed_p_res,
        "boucherie_pair_vs_building_wt": literal_eq162,
        "boucherie_exact_mid_scaling_rule": "For self-consistent p(r)~r and city-size weight R_c^2 g(R_c) ~ R_c^(2-tau_R) (or R_c^0 for building count), check exact scaling analytically in solution.md.",
        "rol_exponents_hong2019": rol_table,
    }


# ---------------------------------------------------------------------------
# Experiment 6: AMM + Logit housing-conversion sensitivity & Master table
# ---------------------------------------------------------------------------


def run_exp6() -> Dict:
    amm_rows = []
    for g_i in [0.60, 0.80, 0.98]:
        for alpha_H in [0.25, 0.30, 0.333, 0.35]:
            for ratio_eps_mu in [0.7, 0.85, 1.0]:
                amm_rows.append({
                    "gamma_i": g_i,
                    "alpha_H": alpha_H,
                    "epsH_over_mu_mob": ratio_eps_mu,
                    "gamma_ii_pred": g_i * ratio_eps_mu / alpha_H,
                })

    summary_table = {
        "setting_i_mobility": {
            "empirical_range": [0.5, 3.0],
            "boucherie2025_addr_global": 0.98,
            "boucherie2025_city_intra": "0.60 +- 0.20",
            "boucherie2025_city_inter": "2.00 +- 0.21",
            "kwon2023_chicago_agg": 0.53,
            "kwon2023_chicago_core": 0.94,
            "kwon2023_chicago_periph": 0.10,
            "schlapfer2021_visitation_area": 2.0,
            "hong2019_RoL_D15_b3": [0.0, 1.5, 3.0],
        },
        "setting_ii_expansion": {
            "rybski2013_paris_fitted": 2.5,
            "pa_allom_france_betaA085_M24e5": (2.0 / 0.85) * (1.0 + 1.0 / math.log(2.4e6)),
            "pa_allom_france_asymp": 2.0 / 0.85,
            "pa_allom_europe_betaA093_logcorr": (2.0 / 0.93) * (1.0 + 1.0 / math.log(1.5e6)),
            "screening_1_plus_D2_denmark": 1.0 + 1.67,
            "screening_intra_060_plus_D2_169": 0.60 + 1.69,
            "amm_logit_g1_alphaH033_epsmu1": 1.0 / (1.0 / 3.0),
            "amm_logit_g085_alphaH033_epsmu1": 0.85 / (1.0 / 3.0),
        },
        "setting_iii_interaction": {
            "rank_pop_D2": 2.0,
            "radiation_pop_D2": 4.0,
            "schlapfer2021_2D_direct": 2.0,
            "schlapfer2021_3D_Dp214_beta_pred": 2.0 - 2.0 / 2.14,
            "gen_schlapfer_molinero_UK_Dinfra": 0.86 * 2.14,
            "gen_schlapfer_molinero_UK_beta": 2.0 - 0.86,
            "maxent_phi023_Dp2_gamma": 2.0 - 0.23 / 0.77,
            "maxent_phi023_Dp2_beta": 1.0 + 0.23 / (2.0 * 0.77),
            "empirical_beta_super_europe_pooled": "1.17 [1.11, 1.22]",
            "empirical_beta_super_france": "1.20 [1.15, 1.26]",
            "empirical_beta_super_uk": "1.12 [1.00, 1.25]",
        },
    }
    return {"amm_logit_sensitivity": amm_rows, "master_comparison": summary_table}


# ---------------------------------------------------------------------------
# Experiment 7: Review Points 1 & 2 —
#   (7a) Comparison of Theorem 2 with Li, Rybski & Kropp (2021) "Singularity
#        cities" Eq. (1), Eq. (5) (alpha = 2*gamma - 3), and Fig. 6(b) allometry
#        via exact Fourier-space discrete-time mean-field (M=512, 1024, 2048),
#        exact 2D isotropic stable crossover slopes, and open-boundary stochastic
#        simulations (N=257, 3 seeds each).
#   (7b) City-relevant density-threshold sensitivity of Theorem 2 area inversion
#        (both total-mass beta_A(M) and enclosed-mass beta_A(M_in)), cross-checked
#        against full finite-a Bessel Hankel inversion.
# ---------------------------------------------------------------------------


def _c_nu_const(gamma: float) -> float:
    nu = 0.5 * (gamma - 2.0)
    return float(special.gamma(1.0 - nu) / (nu * special.gamma(nu) * (2.0 ** (2.0 * nu))))


def _stable2d_f_exact(x: float, gamma: float) -> float:
    """Exact dimensionless 2D isotropic (gamma-2)-stable density f_nu(x) for gamma in (2, 4)."""
    nu = 0.5 * (gamma - 2.0)
    if abs(gamma - 3.0) < 1e-12:
        return 1.0 / (2.0 * math.pi * (1.0 + x * x) ** 1.5)
    if gamma < 3.0:
        if x >= 8.0:
            s = 0.0
            for m in range(1, 50):
                rg = special.rgamma(-m * nu)
                if rg == 0.0:
                    continue
                term = ((-1.0) ** m) / math.gamma(m + 1) * special.gamma(1.0 + m * nu) * rg * ((2.0 / x) ** (2.0 * m * nu))
                s += term
                if m > 4 and abs(term) < 1e-15 * max(1e-300, abs(s)):
                    break
            return float(s / (math.pi * x * x))
        c_ang = math.cos(math.pi * nu)
        s_ang = math.sin(math.pi * nu)
        def integrand_t(t: float) -> float:
            z = (t / x) ** (2.0 * nu)
            return (t / (x * x)) * special.k0(t) * math.exp(-z * c_ang) * math.sin(z * s_ang)
        pts = [p for p in [0.1 * x, x, 5.0 * x] if 0.0 < p < 40.0]
        val, _ = integrate.quad(integrand_t, 0.0, 40.0, points=pts, epsabs=1e-14, epsrel=1e-11, limit=300)
        return float(val / (math.pi * math.pi))
    else:
        if x >= 6.0:
            s = 0.0
            prev = float("inf")
            for m in range(1, 35):
                rg = special.rgamma(-m * nu)
                if rg == 0.0:
                    continue
                term = ((-1.0) ** m) / math.gamma(m + 1) * special.gamma(1.0 + m * nu) * rg * ((2.0 / x) ** (2.0 * m * nu))
                if abs(term) > prev and m > 3:
                    break
                prev = abs(term)
                s += term
                if m > 4 and abs(term) < 1e-14 * max(1e-300, abs(s)):
                    break
            return float(s / (math.pi * x * x))
        umax = 35.0 ** (1.0 / (2.0 * nu))
        def integrand_u(u: float) -> float:
            return (u / (2.0 * math.pi)) * special.j0(u * x) * math.exp(-(u ** (2.0 * nu)))
        dk = max(2.0 * math.pi / max(x, 0.5), 0.5)
        tot = 0.0
        u0 = 0.0
        while u0 < umax:
            u1 = min(umax, u0 + dk)
            v, _ = integrate.quad(integrand_u, u0, u1, epsabs=1e-14, epsrel=1e-11, limit=200)
            tot += v
            u0 = u1
        return float(tot)


def _stable2d_cdf_exact(x: float, gamma: float) -> float:
    """Exact enclosed mass fraction F_nu(x) = 2*pi * int_0^x u f_nu(u) du."""
    nu = 0.5 * (gamma - 2.0)
    if abs(gamma - 3.0) < 1e-12:
        return 1.0 - 1.0 / math.sqrt(1.0 + x * x)
    if gamma < 3.0:
        if x >= 8.0:
            tail = 0.0
            for m in range(1, 50):
                rg = special.rgamma(-m * nu)
                if rg == 0.0:
                    continue
                term = ((-1.0) ** m) / math.gamma(m + 1) * special.gamma(1.0 + m * nu) * rg * ((2.0 / x) ** (2.0 * m * nu)) / (m * nu)
                tail += term
                if m > 4 and abs(term) < 1e-15 * max(1e-300, abs(tail)):
                    break
            return float(1.0 - tail)
        c_ang = math.cos(math.pi * nu)
        s_ang = math.sin(math.pi * nu)
        def integrand_t(t: float) -> float:
            z = (t / x) ** (2.0 * nu)
            return special.k1(t) * math.exp(-z * c_ang) * math.sin(z * s_ang)
        pts = [p for p in [0.1 * x, x, 5.0 * x] if 0.0 < p < 40.0]
        val, _ = integrate.quad(integrand_t, 0.0, 40.0, points=pts, epsabs=1e-13, epsrel=1e-10, limit=300)
        return float(1.0 - (2.0 / math.pi) * val)
    else:
        if x >= 6.0:
            tail = 0.0
            prev = float("inf")
            for m in range(1, 35):
                rg = special.rgamma(-m * nu)
                if rg == 0.0:
                    continue
                term = ((-1.0) ** m) / math.gamma(m + 1) * special.gamma(1.0 + m * nu) * rg * ((2.0 / x) ** (2.0 * m * nu)) / (m * nu)
                if abs(term) > prev and m > 3:
                    break
                prev = abs(term)
                tail += term
                if m > 4 and abs(term) < 1e-14 * max(1e-300, abs(tail)):
                    break
            return float(1.0 - tail)
        umax = 35.0 ** (1.0 / (2.0 * nu))
        def integrand_u(u: float) -> float:
            return x * special.j1(u * x) * math.exp(-(u ** (2.0 * nu)))
        dk = max(2.0 * math.pi / max(x, 0.5), 0.5)
        tot = 0.0
        u0 = 0.0
        while u0 < umax:
            u1 = min(umax, u0 + dk)
            v, _ = integrate.quad(integrand_u, u0, u1, epsabs=1e-13, epsrel=1e-10, limit=200)
            tot += v
            u0 = u1
        return float(tot)


def _stable2d_local_slope(x: float, gamma: float) -> float:
    return float(-(math.log(_stable2d_f_exact(x * 1.001, gamma)) - math.log(_stable2d_f_exact(x, gamma))) / math.log(1.001))


def _lattice_eff_scale(gamma: float) -> Tuple[float, float, float]:
    R = 400
    xs = np.arange(-R, R + 1, dtype=np.float64)
    XX, YY = np.meshgrid(xs, xs)
    R2 = XX * XX + YY * YY
    m = (R2 > 0) & (R2 <= R * R)
    Z_inf = float(np.sum(R2[m] ** (-0.5 * gamma))) + 2.0 * math.pi * (R ** (2.0 - gamma)) / (gamma - 2.0)
    a_eff = float((2.0 * math.pi / ((gamma - 2.0) * Z_inf)) ** (1.0 / (gamma - 2.0)))
    c_lat = float(_c_nu_const(gamma) * (a_eff ** (gamma - 2.0)))
    return Z_inf, a_eff, c_lat


def _fit_radial_slope(D: np.ndarray, r1: int, r2: int) -> float:
    rs = np.arange(max(1, r1), min(len(D) - 1, r2) + 1)
    vals = D[rs]
    m = vals > 0
    if m.sum() < 4:
        return float("nan")
    return float(-np.polyfit(np.log(rs[m] + 0.5), np.log(vals[m]), 1)[0])


def _fourier_lrk_meanfield(M: int, gamma: float, g_param: float, target_S: float = 5e5) -> Tuple[np.ndarray, float, float, float, int]:
    coords = np.fft.fftfreq(M) * M
    XX, YY = np.meshgrid(coords, coords)
    R2 = XX * XX + YY * YY
    K = np.zeros((M, M), dtype=np.float64)
    m = R2 > 0
    K[m] = R2[m] ** (-0.5 * gamma)
    P_hat = np.fft.rfft2(K / float(K.sum())).real
    wt = np.full(P_hat.shape[1], 2.0, dtype=np.float64)
    wt[0] = 1.0
    if M % 2 == 0:
        wt[-1] = 1.0
    wt = wt[None, :] / (M * M)
    cos_kx = np.cos(2.0 * math.pi * np.fft.rfftfreq(M))[None, :]
    w_hat = np.ones_like(P_hat)
    tau_sum = 0.0
    tau_eff = 0.0
    it = 0
    while float(w_hat[0, 0]) < target_S and it < 20000:
        qh = P_hat * w_hat
        pmax = max(float(np.sum(qh * wt)), float(np.sum(qh * cos_kx * wt)))
        G = g_param / pmax
        w_hat *= (1.0 + G * P_hat)
        tau_sum += G
        tau_eff += G / (1.0 + G)
        it += 1
    w = np.fft.irfft2(w_hat, s=(M, M))
    rr = np.sqrt(R2)
    r_max = M // 2 - 2
    r_int = np.floor(rr).astype(np.int64)
    mask = r_int <= r_max
    D = np.bincount(r_int[mask], weights=w[mask], minlength=r_max + 1) / np.maximum(np.bincount(r_int[mask], minlength=r_max + 1), 1)
    return D, float(w_hat[0, 0]), tau_sum, tau_eff, it


def _sim_lrk_open_stoch(N: int, gamma: float, g_param: float, max_iter: int, seed: int) -> Dict:
    rng = np.random.default_rng(seed)
    K_fft, _ = build_kernel_fft(N, gamma)
    denom = conv_field(np.ones((N, N), dtype=np.float64), K_fft)
    w = np.zeros((N, N), dtype=np.float64)
    c = N // 2
    w[c, c] = 1.0
    yy, xx = np.ogrid[:N, :N]
    rr = np.sqrt((xx - c) ** 2 + (yy - c) ** 2)
    tau_eff = 0.0
    hist = []
    for it in range(1, max_iter + 1):
        pot = conv_field(w, K_fft) / denom
        G = g_param / float(pot.max())
        w += (rng.random((N, N)) < pot * G)
        tau_eff += G / (1.0 + G)
        if it % 20 == 0 or it == max_iter:
            labeled, _ = label(w > 0)
            mc = (labeled == labeled[c, c])
            Ac, Sc, Rc = int(mc.sum()), float(w[mc].sum()), float(rr[mc].max())
            hist.append((it, float(w.sum()), Sc, Ac, Rc, tau_eff))
            if Rc >= 0.44 * N:
                break
    pot = conv_field(w, K_fft) / denom
    py, px = np.unravel_index(np.argmax(pot), pot.shape)
    drift = float(math.hypot(py - c, px - c))
    r_max = N // 2 - 2
    def rprof(cy: int, cx: int) -> np.ndarray:
        rr_c = np.sqrt((xx - cx) ** 2 + (yy - cy) ** 2)
        ri = np.floor(rr_c).astype(np.int64)
        mk = ri <= r_max
        cnt = np.bincount(ri[mk], minlength=r_max + 1)
        ws = np.bincount(ri[mk], weights=w[mk], minlength=r_max + 1)
        return np.where(cnt > 0, ws / np.maximum(cnt, 1), 0.0)
    D_seed = rprof(c, c)
    D_peak = rprof(int(py), int(px))
    it_f, St, Sc, Ac, Rc, te = hist[-1]
    r_lo = max(5, int(0.35 * (St ** (1.0 / 3.0))))
    r_hi = min(int(Rc), int(3.0 * (St ** (1.0 / 3.0))))
    pts = [(x[2], x[3]) for x in hist if x[3] >= 200]
    delta_fit = float(np.polyfit(np.log([p[1] for p in pts]), np.log([p[0] for p in pts]), 1)[0]) if len(pts) >= 3 else float("nan")
    return {
        "final_iter": it_f,
        "S_tot": St,
        "S_c": Sc,
        "A_c": Ac,
        "R_c": Rc,
        "tau_eff": te,
        "peak_drift": drift,
        "r_fit_band": [r_lo, r_hi],
        "slope_seed": _fit_radial_slope(D_seed, r_lo, r_hi),
        "slope_peak": _fit_radial_slope(D_peak, r_lo, r_hi),
        "delta_allometry": delta_fit,
    }


def run_exp7() -> Dict:
    # 7a. Singularity cities (Li, Rybski & Kropp 2021) comparison
    lrk_mf_1024 = []
    for gamma, g_p in [(2.15, 0.1), (2.25, 0.1), (2.35, 0.2), (2.50, 0.5), (2.65, 1.0), (2.75, 1.0), (3.00, 1.0)]:
        D, S, tsum, teff, it = _fourier_lrk_meanfield(1024, gamma, g_p, target_S=5e5)
        Z_inf, a_eff, c_lat = _lattice_eff_scale(gamma)
        L_lat = a_eff * (_c_nu_const(gamma) * teff) ** (1.0 / (gamma - 2.0))
        lrk_mf_1024.append({
            "gamma": gamma,
            "eq5_2gamma_minus_3": 2.0 * gamma - 3.0,
            "g_param": g_p,
            "iters": it,
            "S_tot": S,
            "ln_S": math.log(S),
            "tau_sum": tsum,
            "tau_eff": teff,
            "Z_inf": Z_inf,
            "a_eff": a_eff,
            "c_lat": c_lat,
            "L_lat": L_lat,
            "mf_slope_30_300": _fit_radial_slope(D, 30, 300),
            "stable_slope_r100": _stable2d_local_slope(100.0 / L_lat, gamma),
            "stable_slope_r300": _stable2d_local_slope(300.0 / L_lat, gamma),
            "stable_slope_r1e4": _stable2d_local_slope(1e4 / L_lat, gamma),
            "stable_slope_r1e6": _stable2d_local_slope(1e6 / L_lat, gamma),
        })

    # Finite-size lattice convergence M = 512 -> 1024 -> 2048 at S = 5e5
    lrk_mf_size_conv = {}
    for gamma, g_p in [(2.25, 0.1), (2.50, 0.5), (2.75, 1.0)]:
        rows_m = []
        for M in [512, 1024, 2048]:
            D, S, _, teff, _ = _fourier_lrk_meanfield(M, gamma, g_p, target_S=5e5)
            r_outer_hi = min(800, M // 2 - 10)
            rows_m.append({
                "M": M,
                "tau_eff": teff,
                "slope_30_200": _fit_radial_slope(D, 30, 200),
                "slope_200_outer": _fit_radial_slope(D, 200, r_outer_hi) if M >= 1024 else None,
                "outer_band": [200, r_outer_hi] if M >= 1024 else None,
            })
        lrk_mf_size_conv[f"{gamma:.2f}"] = rows_m

    # Direct open-boundary stochastic LRK (2021) simulations on N=257 (3 seeds each)
    lrk_stoch_257 = {}
    for gamma, g_p, max_it in [(2.25, 0.1, 250), (2.50, 0.5, 250), (2.75, 1.0, 360)]:
        runs = [_sim_lrk_open_stoch(257, gamma, g_p, max_it, seed=10 + s) for s in range(3)]
        delta_lrk = 0.45 * gamma * gamma - 1.66 * gamma + 2.53
        lrk_stoch_257[f"{gamma:.2f}"] = {
            "g_param": g_p,
            "eq5_2gamma_minus_3": 2.0 * gamma - 3.0,
            "delta_lrk_parabola": delta_lrk,
            "mean_S_tot": float(np.mean([r["S_tot"] for r in runs])),
            "mean_R_c": float(np.mean([r["R_c"] for r in runs])),
            "mean_tau_eff": float(np.mean([r["tau_eff"] for r in runs])),
            "mean_peak_drift": float(np.mean([r["peak_drift"] for r in runs])),
            "mean_slope_seed": float(np.mean([r["slope_seed"] for r in runs])),
            "mean_slope_peak": float(np.mean([r["slope_peak"] for r in runs])),
            "mean_delta": float(np.mean([r["delta_allometry"] for r in runs])),
            "seeds": runs,
        }

    # Open-boundary (exact Z_j border normalization) inside-Rc vs outside-Rc crossover check
    # on N=257 (deterministic OpenMF + 8-seed stochastic ensemble at modest Rc ~ 40-55 so
    # both r <= Rc and Rc < r <= 115 lie strictly inside the open lattice!)
    lrk_open_inside_outside = {}
    N_io = 257
    c_io = N_io // 2
    yy_io, xx_io = np.ogrid[:N_io, :N_io]
    rr_io = np.sqrt((xx_io - c_io) ** 2 + (yy_io - c_io) ** 2)
    rmax_io = N_io // 2 - 2
    ri_io = np.floor(rr_io).astype(np.int64)
    mk_io = ri_io <= rmax_io
    cnt_io = np.bincount(ri_io[mk_io], minlength=rmax_io + 1)
    for gamma, g_p, n_it in [(2.50, 0.5, 65), (2.75, 1.0, 95), (3.00, 1.0, 140)]:
        K_fft_io, _ = build_kernel_fft(N_io, gamma)
        denom_io = conv_field(np.ones((N_io, N_io), dtype=np.float64), K_fft_io)
        # Open-boundary deterministic MF
        w_mf = np.zeros((N_io, N_io), dtype=np.float64)
        w_mf[c_io, c_io] = 1.0
        te_mf = 0.0
        for _ in range(n_it):
            pot_mf = conv_field(w_mf, K_fft_io) / denom_io
            G_mf = g_p / float(pot_mf.max())
            w_mf += pot_mf * G_mf
            te_mf += G_mf / (1.0 + G_mf)
        D_mf = np.bincount(ri_io[mk_io], weights=w_mf[mk_io], minlength=rmax_io + 1) / np.maximum(cnt_io, 1)
        # 8-seed stochastic ensemble
        n_sd = 8
        D_ens = np.zeros(rmax_io + 1, dtype=np.float64)
        Rcs_io, Sts_io, tes_io = [], [], []
        for s in range(n_sd):
            rng_s = np.random.default_rng(500 + s)
            w_s = np.zeros((N_io, N_io), dtype=np.float64)
            w_s[c_io, c_io] = 1.0
            te_s = 0.0
            for _ in range(n_it):
                pot_s = conv_field(w_s, K_fft_io) / denom_io
                G_s = g_p / float(pot_s.max())
                w_s += (rng_s.random((N_io, N_io)) < pot_s * G_s)
                te_s += G_s / (1.0 + G_s)
            lbl_s, _ = label(w_s > 0)
            mc_s = (lbl_s == lbl_s[c_io, c_io])
            Rcs_io.append(float(rr_io[mc_s].max()))
            Sts_io.append(float(w_s.sum()))
            tes_io.append(te_s)
            ws_s = np.bincount(ri_io[mk_io], weights=w_s[mk_io], minlength=rmax_io + 1)
            D_ens += (ws_s / np.maximum(cnt_io, 1)) / n_sd
        rc_m = int(round(float(np.mean(Rcs_io))))
        out_lo = max(rc_m + 5, 40)
        lrk_open_inside_outside[f"{gamma:.2f}"] = {
            "g_param": g_p,
            "n_iter": n_it,
            "n_seeds": n_sd,
            "eq5_2gamma_minus_3": 2.0 * gamma - 3.0,
            "mean_S_tot": float(np.mean(Sts_io)),
            "mean_R_c": float(np.mean(Rcs_io)),
            "mean_tau_eff": float(np.mean(tes_io)),
            "inside_band": [6, rc_m],
            "outside_band": [out_lo, 115],
            "ens_slope_inside": _fit_radial_slope(D_ens, 6, rc_m),
            "ens_slope_outside": _fit_radial_slope(D_ens, out_lo, 115),
            "open_mf_slope_inside": _fit_radial_slope(D_mf, 6, rc_m),
            "open_mf_slope_outside": _fit_radial_slope(D_mf, out_lo, 115),
        }

    # 7b. Point 2: City-relevant density-threshold sensitivity of Theorem 2
    # Cross-check finite-a full Bessel vs stable2d at gamma=2.50, t=ln(2.4e6)
    t_fr = math.log(2.4e6)
    L_fr = (_c_nu_const(2.50) * t_fr) ** 2.0
    bessel_vs_stable = []
    for r_chk in [10.0, 30.0, 80.0, 250.0]:
        vb = pa_normalized_density_smooth(r_chk, t_fr, 2.50, a=1.0, kmax=25.0)
        vs = _stable2d_f_exact(r_chk / L_fr, 2.50) / (L_fr * L_fr)
        bessel_vs_stable.append({
            "r": r_chk,
            "x": r_chk / L_fr,
            "full_bessel": vb,
            "stable2d": vs,
            "rel_diff": abs(vb - vs) / vb,
        })

    # Exact finite-a full-Bessel check of beta_A^total at M=2.4e6, rho_* a^2 = 3.0 (a=100m, 300/km^2)
    dt_b = 0.2
    def _solve_r_bessel(tt: float, rho_dl: float = 3.0) -> float:
        tgt_b = math.log(rho_dl) - tt
        return float(math.exp(optimize.brentq(
            lambda lr: math.log(pa_normalized_density_smooth(math.exp(lr), tt, 2.50, a=1.0, kmax=25.0)) - tgt_b,
            math.log(50.0), math.log(400.0)
        )))
    r1_bes, r2_bes = _solve_r_bessel(t_fr - dt_b, 3.0), _solve_r_bessel(t_fr + dt_b, 3.0)
    beta_A_total_full_bessel_rho3 = float(2.0 * (math.log(r2_bes) - math.log(r1_bes)) / (2.0 * dt_b))

    # Exact 5% tail-accuracy bound on rho_* a^2 (and cell scale a at 300 and 1500 km^-2) for gamma=2.50
    tail_5pct_bounds = {}
    for label_b, M_b in [("France_M2.4e6", 2.4e6), ("Paris_M1.15e7", 1.15e7)]:
        tb = math.log(M_b)
        b_asy = (2.0 / 2.50) * (1.0 + 1.0 / tb)
        def _btot_x(x_v: float) -> float:
            al_v = _stable2d_local_slope(x_v, 2.50)
            return (2.0 / al_v) * (1.0 + (al_v - 2.0) / (0.5 * tb))
        x_5 = float(optimize.brentq(lambda x_v: _btot_x(x_v) - 1.05 * b_asy, 1.0, 200.0))
        Lb = (_c_nu_const(2.50) * tb) ** 2.0
        rho_a2_5 = float(M_b * _stable2d_f_exact(x_5, 2.50) / (Lb * Lb))
        tail_5pct_bounds[label_b] = {
            "x_star_min_5pct": x_5,
            "rho_a2_max_5pct": rho_a2_5,
            "a_max_m_at_300km2": float(math.sqrt(rho_a2_5 / 300.0) * 1000.0),
            "a_max_m_at_1500km2": float(math.sqrt(rho_a2_5 / 1500.0) * 1000.0),
        }

    def solve_x_stable(tt: float, rho_dl: float, gam: float) -> float | None:
        nu_g = 0.5 * (gam - 2.0)
        L_tt = (_c_nu_const(gam) * tt) ** (1.0 / (2.0 * nu_g))
        tgt = math.log(rho_dl) - tt + 2.0 * math.log(L_tt)
        if math.log(max(_stable2d_f_exact(1e-3, gam), 1e-300)) <= tgt:
            return None
        lo, hi = -7.0, 15.0
        while math.log(max(_stable2d_f_exact(math.exp(lo), gam), 1e-300)) <= tgt and lo > -14:
            lo -= 2.0
        while math.log(max(_stable2d_f_exact(math.exp(hi), gam), 1e-300)) >= tgt and hi < 25:
            hi += 2.0
        lx = optimize.brentq(lambda l: math.log(max(_stable2d_f_exact(math.exp(l), gam), 1e-300)) - tgt, lo, hi)
        return float(math.exp(lx))

    threshold_cases = [
        ("orig_1e-5", 1e-5),
        ("a10m_300km2", 0.03),
        ("a50m_300km2", 0.75),
        ("a100m_300km2", 3.0),
        ("a100m_1500km2", 15.0),
        ("a250m_300km2", 18.75),
        ("a250m_1500km2", 93.75),
    ]

    # Fixed total M sweep at gamma = 2.50
    thresh_fixed_M = {}
    for label_c, M_val, M0_val in [("France_M2.4e6_M0_1", 2.4e6, 1.0),
                                    ("Paris_M1.15e7_M0_1", 1.15e7, 1.0),
                                    ("Paris_M1.15e7_M0_100", 1.15e7, 100.0)]:
        t_val = math.log(M_val / M0_val)
        cnu = _c_nu_const(2.50)
        Lt = (cnu * t_val) ** 2.0
        rows_t = []
        for cname, rho_cell in threshold_cases:
            rho_dl = rho_cell if cname == "orig_1e-5" else (rho_cell / M0_val)
            x0 = solve_x_stable(t_val, rho_dl, 2.50)
            if x0 is None:
                rows_t.append({"case": cname, "rho_a2_over_M0": rho_dl, "above_peak": True})
                continue
            dt = 0.2
            x1, x2 = solve_x_stable(t_val - dt, rho_dl, 2.50), solve_x_stable(t_val + dt, rho_dl, 2.50)
            L1, L2 = (cnu * (t_val - dt)) ** 2.0, (cnu * (t_val + dt)) ** 2.0
            bM = 2.0 * (math.log(x2 * L2) - math.log(x1 * L1)) / (2.0 * dt)
            F0 = _stable2d_cdf_exact(x0, 2.50)
            F1, F2 = _stable2d_cdf_exact(x1, 2.50), _stable2d_cdf_exact(x2, 2.50)
            bMin = 2.0 * (math.log(x2 * L2) - math.log(x1 * L1)) / (2.0 * dt + math.log(F2 / F1))
            al = _stable2d_local_slope(x0, 2.50)
            q0 = 2.0 * math.pi * x0 * x0 * _stable2d_f_exact(x0, 2.50) / F0
            rows_t.append({
                "case": cname,
                "rho_a2_over_M0": rho_dl,
                "x_star": x0,
                "r_star_over_a": x0 * Lt,
                "F_in": F0,
                "rho_star_over_mean_rho_in": 0.5 * q0,
                "alpha_eff": al,
                "q_boundary": q0,
                "beta_A_total_M": bM,
                "gamma_hat_total_M": (2.0 / bM) * (1.0 + 1.0 / t_val),
                "beta_A_enclosed_M_in": bMin,
                "gamma_hat_enclosed_M_in": (2.0 / bMin) * (1.0 + 1.0 / (t_val + math.log(F0))),
            })
        thresh_fixed_M[label_c] = {"t": t_val, "L_over_a": Lt, "beta_A_asymp_logcorr": (2.0 / 2.50) * (1.0 + 1.0 / t_val), "rows": rows_t}

    # Fixed ENCLOSED city population M_in sweep at gamma = 2.50 (M0 = 1)
    thresh_fixed_Min = {}
    for label_c, Min_tgt in [("France_Min2.4e6", 2.4e6), ("Paris_Min1.15e7", 1.15e7)]:
        cnu = _c_nu_const(2.50)
        rows_m = []
        for cname, rho_dl in threshold_cases:
            def min_res(tt: float) -> float:
                x = solve_x_stable(tt, rho_dl, 2.50)
                if x is None:
                    return -1e9
                return tt + math.log(_stable2d_cdf_exact(x, 2.50)) - math.log(Min_tgt)
            t_lo = math.log(Min_tgt)
            while min_res(t_lo) < -1e6:
                t_lo += 0.5
            t_hi = t_lo + 4.0
            while min_res(t_hi) < 0.0:
                t_hi += 2.0
            t_sol = float(optimize.brentq(min_res, t_lo, t_hi))
            x0 = solve_x_stable(t_sol, rho_dl, 2.50)
            L0 = (cnu * t_sol) ** 2.0
            F0 = _stable2d_cdf_exact(x0, 2.50)
            dt = 0.2
            x1, x2 = solve_x_stable(t_sol - dt, rho_dl, 2.50), solve_x_stable(t_sol + dt, rho_dl, 2.50)
            L1, L2 = (cnu * (t_sol - dt)) ** 2.0, (cnu * (t_sol + dt)) ** 2.0
            F1, F2 = _stable2d_cdf_exact(x1, 2.50), _stable2d_cdf_exact(x2, 2.50)
            bM = 2.0 * (math.log(x2 * L2) - math.log(x1 * L1)) / (2.0 * dt)
            bMin = 2.0 * (math.log(x2 * L2) - math.log(x1 * L1)) / (2.0 * dt + math.log(F2 / F1))
            rows_m.append({
                "case": cname,
                "rho_a2": rho_dl,
                "t_total": t_sol,
                "M_total": math.exp(t_sol),
                "F_in": F0,
                "x_star": x0,
                "r_star_over_a": x0 * L0,
                "alpha_eff": _stable2d_local_slope(x0, 2.50),
                "beta_A_total_M": bM,
                "beta_A_enclosed_M_in": bMin,
            })
        thresh_fixed_Min[label_c] = rows_m

    # Cross-gamma check (gamma = 2.25, 2.50, 2.75, 3.00 at M = 2.4e6, M0 = 1)
    cross_gamma_thresh = {}
    for gam in [2.25, 2.50, 2.75, 3.00]:
        nu_g = 0.5 * (gam - 2.0)
        c_g = _c_nu_const(gam)
        rows_g = []
        for rho_dl in [1e-5, 0.03, 0.75, 3.0, 15.0]:
            x0 = solve_x_stable(t_fr, rho_dl, gam)
            if x0 is None:
                rows_g.append({"rho_a2": rho_dl, "above_peak": True})
                continue
            dt = 0.2
            x1, x2 = solve_x_stable(t_fr - dt, rho_dl, gam), solve_x_stable(t_fr + dt, rho_dl, gam)
            L1 = (c_g * (t_fr - dt)) ** (1.0 / (2.0 * nu_g))
            L2 = (c_g * (t_fr + dt)) ** (1.0 / (2.0 * nu_g))
            F0 = _stable2d_cdf_exact(x0, gam)
            F1, F2 = _stable2d_cdf_exact(x1, gam), _stable2d_cdf_exact(x2, gam)
            bM = 2.0 * (math.log(x2 * L2) - math.log(x1 * L1)) / (2.0 * dt)
            bMin = 2.0 * (math.log(x2 * L2) - math.log(x1 * L1)) / (2.0 * dt + math.log(F2 / F1))
            al = _stable2d_local_slope(x0, gam)
            q0 = 2.0 * math.pi * x0 * x0 * _stable2d_f_exact(x0, gam) / F0
            rows_g.append({
                "rho_a2": rho_dl,
                "x_star": x0,
                "F_in": F0,
                "alpha_eff": al,
                "q_boundary": q0,
                "alpha_plus_q": al + q0,
                "beta_A_total_M": bM,
                "beta_A_enclosed_M_in": bMin,
            })
        cross_gamma_thresh[f"{gam:.2f}"] = {
            "beta_A_asymp_logcorr": (2.0 / gam) * (1.0 + 1.0 / t_fr),
            "lrk_1_over_delta": 1.0 / (0.45 * gam * gam - 1.66 * gam + 2.53),
            "rows": rows_g,
        }

    # 7a-extra: Exact perturbation near gamma=3^- explaining Eq. (5) alpha ~ 2*gamma - 3
    #           and Li et al. Eq. (2) S^(1/3) rescaling collapse check across S = 1e4..1e6.
    eps_g = 1e-3
    fixed_x_pert = []
    for x_p in [4.0, 8.0, 15.0, 30.0]:
        a3_p = _stable2d_local_slope(x_p, 3.0)
        alo_p = _stable2d_local_slope(x_p, 3.0 - eps_g)
        fixed_x_pert.append({
            "x": x_p,
            "alpha_at_3": a3_p,
            "dalpha_dgamma_at_3": float((a3_p - alo_p) / eps_g),
            "analytic_1_plus_4_over_x": float(1.0 + 4.0 / x_p),
        })
    tau_ref = 10.5
    _, ae_225, _ = _lattice_eff_scale(2.25)
    _, ae_250, _ = _lattice_eff_scale(2.50)
    _, ae_275, _ = _lattice_eff_scale(2.75)
    L_225 = ae_225 * (_c_nu_const(2.25) * tau_ref) ** (1.0 / 0.25)
    L_250 = ae_250 * (_c_nu_const(2.50) * tau_ref) ** (1.0 / 0.50)
    L_275 = ae_275 * (_c_nu_const(2.75) * tau_ref) ** (1.0 / 0.75)
    linear_crossover_fits = []
    for r_lin in [50.0, 100.0, 150.0, 200.0, 300.0]:
        vals_l = [_stable2d_local_slope(r_lin / L_225, 2.25),
                  _stable2d_local_slope(r_lin / L_250, 2.50),
                  _stable2d_local_slope(r_lin / L_275, 2.75)]
        m_l, b_l = np.polyfit([2.25, 2.50, 2.75], vals_l, 1)
        linear_crossover_fits.append({
            "r": r_lin,
            "alpha_225": vals_l[0],
            "alpha_250": vals_l[1],
            "alpha_275": vals_l[2],
            "linear_slope_m": float(m_l),
            "linear_intercept_b": float(b_l),
        })
    s13_collapse = {}
    for g_c, ae_c in [(2.25, ae_225), (2.50, ae_250), (2.75, ae_275)]:
        cnu_c = _c_nu_const(g_c)
        d_stars = []
        for S_c in [1e4, 1e5, 1e6]:
            t_c = math.log(S_c)
            L_c = ae_c * (cnu_c * t_c) ** (1.0 / (g_c - 2.0))
            r_c = 1.5 * (S_c ** (1.0 / 3.0))
            D_c = S_c * _stable2d_f_exact(r_c / L_c, g_c) / (L_c * L_c)
            d_stars.append(float(D_c / (S_c ** (1.0 / 3.0))))
        s13_collapse[f"{g_c:.2f}"] = {
            "r_star": 1.5,
            "D_star_S_1e4_1e5_1e6": d_stars,
            "max_over_min_spread": float(max(d_stars) / min(d_stars)),
        }

    # 7b-extra: Exact fourth-order suppression C_1(gamma) = (zeta(3)/2)*(gamma-2)^4 + O((gamma-2)^5)
    #           and 15-city French FUA cross-sectional OLS regression over M in [5e5, 1.15e7].
    zeta3 = float(special.zeta(3.0))
    c1_suppression = []
    for g_c1 in [2.02, 2.05, 2.10, 2.25, 2.50, 2.75, 3.00]:
        nu_c1 = 0.5 * (g_c1 - 2.0)
        B1 = float(-special.gamma(1.0 + nu_c1) * special.rgamma(-nu_c1) * (2.0 ** (2.0 * nu_c1)))
        B2 = float(-0.5 * special.gamma(1.0 + 2.0 * nu_c1) * special.rgamma(-2.0 * nu_c1) * (2.0 ** (4.0 * nu_c1)))
        C1_val = float(2.0 * B1 - (g_c1 - 2.0) * (B2 / B1))
        asymp_c1 = float(0.5 * zeta3 * ((g_c1 - 2.0) ** 4))
        c1_suppression.append({
            "gamma": g_c1,
            "B1": B1,
            "B2": B2,
            "C1_exact": C1_val,
            "C1_fourth_order_asymp": asymp_c1,
            "ratio_exact_to_asymp": float(C1_val / asymp_c1),
            "cancellation_fraction": float(1.0 - C1_val / (2.0 * B1)),
        })

    Ms_fua = np.geomspace(5e5, 1.15e7, 15)
    cnu_25 = _c_nu_const(2.50)
    french_fua_ols = []
    for cname, rho_dl in threshold_cases:
        lnMs_f, lnMins_f, lnAs_f = [], [], []
        for M_f in Ms_fua:
            t_f = math.log(M_f)
            x_f = solve_x_stable(t_f, rho_dl, 2.50)
            if x_f is None:
                continue
            L_f = (cnu_25 * t_f) ** 2.0
            F_f = _stable2d_cdf_exact(x_f, 2.50)
            lnMs_f.append(t_f)
            lnMins_f.append(t_f + math.log(F_f))
            lnAs_f.append(math.log(math.pi) + 2.0 * math.log(x_f * L_f))
        half_f = len(lnMs_f) // 2
        french_fua_ols.append({
            "case": cname,
            "rho_a2": rho_dl,
            "n_crossed_of_15": len(lnMs_f),
            "ols_beta_total_M": float(np.polyfit(lnMs_f, lnAs_f, 1)[0]),
            "ols_beta_total_lo_half": float(np.polyfit(lnMs_f[:half_f + 1], lnAs_f[:half_f + 1], 1)[0]),
            "ols_beta_total_hi_half": float(np.polyfit(lnMs_f[half_f:], lnAs_f[half_f:], 1)[0]),
            "r2_total_M": float(np.corrcoef(lnMs_f, lnAs_f)[0, 1] ** 2),
            "ols_beta_enclosed_M_in": float(np.polyfit(lnMins_f, lnAs_f, 1)[0]),
            "r2_enclosed_M_in": float(np.corrcoef(lnMins_f, lnAs_f)[0, 1] ** 2),
        })

    # 7b-contrast: Parameter-free peak-to-boundary density-contrast bound rho(0)/rho_* = f_nu(0)/f_nu(x_*),
    #              independent of microscopic cutoff a and seed mass M_0 (plus 1 km^2 central disk avg
    #              and finite-a Bessel peak cross-check showing f_nu(0) is a conservative lower bound).
    t_par = math.log(1.15e7)
    contrast_min_5pct = []
    for gam_c in [2.25, 2.50, 2.75, 3.00]:
        nu_c = 0.5 * (gam_c - 2.0)
        f0_c = float(special.gamma(1.0 / nu_c) / (4.0 * math.pi * nu_c))
        # Exact finite-a smooth peak density ratio bessel(0)/stable(0) at Paris t_par
        L_p_c = (_c_nu_const(gam_c) * t_par) ** (1.0 / (gam_c - 2.0))
        def _phat_c(k: float) -> float:
            if k < 1e-12:
                return 1.0
            return float((2.0 ** (1.0 - nu_c)) / special.gamma(nu_c) * (k ** nu_c) * special.kv(nu_c, k))
        bes_p0, _ = integrate.quad(
            lambda k: k * (math.exp(t_par * (_phat_c(k) - 1.0)) - math.exp(-t_par)),
            0.0, 40.0, epsabs=1e-15, epsrel=1e-11, limit=300
        )
        bessel_over_stable_peak = float((bes_p0 / (2.0 * math.pi)) / (f0_c / (L_p_c * L_p_c)))
        rec_g = {"gamma": gam_c, "f_nu_0": f0_c, "bessel_over_stable_peak_Paris": bessel_over_stable_peak}
        for tag_c, M_c in [("France_M2.4e6", 2.4e6), ("Paris_M1.15e7", 1.15e7)]:
            tc = math.log(M_c)
            b_as = (2.0 / gam_c) * (1.0 + 1.0 / tc)
            def _err_c(xv: float) -> float:
                alv = _stable2d_local_slope(xv, gam_c)
                btv = (2.0 / alv) * (1.0 + (alv - 2.0) / ((gam_c - 2.0) * tc))
                return abs(btv - b_as) / b_as - 0.05
            hi_c = 2.0
            while _err_c(hi_c) > 0.0 and hi_c < 1e7:
                hi_c *= 2.0
            x5_c = float(optimize.brentq(_err_c, 0.5 * hi_c, hi_c, xtol=1e-8))
            f5_c = _stable2d_f_exact(x5_c, gam_c)
            c5_c = float(f0_c / f5_c)
            L300 = math.sqrt(M_c * f5_c / 300.0)
            L1500 = math.sqrt(M_c * f5_c / 1500.0)
            r_1km2 = 1.0 / math.sqrt(math.pi)
            rec_g[tag_c] = {
                "x_star_5pct": x5_c,
                "min_contrast_rho0_over_rho_star": c5_c,
                "min_rho0_km2_at_300": float(c5_c * 300.0),
                "min_rho0_km2_at_1500": float(c5_c * 1500.0),
                "central_1km2_avg_at_300": float(M_c * _stable2d_cdf_exact(r_1km2 / L300, gam_c)),
                "central_1km2_avg_at_1500": float(M_c * _stable2d_cdf_exact(r_1km2 / L1500, gam_c)),
            }
        contrast_min_5pct.append(rec_g)

    f0_25 = 6.0 / math.pi
    contrast_sweep_g25 = []
    for c_val in [20.0, 50.0, 100.0, 150.0, 300.0, 1000.0, 10000.0]:
        tgt_f = f0_25 / c_val
        hi_s = 1.0
        while _stable2d_f_exact(hi_s, 2.50) > tgt_f:
            hi_s *= 2.0
        xs = float(optimize.brentq(lambda u: _stable2d_f_exact(u, 2.50) - tgt_f, 1e-3, hi_s, xtol=1e-10))
        als = _stable2d_local_slope(xs, 2.50)
        Fs = _stable2d_cdf_exact(xs, 2.50)
        qs = 2.0 * math.pi * xs * xs * tgt_f / Fs
        bt_p = (2.0 / als) * (1.0 + (als - 2.0) / (0.5 * t_par))
        bi_p = bt_p / (1.0 + (qs / als) * (1.0 - 2.0 / (0.5 * t_par)))
        L_p300 = math.sqrt(1.15e7 * f0_25 / (c_val * 300.0))
        r_p300 = xs * L_p300
        contrast_sweep_g25.append({
            "contrast_rho0_over_rho_star": c_val,
            "x_star": xs,
            "alpha_eff": als,
            "F_in": Fs,
            "beta_A_total_Paris": float(bt_p),
            "beta_A_in_Paris": float(bi_p),
            "Paris_300km2_r_star_km": float(r_p300),
            "Paris_300km2_A_star_km2": float(math.pi * r_p300 * r_p300),
        })

    # Boundary-effect separation at S=1e5 on r in [30, 180]:
    # compare OpenMF (exact Z_j border normalization, N=513) vs Periodic MF (M=512, 2048) vs Infinite 2D stable!
    lrk_boundary_sep = {}
    N_sep = 513
    c_sep = N_sep // 2
    yy_sp, xx_sp = np.ogrid[:N_sep, :N_sep]
    rr_sp = np.sqrt((xx_sp - c_sep) ** 2 + (yy_sp - c_sep) ** 2)
    rmax_sp = N_sep // 2 - 2
    ri_sp = np.floor(rr_sp).astype(np.int64)
    mk_sp = ri_sp <= rmax_sp
    cnt_sp = np.bincount(ri_sp[mk_sp], minlength=rmax_sp + 1)
    rs_180 = np.arange(30, 181, dtype=np.float64)
    for gamma, g_p in [(2.25, 0.1), (2.50, 0.5), (2.75, 1.0)]:
        K_fft_sp, _ = build_kernel_fft(N_sep, gamma)
        denom_sp = conv_field(np.ones((N_sep, N_sep), dtype=np.float64), K_fft_sp)
        w_sp = np.zeros((N_sep, N_sep), dtype=np.float64)
        w_sp[c_sep, c_sep] = 1.0
        te_op = 0.0
        it_op = 0
        while float(w_sp.sum()) < 1e5 and it_op < 2000:
            pot_sp = conv_field(w_sp, K_fft_sp) / denom_sp
            G_sp = g_p / float(pot_sp.max())
            w_sp += pot_sp * G_sp
            te_op += G_sp / (1.0 + G_sp)
            it_op += 1
        D_op = np.bincount(ri_sp[mk_sp], weights=w_sp[mk_sp], minlength=rmax_sp + 1) / np.maximum(cnt_sp, 1)
        D_p512, _, _, te_512, _ = _fourier_lrk_meanfield(512, gamma, g_p, target_S=1e5)
        D_p2048, _, _, te_2048, _ = _fourier_lrk_meanfield(2048, gamma, g_p, target_S=1e5)
        _, ae_sp, _ = _lattice_eff_scale(gamma)
        L_inf_sp = ae_sp * (_c_nu_const(gamma) * te_2048) ** (1.0 / (gamma - 2.0))
        fs_sp = np.array([_stable2d_f_exact(float(r + 0.5) / L_inf_sp, gamma) for r in rs_180])
        sl_inf = float(-np.polyfit(np.log(rs_180 + 0.5), np.log(fs_sp), 1)[0])
        lrk_boundary_sep[f"{gamma:.2f}"] = {
            "Z_200_over_Z_0": float(denom_sp[c_sep, c_sep + 200] / denom_sp[c_sep, c_sep]),
            "tau_eff_open_N513": te_op,
            "tau_eff_periodic_M2048": te_2048,
            "slope_open_N513_30_180": _fit_radial_slope(D_op, 30, 180),
            "slope_periodic_M512_30_180": _fit_radial_slope(D_p512, 30, 180),
            "slope_periodic_M2048_30_180": _fit_radial_slope(D_p2048, 30, 180),
            "slope_infinite_stable_30_180": sl_inf,
        }

    return {
        "singularity_cities_mf_M1024": lrk_mf_1024,
        "singularity_cities_mf_size_conv": lrk_mf_size_conv,
        "singularity_cities_stoch_N257": lrk_stoch_257,
        "singularity_cities_open_inside_outside_N257": lrk_open_inside_outside,
        "singularity_cities_boundary_separation_S1e5": lrk_boundary_sep,
        "singularity_cities_analytic_tangent_g3": fixed_x_pert,
        "singularity_cities_linear_crossover_fits": linear_crossover_fits,
        "singularity_cities_S13_collapse": s13_collapse,
        "threshold_bessel_vs_stable_g25": bessel_vs_stable,
        "threshold_full_bessel_beta_total_rho3": beta_A_total_full_bessel_rho3,
        "threshold_5pct_tail_bounds_g25": tail_5pct_bounds,
        "threshold_fixed_M_g25": thresh_fixed_M,
        "threshold_fixed_Min_g25": thresh_fixed_Min,
        "threshold_cross_gamma_M24e5": cross_gamma_thresh,
        "threshold_C1_fourth_order_cancellation": c1_suppression,
        "threshold_french_fua_ols_g25": french_fua_ols,
        "threshold_density_contrast_parameter_free": {
            "min_contrast_for_5pct_beta_total": contrast_min_5pct,
            "gamma25_Paris_contrast_sweep": contrast_sweep_g25,
        },
    }


def main() -> None:
    t0 = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results = {}

    print("[1/7] Running Experiment 1 (lattice moments & Theorem 1)...")
    t1 = time.time()
    results["exp1"] = run_exp1()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[2/7] Running Experiment 2 (exact PA gravity growth & Yule BRW MC)...")
    t1 = time.time()
    results["exp2"] = run_exp2()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[3/7] Running Experiment 3 (binary Rybski 2013 FFT & MLE recovery)...")
    t1 = time.time()
    results["exp3"] = run_exp3()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[4/7] Running Experiment 4 (Soneira-Peebles, Schlapfer co-vis, MaxEnt & contacts)...")
    t1 = time.time()
    results["exp4"] = run_exp4()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[5/7] Running Experiment 5 (Boucherie Eq. 158-162 & RoL)...")
    t1 = time.time()
    results["exp5"] = run_exp5()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[6/7] Running Experiment 6 (AMM-logit & master comparison)...")
    t1 = time.time()
    results["exp6"] = run_exp6()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[7/7] Running Experiment 7 (Singularity cities crossover & threshold sensitivity)...")
    t1 = time.time()
    results["exp7"] = run_exp7()
    print(f"      done in {time.time() - t1:.2f}s")

    results["runtime_seconds"] = time.time() - t0
    out_path = os.path.join(out_dir, "results_data.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} ({os.path.getsize(out_path)} bytes) in {results['runtime_seconds']:.2f}s")


if __name__ == "__main__":
    main()
