#!/usr/bin/env python3
"""Reproducible numerical verification for PC-007809:
Deriving and relating the distance exponents of urban gravity models.

Single-process execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007809/verify_urban_gravity.py

Outputs:
  submission/PC-007809/results_data.json
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy import integrate, optimize, special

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
    D_p_uk = 2.14
    compat = {
        "D_p_ref": D_p_uk,
        "beta_super_max_3D_window": 2.0 - 2.0 / D_p_uk,
        "D_p_needed_for_Paris_gamma25_beta115": 2.5 / (2.0 - 1.15),
        "nations": {},
    }
    for name, (b, lo, hi) in europe_gdp.items():
        g3_pt = (2.0 - b) * D_p_uk
        g3_hi_beta = (2.0 - hi) * D_p_uk
        g3_lo_beta = (2.0 - lo) * D_p_uk
        compat["nations"][name] = {
            "beta_gdp": b,
            "beta_gdp_ci": [lo, hi],
            "gamma_iii_if_Dp2": (2.0 - b) * 2.0,
            "gamma_iii_if_Dp214": g3_pt,
            "gamma_iii_if_Dp214_ci": [g3_hi_beta, g3_lo_beta],
            "Dp_needed_for_gamma25": 2.5 / (2.0 - b),
            "in_3D_window_gamma_gt_2": g3_pt > 2.0,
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
    """Exact 2D integral I(r) = int_{B(0, R_max) \ (B(0, r_eps) U B(r e1, r_eps))} |z|^-2 |z - r e1|^-2 d^2z.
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

    return {
        "schlapfer_covis_integral": covis_rows,
        "generalized_schlapfer_3D": {
            "D_infra": D_infra,
            "D_p": D_p,
            "beta_pred_gen": beta_pred_gen,
            "beta_pred_Dinfra2": beta_pred_d2,
            "rows": gen_schlapfer_rows,
        },
        "soneira_peebles_D15": {
            "D_p": D_sp,
            "beta_pred_gamma12": 2.0 - 1.2 / D_sp,
            "n_rep": n_rep,
            "rows": sp_rows,
        },
        "maxent_log_cost": maxent_rows,
        "maxent_const_rg_collapse": const_rg_test,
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
            "pa_allom_france_betaA085_M24e5": 2.35 * (1.0 + 1.0 / math.log(2.4e6)),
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


def main() -> None:
    t0 = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results = {}

    print("[1/6] Running Experiment 1 (lattice moments & Theorem 1)...")
    t1 = time.time()
    results["exp1"] = run_exp1()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[2/6] Running Experiment 2 (exact PA gravity growth & Yule BRW MC)...")
    t1 = time.time()
    results["exp2"] = run_exp2()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[3/6] Running Experiment 3 (binary Rybski 2013 FFT & MLE recovery)...")
    t1 = time.time()
    results["exp3"] = run_exp3()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[4/6] Running Experiment 4 (Soneira-Peebles, Schlapfer co-vis, MaxEnt)...")
    t1 = time.time()
    results["exp4"] = run_exp4()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[5/6] Running Experiment 5 (Boucherie Eq. 158-162 & RoL)...")
    t1 = time.time()
    results["exp5"] = run_exp5()
    print(f"      done in {time.time() - t1:.2f}s")

    print("[6/6] Running Experiment 6 (AMM-logit & master comparison)...")
    t1 = time.time()
    results["exp6"] = run_exp6()
    print(f"      done in {time.time() - t1:.2f}s")

    results["runtime_seconds"] = time.time() - t0
    out_path = os.path.join(out_dir, "results_data.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} ({os.path.getsize(out_path)} bytes) in {results['runtime_seconds']:.2f}s")


if __name__ == "__main__":
    main()
