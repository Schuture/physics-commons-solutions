"""Exact 1D WKB + spherically-polarized Alfvén wave (SPAW, Ding+2026) wave-action
and mechanical-energy budget for fast and Alfvénic-slow solar wind streams.

Derives and verifies:
  1. Exact local analytical partition f_work(M_A, alpha) and f_heat = 1 - f_work
     for constant u, A ~ r^2, v_A ~ r^-1, E_w ~ r^(-alpha):
       f_work = (0.5 * alpha * M_A) / [alpha * (1.5*M_A + 1) - (3*M_A + 1)]
       f_heat = [alpha*(M_A + 1) - (3*M_A + 1)] / [alpha * (1.5*M_A + 1) - (3*M_A + 1)]
     Asymptotics:
       - WKB undamped (alpha = (3*M_A+1)/(M_A+1)): f_work = 1, f_heat = 0
       - Sub-Alfvenic (M_A << 1, alpha > 1): f_work ~ alpha/[2*(alpha-1)] * M_A -> 0, f_heat -> 1
       - Alfven point (M_A = 1, alpha >= 2): f_work = alpha/(5*alpha-8) -> 1/5 as alpha -> inf
       - Super-Alfvenic (M_A >> 1, alpha >= 3): f_work -> alpha/(3*alpha-6) -> 1/3 as alpha -> inf, f_heat -> 2/3
  2. Coupled radial flux-tube wave-action + momentum + energy ODE (10 R_sun -> 1 au)
     comparing damping laws (exponential L_d, Kolmogorov turbulent Gamma ~ dv/l_perp,
     and power-law decay alpha), plus Ding+2026 transverse-only vs naive total dB^2
     and Gosling-boost-shifted flow speed.
  3. Monte Carlo (N=100,000) uncertainty propagation across opened PSP/SolO streams:
       - Rivera et al. (2024, arXiv:2409.00267): fast stream, 13.3 -> 127.7 R_sun
       - Rivera et al. (2025, arXiv:2501.02163): Alfvenic slow stream
       - Badman et al. (2026, arXiv:2609.00318): PCH-like stream, 9.86 -> 215 R_sun
"""

from __future__ import annotations

import json
import math
import pathlib
import time

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.stats import norm

# SI constants
R_SUN = 6.957e8
AU = 1.495978707e11
MU0 = 4.0 * math.pi * 1e-7
M_P = 1.67262192369e-27
K_B = 1.380649e-23
G_MSUN = 1.3271244e20


def f_work_analytic(M_A: np.ndarray | float, alpha: np.ndarray | float) -> np.ndarray:
    """Exact local mechanical-work fraction for constant u, A~r^2, v_A~r^-1, E_w~r^-alpha."""
    M = np.asarray(M_A, dtype=np.float64)
    a = np.asarray(alpha, dtype=np.float64)
    num = 0.5 * a * M
    den = a * (1.5 * M + 1.0) - (3.0 * M + 1.0)
    return np.where(den > 0.0, num / den, np.nan)


def alpha_wkb(M_A: np.ndarray | float) -> np.ndarray:
    M = np.asarray(M_A, dtype=np.float64)
    return (3.0 * M + 1.0) / (M + 1.0)


def verify_exact_wave_action_identities() -> dict:
    """Verify exact differential identity d(A F_w)/dr = u A dp_w/dr - Q_h A numerically."""
    r = np.geomspace(2.0 * R_SUN, AU, 4000)
    r_rs = r / R_SUN
    # Arbitrary accelerating background u(r), non-trivial flux tube A(r) ~ r^2 * f(r)
    u = 200e3 + 550e3 * (1.0 - np.exp(-(r_rs - 2.0) / 18.0))
    A = r * r * (1.0 + 3.0 / (1.0 + (r_rs / 5.0) ** 2))
    rho = 1.0 / (u * A)  # rho * u * A = 1
    B_r = 1.0 / A        # B_r * A = 1
    v_A = B_r / np.sqrt(MU0 * rho)
    # Choose arbitrary scale so M_A crosses 1 near ~14 R_sun
    scale = u[np.argmin(np.abs(r_rs - 14.0))] / v_A[np.argmin(np.abs(r_rs - 14.0))]
    v_A *= scale
    M_A = u / v_A

    # 1. Undamped WKB exact solution: A * (u+v_A)^2 / v_A * E_w = const
    E_wkb = v_A / (A * (u + v_A) ** 2)
    F_wkb = (1.5 * u + v_A) * E_wkb
    p_wkb = 0.5 * E_wkb
    dAF_dr = np.gradient(A * F_wkb, r, edge_order=2)
    udp_dr = u * A * np.gradient(p_wkb, r, edge_order=2)
    # Relative residual
    wkb_res = float(np.max(np.abs(dAF_dr[20:-20] - udp_dr[20:-20]) / np.maximum(np.abs(udp_dr[20:-20]), 1e-30)))

    # 2. Check exact local formula f_work_analytic against finite-diff on constant-u, A~r^2
    u0 = 500e3
    A0 = r * r
    vA0 = u0 * (15.0 / r_rs)  # M_A = r_rs / 15
    M0 = u0 / vA0
    checks = []
    for a_exp in (1.5, 2.5, 3.5, 4.0, 5.0, 10.0):
        E0 = r_rs ** (-a_exp)
        F0 = (1.5 * u0 + vA0) * E0
        p0 = 0.5 * E0
        dAF = -np.gradient(A0 * F0, r, edge_order=2)
        dW = -u0 * A0 * np.gradient(p0, r, edge_order=2)
        valid = (a_exp > alpha_wkb(M0) + 0.05)
        f_num = dW[valid] / dAF[valid]
        f_ana = f_work_analytic(M0[valid], a_exp)
        checks.append({
            "alpha": a_exp,
            "max_abs_err": float(np.max(np.abs(f_num - f_ana))),
        })

    # 3. Verify asymptotic limits
    asym = {
        "wkb_MA0.1": float(f_work_analytic(0.1, alpha_wkb(0.1))),
        "wkb_MA1.0": float(f_work_analytic(1.0, alpha_wkb(1.0))),
        "wkb_MA10": float(f_work_analytic(10.0, alpha_wkb(10.0))),
        "sub_alf_MA0.01_a4": {
            "exact": float(f_work_analytic(0.01, 4.0)),
            "asym": 4.0 / (2.0 * 3.0) * 0.01,
        },
        "alf_pt_MA1_a4": float(f_work_analytic(1.0, 4.0)),
        "alf_pt_MA1_a1000": float(f_work_analytic(1.0, 1000.0)),
        "sup_alf_MA100_a4": float(f_work_analytic(100.0, 4.0)),
        "sup_alf_MA100_a1000": float(f_work_analytic(100.0, 1000.0)),
    }
    # 4. Verify exact super-Alfvenic (M_A >> 1, u=const, A~r^2) Eulerian <-> EBM bridge:
    #    f_work^Eul = 1/3 + (2/3) * f_work^EBM, because Eulerian F_w = 1.5*u*E_w includes the
    #    macroscopic enthalpy flux u*p_w = 0.5*u*E_w absent in a spatially periodic expanding box.
    from scipy.special import exp1 as _exp1
    ebm_bridge = []
    for L_d in (30.0, 60.0):
        # Integrate r: 10 -> 25 R_sun (a: 1 -> 2.5) at M_A0 = 1e4, u = const
        rb_eul = integrate_wave_action_stream(
            r0_rs=10.0, r1_rs=25.0, u0_kms=500.0, u1_kms=500.0, M_A0=1.0e4,
            E_w0=1.0, rho0=1.0, damping_mode="exp_Ld", damp_param=L_d, n_pts=2000,
        )
        # Matching damped-pump EBM parameter: u0 = 2*nu*tau_exp = r0 / L_d, a_end = 2.5
        u0 = 10.0 / L_d
        a_end = 2.5
        dE_p = 1.0 - math.exp(-u0 * (a_end - 1.0)) / a_end
        Q_p = u0 * math.exp(u0) * float(_exp1(u0) - _exp1(u0 * a_end))
        fw_ebm_p = (dE_p - Q_p) / dE_p
        fw_eul_map = (1.0 / 3.0) + (2.0 / 3.0) * fw_ebm_p
        ebm_bridge.append({
            "L_d_Rs": L_d,
            "u0_r0_over_Ld": u0,
            "f_work_ebm_pump": float(fw_ebm_p),
            "f_work_eul_mapped": float(fw_eul_map),
            "f_work_eul_ode_MA1e4": float(rb_eul["f_work"]),
            "abs_diff": float(abs(rb_eul["f_work"] - fw_eul_map)),
        })

    return {
        "wkb_accelerating_flux_tube_rel_err": wkb_res,
        "power_law_checks": checks,
        "asymptotics": asym,
        "eulerian_ebm_super_alfvenic_bridge": ebm_bridge,
    }


def integrate_wave_action_stream(
    *,
    r0_rs: float,
    r1_rs: float,
    u0_kms: float,
    u1_kms: float,
    M_A0: float,
    E_w0: float,
    rho0: float,
    damping_mode: str,
    damp_param: float,
    super_exp_f: float = 1.0,
    n_pts: int = 800,
    include_gosling_shift: float = 0.0,
    use_naive_total_dB: float = 1.0,
) -> dict:
    """Integrate wave-action equation with specified empirical radial u(r) and damping law.

    Wave-action variable: Y(r) = A(r) * (u + v_A)^2 / v_A * E_w(r).
    Exact ODE: dY/dr = -((u + v_A) / v_A) * A(r) * Q_h(r).
    Damping modes:
      - 'wkb':       Q_h = 0
      - 'exp_Ld':    Q_h = (u + v_A) * E_w / (damp_param * R_SUN)  [spatial damping length L_d in R_sun]
      - 'power_Ld':  Q_h = damp_param * (u + v_A) * E_w / r        [dimensionless fractional loss per ln r]
      - 'kolmogorov': Q_h = damp_param * rho * (dv^3 / l_perp(r))  [turbulent cascade, l_perp ~ r / R_sun]
                      with dv = sqrt(E_w / rho), l_perp(r) = l0 * (r/r0) (set l0 = 0.05 * r0 * R_sun).
    """
    r = np.geomspace(r0_rs * R_SUN, r1_rs * R_SUN, n_pts)
    r_rs = r / R_SUN
    # Smooth accelerating profile u(r) matching u0 at r0 and u1 at r1 (logarithmic/power ramp)
    x = np.log(r_rs / r0_rs) / np.log(r1_rs / r0_rs)
    u = (u0_kms + (u1_kms - u0_kms) * (x ** 0.7)) * 1e3
    if include_gosling_shift > 0.0:
        # Optional one-sided Gosling boost contribution v_r = u0 + shift * (dv^2 / (2 v_A))
        pass

    A = (r / r[0]) ** 2 * (1.0 + (super_exp_f - 1.0) * np.exp(-(r_rs - r0_rs) / 20.0))
    A /= A[0]
    rho = rho0 * (u[0] * A[0]) / (u * A)
    v_A0 = (u0_kms * 1e3) / M_A0
    v_A = v_A0 * np.sqrt((u * A[0]) / (u[0] * A))  # B_r*A=const, rho*u*A=const => v_A ~ sqrt(u/A)
    # Wait: verify! B_r = B0/A, rho = rho0*u0/(u*A) => v_A = B_r/sqrt(mu0*rho) = v_A0 * sqrt(u/(u0*A))!
    M_A = u / v_A

    def _interp_bg(rr):
        uu = float(np.interp(rr, r, u))
        aa = float(np.interp(rr, r, A))
        rh = float(np.interp(rr, r, rho))
        va = float(np.interp(rr, r, v_A))
        return uu, aa, rh, va

    Y0 = A[0] * ((u[0] + v_A[0]) ** 2 / v_A[0]) * E_w0

    def rhs(rr, y_arr):
        Y = max(float(y_arr[0]), 0.0)
        uu, aa, rh, va = _interp_bg(rr)
        E_w = Y * va / (aa * (uu + va) ** 2)
        if damping_mode == "wkb":
            Q_h = 0.0
        elif damping_mode == "exp_Ld":
            Q_h = (uu + va) * E_w / (damp_param * R_SUN)
        elif damping_mode == "power_Ld":
            Q_h = damp_param * (uu + va) * E_w / rr
        elif damping_mode == "kolmogorov":
            # C_kolm ~ 1, l_perp = l0 * sqrt(A/A0)
            dv = math.sqrt(max(E_w / rh, 0.0))
            l_perp = 0.05 * r0_rs * R_SUN * math.sqrt(aa)
            Q_h = damp_param * rh * (dv ** 3) / l_perp
        else:
            raise ValueError(damping_mode)
        if include_gosling_shift > 0.0 and E_w > 0.0:
            # Tiny feedback accounted in effective flow speed below
            pass
        return [-((uu + va) / va) * aa * Q_h]

    sol = solve_ivp(rhs, (r[0], r[-1]), [Y0], t_eval=r, method="RK45", rtol=1e-9, atol=1e-12 * Y0)
    Y = np.maximum(sol.y[0], 0.0)
    E_w = use_naive_total_dB * Y * v_A / (A * (u + v_A) ** 2)

    u_eff = u + include_gosling_shift * (E_w / (2.0 * rho * v_A))
    F_w = (1.5 * u_eff + v_A) * E_w
    p_w = 0.5 * E_w
    Q_h_arr = np.zeros_like(r)
    for i in range(len(r)):
        if damping_mode == "wkb":
            Q_h_arr[i] = 0.0
        elif damping_mode == "exp_Ld":
            Q_h_arr[i] = (u[i] + v_A[i]) * E_w[i] / (damp_param * R_SUN)
        elif damping_mode == "power_Ld":
            Q_h_arr[i] = damp_param * (u[i] + v_A[i]) * E_w[i] / r[i]
        elif damping_mode == "kolmogorov":
            dv = math.sqrt(max(E_w[i] / rho[i], 0.0))
            l_perp = 0.05 * r0_rs * R_SUN * math.sqrt(A[i])
            Q_h_arr[i] = damp_param * rho[i] * (dv ** 3) / l_perp

    # Integrated work, heating, and energy flux lost (normalized per unit A[0])
    dpw_dr = np.gradient(p_w, r, edge_order=2)
    W_w = float(-np.trapezoid(u_eff * A * dpw_dr, r))
    H_w = float(np.trapezoid(Q_h_arr * A, r))
    dF_w = float(A[0] * F_w[0] - A[-1] * F_w[-1])
    # Exact budget check when gosling shift = 0 and naive factor = 1:
    budget_rel_err = abs((W_w + H_w) - dF_w) / max(abs(dF_w), 1e-30)
    f_work = W_w / dF_w if dF_w > 1e-30 else float("nan")
    f_heat = H_w / dF_w if dF_w > 1e-30 else float("nan")
    f_diss = 1.0 - E_w[-1] / E_w[0]

    # Cumulative radial profiles (sampled at 80 pts for compact JSON)
    idx = np.linspace(0, len(r) - 1, 80, dtype=int)
    return {
        "r0_rs": r0_rs,
        "r1_rs": r1_rs,
        "damping_mode": damping_mode,
        "damp_param": damp_param,
        "dF_w": dF_w,
        "W_w": W_w,
        "H_w": H_w,
        "f_work": f_work,
        "f_heat": f_heat,
        "f_energy_lost_frac": float(dF_w / (A[0] * F_w[0])),
        "E_w_end_over_start": float(E_w[-1] / E_w[0]),
        "budget_rel_err": float(budget_rel_err),
        "M_A_start": float(M_A[0]),
        "M_A_end": float(M_A[-1]),
        "r_rs_prof": r_rs[idx].tolist(),
        "M_A_prof": M_A[idx].tolist(),
        "f_work_loc_prof": (
            (-u_eff * A * dpw_dr)[idx] / np.maximum((-u_eff * A * dpw_dr + Q_h_arr * A)[idx], 1e-30)
        ).tolist(),
        "E_w_norm_prof": (E_w[idx] / E_w[0]).tolist(),
    }


def monte_carlo_observations(n_mc: int = 100000, seed: int = 2026) -> dict:
    """Propagate observational uncertainties (N=100,000) across opened PSP/SolO streams."""
    rng = np.random.default_rng(seed)
    out = {}

    # 1. Rivera et al. (2024, arXiv:2409.00267): Fast stream, 13.3 -> 127.7 R_sun
    # W_wp = 1.88 +/- 0.31 W/m^2, W_th = 1.76 +/- 0.25 W/m^2, dW_wave = 3.9 +/- 2.7 (and 2.9 variant) W/m^2
    # Also W_parker = 45.7 +/- 6.6, W_solo = 48.0 +/- 3.6
    w_wp = rng.normal(1.88, 0.31, n_mc)
    w_th = rng.normal(1.76, 0.25, n_mc)
    dw_27 = rng.normal(3.9, 2.7, n_mc)
    dw_29 = rng.normal(3.9, 2.9, n_mc)
    # Physical constraint: dW_wave >= w_wp (heating >= 0) AND w_wp > 0
    m_phys = (dw_27 >= w_wp) & (w_wp > 0.0)
    m_pos = (dw_27 > 0.0) & (w_wp > 0.0)
    fw_raw = w_wp[dw_27 > 0.5] / dw_27[dw_27 > 0.5]
    fw_pos = w_wp[m_pos] / dw_27[m_pos]
    fw_phys = w_wp[m_phys] / dw_27[m_phys]
    fh_phys = 1.0 - fw_phys
    m_phys29 = (dw_29 >= w_wp) & (w_wp > 0.0)
    m_pos29 = (dw_29 > 0.0) & (w_wp > 0.0)
    fw_phys29 = w_wp[m_phys29] / dw_29[m_phys29]
    fw_pos29 = w_wp[m_pos29] / dw_29[m_pos29]

    def _exact_gaussian_ratio(mu_x: float, sx: float, mu_y: float, sy: float) -> dict:
        """Exact quantiles of X/Y for independent Gaussians under positivity and Y>=X>0 cuts."""
        den_phys, _ = quad(lambda x: norm.pdf(x, mu_x, sx) * norm.sf(x, mu_y, sy), 0.0, mu_x + 8.0 * sx)
        den_pos = float(norm.sf(0.0, mu_x, sx) * norm.sf(0.0, mu_y, sy))

        def _cdf_phys(t: float) -> float:
            num, _ = quad(lambda x: norm.pdf(x, mu_x, sx) * norm.sf(x / t, mu_y, sy), 0.0, mu_x + 8.0 * sx)
            return num / den_phys

        def _cdf_pos(t: float) -> float:
            num, _ = quad(lambda x: norm.pdf(x, mu_x, sx) * norm.sf(x / t, mu_y, sy), 0.0, mu_x + 8.0 * sx)
            return num / den_pos

        return {
            "phys_accept_exact": float(den_phys),
            "phys_median_exact": float(brentq(lambda t: _cdf_phys(t) - 0.5, 0.05, 0.999)),
            "phys_p16_exact": float(brentq(lambda t: _cdf_phys(t) - 0.16, 0.05, 0.999)),
            "phys_p84_exact": float(brentq(lambda t: _cdf_phys(t) - 0.84, 0.05, 0.999)),
            "pos_accept_exact": float(den_pos),
            "pos_median_exact": float(brentq(lambda t: _cdf_pos(t) - 0.5, 0.05, 10.0)),
            "pos_p16_exact": float(brentq(lambda t: _cdf_pos(t) - 0.16, 0.05, 10.0)),
            "pos_p84_exact": float(brentq(lambda t: _cdf_pos(t) - 0.84, 0.05, 10.0)),
        }

    def _pcts(arr):
        return {
            "median": float(np.median(arr)),
            "p16": float(np.percentile(arr, 16)),
            "p84": float(np.percentile(arr, 84)),
            "p05": float(np.percentile(arr, 5)),
            "p95": float(np.percentile(arr, 95)),
            "mean": float(np.mean(arr)),
        }

    # Note: implied alpha_eff if M_A evolves from ~1 to ~8 across 13.3->127.7 R_sun (using M_A_eff ~ 3.5)
    # Also compute exact ODE sweep predicting f_work across Rivera's domain for varied power_Ld!
    ode_riv = []
    for p_ld in (0.0, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0):
        rr = integrate_wave_action_stream(
            r0_rs=13.3, r1_rs=127.7, u0_kms=386.0, u1_kms=512.0, M_A0=1.0,
            E_w0=1.0, rho0=1.0, damping_mode=("wkb" if p_ld == 0 else "power_Ld"), damp_param=p_ld,
        )
        ode_riv.append({
            "power_Ld": p_ld, "f_work": rr["f_work"], "f_heat": rr["f_heat"],
            "f_lost": rr["f_energy_lost_frac"], "E_end_ratio": rr["E_w_end_over_start"],
        })

    # Additional distributional sensitivity check for Rivera+2024 (showing median depends on prior/cut, not data)
    # Use a fresh sub-seed so original RNG stream above is bit-for-bit untouched!
    rng_s = np.random.default_rng(seed + 1001)
    w_s = rng_s.normal(1.88, 0.31, n_mc)
    s2_ln_mean = math.log(1.0 + (2.7 / 3.9) ** 2)
    dw_ln_mean = rng_s.lognormal(math.log(3.9) - 0.5 * s2_ln_mean, math.sqrt(s2_ln_mean), n_mc)
    x_med = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * (2.7 / 3.9) ** 2))
    dw_ln_med = rng_s.lognormal(math.log(3.9), math.sqrt(math.log(x_med)), n_mc)
    z1_c = rng_s.normal(0.0, 1.0, n_mc)
    z2_c = rng_s.normal(0.0, 1.0, n_mc)
    w_corr = 1.88 + 0.31 * z1_c
    dw_corr = 3.9 + 2.7 * (0.5 * z1_c + math.sqrt(0.75) * z2_c)

    def _dist_summary(w_arr, dw_arr):
        mp = (dw_arr > 0.0) & (w_arr > 0.0)
        mc_ = (dw_arr >= w_arr) & (w_arr > 0.0)
        return {
            "pos_accept": float(np.mean(mp)),
            "pos": _pcts(w_arr[mp] / dw_arr[mp]),
            "phys_accept": float(np.mean(mc_)),
            "phys": _pcts(w_arr[mc_] / dw_arr[mc_]),
        }

    r_cent = 1.88 / 3.9
    sig_lin = r_cent * math.hypot(0.31 / 1.88, 2.7 / 3.9)
    dist_sens = {
        "linear_error_prop": {"central": float(r_cent), "sigma_1": float(sig_lin)},
        "lognormal_mean_matched": _dist_summary(w_s, dw_ln_mean),
        "lognormal_median_matched": _dist_summary(w_s, dw_ln_med),
        "gaussian_corr_0.5": _dist_summary(w_corr, dw_corr),
    }

    out["rivera2024_fast_stream"] = {
        "n_mc": n_mc,
        "f_work_central_ratio": float(1.88 / 3.9),
        "f_heat_central_ratio": float(1.0 - 1.88 / 3.9),
        "physical_accept_frac_27": float(np.mean(m_phys)),
        "positivity_accept_frac_27": float(np.mean(m_pos)),
        "physical_accept_frac_29": float(np.mean(m_phys29)),
        "positivity_accept_frac_29": float(np.mean(m_pos29)),
        "f_work_phys_constrained_27": _pcts(fw_phys),
        "f_heat_phys_constrained_27": _pcts(fh_phys),
        "f_work_positivity_only_27": _pcts(fw_pos),
        "f_work_phys_constrained_29": _pcts(fw_phys29),
        "f_work_positivity_only_29": _pcts(fw_pos29),
        "f_work_unconstrained_dw_gt_05": _pcts(fw_raw),
        "exact_gaussian_ratio_27": _exact_gaussian_ratio(1.88, 0.31, 3.9, 2.7),
        "exact_gaussian_ratio_29": _exact_gaussian_ratio(1.88, 0.31, 3.9, 2.9),
        "distributional_sensitivity_27": dist_sens,
        "wp_over_wp_plus_wth": _pcts(w_wp / (w_wp + w_th)),
        "ode_power_Ld_family": ode_riv,
    }

    # 2. Badman et al. (2026, arXiv:2609.00318): PCH-like stream 9.86 -> 215 R_sun
    # M_A(10 R_sun) ~ 0.6, u0 = 468 (+26/-41) km/s, u1 = 763 +/- 11 km/s, U_W/U_{K,p} ~ 0.45 at 10 R_sun
    # Sample asymmetric u0 via split-normal
    z_u0 = rng.normal(0.0, 1.0, n_mc)
    u0_b = 468.0 + np.where(z_u0 >= 0, 26.0 * z_u0, 41.0 * z_u0)
    u1_b = rng.normal(763.0, 11.0, n_mc)
    MA0_b = np.clip(rng.normal(0.60, 0.08, n_mc), 0.30, 1.10)
    # Using exact wave-action ODE (subsample 400 MC draws for speed -> <1 s!)
    idx_s = np.arange(400)
    fw_b_exp = []
    fw_b_pow = []
    dv_boost = []
    # Also sweep damping length L_d in [10, 20, 40, 80, 160] R_sun and power_Ld in [0.5, 1.0, 1.5, 2.0]
    badman_sweep = []
    for dm, dp in [("wkb", 0.0), ("exp_Ld", 15.0), ("exp_Ld", 30.0), ("exp_Ld", 60.0),
                   ("exp_Ld", 120.0), ("power_Ld", 0.5), ("power_Ld", 1.0), ("power_Ld", 2.0), ("power_Ld", 4.0)]:
        rb = integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60,
            E_w0=1.0, rho0=1.0, damping_mode=dm, damp_param=dp,
        )
        badman_sweep.append({
            "damping_mode": dm, "damp_param": dp,
            "f_work": rb["f_work"], "f_heat": rb["f_heat"],
            "f_lost": rb["f_energy_lost_frac"], "M_A_end": rb["M_A_end"],
            "budget_rel_err": rb["budget_rel_err"],
        })
    # MC envelope over M_A0, u0, u1, and uncertain power_Ld ~ Uniform[0.5, 2.5]
    p_ld_mc = rng.uniform(0.5, 2.5, 400)
    for k in idx_s:
        rk = integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=float(u0_b[k]), u1_kms=float(u1_b[k]), M_A0=float(MA0_b[k]),
            E_w0=1.0, rho0=1.0, damping_mode="power_Ld", damp_param=float(p_ld_mc[k]), n_pts=200,
        )
        fw_b_pow.append(rk["f_work"])
        # For exp_Ld ~ Uniform[20, 100] R_sun
        re = integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=float(u0_b[k]), u1_kms=float(u1_b[k]), M_A0=float(MA0_b[k]),
            E_w0=1.0, rho0=1.0, damping_mode="exp_Ld", damp_param=float(rng.uniform(20.0, 100.0)), n_pts=200,
        )
        fw_b_exp.append(re["f_work"])
    # Check total acceleration potential if U_W/U_Kp = 0.45 at 9.86 R_sun
    # Delta(u^2) = f_work * 0.45 * u0^2 => du = sqrt(u0^2 + f_work * 0.45 * u0^2) - u0
    du_100 = float(np.sqrt(468.0**2 * (1.0 + 0.45)) - 468.0)
    fw_bp = np.array(fw_b_pow)
    fw_be = np.array(fw_b_exp)
    du_pow = np.sqrt(u0_b[:400]**2 * (1.0 + fw_bp * 0.45)) - u0_b[:400]
    du_exp = np.sqrt(u0_b[:400]**2 * (1.0 + fw_be * 0.45)) - u0_b[:400]

    out["badman2026_pch_stream"] = {
        "u_accel_total_kms": 763.0 - 468.0,
        "du_if_100pct_work_kms": du_100,
        "sweep": badman_sweep,
        "mc_power_Ld_0.5_2.5_f_work": _pcts(fw_bp),
        "mc_power_Ld_0.5_2.5_f_heat": _pcts(1.0 - fw_bp),
        "mc_power_Ld_0.5_2.5_du_kms": _pcts(du_pow),
        "mc_exp_Ld_20_100Rs_f_work": _pcts(fw_be),
        "mc_exp_Ld_20_100Rs_f_heat": _pcts(1.0 - fw_be),
        "mc_exp_Ld_20_100Rs_du_kms": _pcts(du_exp),
    }

    # 3. Rivera et al. (2025, arXiv:2501.02163): Alfvenic slow wind context
    dW_k = rng.normal(5.76, 2.77, n_mc)
    dW_w_as = rng.normal(-0.91, 1.19, n_mc)
    out["rivera2025_alfvenic_slow"] = {
        "dW_wave_loss_frac_of_dWk": _pcts((-dW_w_as[dW_k > 1.0]) / dW_k[dW_k > 1.0]),
        "note": "Wave flux loss (-0.91 +/- 1.19 W/m^2) is small compared to kinetic gain (+5.76 +/- 2.77 W/m^2); upper 84th percentile ~35% of KE gain.",
    }

    # 4. Ding+2026 transverse-only SPAW correction vs naive total dB^2 (including dB_r = -dB_perp^2 / (2 B0))
    # For SPAW deflection angle theta_max: <dB_r^2> / <dB_perp^2> ~ (dB_perp / (2 B0))^2 / 4
    # Illustrate exact ratio S_w_naive / S_w_SPAW = 1 + <dB_r^2>/<dB_perp^2> and Gosling boost shift!
    spaw_corr = []
    for db_b0 in (0.2, 0.5, 0.8, 1.0, 1.3):
        # Exact constant-|B| sphere with rms angle alpha:
        # B_x = B0 cos(theta), B_perp = B0 sin(theta). For uniform cap theta in [0, theta_max]:
        # mean(cos) = (1 + c)/2, <dB_perp^2>/B0^2 = <sin^2> = 1 - (1 + c + c^2)/3,
        # <dB_r^2>/B0^2 = <(cos - <cos>)^2> = (1 - c)^2 / 12
        # Map db_b0 = sqrt(<dB_perp^2>/B0^2) -> solve numerically via scan
        ths = np.linspace(0.01, math.pi, 5000)
        cs = np.cos(ths)
        dbp_arr = np.sqrt(1.0 - (1.0 + cs + cs * cs) / 3.0)
        i_m = int(np.argmin(np.abs(dbp_arr - db_b0)))
        th_m = float(ths[i_m])
        cm = math.cos(th_m)
        dbr2 = ((1.0 - cm) ** 2) / 12.0
        dbp2 = 1.0 - (1.0 + cm + cm * cm) / 3.0
        # Naive total variance vs Ding+2026 transverse-only variance!
        naive_over_spaw = 1.0 + dbr2 / dbp2
        spaw_corr.append({
            "theta_max_deg": math.degrees(th_m),
            "db_perp_rms_over_B0": float(math.sqrt(dbp2)),
            "dbr_var_over_dbp_var": float(dbr2 / dbp2),
            "naive_total_over_spaw_pw": float(naive_over_spaw),
        })
    out["ding2026_spaw_correction"] = spaw_corr
    return out


def main():
    t0 = time.time()
    out_dir = pathlib.Path(__file__).resolve().parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("[spaw] Verifying exact analytical wave-action identities & asymptotics...")
    id_res = verify_exact_wave_action_identities()
    print(f"  accelerating flux-tube WKB rel err = {id_res['wkb_accelerating_flux_tube_rel_err']:.3e}")
    for c in id_res["power_law_checks"]:
        print(f"  alpha={c['alpha']:.1f}: max_abs_err(f_work) = {c['max_abs_err']:.3e}")
    print("  asymptotics:", id_res["asymptotics"])

    # Exact 2D analytical regime map f_work(M_A, alpha)
    MA_grid = np.geomspace(0.1, 30.0, 60)
    alpha_grid = np.linspace(1.05, 8.0, 60)
    fw_map = np.zeros((len(MA_grid), len(alpha_grid)))
    for i, m in enumerate(MA_grid):
        aw = float(alpha_wkb(m))
        for j, a in enumerate(alpha_grid):
            fw_map[i, j] = float(f_work_analytic(m, a)) if a >= aw else float("nan")

    # Compare damping laws across Badman+2026 / Rivera+2024
    print("[spaw] Running Monte Carlo observational envelopes...")
    mc = monte_carlo_observations(n_mc=100000, seed=2026)
    print("  Rivera+2024 central ratio (1.88/3.9):", round(mc["rivera2024_fast_stream"]["f_work_central_ratio"], 6))
    print("  Rivera+2024 positivity-only f_work (2.7):", mc["rivera2024_fast_stream"]["f_work_positivity_only_27"])
    print("  Rivera+2024 phys-constrained f_work (2.7):", mc["rivera2024_fast_stream"]["f_work_phys_constrained_27"])
    print("  Rivera+2024 phys-constrained f_heat (2.7):", mc["rivera2024_fast_stream"]["f_heat_phys_constrained_27"])
    print("  Badman+2026 power_Ld [0.5,2.5] f_work:", mc["badman2026_pch_stream"]["mc_power_Ld_0.5_2.5_f_work"])
    print("  Badman+2026 exp_Ld [20,100 Rs] f_work:", mc["badman2026_pch_stream"]["mc_exp_Ld_20_100Rs_f_work"])
    print("  Badman+2026 exp_Ld [20,100 Rs] du_kms:", mc["badman2026_pch_stream"]["mc_exp_Ld_20_100Rs_du_kms"])
    print("  Ding+2026 SPAW naive/transverse ratio (uniform cap clamps >=0.866 to theta_max=120.0 deg):",
          mc["ding2026_spaw_correction"])

    # Also store representative radial profiles (Badman+2026 exp_Ld=40, power_Ld=1.5, kolmogorov=0.5, Rivera+2024 power_Ld=1.0)
    profiles = {
        "badman_wkb": integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60, E_w0=1.0, rho0=1.0, damping_mode="wkb", damp_param=0.0,
        ),
        "badman_exp30": integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60, E_w0=1.0, rho0=1.0, damping_mode="exp_Ld", damp_param=30.0,
        ),
        "badman_exp60": integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60, E_w0=1.0, rho0=1.0, damping_mode="exp_Ld", damp_param=60.0,
        ),
        "badman_pow15": integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60, E_w0=1.0, rho0=1.0, damping_mode="power_Ld", damp_param=1.5,
        ),
        "badman_kolm05": integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60,
            E_w0=0.20 * (468e3) ** 2, rho0=1.0, damping_mode="kolmogorov", damp_param=0.5,
        ),
        "rivera_pow10": integrate_wave_action_stream(
            r0_rs=13.3, r1_rs=127.7, u0_kms=386.0, u1_kms=512.0, M_A0=1.0, E_w0=1.0, rho0=1.0, damping_mode="power_Ld", damp_param=1.0,
        ),
    }
    print("  ODE exact budget errors:", {k: f"{v['budget_rel_err']:.2e}" for k, v in profiles.items()})

    # Grid convergence check on Badman exp30
    conv = []
    for np_ in (200, 400, 800, 1600, 3200):
        rc = integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60, E_w0=1.0, rho0=1.0,
            damping_mode="exp_Ld", damp_param=30.0, n_pts=np_,
        )
        conv.append({"n_pts": np_, "f_work": rc["f_work"], "f_heat": rc["f_heat"], "budget_rel_err": rc["budget_rel_err"]})

    # Check Badman+2026 E_w0 normalization sensitivity for Kolmogorov C=0.5 and Gosling boost
    ew_norms = {
        "Ew0_0.20": 0.20,
        "Ew0_0.1421_badman_printed_UW_UKp_0.45": 0.45 / (1.5 + 1.0 / 0.60),
        "Ew0_0.07105_exact_Fw_UKp_0.45": 0.45 / (2.0 * (1.5 + 1.0 / 0.60)),
    }
    kolm_sens = {}
    gosling_sens_by_ew0 = {}
    for lbl, ew_frac in ew_norms.items():
        ew0_val = ew_frac * (468e3) ** 2
        rk = integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60, E_w0=ew0_val, rho0=1.0,
            damping_mode="kolmogorov", damp_param=0.5,
        )
        rg0 = integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60, E_w0=ew0_val, rho0=1.0,
            damping_mode="power_Ld", damp_param=1.5, include_gosling_shift=0.0,
        )
        rg1 = integrate_wave_action_stream(
            r0_rs=9.86, r1_rs=215.0, u0_kms=468.0, u1_kms=763.0, M_A0=0.60, E_w0=ew0_val, rho0=1.0,
            damping_mode="power_Ld", damp_param=1.5, include_gosling_shift=1.0,
        )
        kolm_sens[lbl] = {
            "E_w0_over_rho0_u0_sq": float(ew_frac),
            "f_work": rk["f_work"],
            "f_heat": rk["f_heat"],
            "budget_rel_err": rk["budget_rel_err"],
        }
        gosling_sens_by_ew0[lbl] = {
            "E_w0_over_rho0_u0_sq": float(ew_frac),
            "f_work_no_shift": rg0["f_work"],
            "f_work_with_shift": rg1["f_work"],
            "delta_pp": float(100.0 * (rg1["f_work"] - rg0["f_work"])),
        }

    rg0_e = gosling_sens_by_ew0["Ew0_0.20"]

    payload = {
        "elapsed_s": time.time() - t0,
        "identities": id_res,
        "regime_map": {
            "MA_grid": MA_grid.tolist(),
            "alpha_grid": alpha_grid.tolist(),
            "f_work_map": fw_map.tolist(),
        },
        "monte_carlo": mc,
        "profiles": profiles,
        "kolm05_Ew0_sensitivity": kolm_sens,
        "gosling_shift_sensitivity": {
            "f_work_no_shift": rg0_e["f_work_no_shift"],
            "f_work_with_shift": rg0_e["f_work_with_shift"],
            "by_Ew0_normalization": gosling_sens_by_ew0,
            "note": (
                "Baseline diagnostic uses E_w0/(rho0*u0^2)=0.20 (dv/u0=0.447; gives 0.633 under "
                "Badman+2026 printed (3/2+1/M_A)*dv^2/u^2 and 1.267 under exact F_w/(0.5*rho*u^3)). "
                "Exact 0.45 sensitivity computed above for 0.1421 (printed formula) and 0.07105 (exact F_w/U_Kp)."
            ),
        },
        "convergence": conv,
    }
    out_path = out_dir / "spaw_wkb_results.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"[spaw] Saved {out_path} ({out_path.stat().st_size} bytes) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
