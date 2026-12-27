#!/usr/bin/env python3
"""
Numerical linear-response drag force F_drag(v) and momentum-space Rayleigh backscattering
ratio R_bs(v) for a localized Gaussian obstacle V_D(r) = V_0 exp(-r^2 / (2 sigma_D^2))
in a 2D dye-microcavity photon BEC.

Covers BOTH experimental protocols:
  - Protocol I (moving defect in stationary BEC, omega_lab = k . v):
      Includes full thermal retardation F_th(k, k.v), nonlocality, reservoir exchange,
      cavity loss, and Kennard-Stepanov damping.
  - Protocol II (static defect in uniformly flowing fluid v_0, omega_lab = 0):
      Static lab-frame thermal kernel F_th(k, 0), reservoir depletion and
      photon Doppler shift -k . v_0. For sampled growth of the flowing
      state at Mach 0.5, see phase_diagram.py.

Comparison limits:
  - 2D ideal Bose gas Gaussian-defect drag: closed-form Bessel formula.
  - 2D ideal Bose gas delta-defect drag: F = n0 * m^2 * g_D^2 * v / hbar^3.
  - 2D lossless instantaneous GP drag: F = 0 for v < c_s, sharp onset at v = c_s.
  - 2D non-retarded Wouters-Carusotto dissipative GP: finite linear drag F ~ v as v -> 0.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scipy import special
from response_quadrature import (
    angular_poles,
    angular_real,
    drag_integral,
    radial_nodes,
    static_integral,
    without_interactions,
)

from spectrum_and_stability import (
    CavityParams,
    HBAR,
    exact_modes_dirichlet3d,
    exact_modes_yukawa2d,
    interaction_kernels,
    make_parameter_sets,
    landau_critical_velocity,
)


def chi_nn(
    k: np.ndarray | float,
    omega: np.ndarray | complex,
    p: CavityParams,
    model: str = "yukawa2d",
    v0_dot_k: np.ndarray | float = 0.0,
    gamma_reg: float = 0.0,
    n_max: int = 401,
) -> np.ndarray | complex:
    """
    Exact density-density linear response chi_nn(k, omega) = delta_n / delta_V_D
    in units of [m^-2 / J]. Passivity requires Im(chi_nn(k, w)) * w <= 0 for
    stable passive systems. Optional infinitesimal gamma_reg > 0 shifts w -> w + i*gamma_reg.
    """
    w = omega + 1j * gamma_reg
    eps = 0.5 * p.hbar_over_m * k**2
    U_R, U_I = interaction_kernels(k, w, p, model=model, n_max=n_max)
    # Algebraically equivalent grouping avoids cancellation in the slow response.
    W = w - v0_dot_k
    E = eps - 1j * p.eta_KS * w
    num = (2 * p.n0_2d / HBAR) * E
    den = W**2 - E * (E + 2 * U_R) - 2j * W * U_I
    return num / den


def u_response_static_flow(
    k: np.ndarray,
    k_dot_v0: np.ndarray,
    p: CavityParams,
    model: str = "yukawa2d",
    gamma_reg: float = 0.0,
    n_max: int = 401,
) -> np.ndarray:
    """
    Scattered photon field amplitude u(k) / (sqrt(n0) * V_D(k)) for a static defect
    in a uniform lab-frame flow v0 (omega_lab = 0 + i*gamma_reg).
    """
    w = 1j * gamma_reg
    eps = 0.5 * p.hbar_over_m * k**2
    U_R, U_I = interaction_kernels(k, w, p, model=model, n_max=n_max)
    Wp = (1.0 + 1j * p.eta_KS) * w - k_dot_v0
    Wm = (1.0 - 1j * p.eta_KS) * w - k_dot_v0
    num = (Wm + eps - 2j * U_I) / HBAR
    den = (Wp - eps) * (Wm + eps) - (U_R + 1j * U_I) * (Wm + eps) + (U_R - 1j * U_I) * (Wp - eps)
    return num / den


def ideal_drag_2d_gaussian(v: float, p: CavityParams, V0_J: float, sigma_D: float) -> float:
    """Exact closed-form 2D ideal Bose gas drag force (N) on a Gaussian obstacle."""
    if v <= 0.0:
        return 0.0
    m = p.m_eff
    km = 2.0 * m * v / HBAR
    zeta = (km * sigma_D) ** 2
    # Use exponentially scaled Bessel functions i0e, i1e for overflow safety
    bessel_term = float(special.i0e(0.5 * zeta) - special.i1e(0.5 * zeta))
    return 4.0 * math.pi**2 * p.n0_2d * (m**2) * (sigma_D**4) * (V0_J**2) * v / (HBAR**3) * bessel_term


def ideal_drag_2d_delta(v: float, p: CavityParams, g_D: float) -> float:
    """Exact 2D ideal Bose gas drag force (N) for a delta obstacle V_D(r) = g_D delta(r)."""
    return p.n0_2d * (p.m_eff**2) * (g_D**2) * v / (HBAR**3)


def gp_drag_2d_delta_analytic(v: float, p: CavityParams) -> float:
    """Exact normalized 2D instantaneous lossless GP drag F_GP / F_ideal for delta obstacle."""
    if v <= p.c_s:
        return 0.0
    # Delta-function kinematics gives the squared ratio of allowed momenta.
    return 1.0 - (p.c_s / v) ** 2


def checked_ratio(x: float, y: float) -> float:
    """A zero or invalid denominator is a failed calculation, never unity."""
    if not np.isfinite([x, y]).all() or y <= 0:
        raise ArithmeticError(f"Invalid comparison: numerator={x}, reference={y}")
    return float(x / y)


def matched_drag(
    v, p, V0_J, sigma_D, model, k_min=0.0, order_k=20, order_theta=20, n_max=101, k_max=None, method="real"
):
    """Protocol I, with common limits, speed, and radial nodes. Orders are per panel."""
    hi = 6 / sigma_D if k_max is None else k_max
    k, w = radial_nodes(v, p, sigma_D, k_min, order_k, hi, model)
    forces = []
    for par, kernel in [(p, model), (without_interactions(p), "local")]:
        if method == "real":
            ang = angular_real(k, v, par, kernel, chi_nn, order_theta, n_max=n_max)
        elif method == "poles":
            ang = angular_poles(k, v, par, kernel, n_max=n_max)
        else:
            raise ValueError(method)
        forces.append(drag_integral(k, w, ang, sigma_D, V0_J))
    F, F0 = forces
    return {
        "F_N": F,
        "F_g0_N": F0,
        "F_over_g0": checked_ratio(F, F0),
        "k_min_m_inv": k_min,
        "k_max_m_inv": hi,
        "n_k_total": len(k),
    }


def drag_force_protocol1(
    v: float,
    p: CavityParams,
    V0_J: float,
    sigma_D: float,
    model: str = "yukawa2d",
    k_min: float = 0.0,
    gamma_reg: float = 0.0,
    nk: int = 200,
    ntheta: int = 200,
    n_max: int = 101,
    k_max: float | None = None,
) -> float:
    """Moving-defect drag in N. The default limits are 0 to 6/sigma_D for
    every kernel including local g=0. The legacy resolution parameters nk
    and ntheta now specify ten times the respective composite GL orders.
    """
    if v <= 0.0:
        return 0.0
    k, wk = radial_nodes(v, p, sigma_D, k_min, math.ceil(nk / 10), k_max, model)
    ang = angular_real(k, v, p, model, chi_nn, math.ceil(ntheta / 10), gamma_reg, n_max)
    return drag_integral(k, wk, ang, sigma_D, V0_J)


def ring_comparison(v0, p, V0_J, sigma_D, model, gamma_reg=0.0, nk=20, nt=20, n_max=101):
    """Backwards half-annulus, in the lab frame. Orders are per panel."""
    if v0 <= 0 or (gamma_reg <= 0 and p.Gamma_eff <= 0):
        raise ValueError("Require positive flow speed and finite static linewidth.")
    f, f0 = [
        static_integral(v0, par, sigma_D, V0_J, kernel, gamma_reg, n_max, "ring", nk, nt)
        for par, kernel in ((p, model), (without_interactions(p), "local"))
    ]
    return {"I_ring_m2": f, "I_ring_g0_m2": f0, "R_bs_rayleigh_ring": checked_ratio(f, f0)}


def drag_and_backscattering_protocol2(
    v0: float,
    p: CavityParams,
    V0_J: float,
    sigma_D: float,
    model: str = "yukawa2d",
    gamma_reg: float = 0.0,
    nk: int = 200,
    ntheta: int = 200,
    n_max: int = 101,
) -> dict:
    """Stationary obstacle. As in Protocol I, nk and ntheta are ten times
    the panel orders. Integrated intensities omit the common factor n0.
    """
    nr, nt = math.ceil(nk / 10), math.ceil(ntheta / 10)
    ring = ring_comparison(v0, p, V0_J, sigma_D, model, gamma_reg, nr, nt, n_max)
    half, half0 = [
        static_integral(v0, par, sigma_D, V0_J, kernel, gamma_reg, n_max, "half", nr, nt)
        for par, kernel in ((p, model), (without_interactions(p), "local"))
    ]
    F_stat = static_integral(v0, p, sigma_D, V0_J, model, gamma_reg, n_max, "force", nr, nt)
    F_idl = ideal_drag_2d_gaussian(v0, p, V0_J, sigma_D)
    return {
        "v0_m_s": float(v0),
        "k0_m_inv": float(v0 / p.hbar_over_m),
        "gamma_reg_s_inv": gamma_reg,
        "F_static_N": F_stat,
        "F_ideal_N": F_idl,
        "F_static_over_ideal": checked_ratio(F_stat, F_idl),
        "R_bs_halfplane": checked_ratio(half, half0),
        **ring,
    }


def outgoing_ring_check(v0, p, V0_J, sigma_D, model, order=24, subdivisions=1):
    """Independent lab-polar integral. The half-annulus is a rectangle here.

    k_lab = k0*(-rho*cos(phi),rho*sin(phi)), 0.5 < rho < 1.5.
    At g=0 the positive-frequency resonance is at rho=1. Integrate the
    original field response on log-refined radial panels on both sides.
    Increase subdivisions (panels per factor of two in |rho-1|) to check a
    narrow peak that is displaced from rho=1 by a static self-interaction.
    """
    from response_quadrature import legendre, panels

    k0 = v0 / p.hbar_over_m
    if subdivisions < 1 or not isinstance(subdivisions, int):
        raise ValueError("subdivisions must be a positive integer")
    delta = 0.5 * 2.0 ** (np.arange(-14 * subdivisions, 1) / subdivisions)
    rho, wr = panels(np.r_[1 - delta, 1.0, 1 + delta], order)
    x, w = legendre(order)
    c = np.cos(0.5 * np.pi * x)
    R = rho[:, None]
    kx = -k0 * (1 + R * c)
    k = k0 * np.sqrt(1 + R**2 + 2 * R * c)
    vk2 = (2 * np.pi * sigma_D**2 * V0_J) ** 2 * np.exp(-((k * sigma_D) ** 2))
    measure = k0**2 * (R * wr[:, None]) * (np.pi * w) / (2 * np.pi) ** 2
    vals = []
    for par, kernel in ((p, model), (without_interactions(p), "local")):
        u = u_response_static_flow(k, kx * v0, par, model=kernel, gamma_reg=0.0, n_max=101)
        vals.append(float(np.sum(measure * vk2 * np.abs(u) ** 2)))
    return {"I_ring_m2": vals[0], "I_ring_g0_m2": vals[1], "R_bs_rayleigh_ring": checked_ratio(*vals)}


def reference_tail(p, v, V0_J, sigma_D, bulk, box):
    """Measure the omitted high-k tail by integrating it directly.

    This isolates the old upper-limit error with resolved quadrature.
    Only the full reference enters the published force ratios.
    """
    ref = without_interactions(p)
    upper = 6 / sigma_D
    former = min(6 * (2 * v / p.hbar_over_m), upper)
    result = {"former_upper_m_inv": former}
    for region, full in (("bulk", bulk), ("box", box)):
        lower = max(former, full["k_min_m_inv"])
        omitted = 0.0
        if lower < upper:
            k, w = radial_nodes(v, ref, sigma_D, lower, 24, upper, "local")
            angular = angular_real(k, v, ref, "local", chi_nn, 24)
            omitted = drag_integral(k, w, angular, sigma_D, V0_J)
        result[region] = {
            "k_min_m_inv": lower,
            "k_max_m_inv": upper,
            "tail_N": omitted,
            "fraction_of_full_F_g0": checked_ratio(omitted, full["F_g0_N"]),
        }
    return result


def stein_peak_check(p):
    """Measure a representative angular FWHM directly from the dynamic response."""
    from scipy.optimize import brentq, minimize_scalar
    from response_quadrature import angular_nodes, legendre

    v, k = 0.5 * p.c_s, 9e4  # inside the Stein box, below the grazing momentum
    center = math.acos(k * p.hbar_over_m / (2 * v))

    def profile(theta):
        q = np.cos(theta)
        return -q * chi_nn(k, k * v * q, p, "yukawa2d").imag

    a, b = center - 0.03, center + 0.03
    result = minimize_scalar(
        lambda th: -profile(th), method="bounded", bounds=(a, b), options={"xatol": 1e-13}
    )
    if not result.success:
        raise ArithmeticError(result.message)
    best = result.x

    def half_max(th):
        return profile(th) - profile(best) / 2

    left, right = brentq(half_max, a, best), brentq(half_max, best, b)
    old_theta = 0.5 * math.pi * legendre(140)[0]
    j = np.searchsorted(old_theta, best)
    _, q, _ = angular_nodes(np.array([k]), v, p, "yukawa2d", 24)
    new_theta = np.arccos(q)

    def count(nodes):
        return int(np.count_nonzero((nodes > left) & (nodes < right)))

    return {
        "k_m_inv": k,
        "v_m_s": v,
        "theta_peak_rad": float(best),
        "theta_half_max_rad": [left, right],
        "fwhm_rad": right - left,
        "posted_140_gap_rad": float(old_theta[j] - old_theta[j - 1]),
        "posted_nodes_inside_fwhm": count(old_theta),
        "production_nodes_inside_fwhm": count(new_theta),
    }


def stationary_growth(p, model):
    """Wide stationary grid, identical to the spectrum survey."""
    modes = exact_modes_dirichlet3d if model == "dirichlet3d" else exact_modes_yukawa2d
    return max(float(modes(k, p)[0].imag) for k in np.geomspace(1.0, 1.0e7, 400))


def run_benchmark_tests() -> dict:
    """Verify drag solver against exact closed-form analytical formulas and check grid convergence."""
    base = CavityParams(
        name="bench",
        n_ref=1.44,
        L0=1.4e-6,
        q_long=7,
        lam_c=583e-9,
        L_box=80e-6,
        n0_2d=100e12,
        kappa=0.0,
        gamma_R=0.0,
        Gamma_c=0.0,
        D_th=9e-8,
        tau_th=1e-6,
        k_th_solv=0.25,
        Cv_solv=2.8e6,
        beta_TO=-4.7e-4,
        alpha_in=1.0,
        duty_cycle=1.0,
        g_tilde_override=0.0,
        g_tilde_K=1e-4,
        eta_KS=0.0,
    )
    sigma_D = 1.0e-6
    V0_J = 1e-24  # weak perturbative obstacle

    # 1. Ideal Bose gas Gaussian drag: numerical vs exact Bessel formula
    p_id = CavityParams(**{**asdict(base), "g_tilde_K": 0.0})
    v_test = 1.0e5
    f_ana = ideal_drag_2d_gaussian(v_test, p_id, V0_J, sigma_D)
    f_num = drag_force_protocol1(
        v_test, p_id, V0_J, sigma_D, model="local", gamma_reg=1e6, nk=240, ntheta=240
    )
    err_ideal = abs(f_num - f_ana) / f_ana

    # 2. Lossless instantaneous GP delta-obstacle drag (sigma_D -> small) vs F_ideal*(1 - c_s^2/v^2)
    sigma_small = 1e-8  # << xi = 7.1 um and << 1/km
    g_D = 2.0 * math.pi * sigma_small**2 * V0_J
    gp_errs = {}
    for mach in [0.5, 0.9, 1.2, 2.0]:
        vm = mach * base.c_s
        fn = drag_force_protocol1(
            vm, base, V0_J, sigma_small, model="local", gamma_reg=1e-2 * base.mu_K, nk=240, ntheta=240
        )
        fa = ideal_drag_2d_delta(vm, base, g_D) * gp_drag_2d_delta_analytic(vm, base)
        fid = ideal_drag_2d_delta(vm, base, g_D)
        gp_errs[f"M={mach}"] = {
            "F_over_F_ideal_num": float(fn / fid),
            "F_over_F_ideal_ana": float(fa / fid),
            "abs_diff": float(abs(fn - fa) / fid),
        }

    # 3. Single-pole thermal wake check at the fundamental Dirichlet timescale.
    p_ret = make_parameter_sets()["busley2022_box_dirichlet"]
    v_wake = p_ret.l_th / p_ret.tau_th
    conv_ret = {}
    for nk, nt in [(100, 80), (160, 120), (240, 160), (360, 240)]:
        fv = drag_force_protocol1(v_wake, p_ret, V0_J, sigma_D, model="yukawa2d", nk=nk, ntheta=nt)
        fid = ideal_drag_2d_gaussian(v_wake, p_ret, V0_J, sigma_D)
        conv_ret[f"{nk}x{nt}"] = {"F_N": float(fv), "F_over_ideal": float(fv / fid)}

    # 4. Galilean invariance check: lossless GP Protocol I == Protocol II
    p_gal = CavityParams(**{**asdict(base), "g_tilde_K": 1e-4})
    v_gal = 1.5 * p_gal.c_s
    f_p1 = drag_force_protocol1(
        v_gal, p_gal, V0_J, sigma_D, model="local", gamma_reg=2e-2 * p_gal.mu_K, nk=240, ntheta=240
    )
    res_p2 = drag_and_backscattering_protocol2(
        v_gal, p_gal, V0_J, sigma_D, model="local", gamma_reg=2e-2 * p_gal.mu_K, nk=240, ntheta=240
    )
    gal_rel_err = abs(f_p1 - res_p2["F_static_N"]) / max(abs(f_p1), 1e-300)

    return {
        "ideal_gaussian_rel_err": float(err_ideal),
        "gp_delta_mach_check": gp_errs,
        "retarded_wake_convergence": conv_ret,
        "retarded_wake_parameters": {
            "kernel": "yukawa2d",
            "tau_s": p_ret.tau_th,
            "v_m_s": v_wake,
            "sigma_D_m": sigma_D,
            "V0_J": V0_J,
            "k_min_m_inv": 0.0,
            "grid_keys": "legacy nk x ntheta, ten times nodes per panel",
        },
        "galilean_invariance_P1_vs_P2_rel_err": float(gal_rel_err),
    }


def main():
    out_dir = Path(__file__).resolve().parent
    bench = run_benchmark_tests()
    print("=== DRAG & BACKSCATTERING BENCHMARKS ===")
    print(json.dumps(bench, indent=2))

    # Realistic Gaussian obstacle: sigma_D = 2 um (typical laser-written mirror bump / optical tweezer)
    sigma_D = 2.0e-6
    V0_J = 1e-24  # normalization of the quadratic force in linear response
    psets = make_parameter_sets()
    model_map = {
        k: ("dirichlet3d" if ("dirichlet" in k or k == "busley2022_high_n") else "yukawa2d") for k in psets
    }

    # Real-axis steady drag requires a dynamically stable unperturbed state.
    # Do not turn an unstable example into a force "measurement".
    vs_p1 = np.geomspace(1e-5, 2e6, 56)
    p1_curves, convergence, tails = {}, {}, {}
    for key in [
        "alaeian2017_cw_dirichlet",
        "busley2022_box_stein",
        "busley2022_box_dirichlet",
        "stein2019_harmonic",
        "kerr_only_busley",
    ]:
        p = psets[key]
        model = "local" if p.mu_T == 0.0 else model_map[key]
        max_im = stationary_growth(p, model_map[key])
        if max_im > 0.0:
            p1_curves[key] = {
                "causal_stable": False,
                "max_Im_stationary_grid_s_inv": max_im,
                "note": "Growing mode. No steady drag reported.",
            }
            continue
        sweep = [matched_drag(float(v), p, V0_J, sigma_D, model) for v in vs_p1]
        fs = [x["F_N"] for x in sweep]
        ratios = [
            checked_ratio(x["F_N"], ideal_drag_2d_gaussian(v, p, V0_J, sigma_D)) for v, x in zip(vs_p1, sweep)
        ]
        min_idx, max_idx = int(np.argmin(ratios)), int(np.argmax(ratios))
        v_sub = 0.5 * p.c_s
        fid_sub = ideal_drag_2d_gaussian(v_sub, p, V0_J, sigma_D)
        cv = convergence[key] = {}
        for region, kmin in (("bulk", 0.0), ("box", p.k_min_box)):
            # The last two asymmetric refinements separate radial and angular error.
            trials = {}
            for nr, nt in [(4, 4), (8, 8), (12, 12), (16, 16), (24, 24), (32, 24), (24, 32)]:
                trials[f"{nr}x{nt}"] = matched_drag(v_sub, p, V0_J, sigma_D, model, kmin, nr, nt)
            trials["poles"] = matched_drag(v_sub, p, V0_J, sigma_D, model, kmin, 24, method="poles")
            trials["cutoff_8_over_sigma"] = matched_drag(
                v_sub, p, V0_J, sigma_D, model, kmin, 24, 24, k_max=8 / sigma_D
            )
            if model == "dirichlet3d":
                trials["n_max_201"] = matched_drag(v_sub, p, V0_J, sigma_D, model, kmin, 24, 24, n_max=201)
            cv[region] = trials
        bulk, box = cv["bulk"]["24x24"], cv["box"]["24x24"]
        tails[key] = reference_tail(p, v_sub, V0_J, sigma_D, bulk, box)
        if p.mu_T > 0.0:
            v_th = p.l_th / p.tau_th if model == "yukawa2d" else (p.L0 / math.pi) / p.tau_th_dirichlet
            wake = drag_force_protocol1(v_th, p, V0_J, sigma_D, model=model, k_min=p.k_min_box)
            wake_fid = ideal_drag_2d_gaussian(v_th, p, V0_J, sigma_D)
            wake_ratio = checked_ratio(wake, wake_fid)
        else:
            v_th, wake, wake_fid, wake_ratio = None, None, None, None
        low_box = matched_drag(float(vs_p1[0]), p, V0_J, sigma_D, model, k_min=p.k_min_box, order_k=24, order_theta=24)
        extra_kerr = {}
        if p.mu_T == 0.0:
            box_sweep_fs = [
                matched_drag(float(v), p, V0_J, sigma_D, model, k_min=p.k_min_box, order_k=16, order_theta=16)["F_N"]
                for v in vs_p1
            ]
            v_pw_suff = math.sqrt(p.hbar_over_m * p.gamma_R / (2.0 * p.eta_KS))
            denom_sharp = p.eta_KS * (p.Gamma_c * p.kappa - (1.0 + p.eta_KS**2) * p.gamma_R**2)
            v_pw_sharp = (
                math.sqrt(0.5 * p.hbar_over_m * p.Gamma_c * p.kappa * p.gamma_R / denom_sharp)
                if denom_sharp > 0.0
                else math.inf
            )
            extra_kerr = {
                "all_sweep_box_positive": bool(min(box_sweep_fs) > 0.0),
                "min_sweep_box_F_N": float(min(box_sweep_fs)),
                "pointwise_positivity_v_sufficient_m_s": float(v_pw_suff),
                "pointwise_positivity_v_sharp_m_s": float(v_pw_sharp),
            }
        p1_curves[key] = {
            "causal_stable": True,
            "max_Im_stationary_grid_s_inv": max_im,
            "note": "No growth found on the stationary spectrum grid.",
            "model": model,
            "v_m_s": vs_p1.tolist(),
            "F_over_ideal": ratios,
            "F_over_g0_diss": [x["F_over_g0"] for x in sweep],
            "F_N": fs,
            "F_g0_N": [x["F_g0_N"] for x in sweep],
            "min_F_over_ideal": ratios[min_idx],
            "min_v_m_s": float(vs_p1[min_idx]),
            "max_F_over_ideal": ratios[max_idx],
            "max_v_m_s": float(vs_p1[max_idx]),
            "all_sweep_bulk_positive": bool(min(fs) > 0.0),
            **extra_kerr,
            "at_low_speed_v_m_s": float(vs_p1[0]),
            "at_low_speed_box": low_box,
            "v_th_m_s": float(v_th) if v_th is not None else None,
            "wake_box_F_N": wake,
            "wake_F_ideal_N": wake_fid,
            "wake_box_F_over_ideal": wake_ratio,
            "at_0p5_cs_v_m_s": float(v_sub),
            "at_0p5_cs_F_ideal_N": fid_sub,
            "at_0p5_cs_F_over_ideal_bulk": checked_ratio(bulk["F_N"], fid_sub),
            "at_0p5_cs_F_over_g0_bulk": bulk["F_over_g0"],
            "at_0p5_cs_F_over_g0_box": box["F_over_g0"],
            "at_0p5_cs_bulk": bulk,
            "at_0p5_cs_box": box,
        }
        print(f"Protocol I {key} at M=0.5, bulk {bulk}, box {box}", flush=True)

    # Low-speed (v = 1e-5 m/s) drag sign across ALL stationary-stable parameter sets.
    low_speed_all = {}
    for key, p in psets.items():
        base_model = model_map[key]
        max_im = stationary_growth(p, base_model)
        if max_im > 0.0:
            low_speed_all[key] = {
                "causal_stable": False,
                "max_Im_stationary_grid_s_inv": max_im,
                "has_thermo_optic": bool(p.mu_T > 0.0),
            }
            continue
        k_model = "local" if p.mu_T == 0.0 else base_model
        v_lo = 1e-5
        fid_lo = ideal_drag_2d_gaussian(v_lo, p, V0_J, sigma_D)
        db = matched_drag(v_lo, p, V0_J, sigma_D, k_model, k_min=0.0, order_k=24, order_theta=24)
        dx = matched_drag(v_lo, p, V0_J, sigma_D, k_model, k_min=p.k_min_box, order_k=24, order_theta=24)
        low_speed_all[key] = {
            "causal_stable": True,
            "has_thermo_optic": bool(p.mu_T > 0.0),
            "model": k_model,
            "v_m_s": v_lo,
            "bulk_F_N": db["F_N"],
            "bulk_F_over_ideal": checked_ratio(db["F_N"], fid_lo),
            "box_F_N": dx["F_N"],
            "box_F_over_ideal": checked_ratio(dx["F_N"], fid_lo),
            "bulk_negative": bool(db["F_N"] < 0.0),
            "box_negative": bool(dx["F_N"] < 0.0),
        }

    # Ring convergence, including the narrow Klaers peak (no auxiliary broadening).
    pk = psets["klaers2010_upper"]
    ring_cv = {}
    for nr, nt in [(4, 4), (8, 8), (12, 12), (16, 16), (24, 24), (32, 24), (24, 32)]:
        ring_cv[f"{nr}x{nt}"] = ring_comparison(0.5 * pk.c_s, pk, V0_J, sigma_D, "yukawa2d", nk=nr, nt=nt)

    ring_cv["outgoing_24"] = outgoing_ring_check(0.5 * pk.c_s, pk, V0_J, sigma_D, "yukawa2d")
    # Also compute reference curves for Protocol I: (a) lossless instant GP, (b) non-retarded Wouters-Carusotto GP
    p_ref_base = psets["busley2022_box_dirichlet"]
    p_ref_lossless = CavityParams(
        **{
            **asdict(p_ref_base),
            "g_tilde_override": 0.0,
            "g_tilde_K": 1e-4,
            "kappa": 0.0,
            "gamma_R": 0.0,
            "Gamma_c": 0.0,
            "eta_KS": 0.0,
        }
    )
    p_ref_wc = CavityParams(
        **{**asdict(p_ref_base), "g_tilde_override": 0.0, "g_tilde_K": 1e-4, "eta_KS": 0.0}
    )
    p_ref_wc_busley = CavityParams(
        **{**asdict(p_ref_base), "g_tilde_override": 0.0, "g_tilde_K": 1e-6, "eta_KS": 0.0}
    )
    machs = np.linspace(0.05, 2.5, 50)
    ref_curves = {}
    for rkey, pr in [
        ("lossless_GP_g1e-4", p_ref_lossless),
        ("WC_dissipative_g1e-4", p_ref_wc),
        ("WC_dissipative_g1e-6", p_ref_wc_busley),
    ]:
        ratios = []
        for M in machs:
            v = float(M * pr.c_s)
            fid = ideal_drag_2d_gaussian(v, pr, V0_J, sigma_D)
            g_reg = 1e-3 * pr.mu_K if pr.kappa == 0 else 0.0
            fv = drag_force_protocol1(
                v, pr, V0_J, sigma_D, model="local", gamma_reg=g_reg, nk=200, ntheta=200
            )
            ratios.append(float(fv / fid))
        ref_curves[rkey] = {"mach": machs.tolist(), "c_s_m_s": pr.c_s, "F_over_ideal": ratios}
        print(f"[Ref P1: {rkey}] M=0.5: F/F_id={ratios[9]:.5f}, M=1.5: F/F_id={ratios[29]:.5f}")

    # Protocol II (static defect in uniform flow v0, omega_lab = 0)
    # Test primary sets and lossless reference at M = 0.2, 0.5, 0.8, 1.5
    p2_results = {}
    for key in [
        "busley2022_box_stein",
        "busley2022_box_dirichlet",
        "busley2022_high_n",
        "stein2019_harmonic",
        "klaers2010_upper",
        "erglis2025_cw_dirichlet",
    ]:
        p = psets[key]
        model = model_map[key]
        v_c_st, _ = landau_critical_velocity(p, model=model, k_min=p.k_min_box)
        rows = []
        for M in [0.2, 0.5, 0.8, 1.5]:
            v0 = M * p.c_s
            row = drag_and_backscattering_protocol2(
                v0, p, V0_J, sigma_D, model=model, gamma_reg=0.0, nk=240, ntheta=240, n_max=101
            )
            row["M_cs"] = M
            rows.append(row)
        p2_results[key] = {"model": model, "v_c_static_m_s": v_c_st, "rows": rows}
        r05 = rows[1]
        print(
            f"\n[Protocol II: {key}] v_c_static={v_c_st:.2e} m/s | M=0.5: F/F_id={r05['F_static_over_ideal']:.4f}, R_bs_half={r05['R_bs_halfplane']:.4f}, R_bs_ring={r05['R_bs_rayleigh_ring']:.4f}"
        )

    # Protocol II lossless local GP reference with explicit regulator
    p2_ref = []
    for M in [0.2, 0.5, 0.8, 1.5]:
        v0 = M * p_ref_lossless.c_s
        row = drag_and_backscattering_protocol2(
            v0,
            p_ref_lossless,
            V0_J,
            sigma_D,
            model="local",
            gamma_reg=1e-2 * p_ref_lossless.mu_K,
            nk=280,
            ntheta=240,
        )
        row["M_cs"] = M
        p2_ref.append(row)
    print(
        f"\n[Protocol II Ref lossless_GP_g1e-4] M=0.5: F/F_id={p2_ref[1]['F_static_over_ideal']:.4f}, R_bs_half={p2_ref[1]['R_bs_halfplane']:.4f}, R_bs_ring={p2_ref[1]['R_bs_rayleigh_ring']:.4f}"
    )

    out = {
        "benchmarks": bench,
        "obstacle": {"sigma_D_m": sigma_D, "V0_J": V0_J},
        "quadrature": {
            "k_max_protocol1_m_inv": 6 / sigma_D,
            "dirichlet_n_max": 101,
            "orders_per_panel": "24x24 at M=0.5 (production), 20x20 for the bulk speed sweep",
            "protocol1_reference": "same v, k nodes and damping, zero mu_T, mu_K, mu_R",
            "protocol2_reference": "same v0, lab half-annulus, same damping, zero mu_T, mu_K, mu_R",
            "gamma_reg_realistic_s_inv": 0.0,
            "stationary_growth_grid": "400 log-spaced k, 1 to 1e7 per m, 25 odd Dirichlet modes",
            "static_flow_note": "Formal bulk response. See phase_diagram_results.json for primary flow growth checks at Mach 0.5.",
        },
        "convergence_0p5_cs": {
            "protocol1": convergence,
            "klaers_ring": ring_cv,
            "reference_tail": tails,
            "stein_peak": stein_peak_check(psets["stein2019_harmonic"]),
        },
        "protocol1_realistic": p1_curves,
        "low_speed_sign_all_sets": low_speed_all,
        "protocol1_references": ref_curves,
        "protocol2_realistic": p2_results,
        "protocol2_lossless_ref": p2_ref,
    }
    (out_dir / "drag_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"\nSaved {out_dir / 'drag_results.json'}")


if __name__ == "__main__":
    main()
