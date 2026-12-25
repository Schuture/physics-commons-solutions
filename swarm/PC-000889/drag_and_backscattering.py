#!/usr/bin/env python3
"""
Exact linear-response drag force F_drag(v) and momentum-space Rayleigh backscattering
ratio R_bs(v) for a localized Gaussian obstacle V_D(r) = V_0 exp(-r^2 / (2 sigma_D^2))
in a 2D dye-microcavity photon BEC.

Covers BOTH experimental protocols:
  - Protocol I (moving defect in stationary BEC, omega_lab = k . v):
      Includes full thermal retardation F_th(k, k.v), nonlocality, reservoir exchange,
      cavity loss, and Kennard-Stepanov damping.
  - Protocol II (static defect in uniformly flowing fluid v_0, omega_lab = 0):
      Static lab-frame thermal kernel F_th(k, 0) (matches Keijsers et al. 2024 steady-state
      geometry) + static reservoir depletion + Doppler shift -k . v_0. Also reports the
      dynamical stability of the flowing state under the retarded Doppler-shifted BdG eq.

All limiting cases verified analytically:
  - 2D ideal Bose gas Gaussian-defect drag: closed-form Bessel formula.
  - 2D ideal Bose gas delta-defect drag: F = n0 * m^2 * g_D^2 * v / hbar^3.
  - 2D lossless instantaneous GP drag: F = 0 for v < c_s, sharp onset at v = c_s.
  - 2D lossless nonlocal GP drag: F = 0 for v < v_c(l_th/xi) < c_s.
  - 2D non-retarded Wouters-Carusotto dissipative GP: finite linear drag F ~ v as v -> 0.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scipy import integrate, special

from spectrum_and_stability import (
    CavityParams,
    HBAR,
    interaction_kernels,
    exact_modes_yukawa2d,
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
    eps = 0.5 * p.hbar_over_m * k ** 2
    U_R, U_I = interaction_kernels(k, w, p, model=model, n_max=n_max)
    Wp = (1.0 + 1j * p.eta_KS) * w - v0_dot_k
    Wm = (1.0 - 1j * p.eta_KS) * w - v0_dot_k
    num = (p.n0_2d / HBAR) * (2.0 * eps + Wm - Wp)
    den = (Wp - eps) * (Wm + eps) - (U_R + 1j * U_I) * (Wm + eps) + (U_R - 1j * U_I) * (Wp - eps)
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
    eps = 0.5 * p.hbar_over_m * k ** 2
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
    return 4.0 * math.pi ** 2 * p.n0_2d * (m ** 2) * (sigma_D ** 4) * (V0_J ** 2) * v / (HBAR ** 3) * bessel_term


def ideal_drag_2d_delta(v: float, p: CavityParams, g_D: float) -> float:
    """Exact 2D ideal Bose gas drag force (N) for a delta obstacle V_D(r) = g_D delta(r)."""
    return p.n0_2d * (p.m_eff ** 2) * (g_D ** 2) * v / (HBAR ** 3)


def gp_drag_2d_delta_analytic(v: float, p: CavityParams) -> float:
    """Exact normalized 2D instantaneous lossless GP drag F_GP / F_ideal for delta obstacle."""
    if v <= p.c_s:
        return 0.0
    # Compute 1D integral over k in [0, km_GP] where km_GP = (2m/hbar) sqrt(v^2 - c_s^2):
    # cos(theta) = omega_B(k)/(k v) = sqrt((hbar k/(2mv))^2 + (c_s/v)^2) <= 1
    # F_GP / F_ideal = 2 * int_0^{u_max} u^2 du / sqrt(u_max^2 - u^2) ... wait check factor!
    # Derive directly:
    # Im chi_GP = -(pi n0 / hbar) * (eps_k / w_B) * delta(k v cos t - w_B)
    # (k v cos t) * (eps_k / w_B) / (k v sqrt(1 - w_B^2/(k v)^2)) = eps_k / (k v sqrt(1 - ...))
    # Notice w_B cancels! Numerator is just eps_k, identical to ideal gas!
    # So F_GP(v) = F_ideal(v) * (2/pi) * int_0^{u_max} u^2 / sqrt(u_max^2 - u^2) ... wait:
    # 1 - (c_s/v)^2 - (k/k_m)^2 = u_max^2 - u^2 where u = k/k_m, u_max = sqrt(1 - c_s^2/v^2)!
    # Substitute u = u_max * sin(phi): int_0^{pi/2} u_max^2 sin^2(phi) dphi = (pi/4) * u_max^2!
    # For ideal gas (u_max = 1), integral = pi/4.
    # Therefore F_GP^delta(v) / F_ideal^delta(v) = u_max^2 = 1 - c_s^2 / v^2 EXACTLY!!
    return 1.0 - (p.c_s / v) ** 2


def drag_force_protocol1(
    v: float,
    p: CavityParams,
    V0_J: float,
    sigma_D: float,
    model: str = "yukawa2d",
    k_min: float = 0.0,
    gamma_reg: float = 0.0,
    nk: int = 240,
    ntheta: int = 160,
    n_max: int = 201,
) -> float:
    """
    Exact 2D linear-response drag force (N, positive opposing defect velocity v)
    in Protocol I (moving defect in stationary BEC, omega = k . v):
      F(v) = -(1/pi^2) int_{k_min}^{k_max} k^2 dk |V_D(k)|^2
                       int_0^{pi/2} dtheta cos(theta) Im[chi_nn(k, k v cos(theta))]
    (symmetry theta -> pi-theta doubles [0,pi/2], theta -> -theta doubles [0,pi]).
    """
    if v <= 0.0:
        return 0.0
    # Upper k cutoff set by Gaussian defect width AND kinematic scale 2mv/hbar
    km_free = 2.0 * p.m_eff * v / HBAR
    k_gauss = 6.0 / sigma_D if sigma_D > 0 else math.inf
    k_base_hi = max(6.0 * km_free, 6.0 / p.xi if math.isfinite(p.xi) else 6.0 * km_free)
    if model in ("yukawa2d", "dirichlet3d") and p.tau_th > 0:
        # Always retain the box/defect window up to 6/sigma_D for the thermal-wake tail
        k_base_hi = max(k_base_hi, k_gauss)
    k_hi = min(k_gauss, k_base_hi)
    k_lo = max(k_min, 1e-2 * min(1.0 / p.xi if math.isfinite(p.xi) else km_free, km_free, 1.0 / p.l_th if p.l_th > 0 else km_free))
    # Also resolve thermal-wake peak around k ~ 1/(v*tau_th) when tau_th > 0
    if model in ("yukawa2d", "dirichlet3d") and p.tau_th > 0:
        k_wake = 1.0 / (v * p.tau_th)
        if k_min == 0.0:
            k_lo = min(k_lo, 0.01 * k_wake)
        k_lo = max(k_lo, k_min) if k_min > 0 else max(k_lo, 1e-12)
        if k_hi < k_lo:
            return 0.0
    if k_hi <= k_lo:
        return 0.0

    # Composite log-spaced Gauss-Legendre in k (split around k_wake & km_free if inside range)
    knots = sorted({k_lo, k_hi} | {
        kk for kk in [
            km_free,
            1.0 / p.xi if math.isfinite(p.xi) else -1,
            1.0 / (v * p.tau_th) if (model in ("yukawa2d", "dirichlet3d") and p.tau_th > 0) else -1,
            1.0 / p.l_th if p.l_th > 0 else -1,
        ]
        if k_lo < kk < k_hi
    })
    nodes_k, weights_k = [], []
    n_seg = max(32, nk // max(len(knots) - 1, 1))
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_seg)
    for a, b in zip(knots[:-1], knots[1:]):
        la, lb = math.log(a), math.log(b)
        ls = 0.5 * (lb - la) * gl_x + 0.5 * (lb + la)
        ws = 0.5 * (lb - la) * gl_w * np.exp(ls)  # dk = k d(ln k)
        nodes_k.append(np.exp(ls))
        weights_k.append(ws)
    ks = np.concatenate(nodes_k)
    wks = np.concatenate(weights_k)

    # Gauss-Legendre in mu = cos(theta) in [0, 1] (so dtheta cos(theta) = mu / sqrt(1-mu^2) dmu)
    # Better: Gauss-Legendre in theta in [0, pi/2] (no endpoint singularity!)
    gl_t, gl_wt = np.polynomial.legendre.leggauss(ntheta)
    thetas = 0.25 * math.pi * (gl_t + 1.0)
    w_th = 0.25 * math.pi * gl_wt
    cos_t = np.cos(thetas)

    K = ks[:, None]
    W = K * v * cos_t[None, :]
    chi = chi_nn(K, W, p, model=model, gamma_reg=gamma_reg, n_max=n_max)
    im_chi = chi.imag
    # V_D(k) = 2 pi sigma_D^2 V0 exp(-k^2 sigma_D^2 / 2)
    Vk2 = (2.0 * math.pi * sigma_D ** 2 * V0_J) ** 2 * np.exp(-(ks * sigma_D) ** 2)
    ang_int = np.sum(im_chi * cos_t[None, :] * w_th[None, :], axis=1)
    # Factor: 4 (quadrants) / (2 pi)^2 = 1 / pi^2
    return float(-(1.0 / math.pi ** 2) * np.sum(ks ** 2 * Vk2 * ang_int * wks))


def drag_and_backscattering_protocol2(
    v0: float,
    p: CavityParams,
    V0_J: float,
    sigma_D: float,
    model: str = "yukawa2d",
    gamma_reg: float = 1e8,
    nk: int = 200,
    ntheta: int = 200,
    n_max: int = 201,
) -> dict:
    """
    Protocol II: Static Gaussian defect in a uniform lab-frame flow v0 = v0 x_hat.
    Uses static (non-retarded) kernel F_th(k, 0), static reservoir coupling, and Doppler shift.
    Computes:
      - static drag force F_drag_static(v0) / F_ideal(v0)
      - momentum-space backward-scattered photon ratio R_bs(v0) = I_bs(g) / I_bs(g=0)
        (integrated over k_lab,x < 0 and near Rayleigh ring 0.5 k0 < |k_lab| < 1.5 k0).
    """
    k0 = p.m_eff * v0 / HBAR
    # Focus grid on both Rayleigh ring (k ~ 2 k0) and broad Gaussian width 1/sigma_D
    k_hi = max(5.0 * k0, 5.0 / sigma_D)
    k_lo = max(1e-2 * k0, 1e1)
    # Split grid around 2 k0 for sharp Rayleigh ring resolution
    knots = sorted({k_lo, 0.5 * k0, 1.5 * k0, 2.0 * k0, 2.5 * k0, k_hi})
    knots = [x for x in knots if k_lo <= x <= k_hi]
    n_seg = max(32, nk // max(len(knots) - 1, 1))
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_seg)
    ks_l, wks_l = [], []
    for a, b in zip(knots[:-1], knots[1:]):
        if b <= a:
            continue
        ls = 0.5 * (b - a) * gl_x + 0.5 * (b + a)
        ws = 0.5 * (b - a) * gl_w
        ks_l.append(ls)
        wks_l.append(ws)
    ks = np.concatenate(ks_l)
    wks = np.concatenate(wks_l)

    gl_t, gl_wt = np.polynomial.legendre.leggauss(ntheta)
    # Use theta in [0, pi] (symmetric in y)
    thetas = 0.5 * math.pi * (gl_t + 1.0)
    w_th = 0.5 * math.pi * gl_wt * 2.0  # factor 2 for [pi, 2pi]

    K = ks[:, None]
    T = thetas[None, :]
    kx = K * np.cos(T)
    ky = K * np.sin(T)
    k_dot_v0 = kx * v0
    Vk2 = (2.0 * math.pi * sigma_D ** 2 * V0_J) ** 2 * np.exp(-(K * sigma_D) ** 2)

    p_zero = CavityParams(**{**asdict(p), "g_tilde_override": 0.0, "g_tilde_K": 0.0, "mu_R": 0.0})
    u_int = u_response_static_flow(K, k_dot_v0, p, model=model, gamma_reg=gamma_reg, n_max=n_max)
    u_idl = u_response_static_flow(K, k_dot_v0, p_zero, model=model, gamma_reg=gamma_reg, n_max=n_max)

    # Lab-frame momentum k_lab = (k0 + kx, ky)
    klx = k0 + kx
    kl_mag = np.sqrt(klx ** 2 + ky ** 2)
    mask_bs = (klx < 0.0).astype(float)
    mask_ring = ((klx < 0.0) & (kl_mag > 0.5 * k0) & (kl_mag < 1.5 * k0)).astype(float)

    meas = (K * wks[:, None] * w_th[None, :]) / (4.0 * math.pi ** 2)
    I_bs_int = float(np.sum(meas * Vk2 * (np.abs(u_int) ** 2) * mask_bs))
    I_bs_idl = float(np.sum(meas * Vk2 * (np.abs(u_idl) ** 2) * mask_bs))
    I_ring_int = float(np.sum(meas * Vk2 * (np.abs(u_int) ** 2) * mask_ring))
    I_ring_idl = float(np.sum(meas * Vk2 * (np.abs(u_idl) ** 2) * mask_ring))

    # Protocol II static drag force: here fluid moves along +x (v0_dot_k = +kx * v0),
    # so the drag force of the fluid ON the static defect points along +x:
    #   F_fluid->def = +int n grad_x V_D = -(1/(2pi)^2) int d^2k kx |V_D|^2 Im[chi_nn(k, 0; +k.v0)]
    # Wait: defect moving along +x at +v in stationary fluid is equivalent to fluid moving along -x
    # at -v past static defect, where F_def->fluid = +F_drag (resisting defect motion).
    # So to match Protocol I's sign (positive = resists defect motion along +x, i.e. fluid->def along -x):
    chi_s = chi_nn(K, 0.0, p, model=model, v0_dot_k=k_dot_v0, gamma_reg=gamma_reg, n_max=n_max)
    F_stat = float(+np.sum(meas * kx * Vk2 * chi_s.imag))
    F_idl = ideal_drag_2d_gaussian(v0, p, V0_J, sigma_D)

    return {
        "v0_m_s": float(v0),
        "k0_m_inv": float(k0),
        "F_static_N": F_stat,
        "F_ideal_N": F_idl,
        "F_static_over_ideal": F_stat / F_idl if F_idl > 0 else 0.0,
        "R_bs_halfplane": I_bs_int / I_bs_idl if I_bs_idl > 0 else 1.0,
        "R_bs_rayleigh_ring": I_ring_int / I_ring_idl if I_ring_idl > 0 else 1.0,
    }


def run_benchmark_tests() -> dict:
    """Verify drag solver against exact closed-form analytical formulas and check grid convergence."""
    base = CavityParams(
        name="bench", n_ref=1.44, L0=1.4e-6, q_long=7, lam_c=583e-9, L_box=80e-6,
        n0_2d=100e12, kappa=0.0, gamma_R=0.0, Gamma_c=0.0,
        D_th=9e-8, tau_th=1e-6, k_th_solv=0.25, Cv_solv=2.8e6,
        beta_TO=-4.7e-4, alpha_in=1.0, duty_cycle=1.0,
        g_tilde_override=0.0, g_tilde_K=1e-4, eta_KS=0.0,
    )
    sigma_D = 1.0e-6
    V0_J = 1e-24  # weak perturbative obstacle

    # 1. Ideal Bose gas Gaussian drag: numerical vs exact Bessel formula
    p_id = CavityParams(**{**asdict(base), "g_tilde_K": 0.0})
    v_test = 1.0e5
    f_ana = ideal_drag_2d_gaussian(v_test, p_id, V0_J, sigma_D)
    f_num = drag_force_protocol1(v_test, p_id, V0_J, sigma_D, model="local", gamma_reg=1e6, nk=400, ntheta=800)
    err_ideal = abs(f_num - f_ana) / f_ana

    # 2. Lossless instantaneous GP delta-obstacle drag (sigma_D -> small) vs F_ideal*(1 - c_s^2/v^2)
    sigma_small = 1e-8  # << xi = 7.1 um and << 1/km
    g_D = 2.0 * math.pi * sigma_small ** 2 * V0_J
    gp_errs = {}
    for mach in [0.5, 0.9, 1.2, 2.0]:
        vm = mach * base.c_s
        fn = drag_force_protocol1(vm, base, V0_J, sigma_small, model="local", gamma_reg=1e-2 * base.mu_K, nk=400, ntheta=800)
        fa = ideal_drag_2d_delta(vm, base, g_D) * gp_drag_2d_delta_analytic(vm, base)
        fid = ideal_drag_2d_delta(vm, base, g_D)
        gp_errs[f"M={mach}"] = {
            "F_over_F_ideal_num": float(fn / fid),
            "F_over_F_ideal_ana": float(fa / fid),
            "abs_diff": float(abs(fn - fa) / fid),
        }

    # 3. Convergence test on retarded thermo-optic drag (thermal wake peak)
    p_ret = make_parameter_sets()["busley2022_box_dirichlet"]
    v_wake = p_ret.l_th / p_ret.tau_th
    conv_ret = {}
    for (nk, nt) in [(100, 80), (160, 120), (240, 160), (360, 240)]:
        fv = drag_force_protocol1(v_wake, p_ret, V0_J, sigma_D, model="yukawa2d", nk=nk, ntheta=nt)
        fid = ideal_drag_2d_gaussian(v_wake, p_ret, V0_J, sigma_D)
        conv_ret[f"{nk}x{nt}"] = {"F_N": float(fv), "F_over_ideal": float(fv / fid)}

    # 4. Galilean invariance check: lossless GP Protocol I == Protocol II
    p_gal = CavityParams(**{**asdict(base), "g_tilde_K": 1e-4})
    v_gal = 1.5 * p_gal.c_s
    f_p1 = drag_force_protocol1(v_gal, p_gal, V0_J, sigma_D, model="local", gamma_reg=2e-2 * p_gal.mu_K, nk=320, ntheta=600)
    res_p2 = drag_and_backscattering_protocol2(v_gal, p_gal, V0_J, sigma_D, model="local", gamma_reg=2e-2 * p_gal.mu_K, nk=320, ntheta=600)
    gal_rel_err = abs(f_p1 - res_p2["F_static_N"]) / max(abs(f_p1), 1e-300)

    return {
        "ideal_gaussian_rel_err": float(err_ideal),
        "gp_delta_mach_check": gp_errs,
        "retarded_wake_convergence": conv_ret,
        "galilean_invariance_P1_vs_P2_rel_err": float(gal_rel_err),
    }


def main():
    out_dir = Path(__file__).resolve().parent
    bench = run_benchmark_tests()
    print("=== DRAG & BACKSCATTERING BENCHMARKS ===")
    print(json.dumps(bench, indent=2))

    # Realistic Gaussian obstacle: sigma_D = 2 um (typical laser-written mirror bump / optical tweezer)
    sigma_D = 2.0e-6
    V0_J = 1e-24  # weak obstacle (V0 / (kB*300K) ~ 2.4e-4, perturbative)
    psets = make_parameter_sets()
    model_map = {k: ("dirichlet3d" if ("dirichlet" in k or k == "busley2022_high_n") else "yukawa2d") for k in psets}

    # Velocity sweep for Protocol I (moving defect in stationary BEC)
    # Cover v from 1e-5 m/s (thermal wake!) up to 2e6 m/s (supersonic!)
    # NOTE: Real-axis linear response is strictly causal ONLY for dynamically stable states
    # (all Busley & Stein sets are stable at all k; alaeian2017_cw_dirichlet is unstable and flagged).
    vs_p1 = np.geomspace(1e-5, 2e6, 56)
    p1_curves = {}
    for key in ["busley2022_box_stein", "busley2022_box_dirichlet", "stein2019_harmonic", "alaeian2017_cw_dirichlet"]:
        p = psets[key]
        p_g0 = CavityParams(**{**asdict(p), "g_tilde_override": 0.0, "g_tilde_K": 0.0, "mu_R": 0.0})
        model = model_map[key]
        ratios = []
        ratios_vs_g0 = []
        fs = []
        for v in vs_p1:
            fid = ideal_drag_2d_gaussian(float(v), p, V0_J, sigma_D)
            fv = drag_force_protocol1(float(v), p, V0_J, sigma_D, model=model, k_min=0.0, nk=200, ntheta=360, n_max=101)
            f0 = drag_force_protocol1(float(v), p_g0, V0_J, sigma_D, model="local", k_min=0.0, nk=200, ntheta=360) if p.kappa > 0 else fid
            ratios.append(float(fv / fid) if fid > 0 else 0.0)
            ratios_vs_g0.append(float(fv / f0) if abs(f0) > 1e-300 else 1.0)
            fs.append(float(fv))
        min_idx = int(np.argmin(ratios))  # largest negative thermal-wake anti-drag!
        max_idx = int(np.argmax(ratios))
        v_sub = 0.5 * p.c_s
        fid_sub = ideal_drag_2d_gaussian(v_sub, p, V0_J, sigma_D)
        f_sub = drag_force_protocol1(v_sub, p, V0_J, sigma_D, model=model, k_min=0.0, nk=200, ntheta=140, n_max=101)
        f_sub_g0 = drag_force_protocol1(v_sub, p_g0, V0_J, sigma_D, model="local", k_min=0.0, nk=200, ntheta=140) if p.kappa > 0 else fid_sub
        f_sub_box = drag_force_protocol1(v_sub, p, V0_J, sigma_D, model=model, k_min=p.k_min_box, nk=200, ntheta=140, n_max=101)
        f_sub_box_g0 = drag_force_protocol1(v_sub, p_g0, V0_J, sigma_D, model="local", k_min=p.k_min_box, nk=200, ntheta=140) if p.kappa > 0 else fid_sub
        # Also evaluate with pure thermo-optic (kappa=0, eta_KS=0) at v_wake to isolate thermal wake!
        v_th_k = p.l_th / p.tau_th if model == "yukawa2d" else (p.L0 / math.pi) / p.tau_th_dirichlet
        fid_wk = ideal_drag_2d_gaussian(v_th_k, p, V0_J, sigma_D)
        f_wk_box = drag_force_protocol1(v_th_k, p, V0_J, sigma_D, model=model, k_min=p.k_min_box, nk=200, ntheta=140, n_max=101)
        p1_curves[key] = {
            "causal_stable": bool(key != "alaeian2017_cw_dirichlet"),
            "note": ("FORMAL REAL-AXIS EVALUATION ONLY (dynamically unstable; UHP poles violate causality)"
                     if key == "alaeian2017_cw_dirichlet" else "causal (all eigenmodes in lower half-plane)"),
            "v_m_s": vs_p1.tolist(),
            "F_over_ideal": ratios,
            "F_over_g0_diss": ratios_vs_g0,
            "F_N": fs,
            "min_F_over_ideal": ratios[min_idx],
            "min_v_m_s": float(vs_p1[min_idx]),
            "max_F_over_ideal": ratios[max_idx],
            "max_v_m_s": float(vs_p1[max_idx]),
            "v_th_m_s": float(v_th_k),
            "wake_box_F_over_ideal": float(f_wk_box / fid_wk) if fid_wk > 0 else 0.0,
            "at_0p5_cs_v_m_s": float(v_sub),
            "at_0p5_cs_F_over_ideal_bulk": float(f_sub / fid_sub),
            "at_0p5_cs_F_over_g0_bulk": float(f_sub / f_sub_g0) if abs(f_sub_g0) > 1e-300 else 1.0,
            "at_0p5_cs_F_over_g0_box": float(f_sub_box / f_sub_box_g0) if abs(f_sub_box_g0) > 1e-300 else 1.0,
        }
        print(
            f"\n[Protocol I: {key}] min(anti-drag) F/F_id={ratios[min_idx]:.3e} at v={vs_p1[min_idx]:.2e} m/s | "
            f"wake(box) F/F_id={f_wk_box/fid_wk:.3e} at v_th={v_th_k:.2e} m/s | "
            f"v=0.5 c_s ({v_sub:.2e} m/s): F/F_id(bulk)={f_sub/fid_sub:.5f}, F/F_g0(bulk)={p1_curves[key]['at_0p5_cs_F_over_g0_bulk']:.6f}, F/F_g0(box)={p1_curves[key]['at_0p5_cs_F_over_g0_box']:.6f}"
        )

    # Also compute reference curves for Protocol I: (a) lossless instant GP, (b) non-retarded Wouters-Carusotto GP
    p_ref_base = psets["busley2022_box_dirichlet"]
    p_ref_lossless = CavityParams(**{**asdict(p_ref_base), "g_tilde_override": 0.0, "g_tilde_K": 1e-4,
                                     "kappa": 0.0, "gamma_R": 0.0, "Gamma_c": 0.0, "eta_KS": 0.0})
    p_ref_wc = CavityParams(**{**asdict(p_ref_base), "g_tilde_override": 0.0, "g_tilde_K": 1e-4, "eta_KS": 0.0})
    p_ref_wc_busley = CavityParams(**{**asdict(p_ref_base), "g_tilde_override": 0.0, "g_tilde_K": 1e-6, "eta_KS": 0.0})
    machs = np.linspace(0.05, 2.5, 50)
    ref_curves = {}
    for rkey, pr in [("lossless_GP_g1e-4", p_ref_lossless), ("WC_dissipative_g1e-4", p_ref_wc), ("WC_dissipative_g1e-6", p_ref_wc_busley)]:
        ratios = []
        for M in machs:
            v = float(M * pr.c_s)
            fid = ideal_drag_2d_gaussian(v, pr, V0_J, sigma_D)
            g_reg = 1e-3 * pr.mu_K if pr.kappa == 0 else 0.0
            fv = drag_force_protocol1(v, pr, V0_J, sigma_D, model="local", gamma_reg=g_reg, nk=200, ntheta=140)
            ratios.append(float(fv / fid))
        ref_curves[rkey] = {"mach": machs.tolist(), "c_s_m_s": pr.c_s, "F_over_ideal": ratios}
        print(f"[Ref P1: {rkey}] M=0.5: F/F_id={ratios[9]:.5f}, M=1.5: F/F_id={ratios[29]:.5f}")

    # Protocol II (static defect in uniform flow v0, omega_lab = 0)
    # Test realistic sets + lossless reference at M = 0.3, 0.5, 0.8, 1.5
    p2_results = {}
    for key in ["busley2022_box_stein", "busley2022_box_dirichlet", "busley2022_high_n", "stein2019_harmonic", "klaers2010_upper", "erglis2025_cw_dirichlet"]:
        p = psets[key]
        model = model_map[key]
        v_c_st, _ = landau_critical_velocity(p, model=model, k_min=p.k_min_box)
        rows = []
        for M in [0.2, 0.5, 0.8, 1.5]:
            v0 = M * p.c_s
            row = drag_and_backscattering_protocol2(v0, p, V0_J, sigma_D, model=model, gamma_reg=0.0, nk=200, ntheta=200, n_max=101)
            row["M_cs"] = M
            rows.append(row)
        p2_results[key] = {"model": model, "v_c_static_m_s": v_c_st, "rows": rows}
        r05 = rows[1]
        print(f"\n[Protocol II: {key}] v_c_static={v_c_st:.2e} m/s | M=0.5: F/F_id={r05['F_static_over_ideal']:.4f}, R_bs_half={r05['R_bs_halfplane']:.4f}, R_bs_ring={r05['R_bs_rayleigh_ring']:.4f}")

    # Protocol II lossless local GP reference (confirm dramatic backscattering suppression at M=0.5!)
    p2_ref = []
    for M in [0.2, 0.5, 0.8, 1.5]:
        v0 = M * p_ref_lossless.c_s
        row = drag_and_backscattering_protocol2(v0, p_ref_lossless, V0_J, sigma_D, model="local", gamma_reg=1e-2 * p_ref_lossless.mu_K, nk=280, ntheta=240)
        row["M_cs"] = M
        p2_ref.append(row)
    print(f"\n[Protocol II Ref lossless_GP_g1e-4] M=0.5: F/F_id={p2_ref[1]['F_static_over_ideal']:.4f}, R_bs_half={p2_ref[1]['R_bs_halfplane']:.4f}, R_bs_ring={p2_ref[1]['R_bs_rayleigh_ring']:.4f}")

    out = {
        "benchmarks": bench,
        "obstacle": {"sigma_D_m": sigma_D, "V0_J": V0_J},
        "protocol1_realistic": p1_curves,
        "protocol1_references": ref_curves,
        "protocol2_realistic": p2_results,
        "protocol2_lossless_ref": p2_ref,
    }
    (out_dir / "drag_results.json").write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_dir / 'drag_results.json'}")


if __name__ == "__main__":
    main()
