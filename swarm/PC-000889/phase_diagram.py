#!/usr/bin/env python3
"""
Compute sampled acoustic and stability maps of a thermalized 2D dye-microcavity
photon BEC and generate publication-quality summary figures:
  - fig1_phase_diagram.png: (g_eff, omega_th/kappa), (mu_T/kappa, Gamma_eff/kappa),
    and Protocol II (mu_T/kappa, l_th/xi) with Doppler-shifted stability & glass3d check.
  - fig2_dispersion_and_drag.png: Alaeian 2017 Eq. (18) correction, Protocol I drag force
    (including the low-speed thermal wake), and Protocol II backscattering.
  - fig3_pde_and_convergence.png: Reduced photon PDE vs linear theory and grid sensitivity.

Also outputs grid estimates (minimum omega_th/kappa, minimum g_tilde,
thermal sensitivities and Doppler stability of Protocol II)
to phase_diagram_results.json.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from spectrum_and_stability import (
    CavityParams,
    HBAR,
    exact_modes_yukawa2d,
    exact_modes_dirichlet3d,
    photonic_eigenmode,
    thermal_kernel,
    glass3d_tau_eff,
    g0_dirichlet_factor,
    make_parameter_sets,
)
from drag_and_backscattering import (
    ring_comparison,
)


def classify_point(
    p: CavityParams, k_grid: np.ndarray, require_box: bool = True, Q_min: float = 0.5
) -> tuple[int, float]:
    """
    Classify a parameter point (yukawa2d) into:
      0 = dynamically unstable (max Im(omega) > 1e-6 * max(kappa,mu_T,mu_K,1))
      1 = passes growth tolerance, no sound candidate (overdamped / retarded / free-particle)
      2 = passes growth tolerance, candidate for propagating sound (Q > Q_min, >25% shift from free & g=0,
          and local slope |d ln Re(w) / d ln k - 1| < 0.25)
    Also returns max_Q_sound.
    """
    tol_im = 1e-6 * max(p.kappa, p.mu_T, p.mu_K, 1.0)
    k_use = k_grid[k_grid >= p.k_min_box] if require_box else k_grid
    p_zero = CavityParams(**{**asdict(p), "g_tilde_override": 0.0, "g_tilde_K": 0.0, "mu_R": 0.0})

    max_Q = 0.0
    for k in k_use:
        es = exact_modes_yukawa2d(float(k), p)
        im_k = float(np.max(es.imag))
        if im_k > tol_im:
            return 0, 0.0

    # Check for a shifted mode with acoustic slope at k*xi <= 1.5.
    if p.mu_tot <= 0.0 or not math.isfinite(p.xi):
        return 1, 0.0
    k_hi = 1.5 / p.xi
    k_sound = k_use[k_use <= k_hi]
    for k in k_sound:
        kf = float(k)
        eps = 0.5 * p.hbar_over_m * kf**2
        w = photonic_eigenmode(kf, p, model="yukawa2d")
        if w is None or w.real <= 1.25 * eps:
            continue
        # Compare vs g=0 baseline to exclude g=0 Erglis relaxation oscillation!
        w0 = photonic_eigenmode(kf, p_zero, model="yukawa2d")
        if w0 is not None and w0.real > 0:
            if abs(w.real - w0.real) / max(w0.real, eps) < 0.25:
                continue
        Q = float(w.real / (2.0 * abs(w.imag))) if abs(w.imag) > 0 else math.inf
        if Q <= Q_min:
            continue
        # Check linear acoustic slope |d ln Re(w) / d ln k - 1| < 0.25
        wp = photonic_eigenmode(kf * 1.03, p, model="yukawa2d")
        if wp is None or wp.real <= 0:
            continue
        slope = (math.log(wp.real) - math.log(w.real)) / math.log(1.03)
        if abs(slope - 1.0) < 0.25:
            if Q > max_Q:
                max_Q = Q
    return (2 if max_Q > Q_min else 1), max_Q


def compute_phase_grid_g_vs_wth(
    n_g: int = 36, n_w: int = 44, n0_2d: float = 100e12, require_box: bool = True
):
    """Map (g_tilde_T, omega_th / kappa) at Bonn dye-microcavity ratios, up to k_0 = 2.9 um^-1 trap cutoff."""
    psets = make_parameter_sets()
    base = psets["busley2022_box_stein"]
    g_vals = np.geomspace(1e-7, 1e-1, n_g)
    w_vals = np.geomspace(1e-9, 1e7, n_w)  # omega_th / kappa up to 1e7 (tau_th ~ 3e-17 s!)
    k_grid = np.geomspace(base.k_min_box if require_box else 1e2, 2.9e6, 48)

    state = np.zeros((n_w, n_g), dtype=int)
    maxQ = np.zeros((n_w, n_g), dtype=float)
    for iw, wr in enumerate(w_vals):
        tau = 1.0 / (wr * base.kappa)
        for ig, gv in enumerate(g_vals):
            p = CavityParams(
                **{
                    **asdict(base),
                    "n0_2d": n0_2d,
                    "g_tilde_override": float(gv),
                    "g_tilde_K": 0.0,
                    "tau_th": float(tau),
                    "eta_KS": base.eta_KS,
                }
            )
            st, qv = classify_point(p, k_grid, require_box=require_box, Q_min=0.5)
            state[iw, ig] = st
            maxQ[iw, ig] = qv
    return g_vals, w_vals, state, maxQ


def compute_phase_grid_mu_vs_Geff(n_mu: int = 34, n_Ge: int = 34, omega_th_over_kappa: float = 1.35e-4):
    """
    Map (mu_T / kappa, Gamma_eff / kappa) for retarded thermo-optic BEC with fast reservoir
    (Dirichlet-like omega_th/kappa = 1.35e-4, matching tau_1 = 2.22 us and kappa = 3.33 GHz),
    plus the separate adiabatic bulk Routh-Hurwitz curve.
    """
    psets = make_parameter_sets()
    base = psets["busley2022_box_dirichlet"]
    kappa = base.kappa
    tau = 1.0 / (omega_th_over_kappa * kappa)
    mu_vals = np.geomspace(1e-2, 1e4, n_mu)  # mu_T / kappa
    Ge_vals = np.geomspace(1e-3, 1.0, n_Ge)  # Gamma_c <= gamma_R
    k_grid = np.unique(np.r_[np.geomspace(1e2, 2.9e6, 40), base.k_min_box])

    state_box = np.zeros((n_Ge, n_mu), dtype=int)
    state_bulk = np.zeros((n_Ge, n_mu), dtype=int)
    gR_fast = 1e2 * kappa
    for iG, Ge_r in enumerate(Ge_vals):
        Ge = Ge_r * kappa
        Gamma_c = Ge * gR_fast / kappa
        for im, mu_r in enumerate(mu_vals):
            mu = mu_r * kappa
            gt = mu / (base.hbar_over_m * base.n0_2d)
            p = CavityParams(
                **{
                    **asdict(base),
                    "g_tilde_override": float(gt),
                    "g_tilde_K": 0.0,
                    "tau_th": float(tau),
                    "gamma_R": gR_fast,
                    "Gamma_c": Gamma_c,
                    "D_th": 0.0,  # isolate pure retardation for exact RH comparison
                    "eta_KS": 0.0,
                }
            )
            st_b, _ = classify_point(p, k_grid, require_box=False, Q_min=0.5)
            st_x, _ = classify_point(p, k_grid, require_box=True, Q_min=0.5)
            state_bulk[iG, im] = st_b
            state_box[iG, im] = st_x

    # Adiabatic bulk Routh-Hurwitz curve: mu_T / kappa = Ge_r * sqrt(1 + Ge_r / omega_th_over_kappa)
    rh_mu_over_kappa = Ge_vals * np.sqrt(1.0 + Ge_vals / omega_th_over_kappa)
    return mu_vals, Ge_vals, state_bulk, state_box, rh_mu_over_kappa


def compute_protocol2_phase_and_stability(n_mu: int = 24, n_l: int = 24):
    """
    Protocol II: Static defect in uniform flow at M = 0.5 (omega_lab = 0),
    mapping (mu_T / kappa, l_th / xi) for backscattering suppression R_bs_ring(M=0.5),
    and checking Doppler-shifted growth in the single-pole model with tau_th = l_th^2 / D_th.
    """
    psets = make_parameter_sets()
    base = psets["busley2022_box_dirichlet"]
    kappa = base.kappa
    sigma_D = 2.0e-6
    V0_J = 1e-24
    mu_vals = np.geomspace(1e-2, 1e3, n_mu)  # mu_T / kappa
    l_xi_vals = np.geomspace(1e-2, 3e1, n_l)  # l_th / xi

    R_bs = np.zeros((n_l, n_mu))
    unstable_doppler = np.zeros((n_l, n_mu), dtype=bool)
    thetas_d = np.linspace(0.0, math.pi, 7)

    for il, lx in enumerate(l_xi_vals):
        for im, mu_r in enumerate(mu_vals):
            mu = mu_r * kappa
            gt = mu / (base.hbar_over_m * base.n0_2d)
            xi = math.sqrt(base.hbar_over_m / (2.0 * mu))
            l_th = lx * xi
            tau = l_th**2 / base.D_th
            p = CavityParams(
                **{
                    **asdict(base),
                    "g_tilde_override": float(gt),
                    "g_tilde_K": 0.0,
                    "tau_th": float(tau),
                }
            )
            v0 = 0.5 * p.c_s
            row = ring_comparison(v0, p, V0_J, sigma_D, model="yukawa2d", gamma_reg=0.0, nk=12, nt=12)
            R_bs[il, im] = row["R_bs_rayleigh_ring"]
            # Check Doppler-shifted dynamic stability at v0 = 0.5 c_s over k >= k_box
            ks_chk = np.geomspace(p.k_min_box, 2.9e6, 24)
            max_im = -np.inf
            for kk in ks_chk:
                for th in thetas_d:
                    es = exact_modes_yukawa2d(float(kk), p, v0_dot_k=float(kk * v0 * math.cos(th)))
                    im_v = float(np.max(es.imag))
                    if im_v > max_im:
                        max_im = im_v
            unstable_doppler[il, im] = max_im > 1e-6 * kappa

    return mu_vals, l_xi_vals, R_bs, unstable_doppler


def check_realistic_protocol2_doppler_and_glass():
    """
    Explicitly check Protocol II with glass3d under all three well-defined normalizations:
      (a) fixed modeled heating rate B_2d (L_sub_eff = 1 mm),
      (b) fixed input static g_tilde(0),
      (c) fixed input g_tilde(k_box),
    plus L_sub_eff sensitivity (0.5, 1.0, 2.0 mm) and Doppler-shifted dynamic stability.
    """
    psets = make_parameter_sets()
    model_map = {
        k: ("dirichlet3d" if ("dirichlet" in k or k == "busley2022_high_n") else "yukawa2d") for k in psets
    }
    sigma_D = 2.0e-6
    V0_J = 1e-24
    out = {}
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
        v0 = 0.5 * p.c_s
        k0 = p.m_eff * v0 / HBAR
        # (a) fixed modeled heating rate B_2d
        tau_dir_exact = g0_dirichlet_factor(p.q_long) * p.L0**2 / p.D_th
        tau_g = glass3d_tau_eff(p)
        g_dir_0 = p.m_eff * (p.g_T * tau_dir_exact * p.B_2d) / HBAR**2
        g_g_0 = p.m_eff * (p.g_T * tau_g * p.B_2d) / HBAR**2
        dT_g_0 = tau_g * p.B_2d * p.n0_2d
        F_g_2k0 = float(thermal_kernel(2.0 * k0, 0.0, p, model="glass3d").real)
        F_d_2k0 = float(thermal_kernel(2.0 * k0, 0.0, p, model="dirichlet3d").real)
        ratio_2k0_B = (g_g_0 * F_g_2k0) / (g_dir_0 * F_d_2k0)
        p_gB = CavityParams(**{**asdict(p), "g_tilde_override": g_g_0})
        row_gB = ring_comparison(v0, p_gB, V0_J, sigma_D, model="glass3d", gamma_reg=0.0, nk=24, nt=24)
        # (b) fixed g_tilde(0) = p.g_tilde_T
        row_g0 = ring_comparison(v0, p, V0_J, sigma_D, model="glass3d", gamma_reg=0.0, nk=24, nt=24)
        # (c) fixed g_tilde(k_box) = p.g_tilde_T
        Fkbox = float(thermal_kernel(p.k_min_box, 0.0, p, model="glass3d").real)
        p_gk = CavityParams(**{**asdict(p), "g_tilde_override": p.g_tilde_T / Fkbox})
        row_gk = ring_comparison(v0, p_gk, V0_J, sigma_D, model="glass3d", gamma_reg=0.0, nk=24, nt=24)

        # Doppler-shifted dynamic stability at v0 = 0.5 c_s (in the primary model)
        ks_all = np.unique(np.r_[np.geomspace(1e2, 2.9e6, 96), p.k_min_box])
        thetas = np.linspace(0.0, math.pi, 17)
        max_im_all = -np.inf
        max_im_box = -np.inf
        for kk in ks_all:
            for th in thetas:
                vk = float(kk * v0 * math.cos(th))
                es = (
                    exact_modes_dirichlet3d(float(kk), p, n_modes_T=25, v0_dot_k=vk)
                    if model == "dirichlet3d"
                    else exact_modes_yukawa2d(float(kk), p, v0_dot_k=vk)
                )
                imv = float(np.max(es.imag))
                if imv > max_im_all:
                    max_im_all = imv
                if kk >= p.k_min_box and imv > max_im_box:
                    max_im_box = imv
        from spectrum_and_stability import K_B, T_ROOM

        G_abs = 2.0 * K_B * T_ROOM * p.eta_KS / HBAR
        l_mfp = v0 / G_abs if G_abs > 0 else math.inf
        out[key] = {
            "primary_model": model,
            "v0_0p5_cs_m_s": float(v0),
            "tau_dir_exact_s": float(tau_dir_exact),
            "tau_glass_1mm_s": float(tau_g),
            "glass3d_fixedB_g_dir_0": float(g_dir_0),
            "glass3d_fixedB_g_glass_0": float(g_g_0),
            "glass3d_fixedB_dT_K": float(dT_g_0),
            "glass3d_fixedB_ratio_2k0_vs_dir": float(ratio_2k0_B),
            "glass3d_fixedB_R_bs_ring_M0.5": row_gB["R_bs_rayleigh_ring"],
            "glass3d_fixedg0_R_bs_ring_M0.5": row_g0["R_bs_rayleigh_ring"],
            "glass3d_fixedgkbox_g0": float(p.g_tilde_T / Fkbox),
            "glass3d_fixedgkbox_R_bs_ring_M0.5": row_gk["R_bs_rayleigh_ring"],
            "doppler_max_Im_all_k": max_im_all,
            "doppler_max_Im_box_k": max_im_box,
            "doppler_stable_all": bool(max_im_all <= 1e-6 * p.kappa),
            "doppler_stable_box": bool(max_im_box <= 1e-6 * p.kappa),
            "l_mfp_at_0p5cs_um": float(l_mfp * 1e6),
            "l_mfp_over_Lbox": float(l_mfp / p.L_box),
        }
    return out


def compute_sensitivity_checks():
    """Quantify eta_KS stabilization at tau_th=9.50 fs and 583 nm Gamma_eff sensitivity."""
    base = make_parameter_sets()["busley2022_box_stein"]
    k_grid = np.geomspace(1e2, 2.9e6, 64)
    eta_chk = {}
    for eta_val in [0.0, base.eta_KS]:
        pt = CavityParams(
            **{
                **asdict(base),
                "n0_2d": 100e12,
                "g_tilde_override": 1.47e-5,
                "g_tilde_K": 0.0,
                "tau_th": 9.50e-15,
                "eta_KS": eta_val,
            }
        )
        max_im = max(
            float(np.max(exact_modes_yukawa2d(float(k), pt).imag)) for k in k_grid[k_grid >= pt.k_min_box]
        )
        eta_chk[f"eta_{eta_val:.2e}"] = max_im
    ge_chk = {}
    for Ge in [0.18e9, base.Gamma_eff]:
        gR = base.gamma_R
        Gc = Ge * gR / base.kappa
        g_min = None
        for gv in np.geomspace(1e-6, 1e-4, 41):
            pt = CavityParams(
                **{
                    **asdict(base),
                    "n0_2d": 100e12,
                    "g_tilde_override": 0.0,
                    "g_tilde_K": float(gv),
                    "tau_th": 0.0,
                    "Gamma_c": Gc,
                }
            )
            st, _ = classify_point(pt, k_grid, require_box=True, Q_min=0.5)
            if st == 2:
                g_min = float(gv)
                break
        ge_chk[f"Gamma_eff_{Ge:.2e}"] = {"g_tilde_inst_min_n100": g_min}
    Lsub_chk = {}
    psets = make_parameter_sets()
    for key in ["busley2022_high_n", "erglis2025_cw_dirichlet"]:
        p = psets[key]
        k0 = p.m_eff * 0.5 * p.c_s / HBAR
        rows = {}
        for Lsub in [0.5e-3, 1.0e-3, 2.0e-3]:
            pt = CavityParams(**{**asdict(p), "L_sub_eff": Lsub})
            tg = glass3d_tau_eff(pt)
            gg = pt.m_eff * (pt.g_T * tg * pt.B_2d) / HBAR**2
            dT = tg * pt.B_2d * pt.n0_2d
            geff_2k0 = gg * float(thermal_kernel(2.0 * k0, 0.0, pt, model="glass3d").real)
            rows[f"Lsub_{Lsub * 1e3:.1f}mm"] = {
                "tau_g_us": tg * 1e6,
                "g_g_0": gg,
                "dT_K": dT,
                "g_eff_2k0": geff_2k0,
            }
        Lsub_chk[key] = rows
    return {"eta_KS_at_9p5fs": eta_chk, "Gamma_eff_sensitivity": ge_chk, "L_sub_eff_sensitivity": Lsub_chk}


def compute_grid_thresholds(include_lower_edge=False):
    """First sampled omega_th/kappa and g_tilde passing the acoustic tests on the posted grids."""
    psets = make_parameter_sets()
    base = psets["busley2022_box_stein"]
    k_grid = np.geomspace(1e2, 2.9e6, 64)  # real mirror trap cutoff k_0 = 2.9 um^-1
    if include_lower_edge:
        k_grid = np.unique(np.r_[k_grid, base.k_min_box])
    thresholds = {}
    for n0 in [100e12] if include_lower_edge else [10e12, 100e12, 1000e12]:
        min_wth_any = None
        min_g_any = None
        for wr in np.geomspace(1e1, 1e8, 43):
            tau = 1.0 / (wr * base.kappa)
            for gv in np.geomspace(1e-7, 1e-1, 37):
                p = CavityParams(
                    **{
                        **asdict(base),
                        "n0_2d": n0,
                        "g_tilde_override": float(gv),
                        "g_tilde_K": 0.0,
                        "tau_th": float(tau),
                    }
                )
                st, _ = classify_point(p, k_grid, require_box=True, Q_min=0.5)
                if st == 2:
                    if min_wth_any is None or wr < min_wth_any:
                        min_wth_any = float(wr)
                    if min_g_any is None or gv < min_g_any:
                        min_g_any = float(gv)
        # Also at instantaneous limit (tau_th = 0, via g_tilde_K = gv to avoid 1/tau overflow)
        min_g_inst = None
        for gv in np.geomspace(1e-8, 1e-1, 71):
            p = CavityParams(
                **{
                    **asdict(base),
                    "n0_2d": n0,
                    "g_tilde_override": 0.0,
                    "g_tilde_K": float(gv),
                    "tau_th": 0.0,
                }
            )
            st, _ = classify_point(p, k_grid, require_box=True, Q_min=0.5)
            if st == 2:
                min_g_inst = float(gv)
                break
        thresholds[f"n0_{int(n0 * 1e-12)}um2"] = {
            "min_omega_th_over_kappa": min_wth_any,
            "max_tau_th_s": (1.0 / (min_wth_any * base.kappa)) if min_wth_any else None,
            "min_g_tilde_retarded": min_g_any,
            "min_g_tilde_instant_with_loss": min_g_inst,
        }
    return thresholds


def compute_refined_sound_limits():
    """Refined continuous-band limits of the single-pole 80 um box acoustic diagnostic.

    At fixed kappa, Gamma_c, gamma_R, D_th and eta_KS with zero Kerr coupling, the
    linear spectrum and diagnostic depend on g_tilde_T and n0 only through g_tilde_T * n0.
    The lowest passing coupling is controlled by the acoustic-slope criterion at k = pi/L;
    the longest passing thermal time is the short-time dynamical instability onset
    tau_onset(g_tilde_T * n0), which decreases monotonically with g_tilde_T * n0.
    """
    from stability_window import K_MAX, certify, largest_growth

    base = make_parameter_sets()["busley2022_box_stein"]
    ks_stab = np.geomspace(base.k_min_box, K_MAX, 129)

    def local_slope(k: float, p: CavityParams, exact: bool = False) -> tuple[float, complex]:
        w = photonic_eigenmode(k, p, model="yukawa2d")
        if w is None or w.real <= 0:
            raise ArithmeticError("Missing photonic mode")
        if not exact:
            wp = photonic_eigenmode(k * 1.03, p, model="yukawa2d")
            sl = (math.log(wp.real) - math.log(w.real)) / math.log(1.03)
        else:
            h = 1e-4
            wp = photonic_eigenmode(k * (1 + h), p, model="yukawa2d")
            wm = photonic_eigenmode(k * (1 - h), p, model="yukawa2d")
            sl = (math.log(wp.real) - math.log(wm.real)) / math.log((1 + h) / (1 - h))
        return sl, w

    def onset_time(p_base: CavityParams, gn_um2: float, ks: np.ndarray = ks_stab, tol: float = 0.0):
        pt = replace(p_base, n0_2d=100e12, g_tilde_override=gn_um2 * 1e-2, g_tilde_K=0.0)
        # Asymptotic onset is tau ~ eta_KS / mu_T; bracket tightly around it.
        tau_est = max(pt.eta_KS / max(pt.mu_T, 1.0), 1e-18)
        lo, hi = 0.5 * tau_est, 2.0 * tau_est
        while largest_growth(pt, lo, ks, refine=False)[0] > tol and lo > 1e-24:
            lo *= 0.25
        while largest_growth(pt, hi, ks, refine=False)[0] <= tol and hi < 1e-9:
            hi *= 4.0
        tau = math.exp(
            brentq(
                lambda lt: largest_growth(pt, math.exp(lt), ks, refine=True)[0] - tol,
                math.log(lo),
                math.log(hi),
                xtol=1e-11,
            )
        )
        _, k_on = largest_growth(pt, tau, ks, refine=True)
        return tau, k_on

    def solve_corner(p_base: CavityParams, exact: bool = False, tol_mode: bool = False, mult_k: float = 1.0):
        lo, hi = 0.9e-3 * mult_k**2, 1.6e-3 * mult_k**2
        k_eval = mult_k * p_base.k_min_box
        # Instantaneous limit (tau_th = 0 via g_tilde_K) seeds the fixed-point solve.
        gn_inst = brentq(
            lambda gn: local_slope(
                k_eval,
                replace(p_base, n0_2d=100e12, g_tilde_override=0.0, g_tilde_K=gn * 1e-2, tau_th=0.0),
                exact=exact,
            )[0]
            - 1.25,
            lo,
            hi,
            xtol=1e-13,
        )
        # Slope varies by ~1e-7 across tau in [0, tau_onset], so alternating
        # tau_onset(gn) and slope(gn, tau_onset)=1.25 converges to <1e-13 in 3 steps.
        gn_min = gn_inst
        tau_max, k_on = 0.0, 0.0
        for _ in range(3):
            pt = replace(p_base, n0_2d=100e12, g_tilde_override=gn_min * 1e-2, g_tilde_K=0.0)
            tol = 1e-6 * max(pt.kappa, pt.mu_T, pt.mu_K, 1.0) if tol_mode else 0.0
            tau_max, k_on = onset_time(p_base, gn_min, tol=tol)
            tau_eval = tau_max * (1.0 - 1e-8)
            gn_min = brentq(
                lambda gn: local_slope(
                    k_eval,
                    replace(p_base, n0_2d=100e12, g_tilde_override=gn * 1e-2, g_tilde_K=0.0, tau_th=tau_eval),
                    exact=exact,
                )[0]
                - 1.25,
                lo,
                hi,
                xtol=1e-13,
            )
        pt = replace(p_base, n0_2d=100e12, g_tilde_override=gn_min * 1e-2, g_tilde_K=0.0)
        tol = 1e-6 * max(pt.kappa, pt.mu_T, pt.mu_K, 1.0) if tol_mode else 0.0
        tau_max, k_on = onset_time(p_base, gn_min, tol=tol)
        ps = replace(pt, tau_th=tau_max * (1.0 - 1e-8))
        p0 = replace(ps, g_tilde_override=0.0, g_tilde_K=0.0, mu_R=0.0)
        sl, w = local_slope(k_eval, ps, exact=exact)
        w0 = photonic_eigenmode(k_eval, p0, model="yukawa2d")
        eps = 0.5 * ps.hbar_over_m * k_eval**2
        assert abs(sl - 1.25) < 1e-9
        return {
            "min_g_tilde_n0_um_minus2": float(gn_min),
            "instantaneous_min_g_tilde_n0_um_minus2": float(gn_inst),
            "min_mu_T_over_kappa": float(ps.mu_T / ps.kappa),
            "max_tau_th_s": float(tau_max),
            "min_omega_th_over_kappa": float(1.0 / (ps.kappa * tau_max)),
            "k_onset_m_inv": float(k_on),
            "slope_at_k_eval": float(sl),
            "Q_at_k_eval": float(w.real / (2.0 * abs(w.imag))),
            "Re_over_eps_at_k_eval": float(w.real / eps),
            "rel_shift_vs_g0_at_k_eval": float(abs(w.real - w0.real) / max(w0.real, eps)),
            "k_eval_times_xi": float(k_eval * ps.xi),
        }

    # Exact global stability-envelope check via the quadratic-in-m Hurwitz polynomial.
    # Since H(x, u; m) = A(x, u) m^2 + B(x, u) m + C(x, u) with C > 0 and
    # A(x, u) = 4 u^2 (x + eta r) [(1 + eta^2) eta (u + d x) - (1 - eta^2) x],
    # A(x_max, u) < 0 for all tau_th > 0.00452 fs rules out re-entrant stability
    # for arbitrarily large g_tilde_T * n0 -> inf and yields the unique exact
    # upper bound m_max(u) = inf_{x in [x_lo, x_hi]} m_+(x, u).
    xs_env = np.geomspace(
        0.5 * base.hbar_over_m * base.k_min_box**2 / base.kappa,
        0.5 * base.hbar_over_m * K_MAX**2 / base.kappa,
        1025,
    )
    ks_env = np.geomspace(base.k_min_box, K_MAX, 65)
    eps_env = 0.5 * base.hbar_over_m * ks_env**2
    r_v = base.gamma_R / base.kappa
    c_v = base.Gamma_c / base.kappa
    d_v = 2.0 * base.D_th / base.hbar_over_m

    def compute_global_envelope(eta_val: float, tau_start: float):
        a_v = 1.0 + eta_val**2
        xl, xh = float(xs_env[0]), float(xs_env[-1])
        u_conc_xl = ((1.0 - eta_val**2) / (eta_val * a_v) - d_v) * xl
        u_conc_xh = ((1.0 - eta_val**2) / (eta_val * a_v) - d_v) * xh
        tau_conc_all_x = 1.0 / (base.kappa * u_conc_xl)
        tau_conc_xmax = 1.0 / (base.kappa * u_conc_xh)

        # Exact u -> 0 limit of w = m * u = mu_T / (kappa^2 * tau_th)
        g0 = d_v * xs_env
        a3_0 = a_v * (g0 + r_v) + 2.0 * eta_val * xs_env
        a2_0 = a_v * r_v * g0 + 2.0 * eta_val * xs_env * (r_v + g0) + xs_env**2 + c_v
        a1_0 = 2.0 * eta_val * xs_env * r_v * g0 + xs_env**2 * (r_v + g0) + c_v * g0
        a0_0 = xs_env**2 * r_v * g0
        A0 = 4.0 * (xs_env + eta_val * r_v) * (a_v * eta_val * g0 - (1.0 - eta_val**2) * xs_env)
        B0 = (
            a3_0 * (2.0 * eta_val * a1_0 + 2.0 * (xs_env + eta_val * r_v) * a2_0)
            - 2.0 * a_v * a1_0 * (2.0 * (xs_env + eta_val * r_v))
            - a3_0**2 * (2.0 * xs_env * r_v)
        )
        C0 = a3_0 * a2_0 * a1_0 - a_v * a1_0**2 - a3_0**2 * a0_0
        assert np.all(A0 < 0.0) and np.all(C0 > 0.0)
        w_inf_arr = 2.0 * C0 / (-B0 + np.sqrt(B0**2 - 4.0 * A0 * C0))
        w_inf = float(np.min(w_inf_arr))

        # Bare g=0 reference shift on the box band
        p_g0 = replace(base, n0_2d=100e12, g_tilde_override=0.0, g_tilde_K=0.0, eta_KS=eta_val)
        eigs_g0 = np.array([exact_modes_yukawa2d(float(k), p_g0) for k in ks_env])
        g0_re_eps = float(np.max(eigs_g0.real / eps_env[:, None]))

        env_taus = np.geomspace(tau_start, 1e6, 96)
        env_max_re_over_eps = 0.0
        env_long_time_re_over_eps = 0.0
        min_sl_ex = math.inf
        min_sl_fd = math.inf
        env_any_pass = False
        for tau in env_taus:
            u_v = 1.0 / (base.kappa * float(tau))
            g_v = u_v + d_v * xs_env
            a3_v = a_v * (g_v + r_v) + 2.0 * eta_val * xs_env
            a2_v = a_v * r_v * g_v + 2.0 * eta_val * xs_env * (r_v + g_v) + xs_env**2 + c_v
            a1_v = 2.0 * eta_val * xs_env * r_v * g_v + xs_env**2 * (r_v + g_v) + c_v * g_v
            a0_v = xs_env**2 * r_v * g_v
            A_v = 4.0 * u_v**2 * (xs_env + eta_val * r_v) * (a_v * eta_val * g_v - (1.0 - eta_val**2) * xs_env)
            B_v = (
                a3_v * (2.0 * u_v * eta_val * a1_v + 2.0 * u_v * (xs_env + eta_val * r_v) * a2_v)
                - 2.0 * a_v * a1_v * (2.0 * u_v * (xs_env + eta_val * r_v))
                - a3_v**2 * (2.0 * u_v * xs_env * r_v)
            )
            C_v = a3_v * a2_v * a1_v - a_v * a1_v**2 - a3_v**2 * a0_v
            mask = A_v < 0.0
            assert np.any(mask) and np.all(C_v > 0.0)
            m_pos = 2.0 * C_v[mask] / (-B_v[mask] + np.sqrt(B_v[mask] ** 2 - 4.0 * A_v[mask] * C_v[mask]))
            m_crit = float(np.min(m_pos))
            gn_edge = m_crit * base.kappa / (base.hbar_over_m * 1e12) * (1.0 - 1e-7)
            pt = replace(
                base,
                n0_2d=100e12,
                g_tilde_override=gn_edge * 1e-2,
                g_tilde_K=0.0,
                eta_KS=eta_val,
                tau_th=float(tau),
            )
            eigs = np.array([exact_modes_yukawa2d(float(k), pt) for k in ks_env])
            re_eps = float(np.max(eigs.real / eps_env[:, None]))
            env_max_re_over_eps = max(env_max_re_over_eps, re_eps)
            if tau >= 1e-13:
                env_long_time_re_over_eps = max(env_long_time_re_over_eps, re_eps)
            sl_ex, _ = local_slope(pt.k_min_box, pt, exact=True)
            sl_fd, _ = local_slope(pt.k_min_box, pt, exact=False)
            min_sl_ex = min(min_sl_ex, sl_ex)
            min_sl_fd = min(min_sl_fd, sl_fd)
            if re_eps > 1.25 and sl_ex < 1.25:
                env_any_pass = True
        return {
            "tau_concave_xmax_s": float(tau_conc_xmax),
            "tau_concave_all_x_s": float(tau_conc_all_x),
            "exact_u0_limit_w_inf": w_inf,
            "g0_max_Re_over_eps": g0_re_eps,
            "tau_range_s": [float(tau_start), 1e6],
            "min_exact_slope_on_envelope": float(min_sl_ex),
            "min_fd1p03_slope_on_envelope": float(min_sl_fd),
            "max_Re_over_eps_on_stability_edge": float(env_max_re_over_eps),
            "max_Re_over_eps_tau_ge_0p1ps": float(env_long_time_re_over_eps),
            "any_passing_exact_slope_and_shift": bool(env_any_pass),
        }

    env_rounded = compute_global_envelope(2.55e-4, 1.675e-14)
    env_code = compute_global_envelope(base.eta_KS, 1.6725e-14)

    # Small Kerr background (g_tilde_K = 1e-8) sensitivity at the [k, 1.03k] corner.
    kerr_bg = {}
    for n0_um2 in (10.0, 100.0, 1000.0):
        pb_k = replace(base, n0_2d=n0_um2 * 1e12, g_tilde_K=1e-8, eta_KS=2.55e-4)
        gn_T_min = brentq(
            lambda gn: local_slope(
                pb_k.k_min_box,
                replace(pb_k, g_tilde_override=0.0, g_tilde_K=1e-8 + gn / n0_um2, tau_th=0.0),
                exact=False,
            )[0]
            - 1.25,
            0.9e-3,
            1.5e-3,
            xtol=1e-12,
        )
        pt_k = replace(pb_k, g_tilde_override=gn_T_min / n0_um2)
        tau_est = pb_k.eta_KS / pt_k.mu_T
        tau_k = math.exp(
            brentq(
                lambda lt: largest_growth(pt_k, math.exp(lt), ks_stab, refine=True)[0],
                math.log(0.5 * tau_est),
                math.log(2.0 * tau_est),
                xtol=1e-11,
            )
        )
        kerr_bg[f"n0_{int(n0_um2)}um2"] = {
            "g_tilde_K_n0_um_minus2": 1e-8 * n0_um2,
            "min_g_tilde_T_n0_um_minus2": float(gn_T_min),
            "max_tau_th_s": float(tau_k),
        }

    result = {
        "model": "yukawa2d, 80 um box, g_tilde_K = mu_R = b_R = D_M = 0, k in [pi/L, 2.9 um^-1]",
        "kappa_s_inv": base.kappa,
        "Gamma_c_s_inv": base.Gamma_c,
        "gamma_R_s_inv": base.gamma_R,
        "D_th_m2_s": base.D_th,
        "hbar_over_m_m2_s": base.hbar_over_m,
        "Gamma_eff_s_inv": base.Gamma_eff,
        "k_band_m_inv": [base.k_min_box, K_MAX],
        "tau_interval_s": [1e-15, 0.1],
        "long_time_recovery_check": {
            "tau_range_s": [1e-13, 1e6],
            "g_tilde_n0_scope": "all positive couplings via exact quadratic-in-m Hurwitz bound",
            "max_Re_over_eps_among_stable_samples": max(
                env_rounded["max_Re_over_eps_tau_ge_0p1ps"], env_code["max_Re_over_eps_tau_ge_0p1ps"]
            ),
            "any_above_1p25": bool(
                max(env_rounded["max_Re_over_eps_tau_ge_0p1ps"], env_code["max_Re_over_eps_tau_ge_0p1ps"]) > 1.25
            ),
        },
        "global_envelope_above_corner": {
            "method": "Exact quadratic-in-m Hurwitz root m_max(u) = inf_{x in [x_lo, x_hi]} m_+(x, u); A(x_max, u) < 0 rules out re-entrant stability for all g_tilde_T * n0 > 0 whenever tau_th > 0.00452 fs.",
            "rounded_eta": env_rounded,
            "as_in_code": env_code,
            "any_passing_exact_slope_and_shift": bool(
                env_rounded["any_passing_exact_slope_and_shift"] or env_code["any_passing_exact_slope_and_shift"]
            ),
        },
        "kerr_background_1e8_sensitivity_rounded_eta": kerr_bg,
    }

    for tag, eta in (("rounded_eta", 2.55e-4), ("as_in_code", base.eta_KS)):
        pb = replace(base, eta_KS=eta)
        fd_corner = solve_corner(pb, exact=False, tol_mode=False)
        fd_corner_tol = solve_corner(pb, exact=False, tol_mode=True)
        exact_corner = solve_corner(pb, exact=True, tol_mode=False)
        band_2x = solve_corner(pb, exact=False, tol_mode=False, mult_k=2.0)

        # Hurwitz certification at both corners, g_tilde*n0 = 1.2e-3, and 2*pi/L band
        p_corner_cert = replace(
            pb, n0_2d=100e12, g_tilde_override=round(fd_corner["min_g_tilde_n0_um_minus2"], 9) * 1e-2, g_tilde_K=0.0
        )
        p_exact_cert = replace(
            pb, n0_2d=100e12, g_tilde_override=round(exact_corner["min_g_tilde_n0_um_minus2"], 9) * 1e-2, g_tilde_K=0.0
        )
        p_1p2_cert = replace(pb, n0_2d=100e12, g_tilde_override=1.2e-5, g_tilde_K=0.0)
        p_2pi_cert = replace(
            pb, n0_2d=100e12, g_tilde_override=round(band_2x["min_g_tilde_n0_um_minus2"], 9) * 1e-2, g_tilde_K=0.0
        )
        cert_corner = certify(p_corner_cert)
        cert_exact = certify(p_exact_cert)
        cert_1p2 = certify(p_1p2_cert)
        cert_2pi = certify(p_2pi_cert)

        # Sampled boundary curve along tau_onset(g_tilde*n0)
        samples = []
        for gn in (1.20e-3, 1.47e-3, 2.00e-3, 5.00e-3, 1.00e-2, 1.00e-1, 1.00):
            tau_on, k_on = onset_time(pb, gn)
            ps = replace(pb, n0_2d=100e12, g_tilde_override=gn * 1e-2, g_tilde_K=0.0, tau_th=tau_on * (1.0 - 1e-8))
            sl_fd, w = local_slope(ps.k_min_box, ps, exact=False)
            sl_ex, _ = local_slope(ps.k_min_box, ps, exact=True)
            samples.append(
                {
                    "g_tilde_n0_um_minus2": gn,
                    "mu_T_over_kappa": float(ps.mu_T / ps.kappa),
                    "tau_onset_s": float(tau_on),
                    "omega_th_over_kappa_onset": float(1.0 / (ps.kappa * tau_on)),
                    "k_onset_m_inv": float(k_on),
                    "slope_fd1p03_at_kbox": float(sl_fd),
                    "slope_exact_at_kbox": float(sl_ex),
                    "Q_at_kbox": float(w.real / (2.0 * abs(w.imag))),
                }
            )

        # Gamma_eff = 0.18 GHz sensitivity at the [k, 1.03k] corner
        pb_lowG = replace(pb, Gamma_c=0.18e9 * pb.gamma_R / pb.kappa)
        lowG_corner = solve_corner(pb_lowG, exact=False, tol_mode=False)

        # UV cutoff independence at the corner (k_max = 1, 2.9, 10 um^-1)
        uv_chk = {}
        for k_hi in (1.0e6, 2.9e6, 1.0e7):
            tau_u, k_u = onset_time(pb, fd_corner["min_g_tilde_n0_um_minus2"], ks=np.geomspace(pb.k_min_box, k_hi, 129))
            uv_chk[f"kmax_{k_hi * 1e-6:.1f}um_inv"] = {"tau_onset_s": float(tau_u), "k_onset_m_inv": float(k_u)}

        result[tag] = {
            "eta_KS": eta,
            "fd1p03_corner": fd_corner,
            "fd1p03_corner_with_tol": {
                "min_g_tilde_n0_um_minus2": fd_corner_tol["min_g_tilde_n0_um_minus2"],
                "max_tau_th_s": fd_corner_tol["max_tau_th_s"],
            },
            "exact_dlnk_corner": exact_corner,
            "resolved_band_2piL_fd1p03": {
                "min_g_tilde_n0_um_minus2": band_2x["min_g_tilde_n0_um_minus2"],
                "max_tau_th_s": band_2x["max_tau_th_s"],
            },
            "hurwitz_certified_corner_window_s": cert_corner["unstable_window_s"],
            "hurwitz_certified_exact_corner_window_s": cert_exact["unstable_window_s"],
            "hurwitz_certified_1p2e3_window_s": cert_1p2["unstable_window_s"],
            "hurwitz_certified_2piL_window_s": cert_2pi["unstable_window_s"],
            "hurwitz_certificates": {
                "corner_fd1p03": {
                    "g_tilde_T": p_corner_cert.g_tilde_T,
                    "mu_T_s_inv": p_corner_cert.mu_T,
                    "eta_KS": eta,
                    "certificate": cert_corner,
                },
                "corner_exact": {
                    "g_tilde_T": p_exact_cert.g_tilde_T,
                    "mu_T_s_inv": p_exact_cert.mu_T,
                    "eta_KS": eta,
                    "certificate": cert_exact,
                },
                "gn_1p2e3": {
                    "g_tilde_T": p_1p2_cert.g_tilde_T,
                    "mu_T_s_inv": p_1p2_cert.mu_T,
                    "eta_KS": eta,
                    "certificate": cert_1p2,
                },
                "band_2piL": {
                    "g_tilde_T": p_2pi_cert.g_tilde_T,
                    "mu_T_s_inv": p_2pi_cert.mu_T,
                    "eta_KS": eta,
                    "certificate": cert_2pi,
                },
            },
            "boundary_samples": samples,
            "Gamma_eff_0p18GHz_fd1p03_corner": {
                "min_g_tilde_n0_um_minus2": lowG_corner["min_g_tilde_n0_um_minus2"],
                "max_tau_th_s": lowG_corner["max_tau_th_s"],
            },
            "uv_cutoff_check_at_corner": uv_chk,
        }
    return result


def map_edges(centers):
    """Geometric boundaries for a logarithmic grid of parameter samples."""
    logs = np.log(centers)
    step = logs[1] - logs[0]
    return np.exp(np.r_[logs - step / 2, logs[-1] + step / 2])


def make_figures(out_dir: Path, grid1, grid2, grid3, refined_limits=None):
    from matplotlib.colors import LogNorm
    from matplotlib.lines import Line2D

    dark, blue, orange, green = "#193651", "#10679a", "#b34924", "#0b806d"
    plt.rcParams.update(
        {
            "font.size": 9.5,
            "axes.labelsize": 10,
            "axes.titlesize": 11.2,
            "axes.titleweight": "bold",
            "axes.titlecolor": dark,
            "text.color": dark,
            "axes.labelcolor": dark,
            "axes.edgecolor": "#58707f",
            "legend.fontsize": 8.3,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "hatch.linewidth": 0.45,
        }
    )
    psets = make_parameter_sets()
    slow, mirrors = "busley2022_box_stein", "busley2022_box_dirichlet"
    dense, stein = "busley2022_high_n", "stein2019_harmonic"
    klaers, cw = "klaers2010_upper", "erglis2025_cw_dirichlet"
    styles = {
        slow: ("o", blue, "Busley, 0.1 s"),
        mirrors: ("s", orange, "Busley, Dirichlet"),
        stein: ("^", green, "Stein"),
        klaers: ("v", "#804598", "Klaers"),
        dense: ("P", "#24525a", "Busley, high density"),
        cw: ("D", "#9b4d64", "Erglis, CW"),
    }

    def marker(ax, key, x, y):
        mk, col, label = styles[key]
        ax.scatter(x, y, marker=mk, s=55, c=col, edgecolors="white", linewidths=0.8, zorder=5, label=label)

    # Figure 1. Colors in (a,b) are classes of a finite-grid diagnostic.
    fig, axes = plt.subplots(1, 3, figsize=(14.7, 5.1))
    fig.subplots_adjust(left=0.058, right=0.979, bottom=0.30, top=0.825, wspace=0.32)
    tones = ["#e79672", "#e0e9ee", "#4998bc"]
    cmap = ListedColormap(tones)
    g, w, sample, _ = grid1
    ax = axes[0]
    ax.pcolormesh(map_edges(g), map_edges(w), sample, cmap=cmap, vmin=-0.5, vmax=2.5)
    y_edges = map_edges(w)
    ax.set(
        xscale="log",
        yscale="log",
        ylim=(y_edges[0], y_edges[-1]),
        xlabel=r"Thermal coupling $\tilde g_T$",
        ylabel=r"Thermal rate $(\kappa\tau_{\rm th})^{-1}$",
    )
    ax.set_title("(a) Acoustic candidates in the box", loc="left", pad=8)
    ax.axvline(1e-6, color=dark, ls=":", lw=1.0)
    ax.text(1.18e-6, 0.04, "Box bound", fontsize=8.2, rotation=90, va="bottom")
    if refined_limits is not None:
        ref = refined_limits["as_in_code"]
        gn_c = ref["fd1p03_corner"]["min_g_tilde_n0_um_minus2"]
        w_c = ref["fd1p03_corner"]["min_omega_th_over_kappa"]
        g_line = [gn_c * 1e-2] + [s["g_tilde_n0_um_minus2"] * 1e-2 for s in ref["boundary_samples"]]
        w_line = [w_c] + [s["omega_th_over_kappa_onset"] for s in ref["boundary_samples"]]
        # Vertical left edge from corner to top of axis, plus onset boundary curve to the right
        ax.plot(
            [gn_c * 1e-2, gn_c * 1e-2] + g_line[1:],
            [y_edges[-1], w_c] + w_line[1:],
            color=dark,
            lw=1.35,
            ls="--",
            zorder=4,
            label="Refined boundary",
        )
    for key in [slow, mirrors, stein, klaers, cw]:
        p = psets[key]
        marker(ax, key, p.g_tilde_T, 1 / (p.tau_th * p.kappa))
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.256),
        frameon=False,
        ncol=2,
        columnspacing=1.2,
        handletextpad=0.32,
        borderaxespad=0.0,
    )

    mu, ge, wide, box, adiabatic = grid2
    ax = axes[1]
    ax.pcolormesh(map_edges(mu), map_edges(ge), box, cmap=cmap, vmin=-0.5, vmax=2.5)
    ax.contour(
        mu, ge, (wide == 0).astype(float), levels=[0.5], colors=[orange], linewidths=1.45, linestyles="--"
    )
    ax.plot(adiabatic, ge, color=dark, lw=1.7, label="Adiabatic bulk crossing")
    ax.set(
        xscale="log",
        yscale="log",
        xlim=(mu[0], mu[-1]),
        ylim=(ge[0], ge[-1]),
        xlabel=r"Interaction $\mu_T/\kappa$",
        ylabel=r"Reservoir damping $\Gamma_{\rm eff}/\kappa$",
    )
    ax.set_title("(b) Varying reservoir coupling", loc="left", pad=8)
    for key in [mirrors, dense, cw]:
        p = psets[key]
        marker(ax, key, p.mu_T / p.kappa, p.Gamma_eff / p.kappa)
    handles, labels = ax.get_legend_handles_labels()
    handles.insert(1, Line2D([0], [0], color=orange, lw=1.45, ls="--"))
    labels.insert(1, "Wide-grid growth boundary")
    ax.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.256),
        ncol=2,
        frameon=False,
        columnspacing=0.9,
        handletextpad=0.4,
        borderaxespad=0.0,
    )

    mu, lx, rings, growth = grid3
    ax = axes[2]
    pcm = ax.pcolormesh(
        map_edges(mu), map_edges(lx), rings, cmap="viridis", norm=LogNorm(vmin=1e-4, vmax=1.2)
    )
    ax.contour(
        mu,
        lx,
        rings,
        levels=[0.1, 0.5],
        colors=["white", "white"],
        linewidths=[1.1, 1.1],
        linestyles=["-", "--"],
    )
    if np.any(growth):
        ax.contourf(mu, lx, growth.astype(float), levels=[0.5, 1.5], colors="none", hatches=["///"])
        ax.contour(mu, lx, growth.astype(float), levels=[0.5], colors=[dark], linewidths=1.2)
    cb = fig.colorbar(pcm, ax=ax, pad=0.025, extend="min")
    cb.set_label(r"Ring intensity ratio $R_{\rm bs,ring}$", labelpad=5)
    ax.set(
        xscale="log",
        yscale="log",
        xlabel=r"Interaction $\mu_T/\kappa$",
        ylabel=r"Thermal range $\ell_{\rm th}/\xi$",
    )
    ax.set_title("(c) Formal static flow at Mach 0.5", loc="left", pad=8)
    for key in [slow, mirrors, dense, stein, klaers, cw]:
        p = psets[key]
        if lx[0] <= p.l_th / p.xi <= lx[-1] and mu[0] <= p.mu_T / p.kappa <= mu[-1]:
            marker(ax, key, p.mu_T / p.kappa, p.l_th / p.xi)
    handles, labels = ax.get_legend_handles_labels()
    handles.append(Patch(facecolor="white", edgecolor=dark, hatch="///"))
    labels.append("Growth in box")
    ax.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.55, -0.256),
        ncol=2,
        frameon=False,
        columnspacing=0.9,
        handletextpad=0.4,
        borderaxespad=0.0,
    )
    legend = [
        Patch(facecolor=col, label=txt)
        for col, txt in zip(tones, ["Growth above tolerance", "No sound candidate", "Sound candidate"])
    ]
    fig.legend(
        handles=legend, loc="upper center", ncol=3, bbox_to_anchor=(0.353, 0.988), frameon=False, fontsize=9.6
    )
    fig.savefig(out_dir / "fig1_phase_diagram.png", dpi=160, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)

    # Figure 2. Keep the two different force references in separate panels.
    fig, axes = plt.subplots(2, 2, figsize=(11.3, 8.3), layout="constrained")
    fig.get_layout_engine().set(h_pad=0.11, w_pad=0.09)
    ax = axes[0, 0]
    p_al = psets["alaeian2017_cw_dirichlet"]
    unit_D = CavityParams(**{**asdict(p_al), "D_th": 1.0})
    ks = np.geomspace(1e2, 4e5, 120)
    eps = 0.5 * p_al.hbar_over_m * ks**2
    kernel = thermal_kernel(ks, 0.0, p_al, model="dirichlet3d", n_max=201).real
    static = np.sqrt(eps * (eps + 2 * p_al.mu_T * kernel))
    scale = 2 * np.pi * 1e9
    for freq, label, col, ls in [
        (static, "Static nonlocal GP", blue, "--"),
        (None, r"Numerical $D_{\rm th}=1$ in SI", green, "-."),
        (None, "Solvent diffusivity", orange, "-"),
        (eps, "Free photon", dark, ":"),
    ]:
        if freq is None:
            p = unit_D if col == green else p_al
            freq = np.array([np.max(exact_modes_dirichlet3d(k, p, 25).real) for k in ks])
        ax.loglog(ks * 1e-6, freq / scale, color=col, ls=ls, lw=1.65, label=label)
    ax.axvline(p_al.k_min_box * 1e-6, color="#526776", ls=":", lw=0.95)
    ax.text(p_al.k_min_box * 1e-6 * 1.18, 1.35e-2, r"$\pi/L$" "\n40 µm", fontsize=8.2)
    ax.set(
        xlabel=r"Transverse momentum $k$ ($\mu\mathrm{m}^{-1}$)",
        ylabel=r"Frequency $\mathrm{Re}\,\omega/(2\pi)$ (GHz)",
        ylim=(1e-3, 5e2),
    )
    ax.set_title("(a) Dispersion with Alaeian parameters", loc="left")
    ax.legend(loc="upper left", frameon=False)

    drag = json.loads((out_dir / "drag_results.json").read_text())
    moving = drag["protocol1_realistic"]
    keys = (slow, mirrors, stein)
    ax = axes[0, 1]
    for key, ls in zip(keys, ["-", "--", "-."]):
        _, col, label = styles[key]
        row = moving[key]
        ax.plot(
            row["v_m_s"],
            row["F_over_ideal"],
            color=col,
            ls=ls,
            marker=".",
            markersize=2.7,
            lw=1.55,
            label=label,
        )
    if "kerr_only_busley" in moving:
        row_k = moving["kerr_only_busley"]
        ax.plot(
            row_k["v_m_s"],
            row_k["F_over_ideal"],
            color="#804598",
            ls=(0, (3, 1.2, 1, 1.2)),
            lw=1.45,
            label="Kerr only",
        )
    ax.axhline(1.0, color=dark, ls=":", lw=1.05, label="Ideal gas")
    ax.axhline(0.0, color=dark, lw=0.6)
    ax.set_yscale("symlog", linthresh=1.0)
    ratios = np.array([moving[key]["F_over_ideal"] for key in keys])
    ax.set_ylim(2.5 * np.min(ratios), 2.3 * np.max(ratios))
    ax.set(xscale="log", xlabel=r"Defect speed $v$ (m/s)", ylabel=r"Bulk drag $F/F_{\rm ideal}$")
    ax.set_title("(b) Moving defect, lossless reference", loc="left")
    ax.legend(loc="lower right", frameon=False, ncol=2, columnspacing=0.9, handletextpad=0.45)

    ax = axes[1, 0]
    ax.axvline(1.0, color=dark, lw=1.0, ls=":")
    for field, label, offset, marker_shape, col in [
        ("bulk", "Bulk", 0.145, "o", blue),
        ("box", "Box cutoff", -0.145, "s", orange),
    ]:
        vals = [moving[key]["at_0p5_cs_F_over_g0_" + field] for key in keys]
        ys = np.arange(2, -1, -1) + offset
        ax.scatter(vals, ys, color=col, marker=marker_shape, s=46, label=label, zorder=4)
        for x, y in zip(vals, ys):
            side = 1 if x <= 0.992 else -1
            ax.annotate(
                f"{x:.6f}",
                (x, y),
                xytext=(7 * side, 0),
                textcoords="offset points",
                ha="left" if side > 0 else "right",
                va="center",
                fontsize=9,
                color=col,
            )
    ax.set_yticks([2, 1, 0], [styles[key][2] for key in keys])
    ax.set(xlim=(0.976, 1.002), ylim=(-0.50, 2.53), xlabel=r"Matched force ratio $F/F_{g=0,\rm diss}$")
    ax.set_xticks([0.98, 0.985, 0.99, 0.995, 1.0])
    ax.grid(axis="x", alpha=0.20)
    ax.set_title(r"(c) Moving defect at $v=0.5c_s$, same losses", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False)

    ax = axes[1, 1]
    ax.axhline(1.0, color=dark, ls=":", lw=0.85)
    for key in [slow, mirrors, stein, klaers, dense]:
        mk, col, label = styles[key]
        rows = drag["protocol2_realistic"][key]["rows"]
        ax.plot(
            [r["M_cs"] for r in rows],
            [r["R_bs_rayleigh_ring"] for r in rows],
            color=col,
            marker=mk,
            ms=5,
            lw=1.35,
            label=label,
        )
    rows = drag["protocol2_lossless_ref"]
    ax.plot(
        [r["M_cs"] for r in rows],
        [r["R_bs_rayleigh_ring"] for r in rows],
        color=dark,
        ls="--",
        lw=1.4,
        label="Regulated local GP",
    )
    ax.set(
        yscale="log",
        ylim=(1.0e-4, 1.8),
        xlabel=r"Flow speed $v_0/c_s$",
        ylabel=r"Backward-ring ratio $R_{\rm bs,ring}$",
    )
    ax.set_xticks([0.2, 0.5, 0.8, 1.5])
    ax.set_title("(d) Stationary defect, formal flow response", loc="left")
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=3,
        frameon=False,
        columnspacing=1.0,
        handletextpad=0.5,
        fontsize=8.1,
    )
    fig.savefig(out_dir / "fig2_dispersion_and_drag.png", dpi=160)
    plt.close(fig)

    # Figure 3. These are reduced, dimensionless finite-time comparisons.
    pde = json.loads((out_dir / "pde_results.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), layout="constrained")
    fig.get_layout_engine().set(h_pad=0.10, w_pad=0.10)
    one = pde["drag_1d"]
    two = pde["drag_2d_subsonic_comparison"]
    cases = [
        (one["retarded_wake_v0.1"], "1D heat\n0.1"),
        (one["retarded_fast_v0.5"], "1D heat\n0.5"),
        (one["WC_dissipative_v0.5"], "1D local\n0.5"),
        (pde["drag_2d_convergence"]["L48_N96_dt0.04"], "2D heat\n0.1"),
        (two["retarded_TO_mu0.8"], "2D heat\n0.5"),
        (two["WC_dissipative_g0.8"], "2D local\n0.5"),
    ]
    ax = axes[0]
    x = np.arange(len(cases))
    f_pde = [1e6 * r["F_mean"] for r, _ in cases]
    f_lin = [1e6 * r["F_linear_theory" if "F_linear_theory" in r else "F_linear_2d"] for r, _ in cases]
    ax.bar(x - 0.18, f_pde, 0.36, label="Finite-time mean", color=blue)
    ax.bar(x + 0.18, f_lin, 0.36, label="Steady linear response", color="#db9354")
    ax.axhline(0.0, color=dark, lw=0.75)
    ax.set_xticks(x, [label for _, label in cases], fontsize=8.4)
    ax.set(ylabel=r"Force ($10^{-6}$)", xlabel="Interaction model and speed")
    ax.set_title("(a) Moving obstacle in the reduced model", loc="left")
    ax.legend(loc="upper right", frameon=False)
    ax = axes[1]
    for dim, label, col, mk, shift in [
        (1, r"1D, $t_{\rm end}=80$", blue, "o", -0.07),
        (2, r"2D, $t_{\rm end}=35$", orange, "s", 0.07),
    ]:
        series = pde[f"drag_{dim}d_convergence"]
        ax.scatter(
            np.arange(1, 1 + len(series)) + shift,
            [100 * r["rel_err"] for r in series.values()],
            c=col,
            label=label,
            marker=mk,
            s=42,
            zorder=4,
        )
    ax.set_xticks(range(1, 6))
    ax.set(
        xlabel="Run in each dimension (Section 7.3)",
        ylim=(0.0, 4.8),
        ylabel="Difference from steady response (%)",
        xlim=(0.6, 5.4),
    )
    ax.set_title(r"(b) Wake at $v=0.1$ across boxes and grids", loc="left")
    ax.legend(loc="upper right", frameon=False)
    ax.grid(axis="y", alpha=0.18)
    fig.savefig(out_dir / "fig3_pde_and_convergence.png", dpi=160)
    plt.close(fig)


def main():
    out_dir = Path(__file__).resolve().parent
    print("Computing sampled map 1: (g_tilde_T, omega_th/kappa)...")
    grid1 = compute_phase_grid_g_vs_wth(n_g=36, n_w=44, n0_2d=100e12, require_box=True)
    print("Computing sampled map 2: (mu_T/kappa, Gamma_eff/kappa)...")
    grid2 = compute_phase_grid_mu_vs_Geff(n_mu=34, n_Ge=34, omega_th_over_kappa=1.35e-4)
    print("Computing sampled map 3: Protocol II (mu_T/kappa, l_th/xi)...")
    grid3 = compute_protocol2_phase_and_stability(n_mu=24, n_l=24)
    print("Checking realistic Protocol II glass3d & Doppler stability...")
    doppler_info = check_realistic_protocol2_doppler_and_glass()
    print(json.dumps(doppler_info, indent=2))
    print("Computing sampled acoustic thresholds...")
    thresholds = compute_grid_thresholds()
    print(json.dumps(thresholds, indent=2))
    print("Computing refined continuous-band acoustic limits...")
    refined_limits = compute_refined_sound_limits()
    print(json.dumps(refined_limits, indent=2))
    print("Computing sensitivity checks...")
    sens = compute_sensitivity_checks()

    summary = {
        "grid_note": (
            "Counts describe sampled candidates. 'stable' means within the stated growth tolerance. "
            "The thresholds key preserves the coarse posted scan (37x43 parameter grid, 64 k values, filtered). "
            "The separate thresholds_with_lower_edge adds pi/L at n0=100 um^-2 on the same coarse parameter grid. "
            "The refined_sound_limits key gives the refined continuous-band diagnostic boundary "
            "(including k = pi/L, both [k, 1.03k] and exact local slopes, and Hurwitz checks). "
            "Figure 1 maps include pi/L. See stability_window.json for the fixed-coupling continuous-band test."
        ),
        "refined_sound_limits": refined_limits,
        "thresholds_with_lower_edge": compute_grid_thresholds(include_lower_edge=True),
        "thresholds": thresholds,
        "sensitivity_checks": sens,
        "protocol2_glass3d_and_doppler": doppler_info,
        "phase_grid_g_vs_wth_counts": {
            "unstable": int(np.sum(grid1[2] == 0)),
            "stable_no_sound": int(np.sum(grid1[2] == 1)),
            "stable_sound": int(np.sum(grid1[2] == 2)),
        },
        "phase_grid_mu_vs_Geff_counts_box": {
            "unstable": int(np.sum(grid2[3] == 0)),
            "stable_no_sound": int(np.sum(grid2[3] == 1)),
            "stable_sound": int(np.sum(grid2[3] == 2)),
        },
        "phase_grid_mu_vs_Geff_counts_bulk": {
            "unstable": int(np.sum(grid2[2] == 0)),
            "stable_no_sound": int(np.sum(grid2[2] == 1)),
            "stable_sound": int(np.sum(grid2[2] == 2)),
        },
    }
    # Include the plotted samples. The labels below also specify tuple order.
    summary["maps"] = {}
    for panel, data, labels in [
        ("a", grid1, ["g_tilde_T", "omega_th_over_kappa", "class", "max_Q"]),
        (
            "b",
            grid2,
            [
                "mu_T_over_kappa",
                "Gamma_eff_over_kappa",
                "class_wide",
                "class_box",
                "adiabatic_bulk_mu_T_over_kappa",
            ],
        ),
        ("c", grid3, ["mu_T_over_kappa", "ell_th_over_xi", "R_bs_ring", "growth_box"]),
    ]:
        summary["maps"][panel] = {label: array.tolist() for label, array in zip(labels, data)}
    summary["map_classes"] = {"0": "growth above tolerance", "1": "no candidate", "2": "sound candidate"}
    (out_dir / "phase_diagram_results.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print("Generating figures...")
    make_figures(out_dir, grid1, grid2, grid3, refined_limits=refined_limits)
    print("Done! Saved phase_diagram_results.json and fig1/fig2/fig3 PNGs.")


if __name__ == "__main__":
    main()
