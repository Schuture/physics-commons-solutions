#!/usr/bin/env python3
"""
Compute exact phase diagrams for superfluidity of a thermalized 2D dye-microcavity
photon BEC and generate publication-quality summary figures:
  - fig1_phase_diagram.png: (g_eff, omega_th/kappa), (mu_T/kappa, Gamma_eff/kappa),
    and Protocol II (mu_T/kappa, l_th/xi) with Doppler-shifted stability & glass3d check.
  - fig2_dispersion_and_drag.png: Alaeian 2017 Eq. (18) correction, Protocol I drag force
    (including giant negative thermal-wake anti-drag), and Protocol II backscattering.
  - fig3_pde_and_convergence.png: Nonlinear PDE vs linear theory & convergence check.

Also outputs exact boundary numbers (minimum omega_th/kappa, minimum g_tilde,
boiling limits, vortex healing length vs box size, Doppler stability of Protocol II)
to phase_diagram_results.json.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict
from pathlib import Path

import numpy as np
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
    landau_critical_velocity,
)
from drag_and_backscattering import (
    drag_and_backscattering_protocol2,
    ideal_drag_2d_gaussian,
)


def classify_point(p: CavityParams, k_grid: np.ndarray, require_box: bool = True, Q_min: float = 0.5) -> tuple[int, float]:
    """
    Classify a parameter point (yukawa2d) into:
      0 = dynamically unstable (max Im(omega) > 1e-6 * kappa)
      1 = stable, NO unambiguous Bogoliubov sound (overdamped / retarded / free-particle)
      2 = stable, unambiguous propagating sound (Q > Q_min, >25% shift from free & g=0,
          and local slope |d ln Re(w) / d ln k - 1| < 0.25)
    Also returns max_Q_sound.
    """
    tol_im = 1e-6 * max(p.kappa, p.mu_T, p.mu_K, 1.0)
    k_use = k_grid[k_grid >= p.k_min_box] if require_box else k_grid
    p_zero = CavityParams(**{**asdict(p), "g_tilde_override": 0.0, "g_tilde_K": 0.0, "mu_R": 0.0})

    max_im = -np.inf
    max_Q = 0.0
    for k in k_use:
        es = exact_modes_yukawa2d(float(k), p)
        im_k = float(np.max(es.imag))
        if im_k > max_im:
            max_im = im_k
    if max_im > tol_im:
        return 0, 0.0

    # Check acoustic sound window (below k_xi * 2)
    if p.mu_tot <= 0.0 or not math.isfinite(p.xi):
        return 1, 0.0
    k_hi = 1.5 / p.xi
    k_sound = k_use[k_use <= k_hi]
    for k in k_sound:
        kf = float(k)
        eps = 0.5 * p.hbar_over_m * kf ** 2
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


def compute_phase_grid_g_vs_wth(n_g: int = 36, n_w: int = 44, n0_2d: float = 100e12, require_box: bool = True):
    """Map (g_tilde_T, omega_th / kappa) at Bonn dye-microcavity ratios, up to k_0 = 2.9 um^-1 trap cutoff."""
    psets = make_parameter_sets()
    base = psets["busley2022_box_stein"]
    g_vals = np.geomspace(1e-7, 1e-1, n_g)
    w_vals = np.geomspace(1e-9, 1e7, n_w)  # omega_th / kappa up to 1e7 (tau_th ~ 3e-17 s!)
    k_grid = np.geomspace(1e2, 2.9e6, 48)

    state = np.zeros((n_w, n_g), dtype=int)
    maxQ = np.zeros((n_w, n_g), dtype=float)
    for iw, wr in enumerate(w_vals):
        tau = 1.0 / (wr * base.kappa)
        for ig, gv in enumerate(g_vals):
            p = CavityParams(**{
                **asdict(base),
                "n0_2d": n0_2d,
                "g_tilde_override": float(gv),
                "g_tilde_K": 0.0,
                "tau_th": float(tau),
                "eta_KS": base.eta_KS,
            })
            st, qv = classify_point(p, k_grid, require_box=require_box, Q_min=0.5)
            state[iw, ig] = st
            maxQ[iw, ig] = qv
    return g_vals, w_vals, state, maxQ


def compute_phase_grid_mu_vs_Geff(n_mu: int = 34, n_Ge: int = 34, omega_th_over_kappa: float = 1.35e-4):
    """
    Map (mu_T / kappa, Gamma_eff / kappa) for retarded thermo-optic BEC with fast reservoir
    (Dirichlet-like omega_th/kappa = 1.35e-4, matching tau_1 = 2.22 us and kappa = 3.33 GHz),
    plus exact analytical Routh-Hurwitz curve.
    """
    psets = make_parameter_sets()
    base = psets["busley2022_box_dirichlet"]
    kappa = base.kappa
    tau = 1.0 / (omega_th_over_kappa * kappa)
    mu_vals = np.geomspace(1e-2, 1e4, n_mu)      # mu_T / kappa
    Ge_vals = np.geomspace(1e-3, 1e1, n_Ge)      # Gamma_eff / kappa
    k_grid = np.geomspace(1e2, 2e6, 40)

    state_box = np.zeros((n_Ge, n_mu), dtype=int)
    state_bulk = np.zeros((n_Ge, n_mu), dtype=int)
    gR_fast = 1e2 * kappa
    for iG, Ge_r in enumerate(Ge_vals):
        Ge = Ge_r * kappa
        Gamma_c = Ge * gR_fast / kappa
        for im, mu_r in enumerate(mu_vals):
            mu = mu_r * kappa
            gt = mu / (base.hbar_over_m * base.n0_2d)
            p = CavityParams(**{
                **asdict(base),
                "g_tilde_override": float(gt),
                "g_tilde_K": 0.0,
                "tau_th": float(tau),
                "gamma_R": gR_fast,
                "Gamma_c": Gamma_c,
                "D_th": 0.0,  # isolate pure retardation for exact RH comparison
                "eta_KS": 0.0,
            })
            st_b, _ = classify_point(p, k_grid, require_box=False, Q_min=0.5)
            st_x, _ = classify_point(p, k_grid, require_box=True, Q_min=0.5)
            state_bulk[iG, im] = st_b
            state_box[iG, im] = st_x

    # Exact Routh-Hurwitz curve: mu_T / kappa = Ge_r * sqrt(1 + Ge_r / omega_th_over_kappa)
    rh_mu_over_kappa = Ge_vals * np.sqrt(1.0 + Ge_vals / omega_th_over_kappa)
    return mu_vals, Ge_vals, state_bulk, state_box, rh_mu_over_kappa


def compute_protocol2_phase_and_stability(n_mu: int = 24, n_l: int = 24):
    """
    Protocol II: Static defect in uniform flow at M = 0.5 (omega_lab = 0),
    mapping (mu_T / kappa, l_th / xi) for backscattering suppression R_bs_ring(M=0.5),
    and checking Doppler-shifted dynamic stability (assuming Dirichlet tau_th = l_th^2 / D_th).
    """
    psets = make_parameter_sets()
    base = psets["busley2022_box_dirichlet"]
    kappa = base.kappa
    sigma_D = 2.0e-6
    V0_J = 1e-24
    mu_vals = np.geomspace(1e-2, 1e3, n_mu)   # mu_T / kappa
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
            tau = l_th ** 2 / base.D_th
            p = CavityParams(**{
                **asdict(base),
                "g_tilde_override": float(gt),
                "g_tilde_K": 0.0,
                "tau_th": float(tau),
            })
            v0 = 0.5 * p.c_s
            row = drag_and_backscattering_protocol2(v0, p, V0_J, sigma_D, model="yukawa2d", gamma_reg=0.0, nk=96, ntheta=96)
            R_bs[il, im] = row["R_bs_rayleigh_ring"]
            # Check Doppler-shifted dynamic stability at v0 = 0.5 c_s over k >= k_box
            ks_chk = np.geomspace(p.k_min_box, 5.0 / xi, 12)
            max_im = -np.inf
            for kk in ks_chk:
                for th in thetas_d:
                    es = exact_modes_yukawa2d(float(kk), p, v0_dot_k=float(kk * v0 * math.cos(th)))
                    im_v = float(np.max(es.imag))
                    if im_v > max_im:
                        max_im = im_v
            unstable_doppler[il, im] = (max_im > 1e-6 * kappa)

    return mu_vals, l_xi_vals, R_bs, unstable_doppler


def check_realistic_protocol2_doppler_and_glass():
    """
    Explicitly check Protocol II with glass3d under all three well-defined normalizations:
      (a) fixed physical heating rate B_2d (true comparison to Dirichlet mirrors, L_sub_eff = 1 mm),
      (b) fixed measured static g_tilde(0),
      (c) fixed measured g_tilde(k_box),
    plus L_sub_eff sensitivity (0.5, 1.0, 2.0 mm) and Doppler-shifted dynamic stability.
    """
    psets = make_parameter_sets()
    model_map = {k: ("dirichlet3d" if ("dirichlet" in k or k == "busley2022_high_n") else "yukawa2d") for k in psets}
    sigma_D = 2.0e-6
    V0_J = 1e-24
    out = {}
    for key in ["busley2022_box_stein", "busley2022_box_dirichlet", "busley2022_high_n", "stein2019_harmonic", "klaers2010_upper", "erglis2025_cw_dirichlet"]:
        p = psets[key]
        model = model_map[key]
        v0 = 0.5 * p.c_s
        k0 = p.m_eff * v0 / HBAR
        # (a) fixed physical heating rate B_2d
        tau_dir_exact = g0_dirichlet_factor(p.q_long) * p.L0 ** 2 / p.D_th
        tau_g = glass3d_tau_eff(p)
        g_dir_0 = p.m_eff * (p.g_T * tau_dir_exact * p.B_2d) / HBAR ** 2
        g_g_0 = p.m_eff * (p.g_T * tau_g * p.B_2d) / HBAR ** 2
        dT_g_0 = tau_g * p.B_2d * p.n0_2d
        F_g_2k0 = float(thermal_kernel(2.0 * k0, 0.0, p, model="glass3d").real)
        F_d_2k0 = float(thermal_kernel(2.0 * k0, 0.0, p, model="dirichlet3d").real)
        ratio_2k0_B = (g_g_0 * F_g_2k0) / (g_dir_0 * F_d_2k0)
        p_gB = CavityParams(**{**asdict(p), "g_tilde_override": g_g_0})
        row_gB = drag_and_backscattering_protocol2(v0, p_gB, V0_J, sigma_D, model="glass3d", gamma_reg=0.0, nk=160, ntheta=160)
        # (b) fixed g_tilde(0) = p.g_tilde_T
        row_g0 = drag_and_backscattering_protocol2(v0, p, V0_J, sigma_D, model="glass3d", gamma_reg=0.0, nk=160, ntheta=160)
        # (c) fixed g_tilde(k_box) = p.g_tilde_T
        Fkbox = float(thermal_kernel(p.k_min_box, 0.0, p, model="glass3d").real)
        p_gk = CavityParams(**{**asdict(p), "g_tilde_override": p.g_tilde_T / Fkbox})
        row_gk = drag_and_backscattering_protocol2(v0, p_gk, V0_J, sigma_D, model="glass3d", gamma_reg=0.0, nk=160, ntheta=160)

        # Doppler-shifted dynamic stability at v0 = 0.5 c_s (in the primary model)
        ks_all = np.geomspace(1e2, 2e6, 28)
        thetas = np.linspace(0.0, math.pi, 9)
        max_im_all = -np.inf
        max_im_box = -np.inf
        for kk in ks_all:
            for th in thetas:
                vk = float(kk * v0 * math.cos(th))
                es = exact_modes_dirichlet3d(float(kk), p, n_modes_T=15, v0_dot_k=vk) if model == "dirichlet3d" else exact_modes_yukawa2d(float(kk), p, v0_dot_k=vk)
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
        pt = CavityParams(**{**asdict(base), "n0_2d": 100e12, "g_tilde_override": 1.47e-5,
                             "g_tilde_K": 0.0, "tau_th": 9.50e-15, "eta_KS": eta_val})
        max_im = max(float(np.max(exact_modes_yukawa2d(float(k), pt).imag)) for k in k_grid[k_grid >= pt.k_min_box])
        eta_chk[f"eta_{eta_val:.2e}"] = max_im
    ge_chk = {}
    for Ge in [0.18e9, base.Gamma_eff]:
        gR = base.gamma_R; Gc = Ge * gR / base.kappa
        g_min = None
        for gv in np.geomspace(1e-6, 1e-4, 41):
            pt = CavityParams(**{**asdict(base), "n0_2d": 100e12, "g_tilde_override": 0.0,
                                 "g_tilde_K": float(gv), "tau_th": 0.0, "Gamma_c": Gc})
            st, _ = classify_point(pt, k_grid, require_box=True, Q_min=0.5)
            if st == 2:
                g_min = float(gv); break
        ge_chk[f"Gamma_eff_{Ge:.2e}"] = {"g_tilde_inst_min_n100": g_min}
    Lsub_chk = {}
    psets = make_parameter_sets()
    for key in ["busley2022_high_n", "erglis2025_cw_dirichlet"]:
        p = psets[key]; k0 = p.m_eff * 0.5 * p.c_s / HBAR
        rows = {}
        for Lsub in [0.5e-3, 1.0e-3, 2.0e-3]:
            pt = CavityParams(**{**asdict(p), "L_sub_eff": Lsub})
            tg = glass3d_tau_eff(pt)
            gg = pt.m_eff * (pt.g_T * tg * pt.B_2d) / HBAR ** 2
            dT = tg * pt.B_2d * pt.n0_2d
            geff_2k0 = gg * float(thermal_kernel(2.0 * k0, 0.0, pt, model="glass3d").real)
            rows[f"Lsub_{Lsub*1e3:.1f}mm"] = {"tau_g_us": tg * 1e6, "g_g_0": gg, "dT_K": dT, "g_eff_2k0": geff_2k0}
        Lsub_chk[key] = rows
    return {"eta_KS_at_9p5fs": eta_chk, "Gamma_eff_sensitivity": ge_chk, "L_sub_eff_sensitivity": Lsub_chk}


def compute_exact_thresholds():
    """Find the exact minimum omega_th/kappa and minimum g_tilde for retarded Bogoliubov sound."""
    psets = make_parameter_sets()
    base = psets["busley2022_box_stein"]
    k_grid = np.geomspace(1e2, 2.9e6, 64)  # real mirror trap cutoff k_0 = 2.9 um^-1
    thresholds = {}
    for n0 in [10e12, 100e12, 1000e12]:
        min_wth_any = None
        min_g_any = None
        for wr in np.geomspace(1e1, 1e8, 43):
            tau = 1.0 / (wr * base.kappa)
            for gv in np.geomspace(1e-7, 1e-1, 37):
                p = CavityParams(**{**asdict(base), "n0_2d": n0, "g_tilde_override": float(gv), "g_tilde_K": 0.0, "tau_th": float(tau)})
                st, _ = classify_point(p, k_grid, require_box=True, Q_min=0.5)
                if st == 2:
                    if min_wth_any is None or wr < min_wth_any:
                        min_wth_any = float(wr)
                    if min_g_any is None or gv < min_g_any:
                        min_g_any = float(gv)
        # Also at exact instantaneous limit (tau_th = 0, via g_tilde_K = gv to avoid 1/tau overflow)
        min_g_inst = None
        for gv in np.geomspace(1e-8, 1e-1, 71):
            p = CavityParams(**{**asdict(base), "n0_2d": n0, "g_tilde_override": 0.0, "g_tilde_K": float(gv), "tau_th": 0.0})
            st, _ = classify_point(p, k_grid, require_box=True, Q_min=0.5)
            if st == 2:
                min_g_inst = float(gv)
                break
        thresholds[f"n0_{int(n0*1e-12)}um2"] = {
            "min_omega_th_over_kappa": min_wth_any,
            "max_tau_th_s": (1.0 / (min_wth_any * base.kappa)) if min_wth_any else None,
            "min_g_tilde_retarded": min_g_any,
            "min_g_tilde_instant_with_loss": min_g_inst,
        }
    return thresholds


def make_figures(out_dir: Path, grid1, grid2, grid3, doppler_info):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9.5, "axes.titlesize": 10, "legend.fontsize": 7.5})

    # === FIGURE 1: 3-panel Phase Diagram ===
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.5), dpi=160)

    # Panel (a): (g_tilde_T, omega_th / kappa)
    g_vals, w_vals, state1, maxQ1 = grid1
    cmap3 = ListedColormap(["#d95f5f", "#d8e0e8", "#2b83ba"])
    ax = axes[0]
    ax.pcolormesh(g_vals, w_vals, state1, cmap=cmap3, vmin=-0.5, vmax=2.5, shading="auto")
    if np.any(maxQ1 >= 2.0):
        ax.contour(g_vals, w_vals, maxQ1, levels=[2.0], colors=["#0b3c5d"], linewidths=1.2, linestyles="--")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Dimensionless interaction $\tilde{g}_T = m g_{\mathrm{eff}}/\hbar^2$")
    ax.set_ylabel(r"Thermal relaxation rate $\omega_{\mathrm{th}}/\kappa = (\kappa\tau_{\mathrm{th}})^{-1}$")
    ax.set_title(r"(a) Retarded sound phase diagram ($n_0=100\,\mu\mathrm{m}^{-2}$)")

    psets = make_parameter_sets()
    markers = [
        ("busley2022_box_stein", "o", "yellow", "Busley 2022 (τ=0.1 s)"),
        ("busley2022_box_dirichlet", "s", "gold", "Busley 2022 (Dir. 2.2 μs)"),
        ("stein2019_harmonic", "^", "orange", "Stein 2019 (10⁻⁴, 0.1 s)"),
        ("klaers2010_upper", "v", "red", "Klaers 2010 (7×10⁻⁴)"),
        ("erglis2025_cw_dirichlet", "D", "magenta", "Erglis CW+Dir."),
    ]
    for key, mk, col, lbl in markers:
        p = psets[key]
        wr = 1.0 / (p.tau_th * p.kappa)
        ax.scatter([p.g_tilde_T], [wr], marker=mk, s=55, c=col, edgecolors="k", linewidths=0.7, zorder=5, label=lbl)
    # Alaeian 2017 corrected vs buggy (plot relative to kappa_ref = 3.33e9)
    p_al = psets["alaeian2017_cw_dirichlet"]
    ax.scatter([p_al.g_tilde_T], [1.0 / (p_al.tau_th_dirichlet * 3.33e9)], marker="*", s=95, c="lime", edgecolors="k", linewidths=0.6, zorder=6, label="Alaeian 2017 (with D)")
    ax.scatter([p_al.g_tilde_T], [1.0 / (p_al.tau_th_dirichlet * p_al.D_th * 3.33e9)], marker="*", s=95, c="white", edgecolors="k", linewidths=0.8, zorder=6, label="Alaeian Eq. (18) (no D)")
    ax.axvline(1e-6, color="k", linestyle=":", linewidth=0.9, alpha=0.7)
    ax.text(1.15e-6, 1.5e-8, r"box bound" "\n" r"$\tilde{g}\leq 10^{-6}$", fontsize=6.5, rotation=90, va="bottom")
    ax.legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=6.3)

    # Panel (b): (mu_T / kappa, Gamma_eff / kappa)
    mu_v, Ge_v, st_bulk, st_box, rh_mu = grid2
    ax = axes[1]
    ax.pcolormesh(mu_v, Ge_v, st_box, cmap=cmap3, vmin=-0.5, vmax=2.5, shading="auto")
    ax.contour(mu_v, Ge_v, st_bulk, levels=[0.5], colors=["darkred"], linewidths=1.0, linestyles=":")
    ax.plot(rh_mu, Ge_v, "k-", linewidth=1.6, label=r"Exact RH: $\mu_T = \Gamma_{\mathrm{eff}}\sqrt{1+\Gamma_{\mathrm{eff}}/\gamma_0}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(mu_v[0], mu_v[-1]); ax.set_ylim(Ge_v[0], Ge_v[-1])
    ax.set_xlabel(r"Interaction / loss $\mu_T / \kappa$")
    ax.set_ylabel(r"Effective reservoir damping $\Gamma_{\mathrm{eff}} / \kappa$")
    ax.set_title(r"(b) Stability vs loss ($\omega_{\mathrm{th}}/\kappa = 1.35\times 10^{-4}$)")
    # Mark Busley, High-n, Erglis CW
    for key, mk, col, lbl in [
        ("busley2022_box_dirichlet", "s", "gold", "Busley 2022"),
        ("busley2022_high_n", "P", "cyan", "Busley n=10³"),
        ("erglis2025_cw_dirichlet", "D", "magenta", "Erglis CW+Dir."),
    ]:
        p = psets[key]
        ax.scatter([p.mu_T / p.kappa], [p.Gamma_eff / p.kappa], marker=mk, s=55, c=col, edgecolors="k", linewidths=0.7, zorder=5, label=lbl)
    ax.legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=6.6)

    # Panel (c): Protocol II (mu_T / kappa, l_th / xi)
    mu2, lx2, R_bs, unst_d = grid3
    ax = axes[2]
    pcm = ax.pcolormesh(mu2, lx2, np.log10(np.clip(R_bs, 1e-4, 2.0)), cmap="RdYlBu_r", vmin=-3.0, vmax=0.2, shading="auto")
    ax.contour(mu2, lx2, R_bs, levels=[0.1, 0.5], colors=["k", "gray"], linewidths=[1.2, 0.9], linestyles=["-", "--"])
    if np.any(unst_d):
        ax.contourf(mu2, lx2, unst_d.astype(float), levels=[0.5, 1.5], colors=["none"], hatches=["///"], alpha=0.0)
        ax.contour(mu2, lx2, unst_d.astype(float), levels=[0.5], colors=["magenta"], linewidths=1.3)
    cb = fig.colorbar(pcm, ax=ax, pad=0.02)
    cb.set_label(r"$\log_{10} R_{\mathrm{bs,ring}}(M=0.5)$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Interaction / loss $\mu_T / \kappa$")
    ax.set_ylabel(r"Thermal nonlocality $\ell_{\mathrm{th}} / \xi$")
    ax.set_title(r"(c) Protocol II static flow ($M=0.5$, hatch = Doppl. unstable)")
    for key, mk, col, lbl in [
        ("busley2022_box_stein", "o", "yellow", "Busley (τ=0.1 s)"),
        ("busley2022_box_dirichlet", "s", "gold", "Busley (Dir.)"),
        ("busley2022_high_n", "P", "cyan", "Busley n=10³ (Dir.)"),
        ("stein2019_harmonic", "^", "orange", "Stein 2019"),
        ("klaers2010_upper", "v", "red", "Klaers 2010"),
        ("erglis2025_cw_dirichlet", "D", "magenta", "Erglis CW+Dir."),
    ]:
        p = psets[key]
        lx = p.l_th / p.xi
        if lx2[0] <= lx <= lx2[-1] and mu2[0] <= p.mu_T / p.kappa <= mu2[-1]:
            ax.scatter([p.mu_T / p.kappa], [lx], marker=mk, s=50, c=col, edgecolors="k", linewidths=0.7, zorder=5, label=lbl)
    ax.legend(loc="lower left", frameon=True, framealpha=0.88, fontsize=6.1)

    legend_elems = [
        Patch(facecolor="#d95f5f", edgecolor="k", label="Unstable (Im ω > 0)"),
        Patch(facecolor="#d8e0e8", edgecolor="k", label="Stable, no Bogoliubov sound"),
        Patch(facecolor="#2b83ba", edgecolor="k", label="Stable retarded sound (Q > 0.5)"),
    ]
    fig.legend(handles=legend_elems, loc="upper center", ncol=3, bbox_to_anchor=(0.35, 1.01), frameon=False, fontsize=8.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "fig1_phase_diagram.png", dpi=160)
    plt.close(fig)

    # === FIGURE 2: Dispersion (Alaeian fix) + Protocol I Drag + Protocol II Backscattering ===
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=160)

    # Panel (a): Alaeian 2017 Eq. (18) correction
    p_al = psets["alaeian2017_cw_dirichlet"]
    p_al_bug = CavityParams(**{**asdict(p_al), "D_th": 1.0})
    ks = np.geomspace(1e2, 4e5, 120)
    eps_k = 0.5 * p_al.hbar_over_m * ks ** 2
    w_stat = np.array([math.sqrt(0.5 * p_al.hbar_over_m * k ** 2 * (0.5 * p_al.hbar_over_m * k ** 2 + 2 * p_al.mu_T * float(thermal_kernel(k, 0.0, p_al, model="dirichlet3d", n_max=201).real))) for k in ks])
    w_corr = []
    w_corr_im = []
    w_bug = []
    for k in ks:
        ec = exact_modes_dirichlet3d(float(k), p_al, n_modes_T=25)
        eb = exact_modes_dirichlet3d(float(k), p_al_bug, n_modes_T=15)
        # Photonic pair has largest |Re(omega)| (thermal modes are purely imaginary or near-zero Re)
        wc = ec[int(np.argmax(np.abs(ec.real)))]
        wb = eb[int(np.argmax(np.abs(eb.real)))]
        w_corr.append(abs(wc.real))
        w_corr_im.append(wc.imag)
        w_bug.append(abs(wb.real))
    ax = axes[0]
    ax.loglog(ks * 1e-6, eps_k / (2 * math.pi * 1e9), "k:", lw=1.4, label=r"Free photon $\hbar k^2/2m$")
    ax.loglog(ks * 1e-6, w_stat / (2 * math.pi * 1e9), "b--", lw=1.5, label="Static nonlocal GP (no delay)")
    ax.loglog(ks * 1e-6, np.array(w_bug) / (2 * math.pi * 1e9), "g-.", lw=1.3, label=r"Alaeian Eq. (18) (missing $D_{\mathrm{th}}$)")
    ax.loglog(ks * 1e-6, np.array(w_corr) / (2 * math.pi * 1e9), "r-", lw=1.8, label=r"Corrected (with $D_{\mathrm{th}}$)")
    ax.axvline(p_al.k_min_box * 1e-6, color="gray", ls=":", lw=0.9)
    ax.text(p_al.k_min_box * 1e-6 * 1.15, 2e-2, r"$k_{\min}$" "\n(40 μm)", fontsize=6.8, color="gray")
    ax.set_xlabel(r"Transverse wavevector $k$ ($\mu\mathrm{m}^{-1}$)")
    ax.set_ylabel(r"Frequency $\mathrm{Re}\,\omega / 2\pi$ (GHz)")
    ax.set_ylim(1e-3, 5e2)
    ax.set_title("(a) Alaeian 2017 Table 1 dispersion")
    ax.legend(loc="lower right", fontsize=6.8)

    # Panel (b): Protocol I drag force F/F_ideal (causal stable sets only!)
    drag_data = json.loads((out_dir / "drag_results.json").read_text())
    ax = axes[1]
    for key, col, ls, lbl in [
        ("busley2022_box_stein", "#1f77b4", "-", "Busley 2022 (τ=0.1 s)"),
        ("busley2022_box_dirichlet", "#ff7f0e", "--", "Busley 2022 (Dir. 2.2 μs)"),
        ("stein2019_harmonic", "#2ca02c", "-.", "Stein 2019 (10⁻⁴, 0.1 s)"),
    ]:
        d = drag_data["protocol1_realistic"][key]
        ax.plot(d["v_m_s"], d["F_over_ideal"], color=col, ls=ls, lw=1.4, label=lbl)
    ax.axhline(1.0, color="k", ls=":", lw=0.8, label="Ideal gas (+1)")
    ax.axhline(0.0, color="k", ls="-", lw=0.5)
    ax.set_xscale("log"); ax.set_yscale("symlog", linthresh=1.0)
    ax.set_xlabel(r"Defect velocity $v$ (m/s)")
    ax.set_ylabel(r"Drag ratio $F_{\mathrm{drag}} / F_{\mathrm{ideal}}$ (< 0 = anti-drag)")
    ax.set_title("(b) Protocol I moving-defect drag")
    ax.legend(loc="lower right", fontsize=6.6)

    # Panel (c): Protocol II static backscattering R_bs_ring vs M
    ax = axes[2]
    for key, col, mk, lbl in [
        ("busley2022_box_stein", "#1f77b4", "o", "Busley 2022 (τ=0.1 s)"),
        ("busley2022_box_dirichlet", "#ff7f0e", "s", "Busley 2022 (Dir.)"),
        ("stein2019_harmonic", "#2ca02c", "^", "Stein 2019 (10⁻⁴)"),
        ("klaers2010_upper", "#d62728", "v", "Klaers 2010 (7×10⁻⁴)"),
        ("busley2022_high_n", "#17becf", "P", "Busley n=10³ (Dir.)"),
    ]:
        rows = drag_data["protocol2_realistic"][key]["rows"]
        ms = [r["M_cs"] for r in rows]
        rs = [r["R_bs_rayleigh_ring"] for r in rows]
        ax.plot(ms, rs, color=col, marker=mk, ms=4.5, lw=1.3, label=lbl)
    rows_ref = drag_data["protocol2_lossless_ref"]
    ax.plot([r["M_cs"] for r in rows_ref], [r["R_bs_rayleigh_ring"] for r in rows_ref], "k--", lw=1.4, label=r"Lossless local GP ($10^{-4}$)")
    ax.set_yscale("log")
    ax.set_ylim(5e-4, 2.0)
    ax.set_xlabel(r"Flow Mach number $v_0 / c_s$")
    ax.set_ylabel(r"Rayleigh backscattering ratio $R_{\mathrm{bs,ring}}$")
    ax.set_title("(c) Protocol II static-defect backscattering")
    ax.legend(loc="lower right", fontsize=6.4)

    fig.tight_layout()
    fig.savefig(out_dir / "fig2_dispersion_and_drag.png", dpi=160)
    plt.close(fig)

    # === FIGURE 3: PDE Verification & Convergence ===
    pde_path = out_dir / "pde_results.json"
    if pde_path.exists():
        pde = json.loads(pde_path.read_text())
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), dpi=160)

        ax = axes[0]
        names = list(pde["drag_1d"].keys())
        f_pde = [pde["drag_1d"][n]["F_mean"] for n in names]
        f_lin = [pde["drag_1d"][n]["F_linear_theory"] for n in names]
        x = np.arange(len(names))
        w = 0.36
        ax.bar(x - w / 2, f_pde, w, label="Full nonlinear 1D PDE", color="#2b83ba")
        ax.bar(x + w / 2, f_lin, w, label="Linear response theory", color="#fdae61")
        ax.axhline(0.0, color="k", lw=0.7)
        ax.set_xticks(x)
        ax.set_xticklabels([n.replace("_", "\n") for n in names], fontsize=6.5)
        ax.set_ylabel("Drag force $F$ (dimless, < 0 = anti-drag)")
        ax.set_title("(a) 1D PDE vs linear theory (incl. anti-drag)")
        ax.legend(fontsize=7.2)

        ax = axes[1]
        tags2 = list(pde["drag_2d_convergence"].keys())
        errs2 = [pde["drag_2d_convergence"][t]["rel_err"] for t in tags2]
        tags1 = list(pde["drag_1d_convergence"].keys())
        errs1 = [pde["drag_1d_convergence"][t]["rel_err"] for t in tags1]
        ax.semilogy(range(len(tags1)), errs1, "o-", label="1D retarded wake (N=128→1024)", color="#1f77b4")
        ax.semilogy(range(len(tags2)), errs2, "s--", label="2D retarded wake (N=48→128)", color="#d62728")
        ax.set_xticks(range(max(len(tags1), len(tags2))))
        ax.set_xticklabels([f"Level {i+1}" for i in range(max(len(tags1), len(tags2)))], fontsize=7.5)
        ax.set_ylabel(r"Relative error $|F_{\mathrm{PDE}} - F_{\mathrm{lin}}| / |F_{\mathrm{lin}}|$")
        ax.set_title("(b) Nonlinear PDE convergence vs grid/dt/L")
        ax.legend(fontsize=7.2)
        ax.grid(True, which="both", alpha=0.3)

        fig.tight_layout()
        fig.savefig(out_dir / "fig3_pde_and_convergence.png", dpi=160)
        plt.close(fig)


def main():
    out_dir = Path(__file__).resolve().parent
    print("Computing exact phase diagram 1: (g_tilde_T, omega_th/kappa)...")
    grid1 = compute_phase_grid_g_vs_wth(n_g=36, n_w=44, n0_2d=100e12, require_box=True)
    print("Computing exact phase diagram 2: (mu_T/kappa, Gamma_eff/kappa)...")
    grid2 = compute_phase_grid_mu_vs_Geff(n_mu=34, n_Ge=34, omega_th_over_kappa=1.35e-4)
    print("Computing exact phase diagram 3: Protocol II (mu_T/kappa, l_th/xi)...")
    grid3 = compute_protocol2_phase_and_stability(n_mu=24, n_l=24)
    print("Checking realistic Protocol II glass3d & Doppler stability...")
    doppler_info = check_realistic_protocol2_doppler_and_glass()
    print(json.dumps(doppler_info, indent=2))
    print("Computing exact superfluidity thresholds...")
    thresholds = compute_exact_thresholds()
    print(json.dumps(thresholds, indent=2))
    print("Computing sensitivity checks...")
    sens = compute_sensitivity_checks()

    summary = {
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
    (out_dir / "phase_diagram_results.json").write_text(json.dumps(summary, indent=2))
    print("Generating figures...")
    make_figures(out_dir, grid1, grid2, grid3, doppler_info)
    print("Done! Saved phase_diagram_results.json and fig1/fig2/fig3 PNGs.")


if __name__ == "__main__":
    main()
