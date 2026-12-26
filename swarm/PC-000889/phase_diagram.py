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


def map_edges(centers):
    """Geometric boundaries for a logarithmic grid of parameter samples."""
    logs = np.log(centers)
    step = logs[1] - logs[0]
    return np.exp(np.r_[logs - step / 2, logs[-1] + step / 2])


def make_figures(out_dir: Path, grid1, grid2, grid3):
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
    ax.set(
        xscale="log",
        yscale="log",
        xlabel=r"Thermal coupling $\tilde g_T$",
        ylabel=r"Thermal rate $(\kappa\tau_{\rm th})^{-1}$",
    )
    ax.set_title("(a) Acoustic candidates in the box", loc="left", pad=8)
    ax.axvline(1e-6, color=dark, ls=":", lw=1.0)
    ax.text(1.18e-6, 0.04, "Box bound", fontsize=8.2, rotation=90, va="bottom")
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
    ax.axhline(1.0, color=dark, ls=":", lw=1.05, label="Ideal gas")
    ax.axhline(0.0, color=dark, lw=0.6)
    ax.set_yscale("symlog", linthresh=1.0)
    ratios = np.array([moving[key]["F_over_ideal"] for key in keys])
    ax.set_ylim(2.5 * np.min(ratios), 2.3 * np.max(ratios))
    ax.set(xscale="log", xlabel=r"Defect speed $v$ (m/s)", ylabel=r"Bulk drag $F/F_{\rm ideal}$")
    ax.set_title("(b) Moving defect, lossless reference", loc="left")
    ax.legend(loc="lower right", frameon=False)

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
    print("Computing sensitivity checks...")
    sens = compute_sensitivity_checks()

    summary = {
        "grid_note": (
            "Counts describe sampled candidates. 'stable' means within the stated growth tolerance. "
            "The thresholds key preserves the posted scan (64 k values, filtered). "
            "The separate thresholds_with_lower_edge adds pi/L at n0=100 um^-2. "
            "Figure 1 maps include pi/L. See stability_window.json for the continuous-band test."
        ),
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
    make_figures(out_dir, grid1, grid2, grid3)
    print("Done! Saved phase_diagram_results.json and fig1/fig2/fig3 PNGs.")


if __name__ == "__main__":
    main()
