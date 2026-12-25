#!/usr/bin/env python3
"""
Extra checks (exact 60-deg rhombus graphene continuum vs lattice, exact QW2026
unrounded voltage-drop comparison, bubble R_ch^{4/5} scaling, and Salart 2008
cross-checks) plus publication-grade summary figures from dp_results.json.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
        python3 submission/PC-010422/make_plots_and_extra_checks.py
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np
from scipy import integrate, optimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compute_dp_bounds as dp

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def rhombus_2d_continuum_E_DP(side: float, dx: float, dy: float, R0: float, sigma_2d: float) -> float:
    """
    Exact continuum 2D 60-deg rhombus sheet (primitive directions e1=(1,0), e2=(1/2, sqrt(3)/2))
    computed via exact Schwinger s-integral over parallelogram coordinates (u, v) in [0, side]^2
    using 2D Gauss-Legendre in (k_x, k_y) for R0/side >= 0.005, or direct 1D Schwinger +
    exact real-space edge integral. Here we simply use high-order mapped 2D k-space GL for
    the shape-factor ratio test at N1=200 (side=49.2 nm, R0=0.45 nm, R0/side ~ 0.0091)!
    """
    # Exact Fourier transform of rhombus spanned by side*e1, side*e2:
    # r = u*e1 + v*e2, Jacob = sqrt(3)/2, M = sigma_2d * side^2 * sqrt(3)/2
    # rho_tilde(k) = M * sinc(side*(k.e1)/2) * sinc(side*(k.e2)/2) (up to phase)
    M = sigma_2d * side * side * (math.sqrt(3.0) / 2.0)

    def sinc_u(u: float) -> float:
        return 1.0 if abs(u) < 1e-8 else math.sin(u) / u

    # Integrate in (kx, ky) over [0, kmax] using split intervals, with polar coordinates (k, phi)
    # Note symmetry under (kx, ky) -> (-kx, -ky), so phi in [0, pi] x 2.
    # For R0=4.5 A, side=49.2 nm -> k*side = 492/(4.5) ~ 110 at k=1/R0; use fine composite GL.
    k_max = 6.0 / R0
    # Log-spaced radial segments resolve low-k peak and high-k decay
    k_edges = np.geomspace(1e-4 / side, k_max, 18)
    k_edges = np.concatenate([[0.0], k_edges])
    xk, wk = np.polynomial.legendre.leggauss(24)
    # Angular: 12 panels over [0, pi], 16-pt GL each (192 angles)
    n_ang_pan = 12
    phi_edges = np.linspace(0.0, math.pi, n_ang_pan + 1)
    xa, wa = np.polynomial.legendre.leggauss(16)
    phis, wphis = [], []
    for a, b in zip(phi_edges[:-1], phi_edges[1:]):
        phis.append(0.5 * (b - a) * xa + 0.5 * (b + a))
        wphis.append(0.5 * (b - a) * wa)
    phis = np.concatenate(phis)
    wphis = np.concatenate(wphis)
    cp = np.cos(phis)
    sp = np.sin(phis)
    ke1 = cp
    ke2 = 0.5 * cp + 0.5 * math.sqrt(3.0) * sp
    kd = cp * dx + sp * dy

    # Recall: E_DP = (G M^2 / (4 pi^2)) * 2 * int_0^pi dphi int_0^inf dk [4 sin^2(k kd/2)]
    #                * sinc^2(side*k*ke1/2) * sinc^2(side*k*ke2/2) * [pi/k * exp(k^2 R0^2) erfc(k R0)] * k
    #         Wait: int_{-inf}^{inf} dk_z exp(-k_z^2 R0^2)/(k^2 + k_z^2) * exp(-k^2 R0^2)
    #               = (pi / k) erfc(k R0)!
    #         Multiply by k (2D polar Jacobian k dk dphi): k * (pi/k) erfc(k R0) = pi erfc(k R0)!
    #         Check prefactor: (G M^2 / (4 pi^2)) * 2 * pi = G M^2 / (2 pi)!
    from scipy import special
    total = 0.0
    for a, b in zip(k_edges[:-1], k_edges[1:]):
        ks = 0.5 * (b - a) * xk + 0.5 * (b + a)
        wks = 0.5 * (b - a) * wk
        erfc_k = special.erfc(ks * R0)
        # Vectorized outer product (nk, nphi)
        u1 = 0.5 * side * np.outer(ks, ke1)
        u2 = 0.5 * side * np.outer(ks, ke2)
        ud = 0.5 * np.outer(ks, kd)
        s1 = np.where(np.abs(u1) < 1e-8, 1.0, np.sin(u1) / np.where(np.abs(u1) < 1e-8, 1.0, u1))
        s2 = np.where(np.abs(u2) < 1e-8, 1.0, np.sin(u2) / np.where(np.abs(u2) < 1e-8, 1.0, u2))
        sd = np.sin(ud)
        integrand = 4.0 * (sd * sd) * (s1 * s1) * (s2 * s2)
        ang_int = integrand @ wphis
        total += float(np.sum(wks * erfc_k * ang_int))
    return (dp.G * M * M / (2.0 * math.pi)) * total


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(out_dir, "dp_results.json")) as f:
        res = json.load(f)

    a_g = 2.46e-10
    A_cell = a_g * a_g * math.sqrt(3.0) / 2.0
    sigma_g = 2.0 * dp.M_C12 / A_cell
    rho_gr = sigma_g / 3.35e-10

    extra = {}

    # 1. Same-shape 60-deg rhombus graphene lattice vs continuum!
    N1 = 200
    side = N1 * a_g
    A_r = side * side * math.sqrt(3.0) / 2.0
    L_eq = math.sqrt(A_r)
    e_lat = dp.graphene_lattice_E_DP(N1, N1, (4.0 * L_eq, 0.0), 4.5e-10)
    e_rhomb_cont = rhombus_2d_continuum_E_DP(side, 4.0 * L_eq, 0.0, 4.5e-10, sigma_g)
    e_sq_cont, _ = dp.E_DP_block(sigma_g * A_r, L_eq, L_eq, 0.0, (4.0 * L_eq, 0.0, 0.0), 4.5e-10)
    extra["graphene_N1_200_same_shape_check_4p5A"] = {
        "E_lat_J": e_lat,
        "E_rhomb_cont_J": e_rhomb_cont,
        "E_sq_cont_J": e_sq_cont,
        "ratio_lat_over_rhomb_cont": e_lat / e_rhomb_cont,
        "ratio_rhomb_cont_over_sq_cont": e_rhomb_cont / e_sq_cont,
        "note": "Explains the -2.18% difference seen against equal-area square as pure 60-deg rhombus shape factor!",
    }
    print(f"Same-shape graphene N1=200 (4.5 A): lat/rhomb_cont = {e_lat/e_rhomb_cont:.6f}, "
          f"rhomb_cont/sq_cont = {e_rhomb_cont/e_sq_cont:.6f}")

    # 2. Check QW2026 Fig. 7 with exact unrounded Eq. (29) delta_d (V=435V and V_avg=427.5V)
    dd_435 = 2.0 * dp.EPS0 * (9.0**2) * 435.0 * 15.0 / (350e9 * 1e-3)
    dd_427 = 2.0 * dp.EPS0 * (9.0**2) * 427.5 * 15.0 / (350e9 * 1e-3)
    tau_435_100nm = dp.HBAR / dp.E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, dd_435, 1e-7)[0]
    tau_427_100nm = dp.HBAR / dp.E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, dd_427, 1e-7)[0]
    tau_03_100nm = dp.HBAR / dp.E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, 0.3e-13, 1e-7)[0]
    extra["QW2026_Fig7_dd_sensitivity"] = {
        "C_calc_pF": dp.EPS0 * 9.0 * 0.07 * 0.07 / 1e-3 * 1e12,
        "dd_at_V435_A": dd_435 * 1e10,
        "dd_at_V427p5_A": dd_427 * 1e10,
        "tau_100nm_dd435_s": tau_435_100nm,
        "tau_100nm_dd427p5_s": tau_427_100nm,
        "tau_100nm_dd0p3e_3A_s": tau_03_100nm,
        "QW_printed_tau_s": 28.0,
    }
    print(f"QW2026 Fig.7: C={extra['QW2026_Fig7_dd_sensitivity']['C_calc_pF']:.2f} pF, "
          f"dd(435V)={dd_435*1e14:.4f}e-3 A -> tau={tau_435_100nm:.2f} s; "
          f"dd(427.5V)={dd_427*1e14:.4f}e-3 A -> tau={tau_427_100nm:.2f} s; "
          f"dd(0.3e-3A) -> tau={tau_03_100nm:.2f} s")

    # 3. Check Salart 2008 mirror orientation (displaced along x=3mm vs z=0.15mm) and PZT+mirror
    tau_sal_z = dp.HBAR / dp.E_DP_block(2e-6, 3e-3, 2e-3, 0.15e-3, (0.0, 0.0, 12.6e-9), dp.R0_XENON_95)[0]
    tau_sal_x = dp.HBAR / dp.E_DP_block(2e-6, 3e-3, 2e-3, 0.15e-3, (12.6e-9, 0.0, 0.0), dp.R0_XENON_95)[0]
    r_sal_z_1us = dp.find_R0_max(lambda r: dp.E_DP_block(2e-6, 3e-3, 2e-3, 0.15e-3, (0.0, 0.0, 12.6e-9), r)[0], 1e-6)
    extra["salart_orientation_check"] = {
        "tau_4p5A_along_thickness_z_s": tau_sal_z,
        "tau_4p5A_along_length_x_s": tau_sal_x,
        "R0_max_1us_z_m": r_sal_z_1us,
    }
    print(f"Salart 2mg mirror: tau_z={tau_sal_z*1e6:.4f} us, tau_x={tau_sal_x*1e6:.4f} us")

    # 4. Check bubble chamber R_ch^{4/5} exact quadrupole scaling law
    r01 = res["criteria"]["bubble_LH2_100um_Rch0.01m"]["windows_XENON95"]["tau_0.01s"]["R0_max_m"]
    r10 = res["criteria"]["bubble_LH2_100um_Rch10cm"]["windows_XENON95"]["tau_0.01s"]["R0_max_m"]
    r100 = res["criteria"]["bubble_LH2_100um_Rch1m"]["windows_XENON95"]["tau_0.01s"]["R0_max_m"]
    extra["bubble_Rch_scaling"] = {
        "R0_max_0p01m": r01, "R0_max_0p1m": r10, "R0_max_1m": r100,
        "ratio_0p1_to_0p01": r10 / r01, "ratio_1_to_0p1": r100 / r10,
        "expected_10_pow_4_5": 10.0 ** 0.8,
    }
    print(f"Bubble R_ch scaling: {r10/r01:.4f}, {r100/r10:.4f} (asymptotic 10^0.8 = {10**0.8:.4f})")

    # 5. Check QW2026 piezo mirror R0_max at tau=0.60 us using BOTH exact disk (with cross term) and QW37 formula
    qw_inf_tau = dp.HBAR / dp.E_DP_piezo_mirror_disk_exact(1.5e-3, 0.2e-3, 7600.0, 0.1e-3, 2650.0, 54e-10, 1e-7)[0]
    e_qw37_100nm = 2.0 * math.pi * dp.G * (
        (1.0/3.0) * 7600.0**2 * 0.2e-3 * (1.0 + math.pi * 0.2e-3 / (math.sqrt(24.0) * 1.5e-3))
        + 2650.0**2 * 0.1e-3 * (1.0 + math.pi * 0.1e-3 / (math.sqrt(24.0) * 1.5e-3))
    ) * math.pi * (1.5e-3)**2 * (54e-10)**2
    # Time-integrated QW37 T_G (to verify QW's printed 0.60 us!)
    ds_inf = 600e-12 * 15.0
    tau_p = 500.0 * 1300e-12 # 0.65 us
    e_qw37_inf = e_qw37_100nm * (ds_inf / 54e-10) ** 2
    tgt = dp.HBAR / (e_qw37_inf * tau_p)
    u_sol = optimize.brentq(lambda u: u - 2*(1-math.exp(-u)) + 0.5*(1-math.exp(-2*u)) - tgt, 1e-12, 10.0)
    TG_qw37 = u_sol * tau_p
    ds_qw37 = ds_inf * (1.0 - math.exp(-u_sol))
    # Also using tau_p = 0.66 us as printed in QW text:
    tgt66 = dp.HBAR / (e_qw37_inf * 0.66e-6)
    u_sol66 = optimize.brentq(lambda u: u - 2*(1-math.exp(-u)) + 0.5*(1-math.exp(-2*u)) - tgt66, 1e-12, 10.0)
    extra["QW2026_Fig8_cross_term_check"] = {
        "static_tau_54A_exact_disk_100nm_us": qw_inf_tau * 1e6,
        "static_tau_54A_QW37_us": (dp.HBAR / e_qw37_100nm) * 1e6,
        "time_int_TG_QW37_taup0p65_us": TG_qw37 * 1e6,
        "time_int_ds_QW37_taup0p65_A": ds_qw37 * 1e10,
        "time_int_TG_QW37_taup0p66_us": u_sol66 * 0.66,
        "time_int_ds_QW37_taup0p66_A": ds_inf * (1 - math.exp(-u_sol66)) * 1e10,
        "time_int_TG_exact_disk_taup0p65_us": res["QW2026_time_integrated_Fig8"]["T_G_at_100nm_s"] * 1e6,
        "time_int_ds_exact_disk_taup0p65_A": res["QW2026_time_integrated_Fig8"]["ds_at_TG_100nm_A"],
    }
    print(f"QW2026 Fig.8: QW37(0.66us) -> TG={u_sol66*0.66:.3f} us, ds={ds_inf*(1-math.exp(-u_sol66))*1e10:.2f} A; "
          f"exact disk(0.65us) -> TG={res['QW2026_time_integrated_Fig8']['T_G_at_100nm_s']*1e6:.3f} us, "
          f"ds={res['QW2026_time_integrated_Fig8']['ds_at_TG_100nm_A']:.2f} A")

    # 6. Exact R0_max of a 10 um Si/graphite cube vs 246 um graphene monolayer in Diósi norm
    extra["graphene_mono_464um_R0_max_10ms_Diosi_m"] = dp.find_R0_max(
        lambda r: dp.E_DP_block(sigma_g * (464.47e-6)**2, 464.47e-6, 464.47e-6, 0.0, (4*464.47e-6, 0.0, 0.0), r)[0], 0.01
    )
    # Also graphite cube L=1.0 um in Diósi norm for tau <= 0.1s and 1s
    extra["graphite_cube_1um_tau_4p5A_Diosi_s"] = dp.HBAR / dp.E_DP_block(rho_gr * (1e-6)**3, 1e-6, 1e-6, 1e-6, (4e-6, 0, 0), dp.R0_XENON_95)[0]
    # Also exact M_C12 sensitivity: 12.011 u vs 12.000 u = 0.09% (0.18% in E_DP)
    # Also check electron mass inclusion in solids: (1 + 2.7e-4)^2 - 1 = 5.4e-4
    # Also check Debye-Waller nuclear spread at R0 = 4.5 A:
    extra["debye_waller_effect_at_4p5A"] = {
        "Cu_300K_sigma_0p086A_Reff_over_R0": math.sqrt(4.5**2 + 0.086**2) / 4.5,
        "Pb_300K_sigma_0p167A_Reff_over_R0": math.sqrt(4.5**2 + 0.167**2) / 4.5,
        "Si_300K_sigma_0p077A_Reff_over_R0": math.sqrt(4.5**2 + 0.077**2) / 4.5,
    }

    with open(os.path.join(out_dir, "extra_checks.json"), "w") as f:
        json.dump(extra, f, indent=2)

    # -----------------------------------------------------------------------
    # FIGURE 1: tau(R_0) landscape in Diósi normalization
    # -----------------------------------------------------------------------
    R_grid = np.geomspace(1e-12, 10.0, 120)
    curves = [
        ("Graphene monolayer 25 µm, d=100 µm (2406.18494)", "#d62728", "-",
         lambda r: dp.HBAR / dp.E_DP_block(sigma_g*(25e-6)**2, 25e-6, 25e-6, 0.0, (100e-6, 0, 0), r)[0]),
        ("Graphene monolayer 246 µm, d=984 µm (2406.18494)", "#ff7f0e", "-",
         lambda r: dp.HBAR / dp.E_DP_block(sigma_g*(246e-6)**2, 246e-6, 246e-6, 0.0, (984e-6, 0, 0), r)[0]),
        ("Graphene monolayer 464.5 µm (Diósi thresh.)", "#ff7f0e", "--",
         lambda r: dp.HBAR / dp.E_DP_block(sigma_g*(464.47e-6)**2, 464.47e-6, 464.47e-6, 0.0, (4*464.47e-6, 0, 0), r)[0]),
        ("QW2026 isolated SPAD cap. (exact cont.)", "#9467bd", "-",
         lambda r: dp.HBAR / dp.E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, 0.3e-13, r)[0]),
        ("Water 25 µm cube, d=100 µm", "#17becf", "-",
         lambda r: dp.HBAR / dp.E_DP_block(1000.0*(25e-6)**3, 25e-6, 25e-6, 25e-6, (100e-6, 0, 0), r)[0]),
        ("Cloud droplet 10 µm (condensing)", "#1f77b4", "-.",
         lambda r: dp.HBAR / dp.E_DP_concentric_sphere(1000.0, 10e-6, 0.0173, 10e-6*(1000.0/0.0173)**(1/3), r)[0]),
        ("Salart 2008 2 mg mirror (exact block, d=12.6 nm)", "#2ca02c", "-",
         lambda r: dp.HBAR / dp.E_DP_block(2e-6, 3e-3, 2e-3, 0.15e-3, (0, 0, 12.6e-9), r)[0]),
        ("LH2 bubble 100 µm (R_ch=10 cm)", "#8c564b", "-.",
         lambda r: dp.HBAR / dp.E_DP_bubble_expansion(71.0, 1e-4, 0.1, r)[0]),
        ("Relay 10 mg, d=0.1 mm (equiv. 1 mg, 1 mm)", "#111111", "-",
         lambda r: dp.HBAR / dp.E_DP_block(10e-6, 3e-3, 1e-3, 0.4e-3, (0, 0, 1e-4), r)[0]),
        ("10⁷ cortical neurons (1 nm bilayer swell)", "#e377c2", ":",
         lambda r: dp.HBAR / (1e7 * dp.E_DP_block(1000.0*2*math.pi*1e-9*5e-9, math.sqrt(2*math.pi*1e-9), math.sqrt(2*math.pi*1e-9), 5e-9, (0, 0, 1e-9), r)[0])),
    ]

    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    ax.axvspan(1e-12, dp.R0_XENON_95, color="#cccccc", alpha=0.55, zorder=0, label="Excluded: XENONnT 2026 (95% C.L., $R_0<4.5\\times10^{-10}$ m)")
    ax.axvline(dp.R0_XENON_95, color="#444444", lw=1.4, ls="-", zorder=1)
    ax.axvline(dp.R0_MAJORANA_95, color="#666666", lw=0.9, ls="--", zorder=1)
    ax.axvline(dp.R0_LNGS_95, color="#888888", lw=0.9, ls=":", zorder=1)
    ax.text(dp.R0_LNGS_95*0.85, 2e12, "LNGS 2021\n(conv.)", fontsize=6.8, rotation=90, ha="right", va="top", color="#555555")
    ax.text(dp.R0_MAJORANA_95*0.85, 2e12, "Majorana\n(conv.)", fontsize=6.8, rotation=90, ha="right", va="top", color="#444444")
    ax.text(dp.R0_XENON_95*0.85, 2e12, "XENONnT\n95% C.L.", fontsize=6.8, rotation=90, ha="right", va="top", color="#222222")

    # Also overlay QW2026 amorphous nuclear curve for comparison
    qw_am_R = [row["R0_m"] for row in res["QW2026_capacitor_curve"]]
    qw_am_t = [row["tau_QW_amorphous_approx_s"] for row in res["QW2026_capacitor_curve"]]
    ax.loglog(qw_am_R, qw_am_t, color="#9467bd", ls=":", lw=1.2, alpha=0.8, label="QW2026 cap. (incl. amorphous nuclear est.)")

    for label, color, ls, fn in curves:
        ys = np.array([fn(float(r)) for r in R_grid])
        ax.loglog(R_grid, ys, color=color, ls=ls, lw=1.8, label=label)

    ax.axhline(0.01, color="#b00020", lw=1.3, ls="--", zorder=1)
    ax.text(4.0, 0.018, r"$\tau_{\mathrm{eye}} = 10$ ms", color="#b00020", fontsize=8, ha="right")
    ax.axhline(1e-6, color="#006064", lw=1.0, ls="--", zorder=1)
    ax.text(4.0, 1.8e-6, r"$\tau = 1\ \mu$s", color="#006064", fontsize=8, ha="right")

    ax.set_xlim(1e-12, 10.0)
    ax.set_ylim(1e-17, 1e14)
    ax.set_xlabel(r"Gaussian smearing radius $R_0$ [m]  (Diósi normalization)", fontsize=11)
    ax.set_ylabel(r"Collapse time $\tau(R_0) = \hbar / E_{\mathrm{DP}}(R_0)$ [s]", fontsize=11)
    ax.set_title("Diósi–Penrose Collapse Times Across Detector Records & Macroscopic Criteria", fontsize=12, fontweight="bold")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=7.6, frameon=True, ncol=2)
    fig.subplots_adjust(bottom=0.27)
    fig.savefig(os.path.join(out_dir, "dp_collapse_landscape.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # -----------------------------------------------------------------------
    # FIGURE 2: Allowed R_0 intervals (bar chart, log scale)
    # -----------------------------------------------------------------------
    bar_items = [
        ("Transmon (1 Cooper pair, 200 µm), 10 ms", "transmon_1CooperPair_d200um", "tau_0.01s", None),
        ("PMT (10⁷ e⁻, 5 cm), 10 ms", "PMT_cascade_1e7e_d5cm", "tau_0.01s", None),
        ("SPAD avalanche (10⁸ e⁻, 70 µm), 10 ms", "SPAD_avalanche_1e8e_d70um", "tau_0.01s", None),
        ("XENONnT 10 keV ER (thermal+e⁻), 10 ms", "XENONnT_10keV_ER_thermal_and_e", "tau_0.01s", None),
        ("SNSPD hotspot (NbN, ΔT=8 K), 10 ms", "SNSPD_hotspot_thermal_expansion", "tau_0.01s", None),
        ("6-photon rod cascade (BDF2010), 0.1 s", "human_eye_6photon_rod_cascade_BDF", "tau_0.1s", None),
        ("10⁷ cortical neurons (Na⁺ flux), 0.1 s", "human_cortex_1e7neurons_Na_ions_distributed", "tau_0.1s", None),
        ("QW2026 isolated SPAD cap., 10 ms", "QW2026_isolated_SPAD_capacitor", "tau_0.01s", None),
        ("Graphene monolayer 25 µm (2406), 10 ms", "graphene_mono_25um_d100um", "tau_0.01s", None),
        ("Graphene monolayer 246 µm (2406), 10 ms", "graphene_mono_246um_d984um", "tau_0.01s", None),
        ("MSPB 10 µm Si mirror (d=0.1 pm), 10 ms", "MSPB_mirror_10um_d1fm_100pm", "tau_0.01s", None),
        ("10⁷ neurons (1 nm bilayer swell), 0.1 s", "human_cortex_1e7neurons_bilayer_swell_1nm", "tau_0.1s", None),
        ("Dev. Ag grain 0.5 µm (d=1 µm), 0.1 s", "photo_developed_Ag_grain_0p5um", "tau_0.1s", None),
        ("Salart 2 mg mirror (block), 1 µs", "salart2008_mirror_2mg_block", "tau_1e-06s", None),
        ("QW2026 piezo+mirror (54 Å), 1 µs", "QW2026_piezo_mirror_54A_static", "tau_1e-06s", None),
        ("Cloud droplet 10 µm (condense), 10 ms", "cloud_droplet_condense_10um", "tau_0.01s", 9.635e-5),
        ("Water 25 µm cube (d=100 µm), 10 ms", "speck_3d_25um_water_d100um", "tau_0.01s", 1.922e-4),
        ("Graphite 25 µm cube (d=100 µm), 10 ms", "speck_3d_25um_graphite_d100um", "tau_0.01s", 3.339e-4),
        ("Salart 2 mg mirror (block), 10 ms", "salart2008_mirror_2mg_block", "tau_0.01s", 1.150e-3),
        ("Gold 25 µm cube (d=100 µm), 10 ms", "speck_3d_25um_gold_d100um", "tau_0.01s", None),
        ("LH₂ bubble 100 µm (R_ch=10 cm), 10 ms", "bubble_LH2_100um_Rch10cm", "tau_0.01s", 7.352e-2),
        ("Relay 10 mg, d=0.1 mm, 10 ms", "relay_armature_10mg_d0p1mm", "tau_0.01s", 1.438e0),
        ("Pointer needle 1 mg, d=1 mm, 10 ms", "pointer_needle_1mg_d1mm", "tau_0.01s", 1.438e0),
    ]

    fig, ax = plt.subplots(figsize=(9.6, 7.6))
    ax.axvspan(1e-12, dp.R0_XENON_95, color="#cccccc", alpha=0.6, zorder=0)
    ax.axvline(dp.R0_XENON_95, color="#222222", lw=1.4, zorder=2)
    ax.axvline(dp.R0_MAJORANA_95, color="#666666", lw=0.9, ls="--", zorder=2)
    ax.axvline(dp.R0_LNGS_95, color="#888888", lw=0.9, ls=":", zorder=2)

    y_pos = np.arange(len(bar_items))
    for i, (label, key, tkey, r100) in enumerate(bar_items):
        w = res["criteria"][key]["windows_XENON95"][tkey]
        if w["allowed"]:
            rmax = w["R0_max_m"]
            ax.barh(i, rmax - dp.R0_XENON_95, left=dp.R0_XENON_95, height=0.62, color="#2b83ba", alpha=0.85, edgecolor="#1b4f72", lw=0.6)
            if r100 is not None:
                ax.plot(r100, i, "D", color="#ffdd57", markeredgecolor="#333333", ms=4.5, zorder=4)
            ax.text(rmax * 1.35, i, f"{rmax:.2e} m", va="center", ha="left", fontsize=6.8, color="#1b4f72")
        else:
            ax.text(dp.R0_XENON_95 * 1.35, i, "EMPTY", va="center", ha="left", fontsize=6.8, color="#b00020", fontweight="bold")

    ax.set_xscale("log")
    ax.set_xlim(1e-12, 3e2)
    ax.set_ylim(-0.8, len(bar_items) - 0.2)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([b[0] for b in bar_items], fontsize=7.6)
    ax.text(dp.R0_LNGS_95, len(bar_items) - 0.1, "LNGS", fontsize=6.0, ha="center", va="bottom", color="#666666")
    ax.text(dp.R0_MAJORANA_95, len(bar_items) - 0.1, "Maj.", fontsize=6.0, ha="center", va="bottom", color="#444444")
    ax.text(dp.R0_XENON_95, len(bar_items) - 0.1, "Xe", fontsize=6.0, ha="center", va="bottom", color="#111111")
    ax.set_xlabel(r"Radiation-allowed $R_0$ interval $(4.5\times10^{-10}\ \mathrm{m},\, R_{0,\max}]$ [m]  (Diósi normalization)", fontsize=10.5)
    ax.set_title("Radiation-Allowed $R_0$ Windows Across Detector Records & Criteria", fontsize=11.0, fontweight="bold", pad=14)
    ax.grid(True, axis="x", which="major", alpha=0.25)

    # Legend proxies
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    handles = [
        Patch(facecolor="#cccccc", edgecolor="none", label="Excluded: XENONnT 2026 (95% C.L.)"),
        Patch(facecolor="#2b83ba", edgecolor="#1b4f72", label=r"Allowed window ($\tau \leq \tau_{\max}$, 1 e-fold)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#ffdd57", markeredgecolor="#333333", ms=5, label=r"$R_{0,\max}$ at 100 e-folds ($\Gamma \tau_{\max} = 100$)"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=7.5, frameon=True, framealpha=0.95)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "dp_allowed_windows.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    print("Saved extra_checks.json, dp_collapse_landscape.png, dp_allowed_windows.png")


if __name__ == "__main__":
    main()
