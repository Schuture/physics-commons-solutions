#!/usr/bin/env python3
"""Generate summary figures for PC-003616 from bounds_data.json and geometries_data.json."""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
MU0 = 4.0e-7 * math.pi
EPS0 = 8.854187817e-12
C0 = 1.0 / math.sqrt(MU0 * EPS0)


def main():
    bd = json.load(open(os.path.join(HERE, "bounds_data.json")))
    gd = json.load(open(os.path.join(HERE, "geometries_data.json")))

    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 8.0,
        "lines.linewidth": 1.8,
        "figure.dpi": 150,
    })

    # --- Figure 1: Q vs R/delta (bounds, geometries, and multi-layer crossover) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9))

    Rd = np.logspace(-0.3, 3.0, 300)
    Rd_skin = np.logspace(math.log10(6.5), 3.0, 200)  # asymptotic skin-effect curves (R >> delta)
    lam_T1 = bd["exact_constants"]["lam_T1"]
    lam_P1 = bd["exact_constants"]["lam_P1"]
    ax1.loglog(Rd, 2 * lam_T1 * Rd**2, "k-", lw=2.3, label=r"Global vol. bound: $(2/\pi^2)(R/\delta)^2$")
    ax1.loglog(Rd, 2 * lam_P1 * Rd**2, "k--", lw=1.7, label=r"Poloidal bound: $(2/x_{1,1}^2)(R/\delta)^2$")
    ax1.loglog(Rd_skin, 1.28415 * Rd_skin, color="#1f77b4", ls="-", label=r"Opt. single spherical shell (slab): $1.284\,R/\delta$")
    ax1.loglog(Rd_skin, gd["solenoid_opt"]["skin_Hz_only"]["Q_skin_Hz_only_over_Rd"] * Rd_skin,
               color="#2ca02c", ls="-.", label=rf"Solenoid ($H_z$ sheet): ${gd['solenoid_opt']['skin_Hz_only']['Q_skin_Hz_only_over_Rd']:.2f}\,R/\delta$")
    ax1.loglog(Rd_skin, gd["solid_torus_skin_opt"]["Q_over_Rd_N384"] * Rd_skin,
               color="#ff7f0e", ls="-", label=rf"Fat solid torus (BEM): ${gd['solid_torus_skin_opt']['Q_over_Rd_N384']:.3f}\,R/\delta$")
    ax1.loglog(Rd_skin, gd["reentrant_opt"]["spherical_Q_over_Rd"] * Rd_skin,
               color="#9467bd", ls="--", label=rf"Re-entrant cavity (shielded): ${gd['reentrant_opt']['spherical_Q_over_Rd']:.3f}\,R/\delta$")
    ax1.loglog(Rd_skin, gd["single_layer_toroid_opt"]["Q_skin_over_Rd"] * Rd_skin,
               color="#8c564b", ls=":", label=rf"1-layer toroid (shielded): ${gd['single_layer_toroid_opt']['Q_skin_over_Rd']:.3f}\,R/\delta$")
    ax1.loglog(Rd_skin, 0.2934 * Rd_skin, color="#d62728", ls="--", label=r"2D planar bound (ACM 2026): $0.293\,R/\delta$")

    # Overlay multi-layer crossover points at R/delta = 100
    ml100 = bd["multilayer_crossover"]["100"]["rows"]
    ax1.scatter([100]*4, [ml100[i]["Q_j1"] for i in [0, 4, 6, 9]],
                s=36, zorder=5, color="#17becf", edgecolor="k", lw=0.6,
                label=r"$M$-layer shell ($R/\delta=100$, $M=1,25,100,1000$)")

    ax1.axhline(1e4, color="gray", ls=":", lw=1.0)
    ax1.text(0.6, 1.35e4, r"Dielectric ceiling ($\tan\delta=10^{-4}$)", fontsize=7.6, color="gray")
    ax1.set_xlabel(r"$R/\delta = R\sqrt{\mu_0\sigma\omega_0/2}$")
    ax1.set_ylabel(r"Quality factor $Q_c$")
    ax1.set_title(r"(a) Quasistatic $Q_c$ bounds vs. 3D geometries in $B_R$")
    ax1.set_xlim(0.5, 1000)
    ax1.set_ylim(0.05, 3e5)
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower right", fontsize=7.1, frameon=True, framealpha=0.94)

    # Panel (b): Multi-layer concentric shell crossover at R/delta = 20, 100, 500
    colors = {"20": "#1f77b4", "100": "#ff7f0e", "500": "#2ca02c"}
    for key in ["20", "100", "500"]:
        rows = bd["multilayer_crossover"][key]["rows"]
        m_arr = np.array([r["M"] for r in rows])
        q_arr = np.array([r["Q_j1_over_bound"] for r in rows])
        ax2.semilogx(m_arr, 100.0 * q_arr, "o-", color=colors[key], ms=4.5,
                     label=rf"$R/\delta = {key}$ (bound $Q_{{\max}}={bd['multilayer_crossover'][key]['Q_vol_bound']:.0f}$)")
    ax2.axhline(100.0, color="k", ls="--", lw=1.1, label="Global volumetric bound (100%)")
    ax2.axhline(98.7, color="gray", ls=":", lw=1.0, label=r"Uniform $J_\phi=J_0\sin\theta$ (98.7%)")
    ax2.set_xlabel(r"Number of series-connected concentric shells $M$")
    ax2.set_ylabel(r"Fraction of global bound $Q_c / Q_{\max}^{\mathrm{vol}}$ (%)")
    ax2.set_title(r"(b) Exact Dowell crossover: skin-effect $\to$ volumetric limit")
    ax2.set_xlim(1, 5000)
    ax2.set_ylim(0, 108)
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper left", bbox_to_anchor=(0.01, 0.94), fontsize=7.8, frameon=True, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_q_bounds_and_crossover.png"), bbox_inches="tight")
    plt.close(fig)

    # --- Figure 2: Minimum bounding volume V_min vs frequency for Cu ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9))
    sigma_Cu = 5.80e7
    f_arr = np.logspace(4, 11, 300)
    w_arr = 2.0 * math.pi * f_arr
    delta_arr = np.sqrt(2.0 / (MU0 * sigma_Cu * w_arr))

    for Q_min, ls in [(10, ":"), (100, "-"), (1000, "--")]:
        V_vol = (4.0 * math.pi**4 / 3.0) * (Q_min / (MU0 * sigma_Cu * w_arr)) ** 1.5 * 1e9  # mm^3
        V_2s = (125.0 * math.pi / 162.0) * (delta_arr**3) * (Q_min**3) * 1e9  # mm^3
        ax1.loglog(f_arr / 1e6, V_vol, color="#1f77b4", ls=ls, label=rf"Vol. $Q_{{\min}}={Q_min}$ ($\propto f_0^{{-3/2}}Q_{{\min}}^{{3/2}}$)")
        ax1.loglog(f_arr / 1e6, V_2s, color="#d62728", ls=ls, label=rf"2-sided skin $Q_{{\min}}={Q_min}$ ($\propto f_0^{{-3/2}}Q_{{\min}}^{{3}}$)")
    ax1.set_xlabel(r"Frequency $f_0 = \omega_0/(2\pi)$ (MHz)")
    ax1.set_ylabel(r"Minimum bounding ball volume $V_{\min}$ (mm$^3$)")
    ax1.set_title(r"(a) Minimum volume for Cu ($\sigma = 5.8\times 10^7$ S/m)")
    ax1.set_xlim(1e-2, 1e5)
    ax1.set_ylim(1e-9, 1e9)
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower left", fontsize=7.2, ncol=2, frameon=True, framealpha=0.92)

    # Panel (b): Coupled (J_P, J_h) S-lemma check vs Theorem 1 bound + dielectric-loss divergence
    k0R_vals = np.array([0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5])
    lam_Ph = np.array([bd["coupled_JP_Jh_l1"]["constrained"][str(k)]["lam_max_over_lam_T1"] for k in k0R_vals])
    k0R_fine = np.linspace(0.0, 0.51, 200)
    c_k = bd["exact_constants"]["c_k0_sq_thm1"]
    thm_curve = 1.0 / (1.0 - c_k * k0R_fine**2)

    ax2.plot(k0R_fine, thm_curve, "k-", lw=2.0, label=r"Theorem 1: $[1 - 3.568(k_0 R)^2]^{-1}$")
    ax2.axhline(1.0, color="#1f77b4", ls="--", lw=1.5, label=r"Pure toroidal $J_T$ ($l=1$): $\lambda_{T1}=1/\pi^2$")
    ax2.plot(k0R_vals, lam_Ph, "o-", color="#d62728", ms=5.0, label=r"Coupled $(J_P,J_h)$ S-lemma max")
    ax2.axhline(bd["exact_constants"]["lam_P1_over_lam_T1"], color="#2ca02c", ls=":", lw=1.5,
                label=r"Pure poloidal $J_P$ ($l=1$): $\lambda_{P1}/\lambda_{T1}=0.489$")
    ax2.axhline(bd["coupled_JP_Jh_l1"]["unconstrained_lam"] / lam_T1, color="#9467bd", ls="-.", lw=1.3,
                label=r"Unconstrained $(J_P,J_h)$: $2.687\,\lambda_{T1}$")
    ax2.set_xlabel(r"Electrical size $k_0 R = \omega_0 R / c$")
    ax2.set_ylabel(r"Normalized eigenvalue $\lambda / \lambda_{T1}$ ($\lambda_{T1} = 1/\pi^2$)")
    ax2.set_title(r"(b) Effect of open currents $J_h$ constrained by $W_{e,\mathrm{out}} \leq W_m$")
    ax2.set_xlim(0, 0.52)
    ax2.set_ylim(0.3, 3.2)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_vmin_and_slemma.png"), bbox_inches="tight")
    plt.close(fig)
    print("Saved fig1_q_bounds_and_crossover.png and fig2_vmin_and_crossover -> fig2_vmin_and_slemma.png")


if __name__ == "__main__":
    main()
