"""
Publication-Quality 4-Figure Generator for PC-008463
(Plasmoid and Turbulence Control of 3D Fluid-Scale Reconnection).

Reads compact processed JSON/NPZ outputs in submission/PC-008463/data/ and generates:
  1. fig1_regime_phase_diagram.png
  2. fig2_spectral_stability_physics.png
  3. fig3_nonlinear_2d_verification.png
  4. fig4_ohms_law_coronal_scaling.png
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({
    "font.size": 9.5,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11.0,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 9.0,
    "ytick.labelsize": 9.0,
    "figure.dpi": 220,
    "savefig.bbox": "tight",
})


def make_fig1(spec, yz, asym, out_dir):
    """Fig 1: Unified 3D fluid-scale reconnection regime diagrams in (S_L, b_g) and (b_g, dv0)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2))

    # --- Panel A: (S_L, b_g) phase diagram S_L in [3e3, 1e14] ---
    S_arr = np.geomspace(1e4, 1e14, 200)

    def bg_khi(SL, vz0=0.12, iso_beta=None):
        Sa = 0.01 * SL
        iso_boost = (1.0 + 0.19 / iso_beta) if iso_beta is not None else 1.0
        diss = np.maximum(0.0, 1.0 - 1.85 * 2.0 / (Sa * vz0))
        return np.sqrt(iso_boost * vz0**2 * diss)

    bg_uni_10 = bg_khi(S_arr, 0.10)
    bg_iso_12 = bg_khi(S_arr, 0.12, iso_beta=0.5)

    ax1.axvspan(3e3, 1e4, color="#d9d9d9", alpha=0.60, label=r"Laminar Sweet–Parker ($S_L < S_c=10^4$)")
    ax1.fill_between(S_arr, 0.0, bg_uni_10, color="#fcae91", alpha=0.55,
                     label=r"Spontaneous Turbulence-Broadened ($V_{\rm rec}/V_A\approx 0.03$)")
    ax1.fill_between(S_arr, bg_uni_10, bg_iso_12, color="#fed976", alpha=0.48,
                     label=r"Transition Band ($v_{z0}\in[0.10,0.12]V_A$, uni$\to$iso $\beta_\infty=0.5$)")
    ax1.fill_between(S_arr, bg_iso_12, 1.35, color="#bdd7e7", alpha=0.45,
                     label=r"Flux-Rope-Mediated SGTR ($V_{\rm rec}/V_A\approx 0.01$, weak seed)")

    cs = spec["coronal_scaling"]
    SL_c = np.array([r["S_L"] for r in cs])
    ax1.plot(SL_c, [r["bg_marg_core"] for r in cs], "r-o", lw=2.0, ms=5.0,
             label=r"Chebyshev $b_{g,\rm crit}^{\rm KHI}$ (core, $v_{z0}=0.12V_A$)")
    ax1.plot(SL_c, [r["bg_cross_sp"] for r in cs], "k--s", lw=1.6, ms=4.5,
             label=r"Chebyshev $\gamma_{\rm KHI}=\gamma_{\rm tear}^{\rm SP}$ crossover")
    ax1.plot(SL_c, [r["bg_cross_pv"] for r in cs], "m:^", lw=1.5, ms=4.5,
             label=r"Chebyshev $\gamma_{\rm KHI}=\gamma_{\rm tear}^{\rm PV}$ crossover")
    ax1.plot(S_arr, bg_iso_12, color="#b30000", ls="-.", lw=1.4,
             label=r"Isothermal Harris ($\beta_\infty=0.5$): $v_{z0}\sqrt{1+0.19/\beta_\infty}$")

    # Published 3D MHD benchmarks
    ax1.scatter([1e5, 1e5], [0.010, 0.05], c="#b2182b", marker="*", s=160, edgecolor="k", lw=0.7, zorder=8)
    ax1.scatter([1e5, 2e5], [0.75, 0.75], c="#08519c", marker="D", s=65, edgecolor="k", lw=0.8, zorder=8)
    ax1.scatter([1e5], [0.50], c="#ff7f00", marker="P", s=95, edgecolor="k", lw=0.8, zorder=8)
    ax1.annotate("MR26 $b_g=0, 0.05$\n(fast $0.03$)", (1e5, 0.05), xytext=(1.5e6, 0.24),
                 fontsize=7.2, arrowprops=dict(arrowstyle="->", color="0.25", lw=0.75))
    ax1.annotate("MR26 / BRH22\n($b_g=0.75$, rope $0.01$)", (2e5, 0.75), xytext=(3e6, 0.80),
                 fontsize=7.2, arrowprops=dict(arrowstyle="->", color="0.25", lw=0.75))
    ax1.annotate("V25 $b_g=0.50$\n(forced $0.036$; unforced $0.008$)", (1e5, 0.50), xytext=(3e6, 0.45),
                 fontsize=7.2, arrowprops=dict(arrowstyle="->", color="0.25", lw=0.75))

    ax1.axvspan(1e10, 1e14, facecolor="none", hatch="///", edgecolor="0.45", alpha=0.25)
    ax1.text(3e11, 1.18, "Solar Corona\n($S_L\\sim 10^{10}$–$10^{14}$)", fontsize=7.8,
             ha="center", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.5", alpha=0.90))

    ax1.set_xscale("log")
    ax1.set_xlim(3e3, 1e14)
    ax1.set_ylim(0.0, 1.32)
    ax1.set_xlabel(r"Global Lundquist Number $S_L = L V_A / \eta$")
    ax1.set_ylabel(r"Guide-Field Ratio $b_g = B_g / B_0$")
    ax1.set_title(r"(a) 3D Reconnection Phase Diagram in $(S_L, b_g)$ (Weak Seed)")
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper left", fontsize=6.4, frameon=True, framealpha=0.94)

    # --- Panel B: (b_g, dv0/V_A) Initial-Perturbation Subcriticality Diagram ---
    bg_g = np.linspace(0.0, 1.15, 150)
    pref = 3.0 ** 0.75
    S_c = 1e4
    dv_ah_1e5_k128 = pref * (S_c**-0.5) * ((1.0 + bg_g**2)**0.125) * ((1e5 / 128.0)**0.25)
    dv_ah_1e5_macro = pref * (S_c**-0.5) * ((1.0 + bg_g**2)**0.125) * ((1e5 * 0.1)**0.25)
    dv_ah_self = pref * (S_c**-0.25) * ((1.0 + bg_g**2)**0.125)

    ax2.axvspan(0.0, 0.12, color="#fcae91", alpha=0.50, label=r"Supercritical Weak-$b_g$ KHI ($b_g < b_{g,\rm crit}^{\rm KHI}$)")
    ax2.fill_between(bg_g[bg_g >= 0.12], dv_ah_1e5_k128[bg_g >= 0.12], 1.1, color="#fdbe85", alpha=0.35,
                     label=r"Subcritical Forced Turbulence ($\delta v_0 > \delta v_{0,\rm crit}^{\rm AH}$)")
    ax2.fill_between(bg_g[bg_g >= 0.12], 1e-4, dv_ah_1e5_k128[bg_g >= 0.12], color="#bdd7e7", alpha=0.40,
                     label=r"Flux-Rope-Mediated Basin ($S_L=10^5, \ell_{\rm inj}=L/128$)")

    ax2.plot(bg_g, dv_ah_1e5_k128, "k-", lw=2.1,
             label=r"Alfvén Horizon $\delta v_{0,\rm crit}^{\rm AH}$ ($S_L=10^5, k_{\rm inj}=128$)")
    ax2.plot(bg_g, dv_ah_self, "b--", lw=1.7,
             label=r"Scale-Invariant Sub-Sheet $\delta v_{0,\rm crit}^{\rm self}$ (all $S_L$)")
    ax2.plot(bg_g, dv_ah_1e5_macro, "g:", lw=1.6,
             label=r"Macroscopic $\delta v_{0,\rm crit}^{\rm AH}$ ($S_L=10^5, \ell_{\rm inj}=0.1L$)")
    ax2.axvline(0.12, color="#b30000", ls="-", lw=1.7)

    # Overlay Pillar 2B singularity-free f_emf_core_int points!
    for r in yz["subcritical_dv_scan"]:
        f_int = r["f_emf_core_int"]
        turb = f_int >= 0.25
        ax2.scatter(r["b_g"], r["dv_amp"], c="#d62728" if turb else "#1f77b4",
                    marker="s" if turb else "o", s=55, edgecolor="k", lw=0.7, zorder=7)

    ax2.scatter([0.50], [0.141], c="#ff7f00", marker="*", s=175, edgecolor="k", lw=0.8, zorder=9)
    ax2.scatter([0.50, 0.75], [3e-4, 1e-3], c="#08519c", marker="D", s=65, edgecolor="k", lw=0.8, zorder=9)
    ax2.scatter([0.05], [1e-3], c="#b2182b", marker="*", s=165, edgecolor="k", lw=0.8, zorder=9)
    ax2.annotate("V25 forced ($P_{\\rm inj}=0.1$)\n$\\delta v_0\\approx 0.14V_A$ ($0.036$)",
                 (0.50, 0.141), xytext=(0.66, 0.50), fontsize=7.1,
                 arrowprops=dict(arrowstyle="->", color="0.2", lw=0.75))
    ax2.annotate("MR26 $b_g=0.75$ ($10^{-3}$)\n& V25 unforced", (0.75, 1e-3), xytext=(0.79, 3.2e-4),
                 fontsize=7.1, arrowprops=dict(arrowstyle="->", color="0.2", lw=0.75))
    ax2.annotate("MR26 $b_g=0.05$\n(spontaneous)", (0.05, 1e-3), xytext=(0.15, 4.5e-4),
                 fontsize=7.1, arrowprops=dict(arrowstyle="->", color="0.2", lw=0.75))

    ax2.set_yscale("log")
    ax2.set_xlim(0.0, 1.15)
    ax2.set_ylim(2e-4, 1.05)
    ax2.set_xlabel(r"Guide-Field Ratio $b_g = B_g / B_0$")
    ax2.set_ylabel(r"Initial Perturbation Amplitude $\delta v_0 / V_A$")
    ax2.set_title(r"(b) Initial-Amplitude Subcriticality & Alfvén Horizon")
    ax2.grid(True, which="both", alpha=0.22)
    h2, l2 = ax2.get_legend_handles_labels()
    h2.extend([
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#d62728", markeredgecolor="k", ms=6,
               label=r"2D $(y,z)$: $\overline{f}_{\rm EMF}\geq 0.25$"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#1f77b4", markeredgecolor="k", ms=6,
               label=r"2D $(y,z)$: $\overline{f}_{\rm EMF}<0.25$"),
    ])
    ax2.legend(handles=h2, loc="center right", bbox_to_anchor=(0.99, 0.44), fontsize=6.2, frameon=True, framealpha=0.95)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_regime_phase_diagram.png"))
    plt.close(fig)


def make_fig2(spec, out_dir):
    """Fig 2: Pillar 1 exact 3D Chebyshev stability mechanisms."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 4.7))

    # Panel A: gamma_KHI(b_g) across vz0 + hybrid Harris->ForceFree zeta
    cols = ["#1b9e77", "#d95f02", "#e7298a", "#7570b3", "#66a61e"]
    for c, curve in zip(cols, spec["corrugation_khi"]["bg_curves"]):
        bgs = [p["b_g"] for p in curve["points"]]
        gs = [p["gamma_max"] for p in curve["points"]]
        ax1.plot(bgs, gs, "-o", color=c, lw=1.7, ms=3.8, label=rf"$v_{{z0}}={curve['vz0']:.2f}\,V_A$")

    zs = [p["zeta"] for p in spec["corrugation_khi"]["hybrid_zeta"]]
    gz = [p["gamma_max"] for p in spec["corrugation_khi"]["hybrid_zeta"]]
    ax1.plot(zs, gz, "k--s", lw=1.7, ms=4.2, label=r"Hybrid $B_z=\zeta\,\mathrm{sech}(y)$ ($b_g=0, v_{z0}=0.12$)")
    ax1.axhline(6.041e-3, color="0.4", ls=":", lw=1.3, label=r"Tearing $\gamma_{\rm tear}(S_a=10^4)$")
    ax1.set_xlim(0.0, 0.55)
    ax1.set_ylim(-0.001, 0.042)
    ax1.set_xlabel(r"Uniform Guide Field $b_g$ (solid) or Force-Free Core $\zeta$ (dashed)")
    ax1.set_ylabel(r"Peak Corrugation Growth Rate $\gamma_{\max}\,a/V_A$")
    ax1.set_title(r"(a) Corrugation KHI Cutoff: Uniform $b_g$ vs. Force-Free $\zeta$")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper right", fontsize=6.8)

    # Panel B: Resolved Compressible beta_inf (S_a=1e4, kz=0.44) + Pm scan
    bc = spec["corrugation_khi"]["beta_compressibility"]
    uni = [r for r in bc if r["density_mode"] == "uniform"]
    iso = [r for r in bc if r["density_mode"] == "isothermal"]
    ax2.plot([r["beta_inf"] for r in uni], [r["b_g_crit"] for r in uni], "b-o", lw=1.9, ms=5.5,
             label=r"Compressible Uniform-$\rho$ ($k_z a=0.44$)")
    ax2.plot([r["beta_inf"] for r in iso], [r["b_g_crit"] for r in iso], "r-s", lw=1.9, ms=5.5,
             label=r"Compressible Isothermal Harris ($k_z a=0.44$)")
    betas_fine = np.geomspace(0.45, 70.0, 100)
    ax2.plot(betas_fine, 0.09644 * np.sqrt(1.0 + 0.19 / betas_fine), "r--", lw=1.4, alpha=0.85,
             label=r"Overlap law: $b_{g,\rm uni}\sqrt{1+0.19/\beta_\infty}$")

    ax2b = ax2.twinx()
    pms_1e3 = [r for r in spec["corrugation_khi"]["prandtl_scan"] if abs(r["S_a"] - 1e3) < 1]
    pms_1e5 = [r for r in spec["corrugation_khi"]["prandtl_scan"] if abs(r["S_a"] - 1e5) < 1]
    ax2b.plot([max(r["Pm"], 0.5) for r in pms_1e3], [r["gamma_bg0"] * 1e3 for r in pms_1e3],
              "g-^", lw=1.5, ms=5, alpha=0.85, label=r"$\gamma_{\rm KHI}(P_m)$ [$S_a=10^3$; $P_m=0$ at $0.5$]")
    ax2b.plot([max(r["Pm"], 0.5) for r in pms_1e5], [r["gamma_bg0"] * 1e3 for r in pms_1e5],
              "g:v", lw=1.4, ms=5, alpha=0.85, label=r"$\gamma_{\rm KHI}(P_m)$ [$S_a=10^5$; $P_m=0$ at $0.5$]")
    ax2b.set_ylabel(r"$\gamma_{\rm KHI}(b_g=0)\times 10^3$ vs. $P_m$ (green)", color="g")
    ax2b.tick_params(axis="y", labelcolor="g")
    ax2b.set_ylim(0, 30)

    ax2.set_xscale("log")
    ax2.set_xlim(0.4, 80.0)
    ax2.set_ylim(0.088, 0.125)
    ax2.set_xlabel(r"Plasma $\beta_\infty$ (blue/red) or Magnetic Prandtl Number $P_m$ (green)")
    ax2.set_ylabel(r"Critical Guide Field $b_{g,\rm crit}(k_z a=0.44)$")
    ax2.set_title(r"(b) Compressibility ($\beta_\infty$) & Viscosity ($P_m$) Control")
    ax2.grid(True, which="both", alpha=0.22)
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=6.3, framealpha=0.93)

    # Panel C: 3D oblique tearing resonant-surface shift |y_s| & growth-rate ratio vs theta
    bg_cols = {0.0: "#1f77b4", 0.05: "#d62728", 0.15: "#ff7f0e", 0.50: "#2ca02c", 0.75: "#9467bd"}
    for entry in spec["oblique_tearing"]:
        if entry["equilibrium"] != "harris":
            continue
        bg = entry["b_g"]
        ths = [a["theta_deg"] for a in entry["angles"]]
        g0 = entry["angles"][0]["gamma_star"]
        grat = [a["gamma_star"] / g0 for a in entry["angles"]]
        ax3.plot(ths, grat, "-o", color=bg_cols[bg], lw=1.7, ms=4.2, label=rf"Harris $b_g={bg:.2f}$ ($\gamma/\gamma_0$)")
    ff0 = [e for e in spec["oblique_tearing"] if e["equilibrium"] == "force_free" and e["b_g"] == 0.0][0]
    ax3.plot([a["theta_deg"] for a in ff0["angles"]],
             [a["gamma_star"] / ff0["angles"][0]["gamma_star"] for a in ff0["angles"]],
             "k--d", lw=1.5, ms=4.2, label=r"Force-Free $b_g=0$ ($\gamma/\gamma_0$)")

    ax3b = ax3.twinx()
    for bg_s in [0.05, 0.50, 0.75]:
        ent = [e for e in spec["oblique_tearing"] if e["equilibrium"] == "harris" and e["b_g"] == bg_s][0]
        ax3b.plot([a["theta_deg"] for a in ent["angles"]], [abs(a["y_s"]) for a in ent["angles"]],
                  ":", color=bg_cols[bg_s], lw=1.6, alpha=0.85)
    ax3b.set_ylabel(r"Resonant Surface $|y_s|/a$ (dotted)", color="0.3")
    ax3b.set_ylim(0, 1.55)

    ax3.set_xlim(0, 76)
    ax3.set_ylim(0.0, 1.08)
    ax3.set_xlabel(r"Obliquity Angle $\theta = \arctan(k_z/k_x)$ [deg]")
    ax3.set_ylabel(r"Normalized Tearing Growth Rate $\gamma(\theta)/\gamma(0)$")
    ax3.set_title(r"(c) 3D Oblique Tearing & Resonant-Surface Overlap")
    ax3.grid(True, alpha=0.25)
    ax3.legend(loc="lower left", fontsize=6.7, framealpha=0.93)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_spectral_stability_physics.png"))
    plt.close(fig)


def make_fig3(spec, xy, yz, yz_snaps, out_dir):
    """Fig 3: Converged 2.5D nonlinear resistive MHD verification (Pillars 2A & 2B)."""
    fig = plt.figure(figsize=(13.8, 8.4))
    gs = fig.add_gridspec(2, 2, hspace=0.33, wspace=0.28)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 0])
    ax4 = fig.add_subplot(gs[1, 1])

    # Panel A: 2.5D (x,y) compressible self-generated v_z(b_g) & V_rec invariance
    bgs_xy = [r["b_g"] for r in xy["bg_scan"]]
    vz_pk = [r["vz_max_peak"] for r in xy["bg_scan"]]
    vz_sh = [r["vz_shear_p95_peak"] for r in xy["bg_scan"]]
    vrec = [r["V_rec_active_mean"] for r in xy["bg_scan"]]
    ff_xy = [r for r in xy["extra_cases"] if r["label"] == "force_free_bg0"][0]

    ax1.plot(bgs_xy, vz_pk, "r-o", lw=2.0, ms=5.5, label=r"Harris $\max|v_z|/V_A$ (from $v_z(0)\equiv 0$)")
    ax1.plot(bgs_xy, vz_sh, "m--s", lw=1.6, ms=5.0, label=r"Harris cross-sheet shear $\Delta v_{z,95}/(2V_A)$")
    ax1.scatter([0.0], [ff_xy["vz_max_peak"]], c="#ff7f00", marker="D", s=85, edgecolor="k", lw=0.8, zorder=8,
                label=r"Force-Free ($b_g=0, \zeta=1$): $\max|v_z|=0.101V_A$")
    ax1.axvspan(0.0, 0.12, color="#fcae91", alpha=0.32)

    ax1b = ax1.twinx()
    ax1b.plot(bgs_xy, vrec, "b-^", lw=1.6, ms=5.5, label=r"2.5D $V_{\rm rec}/V_A$ (right axis, invariant)")
    ax1b.set_ylabel(r"2.5D Active Rate $V_{\rm rec}/V_A$ (blue)", color="b")
    ax1b.tick_params(axis="y", labelcolor="b")
    ax1b.set_ylim(0.0, 0.015)

    ax1.set_xlim(-0.03, 0.78)
    ax1.set_ylim(-0.004, 0.118)
    ax1.set_xlabel(r"Uniform Guide Field $b_g = B_g / B_0$")
    ax1.set_ylabel(r"Self-Generated Out-of-Plane Flow $|v_z|/V_A$")
    ax1.set_title(r"(a) 2.5D $(x,y)$ Compressible Reconnection ($S_L=10^4, \beta_\infty=2$)")
    ax1.grid(True, alpha=0.25)
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=6.7, framealpha=0.93)

    # Panel B: 2.5D (y,z) sharp nonlinear transition vs b_g (singularity-free f_emf_core_int!)
    scan = yz["bg_transition_scan"]
    bgs_yz = [r["b_g"] for r in scan]
    femf_int = [r["f_emf_core_int"] for r in scan]
    broad = [r["broadening_ratio"] for r in scan]
    # Exact Pillar 1 finite-box Lz/a = 16 linear cutoff
    lz16_entry = [r for r in spec["corrugation_khi"]["finite_Lz_neutral_curve"] if abs(r["Lz_over_a"] - 16.0) < 0.2][0]
    bg_lin_lz16 = lz16_entry["bg_crit_vz015_Sa5e3"]

    ax2.plot(bgs_yz, femf_int, "r-o", lw=2.1, ms=5.5, label=r"Time-Integrated EMF Share $\overline{f}_{\rm EMF}$")
    ax2.axvline(bg_lin_lz16, color="k", ls="--", lw=1.4,
                label=rf"Pillar 1 linear cutoff ($L_z/a=16$): $b_g={bg_lin_lz16:.3f}$")
    ff_pt = [r for r in yz["equilibrium_zeta_scan"] if abs(r["zeta"] - 1.0) < 1e-6][0]
    ax2.scatter([0.0], [ff_pt["f_emf_core_int"]], c="#1f77b4", marker="D", s=90, edgecolor="k", lw=0.9, zorder=8,
                label=r"Force-Free ($\zeta=1, b_g=0$): $\overline{f}_{\rm EMF}=0.000$")

    ax2b = ax2.twinx()
    ax2b.plot(bgs_yz, broad, "g--s", lw=1.7, ms=4.8, label=r"Layer Broadening $\delta_B/\delta_0$ (right axis)")
    ax2b.set_ylabel(r"Mean Layer Broadening $\delta_B / \delta_0$ (green)", color="g")
    ax2b.tick_params(axis="y", labelcolor="g")
    ax2b.set_ylim(0.95, 2.75)

    ax2.set_xlim(-0.03, 0.78)
    ax2.set_ylim(-0.05, 1.08)
    ax2.set_xlabel(r"Uniform Guide Field $b_g = B_g / B_0$")
    ax2.set_ylabel(r"Core-Integrated Fluctuation EMF $\overline{f}_{\rm EMF}$")
    ax2.set_title(r"(b) 2.5D $(y,z)$ Sharp Transition ($S_a=5\times 10^3, v_{z0}=0.15V_A$)")
    ax2.grid(True, alpha=0.25)
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="center right", fontsize=6.7, framealpha=0.93)

    # Panels C & D: 2D (y,z) cross-sheet Bx snapshots around lower sheet y1 = -Ly/4 = -5.0
    for ax, key, title in [
        (ax3, "harris_bg00", r"(c) Harris $b_g=0$: Corrugated Broadened Layer ($\overline{f}_{\rm EMF}=0.980, 2.49\times$)"),
        (ax4, "harris_bg15", r"(d) Harris $b_g=0.15$ (and Force-Free $b_g=0$): Coherent Narrow Sheet ($\overline{f}_{\rm EMF}=0$)"),
    ]:
        Bx = yz_snaps[key + "_Bx"]
        y = yz_snaps[key + "_y"]
        z = yz_snaps[key + "_z"]
        y_rel = y - (-5.0)
        sel = np.abs(y_rel) <= 4.5
        im = ax.pcolormesh(z, y_rel[sel], Bx[sel, :], shading="auto", cmap="RdBu_r", vmin=-1.0, vmax=1.0)
        ax.contour(z, y_rel[sel], Bx[sel, :], levels=[0.0], colors="k", linewidths=1.1)
        ax.set_xlabel(r"Guide-Field Coordinate $z / a$")
        ax.set_ylabel(r"Cross-Sheet Coordinate $(y - y_1) / a$")
        ax.set_title(title, fontsize=10.2)
        cb = plt.colorbar(im, ax=ax, pad=0.02)
        cb.set_label(r"Reconnecting Field $B_x / B_0$")

    plt.savefig(os.path.join(out_dir, "fig3_nonlinear_2d_verification.png"))
    plt.close(fig)


def make_fig4(spec, asym, out_dir):
    """Fig 4: Exact Ampère-Ohm's-law EMF split & Coronal S_L -> 10^14 scaling."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 4.9))

    S_arr = np.geomspace(1e4, 1e14, 150)
    f_eta_rope = np.minimum(1.0, 1.0 / (S_arr * np.hypot(100.0 / S_arr, 0.0018) * 0.01))
    f_eta_turb = np.minimum(1.0, 1.0 / (S_arr * 0.0070 * 0.030))

    ax1.plot(S_arr, f_eta_rope, "b-", lw=2.2, label=r"Flux-Rope Eulerian $f_\eta = \eta\langle J_z\rangle/\langle E_z\rangle$ ($\sigma_y=1.8\times 10^{-3}L$)")
    ax1.plot(S_arr, f_eta_turb, "r--", lw=2.2, label=r"Turbulence-Broadened Eulerian $f_\eta$ ($\delta_B=7\times 10^{-3}L, V_{\rm rec}=0.03$)")
    ax1.axhline(1.0, color="b", ls=":", lw=1.6, label=r"Rope Local Sheet-Centered $\eta J_{z,\rm sheet}/(0.01 V_A B_0) \equiv 1$ (all $S_L$)")

    ax1.scatter([1e5], [0.50], c="b", marker="D", s=85, edgecolor="k", lw=0.8, zorder=7)
    ax1.scatter([1e5], [0.05], c="r", marker="*", s=160, edgecolor="k", lw=0.8, zorder=7)
    ax1.scatter([2e5], [0.05], c="#3182bd", marker="s", s=70, edgecolor="k", lw=0.8, zorder=7)
    ax1.annotate("MR26 $b_g=0.75$\n($\\sim 50\\%$ resistive)", (1e5, 0.50), xytext=(4e6, 0.14),
                 fontsize=7.4, arrowprops=dict(arrowstyle="->", color="0.25", lw=0.75))
    ax1.annotate("MR26 $b_g=0$\n($\\sim 5\\%$, $10\\times$ lower)", (1e5, 0.05), xytext=(6e7, 1.2e-2),
                 fontsize=7.4, arrowprops=dict(arrowstyle="->", color="0.25", lw=0.75))
    ax1.annotate("BRH22 $b_g=0.75$\n(broader core)", (2e5, 0.05), xytext=(2.2e4, 1.2e-3),
                 fontsize=7.2, arrowprops=dict(arrowstyle="->", color="0.25", lw=0.75))

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1e4, 1e14)
    ax1.set_ylim(1e-11, 3.0)
    ax1.set_xlabel(r"Global Lundquist Number $S_L$")
    ax1.set_ylabel(r"Resistive Fraction of Mean Electric Field $f_\eta = \eta\langle J_z\rangle/\langle E_z\rangle$")
    ax1.set_title(r"(a) Exact Ampère–Ohm's-Law Split: $f_\eta \propto S_L^{-1}$ vs. Local Sheet")
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="lower left", fontsize=6.8, framealpha=0.93)

    cs = spec["coronal_scaling"]
    SL = np.array([r["S_L"] for r in cs])
    ax2.plot(SL, [r["g_khi_sp_global"] for r in cs], "r-o", lw=2.1, ms=5.5,
             label=r"KHI Corrugation on SP Sheet ($\propto S_L^{1/2}$)")
    ax2.plot(SL, [r["g_tear_sp_global"] for r in cs], "b-s", lw=2.0, ms=5.5,
             label=r"Plasmoid Tearing on SP Sheet ($\propto S_L^{1/4}$, LSC07)")
    ax2.plot(SL, [r["g_khi_pv_global"] for r in cs], "m--^", lw=1.8, ms=5,
             label=r"KHI Corrugation on Ideal-Tearing Sheet ($\propto S_L^{1/3}$)")
    ax2.plot(SL, [r["g_tear_pv_global"] for r in cs], "k:D", lw=1.7, ms=5,
             label=r"Pucci–Velli Ideal Tearing ($\gamma\tau_A \to 0.6235$, $S_L$-indep.)")

    ax2.axvline(1e5, color="0.45", ls="--", lw=1.0)
    ax2.text(1.4e5, 0.24, "MR26 ($S_L=10^5$):\ntearing precedes KHI\non SP sheet", fontsize=7.2,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.6", alpha=0.90))
    ax2.text(3.5e8, 2.5e2, "Coronal limit ($S_L\\geq 10^{10}$):\nKHI outpaces SP tearing\nby $10$–$37\\times$ ($b_g<b_{g,\\rm crit}$)",
             fontsize=7.2, bbox=dict(boxstyle="round,pad=0.2", fc="#fff5eb", ec="#d95f02", alpha=0.92))

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(1e4, 1e12)
    ax2.set_ylim(0.15, 5e4)
    ax2.set_xlabel(r"Global Lundquist Number $S_L$")
    ax2.set_ylabel(r"Global Growth Rate $\gamma\,\tau_{A,L} = \gamma\,L/V_A$")
    ax2.set_title(r"(b) Asymptotic Coronal Growth-Rate Hierarchy ($v_{z0}=0.12V_A$)")
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="upper left", fontsize=6.8, framealpha=0.93)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig4_ohms_law_coronal_scaling.png"))
    plt.close(fig)


def main():
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.path.join(base, "data")
    fig_dir = os.path.join(base, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    spec = json.load(open(os.path.join(data_dir, "spectral_study.json")))
    xy = json.load(open(os.path.join(data_dir, "nonlinear_2d_xy.json")))
    yz = json.load(open(os.path.join(data_dir, "nonlinear_2d_yz.json")))
    asym = json.load(open(os.path.join(data_dir, "asymptotic_regime_model.json")))
    yz_snaps = np.load(os.path.join(data_dir, "yz_snapshots.npz"))

    make_fig1(spec, yz, asym, fig_dir)
    make_fig2(spec, fig_dir)
    make_fig3(spec, xy, yz, yz_snaps, fig_dir)
    make_fig4(spec, asym, fig_dir)
    print(f"Generated 4 publication figures in {fig_dir}")


if __name__ == "__main__":
    main()
