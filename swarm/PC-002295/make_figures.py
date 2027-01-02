"""Generate publication-quality figures for PC-002295 (Revised) from partA_interior.json and partB_exterior.json.

Usage:
  python3 submission/make_figures.py
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def make_fig1(pa):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7), dpi=180)
    plt.subplots_adjust(wspace=0.32, left=0.055, right=0.98, top=0.88, bottom=0.14)

    # Panel A: 2D (B_pole, f_core) damping-time phase diagram at eps_Xc = 0.10
    ax = axes[0]
    grid = pa["B_fcore_grid_eps010"]
    Bs = sorted(set(r["B_pole_G"] for r in grid))
    fcs = sorted(set(r["f_core"] for r in grid))
    Z = np.zeros((len(fcs), len(Bs)))
    for r in grid:
        i = fcs.index(r["f_core"])
        j = Bs.index(r["B_pole_G"])
        Z[i, j] = r["tau1_odd_s"]

    B_arr = np.array(Bs) / 1e15
    fc_arr = np.array(fcs)
    im = ax.pcolormesh(B_arr, fc_arr, Z, norm=LogNorm(vmin=0.01, vmax=3.0), cmap="viridis", shading="auto")
    cb = plt.colorbar(im, ax=ax, pad=0.02)
    cb.set_label(r"$\tau_{\mathrm{damp}}(n=1,\;625\;\mathrm{Hz})$ [s]", fontsize=9)
    cs = ax.contour(B_arr, fc_arr, Z, levels=[0.03, 0.1, 0.4, 0.5, 1.0], colors=["white", "white", "#ff6b6b", "#ffdd57", "white"],
                    linestyles=["--", ":", "-", "-", ":"], linewidths=[1.1, 1.0, 2.2, 1.6, 1.0])
    ax.clabel(cs, fmt=lambda v: f"{v:.2g} s", fontsize=8, inline=True)
    ax.axvspan(1.5, 2.0, color="red", alpha=0.12, label=r"SGR 1806$-$20 $B_p$")
    ax.axvline(0.483, color="cyan", ls="-.", lw=1.3, label=r"Gabler+18 $B_{\rm brk}$ ($\varepsilon_* X_c=0.1$)")
    ax.set_yscale("log")
    ax.set_xlabel(r"Surface Polar Field $B_{\rm pole}$ [$10^{15}$ G]", fontsize=10)
    ax.set_ylabel(r"Core-Threading Fraction $f_{\rm core}$", fontsize=10)
    ax.set_title(r"(a) 625 Hz Damping Phase Diagram ($\varepsilon_* X_c = 0.10$)", fontsize=10.5)
    ax.legend(loc="lower left", fontsize=7.5, framealpha=0.85)
    ax.set_ylim(0.025, 1.15)

    # Panel B: 4 Magnetic Topologies comparison (~625 Hz n=1 vs ~1830 Hz higher overtone at B=1.5e15 G)
    ax = axes[1]
    topos = pa["topology_comparison_1p5e15G"]
    labels = [
        "Core Dipole\n($f_{\\rm core}=1$)",
        "Dip+Quad\n($q=0.7$)",
        "Dip+Tor\n($B_\\phi=2B_p$)",
        "Expelled\n($f=0.12$)",
        "Exp+Tor\n($f=0.10$)",
        "Crust Mult.\n($f=0.10$)",
        "Expelled\n($f=0.04$)",
    ]
    order = [0, 3, 5, 1, 6, 4, 2]
    t1 = [topos[i]["tau1_s"] for i in order]
    thi = [topos[i]["tauhi_s"] for i in order]
    x = np.arange(len(order))
    w = 0.36
    ax.bar(x - w / 2, t1, width=w, color="#2b6cb0", label=r"$n=1$ ($\approx 625$ Hz)")
    ax.bar(x + w / 2, thi, width=w, color="#dd6b20", label=r"High overtone ($n=4, \approx 1830$ Hz)")
    ax.axhline(0.40, color="#c53030", ls="-", lw=1.5, label=r"RHESSI $Q=790$ ($\tau\approx 0.40$ s)")
    ax.axhspan(0.40, 0.60, color="#c53030", alpha=0.12)
    ax.axhline(0.03, color="gray", ls="--", lw=1.1, label=r"van Hoven & Levin ($\sim 0.03$ s)")
    ax.set_yscale("log")
    ax.set_ylim(0.008, 2.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.3, rotation=22, ha="right")
    ax.set_ylabel(r"Continuum Damping Time $\tau_{\rm damp}$ [s]", fontsize=10)
    ax.set_title(r"(b) Topologies at $B_p = 1.5\times 10^{15}$ G (625 vs 1830 Hz)", fontsize=10.2)
    ax.legend(loc="upper left", fontsize=7.1, framealpha=0.88)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Breakout vs Lifetime Squeeze across eps_Xc in [0.04, 1.0] & Equatorial Turnover
    ax = axes[2]
    bexc = pa["B_epsXc_grid"]
    colors = {0.04: "#2b6cb0", 0.10: "#2f855a", 0.30: "#d69e2e", 1.00: "#c53030"}
    for exc in [0.04, 0.10, 0.30, 1.00]:
        sub1 = sorted([r for r in bexc if abs(r["eps_Xc"] - exc) < 1e-6 and abs(r["f_core"] - 1.0) < 1e-6], key=lambda x: x["B_pole_G"])
        sub0 = sorted([r for r in bexc if abs(r["eps_Xc"] - exc) < 1e-6 and abs(r["f_core"] - 0.10) < 1e-6], key=lambda x: x["B_pole_G"])
        ax.plot([r["B_pole_G"] / 1e15 for r in sub1], [r["tau1_s"] for r in sub1], "o-", color=colors[exc], lw=1.7, ms=4.5,
                label=rf"$\varepsilon_* X_c={exc:.2f}$ ($f=1$)")
        ax.plot([r["B_pole_G"] / 1e15 for r in sub0], [r["tau1_s"] for r in sub0], "s--", color=colors[exc], lw=1.2, ms=3.8, alpha=0.75)
    locB = pa["equatorial_localization_vs_B"]
    ax.plot([r["B_pole_G"] / 1e15 for r in locB], [r["tau_s"] for r in locB], "k:", lw=1.5, label=r"Eq.-loc. turnover ($f=1, 0.10$)")
    ax.axhline(0.40, color="#c53030", ls="-", lw=1.4)
    ax.text(2.2, 0.45, r"Obs. $\tau \gtrsim 0.4$ s", color="#c53030", fontsize=8.2, fontweight="bold")
    ax.set_yscale("log")
    ax.set_ylim(0.003, 1.5)
    ax.set_xlim(0.4, 5.2)
    ax.set_xlabel(r"Surface Polar Field $B_{\rm pole}$ [$10^{15}$ G]", fontsize=10)
    ax.set_ylabel(r"$\tau_{\rm damp}(625\;\mathrm{Hz})$ [s]", fontsize=10)
    ax.set_title(r"(c) Superfluid Entrainment & Core Expulsion", fontsize=10.5)
    ax.legend(loc="lower right", fontsize=7.2, ncol=1, framealpha=0.88)
    ax.grid(True, alpha=0.25)

    fig.suptitle("Part A: Relativistic 2D Crust-Core Mode Identification & Resonant-Absorption Damping Bounds", fontsize=12, fontweight="bold", y=0.97)
    out_path = os.path.join(OUT_DIR, "fig1_interior_modes_damping.png")
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig2(pb):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=180)
    plt.subplots_adjust(wspace=0.31, left=0.055, right=0.98, top=0.88, bottom=0.16)

    # Panel A: Relativistic Force-Free Alfvén Loop Resonance Spectra vs Cyclotron Scattering Zones
    ax = axes[0]
    sp = pb["bvp_resonance_spectra"]
    ax.plot(sp["625_ell3"]["R_max_Rs"], sp["625_ell3"]["dBphi_max_over_B0"], "-", color="#c53030", lw=2.0, label=r"625 Hz, $\ell=3$ (odd; $\lambda/2$ at $9.2\,R_*$)")
    ax.plot(sp["625_ell2"]["R_max_Rs"], sp["625_ell2"]["dBphi_max_over_B0"], "--", color="#2b6cb0", lw=1.6, label=r"625 Hz, $\ell=2$ (even; $\lambda$ at $15.5\,R_*$)")
    ax.plot(sp["1840_ell2"]["R_max_Rs"], sp["1840_ell2"]["dBphi_max_over_B0"], "-", color="#2f855a", lw=1.7, label=r"1840 Hz, $\ell=2$ ($\lambda$ at $5.8\,R_*$)")
    ax.plot(sp["static_ell2"]["R_max_Rs"], sp["static_ell2"]["dBphi_max_over_B0"], ":", color="black", lw=1.5, label=r"Static $\omega\to 0$, $\ell=2$ (Gabler+14)")
    ax.axvspan(4.3, 5.4, color="#dd6b20", alpha=0.18, label=r"$r_{\rm res}$(100–200 keV)")
    ax.axvspan(5.4, 8.6, color="#3182ce", alpha=0.12, label=r"$r_{\rm res}$(25–100 keV)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2.0, 26.0)
    ax.set_ylim(1e-3, 0.45)
    ax.set_xlabel(r"Dipole Loop Apex Radius $R_{\max}$ [$R_*$]", fontsize=10)
    ax.set_ylabel(r"Peak Twist Amplitude $\max|\delta B_\phi / B_0|$", fontsize=10)
    ax.set_title(r"(a) Alfvén Loop Resonances ($\xi/R_*=5\times 10^{-3}, Q_{\rm ext}=10$)", fontsize=9.8)
    ax.legend(loc="lower right", fontsize=6.9, framealpha=0.88)
    ax.grid(True, alpha=0.25)

    # Panel B: Matched-Phase (phi_rot = 0.542, hard-band flux peak) RMS across 2-45, 25-100, 100-200 keV + angle-avg
    ax = axes[1]
    sci = pb["science_suite"]
    cases = [
        ("Static $\\ell=2$\n(11 keV)",     "static_f0_ell2_hot11"),
        ("625 $\\ell=3$\n(11 keV)",        "625_ell3_hot11_LTon"),
        ("625 $\\ell=3$\n(4.5 keV)",       "625_ell3_cool4p5_LTon"),
        ("1840 $\\ell=2$\n(7.5 keV, LT)",  "1840_ell2_mid7p5_LTon"),
        ("1840 $\\ell=2$\n(7.5, no LT)",   "1840_ell2_mid7p5_LToff"),
        ("1840 $\\ell=2$\n(4.5 keV, LT)",  "1840_ell2_cool4p5_LTon"),
    ]
    x = np.arange(len(cases))
    w = 0.20
    r245 = [100 * sci[k]["bands"]["2-45 keV"]["at_hard_peak"]["rms1"] for _, k in cases]
    e245 = [100 * sci[k]["bands"]["2-45 keV"]["at_hard_peak"]["se_rms1"] for _, k in cases]
    r25 = [100 * sci[k]["bands"]["25-100 keV"]["at_hard_peak"]["rms1"] for _, k in cases]
    e25 = [100 * sci[k]["bands"]["25-100 keV"]["at_hard_peak"]["se_rms1"] for _, k in cases]
    r100 = [100 * sci[k]["bands"]["100-200 keV"]["at_hard_peak"]["rms1"] for _, k in cases]
    e100 = [100 * sci[k]["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"] for _, k in cases]
    r100_avg = [100 * sci[k]["bands"]["100-200 keV"]["angle_avg"]["rms1"] for _, k in cases]
    e100_avg = [100 * sci[k]["bands"]["100-200 keV"]["angle_avg"]["se_rms1"] for _, k in cases]

    ax.bar(x - 1.5 * w, r245, yerr=e245, width=w, capsize=2.0, color="#805ad5", label="2–45 keV ($\\phi=0.542$)")
    ax.bar(x - 0.5 * w, r25, yerr=e25, width=w, capsize=2.0, color="#3182ce", label="25–100 keV ($\\phi=0.542$)")
    ax.bar(x + 0.5 * w, r100, yerr=e100, width=w, capsize=2.0, color="#c53030", label="100–200 keV ($\\phi=0.542$)")
    ax.bar(x + 1.5 * w, r100_avg, yerr=e100_avg, width=w, capsize=2.0, color="#718096", label="100–200 keV (angle-avg)")
    ax.axhspan(17.0, 23.0, color="#c53030", alpha=0.10, label=r"RHESSI 626 Hz ($20\pm 3\%$)")
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cases], fontsize=7.3, rotation=18, ha="right")
    ax.set_ylabel("Fractional RMS Amplitude [%]", fontsize=10)
    ax.set_ylim(0, 24.5)
    ax.set_title(r"(b) Matched-Phase ($\phi=0.542$) RMS ($\xi/R_*=6\times 10^{-3}, Q=10$)", fontsize=9.6)
    ax.legend(loc="upper left", fontsize=6.6, framealpha=0.88)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Crustal Displacement Scaling (xi/R_*) at Q_ext=10 vs Q_ext=3 (matched phase phi=0.542)
    ax = axes[2]
    amp = pb["amplitude_scaling"]
    xis = [r["xi_over_R"] * 1e3 for r in amp]
    ax.axvspan(0.8, 3.0, color="#38a169", alpha=0.11, label=r"Elastic/tail-energy viable ($\xi/R_*\leq 3\times 10^{-3}$)")
    ax.errorbar(xis, [100 * r["res625_ell3_hot11_Q10"]["at_hard_peak"]["100-200 keV"]["rms1"] for r in amp],
                yerr=[100 * r["res625_ell3_hot11_Q10"]["at_hard_peak"]["100-200 keV"]["se_rms1"] for r in amp],
                fmt="o-", color="#c53030", lw=1.9, capsize=3, label=r"625 $\ell=3$, 100–200 ($Q=10, \mathcal{M}=2$)")
    ax.errorbar(xis, [100 * r["res625_ell3_hot11_Q3"]["at_hard_peak"]["100-200 keV"]["rms1"] for r in amp],
                yerr=[100 * r["res625_ell3_hot11_Q3"]["at_hard_peak"]["100-200 keV"]["se_rms1"] for r in amp],
                fmt="s--", color="#dd6b20", lw=1.7, capsize=3, label=r"625 $\ell=3$, 100–200 ($Q=3, \mathcal{M}=2$)")
    ax.errorbar(xis, [100 * r["res625_ell3_hot11_Q10_M1"]["at_hard_peak"]["100-200 keV"]["rms1"] for r in amp],
                yerr=[100 * r["res625_ell3_hot11_Q10_M1"]["at_hard_peak"]["100-200 keV"]["se_rms1"] for r in amp],
                fmt="^:", color="#9b2c2c", lw=1.4, capsize=2.5, label=r"625 $\ell=3$, 100–200 ($Q=10, \mathcal{M}=1$)")
    ax.errorbar(xis, [100 * r["res1840_ell2_mid7p5_Q10"]["at_hard_peak"]["100-200 keV"]["rms1"] for r in amp],
                yerr=[100 * r["res1840_ell2_mid7p5_Q10"]["at_hard_peak"]["100-200 keV"]["se_rms1"] for r in amp],
                fmt="v-", color="#2f855a", lw=1.6, capsize=3, label=r"1840 $\ell=2$, 100–200 ($Q=10, kT=7.5$)")
    ax.errorbar(xis, [100 * r["static_ell2_hot11"]["at_hard_peak"]["100-200 keV"]["rms1"] for r in amp],
                yerr=[100 * r["static_ell2_hot11"]["at_hard_peak"]["100-200 keV"]["se_rms1"] for r in amp],
                fmt="d:", color="black", lw=1.4, capsize=2.5, label=r"Static $\ell=2$, 100–200 ($kT=11$)")
    ax.axhspan(10.0, 20.0, color="gold", alpha=0.14, label="Observed 10–20% rms")
    ax.set_xlabel(r"Crustal Surface Displacement $\xi_\phi / R_*$ [$\times 10^{-3}$; $10^{-3} = 11.7$ m]", fontsize=9.5)
    ax.set_ylabel(r"RMS at $\phi_{\rm rot}=0.542$ [%]", fontsize=10)
    ax.set_ylim(0, 22.0)
    ax.set_xlim(0.5, 15.8)
    ax.set_title(r"(c) Amplitude Scaling, $Q_{\rm ext}$ & Energetic Window", fontsize=9.8)
    ax.legend(loc="upper left", fontsize=6.4, framealpha=0.88)
    ax.grid(True, alpha=0.25)

    fig.suptitle("Part B: Finite-Frequency Alfvén Loop Resonances & Matched-Phase 3D Time-Retarded RCS Modulation", fontsize=12, fontweight="bold", y=0.97)
    out_path = os.path.join(OUT_DIR, "fig2_exterior_rcs_modulation.png")
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig3(pa, pb):
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9), dpi=180)
    plt.subplots_adjust(wspace=0.33, left=0.055, right=0.98, top=0.88, bottom=0.15)

    # Panel A: Rotational-phase profile (Flux & RMS across 2-45, 25-100, 100-200 keV for 625 Hz ell=3, kT=11 keV)
    ax = axes[0]
    d11 = pb["science_suite"]["625_ell3_hot11_LTon"]
    d45 = pb["science_suite"]["625_ell3_cool4p5_LTon"]
    phis = [r["rot_phase"] for r in d11["bands"]["100-200 keV"]["rot_profile"]]
    ax.plot(phis, [100 * r["rms1"] for r in d11["bands"]["100-200 keV"]["rot_profile"]], "o-", color="#c53030", lw=1.8, ms=4, label=r"100–200 keV ($kT=11$)")
    ax.plot(phis, [100 * r["rms1"] for r in d11["bands"]["25-100 keV"]["rot_profile"]], "s-", color="#3182ce", lw=1.5, ms=3.8, label=r"25–100 keV ($kT=11$)")
    ax.plot(phis, [100 * r["rms1"] for r in d11["bands"]["2-45 keV"]["rot_profile"]], "^-", color="#805ad5", lw=1.6, ms=4, label=r"2–45 keV ($kT=11$)")
    ax.plot(phis, [100 * r["rms1"] for r in d45["bands"]["2-45 keV"]["rot_profile"]], "v--", color="#6b46c1", lw=1.3, ms=3.5, label=r"2–45 keV ($kT=4.5$)")
    ax2 = ax.twinx()
    ax2.plot(phis, [r["rel_flux"] for r in d11["bands"]["100-200 keV"]["rot_profile"]], ":", color="#c53030", lw=1.2, alpha=0.65, label=r"$F_{\rm rel}$(100–200)")
    ax2.plot(phis, [r["rel_flux"] for r in d11["bands"]["2-45 keV"]["rot_profile"]], ":", color="#805ad5", lw=1.2, alpha=0.65, label=r"$F_{\rm rel}$(2–45)")
    ax2.set_ylabel("Relative Flux $F / F_{\\max}$ (dotted)", fontsize=9, color="#4a5568")
    ax2.set_ylim(0, 1.15)
    ax.axvline(0.542, color="#c53030", ls="-.", lw=1.0, alpha=0.6)
    ax.axvline(0.958, color="#805ad5", ls="-.", lw=1.0, alpha=0.6)
    ax.text(0.555, 13.5, r"$\phi=0.542$" + "\n(hard pk)", fontsize=7.2, color="#c53030")
    ax.text(0.79, 13.5, r"$\phi=0.958$" + "\n(soft pk)", fontsize=7.2, color="#805ad5")
    ax.set_xlabel(r"Rotational Phase $\phi_{\rm rot}$", fontsize=10)
    ax.set_ylabel("Fractional RMS [%]", fontsize=10)
    ax.set_ylim(0, 16.0)
    ax.set_xlim(0.0, 1.0)
    ax.set_title(r"(a) Rotational Phase & 2–45 keV Band ($625\;\mathrm{Hz}\;\ell=3$)", fontsize=9.6)
    ax.legend(loc="upper left", fontsize=6.7, framealpha=0.88)
    ax.grid(True, alpha=0.25)

    # Panel B: Q_ext Sensitivity Sweep (Q_ext in [1, 20]) at matched phase phi=0.542
    ax = axes[1]
    qs = pb["qext_sweep"]
    qvals = [r["Q_ext"] for r in qs["625_ell3_hot11_xi6e-3"]]
    ax.axvspan(3.0, 10.0, color="#edf2f7", alpha=0.9, label=r"Fiducial range $Q_{\rm ext}=3\text{–}10$")
    ax.errorbar(qvals, [100 * r["bands"]["100-200 keV"]["at_hard_peak"]["rms1"] for r in qs["625_ell3_hot11_xi6e-3"]],
                yerr=[100 * r["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"] for r in qs["625_ell3_hot11_xi6e-3"]],
                fmt="o-", color="#c53030", lw=1.9, capsize=3, label=r"625 $\ell=3$, 100–200 ($\xi=6\times 10^{-3}$)")
    ax.errorbar(qvals, [100 * r["bands"]["100-200 keV"]["at_hard_peak"]["rms1"] for r in qs["625_ell3_hot11_xi2e-3"]],
                yerr=[100 * r["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"] for r in qs["625_ell3_hot11_xi2e-3"]],
                fmt="s--", color="#dd6b20", lw=1.6, capsize=3, label=r"625 $\ell=3$, 100–200 ($\xi=2\times 10^{-3}$)")
    ax.errorbar(qvals, [100 * r["bands"]["25-100 keV"]["at_hard_peak"]["rms1"] for r in qs["625_ell3_hot11_xi6e-3"]],
                yerr=[100 * r["bands"]["25-100 keV"]["at_hard_peak"]["se_rms1"] for r in qs["625_ell3_hot11_xi6e-3"]],
                fmt="^-", color="#3182ce", lw=1.5, capsize=2.5, label=r"625 $\ell=3$, 25–100 ($\xi=6\times 10^{-3}$)")
    ax.errorbar(qvals, [100 * r["bands"]["100-200 keV"]["at_hard_peak"]["rms1"] for r in qs["1840_ell2_mid7p5_xi6e-3"]],
                yerr=[100 * r["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"] for r in qs["1840_ell2_mid7p5_xi6e-3"]],
                fmt="v-", color="#2f855a", lw=1.6, capsize=3, label=r"1840 $\ell=2$, 100–200 (LT ON, $6\times 10^{-3}$)")
    ax.errorbar(qvals, [100 * r["bands"]["100-200 keV"]["at_hard_peak"]["rms1"] for r in qs["1840_ell2_mid7p5_xi6e-3_noLT"]],
                yerr=[100 * r["bands"]["100-200 keV"]["at_hard_peak"]["se_rms1"] for r in qs["1840_ell2_mid7p5_xi6e-3_noLT"]],
                fmt="d:", color="#276749", lw=1.3, capsize=2.5, label=r"1840 $\ell=2$, 100–200 (LT OFF, $6\times 10^{-3}$)")
    ax.set_xscale("log")
    ax.set_xticks([1, 2, 3, 5, 10, 20])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel(r"Exterior Loop Quality Factor $Q_{\rm ext}$", fontsize=10)
    ax.set_ylabel(r"RMS at $\phi_{\rm rot}=0.542$ [%]", fontsize=10)
    ax.set_ylim(0, 19.5)
    ax.set_title(r"(b) $Q_{\rm ext}$ Sensitivity ($kT=11/7.5$ keV, $\mathcal{M}_\pm=2$)", fontsize=9.6)
    ax.legend(loc="upper left", fontsize=6.4, framealpha=0.88)
    ax.grid(True, alpha=0.25)

    # Panel C: Coupled Interior-Exterior Energy & Strain Budget vs xi/R_* (n=1, 625 Hz)
    ax = axes[2]
    en_dip2 = [e for e in pa["mode_energetics_budget"]["dipole_2p0e15_f1p00"] if e["target_Hz"] == 625.0 and e["parity"] == "odd"][0]
    en_exp15 = [e for e in pa["mode_energetics_budget"]["expelled_1p5e15_f0p03"] if e["target_Hz"] == 625.0 and e["parity"] == "odd"][0]
    en_exp20 = [e for e in pa["mode_energetics_budget"]["expelled_2p0e15_f0p02"] if e["target_Hz"] == 625.0 and e["parity"] == "odd"][0]
    xi_grid = np.geomspace(5e-4, 1.0e-2, 60)
    E_mode_dip2 = en_dip2["E_unit_erg"] * (xi_grid ** 2)
    E_sust_dip2 = en_dip2["P_core_unit_erg_s"] * 0.40 * (xi_grid ** 2)
    E_mode_exp15 = en_exp15["E_unit_erg"] * (xi_grid ** 2)
    E_mode_exp20 = en_exp20["E_unit_erg"] * (xi_grid ** 2)
    # Self-consistent exterior Poynting energy over 0.40 s for expelled-core 620.0 Hz odd eigenmode (Q=10, B=2e15 G)
    ec_620 = [r for r in pb["eigenfunction_coupled_rcs"] if r["label"] == "625 Exp 2.0e15 f=.02 od"][0]
    xi_ec_ref = ec_620["xi_peak_over_R"]
    E_ext_04_bndl = (ec_620["results"]["Q10"]["P_poynt_bundle_erg_s"] / (xi_ec_ref ** 2)) * 0.40 * (xi_grid ** 2)

    ax.plot(xi_grid * 1e3, E_sust_dip2, "-", color="#c53030", lw=2.0, label=r"$P_{\rm core}\times 0.4\,$s ($f_{\rm core}=1, 2\times 10^{15}\,$G)")
    ax.plot(xi_grid * 1e3, E_mode_dip2, "--", color="#dd6b20", lw=1.7, label=r"$E_{\rm mode}$ ($f_{\rm core}=1, 2\times 10^{15}\,$G)")
    ax.plot(xi_grid * 1e3, E_mode_exp20, "-", color="#2b6cb0", lw=1.6, label=r"$E_{\rm mode}$ (expelled $f=0.02, 2\times 10^{15}\,$G)")
    ax.plot(xi_grid * 1e3, E_mode_exp15, ":", color="#3182ce", lw=1.6, label=r"$E_{\rm mode}$ (expelled $f=0.03, 1.5\times 10^{15}\,$G)")
    ax.plot(xi_grid * 1e3, E_ext_04_bndl, "-.", color="#2f855a", lw=1.5, label=r"$P_{\rm ext,bndl}\times 0.4\,$s (620 Hz eigen)")
    ax.axhspan(1.6e46, 4.0e46, color="#c53030", alpha=0.12, label=r"Giant-flare spike ($1.6\text{–}4\times 10^{46}\,$erg)")
    ax.axhspan(5e43, 1.5e44, color="#3182ce", alpha=0.13, label=r"Pulsating tail ($\sim 10^{44}\,$erg)")
    # Mark breaking strain sigma_{r,phi} = 0.1 for n=1 (~7e-3) and 1840 Hz overtone (~3.1e-3)
    xi_brk_n1 = 0.1 / en_exp20["sigma_rphi_unit"] * 1e3
    en_hi20 = [e for e in pa["mode_energetics_budget"]["dipole_2p0e15_f1p00"] if e["target_Hz"] == 1840.0 and e["parity"] == "odd"][0]
    xi_brk_hi = 0.1 / en_hi20["sigma_rphi_unit"] * 1e3
    ax.axvline(xi_brk_n1, color="black", ls="--", lw=1.1, alpha=0.75)
    ax.text(xi_brk_n1 * 0.94, 9.0e45, r"$\sigma_{r\phi}=0.1$ ($n=1$)", fontsize=7.0, ha="right", va="center", rotation=90)
    ax.axvline(xi_brk_hi, color="#718096", ls=":", lw=1.1, alpha=0.85)
    ax.text(xi_brk_hi * 0.94, 2.5e45, r"$\sigma_{r\phi}=0.1$ (1840 Hz)", fontsize=6.8, color="#4a5568", ha="right", va="center", rotation=90)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.5, 10.0)
    ax.set_ylim(1e42, 3e47)
    ax.set_xlabel(r"Crustal Surface Displacement $\xi_\phi / R_*$ [$\times 10^{-3}$]", fontsize=9.8)
    ax.set_ylabel("Energy [erg]", fontsize=10)
    ax.set_title(r"(c) Coupled Energetic & Strain Budget ($625\;\mathrm{Hz}$)", fontsize=9.6)
    ax.legend(loc="lower right", fontsize=6.0, framealpha=0.88)
    ax.grid(True, which="both", alpha=0.22)

    fig.suptitle("Reconciling Part A & Part B: Matched Rotational Phases, $Q_{\\rm ext}$ Sensitivity & Energetic Bounds", fontsize=11.8, fontweight="bold", y=0.97)
    out_path = os.path.join(OUT_DIR, "fig3_qext_energetics_reconciliation.png")
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig4(pb):
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=180)
    plt.subplots_adjust(wspace=0.30, left=0.048, right=0.985, top=0.86, bottom=0.16)

    # Panel A: Full-Window Part A Eigenmode Audit (tau_damp vs 100-200 keV RMS at Q_ext=10, E_mode=1e44 erg, B=2e15 G)
    ax = axes[0]
    audit = pb["eigenmode_full_window_audit"]
    ax.axvspan(0.40, 2.2, color="#e6fffa", alpha=0.75, label=r"Obs. lifetime ($\tau_{\rm damp}\geq 0.40$ s)")
    ax.axvline(0.40, color="#2b6cb0", ls="--", lw=1.1, alpha=0.8)

    series = [
        ("625_dip_2p0e15_f1",     "o", "#c53030", r"625$\pm$35 Hz ($f_{\rm core}=1$, 13 modes)"),
        ("1840_dip_2p0e15_f1",    "s", "#dd6b20", r"1840$\pm$35 Hz ($f_{\rm core}=1$, 12 modes)"),
        ("625_exp_2p0e15_f0p02",  "^", "#2b6cb0", r"625$\pm$35 Hz (expelled $f=0.02$, 9 modes)"),
        ("1840_exp_2p0e15_f0p02", "D", "#2f855a", r"1840$\pm$35 Hz (expelled $f=0.02$, 6 modes)"),
    ]
    for wkey, mk, col, lbl in series:
        ms = audit[wkey]["modes"]
        xs = [m["tau_damp_s"] for m in ms]
        ys = [100 * m["results"]["Q10"]["hp_100_200_rms1"] for m in ms]
        es = [100 * m["results"]["Q10"]["hp_100_200_se"] for m in ms]
        ax.errorbar(xs, ys, yerr=es, fmt=mk, color=col, ms=5.2, capsize=2.0, lw=1.0, alpha=0.9, label=lbl)

    # Annotate key representative modes illustrating the core-damping vs high-latitude trade-off
    ax.annotate("656.9 Hz ($n=1$)\n$\\tau=9.7$ ms, 1.8%", xy=(0.0097, 1.81), xytext=(0.020, 2.35),
                fontsize=6.8, color="#9b2c2c", arrowprops=dict(arrowstyle="->", color="#9b2c2c", lw=0.8))
    ax.annotate("1816–1850 Hz ($n=3$)\n$\\tau=7.0$ ms, 1.9–5.5%", xy=(0.0070, 4.3), xytext=(0.018, 4.45),
                fontsize=6.8, color="#c05621", arrowprops=dict(arrowstyle="->", color="#c05621", lw=0.8))
    ax.annotate("Longest-lived $f_{\\rm core}=1$\n($n=1,4$ eq.-trapped):\nRMS $\\leq 0.01\\%$", xy=(0.0435, 0.05), xytext=(0.020, 0.85),
                fontsize=6.6, color="#2d3748", arrowprops=dict(arrowstyle="->", color="#4a5568", lw=0.8))
    ax.annotate("620.0 Hz exp.\n($\\tau=0.44$ s, 5.2%)", xy=(0.438, 5.19), xytext=(0.72, 4.85),
                fontsize=6.7, color="#2b6cb0", arrowprops=dict(arrowstyle="->", color="#2b6cb0", lw=0.8))

    ax.set_xscale("log")
    ax.set_xlim(0.0055, 2.3)
    ax.set_ylim(-0.25, 7.8)
    ax.set_xlabel(r"Interior Core-Damping Time $\tau_{\rm damp}$ [s]", fontsize=9.8)
    ax.set_ylabel(r"100–200 keV RMS at $\phi_{\rm rot}=0.542$ ($Q_{\rm ext}=10$) [%]", fontsize=9.3)
    ax.set_title(r"(a) All Modes in $\pm 35$ Hz Windows ($B=2\times 10^{15}$ G, $10^{44}$ erg)", fontsize=9.3)
    ax.legend(loc="upper center", ncol=2, fontsize=5.8, framealpha=0.92, columnspacing=0.6)
    ax.grid(True, which="both", alpha=0.22)

    # Panel B: Post-Flare Background Twist (Delta phi_bg) Trade-Off at Viable xi/R_* = 2e-3
    ax = axes[1]
    tb = pb["postflare_twist_beta_sensitivity"]
    tws = [r["twist_bg_rad"] for r in tb["twist_Q10"]]
    ax.axvspan(0.10, 0.25, color="#e6fffa", alpha=0.85, label=r"Post-flare untwisted ($\Delta\phi_{\rm bg}=0.10$–$0.25$)")
    ax.errorbar(tws, [100 * r["hp_100_200_rms1"] for r in tb["twist_Q10"]],
                yerr=[100 * r["hp_100_200_se"] for r in tb["twist_Q10"]],
                fmt="o-", color="#c53030", lw=1.8, ms=4.5, capsize=2.5, label=r"625 $\ell=3$, 100–200 ($Q=10$, $1f$)")
    ax.errorbar(tws, [100 * r["hp_100_200_rms1"] for r in tb["twist_Q3"]],
                yerr=[100 * r["hp_100_200_se"] for r in tb["twist_Q3"]],
                fmt="s--", color="#dd6b20", lw=1.6, ms=4.2, capsize=2.5, label=r"625 $\ell=3$, 100–200 ($Q=3$, $1f$)")
    # Exact Part A expelled-core eigenmode at E_mode=1e44 erg (Q=10)
    ex10 = [r for r in tb["eigen_expelled_twist"] if r["Q_ext"] == 10.0]
    ax.errorbar([r["twist_bg_rad"] for r in ex10], [100 * r["hp_100_200_rms1"] for r in ex10],
                yerr=[100 * r["hp_100_200_se"] for r in ex10],
                fmt="D-", color="#2b6cb0", lw=1.6, ms=4.8, capsize=2.5, label=r"Part A eigen ($10^{44}$ erg, $Q=10$)")
    ax.plot(tws, [100 * r["hp_100_200_rms2_2f"] for r in tb["twist_Q10"]],
            "^:", color="#744210", lw=1.4, ms=4.0, label=r"$2f$ harmonic (1250 Hz, $Q=10$)")
    ax.plot(tws, [100 * r["bv_2_45_rms1"] for r in tb["twist_Q10"]],
            "v-", color="#805ad5", lw=1.4, ms=4.0, label=r"2–45 keV best-vis ($Q=10$, $\leq 1.4\%$)")
    ax.axvline(0.50, color="gray", ls="-.", lw=1.0, alpha=0.7)
    ax.text(0.515, 11.2, "Fiducial\n0.50 rad", fontsize=7.0, color="#4a5568")
    ax.set_xlabel(r"Background Bundle Twist $\Delta\phi_{\rm bg}$ [rad]", fontsize=9.8)
    ax.set_ylabel(r"Fractional RMS at $\phi_{\rm rot}=0.542$ [%]", fontsize=9.5)
    ax.set_xlim(0.02, 0.84)
    ax.set_ylim(0, 26.5)
    ax.set_title(r"(b) Post-Flare Twist Trade-Off ($\xi/R_*=2\times 10^{-3}, kT=11$)", fontsize=9.5)
    ax.legend(loc="upper right", fontsize=6.4, framealpha=0.90)
    ax.grid(True, alpha=0.25)

    # Panel C: Off-Axis RXTE PCA Recorded <45 keV RMS vs Sigma_Al across Twist & Q_ext at Viable xi/R_* = 2e-3
    ax = axes[2]
    lt_pca = pb["lowtwist_1840_and_pca"]["lowtwist_pca"]
    eg_pca = pb["lowtwist_1840_and_pca"]["eigen_expelled_pca"]
    ax.axvspan(1.0, 2.5, color="#fefcbf", alpha=0.65, label=r"SW06 PCA peak ($E_{\rm rec,pk}\approx 20$–$25$ keV)")

    def _get_curve(rows, mode, q, tw):
        sub = sorted([r for r in rows if r["mode"] == mode and abs(r["Q_ext"] - q) < 1e-6 and abs(r["twist_bg_rad"] - tw) < 1e-6],
                     key=lambda x: x["sigma_Al_g_cm2"])
        return ([r["sigma_Al_g_cm2"] for r in sub],
                [100 * r["best_vis_rms1"] for r in sub],
                [100 * r["best_vis_se"] for r in sub])

    pca_curves = [
        (lt_pca, "625_ell3",             10.0, 0.15, "o-",  "#c53030", r"625 ($\Delta\phi=0.15, Q=10$)"),
        (lt_pca, "625_ell3",             10.0, 0.25, "s-",  "#e53e3e", r"625 ($\Delta\phi=0.25, Q=10$)"),
        (lt_pca, "625_ell3",              3.0, 0.15, "o--", "#dd6b20", r"625 ($\Delta\phi=0.15, Q=3$)"),
        (lt_pca, "625_ell3",             10.0, 0.50, "^-",  "#2b6cb0", r"625 ($\Delta\phi=0.50, Q=10$)"),
        (eg_pca, "625_exp2e15_odd_1e44", 10.0, 0.15, "D:",  "#805ad5", r"620 eigen $10^{44}$ ($\Delta\phi=0.15, Q=10$)"),
        (lt_pca, "1840_ell2",            10.0, 0.15, "v-",  "#2f855a", r"1840 ($\Delta\phi=0.15, Q=10$)"),
        (lt_pca, "1840_ell2",             3.0, 0.15, "v--", "#319795", r"1840 ($\Delta\phi=0.15, Q=3$)"),
        (lt_pca, "1840_ell2",            10.0, 0.50, "d:",  "#276749", r"1840 ($\Delta\phi=0.50, Q=10$)"),
    ]
    for src, md, qv, twv, fmt, col, lbl in pca_curves:
        xs, ys, es = _get_curve(src, md, qv, twv)
        ax.errorbar(xs, ys, yerr=es, fmt=fmt, color=col, lw=1.5, ms=4.3, capsize=2.2, label=lbl)

    ax.axhline(8.5, color="#1a202c", ls=":", lw=1.3, label=r"RXTE 625 Hz 9-cyc avg (8.5%)")
    ax.axhline(18.0, color="#718096", ls="-.", lw=1.1, label=r"RXTE 2-cyc peaks (18.0–18.3%)")
    ax.set_xlabel(r"Off-Axis Al-Equivalent Column $\Sigma_{\rm Al}$ [g cm$^{-2}$]", fontsize=9.8)
    ax.set_ylabel(r"Best-Visible Recorded $<45$ keV RMS [%]", fontsize=9.5)
    ax.set_xlim(-0.2, 5.25)
    ax.set_ylim(0, 23.8)
    ax.set_title(r"(c) Off-Axis PCA Twist & $Q_{\rm ext}$ ($\xi/R_*=2\times 10^{-3}, kT=4.5$)", fontsize=9.3)
    ax.legend(loc="upper center", ncol=2, fontsize=5.7, framealpha=0.92, columnspacing=0.7)
    ax.grid(True, alpha=0.25)

    fig.suptitle(r"Full-Window Eigenmode Coupling, Post-Flare Twist Sensitivity & Off-Axis RXTE PCA ($Q_{\rm ext}, \Delta\phi_{\rm bg}$) Dependence", fontsize=11.5, fontweight="bold", y=0.96)
    out_path = os.path.join(OUT_DIR, "fig4_eigenfunction_pca_tests.png")
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    pa = json.load(open(os.path.join(OUT_DIR, "partA_interior.json")))
    pb = json.load(open(os.path.join(OUT_DIR, "partB_exterior.json")))
    make_fig1(pa)
    make_fig2(pb)
    make_fig3(pa, pb)
    if "eigenfunction_coupled_rcs" in pb and "offaxis_pca_response" in pb:
        make_fig4(pb)
