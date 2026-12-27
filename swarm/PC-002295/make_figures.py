"""Generate publication-quality figures for PC-002295 from partA_interior.json and partB_exterior.json.

Usage:
  python3 submission/PC-002295/make_figures.py
"""

import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

OUT_DIR = "submission/PC-002295"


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
    # Mark SGR 1806-20 dipole range (1.5-2.0e15 G) & Gabler+18 breakout B_brk(eps_Xc=0.10) = 0.48e15 G
    ax.axvspan(1.5, 2.0, color="red", alpha=0.12, label=r"SGR 1806$-$20 $B_p$")
    ax.axvline(0.483, color="cyan", ls="-.", lw=1.3, label=r"Gabler+18 $B_{\rm brk}$ ($\varepsilon_* X_c=0.1$)")
    ax.set_yscale("log")
    ax.set_xlabel(r"Surface Polar Field $B_{\rm pole}$ [$10^{15}$ G]", fontsize=10)
    ax.set_ylabel(r"Core-Threading Fraction $f_{\rm core}$", fontsize=10)
    ax.set_title(r"(a) 625 Hz Damping Phase Diagram ($\varepsilon_* X_c = 0.10$)", fontsize=10.5)
    ax.legend(loc="lower left", fontsize=7.5, framealpha=0.85)
    ax.set_ylim(0.025, 1.15)

    # Panel B: 4 Magnetic Topologies comparison (n=1 vs n=3 lifetimes at B=1.5e15 G)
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
    t3 = [topos[i]["tau3_s"] for i in order]
    x = np.arange(len(order))
    w = 0.36
    ax.bar(x - w / 2, t1, width=w, color="#2b6cb0", label=r"$n=1$ ($\approx 625$ Hz)")
    ax.bar(x + w / 2, t3, width=w, color="#dd6b20", label=r"$n=3$ ($\approx 1830$ Hz)")
    ax.axhline(0.40, color="#c53030", ls="-", lw=1.5, label=r"RHESSI $Q=790$ ($\tau\approx 0.40$ s)")
    ax.axhspan(0.40, 0.60, color="#c53030", alpha=0.12)
    ax.axhline(0.03, color="gray", ls="--", lw=1.1, label=r"van Hoven & Levin ($\sim 0.03$ s)")
    ax.set_yscale("log")
    ax.set_ylim(0.008, 2.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.3, rotation=22, ha="right")
    ax.set_ylabel(r"Continuum Damping Time $\tau_{\rm damp}$ [s]", fontsize=10)
    ax.set_title(r"(b) Topologies at $B_p = 1.5\times 10^{15}$ G ($n=1$ vs $n=3$)", fontsize=10.5)
    ax.legend(loc="upper left", fontsize=7.4, framealpha=0.88)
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
    # Add equatorial localization curve for eps_Xc=0.10 out to 5e15 G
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
    out_path = f"{OUT_DIR}/fig1_interior_modes_damping.png"
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig2(pb):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=180)
    plt.subplots_adjust(wspace=0.31, left=0.055, right=0.98, top=0.88, bottom=0.14)

    # Panel A: Relativistic Force-Free Alfvén Loop Resonance Spectra vs Cyclotron Scattering Zones
    ax = axes[0]
    sp = pb["bvp_resonance_spectra"]
    ax.plot(sp["625_ell3"]["R_max_Rs"], sp["625_ell3"]["dBphi_max_over_B0"], "-", color="#c53030", lw=2.0, label=r"625 Hz, $\ell=3$ (odd; $\lambda/2$ at $9.2\,R_*$)")
    ax.plot(sp["625_ell2"]["R_max_Rs"], sp["625_ell2"]["dBphi_max_over_B0"], "--", color="#2b6cb0", lw=1.6, label=r"625 Hz, $\ell=2$ (even; $\lambda$ at $15.5\,R_*$)")
    ax.plot(sp["1840_ell2"]["R_max_Rs"], sp["1840_ell2"]["dBphi_max_over_B0"], "-", color="#2f855a", lw=1.7, label=r"1840 Hz, $\ell=2$ ($\lambda$ at $5.8\,R_*$)")
    ax.plot(sp["static_ell2"]["R_max_Rs"], sp["static_ell2"]["dBphi_max_over_B0"], ":", color="black", lw=1.5, label=r"Static $\omega\to 0$, $\ell=2$ (Gabler+14)")
    # Shade hard X-ray cyclotron zones for B_p = 2e15 G
    ax.axvspan(4.3, 5.4, color="#dd6b20", alpha=0.18, label=r"$r_{\rm res}$(100–200 keV)")
    ax.axvspan(5.4, 8.6, color="#3182ce", alpha=0.12, label=r"$r_{\rm res}$(25–100 keV)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2.0, 26.0)
    ax.set_ylim(1e-3, 0.45)
    ax.set_xlabel(r"Dipole Loop Apex Radius $R_{\max}$ [$R_*$]", fontsize=10)
    ax.set_ylabel(r"Peak Twist Amplitude $\max|\delta B_\phi / B_0|$", fontsize=10)
    ax.set_title(r"(a) Relativistic Alfvén Loop Resonances ($\xi/R_*=5\times 10^{-3}$)", fontsize=10)
    ax.legend(loc="lower right", fontsize=7.0, framealpha=0.88)
    ax.grid(True, alpha=0.25)

    # Panel B: Energy-Band & Rotational-Phase RMS vs SGR 1806-20 RHESSI & RXTE Benchmarks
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
    w = 0.26
    r25 = [100 * sci[k]["bands"]["25-100 keV"]["best_visible_phase"]["rms1"] for _, k in cases]
    e25 = [100 * sci[k]["bands"]["25-100 keV"]["best_visible_phase"]["se_rms1"] for _, k in cases]
    r100 = [100 * sci[k]["bands"]["100-200 keV"]["best_visible_phase"]["rms1"] for _, k in cases]
    e100 = [100 * sci[k]["bands"]["100-200 keV"]["best_visible_phase"]["se_rms1"] for _, k in cases]
    r100_avg = [100 * sci[k]["bands"]["100-200 keV"]["angle_avg"]["rms1"] for _, k in cases]
    e100_avg = [100 * sci[k]["bands"]["100-200 keV"]["angle_avg"]["se_rms1"] for _, k in cases]

    ax.bar(x - w, r25, yerr=e25, width=w, capsize=2.5, color="#3182ce", label="25–100 keV (peak-vis)")
    ax.bar(x, r100, yerr=e100, width=w, capsize=2.5, color="#c53030", label="100–200 keV (peak-vis)")
    ax.bar(x + w, r100_avg, yerr=e100_avg, width=w, capsize=2.5, color="#718096", label="100–200 keV (angle-avg)")
    ax.axhspan(17.0, 23.0, color="#c53030", alpha=0.10, label=r"RHESSI 626 Hz ($20\pm 3\%$)")
    ax.axhline(8.5, color="#3182ce", ls="--", lw=1.2, label="RXTE 625 Hz avg (8.5%)")
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cases], fontsize=7.4, rotation=18, ha="right")
    ax.set_ylabel("Fractional RMS Amplitude [%]", fontsize=10)
    ax.set_ylim(0, 25.0)
    ax.set_title(r"(b) 3D Time-Retarded RCS RMS ($\xi/R_*=6\times 10^{-3}, \mathcal{M}_\pm=2$)", fontsize=9.8)
    ax.legend(loc="upper left", fontsize=6.9, framealpha=0.88)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Crustal Displacement Scaling (xi/R_*) & Nonlinear Saturation
    ax = axes[2]
    amp = pb["amplitude_scaling"]
    xis = [r["xi_over_R"] * 1e3 for r in amp]
    ax.errorbar(xis, [100 * r["res625_ell3_hot11"]["rms_100_200_peak"] for r in amp],
                yerr=[100 * r["res625_ell3_hot11"]["se_100_200_peak"] for r in amp],
                fmt="o-", color="#c53030", lw=1.9, capsize=3, label=r"625 Hz $\ell=3$, 100–200 ($kT=11$)")
    ax.errorbar(xis, [100 * r["res625_ell3_cool4p5"]["rms_25_100_peak"] for r in amp],
                yerr=[100 * r["res625_ell3_cool4p5"]["se_25_100_peak"] for r in amp],
                fmt="s-", color="#3182ce", lw=1.8, capsize=3, label=r"625 Hz $\ell=3$, 25–100 ($kT=4.5$)")
    ax.errorbar(xis, [100 * r["res1840_ell2_mid7p5"]["rms_100_200_peak"] for r in amp],
                yerr=[100 * r["res1840_ell2_mid7p5"]["se_100_200_peak"] for r in amp],
                fmt="^-", color="#2f855a", lw=1.7, capsize=3, label=r"1840 Hz $\ell=2$, 100–200 ($kT=7.5$)")
    ax.errorbar(xis, [100 * r["static_ell2_hot11"]["rms_100_200_peak"] for r in amp],
                yerr=[100 * r["static_ell2_hot11"]["se_100_200_peak"] for r in amp],
                fmt="d:", color="black", lw=1.5, capsize=3, label=r"Static $\ell=2$, 100–200 ($kT=11$)")
    ax.axhspan(10.0, 20.0, color="gold", alpha=0.16, label="Observed 10–20% rms")
    ax.set_xlabel(r"Crustal Surface Displacement $\xi_\phi / R_*$ [$\times 10^{-3}$; $10^{-3} = 11.7$ m]", fontsize=9.5)
    ax.set_ylabel("Peak Visible-Phase RMS [%]", fontsize=10)
    ax.set_ylim(0, 23.0)
    ax.set_xlim(0.5, 15.8)
    ax.set_title(r"(c) Amplitude Scaling & Optical-Depth Saturation", fontsize=10)
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.88)
    ax.grid(True, alpha=0.25)

    fig.suptitle("Part B: Finite-Frequency Alfvén Loop Resonances & 3D Time-Retarded RCS X-Ray Modulation", fontsize=12, fontweight="bold", y=0.97)
    out_path = f"{OUT_DIR}/fig2_exterior_rcs_modulation.png"
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    pa = json.load(open(f"{OUT_DIR}/partA_interior.json"))
    pb = json.load(open(f"{OUT_DIR}/partB_exterior.json"))
    make_fig1(pa)
    make_fig2(pb)
