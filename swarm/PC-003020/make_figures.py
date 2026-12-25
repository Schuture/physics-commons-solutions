#!/usr/bin/env python3
"""
make_figures.py

Generate summary figures for PC-003020 from verified JSON outputs in data/.
Outputs:
  submission/PC-003020/figures/fig1_gamma_e_vs_experiments.png
  submission/PC-003020/figures/fig2_pil_and_pressure_profiles.png
  submission/PC-003020/figures/fig3_ultrashort_and_convergence.png
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(__file__)
DATA = os.path.join(BASE, "data")
FIGS = os.path.join(BASE, "figures")
os.makedirs(FIGS, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
})


def make_fig1(eos):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Panel (a): Relative error of candidate gamma_e formulas vs primary empirical data
    labels = []
    vals = {"MA / EL / Chu-d ($n^2-1$)": [], "Helmholtz-LL ($(n^2-1)(n^2+2)/3$)": [],
            "Gladstone-Dale ($2n(n-1)$)": [], "Cavity (2506.01993)": []}
    errs = []
    for r in eos["waxler_weir_1963"]:
        if abs(r["T_C"] - 24.80) < 0.1 or (r["liquid"] == "Water" and abs(r["T_C"] - 54.34) < 0.1):
            pass
    selected_ww = [
        ("Water\n24.8°C\n587.6 nm", [r for r in eos["waxler_weir_1963"] if r["liquid"] == "Water" and r["T_C"] == 24.80][0]),
        ("CCl$_4$\n24.8°C\n587.6 nm", [r for r in eos["waxler_weir_1963"] if r["liquid"] == "CCl4" and r["T_C"] == 24.80][0]),
        ("Benzene\n24.8°C\n587.6 nm", [r for r in eos["waxler_weir_1963"] if r["liquid"] == "Benzene" and r["T_C"] == 24.80][0]),
    ]
    w_532 = [r for r in eos["iapws_r9_97_water"] if r["label"] == "water_25C_532nm"][0]
    w_4c = [r for r in eos["iapws_r9_97_water"] if r["label"] == "water_4C_532nm"][0]

    items = [
        ("Water 4°C\n532 nm\n(IAPWS)", w_4c["rel_err_vs_gamma_e_S_pct"], 0.3),
        ("Water 25°C\n532 nm\n(IAPWS)", w_532["rel_err_vs_gamma_e_S_pct"], 0.3),
    ]
    for lab, r in selected_ww:
        items.append((lab, r["rel_err_vs_emp_pct"], 100.0 * r["sigma_ge_MC"] / r["gamma_e_T_quad"]))

    key_map = [
        ("MA_EL_ChuD", "MA / EL / Chu-d ($n^2-1$)", "#d62728"),
        ("Helmholtz_LL", "Helmholtz-LL ($(n^2-1)(n^2+2)/3$)", "#1f77b4"),
        ("Gladstone_Dale", "Gladstone-Dale ($2n(n-1)$)", "#2ca02c"),
        ("Boettcher_cavity_2506_01993", "Cavity (Böttcher / 2506.01993)", "#9467bd"),
    ]
    x = np.arange(len(items))
    width = 0.19
    ax = axes[0]
    for j, (k, name, col) in enumerate(key_map):
        y = [it[1][k] for it in items]
        ax.bar(x + (j - 1.5) * width, y, width, label=name, color=col, alpha=0.88)
    ax.axhline(0, color="k", lw=1.0)
    ax.axhspan(-5, 5, color="gray", alpha=0.12, label="±5% band")
    ax.set_xticks(x)
    ax.set_xticklabels([it[0] for it in items])
    ax.set_ylabel(r"Relative error vs. empirical $\gamma_e^{\mathrm{emp}}$ (%)")
    ax.set_title("(a) Electrostriction Coupling vs. Primary Data")
    ax.set_ylim(-28, 19)
    ax.legend(loc="lower left", frameon=True, fontsize=7.5)
    ax.grid(axis="y", alpha=0.25)

    # Panel (b): Model curves gamma_e(n) vs n with primary experimental points + CS2 parametric line
    ax = axes[1]
    ng = np.linspace(1.25, 1.66, 200)
    er = ng**2
    ax.plot(ng, er - 1, color="#d62728", lw=2.0, label="MA / EL / Chu-d ($n^2-1$)")
    ax.plot(ng, (er - 1) * (er + 2) / 3, color="#1f77b4", lw=2.0, label="Helmholtz-LL")
    ax.plot(ng, 2 * ng * (ng - 1), color="#2ca02c", lw=1.5, ls="--", label="Gladstone-Dale")
    ax.plot(ng, er * (er - 1) * (2 * er + 1) / (2 * er**2 + 1), color="#9467bd", lw=1.5, ls="-.",
            label="Cavity (2506.01993)")

    for liq, mk, col in [("Water", "o", "black"), ("CCl4", "s", "#ff7f0e"), ("Benzene", "^", "#17becf")]:
        sub = [r for r in eos["waxler_weir_1963"] if r["liquid"] == liq]
        ax.errorbar([r["n0"] for r in sub], [r["gamma_e_T_quad"] for r in sub],
                    yerr=[r["sigma_ge_MC"] for r in sub], fmt=mk, color=col, markersize=6,
                    capsize=3, label=f"{liq} (Waxler & Weir 1963)")
    ax.scatter([w_532["n"], w_4c["n"]], [w_532["gamma_e_S"], w_4c["gamma_e_S"]],
               marker="D", color="#333333", s=38, zorder=5, label="Water (IAPWS R9-97, 532 nm)")
    ax.axvline(1.5885, color="gray", ls=":", lw=1.2)
    ax.text(1.586, 0.72, "CS$_2$ (1550 nm)\nLL/MA = 1.51×", rotation=90, fontsize=8, va="bottom", ha="right", color="#444444")
    ax.set_xlabel("Refractive index $n$")
    ax.set_ylabel(r"Electrostriction constant $\gamma_e = \rho\,\partial\varepsilon_r/\partial\rho$")
    ax.set_title("(b) Separation of Force Laws with Refractive Index")
    ax.legend(loc="upper left", frameon=True, fontsize=7.3)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig1_gamma_e_vs_experiments.png"))
    plt.close(fig)


def make_fig2(prof, pil):
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0))
    t = np.array(prof["t_ns"])

    # (a) Water 25 C on-axis pressure
    ax = axes[0, 0]
    ax.plot(t, np.array(prof["water_25C_H_emp_p_tot_Pa"]) * 1e-3, "k-", lw=2.0, label="Helmholtz-emp + Ab")
    ax.plot(t, np.array(prof["water_25C_H_LL_p_tot_Pa"]) * 1e-3, "#1f77b4", ls="--", lw=1.7, label="Helmholtz-LL + Ab")
    ax.plot(t, np.array(prof["water_25C_MA_EL_ChuD_p_tot_Pa"]) * 1e-3, "#d62728", ls="-.", lw=1.7, label="MA / EL / Chu-d")
    ax.plot(t, np.array(prof["water_25C_p_th_Pa"]) * 1e-3, "#ff7f0e", ls=":", lw=1.6, label="Thermal wave only")
    ax.set_title("(a) Water 25°C On-Axis Pressure ($E_p=2$ mJ, $w_e=100\\,\\mu$m)")
    ax.set_xlabel("Time $t$ (ns)")
    ax.set_ylabel("Pressure $p(0,t)$ (kPa)")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(alpha=0.25)

    # (b) Benzene 24.8 C pure electrostrictive on-axis pressure
    ax = axes[0, 1]
    ax.plot(t, np.array(prof["benzene_24.8C_H_emp_p_es_Pa"]) * 1e-3, "k-", lw=2.0, label="Helmholtz-emp (+0%)")
    ax.plot(t, np.array(prof["benzene_24.8C_H_LL_p_es_Pa"]) * 1e-3, "#1f77b4", ls="--", lw=1.7, label="Helmholtz-LL (+9.3%)")
    ax.plot(t, np.array(prof["benzene_24.8C_MA_EL_ChuD_p_es_Pa"]) * 1e-3, "#d62728", ls="-.", lw=1.7, label="MA / EL / Chu-d (−22.8%)")
    ax.set_title("(b) Benzene 24.8°C Pure Electrostrictive Wave")
    ax.set_xlabel("Time $t$ (ns)")
    ax.set_ylabel("Pressure $p_{\\mathrm{es}}(0,t)$ (kPa)")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(alpha=0.25)

    # (c) Water 4 C PIL signal
    tp = np.array(pil["t_ns"])
    ax = axes[1, 0]
    ax.plot(tp, 100 * np.array(pil["water_4C_H_emp"]), "k-", lw=2.0, label="H-emp (self-consistent)")
    ax.plot(tp, 100 * np.array(pil["water_4C_H_LL"]), "#1f77b4", ls="--", lw=1.7, label="H-LL (+12.8%)")
    ax.plot(tp, 100 * np.array(pil["water_4C_MA_EL_ChuD"]), "#d62728", ls="-.", lw=1.7, label="MA / EL (−10.6%)")
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_title("(c) Water 4.0°C Far-Field PIL Signal (TEW suppressed)")
    ax.set_xlabel("Time $t$ (ns)")
    ax.set_ylabel(r"$S(t)/S(0) - 1$ (%)")
    ax.legend(loc="lower right", fontsize=8)
    ax.grid(alpha=0.25)

    # (d) Water 25 C PIL signal
    ax = axes[1, 1]
    ax.plot(tp, 100 * np.array(pil["water_25C_H_emp"]), "k-", lw=2.0, label="H-emp (self-consistent)")
    ax.plot(tp, 100 * np.array(pil["water_25C_H_LL"]), "#1f77b4", ls="--", lw=1.7, label="H-LL (+13.1%)")
    ax.plot(tp, 100 * np.array(pil["water_25C_MA_EL_ChuD"]), "#d62728", ls="-.", lw=1.7, label="MA / EL (−10.3%)")
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_title("(d) Water 25.0°C Far-Field PIL Signal")
    ax.set_xlabel("Time $t$ (ns)")
    ax.set_ylabel(r"$S(t)/S(0) - 1$ (%)")
    ax.legend(loc="lower right", fontsize=8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig2_pil_and_pressure_profiles.png"))
    plt.close(fig)


def make_fig3(sim):
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.1))

    # (a) FDTD convergence in Benchmark A and Benchmark C
    ax = axes[0]
    cA = [r for r in sim["benchmark_A"]["fdtd_convergence_table"] if r["grid"] != "domain_chk"]
    drA = [r["dr_um"] for r in cA]
    eA = [r["rel_Linf_vs_Hankel"] for r in cA]
    ax.loglog(drA, eA, "o-", color="#1f77b4", lw=1.8, label=r"Cyl. FDTD vs. Hankel ($L_\infty$)")
    cC = sim["benchmark_C"]["fdtd_1d_water_100fs_convergence"]
    dzC = [r["dz_um"] for r in cC]
    eC = [r["rel_Linf"] for r in cC]
    ax.loglog(dzC, eC, "s-", color="#d62728", lw=1.8, label=r"1D MDW FDTD vs. exact ($L_\infty$)")
    # O(h^2) reference slope
    ref_x = np.array([0.06, 12.0])
    ax.loglog(ref_x, 1e-4 * (ref_x / 1.0) ** 2, "k:", lw=1.2, label=r"$\propto h^2$")
    ax.set_xlabel(r"Grid spacing $\Delta r$ or $\Delta z$ ($\mu$m)")
    ax.set_ylabel("Relative $L_\\infty$ error")
    ax.set_title("(a) Second-Order FDTD Convergence")
    ax.legend(fontsize=7.6)
    ax.grid(True, which="both", alpha=0.25)

    # (b) Ultrashort 100 fs pulse co-propagating MDW peak density (sign flip without Abraham!)
    ax = axes[1]
    w100 = sim["benchmark_C"]["water_100fs"]
    names = ["Minkowski\nbare", "Minkowski\n+ H-emp", "H-emp +\nnondisp. Ab", "H-emp +\ndisp. Ab", "H-LL +\ndisp. Ab", "MA/EL +\ndisp. Ab"]
    keys = ["Minkowski_bare", "Minkowski_plus_H_emp", "H_emp_nondisp_Ab", "H_emp_disp_Ab", "H_LL_disp_Ab", "MA_EL_disp_Ab"]
    vals = [w100[k]["drho_co_peak_kgm3"] * 1e9 for k in keys]
    cols = ["gray", "#d62728", "#2ca02c", "k", "#1f77b4", "#ff7f0e"]
    xx = np.arange(len(names))
    ax.bar(xx, vals, color=cols, alpha=0.88)
    ax.axhline(0, color="k", lw=1.0)
    ax.set_xticks(xx)
    ax.set_xticklabels(names, fontsize=7.0, rotation=20, ha="right")
    ax.set_ylabel(r"Peak $\delta\rho_{\mathrm{co}}$ ($10^{-9}$ kg/m$^3$)")
    ax.set_title("(b) Water 100 fs Pulse: Co-Moving MDW")
    ax.grid(axis="y", alpha=0.25)

    # (c) Oblique incidence p-polarized air-water bulge (PMC12662082 check)
    ax = axes[2]
    dD = sim["benchmark_D_oblique"]
    th = [r["theta_deg"] for r in dD]
    ax.plot(th, [r["h_MA_p_ell_nm"] for r in dD], "o-", color="#1f77b4", lw=1.8, label="Arithmetic $\\langle E_z^2\\rangle$ ($f_{\\rm MA}^{(p)}$ prescr.)")
    ax.plot(th, [r["h_lit_p_ell_nm"] for r in dD], "s--", color="#d62728", lw=1.8, label="Geometric $E_{z,i}E_{z,t}$ (continuum/lit.)")
    ax.set_xlabel(r"Incidence angle $\theta_i$ (deg)")
    ax.set_ylabel("Peak surface bulge $h(0,0)$ (nm)")
    ax.set_title("(c) Oblique $p$-Pol. Air–Water Bulge (5 W)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig3_ultrashort_and_convergence.png"))
    plt.close(fig)


def main():
    eos = json.load(open(os.path.join(DATA, "identities_and_eos.json")))
    sim = json.load(open(os.path.join(DATA, "simulations_summary.json")))
    prof = json.load(open(os.path.join(DATA, "axis_profiles.json")))
    pil = json.load(open(os.path.join(DATA, "pil_signals.json")))
    make_fig1(eos)
    make_fig2(prof, pil)
    make_fig3(sim)
    print(f"Saved 3 figures to {FIGS}/")


if __name__ == "__main__":
    main()
