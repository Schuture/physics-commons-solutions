#!/usr/bin/env python3
"""Generates 9 publication-quality figures for PC-009009 in figures/."""
import argparse
import csv
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology_hmf import z_of_time_s, Gyr

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
    "legend.fontsize": 8.5, "figure.dpi": 150, "savefig.bbox": "tight",
    "lines.linewidth": 1.8,
})

XI_COLORS = {0.0: "#111111", 1e-5: "#ff7f0e", 1e-2: "#d62728", 1.0: "#1f77b4", 1e2: "#2ca02c"}
XI_LABELS = {
    0.0: r"$\xi_c = 0$ (Poisson)",
    1e-5: r"$\xi_c = 10^{-5}$ (weak)",
    1e-2: r"$\xi_c = 10^{-2}$",
    1.0: r"$\xi_c = 1$",
    1e2: r"$\xi_c = 10^{2}$",
}


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def fig1_e2_benchmark(data_dir, fig_dir):
    rows = read_csv(os.path.join(data_dir, "e2_benchmark_fig5.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    ax1.axhspan(17.9, 44.0, color="#ff9900", alpha=0.22, label=r"LVK GWTC-3 ($17.9$--$44\;\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$)")
    for xi_c in [0.0, 1e-5, 1e-2, 1.0, 1e2]:
        sub = [r for r in rows if abs(float(r["xi_c"]) - xi_c) <= 1e-12 * max(1.0, xi_c)]
        if not sub:
            continue
        f = np.array([float(r["f_pbh"]) for r in sub])
        R = np.array([float(r["R_E2_2604"]) for r in sub])
        R_n = np.array([float(r["R_E2_noSL"]) for r in sub])
        c = XI_COLORS[xi_c]
        ax1.loglog(f, np.maximum(R, 1e-10), color=c, label=XI_LABELS[xi_c])
        ax1.loglog(f, np.maximum(R_n, 1e-10), color=c, ls=":", lw=1.0, alpha=0.55)
        SL = np.array([float(r["S_L_2604"]) for r in sub])
        ax2.semilogx(f, SL, color=c, label=XI_LABELS[xi_c])
    sub0 = [r for r in rows if float(r["xi_c"]) == 0.0]
    f0 = np.array([float(r["f_pbh"]) for r in sub0])
    R24 = np.array([float(r["R_E2_2404_eq101"]) for r in sub0])
    Rh = np.array([float(r["R_E2_hutsiSL"]) for r in sub0])
    ax1.loglog(f0, R24, color="gray", ls="--", lw=1.5, label=r"Raidal+24 Eq. (101) ($\xi_c=0$)")
    ax1.loglog(f0, Rh, color="black", ls="-.", lw=1.2, alpha=0.8, label="2604 Eq. (86) + Hütsi $S_L$")
    ax1.set_xlim(1e-8, 1.0); ax1.set_ylim(1e-4, 1e6)
    ax1.set_xlabel(r"$f_{\rm PBH}$"); ax1.set_ylabel(r"$R_{\rm E2}(z=0)\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
    ax1.set_title(r"Benchmark vs. Kasai+26 Fig. 5 ($m=30\,M_\odot,\;\alpha=1.5$)")
    ax1.grid(True, which="both", alpha=0.25); ax1.legend(loc="upper left", fontsize=6.7)

    sl_h = np.array([min(1.0, 0.01 * (fv ** -0.65) * np.exp(0.03 * np.log(fv) ** 2)) for fv in f0])
    ax2.semilogx(f0, sl_h, color="gray", ls="--", label="Hütsi+21 / 2404 Eq. (60) ($\\xi_c=0$)")
    ax2.set_xlim(1e-5, 1.0); ax2.set_ylim(0, 1.05)
    ax2.set_xlabel(r"$f_{\rm PBH}$"); ax2.set_ylabel(r"$S_L(z=0)$")
    ax2.set_title(r"Cluster/Halo Disruption Factor $S_L(z=0)$")
    ax2.grid(True, which="both", alpha=0.25); ax2.legend(loc="lower left", fontsize=7.3)
    fig.savefig(os.path.join(fig_dir, "fig1_e2_benchmark_fig5.png"))
    plt.close(fig)


def fig2_unified_redshift(data_dir, fig_dir):
    rows = read_csv(os.path.join(data_dir, "unified_merger_rates.csv"))
    fig, axes = plt.subplots(2, 3, figsize=(14.4, 8.2), sharex=True, sharey=True)
    panels = [
        (0.0, 1e-3, True),
        (0.0, 1e-2, True),
        (0.0, 1e-1, True),
        (1e-5, 1e-2, True),
        (1e-5, 1e-1, True),
        (1e-2, 1e-3, False),
    ]
    for idx_p, (ax, (xi_c, f, is_ctrl)) in enumerate(zip(axes.ravel(), panels)):
        sub = [r for r in rows if abs(float(r["xi_c"]) - xi_c) <= 1e-12 * max(1.0, xi_c) and abs(float(r["f_pbh"]) - f) < 1e-9]
        z = np.array([float(r["z"]) for r in sub])
        r_e2 = np.maximum([float(r["R_E2_unif"]) for r in sub], 1e-12)
        r_e3 = np.maximum([float(r["R_E3"]) for r in sub], 1e-12)
        ax.semilogy(1 + z, r_e2, color="#1f77b4", label=r"$R_{\rm E2}$ (two-body + dyn. $S_L$)")
        if is_ctrl:
            r_tot = np.maximum([float(r["R_total_unif"]) for r in sub], 1e-12)
            ax.semilogy(1 + z, r_e3, color="#d62728", label=r"$R_{\rm E3}$ (controlled, $f_{\rm crowd}=0$)")
            ax.semilogy(1 + z, r_tot, color="#111111", lw=2.2, label=r"$R_{\rm total}(z)$ (controlled)")
            if xi_c > 0.0:
                r_e3_kw = np.maximum([float(r["R_E3_kirkwood"]) for r in sub], 1e-12)
                r_tot_kw = np.maximum([float(r["R_total_unif_kirkwood"]) for r in sub], 1e-12)
                ax.fill_between(1 + z, r_e3, r_e3_kw, color="#d62728", alpha=0.16, label=r"Kirkwood 3-pt band ($R_{\rm E3}$)")
                ax.semilogy(1 + z, r_tot_kw, color="#111111", ls="--", lw=1.2, alpha=0.8, label=r"$R_{\rm total}$ (Kirkwood E3)")
        else:
            ax.semilogy(1 + z, r_e3, color="#d62728", ls=":", lw=1.3, alpha=0.65,
                        label=r"Iso.-triplet diag. (UNCONTROLLED: $\Gamma>1,\;\xi\gg 1$)")
            ax.text(0.04, 0.06, "Crowded ($f_{\\rm crowd}=1,\\;\\Gamma=3.7,\\;\\xi=252$)\nKirkwood/fac $=3.1\\times 10^3$; total $R$ not claimed",
                    transform=ax.transAxes, fontsize=7.2, bbox=dict(boxstyle="round", fc="#fff3cd", ec="#d62728", alpha=0.9))
        ax.semilogy(1 + z, np.maximum([float(r["R_L2"]) for r in sub], 1e-12), color="#2ca02c", ls="--", label=r"$R_{\rm L2}$ (2-body GW capture)")
        ax.semilogy(1 + z, np.maximum([float(r["R_L3"]) for r in sub], 1e-12), color="#9467bd", ls="-.", label=r"$R_{\rm L3}$ (3-body causal)")
        ax.set_xscale("log")
        ax.set_xlim(1, 31); ax.set_ylim(1e-8, 1e7)
        if is_ctrl and xi_c == 0.0:
            tag = "Controlled (Poisson)"
        elif is_ctrl:
            tag = "Controlled (weak clust.)"
        else:
            tag = "Crowded (E2 & L only)"
        xi_txt = "0" if xi_c == 0.0 else (r"10^{-5}" if xi_c == 1e-5 else r"10^{-2}")
        ax.set_title(rf"{tag}: $\xi_c={xi_txt},\;f_{{\rm PBH}}={f:g}$", fontsize=10)
        ax.grid(True, which="both", alpha=0.25)
        if idx_p % 3 == 0:
            ax.set_ylabel(r"$R(z)\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
        if idx_p >= 3:
            ax.set_xlabel(r"$1 + z$")
        ax.legend(loc="lower right" if (idx_p in (1, 2, 3, 4)) else "upper left", fontsize=6.4, framealpha=0.9)
    fig.suptitle(r"Redshift-Dependent PBH Merger Rate $R(z)$ ($m=30\,M_\odot,\;\alpha=1.5$): Controlled Unclustered, Weak Clustering & Crowded Breakdown", y=0.995)
    fig.savefig(os.path.join(fig_dir, "fig2_unified_R_of_z.png"))
    plt.close(fig)


def fig3_stasenko_vs_contmc(data_dir, fig_dir):
    rows = read_csv(os.path.join(data_dir, "stasenko_vs_contmc.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    cases = [
        ("sharp_d1_s10", "Stasenko sharp $j_{\\rm cut}=0.5$", "black", "-"),
        ("mc_d1_s10", "Converged cont. MC (Suite-2)", "#d62728", "-"),
        ("mc_d1_s10_noHardJmix", "Ablation: no $j_{\\rm cut}$, $j\\to 1$", "#ff7f0e", "--"),
        ("mc_d1_s10_noTide", "Ablation: no weak tide", "#9467bd", ":"),
        ("mc_d1_s10_noRecoil", "Ablation: no recoil ejection", "#2ca02c", "-."),
    ]
    for tag, lbl, col, ls in cases:
        sub = [r for r in rows if r["case"] == tag]
        t = np.array([float(r["t_mid_yr"]) for r in sub])
        key = "R_sharp" if tag.startswith("sharp") else "R_mc"
        R = np.array([float(r[key]) for r in sub])
        ax1.loglog(t, np.maximum(R, 1e-6), color=col, ls=ls, label=lbl)
    tref1 = np.geomspace(1e7, 2e8, 20)
    ax1.loglog(tref1, 2e4 * (tref1 / 1e7) ** (-45 / 14), "k--", lw=1.0, alpha=0.6, label=r"$t^{-45/14}$ (Stasenko Eq. 26)")
    tref2 = np.geomspace(1e9, 1e10, 20)
    ax1.loglog(tref2, 1.5e-1 * (tref2 / 1e9) ** (-5 / 8), "k:", lw=1.1, alpha=0.7, label=r"$t^{-5/8}$ ($j_{\rm cut}$ artifact)")
    ax1.set_xlim(1e4, 1.4e10); ax1.set_ylim(1e-3, 1e9)
    ax1.set_xlabel(r"Cosmic time $t\;[\mathrm{yr}]$"); ax1.set_ylabel(r"$\mathcal{R}(t)\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
    ax1.set_title(r"Sharp $j_{\rm cut}$ vs. Converged Cont. MC ($\delta=1,\;\sigma=10\;\mathrm{km\,s}^{-1},\;m=10\,M_\odot$)")
    ax1.grid(True, which="both", alpha=0.25); ax1.legend(loc="lower left", fontsize=7.0)

    for tag, lbl, col, ls in [
        ("sharp_d1_s10", "Sharp $j_{\\rm cut}$ (pure, $\\rho_{\\rm scale}=1$)", "black", "--"),
        ("mc_d1_s10", r"Cont. MC ($\rho_{\rm scale}=1$)", "#d62728", "-"),
        ("mc_d1_s10_cdm_0p1", r"CDM-diluted ($\rho_{\rm scale}=10^{-1}$)", "#1f77b4", "-"),
        ("mc_d1_s10_cdm_0p01", r"CDM-diluted ($\rho_{\rm scale}=10^{-2}$)", "#2ca02c", "-"),
        ("mc_d1_s10_cdm_0p001", r"CDM-diluted ($\rho_{\rm scale}=10^{-3}$)", "#9467bd", "-"),
    ]:
        sub = [r for r in rows if r["case"] == tag]
        t = np.array([float(r["t_mid_yr"]) for r in sub])
        key = "R_sharp" if tag.startswith("sharp") else "R_mc"
        R = np.array([float(r[key]) for r in sub])
        ax2.loglog(t, np.maximum(R, 1e-6), color=col, ls=ls, label=lbl)
    tref3 = np.geomspace(1e5, 1e10, 20)
    ax2.loglog(tref3, 2e5 * (tref3 / 1e5) ** (-34 / 37), "gray", ls=":", lw=1.2, label=r"$t^{-34/37}$ (unperturbed)")
    ax2.set_xlim(1e4, 1.4e10); ax2.set_ylim(1e-3, 1e9)
    ax2.set_xlabel(r"Cosmic time $t\;[\mathrm{yr}]$"); ax2.set_ylabel(r"$\mathcal{R}(t)\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
    ax2.set_title(r"Effect of CDM Dilution ($\rho_{\rm PBH} = \rho_{\rm scale}\,\rho_{\rm PBH,Stasenko}$)")
    ax2.grid(True, which="both", alpha=0.25); ax2.legend(loc="lower left", fontsize=7.0)
    fig.savefig(os.path.join(fig_dir, "fig3_stasenko_vs_contmc.png"))
    plt.close(fig)


def fig4_cosmo_halo_boost(data_dir, fig_dir):
    rows = read_csv(os.path.join(data_dir, "cosmo_halo_processing.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.4))
    fig.subplots_adjust(wspace=0.26)
    def get_zr(tag):
        sub = [r for r in rows if r["case"] == tag]
        ts = np.array([float(r["t_mid_Gyr"]) * Gyr for r in sub])
        return z_of_time_s(ts), np.array([float(r["total_ratio_to_iso"]) for r in sub]), np.array([float(r["ratio_halo_to_iso"]) for r in sub])

    for tag, lbl, col, ls in [
        ("aljaf_pure_PS", r"Aljaf+26 Eq. (15) pure-PBH ($f=1$, PS)", "black", "-"),
        ("aljaf_pure_ST", r"Aljaf+26 pure-PBH ($f=1$, ST)", "gray", "--"),
        ("mixed_ode_f1", r"Mixed CDM ODE ($f=1$)", "#1f77b4", "-"),
        ("mixed_ode_f01", r"Mixed CDM ODE ($f=0.1$)", "#2ca02c", "-"),
        ("mixed_ode_f001", r"Mixed CDM ODE ($f=0.01$)", "#ff7f0e", "-"),
        ("mixed_ode_f0001", r"Mixed CDM ODE ($f=10^{-3}$)", "#9467bd", "-"),
    ]:
        z, rt, rh = get_zr(tag)
        ax1.plot(z, rt, color=col, ls=ls, label=lbl)
    ax1.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax1.axhline(1.5, color="#d62728", ls=":", lw=1.0, label="Claimed $+50\\%$ boost (2512.12227)")
    ax1.set_xlim(0, 10); ax1.set_ylim(0.5, 2.2)
    ax1.set_xlabel("Redshift $z$"); ax1.set_ylabel(r"$R_{\rm processed}(z) / R_{\rm isolated}(z)$")
    ax1.set_title(r"Testing 2512.12227 Eq. (15): Mixed PBH+CDM Dilution")
    ax1.grid(True, alpha=0.25); ax1.legend(loc="upper right", fontsize=7.0)

    for tag, lbl, col, ls in [
        ("mixed_mc_f1", r"Cont. MC ($z\leq 12$, ad., $f=1$)", "black", "-"),
        ("mixed_mc_f01", r"Cont. MC ($z\leq 12$, ad., $f=0.1$)", "#1f77b4", "-"),
        ("mixed_mc_f001", r"Cont. MC ($z\leq 12$, ad., $f=0.01$)", "#2ca02c", "-"),
        ("iso_mc_f1_xi0", r"Cont. MC (+iso, $f=1,\;\xi_c=0$)", "#d62728", "--"),
        ("iso_mc_f01_xi1e-5", r"Cont. MC (+iso, $f=0.1,\;\xi_c=10^{-5}$)", "#8c564b", "-."),
        ("iso_mc_f01_xi1", r"Cont. MC (+iso, $f=0.1,\;\xi_c=1$)", "#ff7f0e", "--"),
        ("iso_mc_f001_xi1", r"Cont. MC (+iso, $f=0.01,\;\xi_c=1$)", "#9467bd", "--"),
    ]:
        if not any(r["case"] == tag for r in rows):
            continue
        z, rt, rh = get_zr(tag)
        ax2.plot(z, rt, color=col, ls=ls, label=lbl)
    ax2.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax2.set_xlim(0, 12); ax2.set_ylim(0.0, 2.5)
    ax2.set_xlabel("Redshift $z$"); ax2.set_ylabel(r"$R_{\rm processed}(z) / R_{\rm isolated}(z)$")
    ax2.set_title(r"Converged Cont. MC: Adiabatic vs. +Isocurvature Minihalos")
    ax2.grid(True, alpha=0.25); ax2.legend(loc="best", fontsize=6.7)
    fig.savefig(os.path.join(fig_dir, "fig4_cosmo_halo_boost.png"))
    plt.close(fig)


def fig5_late_captures(data_dir, fig_dir):
    rows = read_csv(os.path.join(data_dir, "late_captures_redshift.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
    for xi_c in [0.0, 1e-5, 1e-2, 1.0, 1e2]:
        sub = [r for r in rows if abs(float(r["xi_c"]) - xi_c) <= 1e-12 * max(1.0, xi_c) and float(r["f_pbh"]) == 1.0 and r["hmf"] == "PS" and int(r["include_iso"]) == 1]
        if not sub:
            continue
        z = np.array([float(r["z"]) for r in sub])
        ax1.semilogy(1 + z, np.maximum([float(r["R_L2"]) for r in sub], 1e-12), color=XI_COLORS[xi_c], label=XI_LABELS[xi_c] + r" ($L2$)")
        ax1.semilogy(1 + z, np.maximum([float(r["R_L3_causal"]) for r in sub], 1e-12), color=XI_COLORS[xi_c], ls="--", alpha=0.8)
    sub_ad = [r for r in rows if float(r["xi_c"]) == 0.0 and float(r["f_pbh"]) == 1.0 and r["hmf"] == "PS" and int(r["include_iso"]) == 0]
    ax1.semilogy(1 + np.array([float(r["z"]) for r in sub_ad]), np.maximum([float(r["R_L2"]) for r in sub_ad], 1e-12), color="gray", ls=":", label=r"Ad. only ($M\geq 10^4\,M_\odot$, L2)")
    ax1.set_xscale("log"); ax1.set_xlim(1, 31)
    ax1.set_xlabel(r"$1 + z$"); ax1.set_ylabel(r"$R_{\rm L}(z)\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
    ax1.set_title(r"Late Captures ($f_{\rm PBH}=1$): solid $R_{\rm L2}$, dashed $R_{\rm L3}$")
    ax1.grid(True, which="both", alpha=0.25); ax1.legend(loc="best", fontsize=6.8)

    for hmf, inc_iso, lbl, col, ls in [
        ("PS", 1, "PS (+iso, $\\xi_c=0$)", "#111111", "-"),
        ("ST", 1, "ST (+iso, $\\xi_c=0$)", "#1f77b4", "--"),
        ("PS", 0, "PS (ad. only, $\\geq 10^4\\,M_\\odot$)", "gray", ":"),
    ]:
        sub = [r for r in rows if float(r["xi_c"]) == 0.0 and r["hmf"] == hmf and int(r["include_iso"]) == inc_iso and float(r["z"]) == 0.0]
        f = np.array([float(r["f_pbh"]) for r in sub])
        ax2.loglog(f, np.maximum([float(r["R_L2"]) for r in sub], 1e-15), color=col, ls=ls, marker="o", ms=4, label=lbl)
    for xi_v, col, mk, lbl in [
        (1e-5, "#ff7f0e", "^", r"PS (+iso, $\xi_c=10^{-5}$)"),
        (1.0, "#d62728", "s", r"PS (+iso, $\xi_c=1$)"),
    ]:
        sub_c = [r for r in rows if abs(float(r["xi_c"]) - xi_v) <= 1e-12 * max(1.0, xi_v) and r["hmf"] == "PS" and int(r["include_iso"]) == 1 and float(r["z"]) == 0.0]
        if sub_c:
            ax2.loglog([float(r["f_pbh"]) for r in sub_c], np.maximum([float(r["R_L2"]) for r in sub_c], 1e-15), color=col, marker=mk, ms=4, label=lbl)
    ax2.set_xlabel(r"$f_{\rm PBH}$"); ax2.set_ylabel(r"$R_{\rm L2}(z=0)\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
    ax2.set_title(r"Late 2-Body Capture: PS vs. ST & Clustering ($z=0$)")
    ax2.grid(True, which="both", alpha=0.25); ax2.legend(loc="best", fontsize=7.2)
    fig.savefig(os.path.join(fig_dir, "fig5_late_captures.png"))
    plt.close(fig)


def fig6_sgwb(data_dir, fig_dir):
    rows = read_csv(os.path.join(data_dir, "sgwb_spectra.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.5))
    for tag, lbl, col, ls in [
        ("sharp_d1_s10", r"Sharp $j_{\rm cut}$ ($\delta=1,\;\sigma=10$)", "black", "-"),
        ("mc_d1_s10", r"Converged Cont. MC ($\rho_{\rm scale}=1$)", "#d62728", "-"),
        ("mc_d1_s10_noHardJmix", r"Ablation: no $j_{\rm cut}$, $j\to 1$", "#ff7f0e", "--"),
        ("mc_d1_s10_cdm_0p01", r"CDM-diluted ($\rho_{\rm scale}=10^{-2}$)", "#1f77b4", "-"),
        ("mc_d1_s10_cdm_0p001", r"CDM-diluted ($\rho_{\rm scale}=10^{-3}$)", "#2ca02c", "-"),
    ]:
        sub = [r for r in rows if r["family"] == "stasenko_m10" and r["case"] == tag]
        nu = np.array([float(r["nu_Hz"]) for r in sub])
        om = np.array([float(r["Omega_gw"]) for r in sub])
        ax1.loglog(nu, np.maximum(om, 1e-20), color=col, ls=ls, label=lbl)
    nref1 = np.geomspace(1.0, 20.0, 20)
    ax1.loglog(nref1, 3e-8 * (nref1 / 1.0) ** (-65 / 28), "k--", lw=1.0, alpha=0.6, label=r"$\nu^{-65/28}$ (Stasenko Eq. 31)")
    nref2 = np.geomspace(1e-3, 1e-1, 20)
    ax1.loglog(nref2, 3e-10 * (nref2 / 1e-3) ** (2 / 3), "gray", ls=":", lw=1.2, label=r"$\nu^{+2/3}$ (canonical inspiral)")
    ax1.set_xlim(1e-4, 1e3); ax1.set_ylim(1e-14, 1e-6)
    ax1.set_xlabel(r"Frequency $\nu\;[\mathrm{Hz}]$"); ax1.set_ylabel(r"$\Omega_{\rm gw}(\nu)$")
    ax1.set_title(r"SGWB Test of $\Omega_{\rm gw}\propto \nu^{-65/28}$ ($m=10\,M_\odot,\;f=0.01$)")
    ax1.grid(True, which="both", alpha=0.25); ax1.legend(loc="lower left", fontsize=6.8)

    # Panel 2: Controlled unified SGWB (xi_c=0 and xi_c=1e-5, f<=0.1) + E2+L-only clustered curve
    for case, lbl, col, ls in [
        ("xi0_f0.001",    r"$\xi_c=0,\;f=10^{-3}$ (E2+E3+L, ctrl.)", "#111111", "-"),
        ("xi0_f0.01",     r"$\xi_c=0,\;f=10^{-2}$ (E2+E3+L, ctrl.)", "#1f77b4", "-"),
        ("xi0_f0.1",      r"$\xi_c=0,\;f=10^{-1}$ (E2+E3+L, ctrl.)", "#2ca02c", "-"),
        ("xi1e-05_f0.001",r"$\xi_c=10^{-5},\;f=10^{-3}$ (E2+E3+L, ctrl.)", "#ff7f0e", "-."),
        ("xi1e-05_f0.01", r"$\xi_c=10^{-5},\;f=10^{-2}$ (E2+E3+L, ctrl.)", "#8c564b", "-."),
        ("xi0.01_f0.001", r"$\xi_c=10^{-2},\;f=10^{-3}$ (E2+L only; E3 unctrl.)", "#d62728", "--"),
    ]:
        sub = [r for r in rows if r["family"] == "unified_m30" and r["case"] == case]
        if not sub:
            continue
        nu = np.array([float(r["nu_Hz"]) for r in sub])
        om = np.array([float(r["Omega_gw"]) for r in sub])
        ax2.loglog(nu, np.maximum(om, 1e-20), color=col, ls=ls, label=lbl)
    ax2.axhline(5.8e-9, color="purple", ls=":", lw=1.1, label=r"LVK O3 flat ($5.8\times 10^{-9}$, 2101.12130)")
    ax2.axhline(3.4e-9, color="magenta", ls="--", lw=1.0, alpha=0.8, label=r"LVK O3 $\alpha=2/3$ at 25 Hz ($3.4\times 10^{-9}$)")
    ax2.set_xlim(1e-4, 1e3); ax2.set_ylim(1e-14, 1e-5)
    ax2.set_xlabel(r"Frequency $\nu\;[\mathrm{Hz}]$"); ax2.set_ylabel(r"$\Omega_{\rm gw}(\nu)$")
    ax2.set_title(r"Controlled SGWB ($m=30\,M_\odot,\;\alpha=1.5$; crowded E3 excluded)")
    ax2.grid(True, which="both", alpha=0.25); ax2.legend(loc="upper left", fontsize=6.2)
    fig.savefig(os.path.join(fig_dir, "fig6_sgwb_spectra.png"))
    plt.close(fig)


def fig7_spectrum_and_convergence(data_dir, fig_dir):
    e2_rows = read_csv(os.path.join(data_dir, "e2_redshift_grid.csv"))
    e3_rows = read_csv(os.path.join(data_dir, "e3_redshift_grid.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    # Panel 1: Monochromatic vs Lognormal sigma=0.6 in controlled xi_c=0 and xi_c=1e-5 regimes
    for xi_v, f, col in [(0.0, 0.01, "#1f77b4"), (0.0, 0.1, "#d62728"), (1e-5, 0.01, "#2ca02c")]:
        for sig, ls in [(0.0, "-"), (0.6, "--")]:
            s2 = [r for r in e2_rows if float(r["sigma"]) == sig and abs(float(r["xi_c"]) - xi_v) <= 1e-12 * max(1.0, xi_v) and abs(float(r["f_pbh"]) - f) < 1e-9]
            s3 = [r for r in e3_rows if float(r["sigma"]) == sig and abs(float(r["xi_c"]) - xi_v) <= 1e-12 * max(1.0, xi_v) and abs(float(r["f_pbh"]) - f) < 1e-9]
            if not s2 or not s3:
                continue
            z2 = np.array([float(r["z"]) for r in s2])
            r2 = np.array([float(r["R_E2"]) for r in s2])
            z3 = np.array([float(r["z"]) for r in s3])
            r3 = np.array([float(r["R_E3"]) for r in s3])
            m = z2 <= 30.0
            r_tot = r2[m] + np.interp(z2[m], z3, r3)
            xi_lbl = "0" if xi_v == 0.0 else "10^{-5}"
            ax1.semilogy(1 + z2[m], np.maximum(r_tot, 1e-10), color=col, ls=ls,
                         label=rf"$\xi_c={xi_lbl},\;f={f:g},\;\sigma={sig:g}$")
    ax1.set_xscale("log"); ax1.set_xlim(1, 31)
    ax1.set_xlabel(r"$1 + z$"); ax1.set_ylabel(r"$R_{\rm E2}+R_{\rm E3}\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
    ax1.set_title(r"Monochromatic ($\sigma=0$) vs. Lognormal ($\sigma=0.6$), Controlled Regimes")
    ax1.grid(True, which="both", alpha=0.25); ax1.legend(loc="best", fontsize=7.2)

    # Panel 2: Bulk numerical convergence across all modules
    ce2 = read_csv(os.path.join(data_dir, "convergence_e2.csv"))
    ce3b = read_csv(os.path.join(data_dir, "convergence_e3_bulk.csv"))
    clt = read_csv(os.path.join(data_dir, "convergence_late.csv"))
    csg = read_csv(os.path.join(data_dir, "convergence_sgwb.csv"))
    cmc = read_csv(os.path.join(data_dir, "convergence_halo_mc.csv"))
    with open(os.path.join(data_dir, "kernels_suite2.json")) as fp:
        s2_rows = json.load(fp)["rows"]

    labels, errs = [], []
    s_e2 = [r for r in ce2 if float(r["xi_c"]) == 0.0 and abs(float(r["f_pbh"]) - 1e-2) < 1e-9]
    if not s_e2:
        s_e2 = [r for r in ce2 if float(r["xi_c"]) == 0.01 and float(r["f_pbh"]) == 1e-3]
    ref = float(s_e2[-1]["R_E2_noSL"])
    labels.append("E2\n(64x480)"); errs.append(abs(float(s_e2[1]["R_E2_noSL"]) - ref) / max(ref, 1e-30) * 100)

    s_ne = [r for r in ce3b if r["kind"] == "bulk_xi0_f0.1"]
    ref_ne = float(s_ne[-1]["R_E3"])
    labels.append("E3 $n_E=48$\n($\\xi_c=0$)"); errs.append(abs(float(s_ne[1]["R_E3"]) - ref_ne) / max(ref_ne, 1e-30) * 100)

    s_nm = [r for r in ce3b if r["kind"] == "bulk_ln06_xi0_f001"]
    ref_nm = float(s_nm[-1]["R_E3"])
    labels.append("E3 $n_m=8$\n(ln0.6)"); errs.append(abs(float(s_nm[1]["R_E3"]) - ref_nm) / max(ref_nm, 1e-30) * 100)

    ref_l2 = float(clt[2]["R_L2_z0"])
    labels.append("L2\n(44x10)"); errs.append(abs(float(clt[1]["R_L2_z0"]) - ref_l2) / max(ref_l2, 1e-30) * 100)

    ref_sg = float(csg[-1]["Om_25"])
    labels.append("SGWB\n$n_z=300$"); errs.append(abs(float(csg[1]["Om_25"]) - ref_sg) / max(ref_sg, 1e-30) * 100)

    g10 = [r["gamma_close"] for r in s2_rows if r["tag"] == "ref_v0.1_j0.01"][0]
    g11 = [r["gamma_close"] for r in s2_rows if r["tag"] == "conv_tol1e-11"][0]
    labels.append("3-body $\\gamma$\n(1e-10 vs -11)"); errs.append(abs(g10 - g11) / g11 * 100)

    ad_mc = [r for r in cmc if r["integrator"] == "adaptive_cont_time"]
    r15 = float([r for r in ad_mc if abs(float(r["param_val"]) - 0.15) < 1e-6][0]["R_100Myr"])
    r075 = float([r for r in ad_mc if abs(float(r["param_val"]) - 0.075) < 1e-6][0]["R_100Myr"])
    labels.append("MC $R_{100M}$\n($\\epsilon_j=0.15$)"); errs.append(abs(r15 - r075) / max(r075, 1e-30) * 100)

    x = np.arange(len(labels))
    ax2.bar(x, errs, color=["#1f77b4", "#ff7f0e", "#d62728", "#2ca02c", "#9467bd", "#8c564b", "#e377c2"])
    ax2.set_xticks(x); ax2.set_xticklabels(labels, fontsize=6.8)
    ax2.set_ylabel("Relative diff. vs. finest run [%]")
    ax2.set_title("Numerical Convergence (Controlled Bulk Regimes)")
    ax2.grid(True, axis="y", alpha=0.25)
    for i, e in enumerate(errs):
        ax2.text(i, e + 0.25, f"{e:.2f}%", ha="center", va="bottom", fontsize=7.0)
    fig.savefig(os.path.join(fig_dir, "fig7_spectrum_and_convergence.png"))
    plt.close(fig)


def fig8_mc_timestep_convergence(data_dir, fig_dir):
    rows = read_csv(os.path.join(data_dir, "convergence_halo_mc.csv"))
    ad = [r for r in rows if r["integrator"] == "adaptive_cont_time"]
    lg = [r for r in rows if r["integrator"] == "legacy_fixed_logstep"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.4))
    fig.subplots_adjust(wspace=0.26)

    x_ad = np.array([float(r["avg_steps"]) for r in ad])
    R_ad = np.array([float(r["R_t0"]) for r in ad])
    Rse_ad = np.array([float(r["R_t0_se"]) for r in ad])
    fej_ad = np.array([float(r["frac_ej_merged"]) for r in ad])

    x_lg = np.array([float(r["avg_steps"]) for r in lg])
    R_lg = np.array([float(r["R_t0"]) for r in lg])
    Rse_lg = np.array([float(r["R_t0_se"]) for r in lg])
    fej_lg = np.array([float(r["frac_ej_merged"]) for r in lg])

    ax1.errorbar(x_lg, R_lg, yerr=Rse_lg, fmt="s--", color="#7f7f7f", capsize=3, label="Legacy fixed log-step ($N_{\\rm steps}=60\\ldots 1920$)")
    ax1.errorbar(x_ad, R_ad, yerr=Rse_ad, fmt="o-", color="#d62728", capsize=3, label="Revised adaptive cont.-time ($\\epsilon_j=0.6\\ldots 0.075$)")
    for xi, yi, r in zip(x_ad, R_ad, ad):
        ax1.annotate(rf"$\epsilon_j={float(r['param_val']):g}$", (xi, yi), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=7.2, color="#d62728")
    ax1.set_xscale("log")
    ax1.set_xlabel("Mean integration steps per binary")
    ax1.set_ylabel(r"Present-day rate $\mathcal{R}(t_0)\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
    ax1.set_title(r"Time-Step Convergence of $\mathcal{R}(t_0)$ ($N=800{,}000$, mc_d1_s10)")
    ax1.grid(True, which="both", alpha=0.25); ax1.legend(loc="upper right", fontsize=7.5)

    ax2.plot(x_lg, fej_lg, "s--", color="#7f7f7f", label="Legacy fixed log-step ($N_{\\rm steps}=60\\ldots 1920$)")
    ax2.plot(x_ad, fej_ad, "o-", color="#1f77b4", label="Revised adaptive cont.-time ($\\epsilon_j=0.6\\ldots 0.075$)")
    for xi, yi, r in zip(x_ad, fej_ad, ad):
        ax2.annotate(rf"$\epsilon_j={float(r['param_val']):g}$", (xi, yi), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=7.2, color="#1f77b4")
    ax2.set_xscale("log")
    ax2.set_xlabel("Mean integration steps per binary")
    ax2.set_ylabel(r"Post-ejection merger fraction $f_{\rm ej,mer}$")
    ax2.set_title(r"Time-Step Convergence of $f_{\rm ej,mer}$ ($N=800{,}000$, mc_d1_s10)")
    ax2.grid(True, which="both", alpha=0.25); ax2.legend(loc="upper right", fontsize=7.5)

    fig.savefig(os.path.join(fig_dir, "fig8_mc_timestep_convergence.png"))
    plt.close(fig)


def fig9_lvk_fine_crossings(data_dir, fig_dir):
    rows = read_csv(os.path.join(data_dir, "lvk_z0_fine_grid.csv"))
    with open(os.path.join(data_dir, "sgwb_and_lvk_summary.json")) as fp:
        summ = json.load(fp)["lvk_z0_fine_crossings_m30"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7), sharey=True)
    fig.subplots_adjust(wspace=0.18)

    def get_curve(tag):
        sub = [r for r in rows if r["curve"] == tag]
        f = np.array([float(r["f_pbh"]) for r in sub])
        r2 = np.array([float(r["R_E2"]) for r in sub])
        r3 = np.array([float(r["R_E3"]) for r in sub])
        rt = np.array([float(r["R_total_raw"]) for r in sub])
        ok = np.array([int(r["e3_controlled"]) == 1 for r in sub])
        return f, r2, r3, rt, ok

    # Panel 1: xi_c = 0 (unclustered Poisson)
    f0, r2_0, r3_0, rt_0, ok0 = get_curve("xi0_SL2604")
    fh, _, _, rt_h, okh = get_curve("xi0_SLhutsi")
    fg1_0 = summ["xi0_SL2604"]["f_Gamma1_boundary"]
    ax1.axhspan(17.9, 44.0, color="#ff9900", alpha=0.22, label=r"LVK GWTC-3 ($17.9$--$44$)")
    ax1.axvspan(fg1_0, 0.25, color="#dddddd", alpha=0.65, label=rf"Crowded ($\Gamma>1,\;f>{fg1_0:.3f}$)")
    ax1.loglog(f0[ok0], rt_0[ok0], color="#111111", lw=2.2, label=r"$R_{\rm total}$ (static $S_{L,2604}$)")
    ax1.loglog(fh[okh], rt_h[okh], color="#1f77b4", ls="--", lw=1.7, label=r"$R_{\rm total}$ (Hütsi+21 $S_L$)")
    ax1.loglog(f0[ok0], np.maximum(r2_0[ok0], 1e-3), color="#1f77b4", ls=":", lw=1.2, alpha=0.85, label=r"$R_{\rm E2}$ ($S_{L,2604}$)")
    ax1.loglog(f0[ok0], np.maximum(r3_0[ok0], 1e-3), color="#d62728", ls="-.", lw=1.3, label=r"$R_{\rm E3}$ (controlled)")
    # Mark exact crossings for xi0_SL2604
    for c in summ["xi0_SL2604"]["crossings_17p9"]:
        ax1.plot(c["f_pbh"], 17.9, "o", color="#d62728", ms=4.5, zorder=6)
    for c in summ["xi0_SL2604"]["crossings_44p0"]:
        ax1.plot(c["f_pbh"], 44.0, "s", color="#2ca02c", ms=4.5, zorder=6)
    tr0 = summ["xi0_SL2604"]["trough_minimum"]
    ax1.annotate(rf"Trough min {tr0['R_total']:.1f}" + f"\n($f={tr0['f_pbh']:.3f}$)",
                 xy=(tr0["f_pbh"], tr0["R_total"]), xytext=(0.0175, 0.85),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0), fontsize=7.8, ha="center")
    ax1.set_xlim(5e-4, 0.25); ax1.set_ylim(0.2, 3e3)
    ax1.set_xlabel(r"$f_{\rm PBH}$"); ax1.set_ylabel(r"Present-day $R(z=0)\;[\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}]$")
    ax1.set_title(r"Fine-Grid GWTC-3 Crossings: Unclustered ($\xi_c=0,\;m=30\,M_\odot$)", fontsize=10.2)
    ax1.grid(True, which="both", alpha=0.25); ax1.legend(loc="upper left", fontsize=6.8, framealpha=0.92)

    # Panel 2: xi_c = 1e-5 (controlled weak clustering)
    f5, r2_5, r3_5, rt_5, ok5 = get_curve("xi1e-5_SL2604_factorized")
    fk, _, _, rt_k, okk = get_curve("xi1e-5_SL2604_kirkwood")
    fg1_5 = summ["xi1e-5_SL2604_factorized"]["f_Gamma1_boundary"]
    ax2.axhspan(17.9, 44.0, color="#ff9900", alpha=0.22, label=r"LVK GWTC-3 ($17.9$--$44$)")
    ax2.axvspan(fg1_5, 0.25, color="#dddddd", alpha=0.65, label=rf"Crowded ($\Gamma>1,\;f>{fg1_5:.3f}$)")
    ax2.loglog(f5[ok5], rt_5[ok5], color="#111111", lw=2.2, label=r"$R_{\rm total}$ (factorized $R_{\rm E3}$)")
    ax2.loglog(fk[okk], rt_k[okk], color="#d62728", ls="--", lw=1.6, label=r"$R_{\rm total}$ (Kirkwood $R_{\rm E3}$)")
    ax2.fill_between(f5[ok5], rt_5[ok5], rt_k[okk], color="#d62728", alpha=0.14, label="3-pt Kirkwood–fac. band")
    ax2.loglog(f5[ok5], np.maximum(r2_5[ok5], 1e-3), color="#1f77b4", ls=":", lw=1.2, alpha=0.85, label=r"$R_{\rm E2}$ ($S_{L,2604}$)")
    ax2.loglog(f5[ok5], np.maximum(r3_5[ok5], 1e-3), color="#d62728", ls="-.", lw=1.2, alpha=0.8, label=r"$R_{\rm E3}$ (factorized)")
    for c in summ["xi1e-5_SL2604_factorized"]["crossings_17p9"]:
        ax2.plot(c["f_pbh"], 17.9, "o", color="#d62728", ms=4.5, zorder=6)
    for c in summ["xi1e-5_SL2604_factorized"]["crossings_44p0"]:
        ax2.plot(c["f_pbh"], 44.0, "s", color="#2ca02c", ms=4.5, zorder=6)
    tr5 = summ["xi1e-5_SL2604_factorized"]["trough_minimum"]
    ax2.annotate(rf"Trough min {tr5['R_total']:.1f}" + f"\n($f={tr5['f_pbh']:.3f}$)",
                 xy=(tr5["f_pbh"], tr5["R_total"]), xytext=(0.018, 2.2),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0), fontsize=7.8, ha="center")
    ax2.set_xlim(5e-4, 0.25); ax2.set_ylim(0.2, 3e3)
    ax2.set_xlabel(r"$f_{\rm PBH}$")
    ax2.set_title(r"Fine-Grid GWTC-3 Crossings: Weak Clustering ($\xi_c=10^{-5},\;\alpha=1.5$)", fontsize=10.2)
    ax2.grid(True, which="both", alpha=0.25); ax2.legend(loc="upper left", fontsize=6.8, framealpha=0.92)

    fig.savefig(os.path.join(fig_dir, "fig9_lvk_fine_crossings.png"))
    plt.close(fig)


def main(data_dir, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
    fig1_e2_benchmark(data_dir, fig_dir)
    fig2_unified_redshift(data_dir, fig_dir)
    fig3_stasenko_vs_contmc(data_dir, fig_dir)
    fig4_cosmo_halo_boost(data_dir, fig_dir)
    fig5_late_captures(data_dir, fig_dir)
    fig6_sgwb(data_dir, fig_dir)
    fig7_spectrum_and_convergence(data_dir, fig_dir)
    fig8_mc_timestep_convergence(data_dir, fig_dir)
    fig9_lvk_fine_crossings(data_dir, fig_dir)
    print(f"[plots] Wrote 9 figures to {fig_dir}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--data", default=os.path.join(os.path.dirname(__file__), "..", "data"))
    p.add_argument("--figs", default=os.path.join(os.path.dirname(__file__), "..", "figures"))
    args = p.parse_args()
    main(args.data, args.figs)
