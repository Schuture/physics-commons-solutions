#!/usr/bin/env python3
"""Generate publication-quality figures for PC-007134 from saved JSON data."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "lines.linewidth": 1.8,
    "figure.dpi": 160,
})


def make_fig1_ksi() -> None:
    d = json.load(open(DATA / "ksi_results.json"))
    fig, axs = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # (a) Dispersion scan at ell_D = 0.05 (force-only vs drag vs tau=1) + top-hat check
    ax = axs[0]
    disp = d["dispersion_scans"][1]  # ell_D = 0.05
    ks = np.array([m["k_D"] for m in disp["modes"]])
    ax.loglog(ks, [m["gamma_force_only"] for m in disp["modes"]], "k-", label=r"Force only ($\nu_C=0$)")
    ax.loglog(ks, [m["gamma_with_drag"] for m in disp["modes"]], "C0-", label=r"With Compton drag ($\tau_T=0$)")
    ax.loglog(ks, [m["gamma_tau1"] for m in disp["modes"]], "C1--", label=r"With drag ($\tau_T=1$)")
    ax.loglog(ks, [m["gamma_groger_gA0"] for m in disp["modes"]], "C3:", label=r"Groger+24 Eq. (1) at $g_A(0)$")
    ax.set_xlabel(r"$k_x \Delta_{\rm cs}$")
    ax.set_ylabel(r"Growth rate $\gamma \Delta_{\rm cs} / c$")
    ax.set_title(r"(a) KSI dispersion ($\sigma_0=10, \ell_{\rm ext}\Delta_{\rm cs}=0.05$)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True)

    # (b) Onset threshold vs external compactness ell_ext * Delta_cs (with radiative cooling rates)
    ax = axs[1]
    sw = d["sweep_jet"]
    refs = d["jet_reference_rates"]
    thrs = d["jet_thresholds"]
    ells = np.array([r["ell_ext_Delta"] for r in sw])
    ax.loglog(ells, [r["gamma_disk_force_only"] for r in sw], "k:", label="Disk force only")
    ax.loglog(ells, [r["gamma_disk_with_drag"] for r in sw], "C0-", label=r"Disk + drag ($\tau_T=0$)")
    ax.loglog(ells, [r["gamma_beam_with_drag"] for r in sw], "C2-.", label=r"Beam + drag ($\tau_T=0$)")
    ax.loglog(ells, [r["gamma_disk_tau1_dtau"] for r in sw], "C1--", label=r"Disk + drag ($\tau_T=1, \delta\tau$)")
    ax.loglog(ells, [r["Gamma_cool_V_unsh"] for r in sw], "C5-", lw=1.5, label=r"IC cooling $\Gamma_{\rm cool,V}$ ($\tau_T=0$)")
    ax.loglog(ells, [r["Gamma_cool_P_unsh"] for r in sw], "C5:", lw=1.3, label=r"Isobaric thinning $\Gamma_{\Theta,P}$")
    ell_cx = thrs.get("ell_D_coolV_eq_ksi_tau0")
    if ell_cx is not None:
        ax.axvspan(ell_cx, float(ells[-1]), color="C5", alpha=0.07)
    ax.axhline(refs["gamma_rdki_upper"], color="C3", ls="--", lw=1.2, label=r"RDKI bound ($\Delta=40d_0$)")
    ax.axhline(refs["gamma_tear_resistive_S1e4"], color="C4", ls=":", lw=1.2, label=r"Res. tearing ($S_\Delta=10^4$)")
    ax.axhline(refs["gamma_tear_collisionless"], color="0.45", ls="-.", lw=1.0, label="Coll. tearing")
    ax.set_ylim(3e-5, 2.0)
    ax.set_xlabel(r"One-sided compactness $\ell_{\rm ext}\Delta_{\rm cs}$")
    ax.set_ylabel(r"Rate $\Delta_{\rm cs} / c$ ($k_x\Delta_{\rm cs}=0.25$)")
    ax.set_title("(b) KSI onset vs RDKI, tearing & cooling")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, fontsize=6.6, ncol=1)

    # (c) Eigenfunction localization & radiation force attenuation
    ax = axs[2]
    em = d["eigenmode_example"]
    y = np.array(em["y"])
    m = np.abs(y) <= 5.0
    f0 = np.array(em["F_rad_tau0"]) / max(np.max(em["F_rad_tau0"]), 1e-30)
    f1 = np.array(em["F_rad_tau1"]) / max(np.max(em["F_rad_tau0"]), 1e-30)
    xi0 = np.array(em["xi_tau0"])
    xi1 = np.array(em["xi_tau1"])
    # Align sign so peak is positive
    if abs(np.min(xi0)) > abs(np.max(xi0)):
        xi0 = -xi0
    if abs(np.min(xi1)) > abs(np.max(xi1)):
        xi1 = -xi1
    ax.plot(y[m], f0[m], "0.6", ls="--", label=r"$F_{\rm rad}/F_0$ ($\tau_T=0$)")
    ax.plot(y[m], f1[m], "0.3", ls=":", label=r"$F_{\rm rad}/F_0$ ($\tau_T=1$)")
    ax.plot(y[m], xi0[m], "C0-", label=rf"$\xi_y$ ($\tau_T=0$, $\gamma={em['gamma_tau0']:.3f}$)")
    ax.plot(y[m], xi1[m], "C1-", label=rf"$\xi_y$ ($\tau_T=1$, $\gamma={em['gamma_tau1']:.3f}$)")
    ax.axvline(0.0, color="0.8", lw=0.8)
    ax.set_xlabel(r"Across-sheet coordinate $y / \Delta_{\rm cs}$ (light from $+y$)")
    ax.set_ylabel("Normalized force / displacement")
    ax.set_title("(c) KSI eigenmode & optical shielding")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", frameon=True, fontsize=7.5)

    fig.tight_layout()
    fig.savefig(FIGS / "fig1_ksi_compton_drag.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2_rohoza() -> None:
    d = json.load(open(DATA / "rohoza26_benchmark.json"))
    by_name = {m["name"]: m for m in d["models"]}
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.4))

    # (a) MoC-xi0.5 sphere vs slab
    ax = axs[0]
    m05 = by_name["MoC-xi0.5"]
    msl = by_name["MoC-xi0.5_slab_w0.1"]
    x = np.array(m05["x_keV"])
    ax.loglog(x, m05["eL_ic_inj"], "0.5", ls=":", lw=1.4, label="Injected IC (Rohoza+26)")
    ax.loglog(x, m05["eL_syn_inj"], "0.3", ls="--", lw=1.4, label="Injected sync (Rohoza+26)")
    ax.loglog(x, m05["eL_esc"], "C0-", label=rf"Sphere $R$ ($\tau_T={m05['tau_T_sec']:.2f}$, slope {m05['mev_slope_2_20MeV']:.2f})")
    ax.loglog(x, m05["eL_sec_syn"], "C0--", lw=1.3, label=rf"Sec. sync (peak {m05['eps_ssa_keV']:.2f} keV)")
    ax.loglog(x, msl["eL_esc"], "C1-", label=rf"Slab $w=0.1R$ ($\tau_T={msl['tau_T_sec']:.2f}$, slope {msl['mev_slope_2_20MeV']:.2f})")
    ax.set_xlim(1e-2, 2e5)
    ax.set_ylim(1e33, 3e37)
    ax.set_xlabel(r"Photon energy $\varepsilon$ [keV]")
    ax.set_ylabel(r"$\varepsilon L_\varepsilon$ [erg s$^{-1}$]")
    ax.set_title(r"(a) Benchmark MoC-xi0.5: sphere vs slab")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower center", frameon=True, fontsize=7.5)

    # (b) xi scaling: 0.1, 0.5, 1.0
    ax = axs[1]
    for name, col in [("MoC-xi0.1", "C2"), ("MoC-xi0.5", "C0"), ("MoC-xi1", "C3")]:
        m = by_name[name]
        xv = np.array(m["x_keV"])
        ax.loglog(xv, m["eL_esc"], color=col, ls="-", label=rf"{name} ($\tau_T={m['tau_T_sec']:.2f}$)")
        ax.loglog(xv, m["eL_sec_syn"], color=col, ls="--", lw=1.2)
    ax.set_xlim(1e-2, 2e5)
    ax.set_ylim(1e33, 3e37)
    ax.set_xlabel(r"Photon energy $\varepsilon$ [keV]")
    ax.set_ylabel(r"$\varepsilon L_\varepsilon$ [erg s$^{-1}$]")
    ax.set_title(r"(b) $\xi$ sweep (solid: escaping, dashed: sec. sync)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower center", frameon=True)

    fig.tight_layout()
    fig.savefig(FIGS / "fig2_rohoza26_benchmark.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3_cygx1() -> None:
    d = json.load(open(DATA / "cygx1_evolving_ssc.json"))
    abls = d["ablations"]
    saved = {}
    for r in abls:
        if "x_keV" in r:
            key = r.get("tag", r["mode"])
            saved[key] = r

    fig, axs = plt.subplots(1, 3, figsize=(14.6, 4.3))

    # (a) Photon SEDs across ablation rungs
    ax = axs[0]
    sig_fb = saved["evolving_full_fb"]["sigma_eq"]
    sig_sl = saved["slab_w0.1"]["sigma_eq"]
    styles = [
        ("static_seed_no_fb", "0.25", ":", 1.9, r"Static seed, steady state ($\sigma=2000$)"),
        ("evolving_fixed_sigma", "C2", "--", 1.8, r"Evolving SSC, fixed $\sigma=2000$"),
        ("evolving_full_fb", "C0", "-", 1.9, rf"Evolving SSC + pair fb ($\sigma_{{\rm eq}}={sig_fb:.0f}$)"),
        ("slab_w0.1", "C1", "-.", 1.8, rf"Slab $w=0.1R$ + pair fb ($\sigma_{{\rm eq}}={sig_sl:.0f}$)"),
    ]
    for k, col, ls, lw, lbl in styles:
        r = saved[k]
        ax.loglog(r["x_keV"], r["eL_esc"], color=col, ls=ls, lw=lw, label=lbl)
    if "eL_esc_passive" in saved["static_seed_no_fb"]:
        r_st = saved["static_seed_no_fb"]
        ax.loglog(r_st["x_keV"], r_st["eL_esc_passive"], color="0.60", ls="--", lw=1.1,
                  label=r"Static seed, passive $\gamma\gamma$ att.")
    ax.set_xlim(1e-3, 1e6)
    ax.set_ylim(1e32, 1e38)
    ax.set_xlabel(r"Photon energy $\varepsilon$ [keV]")
    ax.set_ylabel(r"$\varepsilon L_\varepsilon$ [erg s$^{-1}$]")
    ax.set_title(r"(a) Cyg X-1 closed-loop SSC SEDs")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower center", frameon=True, fontsize=7.0)

    # (b) Particle spectra gamma^2 dN/dgamma
    ax = axs[1]
    for k, col, ls, lbl in [
        ("static_seed_no_fb", "0.35", ":", "Static seed (tot)"),
        ("evolving_fixed_sigma", "C2", "--", r"Fixed $\sigma$ (tot)"),
        ("evolving_full_fb", "C0", "-", r"Full fb (tot)"),
    ]:
        r = saved[k]
        ax.loglog(r["gamma"], np.maximum(r["g2N"], 1e10), color=col, ls=ls, label=lbl)
    r_fb = saved["evolving_full_fb"]
    ax.loglog(r_fb["gamma"], np.maximum(r_fb["g2N_sec"], 1e10), "C3-", lw=1.4, label=r"Full fb ($\gamma\gamma$ sec. only)")
    ax.set_xlim(1.0, 2e4)
    ax.set_ylim(1e12, 1e20)
    ax.set_xlabel(r"Lorentz factor $\gamma$")
    ax.set_ylabel(r"$\gamma^2 \, \mathrm{d}n_\pm / \mathrm{d}\gamma$ [cm$^{-3}$]")
    ax.set_title(r"(b) Self-consistent pair distributions")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, fontsize=7.5)

    # (c) Self-regulation across sigma_0 = 300 .. 10000
    ax = axs[2]
    sc = d["sigma_scan"]
    s0s = np.array([r["sigma0"] for r in sc])
    sig_eq_fb = np.array([r["full_fb"]["sigma_eq"] for r in sc])
    tau_fb = np.array([r["full_fb"]["tau_T_tot"] for r in sc])
    tau_fx = np.array([r["fixed_sigma"]["tau_T_tot"] for r in sc])
    ax.loglog(s0s, s0s, "0.6", ls=":", label=r"$\sigma_{\rm eq} = \sigma_0$ (no fb)")
    ax.loglog(s0s, sig_eq_fb, "C0o-", label=r"$\sigma_{\rm eq}$ (full fb)")
    ax.set_xlabel(r"Initial magnetization $\sigma_0$")
    ax.set_ylabel(r"Equilibrium magnetization $\sigma_{\rm eq}$", color="C0")
    ax.tick_params(axis="y", labelcolor="C0")
    ax2 = ax.twinx()
    ax2.semilogx(s0s, tau_fb, "C1s-", label=r"$\tau_T$ (full fb)")
    ax2.semilogx(s0s, tau_fx, "C2^--", label=r"$\tau_T$ (fixed $\sigma$)")
    ax2.set_ylabel(r"Thomson depth $\tau_T$", color="C1")
    ax2.tick_params(axis="y", labelcolor="C1")
    ax2.set_ylim(0.0, 6.0)
    ax.set_title(r"(c) Self-regulation attractor ($\sigma_0$ scan)")
    ax.grid(True, which="both", alpha=0.25)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, fontsize=7.3)

    fig.tight_layout()
    fig.savefig(FIGS / "fig3_cygx1_evolving_ssc.png", bbox_inches="tight")
    plt.close(fig)


def make_fig4_bifurcation() -> None:
    ode = json.load(open(DATA / "argyropoulos26_ode.json"))
    bif = json.load(open(DATA / "bifurcation_ssc.json"))
    fig, axs = plt.subplots(1, 2, figsize=(11.6, 4.3))

    s0_ode = np.array([r["sigma0"] for r in ode["rows"]])
    seq_ode = np.array([r["sigma_eq_num"] for r in ode["rows"]])
    eta_ode = np.array([r["eta_eq"] for r in ode["rows"]])

    s0_b = np.array([r["sigma0"] for r in bif["rows"]])
    noic_s = np.array([r["noic_unlim_sigma_eq"] for r in bif["rows"]])
    noic_pre_s = np.array([r["noic_unlim_preloaded_sigma_eq"] for r in bif["rows"]])
    ic_u_s = np.array([r["ic_unlim_sigma_eq"] for r in bif["rows"]])
    ic_r_s = np.array([r["ic_rr_sigma_eq"] for r in bif["rows"]])
    noic_e = np.array([r["noic_unlim_eta_sec"] for r in bif["rows"]])
    noic_pre_e = np.array([r["noic_unlim_preloaded_eta_sec"] for r in bif["rows"]])
    ic_u_e = np.array([r["ic_unlim_eta_sec"] for r in bif["rows"]])
    ic_r_e = np.array([r["ic_rr_eta_sec"] for r in bif["rows"]])

    ax = axs[0]
    ax.loglog(s0_ode, seq_ode, "k^-", label="Monoenergetic ODE (2612.31554)")
    ax.loglog(s0_b, noic_s, "C0o--", label=r"Extended PL, no IC (cold start)")
    ax.loglog(s0_b, ic_u_s, "C2s:", ms=5, label=r"Extended PL + SSC (cold start)")
    ax.loglog(s0_b, noic_pre_s, "C3v-.", ms=4.5, label=r"Extended PL (pair-loaded start)")
    ax.loglog(s0_b, ic_r_s, "C1d-", label=r"Extended PL + SSC (RR-limited)")
    ax.axvline(ode["sigma_0c"], color="0.5", ls=":", lw=1.0, label=rf"ODE $\sigma_{{0,c}}={ode['sigma_0c']:.2e}$")
    ax.axhline(ode["sigma_thr"], color="0.7", ls="--", lw=1.0)
    ax.set_xlabel(r"Initial magnetization $\sigma_0$")
    ax.set_ylabel(r"Equilibrium magnetization $\sigma_{\rm eq}$")
    ax.set_title(r"(a) Shifted saddle-node vs. RR clamp ($B=250$ G, $L=3\times10^{12}$ cm)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, fontsize=7.0)

    ax = axs[1]
    ax.loglog(s0_ode, np.maximum(eta_ode, 1e-2), "k^-", label="Monoenergetic ODE (2612.31554)")
    ax.loglog(s0_b, noic_e, "C0o--", label=r"Extended PL, no IC (cold start)")
    ax.loglog(s0_b, ic_u_e, "C2s:", ms=5, label=r"Extended PL + SSC (cold start)")
    ax.loglog(s0_b, noic_pre_e, "C3v-.", ms=4.5, label=r"Extended PL (pair-loaded start)")
    ax.loglog(s0_b, ic_r_e, "C1d-", label=r"Extended PL + SSC (RR-limited)")
    ax.axvline(ode["sigma_0c"], color="0.5", ls=":", lw=1.0)
    ax.set_xlabel(r"Initial magnetization $\sigma_0$")
    ax.set_ylabel(r"Secondary pair multiplicity $\eta_{\rm sec} = n_{\rm sec}/n_0$")
    ax.set_title(r"(b) Pair multiplicity & bistability across $\sigma_{0,c}$")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, fontsize=7.0)

    fig.tight_layout()
    fig.savefig(FIGS / "fig4_bifurcation_ssc.png", bbox_inches="tight")
    plt.close(fig)


def make_fig5_cooling() -> None:
    """Radiative cooling-to-growth ratios, coupled isobaric vs 1D nonlinear RMHD
    KSI e-foldings, and asymmetric +y/-y cooling + core pinching profile."""
    d = json.load(open(DATA / "ksi_results.json"))
    fig, axs = plt.subplots(1, 3, figsize=(15.4, 4.5))

    # (a) Cyg X-1 (tau_T=1) cooling-to-growth ratios vs ell_disk
    ax = axs[0]
    cyg = [r for r in d["sweep_cygx1"] if abs(r["tau_T"] - 1.0) < 1e-6 and r["ell_disk_R"] <= 10.0]
    colors = {10.0: "C0", 50.0: "C1", 200.0: "C3"}
    for th in [10.0, 50.0, 200.0]:
        sub = [r for r in cyg if abs(r["theta_cs"] - th) < 1e-6]
        ells = [r["ell_disk_R"] for r in sub]
        r_th = [r["cool_V_thomson_unsh_over_gamma"] for r in sub]
        r_kn = [r["cool_V_KN_center_over_gamma"] for r in sub]
        r_kp = [r["cool_P_KN_center_over_gamma"] for r in sub]
        col = colors[th]
        ax.loglog(ells, r_th, color=col, ls="--", lw=1.15, alpha=0.65,
                  label=rf"$\Theta_{{\rm cs}}={int(th)}$ Thomson unsh.")
        ax.loglog(ells, r_kn, color=col, marker="o", ms=4.0, ls="-", lw=1.8,
                  label=rf"$\Theta_{{\rm cs}}={int(th)}$ KN+shaded ($\Gamma_{{\rm cool,V}}$)")
        ax.loglog(ells, r_kp, color=col, marker="s", ms=3.0, ls=":", lw=1.15, alpha=0.85)
    ax.axhline(1.0, color="k", ls="-", lw=1.1)
    ax.axhspan(1.0, 2.5e3, color="0.85", alpha=0.25)
    ax.axvspan(0.01, 0.1, color="C2", alpha=0.07)
    ax.text(0.24, 0.50, r"$\Gamma_{\rm cool} < \gamma_{\rm KSI}$", fontsize=8.0)
    ax.text(0.24, 1.35, r"Cooling faster than KSI", fontsize=8.0)
    ax.set_xlim(0.008, 12.0)
    ax.set_ylim(0.3, 2.5e3)
    ax.set_xlabel(r"Disk compactness $\ell_{\rm disk}$ ($\tau_T = 1$, $kT_{\rm disk}=0.2$ keV)")
    ax.set_ylabel(r"Cooling-to-growth ratio $\Gamma_{\rm cool} / \gamma_{\rm KSI}$")
    ax.set_title(r"(a) Cyg X-1 cooling vs KSI (dotted: $\Gamma_{\Theta,P}$)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, fontsize=6.2, ncol=2)

    # (b) Coupled isobaric radiative cooling + 1D nonlinear RMHD markers
    ax = axs[1]
    iso = d["isobaric_cooling_ksi"]
    rmhd = d["nonlinear_1d_rmhd_cooling"]
    jet_styles = [
        ("jet_res_tear_thr_tau0", "k", "-", 1.8, r"Jet res-tear thr ($\ell_D=6.1\times10^{-4}$)"),
        ("jet_rdki_thr_tau0", "0.35", "--", 1.6, r"Jet RDKI thr ($\ell_D=7.5\times10^{-4}$)"),
        ("jet_strong_cool_ell0.05_tau0", "0.55", ":", 1.6, r"Jet strong-cool ($\ell_D=0.05$)"),
    ]
    by_j = {r["label"]: r for r in iso["striped_jet"]}
    for lbl, col, ls, lw, leg in jet_styles:
        r = by_j[lbl]
        tr = r["trajectory"]
        comp = r["theta0"] / np.array(tr["theta"])
        ax.loglog(comp[1:], np.maximum(tr["N_e"][1:], 1e-4), color=col, ls=ls, lw=lw, label=leg)

    cyg_styles = [
        ("cygx1_Th10_ell0.01_tau1", "C0", "-", 1.7, r"Cyg X-1 $\Theta_0=10, \ell=0.01$"),
        ("cygx1_Th10_ell0.1_tau1", "C0", "--", 1.4, r"Cyg X-1 $\Theta_0=10, \ell=0.1$"),
        ("cygx1_Th50_ell0.01_tau1", "C1", "-", 1.7, r"Cyg X-1 $\Theta_0=50, \ell=0.01$"),
        ("cygx1_Th50_ell0.1_tau1", "C1", "--", 1.4, r"Cyg X-1 $\Theta_0=50, \ell=0.1$"),
        ("cygx1_Th200_ell0.01_tau1", "C3", "-", 1.7, r"Cyg X-1 $\Theta_0=200, \ell=0.01$"),
        ("cygx1_Th200_ell0.1_tau1", "C3", "--", 1.4, r"Cyg X-1 $\Theta_0=200, \ell=0.1$"),
    ]
    by_c = {r["label"]: r for r in iso["cygx1_tau1"]}
    by_rm = {r["label"]: r for r in rmhd["cygx1_tau1"]}
    for idx_s, (lbl, col, ls, lw, leg) in enumerate(cyg_styles):
        r = by_c[lbl]
        tr = r["trajectory"]
        comp = r["theta0"] / np.array(tr["theta"])
        ax.loglog(comp[1:], np.maximum(tr["N_e"][1:], 1e-4), color=col, ls=ls, lw=lw, label=leg)
        rr = by_rm[lbl]
        c_rm = rr["theta_sh_avg_initial"] / max(rr["theta_sh_avg_final"], 1e-8)
        mk = "^" if "0.01" in lbl else "v"
        ax.loglog([c_rm], [rr["Ne_total"]], marker=mk, color=col, ms=6.2, mec="k", mew=0.6,
                  linestyle="none", zorder=6)
    # Also mark 1D RMHD striped-jet strong-cool endpoint and legend handle
    rj = rmhd["striped_jet_strong_cool"]
    c_rj = rj["theta_sh_avg_initial"] / max(rj["theta_sh_avg_final"], 1e-8)
    ax.loglog([c_rj], [rj["Ne_total"]], marker="D", color="0.45", ms=5.5, mec="k", mew=0.6,
              linestyle="none", zorder=6, label=r"1D RMHD ($t=1R/c$ / $t_e$)")

    ax.axhline(1.0, color="k", ls="-.", lw=1.0, alpha=0.8)
    ax.axvline(np.e, color="0.45", ls=":", lw=1.1)
    ax.text(np.e * 1.07, 0.022, r"$\Theta=\Theta_0/e$", fontsize=8.0, color="0.3")
    ax.set_xlim(1.05, 45.0)
    ax.set_ylim(0.012, 25.0)
    ax.set_xticks([1.2, 2.0, 5.0, 10.0, 30.0])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel(r"Cooling factor $\Theta_0/\Theta_{\rm cs}(t)$ (RMHD: $\langle\Theta\rangle_0/\langle\Theta\rangle_f$)")
    ax.set_ylabel(r"Cumulative KSI e-foldings $N_e = \int_0^t \gamma_{\rm KSI}\,\mathrm{d}t'$")
    ax.set_title("(b) Unheated KSI: quasi-static vs 1D RMHD")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, fontsize=5.8, ncol=1)

    # (c) 1D nonlinear RMHD asymmetric cooling & core pinching profile (Th=50, ell=0.1, t=1 R/c)
    ax = axs[2]
    pr = by_rm["cygx1_Th50_ell0.1_tau1"]["final_profile"]
    y0 = np.array(pr["y0_init"])
    th0 = np.array(pr["theta_init"])
    n0 = np.array(pr["n_over_ncs_init"])
    yr = np.array(pr["y_rel"])
    thf = np.array(pr["theta"])
    nf = np.array(pr["n_over_ncs"])
    ax.plot(y0, th0, color="C3", ls="--", lw=1.3, alpha=0.7, label=r"$\Theta(y, 0)$ (initial)")
    ax.plot(yr, thf, color="C3", ls="-", lw=2.0, label=r"$\Theta(y, 1R/c)$ (asym. cool)")
    ax.set_xlim(-2.6, 2.6)
    ax.set_ylim(0.0, 58.0)
    ax.set_xlabel(r"Distance from $B_z=0$ plane $(y - y_{\rm null}) / \Delta_0$")
    ax.set_ylabel(r"Temperature $\Theta(y)$", color="C3")
    ax.tick_params(axis="y", labelcolor="C3")
    ax.axvline(0.0, color="0.6", ls=":", lw=0.9)
    ax.annotate("", xy=(1.2, 13.0), xytext=(2.2, 13.0),
                arrowprops=dict(arrowstyle="->", color="0.25", lw=1.2))
    ax.text(1.05, 16.0, r"Disk flux" + "\n" + r"($+y\to -y$)", fontsize=7.2, color="0.25")
    ax.text(-2.45, 29.0,
            r"$\langle\Theta\rangle_{y>0}/\langle\Theta\rangle_{y<0}=0.63$" + "\n" +
            r"$\Delta_{50}/\Delta_0=0.31$" + "\n" +
            r"$N_e^{\rm 1D}(1R/c)=0.51$",
            fontsize=7.3, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.75", alpha=0.9))
    ax2 = ax.twinx()
    ax2.plot(y0, n0, color="C0", ls="--", lw=1.3, alpha=0.65, label=r"$n(y,0)/n_{\rm cs,0}$")
    ax2.plot(yr, nf, color="C0", ls="-", lw=1.9, label=r"$n(y,1R/c)/n_{\rm cs,0}$ (pinch)")
    ax2.set_ylabel(r"Normalized density $n(y) / n_{\rm cs,0}$", color="C0")
    ax2.tick_params(axis="y", labelcolor="C0")
    ax2.set_ylim(0.0, max(float(np.max(nf)) * 1.25, 11.5))
    ax.set_title(r"(c) 1D RMHD collapse ($\Theta_0=50, \ell_{\rm disk}=0.1$)")
    ax.grid(True, alpha=0.25)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", frameon=True, fontsize=6.4)

    fig.tight_layout()
    fig.savefig(FIGS / "fig5_ksi_cooling.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    make_fig1_ksi()
    make_fig2_rohoza()
    make_fig3_cygx1()
    make_fig4_bifurcation()
    make_fig5_cooling()
    print("Generated 5 figures in", FIGS)


if __name__ == "__main__":
    main()
