#!/usr/bin/env python3
"""
Generate publication-quality figures for PC-002826 from JSON results produced by
chameleon_bounds.py and symmetron_bounds.py.
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
FIG = os.path.join(HERE, "figures")

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "savefig.dpi": 180,
    "figure.facecolor": "white",
})


def load_json(name):
    with open(os.path.join(RES, name)) as f:
        return json.load(f)


def plot_chameleon_landscape(cham):
    """2x2 panel: M_gamma [GeV] vs beta_m for n=1/2, 2, 4, -4 at Lambda = 2.4 meV (and n=4 at 1 ueV inset/panel)."""
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 8.2), constrained_layout=True)
    panels = [
        ("2.4meV", "0.5", r"$n = 1/2$, $\Lambda = 2.4\,\mathrm{meV}$"),
        ("2.4meV", "2.0", r"$n = 2$, $\Lambda = 2.4\,\mathrm{meV}$"),
        ("2.4meV", "4.0", r"$n = 4$, $\Lambda = 2.4\,\mathrm{meV}$"),
        ("1ueV",   "4.0", r"$n = 4$, $\Lambda = 1\,\mu\mathrm{eV}$"),
    ]
    for ax, (lam_k, nk, title) in zip(axes.flat, panels):
        c = cham["curves"][lam_k][nk]
        bm = np.array(c["beta_m"])
        sol = np.array(c["Mg_sol_GeV"])
        hb = np.array(c["Mg_hb_GeV"])
        cast = np.array(c["Mg_cast_GeV"])
        h12 = np.array(c["Mg_H_GeV"])
        g2 = np.array(c["Mg_g2_GeV"])
        xc = np.array(c["Mg_xenon_conf_GeV"])
        gam = np.array(c["gammev_active"], dtype=bool)
        pol = np.array(c["pol_active"], dtype=bool)

        # Fill excluded regions below lower bounds on M_gamma
        ax.fill_between(bm, 1e-2, np.where(hb > 0, hb, 1e-2), color="#d62728", alpha=0.16, label=r"HB cooling (Ayala calib.)")
        ax.plot(bm[hb > 0], hb[hb > 0], color="#d62728", lw=1.8)

        ax.fill_between(bm, 1e-2, np.where(sol > 0, sol, 1e-2), color="#1f77b4", alpha=0.18, label=r"Solar $3\%\,L_\odot$ (P+B, corr.)")
        ax.plot(bm[sol > 0], sol[sol > 0], color="#1f77b4", lw=1.6, ls="--")

        m_cast = cast > 0
        if np.any(m_cast):
            ax.plot(bm[m_cast], cast[m_cast], color="#ff7f0e", lw=1.7, ls="-.", label=r"CAST 2018 recast")

        if np.any(gam):
            ax.fill_between(bm, 1e-2, np.where(gam, 2e-12 * cham["meta"]["M_PL_GeV"], 1e-2),
                            color="#2ca02c", alpha=0.18, label=r"GammeV-CHASE")
        if np.any(pol):
            ax.plot(bm[pol], np.full(np.sum(pol), 1.1e9), color="#9467bd", lw=1.3, ls=":", label=r"Starlight pol. (dep.)")

        ax.fill_between(bm, 1e-2, h12, color="#17becf", alpha=0.22, label=r"H $1s$–$2s$ (corr. $+7/8$)")
        ax.plot(bm, h12, color="#0c7b88", lw=1.5)

        m_g2 = g2 > 1e-2
        if np.any(m_g2):
            ax.plot(bm[m_g2], g2[m_g2], color="#7f7f7f", lw=1.2, ls="--", label=r"Electron $g-2$")

        m_xc = xc > 1e-2
        if np.any(m_xc):
            ax.plot(bm[m_xc], xc[m_xc], color="#e377c2", lw=1.4, label=r"XENONnT conf. ($M_e\!\to\!\infty$)")

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1.0, 1e14)
        ax.set_ylim(1e1, 1e12)
        ax.set_title(title)
        ax.set_xlabel(r"Matter coupling $\beta_m = M_{\mathrm{Pl}} / M$")
        ax.set_ylabel(r"Photon scale $M_\gamma$ [GeV] (excl. below)")
        ax.grid(True, which="major", alpha=0.25)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    # Collect unique labels across all panels
    by_lbl = {}
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            by_lbl.setdefault(l, h)
    fig.legend(by_lbl.values(), by_lbl.keys(), loc="lower center", ncol=4, frameon=True, bbox_to_anchor=(0.5, -0.09))
    fig.suptitle(r"Complementary bounds on $M_\gamma$ for $n \neq 1$ inverse-power-law chameleons", fontsize=13)
    fig.savefig(os.path.join(FIG, "chameleon_Mgamma_vs_betam.png"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, "chameleon_Mgamma_vs_betam.pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_chameleon_degeneracy(cham):
    """(M_gamma, M_e) plane for n=2, 4, -4 at Lambda=2.4 meV, beta_m=100 showing degeneracy breaking."""
    d = cham["degeneracy_n2_bm100"]
    M_PL_GEV = cham["meta"]["M_PL_GeV"]
    beff = 10.0 ** d["log10_beff"]
    Me_GeV = np.geomspace(1e-6, 1e3, 300)  # 1 keV .. 1 TeV
    Me_eV = Me_GeV * 1e9
    bg_xe = beff * (Me_eV ** 4)
    Mg_xe_GeV = M_PL_GEV / bg_xe

    # Also plot Yuan (2511.01655) published -6.9 line for comparison
    Mg_yuan_GeV = M_PL_GEV / (10.0 ** (-6.9) * (Me_eV ** 4))

    fig, ax = plt.subplots(figsize=(7.6, 5.6), constrained_layout=True)
    ax.fill_between(Me_GeV, 1e-10, Mg_xe_GeV, color="#1f77b4", alpha=0.14, label=r"XENONnT corr. ($\log_{10}\beta_{\mathrm{eff}}<-22.00$)")
    ax.plot(Me_GeV, Mg_xe_GeV, color="#1f77b4", lw=2.2)
    ax.plot(Me_GeV, Mg_yuan_GeV, color="#1f77b4", lw=1.4, ls=":", label=r"Yuan+ (2511.01655) $\log_{10}\beta_{\mathrm{eff}}<-6.9$ ($\hbar$ bug)")

    # Horizontal M_gamma bounds (independent of M_e!)
    for val, lbl, col, ls in [
        (d["Mg_hb_GeV"], r"HB cooling ($M_\gamma > 1.52\times10^{10}$ GeV)", "#d62728", "-"),
        (d["Mg_cast_GeV"], r"CAST 2018 recast ($M_\gamma > 3.18\times10^{9}$ GeV)", "#ff7f0e", "-."),
        (d["Mg_sol_GeV"], r"Solar $3\%\,L_\odot$ ($M_\gamma > 2.43\times10^{9}$ GeV)", "#2ca02c", "--"),
        (cham["validation"]["hydrogen_n1_bm1e3"]["exact_coeff_7_8"]["Mg_pure_em_GeV"], r"H $1s$–$2s$ pure EM ($411$ GeV)", "#17becf", "-"),
    ]:
        ax.axhline(val, color=col, lw=1.7, ls=ls, label=lbl)

    # Vertical trapping ceiling in Gran Sasso rock (tau=1) and Sun
    Me_rock_GeV = cham["ceilings"]["Me_tau_rock_eV"] * 1e-9
    ax.axvline(Me_rock_GeV, color="#9467bd", lw=1.5, ls="--", label=rf"Gran Sasso rock $\tau=1$ ($M_e={Me_rock_GeV*1e6:.0f}$ keV)")
    ax.axhline(cham["ceilings"]["Mg_tau_sun_GeV"], color="#8c564b", lw=1.4, ls="--", label=rf"Solar Primakoff $\tau_\odot=1$ ($M_\gamma={cham['ceilings']['Mg_tau_sun_GeV']:.0f}$ GeV)")

    # Mark intersections (M_e lower limits)
    offsets = [(6, 5), (8, -2), (-46, -15)]
    for (Me_keV, Mg_v, col), (dx, dy) in zip([
        (d["Me_keV_with_hb"], d["Mg_hb_GeV"], "#d62728"),
        (d["Me_keV_with_cast"], d["Mg_cast_GeV"], "#ff7f0e"),
        (d["Me_keV_with_sol"], d["Mg_sol_GeV"], "#2ca02c"),
    ], offsets):
        ax.scatter([Me_keV * 1e-6], [Mg_v], s=55, color=col, zorder=6, edgecolor="k", lw=0.6)
        ax.annotate(f"{Me_keV/1e3:.0f} MeV", (Me_keV * 1e-6, Mg_v), textcoords="offset points", xytext=(dx, dy), fontsize=8, color=col)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-6, 1e3)
    ax.set_ylim(1e-2, 1e12)
    ax.set_xlabel(r"Electron disformal scale $M_e$ [GeV]")
    ax.set_ylabel(r"Photon coupling scale $M_\gamma$ [GeV]")
    ax.set_title(r"Breaking the chameleon $M_\gamma$–$M_e$ degeneracy ($n=2,4,-4$, $\Lambda=2.4\,\mathrm{meV}$, $\beta_m=10^2$)")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="lower right", fontsize=7.6, frameon=True)
    fig.savefig(os.path.join(FIG, "chameleon_degeneracy_Mgamma_Me.png"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, "chameleon_degeneracy_Mgamma_Me.pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_symmetron_bounds(sym):
    """2x2 panel for Z_2 symmetron: mu = 1 meV, 1 eV, 1 keV, 1 MeV in (beta_m, beta_gamma^BDV / sqrt(lambda))."""
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 8.2), constrained_layout=True)
    panels = [("1meV", r"$\mu = 1\,\mathrm{meV}$"), ("1eV", r"$\mu = 1\,\mathrm{eV}$"),
              ("1keV", r"$\mu = 1\,\mathrm{keV}$"), ("1MeV", r"$\mu = 1\,\mathrm{MeV}$")]
    for ax, (mk, title) in zip(axes.flat, panels):
        c = sym["curves"][mk]
        bm = np.array(c["beta_m"])
        arr = lambda k: np.array([np.nan if v is None else v for v in c[k]], dtype=float)
        ltach = arr("log_tach")
        lfull = arr("log_full")
        lhb = arr("log_hb")
        lcast = arr("log_cast")
        lH = arr("log_H")
        lxe1 = arr("log_xe_1keV")
        lxeM = arr("log_xe_1MeV")
        lxe_bdv = arr("log_xe_bdv_1keV")
        conf_on = np.array(c["xe_conf_on"], dtype=bool)

        ax.plot(bm, ltach, color="black", ls="--", lw=1.4, label=r"BDV tachocline $3\%\,L_\odot$")
        ax.plot(bm, lfull, color="#1f77b4", lw=2.0, label=r"Full-Sun $3\%\,L_\odot$ (P+B)")
        m_hb = np.isfinite(lhb)
        if np.any(m_hb):
            ax.plot(bm[m_hb], lhb[m_hb], color="#d62728", lw=1.8, label=r"HB Primakoff (broken)")
        m_c = np.isfinite(lcast)
        if np.any(m_c):
            ax.plot(bm[m_c], lcast[m_c], color="#ff7f0e", lw=1.5, ls="-.", label=r"CAST 2018 recast")
        m_h = np.isfinite(lH)
        if np.any(m_h):
            ax.plot(bm[m_h], lH[m_h], color="#17becf", lw=1.5, ls=":", label=r"H $1s$–$2s$ (corr. $+7/8$)")
        m_x1 = np.isfinite(lxe1)
        if np.any(m_x1):
            ax.plot(bm[m_x1], lxe1[m_x1], color="#9467bd", lw=1.7, label=r"XENONnT ($M_e=1$ keV, exact $\rho_{\rm Xe}$)")
        m_xM = np.isfinite(lxeM)
        if np.any(m_xM):
            ax.plot(bm[m_xM], lxeM[m_xM], color="#2ca02c", lw=1.7, label=r"XENONnT ($M_e=1$ MeV, exact $\rho_{\rm Xe}$)")
        # Highlight Z2-restored liquid Xe strip (rho_t < rho_* < rho_Xe)
        if np.any(~conf_on):
            bmin_sym = bm[~conf_on][0]
            ax.axvspan(bmin_sym, bm[-1], color="gray", alpha=0.16, label=r"$\rho_* < \rho_{\rm Xe}$ ($\phi_0^{\rm Xe}=0$)")

        ax.set_xscale("log")
        ax.set_title(title)
        ax.set_xlabel(r"Matter coupling $\beta_m = M_{\mathrm{Pl}}^2 / M^2$")
        ax.set_ylabel(r"$\log_{10}(\beta_\gamma^{\mathrm{BDV}}/\sqrt{\lambda})$ (excl. above)")
        ax.grid(True, which="major", alpha=0.25)

    by_lbl = {}
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            by_lbl.setdefault(l, h)
    fig.legend(by_lbl.values(), by_lbl.keys(), loc="lower center", ncol=4, frameon=True, bbox_to_anchor=(0.5, -0.09))
    fig.suptitle(r"Complementary bounds on $\mathbb{Z}_2$ symmetron ($\beta_\gamma^{\mathrm{BDV}} = 2 M_{\mathrm{Pl}}^2 / M_\gamma^2$)", fontsize=13)
    fig.savefig(os.path.join(FIG, "symmetron_bounds_vs_betam.png"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, "symmetron_bounds_vs_betam.pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_symmetron_degeneracy(sym):
    """(M_gamma, M_e) plane for symmetron at mu=1 meV, beta_m=1e15 for lambda=1 and lambda=1e-6."""
    d = sym["degeneracy_1meV_bm1e15"]
    b1 = sym["benchmarks"]["1meV"]["core_broken"]
    M_PL_GEV = 2.43536e18
    Me_GeV = np.geomspace(1e-6, 1e1, 250)
    Me_eV = Me_GeV * 1e9
    bg_bdv_sl = (10.0 ** d["log10_beff_sym"]) * (Me_eV ** 4)
    # M_gamma = M_PL / sqrt(0.5 * bg_bdv_sl * sqrt(lambda))
    fig, ax = plt.subplots(figsize=(7.6, 5.6), constrained_layout=True)
    for lam, col, ls in [(1.0, "#1f77b4", "-"), (1e-6, "#9467bd", "--")]:
        Mg_xe = M_PL_GEV / np.sqrt(0.5 * bg_bdv_sl * np.sqrt(lam))
        ax.plot(Me_GeV, Mg_xe, color=col, lw=2.0, ls=ls, label=rf"XENONnT full-Sun ($\lambda={lam:g}$)")
        if b1["log10_bg_full"] is not None:
            Mg_full = M_PL_GEV / np.sqrt(0.5 * (10**b1["log10_bg_full"]) * np.sqrt(lam))
            ax.axhline(Mg_full, color="#2ca02c", lw=1.6, ls=ls, label=rf"Full-Sun $3\%\,L_\odot$ ($\lambda={lam:g}$: {Mg_full:.2f} GeV)")
        if b1["log10_bg_hb"] is not None:
            Mg_hb = M_PL_GEV / np.sqrt(0.5 * (10**b1["log10_bg_hb"]) * np.sqrt(lam))
            ax.axhline(Mg_hb, color="#d62728", lw=1.6, ls=ls, label=rf"HB Primakoff ($\lambda={lam:g}$: {Mg_hb:.2f} GeV)")

    # Unbroken-phase pair-production SN1987A bound (independent of lambda and beta_m!)
    Mg_sn = b1["pair_prod"]["Mg_sn_pair_GeV"]
    Mg_sn_trap = b1["pair_prod"]["Mg_sn_trap_GeV"]
    ax.axhspan(Mg_sn_trap, Mg_sn, color="#ff7f0e", alpha=0.14, label=rf"SN1987A $\gamma\gamma\!\to\!\phi\phi$ free-str. (any $\lambda,\beta_m$): [{Mg_sn_trap:.0f}, {Mg_sn:.0f}] GeV")
    ax.axhline(Mg_sn, color="#ff7f0e", lw=1.7)
    ax.axhline(Mg_sn_trap, color="#ff7f0e", lw=1.2, ls=":")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-6, 1e1)
    ax.set_ylim(1e-4, 1e6)
    ax.set_xlabel(r"Electron disformal scale $M_e$ [GeV]")
    ax.set_ylabel(r"Symmetron photon scale $M_\gamma$ [GeV]")
    ax.set_title(r"$\mathbb{Z}_2$ symmetron $M_\gamma$–$M_e$ degeneracy breaking ($\mu=1\,\mathrm{meV}$, $\beta_m=10^{15}$)")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="lower right", fontsize=7.6, frameon=True)
    fig.savefig(os.path.join(FIG, "symmetron_degeneracy_Mgamma_Me.png"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, "symmetron_degeneracy_Mgamma_Me.pdf"), bbox_inches="tight")
    plt.close(fig)


def main():
    os.makedirs(FIG, exist_ok=True)
    cham = load_json("chameleon_results.json")
    sym = load_json("symmetron_results.json")
    plot_chameleon_landscape(cham)
    plot_chameleon_degeneracy(cham)
    plot_symmetron_bounds(sym)
    plot_symmetron_degeneracy(sym)
    print("Generated figures in", FIG)
    for fn in sorted(os.listdir(FIG)):
        print(f"  {fn}: {os.path.getsize(os.path.join(FIG, fn)):,} bytes")


if __name__ == "__main__":
    main()
