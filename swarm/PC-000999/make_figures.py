"""
Publication-grade figures for PC-000999:
  1. fig1_fe16_screening_trk.png:
       (a) Exact Dirac Fe16+ 2p_{3/2} -> eps d_{5/2} ratio sigma_scr / sigma_iso at
           FIXED photoelectron energy eps (reproducing Zhou+26's +7-29%) vs
           FIXED photon energy hw > I_iso (vanishing to <0.1%), plus pure IPD-shift curve.
       (b) Exact Bethe-Salpeter partial TRK f-sum budget (S_{2p->d} = 10/9) decomposing
           2p->3d, n>=4 bound, sub-threshold continuum [I_scr, I_iso], and above-threshold
           continuum (hw >= I_iso) across screening models at ne = 9e22 cm^-3.
  2. fig2_solar_bcz_waterfilling.png:
       (a) Solar-BCZ monochromatic opacity kappa_0(E), Pauli-consistent baseline
           kappa_tot(E), and exact thermal-TRK water-filling ceilings kappa*(E) for
           Pauli-corrected nominal BCZ (N_eff = 8.04) and Ne-like Fe16+ (N_eff = 8.65).
       (b) Normalized Rosseland spectral sensitivity kernels K_mix(E) (solar BCZ) vs
           K_Fe(E) (pure Fe / NIF burn-through proxy), explaining Z vs NIF decoupling.
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from rosseland_variational_bounds import (
    rosseland_weight,
    build_solar_bcz_mixture,
    trk_budget_cm2g,
    exact_water_filling,
    load_pauli_f2p1s_from_part1,
)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
P1_JSON = os.path.join(SCRIPT_DIR, "part1_atomic_audit.json")
P2_JSON = os.path.join(SCRIPT_DIR, "part2_rosseland_bounds.json")


def make_fig1(d1):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.28})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9))

    iso = d1["isolated_Fe16"]
    I_iso = -iso["dirac"]["E_2p32_eV"]
    eps = np.array(iso["eps_grid_eV"])
    hw_fix = np.array(iso["dirac"]["hw_fixed_eV"])
    eps_of_hw = hw_fix - I_iso

    cols = {7.1e21: "#1f77b4", 3.0e22: "#ff7f0e", 9.0e22: "#d62728"}
    labels_ne = {7.1e21: r"$n_e=0.71\times10^{22}$", 3.0e22: r"$3.0\times10^{22}$ (Z)", 9.0e22: r"$9.0\times10^{22}$ (BCZ)"}
    for aud in d1["screened_audits"]:
        if not aud["label"].startswith("HNC_ASD_"):
            continue
        ne = aud["ne_cm3"]
        col = cols[ne]
        r_eps = np.array(aud["ratio_dirac_2p32_d52_vs_iso_eps"])
        r_hw = np.array(aud["ratio_dirac_2p32_d52_vs_iso_hw"])
        ipd = aud["IPD_2p32_dirac_eV"]
        ax1.plot(eps, r_eps, "o-", lw=2.0, ms=5.5, color=col,
                 label=rf"Fixed $\varepsilon$: {labels_ne[ne]} (IPD={ipd:.0f} eV)")
        eps_fine = np.linspace(10.0, 1200.0, 120)
        r_shift = ((I_iso + eps_fine) / (I_iso - ipd + eps_fine)) ** 2.85
        ax1.plot(eps_fine, r_shift, ":", lw=1.3, color=col, alpha=0.85)
        ax1.plot(eps_of_hw, r_hw, "s--", lw=1.5, ms=5.5, mfc="white", mew=1.5, color=col)

    ax1.axhline(1.0, color="k", lw=1.2, ls="-")
    ax1.annotate(r"Fixed photon energy $\hbar\omega > I_{2p}^{\rm iso}$" + "\n" + r"(open squares: $0.9999\mathrm{-}1.0008$, $<0.08\%$)",
                 xy=(360, 1.001), xytext=(90, 1.032),
                 arrowprops=dict(arrowstyle="->", color="0.25", lw=1.1),
                 fontsize=8.2, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7"))
    ax1.text(790, 1.010, r"Dotted: pure IPD shift" + "\n" + r"$[(I_{\rm iso}+\varepsilon)/(I_{\rm scr}+\varepsilon)]^{2.85}$",
             fontsize=8.0, color="0.3", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax1.set_xlabel(r"Photoelectron energy $\varepsilon$ (or $\hbar\omega - I_{2p}^{\rm iso}$) [eV]")
    ax1.set_ylabel(r"Dirac $2p_{3/2}\to\varepsilon d_{5/2}$ ratio $\sigma^{\rm scr}/\sigma^{\rm iso}$")
    ax1.set_title(r"(a) Fixed-$\varepsilon$ IPD Shift vs. Fixed-$\hbar\omega$ Invariance ($T_e=180$ eV)", fontsize=10.2)
    ax1.set_xlim(0, 1250)
    ax1.set_ylim(0.95, 1.30)
    ax1.legend(fontsize=8.0, loc="upper right")

    pick_labels = [
        ("Isolated_Fe16+", "Isolated"),
        ("DH_elec_ne9.0e+22", "DH (e-only)"),
        ("IS_ne9.0e+22", "Ion-Sphere"),
        ("HNC_ASD_ne9.0e+22", "HNC+ASD"),
        ("HNC_unreg_ne9.0e+22", "HNC unreg."),
        ("DH_tot_ne9.0e+22", "DH (e+ion)"),
    ]
    all_map = {iso["label"]: iso}
    for a in d1["screened_audits"]:
        all_map[a["label"]] = a

    names, f3d, fhi_bb, fbf_sub, fbf_hi = [], [], [], [], []
    for key, short in pick_labels:
        if key not in all_map:
            continue
        a = all_map[key]
        names.append(short)
        f3d.append(a["f_2p_3d"])
        fhi_bb.append(max(0.0, a["F_bb_d"] - a["f_2p_3d"]))
        fbf_sub.append(a["F_bf_d_sub_iso"])
        fbf_hi.append(a["F_bf_d_above_iso"])

    x = np.arange(len(names))
    w = 0.58
    f3d, fhi_bb, fbf_sub, fbf_hi = map(np.array, (f3d, fhi_bb, fbf_sub, fbf_hi))
    ax2.bar(x, f3d, w, color="#4e79a7", label=r"Bound $2p\to 3d$")
    ax2.bar(x, fhi_bb, w, bottom=f3d, color="#76b7b2", label=r"Bound $2p\to nd\,(n\geq 4)$")
    ax2.bar(x, fbf_sub, w, bottom=f3d + fhi_bb, color="#f28e2b", label=r"Sub-threshold BF ($I_{\rm scr}\leq\hbar\omega<I_{\rm iso}$)")
    ax2.bar(x, fbf_hi, w, bottom=f3d + fhi_bb + fbf_sub, color="#e15759", label=r"Above-threshold BF ($\hbar\omega\geq I_{\rm iso}$)")
    ax2.axhline(10.0 / 9.0, color="k", ls="--", lw=1.4, label=r"Exact partial TRK $S_{2p\to d}=10/9$")
    ax2.set_xticks(x)
    ax2.set_xticklabels(names, rotation=18, ha="right", fontsize=9)
    ax2.set_ylabel(r"Partial oscillator-strength sum $S_{2p\to d}$")
    ax2.set_title(r"(b) Exact Partial TRK Budget ($n_e=9\times10^{22}\,\mathrm{cm}^{-3}$, $T_e=180$ eV)", fontsize=10.2)
    ax2.set_ylim(0, 1.65)
    ax2.legend(fontsize=7.6, loc="upper right", ncol=1)

    fig.tight_layout(w_pad=2.4)
    out = os.path.join(SCRIPT_DIR, "fig1_fe16_screening_trk.png")
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("Saved", out)


def make_fig2(d2):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.28})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9))

    pauli = load_pauli_f2p1s_from_part1()
    f21 = pauli["Fe17_core_f2p1s"]
    N_nom = 7.5 + 5.0 * f21
    N_ne = 8.0 + 6.0 * f21

    u = np.linspace(0.02, 40.0, 2000)
    W_R = rosseland_weight(u)
    m = build_solar_bcz_mixture(u, T_eV=187.9, rho_gcc=0.187, abundance_set="AGSS09", N_eff_pauli_base=N_nom)
    E_eV = u * m["T_eV"]

    S_nom = trk_budget_cm2g(55.845, m["T_eV"], N_nom)
    S_ne = trk_budget_cm2g(55.845, m["T_eV"], N_ne)
    k_star_nom, kR_nom, _ = exact_water_filling(u, W_R, m["kappa_0"], m["X_Fe"] * S_nom)
    k_star_ne, kR_ne, _ = exact_water_filling(u, W_R, m["kappa_0"], m["X_Fe"] * S_ne)
    kR_base_p = 1.0 / float(np.trapezoid(W_R / m["kappa_tot_base_pauli"], u))
    kR_base_o = 1.0 / float(np.trapezoid(W_R / m["kappa_tot_base_orig75"], u))

    # Panel (a): Monochromatic solar-BCZ opacity & Pauli-corrected water-filling ceilings
    mask_E = (E_eV >= 150.0) & (E_eV <= 2400.0)
    ax1.semilogy(E_eV[mask_E], m["kappa_0"][mask_E], "--", lw=1.5, color="#7f7f7f",
                 label=r"Non-Fe background $\kappa_0(E)$")
    ax1.semilogy(E_eV[mask_E], m["kappa_tot_base_pauli"][mask_E], "-", lw=1.9, color="#1f77b4",
                 label=rf"Pauli baseline AGSS09 ($\kappa_R={kR_base_p:.2f}$; orig. ${kR_base_o:.2f}$)")
    ax1.semilogy(E_eV[mask_E], k_star_nom[mask_E], "-", lw=2.1, color="#d62728",
                 label=rf"WF BCZ $N_{{\rm eff}}={N_nom:.2f}$ ($\kappa_R^*={kR_nom:.2f}$, $+{100*(kR_nom/kR_base_o-1):.1f}\%$ orig. / $+{100*(kR_nom/kR_base_p-1):.1f}\%$ Pauli)")
    ax1.semilogy(E_eV[mask_E], k_star_ne[mask_E], "-.", lw=2.0, color="#9467bd",
                 label=rf"WF Ne-like $N_{{\rm eff}}={N_ne:.2f}$ ($\kappa_R^*={kR_ne:.2f}$, $+{100*(kR_ne/kR_base_o-1):.1f}\%$ orig. / $+{100*(kR_ne/kR_base_p-1):.1f}\%$ Pauli)")
    ax1.axvspan(953.0, 1771.0, color="#ff7f0e", alpha=0.13, label="Bailey+15 Z band (7–13 Å)")
    ax1.set_xlabel(r"Photon energy $E = h\nu$ [eV]")
    ax1.set_ylabel(r"Monochromatic opacity $\kappa(E)$ [$\mathrm{cm}^2\,\mathrm{g}^{-1}$]")
    ax1.set_title(r"(a) Pauli-Corrected Solar-BCZ Water-Filling Ceilings ($T=187.9$ eV)", fontsize=10.0)
    ax1.set_xlim(150, 2400)
    ax1.set_ylim(1.5, 650)
    ax1.legend(fontsize=7.0, loc="upper right")

    # Panel (b): Spectral sensitivity kernels K_mix(E) vs K_Fe(E) (NIF pure-Fe proxy)
    K_mix = (W_R / m["kappa_tot_base_pauli"]**2) / float(np.trapezoid(W_R / m["kappa_tot_base_pauli"]**2, E_eV))
    K_fe = (W_R / m["kappa_Fe_pure_pauli"]**2) / float(np.trapezoid(W_R / m["kappa_Fe_pure_pauli"]**2, E_eV))
    ag = d2["solar_bcz_mixtures"]["AGSS09"]["spectral_sensitivity"]
    ax2.plot(E_eV[mask_E], K_mix[mask_E] * 1e3, "-", lw=2.2, color="#1f77b4",
             label=f"Solar-BCZ mixture $K_{{\\rm mix}}(E)$ ({ag['solar_mix_Zband_pct']:.0f}% in 7–13 Å)")
    ax2.plot(E_eV[mask_E], K_fe[mask_E] * 1e3, "-", lw=2.2, color="#d62728",
             label=f"Pure-Fe / NIF proxy $K_{{\\rm Fe}}(E)$ ({ag['pureFe_subL_pct']:.0f}% in 250–953 eV, <1% in 7–13 Å)")
    ax2.axvspan(250.0, 953.0, color="#2ca02c", alpha=0.10, label="Sub-L / M-shell window (250–953 eV)")
    ax2.axvspan(953.0, 1771.0, color="#ff7f0e", alpha=0.13, label="Bailey+15 Z band (953–1771 eV)")
    ax2.set_xlabel(r"Photon energy $E = h\nu$ [eV]")
    ax2.set_ylabel(r"Normalized Rosseland kernel $K(E)$ [$10^{-3}\,\mathrm{eV}^{-1}$]")
    ax2.set_title(r"(b) Spectral Decoupling: Solar Mixture vs. Pure-Fe Burn-Through", fontsize=10.0)
    ax2.set_xlim(150, 2400)
    ax2.set_ylim(0, None)
    ax2.legend(fontsize=7.6, loc="upper right")

    fig.tight_layout(w_pad=2.4)
    out = os.path.join(SCRIPT_DIR, "fig2_solar_bcz_waterfilling.png")
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("Saved", out)


if __name__ == "__main__":
    with open(P1_JSON) as f:
        d1 = json.load(f)
    with open(P2_JSON) as f:
        d2 = json.load(f)
    make_fig1(d1)
    make_fig2(d2)
