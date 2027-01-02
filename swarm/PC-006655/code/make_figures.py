#!/usr/bin/env python3
"""
make_figures.py - Generates 4 publication-grade figures for PC-006655
from data/campaign_summary.json and data/validation_summary.json.
"""
import os, json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR   = os.path.dirname(SCRIPT_DIR)
DATA_DIR   = os.path.join(ROOT_DIR, "data")
FIG_DIR    = os.path.join(ROOT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.8,
    "axes.labelsize": 10.5,
    "axes.titlesize": 10.8,
    "legend.fontsize": 7.8,
    "lines.linewidth": 1.8,
    "figure.dpi": 160,
})


def main():
    camp = json.load(open(os.path.join(DATA_DIR, "campaign_summary.json")))
    val  = json.load(open(os.path.join(DATA_DIR, "validation_summary.json")))
    rows = {r["key"]: r for r in camp["rows"]}
    fits = camp["scaling_fits"]

    # =========================================================================
    # Fig 1: Pre-production exact validations (V1, V2, V3a, V3b)
    # =========================================================================
    fig, axs = plt.subplots(2, 2, figsize=(10.2, 7.6))

    ax = axs[0, 0]
    vk = val["V1_dispersion"]["KREHM"]
    vh = val["V1_dispersion"]["HALL4"]
    ax.plot([x["k_rho_i"] for x in vk], [x["w_exact"] for x in vk], "k-", label="Exact KREHM analytic")
    ax.plot([x["k_rho_i"] for x in vk], [x["w_num"] for x in vk], "ro", ms=5.5, label=r"2D KREHM ($\max\text{ err}=3.5\times 10^{-9}$)")
    vh1 = [x for x in vh if abs(x["beta"] - 1.0) < 1e-6]
    ax.plot([x["k_di"] for x in vh1], [x["w_exact"] for x in vh1], "b--", label=r"Exact HALL4 ($\beta=1$)")
    ax.plot([x["k_di"] for x in vh1], [x["w_num"] for x in vh1], "cs", ms=5.5, label=r"2D HALL4 ($\max\text{ err}=2.6\times 10^{-10}$)")
    ax.set_xlabel(r"$k\rho_i$ (KREHM) or $k d_i$ (HALL4)")
    ax.set_ylabel(r"Frequency $\omega / (k_\parallel v_{A0})$")
    ax.set_title("(a) V1: Exact KAW / Whistler Dispersion")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(alpha=0.3)

    ax = axs[0, 1]
    dts = [0.016, 0.008, 0.004, 0.002]
    kw = [val["V2_conservation"]["KREHM"]["runs"][str(d)]["dW_rel"] for d in dts]
    ka = [val["V2_conservation"]["KREHM"]["runs"][str(d)]["dAg_rel"] for d in dts]
    hw = [max(val["V2_conservation"]["HALL4"]["runs"][str(d)]["dW_rel"], 1e-15) for d in dts]
    ax.loglog(dts, kw, "ro-", label=r"KREHM $|\Delta W|/W_0$ (order 4.6)")
    ax.loglog(dts, ka, "g^--", label=r"KREHM $|\Delta A_g|/A_{g0}$")
    ax.loglog(dts[:-1], hw[:-1], "bs-", label=r"HALL4 $|\Delta W|/W_0$ (order 5.0)")
    ref_x = np.array([0.002, 0.016])
    ax.loglog(ref_x, 2e-8 * (ref_x / 0.016) ** 4.5, "k:", label=r"$\propto \Delta t^{4.5}$ reference")
    ax.set_xlabel(r"Timestep $\Delta t$")
    ax.set_ylabel("Relative Invariant Error")
    ax.set_title("(b) V2: Exact Inviscid Conservation & RK4 Order")
    ax.legend(loc="lower right", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    ax = axs[1, 0]
    vt = val["V3_tearing"]
    ris = [x["rho_i"] for x in vt]
    ax.plot(ris, [x["gamma_exact"] for x in vt], "k-", lw=2, label="Exact 1D Fourier-Galerkin eigenvalue")
    ax.plot(ris, [x["gamma_num"] for x in vt], "ro", ms=7, label=r"2D nonlinear solver (err $7\times 10^{-5}$–$2\times 10^{-3}$)")
    ax.set_xlabel(r"Ion gyroradius $\rho_i$ ($k_0=2, k_y=1$)")
    ax.set_ylabel(r"Tearing growth rate $\gamma_{\rm tear}$")
    ax.set_title("(c) V3a: Collisionless Tearing Eigenvalue Check")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(alpha=0.3)

    ax = axs[1, 1]
    vc_h = val["V3_coal_hall4"]
    x_h = np.array([x["rho_beta_over_R"] for x in vc_h])
    y_h = np.array([x["R_peak"] for x in vc_h])
    ax.plot(x_h, y_h, "bs-", ms=6.5, label=r"2D HALL4 ($\beta \in [0.1, 8.0]$)")
    ax.plot(x_h, 0.605 * x_h, "k--", label=r"$R_{\rm rec} = 0.605\,\sqrt{\frac{\beta}{2+\beta}}\frac{d_i}{R}$ (Liu+25 SM Eq. 3)")
    for pt in vc_h:
        ax.annotate(rf"$\beta={pt['beta']:g}$", (pt["rho_beta_over_R"], pt["R_peak"]),
                    textcoords="offset points", xytext=(4, -11), fontsize=8)
    ax.set_xlim(0.32, 1.78)
    ax.set_xlabel(r"Effective dispersion scale $\rho_\beta / R = \sqrt{\frac{\beta}{2+\beta}}\,d_i/R$")
    ax.set_ylabel(r"Peak Reconnection Rate $R_{\rm rec}$")
    ax.set_title(r"(d) V3b: Finite-$\beta$ Electron-Only Scaling Check")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_validation.png"), dpi=160)
    plt.close()

    # =========================================================================
    # Fig 2: Cadence Sensitivity, Cutoff-Dependent Scaling Collapse, & Cutoff Sensitivity
    # =========================================================================
    fig, axs = plt.subplots(1, 3, figsize=(13.4, 4.3))

    # (a) Cadence Sensitivity (seed 101 to 0.0025; seed 202 to 0.005): Topological vs Legacy
    ax = axs[0]
    ca_eo = camp["cadence_audit"]["A_cad_eonly_s101"]
    ca_ic = camp["cadence_audit"]["A_cad_ioncp_s101"]
    ca_eo2 = camp["cadence_audit"]["A_cad_eonly_s202"]
    ca_ic2 = camp["cadence_audit"]["A_cad_ioncp_s202"]
    sts = sorted(ca_eo["topo"].keys(), key=lambda s: int(s.split("_")[1]))
    sts2 = sorted(ca_eo2["topo"].keys(), key=lambda s: int(s.split("_")[1]))
    dts_eo = [ca_eo["topo"][s]["dt"] for s in sts]
    dts_eo2 = [ca_eo2["topo"][s]["dt"] for s in sts2]
    ax.semilogx(dts_eo, [ca_eo["topo"][s]["flux_cutoffs"]["0.05"]["n_dot"] for s in sts], "ro-", ms=5.5, label=r"s101 $\Delta\psi\geq 0.05\,b\lambda_c$ (e-only)")
    ax.semilogx(dts_eo2, [ca_eo2["topo"][s]["flux_cutoffs"]["0.05"]["n_dot"] for s in sts2], "ro:", mfc="white", ms=5.5, lw=1.3, label=r"s202 $\Delta\psi\geq 0.05\,b\lambda_c$ (e-only)")
    ax.semilogx(dts_eo, [ca_ic["topo"][s]["flux_cutoffs"]["0.05"]["n_dot"] for s in sts], "bs-", ms=5.5, label=r"s101 $\Delta\psi\geq 0.05\,b\lambda_c$ (ion-cpl)")
    ax.semilogx(dts_eo2, [ca_ic2["topo"][s]["flux_cutoffs"]["0.05"]["n_dot"] for s in sts2], "bs:", mfc="white", ms=5.5, lw=1.3, label=r"s202 $\Delta\psi\geq 0.05\,b\lambda_c$ (ion-cpl)")
    ax.semilogx(dts_eo, [ca_eo["topo"][s]["Tmin_cutoffs"]["0.04"]["n_dot"] for s in sts], "r^--", ms=5.0, alpha=0.85, label=r"s101 $\tau_{\rm act}\geq 0.04$ (e-only)")
    ax.semilogx(dts_eo2, [ca_eo2["topo"][s]["Tmin_cutoffs"]["0.04"]["n_dot"] for s in sts2], "r^-.", mfc="white", ms=5.0, lw=1.1, alpha=0.85, label=r"s202 $\tau_{\rm act}\geq 0.04$ (e-only)")
    ax.semilogx(dts_eo, [ca_ic["topo"][s]["Tmin_cutoffs"]["0.04"]["n_dot"] for s in sts], "bv--", ms=5.0, alpha=0.85, label=r"s101 $\tau_{\rm act}\geq 0.04$ (ion-cpl)")
    ax.semilogx(dts_eo2, [ca_ic2["topo"][s]["Tmin_cutoffs"]["0.04"]["n_dot"] for s in sts2], "bv-.", mfc="white", ms=5.0, lw=1.1, alpha=0.85, label=r"s202 $\tau_{\rm act}\geq 0.04$ (ion-cpl)")
    ax.semilogx(dts_eo, [ca_eo["legacy_active_only"][s]["minF_2"] for s in sts], "r:", lw=1.3, alpha=0.55, label="s101 Legacy 2f (e-only)")
    ax.semilogx(dts_eo, [ca_ic["legacy_active_only"][s]["minF_2"] for s in sts], "b:", lw=1.3, alpha=0.55, label="s101 Legacy 2f (ion-cpl)")
    ax.invert_xaxis()
    ax.set_xticks([0.04, 0.02, 0.01, 0.005, 0.0025])
    ax.set_xticklabels(["0.04", "0.02", "0.01", "0.005", "0.0025"], fontsize=8.5)
    ax.minorticks_off()
    ax.set_xlabel(r"Snapshot Interval $\Delta t_{\rm snap}$ (refined $\rightarrow$)")
    ax.set_ylabel(r"Track First-Activation Rate $\dot{n}_{\rm rec}$")
    ax.set_title(r"(a) Two-Seed Cadence Sensitivity ($N=256$)")
    ax.legend(loc="upper left", fontsize=6.1, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (b) Scaling Collapse for Clock-Free Flux Cutoff eta=0.05 (N=19 independent runs)
    ax = axs[1]
    fit = fits["flux_cutoffs"]["eta_0.05"]["M2"]
    C0, cr, ad = fit["C0"], fit["c_rho"], fit["alpha_de"]
    groups = [
        ("B1", "ro", r"KREHM $\rho_i$ scan (B1)"),
        ("B2", "gs", r"KREHM $\lambda_c$ scan (B2)"),
        ("B3", "cP", r"KREHM $b_{\rm rms}$ fixed-$\nu$ (B3)"),
        ("B4", "yD", r"KREHM $d_e$ scan (B4)"),
        ("C",  "b*", r"HALL4 $\beta$ scan (C)"),
    ]
    all_x, all_y = [], []
    for su, fmt, lbl in groups:
        sub = [r for r in camp["rows"] if r["suite"] == su]
        xp = [C0 * (r["b_rms"] / r["lc"]**3) * math.sqrt(1.0 + (cr * r["rho_star"] / r["lc"])**2) * (r["lc"] / r["d_e"])**ad for r in sub]
        yp = [r["n_dot_dpsi05"] for r in sub]
        ye = [r["n_dot_dpsi05_se"] for r in sub]
        ax.errorbar(xp, yp, yerr=ye, fmt=fmt, ms=6.0, capsize=2.5, label=lbl)
        all_x.extend(xp); all_y.extend(yp)
    lo, hi = min(all_x + all_y) * 0.7, max(all_x + all_y) * 1.4
    ax.loglog([lo, hi], [lo, hi], "k--", lw=1.4, label=rf"1:1 ($N=19, R^2_{{\log}}={fit['R2_log']:.3f}$)")
    ax.set_xlabel(r"Predicted $\dot{n}_{\rm rec}^{\rm M2}$ ($\Delta\psi \geq 0.05\,b_{\rm rms}\lambda_c$)")
    ax.set_ylabel(r"Measured $\dot{n}_{\rm rec}$ ($\Delta\psi \geq 0.05\,b_{\rm rms}\lambda_c$)")
    ax.set_title(rf"(b) Clock-Free Collapse ($\alpha_d={ad:.2f}, c_\rho={cr:.2f}$)")
    ax.legend(loc="upper left", fontsize=7.2, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (c) Cutoff Dependence of alpha_d and e-only/ion-coupled ratio
    ax = axs[2]
    etas = [0.05, 0.10, 0.15, 0.20]
    ad_flux = [fits["flux_cutoffs"][f"eta_{e:.2f}"]["M2"]["alpha_de"] for e in etas]
    ad_lo   = [fits["flux_cutoffs"][f"eta_{e:.2f}"]["M2"]["alpha_de_ci95"][0] for e in etas]
    ad_hi   = [fits["flux_cutoffs"][f"eta_{e:.2f}"]["M2"]["alpha_de_ci95"][1] for e in etas]
    eo_flux = [fits["flux_cutoffs"][f"eta_{e:.2f}"]["ratio_B1_eonly_over_ioncp"] for e in etas]
    ax.errorbar(etas, ad_flux, yerr=[np.array(ad_flux) - np.array(ad_lo), np.array(ad_hi) - np.array(ad_flux)],
                fmt="ro-", ms=6.5, capsize=3, label=r"Multiplicity $\alpha_d(\eta_\psi)$ (95% CI)")
    ax.plot(etas, eo_flux, "bs--", ms=6.5, label=r"Ratio $\dot{n}_{\rm e-only}/\dot{n}_{\rm ion-cpl}$ (B1)")
    ax.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax.axhline(1.0, color="b", ls=":", lw=0.9, alpha=0.6)
    ax.set_xlabel(r"Flux-Proxy Cutoff $\eta_\psi = \Delta\psi_{\min} / (b_{\rm rms}\lambda_c)$")
    ax.set_ylabel(r"Exponent $\alpha_d$  /  Track-Rate Ratio")
    ax.set_title(r"(c) Cutoff Dependence vs. Flux Proxy $\eta_\psi$")
    ax.legend(loc="upper right", fontsize=7.5, frameon=True)
    ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_scaling_collapse.png"), dpi=160)
    plt.close()

    # =========================================================================
    # Fig 3: Electron-Only <-> Ion-Coupled Regime Transition (KREHM & Finite-Beta HALL4)
    # =========================================================================
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.1))
    b1_keys = ["B1_ri0.44", "B1_ri0.22", "B1_ri0.11", "B1_ri0.055", "B1_ri0.0275", "B1_ri0.014"]
    b1 = [rows[k] for k in b1_keys if k in rows]
    xr = [r["lc_over_rhostar"] for r in b1]
    c_keys = ["C_hall4_b0.05", "C_hall4_b0.20", "C_hall4_b0.50", "C_hall4_b1.00", "C_hall4_b2.00", "C_hall4_b5.00"]
    c_rows = [rows[k] for k in c_keys if k in rows]
    xc = [r["lc_over_rhostar"] for r in c_rows]

    ax = axs[0]
    ax.semilogx(xr, [r["chi_ion"] for r in b1], "ro-", ms=6.5, label=r"KREHM ($\rho_*=\rho_i$)")
    ax.semilogx(xc, [r["chi_ion"] for r in c_rows], "bs--", ms=6.5, label=r"HALL4 ($\rho_*=\sqrt{\frac{\beta}{2+\beta}}d_i$)")
    ax.axhline(0.5, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"$\lambda_c / \rho_*$")
    ax.set_ylabel(r"Ion Outflow Coupling $\chi_{\rm ion} = |u_{i,\rm out}|/|u_{e,\rm out}|$")
    ax.set_title("(a) Electron-Only to Ion-Coupled Transition")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    ax = axs[1]
    ax.loglog(xr, [r["R_loc"] for r in b1], "ro-", ms=6.5, label="KREHM (B1)")
    ax.loglog(xc, [r["R_loc"] for r in c_rows], "bs--", ms=6.5, label="HALL4 (C)")
    xg = np.geomspace(0.45, 14.0, 50)
    ax.loglog(xg, 0.40 * np.sqrt(1.0 + (2.0 / xg)**2), "k:", lw=1.5, label=r"$0.40\sqrt{1 + (2.0\,\rho_*/\lambda_c)^2}$")
    ax.set_xlabel(r"$\lambda_c / \rho_*$")
    ax.set_ylabel(r"Median Full-$E_z$ Ratio $R_{\rm loc} = |E_z| / b_{\rm up}^2$")
    ax.set_title(r"(b) Local Full-$|E_z|/b_{\rm up}^2$ Surge")
    ax.legend(loc="upper right", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (c) Expanded-Mask Drop vs. Cumulative Active-Time & Flux-Proxy Cutoff Comparison on B1
    ax = axs[2]
    nd05 = np.array([r["n_dot_dpsi05"] for r in b1])
    nt04 = np.array([r["n_dot_T04"] for r in b1])
    nt09 = np.array([r["n_dot_T09"] for r in b1])
    fa   = np.array([r["f_area"] for r in b1])
    tl   = np.array([r["tau_dpsi05"] for r in b1])
    ax.semilogx(xr, nd05 / nd05[-1], "ro-", ms=6.0, label=r"$\dot{n}_{\rm rec}(\Delta\psi\geq 0.05\,b\lambda_c)$")
    ax.semilogx(xr, nt04 / nt04[-1], "m^--", ms=5.5, label=r"$\dot{n}_{\rm rec}(\tau_{\rm act}\geq 0.04)$")
    ax.semilogx(xr, nt09 / nt09[-1], "cD:", ms=5.5, label=r"$\dot{n}_{\rm rec}(\tau_{\rm act}\geq 0.09)$")
    ax.semilogx(xr, fa / fa[-1], "bs--", ms=6.0, label=r"Expanded-mask area $f_{\rm area}$")
    ax.semilogx(xr, tl / tl[-1], "g+-", ms=6.5, label=r"Cum. track active time $\tau_{\rm act}$")
    ax.axhline(1.0, color="gray", lw=0.8, ls="-.")
    ax.set_xlabel(r"Driving Scale Ratio $\lambda_c / \rho_i$")
    ax.set_ylabel("Ratio to Ion-Coupled Limit")
    ax.set_title("(c) Expanded-Mask Drop vs. Track Activations")
    ax.legend(loc="upper right", fontsize=7.0, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_regime_transition.png"), dpi=160)
    plt.close()

    # =========================================================================
    # Fig 4: Exact Aluie Cross-Scale Transfer Feedback (R_rec vs R_bulk)
    # =========================================================================
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.2))
    aluie_map = camp.get("aluie_profiles", {})

    ax = axs[0]
    for key, col, lbl in [("B1_ri0.44", "r", r"e-only ($\lambda_c/\rho_i=0.48$)"), ("B1_ri0.014", "b", r"ion-coupled ($\lambda_c/\rho_i=13.8$)")]:
        if key not in aluie_map: continue
        sc = aluie_map[key]["scales"]
        ks = [s["k_l"] for s in sc]
        pt = np.array([s["Pi_tot"] for s in sc])
        pr = np.array([s["Pi_tot_rec"] for s in sc])
        norm = max(np.max(pt), 1e-12)
        ax.semilogx(ks, pt / norm, f"{col}-", lw=2.0, label=rf"$\Pi_{{\rm tot}}/\Pi_{{\max}}$ {lbl}")
        ax.semilogx(ks, pr / norm, f"{col}--", lw=1.8, label=rf"$\Pi_{{\rm rec}}/\Pi_{{\max}}$ {lbl}")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(4.5, color="gray", ls=":", lw=1.0)
    ax.set_ylim(-0.12, 1.32)
    ax.set_xlabel(r"Filter Wavenumber $k_\ell$")
    ax.set_ylabel(r"Normalized Energy Flux $\Pi / \Pi_{\max}$")
    ax.set_title(r"(a) Total vs. Expanded-Mask ($\mathcal{R}_{\rm rec}$) Flux")
    ax.legend(loc="upper left", fontsize=7.3, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    ax = axs[1]
    for key, col, lbl in [("B1_ri0.44", "r", r"e-only ($\lambda_c/\rho_i=0.48$)"), ("B1_ri0.014", "b", r"ion-coupled ($\lambda_c/\rho_i=13.8$)")]:
        if key not in aluie_map: continue
        sc = aluie_map[key]["scales"]
        ks = [s["k_l"] for s in sc]
        pb = np.array([s["Pi_B"] for s in sc]) * 1e3
        ph = np.array([s["Pi_B_hall"] for s in sc]) * 1e3
        ax.semilogx(ks, pb, f"{col}-", lw=2.0, label=rf"$\Pi_B$ {lbl}")
        ax.semilogx(ks, ph, f"{col}:", lw=1.8, label=rf"$\Pi_{{\rm Hall}}$ {lbl}")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(4.5, color="gray", ls=":", lw=1.0)
    ax.set_ylim(-0.85, 4.9)
    ax.set_xlabel(r"Filter Wavenumber $k_\ell$")
    ax.set_ylabel(r"Magnetic Flux ($\times 10^{-3}$)")
    ax.set_title(r"(b) Magnetic & Hall Dual Cascade ($\Pi_B, \Pi_{\rm Hall}$)")
    ax.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    ax = axs[2]
    ax.semilogx(xr, [100.0 * r["subion_Pi_rec_frac"] for r in b1], "ro-", ms=6.5, label=r"$\Pi_{\rm rec}/\Pi_{\rm tot}$ at $k_\ell\approx 1.7/d_e$ (%)")
    ax.semilogx(xr, [100.0 * r["diss_hyp_rec"] for r in b1], "bs--", ms=6.5, label=r"Magnetic hyperdissipation in $\mathcal{R}_{\rm rec}$ (%)")
    ax.semilogx(xr, [100.0 * r["diss_J2_rec"] for r in b1], "g^:", ms=6.0, label=r"$J_z^2$ in $\mathcal{R}_{\rm rec}$ (%)")
    ax.semilogx(xr, [100.0 * r["f_area"] for r in b1], "k.-", ms=5.5, label=r"Expanded-mask area $f_{\rm area}$ (%)")
    ax.set_xlabel(r"Driving Scale Ratio $\lambda_c / \rho_i$")
    ax.set_ylabel("Percentage of Global Total (%)")
    ax.set_ylim(0, 74)
    ax.set_title(r"(c) Expanded-Mask Concentration ($7$–$12\times$)")
    ax.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig4_aluie_feedback.png"), dpi=160)
    plt.close()


if __name__ == "__main__":
    main()
