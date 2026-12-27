#!/usr/bin/env python3
"""
make_figures.py - Generates 4 clean publication-grade figures for PC-006655
from submission/PC-006655/data/campaign_summary.json and validation_summary.json.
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
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "lines.linewidth": 1.8,
    "figure.dpi": 160,
})

def main():
    camp = json.load(open(os.path.join(DATA_DIR, "campaign_summary.json")))
    val  = json.load(open(os.path.join(DATA_DIR, "validation_summary.json")))
    rows = {r["key"]: r for r in camp["rows"]}

    # =========================================================================
    # Fig 1: Pre-production exact validations (V1, V2, V3a, V3b)
    # =========================================================================
    fig, axs = plt.subplots(2, 2, figsize=(10.2, 7.6))

    # (a) V1 Linear KAW Dispersion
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

    # (b) V2 Inviscid Conservation + RK4 order
    ax = axs[0, 1]
    dts = [0.016, 0.008, 0.004, 0.002]
    kw = [val["V2_conservation"]["KREHM"]["runs"][str(d)]["dW_rel"] for d in dts]
    ka = [val["V2_conservation"]["KREHM"]["runs"][str(d)]["dAg_rel"] for d in dts]
    hw = [max(val["V2_conservation"]["HALL4"]["runs"][str(d)]["dW_rel"], 1e-15) for d in dts]
    ax.loglog(dts, kw, "ro-", label=r"KREHM $|\Delta W|/W_0$ (order 4.6)")
    ax.loglog(dts, ka, "g^--", label=r"KREHM $|\Delta A_g|/A_{g0}$")
    ax.loglog(dts[:-1], hw[:-1], "bs-", label=r"HALL4 $|\Delta W|/W_0$ (order 5.0)")
    ref_x = np.array([0.002, 0.016])
    ax.loglog(ref_x, 2e-8 * (ref_x / 0.016)**4.5, "k:", label=r"$\propto \Delta t^{4.5}$ reference")
    ax.set_xlabel(r"Timestep $\Delta t$")
    ax.set_ylabel("Relative Invariant Error")
    ax.set_title("(b) V2: Exact Inviscid Conservation & RK4 Order")
    ax.legend(loc="lower right", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (c) V3a Exact Collisionless Tearing Growth Rate
    ax = axs[1, 0]
    vt = val["V3_tearing"]
    ris = [x["rho_i"] for x in vt]
    ax.plot(ris, [x["gamma_exact"] for x in vt], "k-", lw=2, label="Exact 1D Fourier-Galerkin eigenvalue")
    ax.plot(ris, [x["gamma_num"] for x in vt], "ro", ms=7, label="2D nonlinear solver (err $7\\times 10^{-5}$–$2\\times 10^{-3}$)")
    ax.set_xlabel(r"Ion gyroradius $\rho_i$ ($k_0=2, k_y=1$)")
    ax.set_ylabel(r"Tearing growth rate $\gamma_{\rm tear}$")
    ax.set_title("(c) V3a: Collisionless Tearing Eigenvalue Check")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(alpha=0.3)

    # (d) V3b Finite-beta Coalescence Validation (Liu+2025 SM Eq. 3)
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
    # Fig 2: Universal Scaling Collapse + Orthogonal Axes + Static vs Dynamical Reversal
    # =========================================================================
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 4.2))

    # (a) Universal Collapse across all forced KREHM + HALL4 runs
    ax = axs[0]
    fit = camp["scaling_fit"]["M2_theory_plus_de_3param"]
    C0, cr, ad = fit["C0"], fit["c_rho"], fit["alpha_de"]
    groups = [
        ("B1_", "ro", r"KREHM $\rho_i$ scan (B1)"),
        ("B2_", "gs", r"KREHM $\lambda_c$ scan (B2)"),
        ("B3fix_", "cP", r"KREHM $b_{\rm rms}$ fixed-$\nu$ (B3f)"),
        ("B4_", "yD", r"KREHM $d_e$ scan (B4)"),
        ("C_hall4_", "b*", r"HALL4 $\beta$ scan (C)"),
        ("B3_", "m^", r"Rescaling check (B3, excl.)"),
    ]
    all_x, all_y = [], []
    for pref, fmt, lbl in groups:
        sub = [r for k, r in rows.items() if k.startswith(pref) and r["n_dot"] > 0]
        if not sub: continue
        xp = [C0 * (r["b_rms"] / r["lc"]**3) * math.sqrt(1.0 + (cr * r["rho_star"] / r["lc"])**2) * (r["lc"] / r["d_e"])**ad for r in sub]
        yp = [r["n_dot"] for r in sub]
        ye = [r["n_dot_se"] for r in sub]
        mfc = "none" if pref == "B3_" else None
        ax.errorbar(xp, yp, yerr=ye, fmt=fmt, ms=6.5, mfc=mfc, capsize=2.5, label=lbl)
        all_x.extend(xp); all_y.extend(yp)
    lo, hi = min(all_x + all_y) * 0.7, max(all_x + all_y) * 1.4
    ax.loglog([lo, hi], [lo, hi], "k--", lw=1.4, label=rf"1:1 ($N=19, R^2_{{\log}}={fit['R2_log']:.3f}$)")
    ax.set_xlabel(r"Predicted $\dot{n}_{\rm rec}^{\rm M2}$")
    ax.set_ylabel(r"Measured Birth Rate $\dot{n}_{\rm rec}$")
    ax.set_title("(a) Universal Collapse (KREHM + HALL4)")
    ax.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (b) Static Count vs Dynamical Birth Rate Sign Reversal across B1
    ax = axs[1]
    b1_keys = ["B1_ri0.44", "B1_ri0.22", "B1_ri0.11", "B1_ri0.055", "B1_ri0.0275", "B1_ri0.014"]
    b1 = [rows[k] for k in b1_keys if k in rows]
    xr = [r["lc_over_rhostar"] for r in b1]
    nd = np.array([r["n_dot"] for r in b1])
    na = np.array([r["n_active"] for r in b1])
    tl = np.array([r["tau_life"] for r in b1])
    ax.semilogx(xr, nd / nd[-1], "ro-", ms=6.5, label=r"Dynamical birth rate $\dot{n}_{\rm rec} / \dot{n}_{\rm MHD}$")
    ax.semilogx(xr, na / na[-1], "bs--", ms=6.5, label=r"Static snapshot density $n_{\rm active} / n_{\rm MHD}$")
    ax.semilogx(xr, tl / tl[-1], "g^:", ms=6.0, label=r"Sheet lifetime $\tau_{\rm life} / \tau_{\rm MHD}$")
    ax.axhline(1.0, color="gray", lw=0.8, ls="-.")
    ax.axvline(1.0, color="k", lw=0.8, ls=":")
    ax.set_xlabel(r"Driving Scale Ratio $\lambda_c / \rho_i$")
    ax.set_ylabel("Ratio to Ion-Coupled Limit")
    ax.set_title("(b) Static vs. Dynamical Sign Reversal")
    ax.legend(loc="lower right", fontsize=8, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (c) Scale separation d_e scaling (B4) normalized by dispersive clock
    ax = axs[2]
    b4 = [rows[k] for k in ["B4_de0.060", "B1_ri0.22", "B4_de0.018"] if k in rows]
    x4 = np.array([r["lc"] / r["d_e"] for r in b4])
    y4 = np.array([r["n_dot"] / ((r["b_rms"] / r["lc"]**3) * math.sqrt(1.0 + (cr * r["rho_star"] / r["lc"])**2)) for r in b4])
    sl4 = np.polyfit(np.log(x4), np.log(y4), 1)[0]
    ax.loglog(x4, y4, "ro-", ms=7, label=rf"B4 ($d_e$ scan): slope $\alpha_d = {sl4:.2f}$")
    xf = np.linspace(min(x4)*0.85, max(x4)*1.15, 30)
    ax.loglog(xf, y4[1] * (xf / x4[1])**ad, "k--", label=rf"Global M2 fit $\propto (\lambda_c/d_e)^{{{ad:.2f}}}$")
    ax.set_xlabel(r"Scale Separation $\lambda_c / d_e$")
    ax.set_ylabel(r"Multiplicity $\dot{n}_{\rm rec}\lambda_c^3 / [b_{\rm rms}\sqrt{1+(c_\rho\rho_i/\lambda_c)^2}]$")
    ax.set_title(r"(c) Multiplicity Scaling vs. $\lambda_c / d_e$")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_scaling_collapse.png"), dpi=160)
    plt.close()

    # =========================================================================
    # Fig 3: Electron-Only <-> Ion-Coupled Regime Transition (KREHM & Finite-Beta HALL4)
    # =========================================================================
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 4.1))
    c_keys = ["C_hall4_b0.05", "C_hall4_b0.20", "C_hall4_b0.50", "C_hall4_b1.00", "C_hall4_b2.00", "C_hall4_b5.00"]
    c_rows = [rows[k] for k in c_keys if k in rows]
    xc = [r["lc_over_rhostar"] for r in c_rows]

    # (a) Ion outflow decoupling chi_ion
    ax = axs[0]
    ax.semilogx(xr, [r["chi_ion"] for r in b1], "ro-", ms=6.5, label=r"KREHM ($\rho_*=\rho_i$)")
    ax.semilogx(xc, [r["chi_ion"] for r in c_rows], "bs--", ms=6.5, label=r"HALL4 ($\rho_*=\sqrt{\frac{\beta}{2+\beta}}d_i$)")
    ax.axhline(0.5, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"$\lambda_c / \rho_*$")
    ax.set_ylabel(r"Ion Outflow Coupling $\chi_{\rm ion} = |u_{i,\rm out}|/|u_{e,\rm out}|$")
    ax.set_title("(a) Electron-Only to Ion-Coupled Transition")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (b) Local Reconnection Rate R_loc
    ax = axs[1]
    ax.loglog(xr, [r["R_loc"] for r in b1], "ro-", ms=6.5, label="KREHM (B1)")
    ax.loglog(xc, [r["R_loc"] for r in c_rows], "bs--", ms=6.5, label="HALL4 (C)")
    xg = np.geomspace(0.45, 14.0, 50)
    ax.loglog(xg, 0.46 * np.sqrt(1.0 + (1.45 / xg)**2), "k:", lw=1.5, label=r"$0.46\sqrt{1 + (1.45\rho_*/\lambda_c)^2}$")
    ax.set_xlabel(r"$\lambda_c / \rho_*$")
    ax.set_ylabel(r"Median Local Rate $R_{\rm loc} = |E_z^{\rm rec}| / b_{\rm up}^2$")
    ax.set_title("(b) Turbulent Reconnection Rate Surge")
    ax.legend(loc="upper right", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (c) Finite-beta HALL4 transition directly vs beta
    ax = axs[2]
    betas = [r["beta"] for r in c_rows]
    ax.semilogx(betas, [r["chi_ion"] for r in c_rows], "bs-", ms=6.5, label=r"$\chi_{\rm ion}$")
    ax.semilogx(betas, [r["R_loc"] for r in c_rows], "ro--", ms=6.5, label=r"$R_{\rm loc}$")
    ax.semilogx(betas, [10.0 * r["f_area"] for r in c_rows], "g^:", ms=6.0, label=r"$10 \times f_{\rm area}$")
    ax.set_xlabel(r"Plasma $\beta = \beta_i + \beta_e$ (fixed $\lambda_c / d_i \approx 0.67$)")
    ax.set_ylabel("Regime Observable")
    ax.set_title(r"(c) $\beta$-Controlled Regime Shift (HALL4)")
    ax.legend(loc="center right", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_regime_transition.png"), dpi=160)
    plt.close()

    # =========================================================================
    # Fig 4: Exact Aluie Cross-Scale Transfer Feedback (R_rec vs R_bulk)
    # =========================================================================
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.2))
    aluie_map = camp.get("aluie_profiles", {})

    # (a) Electron-only (B1_ri0.44) vs Ion-coupled (B1_ri0.014) total & sheet-conditioned transfer
    ax = axs[0]
    for key, col, lbl in [("B1_ri0.44", "r", r"e-only ($\lambda_c/\rho_i=0.48$)"), ("B1_ri0.014", "b", r"ion-coupled ($\lambda_c/\rho_i=13.7$)")]:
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
    ax.set_title("(a) Total vs. Sheet-Conditioned Flux")
    ax.legend(loc="upper left", fontsize=7.3, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (b) Magnetic dual cascade Pi_B & Pi_Hall (showing inverse transfer surge & spatially separated dual sign at k_f)
    ax = axs[1]
    for key, col, lbl in [("B1_ri0.44", "r", r"e-only ($\lambda_c/\rho_i=0.48$)"), ("B1_ri0.014", "b", r"ion-coupled ($\lambda_c/\rho_i=13.7$)")]:
        if key not in aluie_map: continue
        sc = aluie_map[key]["scales"]
        ks = [s["k_l"] for s in sc]
        pb = np.array([s["Pi_B"] for s in sc]) * 1e3
        ph = np.array([s["Pi_B_hall"] for s in sc]) * 1e3
        ax.semilogx(ks, pb, f"{col}-", lw=2.0, label=rf"$\Pi_B$ {lbl}")
        ax.semilogx(ks, ph, f"{col}:", lw=1.8, label=rf"$\Pi_{{\rm Hall}}$ {lbl}")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(4.5, color="gray", ls=":", lw=1.0)
    ax.set_ylim(-0.65, 4.6)
    ax.set_xlabel(r"Filter Wavenumber $k_\ell$")
    ax.set_ylabel(r"Magnetic Flux ($\times 10^{-3}$)")
    ax.set_title(r"(b) Magnetic & Hall Dual Cascade ($\Pi_B, \Pi_{\rm Hall}$)")
    ax.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # (c) Concentration Factor & Dissipation Fraction across B1
    ax = axs[2]
    f_pi_sub = []
    conc_sub = []
    for r in b1:
        k_key = r["key"]
        if k_key in aluie_map:
            sc = aluie_map[k_key]["scales"]
            s_hi = sc[-2] # k ~ 55 (d_e scale)
            frac = s_hi["Pi_tot_rec"] / max(abs(s_hi["Pi_tot"]), 1e-30)
            f_pi_sub.append(100.0 * frac)
            conc_sub.append(frac / max(r["f_area"], 1e-12))
        else:
            f_pi_sub.append(100.0 * r["fwd_Pi_rec_frac"])
            conc_sub.append(r["fwd_conc"])
    ax.semilogx(xr, f_pi_sub, "ro-", ms=6.5, label=r"$\Pi_{\rm rec}/\Pi_{\rm tot}$ at $k_\ell\approx 1.7/d_e$ (%)")
    ax.semilogx(xr, [100.0 * r["diss_hyp_rec"] for r in b1], "bs--", ms=6.5, label=r"Hyper-dissipation in $\mathcal{R}_{\rm rec}$ (%)")
    ax.semilogx(xr, [100.0 * r["diss_J2_rec"] for r in b1], "g^:", ms=6.0, label=r"$J_z^2$ in $\mathcal{R}_{\rm rec}$ (%)")
    ax.semilogx(xr, [100.0 * r["f_area"] for r in b1], "k.-", ms=5.5, label=r"Active area fraction $f_{\rm area}$ (%)")
    ax.set_xlabel(r"Driving Scale Ratio $\lambda_c / \rho_i$")
    ax.set_ylabel("Percentage of Global Total (%)")
    ax.set_title("c) Cascade & Dissipation Concentration (8–10×)".replace("c)", "(c)"))
    ax.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig4_aluie_feedback.png"), dpi=160)
    plt.close()

if __name__ == "__main__":
    main()
