#!/usr/bin/env python3
"""Generate publication figures for PC-003144 (Alcator C-Mod Ca18+ impurity transport)."""
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import impurity_pinch as ip

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
RES = os.path.join(ROOT, "results")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(FIGS, exist_ok=True)


def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    out = {}
    for k in rows[0]:
        if k in ("mode", "case", "species"):
            out[k] = [r[k] for r in rows]
        else:
            out[k] = np.array([float(r[k]) for r in rows], dtype=np.float64)
    return out


def main():
    f9 = load_csv(os.path.join(DATA, "cmod_1101014019_fig9.csv"))
    f6p = ip.load_csv("cmod_fig6_profiles.csv")
    f6g = ip.load_csv("cmod_fig6_gradients.csv")
    meta = json.load(open(os.path.join(DATA, "extraction_meta.json")))
    rad = load_csv(os.path.join(RES, "eda_h_radial_scan.csv"))
    f11 = load_csv(os.path.join(RES, "fig11_benchmark.csv"))
    zs = load_csv(os.path.join(RES, "z_scaling_rho045.csv"))
    br = load_csv(os.path.join(RES, "broadened_test_rho045.csv"))
    nu_s = load_csv(os.path.join(RES, "nu_transition_rho045.csv"))
    summ = json.load(open(os.path.join(RES, "summary.json")))
    npz = np.load(os.path.join(RES, "phase_diagrams.npz"))

    # ------------------------------------------------------------------
    # Fig 1: C-Mod EDA H-mode #1101014019 Rv/D(rho_p) + Fig. 10 Ca profile
    # ------------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(12.2, 4.5))
    ax = axs[0]
    ax.fill_between(f9["rho_p"], f9["Rv_D_q10"], f9["Rv_D_q90"], color="green", alpha=0.14, label="Expt 10–90%")
    ax.fill_between(f9["rho_p"], f9["Rv_D_q25"], f9["Rv_D_q75"], color="green", alpha=0.30, label="Expt IQR (25–75%)")
    ax.plot(f9["rho_p"], f9["Rv_D_expt"], "g-", lw=2.2, label="Expt median (#1101014019)")
    ax.plot(f9["rho_p"], f9["Rv_D_NEO"], "b--", lw=1.4, label="NEO (Sciortino 2021)")
    ax.plot(f9["rho_p"], f9["Rv_D_TGLF"], "r--", lw=1.6, label="TGLF SAT-1 (Sciortino 2021)")
    cg = meta["fig9_cgyro"]["Rv_D"]
    ax.plot(cg["rho_p"], cg["val"], "*", color="gold", mec="k", ms=12, zorder=6, label="CGYRO (Fig. 9)")
    ax.plot(rad["rho_p"], rad["Rv_sym"], "ko-", ms=4, lw=1.5, label="This work: sym ITG (raw $\\gamma$)")
    ax.plot(rad["rho_p"], rad["Rv_icrf_12"], "m^--", ms=4.5, lw=1.4, label="This work: ICRF ($f_H=0.05,\\alpha_T=12$)")
    ax.axhline(0, color="gray", lw=0.7, ls=":")
    ax.axvline(0.20, color="magenta", lw=0.9, ls="--", alpha=0.6)
    ax.text(0.21, 3.8, "Sawtooth\ninv.", fontsize=7, color="magenta")
    ax.set_xlim(0.20, 0.85); ax.set_ylim(-14.0, 4.8)
    ax.annotate("$\\rho_p\\!=\\!0.35$: $-27.2$\n($\\gamma\\!=\\!0.01$ pole)", xy=(0.34, -13.85), xytext=(0.208, -11.4),
                fontsize=6.5, color="k", va="bottom",
                arrowprops=dict(arrowstyle="->", color="k", lw=0.7))
    ax.set_xlabel("$\\rho_p$"); ax.set_ylabel("$R V_Z / D_Z \\; (= -R/L_{n_Z})$")
    ax.set_title("(a) C-Mod EDA H-mode #1101014019 ($\\mathrm{Ca}^{18+}$)")
    ax.legend(fontsize=6.8, loc="lower right", ncol=2); ax.grid(True, alpha=0.25)

    ax = axs[1]
    rh = npz["rh_int"]
    ax.plot(rh, npz["nZ_fig10"], "k-", lw=2.2, label="Fig. 10 total Ca (Sciortino 2021)")
    ax.plot(rh, npz["nZ_expt_int"], "g--", lw=2.0, label="Integrated expt $R V_Z / D_Z$")
    ax.plot(rh, npz["nZ_tglf_int"], "r--", lw=1.6, label="Integrated TGLF SAT-1")
    ax.plot(rh, npz["nZ_sym_int"], "bo-", ms=4, lw=1.5, label="Integrated sym ITG (this work)")
    ax.plot(rh, npz["nZ_icrf12_int"], "m^:", ms=4.5, lw=1.5, label="Integrated ICRF ($f_H\\!=\\!0.05, \\alpha_T\\!=\\!12$)")
    ax.set_xlabel("$\\rho_p$"); ax.set_ylabel("Total Ca density $n_Z$ (A.U., anchored at $\\rho_p=0.35$)")
    ax.set_title("(b) Implied radial profile vs. Fig. 10 (+8.4% hollow)")
    ax.set_xlim(0.29, 0.76); ax.set_ylim(0.65, 1.80)
    ax.legend(fontsize=7.3, loc="lower left"); ax.grid(True, alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig1_cmod_fig9_fig10.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 2: Fig. 11 3-shot benchmark + Broadened ablation + Z-scaling
    # ------------------------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.5))
    ax = axs[0]
    x = np.arange(3)
    lbls = ["I-mode\n$\\nu_{\\rm eff}=0.90$", "L-mode\n$\\nu_{\\rm eff}=1.50$", "EDA H-mode\n$\\nu_{\\rm eff}=1.90$"]
    ax.errorbar(x + 0.18, f11["expt_Rv_D"],
                yerr=[f11["expt_Rv_D"] - f11["expt_lo"], f11["expt_hi"] - f11["expt_Rv_D"]],
                fmt="kx", ms=8, mew=2, capsize=4, label="Expt $\\pm$ IQR (Fig. 11)")
    ax.plot(x + 0.06, f11["cgyro_Rv_tot_D"], "*", color="gold", mec="k", ms=12, label="CGYRO $Rv_{\\rm tot}/D$")
    ax.plot(x + 0.06, f11["cgyro_Rv_T_D"], "o", color="C1", ms=6, label="CGYRO $Rv_T/D$")
    ax.plot(x + 0.06, f11["cgyro_Rv_p_D"], "s", color="C1", ms=6, label="CGYRO $Rv_p/D$")
    ax.plot(x - 0.12, f11["Rv_tot_D"], "^", color="C0", ms=8, label="Model $Rv_{\\rm tot}/D$ ($k_y\\rho_s\\!=\\!0.4$)")
    ax.plot(x - 0.12, f11["Rv_T_D"], "o", color="C0", mfc="none", ms=7, label="Model $Rv_T/D$")
    ax.plot(x - 0.12, f11["Rv_p_D"], "s", color="C0", mfc="none", ms=7, label="Model $Rv_p/D$")
    ax.axhline(0, color="gray", lw=0.7, ls=":")
    ax.set_xticks(x); ax.set_xticklabels(lbls, fontsize=8.5)
    ax.set_ylim(-4.6, 2.3)
    ax.set_ylabel("$R V_Z / D_Z$ at $r/a=0.60$")
    ax.set_title("(a) Fig. 11: 3 C-Mod discharges")
    ax.legend(fontsize=6.4, loc="upper center", ncol=2); ax.grid(True, alpha=0.25)

    ax = axs[1]
    sel = [0, 1, 2, 3, 7, 8, 9, 10]
    y_lbl = [
        "Sym ITG", "ICRF on-ax (5%,10)", "ICRF LFS (5%,10)", "ICRF on-ax (5%,15)",
        "ICRF LFS (15%,15)", "Sin $e\\phi/T_e$=0.06", "Sin $e\\phi/T_e$=0.085", "Sym TEM"
    ]
    vals = [br["Rv_tot_D"][i] for i in sel]
    cols = ["C0", "C4", "C2", "C4", "C2", "C3", "C3", "C1"]
    yp = np.arange(len(sel))
    ax.barh(yp, vals, color=cols, alpha=0.85, edgecolor="k", lw=0.5)
    ax.axvline(1.71, color="g", ls="--", lw=1.8, label="Expt +1.71 ($\\rho_p=0.45$)")
    ax.axvline(-6.66, color="r", ls=":", lw=1.4, label="TGLF -6.66")
    ax.axvline(0, color="gray", lw=0.7)
    ax.set_yticks(yp); ax.set_yticklabels(y_lbl, fontsize=7.6)
    ax.set_xlabel("$R V_Z / D_Z$ (broadened $\\omega = \\pm 0.4 + 0.2i$)")
    ax.set_title("(b) Controlled mechanism test ($\\rho_p=0.45$)")
    ax.legend(fontsize=6.8, loc="lower right"); ax.grid(True, alpha=0.25, axis="x")

    ax = axs[2]
    xz = np.arange(len(zs["species"]))
    w_b = 0.36
    ax.bar(xz - w_b/2, zs["sym_tot"], width=w_b, color="C0", alpha=0.85, edgecolor="k", lw=0.4, label="Symmetric ITG")
    ax.bar(xz + w_b/2, zs["icrf_tot"], width=w_b, color="C4", alpha=0.85, edgecolor="k", lw=0.4, label="ICRF on-axis (5%, $\\alpha_T=10$)")
    for i, d in enumerate(zs["dRv_icrf"]):
        ax.text(i, max(zs["icrf_tot"][i], zs["sym_tot"][i]) + 0.4, f"{d:+.2f}", ha="center", fontsize=6.5, color="purple")
    ax.axhline(1.71, color="g", ls="--", lw=1.4, label="Expt Ca$^{18+}$ (+1.71)")
    ax.axhline(0, color="gray", lw=0.7)
    ax.set_xticks(xz); ax.set_xticklabels(zs["species"], fontsize=8.0, rotation=20)
    ax.set_ylim(-14.8, 2.6)
    ax.set_ylabel("$R V_Z / D_Z$ (raw eigenmode, $\\rho_p=0.45$)")
    ax.set_title("(c) Charge-state scaling (labels: $\\Delta_{\\rm ICRF}$)")
    ax.legend(fontsize=6.8, loc="lower left"); ax.grid(True, alpha=0.25, axis="y")
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig2_fig11_ablation_z.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 3: Kazakov phi_E(theta) geometry, (s, ephi/Te) phase diagram, nu_ei TEM transition
    # ------------------------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.4))
    th_p = np.linspace(-np.pi, np.pi, 241)
    eps45 = 0.865 * 0.45 * ip.A_CMOD / ip.R0_CMOD
    ep_on, _, _, _ = ip.compute_icrf_potential(th_p, eps=eps45, f_H=0.05, alpha_T=10.0, Bc_over_B0=1.0, Ti_over_Te=0.80, Zeff=2.2)
    ep_lfs, _, _, _ = ip.compute_icrf_potential(th_p, eps=eps45, f_H=0.05, alpha_T=10.0, r_c_over_r=1.05, Ti_over_Te=0.80, Zeff=2.2)
    ep_sin = 0.0071 * np.cos(th_p)
    ax = axs[0]
    ax.plot(th_p / np.pi, ep_on * 1e3, "C4-", lw=2.0, label="On-axis $B_c=B_0$ (twin peaks)")
    ax.plot(th_p / np.pi, ep_lfs * 1e3, "C2-", lw=2.0, label="LFS-tangent $r_c/r=1.05$")
    ax.plot(th_p / np.pi, ep_sin * 1e3, "k:", lw=1.4, label="Sinusoidal $7.1\\times 10^{-3}\\cos\\theta$")
    ax.axhline(0, color="gray", lw=0.6)
    ax.set_xlabel("Poloidal angle $\\theta / \\pi$ (0 = LFS, $\\pm 1$ = HFS)")
    ax.set_ylabel("$e\\varphi_E / T_e$ ($\\times 10^{-3}$)")
    ax.set_title("(a) Exact Kazakov potential ($f_H\\!=\\!0.05, \\alpha_T\\!=\\!10$)")
    ax.legend(fontsize=7.2, loc="lower center"); ax.grid(True, alpha=0.25)

    # Panel (b): LFS-tangent f_H scan + sinusoidal req! (super clear physics!)
    ax = axs[1]
    th_b = np.linspace(-3*np.pi, 3*np.pi, 101)
    phi_b = np.exp(-0.8 * th_b**2)
    q45 = 0.95 + 4.4 * (0.865 * 0.45)**2.2
    s45 = 2.2 * 4.4 * (0.865 * 0.45)**2.2 / q45
    fH_arr = np.linspace(0.0, 0.22, 12)
    rv_lfs, rv_on = [], []
    for fh in fH_arr:
        e1, _, _, _ = ip.compute_icrf_potential(th_b, eps=eps45, f_H=float(fh), alpha_T=15.0, r_c_over_r=1.05, Zeff=1.5, Ti_over_Te=0.80)
        e2, _, _, _ = ip.compute_icrf_potential(th_b, eps=eps45, f_H=float(fh), alpha_T=15.0, Bc_over_B0=1.0, Zeff=1.5, Ti_over_Te=0.80)
        r1 = ip.solve_impurity_kinetic(th_b, phi_b, complex(-0.4, 0.2), 0.40, Z=18, A_mass=40, q=q45, s=s45, kappa=1.5, eps=eps45, Ti_over_Te=0.80, a_LTZ=1.27, ephi_Te=e1)
        r2 = ip.solve_impurity_kinetic(th_b, phi_b, complex(-0.4, 0.2), 0.40, Z=18, A_mass=40, q=q45, s=s45, kappa=1.5, eps=eps45, Ti_over_Te=0.80, a_LTZ=1.27, ephi_Te=e2)
        rv_lfs.append(r1["Rv_tot_D"]); rv_on.append(r2["Rv_tot_D"])
    ax.plot(fH_arr * 100, rv_lfs, "C2-o", ms=4.5, lw=2.0, label="LFS-tangent ($r_c/r=1.05, \\alpha_T=15$)")
    ax.plot(fH_arr * 100, rv_on, "C4-s", ms=4.5, lw=2.0, label="On-axis ($B_c=B_0, \\alpha_T=15$)")
    ax.axvline(5.0, color="C1", ls="--", lw=1.4, label="C-Mod $f_H \\approx 5\\%$")
    ax.axhline(1.71, color="g", ls="--", lw=1.6, label="Expt +1.71 ($\\rho_p=0.45$)")
    ax.axhline(0, color="gray", lw=0.6)
    ax.set_xlabel("H-minority fraction $f_H = n_{H0}/n_{e0}$ (%)")
    ax.set_ylabel("$R V_Z / D_Z$ ($\\mathrm{Ca}^{18+}, Z_{\\rm eff}=1.5$)")
    ax.set_title("(b) Minority fraction needed to reverse pinch")
    ax.legend(fontsize=6.9, loc="upper left"); ax.grid(True, alpha=0.25)

    ax = axs[2]
    ax.plot(nu_s["nu_ei_norm"], nu_s["Rv_tot_D"], "C0-o", ms=5, lw=2.0, label="$R V_Z / D_Z$ ($\\mathrm{Ca}^{18+}$)")
    ax.axvspan(0.0, 0.014, color="C1", alpha=0.14, label="TEM dominant ($\\omega_r > 0$)")
    ax.axhline(1.71, color="g", ls="--", lw=1.5, label="Expt +1.71")
    ax.axvline(0.179, color="r", ls=":", lw=1.5, label="C-Mod Brag. $\\nu_{ei}=0.18$")
    ax.axvline(0.235, color="k", ls="--", lw=1.2, label="GYRO $\\nu_{ei}=0.235$")
    ax.axhline(0, color="gray", lw=0.6)
    ax.set_xlabel("$\\nu_{ei} / (c_s / a)$ at $\\rho_p=0.45$")
    ax.set_ylabel("$R V_Z / D_Z$")
    ax.set_title("(c) ITG $\\to$ TEM flip vs. collisionality")
    ax.legend(fontsize=6.8, loc="center right"); ax.grid(True, alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig3_icrf_phase_and_potential.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 4: Convergence & Fig. 6 1-sigma LHS uncertainty
    # ------------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.2))
    ax = axs[0]
    c_nt = summ["convergence"]["N_theta"]
    c_q = summ["convergence"]["vel_quad"]
    # Also compute clean rho_p=0.694 raw N_theta curve
    c69 = ip.build_cmod_profile_cfg(f6p, f6g, "H", 0.694, 1.00, 4.4, 2.2)
    mkw = dict(R_over_a=ip.R0_CMOD/ip.A_CMOD, q=c69["q"], s=c69["s"], kappa=1.5, eps=c69["eps"],
               a_Lne=c69["a_Lne"], a_LTe=c69["a_LTe"], a_LTi=c69["a_LTi"], Ti_over_Te=c69["Ti_over_Te"],
               nu_ei_norm=c69["nu_ei_norm"], f_D=c69["f_D"])
    nth69 = [61, 81, 121, 161]
    rv69 = []
    for nth in nth69:
        bm = ip.solve_ballooning_itg_tem(ky_rhos=0.40, N_theta=nth, **mkw)
        r = ip.solve_impurity_kinetic(bm["theta"], bm["phi"], bm["omega"], 0.40, Z=18, A_mass=40,
                                      q=c69["q"], s=c69["s"], kappa=1.5, eps=c69["eps"], Ti_over_Te=c69["Ti_over_Te"], a_LTZ=c69["a_LTi"])
        rv69.append(r["Rv_tot_D"])
    ax.plot([x["N_theta"] for x in c_nt], [x["Rv_tot_D"] for x in c_nt], "C0-o", lw=1.8, label="$\\rho_p=0.45$ broadened ($N_\\theta$)")
    ax.plot(nth69, rv69, "C2-s", lw=1.8, label="$\\rho_p=0.694$ raw ($\\gamma=0.078$, $N_\\theta$)")
    ax.set_xlabel("Ballooning grid points $N_\\theta$"); ax.set_ylabel("$R V_Z / D_Z$")
    ax.set_title("(a) Grid convergence ($\\theta_{\\max}=3\\pi$)")
    ax.legend(fontsize=7.6); ax.grid(True, alpha=0.25)

    ax = axs[1]
    u45 = summ["uncertainty_lhs"]["rho_0.450"]
    u69 = summ["uncertainty_lhs"]["rho_0.694"]
    cats = ["$\\rho_p=0.45$\nsym", "$\\rho_p=0.45$\nICRF", "$\\rho_p=0.694$\nsym", "$\\rho_p=0.694$\nICRF"]
    meds = [u45["sym_p10_50_90"][1], u45["icrf_p10_50_90"][1], u69["sym_p10_50_90"][1], u69["icrf_p10_50_90"][1]]
    los = [meds[0]-u45["sym_p10_50_90"][0], meds[1]-u45["icrf_p10_50_90"][0], meds[2]-u69["sym_p10_50_90"][0], meds[3]-u69["icrf_p10_50_90"][0]]
    his = [u45["sym_p10_50_90"][2]-meds[0], u45["icrf_p10_50_90"][2]-meds[1], u69["sym_p10_50_90"][2]-meds[2], u69["icrf_p10_50_90"][2]-meds[3]]
    xp = np.arange(4)
    ax.errorbar(xp, meds, yerr=[los, his], fmt="o", color="C0", ecolor="C0", elinewidth=2.2, capsize=5, ms=7, label="LHS median [p10, p90] ($N=60$)")
    ax.plot([0.0, 1.0], [u45["expt"], u45["expt"]], "g--", lw=2.0, label="Expt $\\rho_p=0.45$ (+1.71)")
    ax.plot([2.0, 3.0], [u69["expt"], u69["expt"]], "g:", lw=2.2, label="Expt $\\rho_p=0.694$ (-1.00)")
    ax.axhline(0, color="gray", lw=0.7)
    ax.set_xticks(xp); ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylabel("$R V_Z / D_Z$")
    ax.set_title("(b) Fig. 6 $1\\sigma$ + $(q, s, Z_{\\rm eff}, \\alpha_T)$ LHS propagation")
    ax.legend(fontsize=7.3, loc="lower right"); ax.grid(True, alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig4_convergence_lhs.png"), dpi=160)
    plt.close()
    print("Generated all 4 figures in", FIGS)


if __name__ == "__main__":
    main()
