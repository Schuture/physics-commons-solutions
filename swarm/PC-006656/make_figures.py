"""
Generate publication-grade summary figures from results_pc006656.json
for submission/PC-006656/figures/.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def make_all_figures(json_path, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
    with open(json_path) as f:
        res = json.load(f)

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Figure 1: Exact 2D Finite-Bz Lorentz Orbits (Chaotic I_z Scattering & Ion Landau D_i)
    calib = res["part4_finite_bz_orbits"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.2))
    sc = calib["chaotic_scattering"]
    k = [r["kappa_i"] for r in sc]
    fc = [r["f_cons"] for r in sc]
    dmu = [r["mean_dmu"] for r in sc]
    ax1.plot(k, fc, "o-", color="C0", lw=2.2, ms=5, label=r"Thermal $f_{\rm cons}(\kappa_i)=\langle e^{-|\Delta\mu|/\mu}\rangle$")
    if "f_cons_monoenergetic" in sc[0]:
        fcm = [r["f_cons_monoenergetic"] for r in sc]
        ax1.plot(k, fcm, "^:", color="C0", alpha=0.55, lw=1.3, ms=4, label=r"Mono-energetic $v=v_{Ti}$ (CP86 bands)")
    ax1.plot(k, dmu, "s--", color="C3", lw=1.8, ms=4.5, label=r"Thermal $\langle|\Delta\mu|/\mu\rangle$")
    ax1.axvspan(0.10, 0.35, color="gold", alpha=0.18, label=r"Tail pre-onset / hump $\kappa_i$")
    ax1.set_xlabel(r"Ion curvature parameter $\kappa_i = (B_z/B_0)\sqrt{L_{\rm eff}/\rho_i}$")
    ax1.set_ylabel("Quasi-adiabatic preservation / scattering")
    ax1.set_title("(a) Chaotic Ion Scattering Across Speiser Encounter")
    ax1.legend(fontsize=8.5)

    drows = calib["dissipation_rows"]
    k2 = [r["kappa_i"] for r in drows]
    for gkey, col in [("0.005", "C0"), ("0.010", "C1"), ("0.020", "C2"), ("0.040", "C3")]:
        d0 = drows[0]["D_gamma"][gkey]
        dr = [r["D_gamma"][gkey] / d0 for r in drows]
        ax2.plot(k2, dr, "o-", color=col, lw=1.8, ms=4.5, label=rf"$\gamma/\Omega_{{0i}}={gkey}$")
    ax2.axvspan(0.10, 0.35, color="gold", alpha=0.18)
    ax2.set_xlabel(r"Ion curvature parameter $\kappa_i$")
    ax2.set_ylabel(r"Normalized ion Landau dissipation $D_i(\kappa_i)/D_i(0)$")
    ax2.set_title("(b) Finite-$B_z$ Ion-Landau / Speiser Dissipation")
    ax2.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_finite_bz_lorentz_orbits.png"), dpi=180)
    plt.close(fig)

    # Figure 2: 2D Stability Phase Diagram (delta1 vs alpha_h) for Model I & Model II
    scanA = res["part5_scanA_aniso_vs_alpha"]
    d1s = sorted(set(r["delta1"] for r in scanA))
    ahs = sorted(set(r["alpha"] for r in scanA))
    L1 = np.zeros((len(d1s), len(ahs)))
    L2 = np.zeros((len(d1s), len(ahs)))
    G2 = np.zeros((len(d1s), len(ahs)))
    for r in scanA:
        i = d1s.index(r["delta1"]); j = ahs.index(r["alpha"])
        L1[i, j] = r["lam_M1"]; L2[i, j] = r["lam_M2"]; G2[i, j] = r["gamma_M2"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.3))
    A_g, D_g = np.meshgrid(ahs, d1s)
    vlim = max(abs(L1).max(), abs(L2).max()) * 0.85
    im1 = ax1.contourf(A_g, D_g, L1, levels=21, cmap="RdBu_r", vmin=-vlim, vmax=vlim)
    if L1.min() < 0 < L1.max():
        ax1.contour(A_g, D_g, L1, levels=[0.0], colors="k", linewidths=2.2)
    plt.colorbar(im1, ax=ax1, label=r"$\lambda_{\min} = \delta W_{\min}$")
    ax1.set_xlabel(r"$B_z$-hump amplitude $\alpha = \Delta B_z / B_{z0}$")
    ax1.set_ylabel(r"Ion anisotropy $\delta_1 = 1 - T_{i\perp}/T_{i\parallel}$")
    ax1.set_title(r"(a) Model I (Strict Quasi-Adiabatic $f_{\rm cons}=1$)")

    im2 = ax2.contourf(A_g, D_g, G2 * 1e3, levels=20, cmap="inferno")
    if L2.min() < 0 < L2.max():
        ax2.contour(A_g, D_g, L2, levels=[0.0], colors="cyan", linewidths=2.2)
    plt.colorbar(im2, ax=ax2, label=r"Ion-tearing growth rate $10^3\,\gamma/\Omega_{0i}$")
    ax2.set_xlabel(r"$B_z$-hump amplitude $\alpha = \Delta B_z / B_{z0}$")
    ax2.set_ylabel(r"Ion anisotropy $\delta_1 = 1 - T_{i\perp}/T_{i\parallel}$")
    ax2.set_title(r"(b) Model II (Chaotic-Scattering Bracket $f_{\rm cons}(\kappa_i)$)")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_2d_stability_phase_diagram.png"), dpi=180)
    plt.close(fig)

    # Figure 3: Competing 3D Modes (Edge LHDI confinement + Tearing vs BICI/Flapping)
    lhdi = res["part6_lhdi_profiles"]
    comp = res["part6_3d_competition"]["table"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.3))
    for k_l, col, ls in [("d1_0.00", "k", "-"), ("d1_0.15", "C0", "--"), ("d1_0.25", "C2", "-."), ("d1_0.35", "C3", ":")]:
        pts = lhdi[k_l]
        ax1.plot([p["xi"] for p in pts], [p["gamma_LHDI"] for p in pts], ls, color=col, lw=2, marker="o", ms=4,
                 label=rf"$\delta_1={k_l[3:]}$")
    ax1.axvspan(0, 2.0, color="steelblue", alpha=0.15, label="Embedded OTCS core")
    ax1.set_xlabel(r"Cross-sheet distance $z / \rho_{0\perp i}$")
    ax1.set_ylabel(r"EM LHDI growth rate $\gamma_{\rm LHDI} / \Omega_{0i}$ ($m_i/m_e=1836$)")
    ax1.set_title("(a) Edge Confinement of 3D EM-LHDI in OTCS")
    ax1.legend(fontsize=8.5)

    sub10 = [r for r in comp if abs(r["delta1"] - 0.10) < 1e-6]
    ax2.plot([r["p_bg_ratio"] for r in sub10], [r["gamma_tear_M2"] for r in sub10], "o-", color="C0", lw=2.2, label="2D Ion-Tearing / IDMR ($k_y=0$)")
    ax2.plot([r["p_bg_ratio"] for r in sub10], [r["gamma_bici_kin"] for r in sub10], "s--", color="C1", lw=2.0, label="3D Kinetic BICI ($k_y\\rho_{in}\\gg 1$)")
    ax2.plot([r["p_bg_ratio"] for r in sub10], [r["gamma_mhd_flute"] for r in sub10], "^:", color="C2", lw=1.8, label="3D MHD Flute Interchange")
    ax2.plot([r["p_bg_ratio"] for r in sub10], [r["gamma_flap"] for r in sub10], "d-.", color="C3", lw=1.8, label="3D Double-Gradient Flapping")
    ax2.set_xlabel(r"Embedded halo background pressure ratio $P_b / P_{\rm cs}$")
    ax2.set_ylabel(r"Growth rate $\gamma / \Omega_{0i}$")
    ax2.set_title(r"(b) 2D Tearing vs 3D Modes ($\delta_1=0.10, \alpha=3.0$)")
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_3d_mode_competition_and_lhdi.png"), dpi=180)
    plt.close(fig)

    # Figure 4: Empirical Earth Magnetotail Downtail Onset Test (-12 to -35 R_E)
    tailA = res["part7_magnetotail_test"]["model_A_growth"]
    thinA = res["part7_magnetotail_test"].get("model_A_thin_onset", [])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    for d1, col, mk in [(0.0, "k", "o-"), (0.08, "C0", "s-"), (0.15, "C2", "^-"), (0.25, "C3", "d--")]:
        sub = [r for r in tailA if abs(r["delta1"] - d1) < 1e-6]
        xs = [abs(r["X_RE"]) for r in sub]
        ac2 = [r["alpha_crit_M2"] if r["alpha_crit_M2"] is not None else np.nan for r in sub]
        tg = [r["tau_grow_M2_s"] if (r["tau_grow_M2_s"] is not None and r["tau_grow_M2_s"] < 9000) else np.nan for r in sub]
        lbl = "Isotropic Harris ($L_H=0.50\\,R_E$)" if d1 == 0.0 else rf"OTCS $\delta_1={d1:.2f}$ ($L_H=0.50\,R_E$)"
        ax1.plot(xs, ac2, mk, color=col, lw=2, label=lbl)
        if d1 == 0.0:
            ax2.plot(xs, tg, mk, color=col, lw=1.8, alpha=0.85, label=lbl)
    if thinA:
        sub_mid = [r for r in thinA if abs(r["L_H0_RE"] - 0.22) < 1e-4 and abs(r["delta1"] - 0.10) < 1e-6]
        sub_t1 = [r for r in thinA if abs(r["L_H0_RE"] - 0.13) < 1e-4 and abs(r["delta1"] - 0.10) < 1e-6]
        sub_t2 = [r for r in thinA if abs(r["L_H0_RE"] - 0.13) < 1e-4 and abs(r["delta1"] - 0.15) < 1e-6]
        if sub_mid:
            t_mid = [r["tau_grow_M2_s"] if (r["tau_grow_M2_s"] is not None and r["tau_grow_M2_s"] < 1e5) else np.nan for r in sub_mid]
            ax2.plot([abs(r["X_RE"]) for r in sub_mid], t_mid, "o--", color="C2", lw=1.8,
                     label=r"Mid-thinning OTCS $\delta_1=0.10$ ($L_{\rm eff}\approx 4.4\,\rho_i$)")
        if sub_t1:
            t1_m2 = [r["tau_grow_M2_s"] if (r["tau_grow_M2_s"] is not None and r["tau_grow_M2_s"] < 1e5) else np.nan for r in sub_t1]
            ax2.plot([abs(r["X_RE"]) for r in sub_t1], t1_m2, "s-", color="C0", lw=2.4,
                     label=r"Late-growth thin OTCS $\delta_1=0.10$ ($L_{\rm eff}\approx 2.9\,\rho_i$)")
            t1_m1 = [r["tau_grow_M1_s"] if (r["tau_grow_M1_s"] is not None and r["tau_grow_M1_s"] < 1e5) else np.nan for r in sub_t1]
            if any(np.isfinite(t1_m1)):
                ax2.plot([abs(r["X_RE"]) for r in sub_t1], t1_m1, "s:", color="C0", lw=1.6,
                         label=r"Same, Model I strict $I_z$ ($f_{\rm cons}=1$)")
        if sub_t2:
            t2_m2 = [r["tau_grow_M2_s"] if (r["tau_grow_M2_s"] is not None and r["tau_grow_M2_s"] < 1e5) else np.nan for r in sub_t2]
            ax2.plot([abs(r["X_RE"]) for r in sub_t2], t2_m2, "^-", color="C3", lw=2.2,
                     label=r"Late-growth thin OTCS $\delta_1=0.15$ ($L_{\rm eff}\approx 2.9\,\rho_i$)")
    ax1.axvspan(15, 30, color="green", alpha=0.12, label="Observed onset (15–30 $R_E$)")
    ax1.axhspan(1.5, 4.0, color="orange", alpha=0.12, label=r"Observed $B_z$ hump $\alpha$")
    ax1.set_xlabel(r"Downtail distance $|X_{\rm GSM}|$ ($R_E$)")
    ax1.set_ylabel(r"Critical $B_z$-hump amplitude $\alpha_{\rm crit}$ (Model II)")
    ax1.set_title("(a) Reconnection Onset Threshold vs Downtail Distance")
    ax1.legend(fontsize=7.3, loc="center right", framealpha=0.92)

    ax2.axvspan(15, 30, color="green", alpha=0.12)
    ax2.axhspan(60.0, 240.0, color="orange", alpha=0.14, label="1–4 min substorm onset window")
    ax2.set_yscale("log")
    ax2.set_ylim(30, 1.5e4)
    ax2.set_xlabel(r"Downtail distance $|X_{\rm GSM}|$ ($R_E$)")
    ax2.set_ylabel(r"Kinetic growth time $\tau_{\rm grow} = \gamma^{-1}$ (s) at $\alpha=2.5$")
    ax2.set_title(r"(b) Thinning Transition: $L_{\rm eff}\approx 4.4\to 2.9\,\rho_i$")
    ax2.legend(fontsize=6.8, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_magnetotail_downtail_onset.png"), dpi=180)
    plt.close(fig)
    print(f"Saved 4 figures to {fig_dir}")


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    make_all_figures(os.path.join(here, "results_pc006656.json"), os.path.join(here, "figures"))
