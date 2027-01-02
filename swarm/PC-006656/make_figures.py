"""
Generate publication-grade summary figures from results_pc006656.json
(and fig5 from results_vlasov_closure_test.json when present) into figures/.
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
    ax2.set_title(r"(b) Model II (Assumed Chaotic-Scattering Closure $f_{\rm cons}(\kappa_i)$)")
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
    ax1.set_title("(a) Model II Closure-Sensitivity Threshold vs Downtail Distance")
    ax1.legend(fontsize=7.3, loc="center right", framealpha=0.92)

    ax2.axvspan(15, 30, color="green", alpha=0.12)
    ax2.axhspan(60.0, 240.0, color="orange", alpha=0.14, label="1–4 min substorm onset window")
    ax2.set_yscale("log")
    ax2.set_ylim(30, 1.5e4)
    ax2.set_xlabel(r"Downtail distance $|X_{\rm GSM}|$ ($R_E$)")
    ax2.set_ylabel(r"Model II growth time $\tau_{\rm grow} = \gamma^{-1}$ (s) at $\alpha=2.5$")
    ax2.set_title(r"(b) Model II Thinning Sensitivity: $L_{\rm eff}\approx 4.4\to 2.9\,\rho_i$")
    ax2.legend(fontsize=6.8, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_magnetotail_downtail_onset.png"), dpi=180)
    plt.close(fig)

    # Figure 5: Independent Finite-Bz Linearized Vlasov Orbit-Integral Tests & Closure Sensitivity
    vlasov_json = os.path.join(os.path.dirname(os.path.abspath(json_path)), "results_vlasov_closure_test.json")
    if os.path.isfile(vlasov_json):
        with open(vlasov_json) as fv:
            vres = json.load(fv)
        fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 4.3))

        # (a) Part A: Method-of-Characteristics W_res_ia^orb(bz) / W_res_ia^orb(0) vs Model II f_cons(kappa_i)
        rowsA = vres["partA_moc_W_res"]["rows"]
        for g_val, col, mk in [(0.005, "C0", "o-"), (0.015, "C1", "s--")]:
            sub = [r for r in rowsA if abs(r["gamma"] - g_val) < 1e-6]
            ax1.plot([r["kappa_i"] for r in sub], [r["ratio_to_bz0"] for r in sub], mk, color=col, lw=2.0, ms=5,
                     label=rf"MoC $W_{{\rm res,ia}}^{{\rm orb}}(\kappa_i)/W(0)$ ($\gamma={g_val:.3f}$)")
        sub0 = [r for r in rowsA if abs(r["gamma"] - 0.005) < 1e-6]
        ax1.plot([r["kappa_i"] for r in sub0], [r["f_cons_model2"] for r in sub0], "k^:", lw=1.8, ms=5,
                 label=r"Model II $f_{\rm cons}(\kappa_i)=\langle e^{-|\Delta\mu|/\mu}\rangle$")
        ax1.axhline(0.0, color="gray", lw=0.8, ls="-")
        kx_rows = vres["partA_moc_W_res"].get("kx_sensitivity", [])
        if kx_rows and "ratio_nvx31_T80" in kx_rows[0]:
            ktxt = "Resolved $b_z=0.08$ ratios:\n" + ", ".join(
                [rf"$k_x={r['kx']:.2f}$: {r['ratio_nvx31_T80']:.2f}" for r in kx_rows]
            )
            ax1.text(0.03, 0.06, ktxt, transform=ax1.transAxes, fontsize=7.2,
                     bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", alpha=0.88))
        ax1.set_xlabel(r"Ion curvature parameter $\kappa_i$")
        ax1.set_ylabel("Normalized resonant shielding ratio")
        ax1.set_title(r"(a) Resolved $W_{\rm res,ia}^{\rm orb}$ (exact-$v_x$ $b_z=0$, $k_x=0.08$)")
        ax1.legend(fontsize=7.3, loc="upper right")

        # (b) Part B: Backward-Liouville Static Vlasov W_free^VL decomposition vs Model I, Model II, dJ/dA
        rowsB = [r for r in vres["partB_backward_liouville"]["rows"] if abs(r["eps"] - 0.05) < 1e-6 or abs(r["eps"] - 0.06) < 1e-6]
        kb = [r["kappa_i"] for r in rowsB]
        ax2.plot(kb, [r["W_iH_plus_e"] for r in rowsB], "x--", color="gray", lw=1.5, ms=5,
                 label=r"All-sample bg $W_{iH}+W_e$ only")
        ax2.errorbar(kb, [r["W_free_exited"] for r in rowsB], yerr=[r["se_exited"] for r in rowsB],
                     fmt="o-", color="C0", lw=1.9, capsize=3.5, label=r"Bg$_{\rm all}$ + zero-filled $W_{\rm an,ex}$ ($\pm 1\sigma$)")
        ax2.errorbar([k + 0.012 for k in kb], [r["W_free_all"] for r in rowsB], yerr=[r["se_all"] for r in rowsB],
                     fmt="s--", color="C2", lw=1.4, alpha=0.85, capsize=3.5, label=r"All orbits incl. time-limit $\mu$ ($\pm 1\sigma$)")
        if "W_free_ex_cond" in rowsB[0]:
            ax2.errorbar([k - 0.012 for k in kb], [r["W_free_ex_cond"] for r in rowsB], yerr=[r["se_ex_cond"] for r in rowsB],
                         fmt="D:", color="C1", lw=1.5, alpha=0.9, capsize=3.5, label=r"Consistent exited-only cond. ($\pm 1\sigma$)")
        ax2.plot(kb, [r["W_free_M2"] for r in rowsB], "k^-", lw=1.7, label="Model II closure")
        ax2.axhline(rowsB[0]["W_free_M1"], color="C3", ls=":", lw=1.8, label=r"Model I ($f_{\rm cons}=1$)")
        ax2.axhline(rowsB[0]["W_free_dJdA"], color="purple", ls="-.", lw=1.5, label=r"Local $dJ_0/dA_0$ ($f_{\rm cons}=0$)")
        ax2.set_ylim(-1.18, -0.22)
        ax2.set_xlabel(r"Ion curvature parameter $\kappa_i$")
        ax2.set_ylabel(r"Static free energy $W_{\rm free}[a_1]$ ($\delta_1=0.15$)")
        ax2.set_title("(b) Backward-Liouville Decomposition")
        ax2.legend(fontsize=6.3, loc="lower right", framealpha=0.9)

        # (c) Part C: Closure-sensitivity sweep tau_grow(f_cons) for thin tail (L3 solid/dashed vs scan dotted)
        tailS_scan = vres["partC_closure_sensitivity"]["part7B_thin_tail"]
        tailS_L3 = vres["partC_closure_sensitivity"].get("part7B_thin_tail_L3", tailS_scan)
        fc_keys = ["0.00", "0.25", "0.40", "M2", "0.65", "0.75", "0.85"]
        styles = [(-15.0, 0.10, "C0", "o-", ":"), (-25.0, 0.10, "C0", "s--", ":"),
                  (-15.0, 0.15, "C3", "^-", ":"), (-25.0, 0.15, "C3", "d--", ":")]
        for x_t, d1_t, col, mk, ls_sc in styles:
            row3 = [r for r in tailS_L3 if abs(r["X_RE"] - x_t) < 1e-6 and abs(r["delta1"] - d1_t) < 1e-6][0]
            row0 = [r for r in tailS_scan if abs(r["X_RE"] - x_t) < 1e-6 and abs(r["delta1"] - d1_t) < 1e-6][0]
            pts3 = sorted([(row3["sweep"][k]["f_cons"], row3["sweep"][k]["tau_s"])
                           for k in fc_keys if k in row3["sweep"] and row3["sweep"][k]["tau_s"] is not None])
            pts0 = sorted([(row0["sweep"][k]["f_cons"], row0["sweep"][k]["tau_s"])
                           for k in fc_keys if k in row0["sweep"] and row0["sweep"][k]["tau_s"] is not None])
            ax3.plot([p[0] for p in pts3], [p[1] for p in pts3], mk, color=col, lw=1.9, ms=4.5,
                     label=rf"$X={x_t:.0f}, \delta_1={d1_t:.2f}$ ($f_c^*={row0['f_cons_crit']:.2f}\!\to\!{row3['f_cons_crit']:.2f}$)")
            if tailS_L3 is not tailS_scan:
                ax3.plot([p[0] for p in pts0], [p[1] for p in pts0], ls_sc, color=col, lw=1.1, alpha=0.55)
            m2 = row3["sweep"]["M2"]
            ax3.plot(m2["f_cons"], m2["tau_s"], "*", color=col, ms=9.5, mec="k", mew=0.6)
        ax3.axhspan(60.0, 240.0, color="orange", alpha=0.14, label="1–4 min reference band")
        closed_json = os.path.join(os.path.dirname(os.path.abspath(json_path)), "results_2d_closed_field_orbits.json")
        if os.path.isfile(closed_json):
            with open(closed_json) as fc2:
                c2res = json.load(fc2)
            h_vals = [v for r in c2res["multibounce_2d_hump"] if abs(r["delta_zeta_over_L0"]) <= 2.1 for v in r["f_cons_2d_by_crossing"]]
            ax3.axvspan(min(h_vals), max(h_vals), color="steelblue", alpha=0.14,
                        label=rf"2D closed-field $f_{{\rm cons}}^{{\rm 2D}}$ ({min(h_vals):.2f}–{max(h_vals):.2f})")
        ax3.set_yscale("log")
        ax3.set_xlim(-0.02, 0.95)
        ax3.set_ylim(10, 8e3)
        ax3.set_xlabel(r"Assumed closure weight $f_{\rm cons}$ ($\star$ = L3 M2; dotted = scan)")
        ax3.set_ylabel(r"Estimated growth time $\tau_{\rm grow}$ (s)")
        ax3.set_title(r"(c) Thin-Tail Closure & Grid Sensitivity ($L_{\rm eff}\approx 2.9\,\rho_i$)")
        ax3.legend(fontsize=6.3, loc="upper left", framealpha=0.9)

        fig.tight_layout()
        fig.savefig(os.path.join(fig_dir, "fig5_vlasov_closure_test.png"), dpi=180)
        plt.close(fig)
        print(f"Saved 5 figures to {fig_dir}")
    else:
        print(f"Saved 4 figures to {fig_dir}")


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    make_all_figures(os.path.join(here, "results_pc006656.json"), os.path.join(here, "figures"))
