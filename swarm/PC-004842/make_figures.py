#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-004842."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)


def main():
    r = json.load(open(os.path.join(DATA, "rotation_results.json")))
    pub = json.load(open(os.path.join(DATA, "published_benchmarks.json")))
    rp = r["representative_profiles"]

    # ---------------- FIG 1: Literature Comparison & 1D Quench Sensitivity ----------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    ax = axes[0]
    rho_q = np.array(rp["qlk_prescribed"]["rho"])
    ch_om = pub["Chrystal_2020_NF60_036003"]["fig8_profiles"]["omega_krad"]
    ax.plot(rho_q, np.array(rp["qlk_prescribed"]["Omega"]) / 1e3, "b-", lw=1.8, label="2511.03336 QLK (Pr=1)")
    ax.plot(rho_q, np.array(rp["chrystal_prescribed"]["Omega"]) / 1e3, "k-", lw=1.9, label="2511.03336 Luda/Chrystal")
    ax.plot(ch_om["SAT1_w_Rot"]["rho"], ch_om["SAT1_w_Rot"]["val"], color="#e377c2", ls="--", lw=1.9, label="Chrystal 2020 TGLF-SAT1")
    r20 = pub["arXiv_2512_23682"]["rotation_profiles_krad_s"]["20_krad"]
    r30 = pub["arXiv_2512_23682"]["rotation_profiles_krad_s"]["30_krad"]
    ax.plot(r20["rho"], r20["val"], "--", color="#2ca02c", lw=1.4, label="2512.23682 20 krad/s (mult)")
    ax.plot(r30["rho"], r30["val"], ":", color="#2ca02c", lw=1.4, label="2512.23682 30 krad/s (mult)")
    ax.plot(rho_q, np.array(rp["sc_nom_Pr1_Cp2"]["Omega"]) / 1e3, color="#1f77b4", ls="-.", lw=1.6, label="SC nom (33 Nm, Pr=1, $C_p$=2, $\\Omega_p$=2)")
    ax.plot(rho_q, np.array(rp["sc_co_tau15_Cp3p5"]["Omega"]) / 1e3, color="#9467bd", lw=1.5, label="SC co (+15 Nm, $C_p$=3.5, $\\Omega_p$=5)")
    ax.plot(rho_q, np.array(rp["sc_ctr_hollow_tauM45"]["Omega"]) / 1e3, color="#d62728", lw=1.5, label="SC ctr (-45 Nm, hollow)")
    ax.set_xlabel("$\\rho_{\\rm tor}$"); ax.set_ylabel("$\\Omega_\\phi$ [krad/s]")
    ax.set_title("ITER 15 MA Rotation Profiles")
    ax.set_xlim(0, 0.92); ax.legend(fontsize=6.3, loc="upper right"); ax.grid(alpha=0.25)

    ax = axes[1]
    s2 = r["scan_2512_rigid_vs_mult"]
    amps = [x["amp_krad"] for x in s2["mult"]]
    ax.plot(amps, [x["paper_Psep_MW"] for x in s2["mult"]], "ko-", lw=2.0, ms=6, label="2512.23682 vector PDF ($P_{\\rm sep}$, +73%)")
    ax.plot(amps, [x["P_sep_MW"] for x in s2["mult"]], "s-", color="#d62728", lw=1.8, label="Coupled mult. scaling ($\\alpha_E=1.0$)")
    ax.plot(amps, [x["P_sep_MW"] for x in s2["mult_aE1p5"]], "^--", color="#ff7f0e", lw=1.5, label="Coupled mult. scaling ($\\alpha_E=1.5$)")
    ax.plot(amps, [x["P_sep_MW"] for x in s2["rigid"]], "d:", color="#1f77b4", lw=1.8, label="Coupled true rigid shift (0% change)")
    ax.set_xlabel("Core rotation $\\Omega_0$ [krad/s]"); ax.set_ylabel("$P_{\\rm sep}$ [MW]")
    ax.set_title("2512.23682 Audit: Text vs Vector PDF")
    ax.legend(fontsize=7.3, loc="upper left"); ax.grid(alpha=0.25)

    ax = axes[2]
    fvc = [x for x in r["fixed_vs_coupled_comparison"] if abs(x["alpha_E"] - 1.0) < 1e-6]
    fvc.sort(key=lambda x: x["gamma_lin_csa"])
    gl = [x["gamma_lin_csa"] for x in fvc]
    x = np.arange(len(gl)); w = 0.26
    ax.bar(x - w, [abs(q["fixed_dQi_rho05_pct"]) for q in fvc], w, color="#1f77b4", label="1D proxy fixed-prof $|\\Delta Q_i/Q_i|$")
    ax.bar(x,     [q["coupled_dPfus_pct"] for q in fvc], w, color="#d62728", label="1D proxy coupled $+\\Delta P_{\\rm fus}/P_{\\rm fus}$")
    ax.bar(x + w, [q["coupled_dPsep_pct"] for q in fvc], w, color="#2ca02c", label="1D proxy coupled $+\\Delta P_{\\rm sep}/P_{\\rm sep}$")
    ax.axhline(4.0, color="k", ls=":", lw=1.2, label="2511 Sec. IX ES GENE mean $|\\Delta Q_i|$ (~4%)")
    ax.set_xticks(x); ax.set_xticklabels([f"{v:.3g}" for v in gl])
    ax.set_xlabel("Assumed $\\gamma_{\\rm lin}$ [$c_s/a$] (low-$k_y$ $\\rightarrow$ peak ES)")
    ax.set_ylabel("Magnitude of shift (%)")
    ax.set_title("1D Quench Sensitivity (Luda vs QLK, $\\alpha_E=1$)")
    ax.legend(fontsize=6.6, loc="upper right"); ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_reconciliation.png"), dpi=160)
    plt.close(fig)

    # ---------------- FIG 2: (Pr, C_p), Omega_ped, Hollowing ----------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    ax = axes[0]
    pcs = r["pr_cp_scan"]
    Prs = sorted(set(x["Pr"] for x in pcs))
    Cps = sorted(set(x["C_pinch"] for x in pcs))
    Z_om = np.zeros((len(Prs), len(Cps)))
    Z_pf = np.zeros((len(Prs), len(Cps)))
    for row in pcs:
        i = Prs.index(row["Pr"]); j = Cps.index(row["C_pinch"])
        Z_om[i, j] = row["Omega0_krad"]
        Z_pf[i, j] = row["dPfus_vs_zero_pct"]
    im = ax.imshow(Z_pf, aspect="auto", origin="lower", cmap="viridis")
    for i in range(len(Prs)):
        for j in range(len(Cps)):
            ax.text(j, i, f"{Z_om[i,j]:.1f}k\n+{Z_pf[i,j]:.1f}%", ha="center", va="center",
                    fontsize=6.3, color="white" if Z_pf[i,j] < 0.65*Z_pf.max() else "black")
    ax.set_xticks(range(len(Cps))); ax.set_xticklabels([f"{v:.1f}" for v in Cps])
    ax.set_yticks(range(len(Prs))); ax.set_yticklabels([f"{v:.2g}" for v in Prs])
    ax.set_xlabel("Coriolis pinch $C_p = -R_0 V_c / \\chi_\\phi$")
    ax.set_ylabel("Prandtl number $\\mathrm{Pr} = \\chi_\\phi / \\chi_i$")
    ax.set_title("Self-Consistent $\\Omega_0$ & $\\Delta P_{\\rm fus}$ ($\\Omega_p$=2, $\\tau_r$=0)")
    fig.colorbar(im, ax=ax, label="$\\Delta P_{\\rm fus}/P_{\\rm fus}$ (%)", shrink=0.85)

    ax = axes[1]
    ps = r["pedestal_scan"]
    for key, col, ls in [("tau_res_-15", "#d62728", "--"), ("tau_res_-6", "#ff7f0e", ":"),
                         ("tau_res_+0", "k", "-"), ("tau_res_+6", "#1f77b4", ":"), ("tau_res_+15", "#2ca02c", "--")]:
        rows = ps[key]
        ax.plot([x["Omega_ped_krad"] for x in rows], [x["dPfus_vs_zero_pct"] for x in rows],
                marker="o", ms=3.5, color=col, ls=ls, label=f"$\\tau_{{\\rm res}} = {key.split('_')[-1]}$ N m")
    ax.axhline(5.0, color="gray", ls="--", lw=1.0, label="5% / 15% ref.")
    ax.axhline(15.0, color="gray", ls="--", lw=1.0)
    ax.set_xlabel("Pedestal-top rotation $\\Omega_{\\rm ped}$ [krad/s]")
    ax.set_ylabel("$\\Delta P_{\\rm fus}/P_{\\rm fus}$ vs $\\Omega=0$ (%)")
    ax.set_title("Pedestal & Residual-Stress Impact ($\\mathrm{Pr}=1, C_p=2$)")
    ax.legend(fontsize=7.0, loc="upper left"); ax.grid(alpha=0.25)

    ax = axes[2]
    hs = r["hollow_scan"]
    seen_lbl = set()
    for op, mk, off in [(0.0, "s", -0.20), (2.0, "o", 0.0), (5.0, "^", 0.20)]:
        sub = [x for x in hs if abs(x["Omega_ped_krad"] - op) < 1e-6 and x["tau_res_Nm"] < 0]
        hx = [x["tau_res_Nm"] for x in sub if x["is_hollow"]]
        hy = [x["C_pinch"] + off for x in sub if x["is_hollow"]]
        mx = [x["tau_res_Nm"] for x in sub if not x["is_hollow"]]
        my = [x["C_pinch"] + off for x in sub if not x["is_hollow"]]
        if hx:
            lb = f"Hollow ($\\Omega_p$={op:.0f})"
            ax.scatter(hx, hy, c="#d62728", marker=mk, s=46, zorder=3, label=lb if lb not in seen_lbl else None)
            seen_lbl.add(lb)
        if mx:
            lb = f"Mono. ($\\Omega_p$={op:.0f})"
            ax.scatter(mx, my, c="#1f77b4", marker=mk, s=46, alpha=0.85, zorder=3, label=lb if lb not in seen_lbl else None)
            seen_lbl.add(lb)
    # Overlay exact continuous bisected hollowing boundaries for Omega_ped = 0, 2, 5 krad/s
    hc = r.get("robustness_checks", {}).get("hollow_critical_torque_Nm", [])
    if hc:
        for op, ls, col in [(0.0, ":", "#555555"), (2.0, "--", "#333333"), (5.0, "-", "#111111")]:
            sub_c = sorted([x for x in hc if abs(x["Omega_ped_krad"] - op) < 1e-6], key=lambda x: x["C_pinch"])
            ax.plot([x["tau_res_crit_Nm"] for x in sub_c], [x["C_pinch"] for x in sub_c],
                    ls=ls, color=col, lw=1.3, zorder=2, label=f"Crit. ($\\Omega_p$={op:.0f})")
    ax.set_xlabel("Counter-current intrinsic torque $\\tau_{\\rm res}$ [N m]")
    ax.set_ylabel("Coriolis pinch $C_p$ (offset by $\\Omega_{\\rm ped}$)")
    ax.set_title("Hollow-Profile Boundary (cf. AUG 2603.04709)")
    ax.set_ylim(-1.15, 4.55)
    ax.legend(fontsize=5.9, loc="lower left", ncol=3); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_pr_cp_and_hollowing.png"), dpi=160)
    plt.close(fig)

    # ---------------- FIG 3: Profiles, Momentum Balance, Linear Spectrum ----------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    ax = axes[0]
    d = np.load(os.path.join(DATA, "iter_2511_03336.npz"))
    ax.plot(d["Te_qlk"][:, 0], d["Te_qlk"][:, 1], "k:", lw=1.6, label="2511.03336 $T_e$ QLK target")
    ax.plot(d["Ti_qlk"][:, 0], d["Ti_qlk"][:, 1], "k--", lw=1.6, label="2511.03336 $T_i$ QLK target")
    ax.plot(rho_q, rp["qlk_prescribed"]["Te"], color="#d62728", lw=1.6, label="Calib. $T_e$ (QLK)")
    ax.plot(rho_q, rp["qlk_prescribed"]["Ti"], color="#1f77b4", lw=1.6, label="Calib. $T_i$ (QLK)")
    ax.plot(rho_q, rp["chrystal_prescribed"]["Ti"], color="#2ca02c", ls="-.", lw=1.6, label="$T_i$ (Chrystal rot.)")
    ax.plot(rho_q, rp["sc_hybMTM_Pr0p52_lowg"]["Ti"], color="#9467bd", lw=1.6, label="$T_i$ (50% MTM Pr=0.52, low-$k_y$)")
    ax.set_xlabel("$\\rho_{\\rm tor}$"); ax.set_ylabel("Temperature [keV]")
    ax.set_title("Calibrated ITER Kinetic Profiles")
    ax.set_xlim(0, 0.92); ax.legend(fontsize=6.8); ax.grid(alpha=0.25)

    ax = axes[1]
    nom = rp["sc_nom_Pr1_Cp2"]; hol = rp["sc_ctr_hollow_tauM45"]
    pi_tot_nom = np.array(nom["Pi_diff"]) + np.array(nom["Pi_conv"]) + np.array(nom["Pi_res"])
    pi_enc_nom = np.array(nom["T_enc_Nm"]) / np.maximum(np.array(nom["S_area"]), 1e-30)
    ax.plot(rho_q, nom["Pi_diff"], "g-", lw=1.6, label="Diff (nom)")
    ax.plot(rho_q, nom["Pi_conv"], "m-", lw=1.6, label="Conv (nom)")
    ax.plot(rho_q, pi_tot_nom, "k-", lw=1.5, label="Total (nom)")
    ax.plot(rho_q, pi_enc_nom, "c:", lw=2.0, label="$T_{\\rm enc}/S$ (NBI)")
    ax.plot(rho_q, hol["Pi_diff"], "g--", lw=1.4, label="Diff (hollow, -45 Nm)")
    ax.plot(rho_q, hol["Pi_conv"], "m--", lw=1.4, label="Conv (hollow)")
    ax.plot(rho_q, hol["Pi_res"], "r-", lw=1.8, label="Residual stress (-45 Nm)")
    ax.axhline(0, color="k", lw=0.7)
    ax.set_xlabel("$\\rho_{\\rm tor}$"); ax.set_ylabel("Angular momentum flux [N/m]")
    ax.set_title("Surface-Averaged Flux Decomposition")
    ax.set_xlim(0, 0.90); ax.set_ylim(-0.042, 0.108)
    ax.legend(fontsize=6.2, loc="upper left", ncol=2, framealpha=0.92); ax.grid(alpha=0.25)

    ax = axes[2]
    lin = pub["arXiv_2511_03336"]["linear_rho05"]
    f12_05 = pub["arXiv_2511_03336"]["nonlinear_heat_flux_spectra_fig12"]["rho_0p5"]
    ky_nl = np.array(f12_05["Qi_ions"]["ky"])
    Qi_nl = np.array(f12_05["Qi_ions"]["Q_Qgb"])
    Qi_norm = Qi_nl / np.max(Qi_nl) * 0.27  # scale onto gamma axis for visual overlay
    ax.fill_between(ky_nl, 0, Qi_norm, color="#ff9896", alpha=0.30, label="Fig. 12b NL $Q_i(k_y)$ (98.7% at $k_y\\rho_s>0.152$)")
    ax.plot(lin["ky_es"], lin["gamma_es"], "b-o", ms=3, lw=1.5, label="2511.03336 $\\gamma_{\\rm ES}$ ($\\rho$=0.5)")
    ax.plot(lin["ky_em"], lin["gamma_em"], "r-s", ms=3, lw=1.5, label="2511.03336 $\\gamma_{\\rm EM}$ ($\\rho$=0.5)")
    ax.axhline(0.014, color="#1f77b4", ls="--", lw=1.3, label="$\\omega_{E\\times B}$ QLK = 0.014")
    gE_nom = rp["sc_nom_Pr1_Cp2"]["gE_rho05"]
    ax.axhline(gE_nom, color="#2ca02c", ls="-.", lw=1.4, label=f"$\\omega_{{E\\times B}}$ SC nom = {gE_nom:.3f}")
    gE_mtm = rp["sc_hybMTM_Pr0p52"]["gE_rho05"]
    ax.axhline(gE_mtm, color="#9467bd", ls=":", lw=1.7, label=f"$\\omega_{{E\\times B}}$ 50% MTM Pr=0.52 = {gE_mtm:.3f}")
    ax.axhline(0.058, color="k", ls="--", lw=1.5, label="$\\omega_{E\\times B}$ Luda/Chr = 0.058")
    ax.set_xlabel("$k_y\\rho_s$"); ax.set_ylabel("$\\gamma, \\omega_{E\\times B}$ [$c_s/a$]")
    ax.set_title("Linear + Nonlinear $Q_i$ Spectrum vs $E\\times B$ Shear ($\\rho$=0.5)")
    ax.set_xlim(0, 1.0); ax.set_ylim(0, 0.35); ax.legend(fontsize=5.8, loc="upper left", framealpha=0.92); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_profiles_and_convergence.png"), dpi=160)
    plt.close(fig)

    # ---------------- FIG 4: Direct Comparison with Chrystal et al. (2020) ----------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))
    ch_cmp = r["chrystal_2020_comparison"]

    ax = axes[0]
    ax.plot(ch_om["SAT1_w_Rot"]["rho"], ch_om["SAT1_w_Rot"]["val"], "r-", lw=2.0, label="Chrystal 2020 TGLF-SAT1 (w/ Rot)")
    ax.plot(ch_om["SAT0_w_Rot"]["rho"], ch_om["SAT0_w_Rot"]["val"], "b-", lw=2.0, label="Chrystal 2020 TGLF-SAT0 (w/ Rot)")
    ax.plot(ch_om["SAT1_wo_IntRot"]["rho"], ch_om["SAT1_wo_IntRot"]["val"], "c--", lw=1.7, label="Chrystal 2020 SAT1 ($\\Omega_p=0$)")
    ax.plot(rho_q, np.array(rp["chrystal_prescribed"]["Omega"]) / 1e3, "k:", lw=1.8, label="2511.03336 Luda/Chrystal ($\\rho \\leq 0.6$)")
    ax.plot(rho_q, np.array(rp["sc_chrystal_35Nm_Op4"]["Omega"]) / 1e3, color="#ff7f0e", ls="-.", lw=2.0, label="1D SC (35 Nm, $\\Omega_p$=4, Pr=1, $C_p$=2)")
    ax.plot(rho_q, np.array(rp["sc_chrystal_35Nm_Op4_Pr075_Cp3p5"]["Omega"]) / 1e3, color="#9467bd", ls="--", lw=1.6, label="1D SC (35 Nm, $\\Omega_p$=4, Pr=0.75, $C_p$=3.5)")
    ax.plot(rho_q, np.array(rp["sc_chrystal_35Nm_Op0"]["Omega"]) / 1e3, color="#2ca02c", ls=":", lw=1.6, label="1D SC (35 Nm, $\\Omega_p$=0, Pr=1, $C_p$=2)")
    ax.axvline(0.60, color="gray", ls="--", lw=1.0, alpha=0.8)
    ax.text(0.61, 24.0, "2511.03336\nouter bdy", fontsize=6.5, color="gray", va="top")
    ax.set_xlabel("$\\rho_{\\rm tor}$"); ax.set_ylabel("$\\Omega_\\phi$ [krad/s]")
    ax.set_title("Rotation Profiles: Chrystal (2020) vs 1D Solver")
    ax.set_xlim(0, 0.92); ax.set_ylim(0, 26.5); ax.legend(fontsize=5.6, loc="lower left", framealpha=0.90); ax.grid(alpha=0.25)

    ax = axes[1]
    # Compare |dOmega/drho| profiles showing outer-core shear concentration in Chrystal (2020)
    for lbl, col, ls, rr_a, om_a in [
        ("Chrystal 2020 SAT1 (w/ Rot)", "r", "-", np.array(ch_om["SAT1_w_Rot"]["rho"]), np.array(ch_om["SAT1_w_Rot"]["val"])),
        ("Chrystal 2020 SAT0 (w/ Rot)", "b", "-", np.array(ch_om["SAT0_w_Rot"]["rho"]), np.array(ch_om["SAT0_w_Rot"]["val"])),
        ("2511.03336 Luda/Chrystal", "k", ":", rho_q, np.array(rp["chrystal_prescribed"]["Omega"]) / 1e3),
        ("1D SC (35 Nm, $\\Omega_p$=4, Pr=1, $C_p$=2)", "#ff7f0e", "-.", rho_q, np.array(rp["sc_chrystal_35Nm_Op4"]["Omega"]) / 1e3),
        ("1D SC (35 Nm, $\\Omega_p$=4, Pr=0.75, $C_p$=3.5)", "#9467bd", "--", rho_q, np.array(rp["sc_chrystal_35Nm_Op4_Pr075_Cp3p5"]["Omega"]) / 1e3),
    ]:
        m_a = rr_a <= 0.88
        ax.plot(rr_a[m_a], np.abs(np.gradient(om_a[m_a], rr_a[m_a])), color=col, ls=ls, lw=1.7, label=lbl)
    ax.axvline(0.60, color="gray", ls="--", lw=1.0, alpha=0.8)
    ax.axvspan(0.60, 0.90, color="gray", alpha=0.09, label="Omitted by 2511.03336 ($\\rho>0.6$)")
    ax.set_xlabel("$\\rho_{\\rm tor}$"); ax.set_ylabel("$|d\\Omega_\\phi/d\\rho|$ [krad/s]")
    ax.set_title("Rotation Shear Profile ($|d\\Omega_\\phi/d\\rho|$)")
    ax.set_xlim(0, 0.90); ax.set_ylim(0, 72); ax.legend(fontsize=6.3, loc="upper left", framealpha=0.92); ax.grid(alpha=0.25)

    ax = axes[2]
    sc_nom_ch = [x for x in ch_cmp["self_consistent_runs"] if x["label"] == "nom_Op4_g0.17_aE1.0"][0]["dPfus_vs_zero_pct"]
    sc_hi_ch = [x for x in ch_cmp["self_consistent_runs"] if x["label"] == "Pr0.75_Cp3.5_Op4"][0]["dPfus_vs_zero_pct"]
    dom_map = {x["mode"]: x["dPfus_vs_zero_pct"] for x in ch_cmp["domain_shear_split_g0p17"]}
    labels = [
        "Chrystal\nSAT0\n(TGLF)",
        "Chrystal\nSAT1\n(TGLF)",
        "1D SC\n(Pr=1,\n$C_p$=2)",
        "1D SC\n(Pr=0.75,\n$C_p$=3.5)",
        "1D + Fig8b\nSAT1\n(full)",
        "1D + Fig8b\nSAT1\n($\\rho \\leq 0.6$)",
    ]
    vals = [
        ch_cmp["reported_Q"]["SAT0_dPfus_pct"],
        ch_cmp["reported_Q"]["SAT1_dPfus_pct"],
        sc_nom_ch,
        sc_hi_ch,
        dom_map["chrystal_sat1"],
        dom_map["chrystal_sat1_in06"],
    ]
    cols = ["#1f77b4", "#d62728", "#ff7f0e", "#9467bd", "#2ca02c", "#7f7f7f"]
    xb = np.arange(len(labels))
    bars = ax.bar(xb, vals, width=0.62, color=cols, alpha=0.9)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2.0, v + 2.0, f"+{v:.1f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax.set_xticks(xb); ax.set_xticklabels(labels, fontsize=6.7)
    ax.set_ylabel("$\\Delta P_{\\rm fus} / P_{\\rm fus}$ vs no-rotation (%)")
    ax.set_title("Fusion Power Gain: Chrystal (2020) vs 1D Model")
    ax.set_ylim(0, 120); ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_chrystal2020_comparison.png"), dpi=160)
    plt.close(fig)

    # ---------------- FIG 5: Nonlinear Flux Spectrum, Quench Laws & Two-Scale Particle Check ----------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))
    ext = r["extended_physics_checks"]

    ax = axes[0]
    f12 = pub["arXiv_2511_03336"]["nonlinear_heat_flux_spectra_fig12"]
    for rtag, ls, alpha_v, lbl_p in [("rho_0p5", "-", 1.0, "$\\rho=0.5$"), ("rho_0p3", "--", 0.78, "$\\rho=0.3$")]:
        ax.semilogx(f12[rtag]["Qi_ions"]["ky"], f12[rtag]["Qi_ions"]["Q_Qgb"], color="#d62728", ls=ls, lw=1.7, alpha=alpha_v, label=f"$Q_i$ ({lbl_p})")
        ax.semilogx(f12[rtag]["Qe_elec"]["ky"], f12[rtag]["Qe_elec"]["Q_Qgb"], color="#1f77b4", ls=ls, lw=1.5, alpha=alpha_v, label=f"$Q_e$ ({lbl_p})")
    ax.axvline(0.115, color="#1f77b4", ls=":", lw=1.3, label="$\\gamma_{\\rm ES}\\leq 0.058$ ($k_y\\rho_s\\leq 0.115$)")
    ax.axvline(0.152, color="#d62728", ls=":", lw=1.3, label="$\\gamma_{\\rm EM}\\leq 0.058$ ($k_y\\rho_s\\leq 0.152$)")
    ax.axvspan(0.02, 0.152, color="gray", alpha=0.10)
    ax.text(0.024, 0.56, "1.3% of $Q_i(0.5)$\n5.9% of $Q_e(0.5)$", fontsize=6.6, color="#333333")
    ax.set_xlabel("$k_y\\rho_s$"); ax.set_ylabel("Nonlinear heat flux $Q / Q_{\\rm GB}$")
    ax.set_title("2511.03336 Fig. 12 EM GENE Flux Spectra")
    ax.set_xlim(0.02, 1.5); ax.set_ylim(0, 1.02); ax.legend(fontsize=6.0, loc="upper right", framealpha=0.92); ax.grid(alpha=0.25)

    ax = axes[1]
    ql = ext["quench_law_and_2511_calibration"]
    lbls_q = ["Linear\n$\\alpha_E$=1.0", "Linear\n$\\alpha_E$=0.5", "Linear\n$\\alpha_E$=0.30\n(2511 cal)", "Lorentz\nquad\n$\\alpha_E$=1.0", "Cutoff\nquad\n$\\alpha_E$=1.0"]
    xq = np.arange(len(ql)); wq = 0.20
    ax.bar(xq - 1.5*wq, [abs(z["fixed_dQi_ES_0p28_pct"]) for z in ql], wq, color="#1f77b4", label="Fixed $|\\Delta Q_i|$ (ES 0.28)")
    ax.bar(xq - 0.5*wq, [z["sc_nom_dPfus_pct"] for z in ql], wq, color="#2ca02c", label="SC nom $+\\Delta P_{\\rm fus}$ (33 Nm, 2k)")
    ax.bar(xq + 0.5*wq, [z["sc_chrystal_35_4_dPfus_pct"] for z in ql], wq, color="#ff7f0e", label="SC Chrystal inputs (35 Nm, 4k)")
    ax.bar(xq + 1.5*wq, [z["prescribed_Fig8b_SAT1_dPfus_pct"] for z in ql], wq, color="#d62728", label="Prescribed Fig. 8b SAT1")
    ax.axhline(4.0, color="k", ls=":", lw=1.2, label="2511 Sec. IX mean $|\\Delta Q_i|$ (~4%)")
    ax.set_xticks(xq); ax.set_xticklabels(lbls_q, fontsize=6.6)
    ax.set_ylabel("Magnitude of shift (%)")
    ax.set_title("Linear vs Parity-Symmetric Quadratic Quench")
    ax.set_ylim(0, 35); ax.legend(fontsize=6.1, loc="upper right", framealpha=0.92); ax.grid(axis="y", alpha=0.25)

    ax = axes[2]
    ts = ext["two_scale_particle_transport"]
    fl = [z["f_low_D"] for z in ts]
    ax.plot(fl, [z["sc_nom_dPfus_pct"] for z in ts], "o-", color="#2ca02c", lw=1.8, label="SC nom $+\\Delta P_{\\rm fus}$ (33 Nm, 2k)")
    ax.plot(fl, [z["sc_chrystal_35_4_dPfus_pct"] for z in ts], "s-", color="#ff7f0e", lw=1.8, label="SC Chrystal inputs (35 Nm, 4k)")
    ax.plot(fl, [z["mult_2512_0to30_dPsep_pct"] for z in ts], "^--", color="#9467bd", lw=1.7, label="2512 mult 0$\\rightarrow$30 $+\\Delta P_{\\rm sep}$")
    ax.plot(fl, [z["prescribed_Fig8b_SAT0_dPfus_pct"] for z in ts], "d-", color="#d62728", lw=2.0, label="Prescribed Fig. 8b SAT0 $+\\Delta P_{\\rm fus}$")
    ax.axhline(106.5, color="#1f77b4", ls=":", lw=1.3, label="Chrystal 2020 SAT0 reported (+106.5%)")
    ax.set_xlabel("Fraction $f_{{\\rm low},D}$ of $D_n$ quenched (fixed mid-$k$ $V_n$)")
    ax.set_ylabel("Coupled gain (%)")
    ax.set_title("Two-Scale $E\\times B$ Particle-Transport Sensitivity")
    ax.set_xlim(-0.03, 1.03); ax.set_ylim(0, 115); ax.legend(fontsize=6.2, loc="center left", framealpha=0.92); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig5_quench_law_and_particle_checks.png"), dpi=160)
    plt.close(fig)
    print("Saved 5 figures to", FIG)


if __name__ == "__main__":
    main()
