"""Generate diagnostic figures for PC-007012 from satgen_budget_results.json."""

from __future__ import annotations

import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def main() -> None:
    res = json.load(open(os.path.join(SCRIPT_DIR, "satgen_budget_results.json")))
    ens = res["ensembles"]
    eb = res["error_budget"]
    pre_a = {r["mode"]: r for r in res["preinfall_toggle"]}
    pre_b = {r["mode"]: r for r in res["outside_rvir_preinfall"]}
    rad = res["radial_profile"]
    dis = res["disruption_toggle"]
    dis_map = {r["cut"]: r for r in dis}
    cn = res["convergence_n_trees"]
    cr = res["convergence_resolution"]

    plt.rcParams.update({"font.size": 9.2, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Individual Factor Decomposition & Unreconciled Model Variations ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.8), gridspec_kw={"width_ratios": [1.28, 1.02]})

    # Panel A: Individual multiplicative factors (no conflated Mech A/B, corrected 10^12.86 host mass)
    rows = [
        ("Central galaxy (10–20 kpc)\n[Gannon+25 Sec. III.3]", 0.85, 0.85, "lit"),
        ("Cosmology only (<50 kpc, ≥9.9e8)\n[P18 vs Chin at 10¹³·⁰, SatGen]",
         eb[0]["ratio_50kpc_fixed_mb"], eb[0]["ratio_50kpc_fixed_mb"], "satgen"),
        ("Cosmo + M_host (<50 kpc, ≥9.9e8)\n[P18/10¹³·⁰ vs Chin/10¹²·⁸⁶, SatGen]",
         eb[1]["ratio_50kpc_fixed_mb_9p9e8"], eb[1]["ratio_50kpc_fixed_mb_9p9e8"], "satgen"),
        ("Mech. B: ext-NFW 2R_vir (<50 kpc)\n[Outside-R_vir, SatGen paired]",
         pre_b["B2_extNFW_2p0Rvir"]["ratio_50_vs_base"], pre_b["B2_extNFW_2p0Rvir"]["ratio_50_vs_base"], "satgen"),
        ("Mech. B: f_pre=0.77 track (<50 kpc)\n[Outside-R_vir, Nadler+23, SatGen]",
         pre_b["B1a_track_fpre_0p77"]["ratio_50_vs_base"], pre_b["B1a_track_fpre_0p77"]["ratio_50_vs_base"], "satgen"),
        ("Mech. B: f_pre=0.77 scale (<50 kpc)\n[Accretion shutoff upper bound]",
         pre_b["B1b_fullscale_fpre_0p77"]["ratio_50_vs_base"], pre_b["B1b_fullscale_fpre_0p77"]["ratio_50_vs_base"], "satgen"),
        ("Mech. A: w=0 / twostage (<50 kpc)\n[Parent-halo; already in Galacticus]",
         eb[5]["ratio_50kpc_w0_over_twostage"], eb[5]["ratio_50kpc_w0_over_twostage"], "satgen"),
        ("He+25 vs DASH calib. (<50 kpc)\n[α×0.65 to exp=0.65, SatGen]",
         eb[4]["ratio_50kpc_weak_alpha065"], eb[4]["ratio_50kpc_he25_vs_dash"], "satgen"),
        ("Caterpillar / Symphony (<R_vir)\n[Nadler+23 Sec. V.3]", 1.25, 1.25, "lit"),
        ("Symfind / Rockstar (MW, R_vir)\n[2308.10926 Fig. 10, m_peak]", 1.15, 1.40, "lit"),
        ("Symfind / Rockstar (MW, R_vir/4)\n[2308.10926 Fig. 10, m_peak]", 1.35, 2.20, "lit"),
        ("Art. disruption (100p, 0.10 r_v)\n[Benson&Du22 Sec. 3.2]", 1.80, 1.80, "lit"),
        ("Art. disruption (100p, 0.02 r_v)\n[Benson&Du22 Sec. 3.2]", 2.80, 2.80, "lit"),
    ]
    y = np.arange(len(rows))
    for i, (lbl, lo, hi, kind) in enumerate(rows):
        col = "#1f77b4" if kind == "satgen" else "#d95f02"
        if abs(hi - lo) < 1e-6:
            ax1.plot([1.0, lo], [i, i], color=col, lw=2.8, solid_capstyle="round")
            ax1.scatter([lo], [i], color=col, s=38, zorder=4)
            x_txt = max(1.0, lo) * 1.04 if lo >= 1.0 else min(1.0, lo) * 0.96
            ha = "left" if lo >= 1.0 else "right"
            ax1.text(x_txt, i, f"{lo:.2f}×", va="center", ha=ha, fontsize=7.8)
        else:
            ax1.plot([lo, hi], [i, i], color=col, lw=5.5, alpha=0.75, solid_capstyle="round")
            ax1.scatter([lo, hi], [i, i], color=col, s=26, zorder=4)
            ax1.text(hi * 1.04, i, f"{lo:.2f}–{hi:.2f}×", va="center", fontsize=7.8)
    ax1.axvline(1.0, color="k", lw=1.0, ls="--")
    ax1.set_xscale("log")
    ax1.set_xlim(0.55, 4.0)
    ax1.set_yticks(y)
    ax1.set_yticklabels([r[0] for r in rows], fontsize=7.6)
    ax1.set_xlabel("Multiplicative factor (log scale; non-orthogonal, not combined)")
    ax1.set_title("A. Individual Discrepancy & Sensitivity Factors")
    ax1.plot([], [], color="#1f77b4", lw=3, label="Measured here (SatGen)")
    ax1.plot([], [], color="#d95f02", lw=3, label="Published literature")
    ax1.legend(loc="lower right", fontsize=8.0, framealpha=0.92)

    # Panel B: Unreconciled Baselines & Controlled SatGen Model Variations (NO ad-hoc overlap band!)
    b_base = ens["base_P18_13p0_z0p5_224trees_ge1e8"]
    b_sym1286 = ens["sym_Chin_12p86_z0p5_ge9p9e8"]
    b_he_exp = ens["He25_exp0p65_P18_ge1e8"]
    b_he_alp = ens["weak_alpha0p65_P18_ge1e8"]
    # Scale paired ratios onto the 224-tree baseline (<50 kpc) to show controlled shifts cleanly
    base50 = b_base["fs_Sigma_sub_50_e3"]
    b_rows = [
        ("Symphony raw\n(Gannon+25 Table 3, <50 kpc)", 5.5, 5.0, 6.0, "#7f7f7f"),
        ("SatGen r_min ≥ 0.10 r_v\n(disruption proxy, <50 kpc)",
         base50 * dis_map["r_min < 0.10 r_v"]["p50_ratio"],
         base50 * dis_map["r_min < 0.10 r_v"]["p50_ratio"],
         base50 * dis_map["r_min < 0.10 r_v"]["p50_ratio"], "#d95f02"),
        ("SatGen + Mech. B (f_pre=0.77 scale)\n(outside-R_vir shutoff, <50 kpc)",
         base50 * pre_b["B1b_fullscale_fpre_0p77"]["ratio_50_vs_base"],
         base50 * (pre_b["B1b_fullscale_fpre_0p77"]["ratio_50_vs_base"] - pre_b["B1b_fullscale_fpre_0p77"]["ratio_50_se"]),
         base50 * (pre_b["B1b_fullscale_fpre_0p77"]["ratio_50_vs_base"] + pre_b["B1b_fullscale_fpre_0p77"]["ratio_50_se"]), "#17becf"),
        ("SatGen + Mech. B (f_pre=0.77 track)\n(outside-R_vir strip, <50 kpc)",
         base50 * pre_b["B1a_track_fpre_0p77"]["ratio_50_vs_base"],
         base50 * (pre_b["B1a_track_fpre_0p77"]["ratio_50_vs_base"] - pre_b["B1a_track_fpre_0p77"]["ratio_50_se"]),
         base50 * (pre_b["B1a_track_fpre_0p77"]["ratio_50_vs_base"] + pre_b["B1a_track_fpre_0p77"]["ratio_50_se"]), "#17becf"),
        ("SatGen Chin/10¹²·⁸⁶ z=0.5\n(Symphony M_h & cosmo, ≥9.9e8)",
         b_sym1286["fs_Sigma_sub_50_e3"],
         b_sym1286["fs_Sigma_sub_50_e3"] - b_sym1286["fs_Sigma_sub_50_se_e3"],
         b_sym1286["fs_Sigma_sub_50_e3"] + b_sym1286["fs_Sigma_sub_50_se_e3"], "#8c564b"),
        ("Gannon+25 Galacticus\n(Table 2, 10–20 kpc, ±1σ host)", 10.7, 10.7 - 3.81, 10.7 + 3.81, "#2ca02c"),
        ("SatGen baseline (<50 kpc)\n(P18/10¹³·⁰, 224 trees, ±SE)",
         base50, base50 - b_base["fs_Sigma_sub_50_se_e3"], base50 + b_base["fs_Sigma_sub_50_se_e3"], "#1f77b4"),
        ("SatGen baseline (10–20 kpc)\n(P18/10¹³·⁰, 224 trees, ±SE)",
         b_base["fs_Sigma_sub_1020_e3"],
         b_base["fs_Sigma_sub_1020_e3"] - b_base["fs_Sigma_sub_1020_se_e3"],
         b_base["fs_Sigma_sub_1020_e3"] + b_base["fs_Sigma_sub_1020_se_e3"], "#1f77b4"),
        ("SatGen + He+25 α×0.65\n(HBT+ calib. test, <50 kpc)",
         b_he_alp["fs_Sigma_sub_50_e3"],
         b_he_alp["fs_Sigma_sub_50_e3"] - b_he_alp["fs_Sigma_sub_50_se_e3"],
         b_he_alp["fs_Sigma_sub_50_e3"] + b_he_alp["fs_Sigma_sub_50_se_e3"], "#d62728"),
        ("SatGen + He+25 exp=0.65\n(HBT+ calib. test, <50 kpc)",
         b_he_exp["fs_Sigma_sub_50_e3"],
         b_he_exp["fs_Sigma_sub_50_e3"] - b_he_exp["fs_Sigma_sub_50_se_e3"],
         b_he_exp["fs_Sigma_sub_50_e3"] + b_he_exp["fs_Sigma_sub_50_se_e3"], "#d62728"),
        ("SatGen w_eff=0.0 (no Mech. A)\n(omits parent-halo strip, <50 kpc)",
         pre_a["w_eff=0.00"]["fs_Sigma_50_e3"],
         pre_a["w_eff=0.00"]["fs_Sigma_50_e3"], pre_a["w_eff=0.00"]["fs_Sigma_50_e3"], "#9467bd"),
    ]
    yb = np.arange(len(b_rows))
    for i, (lbl, mid, lo, hi, col) in enumerate(b_rows):
        ax2.errorbar([mid], [i], xerr=[[max(mid - lo, 0.0)], [max(hi - mid, 0.0)]],
                     fmt="o", color=col, capsize=3.5, lw=2.0, ms=5.5)
    ax2.axvline(10.7, color="#2ca02c", lw=0.9, ls=":", alpha=0.7)
    ax2.axvspan(5.0, 6.0, color="#7f7f7f", alpha=0.14, label="Symphony Table 3 (5–6)")
    ax2.set_yticks(yb)
    ax2.set_yticklabels([r[0] for r in b_rows], fontsize=7.6)
    ax2.set_xlabel(r"$f_s \cdot \Sigma_{\mathrm{sub}}$ [$10^{-3}\,\mathrm{kpc}^{-2}$]")
    ax2.set_title(r"B. Unreconciled Baselines & Model Variations ($z=0.5$)")
    ax2.set_xlim(0, 24.5)
    ax2.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig_discrepancy_budget.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # --- Figure 2: Radial profile, disruption toggles, convergence ---
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(13.5, 4.3))

    rm = [r["r_mid_kpc"] for r in rad]
    a1.errorbar(rm, [r["fs_Sigma_all_1e8_e3"] for r in rad], yerr=[r["fs_Sigma_all_1e8_se_e3"] for r in rad],
                fmt="-o", label=r"Baseline ($m\geq 10^8$)", capsize=3)
    a1.plot(rm, [r["fs_Sigma_all_9p9e8_e3"] for r in rad], "-s", label=r"$m\geq 9.9\times 10^8$ (300p)")
    a1.plot(rm, [r["fs_Sigma_direct_1e8_e3"] for r in rad], "--^", label=r"Direct only (order 1)")
    a1.plot(rm, [r["fs_Sigma_rmin0p05_1e8_e3"] for r in rad], ":d", label=r"$r_{\min}\geq 0.05\,r_v$")
    a1.axhspan(10.7 - 3.81, 10.7 + 3.81, color="#2ca02c", alpha=0.12, label="Gannon+25 (10–20 kpc)")
    a1.set_xscale("log")
    a1.set_xlabel(r"Projected radius $R$ [kpc]")
    a1.set_ylabel(r"$f_s \cdot \Sigma_{\mathrm{sub}}(R)$ [$10^{-3}\,\mathrm{kpc}^{-2}$]")
    a1.set_title("A. Projected Radial Profile (224 trees)")
    a1.set_ylim(0.5, 16.0)
    a1.legend(fontsize=7.0, loc="lower left", ncol=1, framealpha=0.9)

    dt_keep = dis[:8]
    xd = np.arange(len(dt_keep))
    w = 0.27
    a2.bar(xd - w, [r["vir_ratio"] for r in dt_keep], w, label=r"$<R_{\rm vir}$")
    a2.bar(xd, [r["p50_ratio"] for r in dt_keep], w, label=r"$<50$ kpc")
    a2.bar(xd + w, [r["p1020_ratio"] for r in dt_keep], w, label="10–20 kpc")
    a2.set_xticks(xd)
    a2.set_xticklabels([r["cut"].replace("none (baseline, >=1e8)", "none").replace("r_min", r"$r_{\min}$")
                        for r in dt_keep], rotation=35, ha="right", fontsize=7.0)
    a2.set_ylim(0, 1.22)
    a2.set_ylabel("Ratio to baseline")
    a2.set_title("B. Disruption / Stripping Cuts")
    a2.legend(fontsize=7.3, ncol=3, loc="upper center", framealpha=0.92)

    # Panel C: Convergence in N_tree and psi_res (prefer expanded 48-tree psi_res=10^-5.3 if present)
    ext_path = os.path.join(SCRIPT_DIR, "extensions_results.json")
    ext_res = json.load(open(ext_path)) if os.path.isfile(ext_path) else None
    nt = [r["n_trees"] for r in cn]
    a3.errorbar(nt, [r["fs_Sigma_50_e3"] for r in cn], yerr=[r["fs_Sigma_50_se_e3"] for r in cn],
                fmt="-o", capsize=3, label=r"$<50$ kpc ($\psi_{\rm res}=10^{-5.0}$)")
    a3.plot(nt, [r["fs_Sigma_1020_e3"] for r in cn], "--s", label=r"10–20 kpc ($\psi_{\rm res}=10^{-5.0}$)")
    if ext_res and "expanded_resolution_1e-5p3_48trees" in ext_res:
        e1 = ext_res["expanded_resolution_1e-5p3_48trees"]["ge1e8"]
        a3.axhline(e1["fs_Sigma_sub_50_e3"], color="#d95f02", ls=":", lw=1.6,
                   label=rf"$\psi_{{\rm res}}=10^{{-5.3}}$ ({e1['n_trees']} trees, $\pm${e1['fs_Sigma_sub_50_se_e3']:.2f})")
        a3.axhspan(e1["fs_Sigma_sub_50_e3"] - e1["fs_Sigma_sub_50_se_e3"],
                   e1["fs_Sigma_sub_50_e3"] + e1["fs_Sigma_sub_50_se_e3"], color="#d95f02", alpha=0.10)
    else:
        for r in cr:
            if r["fs_Sigma_50_ge1e8_e3"] is not None and r["psi_res"] == "10^-5.3":
                a3.axhline(r["fs_Sigma_50_ge1e8_e3"], color="#d95f02", ls=":", lw=1.6,
                           label=rf"$\psi_{{\rm res}}=10^{{-5.3}}$ ({r['n_trees']} trees)")
    a3.set_xlabel("Number of merger trees $N_{\\rm tree}$")
    a3.set_ylabel(r"$f_s \cdot \Sigma_{\mathrm{sub}}$ [$10^{-3}\,\mathrm{kpc}^{-2}$]")
    a3.set_title("C. Tree-Count & Resolution Convergence")
    a3.legend(fontsize=7.3, loc="best")

    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig_toggles_convergence.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig_discrepancy_budget.png and fig_toggles_convergence.png")


if __name__ == "__main__":
    main()
