#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-003270 from results/analysis_geomag.json."""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from analysis_geomag import load_gpts, load_pint, make_clusters, CNS_TOP, CNS_BASE
from validation_synthetic import kde_reversal_rate, nig_changepoint_dp

FIG_DIR = os.path.join(BASE_DIR, "figures")
RES_DIR = os.path.join(BASE_DIR, "results")


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    with open(os.path.join(RES_DIR, "analysis_geomag.json")) as f:
        res = json.load(f)

    gpts = load_gpts()
    revs = gpts["revs_gts20_strict"]
    pint_all, _ = load_pint(revs)
    p4 = pint_all[(pint_all["M"].notna()) & (pint_all["M"] > 0) & (pint_all["P_clean"] != "T") & (pint_all["QPI"] >= 4)].copy()
    cl4 = make_clusters(p4, dt_gap=2.0, r_col="R10")

    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Timeline of R(t), Cluster M(t) by Material, and Exact DP Changepoints ---
    fig, axes = plt.subplots(3, 1, figsize=(10.5, 8.2), sharex=True, gridspec_kw={"height_ratios": [1.0, 1.8, 0.7]})
    t_grid = np.linspace(0.05, 252.0, 1000)
    r10 = kde_reversal_rate(t_grid, revs, h=10.0)
    r5 = kde_reversal_rate(t_grid, revs, h=5.0)

    ax0 = axes[0]
    ax0.axvspan(CNS_TOP, CNS_BASE, color="#dce8f8", alpha=0.7, label="CNS (83.65–120.96 Ma)")
    ax0.axvspan(0.05, 5.0, color="#fdebd0", alpha=0.8, label="0–5 Ma oversampled")
    ax0.plot(t_grid, r10, color="#1f4e79", lw=2.0, label="GPTS2020 KDE (h=10 Myr)")
    ax0.plot(t_grid, r5, color="#5b9bd5", lw=1.0, alpha=0.6, label="KDE (h=5 Myr)")
    ax0.set_ylabel("Reversal rate\n(rev / Myr)")
    ax0.set_ylim(-0.2, 6.8)
    ax0.legend(loc="upper right", ncol=2, fontsize=8)
    ax0.set_title("Mesozoic–Cenozoic Reversal Rate (GPTS2020) vs. Screened Dipole Moment (PINT v8.2.0, QPI ≥ 4)")

    ax1 = axes[1]
    ax1.axvspan(CNS_TOP, CNS_BASE, color="#dce8f8", alpha=0.7)
    ax1.axvspan(0.05, 5.0, color="#fdebd0", alpha=0.8)
    styles = {
        "Volcanic/Whole-rock": ("#333333", "o", 26, 0.72),
        "Glass/SBG": ("#0072b2", "s", 42, 0.90),
        "SingleCrystal": ("#d55e00", "^", 62, 0.95),
        "Baked": ("#009e73", "D", 42, 0.85),
        "Other/Sedimentary": ("#88419d", "v", 38, 0.82),
    }
    for mat, (col, mk, sz, alp) in styles.items():
        sub = cl4[cl4["MAT"] == mat]
        ax1.scatter(sub["AGE"], sub["M"], c=col, marker=mk, s=sz, alpha=alp, edgecolors="white", lw=0.4, label=f"{mat} (n={len(sub)} cl)")
    # Overlay MAP DP NIG segments
    segs = res["section_d_bayesian"]["nig_changepoints"]["PINT_QPI>=4_ALL_0_252"]["map_segments"]
    for i, s in enumerate(segs):
        ax1.hlines(s["geom_M"], s["age_min"], s["age_max"], colors="#cc0000", lw=2.5,
                   label="DP NIG MAP geom. mean" if i == 0 else None)
    ax1.set_ylabel("Cluster mean dipole moment\n(10²² A m²)")
    ax1.set_ylim(0, 16.0)
    ax1.legend(loc="upper right", ncol=2, fontsize=8)

    ax2 = axes[2]
    ax2.axvspan(CNS_TOP, CNS_BASE, color="#dce8f8", alpha=0.7)
    ax2.axvspan(0.05, 5.0, color="#fdebd0", alpha=0.8)
    dp_full = nig_changepoint_dp(cl4["AGE"].values, cl4["logM"].values, max_k=7, min_seg=3)
    # Bin changepoint probability in 2-Myr bins for clean visual display
    b_edges = np.arange(0, 254, 2.0)
    cp_hist, _ = np.histogram(dp_full["split_ages"], bins=b_edges, weights=dp_full["cp_prob"])
    ax2.bar(b_edges[:-1] + 1.0, cp_hist, width=1.9, color="#b2182b", alpha=0.85)
    ax2.set_ylabel("E[changepoints]\nper 2 Myr")
    ax2.set_xlabel("Age (Ma)")
    ax2.set_xlim(0, 252)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_timeline_changepoints.png"), dpi=180)
    plt.close(fig)

    # --- Figure 2: Material Dichotomy across Regimes + QPI Enrichment ---
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(11.0, 4.6))
    reg_keys = ["CNS_R0", "Low_0_1.5", "Mod_1.5_3.5", "High_gt3.5_all", "High_gt3.5_excl0_5Ma"]
    reg_lbls = ["CNS\n(R=0)", "Low\n(0–1.5)", "Mod\n(1.5–3.5)", "High\n(>3.5, all)", "High\n(>3.5, ≥5Ma)"]
    x = np.arange(len(reg_keys))
    series_spec = [
        ("PINT_QPI>=4_Volc", "PINT QPI≥4 Volcanic/WR", "#2c3e50", "o", -0.22),
        ("BM_T+_N5_RSE10_Volc", "BM T+ N≥5 RSE≤10 Volcanic/WR", "#7f8c8d", "s", -0.07),
        ("PINT_QPI>=4_GlassSCP", "PINT QPI≥4 Glass+SCP", "#d55e00", "^", 0.08),
        ("BM_T+_N5_RSE10_GlassSCP", "BM T+ N≥5 RSE≤10 Glass+SCP", "#0072b2", "D", 0.23),
    ]
    for skey, slbl, col, mk, dx in series_spec:
        reg_d = res["section_b_regimes"][skey]
        means, lo_e, hi_e = [], [], []
        for rk in reg_keys:
            m = reg_d[rk]["mean"]
            ci = reg_d[rk].get("mean_ci", [np.nan, np.nan])
            means.append(m)
            lo_e.append(max(0.0, m - ci[0]) if np.isfinite(ci[0]) else 0.0)
            hi_e.append(max(0.0, ci[1] - m) if np.isfinite(ci[1]) else 0.0)
        axL.errorbar(x + dx, means, yerr=[lo_e, hi_e], fmt=mk + "-", color=col, capsize=3, lw=1.4, ms=6, label=slbl)
    axL.set_xticks(x)
    axL.set_xticklabels(reg_lbls, fontsize=8.5)
    axL.set_ylabel("Cluster-mean dipole moment (10²² A m²)")
    axL.set_title("(a) Recorder Dichotomy Across Reversal Regimes")
    axL.set_ylim(0, 14.5)
    axL.legend(fontsize=7.8, loc="upper right")

    # Right panel: QPI CNS SingleCrystal enrichment & CNS mean inflation
    q_keys = ["QPI>=0", "QPI>=3", "QPI>=4", "QPI>=5", "QPI>=6"]
    q_x = np.arange(len(q_keys))
    enr = res["section_c_materials"]["cns_qpi_enrichment"]
    scp_cns = [enr[k]["cns_scp_pct"] for k in q_keys]
    scp_non = [enr[k]["non_cns_scp_pct"] for k in q_keys]
    m_all = [enr[k]["cns_mean_all"] for k in q_keys]
    m_volc = [enr[k]["cns_mean_volc"] for k in q_keys]

    axR.bar(q_x - 0.18, scp_cns, width=0.35, color="#d55e00", alpha=0.82, label="SingleCrystal % inside CNS")
    axR.bar(q_x + 0.18, scp_non, width=0.35, color="#999999", alpha=0.82, label="SingleCrystal % outside CNS")
    axR.set_xticks(q_x)
    axR.set_xticklabels(q_keys)
    axR.set_ylabel("SingleCrystal share of sites (%)", color="#b03a00")
    axR.set_ylim(0, 68)
    axR2 = axR.twinx()
    axR2.plot(q_x, m_all, "k-o", lw=2.0, label="CNS mean M (all materials)")
    axR2.plot(q_x, m_volc, "k--s", lw=1.6, label="CNS mean M (Volcanic/WR only)")
    axR2.set_ylabel("CNS mean dipole moment (10²² A m²)")
    axR2.set_ylim(3.5, 11.5)
    axR2.grid(False)
    lines1, labels1 = axR.get_legend_handles_labels()
    lines2, labels2 = axR2.get_legend_handles_labels()
    axR.legend(lines1 + lines2, labels1 + labels2, loc="upper left", fontsize=7.6)
    axR.set_title("(b) QPI Single-Crystal Enrichment Mechanism in CNS")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_material_dichotomy_regimes.png"), dpi=180)
    plt.close(fig)

    # --- Figure 3: 4-Paper Reconciliation Ablation + Zellner-Siow Bayes Factors ---
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.4, 5.4), gridspec_kw={"width_ratios": [1.15, 1.0]})
    abl = res["section_e_ablation_and_augmentation"]
    abl_items = [
        ("step1_Kulakov_65_200_Q4_allMat", "Kulakov 65–200 Ma (QPI≥4, all mat)"),
        ("step3_Kulakov_65_200_Q4_VolcOnly", "  ↳ Volcanic/WR only (65–200 Ma)"),
        ("step4_Kulakov_65_200_Q4_GlassSCPOnly", "  ↳ Glass+SCP only (65–200 Ma)"),
        ("step5_Joint_005_252_Q4_allMat", "Joint 0.05–252 Ma (PINT QPI≥4)"),
        ("step6_Joint_5_252_Q4_allMat", "  ↳ Excl. 0–5 Ma (5–252 Ma)"),
        ("step7_Eid_BM_005_155_T+_N5_RSE10", "Eid 0.05–155 Ma (BM T+ N≥5 RSE≤10)"),
        ("step8_Eid_BM_5_155_T+_N5_RSE10", "  ↳ BM 5–155 Ma (excl. 0–5 Ma)"),
        ("step10_Aug2026_uncorr_Q4_5_252", "PINT+Chi25+Bristol26 (5–252, all)"),
        ("step12_Aug2026_uncorr_Q4_SDplusBaked_5_252", "  ↳ SD+Baked subset (5–252 Ma)"),
    ]
    yy = np.arange(len(abl_items))[::-1]
    axA.axvline(0.0, color="black", lw=1.0, ls="--")
    for idx_y, (k, lbl) in zip(yy, abl_items):
        m = abl[k]
        rc = m["rho_cl"]; rs = m["rho_site"]; ci = m["rho_cl_boot_ci"]
        col = "#d55e00" if ("GlassSCP" in k or "SDplusBaked" in k) else ("#0072b2" if "BM" in k else "#2c3e50")
        axA.errorbar(rc, idx_y, xerr=[[rc - ci[0]], [ci[1] - rc]], fmt="o", color=col, capsize=3, ms=6,
                     label="Study-cluster ρ (95% boot CI)" if idx_y == yy[0] else None)
        axA.scatter(rs, idx_y, marker="x", color="#cc0000", s=36, zorder=5,
                    label="Raw site-level ρ" if idx_y == yy[0] else None)
    axA.set_yticks(yy)
    axA.set_yticklabels([x[1] for x in abl_items], fontsize=8.3)
    axA.set_xlabel("Spearman correlation ρ(R₁₀, M)")
    axA.set_xlim(-1.02, 0.58)
    axA.set_ylim(-0.7, len(abl_items) - 0.1)
    axA.set_title("(a) Ablation Reconciling Prior Conflicting Studies")
    axA.legend(loc="upper left", fontsize=7.8, framealpha=0.92)

    # Right panel: Exact Zellner-Siow log BF10 vs H0
    m_keys = ["H1_R_linear", "H2_CNS_step", "H4_Material", "H3_Young5Ma", "H5_Mat_plus_Young5Ma", "H6_Mat_Young5Ma_R", "H7_Mat_Young5Ma_RxMat"]
    m_lbls = ["H1: R only", "H2: CNS step", "H4: Material", "H3: <5 Ma step", "H5: Mat+<5Ma", "H6: Mat+<5Ma+R", "H7: Mat×R+<5Ma"]
    zs_p4 = res["section_d_bayesian"]["zellner_siow_models"]["PINT_QPI>=4_0_252"]["models"]
    zs_bm = res["section_d_bayesian"]["zellner_siow_models"]["BM_T+_N5_RSE10_0_252"]["models"]
    ym = np.arange(len(m_keys))
    v_p4 = [zs_p4[k]["log_bf10"] for k in m_keys]
    v_bm = [zs_bm[k]["log_bf10"] for k in m_keys]
    axB.axvline(0.0, color="black", lw=1.0, ls="--")
    axB.barh(ym + 0.18, v_p4, height=0.35, color="#2c3e50", alpha=0.88, label="PINT v8.2.0 QPI≥4 (n=174 cl)")
    axB.barh(ym - 0.18, v_bm, height=0.35, color="#0072b2", alpha=0.85, label="Borok-Munich T+ N≥5 RSE≤10 (n=132 cl)")
    axB.set_yticks(ym)
    axB.set_yticklabels(m_lbls, fontsize=8.5)
    axB.set_xlim(-3.5, 8.2)
    axB.set_xlabel("Exact Zellner–Siow log BF₁₀ (vs H₀ constant)")
    axB.set_title("(b) Bayesian Model Comparison (0.05–252 Ma)")
    axB.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_reconciliation_ablation_bf.png"), dpi=180)
    plt.close(fig)
    print("Saved 3 figures to", FIG_DIR)


if __name__ == "__main__":
    main()
