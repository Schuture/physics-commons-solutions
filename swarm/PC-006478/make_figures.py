"""
Generate publication-grade diagnostic figures for PC-006478 from the saved
outputs in results/.
"""
from __future__ import annotations
import argparse
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from halo_physics import build_thick_disk_interpolator
from analyze_sparc_outliers import load_sparc, signed_sq, freeman_proxy_rescale


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(description="Generate diagnostic figures for PC-006478")
    parser.add_argument("--data-dir", default=os.path.join(script_dir, "data"))
    parser.add_argument("--results-dir", default=os.path.join(script_dir, "results"))
    parser.add_argument("--fig-dir", default=os.path.join(script_dir, "figures"))
    args = parser.parse_args()

    out_dir = args.results_dir
    fig_dir = args.fig_dir
    os.makedirs(fig_dir, exist_ok=True)

    summary = json.load(open(os.path.join(out_dir, "summary_PC006478.json")))
    all175 = pd.read_csv(os.path.join(out_dir, "sparc_baseline_all175.csv"))
    outliers = pd.read_csv(os.path.join(out_dir, "sparc_outliers_19.csv"))
    mc_ab = pd.read_csv(os.path.join(out_dir, "outliers_mc_ablation.csv"))
    dwarfs = all175[all175["ss20_cut"] & all175["dwarf"]].copy()

    # ------------------------------------------------------------------
    # Figure 1: (eta_bar, eta_rot) plane with exact LCDM envelopes + shifts
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8.2, 6.2), dpi=160)
    eb_grid = np.linspace(0.02, 0.94, 300)

    ax.plot(eb_grid, np.minimum(1.05, 0.673 / np.sqrt(1.0 - eb_grid)), "k-", lw=2.0, label=r"$\Lambda$CDM NFW median ($\eta_{\rm DM}=0.67$)")
    ax.fill_between(
        eb_grid,
        np.minimum(1.05, 0.531 / np.sqrt(1.0 - eb_grid)),
        np.minimum(1.05, 0.78 / np.sqrt(1.0 - eb_grid)),
        color="gray", alpha=0.18, label=r"NFW $-2\sigma$ to $+1\sigma$"
    )
    ax.plot(eb_grid, np.minimum(1.05, 0.38 / np.sqrt(1.0 - eb_grid)), "C0--", lw=2.0, label=r"NIHAO / Feedback boundary ($\eta_{\rm DM}=0.38$)")
    ax.plot(eb_grid, np.minimum(1.05, 0.35 / np.sqrt(1.0 - eb_grid)), "C0:", lw=1.4, label=r"coreNFW ($r_c=1.75 R_e, -2\sigma\,c$, $\eta_{\rm DM}=0.35$)")

    for c_inv in [0.05, 0.12, 0.25]:
        er_inv = np.sqrt(c_inv / np.maximum(eb_grid, 0.02))
        mask = (er_inv >= 0.18) & (er_inv <= 1.02)
        ax.plot(eb_grid[mask], er_inv[mask], color="crimson", ls="-.", lw=0.8, alpha=0.35)
    ax.text(0.70, 0.28, r"$\eta_{\rm bar}\eta_{\rm rot}^2=\mathrm{const}$" + "\n(kinematic error trajectories)", color="crimson", fontsize=8.5, ha="center")

    q_styles = {1: ("#1f77b4", "o", "SPARC dwarfs Q=1 (N=54)"),
                2: ("#ff7f0e", "s", "SPARC dwarfs Q=2 (N=34)"),
                3: ("#d62728", "^", "SPARC dwarfs Q=3 (N=6)")}
    for qv, (col, mk, lab) in q_styles.items():
        sub = dwarfs[dwarfs["Q"] == qv]
        ax.scatter(np.clip(sub["eta_bar"], 0.04, 1.35), sub["eta_rot"], c=col, marker=mk, s=36, edgecolor="k", lw=0.4, alpha=0.85, label=lab, zorder=4)

    m3 = mc_ab[mc_ab["model"] == "M3_full_blue_HIproxy"].set_index("Galaxy")
    label_offsets = {
        "D631-7": (0.015, 0.008),
        "NGC0055": (0.018, -0.004),
        "DDO161": (0.018, -0.025),
        "UGC07125": (-0.105, -0.026),
        "IC2574": (0.015, -0.018),
        "UGC05750": (0.015, 0.005),
        "UGC06818": (0.015, -0.018),
        "UGC07577": (0.015, -0.018),
        "UGC05005": (0.015, -0.018),
    }
    for _, r in outliers.iterrows():
        g = r["Galaxy"]
        if g in ("CamB", "UGC02455"):
            ax.text(1.33, r["eta_rot"] + (0.018 if g == "UGC02455" else -0.028), f"{g} (η_bar={r['eta_bar']:.1f})", fontsize=7.2, ha="right", color="0.2")
            continue
        x0, y0 = min(r["eta_bar"], 1.35), r["eta_rot"]
        x1, y1 = min(m3.loc[g, "eta_bar_med"], 1.35), m3.loc[g, "eta_rot_med"]
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="->", color="0.3", lw=0.9, alpha=0.7), zorder=3)
        if g in label_offsets:
            dx, dy = label_offsets[g]
            ax.text(x0 + dx, y0 + dy, g, fontsize=7.5, color="0.15", zorder=6)

    ax.axvline(1.0, color="k", ls=":", lw=1.0, alpha=0.6)
    ax.set_xlim(0.03, 1.40)
    ax.set_ylim(0.20, 1.05)
    ax.set_xlabel(r"Inner baryonic fraction proxy $\eta_{\rm bar} = (V_{\rm bar}(r_{\rm fid})/V_{\rm fid})^2$", fontsize=11)
    ax.set_ylabel(r"Rotation-curve shape $\eta_{\rm rot} = V_{\rm fid}/V_{\rm max}$", fontsize=11)
    ax.set_title(r"SPARC Dwarf Galaxies ($N=94$) in the $(\eta_{\rm bar}, \eta_{\rm rot})$ Plane & M0$\to$M3 Systematic Shifts", fontsize=11.5)
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.92)
    ax.grid(alpha=0.22)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_eta_plane_envelopes.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 2: Backward MC Ablation + Population Forward Mock Diagnostics (2x2)
    # ------------------------------------------------------------------
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.4, 9.8), dpi=160)

    mc_keys = ["M1_obs", "M1b_blueSPS", "M2_thickHI", "M3_thick_AD", "M3_full_blue_HIproxy", "M4_nc5", "M4_nc10"]
    mc_labs = ["M1\nObs errs", "M1b\nBlue SPS", "M2\nThick HI", "M3\n+AD", "M3+\nBlue+Proxy", "M4\n+5 km/s NC", "M4\n+10 km/s NC"]
    x = np.arange(len(mc_keys))
    q12_1s = [summary["mc_summary"][k]["n_1sig_below_038_Q12"] for k in mc_keys]
    q12_2s = [summary["mc_summary"][k]["n_2sig_below_038_Q12"] for k in mc_keys]
    q1_1s = [summary["mc_summary"][k]["n_1sig_below_038_Q1"] for k in mc_keys]

    w = 0.25
    ax1.bar(x - w, q12_1s, width=w, label=r"$Q\leq 2$, $>1\sigma$ below $\eta_{\rm DM}=0.38$", color="#ff9896", edgecolor="k", lw=0.5)
    ax1.bar(x, q12_2s, width=w, label=r"$Q\leq 2$, $>2\sigma$ below $\eta_{\rm DM}=0.38$", color="#d62728", edgecolor="k", lw=0.5)
    ax1.bar(x + w, q1_1s, width=w, label=r"$Q=1$, $>1\sigma$ below $\eta_{\rm DM}=0.38$ ($>2\sigma$: 0 in all)", color="#1f77b4", edgecolor="k", lw=0.5)
    ax1.set_xticks(x)
    ax1.set_xticklabels(mc_labs, fontsize=8.5)
    ax1.set_ylabel("Surviving SPARC outlier count (88 Q≤2 / 54 Q=1)", fontsize=9.5)
    ax1.set_title("(a) Backward Correlated Uncertainty Ablation", fontsize=11)
    ax1.set_ylim(0, 7.5)
    ax1.legend(fontsize=8.0, loc="upper right")
    ax1.grid(axis="y", alpha=0.25)

    pm = summary["population_forward_mocks"]
    sc_keys_b = [
        ("NFW_sym_only", "NFW\nsym"),
        ("NFW_thAD_nc10", "NFW\n+thAD+10"),
        ("NFW_thAD_dis10_nc7", "NFW\n+10%d+7"),
        ("NFW_thAD_nc15", "NFW\n+thAD+15"),
        ("NFW_thAD_dis15_nc10", "NFW\n+15%d+10"),
        ("coreNFW_mix_sym_only", "cNFW mix\nsym"),
        ("coreNFW_mix_thickAD", "cNFW mix\n+thAD"),
        ("coreNFW_mix_thAD_nc10", "cNFW mix\n+thAD+10"),
        ("coreNFW_mix_thAD_blue", "cNFW mix\n+blue+5"),
        ("coreNFW175_sym_only", "cNFW[.5,1]\nsym"),
        ("coreNFW175_thickAD", "cNFW[.5,1]\n+thAD"),
        ("coreNFW175_thAD_nc10", "cNFW[.5,1]\n+thAD+10"),
        ("DC14_sym_only", "DC14\nsym"),
    ]
    xp = np.arange(len(sc_keys_b))
    means_all = [pm["scenarios"][k]["all94_etadm038"]["mean"] for k, _ in sc_keys_b]
    stds_all = [pm["scenarios"][k]["all94_etadm038"]["std"] for k, _ in sc_keys_b]
    means_r2 = [pm["scenarios"][k]["all94_reg2_r045_b040"]["mean"] for k, _ in sc_keys_b]
    stds_r2 = [pm["scenarios"][k]["all94_reg2_r045_b040"]["std"] for k, _ in sc_keys_b]

    ax2.errorbar(xp - 0.14, means_all, yerr=stds_all, fmt="o", color="#1f77b4", capsize=2.5, lw=1.4, ms=5, label=r"All 94 ($\eta_{\rm DM}<0.38, \eta_{\rm rot}<0.65$)")
    ax2.axhline(pm["observed"]["all94_etadm038"], color="#1f77b4", ls="--", lw=1.3, label=f"SPARC obs = {pm['observed']['all94_etadm038']}")
    ax2.errorbar(xp + 0.14, means_r2, yerr=stds_r2, fmt="s", color="#d62728", capsize=2.5, lw=1.4, ms=5, label=r"Regime II ($\eta_{\rm rot}<0.45, \eta_{\rm bar}>0.40$)")
    ax2.axhline(pm["observed"]["all94_reg2_r045_b040"], color="#d62728", ls=":", lw=1.3, label=f"SPARC Reg II obs = {pm['observed']['all94_reg2_r045_b040']}")
    ax2.set_xticks(xp)
    ax2.set_xticklabels([lab for _, lab in sc_keys_b], fontsize=7.2, rotation=32, ha="right")
    ax2.set_ylabel("Predicted outliers per 94-dwarf catalog", fontsize=9.5)
    ax2.set_title(f"(b) Uniform-$Q$ Forward Mocks: Total & Regime II ($N_{{\\rm rep}}={pm['n_rep']}$)", fontsize=11)
    ax2.set_ylim(0, 33)
    ax2.legend(fontsize=7.5, loc="upper left", ncol=2)
    ax2.grid(axis="y", alpha=0.25)

    # Panels (c) and (d): Q=1 vs Q>=2 split & eta_bar > 1 diagnostic across uniform-Q & Q-stratified mocks
    all_sc = {**pm["scenarios"], **pm.get("q_stratified_diagnostics", {})}
    diag_keys = [
        ("coreNFW_mix_sym_only", "cNFW mix\nsym"),
        ("coreNFW_mix_thAD_nc10", "cNFW mix\n+thAD+10"),
        ("coreNFW_mix_thAD_blue", "cNFW mix\n+blue+5"),
        ("coreNFW175_sym_only", "cNFW[.5,1]\nsym"),
        ("coreNFW175_thickAD", "cNFW[.5,1]\n+thAD"),
        ("coreNFW175_thAD_nc10", "cNFW[.5,1]\n+thAD+10"),
        ("DC14_sym_only", "DC14\nsym"),
        ("Qstrat_mix_q1nc0_q23nc10", "Qstrat:\nQ1 nc=0"),
        ("Qstrat_mix_q1sym_q23nc10", "Qstrat:\nQ1 sym"),
        ("Qstrat_mix_q1nc0_q23f15", "Qstrat:\nQ23 0.15Vm"),
        ("Qstrat_mix_q1nc0_q23f15d10", "Qstrat:\n+10%d Q23"),
    ]
    xd = np.arange(len(diag_keys))
    q1_m = [all_sc[k]["Q1_etadm038"]["mean"] for k, _ in diag_keys]
    q1_s = [all_sc[k]["Q1_etadm038"]["std"] for k, _ in diag_keys]
    q23_m = [all_sc[k]["Q23_etadm038"]["mean"] for k, _ in diag_keys]
    q23_s = [all_sc[k]["Q23_etadm038"]["std"] for k, _ in diag_keys]

    ax3.errorbar(xd - 0.14, q1_m, yerr=q1_s, fmt="o", color="#1f77b4", capsize=2.8, lw=1.4, ms=5.2, label="Mock Q=1 outliers (54 dwarfs)")
    ax3.axhline(pm["observed"]["Q1_etadm038"], color="#1f77b4", ls="--", lw=1.3, label=f"SPARC Q=1 obs = {pm['observed']['Q1_etadm038']}")
    ax3.errorbar(xd + 0.14, q23_m, yerr=q23_s, fmt="s", color="#ff7f0e", capsize=2.8, lw=1.4, ms=5.2, label=r"Mock $Q\geq 2$ outliers (40 dwarfs)")
    ax3.axhline(pm["observed"]["Q23_etadm038"], color="#ff7f0e", ls=":", lw=1.4, label=f"SPARC Q≥2 obs = {pm['observed']['Q23_etadm038']}")
    ax3.axvline(6.5, color="0.45", ls="-.", lw=1.0)
    ax3.text(3.0, 18.2, "Uniform-Q cored mocks", fontsize=8.2, ha="center", color="0.3")
    ax3.text(8.5, 18.2, "Q-stratified checks", fontsize=8.2, ha="center", color="0.3")
    ax3.set_xticks(xd)
    ax3.set_xticklabels([lab for _, lab in diag_keys], fontsize=7.5, rotation=28, ha="right")
    ax3.set_ylabel("Predicted outlier count by quality flag Q", fontsize=9.5)
    ax3.set_title("(c) Quality-Stratified Diagnostic: Q=1 Overprediction & Q≥2 Split", fontsize=11)
    ax3.set_ylim(0, 19.8)
    ax3.legend(fontsize=7.6, loc="lower left", ncol=2)
    ax3.grid(axis="y", alpha=0.25)

    gt1_m = [all_sc[k]["all94_etabar_gt1"]["mean"] for k, _ in diag_keys]
    gt1_s = [all_sc[k]["all94_etabar_gt1"]["std"] for k, _ in diag_keys]
    gt1_q1_m = [all_sc[k]["Q1_etabar_gt1"]["mean"] for k, _ in diag_keys]

    ax4.errorbar(xd - 0.12, gt1_m, yerr=gt1_s, fmt="D", color="#d62728", capsize=2.8, lw=1.4, ms=5.2, label=r"Mock All 94 $\eta_{\rm bar}>1$")
    ax4.axhline(pm["observed"]["all94_etabar_gt1"], color="#d62728", ls="--", lw=1.3, label=f"SPARC obs = {pm['observed']['all94_etabar_gt1']}")
    ax4.plot(xd + 0.12, gt1_q1_m, "^", color="#1f77b4", ms=5.5, label=r"Mock Q=1 $\eta_{\rm bar}>1$ (obs = 0)")
    ax4.axhline(0.0, color="#1f77b4", ls=":", lw=1.0, alpha=0.7)
    ax4.axvline(6.5, color="0.45", ls="-.", lw=1.0)
    ax4.text(2.9, 9.7, "Uniform-Q cored mocks", fontsize=8.2, ha="center", color="0.3")
    ax4.text(8.5, 7.1, "Q-stratified checks", fontsize=8.2, ha="center", color="0.3")
    ax4.set_xticks(xd)
    ax4.set_xticklabels([lab for _, lab in diag_keys], fontsize=7.5, rotation=28, ha="right")
    ax4.set_ylabel(r"Predicted galaxies with $\eta_{\rm bar} > 1$", fontsize=9.5)
    ax4.set_title(r"(d) Unphysical $\eta_{\rm bar}>1$ Diagnostic", fontsize=11)
    ax4.set_ylim(-0.3, 10.6)
    ax4.legend(fontsize=7.8, loc="upper right")
    ax4.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_population_mocks_and_ablation.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 3: MCMC SN energetics + D631-7 rotation curve audit
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0), dpi=160)

    q_map = dict(zip(outliers["Galaxy"], outliers["Q"]))
    # Explicit per-galaxy offsets in (dx_linear, dy_factor) to avoid label overlap (esp. UGC05005 / DDO161)
    fig3_offsets = {
        "D631-7":   (0.18, 1.08, "left"),
        "DDO161":   (0.18, 1.18, "left"),
        "UGC05005": (-0.18, 0.72, "right"),
        "NGC0055":  (0.18, 0.90, "left"),
        "UGC07125": (0.15, 1.05, "left"),
        "UGC05750": (0.18, 1.08, "left"),
        "IC2574":   (0.18, 1.10, "left"),
        "CamB":     (0.18, 1.06, "left"),
        "UGC06818": (-0.18, 0.75, "right"),
    }
    for rec in summary["mcmc_corenfw_shmr"]:
        g = rec["Galaxy"]
        qv = q_map[g]
        col = {1: "#1f77b4", 2: "#ff7f0e", 3: "#d62728"}[qv]
        mk = {1: "o", 2: "s", 3: "^"}[qv]
        xval = rec["eta_rc"]["med"]
        yval = rec["eps_SN_Reff_pct"]["med"]
        xerr = [[xval - rec["eta_rc"]["p16"]], [rec["eta_rc"]["p84"] - xval]]
        yerr = [[yval - rec["eps_SN_Reff_pct"]["p16"]], [rec["eps_SN_Reff_pct"]["p84"] - yval]]
        ax1.errorbar(xval, yval, xerr=xerr, yerr=yerr, fmt=mk, color=col, ecolor=col, alpha=0.85, capsize=2, ms=6)
        if g in fig3_offsets:
            dx, yfac, ha = fig3_offsets[g]
            ax1.text(xval + dx, yval * yfac, g, fontsize=7.5, ha=ha, zorder=6)

    d_aud = summary["d631_7_proxy_audit"]
    ax1.plot([r["cNFW_rc_Re"] for r in d_aud], [r["cNFW_epsSN_pct"] for r in d_aud], "k-o", ms=3.5, lw=1.2, label=r"D631-7 ($R_g/R_d: 2.0\to 3.5$ + thick HI + AD)")
    ax1.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax1.axhline(10.0, color="gray", ls="--", lw=1.0, label=r"$\epsilon_{\rm SN}(<R_e) = 1\%, 10\%$")
    ax1.axvline(1.75, color="green", ls="-.", lw=1.1, label=r"Read+16 standard $r_c = 1.75 R_e$")
    ax1.set_yscale("log")
    ax1.set_xlim(0.3, 10.0)
    ax1.set_ylim(0.01, 40.0)
    ax1.set_xlabel(r"Cosmological coreNFW core ratio $r_c / R_{\rm eff}$", fontsize=10)
    ax1.set_ylabel(r"Required SN coupling $\epsilon_{\rm SN}(<R_{\rm eff})$ [%]", fontsize=10)
    ax1.set_title("(a) Cosmological coreNFW (DM14+Moster13) Energetics", fontsize=11)
    ax1.legend(fontsize=7.8, loc="lower right")
    ax1.grid(alpha=0.25)

    meta, rc = load_sparc(args.data_dir)
    m_d = meta[meta["Galaxy"] == "D631-7"].iloc[0]
    g_d = rc[rc["Galaxy"] == "D631-7"].sort_values("R")
    R = g_d["R"].values; V = g_d["Vobs"].values; eV = g_d["e_Vobs"].values
    Vg = g_d["Vgas"].values; Vd = g_d["Vdisk"].values
    Vbar_nom = np.sqrt(signed_sq(Vg) + 0.5 * signed_sq(Vd))

    thick_exp = build_thick_disk_interpolator("exp", n_zeros=40)
    rg35 = 3.5 * m_d["Rdisk"]
    pfac = freeman_proxy_rescale(R, m_d["Rdisk"], 3.5)
    soft = np.clip(thick_exp(np.column_stack([np.clip(R / rg35, 0.05, 15.0), np.full_like(R, 0.25)])), 0.3, 1.0)
    Vbar_rev = np.sqrt(signed_sq(Vg) * pfac * soft + 0.35 * signed_sq(Vd))
    V_ad = np.sqrt(V ** 2 + (8.0 ** 2) * (R / rg35))

    ax2.errorbar(R, V, yerr=eV, fmt="ko", ms=4.5, capsize=2, label="SPARC $V_{\\rm obs}$ (2D WSRT $57.7''$ beam)")
    ax2.plot(R, V_ad, "C0s--", ms=4, lw=1.3, label=r"$V_{\rm circ}$ w/ AD ($\sigma_{\rm HI}=8\,$km/s)")
    ax2.plot(R, Vbar_nom, "C3-", lw=1.8, label=r"SPARC $V_{\rm bar}$ (thin $R_g=2R_d$, $\Upsilon_d=0.5$)")
    ax2.plot(R, Vbar_rev, "C2--", lw=1.8, label=r"Revised $V_{\rm bar}$ (thick $R_g=3.5R_d$, $\Upsilon_d=0.35$)")
    ax2.axvline(2.0 * (np.max(V) / 70.0), color="gray", ls=":", lw=1.2, label=r"$r_{\rm fid} = 1.67\,$kpc (beam $b_{\rm maj}=2.16\,$kpc)")
    ax2.set_xlabel("Galactocentric radius $R$ [kpc]", fontsize=10)
    ax2.set_ylabel("Circular velocity $V$ [km/s]", fontsize=10)
    ax2.set_title("(b) Cleanest Q=1 Outlier D631-7: Baryon Proxy & AD Audit", fontsize=11)
    ax2.legend(fontsize=7.8, loc="lower right")
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_mcmc_energetics_and_d631_7.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 4: Full 94-Dwarf Bulk eta_DM Empirical CDFs (All, Q=1, Q>=2)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.6), dpi=160, sharey=True)
    pm = summary["population_forward_mocks"]
    all_sc = {**pm["scenarios"], **pm.get("q_stratified_diagnostics", {})}
    obs_subsets = [
        ("all94", dwarfs["eta_dm"].values, "(a) All SPARC Dwarfs ($N=94$)"),
        ("Q1", dwarfs[dwarfs["Q"] == 1]["eta_dm"].values, r"(b) High-Quality $Q=1$ Dwarfs ($N=54$)"),
        ("Q23", dwarfs[dwarfs["Q"] >= 2]["eta_dm"].values, r"(c) Lower-Quality $Q\geq 2$ Dwarfs ($N=40$)"),
    ]
    curve_specs = [
        ("NFW_sym_only", "NFW sym", "#7f7f7f", "--", 1.6),
        ("coreNFW175_sym_only", "cNFW[.5,1] sym", "#d62728", "-.", 1.8),
        ("DC14_sym_only", "DC14 sym", "#9467bd", ":", 1.9),
        ("coreNFW_mix_thAD_nc10", "cNFW mix+10", "#1f77b4", "-", 2.0),
        ("Qstrat_mix_q1nc0_q23f15d10", "Qstrat+10%d", "#2ca02c", "-", 1.8),
    ]
    y_cdf = np.linspace(0.0, 1.0, 101)
    for ax, (sub_key, obs_vals, title) in zip(axes, obs_subsets):
        xs = np.sort(obs_vals)
        ys = np.arange(1, len(xs) + 1) / len(xs)
        ax.step(xs, ys, where="post", color="k", lw=2.3, label=f"SPARC (med={np.median(obs_vals):.3f})", zorder=6)
        for sc_key, lab, col, ls, lw in curve_specs:
            bk = all_sc[sc_key]["bulk_eta_dm"][sub_key]
            ax.plot(bk["cdf_quantiles_0_100"], y_cdf, color=col, ls=ls, lw=lw,
                    label=f"{lab} ({bk['med_mean']:.3f}, $p$={bk['ks_p_mc']:.3f})")
        ax.axvline(0.38, color="0.35", ls=":", lw=1.1, alpha=0.8)
        ax.axhline(0.5, color="0.65", ls=":", lw=0.8, alpha=0.7)
        ax.text(0.365, 0.42, r"$\eta_{\rm DM}=0.38$", fontsize=7.6, ha="right", color="0.3")
        ax.set_xlim(0.0, 1.02)
        ax.set_ylim(0.0, 1.02)
        ax.set_xlabel(r"Dimensionless inner DM speed $\eta_{\rm DM} = \eta_{\rm rot}\sqrt{1-\eta_{\rm bar}}$", fontsize=9.5)
        ax.set_title(title, fontsize=10.5)
        ax.legend(fontsize=6.8, loc="upper left", framealpha=0.92)
        ax.grid(alpha=0.22)
    axes[0].set_ylabel("Empirical cumulative fraction", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_bulk_etadm_distributions.png"))
    plt.close(fig)
    print("Saved 4 figures to", fig_dir)


if __name__ == "__main__":
    main()
