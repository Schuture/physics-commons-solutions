#!/usr/bin/env python3
"""
Generate 3 publication-quality multi-panel figures for PC-014657 in
figures/ directly from the saved CSV tables.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR  = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 150,
})


def make_fig1():
    m6 = pd.read_csv(os.path.join(DATA_DIR, "master_cmip6_table.csv"))
    swp = pd.read_csv(os.path.join(DATA_DIR, "pillar1_berkson_threshold_sweep.csv"))
    bss = pd.read_csv(os.path.join(DATA_DIR, "berkson_small_sample_N18.csv"))
    bss11 = pd.read_csv(os.path.join(DATA_DIR, "berkson_small_sample_N11_fam.csv"))
    bss17 = pd.read_csv(os.path.join(DATA_DIR, "berkson_small_sample_N17_noHAM.csv"))
    bss10 = pd.read_csv(os.path.join(DATA_DIR, "berkson_small_sample_N10_fam_noHAM.csv"))
    fac = pd.read_csv(os.path.join(DATA_DIR, "pillar1_wang_3factor_factorial.csv"))
    shap = pd.read_csv(os.path.join(DATA_DIR, "pillar1_wang_3factor_shapley.csv"))

    rf = m6[m6["Net_ACI"].notna()].copy()
    sub = rf.dropna(subset=["Net_ACI", "CLD", "abserr_dT_wang_best"]).copy()
    sub_no = sub[sub["model"] != "MPI-ESM-1-2-HAM"].copy()
    med = sub["abserr_dT_wang_best"].median()
    in_b = sub[sub["abserr_dT_wang_best"] <= med]
    out_b = sub[sub["abserr_dT_wang_best"] > med]
    out_b_no = out_b[out_b["model"] != "MPI-ESM-1-2-HAM"]

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.6))

    # (a) Fixed-SST Net_ACI vs CLD split by historical warming match (with & without MPI-ESM-1-2-HAM)
    ax = axes[0, 0]
    ax.scatter(in_b["CLD"], in_b["Net_ACI"], c="#1f77b4", s=65, edgecolors="k", lw=0.7,
               label=f"In-band (N={len(in_b)}, r={stats.pearsonr(in_b['CLD'], in_b['Net_ACI'])[0]:+.2f})", zorder=4)
    ax.scatter(out_b_no["CLD"], out_b_no["Net_ACI"], c="#d62728", marker="s", s=58, edgecolors="k", lw=0.7,
               label=f"Out-of-band excl. MPI-HAM (N={len(out_b_no)}, r={stats.pearsonr(out_b_no['CLD'], out_b_no['Net_ACI'])[0]:+.2f})", zorder=4)
    ham_pt = out_b[out_b["model"] == "MPI-ESM-1-2-HAM"]
    ax.scatter(ham_pt["CLD"], ham_pt["Net_ACI"], c="#ff9896", marker="s", s=95, edgecolors="#8b0000", lw=1.8,
               label=f"Out-of-band incl. MPI-HAM (N={len(out_b)}, r={stats.pearsonr(out_b['CLD'], out_b['Net_ACI'])[0]:+.2f})", zorder=5)
    # Regression lines
    for df_g, col, ls, lw in [
        (in_b, "#1f77b4", "-", 1.7),
        (out_b, "#d62728", "--", 1.6),
        (out_b_no, "#ff7f0e", "-.", 1.5),
        (sub, "0.45", ":", 1.5),
        (sub_no, "0.15", (0, (3, 1, 1, 1)), 1.4),
    ]:
        xs = np.linspace(df_g["CLD"].min() - 0.04, df_g["CLD"].max() + 0.04, 50)
        p1 = np.polyfit(df_g["CLD"], df_g["Net_ACI"], 1)
        ax.plot(xs, np.polyval(p1, xs), color=col, ls=ls, lw=lw)
    r_all = stats.pearsonr(sub["CLD"], sub["Net_ACI"])[0]
    r_all_no = stats.pearsonr(sub_no["CLD"], sub_no["Net_ACI"])[0]
    ax.plot([], [], color="0.45", ls=":", lw=1.5, label=f"All RFMIP (N={len(sub)}, r={r_all:+.2f})")
    ax.plot([], [], color="0.15", ls=(0, (3, 1, 1, 1)), lw=1.4, label=f"Excl. MPI-HAM (N={len(sub_no)}, r={r_all_no:+.2f})")
    for _, r in sub.iterrows():
        if r["model"] in ["CESM2", "MPI-ESM-1-2-HAM", "IPSL-CM6A-LR", "NorESM2-MM", "NorESM2-LM", "UKESM1-0-LL", "CanESM5", "GISS-E2-1-G", "GFDL-CM4"]:
            if r["model"] == "IPSL-CM6A-LR":
                dx, dy = (-52, -2)
            elif r["model"] == "MPI-ESM-1-2-HAM":
                dx, dy = (6, 6)
            else:
                dx, dy = (6, 4)
            fw = "bold" if r["model"] == "MPI-ESM-1-2-HAM" else "normal"
            ax.annotate(r["model"].replace("-GC31-LL", "").replace("-LR", ""),
                        (r["CLD"], r["Net_ACI"]), xytext=(dx, dy), textcoords="offset points",
                        fontsize=7.0, fontweight=fw)
    ax.set_xlabel(r"Total Cloud Feedback $\lambda_{\rm cld}$ (W m$^{-2}$ K$^{-1}$)")
    ax.set_ylabel(r"Fixed-SST $\mathrm{ERF}_{\rm aci}^{\rm net}$ (W m$^{-2}$, Zelinka 2023)")
    ax.set_title("(a) Berkson Split on Fixed-SST CMIP6 ERFaci (With & Without MPI-HAM)")
    ax.set_ylim(-1.76, -0.15)
    ax.set_xlim(-0.32, 1.12)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.9)
    ax.grid(alpha=0.25)

    # (b) Continuous threshold sweep (explicitly showing k=17 vs k=18 MPI-ESM-1-2-HAM jump)
    ax = axes[0, 1]
    ax.plot(swp["k_closest"], swp["r_NetACI_CLD"], "o-", color="#1f77b4", lw=2.0, label="Net ERFaci vs Net CLD")
    ax.plot(swp["k_closest"], swp["r_NetACI_SWCLD"], "s--", color="#2ca02c", lw=1.7, label="Net ERFaci vs SW CLD")
    ax.axhline(0, color="k", lw=0.8, alpha=0.5)
    if 17 in swp["k_closest"].values and 18 in swp["k_closest"].values:
        r17 = float(swp.loc[swp["k_closest"] == 17, "r_NetACI_CLD"].iloc[0])
        r18 = float(swp.loc[swp["k_closest"] == 18, "r_NetACI_CLD"].iloc[0])
        ax.scatter([18], [r18], c="#d62728", s=70, zorder=5)
        ax.annotate(f"k=17 (no HAM)\nr={r17:+.2f}", (17, r17), xytext=(-58, -28),
                    textcoords="offset points", fontsize=7.3,
                    arrowprops=dict(arrowstyle="->", color="0.3", lw=0.9))
        ax.annotate(f"k=18 (+MPI-HAM)\nr={r18:+.2f}", (18, r18), xytext=(-78, 12),
                    textcoords="offset points", fontsize=7.3, color="#8b0000", fontweight="bold",
                    arrowprops=dict(arrowstyle="->", color="#8b0000", lw=0.9))
    ax.set_xlabel(r"Number of closest-to-HadCRUT5 CMIP6 models retained ($k$)")
    ax.set_ylabel("Pearson correlation $r$")
    ax.set_title("(b) Continuous Warming-Selection Sweep (Highlighting k=17 vs 18)")
    ax.set_ylim(-0.95, 0.25)
    ax.legend(loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # (c) 3-Factor Attribution of Historical Anticorrelation (N=42 CMIP6 & Interactive-ACI N=32)
    ax = axes[1, 0]
    fsub = fac[fac["mode"] == "subset_median_raw_resid"]
    sh_m = shap[(shap["mode"] == "subset_median_raw_resid") & (shap["level"] == "model_level")]

    def get_cell(P, R, S):
        row = fsub[(fsub["P_prescribed_incl"] == P) & (fsub["R_resid_sub"] == R) & (fsub["S_inband_sel"] == S)].iloc[0]
        return float(row["r"]), float(row["r2"]), int(row["N"]), float(row["p"])

    bars = [
        ("Int-ACI raw dCRE\n(N=32, uncond.)", *get_cell(0, 0, 0), "#7f7f7f"),
        ("Int-ACI Wang resid.\n(N=32, uncond.)", *get_cell(0, 1, 0), "#ff7f0e"),
        ("All CMIP6 raw dCRE\n(N=42, uncond.)", *get_cell(1, 0, 0), "#9467bd"),
        ("All CMIP6 Wang resid.\n(N=42, uncond.)", *get_cell(1, 1, 0), "#1f77b4"),
        ("Int-ACI Wang resid.\n(N=16, in-band)", *get_cell(0, 1, 1), "#2ca02c"),
        ("All CMIP6 Wang resid.\n(N=21, in-band)", *get_cell(1, 1, 1), "#d62728"),
    ]
    y_pos = np.arange(len(bars))
    r2_vals = [b[2] for b in bars]
    colors = [b[5] for b in bars]
    ax.barh(y_pos, r2_vals, color=colors, edgecolor="k", alpha=0.85, height=0.62)
    for i, (lbl, rv, r2v, nv, pv, _) in enumerate(bars):
        p_txt = "p<0.001" if pv < 0.001 else f"p={pv:.3f}"
        ax.text(r2v + 0.015, i, f"r={rv:+.2f} (r²={r2v:.2f}, {p_txt})", va="center", fontsize=7.5)
    # Inset box with Shapley attribution of the (0,0,0) -> (1,1,1) r^2 gain
    sh_s = float(sh_m.loc[sh_m["factor"] == "S_warming_selection", "shapley_dr2"].iloc[0])
    sh_p = float(sh_m.loc[sh_m["factor"] == "P_prescribed_heterog", "shapley_dr2"].iloc[0])
    sh_r = float(sh_m.loc[sh_m["factor"] == "R_resid_subtraction", "shapley_dr2"].iloc[0])
    sh_s_pct = float(sh_m.loc[sh_m["factor"] == "S_warming_selection", "pct_of_dr2_gain"].iloc[0])
    sh_p_pct = float(sh_m.loc[sh_m["factor"] == "P_prescribed_heterog", "pct_of_dr2_gain"].iloc[0])
    sh_r_pct = float(sh_m.loc[sh_m["factor"] == "R_resid_subtraction", "pct_of_dr2_gain"].iloc[0])
    box_txt = (
        "Shapley Δr² (0.08 → 0.81):\n"
        f"• Warming sel. (S): +{sh_s:.2f} ({sh_s_pct:.0f}%)\n"
        f"• Prescribed (P): +{sh_p:.2f} ({sh_p_pct:.0f}%)\n"
        f"• Resid. sub. (R): +{sh_r:.2f} ({sh_r_pct:.0f}%)"
    )
    ax.text(0.55, 0.14, box_txt, transform=ax.transAxes, fontsize=7.3,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="0.4", alpha=0.92))
    ax.set_yticks(y_pos)
    ax.set_yticklabels([b[0] for b in bars], fontsize=7.6)
    ax.set_xlim(0.0, 1.24)
    ax.set_xlabel(r"Explained Variance $r^2$ vs $\lambda_{\rm cld}$ (CMIP6 Historical)")
    ax.set_title("(c) 3-Factor Attribution of Historical Anticorrelation")
    ax.grid(alpha=0.25, axis="x")

    # (d) Berkson ABC posterior over symmetric intrinsic correlation rho_0 (with vs without MPI-HAM)
    ax = axes[1, 1]
    p18 = float(bss[bss["rho0"] <= -0.5]["post_joint_flat_prior"].sum())
    p17 = float(bss17[bss17["rho0"] <= -0.5]["post_joint_flat_prior"].sum())
    p11 = float(bss11[bss11["rho0"] <= -0.5]["post_joint_flat_prior"].sum())
    p10 = float(bss10[bss10["rho0"] <= -0.5]["post_joint_flat_prior"].sum())
    ax.bar(bss["rho0"], bss["post_joint_flat_prior"], width=0.072, color="#4c72b0", edgecolor="k", alpha=0.55,
           label=rf"With MPI-HAM: $N=18$ ($P(\rho_0\leq -0.5)={p18:.2f}$)")
    ax.plot(bss17["rho0"], bss17["post_joint_flat_prior"], "s-", color="#d62728", lw=2.0, ms=4.8,
            label=rf"No MPI-HAM: $N=17$ ($P(\rho_0\leq -0.5)={p17:.2f}$)")
    ax.plot(bss11["rho0"], bss11["post_joint_flat_prior"], "o--", color="#ff7f0e", lw=1.5, ms=3.8,
            label=rf"With HAM fam: $N_{{\rm fam}}=11$ ($P\leq -0.5={p11:.2f}$)")
    ax.plot(bss10["rho0"], bss10["post_joint_flat_prior"], "^:", color="#9467bd", lw=1.6, ms=4.0,
            label=rf"No HAM fam: $N_{{\rm fam}}=10$ ($P\leq -0.5={p10:.2f}$)")
    ax.axvline(0.0, color="#2ca02c", ls="--", lw=1.2, alpha=0.8)
    ax.axvline(-0.5, color="#8b0000", ls=":", lw=1.4, alpha=0.8)
    ax.set_ylim(0.0, 0.215)
    ax.set_xlabel(r"Intrinsic Prior Cross-Model Correlation $\rho_0$")
    ax.set_ylabel("Normalized Posterior Density")
    ax.set_title(r"(d) Symmetric Posterior for $\rho_0$: With vs Without MPI-HAM")
    ax.legend(loc="upper right", frameon=True, fontsize=7.0, framealpha=0.94)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_berkson_and_wang_audit.png"), dpi=160)
    plt.close(fig)


def make_fig2():
    m6 = pd.read_csv(os.path.join(DATA_DIR, "master_cmip6_table.csv"))
    l1 = pd.read_csv(os.path.join(DATA_DIR, "pillar2_leg1_basestate_to_erfaci.csv"))
    l2 = pd.read_csv(os.path.join(DATA_DIR, "pillar2_leg2_basestate_to_feedback.csv"))
    rf = m6[m6["Net_ACI"].notna()].copy()

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 9.2))

    # (a) Base-state Southern Ocean & Global LWP vs SW_ACI_scat
    ax = axes[0, 0]
    d1 = rf.dropna(subset=["LWP_glb", "SW_ACI_scat"])
    if len(d1) >= 5:
        r_g = stats.pearsonr(d1["LWP_glb"], d1["SW_ACI_scat"])[0]
        ax.scatter(d1["LWP_glb"], d1["SW_ACI_scat"], c="#1f77b4", s=60, edgecolors="k", lw=0.6,
                   label=f"Global LWP (N={len(d1)}, r={r_g:+.2f})")
        xs = np.linspace(d1["LWP_glb"].min(), d1["LWP_glb"].max(), 50)
        ax.plot(xs, np.polyval(np.polyfit(d1["LWP_glb"], d1["SW_ACI_scat"], 1), xs), "#1f77b4", lw=1.6)
        for _, r in d1.iterrows():
            if r["model"] in ["CESM2", "CNRM-CM6-1", "IPSL-CM6A-LR", "GISS-E2-1-G", "MRI-ESM2-0", "MPI-ESM-1-2-HAM", "HadGEM3-GC31-LL", "NorESM2-LM"]:
                ax.annotate(r["model"].replace("-GC31-LL", "").replace("-LR", ""), (r["LWP_glb"], r["SW_ACI_scat"]),
                            xytext=(3, 3), textcoords="offset points", fontsize=7.0)
    ax.set_xlabel(r"Base-State piControl LWP (g m$^{-2}$, ice-audited)")
    ax.set_ylabel(r"Fixed-SST $\mathrm{ERF}_{\rm aci}^{\rm SW,scat}$ (W m$^{-2}$)")
    ax.set_title("(a) Leg 1: Base-State LWP vs SW Scattering ERFaci")
    ax.legend(loc="best")
    ax.grid(alpha=0.25)

    # (b) Full CMIP6: Southern Ocean LWP & SWCRE vs SWCLD feedback (family-colored)
    ax = axes[0, 1]
    d2 = m6.dropna(subset=["LWP_so", "SWCLD"])
    if len(d2) >= 5:
        r_m = stats.pearsonr(d2["LWP_so"], d2["SWCLD"])[0]
        fam_m = d2.groupby("family", as_index=False)[["LWP_so", "SWCLD"]].mean()
        r_f = stats.pearsonr(fam_m["LWP_so"], fam_m["SWCLD"])[0]
        ax.scatter(d2["LWP_so"], d2["SWCLD"], c="#aec7e8", s=38, edgecolors="#1f77b4", lw=0.6,
                   label=f"All CMIP6 models (N={len(d2)}, r={r_m:+.2f})")
        ax.scatter(fam_m["LWP_so"], fam_m["SWCLD"], c="#d62728", s=65, marker="D", edgecolors="k", lw=0.7,
                   label=f"Family means (N_fam={len(fam_m)}, r={r_f:+.2f})")
        xs = np.linspace(d2["LWP_so"].min(), d2["LWP_so"].max(), 50)
        ax.plot(xs, np.polyval(np.polyfit(fam_m["LWP_so"], fam_m["SWCLD"], 1), xs), "#d62728", lw=1.6)
    ax.set_xlabel(r"Southern Ocean ($40^\circ$–$70^\circ$S) Base-State LWP (g m$^{-2}$)")
    ax.set_ylabel(r"SW Cloud Feedback $\lambda_{\rm SW,cld}$ (W m$^{-2}$ K$^{-1}$)")
    ax.set_title("(b) Leg 2: Southern Ocean Base-State LWP vs SW Cloud Feedback")
    ax.legend(loc="best")
    ax.grid(alpha=0.25)

    # (c) Heatmap of base-state predictors across regimes vs ERFaci & cloud feedbacks
    ax = axes[1, 0]
    preds = ["LWP_glb", "LWP_trop", "LWP_nhmid", "LWP_so", "fliq_so", "tau_LWP_prl_h_so", "SWCRE_trop", "SWCRE_so"]
    tgts_1 = ["Net_ACI", "SW_ACI_scat", "ALWP_s6"]
    tgts_2 = ["CLD", "SWCLD", "fbk_HilatTau", "fbk_MarineLo"]
    all_tgts = tgts_1 + tgts_2
    mat = np.full((len(preds), len(all_tgts)), np.nan)
    for i, p in enumerate(preds):
        for j, t in enumerate(tgts_1):
            sub = l1[(l1["predictor"] == p) & (l1["target"] == t)]
            if len(sub):
                mat[i, j] = sub["r"].iloc[0]
        for j, t in enumerate(tgts_2):
            sub = l2[(l2["dataset"] == "Full_CMIP6") & (l2["predictor"] == p) & (l2["target"] == t)]
            if len(sub):
                mat[i, len(tgts_1) + j] = sub["r"].iloc[0]
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-0.8, vmax=0.8, aspect="auto")
    ax.set_xticks(range(len(all_tgts)))
    ax.set_xticklabels(["Net\nACI", "SW\nscat", "ALWP", "Net\nCLD", "SW\nCLD", "Hilat\nTau", "Marine\nLo"], fontsize=8.0)
    ax.set_yticks(range(len(preds)))
    ax.set_yticklabels(["LWP glb", "LWP trop", "LWP NHmid", "LWP SO", "f_liq SO", "tau_LWP SO", "SWCRE trop", "SWCRE SO"], fontsize=8.0)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                ax.text(j, i, f"{mat[i, j]:+.2f}", ha="center", va="center", fontsize=7.2,
                        color="white" if abs(mat[i, j]) > 0.45 else "black")
    ax.axvline(2.5, color="k", lw=1.5)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Pearson $r$")
    ax.set_title("(c) Base-State vs Forcing (Left) & Feedback (Right)")

    # (d) Within-family sister models in (CLD, Net_ACI) space
    ax = axes[1, 1]
    fam_colors = {"NCAR-CAM": "#d62728", "MetOffice-UM": "#1f77b4", "GFDL": "#2ca02c",
                  "CNRM": "#9467bd", "IPSL": "#ff7f0e"}
    for fam, col in fam_colors.items():
        sub = rf[rf["family"] == fam].sort_values("CLD")
        if len(sub) >= 2:
            ax.plot(sub["CLD"], sub["Net_ACI"], "o-", color=col, lw=1.8, ms=7, label=fam)
            for _, r in sub.iterrows():
                ax.annotate(r["model"].replace("-GC31-LL", ""), (r["CLD"], r["Net_ACI"]),
                            xytext=(4, 2), textcoords="offset points", fontsize=7.0, color=col)
    other = rf[~rf["family"].isin(fam_colors.keys())]
    ax.scatter(other["CLD"], other["Net_ACI"], c="0.6", s=40, alpha=0.7, label="Single-model families")
    ax.set_xlabel(r"Total Cloud Feedback $\lambda_{\rm cld}$ (W m$^{-2}$ K$^{-1}$)")
    ax.set_ylabel(r"Fixed-SST $\mathrm{ERF}_{\rm aci}^{\rm net}$ (W m$^{-2}$)")
    ax.set_title("(d) Within-Family Sister Models vs Across-Family Scatter")
    ax.legend(loc="lower left", fontsize=7.5)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_basestate_warmrain_mediation.png"), dpi=160)
    plt.close(fig)


def make_fig3():
    sw = pd.read_csv(os.path.join(DATA_DIR, "theory_feng2026_sweep.csv"))
    ode = pd.read_csv(os.path.join(DATA_DIR, "theory_1d_ode_verification.csv"))
    ph = pd.read_csv(os.path.join(DATA_DIR, "theory_delta_rA_phase_diagram.csv"))
    mc = pd.read_csv(os.path.join(DATA_DIR, "theory_mc_regime_bounds.csv"))

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.0))

    # (a) Validation against Feng 2026 CESM2 & E3SMv2 autoconversion sweep
    ax = axes[0, 0]
    ax.plot(sw["S_aut"], sw["LWP_model_gm2"], "o-", color="#1f77b4", lw=2.0, label="Analytical 2-sink model")
    ax.plot(sw["S_aut"], sw["LWP_Feng2026_CESM2_gm2"], "s--", color="#d62728", lw=1.8, label="Feng et al. (2026) CESM2 (r=0.9996)")
    ax.plot(sw["S_aut"], sw["LWP_Feng2026_E3SM2_gm2"], "^:", color="#2ca02c", lw=1.6, label="Feng et al. (2026) E3SMv2")
    ax.set_xscale("log")
    ax.set_xlabel(r"Autoconversion Scale Factor $S_{\rm aut}$")
    ax.set_ylabel(r"Base-State Global LWP (g m$^{-2}$)")
    ax.set_title("(a) Validation of Two-Sink Budget vs Feng et al. (2026)")
    ax.legend(loc="upper right")
    ax.grid(alpha=0.25)

    # (b) 1D Vertical-Column ODE vs Lumped Algebraic Model
    ax = axes[0, 1]
    for dval, col in [(0.50, "#1f77b4"), (0.70, "#ff7f0e"), (0.85, "#d62728")]:
        sub = ode[np.isclose(ode["delta"], dval)].sort_values("r_A_ode")
        ax.plot(sub["r_A_ode"], sub["alpha_eff_ode"], "o-", color=col, lw=1.8, label=f"1D ODE ($\\delta={dval:.2f}$)")
        ax.plot(sub["r_A_ode"], sub["alpha_eff_lumped"], "--", color=col, lw=1.3, alpha=0.8)
    ax.axhline(2.47, color="k", ls=":", lw=1.2, label=r"KK2000 $\alpha = 2.47$")
    ax.axvspan(0.05, 0.20, color="#2ca02c", alpha=0.14, label=r"Obs $r_A$ ($0.05$--$0.20$)")
    ax.axvspan(0.40, 0.75, color="#d62728", alpha=0.10, label="GCM $r_A$")
    ax.set_xlabel(r"Autoconversion Fraction of Total Rain $r_A = A / P$")
    ax.set_ylabel(r"Effective Precip. LWP Exponent $\alpha_{\rm eff}$")
    ax.set_title("(b) 1D Column ODE (solid) vs Lumped Model (dashed)")
    ax.legend(loc="upper right", fontsize=7.5)
    ax.grid(alpha=0.25)

    # (c) Phase Diagram of FULL 1D Vertical-Column ODE Warm-Rain Coupling across (delta, r_A)
    ax = axes[1, 0]
    piv = ph[ph["case"] == "Obs_ent"].pivot(index="delta", columns="r_A", values="coupling_1d")
    im = ax.imshow(piv.values, cmap="RdBu_r", vmin=-0.30, vmax=0.30, origin="lower", aspect="auto")
    ax.set_xticks(range(len(piv.columns)))
    ax.set_xticklabels([f"{c:.2f}" for c in piv.columns])
    ax.set_yticks(range(len(piv.index)))
    ax.set_yticklabels([f"{r:.2f}" for r in piv.index])
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.values[i, j]
            ax.text(j, i, f"{v:+.3f}", ha="center", va="center", fontsize=7.8,
                    color="white" if abs(v) > 0.17 else "black")
    ax.set_xlabel(r"Autoconversion Rain Fraction $r_A$ (Obs: 0.05–0.20 | GCM: 0.50–0.75)")
    ax.set_ylabel(r"Accretion Rain-Flux Exponent $\delta$")
    ax.set_title(r"(c) 1D Column ODE Coupling (Obs_ent: No Sign Reversal!)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Signed coupling")

    # (d) Multi-Prior 0D vs Full 1D-ODE Monte Carlo Regime Bounds
    ax = axes[1, 1]
    sel = [
        ("1D_ODE_delta_0.00_0.85_full", "GCM_CMIP6",           "1D ODE [0,0.85]\nGCM"),
        ("1D_ODE_delta_0.00_0.85_full", "Obs_Mulmenstadt2026", "1D ODE [0,0.85]\nObs (M26)"),
        ("0D_delta_0.00_0.85_full",     "GCM_CMIP6",           "0D [0,0.85]\nGCM"),
        ("0D_delta_0.00_0.85_full",     "Obs_Mulmenstadt2026", "0D [0,0.85]\nObs (M26)"),
        ("0D_delta_0.75_0.90",          "Obs_Mulmenstadt2026", "0D [0.75,0.90]\nObs (M26)"),
    ]
    y_pos = np.arange(len(sel))
    labels, meds, lo, hi, fracs, cols = [], [], [], [], [], []
    col_map = {"GCM_CMIP6": "#1f77b4", "Obs_Mulmenstadt2026": "#2ca02c"}
    for mp, reg, lbl in sel:
        row = mc[(mc["model_prior"] == mp) & (mc["regime"] == reg)].iloc[0]
        labels.append(lbl)
        m_v = row["coupling_p50"]
        meds.append(m_v)
        lo.append(m_v - row["coupling_p05"])
        hi.append(row["coupling_p95"] - m_v)
        fracs.append(row["frac_anticorr"])
        cols.append("#d62728" if mp == "0D_delta_0.75_0.90" else col_map[reg])
    ax.errorbar(meds, y_pos, xerr=[lo, hi], fmt="o", color="k", ecolor="0.35", elinewidth=1.8, capsize=4, ms=7, zorder=5)
    for yp, m_val, col, frac in zip(y_pos, meds, cols, fracs):
        ax.scatter([m_val], [yp], color=col, s=75, zorder=6)
        ax.text(m_val, yp + 0.22, f"P(anti)={frac*100:.0f}%", ha="center", fontsize=7.6)
    ax.axvline(0.0, color="k", ls="--", lw=1.0)
    ax.set_ylim(-0.5, len(sel) - 0.25)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.set_xlabel(r"Signed Warm-Rain Coupling (W m$^{-2}$ K$^{-1/2}$ per $\ln k_{\rm aut}$; 5–95% CI)")
    ax.set_title("(d) 1D ODE vs 0D Prior Sensitivity (GCM vs Obs)")
    ax.grid(alpha=0.25, axis="x")

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_condensate_budget_theory.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Figures generated successfully in", FIG_DIR)
