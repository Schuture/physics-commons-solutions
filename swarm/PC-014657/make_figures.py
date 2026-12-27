#!/usr/bin/env python3
"""
Generate 3 publication-quality multi-panel figures for PC-014657 in
submission/PC-014657/figures/ directly from the saved CSV tables.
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
    rf = m6[m6["Net_ACI"].notna()].copy()
    sub = rf.dropna(subset=["Net_ACI", "CLD", "abserr_dT_wang_best"]).copy()
    med = sub["abserr_dT_wang_best"].median()
    in_b = sub[sub["abserr_dT_wang_best"] <= med]
    out_b = sub[sub["abserr_dT_wang_best"] > med]

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.2))

    # (a) Fixed-SST Net_ACI vs CLD split by historical warming match
    ax = axes[0, 0]
    ax.scatter(in_b["CLD"], in_b["Net_ACI"], c="#1f77b4", s=65, edgecolors="k", lw=0.7,
               label=f"In-band hist match (N={len(in_b)}, r={stats.pearsonr(in_b['CLD'], in_b['Net_ACI'])[0]:+.2f})", zorder=4)
    ax.scatter(out_b["CLD"], out_b["Net_ACI"], c="#d62728", marker="s", s=58, edgecolors="k", lw=0.7,
               label=f"Out-of-band (N={len(out_b)}, r={stats.pearsonr(out_b['CLD'], out_b['Net_ACI'])[0]:+.2f})", zorder=4)
    # Regression lines
    for df_g, col, ls in [(in_b, "#1f77b4", "-"), (out_b, "#d62728", "--"), (sub, "0.35", ":")]:
        xs = np.linspace(df_g["CLD"].min() - 0.05, df_g["CLD"].max() + 0.05, 50)
        p1 = np.polyfit(df_g["CLD"], df_g["Net_ACI"], 1)
        ax.plot(xs, np.polyval(p1, xs), color=col, ls=ls, lw=1.6)
    r_all = stats.pearsonr(sub["CLD"], sub["Net_ACI"])[0]
    ax.plot([], [], color="0.35", ls=":", lw=1.6, label=f"All RFMIP (N={len(sub)}, r={r_all:+.2f})")
    for _, r in sub.iterrows():
        if r["model"] in ["CESM2", "MPI-ESM-1-2-HAM", "IPSL-CM6A-LR", "NorESM2-MM", "NorESM2-LM", "UKESM1-0-LL", "CanESM5", "GISS-E2-1-G", "GFDL-CM4"]:
            ax.annotate(r["model"].replace("-GC31-LL", "").replace("-LR", ""),
                        (r["CLD"], r["Net_ACI"]), xytext=(4, 3), textcoords="offset points", fontsize=7.0)
    ax.set_xlabel(r"Total Cloud Feedback $\lambda_{\rm cld}$ (W m$^{-2}$ K$^{-1}$)")
    ax.set_ylabel(r"Fixed-SST $\mathrm{ERF}_{\rm aci}^{\rm net}$ (W m$^{-2}$, Zelinka 2023)")
    ax.set_title("(a) Berkson Conditioning on Fixed-SST CMIP6 ERFaci")
    ax.legend(loc="lower left", frameon=True, framealpha=0.9)
    ax.grid(alpha=0.25)

    # (b) Continuous threshold sweep
    ax = axes[0, 1]
    ax.plot(swp["k_closest"], swp["r_NetACI_CLD"], "o-", color="#1f77b4", lw=2.0, label="Net ERFaci vs Net CLD")
    ax.plot(swp["k_closest"], swp["r_NetACI_SWCLD"], "s--", color="#2ca02c", lw=1.7, label="Net ERFaci vs SW CLD")
    ax.axhline(0, color="k", lw=0.8, alpha=0.5)
    ax.set_xlabel(r"Number of closest-to-HadCRUT5 CMIP6 models retained ($k$)")
    ax.set_ylabel("Pearson correlation $r$")
    ax.set_title("(b) Continuous Historical-Warming Selection Sweep")
    ax.set_ylim(-0.95, 0.35)
    ax.legend(loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # (c) Exact same models: Fixed-SST Net_ACI vs Wang-style historical residual
    ax = axes[1, 0]
    ov = rf.dropna(subset=["Net_ACI", "CLD", "wang_dRc_aer_raw"]).copy()
    if len(ov) >= 5:
        r_fix = stats.pearsonr(ov["CLD"], ov["Net_ACI"])[0]
        r_wng = stats.pearsonr(ov["CLD"], ov["wang_dRc_aer_raw"])[0]
        r_cre = stats.pearsonr(ov["CLD"], ov["hist_dNetCRE_50_00_glb"])[0]
        ax.scatter(ov["CLD"], ov["Net_ACI"], c="#1f77b4", s=60, edgecolors="k", lw=0.6,
                   label=f"True fixed-SST ERFaci (r={r_fix:+.2f})")
        ax.scatter(ov["CLD"], ov["wang_dRc_aer_raw"], c="#ff7f0e", marker="^", s=65, edgecolors="k", lw=0.6,
                   label=f"Wang-style residual dCRE - CLD*dT (r={r_wng:+.2f})")
        xs = np.linspace(ov["CLD"].min() - 0.05, ov["CLD"].max() + 0.05, 50)
        ax.plot(xs, np.polyval(np.polyfit(ov["CLD"], ov["Net_ACI"], 1), xs), color="#1f77b4", lw=1.6)
        ax.plot(xs, np.polyval(np.polyfit(ov["CLD"], ov["wang_dRc_aer_raw"], 1), xs), color="#ff7f0e", ls="--", lw=1.6)
        ax.set_title(f"(c) Fixed-SST ERFaci vs Historical Residual (Same N={len(ov)} Models)")
        ax.set_xlabel(r"Total Cloud Feedback $\lambda_{\rm cld}$ (W m$^{-2}$ K$^{-1}$)")
        ax.set_ylabel(r"Aerosol Cloud Forcing Estimate (W m$^{-2}$)")
        ax.legend(loc="lower left", frameon=True)
        ax.grid(alpha=0.25)

    # (d) Berkson ABC posterior over symmetric intrinsic correlation rho_0 in [-0.7, +0.7]
    ax = axes[1, 1]
    ax.bar(bss["rho0"], bss["post_joint_flat_prior"], width=0.075, color="#4c72b0", edgecolor="k", alpha=0.82,
           label=r"Model-level $N=18$ (9/9 split)")
    ax.plot(bss11["rho0"], bss11["post_joint_flat_prior"], "o-", color="#ff7f0e", lw=1.8, ms=4.5,
            label=r"Family-level $N_{\rm fam}=11$ (6/5)")
    ax.axvline(0.0, color="#2ca02c", ls="--", lw=1.5, label=r"$\rho_0 = 0$")
    p_out_m05 = float(bss.loc[np.isclose(bss["rho0"], -0.5), "P_rout_ge_obs"].iloc[0])
    ax.axvline(-0.5, color="#d62728", ls=":", lw=1.5, label=rf"$\rho_0 = -0.5$ ($N=18: p_{{\rm out}}={p_out_m05:.3f}$)")
    ax.set_xlabel(r"Intrinsic Prior Cross-Model Correlation $\rho_0$")
    ax.set_ylabel("Normalized Posterior Density")
    ax.set_title(r"(d) Symmetric Posterior for Intrinsic $\rho_0 \in [-0.7, +0.7]$")
    ax.legend(loc="upper left", frameon=True, fontsize=7.5)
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
