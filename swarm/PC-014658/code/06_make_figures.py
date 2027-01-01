#!/usr/bin/env python3
"""
Publication-grade figures for PC-014658 saved to figures/.
Reads ONLY compact bundles in data/ and CSV tables in results/ (~4 seconds).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES  = os.path.join(BASE, "results")
FIG  = os.path.join(BASE, "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.3, "axes.titlesize": 10.2, "axes.labelsize": 9.3,
    "legend.fontsize": 7.8, "figure.dpi": 180, "axes.grid": True, "grid.alpha": 0.25
})

VARS7 = ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre"]
LABELS7 = ["NET\nAll-Sky", "SW\nAll-Sky", "LW\nAll-Sky", "SW\nClear", "LW\nClear", "SW\nCRE", "LW\nCRE"]

def main():
    df_gap = pd.read_csv(f"{RES}/coupled_gap_budget.csv")
    df_obs = pd.read_csv(f"{RES}/obs_ceres_trends.csv")
    df_c14 = pd.read_csv(f"{RES}/closure_4way_2001_2014.csv")
    df_rf  = pd.read_csv(f"{RES}/rfmip_forcing_feedback_2001_2025.csv")
    df_ecs = pd.read_csv(f"{RES}/model_ecs_pattern_table.csv")
    df_cm  = pd.read_csv(f"{RES}/ceres_cloud_masking_budget.csv")

    # =========================================================================
    # FIGURE 1: Global All-Component Gap Budget (2001-2024) + Annual Anomaly Timeseries
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 4.9), gridspec_kw={"width_ratios": [1.22, 1.0]})

    ax = axes[0]
    g24 = df_gap[(df_gap.window == "2001_2024") & (df_gap.region == "GLB")].set_index("var").loc[VARS7]
    x = np.arange(len(VARS7)); w = 0.35
    ax.bar(x - w/2, g24["obs"], width=w, color="#1b4f72", label="CERES-EBAF Ed4.2.1 (2001–2024)", zorder=3)
    ax.errorbar(x - w/2, g24["obs"], yerr=1.96*g24["obs_se_nw"], fmt="none", ecolor="black", elinewidth=1.2, capsize=3, zorder=4)
    ax.bar(x + w/2, g24["mod_fam"], width=w, color="#e67e22", alpha=0.88,
           label=f"CMIP6 hist+ssp245 (N={int(g24['n_models'].iloc[0])}, {int(g24['n_families'].iloc[0])} fam)", zorder=3)
    ax.vlines(x + w/2, g24["mod_p10"], g24["mod_p90"], color="#784212", linewidth=2.3, zorder=4, label="CMIP6 10–90% spread")
    ax.errorbar(x + w/2 + 0.09, g24["mod_fam"], yerr=1.96*g24["sd_iv_pic"], fmt="none", ecolor="#566573",
                elinewidth=1.2, capsize=2.5, zorder=4, label="piControl ±1.96σ internal var.")
    for i, v in enumerate(VARS7):
        gap = g24.loc[v, "gap_fam"]
        ziv = g24.loc[v, "z_gap_vs_iv"]
        y_top = max(g24.loc[v, "obs"] + 1.96*g24.loc[v, "obs_se_nw"], g24.loc[v, "mod_p90"], 0) + 0.04
        ax.text(i, y_top, f"Δ={gap:+.2f}\n({ziv:+.1f}σ)", ha="center", va="bottom", fontsize=7.3, fontweight="bold",
                color="#922b21" if abs(ziv) >= 3.0 else "#2c3e50")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(LABELS7)
    ax.set_ylabel("Linear Trend (W m⁻² decade⁻¹)")
    ax.set_title("(a) Global TOA Trend Budget: CERES Ed4.2.1 vs CMIP6 (2001–2024)")
    ax.legend(loc="lower left", ncol=2, frameon=True, framealpha=0.95)
    ax.set_ylim(-0.90, 1.32)

    # Panel B: Annual global anomaly time series from compact bundle
    ax = axes[1]
    c421 = pd.read_csv(f"{DATA}/ceres_ebaf_4_2_1_regional_monthly.csv.gz")
    bc = np.load(f"{DATA}/cmip6_monthly_bundle.npz", allow_pickle=False)
    c_vals, c_off, c_len = bc["vals"], bc["offset"], bc["length"]
    c_y0, c_m0 = bc["y0"], bc["m0"]
    c_mod, c_exp, c_var, c_reg = bc["col_model"], bc["col_exp"], bc["col_var"], bc["col_region"]
    yrs_axis = np.arange(2001, 2025)
    for v, col, lbl in [("S_all", "#c0392b", "SW All-Sky (ASR)"), ("N_all", "#1f618d", "NET All-Sky (EEI)"), ("L_all", "#1e8449", "LW All-Sky (−OLR)")]:
        sc = c421[(c421.region == "GLB") & (c421["var"] == v) & (c421.year >= 2001) & (c421.year <= 2024)]
        yc = sc.groupby("year")["val"].mean()
        yc = yc - yc.loc[2001:2005].mean()
        ax.plot(yc.index, yc.values, color=col, lw=2.2, marker="o", ms=3.0, label=f"CERES {lbl}")
        # Gather model annual means from bundle
        by_mod = {}
        mask_i = np.where((c_exp == "hist_ssp245") & (c_reg == "GLB") & (c_var == v))[0]
        for idx in mask_i:
            y0, m0, ln = int(c_y0[idx]), int(c_m0[idx]), int(c_len[idx])
            if y0 <= 2001 and (y0 + (m0 - 1 + ln - 1)//12) >= 2024:
                i0 = (2001 - y0)*12 + (1 - m0)
                seg = c_vals[c_off[idx]+i0 : c_off[idx]+i0+24*12].reshape(24, 12).mean(axis=1)
                seg = seg - seg[:5].mean()
                by_mod.setdefault(str(c_mod[idx]), []).append(seg)
        mat = np.stack([np.mean(vlist, axis=0) for vlist in by_mod.values()], axis=0)
        ax.plot(yrs_axis, mat.mean(axis=0), color=col, lw=1.4, ls="--", alpha=0.9)
        ax.fill_between(yrs_axis, np.percentile(mat, 10, axis=0), np.percentile(mat, 90, axis=0), color=col, alpha=0.12)
    ax.axhline(0, color="black", lw=0.7)
    ax.axvline(2014.5, color="grey", ls=":", lw=1.0)
    ax.text(2014.7, 1.55, "Post-2014\nSW surge", fontsize=7.8, color="#444")
    ax.set_xlabel("Year"); ax.set_ylabel("Annual Anomaly rel. to 2001–2005 (W m⁻²)")
    ax.set_title("(b) Annual TOA Anomalies: CERES (solid) vs CMIP6 (dashed, 10–90%)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.93)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig1_global_budget_and_timeseries.png", bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: 2001-2014 4-Way Closure + 2001-2024 RFMIP NH/SH Aerosol Test
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 4.9))
    ax = axes[0]
    c14 = df_c14[df_c14.region == "GLB"].set_index("var").loc[VARS7]
    x = np.arange(len(VARS7)); w = 0.20
    ax.bar(x - 1.5*w, c14["obs_2001_2014"], width=w, color="#1b4f72", label="CERES Ed4.2.1")
    ax.bar(x - 0.5*w, c14["hist_ca"], width=w, color="#e67e22", label=f"Coupled hist (N={int(c14['n_ca'].iloc[0])})")
    ax.bar(x + 0.5*w, c14["amip_ca"], width=w, color="#27ae60", label=f"AMIP obs-SST (N={int(c14['n_ca'].iloc[0])})")
    ax.bar(x + 1.5*w, c14["c4_rf_all"], width=w, color="#8e44ad", label=f"RFMIP ERF (N={int(c14['n_4way'].iloc[0])})")
    ax.axhline(0, color="black", lw=0.8)
    ax.annotate("AMIP-II Antarctic\nsea-ice artifact", xy=(3.1, -0.31), xytext=(2.45, -0.44),
                arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.0), fontsize=7.4, color="#922b21", fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels(LABELS7)
    ax.set_ylim(-0.50, 0.56)
    ax.set_ylabel("2001–2014 Trend (W m⁻² decade⁻¹)")
    ax.set_title("(a) 2001–2014 Closure: Coupled vs AMIP vs RFMIP (L_clr closes, S_clr artifact)")
    ax.legend(loc="upper right", ncol=2, frameon=True)

    ax = axes[1]
    regs_h = ["GLB", "NH", "SH", "EASIA", "NATL", "NPAC", "SO"]
    xh = np.arange(len(regs_h)); w = 0.20
    def get_rf(reg_list, var_name, col):
        sub = df_rf[(df_rf.window == "2001_2024") & (df_rf["var"] == var_name)].set_index("region")
        return [float(sub.loc[r, col]) if r in sub.index else np.nan for r in reg_list]
    def get_ob(reg_list, var_name):
        sub = df_obs[(df_obs.edition == "Ed4.2.1") & (df_obs.window == "2001_2024") & (df_obs["var"] == var_name)].set_index("region")
        return [float(sub.loc[r, "slope"]) if r in sub.index else np.nan for r in reg_list]
    ax.bar(xh - 1.5*w, get_ob(regs_h, "S_clr"), width=w, color="#2980b9", label="CERES SW Clear-Sky")
    ax.bar(xh - 0.5*w, get_ob(regs_h, "S_cre"), width=w, color="#c0392b", label="CERES SW CRE")
    ax.bar(xh + 0.5*w, get_rf(regs_h, "S_all", "rf_aer_mean"), width=w, color="#f39c12", label="RFMIP Aerosol ERF (SW All, N=6)")
    ax.bar(xh + 1.5*w, get_rf(regs_h, "S_cre", "rf_aer_mean"), width=w, color="#8e44ad", label="RFMIP Aerosol SW CRE (ACI)")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(xh); ax.set_xticklabels(regs_h)
    ax.set_ylabel("2001–2024 SW Trend (W m⁻² decade⁻¹)")
    ax.set_title("(b) Hemispheric & Regional Aerosol Fingerprint vs CERES SW (2001–2024)")
    ax.legend(loc="upper left", frameon=True)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig2_closure_and_rfmip_attribution.png", bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 3: Zonal-Mean 5-deg Latitude Profiles + Regional Gap Breakdown
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 4.9))
    bm = np.load(f"{DATA}/maps_5deg_trends_bundle.npz", allow_pickle=False)
    lat5 = bm["lat"].astype(np.float64)

    ax = axes[0]
    for v, col, lbl in [("S_all", "#c0392b", "SW All-Sky"), ("S_clr", "#2980b9", "SW Clear-Sky"), ("S_cre", "#e67e22", "SW CRE")]:
        oz = np.nanmean(bm[f"CERES__2001_2024__{v}"], axis=1)
        ax.plot(lat5, oz, color=col, lw=2.2, label=f"CERES {lbl}")
        keys = [k for k in bm.files if f"__hist_ssp245__2001_2024__{v}" in k]
        mz = np.stack([np.nanmean(bm[k], axis=1) for k in keys], axis=0)
        ax.plot(lat5, np.nanmean(mz, axis=0), color=col, lw=1.35, ls="--", label=f"CMIP6 {lbl}")
        ax.fill_between(lat5, np.nanpercentile(mz, 25, axis=0), np.nanpercentile(mz, 75, axis=0), color=col, alpha=0.13)
    aer_keys = [k for k in bm.files if "__piClim-histaer__2001_2024__S_all" in k]
    if aer_keys:
        az = np.stack([np.nanmean(bm[k], axis=1) for k in aer_keys], axis=0)
        ax.plot(lat5, np.nanmean(az, axis=0), color="#6c3483", lw=1.9, ls="-.", label="RFMIP Aerosol ERF (SW)")
    ax.axhline(0, color="black", lw=0.7); ax.axvline(0, color="grey", ls=":", lw=0.7)
    ax.set_xlim(-90, 90); ax.set_xlabel("Latitude (°N)")
    ax.set_ylabel("Zonal-Mean 2001–2024 Trend (W m⁻² dec⁻¹)")
    ax.set_title("(a) Zonal-Mean SW Trends: CERES vs CMIP6 Coupled & RFMIP Aerosol")
    ax.legend(loc="upper left", ncol=2, fontsize=7.3, frameon=True)

    ax = axes[1]
    rlist = ["NH", "SH", "TROP", "NH_MID", "SH_MID", "ARCTIC", "ANTARC", "NPAC", "NATL", "EPAC_SC", "EASIA", "SO"]
    xr = np.arange(len(rlist)); w = 0.25
    sg = df_gap[(df_gap.window == "2001_2024")].pivot(index="region", columns="var", values="gap_fam").loc[rlist]
    ax.bar(xr - w, sg["S_clr"], width=w, color="#2980b9", label="Δ SW Clear-Sky")
    ax.bar(xr,     sg["S_cre"], width=w, color="#c0392b", label="Δ SW CRE")
    ax.bar(xr + w, sg["L_all"], width=w, color="#1e8449", label="Δ LW All-Sky")
    ax.plot(xr, sg["N_all"], "ko-", lw=1.5, ms=4.5, label="Δ NET All-Sky Gap", zorder=5)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(xr); ax.set_xticklabels(rlist, rotation=35, ha="right")
    ax.set_ylabel("Model–Obs Gap: CERES − CMIP6 (W m⁻² dec⁻¹)")
    ax.set_title("(b) Regional Breakdown of the 2001–2024 Model–Observation Gap")
    ax.legend(loc="upper right", frameon=True)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig3_regional_and_zonal_maps.png", bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 4: ECS/SW-Cloud-Feedback Scaling + Cloud-Type CRK & Masking
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 4.8))
    ax = axes[0]
    obs24 = df_obs[(df_obs.edition == "Ed4.2.1") & (df_obs.window == "2001_2024") & (df_obs.region == "GLB")].set_index("var")
    ax.scatter(df_ecs["ECS"], df_ecs["tr24_S_all"], color="#c0392b", s=45, label="CMIP6 SW All-Sky (r=+0.46)", zorder=4)
    ax.scatter(df_ecs["ECS"], df_ecs["tr24_S_cre"], color="#e67e22", marker="^", s=45, label="CMIP6 SW CRE (r=+0.53)", zorder=4)
    ax.scatter(df_ecs["ECS"], df_ecs["tr24_N_all"], color="#1f618d", marker="s", s=38, label="CMIP6 NET All-Sky (r=+0.19)", zorder=4)
    for col, c in [("tr24_S_all", "#c0392b"), ("tr24_S_cre", "#e67e22"), ("tr24_N_all", "#1f618d")]:
        sub = df_ecs[["ECS", col]].dropna()
        m_sl, b_ic = np.polyfit(sub["ECS"], sub[col], 1)
        xg = np.linspace(sub["ECS"].min(), sub["ECS"].max(), 50)
        ax.plot(xg, m_sl * xg + b_ic, color=c, ls="--", lw=1.3, alpha=0.85)
    for v, c in [("S_all", "#c0392b"), ("S_cre", "#e67e22"), ("N_all", "#1f618d")]:
        val, se = obs24.loc[v, "slope"], obs24.loc[v, "se_nw"]
        ax.axhline(val, color=c, lw=1.5, alpha=0.75)
        ax.axhspan(val - 1.96*se, val + 1.96*se, color=c, alpha=0.07)
    ax.axhline(0, color="black", lw=0.7)
    ax.set_xlabel("Equilibrium Climate Sensitivity, ECS (K)")
    ax.set_ylabel("2001–2024 Global Trend (W m⁻² decade⁻¹)")
    ax.set_title("(a) 2001–2024 TOA Trends vs ECS (CERES ±95% NW bands)")
    ax.legend(loc="lower right", ncol=1, frameon=True)

    ax = axes[1]
    dcrk = pd.read_csv(f"{RES}/clisccp_crk_trends.csv")
    paired3 = ["CanESM5", "HadGEM3-GC31-LL", "MRI-ESM2-0"]
    cats = ["SW_ALL_TOT", "SW_LOW_TOT", "SW_LOW_AMT", "SW_LOW_TAU", "SW_NONLOW_TOT", "LW_ALL_TOT", "LW_NONLOW_TOT"]
    clbls = ["SW\nAll", "SW\nLow", "SW Low\nAmt", "SW Low\nτ", "SW\nNonLow", "LW\nAll", "LW\nNonLow"]
    xc = np.arange(len(cats)); w = 0.28
    sa = dcrk[(dcrk.exp == "amip") & (dcrk.model.isin(paired3)) & (dcrk.region == "GLB")].groupby("var")["slope"].agg(["mean", "std"])
    sp = dcrk[(dcrk.exp == "amip-piForcing") & (dcrk.model.isin(paired3)) & (dcrk.region == "GLB")].groupby("var")["slope"].agg(["mean", "std"])
    ax.bar(xc - w/2, [sa.loc[c, "mean"] for c in cats], width=w, color="#27ae60", alpha=0.88,
           yerr=[sa.loc[c, "std"] for c in cats], capsize=2.5, label="AMIP CRK (2001–2014, N=3)")
    ax.bar(xc + w/2, [sp.loc[c, "mean"] for c in cats], width=w, color="#2980b9", alpha=0.88,
           yerr=[sp.loc[c, "std"] for c in cats], capsize=2.5, label="amip-piForcing CRK (2001–2014, N=3)")
    cm14 = df_cm[(df_cm.window == "2001_2014") & (df_cm.scheme == "central")].iloc[0]
    cm24 = df_cm[(df_cm.window == "2001_2024") & (df_cm.scheme == "central")].iloc[0]
    cm14_35 = df_cm[(df_cm.window == "2001_2014") & (df_cm.scheme == "central_cTq035")].iloc[0]
    cm24_35 = df_cm[(df_cm.window == "2001_2024") & (df_cm.scheme == "central_cTq035")].iloc[0]
    ax.scatter([0, 5], [cm14["SW_cld_obs"], cm14["LW_cld_obs"]], marker="D", s=65, color="#1b4f72", zorder=6, label="CERES True Cloud (mask-adj, 2001–2014)")
    ax.scatter([0, 5], [cm24["SW_cld_obs"], cm24["LW_cld_obs"]], marker="*", s=165, color="#922b21", zorder=7, label="CERES True Cloud (mask-adj, 2001–2024)")
    # Show c_Tq = 0.35–0.55 sensitivity range on global CERES mask-adjusted LW cloud trend
    ax.vlines(5.0, min(cm14["LW_cld_obs"], cm14_35["LW_cld_obs"]), max(cm14["LW_cld_obs"], cm14_35["LW_cld_obs"]), color="#1b4f72", lw=2.2, zorder=5)
    ax.vlines(5.0, min(cm24["LW_cld_obs"], cm24_35["LW_cld_obs"]), max(cm24["LW_cld_obs"], cm24_35["LW_cld_obs"]), color="#922b21", lw=2.2, zorder=6)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(xc); ax.set_xticklabels(clbls)
    ax.set_ylabel("Cloud Radiative Trend (W m⁻² decade⁻¹)")
    ax.set_title("(b) Model-Only Cloud-Type (CTP–τ) CRK Split vs Global CERES True Cloud")
    ax.legend(loc="upper right", fontsize=7.4, frameon=True)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig4_ecs_pattern_and_cloud_types.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved all 4 publication figures to", FIG)

if __name__ == "__main__":
    main()
