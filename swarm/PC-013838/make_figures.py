#!/usr/bin/env python3
"""Generate 4 publication-grade figures for submission/PC-013838/."""
import os, sys, json, warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

def main():
    in_dir = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-013838/data"
    res_dir = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-013838/results"
    fig_dir = sys.argv[3] if len(sys.argv) > 3 else "submission/PC-013838"
    os.makedirs(fig_dir, exist_ok=True)

    df = pd.read_csv(os.path.join(res_dir, "cmip6_merged_46.csv"))
    res = json.load(open(os.path.join(res_dir, "pc013838_results.json")))
    obs = json.load(open(os.path.join(in_dir, "obs_constraints.json")))
    sp = np.load(os.path.join(res_dir, "spatial_stats.npz"))
    lat, lon = sp["lat"], sp["lon"]

    def draw_box(ax, lat0=45, lat1=62, lon0=-50, lon1=-15, ec="cyan", lw=1.6, ls="-"):
        ax.add_patch(Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0, fill=False, ec=ec, lw=lw, ls=ls, zorder=6))

    # --- Fig 1: Full vs Ma5 spatial mean & inter-model SD of T* ---
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 7.6), sharex=True, sharey=True)
    im0 = axes[0, 0].pcolormesh(lon, lat, sp["mn_full"], vmin=-0.8, vmax=0.8, cmap="RdBu_r", shading="auto")
    axes[0, 0].set_title("(a) Mean T* — Full CMIP6 (N=46) [K K⁻¹]", fontsize=10.5)
    im1 = axes[0, 1].pcolormesh(lon, lat, sp["mn_ma5"], vmin=-0.8, vmax=0.8, cmap="RdBu_r", shading="auto")
    axes[0, 1].set_title("(b) Mean T* — Ma2026 MODIS subset (n=5 CMIP6) [K K⁻¹]", fontsize=10.5)
    im2 = axes[1, 0].pcolormesh(lon, lat, sp["sd_full"], vmin=0, vmax=1.2, cmap="magma_r", shading="auto")
    axes[1, 0].set_title("(c) Inter-model SD(T*) — Full CMIP6 (N=46) [K K⁻¹]", fontsize=10.5)
    im3 = axes[1, 1].pcolormesh(lon, lat, sp["sd_ma5"], vmin=0, vmax=0.8, cmap="magma_r", shading="auto")
    axes[1, 1].set_title("(d) Inter-model SD(T*) — Ma2026 subset (n=5; peak 0.83 at 67°N, 23°W)", fontsize=10.5)
    for ax in axes.ravel():
        ax.set_xlim(-179, 179); ax.set_ylim(-60, 75)
        ax.axhline(40, color="gray", ls=":", lw=0.8); ax.axhline(-40, color="gray", ls=":", lw=0.8)
        draw_box(ax, 45, 62, -50, -15, ec="#00e5ff", lw=1.4)
        ax.tick_params(labelsize=8.5)
    axes[1, 0].set_xlabel("Longitude [°E]"); axes[1, 1].set_xlabel("Longitude [°E]")
    axes[0, 0].set_ylabel("Latitude [°N]"); axes[1, 0].set_ylabel("Latitude [°N]")
    fig.colorbar(im0, ax=axes[0, :], fraction=0.025, pad=0.02, label="T* [K K⁻¹]")
    fig.colorbar(im2, ax=axes[1, 0], fraction=0.04, pad=0.02, label="SD(T*) [K K⁻¹]")
    fig.colorbar(im3, ax=axes[1, 1], fraction=0.04, pad=0.02, label="SD(T*) [K K⁻¹]")
    fig.suptitle("PC-013838: Century-scale abrupt-4×CO₂ SST warming pattern T* (yrs 131–140 minus 1–10)", fontsize=12, y=0.98)
    fig.savefig(os.path.join(fig_dir, "fig1_ma2026_spatial_spread.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # --- Fig 2: Four-panel emergent constraints on T*_SPG_std ---
    panels = [
        ("sub_SPG_std_0_500_R_hal", obs["woa23"]["SPG_std"]["strat_0_500"]["R_hal"], 0.08,
         "SPG 0–500 m haline fraction R_hal = Δρ_S/(|Δρ_T|+|Δρ_S|)", "(a) Subpolar haline fraction vs T*_SPG (WOA23)", "#1f77b4"),
        ("log_sub_SPG_broad_50_1000_drho", np.log(obs["woa23"]["SPG_broad"]["strat_50_1000"]["drho"]),
         0.06 / obs["woa23"]["SPG_broad"]["strat_50_1000"]["drho"],
         "ln(SPG_broad 50–1000 m Δρ [kg m⁻³])", "(b) Log pycnocline stratification vs T*_SPG (WOA23)", "#2ca02c"),
        ("hist_rho_Irm_Sea", obs["woa23"]["Irm_Sea"]["rho0"], 0.08,
         "Historical Irminger Sea surface ρ₀ [kg m⁻³]", "(c) Surface density (Park & Yeh proxy) vs T*_SPG", "#9467bd"),
        ("itcz_atl_ann", obs["gpcp"]["itcz_atl_ann"], obs["gpcp"]["itcz_atl_ann_sd"]/np.sqrt(30),
         "Historical Atlantic ITCZ centroid [°N]", "(d) Atlantic ITCZ (Douville proxy) vs T*_SPG (GPCP)", "#ff7f0e"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.2))
    for ax, (col, xobs, sigx, xl, title, clr) in zip(axes.ravel(), panels):
        ok = df[["model", col, "Tstar_SPG_std", "in_ma_constr"]].dropna()
        ng = ok[~ok["model"].isin(["GISS-E2-1-G", "GISS-E2-2-G"])]
        ax.scatter(ok[col], ok["Tstar_SPG_std"], c=clr, s=46, alpha=0.82, edgecolors="white", lw=0.4, label=f"CMIP6 (n={len(ok)})")
        ma = ok[ok["in_ma_constr"]]
        if len(ma):
            ax.scatter(ma[col], ma["Tstar_SPG_std"], facecolors="none", edgecolors="#d62728", s=135, lw=2.0, zorder=5, label="Ma2026 subset (n=5)")
        # Label GISS outliers and Ma5 briefly
        for _, row in ok.iterrows():
            if row["model"] in ("GISS-E2-1-G", "GISS-E2-2-G", "NorESM2-MM", "GFDL-CM4", "HadGEM3-GC31-LL", "CNRM-ESM2-1", "E3SM-1-0"):
                short = row["model"].replace("HadGEM3-GC31-LL", "HadGEM3").replace("CNRM-ESM2-1", "CNRM-E2")
                ax.annotate(short, (row[col], row["Tstar_SPG_std"]), xytext=(4, 2), textcoords="offset points", fontsize=6.6, alpha=0.88)
        # All-model OLS + 90% prediction band
        sl = stats.linregress(ok[col], ok["Tstar_SPG_std"])
        xg = np.linspace(min(ok[col].min(), xobs - 2*sigx), max(ok[col].max(), xobs + 2*sigx), 80)
        xb = ok[col].mean(); sxx = np.sum((ok[col] - xb)**2)
        sf = np.sqrt(np.sum((ok["Tstar_SPG_std"] - (sl.intercept + sl.slope*ok[col]))**2) / (len(ok) - 2))
        t90 = stats.t.ppf(0.95, len(ok) - 2)
        yg = sl.intercept + sl.slope * xg
        band = t90 * sf * np.sqrt(1 + 1/len(ok) + (xg - xb)**2 / sxx)
        ax.plot(xg, yg, "k-", lw=1.6, label=f"All OLS r={sl.rvalue:+.2f} (R²={sl.rvalue**2:.2f})")
        ax.fill_between(xg, yg - band, yg + band, color="k", alpha=0.09)
        # No-GISS dashed fit
        sl_ng = stats.linregress(ng[col], ng["Tstar_SPG_std"])
        ax.plot(xg, sl_ng.intercept + sl_ng.slope * xg, "k--", lw=1.1, alpha=0.75, label=f"Excl. GISS r={sl_ng.rvalue:+.2f}")
        # Obs band
        ax.axvline(xobs, color="#222222", lw=1.5, ls="-.")
        ax.axvspan(xobs - sigx, xobs + sigx, color="#222222", alpha=0.11, label="Obs ±1σ")
        ax.axhline(0, color="gray", lw=0.7, ls=":")
        ax.set_xlabel(xl, fontsize=9.5); ax.set_ylabel("T*_SPG (45–62°N, 50–15°W) [K K⁻¹]", fontsize=9.5)
        ax.set_title(title, fontsize=10.2); ax.legend(fontsize=7.3, loc="best"); ax.grid(alpha=0.25)
    fig.suptitle("Comparison of observable emergent constraints on North Atlantic T*_SPG (abrupt-4×CO₂)", fontsize=12, y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(os.path.join(fig_dir, "fig2_emergent_constraints.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # --- Fig 3: AMOC, Ferster sensitivity test, cloud coupling, and prior-vs-posterior intervals ---
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.0))
    # (a) T*_SPG vs dAMOC26/dTas
    ax = axes[0, 0]
    am = df.dropna(subset=["damoc26_perK", "Tstar_SPG_std"])
    sc = ax.scatter(am["damoc26_perK"], am["Tstar_SPG_std"], c=am["sub_SPG_std_0_500_R_hal"], cmap="viridis", vmin=0, vmax=1, s=65, edgecolors="k", lw=0.5)
    for _, row in am.iterrows():
        if row["model"] in ("GISS-E2-1-G", "GISS-E2-2-G", "SAM0-UNICON", "MRI-ESM2-0", "ACCESS-CM2", "ACCESS-ESM1-5", "E3SM-1-0", "CanESM5", "CESM2", "FGOALS-f3-L"):
            ax.annotate(row["model"].replace("ACCESS-", "ACC-"), (row["damoc26_perK"], row["Tstar_SPG_std"]), xytext=(4, 2), textcoords="offset points", fontsize=6.6)
    sl = stats.linregress(am["damoc26_perK"], am["Tstar_SPG_std"])
    xx = np.linspace(am["damoc26_perK"].min(), am["damoc26_perK"].max(), 50)
    ax.plot(xx, sl.intercept + sl.slope*xx, "k--", lw=1.4, label=f"R²={sl.rvalue**2:.2f}, ρ={stats.spearmanr(am['damoc26_perK'], am['Tstar_SPG_std']).statistic:+.2f} (n={len(am)})")
    plt.colorbar(sc, ax=ax, label="R_hal (0–500 m)")
    ax.set_xlabel("ΔAMOC₂₆.₅°N / ΔT_as [Sv K⁻¹]"); ax.set_ylabel("T*_SPG [K K⁻¹]")
    ax.set_title("(a) AMOC weakening per K drives T*_SPG (n=17)"); ax.legend(fontsize=8); ax.grid(alpha=0.25)

    # (b) Ferster-style sensitivity T*_SPG/(dAMOC26/dTas) vs sub_SPG_std_0_500_drho
    ax = axes[0, 1]
    am2 = df.dropna(subset=["sens_Tstar_per_SvK", "sub_SPG_std_0_500_drho"])
    ax.scatter(am2["sub_SPG_std_0_500_drho"], am2["sens_Tstar_per_SvK"], c=am2["sub_SPG_std_0_500_R_hal"], cmap="viridis", vmin=0, vmax=1, s=65, edgecolors="k", lw=0.5)
    for _, row in am2.iterrows():
        if row["model"] in ("GISS-E2-1-G", "SAM0-UNICON", "E3SM-1-0", "CanESM5", "ACCESS-ESM1-5", "CESM2", "MPI-ESM1-2-LR", "INM-CM4-8"):
            ax.annotate(row["model"].replace("ACCESS-", "ACC-"), (row["sub_SPG_std_0_500_drho"], row["sens_Tstar_per_SvK"]), xytext=(4, 2), textcoords="offset points", fontsize=6.6)
    sl = stats.linregress(am2["sub_SPG_std_0_500_drho"], am2["sens_Tstar_per_SvK"])
    xx = np.linspace(am2["sub_SPG_std_0_500_drho"].min(), am2["sub_SPG_std_0_500_drho"].max(), 50)
    ax.plot(xx, sl.intercept + sl.slope*xx, "k--", lw=1.4, label=f"r={sl.rvalue:+.2f}, ρ={stats.spearmanr(am2['sub_SPG_std_0_500_drho'], am2['sens_Tstar_per_SvK']).statistic:+.2f} (n={len(am2)})")
    ax.axvline(obs["woa23"]["SPG_std"]["strat_0_500"]["drho"], color="r", ls="-.", lw=1.4, label="WOA23 Δρ=0.54")
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel("Historical SPG 0–500 m Δρ [kg m⁻³]"); ax.set_ylabel("T*_SPG / (ΔAMOC₂₆/ΔT_as) [K Sv⁻¹]")
    ax.set_title("(b) Stratification vs AMOC–SST sensitivity (n=16)"); ax.legend(fontsize=7.8); ax.grid(alpha=0.25)

    # (c) Local cloud coupling dclt_SPG vs T*_SPG
    ax = axes[1, 0]
    cc = df.dropna(subset=["dclt_SPG", "Tstar_SPG_std"])
    ax.scatter(cc["dclt_SPG"], cc["Tstar_SPG_std"], c="#d62728", s=45, alpha=0.8, edgecolors="white", lw=0.4)
    sl = stats.linregress(cc["dclt_SPG"], cc["Tstar_SPG_std"])
    xx = np.linspace(cc["dclt_SPG"].min(), cc["dclt_SPG"].max(), 50)
    ax.plot(xx, sl.intercept + sl.slope*xx, "k--", lw=1.4, label=f"r={sl.rvalue:+.2f}, R²={sl.rvalue**2:.2f} (n={len(cc)})")
    ax.set_xlabel("Δclt_SPG / ΔT_as [% K⁻¹] (coupled response)"); ax.set_ylabel("T*_SPG [K K⁻¹]")
    ax.set_title("(c) Local cloud-fraction coupling (response, non-observable)"); ax.legend(fontsize=8); ax.grid(alpha=0.25)

    # (d) Prior vs posterior forest plot (66% and 90% intervals) for T*_SPG_std
    ax = axes[1, 1]
    ecs = res["emergent_constraints"]["Tstar_SPG_std"]
    tb = res["target_boxes"]["Tstar_SPG_std"]
    labels = [
        ("Full CMIP6 prior (N=46)", tb["full_mean"], tb["full_sd"], "#555555"),
        ("No-GISS prior (N=44)", tb["nogiss_mean"], tb["nogiss_sd"], "#777777"),
        ("Ma2026 subset (n=5)", tb["ma5_mean"], tb["ma5_sd"], "#d62728"),
        ("R_hal 0–500m BVN (z=-1.93)", ecs["sub_SPG_std_0_500_R_hal"]["bvn_mean"], ecs["sub_SPG_std_0_500_R_hal"]["bvn_sd"], "#1f77b4"),
        ("ln(Δρ 0–500m) BVN (z=-0.97)", ecs["log_sub_SPG_broad_0_500_drho"]["bvn_mean"], ecs["log_sub_SPG_broad_0_500_drho"]["bvn_sd"], "#008080"),
        ("ln(Δρ 50–1000m) BVN (z=-0.73)", ecs["log_sub_SPG_broad_50_1000_drho"]["bvn_mean"], ecs["log_sub_SPG_broad_50_1000_drho"]["bvn_sd"], "#2ca02c"),
        ("ln(Δρ 50–1000m) excl.GISS", ecs["log_sub_SPG_broad_50_1000_drho"]["nogiss"]["bvn_mean"], ecs["log_sub_SPG_broad_50_1000_drho"]["nogiss"]["bvn_sd"], "#17becf"),
        ("ρ₀ SPG_std BVN (z=+0.52)", ecs["hist_rho_SPG_std"]["bvn_mean"], ecs["hist_rho_SPG_std"]["bvn_sd"], "#9467bd"),
        ("HadISST Mar SIC BVN (z=-0.39)", ecs["hist_sic_SPG_mar"]["bvn_mean"], ecs["hist_sic_SPG_mar"]["bvn_sd"], "#8c564b"),
        ("GPCP Atl. ITCZ BVN (z=+1.56)", ecs["itcz_atl_ann"]["bvn_mean"], ecs["itcz_atl_ann"]["bvn_sd"], "#ff7f0e"),
    ]
    ys = np.arange(len(labels))[::-1]
    for y, (lbl, mu, sd, clr) in zip(ys, labels):
        ax.errorbar(mu, y, xerr=1.645*sd, fmt="none", ecolor=clr, elinewidth=1.4, capsize=3, alpha=0.8)
        ax.errorbar(mu, y, xerr=sd, fmt="o", color=clr, elinewidth=3.2, markersize=6)
    ax.axvline(0, color="gray", ls=":", lw=0.8)
    ax.set_yticks(ys); ax.set_yticklabels([x[0] for x in labels], fontsize=7.8)
    ax.set_xlabel("T*_SPG [K K⁻¹] (thick: ±1σ, thin: 90% CI)")
    ax.set_title("(d) Prior vs BVN-constrained T*_SPG ranges")
    ax.grid(axis="x", alpha=0.25)

    fig.suptitle("Process attribution and constrained North Atlantic T*_SPG uncertainty", fontsize=12, y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(os.path.join(fig_dir, "fig3_amoc_and_processes.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # --- Fig 4: North Atlantic spatial correlation & WOA23-constrained T* map ---
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2), sharex=True, sharey=True)
    im0 = axes[0, 0].pcolormesh(lon, lat, sp["r_ldrho_map"], vmin=-0.85, vmax=0.85, cmap="RdBu_r", shading="auto")
    axes[0, 0].set_title("(a) r[ln(Δρ 50–1000m), T*(λ,φ)] (n=42)")
    im1 = axes[0, 1].pcolormesh(lon, lat, sp["r_damoc_map"], vmin=-0.95, vmax=0.95, cmap="RdBu_r", shading="auto")
    axes[0, 1].set_title("(b) r[ΔAMOC₂₆/ΔT_as, T*(λ,φ)] (n=17)")
    im2 = axes[1, 0].pcolormesh(lon, lat, sp["mn_ldrho_map"], vmin=-1.6, vmax=1.6, cmap="RdBu_r", shading="auto")
    axes[1, 0].set_title("(c) WOA23 ln(Δρ)-constrained mean T* [K K⁻¹]")
    im3 = axes[1, 1].pcolormesh(lon, lat, sp["vred_ldrho_map"], vmin=0, vmax=60, cmap="YlGnBu", shading="auto")
    axes[1, 1].set_title("(d) Gridpoint BVN variance reduction [%] (ln Δρ)")
    for ax in axes.ravel():
        ax.set_xlim(-85, 15); ax.set_ylim(10, 75)
        draw_box(ax, 45, 62, -50, -15, ec="k", lw=1.4, ls="--")
        draw_box(ax, 45, 65, -60, -5, ec="#444444", lw=1.0, ls=":")
    axes[1, 0].set_xlabel("Longitude [°E]"); axes[1, 1].set_xlabel("Longitude [°E]")
    axes[0, 0].set_ylabel("Latitude [°N]"); axes[1, 0].set_ylabel("Latitude [°N]")
    fig.colorbar(im0, ax=axes[0, 0], fraction=0.045, pad=0.02, label="Pearson r")
    fig.colorbar(im1, ax=axes[0, 1], fraction=0.045, pad=0.02, label="Pearson r")
    fig.colorbar(im2, ax=axes[1, 0], fraction=0.045, pad=0.02, label="T* [K K⁻¹]")
    fig.colorbar(im3, ax=axes[1, 1], fraction=0.045, pad=0.02, label="Var. reduction [%]")
    fig.suptitle("Spatial fingerprint and extent of the North Atlantic warming hole constraint (abrupt-4×CO₂)", fontsize=12, y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(fig_dir, "fig4_spatial_constraint_map.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("Saved 4 figures to", fig_dir)

if __name__ == "__main__":
    main()
