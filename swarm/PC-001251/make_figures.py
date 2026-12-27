#!/usr/bin/env python3
"""Generate 4 publication-quality figures for PC-001251 offline from staged data/results."""
import argparse
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
from matplotlib.colors import TwoSlopeNorm
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATA_DIR = os.path.join(SCRIPT_DIR, "data")
DEFAULT_RES_DIR = os.path.join(SCRIPT_DIR, "results")
DEFAULT_OUT_DIR = SCRIPT_DIR

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 160,
})


def make_fig1(maps, res, out_dir):
    """Global dSW_alb map (coupled response) + zonal-mean Shapley SW & LW breakdown."""
    lat = maps["lat"]
    lon = maps["lon"]
    sftlf = maps["sftlf"]
    map_alb = maps["map_alb"]
    map_r = maps["map_r"]
    map_t = maps["map_t"]
    map_lw_cs = maps["map_lw_cs"]
    map_lw_cre = maps["map_lw_cre"]
    map_sw_cre = maps["map_sw_cre"]

    # Shift longitude to [-180, 180)
    lon_w = ((lon + 180.0) % 360.0) - 180.0
    order = np.argsort(lon_w)
    lon_s = lon_w[order]
    alb_s = map_alb[:, order]
    sft_s = sftlf[:, order]

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.7), gridspec_kw={"width_ratios": [1.35, 1.0]})

    ax = axes[0]
    norm = TwoSlopeNorm(vmin=-60, vcenter=0.0, vmax=20)
    im = ax.pcolormesh(lon_s, lat, alb_s, cmap="RdBu", norm=norm, shading="auto")
    ax.contour(lon_s, lat, sft_s, levels=[50.0], colors="k", linewidths=0.55, alpha=0.8)
    # Draw standard ice-sheet attribution boxes
    boxes = [
        (-140, -55, 40, 78, "Laurentide/\nCordillera\n−0.96"),
        (0, 60, 52, 78, "Fenno.\n−0.18"),
        (-75, -12, 58, 85, ""),
        (-76, -66, -56, -38, ""),
    ]
    for x0, x1, y0, y1, lbl in boxes:
        ax.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color="#111111", ls="--", lw=0.9)
        if lbl:
            ax.text(0.5 * (x0 + x1), 0.5 * (y0 + y1), lbl, ha="center", va="center",
                    fontsize=7.2, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.72))
    cb = plt.colorbar(im, ax=ax, shrink=0.82, pad=0.03, extend="min")
    cb.set_label(r"Local $\Delta\mathrm{SW}_{\mathrm{alb}}$ (W m$^{-2}$)")
    ax.set_xlim(-180, 180)
    ax.set_ylim(-90, 90)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title(r"(a) MIROC-ES2L LGM−PI Coupled $\Delta\mathrm{SW}_{\mathrm{alb}}$ (GM = −2.63 W m$^{-2}$)")
    ax.text(-175, -84, "Note: coupled response incl. snow/sea-ice feedbacks & cloud masking\n(dashed = standard land-ice boxes; PI coastline)",
            fontsize=7.2, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.6", alpha=0.85))

    ax = axes[1]
    zm = lambda a: a.mean(axis=1)
    ax.plot(zm(map_alb), lat, color="#1f77b4", lw=2.0, label=r"$\Delta\mathrm{SW}_{\mathrm{alb}}$ (−2.63)")
    ax.plot(zm(map_r), lat, color="#ff7f0e", lw=1.7, label=r"$\Delta\mathrm{SW}_{r,\mathrm{scat}}$ (−1.39)")
    ax.plot(zm(map_t), lat, color="#2ca02c", lw=1.5, ls="--", label=r"$\Delta\mathrm{SW}_{t,\mathrm{trans}}$ (−0.73)")
    ax.plot(zm(map_lw_cs), lat, color="#d62728", lw=1.8, label=r"$\Delta\mathrm{LW}_{\mathrm{cs}}$ (+4.94)")
    ax.plot(zm(map_lw_cre), lat, color="#9467bd", lw=1.4, ls="-.", label=r"$\Delta\mathrm{LW}_{\mathrm{CRE}}$ (+0.30)")
    ax.plot(zm(map_sw_cre), lat, color="#8c564b", lw=1.4, ls=":", label=r"$\Delta\mathrm{SW}_{\mathrm{CRE}}$ (+2.40)")
    ax.axvline(0, color="0.4", lw=0.8)
    ax.set_ylim(-90, 90)
    ax.set_xlabel(r"Zonal-mean TOA anomaly (W m$^{-2}$)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("(b) Zonal-mean Shapley SW & LW decomposition")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_miroc_aprp_decomp.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig2(res, out_dir):
    """Stap-Zhu-Cooper efficacy reconciliation & S1-S6 forcing/ECS/eps_LIS synthesis."""
    rec = res["mc_analysis"]["stap_vs_zhu_reconciliation"]
    scs = res["mc_analysis"]["scenarios"]
    eff_c24 = res["mc_analysis"]["cooper24_implied_efficacy_by_ECS"]

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.7))

    # Panel (a): Step-by-step algebraic bridge Stap (2019) -> Zhu (2021) -> Cooper (2024)
    ax = axes[0]
    labels = [
        "Stap 2019\nexact eq.",
        "Swap denom.\nto ERF_α (−3.2)",
        "Swap CO₂ to\nERF_GHG (−2.8)",
        "Swap only denom.\nto ERF_fsst (−1.9)",
        "Zhu 2021\nω_SOM × 0.9",
        "Zhu 2021\nTable 1 (LIS)",
        "Cooper 2024\n5-AGCM med.",
    ]
    vals = [
        rec["stap2019_exact_formula"],
        rec["stap_with_ERF_alpha_minus3p2"],
        rec["stap_with_GHG_minus2p8_and_LIS_minus3p2"],
        rec["stap_with_ERF_fsst_minus1p9"],
        rec["zhu_via_omega_formula_times_epsGHG0p9"],
        rec["zhu_direct_Table1"],
        1.7,
    ]
    colors = ["#4c72b0", "#6c92cc", "#7fa8d8", "#8cb6e0", "#55a868", "#2d8a4e", "#c44e52"]
    y = np.arange(len(labels))
    bars = ax.barh(y, vals, color=colors, edgecolor="k", linewidth=0.5, height=0.68)
    ax.axvline(1.0, color="0.3", ls="--", lw=1.0, label=r"$\varepsilon = 1$")
    # Overlay Stap & Cooper reported ranges
    ax.errorbar([rec["stap2019_exact_formula"]], [0], xerr=[[0.20], [0.34]], fmt="none", ecolor="k", capsize=3, lw=1.2)
    ax.errorbar([rec["zhu_direct_Table1"]], [5], xerr=[[0.10], [0.10]], fmt="none", ecolor="k", capsize=3, lw=1.2)
    ax.errorbar([1.7], [6], xerr=[[0.20], [0.30]], fmt="none", ecolor="k", capsize=3, lw=1.2)
    # Mark ECS=3.0 analytical value for Cooper 2024 d_lam
    c3 = eff_c24["3.0"]["median"]
    ax.plot(c3, 6, marker="D", color="gold", mec="k", ms=7, zorder=5,
            label=rf"$\lambda_{{2\times}}/(\lambda_{{2\times}}-\Delta\lambda)$ @ ECS=3 K ({c3:.2f})")
    for yi, (v, pad_r) in enumerate(zip(vals, [0.34, 0.0, 0.0, 0.0, 0.0, 0.10, 0.30])):
        ax.text(v + pad_r + 0.04, yi, f"{v:.2f}", va="center", fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 2.75)
    ax.set_xlabel(r"Forcing efficacy $\varepsilon$")
    ax.set_title("(a) Reconciling Stap → Zhu → Cooper")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.72), fontsize=7.0, frameon=True, framealpha=0.95)
    ax.grid(axis="x", alpha=0.25)

    # Panel (b): Scenario F_tot and F_nonCO2 (95% & 68% bars)
    sc_order = [
        ("S1_Cooper24_Sherwood20", "S1: Cooper24/WCRP20"),
        ("S2_Zhu21_ERFalpha_OhgaitoDust", "S2: Zhu ERFα + Ohg. dust"),
        ("S2b_Zhu21_ERFalpha_NoDust", "S2b: Zhu ERFα, no dust"),
        ("S3_Zhu21_ERFfsst_OhgaitoDust", "S3: Zhu ERF_fsst + Ohg. dust"),
        ("S4_HighDust_Takemura_plus_Veg", "S4: Takemura dust + veg"),
        ("S5_NoVeg_GHG_LIS_Only", "S5: GHG + LIS only"),
        ("S6_Tierney20_dT_Cooper24_F", "S6: Tierney20 ΔT + S1 F"),
    ]
    ax = axes[1]
    yy = np.arange(len(sc_order))
    for i, (k, lbl) in enumerate(sc_order):
        ft = scs[k]["F_tot"]
        fn = scs[k]["F_nonCO2"]
        ax.plot(ft["ci95"], [i - 0.14, i - 0.14], color="#c44e52", lw=1.4)
        ax.plot(ft["ci68"], [i - 0.14, i - 0.14], color="#c44e52", lw=3.8)
        ax.plot(ft["med"], i - 0.14, "o", color="white", mec="#c44e52", ms=5.5, mew=1.5,
                label=r"$F_{\mathrm{tot}}$" if i == 0 else None)
        ax.plot(fn["ci95"], [i + 0.14, i + 0.14], color="#4c72b0", lw=1.4)
        ax.plot(fn["ci68"], [i + 0.14, i + 0.14], color="#4c72b0", lw=3.8)
        ax.plot(fn["med"], i + 0.14, "s", color="white", mec="#4c72b0", ms=5.0, mew=1.5,
                label=r"$F_{\mathrm{non\text{-}CO_2}}$" if i == 0 else None)
    ax.set_yticks(yy)
    ax.set_yticklabels([lbl for _, lbl in sc_order], fontsize=8.0)
    ax.set_ylim(7.35, -0.55)
    ax.set_xlabel(r"Radiative forcing (W m$^{-2}$, 68% & 95% CI)")
    ax.set_title("(b) LGM Total & Non-CO₂ Forcing Budgets")
    ax.legend(loc="lower left", ncol=2, fontsize=7.8, frameon=True, framealpha=0.95)
    ax.grid(axis="x", alpha=0.25)

    # Panel (c): Implied ECS (eps=1 vs Cooper24 pattern effect) and eps_LIS@3K
    ax = axes[2]
    for i, (k, lbl) in enumerate(sc_order):
        e1 = scs[k]["ECS_eps1"]
        ep = scs[k]["ECS_cooper24_pat"]
        ax.plot(e1["ci95"], [i - 0.14, i - 0.14], color="0.55", lw=1.4)
        ax.plot(e1["ci68"], [i - 0.14, i - 0.14], color="0.55", lw=3.8)
        ax.plot(e1["med"], i - 0.14, "o", color="white", mec="0.4", ms=5.0, mew=1.4, label=r"ECS ($\varepsilon=1$)" if i == 0 else None)
        ax.plot(ep["ci95"], [i + 0.14, i + 0.14], color="#2d8a4e", lw=1.4)
        ax.plot(ep["ci68"], [i + 0.14, i + 0.14], color="#2d8a4e", lw=3.8)
        ax.plot(ep["med"], i + 0.14, "D", color="white", mec="#2d8a4e", ms=5.2, mew=1.4,
                label=r"ECS (Cooper24 $\Delta\lambda$)" if i == 0 else None)
    ax.axvline(3.0, color="k", ls=":", lw=1.0, label="Ref. 3.0 K")
    ax.set_yticks(yy)
    ax.set_yticklabels([f"S{j}" for j in ["1", "2", "2b", "3", "4", "5", "6"]], fontsize=8.5)
    ax.set_ylim(7.65, -0.55)
    ax.set_xlim(1.0, 6.4)
    ax.set_xlabel("Implied ECS (K, 68% & 95% CI)")
    ax.set_title("(c) Implied ECS Across Forcing Budgets")
    ax.legend(loc="lower right", fontsize=7.4, frameon=True, framealpha=0.95)
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_efficacy_and_scenarios.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig3(res, data_dir, out_dir):
    """MIROC-ES2L equilibration/energy-budget residual, window convergence, and MC convergence."""
    lgm = pd.read_csv(os.path.join(data_dir, "miroc_es2l_lgm_gm.csv"))
    pi = pd.read_csv(os.path.join(data_dir, "miroc_es2l_pi_gm.csv"))
    for df in (lgm, pi):
        df["net_toa"] = df["rsdt"] - df["rsut"] - df["rlut"]

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3))

    # Panel (a): LGM 100-yr vs PI last-200-yr net TOA (showing steady +0.50 W/m2 offset!)
    ax = axes[0]
    pi_last = pi.iloc[-200:].copy()
    pi_x = np.arange(-199, 1)
    lgm_x = np.arange(1, len(lgm) + 1)
    ax.plot(pi_x, pi_last["net_toa"], color="0.72", lw=0.7, alpha=0.8)
    ax.plot(pi_x, pi_last["net_toa"].rolling(10, center=True).mean(), color="#4c72b0", lw=1.8, label="PI last 200 yr (10-yr mean)")
    ax.axhline(pi_last["net_toa"].mean(), color="#4c72b0", ls="--", lw=1.0,
               label=f"PI mean = {pi_last['net_toa'].mean():+.2f} W m$^{{-2}}$")
    ax.plot(lgm_x, lgm["net_toa"], color="#e7a6a1", lw=0.7, alpha=0.85)
    ax.plot(lgm_x, lgm["net_toa"].rolling(10, center=True).mean(), color="#c44e52", lw=1.8, label="LGM 100 yr (10-yr mean)")
    ax.axhline(lgm["net_toa"].mean(), color="#c44e52", ls="--", lw=1.0,
               label=f"LGM mean = {lgm['net_toa'].mean():+.2f} W m$^{{-2}}$")
    eb = res["miroc_es2l"]["energy_budget"]
    if eb is not None:
        ax.text(0.03, 0.05,
                f"PI200: N_SFC={eb['pi_last200']['N_SFC']:+.2f}, ATM_RES={eb['pi_last200']['ATM_RES']:+.2f}\n"
                f"LGM50: N_SFC={eb['lgm_last50']['N_SFC']:+.2f}, ATM_RES={eb['lgm_last50']['ATM_RES']:+.2f}\n"
                f"LGM−PI ΔATM_RES = {eb['diff_lgm50_minus_pi200']['dATM_RES']:+.2f} W m$^{{-2}}$",
                transform=ax.transAxes, fontsize=7.2,
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.6", alpha=0.9))
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("Relative model year (PI: −199..0; LGM: 1..100)")
    ax.set_ylabel(r"Global-mean $N_{\mathrm{TOA}}$ (W m$^{-2}$)")
    ax.set_title("(a) MIROC-ES2L Energy-Balance Offset")
    ax.set_ylim(0.0, 2.3)
    ax.legend(loc="upper left", fontsize=7.2, frameon=True)
    ax.grid(alpha=0.25)

    # Panel (b): Window convergence of Shapley SW terms
    ax = axes[1]
    wc = res["miroc_es2l"]["window_convergence"]
    wkeys = list(wc.keys())
    wlabels = ["all / pi200", "last50 / pi200", "last30 / pi200", "last50 / pi100", "last50 / piF100"]
    x = np.arange(len(wkeys))
    ax.plot(x, [wc[k]["dSW_alb"] for k in wkeys], "o-", color="#1f77b4", lw=1.8, label=r"$\Delta\mathrm{SW}_{\mathrm{alb}}$")
    ax.plot(x, [wc[k]["dSW_r_scat"] for k in wkeys], "s-", color="#ff7f0e", lw=1.6, label=r"$\Delta\mathrm{SW}_{r,\mathrm{scat}}$")
    ax.plot(x, [wc[k]["dSW_t_trans"] for k in wkeys], "^-", color="#2ca02c", lw=1.5, label=r"$\Delta\mathrm{SW}_{t,\mathrm{trans}}$")
    ax.plot(x, [wc[k]["dLW_cre"] for k in wkeys], "D-", color="#9467bd", lw=1.5, label=r"$\Delta\mathrm{LW}_{\mathrm{CRE}}$")
    ax.plot(x, [wc[k]["dSW_cre"] for k in wkeys], "v--", color="#8c564b", lw=1.5, label=r"$\Delta\mathrm{SW}_{\mathrm{CRE}}$")
    ax.axhline(0, color="0.4", lw=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(wlabels, rotation=22, ha="right", fontsize=8.0)
    ax.set_ylabel(r"Global-mean TOA anomaly (W m$^{-2}$)")
    ax.set_title("(b) Averaging-Window Stability (MIROC-ES2L)")
    ax.set_ylim(-2.95, 2.85)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.80), ncol=2, fontsize=7.2, frameon=True, framealpha=0.95)
    ax.grid(alpha=0.25)

    # Panel (c): MC convergence (N = 50k, 100k, 200k, 400k)
    ax = axes[2]
    mc = res["mc_convergence"]
    Ns = [m["N"] / 1000.0 for m in mc]
    meds = [m["ECS_pat_med"] for m in mc]
    los = [m["ECS_pat_lo95"] for m in mc]
    his = [m["ECS_pat_hi95"] for m in mc]
    epsm = [m["eps_LIS_med"] for m in mc]
    ax.plot(Ns, meds, "o-", color="#2d8a4e", lw=2.0, label="S1 ECS_pat median (K)")
    ax.fill_between(Ns, los, his, color="#2d8a4e", alpha=0.14, label="S1 ECS_pat 95% CI")
    ax2 = ax.twinx()
    ax2.plot(Ns, epsm, "s--", color="#c44e52", lw=1.7, label=r"S1 $\varepsilon_{\mathrm{LIS}}$@3K median")
    ax.set_xscale("log")
    ax.set_xticks(Ns)
    ax.set_xticklabels([f"{int(n)}k" for n in Ns])
    ax.minorticks_off()
    ax.set_xlabel("Monte Carlo sample size N")
    ax.set_ylabel("ECS_pat (K)", color="#2d8a4e")
    ax2.set_ylabel(r"Implied $\varepsilon_{\mathrm{LIS}}$ at ECS=3 K", color="#c44e52")
    ax.set_ylim(1.0, 4.3)
    ax2.set_ylim(0.85, 1.20)
    ax.set_title("(c) Monte Carlo Convergence (S1)")
    lines1, lab1 = ax.get_legend_handles_labels()
    lines2, lab2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, lab1 + lab2, loc="lower right", fontsize=7.4, frameon=True)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_energy_and_convergence.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig4(res, out_dir):
    """Required dust effective forcing error-budget separation & variance shares."""
    dust = res["mc_analysis"]["dust_efficacy_sensitivity"]

    rows = [
        ("ECS3.0_dT-6.0_veg-1.1", "ECS = 3.0 K\nΔT = −6.0 ± 1.0 K\nF_veg = −1.10 ± 0.50"),
        ("ECS3.0_dT-6.0_veg0.0", "ECS = 3.0 K\nΔT = −6.0 ± 1.0 K\nF_veg = 0.00 (no veg)"),
        ("ECS2.8_dT-6.1_veg-1.1", "ECS = 2.8 K\nΔT = −6.1 ± 0.2 K\nF_veg = −1.10 ± 0.50"),
        ("ECS3.0_dT-4.5_veg-1.1", "ECS = 3.0 K\nΔT = −4.5 ± 0.9 K\nF_veg = −1.10 ± 0.50"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.7), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Panel (a): ±1σ uncertainty separation across the 4 target cases
    ax = axes[0]
    ax.axvline(0.0, color="0.65", lw=0.9, zorder=1)
    ax.axvline(-0.28, color="#b22222", ls="--", lw=1.3, zorder=2,
               label=r"Ohgaito 2018 ($F_{\mathrm{dust}} = -0.28$ at $\varepsilon_{\mathrm{dust}}=1$)")
    ax.axvspan(-1.00, -0.90, color="#8c564b", alpha=0.18, zorder=1,
               label=r"Takemura 2009 / WCRP20 ($-0.90$ to $-1.00$)")

    offsets = [-0.21, -0.07, +0.07, +0.21]
    specs = [
        ("required_epsDust_Fdust_1sd_dT_only", "0.45", 1.8, "x", 5.2, r"$\Delta T$-only ($\pm 1\sigma$)"),
        ("required_epsDust_Fdust_1sd_S2", "#1f77b4", 3.2, "o", 5.0, r"$\Delta T + F$ (S2: Zhu21 $\sigma_{\mathrm{LIS}}=0.20$)"),
        ("required_epsDust_Fdust_1sd_S1", "#d95f02", 3.2, "s", 4.8, r"$\Delta T + F$ (S1: WCRP20 $\sigma_{\mathrm{LIS}}=0.70$)"),
        ("required_epsDust_Fdust_1sd_full_S1_with_F2x_eps", "#7570b3", 1.8, "D", 4.4, r"Full S1 ($+F_{2\times}, \varepsilon_{\mathrm{GHG}}, \varepsilon_{\mathrm{LIS}}$ spreads)"),
    ]

    y = np.arange(len(rows))
    for i, (key, _lbl) in enumerate(rows):
        d = dust[key]
        mu = d["required_epsDust_Fdust_mean"]
        for off, (sd_key, col, lw, mk, ms, leg_lbl) in zip(offsets, specs):
            sd = d[sd_key]
            yi = i + off
            ax.plot([mu - sd, mu + sd], [yi, yi], color=col, lw=lw, solid_capstyle="round", zorder=3)
            ax.plot(mu, yi, ls="-", lw=min(lw, 2.2), marker=mk, color=col,
                    mfc="white" if mk != "x" else col, mec=col,
                    ms=ms, mew=1.4, zorder=4, label=leg_lbl if i == 0 else None)
        # Annotate exact S2 / S1 z-scores relative to -0.28 W m^-2 clearly away from vertical lines
        zs2 = d["z_vs_Ohgaito_m0p28_S2"]
        zs1 = d["z_vs_Ohgaito_m0p28_S1"]
        x_end = mu + d["required_epsDust_Fdust_1sd_full_S1_with_F2x_eps"]
        x_txt = max(x_end + 0.14, 0.14) if key in ("ECS3.0_dT-6.0_veg0.0", "ECS2.8_dT-6.1_veg-1.1") else (x_end + 0.14)
        if key == "ECS2.8_dT-6.1_veg-1.1":
            ax.text(x_txt, i, f"S2: {zs2:.2f}σ\nS1: {zs1:.2f}σ", va="center", fontsize=7.8,
                    fontweight="bold", color="#222222",
                    bbox=dict(boxstyle="round,pad=0.20", fc="#fff8dc", ec="0.65", alpha=0.95))
        else:
            ax.text(x_txt, i, f"{zs2:.2f}σ / {zs1:.2f}σ", va="center", fontsize=7.6, color="0.3")

    ax.set_yticks(y)
    ax.set_yticklabels([lbl for _, lbl in rows], fontsize=8.0)
    ax.set_ylim(4.45, -0.55)
    ax.set_xlim(-4.1, 4.15)
    ax.set_xlabel(r"Required dust effective forcing $\varepsilon_{\mathrm{dust}} F_{\mathrm{dust}}$ (W m$^{-2}$, mean $\pm 1\sigma$)")
    ax.set_title(r"(a) Required $\varepsilon_{\mathrm{dust}} F_{\mathrm{dust}}$: Temperature-Only vs. Propagated Forcing Spreads")
    ax.legend(loc="lower left", ncol=2, fontsize=6.9, frameon=True, framealpha=0.95)
    ax.grid(axis="x", alpha=0.25)

    # Panel (b): Variance share (%) breakdown for the two headline cases (S2 & S1)
    ax = axes[1]
    v_rows = [
        ("ECS3.0_dT-6.0_veg-1.1", "variance_share_pct_S2", "ECS = 3.0 K\nΔT = −6.0 ± 1.0 K\n(S2 / Zhu21)"),
        ("ECS3.0_dT-6.0_veg-1.1", "variance_share_pct_S1", "ECS = 3.0 K\nΔT = −6.0 ± 1.0 K\n(S1 / WCRP20)"),
        ("ECS2.8_dT-6.1_veg-1.1", "variance_share_pct_S2", "ECS = 2.8 K\nΔT = −6.1 ± 0.2 K\n(S2 / Zhu21)"),
        ("ECS2.8_dT-6.1_veg-1.1", "variance_share_pct_S1", "ECS = 2.8 K\nΔT = −6.1 ± 0.2 K\n(S1 / WCRP20)"),
    ]
    comps = [
        ("dT", "#6baed6", r"$\Delta T_{\mathrm{LGM}}$"),
        ("F_LIS", "#31a354", r"$F_{\mathrm{LIS}}$"),
        ("F_veg", "#fd8d3c", r"$F_{\mathrm{veg}}$"),
        ("F_GHG", "#9e9ac8", r"$F_{\mathrm{GHG}}$"),
    ]
    yv = np.arange(len(v_rows))
    left = np.zeros(len(v_rows))
    for ck, col, clbl in comps:
        vals = np.array([dust[rk][vk][ck] for rk, vk, _ in v_rows])
        ax.barh(yv, vals, left=left, height=0.58, color=col, edgecolor="white", linewidth=0.8, label=clbl)
        for i, (lv, v) in enumerate(zip(left, vals)):
            if v >= 8.0:
                ax.text(lv + 0.5 * v, i, f"{v:.1f}%", ha="center", va="center",
                        fontsize=7.6, fontweight="bold", color="#111111")
        left += vals

    ax.set_yticks(yv)
    ax.set_yticklabels([lbl for _, _, lbl in v_rows], fontsize=8.0)
    ax.set_ylim(4.15, -0.55)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of total variance (%)")
    ax.set_title(r"(b) Variance Budget of Required $\varepsilon_{\mathrm{dust}} F_{\mathrm{dust}}$ ($\Delta T + F$)")
    ax.legend(loc="lower center", ncol=4, fontsize=8.0, frameon=True, framealpha=0.95)
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_dust_uncertainty_budget.png"), bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Generate all 4 PC-001251 figures offline from staged data and analysis results."
    )
    parser.add_argument("data_dir", nargs="?", default=DEFAULT_DATA_DIR, help="Input data directory (default: ./data)")
    parser.add_argument("res_dir", nargs="?", default=DEFAULT_RES_DIR, help="Input results directory (default: ./results)")
    parser.add_argument("out_dir", nargs="?", default=DEFAULT_OUT_DIR, help="Output figure directory (default: script dir)")
    args = parser.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)

    with open(os.path.join(args.res_dir, "pc001251_results.json")) as f:
        res = json.load(f)
    maps = np.load(os.path.join(args.res_dir, "miroc_es2l_maps.npz"))
    make_fig1(maps, res, args.out_dir)
    make_fig2(res, args.out_dir)
    make_fig3(res, args.data_dir, args.out_dir)
    make_fig4(res, args.out_dir)
    print("Generated fig1_miroc_aprp_decomp.png, fig2_efficacy_and_scenarios.png, fig3_energy_and_convergence.png, fig4_dust_uncertainty_budget.png")


if __name__ == "__main__":
    main()
