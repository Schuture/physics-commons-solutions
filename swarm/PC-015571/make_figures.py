#!/usr/bin/env python3
"""Generate 4 publication-quality figures for PC-015571 from results/*.npz/json."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DATA = HERE / "data"

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.2,
    "figure.dpi": 160,
})

def make_fig1(z, jr):
    dg = z["dG_grid"] * 100.0  # percent
    tt = z["t_grid"]
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8), sharex=True, sharey=True)
    panels = [
        (axes[0, 0], z["V1_dchi2"], z["V1_H0"], None, None, None,
         r"(a) Core Astro+Cosmo ($n_\odot = 5.6$, no Earth)"),
        (axes[0, 1], z["V2_dchi2"], z["V2_H0"], None, None, None,
         r"(b) Core Astro+Cosmo ($n_\odot = 4.0$, no Earth)"),
        (axes[1, 0], z["V8_dchi2"], z["V1_H0"], z["SB_pre_n56"], z["RG_L13_n56"], z["RG_WT15_n56"],
         r"(c) Full Joint (+BM3 Geo + PhanDA/EBM, $n_\odot = 5.6$)"),
        (axes[1, 1], z["V14_dchi2"], z["V14_H0"], None, None, None,
         r"(d) Stress-Test (no J2343, $-1\%\,R$, $n_\odot=4$, decoupled $G_{\rm cosmo}$)"),
    ]
    levels = [2.30, 6.18, 11.83, 28.74]  # 1,2,3,5 sigma (2 dof) relative to chi2_min
    labels_lvl = {2.30: r"1$\sigma$", 6.18: r"2$\sigma$", 11.83: r"3$\sigma$", 28.74: r"5$\sigma$"}
    for ax, dc2, h0, sb_pre, rg_l13, rg_wt15, title in panels:
        rel = (dc2 - np.min(dc2)).T
        im = ax.contourf(tt, dg, np.clip(rel, 0, 50), levels=np.linspace(0, 50, 26), cmap="viridis_r", alpha=0.82)
        cs = ax.contour(tt, dg, rel, levels=levels, colors="white", linewidths=[1.1, 1.3, 1.3, 1.0], linestyles=["-", "--", "-.", ":"])
        ax.clabel(cs, fmt=labels_lvl, fontsize=7.5, inline=True)
        # H0 <= 68.4 tension-solving band
        ax.contour(tt, dg, h0.T, levels=[68.4, 70.0], colors=["#ff3b30", "#ff9500"], linewidths=[1.8, 1.1], linestyles=["-", "--"])
        if rg_wt15 is not None:
            ax.contourf(tt, dg, rg_wt15.astype(float).T, levels=[0.5, 1.5], colors=["#e76f51"], alpha=0.18, hatches=["///"])
            ax.contour(tt, dg, rg_wt15.astype(float).T, levels=[0.5], colors=["#d62828"], linewidths=1.3)
        if rg_l13 is not None:
            ax.contour(tt, dg, rg_l13.astype(float).T, levels=[0.5], colors=["#f77f00"], linewidths=1.2, linestyles=":")
        if sb_pre is not None:
            ax.contourf(tt, dg, sb_pre.astype(float).T, levels=[0.5, 1.5], colors=["#00b4d8"], alpha=0.22, hatches=["\\\\\\"])
            ax.contour(tt, dg, sb_pre.astype(float).T, levels=[0.5], colors=["#0077b6"], linewidths=1.3)
        # GR line
        ax.axhline(0.0, color="k", lw=0.7, ls=":", alpha=0.6)
        # Benchmarks
        ax.scatter([73], [4.0], marker="*", s=130, color="#ffd60a", edgecolor="k", zorder=6)
        ax.scatter([130], [11.0], marker="D", s=45, color="#e63946", edgecolor="k", zorder=6)
        ax.scatter([130], [5.0], marker="s", s=40, color="#f77f00", edgecolor="k", zorder=6)
        ax.scatter([182.5], [10.0], marker="^", s=50, color="#a8dadc", edgecolor="k", zorder=6)
        # Best fit
        ig_b, it_b = np.unravel_index(np.argmin(rel), rel.shape)
        ax.scatter([tt[it_b]], [dg[ig_b]], marker="x", s=65, color="black", linewidths=2.0, zorder=7)
        ax.set_title(title)
        ax.set_xlim(25, 305)
        ax.set_ylim(-8, 16)
    axes[1, 0].set_xlabel(r"Lookback time $t_t$ (Myr)")
    axes[1, 1].set_xlabel(r"Lookback time $t_t$ (Myr)")
    axes[0, 0].set_ylabel(r"$\Delta G / G_0$ (%)")
    axes[1, 0].set_ylabel(r"$\Delta G / G_0$ (%)")
    legend_elems = [
        Line2D([0], [0], color="#ff3b30", lw=1.8, label=r"$H_0^{\rm DL} = 68.4$ km/s/Mpc"),
        Line2D([0], [0], color="#ff9500", lw=1.1, ls="--", label=r"$H_0^{\rm DL} = 70.0$ km/s/Mpc"),
        Line2D([0], [0], color="#d62828", lw=1.3, label=r"Pre-step $S_{\rm pre}>1.21\,S_0$ (WT15 runaway, c)"),
        Line2D([0], [0], color="#f77f00", lw=1.2, ls=":", label=r"Pre-step $S_{\rm pre}=1.10\,S_0$ (L13 runaway, c)"),
        Line2D([0], [0], color="#0077b6", lw=1.3, label=r"Pre-step Snowball ($\delta<0$, panel c)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#ffd60a", markeredgecolor="k", markersize=10, label="EGSM"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#e63946", markeredgecolor="k", markersize=6.5, label="OGSM"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#f77f00", markeredgecolor="k", markersize=6.5, label="GSM-130"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#a8dadc", markeredgecolor="k", markersize=7, label="PP-step"),
        Line2D([0], [0], marker="x", color="k", linestyle="None", markersize=7, markeredgewidth=2, label="Joint best fit"),
    ]
    fig.legend(handles=legend_elems, loc="lower center", ncol=5, frameon=True, bbox_to_anchor=(0.5, 0.004), fontsize=7.6)
    fig.suptitle(r"PC-015571 Joint Observational Exclusion Contours ($\beta_{\rm SN}=+1.46$, $\beta_{\rm Cep}=4.66$ [$B=4$])", y=0.985, fontsize=12.5)
    fig.tight_layout(rect=[0, 0.075, 1, 0.96])
    fig.savefig(HERE / "fig1_joint_contours.png")
    plt.close(fig)

def make_fig2(jr):
    benches = jr["benchmarks"]
    names = [b["benchmark"].split("(")[0].strip() + "\n" + b["benchmark"].split("(")[1][:-1] for b in benches]
    keys = ["d_R22", "d_RD8", "d_Solar_n5.6", "d_CMB_G", "d_Geo_BM3", "d_Clim_n5.6", "d_H0"]
    lbls = ["SH0ES R22", "Red dwarfs (8)", r"Solar ($n=5.6$)", "CMB+BAO+BBN ($G$)", "Geochron. (BM3)", r"Paleoclim. ($n=5.6$)", r"$H_0$ relief"]
    cols = ["#457b9d", "#e63946", "#f4a261", "#6a4c93", "#2a9d8f", "#00b4d8", "#264653"]
    y = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(11.4, 6.4))
    h = 0.115
    x_cap = 185.0
    for k_i, (k, lb, c) in enumerate(zip(keys, lbls, cols)):
        raw_vals = [b[k] for b in benches]
        vals = [min(v, x_cap) for v in raw_vals]
        ax.barh(y + (k_i - 3) * h, vals, height=h * 0.92, label=lb, color=c, edgecolor="none")
        for idx_b, v in enumerate(raw_vals):
            if v > x_cap:
                ax.text(x_cap + 2.0, y[idx_b] + (k_i - 3) * h, f"+{v:.0f}†", va="center", ha="left",
                        fontsize=7.6, color="#0077b6", fontweight="bold")
    ax.axvline(0.0, color="k", lw=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$\Delta\chi^2$ relative to GR ($\Delta G = 0$ at same $t_t$; negative favors $G$-step; † linear-OLR extrap. past runaway)")
    ax.set_title("Per-Probe Breakdown of Literature G-step Benchmarks (Corrected Paleoclimate Reference Epoch)")
    ax.set_xlim(-25, 208)
    ax.grid(axis="x", alpha=0.25)
    ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.14), frameon=True)
    fig.tight_layout(rect=[0, 0.06, 1, 1])
    fig.savefig(HERE / "fig2_benchmark_breakdown.png")
    plt.close(fig)

def make_fig3(z, jr):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7))
    # Panel (a): beta_SN sweep
    sw = jr["beta_SN_sweep"]
    for bcep, style, label_base in [(4.66, "-", r"$B=4$ ($\beta_{\rm Cep}=4.66$)"), (0.66, "--", r"$B=0$ ($\beta_{\rm Cep}=0.66$)")]:
        sub = [r for r in sw if abs(r["beta_Cep"] - bcep) < 1e-3 and r["core_n4_solve"] is not None]
        xs = [r["beta_SN"] for r in sub]
        y4 = [r["core_n4_solve"]["dchi2_vs_GR"] for r in sub]
        y56 = [r["core_n5.6_solve"]["dchi2_vs_GR"] for r in sub]
        ax1.plot(xs, y56, style, color="#e63946", lw=1.9, marker="o", ms=3.5, label=f"Core $n=5.6$, {label_base}")
        ax1.plot(xs, y4, style, color="#1d3557", lw=1.6, marker="s", ms=3.2, label=f"Core $n=4.0$, {label_base}")
    ax1.axhline(0.0, color="k", lw=0.8, ls=":")
    ax1.axvline(1.46, color="#2a9d8f", lw=1.4, ls="-.", label=r"Wright & Li (+1.46)")
    ax1.axvline(-1.50, color="#f4a261", lw=1.4, ls=":", label=r"Chandrasekhar ($-1.50$)")
    ax1.set_ylim(-22, 115)
    ax1.set_xlim(-2.2, 8.2)
    ax1.set_xlabel(r"SN Ia luminosity scaling exponent $\beta_{\rm SN}$ ($L_{\rm SN} \propto G^{\beta_{\rm SN}}$)")
    ax1.set_ylabel(r"Min Core $\Delta\chi^2$ vs GR inside $H_0^{\rm DL} \leq 68.4$")
    ax1.set_title(r"(a) Sensitivity to $\beta_{\rm SN}$ and Cepheid Core $B$")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=7.3, loc="upper right")

    # Panel (b): 1D probe exclusion slice at t_t = 73 Myr (nearest grid node 72.5 Myr)
    dg = z["dG_grid"] * 100.0
    tt = z["t_grid"]
    it73 = int(np.argmin(np.abs(tt - 73.0)))
    ax2.plot(dg, z["dchi2_RD8"][it73], color="#e63946", lw=1.8, label="Red dwarfs (8 stars, 72.5 Myr)")
    ax2.plot(dg, z["dchi2_Sol4"][it73], color="#f4a261", lw=1.8, ls="--", label=r"Solar age ($n=4.0$, $\sigma=0.30$ Gyr)")
    ax2.plot(dg, z["dchi2_Sol56"][it73], color="#d62828", lw=1.5, ls=":", label=r"Solar age ($n=5.6$, $\sigma=0.30$ Gyr)")
    ax2.plot(dg, z["dchi2_Geo"][it73], color="#2a9d8f", lw=1.8, label="Geochronometry (BM3 Earth)")
    ax2.plot(dg, z["dchi2_Clim4"][it73], color="#00b4d8", lw=1.7, ls="-.", label=r"Paleoclimate ($n=4.0$, 1D EBM, 5 K)")
    # CMB lambda_G
    lam = np.sqrt(1.0 + z["dG_grid"])
    c2_cmb = ((lam - 1.0056) / 0.0091) ** 2 - ((1.0 - 1.0056) / 0.0091) ** 2
    ax2.plot(dg, c2_cmb, color="#6a4c93", lw=1.8, label="CMB+BAO+BBN (Lamine+25)")
    ax2.axvline(4.0, color="#ffd60a", lw=1.8, ls="-", label="EGSM (+4%)")
    ax2.axhline(9.0, color="gray", lw=0.8, ls="--", alpha=0.6)
    ax2.text(-7.6, 9.6, r"$3\sigma$ (1 dof)", fontsize=7.5, color="gray")
    ax2.set_xlim(-8, 12)
    ax2.set_ylim(-2, 46)
    ax2.set_xlabel(r"$\Delta G / G_0$ (%)")
    ax2.set_ylabel(r"Individual probe $\Delta\chi^2$ vs GR")
    ax2.set_title(r"(b) 1D Probe Constraints at $t_t \simeq 73$ Myr")
    ax2.grid(alpha=0.25)
    ax2.legend(fontsize=6.9, loc="upper right", framealpha=0.90)
    fig.tight_layout()
    fig.savefig(HERE / "fig3_scaling_sweeps.png")
    plt.close(fig)

def make_fig4(z, pc):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.8))
    # Panel (a): SH0ES R22 intra-calibrator step scan
    t_c = z["cal_step_t_Myr"]
    dM = z["cal_step_dM"]
    sdM = z["cal_step_sdM"]
    ax1.errorbar(t_c, dM, yerr=sdM, fmt="o-", color="#1d3557", ms=4, lw=1.1, capsize=2, label=r"$M'_{B2} - M_{B1}$ (R22 3492 eq.)")
    ax1.axhline(0.0, color="k", lw=0.7, ls=":")
    ax1.axhline(0.1363, color="#e63946", lw=1.4, ls="--", label=r"EGSM pred. ($+0.136$ mag, $\delta=+4\%$)")
    ax1.axvline(73.0, color="#ffd60a", lw=1.5, ls="-", alpha=0.8, label="EGSM 73 Myr (22.4 Mpc)")
    ax1.set_xlim(10, 260)
    ax1.set_ylim(-0.32, 0.32)
    ax1.set_xlabel(r"Transition lookback time $t_t = d_t / c$ (Myr)")
    ax1.set_ylabel(r"Intra-calibrator jump $M'_{B2} - M_{B1}$ (mag)")
    ax1.set_title(r"(a) SH0ES R22 Calibrator Step ($\max\,\Delta\chi^2 = 8.26$, $p_{\rm scan}=0.046$)")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=7.6, loc="lower left")

    # Panel (b): PhanDA GMST (0-200 Myr) vs corrected pre-step EBM states (post-step = modern S_0)
    df = pd.read_csv(DATA / "PhanDA_GMSTandCO2_percentiles.csv")
    df = df[df["AverageAge"] <= 200.0].sort_values("AverageAge")
    ax2.fill_between(df["AverageAge"], df["GMST_16"], df["GMST_84"], color="#457b9d", alpha=0.28, label=r"PhanDA 16–84% (Judd+24)")
    ax2.plot(df["AverageAge"], df["GMST_50"], color="#1d3557", lw=2.0, label="PhanDA median GMST")
    ax2.axhline(0.0, color="#0077b6", lw=1.0, ls="--", alpha=0.7)
    ax2.text(6, 1.5, "Water freezing (0 °C)", fontsize=7.4, color="#0077b6")
    # Shade above ~49 C (post-step 25 C + 24 K EBM offset at S_pre = 1.21 S_0, WT15 3D GCM runaway)
    ax2.axhspan(49.0, 82.0, color="#e76f51", alpha=0.12)
    ax2.axhline(49.0, color="#d62828", lw=0.9, ls=":", alpha=0.8)
    ax2.text(4, 50.3, r"Above ~49 °C: $S_{\rm pre}>1.21\,S_0$ (3D GCM runaway)", fontsize=6.9, color="#b5171e")

    # Arrows show implied PRE-STEP temperature relative to post-step PhanDA (S_post = S_0)
    # EGSM (+4%, 73 Myr): dT_pre = +30.2 to +39.6 K above post-step (25.3 -> 55.5 to 64.9 C relative to PhanDA)
    ax2.annotate("", xy=(73, 64.9), xytext=(73, 25.3), arrowprops=dict(arrowstyle="->", color="#e63946", lw=2.2))
    ax2.text(69.5, 57.5, "EGSM (+4%, 73 Myr)\nPre-step: 1.27–1.35 $S_0$\nLinear EBM: +30 to +40 K\n(exceeds 3D runaway)",
             fontsize=6.9, color="#b5171e", fontweight="bold", ha="right")
    # OGSM (+11%, 130 Myr): S_pre = 1.87-2.21 S_0 (linear EBM +99 to +138 K; Venus-like runaway!)
    ax2.annotate("", xy=(130, 77.0), xytext=(130, 27.4), arrowprops=dict(arrowstyle="->", color="#6a4c93", lw=2.2))
    ax2.text(133.5, 57.5, "OGSM (+11%, 130 Myr)\nPre-step: 1.87–2.21 $S_0$\n(near/above Venus;\nrunaway greenhouse)",
             fontsize=6.9, color="#5a189a", fontweight="bold", ha="left")
    # MP21 (-10%, 145 Myr): S_pre = 0.45-0.53 S_0 -> pre-step Snowball Earth!
    ax2.annotate("", xy=(145, -12.0), xytext=(145, 27.1), arrowprops=dict(arrowstyle="->", color="#0077b6", lw=2.2))
    ax2.text(148.5, -10.0, "MP21 (−10%, 145 Myr)\nPre-step Snowball\n(−65 to −70 °C)",
             fontsize=6.9, color="#005f8d", fontweight="bold")

    ax2.set_xlim(0, 200)
    ax2.set_ylim(-16, 80)
    ax2.set_xlabel("Lookback time (Myr)")
    ax2.set_ylabel(r"Global Mean Surface Temp. (°C)")
    ax2.set_title(r"(b) PhanDA Record vs. Implied Pre-Step EBM States ($S_{\rm post}=S_0$)")
    ax2.grid(alpha=0.25)
    ax2.legend(fontsize=7.3, loc="lower left")
    fig.tight_layout()
    fig.savefig(HERE / "fig4_r22_cal_step_and_earth.png")
    plt.close(fig)

def main():
    z = np.load(RES / "surfaces_2d.npz", allow_pickle=False)
    jr = json.loads((RES / "joint_results.json").read_text())
    pc = json.loads((RES / "physics_checks.json").read_text()) if (RES / "physics_checks.json").exists() else {}
    make_fig1(z, jr)
    make_fig2(jr)
    make_fig3(z, jr)
    make_fig4(z, pc)
    print("Generated fig1..fig4 in", HERE)

if __name__ == "__main__":
    main()
