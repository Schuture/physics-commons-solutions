"""Generate 3 publication-quality figures for PC-011233 from results.json / CSVs."""
from __future__ import annotations

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import lmo_depth_bound as lmo

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11,
    "legend.fontsize": 8.5, "figure.dpi": 160, "axes.grid": True, "grid.alpha": 0.28,
})


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # (a) Exact spherical-shell D_0 contours in (w_Al,BSM, w_Al,cum) for C_cr = 1.49 wt% (TW14 mid)
    wB = np.linspace(2.8, 6.5, 220)
    wC = np.linspace(0.0, 3.2, 200)
    WB, WC = np.meshgrid(wB, wC)
    f_cr = 0.0496
    f_core = 0.0125
    denom = WB - WC
    num = 1.49 - f_cr * WC
    fsil = np.where((denom > 0) & (num > 0), (num / np.maximum(denom, 1e-9)) / (1.0 - f_core), np.nan)
    D0 = np.where(fsil <= 1.0, lmo.depth_from_lmo_mass_frac(np.clip(fsil, 0, 1), 300.0), np.nan)

    levels = [200, 300, 400, 600, 800, 1000, 1150, 1437]
    cf = ax1.contourf(WB, WC, np.where(fsil <= 1.0, D0, 1550.0),
                      levels=[0, 200, 300, 400, 600, 800, 1000, 1150, 1437.2, 1650],
                      cmap="viridis_r", extend="neither")
    cs = ax1.contour(WB, WC, D0, levels=[200, 400, 600, 800, 1000, 1150], colors="white", linewidths=1.0)
    ax1.clabel(cs, fmt="%d km", fontsize=8, inline=True)
    # Mark excluded (exceeds CMB) region
    ax1.contour(WB, WC, np.where(np.isfinite(fsil), fsil, 2.0), levels=[1.0], colors="#d62728", linewidths=2.2)
    ax1.text(3.25, 2.65, "Excluded\n($D_0 > D_{\\rm CMB}$)", color="#ffdede", fontsize=9, fontweight="bold")
    # Vertical lines for BSM models
    for x, lbl in [(3.15, "Theia"), (3.75, "W05"), (4.49, "S24"), (6.0, "T82")]:
        ax1.axvline(x, color="#222222", ls="--", lw=0.9, alpha=0.8)
        ax1.text(x + 0.04, 0.12, lbl, rotation=90, fontsize=8, color="#111111", va="bottom",
                 bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.7))
    ax1.axhspan(1.3, 3.1, color="orange", alpha=0.10)
    ax1.axhline(1.3, color="#e67e00", ls=":", lw=1.2)
    ax1.axhline(3.1, color="#e67e00", ls=":", lw=1.2, label="TW14 mare mantle (1.3–3.1 wt%)")
    ax1.set_xlabel(r"Bulk Silicate Moon $\mathrm{Al_2O_3}$ (wt%)")
    ax1.set_ylabel(r"Retained LMO mantle $\mathrm{Al_2O_3}$ (wt%)")
    ax1.set_title(r"(a) Exact $D_0$ for $C_{\rm cr}=1.49$ wt% (TW14 midpoint)")
    ax1.legend(loc="upper left", framealpha=0.85)
    cbar = fig.colorbar(cf, ax=ax1, ticks=[200, 400, 600, 800, 1000, 1150, 1437])
    cbar.set_label(r"Initial LMO depth $D_0$ (km)")

    # (b) Exact spherical vs thin-shell amplification and SK22 benchmark
    fs = np.linspace(0.01, 1.0, 200)
    ds = lmo.depth_from_lmo_mass_frac(fs, 300.0)
    dt = lmo.depth_thin_shell(fs, 300.0)
    ax2.plot(fs, ds, color="#1f77b4", lw=2.3, label="Exact spherical shell ($R_c=300$ km)")
    ax2.plot(fs, dt, color="#7f7f7f", lw=1.8, ls="--", label="Thin-shell planar approx")
    ax2.axhline(1150, color="#d62728", ls="-.", lw=1.3, label="SK22 fixed LMO (1,150 km)")
    ax2.axhline(1437.2, color="#222222", ls=":", lw=1.2, label="CMB ($1{,}437$ km)")
    ax2.scatter([0.9664], [1150.0], color="#d62728", s=45, zorder=5)
    ax2.annotate("SK22: 96.6% of $M_{\\rm sil}$\n(plag onset 145–215 km)", xy=(0.9664, 1150),
                 xytext=(0.45, 920), fontsize=8.1,
                 arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0))
    ax2.annotate("2.49× deeper\nthan thin-shell", xy=(1.0, 1437), xytext=(0.68, 700),
                 fontsize=8.1, color="#1f77b4",
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0))
    ax2.set_xlabel(r"Molten silicate mass fraction $f_{\rm sil} = M_{\rm LMO}/M_{\rm sil}$")
    ax2.set_ylabel(r"Initial LMO depth $D_0$ (km)")
    ax2.set_title("(b) Spherical-shell amplification vs. thin-shell limit")
    ax2.set_xlim(0, 1.03)
    ax2.set_ylim(0, 1600)
    ax2.legend(loc="upper left", framealpha=0.90)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_al2o3_depth_bound.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    res = json.load(open(os.path.join(HERE, "results.json")))
    mc = res["mc_results_500k"]
    models = ["Theia_Liu25", "Warren05_Khan06", "Sossi24_BSE", "Enriched_T82"]
    labels = ["Theia\n(3.15%)", "Warren/Khan\n(3.75%)", "Sossi+24 BSE\n(4.49%)", "Enriched T82\n(6.00%)"]
    x = np.arange(len(models))
    w = 0.25

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    regimes = [
        ("strict_floor_wcum0", "Strict floor ($w_{\\rm cum}=0$, TW14)", "#2ca02c"),
        ("mare_basalt_wcum_1p3_3p1", "TW14 + mare mantle (1.3–3.1%)", "#1f77b4"),
        ("primordial_70_95km_wcum0", "SK22 70–95 km crust ($w_{\\rm cum}=0$)", "#d62728"),
    ]
    for k, (rk, rlbl, col) in enumerate(regimes):
        meds = [mc[m][rk]["p50"] for m in models]
        p5s = [mc[m][rk]["p50"] - mc[m][rk]["p5"] for m in models]
        p95s = [mc[m][rk]["p95"] - mc[m][rk]["p50"] for m in models]
        ax1.errorbar(x + (k - 1) * w, meds, yerr=[p5s, p95s], fmt="o", capsize=4,
                     lw=2.0, markersize=6, color=col, label=rlbl)
    ax1.axhspan(500, 600, color="#888888", alpha=0.14, label="Shallow (500–600 km)")
    ax1.axhspan(1000, 1150, color="#9467bd", alpha=0.12, label="Deep (1000–1150 km)")
    ax1.axhline(1437.2, color="#222222", ls=":", lw=1.1)
    ax1.set_xticks(x); ax1.set_xticklabels(labels)
    ax1.set_ylabel(r"Feasible $D_0$ (km; median & 5–95%)")
    ax1.set_title(r"(a) MC feasibility bounds ($N=5\times 10^5$ per model)")
    ax1.set_ylim(0, 1520)
    ax1.legend(loc="upper right", fontsize=7.6, framealpha=0.88)

    # (b) Fraction exceeding CMB (physically excluded for that regime!)
    reg_exc = [
        ("mare_basalt_wcum_1p3_3p1", "TW14 + mare mantle (1.3–3.1%)", "#1f77b4"),
        ("primordial_70_95km_wcum0", "SK22 70–95 km ($w_{\\rm cum}=0$)", "#d62728"),
        ("primordial_70_95km_wcum_1p3_3p1", "SK22 70–95 km + mare (1.3–3.1%)", "#9467bd"),
    ]
    for k, (rk, rlbl, col) in enumerate(reg_exc):
        vals = [100.0 * mc[m][rk]["frac_exceeds_CMB"] for m in models]
        ax2.bar(x + (k - 1) * w, vals, width=w * 0.92, color=col, alpha=0.88, label=rlbl)
    ax2.set_xticks(x); ax2.set_xticklabels(labels)
    ax2.set_ylabel("Draws exceeding CMB (%)")
    ax2.set_title("(b) Whole-mantle-insufficient fraction ($D_0 > 1{,}437$ km)")
    ax2.set_ylim(0, 128)
    ax2.legend(loc="upper right", fontsize=7.8, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_mc_and_exclusion.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    res = json.load(open(os.path.join(HERE, "results.json")))
    ov = res["overturn_table"]
    kr = res["kreep_and_tio2"]["rows"]
    D_ov = [r["D0_km"] for r in ov]
    dI = [1e3 * r["dI_norm"] for r in ov]
    dT = [r["dT_ov_K"] for r in ov]
    d_ibc = [r["d_ibc_km"] for r in ov]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.2))
    ax1.plot(D_ov, dI, "o-", color="#1f77b4", lw=2.2, label=r"$10^3 \times \Delta(I/MR^2)$ (pre − post overturn)")
    ax1.axhline(0.012, color="#d62728", ls="--", lw=1.2, label=r"GRAIL/Konopliv $1\sigma$ ($0.012\times 10^{-3}$)")
    ax1.set_xlabel(r"Initial LMO depth $D_0$ (km)")
    ax1.set_ylabel(r"$10^3 \times \Delta(I/MR^2)$", color="#1f77b4")
    ax1.set_yscale("log")
    ax1.set_title("(a) IBC overturn MOI signature & heating (5% vol. IBC)")
    ax1b = ax1.twinx()
    ax1b.plot(D_ov, dT, "s--", color="#d62728", lw=1.8, label=r"Mean overturn $\Delta T$ (K)")
    ax1b.set_ylabel(r"Mean $\Delta T_{\rm ov}$ (K)", color="#d62728")
    ax1b.grid(False)
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=8.0, framealpha=0.88)

    D_k = [r["D0_km"] for r in kr]
    h_k = [r["h_kreep_km"] for r in kr]
    h_i = [r["h_pure_ilm_equiv_km"] for r in kr]
    ax2.plot(D_k, h_k, "o-", color="#2ca02c", lw=2.2, label="Global KREEP equiv. thickness (1.8 wt%, SK22)")
    ax2.plot(D_ov, d_ibc, "^-.", color="#9467bd", lw=1.9, label="IBC layer thickness (5 vol.%, $\\rho=3740$)")
    ax2.plot(D_k, h_i, "s--", color="#e67e00", lw=1.8, label="Pure ilmenite equiv. (0.21 wt% $\\mathrm{TiO_2}$)")
    ax2.set_xlabel(r"Initial LMO depth $D_0$ (km)")
    ax2.set_ylabel("Global equivalent shell thickness (km)")
    ax2.set_title("(b) Residual KREEP & FeTi-oxide budget vs. $D_0$")
    ax2.set_ylim(0, 34)
    ax2.legend(loc="upper left", fontsize=7.8, framealpha=0.92, ncol=1)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_overturn_and_kreep.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated fig1..fig3 in", HERE)
