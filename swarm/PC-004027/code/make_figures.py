#!/usr/bin/env python3
"""Generate clean, non-overlapping publication-grade summary figures for PC-004027."""

import argparse
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    args = ap.parse_args()

    sub_data = os.path.join(args.root, "submission", "PC-004027", "data")
    sub_res = os.path.join(args.root, "submission", "PC-004027", "results")
    fig_dir = os.path.join(args.root, "submission", "PC-004027", "figures")
    os.makedirs(fig_dir, exist_ok=True)

    df_rates = pd.read_csv(os.path.join(sub_res, "subtype_occurrence_fractions.csv"))
    df_sens = pd.read_csv(os.path.join(sub_res, "convergence_and_sensitivity.csv"))
    df_phys = pd.read_csv(os.path.join(sub_res, "physics_per_event_eval.csv"))
    df_lc = pd.read_parquet(os.path.join(sub_data, "unified_pre_lc.parquet"))
    rates_sum = json.load(open(os.path.join(sub_res, "precursor_rates_summary.json")))

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # -------------------------------------------------------------------------
    # FIG 1: Efficiency-corrected LF-weighted cumulative precursor occurrence fraction
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.4), sharey=True)
    colors = {
        "IIn": "#d62728", "Ibn": "#ff7f0e", "II_flash": "#1f77b4",
        "II_nonflash": "#2ca02c", "IIb": "#9467bd", "SLSN-II": "#8c564b",
    }
    labels = {
        "IIn": "SN IIn", "Ibn": "SN Ibn", "II_flash": "Flash SN II",
        "II_nonflash": "Normal SN II (non-flash)", "IIb": "SN IIb", "SLSN-II": "SLSN-II",
    }
    offsets = {"IIn": -0.15, "Ibn": -0.09, "II_flash": -0.03, "II_nonflash": 0.03, "IIb": 0.09, "SLSN-II": 0.15}

    for ax, wname, title in zip(axes, ["W90", "W365"],
                                ["Final 3 Months ([-90, -3] d, $\\tau=30$ d)",
                                 "Final Year ([-365, -3] d, $\\tau=30$ d)"]):
        sub = df_rates[(df_rates["window"] == wname) & (df_rates["tau_d"] == 30.0)]
        for st in ["IIn", "Ibn", "II_flash", "II_nonflash", "IIb"]:
            s = sub[sub["subtype"] == st].sort_values("M_lim")
            x = s["M_lim"].values + offsets[st]
            det_m = s["k_det"].values > 0
            ul_m = (s["k_det"].values == 0) & (s["N_eff_lf"].values >= 1.5)
            if np.any(det_m):
                ym = s["f_med"].values[det_m]
                ylo = np.maximum(0.0, ym - s["f_lo68"].values[det_m])
                yhi = np.maximum(0.0, s["f_hi68"].values[det_m] - ym)
                ax.errorbar(x[det_m], ym, yerr=[ylo, yhi], fmt="o-", color=colors[st],
                            label=labels[st], capsize=3, lw=1.7, ms=6)
            if np.any(ul_m):
                lbl = labels[st] + " (95% UL)" if not np.any(det_m) else None
                ax.plot(x[ul_m], s["f_ul95_lf"].values[ul_m], "v--", color=colors[st],
                        label=lbl, lw=1.2, ms=6, alpha=0.88)
        ax.set_yscale("log")
        ax.set_ylim(0.004, 1.35)
        ax.set_xlim(-17.4, -11.6)
        ax.invert_xaxis()
        ax.set_xlabel("Cumulative Peak Magnitude Limit $M_r$ (mag)")
        ax.set_title(title)
        if wname == "W365":
            ax.axhspan(0.15, 0.30, color="#d62728", alpha=0.08, label="Reguitti+24 IIn $t_d/t_c$ (0.15–0.30)")
            ax.axhline(0.292, color="#d62728", ls=":", lw=1.2, label="Reguitti+24 raw IIn (7/24 = 29%)")
        ax.legend(fontsize=8.2, loc="lower left", framealpha=0.92)
    axes[0].set_ylabel("LF-Weighted Occurrence Fraction $f_{\\rm occ}(M \\leq M_r)$")
    fig.suptitle("Homogeneous ZTF (S21 + B23) Precursor Occurrence Fractions Across CCSN Subtypes", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_subtype_occurrence_fractions.png"), dpi=160)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIG 2: Type IIn 2D (M, t) rate acceleration & SN 2019mge candidate
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.1))
    mcmc = rates_sum["poisson_2d_mcmc_IIn"]["n_steps_2000_baseline"]
    t_grid = np.geomspace(5.0, 700.0, 120)
    R0 = 10.0 ** mcmc["log10_R0"]["median"]
    al = mcmc["alpha_mag_slope"]["median"]
    ga = mcmc["gamma_time_index"]["median"]
    ga_lo, ga_hi = mcmc["gamma_time_index"]["ci68"]
    int_M = (10.0 ** (al * (-13.0 + 14.0)) - 10.0 ** (al * (-17.5 + 14.0))) / (al * np.log(10.0))
    rate_t = R0 * int_M * ((t_grid / 90.0) ** (-ga)) * 30.0
    rate_lo = R0 * int_M * ((t_grid / 90.0) ** (-ga_lo)) * 30.0
    rate_hi = R0 * int_M * ((t_grid / 90.0) ** (-ga_hi)) * 30.0
    ax1.loglog(t_grid, rate_t, color="#d62728", lw=2.2,
               label=f"2D Poisson Fit: $\\gamma = {ga:.2f}$ (68% CI: [{ga_lo:.2f}, {ga_hi:.2f}])")
    ax1.fill_between(t_grid, np.minimum(rate_lo, rate_hi), np.maximum(rate_lo, rate_hi),
                     color="#d62728", alpha=0.20)
    ax1.set_xlabel("Time Before Explosion $|t|$ (days)")
    ax1.set_ylabel("Type IIn Precursor Rate ($M_r \\leq -13$, per 30 d per SN)")
    ax1.set_title("Type IIn Pre-Explosion Rate Acceleration", fontsize=11)
    ax1.invert_xaxis()
    ax1.legend(fontsize=8.8, loc="upper left")

    mge = df_lc[df_lc["ztf_short"] == "19abjioie"].copy()
    for band, col, mk in [("r", "#d62728", "o"), ("g", "#1f77b4", "s")]:
        gb = mge[(mge["band"] == band) & (mge["dt"] >= -150) & (mge["dt"] <= -1)].copy()
        gb["bin7"] = np.floor((gb["dt"] + 1.0) / 7.0)
        agg = []
        for _, grp in gb.groupby("bin7"):
            w = 1.0 / (grp["eflux_mgy"].values ** 2)
            fb = np.sum(w * grp["flux_mgy"].values) / np.sum(w)
            efb = np.sqrt(1.0 / np.sum(w) + np.mean(grp["sys_mgy"].values) ** 2)
            agg.append((np.median(grp["dt"].values), fb * 1e9, efb * 1e9))
        arr = np.array(agg)
        ax2.errorbar(arr[:, 0], arr[:, 1], yerr=arr[:, 2], fmt=mk + "-", color=col,
                     ms=5, capsize=2, lw=1.2, label=f"ZTF {band}-band (7d bins)")
    ax2.axhline(0.0, color="k", ls="--", lw=0.8)
    ax2.axvspan(-40, -10, color="gold", alpha=0.18, label="Pre-SN bump ($M_r\\approx-17.3, g-r\\approx+1.3$)")
    ax2.set_xlabel("Time Relative to Bruch+23 EED (days)")
    ax2.set_ylabel("MW-Extinction-Corrected Flux (nMgy)")
    ax2.set_title("Flagged B23 Candidate: SN 2019mge (Flash II; 0.14\" nuclear)", fontsize=10.5)
    ax2.legend(fontsize=8.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_iin_2d_evolution_and_sn2019mge.png"), dpi=160)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIG 3: Pillar 2 Physical Energy-Luminosity-Timescale Budget Comparison
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.4))
    dc = df_phys[df_phys["status"] == "confirmed"].copy()
    st_styles = {
        "IIn": ("#d62728", "o", "SN IIn"),
        "Ibn": ("#ff7f0e", "s", "SN Ibn"),
        "Ibn/IIn": ("#9467bd", "D", "SN Ibn/IIn"),
        "Ic-bl": ("#17becf", "P", "SN Ic-bl (2026gzf)"),
        "II_flash": ("#1f77b4", "*", "Flash SN II (2020tlf)"),
    }
    ax1.fill_between([44.5, 47.3], 38.5, 39.6, color="#2ca02c", alpha=0.18, label="M1: Wave Heating (Wu & Fuller 21/22, O/Ne)")
    ax1.fill_between([45.5, 48.2], 39.0, 41.2, color="#1f77b4", alpha=0.12, label="M2: Pure H-Rich Eruption (Matsumoto+22 / Zha+26)")
    ax1.fill_between([46.5, 49.2], 40.0, 42.5, color="#ff7f0e", alpha=0.10, label="M3: Eruption–CSM Shock (Inoue & Maeda 26)")
    ax1.fill_between([46.5, 49.5], 39.8, 42.5, edgecolor="#000000", facecolor="none", ls="--", lw=1.5,
                     label="M4: Binary CO Accretion/Inspiral (Tsuna+24/26)")
    for st, (col, mk, lbl) in st_styles.items():
        s = dc[dc["subtype"] == st]
        ax1.scatter(s["log10_E_bol_bc1p5"], s["log10_L_bol_bc1p5"], c=col, marker=mk,
                    s=75 if mk != "*" else 160, edgecolors="k", lw=0.6, label=lbl, zorder=5)
    cand = df_phys[df_phys["status"] != "confirmed"]
    if len(cand) > 0:
        ax1.scatter(cand["log10_E_bol_bc1p5"], cand["log10_L_bol_bc1p5"], c="gold", marker="^", s=95,
                    edgecolors="k", lw=0.8, label="SN 2019mge (B23 cand.)", zorder=6)
    ax1.set_xlim(45.5, 50.2)
    ax1.set_ylim(39.0, 42.8)
    ax1.set_xlabel("$\\log_{10}(E_{\\rm rad,bol} / \\mathrm{erg})$ (BC = 1.5 for single-band)")
    ax1.set_ylabel("$\\log_{10}(L_{\\rm peak,bol} / \\mathrm{erg\\,s^{-1}})$")
    ax1.set_title("Precursor Energy–Luminosity Budget vs Mechanisms", fontsize=11)
    ax1.legend(fontsize=7.5, loc="lower right", framealpha=0.92)

    ax2.axhspan(5, 150, color="#ff7f0e", alpha=0.10, label="M3 Ibn Shock-Powered Window (Inoue & Maeda 26)")
    ax2.axhspan(365, 6000, color="#7f7f7f", alpha=0.14, label="Multi-Year Regime (M4 Binary Inspiral / LBV)")
    ax2.axvline(45, color="#2ca02c", ls=":", lw=1.3, label="High-mass wave shell-merger window (<45 d)")
    for st, (col, mk, lbl) in st_styles.items():
        s = dc[dc["subtype"] == st]
        ax2.scatter(s["t_pre_onset_d"], s["dur_active_d"], c=col, marker=mk,
                    s=75 if mk != "*" else 160, edgecolors="k", lw=0.6, label=lbl, zorder=5)
    for nm, xy_off in [("SN2023fyq", (6, -12)), ("SN2023zkd", (-62, 6)), ("SN2006jc", (8, -3)),
                       ("SN2025kzr", (7, -4)), ("SN2020tlf", (-62, 6)), ("SN2022pda", (-58, -4)),
                       ("SN2026gzf", (-62, -10))]:
        r = dc[dc["sn_name"] == nm]
        if len(r) > 0:
            ax2.annotate(nm, (r["t_pre_onset_d"].values[0], r["dur_active_d"].values[0]),
                         xytext=xy_off, textcoords="offset points", fontsize=7.5)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(8, 6500)
    ax2.set_ylim(5, 6500)
    ax2.set_xlabel("Pre-Explosion Onset Time $|t_{\\rm onset}|$ (days)")
    ax2.set_ylabel("Active Outburst Duration $\\Delta t$ (days)")
    ax2.set_title("Timescale Separation: Single Shocks vs Multi-Year", fontsize=11)
    ax2.legend(fontsize=7.4, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_physics_energy_luminosity_budget.png"), dpi=160)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIG 4: Sensitivity Forest Plot & Volumetric CCSN Rate Budget
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 6.2), gridspec_kw={"width_ratios": [1.35, 1.0]})
    s_iin = df_sens[df_sens["subtype"] == "IIn"].reset_index(drop=True)
    y_pos = np.arange(len(s_iin))
    ax1.errorbar(s_iin["f_med"], y_pos,
                 xerr=[np.maximum(0, s_iin["f_med"] - s_iin["f_lo68"]),
                       np.maximum(0, s_iin["f_hi68"] - s_iin["f_med"])],
                 fmt="o", color="#d62728", capsize=3, ms=5)
    base_val = s_iin[s_iin["variant"] == "N_inj=200"]["f_med"].values[0]
    ax1.axvline(base_val, color="#d62728", ls=":", lw=1.1, alpha=0.6)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([f"{r['axis']}: {r['variant']}" for _, r in s_iin.iterrows()], fontsize=7.8)
    ax1.invert_yaxis()
    ax1.set_xlim(0.0, 0.90)
    ax1.set_xlabel("Type IIn $f_{\\rm occ}$ (W365, $M_r \\leq -14$, $\\tau=30$ d)")
    ax1.set_title("Convergence & Systematic Sensitivity Audit", fontsize=11)

    vb = rates_sum["volumetric_ccsn_budget_W365_Mle14_tau30"]
    cats = ["SN IIn\n(6% CCSN)", "SN Ibn\n(1% CCSN,\n95% UL)", "Normal II\n(45% CCSN,\n95% UL)",
            "Flash II\n(25% CCSN,\n95% UL)", "Tsuna+24\nCO Binary\nPred."]
    vals = [vb["IIn_contribution_pct_of_CCSNe"][0], vb["Ibn_ul95_pct_of_CCSNe"],
            vb["II_nonflash_ul95_lf_pct_of_CCSNe"], vb["II_flash_ul95_lf_pct_of_CCSNe"], 1.1]
    bar_cols = ["#d62728", "#ff7f0e", "#2ca02c", "#1f77b4", "#7f7f7f"]
    ax2.bar(np.arange(len(cats)), vals, color=bar_cols, alpha=0.82, edgecolor="k", width=0.62)
    ax2.errorbar([0], [vals[0]],
                 yerr=[[max(0, vals[0] - vb["IIn_contribution_pct_of_CCSNe"][1])],
                       [max(0, vb["IIn_contribution_pct_of_CCSNe"][2] - vals[0])]],
                 fmt="none", ecolor="k", capsize=5, lw=1.6)
    ax2.axhspan(1.0, 3.0, color="#7f7f7f", alpha=0.14, label="Close CO-binary rate (~1–3% CCSN)")
    ax2.set_xticks(np.arange(len(cats)))
    ax2.set_xticklabels(cats, fontsize=8.2)
    ax2.set_ylabel("Volumetric Rate (% of ALL CCSNe)")
    ax2.set_title("Volumetric Bright Precursor Budget ($M_r \\leq -14$, 1 yr)", fontsize=10.5)
    ax2.legend(fontsize=8.5, loc="upper right")
    fig.tight_layout(w_pad=2.5)
    fig.savefig(os.path.join(fig_dir, "fig4_sensitivity_and_volumetric_budget.png"), dpi=160)
    plt.close(fig)
    print(f"[Figures] Saved 4 polished summary figures to {fig_dir}")


if __name__ == "__main__":
    main()
