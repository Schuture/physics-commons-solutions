#!/usr/bin/env python3
"""Generate publication-grade summary and difference-image vetting figures for PC-004027."""

import argparse
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_base = os.path.dirname(script_dir)

    ap = argparse.ArgumentParser()
    ap.add_argument("--base-dir", default=default_base)
    ap.add_argument("--root", default=None)
    args = ap.parse_args()

    base_dir = args.base_dir
    if args.root is not None:
        cand = os.path.join(args.root, "submission")
        if os.path.isdir(cand):
            base_dir = cand

    sub_data = os.path.join(base_dir, "data")
    sub_res = os.path.join(base_dir, "results")
    fig_dir = os.path.join(base_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    df_rates = pd.read_csv(os.path.join(sub_res, "subtype_occurrence_fractions.csv"))
    df_sens = pd.read_csv(os.path.join(sub_res, "convergence_and_sensitivity.csv"))
    df_phys = pd.read_csv(os.path.join(sub_res, "physics_per_event_eval.csv"))
    df_b23 = pd.read_csv(os.path.join(sub_res, "b23_candidate_limits.csv"))
    df_lc = pd.read_parquet(os.path.join(sub_data, "unified_pre_lc.parquet"))
    rates_sum = json.load(open(os.path.join(sub_res, "precursor_rates_summary.json")))
    vet_sum = json.load(open(os.path.join(sub_res, "b23_diffimg_vetting.json")))

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # -------------------------------------------------------------------------
    # FIG 1: Efficiency-corrected cumulative occurrence fractions (W90 & W365)
    #   Includes 2D Poisson IIn (preferred, monotonic), 1D LF-weighted, S21 Fig 8,
    #   and BOTH strict (k=0) and diffimg-ambiguous-candidate-counted II limits!
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.6), sharey=True)
    colors = {
        "IIn": "#d62728", "Ibn": "#ff7f0e", "II_flash": "#1f77b4",
        "II_nonflash": "#2ca02c", "IIb": "#9467bd",
    }
    labels = {
        "IIn": "SN IIn (1D uniform-t)", "Ibn": "SN Ibn", "II_flash": "Flash SN II (k=0)",
        "II_nonflash": "Normal SN II non-flash (k=0)", "IIb": "SN IIb",
    }
    offsets = {"IIn": -0.16, "Ibn": -0.09, "II_flash": -0.02, "II_nonflash": 0.05, "IIb": 0.12}
    mcmc = rates_sum["poisson_2d_mcmc_IIn"]["n_steps_2000_baseline"]

    for ax, wname, title in zip(axes, ["W90", "W365"],
                                ["Final 3 Months ([-90, -3] d, $\\tau=30$ d)",
                                 "Final Year ([-365, -3] d, $\\tau=30$ d)"]):
        # Preferred 2D Poisson IIn curve (monotonic across W90 -> W365)
        m_pts = np.array([-16.0, -15.0, -14.0, -13.0])
        p2d_keys = [f"f_occ_poisson_{wname}_Mle{int(abs(m))}" for m in m_pts]
        ym2 = np.array([mcmc[k]["median"] for k in p2d_keys])
        ylo2 = ym2 - np.array([mcmc[k]["ci68"][0] for k in p2d_keys])
        yhi2 = np.array([mcmc[k]["ci68"][1] for k in p2d_keys]) - ym2
        ax.errorbar(m_pts - 0.24, ym2, yerr=[ylo2, yhi2], fmt="s-", color="#8b0000",
                    label="SN IIn (2D Poisson, pref.)", capsize=3, lw=2.0, ms=6.2, zorder=6)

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
                ax.errorbar(x[det_m], ym, yerr=[ylo, yhi], fmt="o--", color=colors[st],
                            label=labels[st], capsize=2.5, lw=1.3, ms=5.2, alpha=0.82)
            if np.any(ul_m):
                lbl = labels[st] + " (95% UL)" if not np.any(det_m) else None
                ax.plot(x[ul_m], s["f_ul95_lf"].values[ul_m], "v--", color=colors[st],
                        label=lbl, lw=1.2, ms=6, alpha=0.88)

        # Overlay candidate-inclusive 95% ULs at M=-14 (diffimg-confirmed ambiguous cands)
        amb = df_b23[(df_b23["window"] == wname) & (df_b23["scenario"] == "diffimg_incl_2019mge_2020ykb")]
        for st, mk_c, dx in [("II_flash", "#1f77b4", -0.02), ("II_nonflash", "#2ca02c", 0.05)]:
            rv = amb[amb["subtype"] == st].iloc[0]
            lbl = f"{'Flash II (+19mge)' if st=='II_flash' else 'Non-flash II (+20ykb)'} 95% UL"
            ax.plot([-14.0 + dx], [rv["f_ul95_lf"]], "v", mfc="none", mec=mk_c, mew=1.8, ms=8.5, label=lbl, zorder=7)

        if wname == "W90":
            # Strotjohann+21 Fig. 8 published per-SN fractions (95% CI)
            ax.errorbar([-16.0 + 0.22, -13.0 + 0.22], [0.04, 0.25],
                        yerr=[[0.04 - 0.011, 0.25 - 0.05], [0.14 - 0.04, 0.69 - 0.25]],
                        fmt="D", color="black", mfc="white", ms=6, capsize=3, lw=1.3,
                        label="Strotjohann+21 Fig. 8 (95% CI)", zorder=8)
        else:
            ax.axhspan(0.15, 0.30, color="#d62728", alpha=0.08, label="Reguitti+24 IIn $t_d/t_c$ (0.15–0.30)")
            ax.axhline(0.292, color="#d62728", ls=":", lw=1.2, label="Reguitti+24 raw IIn (7/24 = 29%)")

        ax.set_yscale("log")
        ax.set_ylim(0.004, 1.35)
        ax.set_xlim(-17.4, -11.6)
        ax.invert_xaxis()
        ax.set_xlabel("Cumulative Peak Magnitude Limit $M_r$ (mag)")
        ax.set_title(title)
        ax.legend(fontsize=7.3, loc="lower left", framealpha=0.92, ncol=1)

    axes[0].set_ylabel("Precursor Occurrence Fraction $f_{\\rm occ}(M \\leq M_r)$")
    fig.suptitle("Homogeneous ZTF (S21 + B23) Precursor Occurrence Fractions Across CCSN Subtypes", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_subtype_occurrence_fractions.png"), dpi=160)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIG 2: Type IIn 2D (M, t) rate acceleration & SN 2019mge candidate LC
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.1))
    t_grid = np.geomspace(5.0, 700.0, 120)
    R0 = 10.0 ** mcmc["log10_R0"]["median"]
    al = mcmc["alpha_mag_slope"]["median"]
    ga = mcmc["gamma_time_index"]["median"]
    ga_lo, ga_hi = mcmc["gamma_time_index"]["ci68"]
    int_M = (10.0 ** (al * (-13.0 + 14.0)) - 10.0 ** (al * (-17.5 + 14.0))) / (al * np.log(10.0))
    rate_t = R0 * int_M * ((t_grid / 90.0) ** (-ga)) * 30.0
    rate_lo = R0 * int_M * ((t_grid / 90.0) ** (-ga_lo)) * 30.0
    rate_hi = R0 * int_M * ((t_grid / 90.0) ** (-ga_hi)) * 30.0
    ppc_p = mcmc.get("ppc_goodness_of_fit", {}).get("p_ppc_2d_5x5_deviance", np.nan)
    ppc_s = f"; $p_{{\\rm PPC}} = {ppc_p:.2f}$" if np.isfinite(ppc_p) else ""
    ax1.loglog(t_grid, rate_t, color="#d62728", lw=2.2,
               label=f"2D Poisson Fit: $\\gamma = {ga:.2f}$ (68% CI: [{ga_lo:.2f}, {ga_hi:.2f}]{ppc_s})")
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
    ax2.axvspan(-40, -10, color="gold", alpha=0.18, label="Diff-img confirmed bump ($M_r\\approx-17.3, g-r\\approx+1.3$)")
    ax2.set_xlabel("Time Relative to Bruch+23 EED (days)")
    ax2.set_ylabel("MW-Extinction-Corrected Flux (nMgy)")
    ax2.set_title("SN 2019mge (Flash II): Diff-Img Confirmed, 0.14\"–0.17\" Nuclear", fontsize=10.3)
    ax2.legend(fontsize=8.4, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_iin_2d_evolution_and_sn2019mge.png"), dpi=160)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIG 3: Pillar 2 Physical Budget with INDEPENDENT M4a/M4b Bounds (NO 3e49 cap!)
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.5))
    dc = df_phys[df_phys["status"] == "confirmed"].copy()
    st_styles = {
        "IIn": ("#d62728", "o", "SN IIn"),
        "Ibn": ("#ff7f0e", "s", "SN Ibn"),
        "Ibn/IIn": ("#9467bd", "D", "SN Ibn/IIn"),
        "Ic-bl": ("#17becf", "P", "SN Ic-bl (2026gzf)"),
        "II_flash": ("#1f77b4", "*", "Flash SN II (2020tlf)"),
    }
    ax1.fill_between([44.5, 47.3], 38.5, 39.6, color="#2ca02c", alpha=0.20, label="M1: Wave Heating (Wu & Fuller 21/22, O/Ne)")
    ax1.fill_between([45.5, 48.18], 39.0, 41.18, color="#1f77b4", alpha=0.12, label="M2: Pure H-Rich Eruption (Matsumoto+22 / Zha+26)")
    ax1.fill_between([46.5, 49.18], 40.0, 42.48, color="#ff7f0e", alpha=0.10, label="M3: Eruption–CSM Shock (Inoue & Maeda 26)")
    # Independent Table 5 M4a ceiling (9.79e48 -> log10=48.99)
    ax1.fill_between([46.5, np.log10(9.79e48)], 39.8, np.log10(2.0e42), edgecolor="#000000", facecolor="none", ls="--", lw=1.6,
                     label="M4a: Bondi Capture ($10\\,M_\\odot$ BH, Table 5: $\\leq 9.8\\times 10^{48}$ erg)")
    # Independent Table 6 M4b 10 Msun BH inspiral (H-rich 4 yr: 8.5e48; He/WR 12 yr: 2.68e49)
    ax1.fill_between([48.0, np.log10(2.68e49)], 40.0, np.log10(8.2e41), edgecolor="#444444", facecolor="none", ls=":", lw=1.6,
                     label="M4b: $10\\,M_\\odot$ BH Inspiral (Table 6: $8.5\\times 10^{48}$ H / $2.7\\times 10^{49}$ He)")
    for st, (col, mk, lbl) in st_styles.items():
        s = dc[dc["subtype"] == st]
        ax1.scatter(s["log10_E_bol_bc1p5"], s["log10_L_bol_bc1p5"], c=col, marker=mk,
                    s=75 if mk != "*" else 160, edgecolors="k", lw=0.6, label=lbl, zorder=5)
    for nm, xy_off in [("SN2023zkd", (6, -4)), ("SN2026gzf", (-42, -14)), ("SN2019aafe", (6, 4)), ("SN2022pda", (8, -2))]:
        r = dc[dc["sn_name"] == nm]
        if len(r) > 0:
            ax1.annotate(nm, (r["log10_E_bol_bc1p5"].values[0], r["log10_L_bol_bc1p5"].values[0]),
                         xytext=xy_off, textcoords="offset points", fontsize=7.5)
    cand = df_phys[df_phys["status"] != "confirmed"]
    if len(cand) > 0:
        ax1.scatter(cand["log10_E_bol_bc1p5"], cand["log10_L_bol_bc1p5"], c="gold", marker="^", s=95,
                    edgecolors="k", lw=0.8, label="SN 2019mge (diff-img cand.)", zorder=6)
    ax1.set_xlim(45.5, 50.0)
    ax1.set_ylim(39.0, 42.8)
    ax1.set_xlabel("$\\log_{10}(E_{\\rm rad,bol} / \\mathrm{erg})$ (BC = 1.5 for single-band)")
    ax1.set_ylabel("$\\log_{10}(L_{\\rm peak,bol} / \\mathrm{erg\\,s^{-1}})$")
    ax1.set_title("Precursor Energy–Luminosity Budget vs Independent Bounds", fontsize=10.8)
    ax1.legend(fontsize=7.0, loc="lower right", framealpha=0.92)

    ax2.axhspan(5, 150, color="#ff7f0e", alpha=0.10, label="M3 Ibn Shock-Powered Window (Inoue & Maeda 26)")
    ax2.axhspan(365, 6000, color="#7f7f7f", alpha=0.14, label="Multi-Year Regime (M4b Binary Inspiral / LBV)")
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
    ax2.set_title("Timescale Separation: Single Shocks vs Multi-Year", fontsize=10.8)
    ax2.legend(fontsize=7.3, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_physics_energy_luminosity_budget.png"), dpi=160)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIG 4: Sensitivity Forest Plot & Volumetric CCSN Rate Budget (showing BOTH k=0 & cands!)
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.2), gridspec_kw={"width_ratios": [1.3, 1.05]})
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
    ax1.set_xlabel("Type IIn 1D $f_{\\rm occ}$ (W365, $M_r \\leq -14$, $\\tau=30$ d)")
    ax1.set_title("Convergence & Systematic Sensitivity Audit", fontsize=11)

    vb = rates_sum["volumetric_ccsn_budget_W365_Mle14_tau30"]
    cats = ["SN IIn\n(2D Poisson,\n6% CCSN)", "SN Ibn\n(95% UL,\n1% CCSN)",
            "Normal II\n(k=0/+20ykb,\n45% CCSN)", "Flash II\n(k=0/+19mge,\n25% CCSN)",
            "Tsuna+24\nCO Binary\nPred."]
    vals_lo = [vb["IIn_contribution_2D_Poisson_pct_of_CCSNe"][0], vb["Ibn_ul95_pct_of_CCSNe"],
               vb["II_nonflash_ul95_lf_k0_pct_of_CCSNe"], vb["II_flash_ul95_lf_k0_pct_of_CCSNe"], 1.1]
    vals_hi = [np.nan, np.nan, vb["II_nonflash_ul95_lf_incl_2020ykb_pct_of_CCSNe"],
               vb["II_flash_ul95_lf_incl_2019mge_pct_of_CCSNe"], np.nan]
    bar_cols = ["#d62728", "#ff7f0e", "#2ca02c", "#1f77b4", "#7f7f7f"]
    x_i = np.arange(len(cats))
    ax2.bar(x_i, vals_lo, color=bar_cols, alpha=0.82, edgecolor="k", width=0.58, label="Strict vetted (k=0 for II)")
    # Show hatched extension for ambiguous diffimg-confirmed candidates (+2020ykb, +2019mge)
    for idx in (2, 3):
        ax2.bar([idx], [vals_hi[idx] - vals_lo[idx]], bottom=[vals_lo[idx]],
                color=bar_cols[idx], alpha=0.28, edgecolor="k", hatch="//", width=0.58,
                label="Incl. diff-img ambiguous cand." if idx == 2 else None)
    ax2.errorbar([0], [vals_lo[0]],
                 yerr=[[max(0, vals_lo[0] - vb["IIn_contribution_2D_Poisson_pct_of_CCSNe"][1])],
                       [max(0, vb["IIn_contribution_2D_Poisson_pct_of_CCSNe"][2] - vals_lo[0])]],
                 fmt="none", ecolor="k", capsize=5, lw=1.6)
    ax2.axhspan(1.0, 3.0, color="#7f7f7f", alpha=0.14, label="Close CO-binary rate (~1–3% CCSN)")
    ax2.set_xticks(x_i)
    ax2.set_xticklabels(cats, fontsize=8.0)
    ax2.set_ylim(0.0, 6.8)
    ax2.set_ylabel("Volumetric Rate (% of ALL CCSNe)")
    ax2.set_title("Volumetric Bright Precursor Budget ($M_r \\leq -14$, 1 yr)", fontsize=10.5)
    ax2.legend(fontsize=8.0, loc="upper left", framealpha=0.92)
    fig.tight_layout(w_pad=2.5)
    fig.savefig(os.path.join(fig_dir, "fig4_sensitivity_and_volumetric_budget.png"), dpi=160)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIG 5 (NEW): IRSA ZTF Difference-Image Vetting of B23 Candidates
    # -------------------------------------------------------------------------
    stamps_npz = os.path.join(sub_data, "b23_diffimg_stamps.npz")
    if os.path.exists(stamps_npz):
        npz = np.load(stamps_npz)
        plot_rows = [
            ("SN2019mge_r", "SN 2019mge (r): REAL\n(med +8.3σ, 25/25 pos; nuclear)"),
            ("SN2019mge_g", "SN 2019mge (g): REAL\n(red g−r ≈ +1.3, r_see=−0.29)"),
            ("SN2019ewb_r", "SN 2019ewb (r): REJECTED\n(1.92\" dipole; r_see=+0.62, p=.001)"),
            ("SN2020ykb_g", "SN 2020ykb (g, f253+254): REAL\n(blue shelf; ΔBIC=−43 vs PL)"),
        ]
        fig, axes = plt.subplots(4, 4, figsize=(13.6, 13.0))
        for ri, (k, rlbl) in enumerate(plot_rows):
            tinfo = vet_sum["targets"][k]
            for ci, (tag, tlbl, is_diff) in enumerate([
                ("sci", "Host (sci)", False), ("q", "Quiescent diff", True),
                ("pre", "Pre-SN bump diff", True), ("sn", "SN Peak diff", True)
            ]):
                ax = axes[ri, ci]
                img_k = f"{k}_{tag}_img"
                if img_k in npz:
                    img = npz[img_k].astype(np.float64)
                    yy, xx = np.ogrid[-20:21, -20:21]
                    ann = (xx ** 2 + yy ** 2 >= 9 ** 2) & (xx ** 2 + yy ** 2 <= 17 ** 2)
                    img = img - np.median(img[ann])
                    rms = 1.4826 * np.median(np.abs(img[ann]))
                    if is_diff:
                        vmax = max(6.0 * rms, np.percentile(np.abs(img), 99.2)) if tag == "sn" else 6.0 * rms
                        ax.imshow(img, origin="lower", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
                    else:
                        ax.imshow(img, origin="lower", cmap="gray_r",
                                  vmin=np.percentile(img, 5), vmax=np.percentile(img, 99.5))
                    ax.plot(20, 20, "+", color="lime", ms=11, mew=1.4)
                    ax.add_patch(plt.Circle((20, 20), 2.5, fill=False, ec="yellow", ls="--", lw=1.0))
                    n_im = tinfo.get(f"{tag}_n", 0)
                    aps = tinfo.get(f"{tag}_ap_snr", np.nan)
                    pks = tinfo.get(f"{tag}_pk_snr", np.nan)
                    off = tinfo.get(f"{tag}_off_arcsec", np.nan)
                    off_s = f", d={off:.2f}\"" if (off is not None and np.isfinite(off)) else ""
                    ax.set_title(f"{tlbl} (N={n_im})\napSNR={aps:+.1f}, pk={pks:+.1f}{off_s}", fontsize=8.4)
                if ci == 0:
                    ax.set_ylabel(rlbl, fontsize=8.4, fontweight="bold")
                ax.set_xticks([]); ax.set_yticks([])
        fig.suptitle("IRSA Public ZTF Difference-Image Vetting of Bruch+23 Pre-Explosion Candidates (41\" x 41\")", fontsize=11.8)
        fig.tight_layout()
        fig.savefig(os.path.join(fig_dir, "fig5_b23_diffimg_vetting.png"), dpi=160)
        plt.close(fig)

    print(f"[Figures] Saved 5 polished summary & vetting figures to {fig_dir}")


if __name__ == "__main__":
    main()
