#!/usr/bin/env python3
"""
Generate 3 clean, publication-grade diagnostic figures for PC-004032 in
figures/ directly from outputs/*.json and data/*.csv.
"""
import os
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE, "outputs")
DATA_DIR = os.path.join(BASE, "data")
FIG_DIR = os.path.join(BASE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
})


def make_all_figures():
    inf = json.load(open(os.path.join(OUT_DIR, "inference_91sesne_results.json")))
    bud = json.load(open(os.path.join(OUT_DIR, "bounds_and_mass_budget_results.json")))

    # =========================================================================
    # Figure 1: Shell-Thickness Posterior, Model Progression & Selection-Matched Bounds
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.4))

    # Panel A: log10(f_thick) posterior median, 68% CI, and 90% CI across models
    models_a = [
        ("F26 Pub.\n(3-scen slab)", -1.18, -1.70, -0.67, None, None, "#7f7f7f"),
        ("M0 Slab\n(6 UV, σM=0)", inf["M0_slab_benchmark"]["baseline_6_uv"]["params"]["log_fthick"]),
        ("M0-H Slab\n(σM=0.6)", inf["M0H_slab_hierarchical"]["fixed_sigmaM_slices"]["sigmaM_0.6"]["params"]["log_fthick"]),
        ("M0-H Slab\n(free σM)", inf["M0H_slab_hierarchical"]["free_sigmaM"]["params"]["log_fthick"]),
        ("M1 ODE s=0\n(6 UV, σM=0)", inf["M1_homologous_single"]["s0_winA"]["params"]["log_fthick"]),
        ("M2 ODE s=0\n(6 UV, hier)", inf["M2_homologous_hierarchical"]["s0_winA"]["params"]["log_fthick"]),
        ("M3-cens ODE\n(WinA, s=0)", inf["M3_joint_uv_wise"]["ode_s0_winA_cens_hier"]["params"]["log_fthick"]),
        ("M3-cens ODE\n(WinA, s=2)", inf["M3_joint_uv_wise"]["ode_s2_winA_cens_hier"]["params"]["log_fthick"]),
        ("M3-cens ODE\n(WinB, s=0)", inf["M3_joint_uv_wise"]["ode_s0_winB_cens_hier"]["params"]["log_fthick"]),
    ]
    ax = axes[0]
    y_pos = np.arange(len(models_a))
    ax.axvspan(np.log10(0.3), 1.0, color="#d9f0d3", alpha=0.55, label="Extended / late-RLOF\n(f_thick ≥ 0.3)")
    ax.axvline(-1.18, color="#7f7f7f", ls="--", lw=1.0, alpha=0.8)
    for idx, item in enumerate(models_a):
        if len(item) == 7:
            lbl, med, lo, hi, _, _, col = item
            ax.errorbar(med, idx, xerr=[[med - lo], [hi - med]], fmt="s", color=col, capsize=3, lw=1.8)
        else:
            lbl, d = item
            col = "#d62728" if "M0" in lbl else ("#1f77b4" if "M1" in lbl or "M2" in lbl else "#2ca02c")
            med, lo, hi, q05, q95 = d["median"], d["q16"], d["q84"], d["q05"], d["q95"]
            ax.plot([q05, q95], [idx, idx], color=col, lw=1.1, alpha=0.5)
            ax.errorbar(med, idx, xerr=[[med - lo], [hi - med]], fmt="o", color=col, capsize=3, lw=2.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([m[0] for m in models_a], fontsize=8)
    ax.set_xlabel(r"$\log_{10}(f_{\mathrm{thick}} = \Delta R / R_{\mathrm{in}})$")
    ax.set_title("(a) Shell-Thickness Posterior Across Models")
    ax.set_xlim(-2.05, 1.05)
    ax.invert_yaxis()
    ax.legend(loc="lower right", framealpha=0.85, fontsize=7.5)
    ax.grid(axis="x", alpha=0.25)

    # Panel B: f_CSM vs mu_logM across models & subtypes
    ax = axes[1]
    pts = [
        ("M0 Slab (6 UV)", inf["M0_slab_benchmark"]["baseline_6_uv"]["params"]["f_CSM"], inf["M0_slab_benchmark"]["baseline_6_uv"]["params"]["logM"], "#d62728", "s"),
        ("M2 ODE WinA (6 UV)", inf["M2_homologous_hierarchical"]["s0_winA"]["params"]["f_CSM"], inf["M2_homologous_hierarchical"]["s0_winA"]["params"]["mu_logM"], "#1f77b4", "^"),
        ("M3-cens WinA (All 91)", inf["M3_joint_uv_wise"]["ode_s0_winA_cens_hier"]["params"]["f_CSM"], inf["M3_joint_uv_wise"]["ode_s0_winA_cens_hier"]["params"]["mu_logM"], "#2ca02c", "o"),
        ("M3-cens WinB (All 91)", inf["M3_joint_uv_wise"]["ode_s0_winB_cens_hier"]["params"]["f_CSM"], inf["M3_joint_uv_wise"]["ode_s0_winB_cens_hier"]["params"]["mu_logM"], "#9467bd", "D"),
        ("M4 IIb+Ib (N=57, WinA)", inf["M4_subtype_and_contamination"]["IIb_plus_Ib"]["joint_winA_s0_hier"]["params"]["f_CSM"], inf["M4_subtype_and_contamination"]["IIb_plus_Ib"]["joint_winA_s0_hier"]["params"]["mu_logM"], "#ff7f0e", "P"),
        ("M4 Ic+Ic-BL ex-20oi (WinA)", inf["M4_subtype_and_contamination"]["Ic_plus_IcBL_excl_2020oi"]["joint_winA_s0_hier"]["params"]["f_CSM"], inf["M4_subtype_and_contamination"]["Ic_plus_IcBL_excl_2020oi"]["joint_winA_s0_hier"]["params"]["mu_logM"], "#8c564b", "X"),
    ]
    for lbl, pf, pm, col, mk in pts:
        ax.errorbar(
            pm["median"], pf["median"],
            xerr=[[pm["median"] - pm["q16"]], [pm["q84"] - pm["median"]]],
            yerr=[[pf["median"] - pf["q16"]], [pf["q84"] - pf["median"]]],
            fmt=mk, color=col, capsize=3, lw=1.5, ms=6.5, label=lbl,
        )
    ax.set_xlabel(r"Median $\log_{10}(M_{\mathrm{CSM}}/M_\odot)$")
    ax.set_ylabel(r"Late-Interaction Fraction $f_{\mathrm{CSM}}$")
    ax.set_title(r"(b) $f_{\mathrm{CSM}}$ vs. $M_{\mathrm{CSM}}$ Shift & Subtypes")
    ax.set_xlim(-2.5, 0.05)
    ax.set_ylim(0.0, 0.60)
    ax.legend(loc="upper left", fontsize=7.5, framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel C: Selection-matched massive-shell 95% upper bounds (HST+WISE vs Margutti+17 Radio)
    ax = axes[2]
    brows = [r for r in bud["massive_shell_upper_bounds"]["HST_WISE_91SESNe_bounds"] if r["window"] == "R_0.9e16_to_1.3e17cm" and r["f_thick"] == 1.0]
    ms = [r["M_thresh_Msun"] for r in brows]
    ub_lum_05 = [r["all91_fd05_k_lum"]["ub95_flat"] * 100 for r in brows]
    ub_lum_10 = [r["all91_fd10_k_lum"]["ub95_flat"] * 100 for r in brows]
    ub_all_10 = [r["all91_fd10_all_det"]["ub95_flat"] * 100 for r in brows]
    # Strict M_W2 <= -18.2 matched curves (plot M >= 0.3, 0.5, 1.0 where shells reach IR bright regime)
    brows_hi = [r for r in brows if r["M_thresh_Msun"] >= 0.3]
    ms_hi = [r["M_thresh_Msun"] for r in brows_hi]
    ub_14c_10 = [r["all91_fd10_k_14c_strict"]["ub95_flat"] * 100 for r in brows_hi]
    ub_14c_05 = [r["all91_fd05_k_14c_strict"]["ub95_flat"] * 100 for r in brows_hi]
    ax.plot(ms, ub_lum_10, "o--", color="#d62728", label=r"Matched lum.-compat. ($f_{\rm dust}=1.0$)")
    ax.plot(ms, ub_lum_05, "o-", color="#ff7f0e", label=r"Matched lum.-compat. ($f_{\rm dust}=0.5$)")
    ax.plot(ms, ub_all_10, "^:", color="#9467bd", lw=1.3, label=r"Matched all det. ($k=8, f_{\rm dust}=1.0$)")
    ax.plot(ms_hi, ub_14c_10, "s--", color="#1f77b4", label=r"Matched $M_{W2}\leq -18.2$ ($k=2, f_d=1.0$)")
    ax.plot(ms_hi, ub_14c_05, "s-", color="#2ca02c", label=r"Matched $M_{W2}\leq -18.2$ ($k=2, f_d=0.5$)")
    # Margutti+17 (4/41 early-typed Ib/c keeping transitional events): 95% 1-sided CP UCL and raw rate
    m17 = bud["massive_shell_upper_bounds"]["Margutti17_radio_41_Ibc"]
    m17_ucl = m17["ub95_cp_one_sided"] * 100.0
    m17_rate = m17["raw_rate"] * 100.0
    ax.axhline(m17_ucl, color="#333333", ls="-.", lw=1.5, label=f"Margutti+17 4/41 radio 95% UCL ({m17_ucl + 1e-9:.1f}%)")
    ax.axhline(m17_rate, color="#888888", ls=":", lw=1.3, label=f"Margutti+17 4/41 radio rate ({m17_rate:.1f}%)")
    ax.set_xscale("log")
    ax.set_xticks(ms)
    ax.set_xticklabels([f"{m:g}" for m in ms])
    ax.set_xlabel(r"Shell Mass Threshold $M_{\mathrm{CSM}}$ ($M_\odot$)")
    ax.set_ylabel("95% Upper Limit / Rate (%)")
    ax.set_title("(c) Selection-Matched Massive-Shell Bounds")
    ax.set_ylim(0, 114)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.legend(loc="upper right", fontsize=6.3, labelspacing=0.35, framealpha=0.92)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    p1 = os.path.join(FIG_DIR, "fig1_shock_inference_and_bounds.png")
    plt.savefig(p1, dpi=180)
    plt.close(fig)

    # =========================================================================
    # Figure 2: H-Layer vs He-Layer Envelope Removal Timing & Metallicity Budget
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))

    # Panel A: POSYDON channels vs Z (Souropanis+25 Tables 1-2)
    ax = axes[0]
    pos = pd.DataFrame(bud["envelope_mass_budgets"]["Souropanis25_POSYDON_channels_vs_Z"]).sort_values("Z_Zsun")
    z_idx = np.arange(len(pos))
    ax.bar(z_idx, pos["Binary_stable_RLOF_pct"], label="Binary Stable RLOF", color="#1f77b4")
    ax.bar(z_idx, pos["Binary_CE_pct"], bottom=pos["Binary_stable_RLOF_pct"], label="Binary CE", color="#ff7f0e")
    b2 = pos["Binary_stable_RLOF_pct"] + pos["Binary_CE_pct"]
    ax.bar(z_idx, pos["Single_wind_pct"], bottom=b2, label="Single-Star Wind", color="#d62728")
    b3 = b2 + pos["Single_wind_pct"]
    ax.bar(z_idx, pos["Merger_pct"], bottom=b3, label="Merger", color="#9467bd")
    ax.set_xticks(z_idx)
    ax.set_xticklabels([f"{z:g}" for z in pos["Z_Zsun"]])
    ax.set_xlabel(r"Metallicity $Z / Z_\odot$")
    ax.set_ylabel("SESN Population Channel Fraction (%)")
    ax.set_title("(a) Stripping Channels vs. Metallicity")
    ax.set_ylim(0, 108)
    ax.legend(loc="lower right", fontsize=7.8, framealpha=0.9)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Ercolino+25 (44 MESA tracks) late He-layer removal vs P_i and M1_i
    ax = axes[1]
    e_df = pd.read_csv(os.path.join(DATA_DIR, "ercolino25_casebc44.csv"))
    e_df["M_He_layer"] = e_df["M1_Hedep"] - e_df["M_CO_final"]
    e_df["f_He_BC_pct"] = 100.0 * e_df["dM1_CaseBC"] / e_df["M_He_layer"]
    e_df["f_He_wind_pct"] = 100.0 * np.maximum((e_df["M1_Hedep"] - e_df["M1_final"]) - e_df["dM1_CaseBC"], 0.0) / e_df["M_He_layer"]
    cmap = plt.cm.viridis(np.linspace(0.05, 0.92, e_df["M1_i"].nunique()))
    for col, (m1, grp) in zip(cmap, e_df.groupby("M1_i")):
        g = grp.sort_values("P_i_d")
        ax.plot(g["P_i_d"], g["f_He_BC_pct"], "o-", color=col, ms=4, lw=1.4, label=f"{m1:.1f} $M_\\odot$")
    ax.axhspan(8.1, 11.0, color="#cccccc", alpha=0.5, label="He-star wind (8–11%)")
    ax.set_xscale("log")
    ax.set_xlabel(r"Initial Orbital Period $P_i$ (days)")
    ax.set_ylabel("Late Case BC He-Layer Removed (%)")
    ax.set_title(r"(b) Late Case BC He Stripping ($Z_\odot$)")
    ax.set_ylim(-2, 80)
    ax.legend(loc="upper right", fontsize=7.0, ncol=2, framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel C: Audited Interacting SESNe — H-layer vs He-layer late-shell fraction!
    ax = axes[2]
    aud = bud["envelope_mass_budgets"]["audited_interacting_sesne_budget"]
    names = [r["sn_name"] for r in aud] + [
        "Pop. Avg. H-env\n(M3 WinA–B, ≤5 M$_\\odot$)",
        "Pop. Avg. He-layer\n(M3 WinA–B, ≤1.25 M$_\\odot$)",
    ]
    # Exact analytic posterior-draw medians from summary_combined.json (no grid truncation):
    # H-env: WinA clipped at 2 Msun (lo) .. WinA clipped at 5 Msun (mid) .. WinB clipped at 5 Msun (hi)
    # He-layer: WinA truncated at 1.25 Msun (lo) .. WinA clipped at 1.25 Msun (mid) .. WinB clipped at 1.25 Msun (hi)
    comb_all = json.load(open(os.path.join(OUT_DIR, "summary_combined.json")))["population_late_mass_fraction"]
    pA = comb_all["winA_R1.7e17cm"]["posterior_draw_propagated_q16_50_84"]["by_cutoff"]
    pB = comb_all["winB_R4.3e17cm"]["posterior_draw_propagated_q16_50_84"]["by_cutoff"]
    h_lo = pA["cap_2Msun"]["clipped"]["pop_avg_H_env_pct_q16_50_84"][1]
    h_mid = pA["cap_5Msun"]["clipped"]["pop_avg_H_env_pct_q16_50_84"][1]
    h_hi = pB["cap_5Msun"]["clipped"]["pop_avg_H_env_pct_q16_50_84"][1]
    he_lo = pA["cap_1.25Msun"]["truncated"]["pop_avg_He_layer_pct_q16_50_84"][1]
    he_mid = pA["cap_1.25Msun"]["clipped"]["pop_avg_He_layer_pct_q16_50_84"][1]
    he_hi = pB["cap_1.25Msun"]["clipped"]["pop_avg_He_layer_pct_q16_50_84"][1]
    mids = [r["f_layer_removed_lo_mid_hi_pct"][1] for r in aud] + [h_mid, he_mid]
    los = [r["f_layer_removed_lo_mid_hi_pct"][0] for r in aud] + [h_lo, he_lo]
    his = [r["f_layer_removed_lo_mid_hi_pct"][2] for r in aud] + [h_hi, he_hi]
    cols = ["#1f77b4" if r["target_layer"] == "H-envelope" else "#d62728" for r in aud] + ["#1f77b4", "#d62728"]

    y_p = np.arange(len(names))
    for i in range(len(names)):
        ax.errorbar(mids[i], i, xerr=[[mids[i] - los[i]], [his[i] - mids[i]]], fmt="o", color=cols[i], capsize=3, lw=1.8, ms=6)
    ax.set_xscale("log")
    ax.set_xlim(0.03, 110)
    ax.axvline(10.0, color="#666666", ls="--", lw=0.9, alpha=0.7)
    ax.set_yticks(y_p)
    ax.set_yticklabels(names, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"Late Shell Fraction of Target Layer (%)")
    ax.set_title("(c) H-Layer (Blue) vs. He-Layer (Red)")
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    p2 = os.path.join(FIG_DIR, "fig2_h_vs_he_stripping_budget.png")
    plt.savefig(p2, dpi=180)
    plt.close(fig)

    # =========================================================================
    # Figure 3: Convergence, Sensitivity & Shell-Mass Cutoff Dependence
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    # Panel A: Numerical convergence (L1 -> L2 -> L3)
    ax = axes[0]
    conv = inf["convergence_table"]
    lvls = [c["level"] for c in conv]
    x = np.arange(len(lvls))
    ax.errorbar(x - 0.12, [c["f_CSM_med"] for c in conv], yerr=[[c["f_CSM_med"] - c["f_CSM_ci"][0] for c in conv], [c["f_CSM_ci"][1] - c["f_CSM_med"] for c in conv]], fmt="o-", color="#1f77b4", capsize=3, label=r"$f_{\rm CSM}$")
    ax.plot(x + 0.12, [c["f_dust_med"] for c in conv], "s-", color="#ff7f0e", label=r"$f_{\rm dust}$")
    ax.set_xticks(x)
    ax.set_xticklabels(["L1 Coarse\n(150 ODE, 25×19)", "L2 Baseline\n(300 ODE, 41×31)", "L3 Refined (+1)\n(600 ODE, 55×41)"], fontsize=8.0)
    ax.set_ylabel("Posterior Median (68% CI)")
    ax.set_ylim(0.0, 1.08)
    ax2 = ax.twinx()
    ax2.errorbar(x, [c["logFth_med"] for c in conv], yerr=[[c["logFth_med"] - c["logFth_ci"][0] for c in conv], [c["logFth_ci"][1] - c["logFth_med"] for c in conv]], fmt="^-", color="#2ca02c", capsize=3, label=r"$\log_{10} f_{\rm thick}$")
    ax2.set_ylabel(r"$\log_{10}(f_{\rm thick})$", color="#2ca02c")
    ax2.set_ylim(-1.95, 0.95)
    ax.set_title("(a) Multi-Grid & MCMC Convergence (+1 Step)")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper center", ncol=3, fontsize=7.6, framealpha=0.95)
    ax.grid(alpha=0.25)

    # Panel B: 15-variant astrophysical & numerical sensitivity of log10(f_thick)
    ax = axes[1]
    sens = inf["sensitivity_table"]
    label_map = {
        "baseline_winA_n10_s0_mW2_18.0": r"Baseline (WinA, $n=10, s=0, m_{W2}\leq 18.0$)",
        "windowB_tstart2000_R4.3e17cm": r"Window B ($t_{\rm start}\leq 2000$ d, $R\leq 4.3\times 10^{17}$ cm)",
        "mW2_lim_17.5_shallower": r"Shallower NEOWISE ($m_{W2}\leq 17.5$ AB)",
        "fixed_MW2_lim_-16.5_const": r"Constant abs. WISE limit ($M_{W2}\leq -16.5$)",
        "ejecta_n7_shallow": r"Shallow outer ejecta ($n=7$)",
        "ejecta_n12_steep": r"Steep outer ejecta ($n=12$)",
        "csm_s2_wind_profile": r"Wind-like CSM shell ($s=2$)",
        "eps_rad_0.05_low": r"Low UV rad. efficiency ($\epsilon_{\rm rad}=0.05$)",
        "eps_rad_0.30_high": r"High UV rad. efficiency ($\epsilon_{\rm rad}=0.30$)",
        "epsW2_low_0.10_vs_0.20": r"Lower mid-IR efficiency ($\epsilon_{W2}=0.10$)",
        "forward_shock_only_noRS": "Forward shock only (no reverse shock)",
        "host_EBV_0.15_mag": r"Higher host extinction ($E(B-V)=0.15$)",
        "log_uniform_R_onset_prior": r"Log-uniform onset radius ($R_{\rm in}$) prior",
        "M_ej_2.0_EK_0.8_compact_Ib": r"Compact Ib ejecta ($M_{\rm ej}=2.0, E_K=0.8$)",
        "logM_grid_ext_10Msun": r"Extended $\log M$ grid (to $10\,M_\odot$)",
    }
    yp = np.arange(len(sens))
    short_names = [label_map.get(s["variant"], s["variant"].replace("_", " ")) for s in sens]
    for i, s in enumerate(sens):
        lo, med, hi = s["log_fthick"]
        ax.errorbar(med, i, xerr=[[med - lo], [hi - med]], fmt="o", color="#1f77b4" if i > 0 else "#2ca02c", capsize=2.5, lw=1.5, ms=4.5)
    ax.axvline(-1.18, color="#d62728", ls="--", lw=1.1, label="F26 slab median (-1.18)")
    ax.axvline(0.0, color="#666666", ls=":", lw=1.1, label=r"$f_{\rm thick}=1$")
    ax.set_yticks(yp)
    ax.set_yticklabels(short_names, fontsize=6.7)
    ax.set_ylim(len(sens) + 1.55, -0.65)
    ax.set_xlabel(r"$\log_{10}(f_{\mathrm{thick}})$ (68% CI)")
    ax.set_title("(b) 15-Variant Sensitivity of Shell Thickness")
    ax.set_xlim(-1.90, 0.85)
    ax.legend(loc="lower right", fontsize=7.2, framealpha=0.95)
    ax.grid(axis="x", alpha=0.25)

    # Panel C: Shell-mass cutoff dependence of population-averaged H & He envelope fractions
    ax = axes[2]
    cut_keys = ["cap_1Msun", "cap_1.25Msun", "cap_2Msun", "cap_5Msun", "cap_9Msun", "cap_10Msun", "unclipped"]
    cut_labels = ["1", "1.25", "2", "5", "9", "10", r"$\infty$"]
    xc = np.arange(len(cut_keys))
    pA_cut = comb_all["winA_R1.7e17cm"]["posterior_draw_propagated_q16_50_84"]["by_cutoff"]
    pB_cut = comb_all["winB_R4.3e17cm"]["posterior_draw_propagated_q16_50_84"]["by_cutoff"]
    plugA = comb_all["winA_R1.7e17cm"]["median_plugin_by_cutoff"]

    hA_clip = [pA_cut[k]["clipped"]["pop_avg_H_env_pct_q16_50_84"][1] for k in cut_keys]
    hA_plug = [plugA[k]["clipped"]["pop_avg_H_env_pct"] for k in cut_keys]
    hB_clip = [pB_cut[k]["clipped"]["pop_avg_H_env_pct_q16_50_84"][1] for k in cut_keys]
    heA_clip = [pA_cut[k]["clipped"]["pop_avg_He_layer_pct_q16_50_84"][1] for k in cut_keys]
    heA_plug = [plugA[k]["clipped"]["pop_avg_He_layer_pct"] for k in cut_keys]
    heB_clip = [pB_cut[k]["clipped"]["pop_avg_He_layer_pct_q16_50_84"][1] for k in cut_keys]

    ax.plot(xc, hA_clip, "o-", color="#1f77b4", lw=1.8, label=r"H env (9 $M_\odot$, WinA draws)")
    ax.plot(xc, hA_plug, "o:", color="#1f77b4", lw=1.1, alpha=0.65, label=r"H env (WinA med. plug-in)")
    ax.plot(xc, hB_clip, "s--", color="#1f77b4", lw=1.5, alpha=0.8, label=r"H env (WinB draws)")
    ax.plot(xc, heA_clip, "o-", color="#d62728", lw=1.8, label=r"He layer (1.25 $M_\odot$, WinA draws)")
    ax.plot(xc, heA_plug, "o:", color="#d62728", lw=1.1, alpha=0.65, label=r"He layer (WinA med. plug-in)")
    ax.plot(xc, heB_clip, "s--", color="#d62728", lw=1.5, alpha=0.8, label=r"He layer (WinB draws)")
    ax.axvline(1, color="#d62728", ls=":", lw=1.0, alpha=0.55)
    ax.axvline(4, color="#1f77b4", ls=":", lw=1.0, alpha=0.55)
    ax.text(1.06, 0.42, "He ceiling\n(1.25 M$_\\odot$)", color="#d62728", fontsize=6.6, va="bottom")
    ax.text(4.06, 0.42, "H ceiling\n(9 M$_\\odot$)", color="#1f77b4", fontsize=6.6, va="bottom")
    ax.set_yscale("log")
    ax.set_xticks(xc)
    ax.set_xticklabels(cut_labels, fontsize=8.0)
    ax.set_xlabel(r"Upper Shell-Mass Cutoff $M_{\max}$ ($M_\odot$, clipped)")
    ax.set_ylabel("Pop.-Avg. Layer Fraction (%)")
    ax.set_ylim(0.35, 180)
    ax.set_title("(c) Envelope-Fraction Cutoff Sensitivity")
    ax.legend(loc="upper left", fontsize=6.4, framealpha=0.94)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    p3 = os.path.join(FIG_DIR, "fig3_convergence_and_sensitivity.png")
    plt.savefig(p3, dpi=180)
    plt.close(fig)
    print(f"Wrote figures: {p1}, {p2}, {p3}")


if __name__ == "__main__":
    make_all_figures()
