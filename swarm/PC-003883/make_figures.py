"""Generate publication-quality diagnostic figures for PC-003883 (revised)."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
TS_DIR = os.path.join(HERE, "data", "ts")
with open(os.path.join(HERE, "results_coupled.json")) as _f:
    COUPLED = json.load(_f)
with open(os.path.join(HERE, "results_millennial.json")) as _f:
    MILL = json.load(_f)

plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 10.5, "axes.labelsize": 9.8,
    "legend.fontsize": 8.2, "figure.dpi": 150, "savefig.bbox": "tight",
    "axes.grid": True, "grid.alpha": 0.25,
})


def load_ts(tag, var):
    with np.load(os.path.join(TS_DIR, f"{tag}__{var}.npz"), allow_pickle=True) as z:
        return {k: z[k] for k in z.files}


def fig1_coupled():
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.8), sharex=False)

    # Panel (a): CESM2 GrIS-only 1pctCO2to4x-withism minus 1pctCO2 (11-yr rolling mean)
    pwT = load_ts("CESM2_piControl_withism", "tas")["global_ann"].mean()
    pfT = load_ts("CESM2_piControl_fix", "tas")["global_ann"].mean()
    pwN = load_ts("CESM2_piControl_withism", "rtmt")["global_ann"].mean()
    pfN = load_ts("CESM2_piControl_fix", "rtmt")["global_ann"].mean()
    t_c = load_ts("CESM2_1pct_withism", "tas")["global_ann"][:150] - pwT
    t_f = load_ts("CESM2_1pct_fix", "tas")["global_ann"][:150] - pfT
    n_c = load_ts("CESM2_1pct_withism", "rtmt")["global_ann"][:150] - pwN
    n_f = load_ts("CESM2_1pct_fix", "rtmt")["global_ann"][:150] - pfN
    lam_f = COUPLED["pair_A_cesm2_1pct"]["lam_f"]
    dT = t_c - t_f
    dN_ice = (n_c - n_f) - lam_f * dT
    k = np.ones(11) / 11.0
    yr = np.arange(6, 146)
    ax = axes[0, 0]
    ax.plot(yr, np.convolve(dT, k, mode="valid"), color="#1f77b4", lw=1.8, label=r"$\Delta T$ (K)")
    ax.plot(yr, np.convolve(dN_ice, k, mode="valid"), color="#d62728", lw=1.8, label=r"$\Delta N_{\mathrm{ice}}$ ($\mathrm{W\,m^{-2}}$)")
    ax.axhline(0, color="k", lw=0.8, ls="--")
    sdT = COUPLED["picontrol_stats"]["CESM2_piControl_withism"]["tas"]["blocks"][0]["sd_ar1"] * np.sqrt(2)
    ax.fill_between(yr, -1.96 * sdT, 1.96 * sdT, color="#1f77b4", alpha=0.12, label=r"$\pm 1.96\sigma_{\mathrm{IV,10yr}}(\Delta T)$")
    ax.set_title("(a) CESM2 GrIS-only: 1pctCO2to4x-withism minus 1pctCO2")
    ax.set_ylabel(r"Anomaly (K or $\mathrm{W\,m^{-2}}$)")
    ax.set_xlabel("Simulation year")
    ax.set_ylim(-0.34, 0.25)
    ax.legend(loc="upper center", ncol=1, fontsize=7.8, framealpha=0.92)

    # Panel (b): CESM2 windowed dlambda_ice_rad with 95% AR(1) piControl CI + single-control check
    ax = axes[0, 1]
    ws_a = [r for r in COUPLED["pair_A_cesm2_1pct"]["windows"]
            if r["window"] in ("21-40", "41-60", "61-80", "81-100", "101-120", "121-140", "141-150")]
    mids_a = [0.5 * (int(r["window"].split("-")[0]) + int(r["window"].split("-")[1])) for r in ws_a]
    ax.errorbar(mids_a, [r["dlam_ice_rad"] for r in ws_a],
                yerr=[1.96 * r["sd_dlam_ice"] for r in ws_a],
                fmt="o-", color="#1f77b4", capsize=3, lw=1.6, label="CESM2 20/10-yr windows (own piC)")
    w51 = [r for r in COUPLED["pair_A_cesm2_1pct"]["windows"] if r["window"] == "51-150"][0]
    w51_s = [r for r in COUPLED["pair_A_sensitivity"]["single_pic_fix"]["windows"] if r["window"] == "51-150"][0]
    ax.axhspan(w51["ci95_dlam"][0], w51["ci95_dlam"][1], color="#1f77b4", alpha=0.12,
               label=fr"Yrs 51–150: {w51['dlam_ice_rad']:+.3f} [{w51['ci95_dlam'][0]:+.3f}, {w51['ci95_dlam'][1]:+.3f}]")
    ax.axhline(w51["dlam_ice_rad"], color="#1f77b4", lw=1.2, ls="-.")
    ax.axhline(w51_s["dlam_ice_rad"], color="#2ca02c", lw=1.2, ls=":",
               label=fr"Yrs 51–150 single-piC check: {w51_s['dlam_ice_rad']:+.3f}")
    ax.axhline(0, color="k", lw=0.8, ls="--")
    ax.set_ylabel(r"$\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ ($\mathrm{W\,m^{-2}\,K^{-1}}$)")
    ax.set_xlabel("Midpoint year")
    ax.set_ylim(-0.32, 0.20)
    ax.set_title(r"(b) CESM2 GrIS-only $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ (95% $\sigma_{\mathrm{IV}}$ CI)")
    ax.legend(loc="lower right", fontsize=7.6)

    # Panel (c): CESM2 latitude structure of coupled-minus-fixed warming (yrs 21-140)
    bands = ["90S-60S", "60S-30S", "30S-0", "0-30N", "30N-60N", "60N-90N"]
    xb = np.arange(len(bands))
    zb_a = COUPLED["pair_A_cesm2_1pct"]["zonal_bands_main"]
    ax = axes[1, 0]
    ax.bar(xb, [zb_a[b]["dT"] for b in bands], 0.55, color="#1f77b4", label="CESM2 GrIS-only (yrs 21–140)")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(xb)
    ax.set_xticklabels(bands, rotation=20)
    ax.set_ylabel(r"Zonal-band $\Delta T$ (K)")
    ax.set_title("(c) CESM2 latitude structure of coupled-minus-fixed warming")
    ax.legend(loc="lower left")

    # Panel (d): UKESM1-ice-LL vs HadGEM3-GC31-LL confounding audit (EXCLUDED from land-ice claim)
    ax = axes[1, 1]
    ua = COUPLED["ukesm_hadgem_confounding_audit"]
    zd_u = ua["control_zonal_diff_ukesm_minus_hadgem"]
    zd_h = ua["hadgem3_hist_1970_79_minus_piC_zonal"]
    w = 0.20
    ax.bar(xb - 1.5 * w, [zd_u[b]["local_dSW"] for b in bands], w, color="#d62728", label="UKESM1-ice piC − HadGEM3 piC (SW)")
    if zd_h is not None:
        ax.bar(xb - 0.5 * w, [zd_h[b]["local_dSW"] for b in bands], w, color="#ff9896", hatch="//", edgecolor="#8c1515",
               label="HadGEM3 hist 1970s − piC (SW)")
    ax.bar(xb + 0.5 * w, [zd_u[b]["local_dLW"] for b in bands], w, color="#1f77b4", label="UKESM1-ice piC − HadGEM3 piC (LW)")
    if zd_h is not None:
        ax.bar(xb + 1.5 * w, [zd_h[b]["local_dLW"] for b in bands], w, color="#aec7e8", hatch="//", edgecolor="#104e8b",
               label="HadGEM3 hist 1970s − piC (LW)")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(xb)
    ax.set_xticklabels(bands, rotation=20)
    ax.set_ylabel(r"Local downward TOA flux diff ($\mathrm{W\,m^{-2}}$)")
    ax.set_ylim(-6.0, 4.6)
    ax.set_title("(d) UKESM1-ice vs HadGEM3 audit (excluded: 1970 vs 1850 forcing)")
    r_own = [r for r in ua["own_picontrols_ref"]["windows"] if r["window"] == "51-130"][0]["dlam_ice_rad"]
    r_su = [r for r in ua["both_to_ukesm_pic_ref"]["windows"] if r["window"] == "51-130"][0]["dlam_ice_rad"]
    r_sh = [r for r in ua["both_to_hadgem_pic_ref"]["windows"] if r["window"] == "51-130"][0]["dlam_ice_rad"]
    ax.text(0.02, 0.05,
            f"Global piC diff: SW {zd_u['GLOBAL']['local_dSW']:+.2f}, LW {zd_u['GLOBAL']['local_dLW']:+.2f} W/m²\n"
            f"Yrs 51–130 flip: {r_own:+.3f} (own) → {r_su:+.3f} / {r_sh:+.3f} (single piC)",
            transform=ax.transAxes, fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.3", fc="#fff8dc", ec="#b8860b", alpha=0.92))
    ax.legend(loc="upper left", fontsize=7.0, ncol=1)

    fig.suptitle("Part I: Clean CESM2-CISM2 Centennial Diagnostics & UKESM1-ice-LL Confounding Audit", fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_coupled_timeseries.png"))
    plt.close(fig)


def fig2_cesm2_ssp585():
    g = COUPLED["cesm2_ssp585_gris_2015_2299"]
    eps = g["epochs"]
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.1))

    ts_s = load_ts("CESM2_ssp585_withism", "sftgif")
    ts_t = load_ts("CESM2_ssp585_withism", "tas")
    pwT = COUPLED["picontrol_stats"]["CESM2_piControl_withism"]["tas"]["mean"]
    ax = axes[0]
    yrs = ts_s["years"]
    dA = (ts_s["gris_area_km2"] - ts_s["gris_area_km2"][:20].mean()) / 1e6
    l1 = ax.plot(yrs, dA, color="#1f77b4", lw=2.0, label="GrIS area change")
    ax.set_xlabel("Year")
    ax.set_ylabel(r"$\Delta A_{\mathrm{GrIS}}$ ($10^6\,\mathrm{km^2}$)", color="#1f77b4")
    ax.set_title("(a) CESM2 SSP5-8.5-withism GrIS retreat")
    ax2 = ax.twinx()
    l2 = ax2.plot(yrs, ts_t["global_ann"] - pwT, color="#d62728", lw=1.4, alpha=0.85, label=r"$\Delta T$ vs piControl")
    ax2.set_ylabel(r"Global $\Delta T$ vs piControl (K)", color="#d62728")
    ax2.grid(False)
    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], loc="lower center", fontsize=7.6, framealpha=0.92)

    ax = axes[1]
    dTs = [e["dT_vs_piC"] for e in eps]
    ax.plot(dTs, [e["deglac_cells_raw_per_Mkm2"] for e in eps], "o-", color="#2ca02c", lw=1.8, label="Deglaciated raw (vs 2015–34)")
    ax.plot(dTs, [e["deglac_cells_excess_per_Mkm2"] for e in eps], "s-", color="#ff7f0e", lw=1.8, label="Excess over persistent ice")
    ax.errorbar(dTs, [e["reg2_Wm2_per_Mkm2"] for e in eps],
                yerr=[1.96 * e["reg2_se_clustered"] for e in eps],
                fmt="^-", color="#d62728", capsize=3, lw=1.8, label="2-pred. WLS (±95% clust. CI)")
    ax.errorbar(dTs, [e["reg5_centered_Wm2_per_Mkm2"] for e in eps],
                yerr=[1.96 * e["reg5_se_clustered"] for e in eps],
                fmt="v--", color="#9467bd", capsize=3, lw=1.3, alpha=0.85, label="5-pred. WLS at deglac. rsdt")
    ax.set_xlabel(r"Global $\Delta T$ vs piControl (K)")
    ax.set_ylabel(r"Global TOA $\Delta\mathrm{SW}_{\mathrm{alb}}$ per $\mathrm{Mkm^2}$ ($\mathrm{W\,m^{-2}\,Mkm^{-2}}$)")
    ax.set_ylim(0.0, 0.175)
    ax.set_title("(b) Fast snow darkening erodes incremental signal")
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.92)

    ax = axes[2]
    cm = COUPLED["aprp_convergence_and_masking"]
    labels = ["CESM2\n1pct w/ISM", "CESM2\n1pct fixed", "CESM2\nSSP5-8.5 2290", "UKESM1-ice\n1pct (self)"]
    keys = [
        "CESM2_1pct_withism__y0121_0140_minus_y0001_0020",
        "CESM2_1pct_fix__y0121_0140_minus_y0001_0020",
        "CESM2_ssp585_withism__y2280_2299_minus_y2015_2034",
        "UKESM1ice_1pct_withism__y2080_2099_minus_y1970_1989",
    ]
    x = np.arange(len(labels))
    w = 0.26
    ax.bar(x - w, [cm[k]["regional_masking"]["GrIS_box"]["r_mask"] for k in keys], w, color="#1f77b4", label="GrIS box")
    ax.bar(x, [cm[k]["regional_masking"]["AIS_le63S"]["r_mask"] for k in keys], w, color="#ff7f0e", label=r"AIS ($\leq 63^\circ$S)")
    ax.bar(x + w, [cm[k]["regional_masking"]["Global"]["r_mask"] for k in keys], w, color="#7f7f7f", label="Global")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylim(0, 0.75)
    ax.set_ylabel(r"$r_{\mathrm{mask}} = \Delta\mathrm{SW}_{\mathrm{alb,all}} / \Delta\mathrm{SW}_{\mathrm{alb,clr}}$")
    ax.set_title("(c) Within-model APRP cloud masking (2 ESMs)")
    ax.legend(loc="upper left")

    fig.suptitle("CESM2-CISM2 Extended Greenland Retreat (2015–2299) & Within-Model APRP Cloud Masking", fontweight="bold", y=1.03)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_cesm2_ssp585_gris_aprp.png"))
    plt.close(fig)


def fig3_validation_eq():
    v = MILL["radiative_validation"]
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.5))

    ax = axes[0]
    cats = ["LGM NH ice\n(24–28 Mkm²)", "Full AIS\n(13.8 Mkm²)", "Full GrIS\n(1.71 Mkm²)"]
    x = np.arange(len(cats))
    f_lo = [v["lgm_check"]["formula_range_Wm2"][0], v["ais_full_check"]["direct_formula_range_Wm2"][0], v["gris_check"]["full_gris_1p71Mkm2_direct_Wm2"][0]]
    f_hi = [v["lgm_check"]["formula_range_Wm2"][1], v["ais_full_check"]["direct_formula_range_Wm2"][1], v["gris_check"]["full_gris_1p71Mkm2_direct_Wm2"][1]]
    f_mid = [v["lgm_check"]["formula_mid_Wm2"], v["ais_full_check"]["direct_formula_mid_Wm2"], v["gris_check"]["formula_per_Mkm2_mid_Wm2"] * 1.71]
    ax.errorbar(x - 0.16, f_mid, yerr=[[m - l for m, l in zip(f_mid, f_lo)], [h - m for m, h in zip(f_mid, f_hi)]],
                fmt="o", color="#1f77b4", capsize=5, ms=7, lw=2, label="1st-principles formula (Part I $r_{\\mathrm{mask}}, S$)")
    ax.errorbar(0 + 0.16, 3.7, yerr=0.4, fmt="s", color="#d62728", capsize=5, ms=7, lw=2, label="Booth 2024 / Goldner 2013 (α)")
    ax.plot(0 + 0.16, 3.2, "^", color="#9467bd", ms=8, label="Zhu & Poulsen 2021 ERF")
    ax.errorbar(1 + 0.16, 1.77, yerr=0.07, fmt="s", color="#d62728", capsize=5, ms=7, lw=2)
    ax.errorbar(1 + 0.28, 1.285, yerr=0.405, fmt="D", color="#2ca02c", capsize=5, ms=6, lw=1.8, label="Goldner 2013 (α + oro)")
    ax.plot(2 + 0.16, v["gris_check"]["booth_scaling_0p0308x7p4_Wm2"], "s", color="#ff7f0e", ms=7, label=r"$0.0308\times\Delta\mathrm{SL}$ (Booth scaling)")
    ax.plot(2 + 0.28, v["gris_check"]["cesm2_ssp585_excess_2280_99_Wm2_per_Mkm2"] * 1.71, "v", color="#8c564b", ms=7, label="CESM2 SSP5-8.5 incr. (×1.71)")
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylabel(r"Global TOA forcing $\Delta F_{\mathrm{ice}}$ ($\mathrm{W\,m^{-2}}$)")
    ax.set_title("(a) First-principles radiative formula vs GCM/proxy")
    ax.legend(loc="upper right", fontsize=7.3)

    ax = axes[1]
    sc_names = ["SSP245_2p5K", "SSP585_6K", "Extreme_11K_noEAIS", "Extreme_11K_EAIS"]
    sc_lbls = ["2.5 K\nGrIS+WAIS", "6 K\nGrIS+WAIS", "11 K\nEAIS stable", "11 K\nEAIS retreats"]
    x2 = np.arange(len(sc_names))
    for off, key, col, lbl in [(-0.20, "part1_anchored_eff", "#1f77b4", "Part I-anchored + oro/eff"),
                               (0.0, "lit_amplified_eff", "#9467bd", "Lit-amplified sensitivity + oro/eff"),
                               (0.20, "part1_anchored_direct", "#2ca02c", "Part I direct albedo only")]:
        meds = [MILL["scenarios"][s][key]["lam_inf"]["med"] for s in sc_names]
        p17 = [MILL["scenarios"][s][key]["lam_inf"]["p17"] for s in sc_names]
        p83 = [MILL["scenarios"][s][key]["lam_inf"]["p83"] for s in sc_names]
        p025 = [MILL["scenarios"][s][key]["lam_inf"]["p025"] for s in sc_names]
        p975 = [MILL["scenarios"][s][key]["lam_inf"]["p975"] for s in sc_names]
        ax.errorbar(x2 + off, meds, yerr=[[m - l for m, l in zip(meds, p025)], [h - m for m, h in zip(meds, p975)]],
                    fmt="none", ecolor=col, alpha=0.40, capsize=2, lw=1.1)
        ax.errorbar(x2 + off, meds, yerr=[[m - l for m, l in zip(meds, p17)], [h - m for m, h in zip(meds, p83)]],
                    fmt="o", color=col, capsize=3.5, ms=5.5, lw=2.0, label=lbl + " (66%/95%)")
    ax.axhspan(0.45, 0.63, color="#d62728", alpha=0.14, label="Booth 2024 LGM 66% CI (0.45–0.63)")
    ax.axhline(0.55, color="#d62728", ls="--", lw=1.4)
    ax.set_xticks(x2)
    ax.set_xticklabels(sc_lbls, fontsize=8.5)
    ax.set_ylabel(r"Equilibrium $\Delta\lambda_{\mathrm{ice}}^\infty$ ($\mathrm{W\,m^{-2}\,K^{-1}}$)")
    ax.set_title("(b) Conditional future GrIS+AIS vs LGM estimate")
    ax.set_ylim(-0.02, 0.72)
    ax.legend(loc="upper left", fontsize=7.2)

    fig.suptitle("Part II: Radiative Validation & Conditional Equilibrium Feedback Estimates", fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_radiative_validation_millennial.png"))
    plt.close(fig)


def fig4_crossover():
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))

    # Panel (a): Illustrative effective-cooling trajectories vs pure-albedo limit & CESM2 direct TOA point
    ax = axes[0]
    t_ev = np.array(MILL["scenarios"]["SSP585_6K"]["part1_anchored_eff"]["t_eval"])

    # Pure albedo (gamma_fw = 0: passive OHU excluded from TOA feedback)
    p6_alb = MILL["scenarios"]["SSP585_6K"]["part1_anchored_eff"]["lam_alb_t"]
    ax.plot(t_ev, [p6_alb[str(int(tv))]["med"] for tv in t_ev], "o--", color="#2ca02c", lw=1.7, ms=4,
            label=r"6 K albedo-only ($\gamma_{\mathrm{fw}}=0$: passive OHU excluded)")

    # Illustrative nominal 1x gamma_fw effective-cooling curves
    for sn, col, lbl in [("SSP585_6K", "#1f77b4", "6 K illustrative (1× assumed $\\gamma_{\\mathrm{fw}}$)"),
                         ("Extreme_11K_EAIS", "#d62728", "11 K + EAIS illustrative (1× assumed $\\gamma_{\\mathrm{fw}}$)")]:
        p = MILL["scenarios"][sn]["part1_anchored_eff"]["lam_net_t"]
        med = np.array([p[str(int(tv))]["med"] for tv in t_ev])
        lo66 = np.array([p[str(int(tv))]["p17"] for tv in t_ev])
        hi66 = np.array([p[str(int(tv))]["p83"] for tv in t_ev])
        ax.plot(t_ev, med, "o-", color=col, lw=2.0, ms=4, label=lbl)
        ax.fill_between(t_ev, lo66, hi66, color=col, alpha=0.15)

    # Booth 2024 LGM reference
    tt = np.geomspace(100, 10000, 200)
    ax.plot(tt, 0.55 * (1.0 - np.exp(-tt / 3600.0)), ":", color="#7f7f7f", lw=1.6,
            label=r"Booth 2024 LGM ($0.55(1-e^{-t/3.6\,\mathrm{ka}})$)")

    # ONLY the clean CESM2-CISM2 direct TOA radiative diagnostic (UKESM1-ice excluded!)
    ra = [r for r in COUPLED["pair_A_cesm2_1pct"]["windows"] if r["window"] == "51-150"][0]
    ax.errorbar(100, ra["dlam_ice_rad"], yerr=1.96 * ra["sd_dlam_ice"], fmt="s", color="#17becf",
                capsize=4, ms=7, lw=2, zorder=5, label=r"Direct CESM2 TOA $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ (yr 51–150)")
    ax.axhline(0, color="k", lw=0.9, ls=":")
    ax.set_xscale("log")
    ax.set_xlim(70, 11000)
    ax.set_ylim(-0.18, 0.56)
    ax.set_xlabel("Time since forcing onset (yr)")
    ax.set_ylabel(r"Effective / TOA feedback ($\mathrm{W\,m^{-2}\,K^{-1}}$)")
    ax.set_title("(a) Illustrative trajectories vs CESM2 TOA & Booth LGM")
    ax.legend(loc="upper left", fontsize=7.0)

    # Panel (b): Direct sensitivity of illustrative crossover time t_* to assumed gamma_fw & onset shape
    ax = axes[1]
    sc_names = ["SSP245_2p5K", "SSP585_6K", "Extreme_11K_noEAIS", "Extreme_11K_EAIS"]
    lbls = ["2.5 K\nGrIS+WAIS", "6 K\nGrIS+WAIS", "11 K\nEAIS stable", "11 K\nEAIS retreats"]
    x = np.arange(len(sc_names))
    specs = [
        (-0.30, "x0.25", "#2ca02c", "o", r"$0.25\times\,\gamma_{\mathrm{fw}}$ ($k=1$)"),
        (-0.15, "x0.5",  "#ff7f0e", "o", r"$0.5\times\,\gamma_{\mathrm{fw}}$ ($k=1$)"),
        ( 0.00, "x1",    "#1f77b4", "o", r"$1\times\,\gamma_{\mathrm{fw}}$ ($k=1$)"),
        ( 0.15, "e2",    "#9467bd", "D", r"$1\times\,\gamma_{\mathrm{fw}}$ ($k=2$ delayed)"),
        ( 0.30, "x2",    "#d62728", "o", r"$2\times\,\gamma_{\mathrm{fw}}$ ($k=1$)"),
    ]
    for off, skey, col, fmt, lbl in specs:
        if skey == "e2":
            rows = [MILL["scenarios"][s]["illustrative_erlang2_eff"]["t_star"] for s in sc_names]
        else:
            rows = [MILL["scenarios"][s]["illustrative_gamma_fw_sweep_part1"][skey]["t_star"] for s in sc_names]
        meds = [r["med"] for r in rows]
        p17 = [r["p17"] for r in rows]
        p83 = [r["p83"] for r in rows]
        p025 = [r["p025"] for r in rows]
        p975 = [r["p975"] for r in rows]
        ax.errorbar(x + off, meds, yerr=[[max(m - l, 0) for m, l in zip(meds, p025)], [max(h - m, 0) for m, h in zip(meds, p975)]],
                    fmt="none", ecolor=col, alpha=0.35, capsize=2, lw=1.0)
        ax.errorbar(x + off, meds, yerr=[[max(m - l, 0) for m, l in zip(meds, p17)], [max(h - m, 0) for m, h in zip(meds, p83)]],
                    fmt=fmt, color=col, capsize=3, ms=5.0, lw=1.9, label=lbl)
    ax.set_xticks(x)
    ax.set_xticklabels(lbls, fontsize=8.5)
    ax.set_yscale("log")
    ax.set_ylim(100, 15000)
    ax.set_ylabel(r"Illustrative crossover time $t_*$ (yr)")
    ax.set_title(r"(b) Illustrative $t_*$ depends on $\gamma_{\mathrm{fw}}$ & onset shape ($\gamma_{\mathrm{fw}}=0 \Rightarrow 0$)")
    ax.legend(loc="upper left", fontsize=7.0, ncol=2)

    fig.suptitle("Illustrative Freshwater-to-Albedo Sensitivity to Assumed Inputs (Not an Empirical Constraint)", fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig4_crossover_timescales.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_coupled()
    fig2_cesm2_ssp585()
    fig3_validation_eq()
    fig4_crossover()
    print("Generated fig1-fig4 PNGs in", HERE)
