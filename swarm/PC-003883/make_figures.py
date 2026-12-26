"""Generate publication-quality diagnostic figures for PC-003883."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
TS_DIR = os.path.join(HERE, "data", "ts")
COUPLED = json.load(open(os.path.join(HERE, "results_coupled.json")))
MILL = json.load(open(os.path.join(HERE, "results_millennial.json")))

plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "legend.fontsize": 8.5, "figure.dpi": 150, "savefig.bbox": "tight",
    "axes.grid": True, "grid.alpha": 0.25,
})


def load_ts(tag, var):
    return np.load(os.path.join(TS_DIR, f"{tag}__{var}.npz"), allow_pickle=True)


def fig1_coupled():
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.6), sharex=False)

    # Panel A: CESM2 1pctCO2 dT(w-f) and dN_ice(w-f) (piC-referenced, 10-yr rolling)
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
    ax.fill_between(yr, -1.96 * sdT, 1.96 * sdT, color="#1f77b4", alpha=0.12, label=r"$\pm 1.96\sigma_{\mathrm{IV},10\mathrm{yr}}(\Delta T)$")
    ax.set_title("(a) CESM2 GrIS-only: 1pctCO2to4x-withism minus 1pctCO2")
    ax.set_ylabel(r"Anomaly (K or $\mathrm{W\,m^{-2}}$)")
    ax.set_xlabel("Simulation year")
    ax.legend(loc="lower left")

    # Panel B: UKESM1-ice-LL vs HadGEM3-GC31-LL 1pctCO2
    piT = load_ts("UKESM1ice_piC_withism", "tas")["global_ann"].mean()
    phT = load_ts("HadGEM3_piC", "tas")["global_ann"].mean()
    piN = load_ts("UKESM1ice_piC_withism", "rtmt")["global_ann"].mean()
    phN = load_ts("HadGEM3_piC", "rtmt")["global_ann"].mean()
    ti = load_ts("UKESM1ice_1pct_withism", "tas")["global_ann"][:130] - piT
    th = load_ts("HadGEM3_1pct_r1", "tas")["global_ann"][:130] - phT
    ni = load_ts("UKESM1ice_1pct_withism", "rtmt")["global_ann"][:130] - piN
    nh = load_ts("HadGEM3_1pct_r1", "rtmt")["global_ann"][:130] - phN
    lam_h = COUPLED["pair_C_ukesm_hadgem_1pct"]["lam_f"]
    dTu = ti - th
    dNu_ice = (ni - nh) - lam_h * dTu
    yru = np.arange(6, 126)
    ax = axes[0, 1]
    ax.plot(yru, np.convolve(dTu, k, mode="valid"), color="#1f77b4", lw=1.8, label=r"$\Delta T$ (K)")
    ax.plot(yru, np.convolve(dNu_ice, k, mode="valid"), color="#d62728", lw=1.8, label=r"$\Delta N_{\mathrm{ice}}$ ($\mathrm{W\,m^{-2}}$)")
    ax.axhline(0, color="k", lw=0.8, ls="--")
    sdTu = np.sqrt(COUPLED["picontrol_stats"]["UKESM1ice_piC_withism"]["tas"]["blocks"][0]["sd_ar1"]**2 +
                   COUPLED["picontrol_stats"]["HadGEM3_piC"]["tas"]["blocks"][0]["sd_ar1"]**2)
    ax.fill_between(yru, -1.96 * sdTu, 1.96 * sdTu, color="#1f77b4", alpha=0.12, label=r"$\pm 1.96\sigma_{\mathrm{IV},10\mathrm{yr}}(\Delta T)$")
    ax.set_title("(b) UKESM1-ice-LL (GrIS+AIS) minus HadGEM3-GC31-LL")
    ax.set_xlabel("Simulation year")
    ax.legend(loc="upper left")

    # Panel C: Zonal-band contribution to dT, dSW, dLW
    bands = ["90S-60S", "60S-30S", "30S-0", "0-30N", "30N-60N", "60N-90N"]
    xb = np.arange(len(bands))
    zb_a = COUPLED["pair_A_cesm2_1pct"]["zonal_bands_main"]
    zb_c = COUPLED["pair_C_ukesm_hadgem_1pct"]["zonal_bands_main"]
    ax = axes[1, 0]
    w = 0.36
    ax.bar(xb - w/2, [zb_a[b]["dT"] for b in bands], w, color="#1f77b4", label="CESM2 GrIS (yr 21-140)")
    ax.bar(xb + w/2, [zb_c[b]["dT"] for b in bands], w, color="#ff7f0e", label="UKESM1-ice (yr 21-130)")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(xb)
    ax.set_xticklabels(bands, rotation=20)
    ax.set_ylabel(r"Zonal-band $\Delta T$ (K)")
    ax.set_title("(c) Latitude structure of coupled-minus-fixed warming")
    ax.legend()

    # Panel D: Windowed dlambda_ice_rad with 95% piControl CI
    ax = axes[1, 1]
    ws_a = [r for r in COUPLED["pair_A_cesm2_1pct"]["windows"] if r["window"] in ("21-40", "41-60", "61-80", "81-100", "101-120", "121-140", "141-150", "21-140", "51-150")]
    mids_a = [0.5 * (int(r["window"].split("-")[0]) + int(r["window"].split("-")[1])) for r in ws_a[:-2]]
    ax.errorbar(mids_a, [r["dlam_ice_rad"] for r in ws_a[:-2]],
                yerr=[1.96 * r["sd_dlam_ice"] for r in ws_a[:-2]],
                fmt="o-", color="#1f77b4", capsize=3, lw=1.4, label="CESM2 GrIS-only (20/10-yr)")
    ws_c = [r for r in COUPLED["pair_C_ukesm_hadgem_1pct"]["windows"] if r["window"] in ("21-40", "41-60", "61-80", "81-100", "101-120", "121-130")]
    mids_c = [0.5 * (int(r["window"].split("-")[0]) + int(r["window"].split("-")[1])) for r in ws_c]
    ax.errorbar(mids_c, [r["dlam_ice_rad"] for r in ws_c],
                yerr=[1.96 * r["sd_dlam_ice"] for r in ws_c],
                fmt="s-", color="#ff7f0e", capsize=3, lw=1.4, label="UKESM1-ice GrIS+AIS (20/10-yr)")
    ax.axhline(0, color="k", lw=0.8, ls="--")
    ax.set_ylabel(r"$\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ ($\mathrm{W\,m^{-2}\,K^{-1}}$)")
    ax.set_xlabel("Midpoint year")
    ax.set_ylim(-0.35, 0.25)
    ax.set_title(r"(d) Centennial $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ with 95% $\sigma_{\mathrm{IV}}$ CI")
    ax.legend(loc="lower right")

    fig.suptitle("Two-Way Coupled CMIP6/ISMIP6 vs Fixed-Ice TOA Radiative Diagnostics", fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_coupled_timeseries.png"))
    plt.close(fig)


def fig2_cesm2_ssp585():
    g = COUPLED["cesm2_ssp585_gris_2015_2299"]
    eps = g["epochs"]
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.1))

    # Panel A: GrIS area loss 2015-2299
    ts_s = load_ts("CESM2_ssp585_withism", "sftgif")
    ts_t = load_ts("CESM2_ssp585_withism", "tas")
    pwT = COUPLED["picontrol_stats"]["CESM2_piControl_withism"]["tas"]["mean"]
    ax = axes[0]
    yrs = ts_s["years"]
    dA = (ts_s["gris_area_km2"] - ts_s["gris_area_km2"][:20].mean()) / 1e6
    ax.plot(yrs, dA, color="#1f77b4", lw=2.0, label="GrIS area change")
    ax.set_xlabel("Year")
    ax.set_ylabel(r"$\Delta A_{\mathrm{GrIS}}$ ($10^6\,\mathrm{km^2}$)", color="#1f77b4")
    ax.set_title("(a) CESM2 SSP5-8.5-withism GrIS retreat")
    ax2 = ax.twinx()
    ax2.plot(yrs, ts_t["global_ann"] - pwT, color="#d62728", lw=1.4, alpha=0.85, label=r"$\Delta T$ vs piControl")
    ax2.set_ylabel(r"Global $\Delta T$ vs piControl (K)", color="#d62728")
    ax2.grid(False)

    # Panel B: Per-Mkm^2 global TOA SW albedo sensitivity (raw vs excess vs 2-pred & centered 5-pred WLS with clustered SE)
    ax = axes[1]
    dTs = [e["dT_vs_piC"] for e in eps]
    ax.plot(dTs, [e["deglac_cells_raw_per_Mkm2"] for e in eps], "o-", color="#2ca02c", lw=1.8, label="Deglaciated raw (vs 2015-34)")
    ax.plot(dTs, [e["deglac_cells_excess_per_Mkm2"] for e in eps], "s-", color="#ff7f0e", lw=1.8, label="Excess over persistent ice")
    ax.errorbar(dTs, [e["reg2_Wm2_per_Mkm2"] for e in eps],
                yerr=[1.96 * e["reg2_se_clustered"] for e in eps],
                fmt="^-", color="#d62728", capsize=3, lw=1.8, label="2-pred. WLS (±95% clust. CI)")
    ax.errorbar(dTs, [e["reg5_centered_Wm2_per_Mkm2"] for e in eps],
                yerr=[1.96 * e["reg5_se_clustered"] for e in eps],
                fmt="v--", color="#9467bd", capsize=3, lw=1.3, alpha=0.85, label="5-pred. WLS at deglac. rsdt")
    ax.set_xlabel(r"Global $\Delta T$ vs piControl (K)")
    ax.set_ylabel(r"Global TOA $\Delta\mathrm{SW}_{\mathrm{alb}}$ per $\mathrm{Mkm^2}$ ($\mathrm{W\,m^{-2}\,Mkm^{-2}}$)")
    ax.set_title("(b) Fast snow darkening erodes incremental signal")
    ax.legend(loc="upper right", fontsize=7.5)

    # Panel C: Cross-ESM cloud masking ratio r_mask
    ax = axes[2]
    cm = COUPLED["aprp_convergence_and_masking"]
    labels = ["CESM2\n1pct w/ISM", "CESM2\n1pct fixed", "CESM2\nSSP5-8.5 2290", "UKESM1-ice\n1pct w/ISM"]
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
    ax.set_title("(c) APRP cloud-masking ratio (2 ESMs)")
    ax.legend(loc="upper left")

    fig.suptitle("CESM2-CISM2 Extended Greenland Retreat (2015-2299) & Cross-ESM Cloud Masking", fontweight="bold", y=1.03)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_cesm2_ssp585_gris_aprp.png"))
    plt.close(fig)


def fig3_validation_eq():
    v = MILL["radiative_validation"]
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Panel A: First-principles radiative forcing validation
    ax = axes[0]
    cats = ["LGM NH ice\n(24-28 Mkm²)", "Full AIS\n(13.8 Mkm²)", "Full GrIS\n(1.71 Mkm²)"]
    x = np.arange(len(cats))
    f_lo = [v["lgm_check"]["formula_range_Wm2"][0], v["ais_full_check"]["direct_formula_range_Wm2"][0], v["gris_check"]["full_gris_1p71Mkm2_direct_Wm2"][0]]
    f_hi = [v["lgm_check"]["formula_range_Wm2"][1], v["ais_full_check"]["direct_formula_range_Wm2"][1], v["gris_check"]["full_gris_1p71Mkm2_direct_Wm2"][1]]
    f_mid = [0.5 * (a + b) for a, b in zip(f_lo, f_hi)]
    ax.errorbar(x - 0.16, f_mid, yerr=[[m - l for m, l in zip(f_mid, f_lo)], [h - m for m, h in zip(f_mid, f_hi)]],
                fmt="o", color="#1f77b4", capsize=5, ms=7, lw=2, label="1st-principles direct formula")
    # Benchmarks
    b_lo = [3.3, 1.70, v["gris_check"]["cesm2_ssp585_excess_2280_99_Wm2_per_Mkm2"] * 1.71]
    b_hi = [4.1, 1.84, v["gris_check"]["cesm2_ssp585_reg2_2280_99_Wm2_per_Mkm2"] * 1.71]
    # Note: Booth 0.0308*dSL for GrIS & AIS too!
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
    ax.legend(loc="upper right", fontsize=7.5)

    # Panel B: Equilibrium land-ice feedback parameter across scenarios vs Booth 2024 LGM
    ax = axes[1]
    sc_names = ["SSP245_2p5K", "SSP585_6K", "Extreme_11K_noEAIS", "Extreme_11K_EAIS"]
    sc_lbls = ["2.5 K\nGrIS+WAIS", "6 K\nGrIS+WAIS", "11 K\nEAIS stable", "11 K\nEAIS retreats"]
    x2 = np.arange(len(sc_names))
    for off, key, col, lbl in [(-0.14, "primary_eff", "#1f77b4", "Total (incl. oro/cloud/efficacy)"),
                               (0.14, "direct_albedo_only", "#2ca02c", "Direct albedo only")]:
        meds = [MILL["scenarios"][s][key]["lam_inf"]["med"] for s in sc_names]
        p17 = [MILL["scenarios"][s][key]["lam_inf"]["p17"] for s in sc_names]
        p83 = [MILL["scenarios"][s][key]["lam_inf"]["p83"] for s in sc_names]
        p025 = [MILL["scenarios"][s][key]["lam_inf"]["p025"] for s in sc_names]
        p975 = [MILL["scenarios"][s][key]["lam_inf"]["p975"] for s in sc_names]
        ax.errorbar(x2 + off, meds, yerr=[[m - l for m, l in zip(meds, p025)], [h - m for m, h in zip(meds, p975)]],
                    fmt="none", ecolor=col, alpha=0.45, capsize=2, lw=1.2)
        ax.errorbar(x2 + off, meds, yerr=[[m - l for m, l in zip(meds, p17)], [h - m for m, h in zip(meds, p83)]],
                    fmt="o", color=col, capsize=4, ms=6, lw=2.2, label=lbl + " (66%/95%)")
    ax.axhspan(0.45, 0.63, color="#d62728", alpha=0.14, label="Booth 2024 LGM 66% CI (0.45-0.63)")
    ax.axhline(0.55, color="#d62728", ls="--", lw=1.4)
    ax.set_xticks(x2)
    ax.set_xticklabels(sc_lbls, fontsize=8.5)
    ax.set_ylabel(r"Equilibrium $\Delta\lambda_{\mathrm{ice}}^\infty$ ($\mathrm{W\,m^{-2}\,K^{-1}}$)")
    ax.set_title("(b) Future GrIS+AIS vs LGM-to-Holocene estimate")
    ax.set_ylim(-0.02, 0.72)
    ax.legend(loc="upper left", fontsize=7.5)

    fig.suptitle("Equilibrium Land-Ice Radiative Feedback Validation & Scenario Dependence", fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_radiative_validation_millennial.png"))
    plt.close(fig)


def fig4_crossover():
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))

    # Panel A: Time evolution of Delta lambda_ice(t) for SSP585_6K & Extreme_11K_EAIS + Part I ESM points + Booth 2024 curve
    ax = axes[0]
    t_ev = np.array(MILL["scenarios"]["SSP585_6K"]["primary_eff"]["t_eval"])
    for sn, col, lbl in [("SSP585_6K", "#1f77b4", "6 K (GrIS+WAIS, EAIS stable)"),
                         ("Extreme_11K_EAIS", "#d62728", "11 K (incl. partial-major EAIS)")]:
        p = MILL["scenarios"][sn]["primary_eff"]["lam_net_t"]
        med = np.array([p[str(int(tv))]["med"] for tv in t_ev])
        lo66 = np.array([p[str(int(tv))]["p17"] for tv in t_ev])
        hi66 = np.array([p[str(int(tv))]["p83"] for tv in t_ev])
        ax.plot(t_ev, med, "o-", color=col, lw=2.0, ms=4, label=lbl + " (med, 66% CI)")
        ax.fill_between(t_ev, lo66, hi66, color=col, alpha=0.16)

    # Overlay Booth 2024 exponential reference (0.55 * (1 - exp(-t/3600)))
    tt = np.geomspace(100, 10000, 200)
    ax.plot(tt, 0.55 * (1.0 - np.exp(-tt / 3600.0)), "--", color="#7f7f7f", lw=1.6, label=r"Booth 2024 LGM ($0.55(1-e^{-t/3.6\,\mathrm{ka}})$)")

    # Overlay Part I direct two-way coupled ESM points (at t=100 yr for yrs 51-150 CESM2, t=90 yr for yrs 51-130 UKESM1-ice)
    ra = [r for r in COUPLED["pair_A_cesm2_1pct"]["windows"] if r["window"] == "51-150"][0]
    rc = [r for r in COUPLED["pair_C_ukesm_hadgem_1pct"]["windows"] if r["window"] == "51-130"][0]
    ax.errorbar(100, ra["dlam_ice_rad"], yerr=1.96 * ra["sd_dlam_ice"], fmt="s", color="#17becf", capsize=4, ms=7, lw=2, zorder=5, label="Direct CESM2-CISM2 (yr 51-150)")
    ax.errorbar(90, rc["dlam_ice_rad"], yerr=1.96 * rc["sd_dlam_ice"], fmt="^", color="#ff7f0e", capsize=4, ms=7, lw=2, zorder=5, label="Direct UKESM1-ice (yr 51-130)")
    ax.axhline(0, color="k", lw=0.9, ls=":")
    ax.set_xscale("log")
    ax.set_xlim(70, 11000)
    ax.set_ylim(-0.18, 0.56)
    ax.set_xlabel("Time since forcing onset (yr)")
    ax.set_ylabel(r"$\Delta\lambda_{\mathrm{ice}}(t)$ ($\mathrm{W\,m^{-2}\,K^{-1}}$)")
    ax.set_title("(a) Centennial ESM runs vs millennial feedback trajectory")
    ax.legend(loc="upper left", fontsize=7.2)

    # Panel B: Crossover time t_* (median, 66% CI, 95% CI) across scenarios & beta
    ax = axes[1]
    sc_names = ["SSP245_2p5K", "SSP585_6K", "Extreme_11K_noEAIS", "Extreme_11K_EAIS"]
    lbls = ["2.5 K\nGrIS+WAIS", "6 K\nGrIS+WAIS", "11 K\nEAIS stable", "11 K\nEAIS retreats"]
    x = np.arange(len(sc_names))
    for off, key, col, lbl in [(-0.20, "beta_2_3", "#2ca02c", r"$\beta=2/3$ (3D cap)"),
                               (0.0, "primary_eff", "#1f77b4", r"$\beta=1$ (linear area)"),
                               (0.20, "beta_4_3", "#9467bd", r"$\beta=4/3$ (late accel.)")]:
        meds = [MILL["scenarios"][s][key]["t_star"]["med"] for s in sc_names]
        p17 = [MILL["scenarios"][s][key]["t_star"]["p17"] for s in sc_names]
        p83 = [MILL["scenarios"][s][key]["t_star"]["p83"] for s in sc_names]
        p025 = [MILL["scenarios"][s][key]["t_star"]["p025"] for s in sc_names]
        p975 = [MILL["scenarios"][s][key]["t_star"]["p975"] for s in sc_names]
        ax.errorbar(x + off, meds, yerr=[[m - l for m, l in zip(meds, p025)], [h - m for m, h in zip(meds, p975)]],
                    fmt="none", ecolor=col, alpha=0.45, capsize=2, lw=1.2)
        ax.errorbar(x + off, meds, yerr=[[m - l for m, l in zip(meds, p17)], [h - m for m, h in zip(meds, p83)]],
                    fmt="o", color=col, capsize=4, ms=6, lw=2.2, label=lbl)
    ax.set_xticks(x)
    ax.set_xticklabels(lbls, fontsize=8.5)
    ax.set_yscale("log")
    ax.set_ylim(200, 12000)
    ax.set_ylabel(r"Freshwater-to-albedo crossover time $t_*$ (yr)")
    ax.set_title("(b) Crossover time (median, 66% / 95% CI)")
    ax.legend(loc="upper right", fontsize=8)

    fig.suptitle("Timescale & Sign-Flip Constraint: Freshwater Cooling vs Albedo Warming", fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig4_crossover_timescales.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_coupled()
    fig2_cesm2_ssp585()
    fig3_validation_eq()
    fig4_crossover()
    print("Generated fig1-fig4 PNGs in", HERE)
