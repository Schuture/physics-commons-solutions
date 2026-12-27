#!/usr/bin/env python3
"""
Generate 4 publication-grade diagnostic figures for PC-016016 from saved JSON/NPZ outputs:
  fig1_arise_and_dipole.png   - Direct 10-member CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5
                                permafrost TSA, TSOI_10cm, ALTMAX > 3.5 m, seasonal cycle,
                                and E-W asymmetry (vs Businger et al. 2026 G6sulfur dipole).
  fig2_oscar_abrupt_thaw.png  - OSCAR v3.0 / Turetsky-2020 5-landscape abrupt-thaw area,
                                Yedoma onset, avoided growth, and overshoot lock-in.
  fig3_0d_wieczorek_rtip.png  - 0D Wieczorek/Luke-Cox R-tipping threshold r_c, termination
                                shock paradox, (dT_sup, tau_clim) phase boundary, and
                                delayed-cooling arrest curve.
  fig4_1d_stefan_selfheat.png - 1D enthalpy-Stefan PDE: Clarke (2021) re-evaluation with
                                ice latent heat & C depletion, regime comparison, and LHS
                                self-heating probability across SAI / termination scenarios.
  fig5_1d_forcing_and_amplitude_sensitivity.png - 1D forcing ramps vs CMIP6/OSCAR/CESM2
                                benchmarks, LHS warming-amplitude sweep (5-9 C), per-draw
                                transitions (#6, #22), and deterministic regime sensitivity.
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "data"))
OUT_DIR = os.path.abspath(os.path.dirname(__file__))

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def fig1_arise():
    d = np.load(os.path.join(DATA_DIR, "arise_permafrost_summary.npz"), allow_pickle=True)
    ys = d["years_ssp"]
    ya = d["years_ari"]
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))

    # (a) NH_PF TSA time series (mean +/- 1 SD across 10 members)
    ax = axes[0, 0]
    s_m = d["ssp_tsa_ann"][:, 0, :].mean(axis=0)
    s_sd = d["ssp_tsa_ann"][:, 0, :].std(axis=0, ddof=1)
    a_m = d["ari_tsa_ann"][:, 0, :].mean(axis=0)
    a_sd = d["ari_tsa_ann"][:, 0, :].std(axis=0, ddof=1)
    ax.plot(ys, s_m, color="#d95f02", lw=2, label="SSP2-4.5 (10 members)")
    ax.fill_between(ys, s_m - s_sd, s_m + s_sd, color="#d95f02", alpha=0.18)
    ax.plot(ya, a_m, color="#1b9e77", lw=2, label="ARISE-SAI-1.5 (10 members)")
    ax.fill_between(ya, a_m - a_sd, a_m + a_sd, color="#1b9e77", alpha=0.22)
    ax.axvline(2035, color="k", ls="--", lw=0.9, alpha=0.6)
    ax.set_title("(a) NH Permafrost 2 m Air Temp (10.71 M km²)")
    ax.set_ylabel("Annual Mean TSA (°C)")
    ax.legend(loc="upper left")

    # (b) Deep-thaw / talik-risk area (ALTMAX > 3.5 m)
    ax = axes[0, 1]
    s_t = d["ssp_altmax_area_gt35m"][:, 0, :].mean(axis=0)
    s_tsd = d["ssp_altmax_area_gt35m"][:, 0, :].std(axis=0, ddof=1)
    a_t = d["ari_altmax_area_gt35m"][:, 0, :].mean(axis=0)
    a_tsd = d["ari_altmax_area_gt35m"][:, 0, :].std(axis=0, ddof=1)
    ax.plot(ys, s_t, color="#d95f02", lw=2, label="SSP2-4.5")
    ax.fill_between(ys, s_t - s_tsd, s_t + s_tsd, color="#d95f02", alpha=0.18)
    ax.plot(ya, a_t, color="#1b9e77", lw=2, label="ARISE-SAI-1.5")
    ax.fill_between(ya, a_t - a_tsd, a_t + a_tsd, color="#1b9e77", alpha=0.22)
    ax.axvline(2035, color="k", ls="--", lw=0.9, alpha=0.6)
    ax.annotate("Avoided (2050–69):\n−1.49 ± 0.23 M km²\n(10/10 members)",
                xy=(2060, 1.0), xytext=(2022, 2.35),
                arrowprops=dict(arrowstyle="->", lw=0.9), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.85))
    ax.set_title("(b) Deep-Thaw / Talik-Risk Area (ALTMAX > 3.5 m)")
    ax.set_ylabel("Area (million km²)")
    ax.legend(loc="upper left")

    # (c) Yedoma Siberia monthly climatology (2050-2069)
    ax = axes[1, 0]
    mo = np.arange(1, 13)
    ax.plot(mo, d["clim_ssp_tsoi_5069"][2], "o-", color="#d95f02", lw=1.8, label="SSP2-4.5 TSOI_10cm")
    ax.plot(mo, d["clim_ari_tsoi_5069"][2], "s-", color="#1b9e77", lw=1.8, label="ARISE-SAI-1.5 TSOI_10cm")
    ax.plot(mo, d["clim_ssp_tsa_5069"][2], "o--", color="#d95f02", alpha=0.65, lw=1.3, label="SSP2-4.5 TSA")
    ax.plot(mo, d["clim_ari_tsa_5069"][2], "s--", color="#1b9e77", alpha=0.65, lw=1.3, label="ARISE-SAI-1.5 TSA")
    ax.axhline(0, color="k", lw=0.8, alpha=0.5)
    ax.set_xticks(mo)
    ax.set_xticklabels(["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"])
    ax.set_title("(c) Yedoma Siberia (90–180°E) Seasonal Cycle, 2050–2069")
    ax.set_ylabel("Temperature (°C)")
    ax.legend(ncol=2, fontsize=7.3)

    # (d) Regional E-W cooling contrast (ARISE - SSP2-4.5, 2050-2069)
    ax = axes[1, 1]
    labels = ["NH PF", "Eurasia\n(0–180°E)", "Yedoma Sib.\n(90–180°E)", "N. America\n(180–360°E)"]
    x = np.arange(4)
    w = 0.26
    for off, key, col, lbl in [
        (-w, "tsa_ann", "#377eb8", "ΔTSA annual (°C)"),
        (0.0, "tsa_djf", "#7570b3", "ΔTSA DJF (°C)"),
        (w, "tsa_jja", "#e7298a", "ΔTSA JJA (°C)"),
    ]:
        diffs = [d["ari_" + key][:, r, 15:35].mean(axis=1) - d["ssp_" + key][:, r, 35:55].mean(axis=1) for r in range(4)]
        means = [v.mean() for v in diffs]
        sds = [v.std(ddof=1) for v in diffs]
        ax.bar(x + off, means, w, yerr=sds, capsize=3, color=col, alpha=0.85, label=lbl)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("ARISE − SSP2-4.5 (°C)")
    ax.set_title("(d) Seasonal & Regional Cooling Asymmetry (±1 SD)")
    ax.legend(fontsize=7.5)

    fig.suptitle("CESM2-WACCM Direct Paired Ensemble: ARISE-SAI-1.5 vs SSP2-4.5 (10 Members)", fontsize=12, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(OUT_DIR, "fig1_arise_and_dipole.png"))
    plt.close(fig)


def fig2_oscar():
    d = json.load(open(os.path.join(DATA_DIR, "oscar_abrupt_thaw_results.json")))
    years = np.array(d["years"])
    irr = d["abrupt_irreversible_JSBACH"]
    rev = d["abrupt_reversible_JSBACH"]
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))

    # (a) Total active abrupt-thaw area trajectories (2015-2130)
    ax = axes[0, 0]
    specs = [
        ("SSP5-8.5", "#b2182b", "-", 2.2, "SSP5-8.5"),
        ("SSP2-4.5", "#2166ac", "-", 2.0, "SSP2-4.5"),
        ("G6sulfur_mean", "#d95f02", "-", 2.0, "G6sulfur (Chen23 +0.6°C)"),
        ("G6sulfur_dipole_EW", "#7570b3", "--", 1.8, "G6sulfur E-W dipole"),
        ("Polar_SAI_1p5C", "#1b9e77", "-", 2.2, "Polar SAI (1.5°C)"),
        ("Delayed_SAI_2060_to_1p5C", "#e6ab02", "-.", 1.9, "Delayed 2060 → 1.5°C (irr)"),
        ("Termination_2070_tau5", "#67001f", ":", 2.1, "Term. 2070 (τ=5 yr)"),
    ]
    for sn, col, ls, lw, lbl in specs:
        ax.plot(years, irr[sn]["active_series_mean"], color=col, ls=ls, lw=lw, label=lbl)
    ax.plot(years, rev["Delayed_SAI_2060_to_1p5C"]["active_series_mean"],
            color="#e6ab02", ls=":", lw=1.4, alpha=0.8, label="Delayed 2060 (rev. poly.)")
    ax.axhline(0.35, color="gray", ls="--", lw=0.8, alpha=0.7)
    ax.set_title("(a) Active Abrupt-Thaw Area (5 Landscapes, 500 MC Mean)")
    ax.set_ylabel("Active Area (million km²)")
    ax.set_xlim(2020, 2110)
    ax.legend(fontsize=7.1, loc="upper left")

    # (b) Avoided 2025->2100 growth vs SSP5-8.5
    ax = axes[0, 1]
    av_keys = ["Polar_SAI_1p5C", "SSP2-4.5", "Delayed_SAI_2060_to_1p5C",
               "G6sulfur_dipole_EW", "G6sulfur_mean", "Delayed_SAI_2060",
               "G6sulfur_Eurasia_only", "G6sulfur_hi_p1SD", "Termination_2070_tau5"]
    av_lbls = ["Polar 1.5°C", "SSP2-4.5", "Delayed 2060→1.5",
               "G6 dipole E-W", "G6 mean (+0.6°C)", "Delayed 2060→G6",
               "G6 Eurasia (+0.7°C)", "G6 +1 SD (+1.2°C)", "Term. 2070 (τ=5)"]
    vals = [d["avoidance_vs_SSP585"][k]["avoidance_frac"] * 100.0 for k in av_keys]
    cols = ["#1b9e77", "#2166ac", "#e6ab02", "#7570b3", "#d95f02", "#bf812d", "#f46d43", "#d73027", "#67001f"]
    y = np.arange(len(av_keys))
    ax.barh(y, vals, color=cols, alpha=0.88)
    ax.set_yticks(y)
    ax.set_yticklabels(av_lbls, fontsize=8.0)
    ax.invert_yaxis()
    for i, v in enumerate(vals):
        ax.text(v + 1.2, i, f"{v:.1f}%", va="center", fontsize=7.6)
    ax.set_xlim(0, 108)
    ax.set_xlabel("Avoided Active-Area Growth 2025→2100 vs SSP5-8.5 (%)")
    ax.set_title("(b) Abrupt-Thaw Mitigation Efficacy (Common 2025 Ref.)")

    # (c) 2100 Active area stacked by 5 Turetsky-2020 landscapes
    ax = axes[1, 0]
    b_scens = ["SSP5-8.5", "Termination_2070_tau5", "G6sulfur_mean", "G6sulfur_dipole_EW", "SSP2-4.5", "Polar_SAI_1p5C"]
    b_lbls = ["SSP5-8.5", "Term.\n2070", "G6\nmean", "G6\ndipole", "SSP2-4.5", "Polar\n1.5°C"]
    regs = ["Organic Lowland boreal lake", "Mineral Lowland_Non Yedoma",
            "Organic Lowland tundra lake", "Upland", "Mineral Lowland_Yedoma"]
    r_cols = ["#4575b4", "#74add1", "#abd9e9", "#fdae61", "#d73027"]
    r_short = ["Org. boreal lake", "Min. non-Yedoma", "Org. tundra lake", "Upland", "Yedoma"]
    bottom = np.zeros(len(b_scens))
    x = np.arange(len(b_scens))
    for r, rc, rs in zip(regs, r_cols, r_short):
        h = np.array([irr[s]["by_landscape_active_2100_Mkm2"][r]["mean"] for s in b_scens])
        ax.bar(x, h, bottom=bottom, color=rc, label=rs, width=0.62)
        bottom += h
    ax.set_xticks(x)
    ax.set_xticklabels(b_lbls, fontsize=8.0)
    ax.set_ylabel("2100 Active Area (million km²)")
    ax.set_title("(c) 5-Landscape Breakdown (Irreversible Commitment)")
    ax.legend(fontsize=7.2, loc="upper right")

    # (d) Cumulative 2025-2100 Abrupt CO2e (AR6 GWP100 = 27.9)
    ax = axes[1, 1]
    c_scens = ["SSP5-8.5", "Termination_2070_tau5", "Delayed_SAI_2060", "Delayed_SAI_2060_to_1p5C",
               "G6sulfur_mean", "G6sulfur_dipole_EW", "SSP2-4.5", "Polar_SAI_1p5C"]
    c_lbls = ["SSP5-8.5", "Term. 2070", "Del. 2060→G6", "Del. 2060→1.5",
              "G6 mean", "G6 dipole", "SSP2-4.5", "Polar 1.5°C"]
    cm = [irr[s]["cum_CO2e_GWP100_2025_2100_Gt"]["mean"] for s in c_scens]
    lo = [irr[s]["cum_CO2e_GWP100_2025_2100_Gt"]["mean"] - irr[s]["cum_CO2e_GWP100_2025_2100_Gt"]["p05"] for s in c_scens]
    hi = [irr[s]["cum_CO2e_GWP100_2025_2100_Gt"]["p95"] - irr[s]["cum_CO2e_GWP100_2025_2100_Gt"]["mean"] for s in c_scens]
    xc = np.arange(len(c_scens))
    ax.barh(xc, cm, xerr=[lo, hi], capsize=2.5, color="#542788", alpha=0.80)
    ax.set_yticks(xc)
    ax.set_yticklabels(c_lbls, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlabel("Cumulative 2025–2100 Abrupt CO₂e (Gt, GWP100=27.9)")
    ax.set_title("(d) Cumulative Abrupt-Thaw Emissions (5–95% MC)")

    fig.suptitle("OSCAR v3.0 / Turetsky-2020 Abrupt Thaw Ensemble (4 LSMs Validated; Scenario-Synthesized G6)", fontsize=11.5, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(OUT_DIR, "fig2_oscar_abrupt_thaw.png"))
    plt.close(fig)


def fig3_0d():
    d = json.load(open(os.path.join(DATA_DIR, "microbial_self_heating_results.json")))["part_a_0d"]
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))

    # (a) Critical ramp rate r_c vs beta (and climate ramp bands)
    ax = axes[0, 0]
    bs = [x["beta"] for x in d["beta_sweep"]]
    rcs = [x["r_c"] for x in d["beta_sweep"]]
    ax.semilogy(bs, rcs, "ko-", lw=2, label="0D Canard $r_c$ (τ_C=100 yr, aerobic)")
    ax.axhspan(0.005, 0.02, color="#1b9e77", alpha=0.18, label="Sustained SAI (0–0.02 °C/yr)")
    ax.axhspan(0.08, 0.12, color="#d95f02", alpha=0.18, label="SSP5-8.5 Arctic (0.08–0.12 °C/yr)")
    ax.axhspan(0.30, 0.80, color="#b2182b", alpha=0.18, label="Term. shock (0.3–0.8 °C/yr)")
    ax.set_xlabel("Fuel parameter β = Π / Π_c")
    ax.set_ylabel("Critical Ramp Rate $r_c$ (°C/yr)")
    ax.set_title("(a) 0D Wieczorek Critical Rate $r_c(β)$ vs Forcing Rates")
    ax.legend(fontsize=7.3, loc="upper right")

    # (b) Exact Wieczorek scaling alpha*r_c / r_0 vs eps = tau_T / tau_C
    ax = axes[0, 1]
    e_r = [x["eps"] for x in d["scaling_r0"]]
    y_r = [x["rc_alpha_over_r0"] for x in d["scaling_r0"]]
    e_m = [x["eps"] for x in d["scaling_mu"]]
    y_m = [x["rc_alpha_over_r0"] for x in d["scaling_mu"]]
    ax.semilogx(e_m, y_m, "s-", color="#2166ac", lw=2, label="Vary μ_A (r0=0.01 fixed)")
    ax.semilogx(e_r, y_r, "o--", color="#d95f02", lw=1.8, label="Vary r0 (μ_A=2.5e6 fixed)")
    ax.set_xlabel("Timescale ratio ε = τ_T / τ_C")
    ax.set_ylabel("Scaled critical rate α·r_c / r0")
    ax.set_title("(b) Exact Slow-Fast Scaling Collapse (ε → 0)")
    ax.legend(fontsize=8.0)

    # (c) Termination shock phase boundary (crit dT_sup vs tau_clim)
    ax = axes[1, 0]
    for case, col, lbl in [
        ("b060_t100", "#2166ac", "β=0.60 (r_c=0.154 °C/yr, safe on SSP5-8.5)"),
        ("b075_t100", "#d95f02", "β=0.746 (r_c=0.088 °C/yr)"),
        ("b082_t100", "#b2182b", "β=0.82 (r_c=0.063 °C/yr)"),
    ]:
        pts = [x for x in d["term_boundary"] if x["case"] == case and x["crit_dT_sup_C"] is not None and np.isfinite(x["crit_dT_sup_C"])]
        ax.plot([x["tau_clim_yr"] for x in pts], [x["crit_dT_sup_C"] for x in pts], "o-", color=col, lw=2, label=lbl)
    ax.axhspan(3.5, 6.0, color="gray", alpha=0.15, label="G6sulfur suppressed Arctic ΔT")
    ax.set_xlabel("Termination Relaxation Timescale τ_clim (yr)")
    ax.set_ylabel("Critical Suppressed Warming ΔT_sup (°C)")
    ax.set_title("(c) 2070 Termination-Shock Tipping Boundary")
    ax.legend(fontsize=7.3, loc="upper left")

    # (d) Delayed-cooling arrest curve (point of no return)
    ax = axes[1, 1]
    ac = d["arrest_curve"]["points"]
    pts_fin = [x for x in ac if x["min_dT_cool_C"] is not None and np.isfinite(x["min_dT_cool_C"])]
    pts_inf = [x for x in ac if x["min_dT_cool_C"] is None or not np.isfinite(x["min_dT_cool_C"])]
    ax.plot([x["t_rel_ex15"] for x in pts_fin], [x["min_dT_cool_C"] for x in pts_fin],
            "o-", color="#1b9e77", lw=2, label="Arrestable (min cooling, τ=1 yr)")
    if pts_inf:
        x_ponr = min(x["t_rel_ex15"] for x in pts_inf)
        ax.axvline(x_ponr, color="#b2182b", ls="--", lw=1.8, label=f"Point of no return ({x_ponr:+.1f} yr)")
        ax.axvspan(x_ponr, max(x["t_rel_ex15"] for x in ac) + 0.5, color="#b2182b", alpha=0.12)
    ax.set_xlabel("Intervention Time Relative to ΔT=15 °C Crossing (yr)")
    ax.set_ylabel("Min Rapid Cooling Required (°C)")
    ax.set_title("(d) Post-Onset Arrest Curve (r = 0.15 °C/yr, β = 0.746)")
    ax.legend(fontsize=7.8, loc="upper left")

    fig.suptitle("0D Luke & Cox (2011) / Wieczorek et al. (2011) Exothermic R-Tipping Under SAI", fontsize=12, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(OUT_DIR, "fig3_0d_wieczorek_rtip.png"))
    plt.close(fig)


def fig4_1d():
    d = json.load(open(os.path.join(DATA_DIR, "microbial_self_heating_results.json")))["part_b_1d"]
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))

    # (a) Re-evaluation of Clarke (2021) seasonal-cycle compost bomb with ice latent heat & C depletion
    ax = axes[0, 0]
    cr = d["clarke_revaluation"]
    labels = [x["case"].replace("_", "\n").replace("noIce\nnoDepl", "no ice,\nno depl.").replace("withDepl", "depl.") for x in cr]
    vals = [x["crit_seasonal_amp_C"] if (x["crit_seasonal_amp_C"] is not None and np.isfinite(x["crit_seasonal_amp_C"])) else 85.0 for x in cr]
    cols = ["#b2182b" if v < 40 else ("#d95f02" if v < 80 else "#4575b4") for v in vals]
    y = np.arange(len(cr))
    ax.barh(y, vals, color=cols, alpha=0.85)
    ax.set_yticks(y)
    ax.set_yticklabels([x["case"].replace("Clarke_orig_", "Clarke21: ") for x in cr], fontsize=7.0)
    ax.invert_yaxis()
    ax.axvspan(18, 30, color="gray", alpha=0.18, label="Arctic/Siberia amp. (18–30 °C)")
    for i, x in enumerate(cr):
        v = x["crit_seasonal_amp_C"]
        txt = f"{v:.1f}°C" if (v is not None and np.isfinite(v)) else ">80°C"
        ax.text(min(vals[i], 80) + 1.2, i, txt, va="center", fontsize=7.5)
    ax.set_xlim(0, 96)
    ax.set_xlabel("Critical Seasonal Half-Amplitude (°C)")
    ax.set_title("(a) Clarke (2021) Revisited: Ice Latent Heat & C Depletion")
    ax.legend(fontsize=7.3, loc="lower right")

    # (b) 1D LHS ensemble probabilities
    ax = axes[0, 1]
    scens = ["SSP5-8.5", "Termination_2070", "Delayed_SAI_2050", "G6sulfur_Eurasia", "SSP2-4.5", "Polar_SAI"]
    slbls = ["SSP5-8.5", "Term.\n2070", "Delayed\n2050", "G6sulfur\nEurasia", "SSP2-4.5", "Polar\nSAI"]
    x = np.arange(len(scens))
    w = 0.25
    for off, mkey, col, mlbl in [
        (-w, "P_dT_gt_5C", "#d73027", "P(ΔT_self > 5 °C)"),
        (0.0, "P_dz_gt_05m", "#fc8d59", "P(Δz_self > 0.5 m)"),
        (w, "P_qbio_gt_1Wm2", "#4575b4", "P(Q_bio > 1 W/m²)"),
    ]:
        pv = [d["lhs_summary"][s][mkey] * 100.0 for s in scens]
        ax.bar(x + off, pv, w, color=col, alpha=0.88, label=mlbl)
    ax.set_xticks(x)
    ax.set_xticklabels(slbls, fontsize=8.0)
    ax.set_ylabel("LHS Ensemble Probability (%)")
    ax.set_title(f"(b) 1D Yedoma LHS Risk (n={d['lhs_params']['n']}, ΔT₈₀ = 8 °C)")
    ax.legend(fontsize=7.5)

    # (c) Regime comparison: max_dT_self (C) across realistic permafrost columns
    ax = axes[1, 0]
    rnames = ["anaerobic_yedoma", "boreal_peatland_margin", "drained_aerobic_yedoma", "continental_yedoma_amp28", "fast_aerobic_yedoma"]
    r_short = ["Anaer.\nYedoma", "Boreal\nPeat", "Drained\nYedoma", "Cont.\namp=28", "Fast Aer.\nYedoma"]
    xr = np.arange(len(rnames))
    wr = 0.16
    for si, (sn, col, sl) in enumerate([
        ("SSP5-8.5", "#b2182b", "SSP5-8.5"),
        ("Termination_2070", "#67001f", "Term. 2070"),
        ("G6sulfur_Eurasia", "#d95f02", "G6 Eurasia"),
        ("SSP2-4.5", "#2166ac", "SSP2-4.5"),
        ("Polar_SAI", "#1b9e77", "Polar SAI"),
    ]):
        vals = [d["regime_results"][rn][sn]["max_dT_self_C"] for rn in rnames]
        ax.bar(xr + (si - 2) * wr, vals, wr, color=col, alpha=0.88, label=sl)
    ax.set_xticks(xr)
    ax.set_xticklabels(r_short, fontsize=7.6)
    ax.set_ylabel("Peak Self-Heating ΔT_self (°C)")
    ax.set_title("(c) Peak Self-Heating vs Passive Twin (ΔT₈₀ = 8 °C)")
    ax.legend(fontsize=7.1, ncol=2)

    # (d) Regime comparison: extra thaw depth dz_self (m)
    ax = axes[1, 1]
    for si, (sn, col, sl) in enumerate([
        ("SSP5-8.5", "#b2182b", "SSP5-8.5"),
        ("Termination_2070", "#67001f", "Term. 2070"),
        ("G6sulfur_Eurasia", "#d95f02", "G6 Eurasia"),
        ("SSP2-4.5", "#2166ac", "SSP2-4.5"),
        ("Polar_SAI", "#1b9e77", "Polar SAI"),
    ]):
        vals = [d["regime_results"][rn][sn]["dz_self_m"] for rn in rnames]
        ax.bar(xr + (si - 2) * wr, vals, wr, color=col, alpha=0.88, label=sl)
    ax.set_xticks(xr)
    ax.set_xticklabels(r_short, fontsize=7.6)
    ax.set_ylabel("Biogenic Extra Thaw Δz_self (m)")
    ax.set_title("(d) Extra Thaw Depth from Microbial Heat (ΔT₈₀ = 8 °C)")
    ax.legend(fontsize=7.1, ncol=2)

    fig.suptitle("1D Enthalpy-Form Stefan Ice-Rich Soil PDE with Exothermic Respiration & C Depletion", fontsize=11.5, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(OUT_DIR, "fig4_1d_stefan_selfheat.png"))
    plt.close(fig)


def fig5_forcing_and_amp():
    import sys
    sys.path.insert(0, OUT_DIR)
    import microbial_self_heating_sai as m

    d = json.load(open(os.path.join(DATA_DIR, "microbial_self_heating_results.json")))["part_b_1d"]
    sw = d["lhs_amplitude_sweep"]
    reg_sw = d["regime_amplitude_sweep"]
    reg_base = d["regime_results"]

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.0))

    # (a) 1D Scenario Annual-Mean Warming Forcing dTm(t) vs Benchmarks
    ax = axes[0, 0]
    t = np.linspace(0.0, 100.0, 401)
    yrs = 2020.0 + t
    # Evaluate annual-mean anomaly dTm(t) cleanly (no seasonal term)
    d245 = 3.8 * (1.0 - np.exp(-t / 45.0))
    rg = np.minimum(t / 60.0, 1.0)
    dg = d245 + 0.7 * rg
    dpol = 1.5 * (1.0 - np.exp(-t / 30.0))
    def d5_arr(A):
        return np.where(t <= 80.0, A * (t / 80.0) ** 1.15, A + 0.04 * (A / 8.0) * (t - 80.0))
    d5_8 = d5_arr(8.0)
    d5_72 = d5_arr(7.2)
    d5_6 = d5_arr(6.0)
    d_osc = np.where(t <= 80.0,
                     np.interp(t, m.OSCAR_SSP585_T_KNOTS, m.OSCAR_SSP585_DTG_KNOTS) * m.OSCAR_W_MEAN,
                     m.OSCAR_SSP585_DTG_KNOTS[-1] * m.OSCAR_W_MEAN + 0.045 * m.OSCAR_W_MEAN * (t - 80.0))
    d_del = np.where(t <= 30.0, d5_8, (1.0 - (1.0 - np.exp(-(t - 30.0) / 10.0))) * d5_8 + (1.0 - np.exp(-(t - 30.0) / 10.0)) * (d245 + 0.3 * rg))
    d_trm = np.where(t <= 50.0, dg, (1.0 - (1.0 - np.exp(-(t - 50.0) / 5.0))) * dg + (1.0 - np.exp(-(t - 50.0) / 5.0)) * d5_8)

    ax.plot(yrs, d5_8, color="#b2182b", lw=2.2, label="SSP5-8.5 (ΔT₈₀ = 8.0 °C, baseline)")
    ax.plot(yrs, d5_72, color="#ef8a62", lw=1.7, ls="-", label="SSP5-8.5 (ΔT₈₀ = 7.2 °C, Liu23 6-ESM)")
    ax.plot(yrs, d5_6, color="#fdae61", lw=1.7, ls="-", label="SSP5-8.5 (ΔT₈₀ = 6.0 °C, spot check)")
    ax.plot(yrs, d_osc, color="k", lw=1.4, ls="--", label="OSCAR SSP5-8.5 × 1.905 (6.23 °C)")
    ax.plot(yrs, d_trm, color="#67001f", lw=1.6, ls=":", label="Termination 2070 (from G6 → 8 °C)")
    ax.plot(yrs, d_del, color="#e6ab02", lw=1.5, ls="-.", label="Delayed SAI 2050")
    ax.plot(yrs, dg, color="#d95f02", lw=1.8, label="G6sulfur Eurasia (+0.7 °C resid.)")
    ax.plot(yrs, d245, color="#2166ac", lw=1.8, label="SSP2-4.5 (3.16 °C @ 2100)")
    ax.plot(yrs, dpol, color="#1b9e77", lw=1.8, label="Polar SAI (1.40 °C @ 2100)")
    # Liu et al. (2023) 2100 soil warming markers
    ax.errorbar([2100, 2100, 2100], [7.2, 3.6, 3.3], yerr=[0.2, 0.3, 0.2], fmt="D",
                color="k", ms=4.5, capsize=3, zorder=6, label="Liu23 6-ESM soil (2100)")
    # CESM2-WACCM SSP2-4.5 2020-2069 NH_PF anomaly
    arise_npz = os.path.join(DATA_DIR, "arise_permafrost_summary.npz")
    if os.path.exists(arise_npz):
        ad = np.load(arise_npz, allow_pickle=True)
        ys_c = ad["years_ssp"]
        m_c = ys_c >= 2020
        nh_c = ad["ssp_tsa_ann"][:, 0, :].mean(axis=0)[m_c]
        ax.plot(ys_c[m_c], nh_c - nh_c[0], color="#2166ac", alpha=0.45, lw=1.2, ls="--", label="CESM2 SSP2-4.5 NH PF")
    ax.set_xlim(2020, 2120)
    ax.set_ylim(-0.3, 9.4)
    ax.set_xlabel("Year")
    ax.set_ylabel("Annual-Mean Warming Anomaly ΔT_m (°C)")
    ax.set_title("(a) 1D Forcing Ramps vs. OSCAR, Liu23 & CESM2")
    ax.legend(fontsize=6.5, loc="upper left", ncol=1)

    # (b) LHS Self-Heating Risk vs SSP5-8.5 Warming Amplitude dT_80
    ax = axes[0, 1]
    amp_keys = ["5.0", "6.0", "6.23", "7.0", "7.2", "8.0", "9.0"]
    amp_vals = np.array([float(k) for k in amp_keys])
    n_lhs = float(d["lhs_params"]["n"])
    p_gt5_85 = [sw["SSP5-8.5"][k]["n_dT_gt_5C_2105"] / n_lhs * 100.0 for k in amp_keys]
    p_orbu_85 = [sw["SSP5-8.5"][k]["n_dT_gt_5C_or_bu_2105"] / n_lhs * 100.0 for k in amp_keys]
    p_orbu_80 = [sw["SSP5-8.5"][k]["n_dT_gt_5C_or_bu_2100"] / n_lhs * 100.0 for k in amp_keys]
    p_qb_85 = [sw["SSP5-8.5"][k]["n_qbio_gt_1Wm2_2105"] / n_lhs * 100.0 for k in amp_keys]
    p_term_orbu_85 = [sw["Termination_2070"][k]["n_dT_gt_5C_or_bu_2105"] / n_lhs * 100.0 for k in amp_keys]

    ax.plot(amp_vals, p_qb_85, "d-.", color="#4575b4", lw=1.6, ms=5, label="n=24 SSP5-8.5: Q_bio > 1 W/m² (2105)")
    ax.plot(amp_vals, p_orbu_85, "s-", color="#67001f", lw=2.1, ms=6, label="n=24 SSP5-8.5: ΔT > 5 °C or runaway (2105)")
    ax.plot(amp_vals, p_gt5_85, "o--", color="#d73027", lw=1.6, ms=5, label="n=24 SSP5-8.5: raw ΔT > 5 °C (2105)")
    ax.plot(amp_vals, p_orbu_80, "^:", color="#f46d43", lw=1.6, ms=5, label="n=24 SSP5-8.5: ΔT > 5 °C or runaway (2100)")
    ax.plot(amp_vals, p_term_orbu_85, "x", color="k", ms=7, mew=1.8, label="n=24 Term. 2070: ΔT > 5 °C or runaway")
    if "lhs_n64_amplitude_check" in d:
        n64d = d["lhs_n64_amplitude_check"]
        a64 = np.array([5.0, 6.0, 7.2, 8.0, 9.0])
        p64 = [n64d[f"SSP5-8.5_{a:.1f}"]["n_dT_gt_5C_or_bu_2105"] / 64.0 * 100.0 for a in a64]
        ax.plot(a64, p64, "P-", color="#542788", lw=2.0, ms=7, label="n=64 check: ΔT > 5 °C or runaway (2105)")
    ax.axhline(0.0, color="#1b9e77", lw=2.0, ls="-", label="Sustained SAI / SSP2-4.5 (0/24 & 0/64)")
    for xv, yv, ha, lbl in [
        (6.0, 24.5, "center", "6.0°C\n(OSCAR E)"),
        (7.2, 53.0, "center", "7.2°C\n(Liu23)"),
        (8.0, 53.0, "center", "8.0°C\n(base)"),
    ]:
        ax.axvline(xv, color="gray", ls=":", lw=1.0, alpha=0.8)
        ax.text(xv, yv, lbl, ha=ha, va="top", fontsize=6.9, color="#333333",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
    ax.set_xlim(4.8, 9.2)
    ax.set_ylim(-2.5, 56.5)
    ax.set_xlabel("SSP5-8.5 80-yr Permafrost Warming Amplitude ΔT₈₀ (°C)")
    ax.set_ylabel("LHS Ensemble Fraction (%)")
    ax.set_title("(b) 1D LHS Risk vs. SSP5-8.5 Warming Amplitude")
    ax.legend(fontsize=6.3, loc="upper left")

    # (c) Per-Draw Peak Self-Heating Response (2020-2105) vs dT_80
    ax = axes[1, 0]
    draw_specs = [
        (23, "#67001f", "-", "o", "#23 (T0=−2.2°C, C=64)"),
        (1,  "#b2182b", "-", "s", "#1  (T0=−2.7°C, r0=0.11)"),
        (22, "#d95f02", "-", "^", "#22 (T0=−2.3°C, zox=4.3)"),
        (2,  "#7570b3", "--", "D", "#2  (T0=−3.9°C, zox=5.0)"),
        (6,  "#2166ac", "-", "v", "#6  (T0=−3.7°C, C=42)"),
        (13, "#1b9e77", ":", "p", "#13 (T0=−2.8°C, r0=0.016)"),
    ]
    for idx, col, ls, mk, lbl in draw_specs:
        ys_d = [sw["SSP5-8.5"][k]["per_draw_dT_2105"][idx] for k in amp_keys]
        bu_d = [sw["SSP5-8.5"][k]["per_draw_blew_up"][idx] for k in amp_keys]
        ax.plot(amp_vals, ys_d, color=col, ls=ls, lw=1.7, label=lbl)
        for xv, yv, is_b in zip(amp_vals, ys_d, bu_d):
            if is_b:
                ax.plot(xv, yv, marker=mk, ms=6.0, mfc="white", mec=col, mew=1.6)
            else:
                ax.plot(xv, yv, marker=mk, ms=5.0, color=col)
    ax.axhline(5.0, color="#b2182b", ls="--", lw=1.0, alpha=0.7)
    ax.axhline(1.5, color="gray", ls=":", lw=1.0, alpha=0.8)
    ax.text(4.88, 5.4, "5 °C", fontsize=7.5, color="#b2182b")
    ax.text(4.88, 1.58, "1.5 °C", fontsize=7.5, color="#444444")
    ax.set_yscale("symlog", linthresh=2.0)
    ax.set_xlim(4.8, 9.2)
    ax.set_ylim(0.0, 6000.0)
    ax.set_xlabel("SSP5-8.5 80-yr Warming Amplitude ΔT₈₀ (°C)")
    ax.set_ylabel("Peak ΔT_self (°C, 2020–2105; open = blow-up LB)")
    ax.set_title("(c) Individual Active LHS Draws Across ΔT₈₀ (Note #6 & #22)")
    ax.legend(fontsize=6.7, loc="upper left", ncol=2, framealpha=0.9)

    # (d) Deterministic 1D Regimes Across dT_80 = 6.0, 7.2, 8.0 C vs Sustained SAI
    ax = axes[1, 1]
    rnames = ["boreal_peatland_margin", "fast_aerobic_yedoma", "drained_aerobic_yedoma", "continental_yedoma_amp28"]
    r_lbls = ["Boreal\nPeat Margin", "Fast Aer.\nYedoma", "Drained\nYedoma", "Cont.\namp=28"]
    xr = np.arange(len(rnames))
    wr = 0.14
    bars = [
        ("SSP5-8.5 (6.0 °C)", [reg_sw[r]["6.0"]["SSP5-8.5"]["max_dT_self_C"] for r in rnames], "#fdae61"),
        ("SSP5-8.5 (7.2 °C)", [reg_sw[r]["7.2"]["SSP5-8.5"]["max_dT_self_C"] for r in rnames], "#ef8a62"),
        ("SSP5-8.5 (8.0 °C)", [reg_sw[r]["8.0"]["SSP5-8.5"]["max_dT_self_C"] for r in rnames], "#b2182b"),
        ("Term. 2070 (8.0 °C)", [reg_sw[r]["8.0"]["Termination_2070"]["max_dT_self_C"] for r in rnames], "#67001f"),
        ("G6 Eurasia (late)", [reg_base[r]["G6sulfur_Eurasia"]["max_dT_late_C"] for r in rnames], "#2166ac"),
        ("Polar SAI (late)", [reg_base[r]["Polar_SAI"]["max_dT_late_C"] for r in rnames], "#1b9e77"),
    ]
    for bi, (blbl, vals, col) in enumerate(bars):
        ax.bar(xr + (bi - 2.5) * wr, vals, wr, color=col, alpha=0.88, label=blbl)
    ax.set_xticks(xr)
    ax.set_xticklabels(r_lbls, fontsize=8.0)
    ax.set_ylabel("Peak Self-Heating ΔT_self (°C)")
    ax.set_title("(d) Deterministic 1D Regimes Across ΔT₈₀ = 6.0, 7.2, 8.0 °C")
    ax.legend(fontsize=6.8, loc="upper right", ncol=2)

    fig.suptitle("1D Temperature Forcing Derivations and Warming-Amplitude Sensitivity (PC-016016)", fontsize=11.5, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(OUT_DIR, "fig5_1d_forcing_and_amplitude_sensitivity.png"))
    plt.close(fig)


def main():
    fig1_arise()
    fig2_oscar()
    fig3_0d()
    fig4_1d()
    fig5_forcing_and_amp()
    print("Generated fig1..fig5 in", OUT_DIR)


if __name__ == "__main__":
    main()
