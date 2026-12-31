#!/usr/bin/env python3
"""Generate 7 publication-grade figures for PC-007145 (revised after review rounds 1-2)."""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.size": 9.8,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.6,
    "legend.fontsize": 7.4,
    "figure.dpi": 150,
})


def make_fig1(df, out_path):
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.6))
    v_eff = np.where(np.isfinite(df["vss24_dhr"].values), df["vss24_dhr"].values, df["vsc_dhr"].values)
    ok = (~df["hcs_6h"].values) & (df["z_parker"].values < 0.85) & np.isfinite(v_eff)
    sl = df.loc[ok].copy()
    sl["v_eff"] = v_eff[ok]
    sl = sl[sl["v_eff"] > 0.01].iloc[::5]

    ax = axes[0, 0]
    sc = ax.scatter(sl["r_rs"], sl["v_eff"], c=sl["enc"], cmap="viridis", s=4.5, alpha=0.38, rasterized=True)
    ax.set_yscale("log")
    ax.axhline(0.25, color="crimson", ls="--", lw=1.0, alpha=0.75, label="Near-corotation (<0.25°/hr)")
    ax.set_xlabel(r"Heliocentric distance $r$ [$R_\odot$]")
    ax.set_ylabel(r"Source-surface scan speed $v_{\rm ss}$ [deg/hr]")
    ax.set_title(r"(a) Non-monotonic $v_{\rm ss}(r)$ across all 28 encounters (E01–E28)")
    ax.legend(loc="upper right", frameon=True)
    cb = plt.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label("Encounter #")
    ax.grid(alpha=0.25)

    panels = [
        (axes[0, 1], "2018-11-02T06:00:00Z", "2018-11-04T00:00:00Z", "(b) E01 corotation (~42 $R_\\odot$)"),
        (axes[1, 0], "2020-09-26T06:00:00Z", "2020-09-28T12:00:00Z", "(c) E06 fast prograde (~22 $R_\\odot$)"),
        (axes[1, 1], "2024-12-23T11:00:00Z", "2024-12-25T11:00:00Z", "(d) E22 ultra-fast (~9.9 $R_\\odot$)"),
    ]
    ts = pd.to_datetime(df["t_ns"], utc=True)
    for ax, t0s, t1s, title in panels:
        m = (ts >= pd.Timestamp(t0s, tz="UTC")) & (ts <= pd.Timestamp(t1s, tz="UTC"))
        sub = df.loc[m].sort_values("t_ns")
        if len(sub) < 10:
            continue
        hr = (sub["t_ns"].values - sub["t_ns"].values[0]) / 3.6e12
        ve = np.where(np.isfinite(sub["vss24_dhr"].values), sub["vss24_dhr"].values, sub["vsc_dhr"].values)
        pe = np.where(np.isfinite(sub["phi_ss24_deg"].values), sub["phi_ss24_deg"].values, sub["phi_ss_c350_deg"].values)
        ax.plot(hr, np.log10(np.maximum(sub["z_parker"], 0) + 0.005), color="#1f77b4", lw=1.05, label=r"$\log_{10}(z_{\rm parker}+0.005)$")
        ax.set_ylabel(r"$\log_{10}(z_{\rm parker}+0.005)$", color="#1f77b4")
        ax.set_xlabel("Elapsed time [hr]")
        ax.set_ylim(-2.35, -0.05)
        ax.set_title(f"{title}: $v_{{\\rm med}}={np.nanmedian(ve):.2f}^\\circ$/hr, $\\Delta\\phi_{{\\rm ss}}={abs(pe[-1]-pe[0]):.1f}^\\circ$")
        ax.grid(alpha=0.25)
        ax2 = ax.twinx()
        ax2.plot(hr, ve, color="#d62728", ls=":", lw=1.1, alpha=0.75)
        ax2.set_ylabel(r"$v_{\rm ss}$ [°/hr]", color="#d62728", fontsize=8.5)
        ax2.tick_params(axis="y", colors="#d62728", labelsize=8)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_fig2(an, out_path):
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.5))
    meta = an["meta"]
    th_e = np.array(meta["th_edges"])
    dt_e = np.array(meta["dt_edges"])
    c2 = np.array([[np.nan if v is None else v for v in r] for r in an["c_2d_obs"]], dtype=float)
    thm = np.array([[np.nan if v is None else v for v in r] for r in an["th_2d_mean"]], dtype=float)
    dtm = np.array([[np.nan if v is None else v for v in r] for r in an["dt_2d_mean"]], dtype=float)

    ax = axes[0]
    TH, DT = np.meshgrid(th_e, dt_e, indexing="ij")
    im = ax.pcolormesh(TH, DT, c2, cmap="RdYlBu_r", vmin=-0.06, vmax=0.55, shading="flat")
    ax.set_xlim(0, 18.0)
    ax.set_ylim(0.33, 14.0)
    p = an["fits_2d"]["mixed_exp"]["params"]
    tg, dg = np.meshgrid(np.linspace(0.05, 18.0, 120), np.linspace(0.33, 14.0, 120), indexing="ij")
    cmix = p["A"] * np.exp(-tg / p["dth0"] - dg / p["tau0"]) + p["c0"]
    cs = ax.contour(tg, dg, cmix, levels=[0.05, 0.15, 0.25, 0.35], colors="k", linewidths=1.1)
    ax.clabel(cs, fmt="%.2f", fontsize=7.5)
    ax.set_xlabel(r"Source-surface separation $|\Delta\theta_{\rm ss}|$ [deg]")
    ax.set_ylabel(r"Time lag $\Delta t$ [hr]")
    ax.set_title(rf"(a) 2D $C(|\Delta\theta_{{\rm ss}}|,\Delta t)$ ($\sigma_{{\rm det}}=20$h, $R^2={an['fits_2d']['mixed_exp']['w_r2']:.3f}$)")
    cb = plt.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("Pearson correlation")

    ax = axes[1]
    dt_idx = [(1, "0.55–0.85 hr"), (3, "1.25–1.75 hr"), (5, "2.35–3.1 hr"), (7, "4.0–5.2 hr")]
    cols = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"]
    for (j, lbl), col in zip(dt_idx, cols):
        xv = thm[:, j]; yv = c2[:, j]
        ok = np.isfinite(xv) & np.isfinite(yv)
        if ok.sum() < 3:
            continue
        ax.plot(xv[ok], yv[ok], "o-", color=col, ms=4.5, lw=1.2, label=rf"$\Delta t={lbl}$")
    xg = np.linspace(0.2, 12.0, 60)
    ax.plot(xg, 0.42 * np.exp(-xg / 5.0), "k--", lw=1.2, alpha=0.65, label=r"Noiseless $\Delta\theta_0=5^\circ$ ref")
    ax.set_xlabel(r"Source-surface separation $|\Delta\theta_{\rm ss}|$ [deg]")
    ax.set_ylabel("Correlation $C$")
    ax.set_title(r"(b) Fixed-$\Delta t$ slices remain positive across $|\Delta\theta_{\rm ss}|$")
    ax.set_xlim(0, 14)
    ax.set_ylim(-0.08, 0.48)
    ax.legend(fontsize=7.3, frameon=True, loc="upper right")
    ax.grid(alpha=0.25)

    ax = axes[2]
    p2c = an["fits_2d"]["mixed_2comp"]["params"]
    th_idx = [(0, "0–0.25°"), (3, "0.85–1.3°"), (6, "2.7–3.8°"), (9, "7.0–9.5°")]
    for (i, lbl), col in zip(th_idx, cols):
        xv = dtm[i, :]; yv = c2[i, :]
        ok = np.isfinite(xv) & np.isfinite(yv)
        if ok.sum() < 3:
            continue
        ax.plot(xv[ok], yv[ok], "o", color=col, ms=4.5, label=rf"$|\Delta\theta|={lbl}$")
        thb = float(np.nanmedian(thm[i, ok]))
        dd = np.linspace(0.33, 14.0, 80)
        ax.plot(dd, p2c["Af"] * np.exp(-dd / p2c["tf"]) + p2c["Ap"] * np.exp(-thb / p2c["dth0"] - dd / p2c["tp"]) + p2c["c0"], "-", color=col, lw=1.1, alpha=0.75)
    ax.set_xlabel(r"Time lag $\Delta t$ [hr]")
    ax.set_ylabel("Correlation $C$")
    ax.set_title(rf"(c) Fixed-$|\Delta\theta|$ slices ($\tau_f={p2c['tf']*60:.0f}$m, $\tau_p={p2c['tp']:.1f}$h)")
    ax.set_xlim(0, 14)
    ax.set_ylim(-0.08, 0.56)
    ax.legend(fontsize=7.3, frameon=True, loc="upper right")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_fig3(an, syn, out_path):
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.4))

    # (a) 1-min ACF curves across v_ss = 0.08..4.06 deg/hr
    ax = axes[0, 0]
    a1 = an["acf_1min"]
    lags = np.array(a1["lags_min"])
    cmap = plt.cm.plasma(np.linspace(0.05, 0.90, len(a1["rows"])))
    for row, col in zip(a1["rows"], cmap):
        cv = np.array([np.nan if v is None else v for v in row["c_vals"]], dtype=float)
        ax.plot(lags, cv, "o-", color=col, ms=3.5, lw=1.35, label=rf"$v={row['v_mean']:.2f}^\circ$/h ($r={row['r_mean']:.0f}\,R_\odot$)")
    ax.set_xscale("log")
    ax.set_xlabel(r"Time lag $\Delta t$ [min]")
    ax.set_ylabel("1-min ACF $C(\\Delta t)$ (un-detrended)")
    ax.set_title(r"(a) 1-min ACF: invariant $0.08\to 1.3^\circ$/h; $r<15\,R_\odot$ amplitude drop")
    ax.legend(fontsize=6.8, frameon=True, loc="upper right")
    ax.grid(alpha=0.25, which="both")

    # (b) Ratio C(120m)/C(30m) & C(60m)/C(10m) vs v_ss
    ax = axes[0, 1]
    vs = np.array([r["v_mean"] for r in a1["rows"]])
    r120 = np.array([r["r120_30"] for r in a1["rows"]])
    r120_lo = np.array([r["r120_30_ci95"][0] for r in a1["rows"]])
    r120_hi = np.array([r["r120_30_ci95"][1] for r in a1["rows"]])
    r60 = np.array([r["r60_10"] for r in a1["rows"]])
    r60_lo = np.array([r["r60_10_ci95"][0] for r in a1["rows"]])
    r60_hi = np.array([r["r60_10_ci95"][1] for r in a1["rows"]])
    ax.errorbar(vs, r120, yerr=[r120 - r120_lo, r120_hi - r120], fmt="o-", color="#1f77b4", ms=5.5, capsize=3, label=r"$C(120{\rm m})/C(30{\rm m})$")
    ax.errorbar(vs, r60, yerr=[r60 - r60_lo, r60_hi - r60], fmt="s--", color="#ff7f0e", ms=5.0, capsize=3, label=r"$C(60{\rm m})/C(10{\rm m})$")
    vg = np.linspace(0.05, 4.5, 80)
    rf = a1["ratio_fit_120_30"]
    ax.plot(vg, np.exp(-1.5 * (rf["inv_tau0_hr"]["est"] + rf["inv_dth0_deg"]["est"] * vg)), ":", color="#1f77b4", lw=1.4,
            label=rf"Fit: $\tau_0={rf['tau0_est_hr']:.1f}$h, $\Delta\theta_0={rf['dth0_est_deg']:.1f}^\circ$ ($\geq {rf['dth0_ci95_lo_deg']:.1f}^\circ$)")
    ax.plot(vg, 0.51 * np.exp(-1.5 * vg / 5.0), "k--", lw=1.2, alpha=0.65, label=r"Noiseless $\Delta\theta_0=5^\circ$ ref")
    ax.set_xlabel(r"Source-surface scan speed $v_{\rm ss}$ [deg/hr]")
    ax.set_ylabel("ACF decay ratio (divides out wave noise)")
    ax.set_title(r"(b) Weak, non-significant slope at $v_{\rm ss}>2^\circ$/h ($r<15\,R_\odot$)")
    ax.set_ylim(0.05, 0.85)
    ax.legend(fontsize=7.2, frameon=True, loc="lower left")
    ax.grid(alpha=0.25)

    # (c) 48-hr PSD f*P(f)
    ax = axes[1, 0]
    psd = an["psd_48hr"]
    cmap2 = plt.cm.viridis(np.linspace(0.05, 0.90, len(psd)))
    for row, col in zip(psd, cmap2):
        per = 1.0 / np.array(row["freqs_cph"])
        fPn = np.array(row["fP_norm"])
        ax.plot(per, fPn, "o-", color=col, ms=3.2, lw=1.35,
                label=rf"$v={row['v_med']:.2f}^\circ$/h: slope ${row['slope']:+.2f}$, bump ${row['bump_ratio_3_8h']:.2f}$")
    ax.set_xscale("log")
    ax.set_xlabel(r"Period $T = 1/f$ [hr]")
    ax.set_ylabel(r"Normalized $f\,P(f)$")
    ax.set_title(r"(c) 48-hr PSD: scale-free $f^{-0.9}$ continuum (no $v_{\rm ss}/5^\circ$ bump)")
    ax.legend(fontsize=6.9, frameon=True, loc="upper right")
    ax.grid(alpha=0.25, which="both")

    # (d) Discrete patches: explicitly overlaid with noisy static 5 deg control (Review Point 2!)
    ax = axes[1, 1]
    bins = an["discrete"]["zthr_0.50"]["bins"]
    vb = np.array([b["v_med"] for b in bins])
    dur = np.array([b["dur_med_hr"] for b in bins])
    fwhm = np.array([b["fwhm_med_hr"] for b in bins])
    cad = np.array([b["cad_med_hr"] for b in bins])
    dth = np.array([b["dth_med_deg"] for b in bins])
    ax.plot(vb, cad, "^-", color="#d62728", ms=6.2, lw=1.5, label=r"Obs cadence [hr] (med 5.2 h)")
    ax.plot(vb, dur, "o-", color="#1f77b4", ms=5.8, lw=1.4, label=r"Obs duration [hr] (med 1.33 h)")
    ax.plot(vb, fwhm, "s--", color="#2ca02c", ms=5.2, lw=1.3, label=r"Obs FWHM [hr] (med 1.17 h)")
    ax.plot(vb, dth, "D:", color="#9467bd", ms=5.6, lw=1.5, label=r"Obs mapped $\Delta\theta$ [deg] ($0.11\to 3.7^\circ$)")
    if syn and "discrete_controls" in syn:
        dc = {r["scenario"]: r for r in syn["discrete_controls"]}
        if "sp5_jit3_n50" in dc:
            r5 = dc["sp5_jit3_n50"]["det12"]
            ax.plot(vb, r5["by_vss_cad_med"], "^--", color="#555555", ms=4.2, lw=1.1, alpha=0.85,
                    label=rf"Static $5^\circ$+3°jit+50%n cad ({r5['cad_hr']['med']:.1f}h)")
            ax.plot(vb, r5["by_vss_dur_med"], "o--", color="#555555", ms=4.2, lw=1.1, alpha=0.85,
                    label=rf"Static $5^\circ$+3°jit+50%n dur ({r5['dur_hr']['med']:.2f}h)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Patch median scan speed $v_{\rm ss}$ [deg/hr]")
    ax.set_ylabel("Timescale [hr] or angular width [deg]")
    ax.set_title(rf"(d) Filtered patches ($z_{{th}}=0.5\sigma$, $N={an['discrete']['zthr_0.50']['n_total']}$): matched by noisy static $5^\circ$")
    ax.legend(fontsize=6.5, frameon=True, loc="lower right", ncol=1)
    ax.grid(alpha=0.25, which="both")

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_fig4(an, out_path):
    sens = an["sensitivity"]
    keys = [
        ("ind_lz_pk_eps4", "log(z_pk+1e-4)"),
        ("ind_z_pk_linear", "z_parker (linear)"),
        ("ind_ldB_parker", "log(|dB|/B+0.05)"),
        ("ind_lz_mode24_rn", "log(z_mode24)"),
        ("ind_z_mode24_rn", "z_mode24 (linear)"),
        ("ind_sb_frac_025", "SB duty (z>0.25)"),
        ("ind_sb_frac_05", "SB duty (z>0.50)"),
        ("ind_z_radial", "log(z_radial)"),
        ("sm_20min", "smooth 20 min"),
        ("sm_30min", "smooth 30 min"),
        ("det_10hr", "detrend σ=10 h"),
        ("det_40hr", "detrend σ=40 h"),
        ("det_none_rad_only", "no time detrend"),
        ("dt_min_1.0hr", "lag >= 1.0 h"),
        ("dt_min_2.0hr", "lag >= 2.0 h"),
        ("hcs_3h", "HCS buffer ±3 h"),
        ("hcs_12h", "HCS buffer ±12 h"),
        ("vr_near_only", "VR_near only (r>=17 Rs)"),
        ("ball_Vbg12", "ballistic Vbg 12 h"),
        ("ball_const350", "ballistic V=350 km/s"),
        ("ball_parker_acc", "Parker-accel V(r)"),
        ("pure_orbital_sc", "pure orbital φ_sc"),
        ("r_lt_18Rs", "r < 18 Rs"),
        ("r_18_35Rs", "18 <= r < 35 Rs"),
        ("r_ge_35Rs", "r >= 35 Rs"),
        ("epoch_E01_E12_min", "E01–E12 (min/rise)"),
        ("epoch_E13_E28_max", "E13–E28 (max)"),
        ("leg_inbound", "inbound leg"),
        ("leg_outbound", "outbound leg"),
        ("leg_prograde", "prograde (>0.25°/h)"),
        ("leg_retrograde", "retrograde (<-0.1°/h)"),
        ("plasma_VR_microstream", "V_R microstreams"),
        ("plasma_np", "n_p density"),
        ("plasma_dBmag_rel", "d|B|/|B|"),
    ]
    bc = an["boot_conv"]["B_2000"]
    rows = [("BASELINE log(z_pk+0.005)", an["fits_2d"]["mixed_exp"]["params"]["dth0"], an["fits_2d"]["mixed_exp"]["params"]["tau0"], bc["dth0"], bc["tau0"])]
    for k, lbl in keys:
        if k not in sens:
            continue
        p = sens[k]["mixed_exp"]; bt = sens[k]["boot"]
        rows.append((lbl, p["dth0"], p["tau0"], bt["dth0"] if bt else None, bt["tau0"] if bt else None))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 9.5), sharey=True)
    y = np.arange(len(rows))[::-1]
    for yi, (lbl, d, t, bd, bt) in zip(y, rows):
        col = "#d62728" if lbl.startswith("BASELINE") else ("#2ca02c" if ("micro" in lbl or "density" in lbl or "d|B|" in lbl) else "#1f77b4")
        ax1.plot(min(d, 45), yi, "o", color=col, ms=5.0)
        ax2.plot(min(t, 12), yi, "s", color=col, ms=5.0)
        if bd is not None:
            ax1.plot([min(bd["ci95_lo"], 45), min(bd["ci95_hi"], 45)], [yi, yi], "-", color=col, lw=1.3, alpha=0.8)
        if bt is not None:
            ax2.plot([min(bt["ci95_lo"], 12), min(bt["ci95_hi"], 12)], [yi, yi], "-", color=col, lw=1.3, alpha=0.8)
        if d > 45:
            ax1.text(44.2, yi, f"{d:.0f}→", ha="right", va="center", fontsize=6.6, color=col)
    ax1.axvline(rows[0][1], color="#d62728", ls="--", lw=1, alpha=0.6)
    ax2.axvline(rows[0][2], color="#d62728", ls="--", lw=1, alpha=0.6)
    ax1.axvspan(2.0, 5.0, color="gold", alpha=0.16, label="Supergranule 2–5°")
    ax2.axvspan(1.5, 3.0, color="gold", alpha=0.16, label="ACF τ₀ 1.5–3.0 h")
    ax1.set_yticks(y); ax1.set_yticklabels([r[0] for r in rows], fontsize=8.0)
    ax1.set_xlim(0, 46); ax2.set_xlim(0, 12.2)
    ax1.set_xlabel(r"Spatial scale $\Delta\theta_0$ [deg] (cap 45)")
    ax2.set_xlabel(r"Temporal scale $\tau_0$ [hr] (cap 12)")
    ax1.set_title(r"(a) $\Delta\theta_0$ across 35 specifications ($\sigma_{\rm det}=20$ h)")
    ax2.set_title(r"(b) $\tau_0$ across 35 specifications ($\sigma_{\rm det}=20$ h)")
    ax1.legend(loc="lower right", fontsize=8); ax2.legend(loc="lower right", fontsize=8)
    ax1.grid(alpha=0.2, axis="x"); ax2.grid(alpha=0.2, axis="x")
    plt.tight_layout(); plt.savefig(out_path, bbox_inches="tight"); plt.close(fig)


def make_fig5(an, syn, mix, out_path):
    """4-panel diagnostic figure answering Review Round 1 & Round 2."""
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.0))
    acfs = {r["scenario"]: r for r in syn["acf_controls"]}
    mix_ref = {}
    if mix is not None:
        for c in mix["cells"]:
            if c["grid"] == "tau_sweep" and abs(c["tau_tm_hr"] - 2.5) < 1e-6:
                mix_ref[int(round(c["f_stat_total"] * 100))] = c
    uc = an["undetrended_corotation"]
    d20 = uc["det_comparison"]["det20"]
    dN = uc["det_comparison"]["detNone"]

    grp_style = {
        "baseline":          ("#7f7f7f", "o", "Noiseless / pure baselines"),
        "single_err":        ("#bcbd22", "s", "Single-error static controls"),
        "combined_static":   ("#1f77b4", "^", "Combined static 3–10° (jit/V50 + 0.4h noise)"),
        "combined_ampmatch": ("#17becf", "D", "Combined static (amp-matched + emp ΔV)"),
        "adv_monotonic":     ("#2ca02c", "v", "Alt monotonic static (Gauss/2D/k^-0.9)"),
        "adv_extreme":       ("#ff7f0e", "P", "Extreme error / τ_n=0.8h static"),
        "adv_bandpass":      ("#9467bd", "X", "Bandpass oscillatory static (λ=10°)"),
        "mixture_bound":     ("#e377c2", "h", "Mixture f_stat + τ=2.5h"),
    }

    # --- Panel (a): Why det20 R2_t and tau0 do NOT cleanly separate combined static controls ---
    ax = axes[0, 0]
    seen = set()
    plot_a = [
        "pure_spatial_5deg", "pure_sp5_phiJit3.0", "pure_sp5_ballV50", "pure_sp5_SBnoise035",
        "comb_sp3_jit2_n45", "comb_sp5_jit2_n45", "comb_sp5_jit3_n50", "comb_sp10_jit3_n50",
        "comb_sp3_V50_n45", "comb_sp5_V50_n50", "comb_sp10_V50_n50",
        "comb_sp5_jit3_ar40_w25", "comb_sp5_V50_ar40_w25", "comb_sp5_empDV_ar40_w25",
        "adv_exp5_j3_ar50_tau0.8", "adv_bp10_j3_T12_ar30w25",
        "mix_fstat00_tm2.5", "mix_fstat10_tm2.5", "pure_temporal_1.6hr",
    ]
    short_lbl = {
        "pure_spatial_5deg": "sp5 clean",
        "pure_sp5_phiJit3.0": "sp5+3°jit",
        "pure_sp5_ballV50": "sp5+V50",
        "pure_sp5_SBnoise035": "sp5+n35",
        "comb_sp3_jit2_n45": "sp3+2°+n45",
        "comb_sp5_jit2_n45": "sp5+2°+n45",
        "comb_sp5_jit3_n50": "sp5+3°+n50",
        "comb_sp10_jit3_n50": "sp10+3°+n50",
        "comb_sp3_V50_n45": "sp3+V50+n45",
        "comb_sp5_V50_n50": "sp5+V50+n50",
        "comb_sp10_V50_n50": "sp10+V50+n50",
        "comb_sp5_jit3_ar40_w25": "sp5+3°+n40w25",
        "comb_sp5_V50_ar40_w25": "sp5+V50+n40w25",
        "comb_sp3_jit3_ar40_w20": "sp3+3°+n40w20",
        "comb_sp5_empDV_ar40_w25": "sp5+empΔV",
        "adv_exp5_j3_ar50_tau0.8": "sp5+3°+τ0.8h",
        "adv_bp10_j3_T12_ar30w25": "bp10+3°T12",
        "adv_bp10_j3_T6_ar35w25": "bp10+3°T6",
        "adv_bp10_relu2_j3_T12": "bp10 relu2",
        "adv_gau5_jit3_ar40_w25": "gauss5+3°",
        "adv_2D_sp5_jit3_ar40_w20": "2D sp5+3°",
        "adv_2D_sp3_jit3_ar40_w20": "2D sp3+3°",
        "adv_pl09_jit3_ar35_w25": "k^-0.9+3°",
        "adv_exp5_jit6_T6_ar35w25": "sp5+6°jit",
        "adv_exp5_jit10_T18_a35w25": "sp5+10°T18",
        "adv_exp5_V100_T4_a35w25": "sp5+V100T4",
        "mix_fstat00_tm2.5": "f_st=0%",
        "mix_fstat10_tm2.5": "f_st=10%",
        "mix_fstat15_tm2.5": "f_st=15%",
        "mix_fstat20_tm2.5": "f_st=20%",
        "mix_fstat30_tm2.5": "f_st=30%",
        "pure_temporal_1.6hr": "pure tm 1.6h",
    }
    for nm in plot_a:
        if nm not in acfs:
            continue
        r = acfs[nm]
        col, mk, glbl = grp_style[r["group"]]
        lbl = glbl if r["group"] not in seen else None
        seen.add(r["group"])
        x, y = r["r2_t_20"]["med"], min(r["tau0_20"]["med"], 15.0)
        ax.plot(x, y, mk, color=col, ms=6.8, alpha=0.9, label=lbl)
        if nm in ("comb_sp5_jit3_n50", "comb_sp3_V50_n45", "adv_exp5_j3_ar50_tau0.8", "pure_sp5_phiJit3.0", "pure_sp5_ballV50", "mix_fstat10_tm2.5"):
            off_a = {
                "comb_sp5_jit3_n50": (4, -9),
                "comb_sp3_V50_n45": (-18, -12),
                "adv_exp5_j3_ar50_tau0.8": (4, 3),
                "pure_sp5_phiJit3.0": (4, 2),
                "pure_sp5_ballV50": (4, 2),
                "mix_fstat10_tm2.5": (-6, 6),
            }.get(nm, (4, 3))
            ax.annotate(short_lbl.get(nm, nm), (x, y), xytext=off_a, textcoords="offset points", fontsize=6.4)
    obs_r2t20 = d20["fits"]["temporal_exp"]["w_r2"]
    obs_t20 = d20["fits"]["mixed_exp"]["params"]["tau0"]
    ci_r2 = d20["boot_ci95"]["r2_t"]
    ci_t20 = an["boot_conv"]["B_2000"]["tau0"]
    ax.errorbar([obs_r2t20], [obs_t20],
                xerr=[[max(obs_r2t20 - ci_r2["ci95_lo"], 0)], [max(ci_r2["ci95_hi"] - obs_r2t20, 0)]],
                yerr=[[obs_t20 - ci_t20["ci95_lo"]], [ci_t20["ci95_hi"] - obs_t20]],
                fmt="*", color="#d62728", ms=14, capsize=3.5, zorder=10, label="Obs PSP E01–E28 (95% CI)")
    ax.set_yscale("log")
    ax.set_xlim(0.73, 0.99); ax.set_ylim(0.8, 18.0)
    ax.set_xlabel(r"Time-only fit $R^2_{\rm temporal}$ ($\sigma_{\rm det}=20$ h)")
    ax.set_ylabel(r"Recovered $\tau_0$ [hr] ($\sigma_{\rm det}=20$ h)")
    ax.set_title(r"(a) Detrended ($\sigma_{\rm det}=20$ h): combined static controls overlap data")
    ax.legend(fontsize=6.3, loc="upper left", frameon=True)
    ax.grid(alpha=0.25, which="both")

    # --- Panel (b): Un-detrended Bochner Pincer (R_lo/me vs C_far) ---
    ax = axes[0, 1]
    ax.axvspan(0.45, 0.90, color="#ffe6e6", alpha=0.45, label=r"1D monotonic Bochner bound ($\geq 0.45$)")
    ax.axhline(0.0, color="k", ls="--", lw=1.0, alpha=0.65)
    seen2 = set()
    plot_b = [
        "comb_sp3_jit2_n45", "comb_sp5_jit2_n45", "comb_sp5_jit3_n50", "comb_sp10_jit3_n50",
        "comb_sp3_V50_n45", "comb_sp5_V50_n50", "comb_sp10_V50_n50",
        "comb_sp5_jit3_ar40_w25", "comb_sp5_V50_ar40_w25", "comb_sp3_jit3_ar40_w20", "comb_sp5_empDV_ar40_w25",
        "adv_gau5_jit3_ar40_w25", "adv_2D_sp5_jit3_ar40_w20", "adv_2D_sp3_jit3_ar40_w20", "adv_pl09_jit3_ar35_w25",
        "adv_exp5_jit6_T6_ar35w25", "adv_exp5_jit10_T18_a35w25", "adv_exp5_V100_T4_a35w25", "adv_exp5_j3_ar50_tau0.8",
        "adv_bp10_j3_T6_ar35w25", "adv_bp10_j3_T12_ar30w25", "adv_bp10_relu2_j3_T12",
    ]
    ann_b = {
        "comb_sp5_jit3_n50": (-34, 6), "comb_sp5_V50_n50": (6, -10), "comb_sp3_jit3_ar40_w20": (5, -10),
        "comb_sp5_empDV_ar40_w25": (-36, 7), "adv_2D_sp3_jit3_ar40_w20": (-16, -11), "adv_exp5_jit10_T18_a35w25": (5, 7),
        "adv_exp5_j3_ar50_tau0.8": (-44, -10), "adv_bp10_j3_T12_ar30w25": (5, -2), "adv_bp10_relu2_j3_T12": (5, 3),
    }
    for nm in plot_b:
        if nm not in acfs:
            continue
        r = acfs[nm]
        col, mk, glbl = grp_style[r["group"]]
        lbl = glbl if r["group"] not in seen2 else None
        seen2.add(r["group"])
        x, y = r["r_lo_me_N"]["med"], r["c_far_N"]["med"]
        ax.plot(x, y, mk, color=col, ms=6.8, alpha=0.9, label=lbl)
        if nm in ann_b:
            ax.annotate(short_lbl.get(nm, nm), (x, y), xytext=ann_b[nm], textcoords="offset points", fontsize=6.3)
    # Plot N=40 mixture progression from mixture_sensitivity_results.json (monotonic!)
    if mix_ref:
        col, mk, glbl = grp_style["mixture_bound"]
        fs_plot = [0, 10, 20, 30, 45]
        mx = [mix_ref[f]["r_lo_me"]["med"] for f in fs_plot if f in mix_ref]
        my = [mix_ref[f]["c_far"]["med"] for f in fs_plot if f in mix_ref]
        ax.plot(mx, my, "-", color=col, lw=1.0, alpha=0.55)
        ax.plot(mx, my, mk, color=col, ms=7.0, alpha=0.95, label=r"Mixture $f_{\rm stat}$ (0–45%, $N=40$) + $\tau=2.5$h")
        mix_ann = {0: (5, -9), 10: (-26, 7), 20: (-12, 8), 30: (-14, 10), 45: (-18, 8)}
        for f in fs_plot:
            if f in mix_ref:
                ax.annotate(f"f={f}%", (mix_ref[f]["r_lo_me"]["med"], mix_ref[f]["c_far"]["med"]),
                            xytext=mix_ann[f], textcoords="offset points", fontsize=6.2, color="#a03078")
    else:
        for nm in ("mix_fstat00_tm2.5", "mix_fstat10_tm2.5", "mix_fstat15_tm2.5", "mix_fstat20_tm2.5", "mix_fstat30_tm2.5"):
            if nm not in acfs:
                continue
            r = acfs[nm]
            col, mk, glbl = grp_style[r["group"]]
            lbl = glbl if r["group"] not in seen2 else None
            seen2.add(r["group"])
            ax.plot(r["r_lo_me_N"]["med"], r["c_far_N"]["med"], mk, color=col, ms=6.8, alpha=0.9, label=lbl)
    obs_rlm = dN["bands"]["r_lo_me"]
    obs_cfar = dN["bands"]["c_far"]
    ci_rlm = dN["boot_ci95"]["r_lo_me"]
    ci_cfar = dN["boot_ci95"]["c_far"]
    ax.errorbar([obs_rlm], [obs_cfar],
                xerr=[[obs_rlm - ci_rlm["ci95_lo"]], [ci_rlm["ci95_hi"] - obs_rlm]],
                yerr=[[obs_cfar - ci_cfar["ci95_lo"]], [ci_cfar["ci95_hi"] - obs_cfar]],
                fmt="*", color="#d62728", ms=15, capsize=3.5, zorder=10, label="Obs PSP E01–E28 (95% CI)")
    ax.set_xlim(-0.04, 0.86); ax.set_ylim(-0.16, 0.36)
    ax.set_xlabel(r"Un-detrended persistence $R_{\rm lo/me} = C_{6.7-14{\rm h}} / C_{1.25-3.1{\rm h}}$ ($|\Delta\theta|<1.3^\circ$)")
    ax.set_ylabel(r"Mid-separation $C_{\rm far}$ ($|\Delta\theta|\in[3.8,7^\circ]$, $\Delta t=1.25$–$3.1$ h)")
    ax.set_title(r"(b) Un-detrended Bochner pincer: $0\%$ overlap ($\leq 6^\circ$ jit / $\leq 100$ km/s / bp)")
    ax.legend(fontsize=6.0, loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # --- Panel (c): Same-longitude revisit decay out to 54 hr + static-fraction bound ---
    ax = axes[1, 0]
    rev = uc["revisit_encsub"]
    rev_no = uc["revisit_nosub"]
    t_mid = np.array([r["dt_mid_hr"] for r in rev])
    c_obs = np.array([r["c_near"] for r in rev])
    c_lo = np.array([r["c_near_ci95"][0] for r in rev])
    c_hi = np.array([r["c_near_ci95"][1] for r in rev])
    ax.errorbar(t_mid, c_obs, yerr=[c_obs - c_lo, c_hi - c_obs], fmt="*-", color="#d62728", ms=10, lw=2.0, capsize=3.5, zorder=10,
                label=r"Obs PSP ($|\Delta\theta|<1.5^\circ$, enc-mean, 95% CI)")
    ax.plot(t_mid, [r["c_near"] for r in rev_no], "o:", color="#d62728", ms=4.0, lw=1.0, alpha=0.6, label="Obs PSP (no enc-mean sub)")

    curve_specs = [
        ("comb_sp5_jit3_ar40_w25", "#1f77b4", "--", r"Static $5^\circ$+3°jit+n40w25"),
        ("comb_sp5_V50_ar40_w25",  "#17becf", "-.", r"Static $5^\circ$+V50+n40w25"),
        ("comb_sp3_jit3_ar40_w20", "#2ca02c", ":",  r"Static $3^\circ$+3°jit+n40w20"),
        ("mix_fstat10_tm2.5",      "#e377c2", "-",  r"Mix $f_{\rm stat}=10\%$ (22% meso) + $\tau=2.5$h"),
        ("mix_fstat20_tm2.5",      "#9467bd", "--", r"Mix $f_{\rm stat}=20\%$ (44% meso) + $\tau=2.5$h"),
    ]
    for nm, col, ls, lbl in curve_specs:
        if nm in acfs and "revisit_curve_near_med" in acfs[nm]:
            ym = np.array(acfs[nm]["revisit_curve_near_med"])
            yiqr = np.array(acfs[nm]["revisit_curve_near_iqr"])
            ax.plot(t_mid, ym, ls=ls, color=col, lw=1.5, label=lbl)
            if nm in ("comb_sp5_jit3_ar40_w25", "mix_fstat10_tm2.5"):
                ax.fill_between(t_mid, yiqr[:, 0], yiqr[:, 1], color=col, alpha=0.14)
    if 30 in mix_ref:
        r30 = mix_ref[30]["c_rev_14_28"]
        ax.errorbar([t_mid[5] * 1.07], [r30["med"]],
                    yerr=[[r30["med"] - r30["iqr"][0]], [r30["iqr"][1] - r30["med"]]],
                    fmt="D", color="#ff7f0e", ms=6.2, capsize=3.0, zorder=9,
                    label=rf"Mix $f_{{\rm stat}}=30\%$ (67% meso, $N=40$, 14–28h: {r30['med']:+.2f})")
    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.set_xscale("log")
    ax.set_xlabel(r"Time lag $\Delta t$ [hr] (same-longitude revisits, $|\Delta\theta_{\rm ss}|<1.5^\circ$)")
    ax.set_ylabel("Un-detrended Pearson correlation $C$")
    ax.set_title(r"(c) Same-longitude revisits decay to $0$ by 14–28 h (vs static controls & mixtures)")
    ax.set_ylim(-0.10, 0.52)
    ax.legend(fontsize=6.5, loc="upper right", frameon=True)
    ax.grid(alpha=0.25, which="both")

    # --- Panel (d): Discrete-patch controls vs scan speed (Review Point 2) ---
    ax = axes[1, 1]
    bins = an["discrete"]["zthr_0.50"]["bins"]
    vb = np.array([b["v_med"] for b in bins])
    ax.plot(vb, [b["cad_med_hr"] for b in bins], "^-", color="#d62728", ms=6.5, lw=1.8, label="Obs cadence (med 5.2 h)")
    ax.plot(vb, [b["dur_med_hr"] for b in bins], "o-", color="#d62728", ms=6.0, lw=1.8, label="Obs duration (med 1.33 h)")
    dc = {r["scenario"]: r for r in syn["discrete_controls"]}
    for nm, col, ls, short in [
        ("sp5_clean",    "#2ca02c", "--", r"Static $5^\circ$ noiseless"),
        ("sp5_jit3_n50", "#1f77b4", "-.", r"Static $5^\circ$+3°jit+50%n"),
        ("sp5_V50_n50",  "#17becf", ":",  r"Static $5^\circ$+V50+50%n"),
    ]:
        if nm in dc:
            r12 = dc[nm]["det12"]
            ax.plot(vb, r12["by_vss_cad_med"], "^", ls=ls, color=col, ms=4.8, lw=1.35, label=f"{short} cad ({r12['cad_hr']['med']:.1f}h)")
            ax.plot(vb, r12["by_vss_dur_med"], "o", ls=ls, color=col, ms=4.5, lw=1.35, label=f"{short} dur ({r12['dur_hr']['med']:.2f}h)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Patch median scan speed $v_{\rm ss}$ [deg/hr]")
    ax.set_ylabel("Median cadence or duration [hr]")
    ax.set_title(r"(d) Discrete patches ($N_{\rm real}=12$): noisy static $5^\circ$ matches data")
    ax.set_ylim(0.55, 16.0)
    ax.legend(fontsize=6.1, loc="lower left", frameon=True, ncol=2)
    ax.grid(alpha=0.25, which="both")

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_fig6(extra, out_path):
    """3-panel figure: exact analytic Static+OU profile fit & paired turnaround revisits."""
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.6))

    # (a) Exact analytic Static(3-10 deg) + OU Jitter + Short-Lag Noise profile on detNone 2D ACF
    ax = axes[0]
    anp = extra["analytic_static_ou_profile"]
    sigs = [r["sig_cap_deg"] for r in anp["profile_physical_c0"]]
    r2_phys = [r["w_r2"] for r in anp["profile_physical_c0"]]
    r2_free = [r["w_r2"] for r in anp["profile_free_c0"]]
    ax.plot(sigs, r2_phys, "o-", color="#1f77b4", lw=1.8, ms=6.0, label=r"Static+OU (exp, physical $c_0\geq -0.03$)")
    ax.plot(sigs, r2_free, "s--", color="#ff7f0e", lw=1.5, ms=5.5, label=r"Static+OU (exp, unconstrained $c_0$)")
    gau_pts = [r for r in anp["profile_extra_variants"] if r["kernel"] == "gauss"]
    if gau_pts:
        ax.plot([r["sig_cap_deg"] for r in gau_pts], [r["w_r2"] for r in gau_pts], "^", color="#2ca02c", ms=7.0, label=r"Static+OU (Gaussian, phys. $c_0$)")
    r2_t2 = anp["ref_temporal_2comp"]["w_r2"]
    r2_m2 = anp["ref_mixed_2comp"]["w_r2"]
    ax.axhline(r2_m2, color="#d62728", ls="-", lw=1.6, label=rf"Mixed 2-comp ($R^2={r2_m2:.3f}$)")
    ax.axhline(r2_t2, color="#d62728", ls=":", lw=1.5, label=rf"Temporal 2-comp ($R^2={r2_t2:.3f}$)")
    ax.axvspan(1.5, 3.0, color="gold", alpha=0.18, label=r"Modest jitter ($1.5$–$3^\circ$)")
    syn_s = anp["synthetic_sanity_sp5_jit3_ar40_w25"]
    ax.text(0.03, 0.04,
            f"Sanity check on synth. static $5^\\circ$+3°jit:\n"
            f"Static+OU $R^2={syn_s['r2_so']:.3f}$ vs Temp.2c ${syn_s['r2_t2']:.3f}$",
            transform=ax.transAxes, fontsize=6.7, bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="#cccccc"))
    ax.set_xscale("log")
    ax.set_xlim(1.3, 60.0); ax.set_ylim(0.71, 0.94)
    ax.set_xlabel(r"Max allowed longitude jitter $\sigma_\phi$ [deg]")
    ax.set_ylabel(r"Weighted $R^2$ on un-detrended 2D ACF")
    ax.set_title(r"(a) Optimally tuned Static+OU profile fit ($\Delta\theta_0\in[3,10^\circ]$)")
    ax.legend(fontsize=6.5, loc="upper left", frameon=True)
    ax.grid(alpha=0.25, which="both")

    # (b) Paired opposite-leg corotation-turnaround revisits (identical (t1, t2) pairs)
    ax = axes[1]
    pt = extra["paired_turnarounds"]["series"]
    x_idx = np.arange(4)
    x_lbl = ["3–8 h\n(4.6k)", "8–16 h\n(14.7k)", "16–32 h\n(27.7k)", "32–60 h\n(9.9k)"]
    series_cfg = [
        ("r2np_rn",  "#2ca02c", "s-",  r"Rad-norm $r^2 n_p$ (stream density)"),
        ("vr_rn",    "#1f77b4", "o-",  r"Rad-norm $V_R$ (solar wind speed)"),
        ("tp_rn",    "#ff7f0e", "^--", r"Rad-norm $T_p$ (proton temp.)"),
        ("lz_pk_rn", "#d62728", "*-",  r"$\log_{10}(z_{\rm parker}+0.005)$ (SB patches)"),
    ]
    for k, (key, col, fmt, lbl) in enumerate(series_cfg):
        rows = pt[key]["by_lag"]
        yv = np.array([r["r"] for r in rows])
        ylo = np.array([r["ci95"][0] for r in rows])
        yhi = np.array([r["ci95"][1] for r in rows])
        ms = 10.5 if key == "lz_pk_rn" else 5.8
        lw = 2.1 if key == "lz_pk_rn" else 1.4
        dx = (k - 1.5) * 0.06
        ax.errorbar(x_idx + dx, yv, yerr=[yv - ylo, yhi - yv], fmt=fmt, color=col, ms=ms, lw=lw, capsize=3.0, label=lbl)
    if "synthetic_turnaround_and_radial" in extra:
        st_map = {r["scenario"]: r for r in extra["synthetic_turnaround_and_radial"]}
        if "comb_sp5_jit3_ar40_w25" in st_map:
            r5 = st_map["comb_sp5_jit3_ar40_w25"]
            ax.errorbar([2.24], [r5["turn_16_32h_med"]],
                        yerr=[[r5["turn_16_32h_med"] - r5["turn_16_32h_iqr"][0]], [r5["turn_16_32h_iqr"][1] - r5["turn_16_32h_med"]]],
                        fmt="D", color="#555555", ms=6.0, capsize=2.8,
                        label=rf"Synth. static $5^\circ$+3°jit ({r5['turn_16_32h_med']:+.2f})")
        if "comb_sp5_empDV_ar40_w25" in st_map:
            re = st_map["comb_sp5_empDV_ar40_w25"]
            ax.errorbar([2.36], [re["turn_16_32h_med"]],
                        yerr=[[re["turn_16_32h_med"] - re["turn_16_32h_iqr"][0]], [re["turn_16_32h_iqr"][1] - re["turn_16_32h_med"]]],
                        fmt="P", color="#7f7f7f", ms=6.2, capsize=2.8,
                        label=rf"Synth. static $5^\circ$+emp$\Delta V$ ({re['turn_16_32h_med']:+.2f})")
    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.set_xticks(x_idx); ax.set_xticklabels(x_lbl, fontsize=8.4)
    ax.set_ylim(-0.26, 1.00)
    ax.set_xlabel("Turnaround revisit lag (paired pair count)")
    ax.set_ylabel("Un-detrended correlation $r$ (95% CI)")
    ax.set_title(r"(b) Paired opposite-leg revisits ($|\Delta\theta|<1.5^\circ$)")
    ax.legend(fontsize=6.8, loc="upper right", frameon=True)
    ax.grid(alpha=0.25)

    # (c) 16-32 hr longitude-offset shift scan across turnarounds
    ax = axes[2]
    for key, col, fmt, lbl in series_cfg:
        rows = pt[key]["shift_16_32h"]
        xv = np.array([r["dphi_deg"] for r in rows])
        yv = np.array([np.nan if r["r"] is None else r["r"] for r in rows])
        ylo = np.array([np.nan if r["ci95"][0] is None else r["ci95"][0] for r in rows])
        yhi = np.array([np.nan if r["ci95"][1] is None else r["ci95"][1] for r in rows])
        ms = 10.0 if key == "lz_pk_rn" else 5.5
        lw = 2.0 if key == "lz_pk_rn" else 1.35
        ax.errorbar(xv, yv, yerr=[yv - ylo, yhi - yv], fmt=fmt, color=col, ms=ms, lw=lw, capsize=2.8, alpha=0.92, label=lbl)
    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.axvline(0.0, color="k", ls=":", lw=0.9, alpha=0.5)
    ax.set_xlim(-7.0, 7.0); ax.set_ylim(-0.42, 1.16)
    ax.set_xlabel(r"Longitude offset $\cos(\mathrm{lat})\,\Delta\phi_{\rm ss}$ [deg] ($\Delta t=16$–$32$ h)")
    ax.set_ylabel("Un-detrended correlation $r$ (95% CI)")
    ax.set_title(r"(c) Shift scan at 16–32 h: no hidden shifted SB peak")
    ax.legend(fontsize=6.4, loc="upper center", ncol=2, frameon=True)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_fig7(mix, extra, prof_loeo, out_path):
    """4-panel mixture-sensitivity diagnostic addressing Review Round 2 Point 1."""
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.2))
    cells = mix["cells"]

    def add_meso_top_axis(ax, f_meso=0.45):
        ax_top = ax.twiny()
        ax_top.set_xlim(ax.get_xlim()[0] / f_meso, ax.get_xlim()[1] / f_meso)
        ax_top.set_xlabel("Share of non-short-lag (>1 h) signal $f_{\\rm stat} / 0.45$ [%]", fontsize=8.8)
        ax_top.tick_params(axis="x", labelsize=8.4)
        return ax_top

    # (a) Pass rates across tau_tm = 1.5, 2.5, 3.5 hr (reference 5 deg + 3 deg jitter, N=40)
    ax = axes[0, 0]
    tau_cfg = [
        (1.5, "#ff7f0e", "s", r"$\tau_{\rm tm}=1.5$ h"),
        (2.5, "#1f77b4", "o", r"$\tau_{\rm tm}=2.5$ h (ref)"),
        (3.5, "#2ca02c", "^", r"$\tau_{\rm tm}=3.5$ h"),
    ]
    for tau, col, mk, lbl in tau_cfg:
        sub = sorted([c for c in cells if c["grid"] == "tau_sweep" and abs(c["tau_tm_hr"] - tau) < 1e-6],
                     key=lambda r: r["f_stat_total"])
        xs = [100.0 * r["f_stat_total"] for r in sub]
        p2 = [100.0 * r["rate_2way"] for r in sub]
        p3 = [100.0 * r["rate_3way"] for r in sub]
        po = [100.0 * r["rate_oos"] for r in sub]
        ax.plot(xs, p2, f"{mk}-", color=col, lw=1.7, ms=5.4, label=f"{lbl} (2-way)")
        ax.plot(xs, p3, f"{mk}--", color=col, lw=1.3, ms=4.5, alpha=0.85, label=f"{lbl} (3-way)")
        if abs(tau - 2.5) < 1e-6:
            ax.plot(xs, po, "D:", color="#d62728", lw=1.5, ms=4.8, label=r"$\tau_{\rm tm}=2.5$ h (OOS map)")
    ax.axhline(5.0, color="crimson", ls="-.", lw=1.2, alpha=0.85, label="5% pass-rate rejection rule")
    ax.set_xlim(-1.5, 46.5); ax.set_ylim(-3, 106)
    ax.set_xlabel(r"Static variance share of total variance $f_{\rm stat}$ [%]")
    ax.set_ylabel("Realization pass rate [%] ($N=40$)")
    ax.set_title(r"(a) Reference ($5^\circ$, $3^\circ$ jit): pass rate vs $\tau_{\rm tm}$ & test criterion", pad=26)
    ax.legend(fontsize=6.5, loc="upper right", frameon=True, ncol=2)
    ax.grid(alpha=0.25)
    add_meso_top_axis(ax, 0.45)

    # (b) Model dependence of 3-way pass rate across 8 static spatial/jitter models (tau_tm=2.5 h)
    ax = axes[0, 1]
    mod_cfg = [
        ("sp5_empDV",      "#8c564b", "v", r"$5^\circ$ + emp $\Delta V$"),
        ("sp5_jit2_T6",    "#e377c2", "s", r"$5^\circ$ + $2^\circ$ jit"),
        ("sp10_jit3_T6",   "#17becf", "P", r"$10^\circ$ + $3^\circ$ jit"),
        ("sp5_V50_T6",     "#2ca02c", "^", r"$5^\circ$ + $50$ km/s"),
        ("sp5_jit3_T6",    "#1f77b4", "o", r"$5^\circ$ + $3^\circ$ jit (ref, $N=40$)"),
        ("sp3_jit3_T6",    "#ff7f0e", "D", r"$3^\circ$ + $3^\circ$ jit"),
        ("sp5_2D_jit3_T6", "#9467bd", "X", r"2D $5^\circ$ + $3^\circ$ 2D jit"),
        ("sp5_jit6_T6",    "#d62728", "h", r"$5^\circ$ + $6^\circ$ jit"),
    ]
    for sm, col, mk, lbl in mod_cfg:
        if sm == "sp5_jit3_T6":
            sub = [c for c in cells if c["grid"] == "tau_sweep" and abs(c["tau_tm_hr"] - 2.5) < 1e-6 and c["f_stat_total"] >= 0.09]
        else:
            sub = [c for c in cells if c["grid"] == "model_sweep" and c["static_model"] == sm]
        sub = sorted(sub, key=lambda r: r["f_stat_total"])
        xs = [100.0 * r["f_stat_total"] for r in sub]
        p3 = [100.0 * r["rate_3way"] for r in sub]
        lw = 2.1 if sm == "sp5_jit3_T6" else 1.4
        ax.plot(xs, p3, f"{mk}-", color=col, lw=lw, ms=5.4, alpha=0.92, label=lbl)
    ax.axhline(5.0, color="crimson", ls="-.", lw=1.2, alpha=0.85, label="5% rejection rule")
    ax.set_xlim(8.0, 46.5); ax.set_ylim(-3, 106)
    ax.set_xlabel(r"Static variance share of total variance $f_{\rm stat}$ [%]")
    ax.set_ylabel("3-way pass rate [%] ($R_{\\rm lo/me}, C_{\\rm far}, C_{\\rm rev}$)")
    ax.set_title(r"(b) Strong model dependence across 8 static configs ($\tau_{\rm tm}=2.5$ h)", pad=26)
    ax.legend(fontsize=6.5, loc="upper right", frameon=True, ncol=2)
    ax.grid(alpha=0.25)
    add_meso_top_axis(ax, 0.45)

    # (c) Data-space opposite-leg r_OOS median + IQR vs f_stat (insensitive to tau_tm, model-dependent)
    ax = axes[1, 0]
    obs_oos = extra["oos_spatial_map_and_duty_cycle"]["oos_spatial_map_obs"]["lz_pk_rn"]
    ax.axhspan(obs_oos["ci95"][0], obs_oos["ci95"][1], color="#ffd6d6", alpha=0.55,
               label=rf"Obs PSP $r_{{\rm OOS}}={obs_oos['r_oos']:+.3f}$ (95% CI)")
    ax.axhline(obs_oos["ci95"][1], color="#d62728", ls="--", lw=1.1)
    oos_specs = [
        ("tau", 1.5, "sp5_jit3_T6", "#ff7f0e", "s--", r"$5^\circ+3^\circ$ jit, $\tau=1.5$ h"),
        ("tau", 2.5, "sp5_jit3_T6", "#1f77b4", "o-",  r"$5^\circ+3^\circ$ jit, $\tau=2.5$ h"),
        ("tau", 3.5, "sp5_jit3_T6", "#2ca02c", "^:",  r"$5^\circ+3^\circ$ jit, $\tau=3.5$ h"),
        ("mod", 2.5, "sp5_empDV",   "#8c564b", "v-.", r"$5^\circ+$emp $\Delta V$, $\tau=2.5$ h"),
        ("mod", 2.5, "sp5_jit6_T6", "#d62728", "h--", r"$5^\circ+6^\circ$ jit, $\tau=2.5$ h"),
        ("mod", 2.5, "sp5_2D_jit3_T6", "#9467bd", "X:", r"2D $5^\circ+3^\circ$ jit, $\tau=2.5$ h"),
    ]
    for kind, tau, sm, col, fmt, lbl in oos_specs:
        if kind == "tau":
            sub = [c for c in cells if c["grid"] == "tau_sweep" and abs(c["tau_tm_hr"] - tau) < 1e-6]
        else:
            sub = [c for c in cells if c["grid"] == "model_sweep" and c["static_model"] == sm]
        sub = sorted(sub, key=lambda r: r["f_stat_total"])
        xs = np.array([100.0 * r["f_stat_total"] for r in sub])
        ym = np.array([r["r_oos"]["med"] for r in sub])
        y25 = np.array([r["r_oos"]["iqr"][0] for r in sub])
        y75 = np.array([r["r_oos"]["iqr"][1] for r in sub])
        ax.plot(xs, ym, fmt, color=col, lw=1.5, ms=5.0, label=lbl)
        if kind == "tau" and abs(tau - 2.5) < 1e-6:
            ax.fill_between(xs, y25, y75, color=col, alpha=0.14)
    ax.set_xlim(-1.5, 46.5); ax.set_ylim(-0.14, 0.48)
    ax.set_xlabel(r"Static variance share of total variance $f_{\rm stat}$ [%]")
    ax.set_ylabel(r"Opposite-leg spatial-map $r_{\rm OOS}$ ($\Delta t \geq 12$ h)")
    ax.set_title(r"(c) Data-space $r_{\rm OOS}$: invariant to $\tau_{\rm tm}$, scales with jitter/dim", pad=26)
    ax.legend(fontsize=6.5, loc="upper left", frameon=True)
    ax.grid(alpha=0.25)
    add_meso_top_axis(ax, 0.45)

    # (d) Exact analytic 2D ACF additive-mixture profile + fully nuisance-profiled 28-orbit LOEO-CV
    ax = axes[1, 1]
    am = mix["analytic_mixture_detNone"]
    prof = am["profile_sp5_jit3_T6"]
    bt = am["boot_free_sp5_jit3_T6"]
    al = np.array([100.0 * r["alpha_s_meso"] for r in prof])
    r2v = np.array([r["w_r2"] for r in prof])
    loeo = np.array([r["loeo_cv"] for r in prof])

    ax.axvspan(100.0 * bt["alpha_s_meso_ci95"][0], 100.0 * bt["alpha_s_meso_ci95"][1],
               color="gold", alpha=0.22,
               label=rf"Free ($5^\circ,3^\circ,6$h) $\alpha_s={100*bt['alpha_s_meso_est']:.1f}\%$ (95% CI $[0,{100*bt['alpha_s_meso_ci95'][1]:.1f}\%]$)")
    ax.plot(al, r2v, "o-", color="#1f77b4", lw=1.7, ms=5.5, label=r"Fixed $(5^\circ,3^\circ,6{\rm h})$ $R^2$ (left)")
    ax.set_xlabel(r"Fixed static share of mesoscale ACF $\alpha_s = A_s/(A_s+A_t)$ [%]")
    ax.set_ylabel(r"Weighted $R^2$ on observed detNone 2D ACF", color="#1f77b4")
    ax.tick_params(axis="y", colors="#1f77b4")
    ax.set_xlim(-3, 103); ax.set_ylim(0.73, 0.925)
    ax.grid(alpha=0.25)

    ax2 = ax.twinx()
    ax2.plot(al, loeo, "s--", color="#d62728", lw=1.4, ms=4.8, alpha=0.75, label=r"Fixed $(5^\circ,3^\circ,6{\rm h})$ LOEO (right)")
    if prof_loeo is not None and "profile_loeo_wilcoxon" in prof_loeo:
        plw = prof_loeo["profile_loeo_wilcoxon"]
        for key, col, mk, lbl in [
            ("sig_le_3deg", "#2ca02c", "^-",  r"Profiled $\sigma_\phi\leq 3^\circ$ LOEO ($p<0.05$ at $\geq 78\%$)"),
            ("sig_le_6deg", "#9467bd", "D:",  r"Profiled $\sigma_\phi\leq 6^\circ$ LOEO ($p<0.05$ at $\geq 89\%$)"),
        ]:
            if key in plw:
                rows_p = plw[key]
                ax_p = np.array([100.0 * r["alpha_s_meso"] for r in rows_p])
                lv_p = np.array([r["loeo_rmse"] for r in rows_p])
                pv_p = np.array([r["wilcoxon_p_worse_than_0"] for r in rows_p])
                ax2.plot(ax_p, lv_p, mk, color=col, lw=1.6, ms=5.0, label=lbl)
                sig_m = pv_p < 0.05
                if sig_m.any():
                    ax2.plot(ax_p[sig_m], lv_p[sig_m], "o", mfc="none", mec=col, ms=9.5, mew=1.5)
    ax2.set_ylabel("28-fold LOEO-CV RMSE (lower is better)", color="#d62728")
    ax2.tick_params(axis="y", colors="#d62728")
    ax2.set_ylim(0.1410, 0.1490)
    ax.set_title(r"(d) Analytic & nuisance-profiled 28-orbit LOEO-CV (circled: Wilcoxon $p<0.05$)")
    h1, lb1 = ax.get_legend_handles_labels()
    h2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, lb1 + lb2, fontsize=6.1, loc="center left", bbox_to_anchor=(0.01, 0.48), frameon=True)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--data", default=".tmp/pc007145/psp_10min_patch_E01_E28.csv.gz")
    args = ap.parse_args()

    base = args.base
    fig_dir = os.path.join(base, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    data_path = args.data
    if not os.path.exists(data_path):
        for cand in [os.path.join("..", args.data), os.path.join(base, "data", "psp_10min_patch_E01_E28.csv.gz")]:
            if os.path.exists(cand):
                data_path = cand
                break
    df = pd.read_csv(data_path)
    an = json.load(open(os.path.join(base, "analysis_results.json")))
    syn_p = os.path.join(base, "synthetic_results.json")
    syn = json.load(open(syn_p)) if os.path.exists(syn_p) else None
    mix_p = os.path.join(base, "mixture_sensitivity_results.json")
    mix = json.load(open(mix_p)) if os.path.exists(mix_p) else None

    make_fig1(df, os.path.join(fig_dir, "fig1_trajectories_and_timeseries.png"))
    make_fig2(an, os.path.join(fig_dir, "fig2_2d_spacetime_acf.png"))
    make_fig3(an, syn, os.path.join(fig_dir, "fig3_scan_speed_crossover.png"))
    make_fig4(an, os.path.join(fig_dir, "fig4_sensitivity_forest.png"))
    if syn is not None:
        make_fig5(an, syn, mix, os.path.join(fig_dir, "fig5_synthetic_calibration.png"))
    ext_p = os.path.join(base, "extra_discriminator_results.json")
    ext = json.load(open(ext_p)) if os.path.exists(ext_p) else None
    if ext is not None:
        make_fig6(ext, os.path.join(fig_dir, "fig6_analytic_profile_and_turnarounds.png"))
    prof_p = os.path.join(base, "profile_loeo_mixture_results.json")
    prof_loeo = json.load(open(prof_p)) if os.path.exists(prof_p) else None
    if mix is not None and ext is not None:
        make_fig7(mix, ext, prof_loeo, os.path.join(fig_dir, "fig7_mixture_sensitivity.png"))
    print(f"[done] Generated figures in {fig_dir}")


if __name__ == "__main__":
    main()
