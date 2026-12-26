#!/usr/bin/env python3
"""Generate 5 publication-grade figures for PC-007145 v2."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.8,
    "axes.labelsize": 9.8,
    "legend.fontsize": 7.8,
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

    # (a) 2D ACF heatmap + mixed_exp contours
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
    ax.set_title(rf"(a) 2D $C(|\Delta\theta_{{\rm ss}}|,\Delta t)$ ($E={an['n_enc']}$, $R^2={an['fits_2d']['mixed_exp']['w_r2']:.3f}$)")
    cb = plt.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("Pearson correlation")

    # (b) Horizontal cuts: fixed dt, varying |dth_ss| (SMOKING GUN vs pure spatial!)
    ax = axes[1]
    dt_idx = [(1, "0.55–0.85 hr"), (3, "1.25–1.75 hr"), (5, "2.35–3.1 hr"), (7, "4.0–5.2 hr")]
    cols = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"]
    for (j, lbl), col in zip(dt_idx, cols):
        xv = thm[:, j]; yv = c2[:, j]
        ok = np.isfinite(xv) & np.isfinite(yv)
        if ok.sum() < 3:
            continue
        ax.plot(xv[ok], yv[ok], "o-", color=col, ms=4.5, lw=1.2, label=rf"$\Delta t={lbl}$")
    # Show pure spatial 5-deg slope reference
    xg = np.linspace(0.2, 12.0, 60)
    ax.plot(xg, 0.42 * np.exp(-xg / 5.0), "k--", lw=1.2, alpha=0.65, label=r"Pure spatial $\Delta\theta_0=5^\circ$ ref")
    ax.set_xlabel(r"Source-surface separation $|\Delta\theta_{\rm ss}|$ [deg]")
    ax.set_ylabel("Correlation $C$")
    ax.set_title(r"(b) Fixed-$\Delta t$ slices stay flat across $|\Delta\theta_{\rm ss}|$")
    ax.set_xlim(0, 14)
    ax.set_ylim(-0.08, 0.48)
    ax.legend(fontsize=7.3, frameon=True, loc="upper right")
    ax.grid(alpha=0.25)

    # (c) Vertical cuts: fixed |dth_ss|, varying dt + 2comp fit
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
    ax.set_title(rf"(c) Fixed-$|\Delta\theta|$ slices collapse ($\tau_f={p2c['tf']*60:.0f}$m, $\tau_p={p2c['tp']:.1f}$h)")
    ax.set_xlim(0, 14)
    ax.set_ylim(-0.08, 0.56)
    ax.legend(fontsize=7.3, frameon=True, loc="upper right")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_fig3(an, out_path):
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2))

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
    ax.set_ylabel("1-min ACF $C(\\Delta t)$")
    ax.set_title(r"(a) 1-min ACF: invariant $0.08\to 1.3^\circ$/h; $r<15\,R_\odot$ amplitude drop")
    ax.legend(fontsize=6.9, frameon=True, loc="upper right")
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
    ax.plot(vg, 0.51 * np.exp(-1.5 * vg / 5.0), "k--", lw=1.2, alpha=0.65, label=r"If $\Delta\theta_0=5^\circ$ spatial")
    ax.set_xlabel(r"Source-surface scan speed $v_{\rm ss}$ [deg/hr]")
    ax.set_ylabel("ACF decay ratio (divides out wave noise)")
    ax.set_title(r"(b) Weak, non-significant slope at $v_{\rm ss}>2^\circ$/h ($r<15\,R_\odot$)")
    ax.set_ylim(0.05, 0.85)
    ax.legend(fontsize=7.3, frameon=True, loc="lower left")
    ax.grid(alpha=0.25)

    # (c) 48-hr PSD f*P(f) collapse across 19x scan speed!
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
    ax.legend(fontsize=7.0, frameon=True, loc="upper right")
    ax.grid(alpha=0.25, which="both")

    # (d) Discrete patches: flat in t (consistent w/ f^-0.9 filter null)
    ax = axes[1, 1]
    bins = an["discrete"]["zthr_0.50"]["bins"]
    vb = np.array([b["v_med"] for b in bins])
    dur = np.array([b["dur_med_hr"] for b in bins])
    fwhm = np.array([b["fwhm_med_hr"] for b in bins])
    cad = np.array([b["cad_med_hr"] for b in bins])
    dth = np.array([b["dth_med_deg"] for b in bins])
    ax.plot(vb, cad, "^-", color="#d62728", ms=6.5, lw=1.5, label=r"Cadence [hr] (~5.1 h; $f^{-0.9}$ null: 5.3 h)")
    ax.plot(vb, dur, "o-", color="#1f77b4", ms=6.0, lw=1.4, label=r"Duration [hr] (~1.3–1.5 h; null: 1.7 h)")
    ax.plot(vb, fwhm, "s--", color="#2ca02c", ms=5.5, lw=1.3, label=r"FWHM [hr] (~1.17 h; null: 1.17 h)")
    ax.plot(vb, dth, "D:", color="#9467bd", ms=6.0, lw=1.6, label=r"Mapped $\Delta\theta_{\rm patch}$ [deg] ($0.11\to 3.73^\circ$)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Patch median scan speed $v_{\rm ss}$ [deg/hr]")
    ax.set_ylabel("Timescale [hr] or angular width [deg]")
    ax.set_title(rf"(d) Filtered patches ($z_{{th}}=0.5\sigma$, $N={an['discrete']['zthr_0.50']['n_total']}$): rejects fixed $5^\circ$ scale")
    ax.legend(fontsize=7.1, frameon=True, loc="lower right")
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
    ax1.set_title(r"(a) $\Delta\theta_0$ across 35 specifications")
    ax2.set_title(r"(b) $\tau_0$ across 35 specifications")
    ax1.legend(loc="lower right", fontsize=8); ax2.legend(loc="lower right", fontsize=8)
    ax1.grid(alpha=0.2, axis="x"); ax2.grid(alpha=0.2, axis="x")
    plt.tight_layout(); plt.savefig(out_path, bbox_inches="tight"); plt.close(fig)


def make_fig5(an, syn, out_path):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.4))
    obs_d = an["fits_2d"]["mixed_exp"]["params"]["dth0"]
    obs_t = an["fits_2d"]["mixed_exp"]["params"]["tau0"]
    bc = an["boot_conv"]["B_2000"]
    cap = 65.0
    offsets_a = {
        "pure_spatial_3deg": (-18, -12),
        "pure_spatial_5deg": (5, 4),
        "pure_spatial_10deg": (5, 4),
        "pure_sp5_relu2": (5, -9),
        "pure_sp5_SBnoise035": (-36, -12),
        "pure_sp5_SBnoise035_LARGE": (6, 3),
        "pure_sp5_phiJit1.5": (5, 4),
        "pure_sp5_phiJit3.0": (5, 4),
        "pure_sp5_ballV50": (5, 4),
        "pure_sp5_ballV100": (-16, 6),
        "pure_temporal_1.6hr": (-6, 6),
        "pure_temporal_1.6hr_LARGE": (-18, -12),
        "mixed_5deg_1.6hr": (-28, -12),
        "mixed_5deg_1.6hr_LARGE": (-6, 7),
        "mixed_10deg_1.6hr": (-10, -12),
        "mixed_obs_exp": (-24, 6),
    }
    offsets_b = {
        "pure_spatial_3deg": (5, 3),
        "pure_spatial_5deg": (5, 3),
        "pure_spatial_10deg": (5, 3),
        "pure_sp5_relu2": (5, -10),
        "pure_sp5_SBnoise035": (5, 4),
        "pure_sp5_SBnoise035_LARGE": (-44, -12),
        "pure_sp5_phiJit1.5": (-26, 5),
        "pure_sp5_phiJit3.0": (-20, 6),
        "pure_sp5_ballV50": (-46, -10),
        "pure_sp5_ballV100": (-24, -11),
        "pure_temporal_1.6hr": (-20, 8),
        "pure_temporal_1.6hr_LARGE": (-26, -12),
        "mixed_5deg_1.6hr": (5, 5),
        "mixed_5deg_1.6hr_LARGE": (-36, -12),
        "mixed_10deg_1.6hr": (5, 4),
        "mixed_obs_exp": (-42, 6),
    }
    for row in syn:
        sc = row["scenario"]
        col = "#9467bd" if "mixed" in sc else ("#ff7f0e" if "temporal" in sc else ("#17becf" if ("ball" in sc or "Jit" in sc or "relu" in sc or "noise" in sc) else "#2ca02c"))
        mk = "D" if "LARGE" in sc else "o"
        x, y = min(row["dth0_med"], cap), min(row["tau0_med"], cap)
        ax1.plot(x, y, mk, color=col, ms=7.2, alpha=0.9)
        lbl = sc.replace("pure_spatial_", "sp").replace("pure_temporal_", "tm").replace("pure_sp5_", "sp5+").replace("_LARGE", "*")
        ax1.annotate(lbl, (x, y), xytext=offsets_a.get(sc, (4, 3)), textcoords="offset points", fontsize=6.1, alpha=0.9)
    ax1.errorbar([obs_d], [obs_t],
                 xerr=[[obs_d - bc["dth0"]["ci95_lo"]], [min(bc["dth0"]["ci95_hi"], cap) - obs_d]],
                 yerr=[[obs_t - bc["tau0"]["ci95_lo"]], [bc["tau0"]["ci95_hi"] - obs_t]],
                 fmt="*", color="#d62728", ms=15, capsize=4, zorder=10, label="Observed PSP E01–E28 (95% CI)")
    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_xlim(1.5, 95); ax1.set_ylim(1.0, 95)
    ax1.set_xlabel(r"Recovered $\Delta\theta_0$ [deg] (cap 65)")
    ax1.set_ylabel(r"Recovered $\tau_0$ [hr] (cap 65)")
    ax1.set_title("(a) Synthetic RFF recovery & adversarial tests")
    ax1.legend(loc="lower right", fontsize=8, frameon=True)
    ax1.grid(alpha=0.25, which="both")

    obs_ds = an["fits_2d"]["spatial_exp"]["w_rmse"] - an["fits_2d"]["mixed_exp"]["w_rmse"]
    obs_dt = an["fits_2d"]["temporal_exp"]["w_rmse"] - an["fits_2d"]["mixed_exp"]["w_rmse"]
    for row in syn:
        sc = row["scenario"]
        col = "#9467bd" if "mixed" in sc else ("#ff7f0e" if "temporal" in sc else ("#17becf" if ("ball" in sc or "Jit" in sc or "relu" in sc or "noise" in sc) else "#2ca02c"))
        mk = "D" if "LARGE" in sc else "o"
        ds, dt = row["d_rmse_sp_minus_mx_med"], row["d_rmse_tm_minus_mx_med"]
        ax2.plot(ds, dt, mk, color=col, ms=7.2, alpha=0.9)
        lbl = sc.replace("pure_spatial_", "sp").replace("pure_temporal_", "tm").replace("pure_sp5_", "sp5+").replace("_LARGE", "*")
        ax2.annotate(lbl, (ds, dt), xytext=offsets_b.get(sc, (4, 2)), textcoords="offset points", fontsize=6.1, alpha=0.9)
    ax2.plot(obs_ds, obs_dt, "*", color="#d62728", ms=16, zorder=10, label="Observed PSP E01–E28")
    ax2.set_xlabel(r"$\Delta$RMSE (pure spatial $-$ mixed)")
    ax2.set_ylabel(r"$\Delta$RMSE (pure temporal $-$ mixed)")
    ax2.set_title("(b) Model-discrimination signature")
    ax2.legend(loc="upper right", fontsize=8, frameon=True)
    ax2.grid(alpha=0.25)
    plt.tight_layout(); plt.savefig(out_path, bbox_inches="tight"); plt.close(fig)


def main():
    base = "submission/PC-007145"
    fig_dir = os.path.join(base, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    df = pd.read_csv(os.path.join(base, "data", "psp_10min_patch_E01_E28.csv.gz"))
    an = json.load(open(os.path.join(base, "analysis_results.json")))
    make_fig1(df, os.path.join(fig_dir, "fig1_trajectories_and_timeseries.png"))
    make_fig2(an, os.path.join(fig_dir, "fig2_2d_spacetime_acf.png"))
    make_fig3(an, os.path.join(fig_dir, "fig3_scan_speed_crossover.png"))
    make_fig4(an, os.path.join(fig_dir, "fig4_sensitivity_forest.png"))
    syn_p = os.path.join(base, "synthetic_results.json")
    if os.path.exists(syn_p):
        make_fig5(an, json.load(open(syn_p)), os.path.join(fig_dir, "fig5_synthetic_calibration.png"))
    print(f"[done] Generated figures in {fig_dir}")


if __name__ == "__main__":
    main()
