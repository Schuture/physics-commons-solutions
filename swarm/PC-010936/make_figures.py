#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-010936."""
import argparse
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import uv_fesc_engine as E
import run_experiments as RE

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "lines.linewidth": 1.6,
})

def fig1_degeneracy_and_profiles(sb99, bpass, summary, fig_dir):
    fig = plt.figure(figsize=(13.5, 6.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.35], height_ratios=[1, 1], hspace=0.33, wspace=0.26)

    # Left panel (spanning both rows): (beta_UV, EW_Hb) degeneracy plane
    ax = fig.add_subplot(gs[:, 0])
    # Ongoing leakers f_esc = 0 -> 1 at Z=0.2 Zsun, E(B-V)=0 and 0.05 (t_form=100 Myr)
    for ebv, ls, lbl in [(0.0, "-", "Ongoing leaker, E(B-V)=0"), (0.04, "--", "Ongoing leaker, E(B-V)=0.04")]:
        fes = np.linspace(0, 1, 21)
        bs, ews = [], []
        for fe in fes:
            o = sb99.observe_model(0.004, 0.0, 1.0, fe, ebv)
            bs.append(o["beta_uv"]); ews.append(o["ew_hb"])
        ax.plot(bs, ews, ls=ls, color="#1f77b4", label=f"SB99 {lbl}")
        if ebv == 0.0:
            for fe_m in [0.0, 0.5, 0.8, 1.0]:
                idx = int(round(fe_m * 20))
                ax.scatter([bs[idx]], [ews[idx]], color="#1f77b4", s=28, zorder=5)
                ax.text(bs[idx] - 0.015, ews[idx] + 3, f"{fe_m:.1f}", fontsize=7.5, color="#1f77b4", ha="right")

    # Also BPASS v2.2.1 ongoing leaker track
    if bpass is not None:
        fes = np.linspace(0, 1, 21)
        bs, ews = [], []
        for fe in fes:
            o = bpass.observe_model(0.004, 0.0, 1.0, fe, 0.0)
            bs.append(o["beta_uv"]); ews.append(o["ew_hb"])
        ax.plot(bs, ews, color="#17becf", lw=1.8, linestyle="-.", label="BPASS v2.2.1 bin, E(B-V)=0")

    # Recently quenched non-leakers (f_esc = 0, E(B-V) = 0, SB99 Z=0.2 Zsun)
    for D, col, mk in [(3, "#ff7f0e", "o"), (5, "#d62728", "s"), (10, "#9467bd", "^"), (100, "#8c564b", "D")]:
        tqs = [2, 4, 6, 8, 10, 15, 20, 30, 50]
        bs, ews = [], []
        for tq in tqs:
            o = sb99.observe_model(0.004, tq, D, 0.0, 0.0)
            bs.append(o["beta_uv"]); ews.append(o["ew_hb"])
        ax.plot(bs, ews, color=col, marker=mk, ms=4.5, lw=1.2, alpha=0.9, label=f"Quenched f_esc=0, D={D}x")

    # Remnant leaker track (D=100, f_esc=0.5)
    tqs_r = [5, 10, 15, 20, 30, 50]
    bs_r, ews_r = [], []
    for tq in tqs_r:
        o = sb99.observe_model(0.004, tq, 100.0, 0.5, 0.0)
        bs_r.append(o["beta_uv"]); ews_r.append(o["ew_hb"])
    ax.plot(bs_r, ews_r, color="#2ca02c", marker="*", ms=7, lw=1.3, ls=":", label="Remnant leaker (D=100x, f=0.5)")

    # Plot A1 target, adversarial impostor, and JADES-GS8-RL-1
    adv = summary["adversarial_impostor_z6"]
    o_pos = sb99.observe_model(**adv["target"])
    o_neg = sb99.observe_model(**adv["impostor"])
    ax.scatter([o_pos["beta_uv"]], [o_pos["ew_hb"]], s=120, marker="*", color="#0055cc", edgecolor="k", zorder=10, label="A1 leaker (f=0.55)")
    ax.scatter([o_neg["beta_uv"]], [o_neg["ew_hb"]], s=85, marker="X", color="#cc0000", edgecolor="k", zorder=10, label="Adv. impostor (f=0)")
    # Real 2507.01096 Table 4 sample (5 printed galaxies)
    g25_b = [-2.58, -2.64, -2.56, -2.48, -2.59]
    g25_ew = [105, 83, 199, 67, 153]
    ax.scatter(g25_b, g25_ew, s=36, marker="P", color="gold", edgecolor="k", lw=0.6, zorder=9, label="Giovinazzo+25 Table 4")
    # JADES-GS8-RL-1 (2501.09070): beta=-2.8 +/- 0.2, EW(Hb) upper limit ~0
    ax.errorbar([-2.80], [2.0], xerr=[0.20], fmt="v", color="black", ms=7, zorder=10, capsize=3, label="JADES-GS8-RL-1 (2501.09070)")

    ax.set_xlabel(r"Rest-UV Continuum Slope $\beta_{\rm UV}$ (Calzetti 1994 windows)")
    ax.set_ylabel(r"Rest-frame $\mathrm{EW}_0(\mathrm{H}\beta)$ [$\mathrm{\AA}$]")
    ax.set_title("PRISM Degeneracy: Leakers vs. Recently Quenched")
    ax.set_xlim(-3.05, -2.15)
    ax.set_ylim(-5, 215)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.92)

    # Right top: N V 1240 + C III 1247 + O V 1371 + Si IV 1400 (R=2700 SB99 WM-Basic)
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[1, 1])
    o_rl = sb99.observe_model(0.001, 30.0, 1000.0, 0.50, 0.0, t_form=70.0, mode="burst")
    for label, ob, col, ls in [
        ("A1 leaker (Z=0.2 Z☉, ongoing, f=0.55)", o_pos, "#1f77b4", "-"),
        (f"Adv. impostor (Z={adv['impostor']['z_val']/0.02:.2f} Z☉, tq={adv['impostor']['tq']:.0f} Myr, D={adv['impostor']['D']:.0f}x, f=0)", o_neg, "#d62728", "--"),
        ("JADES-GS8-RL-1 analogue (tq=30 Myr, burst, f=0.5)", o_rl, "#2ca02c", ":"),
    ]:
        w, y, _ = RE.make_uv_observable(ob, R=2700, lam_min=1222.0, lam_max=1660.0, r_native=sb99.r_native)
        m1 = (w >= 1225) & (w <= 1418)
        m2 = (w >= 1490) & (w <= 1655)
        ax1.plot(w[m1], y[m1], color=col, ls=ls, lw=1.35, label=label)
        ax2.plot(w[m2], y[m2], color=col, ls=ls, lw=1.35)

    # Shade ISM mask regions on both panels
    for lam0, vb, vr in RE.ISM_MASK_CENTERS:
        lo = lam0 * (1.0 - vb / E.C_KMS)
        hi = lam0 * (1.0 + vr / E.C_KMS)
        if 1225 <= lam0 <= 1418:
            ax1.axvspan(lo, hi, color="gray", alpha=0.20, lw=0)
        if 1490 <= lam0 <= 1655:
            ax2.axvspan(lo, hi, color="gray", alpha=0.20, lw=0)
    # Mark DLA mask lambda < 1300 A
    ax1.axvspan(1225, 1300, color="#ffbb78", alpha=0.14, lw=0, zorder=0)
    ax1.text(1262, 1.19, "z≥7 DLA\nmask", fontsize=7, color="#aa5500", ha="center", va="top")

    for lx, nm in [(1240, "N V"), (1247, "C III"), (1298, "Si III"), (1371, "O V"), (1400, "Si IV")]:
        ax1.text(lx, 0.56 if lx != 1247 else 1.15, nm, fontsize=7.5, ha="center", color="#333333")
    for lx, nm in [(1502, "S V"), (1540, "C IV wind"), (1552, "C IV em."), (1640, "He II")]:
        ax2.text(lx, 0.62 if "em" not in nm else 1.14, nm, fontsize=7.5, ha="center", color="#333333")

    ax1.set_xlim(1225, 1418); ax1.set_ylim(0.52, 1.22)
    ax1.set_ylabel("Norm. Flux")
    ax1.set_title("SB99 WM-Basic Rest-UV Profiles (R = 2700; gray = ISM-masked)")
    ax1.legend(loc="lower right", fontsize=7.2, framealpha=0.92)
    ax1.grid(alpha=0.2)

    ax2.set_xlim(1490, 1655); ax2.set_ylim(0.58, 1.20)
    ax2.set_xlabel(r"Rest Wavelength [$\mathrm{\AA}$]")
    ax2.set_ylabel("Norm. Flux")
    ax2.grid(alpha=0.2)

    fig.savefig(os.path.join(fig_dir, "fig1_degeneracy_and_profiles.png"))
    plt.close(fig)

def fig2_fisher_resolution_snr(summary, exp_data, fig_dir):
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))
    # Panel A: A1_ongoing_Z02 vs SNR_resel across R
    ax = axes[0]
    f0 = summary["fisher"]["A1_ongoing_Z02"]
    p_fe = f0["prism_only_sig"][2]
    ax.axhline(p_fe, color="black", ls="--", lw=1.2, label=f"PRISM only (z=6): {p_fe:.3f}")
    # Also show z=8.5 PRISM+G140H
    for R, col, mk, lbl in [
        (1000, "#1f77b4", "o", "G140M (R=1000, ISM-m)"),
        (2700, "#ff7f0e", "s", "G140H (R=2700, ISM-m)"),
        (3300, "#2ca02c", "^", "HARMONI-L (R=3300)"),
        (5000, "#d62728", "D", "MOSAIC (R=5000)*"),
    ]:
        rows = [r for r in f0["grid"] if r["R"] == R]
        snrs = [r["snr_resel"] for r in rows]
        sigs = [r["sig_ism_masked"][2] for r in rows]
        ax.plot(snrs, sigs, color=col, marker=mk, ms=4.5, label=lbl)
    # Z=0.05 Zsun overlay
    f05 = summary["fisher"]["A1_ongoing_Z005"]
    rows_m = [r for r in f05["grid"] if r["R"] == 1000]
    rows_h = [r for r in f05["grid"] if r["R"] == 2700]
    ax.plot([r["snr_resel"] for r in rows_m], [r["sig_ism_masked"][2] for r in rows_m],
            color="#1f77b4", ls=":", marker="o", ms=3.5, label="Z=0.05 Z☉, G140M")
    ax.plot([r["snr_resel"] for r in rows_h], [r["sig_ism_masked"][2] for r in rows_h],
            color="#ff7f0e", ls=":", marker="s", ms=3.5, label="Z=0.05 Z☉, G140H")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("SNR per FWHM resolution element")
    ax.set_ylabel(r"Marginalized $\sigma(f_{\rm esc})$ (Cramér–Rao)")
    ax.set_title("A1 Ongoing Leaker (z=6; *R > R_grid=3860)")
    ax.set_ylim(0.03, 1.2)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.0, loc="upper right")

    # Panel B: sigma(t_quench) & sigma(f_esc) across A3_mild_D5_tq10 vs A1_ongoing_z85
    ax = axes[1]
    f85 = summary["fisher"]["A1_ongoing_z85"]
    f3 = summary["fisher"]["A3_mild_D5_tq10"]
    for cname, fd, col, lbl in [
        ("A1_z6 (tq)", f0, "#1f77b4", r"A1 z=6: $\sigma(t_q)$ [Myr]"),
        ("A1_z85 (tq)", f85, "#9467bd", r"A1 z=8.5 (DLA): $\sigma(t_q)$ [Myr]"),
        ("A3_D5 (tq)", f3, "#d62728", r"A3 D=5x, tq=10: $\sigma(t_q)$ [Myr]"),
    ]:
        rows = [r for r in fd["grid"] if r["R"] == 2700]
        ax.plot([r["snr_resel"] for r in rows], [r["sig_ism_masked"][0] for r in rows],
                color=col, marker="s", ms=4.5, label=lbl)
    rows_m3 = [r for r in f3["grid"] if r["R"] == 1000]
    ax.plot([r["snr_resel"] for r in rows_m3], [r["sig_ism_masked"][0] for r in rows_m3],
            color="#d62728", ls="--", marker="o", ms=3.5, label=r"A3 D=5x, G140M: $\sigma(t_q)$")
    ax.axhline(5.0, color="gray", ls=":", lw=1.0)
    ax.text(3.2, 5.4, "5 Myr", fontsize=7.5, color="gray")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("SNR per FWHM resolution element")
    ax.set_ylabel(r"Marginalized $\sigma(t_{\rm quench})$ [Myr]")
    ax.set_title("Quenching-Time Precision (ISM-masked)")
    ax.set_ylim(0.1, 100)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.3, loc="upper right")

    # Panel C: FIXED JWST EXPOSURE TIME comparison (G140M vs G140H at m_AB=24.5, 25.0, 26.0, z=6!)
    ax = axes[2]
    # Interpolate sigma(f_esc) for A1_ongoing_Z005 (where R=2700 beats R=1000 at equal SNR!) as function of t_exp
    t_hrs = np.geomspace(1.0, 300.0, 40)
    import exposure_time as ET
    for mab, col in [(24.0, "#2ca02c"), (25.0, "#1f77b4"), (26.0, "#d62728")]:
        fnjy = ET.m_ab_to_nJy(mab)
        _, s1_m = ET.time_for_target_snr(1.0, fnjy, 1.05, 1000.0, 0.38, 0.68, 0.88, 0.18, "NRS1", master_sky=False)
        _, s1_h = ET.time_for_target_snr(1.0, fnjy, 1.05, 2700.0, 0.33, 0.68, 0.88, 0.18, "NRS1", master_sky=False)
        snr_m = s1_m * np.sqrt(t_hrs * 3600.0 / 1006.71)
        snr_h = s1_h * np.sqrt(t_hrs * 3600.0 / 1006.71)
        rm = [r for r in f05["grid"] if r["R"] == 1000]
        rh = [r for r in f05["grid"] if r["R"] == 2700]
        xm = np.log([r["snr_resel"] for r in rm]); ym = np.log([r["sig_ism_masked"][2] for r in rm])
        xh = np.log([r["snr_resel"] for r in rh]); yh = np.log([r["sig_ism_masked"][2] for r in rh])
        # Mask outside computed Fisher grid [3, 50] instead of flat clamping
        ok_m = (snr_m >= 3.0) & (snr_m <= 50.0)
        ok_h = (snr_h >= 3.0) & (snr_h <= 50.0)
        sm = np.where(ok_m, np.exp(np.interp(np.log(np.clip(snr_m, 3, 50)), xm, ym)), np.nan)
        sh = np.where(ok_h, np.exp(np.interp(np.log(np.clip(snr_h, 3, 50)), xh, yh)), np.nan)
        ax.plot(t_hrs, sm, color=col, ls="-", label=f"G140M, m_AB={mab:.0f}")
        ax.plot(t_hrs, sh, color=col, ls="--", label=f"G140H, m_AB={mab:.0f}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Exposure Time [h, 3-shutter nod]")
    ax.set_ylabel(r"$\sigma(f_{\rm esc})$ (Z=0.05 Z☉, ISM-masked)")
    ax.set_title("At Fixed JWST Time: G140M Beats G140H")
    ax.set_ylim(0.05, 0.65)
    ax.axvline(10, color="gray", ls=":", lw=0.9); ax.axvline(30, color="gray", ls=":", lw=0.9)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.0, ncol=2, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_fisher_resolution_snr.png"))
    plt.close(fig)

def fig3_joint_posteriors(contours_npz, summary, fig_dir):
    cd = np.load(contours_npz)
    tq = cd["tq_grid"]
    fe = cd["fesc_grid"]
    archs = [
        ("A1_leaker_Z02", "A1: Ongoing Leaker (tq=0, f=0.55)", 0.0, 0.55),
        ("A_adv_imp_z6",  "Adv. Impostor (tq=20, D=5, f=0)", summary["adversarial_impostor_z6"]["impostor"]["tq"], 0.0),
        ("A6_rem_tq10",   "A6: Young Remnant (tq=10, f=0.50)", 10.0, 0.50),
        ("A5_RL1_burst",  "A5: JADES-GS8-RL-1 (tq=30, f=0.50)", 30.0, 0.50),
    ]
    fig, axes = plt.subplots(2, 4, figsize=(15.5, 6.8), sharex=True, sharey=True)
    for j, (ak, title, t_true, f_true) in enumerate(archs):
        for i, (mode_key, rlbl) in enumerate([("PRISM", "PRISM alone"), ("SNR20", "PRISM + G140H\n(SNR=20, ISM-masked)")]):
            ax = axes[i, j]
            k = f"z6_G140H_ismM_{ak}_{mode_key}"
            if ak == "A5_RL1_burst" and f"z85_G140H_ismM_{ak}_{mode_key}" in cd:
                k = f"z85_G140H_ismM_{ak}_{mode_key}"
                if i == 1:
                    ax.set_title("z=8.5 DLA mask", fontsize=8.5, color="#aa5500")
            P = cd[k]  # shape (n_tq, n_fe)
            # 2D image with linear tq index spacing for readability of 0-20 Myr!
            im = ax.imshow(P.T, origin="lower", aspect="auto", cmap="viridis",
                           extent=[-0.5, len(tq) - 0.5, fe[0] - 0.025, fe[-1] + 0.025])
            idx_t = int(np.argmin(np.abs(tq - t_true)))
            ax.scatter([idx_t], [f_true], marker="*", s=130, color="#ff4444", edgecolor="white", lw=0.8, zorder=10)
            # Overlay logB12 annotation
            cfg_use = "z85_G140H_ismM" if (ak == "A5_RL1_burst" and "z85_G140H_ismM" in summary["bayes_archetypes"]) else "z6_G140H_ismM"
            st = summary["bayes_archetypes"][cfg_use][ak][mode_key]
            ax.text(0.03, 0.96, f"ln B12={st['logB12']:+.2f}\n⟨f⟩={st['fesc_mean']:.2f}±{st['fesc_std']:.2f}\nP(Q)={st['p_quenched']:.2f}",
                    transform=ax.transAxes, va="top", ha="left", fontsize=7.5, color="white",
                    bbox=dict(boxstyle="round,pad=0.25", fc="black", alpha=0.55, lw=0))
            if i == 0:
                ax.set_title(title, fontsize=9.2)
            if j == 0:
                ax.set_ylabel(f"{rlbl}\nEscape fraction $f_{{\\rm esc}}$")
            if i == 1:
                tick_idx = [0, 3, 5, 8, 11, 13, 16]
                ax.set_xticks(tick_idx)
                ax.set_xticklabels([f"{int(tq[x])}" for x in tick_idx], fontsize=8)
                ax.set_xlabel(r"Quenching lookback $t_{\rm quench}$ [Myr]")
    fig.suptitle(r"Exact 5D Marginalized Posteriors $P(t_{\rm quench}, f_{\rm esc}\mid d)$ — Starburst99 WM-Basic", y=0.99, fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(fig_dir, "fig3_joint_posteriors_contours.png"))
    plt.close(fig)

def fig4_roc_and_features(summary, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0))
    ax = axes[0]
    roc = summary["roc_auc"]
    # Plot both MC Bayes-factor AUC (points) and Neyman-Pearson bound (lines)
    snrs = [3, 5, 10, 20, 30, 50]
    curves = [
        ("z6_G140M_ismM",  "A1_vs_AdvImp",  "#1f77b4", "-",  "o", "A1 vs AdvImp, z=6 G140M (ISM-m)"),
        ("z6_G140H_ismM",  "A1_vs_AdvImp",  "#ff7f0e", "--", "s", "A1 vs AdvImp, z=6 G140H (ISM-m)"),
        ("z85_G140H_ismM", "A1_vs_AdvImp",  "#9467bd", "-.", "^", "A1 vs AdvImp, z=8.5 G140H (DLA)"),
        ("z6_G140H_ismM",  "Z005_vs_AdvImp","#d62728", "-",  "D", "Z=0.05 Z☉ vs AdvImp, G140H"),
        ("z6_G140H_ismM",  "A1_vs_VeryRec", "#2ca02c", ":",  "v", "A1 vs VeryRec (tq=5,D=10), G140H"),
        ("z85_G140H_ismM", "RL1_vs_NonLk",  "black",   ":",  "x", "JADES-GS8-RL-1 vs f=0 (NP)"),
    ]
    for cfg, pair, col, ls, mk, lbl in curves:
        pd = roc[cfg][pair]
        auc_np = [pd[f"SNR{s}"]["auc_NP"] for s in snrs]
        ax.plot(snrs, auc_np, color=col, ls=ls, lw=1.3, alpha=0.55)
        if "auc_B12" in pd["SNR10"]:
            auc_b = [pd[f"SNR{s}"]["auc_B12"] for s in snrs]
            ax.plot(snrs, auc_b, color=col, ls=ls, marker=mk, ms=5, label=f"{lbl} [5D B12]")
        else:
            ax.plot(snrs, auc_np, color=col, ls=ls, marker=mk, ms=4.5, label=lbl)
    ax.axhline(0.90, color="gray", ls="--", lw=0.9)
    ax.axhline(0.95, color="gray", ls=":", lw=0.9)
    ax.text(3.1, 0.905, "AUC=0.90", fontsize=7.2, color="gray", bbox=dict(fc="white", ec="none", alpha=0.75, pad=1))
    ax.text(3.1, 0.955, "AUC=0.95", fontsize=7.2, color="gray", bbox=dict(fc="white", ec="none", alpha=0.75, pad=1))
    ax.set_xscale("log")
    ax.set_xlabel("SNR per FWHM resolution element")
    ax.set_ylabel("ROC / AUC (points: 5D B12 MC; faint: NP bound)")
    ax.set_title("Separability vs. SNR_resel (ISM-masked)")
    ax.set_ylim(0.48, 1.02)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.3, loc="lower right")

    # Right: per-feature delta chi^2 at R=2700, SNR=20 (clean vs ISM-masked)
    ax = axes[1]
    fd = summary["adversarial_feature_dchi2_SNR20"]["2700"]
    feats = [k for k in RE.FEATURES.keys() if k != "CIV_full"]
    feats.sort(key=lambda k: fd[k]["dchi2_clean"], reverse=True)
    y = np.arange(len(feats))
    dc = [fd[k]["dchi2_clean"] for k in feats]
    dm = [fd[k]["dchi2_ismM"] for k in feats]
    ax.barh(y + 0.18, dc, height=0.35, color="#4c72b0", label="Clean stellar")
    ax.barh(y - 0.18, dm, height=0.35, color="#dd8452", label="ISM cores masked")
    ax.set_yticks(y)
    yl = [f"{k} *" if k in ("NV_1240", "CIII_1247", "SiIII_1298") else k for k in feats]
    ax.set_yticklabels(yl, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlim(0.1, max(dc) * 2.5)
    ax.axvline(9.0, color="red", ls="--", lw=1.0, label=r"$\Delta\chi^2 = 9$ (3σ alone)")
    ax.set_xlabel(r"Per-feature $\Delta\chi^2$ (A1 vs. Adv. Impostor, R=2700, SNR=20)")
    ax.set_title("Feature Information Budget (*lost if z≥7 DLA mask)")
    ax.grid(alpha=0.25, axis="x", which="both")
    ax.legend(fontsize=8.0, loc="lower right")

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_roc_auc_and_features.png"))
    plt.close(fig)

def fig5_systematics_and_exposure(summary, exp_data, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.2))

    # Left: systematic bias (fit f_esc - true f_esc)
    ax = axes[0]
    items = []
    for k, v in summary["sb99_systematics"].items():
        items.append((f"SB99: {k}", v["fesc_mean"] - v["true_fesc"], v["fesc_std"], v["logB12"], "#1f77b4"))
    if "bpass_systematics" in summary:
        for k, v in summary["bpass_systematics"].items():
            if k.endswith("_leaker") or k.startswith("CROSS_") or k.startswith("sin_"):
                items.append((f"BP: {k}", v["fit_f"] - v["true_f"], v["fit_f_std"], v["logB12"], "#d62728"))
    labels = [x[0] for x in items]
    diffs = [x[1] for x in items]
    errs = [x[2] for x in items]
    cols = [x[4] for x in items]
    y = np.arange(len(items))
    ax.errorbar(diffs, y, xerr=errs, fmt="none", ecolor="gray", elinewidth=1.0, capsize=2)
    ax.scatter(diffs, y, c=cols, s=42, zorder=5)
    ax.axvline(0.0, color="black", lw=1.0)
    ax.axvspan(-0.1, 0.1, color="#2ca02c", alpha=0.10, label="|bias| < 0.10")
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlabel(r"Inferred Bias $\langle f_{\rm esc}\rangle - f_{\rm esc}^{\rm true}$ (SNR=20, ISM-masked)")
    ax.set_title("Astrophysical & Model-Mismatch Bias Test")
    ax.grid(alpha=0.25, axis="x")
    handles = [
        Patch(facecolor="#1f77b4", label="SB99 (fit w/ SB99 std)"),
        Patch(facecolor="#d62728", label="BPASS vars / cross-engine"),
        Patch(facecolor="#2ca02c", alpha=0.25, label="|bias| < 0.10"),
    ]
    ax.legend(handles=handles, fontsize=7.5, loc="upper right")

    # Right: JWST exposure time map (Jakobsen+22 Appendix A.1)
    ax = axes[1]
    tbl = exp_data["table"]
    for mn, col, ls, lbl in [
        ("G140M_z6_1500A",  "#1f77b4", "-",  "G140M z=6 (SNR=10)"),
        ("G140H_z6_1500A",  "#ff7f0e", "-",  "G140H z=6 (SNR=10)"),
        ("G140M_z85_1500A", "#1f77b4", "--", "G140M z=8.5 (SNR=10)"),
        ("G140H_z85_1500A", "#ff7f0e", "--", "G140H z=8.5 (SNR=10)"),
        ("PRISM_z6_1500A",  "#2ca02c", ":",  "PRISM z=6 (SNR=10)"),
    ]:
        rows = tbl[mn]["rows"]
        ax.plot([r["m_AB"] for r in rows], [r["SNR10_nod"] for r in rows], color=col, ls=ls, marker="o", ms=3.5, label=lbl)
    # Mark SNR=20 for G140M z=6 too
    rows_m6 = tbl["G140M_z6_1500A"]["rows"]
    ax.plot([r["m_AB"] for r in rows_m6], [r["SNR20_nod"] for r in rows_m6], color="#1f77b4", ls="-.", lw=1.1, label="G140M z=6 (SNR=20)")

    # Shade practical JWST allocations (10 h, 100 h) & mark real targets
    ax.axhline(10, color="gray", ls="--", lw=0.9); ax.text(26.2, 7.2, "10 h (deep)", fontsize=7.5, color="gray", va="top")
    ax.axhline(100, color="gray", ls=":", lw=0.9); ax.text(24.05, 115, "100 h (ultra-deep)", fontsize=7.5, color="gray")
    for xm, nm, col, yy in [(24.00, "A2744-2756\n(brightest G+25)", "#0055cc", 0.045), (24.79, "CAPERS\n24063", "#0055cc", 0.045), (27.72, "JADES-GS8\n-RL-1", "#aa0000", 0.045)]:
        ax.axvline(xm, color=col, ls=":", lw=0.8, alpha=0.6)
        ax.text(xm + 0.04, yy, nm, fontsize=6.7, color=col, rotation=90, va="bottom")
    ax.set_yscale("log")
    ax.set_xlim(23.85, 29.15)
    ax.set_ylim(0.03, 2e5)
    ax.set_xlabel(r"Rest-UV Continuum Magnitude $m_{\rm AB}(1500\,\mathrm{\AA})$")
    ax.set_ylabel("On-Source Exposure Time [hours, 3-shutter nod]")
    ax.set_title("JWST/NIRSpec Feasibility (Jakobsen+22 App. A.1)")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.3, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig5_systematics_and_exposure.png"))
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sb99-dir", default=".tmp/PC-010936/sb99_ssp")
    ap.add_argument("--bpass-dir", default=".tmp/PC-010936/bpass_fast")
    ap.add_argument("--results-dir", default=".tmp/PC-010936/results")
    ap.add_argument("--exp-json", default=".tmp/PC-010936/exposure_table.json")
    ap.add_argument("--fig-dir", default="submission/PC-010936/figures")
    args = ap.parse_args()
    os.makedirs(args.fig_dir, exist_ok=True)
    summary = json.load(open(os.path.join(args.results_dir, "summary.json")))
    exp_data = json.load(open(args.exp_json))
    sb99 = RE.load_sb99_grid(args.sb99_dir)
    has_bp = os.path.exists(os.path.join(args.bpass_dir, "bpass_v2.2.1_imf_chab300_bin_z020.npz"))
    bpass = RE.load_bpass_grid(args.bpass_dir) if has_bp else None
    fig1_degeneracy_and_profiles(sb99, bpass, summary, args.fig_dir)
    fig2_fisher_resolution_snr(summary, exp_data, args.fig_dir)
    fig3_joint_posteriors(os.path.join(args.results_dir, "contours.npz"), summary, args.fig_dir)
    fig4_roc_and_features(summary, args.fig_dir)
    fig5_systematics_and_exposure(summary, exp_data, args.fig_dir)
    print("Generated 5 figures in", args.fig_dir)

if __name__ == "__main__":
    main()
