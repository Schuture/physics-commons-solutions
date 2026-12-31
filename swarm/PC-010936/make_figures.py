#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-010936 (revised for continuous worst-case
f_esc=0 impostor search, converged refined 5D fitting grid, full pixel-level PRISM comparison with
stated noise floors & flux-calibration polynomials, and exact Jakobsen+22 Table 4 filter-specific
G140M/G140H F070LP & F100LP throughput and exposure times).
"""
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
import exposure_time as ET
import run_experiments as RE
import full_prism_grating as FPG

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.6,
    "axes.labelsize": 10.0,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "lines.linewidth": 1.6,
})


def fig1_degeneracy_and_profiles(sb99, bpass, summary, fig_dir):
    fpg = summary["full_prism_and_filters"]
    c6 = fpg["continuous_impostor_archetypes"]["A_adv_imp_cont_z6"]
    c6_chi2 = fpg["continuous_impostor_search"]["prism_only"]["z6"]["m25_matched"]["flr5_cal5"]["chi2"]

    fig = plt.figure(figsize=(14.4, 6.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.42], height_ratios=[1.05, 1.0], hspace=0.38, wspace=0.26)

    # Left panel: (beta_UV, EW_Hb) degeneracy plane showing AdvImp_sum, AdvImp_grid, and continuous AdvImp_cont
    ax = fig.add_subplot(gs[:, 0])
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
                ax.scatter([bs[idx]], [ews[idx]], color="#1f77b4", s=26, zorder=5)
                ax.text(bs[idx] - 0.015, ews[idx] + 3, f"{fe_m:.1f}", fontsize=7.5, color="#1f77b4", ha="right")

    if bpass is not None:
        fes = np.linspace(0, 1, 21)
        bs, ews = [], []
        for fe in fes:
            o = bpass.observe_model(0.004, 0.0, 1.0, fe, 0.0)
            bs.append(o["beta_uv"]); ews.append(o["ew_hb"])
        ax.plot(bs, ews, color="#17becf", lw=1.7, linestyle="-.", label="BPASS v2.2.1 bin, E(B-V)=0")

    for D, col, mk in [(3, "#ff7f0e", "o"), (5, "#d62728", "s"), (10, "#9467bd", "^"), (100, "#8c564b", "D")]:
        tqs = [2, 2.6, 4, 6, 8, 10, 15, 20, 30, 50]
        bs, ews = [], []
        for tq in tqs:
            o = sb99.observe_model(0.004, tq, D, 0.0, 0.0)
            bs.append(o["beta_uv"]); ews.append(o["ew_hb"])
        ax.plot(bs, ews, color=col, marker=mk, ms=3.8, lw=1.15, alpha=0.9, label=f"Quenched f=0, D={D}x")

    o_pos = sb99.observe_model(0.004, 0.0, 1.0, 0.55, 0.02)
    o_adv_sum = sb99.observe_model(0.002, 20.0, 5.0, 0.0, 0.0)
    o_adv_gr = sb99.observe_model(0.004, 6.0, 3.0, 0.0, 0.0)
    o_adv_ct = sb99.observe_model(c6["z_val"], c6["tq"], c6["D"], 0.0, c6["ebv"])
    ax.scatter([o_pos["beta_uv"]], [o_pos["ew_hb"]], s=135, marker="*", color="#0055cc", edgecolor="k", zorder=11, label="A1 leaker (f=0.55)")
    ax.scatter([o_adv_sum["beta_uv"]], [o_adv_sum["ew_hb"]], s=75, marker="X", color="#cc0000", edgecolor="k", zorder=10, label="AdvImp_sum (tq=20, D=5)")
    ax.scatter([o_adv_gr["beta_uv"]], [o_adv_gr["ew_hb"]], s=65, marker="D", color="#ff8800", edgecolor="k", zorder=10, label="AdvImp_grid (tq=6, D=3)")
    ax.scatter([o_adv_ct["beta_uv"]], [o_adv_ct["ew_hb"]], s=85, marker="P", color="#11aa44", edgecolor="k", zorder=12,
               label=f"AdvImp_cont (tq={c6['tq']:.2f}, D={c6['D']:.1f}, Z={c6['z_val']:.4f})")
    g25_b = [-2.58, -2.64, -2.56, -2.48, -2.59]
    g25_ew = [105, 83, 199, 67, 153]
    ax.scatter(g25_b, g25_ew, s=34, marker="p", color="gold", edgecolor="k", lw=0.6, zorder=9, label="Giovinazzo+25 Table 4")
    ax.errorbar([-2.80], [2.0], xerr=[0.20], fmt="v", color="black", ms=7, zorder=10, capsize=3, label="JADES-GS8-RL-1 (2501.09070)")

    ax.set_xlabel(r"Rest-UV Continuum Slope $\beta_{\rm UV}$ (Calzetti 1994 windows)")
    ax.set_ylabel(r"Rest-frame $\mathrm{EW}_0(\mathrm{H}\beta)$ [$\mathrm{\AA}$]")
    ax.set_title(r"Degeneracy Plane ($\beta_{\rm UV}$ vs. $\mathrm{EW}(\mathrm{H}\beta)$)")
    ax.set_xlim(-3.05, -2.15)
    ax.set_ylim(-5, 215)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", fontsize=6.9, framealpha=0.92)

    # Right top: FULL PIXEL-LEVEL PRISM ratio relative to A1 showing why continuous AdvImp_cont collapses residuals!
    ax1 = fig.add_subplot(gs[0, 1])
    pr6 = FPG.FullPrismGrid(sb99, 6.0, [0, 6, 20], [1, 3, 5], [0.002, 0.004], [0.0, 0.55], [0.0, 0.02], lam_rest_min=1300.0)
    y_a1 = pr6.observe_model(sb99, 0.004, 0.0, 1.0, 0.55, 0.02)
    y_sum = pr6.observe_model(sb99, 0.002, 20.0, 5.0, 0.0, 0.0)
    y_gr = pr6.observe_model(sb99, 0.004, 6.0, 3.0, 0.0, 0.0)
    y_ct = pr6.observe_model(sb99, c6["z_val"], c6["tq"], c6["D"], 0.0, c6["ebv"])
    sig5, _ = pr6.sigma_vec(y_a1, 25.0, 4.77, noise_floor=0.05)
    lr = pr6.lr_A
    ax1.axhline(0.0, color="#1f77b4", lw=1.0, ls="-")
    ax1.fill_between(lr, -100 * sig5 / y_a1, 100 * sig5 / y_a1, color="#1f77b4", alpha=0.14, label=r"$\pm 1\sigma$ PRISM (m=25, 4.77h, 5% floor)")
    ax1.plot(lr, 100 * (y_sum / y_a1 - 1.0), color="#cc0000", ls="--", lw=1.4, label=r"AdvImp_sum (tq=20, D=5): $\chi^2=20.9$")
    ax1.plot(lr, 100 * (y_gr / y_a1 - 1.0), color="#ff8800", ls=":", lw=1.5, label=r"AdvImp_grid (tq=6, D=3): $\chi^2=8.6$")
    ax1.plot(lr, 100 * (y_ct / y_a1 - 1.0), color="#11aa44", ls="-", lw=2.0,
             label=rf"AdvImp_cont (tq={c6['tq']:.2f}, D={c6['D']:.1f}, Z={c6['z_val']:.4f}): $\chi^2={c6_chi2:.2f}$")
    ax1.axvspan(3500, 4250, color="purple", alpha=0.08, lw=0)
    ax1.text(3875, 16.5, "Balmer jump\nvs. break", fontsize=7.2, ha="center", va="top", color="purple")
    ax1.set_xlim(1300, 6950)
    ax1.set_ylim(-12, 18)
    ax1.set_xlabel(rf"Rest Wavelength [$\mathrm{{\AA}}$] (z=6 PRISM/CLEAR, {pr6.n_pix} pixels)")
    ax1.set_ylabel(r"$(F_\nu / F_\nu^{\rm A1} - 1)$ [%]")
    ax1.set_title("Full Pixel-Level PRISM Residuals: Continuous tq~2.6 Myr Quench Nearly Erases Balmer/Color Signal")
    ax1.grid(alpha=0.22)
    ax1.legend(loc="lower right", fontsize=7.0, framealpha=0.92)

    # Right bottom: Rest-UV profiles at ACTUAL z=6 G140M/F070LP R(lambda)=610-898
    ax2 = fig.add_subplot(gs[1, 1])
    _, c_um, _, lr_uv, R_m = FPG.build_grating_pixel_grid("G140M_F070LP", 6.0, 1225.0, 1800.0)
    K_m = E.convolve_variable_R_matrix(o_pos["wave_uv"] * 7e-4, c_um, R_m, R_native=sb99.r_native)
    for lbl, ob, col, ls in [
        ("A1 leaker (f=0.55)", o_pos, "#1f77b4", "-"),
        ("AdvImp_sum (tq=20, D=5)", o_adv_sum, "#cc0000", "--"),
        (f"AdvImp_cont (tq={c6['tq']:.2f}, D={c6['D']:.1f})", o_adv_ct, "#11aa44", "-."),
    ]:
        f_b = K_m @ ob["flux_uv"]
        yn, _ = E.continuum_normalize_uv(lr_uv, f_b)
        ax2.plot(lr_uv, yn, color=col, ls=ls, lw=1.35, label=lbl)
    for lam0, vb, vr in RE.ISM_MASK_CENTERS:
        lo = lam0 * (1.0 - vb / E.C_KMS); hi = lam0 * (1.0 + vr / E.C_KMS)
        if 1225 <= lam0 <= 1650:
            ax2.axvspan(lo, hi, color="gray", alpha=0.20, lw=0)
    ax2.axvspan(1225, 1400, color="#ffbb78", alpha=0.14, lw=0, zorder=0)
    ax2.axvline(1400, color="#aa5500", ls=":", lw=1.1)
    ax2.text(1312, 1.15, "Lost in F100LP\n(<0.98 μm at z=6)", fontsize=7.0, color="#aa5500", ha="center", va="top")
    for lx, nm, yy in [(1240, "N V", 0.72), (1371, "O V", 0.72), (1400, "Si IV", 0.72), (1542, "C IV wind", 1.11), (1640, "He II", 1.11)]:
        ax2.text(lx, yy, nm, fontsize=7.3, ha="center", color="#333333")
    ax2.set_xlim(1225, 1655); ax2.set_ylim(0.68, 1.18)
    ax2.set_xlabel(r"Rest Wavelength [$\mathrm{\AA}$] (z=6 G140M/F070LP, $R(\lambda)=610\text{--}850$)")
    ax2.set_ylabel("Norm. Flux")
    ax2.set_title("Rest-UV Stellar Profiles at Real z=6 G140M/F070LP Resolution (gray = ISM-masked)")
    ax2.grid(alpha=0.2)
    ax2.legend(loc="lower right", fontsize=7.1, framealpha=0.92)

    fig.savefig(os.path.join(fig_dir, "fig1_degeneracy_and_profiles.png"))
    plt.close(fig)


def fig2_fisher_resolution_snr(summary, exp_data, fig_dir):
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.8))
    fpg = summary["full_prism_and_filters"]
    ff = fpg["fisher_full_prism"]

    # Panel A: Full Pixel-Level PRISM vs +G140M Fisher sigma(f_esc) across noise floor & calibration models
    ax = axes[0]
    cal_keys = ["flr0_amp", "flr2_cal5", "flr5_amp", "flr5_cal5", "flr5_free_quad", "flr10_cal10"]
    cal_lbls = ["0%\namp", "2%\ncal5%", "5%\namp", "5%\ncal5%", "5%\nfreeQ", "10%\ncal10%"]
    x = np.arange(len(cal_keys))
    for cname, col, mk, lbl in [
        ("A1_z6_Z02",  "#1f77b4", "o", "A1 z=6 (Z=0.2 Z☉) PRISM"),
        ("A1_z6_Z005", "#2ca02c", "^", "A1 z=6 (Z=0.05 Z☉) PRISM"),
        ("A1_z85_Z02", "#9467bd", "s", "A1 z=8.5 (full rank) PRISM"),
    ]:
        yp = [ff[cname]["modes"][k]["prism_sig_fesc"] for k in cal_keys]
        yj = [ff[cname]["modes"][k]["prism_plus_G140M_sig_fesc"] for k in cal_keys]
        ax.plot(x, yp, color=col, marker=mk, ms=5.0, ls="-", label=lbl)
        ax.plot(x, yj, color=col, marker=mk, ms=4.0, ls="--", alpha=0.75, label=lbl.replace("PRISM", "+G140M"))
    ax.set_xticks(x); ax.set_xticklabels(cal_lbls, fontsize=7.8)
    ax.set_yscale("log")
    ax.set_ylim(0.005, 0.35)
    ax.set_ylabel(r"Marginalized $\sigma(f_{\rm esc})$ (Cramér–Rao)")
    ax.set_title("Full Pixel-Level PRISM Fisher Bounds (m=25, Matched t)")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=6.5, loc="lower right", ncol=1)

    # Panel B: Fixed-SNR_resel resolution scaling (sigma(t_quench), ISM-masked)
    ax = axes[1]
    f0 = summary["fisher"]["A1_ongoing_Z02"]
    f85 = summary["fisher"]["A1_ongoing_z85"]
    f3 = summary["fisher"]["A3_mild_D5_tq10"]
    for fd, col, lbl in [
        (f0,  "#1f77b4", r"A1 z=6 (R=2700): $\sigma(t_q)$ [Myr]"),
        (f85, "#9467bd", r"A1 z=8.5 (DLA, R=2700): $\sigma(t_q)$"),
        (f3,  "#d62728", r"A3 D=5x, tq=10 (R=2700): $\sigma(t_q)$"),
    ]:
        rows = [r for r in fd["grid"] if r["R"] == 2700]
        ax.plot([r["snr_resel"] for r in rows], [r["sig_ism_masked"][0] for r in rows],
                color=col, marker="s", ms=4.5, label=lbl)
    rows_m3 = [r for r in f3["grid"] if r["R"] == 1000]
    ax.plot([r["snr_resel"] for r in rows_m3], [r["sig_ism_masked"][0] for r in rows_m3],
            color="#d62728", ls="--", marker="o", ms=3.5, label=r"A3 D=5x (R=1000): $\sigma(t_q)$")
    ax.axhline(5.0, color="gray", ls=":", lw=1.0)
    ax.text(3.2, 5.4, "5 Myr", fontsize=7.5, color="gray")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("SNR per FWHM resolution element")
    ax.set_ylabel(r"Marginalized $\sigma(t_{\rm quench})$ [Myr]")
    ax.set_title("Quenching-Time Precision vs. SNR (ISM-masked)")
    ax.set_ylim(0.1, 100)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.2, loc="upper right")

    # Panel C: FIXED JWST EXPOSURE TIME comparison on BOTH AdvImp_sum and continuous AdvImp_cont!
    ax = axes[2]
    fb = fpg["filter_wavelength_budget"]
    t_hrs = np.geomspace(1.0, 100.0, 40)
    for lbl, key, metric, col, ls in [
        ("z=6 G140M/F070LP vs origAdv",  "z6_G140M_F070LP_t10h",  "total_dchi2_vs_origAdv",  "#1f77b4", "-"),
        ("z=6 G140H/F070LP vs origAdv",  "z6_G140H_F070LP_t10h",  "total_dchi2_vs_origAdv",  "#1f77b4", ":"),
        ("z=6 G140M/F070LP vs contAdv",  "z6_G140M_F070LP_t10h",  "total_dchi2_vs_contAdv",  "#11aa44", "-"),
        ("z=6 G140H/F070LP vs contAdv",  "z6_G140H_F070LP_t10h",  "total_dchi2_vs_contAdv",  "#ff7f0e", "--"),
        ("z=8.5 G140M/F100LP vs contAdv","z85_G140M_F100LP_t10h", "total_dchi2_vs_contAdv",  "#9467bd", "-"),
        ("z=8.5 G140M/F100LP vs jointAdv","z85_G140M_F100LP_t10h","total_dchi2_vs_jointAdv", "#d62728", "-."),
    ]:
        d10 = fb[key][metric]
        ax.plot(t_hrs, d10 * (t_hrs / 10.0), color=col, ls=ls, label=f"{lbl} ({d10:.1f}@10h)")
    pr_c2 = fpg["continuous_impostor_search"]["prism_only"]["z6"]["m25_matched"]["flr5_cal5"]["chi2"]
    pr_fq = fpg["continuous_impostor_search"]["prism_only"]["z6"]["m25_matched"]["flr5_free_quad"]["chi2"]
    ax.axhline(pr_c2, color="black", ls=":", lw=1.2, label=f"Full PRISM (5%/5%, 4.77h) contAdv={pr_c2:.2f}")
    ax.axhline(pr_fq, color="gray", ls="--", lw=1.0, label=f"Full PRISM (freeQ, 4.77h) contAdv={pr_fq:.2f}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("On-Source Exposure Time [h, 3-shutter nod, m_AB=25]")
    ax.set_ylabel(r"Rest-UV $\Delta\chi^2$ (ISM-masked)")
    ax.set_title("Fixed-Time Grating Scaling vs. Continuous PRISM Floor")
    ax.set_ylim(0.3, 200)
    ax.axvline(4.77, color="gray", ls=":", lw=0.8); ax.axvline(10.0, color="gray", ls=":", lw=0.8)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=6.2, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_fisher_resolution_snr.png"))
    plt.close(fig)


def fig3_joint_posteriors(contours_npz, summary, fig_dir):
    cd = np.load(contours_npz)
    tq = cd["tq_grid_ref"]
    fe = cd["fesc_grid"]
    fpg = summary["full_prism_and_filters"]
    cstats = fpg["contour_stats"]
    c6 = fpg["continuous_impostor_archetypes"]["A_adv_imp_cont_z6"]
    archs = [
        ("A1_leaker_Z02",     "A1: Ongoing Leaker (tq=0, f=0.55)",                           0.0,      0.55),
        ("A_adv_imp_sum",     "AdvImp_sum (tq=20, D=5, f=0)",                                20.0,     0.00),
        ("A_adv_imp_cont_z6", f"AdvImp_cont (tq={c6['tq']:.2f}, D={c6['D']:.1f}, f=0)",      c6["tq"], 0.00),
        ("A5_RL1_burst",      "A5: JADES-GS8-RL-1 (z=8.5, tq=30, f=0.5)",                    30.0,     0.50),
    ]
    rows = [
        ("fullPRISM_cal5",              "PRISM_cal5",        "Full PRISM\n(5% flr, 5% cal, 10h)"),
        ("fullPRISM_cal5_plus_G140M",   "PRISM_cal5_G140M",  "PRISM (5%/5%)\n+ G140M (10h, ISM-m)"),
        ("fullPRISM_freeq_plus_G140M",  "PRISM_freeq_G140M", "PRISM (free quad)\n+ G140M (10h, ISM-m)"),
    ]
    fig, axes = plt.subplots(3, 4, figsize=(15.6, 9.5), sharex=True, sharey=True)
    for j, (ak, title, t_true, f_true) in enumerate(archs):
        for i, (ckey, skey, rlbl) in enumerate(rows):
            ax = axes[i, j]
            P = cd[f"{ckey}_{ak}"]
            ax.imshow(P.T, origin="lower", aspect="auto", cmap="viridis",
                      extent=[-0.5, len(tq) - 0.5, fe[0] - 0.025, fe[-1] + 0.025])
            idx_t = int(np.argmin(np.abs(tq - t_true)))
            ax.scatter([idx_t], [f_true], marker="*", s=130, color="#ff4444", edgecolor="white", lw=0.8, zorder=10)
            st = cstats[ak][skey]
            ax.text(0.03, 0.96, f"ln B12={st['logB12']:+.2f}\n⟨f⟩={st['f']:.2f}±{st['s']:.2f}\nP(Q)={st['pQ']:.2f}",
                    transform=ax.transAxes, va="top", ha="left", fontsize=7.4, color="white",
                    bbox=dict(boxstyle="round,pad=0.25", fc="black", alpha=0.58, lw=0))
            if i == 0:
                ax.set_title(title, fontsize=8.8)
            if j == 0:
                ax.set_ylabel(f"{rlbl}\nEscape fraction $f_{{\\rm esc}}$", fontsize=8.6)
            if i == 2:
                tick_idx = [0, 2, 3, 4, 6, 9, 11, 12, 14]
                ax.set_xticks(tick_idx)
                ax.set_xticklabels([f"{tq[x]:g}" for x in tick_idx], fontsize=7.6)
                ax.set_xlabel(r"Quenching lookback $t_{\rm quench}$ [Myr]")
    fig.suptitle(r"Converged 5D Posteriors (refined grid) $P(t_{\rm quench}, f_{\rm esc}\mid d)$ at $m_{\rm AB}=25$, $t=10$ h (z=6 G140M/F070LP; z=8.5 G140M/F100LP)", y=0.99, fontsize=11.0)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(os.path.join(fig_dir, "fig3_joint_posteriors_contours.png"))
    plt.close(fig)


def fig4_roc_and_features(summary, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.4))
    fpg = summary["full_prism_and_filters"]
    mc = fpg["matched_time_mc"]
    mc_coarse = fpg["coarse_grid_cont_impostor_mc"]

    # Left panel: Matched-Time 5D Bayes-Factor ROC/AUC against continuous AdvImp_cont (coarse vs refined, PRISM vs +G140M)
    ax = axes[0]
    cals = ["flr0_amp", "flr2_cal5", "flr5_cal5", "flr5_free_quad", "flr10_cal10"]
    xlbl = ["0%\namp", "2%\ncal5%", "5%\ncal5%", "5%\nfreeQ", "10%\ncal10%"]
    x = np.arange(len(cals))
    curves = [
        (mc,        "z6_origAdv_m25_t4p77h",  "prism_only", None,           "#1f77b4", "-",  "o", "z=6 origAdv tq=20 (4.77h): Full PRISM"),
        (mc_coarse, "z6_contAdv_m25_t4p77h",  "prism_only", None,           "#888888", ":",  "x", "z=6 contAdv tq=2.63 (4.77h): PRISM (coarse 176k)"),
        (mc,        "z6_contAdv_m25_t4p77h",  "prism_only", None,           "#d62728", "-",  "s", "z=6 contAdv (4.77h): Full PRISM (refined)"),
        (mc,        "z6_contAdv_m25_t10h",    "prism_only", None,           "#ff7f0e", "-.", "s", "z=6 contAdv (10h): Full PRISM (refined)"),
        (mc,        "z6_contAdv_m25_t10h",    "joint",      "G140M_F070LP", "#2ca02c", "--", "^", "z=6 contAdv (10h): PRISM + G140M/F070LP"),
        (mc,        "z6_contAdv_m25_t19h",    "joint",      "G140M_F070LP", "#006622", "-",  "^", "z=6 contAdv (19.1h): PRISM + G140M/F070LP"),
        (mc,        "z85_contAdv_m25_t10h",   "prism_only", None,           "#9467bd", "-.", "v", "z=8.5 contAdv (10h): Full PRISM (refined)"),
        (mc,        "z85_contAdv_m25_t10h",   "joint",      "G140M_F100LP", "#9467bd", "--", "v", "z=8.5 contAdv (10h): PRISM + G140M/F100LP"),
    ]
    for src, mkey, kind, gname, col, ls, mk, lbl in curves:
        if kind == "prism_only":
            ys = [src[mkey]["prism_only"][c]["auc_B12"] for c in cals]
        else:
            ys = [src[mkey]["joint"][c][gname]["auc_B12"] for c in cals]
        ax.plot(x, ys, color=col, ls=ls, marker=mk, ms=5.2, label=lbl)
    g_uv4 = mc["z6_contAdv_m25_t4p77h"]["gratings_alone"]["G140M_F070LP"]["auc_NP_uv_only"]
    ax.axhline(g_uv4, color="#17becf", ls="--", lw=1.1, label=f"G140M/F070LP UV-only NP (4.77h, contAdv={g_uv4:.3f})")
    ax.set_xticks(x); ax.set_xticklabels(xlbl, fontsize=8.5)
    ax.set_ylim(0.58, 1.02)
    ax.set_ylabel("5D Bayes-Factor ROC / AUC (N_MC = 200)")
    ax.set_title("Matched-Time Separation vs. Continuous tq~2.6 Myr Impostor (m_AB=25)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=6.7, loc="lower left")

    # Right panel: Exact Jakobsen+22 Filter-Specific Per-Feature Delta-chi^2 at z=6, m=25, t=10h (origAdv vs contAdv)
    ax = axes[1]
    fb = fpg["filter_wavelength_budget"]
    f07_o = fb["z6_G140M_F070LP_t10h"]["features_vs_origAdv"]
    f07_c = fb["z6_G140M_F070LP_t10h"]["features_vs_contAdv"]
    f10_c = fb["z6_G140M_F100LP_t10h"]["features_vs_contAdv"]
    feats = [k for k in RE.FEATURES.keys() if k != "CIV_full"]
    feats.sort(key=lambda k: max(f07_o[k], f07_c[k]), reverse=True)
    y = np.arange(len(feats))
    v_o  = [max(f07_o[k], 1e-4) for k in feats]
    v_c7 = [max(f07_c[k], 1e-4) for k in feats]
    v_c1 = [max(f10_c[k], 1e-4) for k in feats]
    ax.barh(y - 0.25, v_o,  height=0.24, color="#1f77b4", alpha=0.85, label=f"G140M/F070LP vs origAdv (tot={fb['z6_G140M_F070LP_t10h']['total_dchi2_vs_origAdv']:.1f})")
    ax.barh(y,        v_c7, height=0.24, color="#11aa44", label=f"G140M/F070LP vs contAdv (tot={fb['z6_G140M_F070LP_t10h']['total_dchi2_vs_contAdv']:.1f})")
    ax.barh(y + 0.25, v_c1, height=0.24, color="#ff7f0e", label=f"G140M/F100LP vs contAdv (tot={fb['z6_G140M_F100LP_t10h']['total_dchi2_vs_contAdv']:.1f})")
    ax.set_yticks(y)
    yl = [f"{k} [F070 only]" if k in ("NV_1240", "CIII_1247", "SiIII_1298", "FeV_1355", "OV_1371")
          else (f"{k} [F100 only]" if k == "FeIII_1950" else k) for k in feats]
    ax.set_yticklabels(yl, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlim(1e-2, max(v_o + v_c7) * 2.5)
    ax.set_xlabel(r"Per-feature $\Delta\chi^2$ (z=6, m=25, t=10 h, ISM-masked)")
    ax.set_title("Filter-Specific Feature Budget: origAdv vs. Continuous contAdv")
    ax.grid(alpha=0.25, axis="x", which="both")
    ax.legend(fontsize=7.1, loc="lower right")

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_roc_auc_and_features.png"))
    plt.close(fig)


def fig5_systematics_and_exposure(summary, exp_data, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.4))

    ax = axes[0]
    items = []
    ps = summary["full_prism_and_filters"]["full_prism_systematics"]
    for k in ["SMC_dust_A1_e002", "Uniform_dust_A1", "tform20_A1", "tform200_A1", "ISM_unmodeled_A1",
              "BPASS_bin_A1_in_SB99", "BPASS_bin_imp10_in_SB99"]:
        if k in ps:
            v = ps[k]
            items.append((f"PRISM: {k}", v["fesc_mean"] - v["true_fesc"], v["fesc_std"], "#2ca02c"))
    for k in ["SB99_v40_Z002_leaker", "SB99_v40_Z002_impD10", "SMC_dust_A1_leaker", "tform20_A1_leaker",
              "ISM_unmodeled_A1", "ISM_outflow500_A1"]:
        if k in summary["sb99_systematics"]:
            v = summary["sb99_systematics"][k]
            items.append((f"Grating: {k}", v["fesc_mean"] - v["true_fesc"], v["fesc_std"], "#1f77b4"))
    if "bpass_systematics" in summary:
        for k in ["sin_z004_leaker", "sin_z004_imp10", "v23_a04_z4_leaker", "CROSS_BPASS_in_SB99_A1_leaker_Z02"]:
            if k in summary["bpass_systematics"]:
                v = summary["bpass_systematics"][k]
                items.append((f"BP Grating: {k}", v["fit_f"] - v["true_f"], v["fit_f_std"], "#d62728"))
    labels = [x[0] for x in items]
    diffs = [x[1] for x in items]
    errs = [x[2] for x in items]
    cols = [x[3] for x in items]
    y = np.arange(len(items))
    ax.errorbar(diffs, y, xerr=errs, fmt="none", ecolor="gray", elinewidth=1.0, capsize=2)
    ax.scatter(diffs, y, c=cols, s=42, zorder=5)
    ax.axvline(0.0, color="black", lw=1.0)
    ax.axvspan(-0.1, 0.1, color="#2ca02c", alpha=0.10)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel(r"Inferred Bias $\langle f_{\rm esc}\rangle - f_{\rm esc}^{\rm true}$")
    ax.set_title("Astrophysical & Model-Mismatch Bias (Full PRISM vs. Grating)")
    ax.grid(alpha=0.25, axis="x")
    handles = [
        Patch(facecolor="#2ca02c", label="Full PRISM (flr 5%, cal 5%, ref grid)"),
        Patch(facecolor="#1f77b4", label="SB99 Grating (ISM-masked)"),
        Patch(facecolor="#d62728", label="BPASS vars / cross-engine"),
    ]
    ax.legend(handles=handles, fontsize=7.2, loc="upper right")

    ax = axes[1]
    tbl = exp_data["table"]
    plot_modes = [
        ("G140M_F070LP_z6_1500A",           "#1f77b4", "-",  "o", "G140M/F070LP z=6 @1500 Å (PCE=0.45, R=749)"),
        ("G140M_F070LP_z6_1240A",           "#1f77b4", "--", "s", "G140M/F070LP z=6 @N V 1240 (PCE=0.22, R=619)"),
        ("G140M_F100LP_z6_1500A",           "#17becf", "-.", "^", "G140M/F100LP z=6 @1500 Å (loses N V)"),
        ("G140M_DUAL_F070LP_F100LP_z6_1500A","#9467bd",":",  "D", "G140M DUAL F070+F100 z=6 @1500 Å"),
        ("G140M_F100LP_z85_1500A",          "#ff7f0e", "-",  "o", "G140M/F100LP z=8.5 @1500 Å (PCE=0.54, R=1016)"),
        ("G140H_F100LP_z85_1500A",          "#d62728", "--", "s", "G140H/F100LP z=8.5 @1500 Å (PCE=0.51, R=2741)"),
        ("PRISM_CLEAR_z6_1500A",            "#2ca02c", ":",  "v", "PRISM/CLEAR z=6 @1500 Å (PCE=0.54, R=31)"),
    ]
    for mn, col, ls, mk, lbl in plot_modes:
        rows = tbl[mn]["rows"]
        ax.plot([r["m_AB"] for r in rows], [r["SNR10_nod"] for r in rows], color=col, ls=ls, marker=mk, ms=3.3, label=lbl)

    ax.axhline(10, color="gray", ls="--", lw=0.9); ax.text(26.15, 7.0, "10 h (deep)", fontsize=7.5, color="gray", va="top")
    ax.axhline(100, color="gray", ls=":", lw=0.9); ax.text(24.05, 118, "100 h (ultra-deep)", fontsize=7.5, color="gray")
    for xm, nm, col, yy in [(24.00, "A2744-2756\n(brightest G+25)", "#0055cc", 0.02),
                            (24.79, "CAPERS\n24063", "#0055cc", 0.02),
                            (27.72, "JADES-GS8\n-RL-1", "#aa0000", 0.02)]:
        ax.axvline(xm, color=col, ls=":", lw=0.8, alpha=0.6)
        ax.text(xm + 0.04, yy, nm, fontsize=6.6, color=col, rotation=90, va="bottom")
    ax.set_yscale("log")
    ax.set_xlim(23.85, 29.15)
    ax.set_ylim(0.012, 1.2e5)
    ax.set_xlabel(r"Rest-UV Continuum Magnitude $m_{\rm AB}(1500\,\mathrm{\AA})$")
    ax.set_ylabel("On-Source Exposure Time for SNR_FWHM=10 [h, 3-shutter nod]")
    ax.set_title("Filter-Specific JWST/NIRSpec Feasibility (Jakobsen+22 Table 4)")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=6.6, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig5_systematics_and_exposure.png"))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sb99-dir", default=".tmp/sb99_ssp")
    ap.add_argument("--bpass-dir", default="submission/data/bpass_fast")
    ap.add_argument("--results-dir", default="submission/results")
    ap.add_argument("--exp-json", default="submission/results/exposure_table.json")
    ap.add_argument("--fig-dir", default="submission/figures")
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
    print("Generated 5 revised figures in", args.fig_dir)


if __name__ == "__main__":
    main()
