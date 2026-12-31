#!/usr/bin/env python3
"""
Generate publication-grade figures for PC-000089:
  1. fig1_energetics_twoscale.png:
     - Left: Supernova late-stage energy deficit (Thornton+1998 astro-ph/9706175 Sec 4 residual thermal
       and total kinetic+thermal energy at 13 t_0) vs. corrected Kim & Ostriker (2015, arXiv:1410.1537)
       & Martizzi+2015 (arXiv:1409.4425) scalar terminal momentum budget (p_SN / p_esc at f_gas=0.30)
       across all 12 measured-morphology JWST spec-z QGs, flagging the 11/12 cores above KO15's
       simulated 0.1-100 cm^-3 range.
     - Right: Candidate AGN core-clearing BH mass vs stellar mass colored by two-scale ratio
       R_ch = E_bind,core / E_bind,halo, benchmarked against GS-9209 (log M_BH = 8.7 +- 0.1).
  2. fig2_abundance_frontier.png:
     - Left: Comoving quenched galaxy number density n_Q(z) across z = 2..8 vs RUBIES, JADES,
       PRIMER z~6 dual constraints, RUBIES-UDS-QG-z7, and FLARES (-7.92, 2.12 dex gap).
     - Middle: Map A two-sided 95% CL feasibility corridor in (eps_star,FFB, f_duty*mdot) across
       M_seed = 1e2..1e5 Msun, exposing the FFB Self-Trap & PRIMER z~6 overproduction wall.
     - Right: Map B two-sided 95% CL corridor in (log M_h,onset^hi, f_duty*mdot) bounded between
       Bower+2017 FLARES underproduction (right) and PRIMER z~6 overproduction (left).
"""

import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RES_JSON = os.path.join(SCRIPT_DIR, "feasibility_results.json")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.linewidth": 1.0,
})


def make_fig1(res):
    gals = res["individual_galaxies"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 6.0), gridspec_kw={"width_ratios": [1.08, 1.0]})

    # --- Panel A: Horizontal dot chart across all 12 measured-morphology spec-z QGs ---
    y_pos = np.arange(len(gals))[::-1]
    labels = [f"{g['id']} (z={g['z_spec']:.2f})" for g in gals]
    e_th = np.array([g["E_SN_T98_th_over_Ecore"] for g in gals])
    e_tot = np.array([g["E_SN_T98_tot_over_Ecore"] for g in gals])
    p_ko15 = np.array([g["p_SN_over_p_esc_KO15"] for g in gals])
    p_m15 = np.array([g["p_SN_over_p_esc_M15_inhom"] for g in gals])
    in_ko15 = np.array([g["in_KO15_density_range"] for g in gals], dtype=bool)
    in_t98 = np.array([g["in_T98_density_range"] for g in gals], dtype=bool)

    ax1.axvspan(1.5e-3, 1.0, color="#fde8e8", alpha=0.40, zorder=0)
    ax1.axvspan(1.0, 26.0, color="#eff6ff", alpha=0.45, zorder=0)
    ax1.axvline(1.0, color="#374151", ls="--", lw=1.5, zorder=1)
    ax1.text(0.84, len(gals) + 0.25, "← Energy deficit (< 1)\n(6/12 $>1330\\,{\\rm cm}^{-3}$)", color="#991b1b", fontsize=7.4,
             ha="right", va="top", fontweight="bold")
    ax1.text(1.18, len(gals) + 0.25,
             "Scalar $p_{\\rm SN}/p_{\\rm esc}>1$\n(11/12 $>100\\,{\\rm cm}^{-3}$; $\\neq$ clearing)",
             color="#1e3a8a", fontsize=7.4, ha="left", va="top", fontweight="bold")

    for i, y in enumerate(y_pos):
        ax1.plot([e_th[i], p_ko15[i]], [y, y], color="#9ca3af", lw=0.9, alpha=0.75, zorder=2)

    ax1.scatter(e_th[in_t98], y_pos[in_t98], s=46, facecolor="#b91c1c", edgecolor="white", lw=0.6, zorder=4,
                label=r"$E_{\rm SN,T98,th}/E_{\rm bind,core}$ ($n_0\leq 1330\,{\rm cm}^{-3}$)")
    ax1.scatter(e_th[~in_t98], y_pos[~in_t98], s=44, facecolor="white", edgecolor="#b91c1c", lw=1.4, zorder=4,
                label=r"$E_{\rm SN,T98,th}/E_{\rm bind,core}$ (extrap., $n_0>1330$)")
    ax1.scatter(e_tot[in_t98], y_pos[in_t98], s=40, facecolor="#f59e0b", edgecolor="#92400e", lw=0.7, marker="s", zorder=3,
                label=r"$E_{\rm SN,T98,tot}/E_{\rm bind,core}$ ($n_0\leq 1330\,{\rm cm}^{-3}$)")
    ax1.scatter(e_tot[~in_t98], y_pos[~in_t98], s=40, facecolor="white", edgecolor="#d97706", lw=1.4, marker="s", zorder=3,
                label=r"$E_{\rm SN,T98,tot}/E_{\rm bind,core}$ (extrap., $n_0>1330$)")
    ax1.scatter(p_m15, y_pos, s=42, color="#0f766e", marker="^", alpha=0.88, zorder=4,
                label=r"$p_{\rm SN}/p_{\rm esc}$ (M15 inhom., $\leq 10^4\,{\rm cm}^{-3}$)")
    ax1.scatter(p_ko15[in_ko15], y_pos[in_ko15], s=58, facecolor="#1d4ed8", edgecolor="#1e3a8a",
                lw=1.2, marker="D", zorder=5,
                label=r"$p_{\rm SN}/p_{\rm esc}$ (KO15, $n_{\rm H}\leq 100\,{\rm cm}^{-3}$)")
    ax1.scatter(p_ko15[~in_ko15], y_pos[~in_ko15], s=54, facecolor="white", edgecolor="#1d4ed8",
                lw=1.5, marker="D", zorder=5,
                label=r"$p_{\rm SN}/p_{\rm esc}$ (KO15 extrap., $n_{\rm H}>100\,{\rm cm}^{-3}$)")

    ax1.set_xscale("log")
    ax1.set_xlim(1.5e-3, 26.0)
    ax1.set_ylim(-3.6, len(gals) + 0.65)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.8)
    ax1.set_xlabel(r"Supernova Budget / Compact Core Requirement ($f_{\rm gas}=0.30$)")
    ax1.set_title(r"(a) SN Energy Deficit vs. Scalar Momentum Budget (12 Measured-$r_e$ QGs)")
    ax1.grid(axis="x", ls=":", alpha=0.5)
    ax1.legend(loc="lower center", ncol=2, framealpha=0.95, fontsize=6.4, columnspacing=0.7, handletextpad=0.3)

    # --- Panel B: Required core-clearing M_BH vs M_*, colored by two-scale ratio R_ch ---
    lmstar = np.array([g["log_mstar"] for g in gals])
    lmbh_req = np.array([g["log_MBH_req_core"] for g in gals])
    rch = np.array([g["R_ch_Ecore_over_Ehalo"] for g in gals])

    xline = np.linspace(10.05, 11.30, 100)
    ax2.plot(xline, xline - 2.70, ls=":", color="#6b7280", lw=1.2, label=r"Local $M_{\rm BH}/M_\star = 0.002$ (KH13)")
    ax2.plot(xline, xline - 2.00, ls="--", color="#374151", lw=1.2, label=r"$M_{\rm BH}/M_\star = 0.01$")
    ax2.plot(xline, xline - 1.52, ls="-.", color="#4b5563", lw=1.0, alpha=0.7, label=r"High-$z$ ceiling $M_{\rm BH}/M_\star = 0.03$")

    sc = ax2.scatter(lmstar, lmbh_req, c=np.log10(rch), cmap="viridis", vmin=-1.0, vmax=0.6,
                     s=78, edgecolor="black", lw=0.7, zorder=4, label=r"Required $M_{\rm BH,req}^{\rm core}$ ($\epsilon_{\rm fb}=0.05$)")

    # Observed GS-9209 BLR BH mass (Carnall+2023b: log M_BH = 8.7 +- 0.1 at log M* = 10.58)
    ax2.errorbar(10.58, 8.70, yerr=0.10, fmt="*", color="#dc2626", ms=15, markeredgecolor="black",
                 markeredgewidth=0.7, capsize=3, lw=1.4, zorder=6, label=r"GS-9209 obs. $\log M_{\rm BH}=8.7\pm 0.1$")
    # Connect GS-9209 prediction to observed value
    gs_rec = [g for g in gals if g["id"] == "GS-9209"][0]
    ax2.annotate("", xy=(10.58, 8.60), xytext=(10.58, gs_rec["log_MBH_req_core"] + 0.05),
                 arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.2, ls="--"))
    ax2.text(10.56, 8.08, "GS-9209 obs. BH\nexceeds core & halo floors\n(maint. $\\lambda_{\\rm maint}=0.0024$)",
             fontsize=7.6, color="#991b1b", ha="right", va="center")

    # Selective non-overlapping labels for key benchmarks (proper math typography, updated post-fix values)
    by_id = {g["id"]: g for g in gals}
    annots = {
        "RUBIES-UDS-QG-z7":     (by_id["RUBIES-UDS-QG-z7"]["log_mstar"], by_id["RUBIES-UDS-QG-z7"]["log_MBH_req_core"], (10.12, 6.45), "RQG-z7 ($z=7.29$)\nMg II outflow", "left"),
        "RUBIES-EGS-QG-1":      (by_id["RUBIES-EGS-QG-1"]["log_mstar"], by_id["RUBIES-EGS-QG-1"]["log_MBH_req_core"], (10.80, 8.32), "RUBIES-EGS-QG-1\n($n=8.8, z_q=8.6$)", "right"),
        "PRIMER-EXCELS-109760": (by_id["PRIMER-EXCELS-109760"]["log_mstar"], by_id["PRIMER-EXCELS-109760"]["log_MBH_req_core"], (11.24, 8.42), rf"EXCELS-109760" + "\n" + rf"($\mathcal{{R}}_{{\rm ch}}={by_id['PRIMER-EXCELS-109760']['R_ch_Ecore_over_Ehalo']:.1f}$)", "right"),
        "JADES-80660":          (by_id["JADES-80660"]["log_mstar"], by_id["JADES-80660"]["log_MBH_req_core"], (10.48, 6.48), "JADES-80660\n($r_e=1.6$ kpc)", "left"),
        "ZF-UDS-7329":          (by_id["ZF-UDS-7329"]["log_mstar"], by_id["ZF-UDS-7329"]["log_MBH_req_core"], (11.06, 7.28), "ZF-UDS-7329", "center"),
    }
    for gid, (gx, gy, (tx, ty), txt, ha_align) in annots.items():
        ax2.annotate(txt, xy=(gx, gy), xytext=(tx, ty), fontsize=7.7,
                     arrowprops=dict(arrowstyle="-", color="#4b5563", lw=0.8),
                     ha=ha_align, va="center")

    cb = plt.colorbar(sc, ax=ax2, pad=0.02)
    cb.set_label(r"$\log_{10}(\mathcal{R}_{\rm ch}) = \log_{10}(E_{\rm bind,core}/E_{\rm bind,halo})$")

    ax2.set_xlim(10.08, 11.28)
    ax2.set_ylim(6.25, 9.35)
    ax2.set_xlabel(r"$\log_{10}(M_\star / M_\odot)$")
    ax2.set_ylabel(r"$\log_{10}(M_{\rm BH} / M_\odot)$")
    ax2.set_title("(b) Candidate AGN Core-Clearing BH Mass & Two-Scale Ratio")
    ax2.grid(ls=":", alpha=0.5)
    ax2.legend(loc="upper left", framealpha=0.94, fontsize=7.6)

    plt.tight_layout()
    out_p = os.path.join(SCRIPT_DIR, "fig1_energetics_twoscale.png")
    plt.savefig(out_p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_p}")


def make_fig2(res):
    ca = res["cosmological_abundance"]
    sc = ca["scenarios"]
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.2, 5.4), gridspec_kw={"width_ratios": [1.18, 1.0, 1.0]})

    # --- Panel A: n_Q(z) across z = 2..8 vs ALL 2024-2026 JWST bins + FLARES ---
    # Thick curves: M* > 10^10.0 (matching JADES & Weibel+25); thin blue curve: S2 at M* > 10^10.5 (matching RUBIES)
    z_c = np.array(sc["S0_FLARES_EAGLE_ref"]["z_curve"])
    styles = [
        ("S0_FLARES_EAGLE_ref",   "#6b7280", "--", 1.8, "S0: FLARES/EAGLE ref"),
        ("S1_FFB_only_SelfTrap",  "#dc2626", ":",  2.0, "S1: FFB-only Self-Trap"),
        ("S2_SupEd_stdSF",        "#1d4ed8", "-",  2.4, r"S2: Slim-disk $\dot{m}=3.0$ ($M_\star>10^{10}$)"),
        ("S3_ModFFB_ModOn_Heavy", "#0f766e", "-",  1.9, r"S3: Mod. FFB + $\dot{m}=2.4$"),
        ("S5_HiFFB_LoOn_Overprd", "#d97706", "-.", 1.8, "S5: Extreme FFB+Unlock"),
    ]
    for key, col, ls, lw, lab_base in styles:
        c2_val = sc[key]["chi2_total"]
        lab = rf"{lab_base} ($\chi^2={c2_val:.1f}$)"
        y105 = np.array(sc[key]["log_nQ_M10p5_curve"])
        y100 = np.array(sc[key]["log_nQ_M10p0_curve"])
        ax1.plot(z_c, y100, color=col, ls=ls, lw=lw, label=lab, zorder=3)
        if key == "S2_SupEd_stdSF":
            ax1.plot(z_c, y105, color=col, ls=ls, lw=1.1, alpha=0.55, zorder=2,
                     label=r"S2 ($M_\star>10^{10.5}$, vs. RUBIES)")

    # Observations
    # RUBIES Zhang+25 (M* > 10^10.5; exact log10 statistical errors from jwst_qg_number_densities.csv)
    ax1.errorbar([2.5, 3.5, 4.5], [math.log10(7.70e-5), math.log10(2.74e-5), math.log10(1.26e-5)],
                 yerr=[[0.12, 0.08, 0.16], [0.21, 0.12, 0.26]], fmt="o", color="black", ms=6, capsize=3,
                 zorder=6, label=r"RUBIES ($M_\star>10^{10.5}$, Zhang+25)")
    # JADES Baker+25 (M* > 10^10.0)
    ax1.errorbar([4.58], [math.log10(1.28e-5)], yerr=[[0.18], [0.22]], fmt="s", color="#2563eb", ms=6, capsize=3,
                 zorder=6, label=r"JADES ($M_\star>10^{10.0}$, Baker+25)")
    # PRIMER z~6 dual constraints (Yang+25: n ~ 2e-6 for 9.5<logM*<10.6; n < 1e-6 at z>6 for logM*>10.6)
    ax1.errorbar([6.0], [math.log10(2.0e-6)], yerr=0.30, fmt="^", color="#059669", ms=7, capsize=3,
                 zorder=6, label=r"PRIMER ($9.5<\log M_\star<10.6$, $2\times 10^{-6}$, Yang+25)")
    ax1.annotate("", xy=(6.0, -6.75), xytext=(6.0, -6.00),
                 arrowprops=dict(arrowstyle="->", color="#047857", lw=1.8), zorder=6)
    ax1.scatter([6.0], [-6.00], marker="v", s=55, color="#047857", zorder=7,
                label=r"PRIMER UL ($M_\star>10^{10.6}$, $<-6.0$)")
    # RUBIES-UDS-QG-z7 (Weibel+25)
    ax1.errorbar([7.29], [-5.80], yerr=[[0.80], [0.50]], fmt="*", color="#dc2626", ms=13,
                 markeredgecolor="black", markeredgewidth=0.7, capsize=3, lw=1.5, zorder=8,
                 label=r"RQG-z7 ($z=7.29$, Weibel+25)")
    # FLARES hydro benchmark (Turner+26)
    ax1.errorbar([7.29], [-7.92], yerr=[[0.76], [0.52]], fmt="s", mfc="white", mec="#4b5563", mew=1.6,
                 ecolor="#4b5563", ms=7, capsize=3, zorder=7, label=r"FLARES ($z=7.3$, Turner+26)")
    ax1.annotate("", xy=(7.45, -5.85), xytext=(7.45, -7.85),
                 arrowprops=dict(arrowstyle="<->", color="#7c2d12", lw=1.3))
    ax1.text(7.50, -8.35, "2.12 dex\nFLARES\ngap", fontsize=7.8, color="#7c2d12", va="center", fontweight="bold")

    ax1.set_xlim(2.0, 8.05)
    ax1.set_ylim(-11.2, -3.2)
    ax1.set_xlabel(r"Redshift $z$")
    ax1.set_ylabel(r"$\log_{10}\,[n_Q(z)\;/\;\mathrm{Mpc}^{-3}]$")
    ax1.set_title(r"(a) Quenched Abundance $n_Q(z)$ vs. JWST & FLARES")
    ax1.grid(ls=":", alpha=0.5)
    ax1.legend(loc="lower left", fontsize=6.6, framealpha=0.92, ncol=1)

    # --- Panel B: Map A (eps_star_ffb vs mdot_eff) 2D Delta chi2 <= 5.99 + 2sigma gated corridor ---
    ma4 = ca["frontier_map_A"]["Mseed_1e4"]
    eg = np.array(ma4["eps_grid"])
    mg = np.array(ma4["md_grid"])
    c2_4 = np.array(ma4["chi2_grid"]).T
    c2_4min = ma4["best_point"]["chi2"]
    dc2_4 = np.clip(c2_4 - c2_4min, 0.0, 100.0)
    dlevels = [0.0, 2.30, 5.99, 11.83, 25.0, 50.0, 100.0]
    cf = ax2.contourf(eg, mg, dc2_4, levels=dlevels, cmap="YlGnBu_r", extend="max", alpha=0.85)
    # Overlay gated 2D 95% CL (Delta chi2 <= 5.99 AND per-bin 2sigma gates) across M_seed = 1e2..1e5
    seed_styles = [
        ("Mseed_1e5", "#111827", "-",  2.2, r"$M_{\rm seed}=10^5\,M_\odot$ ($\Delta\chi^2\leq 5.99$ + $2\sigma$)"),
        ("Mseed_1e4", "#1d4ed8", "-",  2.2, r"$M_{\rm seed}=10^4\,M_\odot$"),
        ("Mseed_1e3", "#059669", "--", 2.0, r"$M_{\rm seed}=10^3\,M_\odot$"),
        ("Mseed_1e2", "#dc2626", ":",  2.0, r"$M_{\rm seed}=10^2\,M_\odot$ (none $\leq 4.5$)"),
    ]
    handles_b = []
    for sk, scol, sls, slw, slab in seed_styles:
        ms_d = ca["frontier_map_A"][sk]
        c2_s = np.array(ms_d["chi2_grid"]).T
        z7_s = np.array(ms_d["log_nQ_z7p3"]).T
        z6h_s = np.array(ms_d["log_nQ_z6hi"]).T
        z6l_s = np.array(ms_d["log_nQ_z6lo"]).T
        gated = ((c2_s - ms_d["best_point"]["chi2"]) <= 5.99) & (z7_s >= -7.10) & (z6h_s <= -5.40) & (z6l_s >= -6.30) & (z6l_s <= -5.10)
        if np.any(gated):
            ax2.contour(eg, mg, gated.astype(float), levels=[0.5], colors=[scol], linestyles=[sls], linewidths=[slw])
        handles_b.append(Line2D([0], [0], color=scol, ls=sls, lw=slw, label=slab))

    ax2.axhline(1.0, color="#991b1b", ls=":", lw=1.2)
    ax2.text(0.15, 1.07, "Eddington limit", color="#991b1b", fontsize=7.8, ha="left")
    ax2.text(0.24, 0.72, "Disfavored in model\n(FFB Self-Trap / FLARES)", color="#7f1d1d", fontsize=7.4,
             ha="center", fontweight="bold", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax2.text(0.542, 3.35, "PRIMER $z\\sim 6$\noverproduction\nwall", color="#78350f", fontsize=7.6,
             ha="center", fontweight="bold", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.88))
    ax2.set_xlabel(r"High-$z$ Baryon Efficiency $\epsilon_{\star,\rm FFB}$")
    ax2.set_ylabel(r"Effective Slim-Disk Accretion Rate $\dot{m}_{\rm eff} = f_{\rm duty}\dot{m}$")
    ax2.set_title(r"(b) Gated 95% CL Corridor ($\log M_{h,\rm onset}^{\rm hi}=11.30$)")
    ax2.legend(handles=handles_b, loc="lower right", fontsize=7.1, framealpha=0.92)
    ax2.grid(ls=":", alpha=0.4)

    # --- Panel C: Map B (logMc_hi vs mdot_eff) 2D Delta chi2 <= 5.99 + 2sigma gated corridor ---
    mb = ca["frontier_map_B"]
    mcg = np.array(mb["logMc_hi_grid"])
    mgb = np.array(mb["md_grid"])
    c2_b = np.array(mb["chi2_grid"]).T
    bp_b = mb["best_point"]
    dc2_b = np.clip(c2_b - bp_b["chi2"], 0.0, 100.0)
    z7_b = np.array(mb["log_nQ_z7p3"]).T
    z6h_b = np.array(mb["log_nQ_z6hi"]).T
    z6l_b = np.array(mb["log_nQ_z6lo"]).T
    gated_b = ((c2_b - bp_b["chi2"]) <= 5.99) & (z7_b >= -7.10) & (z6h_b <= -5.40) & (z6l_b >= -6.30) & (z6l_b <= -5.10)
    cf3 = ax3.contourf(mcg, mgb, dc2_b, levels=dlevels, cmap="YlGnBu_r", extend="max", alpha=0.85)
    if np.any(gated_b):
        ax3.contour(mcg, mgb, gated_b.astype(float), levels=[0.5], colors=["#111827"], linewidths=[2.4])
    ax3.scatter([bp_b["logMc_hi"]], [bp_b["mdot_eff"]], marker="*", s=160, color="#fbbf24",
                edgecolor="black", lw=0.8, zorder=6, clip_on=False, label=rf"Best fit ($\chi^2_{{\min}}={bp_b['chi2']:.1f}$)")
    ax3.axhline(1.0, color="#991b1b", ls=":", lw=1.2)
    ax3.text(10.78, 3.25, "PRIMER $z\\sim 6$\noverproduction\n(onset too early)", color="#78350f", fontsize=8.0,
             ha="center", fontweight="bold", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax3.text(11.55, 1.55, "Bower+17 /\nFLARES\nbottleneck", color="#7f1d1d", fontsize=8.0,
             ha="center", fontweight="bold", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax3.text(11.35, 3.65, "Gated\n95% CL", color="white", fontsize=8.4, ha="center", fontweight="bold")

    cb3 = plt.colorbar(cf3, ax=ax3, pad=0.02)
    cb3.set_label(r"$\Delta\chi^2 = \chi^2 - \chi^2_{\min}$ (2D 95% CL $= 5.99$)")
    ax3.set_xlabel(r"High-$z$ BH-Onset Halo Mass $\log_{10}(M_{h,\rm onset}^{\rm hi}/M_\odot)$")
    ax3.set_ylabel(r"Effective Slim-Disk Accretion Rate $\dot{m}_{\rm eff}$")
    ax3.set_title(r"(c) Onset vs. Growth ($\epsilon_{\star,\rm FFB}=0.22, M_{\rm seed}=10^4$)")
    ax3.legend(loc="lower left", fontsize=8.0, framealpha=0.92)
    ax3.grid(ls=":", alpha=0.4)

    plt.tight_layout()
    out_p = os.path.join(SCRIPT_DIR, "fig2_abundance_frontier.png")
    plt.savefig(out_p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_p}")


def main():
    with open(RES_JSON) as f:
        res = json.load(f)
    make_fig1(res)
    make_fig2(res)


if __name__ == "__main__":
    main()
