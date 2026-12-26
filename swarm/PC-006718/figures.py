#!/usr/bin/env python3
"""
Generate 4 clean diagnostic figures for submission/PC-006718/figures/.
Runs cleanly with Agg backend (1 CPU core, no GUI).
"""

import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    os.makedirs("submission/PC-006718/figures", exist_ok=True)
    tomo = json.load(open("submission/PC-006718/data/tomography_summary.json"))
    ascent = json.load(open("submission/PC-006718/data/ascent_suite.json"))
    post = json.load(open("submission/PC-006718/data/joint_posterior.json"))

    # --- Figure 1: Multi-model tomography depth profile + threshold comparison ---
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
    colors = {"SEMUCB-WM1": "#1b4f72", "SEISGLOB2": "#b03a2e", "S40RTS": "#1e8449"}
    depths = [1000, 1200, 1400, 1500, 1600, 1800, 2000, 2200, 2400, 2500, 2600, 2700, 2800]

    ax = axes[0]
    for m, col in colors.items():
        Imag = [tomo["models"][m]["slices_abs"][str(d)]["-0.5"]["mag_comp"]["I_m2"] / 1e10 for d in depths]
        Iall = [tomo["models"][m]["slices_abs"][str(d)]["-0.5"]["all_comp"]["I_m2"] / 1e10 for d in depths]
        ax.plot(Imag, depths, "-o", color=col, lw=2, ms=4, label=f"{m} (magmatic)")
        ax.plot(Iall, depths, "--", color=col, lw=1.2, alpha=0.7)
    ax.axhspan(1500, 2200, color="gold", alpha=0.10, label="Mid-LM window")
    ax.axhspan(2650, 2850, color="grey", alpha=0.15, label="D'' / LLSVP merge")
    ax.invert_yaxis()
    ax.set_xlabel(r"Integrated deficit $I = \int (-\delta\ln V_s)\,dA$ ($10^{10}\,\mathrm{m}^2$)")
    ax.set_ylabel("Depth (km)")
    ax.set_title("(a) Depth profile at $-0.5\\%$ (solid: mag., dashed: all)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower right")

    ax = axes[1]
    thrs = ["-0.3", "-0.5", "-0.7", "-1.0"]
    x = np.arange(len(thrs))
    w = 0.25
    for idx, (m, col) in enumerate(colors.items()):
        vals = [tomo["models"][m]["slices_abs"]["1800"][t]["mag_comp"]["I_m2"] / 1e10 for t in thrs]
        ax.bar(x + (idx - 1) * w, vals, width=w, color=col, alpha=0.88, label=m)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{t}%" for t in thrs])
    ax.set_xlabel(r"Threshold $\delta\ln V_s$")
    ax.set_ylabel(r"$I_{\mathrm{mag}}$ at 1800 km ($10^{10}\,\mathrm{m}^2$)")
    ax.set_title("(b) Cross-model agreement at $z = 1800$ km")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("submission/PC-006718/figures/fig1_tomography_profiles.png", dpi=160)
    plt.close(fig)

    # --- Figure 2: Von Mises ascent model profiles + retention vs sub-adiabaticity ---
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.1))
    prof = ascent["sensitivity"]["baseline"]["profiles"]
    zk = np.array(prof["z_km"])

    ax = axes[0]
    ax.plot(prof["Q_H_tot_TW"], zk, "-o", ms=2, markevery=15, color="#1b4f72", lw=2, label=r"$Q_H^{\mathrm{tot}}$ (baseline)")
    ax.plot(prof["Q_H_core_TW"], zk, "--", color="#b03a2e", lw=1.6, label=r"$Q_H^{\mathrm{core}}$ ($\Delta T \geq 5\%$ peak)")
    ax.invert_yaxis()
    ax.set_xlabel("Heat flux per conduit (TW)")
    ax.set_ylabel("Depth (km)")
    ax.set_title(r"(a) Single plume ($\Delta T_0$=550 K, $B_r$=0.2)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(prof["R_eff_km"], zk, "-", color="#1e8449", lw=2, label=r"$R_{\mathrm{eff}}$ ($1/e$ radius, km)")
    ax2 = ax.twiny()
    ax2.plot(prof["dT_max"], zk, "--", color="#884ea0", lw=1.8, label=r"$\Delta T_{\max}$ (K)")
    ax.invert_yaxis()
    ax.set_xlabel("Effective conduit radius (km)", color="#1e8449")
    ax2.set_xlabel(r"Peak excess temperature $\Delta T_{\max}$ (K)", color="#884ea0")
    ax.set_ylabel("Depth (km)")
    ax.set_title("(b) Radius contraction & cooling")
    ax.grid(True, alpha=0.3)

    ax = axes[2]
    cases = ascent["grid_cases"]
    for br, col, mk in [(0.0, "#1b4f72", "o"), (0.3, "#d68910", "s"), (0.5, "#b03a2e", "^")]:
        sub = [c for c in cases if c["params"]["dT_base"] == 550.0 and c["params"]["R_base_km"] == 250.0 and c["params"]["B_r"] == br]
        sub = sorted(sub, key=lambda c: c["params"]["dT_sub"])
        xs = [c["params"]["dT_sub"] for c in sub]
        ys = [c["L_200_over_2700"] for c in sub]
        ax.plot(xs, ys, f"-{mk}", color=col, lw=2, ms=6, label=f"$B_r = {br:.1f}$")
    for br, col in [(0.0, "#1b4f72"), (0.3, "#d68910")]:
        sub = [c for c in cases if c["params"]["dT_base"] == 800.0 and c["params"]["R_base_km"] == 250.0 and c["params"]["B_r"] == br]
        sub = sorted(sub, key=lambda c: c["params"]["dT_sub"])
        ax.plot([c["params"]["dT_sub"] for c in sub], [c["L_200_over_2700"] for c in sub], ":", color=col, lw=1.6)
    ax.set_xlabel(r"Sub-adiabatic ambient offset $\Delta T_{\mathrm{sub}}$ (K)")
    ax.set_ylabel(r"Retention $\mathcal{L}_{200/2700} = Q_H(200)/Q_H(2700)$")
    ax.set_title("(c) Ascent retention (solid 550 K, dot 800 K)")
    ax.set_ylim(0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("submission/PC-006718/figures/fig2_ascent_model.png", dpi=160)
    plt.close(fig)

    # --- Figure 3: Joint posterior heat flux, CMB share, and Q_1000/Q_CMB vs Zhang (2026) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.7))
    labels = []
    q_med, q_lo, q_hi, q_lo95, q_hi95 = [], [], [], [], []
    q_nc_med, q_nc_lo, q_nc_hi = [], [], []
    f_med, f_lo, f_hi, f_lo95, f_hi95 = [], [], [], [], []
    f1_med, f1_lo, f1_hi, f1_lo95, f1_hi95 = [], [], [], [], []
    for mode, mlab in [("thermal", "Thermal"), ("Fe_LLSVP", "Fe-LLSVP"), ("MORB", "MORB")]:
        for scen, slab in [("S1_magmatic", "S1 mag"), ("S3_plateau", "S3 plat"), ("S2_all", "S2 all")]:
            labels.append(f"{mlab}\n({slab})")
            rc = post["posteriors"][mode][scen]["with_cmb_cap"]
            rn = post["posteriors"][mode][scen]["no_cmb_cap"]
            q_med.append(rc["Q_CMB_plume_TW"]["p50"])
            q_lo.append(rc["Q_CMB_plume_TW"]["p16"])
            q_hi.append(rc["Q_CMB_plume_TW"]["p84"])
            q_lo95.append(rc["Q_CMB_plume_TW"]["p025"])
            q_hi95.append(rc["Q_CMB_plume_TW"]["p975"])
            q_nc_med.append(rn["Q_CMB_plume_TW"]["p50"])
            q_nc_lo.append(rn["Q_CMB_plume_TW"]["p16"])
            q_nc_hi.append(rn["Q_CMB_plume_TW"]["p84"])
            f_med.append(rc["f_plume"]["p50"])
            f_lo.append(rc["f_plume"]["p16"])
            f_hi.append(rc["f_plume"]["p84"])
            f_lo95.append(rc["f_plume"]["p025"])
            f_hi95.append(rc["f_plume"]["p975"])
            f1_med.append(rc["f_1000_over_CMB"]["p50"])
            f1_lo.append(rc["f_1000_over_CMB"]["p16"])
            f1_hi.append(rc["f_1000_over_CMB"]["p84"])
            f1_lo95.append(rc["f_1000_over_CMB"]["p025"])
            f1_hi95.append(rc["f_1000_over_CMB"]["p975"])

    y = np.arange(len(labels))
    ax = axes[0]
    ax.axvspan(7, 17, color="#d5f5e3", alpha=0.55, label=r"$Q_{\mathrm{CMB}} = 12 \pm 5$ TW")
    ax.axvline(12, color="#1e8449", ls="--", lw=1.2)
    ax.errorbar(q_nc_med, y + 0.16,
                xerr=[np.array(q_nc_med) - np.array(q_nc_lo), np.array(q_nc_hi) - np.array(q_nc_med)],
                fmt="s", color="#b03a2e", ms=4.5, capsize=3, alpha=0.75, label="No CMB cap (68% CI)")
    ax.errorbar(q_med, y - 0.12,
                xerr=[np.array(q_med) - np.array(q_lo95), np.array(q_hi95) - np.array(q_med)],
                fmt="none", ecolor="#1b4f72", elinewidth=1.0, alpha=0.6)
    ax.errorbar(q_med, y - 0.12,
                xerr=[np.array(q_med) - np.array(q_lo), np.array(q_hi) - np.array(q_med)],
                fmt="o", color="#1b4f72", ms=5.5, elinewidth=2.5, capsize=3, label="With CMB cap (68%/95% CI)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"Plume heat flux at CMB, $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW)")
    ax.set_title("(a) CMB plume heat flux (cap vs no cap)")
    ax.set_xlim(0, 44)
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=7.2, loc="upper right")

    ax = axes[1]
    ax.errorbar(f_med, y,
                xerr=[np.array(f_med) - np.array(f_lo95), np.array(f_hi95) - np.array(f_med)],
                fmt="none", ecolor="#1b4f72", elinewidth=1.0, alpha=0.6)
    ax.errorbar(f_med, y,
                xerr=[np.array(f_med) - np.array(f_lo), np.array(f_hi) - np.array(f_med)],
                fmt="o", color="#1b4f72", ms=5.5, elinewidth=2.5, capsize=3, label="68% / 95% CI (with CMB cap)")
    ax.axvline(0.5, color="grey", ls=":", lw=1.2, label="50% (plumes = slabs)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$f_{\mathrm{plume}} = Q_{\mathrm{CMB}}^{\mathrm{plume}} / Q_{\mathrm{CMB}}$")
    ax.set_title("(b) Plume share of CMB heat loss")
    ax.set_xlim(0, 1.02)
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=7.2, loc="lower left")

    ax = axes[2]
    ax.axvspan(0.35, 0.45, color="#fdebd0", alpha=0.85, label="Zhang et al. (2026):\n35–45% at 1040 km")
    ax.errorbar(f1_med, y,
                xerr=[np.array(f1_med) - np.array(f1_lo95), np.array(f1_hi95) - np.array(f1_med)],
                fmt="none", ecolor="#1b4f72", elinewidth=1.0, alpha=0.6)
    ax.errorbar(f1_med, y,
                xerr=[np.array(f1_med) - np.array(f1_lo), np.array(f1_hi) - np.array(f1_med)],
                fmt="o", color="#1b4f72", ms=5.5, elinewidth=2.5, capsize=3, label="68% / 95% CI (with CMB cap)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$Q_{1000} / Q_{\mathrm{CMB}}$")
    ax.set_title("(c) 1000 km flux / CMB vs. Zhang (2026)")
    ax.set_xlim(0, 1.02)
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=7.2, loc="lower left")
    fig.tight_layout()
    fig.savefig("submission/PC-006718/figures/fig3_posterior_summary.png", dpi=160)
    plt.close(fig)

    # --- Figure 4: Spearman sensitivity & MC convergence ---
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.2))
    ax = axes[0]
    sq = post["spearman_sensitivity"]["Fe_LLSVP_S3_Q_CMB_plume"]
    sf = post["spearman_sensitivity"]["Fe_LLSVP_S3_f_plume"]
    items = sorted(sq.items(), key=lambda kv: abs(kv[1]))
    names = [k for k, _ in items]
    vq = [sq[k] for k in names]
    vf = [sf[k] for k in names]
    yy = np.arange(len(names))
    ax.barh(yy - 0.18, vq, height=0.34, color="#1b4f72", label=r"$Q_{\mathrm{CMB}}^{\mathrm{plume}}$")
    ax.barh(yy + 0.18, vf, height=0.34, color="#b03a2e", alpha=0.82, label=r"$f_{\mathrm{plume}}$")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(yy)
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xlabel("Posterior Spearman rank correlation")
    ax.set_title("(a) Sensitivity (Fe-LLSVP, S3 plateau)")
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    mc = post["mc_convergence"]
    Ns = [c["N"] for c in mc]
    ax.semilogx(Ns, [c["Q_CMB_plume_p50"] for c in mc], "-o", color="#1b4f72", lw=2, label=r"$Q_{\mathrm{CMB}}^{\mathrm{plume}}$ median")
    ax.fill_between(Ns, [c["Q_CMB_plume_p16"] for c in mc], [c["Q_CMB_plume_p84"] for c in mc],
                    color="#1b4f72", alpha=0.18, label="68% CI")
    ax.set_xlabel("Prior Monte Carlo draws $N$")
    ax.set_ylabel(r"$Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW)")
    ess_min = min(c["ess"] for c in mc)
    ess_max = max(c["ess"] for c in mc)
    ax.set_title(f"(b) Monte Carlo convergence (ESS: {ess_min/1e3:.1f}k–{ess_max/1e3:.1f}k)")
    ax.set_ylim(5.0, 15.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("submission/PC-006718/figures/fig4_sensitivity_convergence.png", dpi=160)
    plt.close(fig)
    print("Saved 4 figures to submission/PC-006718/figures/")


if __name__ == "__main__":
    main()
