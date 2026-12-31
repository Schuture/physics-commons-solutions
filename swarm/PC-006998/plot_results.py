"""Generate publication-quality diagnostic figures for PC-006998."""

from __future__ import annotations

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    with open(os.path.join(SCRIPT_DIR, "results_summary.json")) as f:
        r = json.load(f)

    e1 = r["exp1_fiducial_24box"]
    e2 = r["exp2_biased_tracers"]
    e4 = r["exp4_out_of_sample"]
    s = np.array(e1["s_centers"])
    mm = e1["measured_mean"]
    se = e1["measured_se"]
    th = e1["theory"]

    # Figure 1: 2x2 unified model vs 24-box PM12 ensemble (vv A, vv B, vg A, vg B)
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), sharex=True)

    # Panel (0,0): xi_vv^s Case A & Case B Monopoles
    ax = axes[0, 0]
    m_s = s >= 12.0
    ax.errorbar(s[m_s], np.array(mm["vvA0"])[m_s], yerr=np.array(se["vvA0"])[m_s], fmt="o", ms=4, color="#1f77b4", label=r"PM Case A $\xi_0$")
    ax.plot(s[m_s], np.array(th["vvA0"])[m_s], "-", lw=2.0, color="#1f77b4", label=r"Unified A (Kac-Rice+$R_{\rm ex}$+SM)")
    ax.plot(s[m_s], np.array(th["kaiser_A0"])[m_s], ":", lw=1.4, color="#1f77b4", alpha=0.7, label=r"Naive Kaiser A")
    ax.errorbar(s[m_s] + 0.7, np.array(mm["vvB0"])[m_s], yerr=np.array(se["vvB0"])[m_s], fmt="s", ms=3.8, color="#d62728", label=r"PM Case B $\xi_0$")
    ax.plot(s[m_s], np.array(th["vvB0"])[m_s], "--", lw=2.0, color="#d62728", label=r"Unified B (Lagr. KR+$s$-$R_{\rm ex}$)")
    if "vvB0_adv" in th:
        ax.plot(s[m_s], np.array(th["vvB0_adv"])[m_s], ":", lw=1.4, color="#d62728", alpha=0.8, label=r"Case B w/ +$\delta_m$ adv.")
    ax.axhline(0, color="k", lw=0.7, alpha=0.4)
    ax.set_ylabel(r"$\xi_{vv,0}^s(s)$")
    ax.set_title(r"Void auto-correlation monopole (24 boxes, $6.3\,h^{-3}\mathrm{Gpc}^3$)")
    ax.set_ylim(-1.08, 0.25)
    ax.legend(fontsize=7.3, ncol=2, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel (0,1): xi_vv^s Case A vs Case B Quadrupoles (OPPOSITE SIGN!)
    ax = axes[0, 1]
    ax.errorbar(s[m_s], np.array(mm["vvA2"])[m_s], yerr=np.array(se["vvA2"])[m_s], fmt="o", ms=4, color="#1f77b4", label=r"PM Case A $\xi_2$ (real-space voids)")
    ax.plot(s[m_s], np.array(th["vvA2"])[m_s], "-", lw=2.0, color="#1f77b4", label=r"Unified A (with $R_{\rm ex}$)")
    ax.plot(s[m_s], np.array(th["vvA2_nox"])[m_s], ":", lw=1.4, color="#1f77b4", alpha=0.75, label=r"Case A (no $R_{\rm ex}$)")
    ax.errorbar(s[m_s] + 0.7, np.array(mm["vvB2"])[m_s], yerr=np.array(se["vvB2"])[m_s], fmt="s", ms=3.8, color="#d62728", label=r"PM Case B $\xi_2$ (z-space voids)")
    ax.plot(s[m_s], np.array(th["vvB2"])[m_s], "--", lw=2.0, color="#d62728", label=r"Unified B (aniso KR + $s$-$R_{\rm ex}$)")
    if "vvB2_adv" in th:
        ax.plot(s[m_s], np.array(th["vvB2_adv"])[m_s], ":", lw=1.4, color="#d62728", alpha=0.8, label=r"Case B w/ +$\delta_m$ adv.")
    ax.plot(s[m_s], np.array(th["chuang17_B2"])[m_s], "-.", lw=1.3, color="#9467bd", alpha=0.8, label=r"Chuang+17 linear limit")
    ax.axhline(0, color="k", lw=0.7, alpha=0.4)
    ax.set_ylabel(r"$\xi_{vv,2}^s(s)$")
    ax.set_title(r"Opposite-sign quadrupole: Case A vs Case B ($\beta_v=f/b_g$)")
    ax.set_ylim(-0.48, 0.22)
    ax.legend(fontsize=7.3, ncol=2, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel (1,0): xi_vg^s Monopoles (Case A & Case B)
    ax = axes[1, 0]
    ax.errorbar(s, mm["vgA0"], yerr=se["vgA0"], fmt="o", ms=4, color="#1f77b4", label=r"PM Case A $\xi_{vg,0}^s$")
    ax.plot(s, th["vgA0"], "-", lw=2.0, color="#1f77b4", label=r"Theory A (pair vel. + SM)")
    if "vgA0_nopull" in th:
        ax.plot(s, th["vgA0_nopull"], ":", lw=1.3, color="#1f77b4", alpha=0.7, label=r"Case A (no void pull)")
    ax.errorbar(s + 0.7, mm["vgB0"], yerr=se["vgB0"], fmt="s", ms=3.8, color="#d62728", label=r"PM Case B $\xi_{vg,0}^s$")
    ax.plot(s, th["vgB0"], "--", lw=2.0, color="#d62728", label=r"Theory B (aniso cond. + SM)")
    ax.axhline(0, color="k", lw=0.7, alpha=0.4)
    ax.set_xlabel(r"$s\ [h^{-1}\,\mathrm{Mpc}]$")
    ax.set_ylabel(r"$\xi_{vg,0}^s(s)$")
    ax.set_title(r"Void–matter cross-correlation monopole (zero $M,Q$, zero HSW)")
    ax.set_ylim(-0.92, 0.08)
    ax.legend(fontsize=7.6, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel (1,1): xi_vg^s Quadrupoles (Case A & Case B)
    ax = axes[1, 1]
    ax.errorbar(s, mm["vgA2"], yerr=se["vgA2"], fmt="o", ms=4, color="#1f77b4", label=r"PM Case A $\xi_{vg,2}^s$")
    ax.plot(s, th["vgA2"], "-", lw=2.0, color="#1f77b4", label=r"Theory A (with void pull)")
    if "vgA2_nopull" in th:
        ax.plot(s, th["vgA2_nopull"], ":", lw=1.3, color="#1f77b4", alpha=0.7, label=r"Case A (no void pull)")
    ax.errorbar(s + 0.7, mm["vgB2"], yerr=se["vgB2"], fmt="s", ms=3.8, color="#d62728", label=r"PM Case B $\xi_{vg,2}^s$")
    ax.plot(s, th["vgB2"], "--", lw=2.0, color="#d62728", label=r"Theory B")
    ax.axhline(0, color="k", lw=0.7, alpha=0.4)
    ax.set_xlabel(r"$s\ [h^{-1}\,\mathrm{Mpc}]$")
    ax.set_ylabel(r"$\xi_{vg,2}^s(s)$")
    ax.set_title(r"Void–matter cross-correlation quadrupole")
    ax.set_ylim(-0.06, 0.25)
    ax.legend(fontsize=7.6, loc="upper right")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig1_unified_vv_vg_multipoles.png"), dpi=160)
    plt.close(fig)

    # Figure 2: Biased tracers (Chuang+17 flip) + Out-of-sample cosmologies + old b_v^2 vs Kac-Rice
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))

    # Panel 0: Old b_v(k)^2 P_L vs exact Kac-Rice vs PM Case A xi_vv,0^s
    ax = axes[0]
    m_s = s >= 12.0
    ax.errorbar(s[m_s], np.array(mm["vvA0"])[m_s], yerr=np.array(se["vvA0"])[m_s], fmt="o", ms=4, color="k", label=r"PM Case A $\xi_{vv,0}^s$")
    ax.plot(s[m_s], np.array(th["vvA0"])[m_s], "-", lw=2.0, color="#1f77b4", label=r"Exact 20×20 Kac–Rice + $\Theta(r-R_{\rm ex})$")
    ax.plot(s[m_s], np.array(th["old_bv2_A0"])[m_s], "--", lw=1.7, color="#ff7f0e", label=r"Linear $b_v(k)^2 P_L + \Theta g_{\rm PY}$")
    ax.axhline(0, color="k", lw=0.7, alpha=0.4)
    ax.set_xlabel(r"$s\ [h^{-1}\,\mathrm{Mpc}]$")
    ax.set_ylabel(r"$\xi_{vv,0}^s(s)$")
    ax.set_title("Soft peak exclusion: Kac–Rice vs $b_v^2 P_L$")
    ax.set_ylim(-1.05, 0.55)
    ax.legend(fontsize=7.8)
    ax.grid(alpha=0.25)

    # Panel 1: Biased galaxy tracers (b_g ~ 1.97) Case A vs Case B quadrupole
    ax = axes[1]
    bg_m = e2["b_g_meas_mean"]
    ax.errorbar(s[m_s], np.array(e2["measured_mean"]["vvA2"])[m_s], yerr=np.array(e2["measured_se"]["vvA2"])[m_s], fmt="o", ms=4, color="#1f77b4", label=rf"PM A ($b_g={bg_m:.2f}$)")
    ax.plot(s[m_s], np.array(e2["theory"]["vvA2"])[m_s], "-", lw=1.8, color="#1f77b4", label="Theory A")
    ax.errorbar(s[m_s] + 0.7, np.array(e2["measured_mean"]["vvB2"])[m_s], yerr=np.array(e2["measured_se"]["vvB2"])[m_s], fmt="s", ms=3.8, color="#d62728", label=rf"PM B ($\beta_v=f/b_g={e2['beta_B_chuang17']:.2f}$)")
    ax.plot(s[m_s], np.array(e2["theory"]["vvB2"])[m_s], "--", lw=1.8, color="#d62728", label="Theory B")
    ax.axhline(0, color="k", lw=0.7, alpha=0.4)
    ax.set_xlabel(r"$s\ [h^{-1}\,\mathrm{Mpc}]$")
    ax.set_ylabel(r"$\xi_{vv,2}^s(s)$")
    ax.set_title(rf"Biased galaxy tracers ($b_g={bg_m:.2f}$)")
    ax.legend(fontsize=7.6)
    ax.grid(alpha=0.25)

    # Panel 2: Out-of-sample cosmologies (zero nuisance refitting!) — vgA2 & vvB2
    ax = axes[2]
    colors = {"Om025_sig070": "#2ca02c", "Om035_sig090": "#9467bd", "fid_RG10_Rex22": "#8c564b"}
    labels = {
        "Om025_sig070": r"$\Omega_m=0.25,\sigma_8=0.70$",
        "Om035_sig090": r"$\Omega_m=0.35,\sigma_8=0.90$",
        "fid_RG10_Rex22": r"$R_G=10, R_{\rm ex}=22$",
    }
    for key in ("Om025_sig070", "Om035_sig090", "fid_RG10_Rex22"):
        sub = e4[key]
        ax.errorbar(s, sub["measured_mean"]["vgA2"], yerr=sub["measured_se"]["vgA2"], fmt="o", ms=3.5, color=colors[key], label=labels[key])
        ax.plot(s, sub["theory"]["vgA2"], "-", lw=1.6, color=colors[key])
    ax.axhline(0, color="k", lw=0.7, alpha=0.4)
    ax.set_xlabel(r"$s\ [h^{-1}\,\mathrm{Mpc}]$")
    ax.set_ylabel(r"$\xi_{vg,2}^{s,\rm A}(s)$")
    ax.set_title("Out-of-sample (0 free params)")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig2_kacrice_biased_outofsample.png"), dpi=160)
    plt.close(fig)

    # Figure 3: Formal Delta chi^2 = 2.30, 6.18 contours for vgA (with void-center velocity pull)
    e3 = r["exp3_parameter_recovery"]
    surf_fits = [row for row in e3["fits"] if "surface" in row]
    if surf_fits:
        from scipy.interpolate import RectBivariateSpline
        fig, ax = plt.subplots(1, 1, figsize=(7.4, 5.6))
        cmap_c = {
            "vgA_0_2_true_cosmo": ("#1f77b4", r"$\xi_{0+2}$, $\Omega_m^{\rm fid}=0.30$ (true)"),
            "vgA_mismatched_OmFid025": ("#2ca02c", r"$\xi_{0+2}$, $\Omega_m^{\rm fid}=0.25$"),
            "vgA_mismatched_OmFid035": ("#d62728", r"$\xi_{0+2}$, $\Omega_m^{\rm fid}=0.35$"),
            "vgA_quad_only_true": ("#9467bd", r"$\xi_2$ only, $\Omega_m^{\rm fid}=0.30$ (true)"),
        }
        order_keys = ["vgA_0_2_true_cosmo", "vgA_mismatched_OmFid025", "vgA_mismatched_OmFid035", "vgA_quad_only_true"]
        surf_map = {row["label"]: row for row in surf_fits}
        for lab in [k for k in order_keys if k in surf_map] + [row["label"] for row in surf_fits if row["label"] not in order_keys]:
            row = surf_map[lab]
            col, base_lbl = cmap_c.get(lab, ("#333333", lab))
            lbl = rf"{base_lbl} ($\chi^2_{{\rm min}}/\mathrm{{dof}}={row['chi2_min']:.1f}/{row['dof']}$)"
            fg = np.array(row["surface"]["fg"])
            eg = np.array(row["surface"]["eg"])
            c2 = np.array(row["surface"]["chi2"])
            sp = RectBivariateSpline(fg, eg, c2)
            ff = np.linspace(fg[0], fg[-1], 241)
            ee = np.linspace(eg[0], eg[-1], 241)
            c2f = sp(ff, ee)
            dc2 = c2f - np.min(c2f)
            ax.contour(ee, ff, dc2, levels=[2.30, 6.18], colors=[col], linestyles=["-", "--"], linewidths=[1.9, 1.2])
            ax.plot([row["eps_true"]], [row["f_true"]], marker="*", ms=11, color=col, mec="k", mew=0.6, linestyle="None", label=lbl)
            ax.plot([row["eps_best"]], [row["f_best"]], marker="o", ms=5.5, color=col, linestyle="None")
        ax.axhline(surf_fits[0]["f_true"], color="k", lw=0.7, alpha=0.3)
        ax.axvline(0.0, color="k", lw=0.7, alpha=0.3)
        ax.set_xlabel(r"AP distortion $\epsilon_{\rm AP} = (q_\parallel / q_\perp)^{1/3} - 1$")
        ax.set_ylabel(r"Velocity-field amplitude $f(z=0.5)$")
        ax.set_title(r"$\xi_{vg}^{s,\rm A}$ formal $\Delta\chi^2=2.30, 6.18$ contours (with void-center pull; 5 bins, 24 boxes)")
        ax.text(
            0.02, 0.03,
            r"5 bins ($s = 22.5$–$62.5\,h^{-1}\,\mathrm{Mpc}$); only velocity $f$ & $\epsilon_{\rm AP}$ varied; $\xi_{0+2}$ rejected ($p<7\times 10^{-4}$) & biased",
            transform=ax.transAxes, fontsize=7.2, color="#333333",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", alpha=0.88, edgecolor="#cccccc"),
        )
        ax.set_xlim(-0.017, 0.010)
        ax.set_ylim(0.58, 1.04)
        ax.legend(fontsize=7.8, loc="upper right")
        ax.grid(alpha=0.25)
        fig.tight_layout()
        fig.savefig(os.path.join(SCRIPT_DIR, "fig3_recovery_contours.png"), dpi=160)
        plt.close(fig)
        print("Saved fig1_unified_vv_vg_multipoles.png, fig2_kacrice_biased_outofsample.png, and fig3_recovery_contours.png")
    else:
        print("Saved fig1_unified_vv_vg_multipoles.png and fig2_kacrice_biased_outofsample.png")


if __name__ == "__main__":
    main()
