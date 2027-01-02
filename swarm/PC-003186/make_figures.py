#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-003186 from results/summary.json."""
import argparse
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))


def make_fig1(SUMMARY, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), dpi=160)

    # Panel A: DES-Dovekie disjoint 6-bin x1 profile of SF - Q (P_Ia > 0.99 & blue-cut c < 0)
    ax = axes[0]
    des = SUMMARY["empirical"]["des_dovekie"]
    g_p99 = des["prob_gt_099"]
    dp_p99 = des["x1_disjoint_bins"]["p99"]
    dp_blu = des["x1_disjoint_bins"]["blue_p99"]
    fc10 = des["four_cell_p99_x10"]
    fc05 = des["four_cell_p99_x05"]
    ci99 = des["continuous_sf_x1_interaction"]["p99"]

    bin_lbls = [
        r"$x_1<-1.5$",
        r"$[-1.5,-1.0)$",
        r"$[-1.0,-0.5)$",
        r"$[-0.5,0.0)$",
        r"$[0.0,+0.5)$",
        r"$x_1\geq+0.5$",
    ]
    x = np.arange(len(bin_lbls))

    y_all = [b["sf_minus_q"] for b in dp_p99["bins"]]
    e_all = [b["se"] for b in dp_p99["bins"]]
    y_blu = [b["sf_minus_q"] for b in dp_blu["bins"]]
    e_blu = [b["se"] for b in dp_blu["bins"]]

    ax.axhline(0.0, color="gray", ls="--", lw=1.0)
    ax.axhspan(
        g_p99["sf_minus_q"] - g_p99["se"],
        g_p99["sf_minus_q"] + g_p99["se"],
        color="#1f4e79", alpha=0.14,
        label=rf"Global $P_{{\rm Ia}}>0.99$: ${g_p99['sf_minus_q']:+.3f}\pm{g_p99['se']:.3f}$ mag",
    )
    ax.axhline(g_p99["sf_minus_q"], color="#1f4e79", ls=":", lw=1.3)
    ax.errorbar(x - 0.12, y_all, yerr=e_all, fmt="o", color="#1f4e79", ms=6.5, lw=1.7, capsize=3.5,
                label=r"Disjoint bins, $P_{\rm Ia}>0.99$ ($N=1619$)")
    ax.errorbar(x + 0.12, y_blu, yerr=e_blu, fmt="s", color="#009e73", ms=6.0, lw=1.6, capsize=3.5,
                label=r"Blue-cut $c<0, P_{\rm Ia}>0.99$ ($N=932$)")

    ax.set_xticks(x)
    ax.set_xticklabels(bin_lbls, fontsize=8.3)
    ax.set_ylabel(r"GLS Residual Step $\Delta\mu_{\rm SF} - \Delta\mu_{\rm Q}$ (mag)", fontsize=10.2)
    ax.set_title(r"(a) DES-Dovekie SF$-$Q Step vs. Stretch $x_1$ (Cut Sensitivity)", fontsize=10.8)
    ax.set_ylim(-0.068, 0.138)
    ax.set_xlim(-0.55, len(bin_lbls) - 0.45)

    ann_text = (
        f"4-cell split ($P_{{\\rm Ia}}>0.99$):\n"
        f"  $x_1=-1.0$: {fc10['sf_q_low_x1']['val']:+.4f} (lo) vs {fc10['sf_q_high_x1']['val']:+.4f} (hi) mag\n"
        f"  $x_1=-0.5$: {fc05['sf_q_low_x1']['val']:+.4f} (lo) vs {fc05['sf_q_high_x1']['val']:+.4f} (hi) mag\n"
        f"6-bin het. $\\chi^2={dp_p99['heterogeneity_chi2']:.1f}/5$ ($p={dp_p99['heterogeneity_p']:.2f}$) | "
        f"SF$\\times x_1$: ${ci99['sf_x1_interaction_z']:+.2f}\\sigma$"
    )
    ax.text(
        0.025, 0.035, ann_text, transform=ax.transAxes,
        fontsize=7.7, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.32", fc="#f4f8fb", ec="#1f4e79", alpha=0.92),
    )
    ax.legend(loc="upper right", fontsize=7.8, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: Conditional Law-of-Total-Variance Benchmarks on |s_prog| vs DTD & Chung+26 Sec. 3
    ax = axes[1]
    ge = SUMMARY["sfh_dtd"]["galaxy_ensemble_smooth"]
    cg_md = SUMMARY["sfh_dtd"]["cosmic_spad_grid"]["MD14"]
    sig_blue = SUMMARY["empirical"]["intrinsic_scatter"]["pantheon_raw_blue"]["ucl95"]

    dtd_order = ["PL_004_m120", "W26_004_m113", "M26_004_m107", "PL_004_m100", "PL_010_m107", "C14_030_m100"]
    dtd_lbls = ["(0.04,-1.20)", "W26\n(0.04,-1.13)", "M26\n(0.04,-1.07)", "(0.04,-1.00)", "(0.10,-1.07)", "C14/S25\n(0.30,-1.00)"]
    xd = np.arange(len(dtd_order))

    s_max_cos = [sig_blue / cg_md[k]["z0"]["std"] for k in dtd_order]
    zmd_md = SUMMARY["sfh_dtd"].get("z_matched_spad_diagnostics", {}).get("all_18_models", {}).get("MD14", {})
    s_max_cos_zm = [zmd_md[k]["s_max_pblue_rms"] for k in dtd_order] if zmd_md else None
    s_max_in = [ge[k]["s_max_within_blue95"] for k in dtd_order]
    s_emp = [abs(SUMMARY["sfh_dtd"]["dmu_z1_sensitivity"]["MD14"][k]["s_prog_joint"]) for k in dtd_order]
    se_emp = [SUMMARY["sfh_dtd"]["dmu_z1_sensitivity"]["MD14"][k]["s_prog_se"] for k in dtd_order]

    ax.fill_between([-0.5, len(dtd_order) - 0.5], 0.095, 0.14, color="#d55e00", alpha=0.18,
                    label=r"Chung+26 §3 $4\times$ steepened $|s_{\rm prog}|\approx 0.10$–$0.12$")
    ax.axhline(0.12, color="#d55e00", ls="--", lw=1.6)
    ax.axhline(0.030, color="#cc79a7", ls=":", lw=1.6, label=r"Son+25 uncorrected $|s|=0.030$ mag/Gyr")
    ax.plot(xd, s_max_in, "^-", color="#e69f00", lw=1.8, ms=6.5,
            label=r"Cond. within-host ($z=0.05$ ens.) $\sigma_{\rm int,95}^{\rm blue}/\sigma_{\rm within}$")
    if s_max_cos_zm is not None:
        ax.plot(xd, s_max_cos_zm, "d--", color="#56b4e9", lw=1.6, ms=5.5,
                label=r"Cond. cosmic SPAD (P+ blue $z$-matched) $\sigma_{\rm int,95}^{\rm blue}/\sigma_{\rm rms}$")
    ax.plot(xd, s_max_cos, "v-", color="#0072b2", lw=1.8, ms=6.5,
            label=r"Cond. cosmic SPAD ($z=0$, unsel.) $\sigma_{\rm int,95}^{\rm blue}/\sigma_{\rm tot,0}$")
    ax.errorbar(xd, s_emp, yerr=se_emp, fmt="o", color="#009e73", ms=6.5, lw=1.8, capsize=3.5,
                label=r"Empirical joint residual $|s_{\rm prog}|$ (DES+P+)")

    ax.set_xticks(xd)
    ax.set_xticklabels(dtd_lbls, fontsize=8.5)
    ax.set_ylabel(r"Progenitor-Age Slope $|s_{\rm prog}|$ (mag Gyr$^{-1}$)", fontsize=10.2)
    ax.set_title(r"(b) Conditional Variance Benchmarks vs DTD & Chung+26 §3", fontsize=10.8)
    ax.set_ylim(0.0, 0.145)
    ax.set_xlim(-0.5, len(dtd_order) - 0.5)
    ax.legend(loc="center right", fontsize=7.6, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    outp = os.path.join(fig_dir, "fig1_empirical_4cell_and_variance_bound.png")
    plt.savefig(outp, dpi=160)
    plt.close(fig)
    print("Saved", outp)


def make_fig2(SUMMARY, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), dpi=160)

    # Panel A: Redshift-dependent bias Delta_mu_age(z) across scenarios (incl. x1=-1.0 sensitivity)
    ax = axes[0]
    zs = [0.0, 0.2, 0.5, 0.8, 1.0, 1.5]
    dt = SUMMARY["sfh_dtd"]["dmu_table"]
    ip = SUMMARY["sfh_dtd"]["inferred_parameters"]
    s_lin_lbl = ip["s_prog_joint"]["val"]
    dpd_lbl = ip["delta_PD_4cell"]["val"]
    dpd10_lbl = ip["delta_PD_4cell_x10"]["val"]
    styles = [
        ("S3_emp_step_x10", "#117733", ":", "p", rf"2-pop step, $x_1<-1.0$ ($\Delta_{{\rm PD}}={dpd10_lbl:.4f}$)"),
        ("S3_emp_step", "#009e73", "-", "o", rf"2-pop step, $x_1<-0.5$ ($\Delta_{{\rm PD}}={dpd_lbl:.4f}$)"),
        ("S2_emp_linear", "#0072b2", "-", "s", rf"Empirical linear ($s_{{\rm prog}}={s_lin_lbl:+.4f}$)"),
        ("S2b_emp_linear_TITAN", "#56b4e9", "--", "^", r"Linear w/ TITAN $\Delta t=3.3$ Gyr"),
        ("S3b_local_env", "#cc79a7", "--", "d", r"Local-sSFR upper envelope (R20 blue)"),
        ("S4_var_ceiling", "#e69f00", "-.", "v", r"Cond. cosmic-SPAD variance benchmark (S4)"),
        ("S5_Son25_ref", "#d55e00", ":", "x", r"Son+25 / Chung+26 benchmark"),
    ]
    for sk, col, ls, mk, lbl in styles:
        y = [dt[sk]["dmu_at_z"][f"{z:.2f}"] for z in zs]
        ye = [dt[sk]["dmu_se_at_z"][f"{z:.2f}"] for z in zs]
        ax.plot(zs, y, ls=ls, marker=mk, color=col, lw=1.7, ms=5.2, label=lbl)
        if max(ye) > 0 and sk != "S3_emp_step_x10":
            ax.fill_between(zs, np.array(y) - np.array(ye), np.array(y) + np.array(ye), color=col, alpha=0.11)
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xlabel("Redshift $z$", fontsize=10.2)
    ax.set_ylabel(r"Model-Derived Distance Bias $\Delta\mu_{\rm age}(z)$ (mag)", fontsize=10.2)
    ax.set_title(r"(a) Redshift-Dependent Bias $\Delta\mu_{\rm age}(z)$ & $x_1$-Cut Sensitivity", fontsize=10.8)
    ax.set_xlim(0.0, 1.52)
    ax.set_ylim(-0.005, 0.205)
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: Cosmological shift in (w0, wa) — direct per-SN fit vs model-derived scenarios
    ax = axes[1]
    des_mc = SUMMARY["cosmology"]["des_joint_mcmc"]
    pan_mc = SUMMARY["cosmology"]["pantheon_joint_mcmc"]
    psn_mc = SUMMARY["cosmology"]["des_direct_perSN_mcmc"]["perSN_SF_step"]

    ax.axvline(-1.0, color="gray", ls="--", lw=1.0)
    ax.axhline(0.0, color="gray", ls="--", lw=1.0)
    ax.plot(-1.0, 0.0, "*", color="black", ms=11, zorder=10, label=r"$\Lambda$CDM ($w_0=-1, w_a=0$)")
    ax.axvspan(-0.50, -0.25, color="#d55e00", alpha=0.10, label=r"Decelerating $q_0>0$ ($\Omega_m\approx 0.33$)")

    order = ["S0_base", "S3_emp_step_x10", "S3_emp_step", "S2_emp_linear", "S2b_emp_linear_TITAN", "S4_var_ceiling", "S5_Son25_ref"]
    short = ["S0", "S3(x1=-1)", "S3", "S2", "S2b", "S4(cond.)", "S5(Son25)"]

    w0_d = [des_mc[k]["w0"]["mean"] for k in order]
    wa_d = [des_mc[k]["wa"]["mean"] for k in order]
    ew0_d = [des_mc[k]["w0"]["std"] for k in order]
    ewa_d = [des_mc[k]["wa"]["std"] for k in order]

    w0_p = [pan_mc[k]["w0"]["mean"] for k in order]
    wa_p = [pan_mc[k]["wa"]["mean"] for k in order]
    ew0_p = [pan_mc[k]["w0"]["std"] for k in order]
    ewa_p = [pan_mc[k]["wa"]["std"] for k in order]

    ax.errorbar(w0_d, wa_d, xerr=ew0_d, yerr=ewa_d, fmt="o-", color="#0072b2", lw=1.5, ms=6.0, capsize=2.8,
                label=r"DES-Dovekie + DESI + CMB ($\Delta\mu(z)$ scenarios)")
    ax.errorbar(w0_p, wa_p, xerr=ew0_p, yerr=ewa_p, fmt="s--", color="#009e73", lw=1.4, ms=5.5, capsize=2.8,
                label=r"Pantheon+ + DESI + CMB ($\Delta\mu(z)$ scenarios)")
    ax.errorbar(
        [psn_mc["w0"]["mean"]], [psn_mc["wa"]["mean"]],
        xerr=[psn_mc["w0"]["std"]], yerr=[psn_mc["wa"]["std"]],
        fmt="D", color="#882255", ms=7.0, lw=1.8, capsize=3.5, zorder=15,
        label=rf"DES direct per-SN SF step (MCMC $\Delta w_0={psn_mc['shifts_vs_S0']['dw0']:+.3f}$)",
    )

    offsets = {
        "S0": (-1.015, -0.34),
        "S3(x1=-1)": (-1.030, -0.60),
        "S3": (-1.010, -0.84),
        "S2": (-0.985, -1.10),
        "S2b": (-0.645, -0.50),
        "S4(cond.)": (-0.585, -0.86),
        "S5(Son25)": (-0.520, -1.99),
    }
    for i, tag in enumerate(short):
        tx, ty = offsets[tag]
        ax.annotate(
            tag,
            xy=(w0_d[i], wa_d[i]),
            xytext=(tx, ty),
            fontsize=7.9,
            fontweight="bold",
            color="#003f6b",
            arrowprops=dict(arrowstyle="-", color="#4477aa", lw=0.8, alpha=0.8),
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.84),
            zorder=12,
        )
    ax.annotate(
        "per-SN",
        xy=(psn_mc["w0"]["mean"], psn_mc["wa"]["mean"]),
        xytext=(-0.705, -0.27),
        fontsize=8.0,
        fontweight="bold",
        color="#882255",
        arrowprops=dict(arrowstyle="->", color="#882255", lw=1.0, alpha=0.9),
        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#882255", lw=0.6, alpha=0.88),
        zorder=16,
    )

    ax.set_xlabel(r"$w_0$ (flat $w_0 w_a$CDM)", fontsize=10.2)
    ax.set_ylabel(r"$w_a$", fontsize=10.2)
    ax.set_title(r"(b) Dark-Energy Shifts: Direct Per-SN vs. Model $\Delta\mu(z)$", fontsize=10.8)
    ax.set_xlim(-1.05, -0.28)
    ax.set_ylim(-2.15, 0.15)
    ax.legend(loc="lower left", fontsize=7.4, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    outp = os.path.join(fig_dir, "fig2_dmu_and_cosmology_shifts.png")
    plt.savefig(outp, dpi=160)
    plt.close(fig)
    print("Saved", outp)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate figures for PC-003186")
    parser.add_argument("--results-dir", default=os.path.join(HERE, "results"))
    parser.add_argument("--fig-dir", default=HERE)
    args = parser.parse_args()
    with open(os.path.join(args.results_dir, "summary.json")) as f:
        summary = json.load(f)
    os.makedirs(args.fig_dir, exist_ok=True)
    make_fig1(summary, args.fig_dir)
    make_fig2(summary, args.fig_dir)
