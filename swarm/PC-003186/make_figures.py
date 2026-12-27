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
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=160)

    # Panel A: DES-Dovekie 4-cell (x1 < -0.5 vs >= -0.5) x (Q vs SF) GLS mean Hubble residuals
    ax = axes[0]
    des = SUMMARY["empirical"]["des_dovekie"]
    fc_all = des["four_cell_p99_x05"]
    fc_blue = des["four_cell_blue_p99_x05"]
    cells = ["low-$x_1$\nQuiescent", "low-$x_1$\nStar-Forming", "high-$x_1$\nQuiescent", "high-$x_1$\nStar-Forming"]
    keys = ["low_x1_Q", "low_x1_SF", "high_x1_Q", "high_x1_SF"]
    x = np.arange(4)

    m_all = [fc_all[k]["mean"] for k in keys]
    e_all = [fc_all[k]["se"] for k in keys]
    m_bl = [fc_blue[k]["mean"] for k in keys]
    e_bl = [fc_blue[k]["se"] for k in keys]

    ax.axhline(0.0, color="gray", ls="--", lw=1.0)
    ax.errorbar(x - 0.12, m_all, yerr=e_all, fmt="o", color="#1f4e79", ms=7, lw=1.8, capsize=4,
                label=r"All $P_{\rm Ia}>0.99$ ($N=1619$)")
    ax.errorbar(x + 0.12, m_bl, yerr=e_bl, fmt="s", color="#009e73", ms=7, lw=1.8, capsize=4,
                label=r"Dust-free Blue $c<0, P_{\rm Ia}>0.99$ ($N=932$)")
    ax.set_xticks(x)
    ax.set_xticklabels(cells, fontsize=9.5)
    ax.set_ylabel(r"GLS Mean Hubble Residual $\langle\Delta\mu\rangle$ (mag)", fontsize=10.5)
    ax.set_title(r"(a) DES-Dovekie 4-Cell $(x_1, \log\,\mathrm{sSFR})$ Decomposition", fontsize=11)
    ax.set_ylim(-0.075, 0.045)
    ax.annotate(
        f"Delayed low-$x_1$ Q offset:\n"
        f"SF$-$Q = $+0.045\\pm 0.013$ mag ($3.45\\sigma$)\n"
        f"Blue: $+0.051\\pm 0.015$ mag ($3.39\\sigma$)",
        xy=(0.0, -0.043), xytext=(0.75, -0.068),
        arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=1.2),
        fontsize=8.5, bbox=dict(boxstyle="round,pad=0.3", fc="#f4f8fb", ec="#1f4e79", alpha=0.9),
    )
    ax.legend(loc="upper right", fontsize=8.5, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Law-of-Total-Variance Bound on |s_prog| vs DTD & Chung+26 Sec. 3 Falsification
    ax = axes[1]
    ge = SUMMARY["sfh_dtd"]["galaxy_ensemble_smooth"]
    cg_md = SUMMARY["sfh_dtd"]["cosmic_spad_grid"]["MD14"]
    sig_blue = SUMMARY["empirical"]["intrinsic_scatter"]["pantheon_raw_blue"]["ucl95"]
    sig_all = SUMMARY["empirical"]["intrinsic_scatter"]["pantheon_raw_all"]["ucl95"]
    ip = SUMMARY["sfh_dtd"]["inferred_parameters"]

    dtd_order = ["PL_004_m120", "W26_004_m113", "M26_004_m107", "PL_004_m100", "PL_010_m107", "C14_030_m100"]
    dtd_lbls = ["(0.04,-1.20)", "W26\n(0.04,-1.13)", "M26\n(0.04,-1.07)", "(0.04,-1.00)", "(0.10,-1.07)", "C14/S25\n(0.30,-1.00)"]
    xd = np.arange(len(dtd_order))

    s_max_cos = [sig_blue / cg_md[k]["z0"]["std"] for k in dtd_order]
    s_max_in = [ge[k]["s_max_within_blue95"] for k in dtd_order]
    s_emp = [abs(SUMMARY["sfh_dtd"]["dmu_z1_sensitivity"]["MD14"][k]["s_prog_joint"]) for k in dtd_order]
    se_emp = [SUMMARY["sfh_dtd"]["dmu_z1_sensitivity"]["MD14"][k]["s_prog_se"] for k in dtd_order]

    ax.fill_between([-0.5, len(dtd_order) - 0.5], 0.095, 0.14, color="#d55e00", alpha=0.18,
                    label=r"Chung+26 §3 $4\times$ steepened $|s_{\rm prog}|\approx 0.10\text{--}0.12$")
    ax.axhline(0.12, color="#d55e00", ls="--", lw=1.6)
    ax.axhline(0.030, color="#cc79a7", ls=":", lw=1.6, label=r"Son+25 uncorrected $|s|=0.030$ mag/Gyr")
    ax.plot(xd, s_max_in, "^-", color="#e69f00", lw=1.8, ms=6.5,
            label=r"Within-host scatter ceiling $\sigma_{\rm int,95}^{\rm blue}/\sigma_{\rm within}$")
    ax.plot(xd, s_max_cos, "v-", color="#0072b2", lw=1.8, ms=6.5,
            label=r"Cosmic-SPAD ceiling $\sigma_{\rm int,95}^{\rm blue}/\sigma_{\rm tot}$")
    ax.errorbar(xd, s_emp, yerr=se_emp, fmt="o", color="#009e73", ms=6.5, lw=1.8, capsize=3.5,
                label=r"Empirical joint residual $|s_{\rm prog}|$ (DES+P+)")

    ax.set_xticks(xd)
    ax.set_xticklabels(dtd_lbls, fontsize=8.5)
    ax.set_ylabel(r"Progenitor-Age Slope $|s_{\rm prog}|$ (mag Gyr$^{-1}$)", fontsize=10.5)
    ax.set_title(r"(b) Law-of-Total-Variance Ceiling vs DTD & Chung+26 §3", fontsize=11)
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
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=160)

    # Panel A: Redshift-dependent bias Delta_mu_age(z) across scenarios
    ax = axes[0]
    zs = [0.0, 0.2, 0.5, 0.8, 1.0, 1.5]
    dt = SUMMARY["sfh_dtd"]["dmu_table"]
    s_lin_lbl = SUMMARY["sfh_dtd"]["inferred_parameters"]["s_prog_joint"]["val"]
    dpd_lbl = SUMMARY["sfh_dtd"]["inferred_parameters"]["delta_PD_4cell"]["val"]
    styles = [
        ("S3_emp_step", "#009e73", "-", "o", rf"Empirical 2-pop step ($\Delta_{{\rm PD}}={dpd_lbl:.3f}$)"),
        ("S2_emp_linear", "#0072b2", "-", "s", rf"Empirical linear ($s_{{\rm prog}}={s_lin_lbl:+.4f}$)"),
        ("S2b_emp_linear_TITAN", "#56b4e9", "--", "^", r"Linear w/ TITAN $\Delta t=3.3$ Gyr"),
        ("S3b_local_env", "#cc79a7", "--", "d", r"Local-sSFR upper envelope (R20 blue)"),
        ("S4_var_ceiling", "#e69f00", "-.", "v", r"Hard cosmic-SPAD variance ceiling"),
        ("S5_Son25_ref", "#d55e00", ":", "x", r"Son+25 / Chung+26 benchmark"),
    ]
    for sk, col, ls, mk, lbl in styles:
        y = [dt[sk]["dmu_at_z"][f"{z:.2f}"] for z in zs]
        ye = [dt[sk]["dmu_se_at_z"][f"{z:.2f}"] for z in zs]
        ax.plot(zs, y, ls=ls, marker=mk, color=col, lw=1.8, ms=5.5, label=lbl)
        if max(ye) > 0:
            ax.fill_between(zs, np.array(y) - np.array(ye), np.array(y) + np.array(ye), color=col, alpha=0.12)
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xlabel("Redshift $z$", fontsize=10.5)
    ax.set_ylabel(r"Distance-Modulus Age Bias $\Delta\mu_{\rm age}(z)$ (mag)", fontsize=10.5)
    ax.set_title(r"(a) Constrained Redshift-Dependent Bias $\Delta\mu_{\rm age}(z)$", fontsize=11)
    ax.set_xlim(0.0, 1.52)
    ax.set_ylim(-0.005, 0.205)
    ax.legend(loc="upper left", fontsize=8.0, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Cosmological shift in (w0, wa) & q0=0 boundary for DES-Dovekie & Pantheon+ + DESI DR2 + Planck18 CMB
    ax = axes[1]
    des_mc = SUMMARY["cosmology"]["des_joint_mcmc"]
    pan_mc = SUMMARY["cosmology"]["pantheon_joint_mcmc"]

    # Acceleration boundary q0 = 0 at Om ~ 0.33 => w0 = -1/(3*(1-Om)) ~ -0.498
    ax.axvline(-1.0, color="gray", ls="--", lw=1.0)
    ax.axhline(0.0, color="gray", ls="--", lw=1.0)
    ax.plot(-1.0, 0.0, "*", color="black", ms=11, zorder=10, label=r"$\Lambda$CDM ($w_0=-1, w_a=0$)")
    ax.axvspan(-0.50, -0.25, color="#d55e00", alpha=0.10, label=r"Decelerating $q_0>0$ ($\Omega_m\approx 0.33$)")

    order = ["S0_base", "S3_emp_step", "S2_emp_linear", "S2b_emp_linear_TITAN", "S4_var_ceiling", "S5_Son25_ref"]
    short = ["S0", "S3", "S2", "S2b", "S4(ceil)", "S5(Son25)"]

    w0_d = [des_mc[k]["w0"]["mean"] for k in order]
    wa_d = [des_mc[k]["wa"]["mean"] for k in order]
    ew0_d = [des_mc[k]["w0"]["std"] for k in order]
    ewa_d = [des_mc[k]["wa"]["std"] for k in order]

    w0_p = [pan_mc[k]["w0"]["mean"] for k in order]
    wa_p = [pan_mc[k]["wa"]["mean"] for k in order]
    ew0_p = [pan_mc[k]["w0"]["std"] for k in order]
    ewa_p = [pan_mc[k]["wa"]["std"] for k in order]

    ax.errorbar(w0_d, wa_d, xerr=ew0_d, yerr=ewa_d, fmt="o-", color="#0072b2", lw=1.6, ms=6.5, capsize=3,
                label="DES-Dovekie + DESI DR2 + CMB")
    ax.errorbar(w0_p, wa_p, xerr=ew0_p, yerr=ewa_p, fmt="s--", color="#009e73", lw=1.5, ms=6.0, capsize=3,
                label="Pantheon+ + DESI DR2 + CMB")

    # Clean non-overlapping label placement with subtle leader lines
    offsets = {
        "S0": (-0.985, -0.42),
        "S3": (-0.985, -0.78),
        "S2": (-0.975, -1.03),
        "S2b": (-0.640, -0.58),
        "S4(ceil)": (-0.585, -0.88),
        "S5(Son25)": (-0.510, -1.98),
    }
    for i, tag in enumerate(short):
        tx, ty = offsets[tag]
        ax.annotate(
            tag,
            xy=(w0_d[i], wa_d[i]),
            xytext=(tx, ty),
            fontsize=8.2,
            fontweight="bold",
            color="#003f6b",
            arrowprops=dict(arrowstyle="-", color="#4477aa", lw=0.8, alpha=0.8),
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.82),
            zorder=12,
        )

    ax.set_xlabel(r"$w_0$ (flat $w_0 w_a$CDM)", fontsize=10.5)
    ax.set_ylabel(r"$w_a$", fontsize=10.5)
    ax.set_title(r"(b) Propagated Dark-Energy Shifts (SN + DESI DR2 + CMB)", fontsize=11)
    ax.set_xlim(-1.05, -0.28)
    ax.set_ylim(-2.15, 0.15)
    ax.legend(loc="lower left", fontsize=7.9, frameon=True, framealpha=0.92)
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
