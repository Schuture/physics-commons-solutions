#!/usr/bin/env python3
"""
Generate publication-quality diagnostic figures for PC-000853.
Reads submission/PC-000853/results/summary.json and *.npz.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import obs_likelihoods as ol
import reion_physics as rp

RES_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "lines.linewidth": 1.8,
})


def fig1_reion_histories(summary: dict) -> None:
    d = np.load(RES_DIR / "model_histories.npz")
    bp = np.load(RES_DIR / "bayesian_posteriors.npz")
    z = d["z"]
    zb = bp["z"]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.6, 7.6), sharex=True, gridspec_kw={"height_ratios": [1.0, 1.35]})
    fig.subplots_adjust(hspace=0.08)

    # Top panel: log10 n_dot_ion(z)
    curves = [
        ("01_Munoz24_crisis",    "Muñoz+24 crisis (B21+D24, S24a, Ch22+ZF24)", "#d62728", "-"),
        ("09_S24b_Jecmen26_C3",  "GLIMPSE + S24b + Jecmen+26",                "#1f77b4", "--"),
        ("13_G26_joint_C3",      "Giovinazzo+26 joint (log⟨ξf⟩=24.67)",       "#9467bd", "-."),
        ("15_Papovich25_all_C3", "GLIMPSE + Papovich+25 (low f_esc)",         "#ff7f0e", ":"),
        ("17_Austin25_C6.2",     "GLIMPSE + Austin+25 (f_esc≈5%)",            "#2ca02c", "--"),
        ("06_PreJWST_R15",       "Pre-JWST R15 (log ξ=25.2, f=0.20)",         "#555555", ":"),
    ]
    for key, lbl, col, ls in curves:
        if f"{key}_ndot" in d:
            ax1.plot(z, np.log10(np.maximum(d[f"{key}_ndot"], 1e45)), color=col, ls=ls, label=lbl)

    # Posterior 68% band for H6_full5D
    if "H6_full5D_log_ndot" in bp:
        nd_q = np.quantile(bp["H6_full5D_log_ndot"], [0.16, 0.50, 0.84], axis=0)
    else:
        nd_q = np.quantile(np.log10(np.maximum(bp["H6_full5D_ndot"], 1e45)), [0.16, 0.50, 0.84], axis=0)
    ax1.fill_between(zb, nd_q[0], nd_q[2], color="#008080", alpha=0.22, label="H6 full 5D posterior (68%)")
    ax1.plot(zb, nd_q[1], color="#006666", lw=2.0)

    # Observational n_dot_ion points
    for dat, mk, col, lbl in [
        (ol.NDOT_CAIN25A, "s", "black", "Cain+25a (RT + islands)"),
        (ol.NDOT_GAIKWAD23, "o", "#666666", "Gaikwad+23 (Table 3)"),
    ]:
        zs = [x.z + (0.06 if "Gai" in lbl else -0.06) for x in dat]
        ys = [x.val for x in dat]
        yl = [x.err_lo for x in dat]
        yh = [x.err_hi for x in dat]
        ax1.errorbar(zs, ys, yerr=[yl, yh], fmt=mk, color=col, ms=5.5, capsize=3, ls="none", label=lbl, zorder=10)

    ax1.set_ylim(49.2, 52.3)
    ax1.set_ylabel(r"$\log_{10}(\dot{n}_{\rm ion}\,/\,{\rm s^{-1}\,cMpc^{-3}})$")
    ax1.grid(alpha=0.25)
    ax1.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.9, fontsize=7.6)
    ax1.set_title("Ionizing Emissivity & Coupled Reionization Histories (PC-000853)")

    # Bottom panel: x_HI(z)
    h_curves = [
        ("01_Munoz24_crisis",    "Muñoz+24 crisis (C=3, 2×10⁴K, τ=0.078)",   "#d62728", "-"),
        ("02_M24_Davies24_C12",  "M24 + Davies+24 (C=12, 10⁴K)",              "#e377c2", "-."),
        ("10_S24b_Jecmen26_C12", "GLIMPSE + S24b + Jecmen+26 (C=12, 10⁴K)",   "#1f77b4", "--"),
        ("13_G26_joint_C3",      "Giovinazzo+26 (C=3, 10⁴K)",                 "#9467bd", "-."),
        ("14_G26_joint_C12",     "Giovinazzo+26 (C=12, 10⁴K)",                "#6a3d9a", ":"),
        ("15_Papovich25_all_C3", "GLIMPSE + Papovich+25 (C=3, 10⁴K)",         "#ff7f0e", ":"),
        ("17_Austin25_C6.2",     "GLIMPSE + Austin+25 (C=6.2, 10⁴K)",         "#2ca02c", "--"),
        ("06_PreJWST_R15",       "Pre-JWST R15 (C=3, 2×10⁴K)",                "#555555", ":"),
    ]
    for key, lbl, col, ls in h_curves:
        if f"{key}_xHI" in d:
            ax2.plot(z, d[f"{key}_xHI"], color=col, ls=ls, label=lbl)

    xq = np.quantile(bp["H6_full5D_xHI"], [0.16, 0.50, 0.84], axis=0)
    ax2.fill_between(zb, xq[0], xq[2], color="#008080", alpha=0.22, label="H6 full 5D posterior (68%)")
    ax2.plot(zb, xq[1], color="#006666", lw=2.0)

    # Observational x_HI points
    def plot_xhi(data, mk, col, lbl, dx=0.0):
        zs = [p.z + dx for p in data]
        ys = [p.val for p in data]
        yl = [p.err_lo for p in data]
        yh = [p.err_hi for p in data]
        ax2.errorbar(zs, ys, yerr=[yl, yh], fmt=mk, color=col, ms=5.5, capsize=3, ls="none", label=lbl, zorder=10)

    plot_xhi(ol.XHI_UMEDA25, "o", "black", "Umeda+25 (JWST GP+DW)")
    plot_xhi(ol.XHI_DUROVCIKOVA24, "s", "#2b5c8f", "Ďurovčíková+24 (QSO DW)")
    plot_xhi(ol.XHI_GAIKWAD23, "^", "#006600", "Gaikwad+23 (XQR-30+)")
    plot_xhi(ol.XHI_MASON25, "D", "#8c564b", "Mason+25 (high-S/N DW)*")

    ax2.set_xlim(4.8, 13.5)
    ax2.set_ylim(-0.04, 1.06)
    ax2.set_xlabel("Redshift $z$")
    ax2.set_ylabel(r"Volume-averaged neutral fraction $x_{\rm HI}(z)$")
    ax2.grid(alpha=0.25)
    ax2.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.9, fontsize=7.2)

    fig.savefig(FIG_DIR / "fig1_reion_histories.png")
    plt.close(fig)


def fig2_shapley_sobol(summary: dict) -> None:
    s4 = summary["module4_shapley"]["design_C_2p4_Jecmen_M13"]
    s4b = summary["module4_shapley"]["design_B_2p4_Papovich"]
    s4a = summary["module4_shapley"]["design_A_2p5"]
    s5 = summary["module5_sobol"]["sobol_N16384"]["tau_e"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Left: Exact Shapley decomposition of Delta tau_e from Muñoz+24 crisis
    lbls_C = [r"$\xi_{\rm ion}$: S24a$\to$S24b", r"$f_{\rm esc}$: Ch22+ZF24$\to$Jec26 / Pap25", r"UVLF: B21+D24$\to$G26", r"Sink: $C=3(2\mathrm{e}4)\to 12(1\mathrm{e}4)$"]
    vals_C = [s4["shapley_tau_e"][k] for k in s4["names"]]
    lbls_B = [r"$\xi_{\rm ion}$: S24a$\to$S24b", r"$f_{\rm esc}$: Ch22+ZF24$\to$Pap25", r"UVLF: B21+D24$\to$G26", r"Sink: $C=3(2\mathrm{e}4)\to 12(1\mathrm{e}4)$"]
    vals_B = [s4b["shapley_tau_e"][k] for k in s4b["names"]]

    y = np.arange(len(lbls_C))
    h = 0.36
    ax1.barh(y + h / 2, vals_C, h, color="#1f77b4", label=r"Jecmen+26 $f_{\rm esc}$ ($M_{\rm lim}=-13$)")
    ax1.barh(y - h / 2, vals_B, h, color="#ff7f0e", label=r"Papovich+25 $f_{\rm esc}$ ($M_{\rm lim}=-13$)")
    for i, (vc, vb) in enumerate(zip(vals_C, vals_B)):
        ax1.text(vc - 0.0004 if vc < 0 else vc + 0.0004, i + h / 2, f"{vc:+.4f}", va="center", ha="right" if vc < 0 else "left", fontsize=7.5)
        ax1.text(vb - 0.0004 if vb < 0 else vb + 0.0004, i - h / 2, f"{vb:+.4f}", va="center", ha="right" if vb < 0 else "left", fontsize=7.5)
    ax1.axvline(0, color="black", lw=0.8)
    ax1.set_yticks(y)
    ax1.set_yticklabels(lbls_C)
    ax1.set_xlabel(r"Exact Shapley contribution $\phi_i(\Delta \tau_e)$")
    ax1.set_title(r"Removing Muñoz+24 Excess ($\Delta\tau_e$, Exact $2^4$ Shapley)")
    ax1.set_xlim(-0.032, 0.008)
    ax1.grid(axis="x", alpha=0.25)
    ax1.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), fontsize=7.6, framealpha=0.95)

    # Right: Sobol' first-order and total-order variance indices on tau_e
    names = summary["module5_sobol"]["names"]
    pretty = {
        "log_fesc": r"$\log f_{\rm esc}$",
        "log_xi": r"$\log \xi_{\rm ion}$",
        "log_C": r"$\log C_{\rm eff}$",
        "M_lim": r"$M_{\rm UV}^{\rm lim}$",
        "gamma_z": r"$\gamma_z$",
        "eta_M": r"$\eta_M$",
        "dlog_phi": r"$\Delta \log \phi^\star$",
        "dalpha": r"$\Delta \alpha$",
    }
    order = sorted(names, key=lambda n: s5["ST"][n])
    yy = np.arange(len(order))
    s1 = [s5["S1"][n] for n in order]
    st = [s5["ST"][n] for n in order]
    ax2.barh(yy - h / 2, s1, h, color="#2ca02c", label="First-order $S_i$")
    ax2.barh(yy + h / 2, st, h, color="#006666", alpha=0.85, label="Total-order $S_{Ti}$")
    for i, v in enumerate(st):
        ax2.text(v + 0.008, i + h / 2, f"{v:.3f}", va="center", fontsize=7.5)
    ax2.set_yticks(yy)
    ax2.set_yticklabels([pretty[n] for n in order])
    ax2.set_xlabel(r"Sobol' Variance Index for $\tau_e$ ($N_{\rm base}=16{,}384$)")
    ax2.set_title(r"Global Sensitivity of $\tau_e$ Across 2024–2026 Systematics")
    ax2.set_xlim(0, max(st) * 1.18)
    ax2.grid(axis="x", alpha=0.25)
    ax2.legend(loc="lower right", fontsize=8.0)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_shapley_sobol.png")
    plt.close(fig)


def fig3_sinks_clumping(summary: dict) -> None:
    ca = summary["module1_audits"]["clumping_audit"]
    mh = summary["module2_minihalos"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    # Left: Implied clumping factor C_obs vs z for Case B(a_lam=1) vs Case A(a_lam=3) vs Gnedin+23
    rows = ca["zhu23_rows"]
    zs = np.array([r["z"] for r in rows])
    yD = np.array([r["C_B_1e4_alam1_q"][1] for r in rows])
    ylD = yD - np.array([r["C_B_1e4_alam1_q"][0] for r in rows])
    yhD = np.array([r["C_B_1e4_alam1_q"][2] for r in rows]) - yD

    yA = np.array([r["C_A_1e4_alam3_q"][1] for r in rows])
    ylA = yA - np.array([r["C_A_1e4_alam3_q"][0] for r in rows])
    yhA = np.array([r["C_A_1e4_alam3_q"][2] for r in rows]) - yA

    yB3 = np.array([r["C_B_1e4_alam3_med"] for r in rows])

    ax1.errorbar(zs - 0.02, yD, yerr=[ylD, yhD], fmt="s", color="#d62728", capsize=3.5, ms=6, label=r"Davies+24: Case B, $10^4$K, $\alpha_\lambda=1$")
    ax1.plot(zs, yB3, "^--", color="#ff7f0e", ms=5.5, label=r"Case B, $10^4$K, $\alpha_\lambda=3$ ($1.88\times$ lower rate)")
    ax1.errorbar(zs + 0.02, yA, yerr=[ylA, yhA], fmt="o", color="#1f77b4", capsize=3.5, ms=6, label=r"Asthana+24: Case A, $10^4$K, $\alpha_\lambda=3$")
    ax1.axhline(3.0, color="#555555", ls=":", label=r"Canonical $C_{\rm HII}=3$")
    ax1.axhspan(4.1, 10.3, color="#2ca02c", alpha=0.14, label=r"Austin+25 ($C=6.2^{+4.1}_{-2.1}$ at $z\simeq 6$)")
    ax1.set_yscale("log")
    ax1.set_ylim(1.2, 65.0)
    ax1.set_xlabel("Redshift $z$")
    ax1.set_ylabel(r"Effective global clumping factor $C$")
    ax1.set_title(r"MFP+$\Gamma_{\rm HI}$-Implied Clumping Factor (Zhu+23, D24, G23)")
    ax1.grid(alpha=0.25, which="both")
    ax1.legend(loc="upper left", fontsize=7.6)

    # Right: Causal Gnedin+23 mini-halo excess Delta C_mh(z=6) vs Gamma_12
    for hname, ls, col in [("Early_M24", "-", "#d62728"), ("Late_viable", "--", "#1f77b4")]:
        for mode, mk in [("PL", "o"), ("FID", "s"), ("SAT", "^")]:
            sub = sorted([r for r in mh["grid"] if r["history"] == hname and r["psi_mode"] == mode], key=lambda r: r["Gamma12"])
            gs = [r["Gamma12"] for r in sub]
            dc6 = [r["dC_mh_z6"] for r in sub]
            ax2.plot(gs, dc6, color=col, ls=ls, marker=mk, ms=5, label=f"{hname.replace('_', ' ')} ({mode})")
    ax2.set_xscale("log")
    ax2.set_xlabel(r"Local photoionization rate $\Gamma_{-12} \equiv \Gamma_{\rm HI}/10^{-12}\,{\rm s}^{-1}$")
    ax2.set_ylabel(r"Causal mini-halo excess $\Delta C_{\rm mh}(z=6)$")
    ax2.set_title(r"Gnedin (2023) Mini-Halo Sink (0.45× inst., $t_{100,\min}=0.1$)")
    ax2.grid(alpha=0.25, which="both")
    ax2.legend(loc="upper left", ncol=1, fontsize=7.2)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_sink_mfp_clumping.png")
    plt.close(fig)


def fig4_bayesian_posteriors(summary: dict) -> None:
    dg = np.load(RES_DIR / "degeneracy_grids.npz")
    bp = np.load(RES_DIR / "bayesian_posteriors.npz")

    lxf = dg["lxf"]
    logC = dg["logC"]
    chi_C = dg["chi2_lxf_C"]
    tau_C = dg["tau_lxf_C"]
    Mlim = dg["Mlim"]
    chi_M = dg["chi2_lxf_M"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Left: (log10<xi*f>, log10 C) degeneracy contours
    dchi = chi_C - np.min(chi_C)
    cf = ax1.contourf(lxf, 10.0**logC, np.minimum(dchi, 25.0), levels=[0, 2.30, 6.18, 11.83, 25.0],
                      colors=["#08519c", "#3182bd", "#9ecae1", "#e6eef6"], alpha=0.88)
    ax1.contour(lxf, 10.0**logC, dchi, levels=[2.30, 6.18], colors=["#042a52", "#08519c"], linewidths=[1.6, 1.1])
    # Overlay Planck PR4 tau=0.0576 band
    ax1.contour(lxf, 10.0**logC, tau_C, levels=[0.0576 - 0.00603, 0.0576, 0.0576 + 0.00603],
                colors=["#d62728"], linestyles=["--", "-", "--"], linewidths=[1.0, 1.6, 1.0])
    # Key literature vertical lines / markers
    ax1.axhline(12.0, color="#d62728", ls=":", lw=1.2, label="Davies+24 ($C=12$, $10^4$K B)")
    ax1.axhline(6.2, color="#2ca02c", ls=":", lw=1.2, label="Austin+25 ($C=6.2$, $10^4$K B)")
    ax1.axvline(24.28, color="#ff7f0e", ls="--", lw=1.2, label=r"BD24 $z=5$ ($\log\langle\xi f\rangle=24.28$)")
    ax1.plot(24.666, 3.0, "*", color="#9467bd", ms=12, mec="black", mew=0.6, label="Giovinazzo+26 (24.67, C=3)", zorder=10)
    ax1.set_yscale("log")
    ax1.set_xlabel(r"$\log_{10}\langle \xi_{\rm ion} f_{\rm esc}\rangle\,/\,[{\rm Hz\,erg^{-1}}]$ (flat, $M_{\rm lim}=-13$)")
    ax1.set_ylabel(r"Effective clumping factor $C_{\rm eff}$ ($T=10^4$ K, Case B)")
    ax1.set_title(r"Source–Sink Degeneracy ($1\sigma, 2\sigma$ Joint Likelihood)")
    ax1.legend(loc="lower left", fontsize=7.2, framealpha=0.92)
    ax1.grid(alpha=0.2, which="both")

    # Right: (log10<xi*f>, M_lim) degeneracy contours at C=6.2
    dchiM = chi_M - np.min(chi_M)
    ax2.contourf(lxf, Mlim, np.minimum(dchiM, 25.0), levels=[0, 2.30, 6.18, 11.83, 25.0],
                 colors=["#006d2c", "#31a354", "#a1d99b", "#e5f5e0"], alpha=0.88)
    ax2.contour(lxf, Mlim, dchiM, levels=[2.30, 6.18], colors=["#00441b", "#006d2c"], linewidths=[1.6, 1.1])
    ax2.axhline(-13.0, color="black", ls=":", lw=1.3, label=r"GLIMPSE observed depth ($-13$)")
    ax2.axhline(-15.0, color="#555555", ls="--", lw=1.1, label=r"HST/HFF completeness ($-15$)")
    ax2.axvline(24.28, color="#ff7f0e", ls="--", lw=1.2, label=r"BD24 $z=5$ (24.28)")
    ax2.axvline(24.666, color="#9467bd", ls="-.", lw=1.2, label=r"G26 (24.67)")
    ax2.set_xlabel(r"$\log_{10}\langle \xi_{\rm ion} f_{\rm esc}\rangle\,/\,[{\rm Hz\,erg^{-1}}]$ ($C=6.2$, $10^4$ K B)")
    ax2.set_ylabel(r"Faint-end cutoff magnitude $M_{\rm UV}^{\rm lim}$")
    ax2.set_title(r"Emissivity–Cutoff Degeneracy ($1\sigma, 2\sigma$ Joint Likelihood)")
    ax2.invert_yaxis()
    ax2.legend(loc="lower right", fontsize=7.5, framealpha=0.92)
    ax2.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_bayesian_posteriors.png")
    plt.close(fig)


def fig5_population_attribution(summary: dict) -> None:
    pop = summary["module7_population"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Left: Fractional contribution to n_dot_ion(z) by M_UV bin for H0_flat_C12_G26 (same for H2!)
    s = pop["H0_flat_C12_G26"]
    bins = s["M_bins"]
    zs = [5, 6, 7, 8, 9, 10, 12, 14]
    colors = ["#08306b", "#2171b5", "#6baed6", "#74c476", "#fd8d3c", "#d94801"]
    bottom = np.zeros(len(zs))
    x = np.arange(len(zs))
    for j, bl in enumerate(bins):
        vals = np.array([s["frac_ndot_by_z_M"][str(z)][j] for z in zs])
        if np.max(vals) > 0:
            ax1.bar(x, vals, bottom=bottom, color=colors[j], width=0.72, label=f"$M_{{\\rm UV}} \\in {bl}$")
            bottom += vals
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{z}" for z in zs])
    ax1.set_xlabel("Redshift $z$")
    ax1.set_ylabel(r"Fractional contribution to $\dot{n}_{\rm ion}(z)$")
    ax1.set_ylim(0, 1.02)
    ax1.set_title(r"GLIMPSE Flat $\langle\xi_{\rm ion} f_{\rm esc}\rangle$ Population Split ($M_{\rm lim}=-13$)")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=7.8, framealpha=0.92)
    ax1.grid(axis="y", alpha=0.2)

    # Right: Comparison of z=7 M_UV-bin attribution across scenarios
    scens = [
        ("H0_flat_C12_G26",   "Flat G26 (H0/H2)"),
        ("S24b_Jecmen26_C12", "Jecmen+26 SDPL"),
        ("H6_median_G26",     "H6 5D Median"),
        ("Munoz24_crisis",    "Muñoz+24 crisis"),
    ]
    x2 = np.arange(len(scens))
    bottom2 = np.zeros(len(scens))
    for j, bl in enumerate(bins):
        vals = np.array([pop[k]["frac_ndot_by_z_M"]["7"][j] for k, _ in scens])
        if np.max(vals) > 0:
            ax2.bar(x2, vals, bottom=bottom2, color=colors[j], width=0.62, label=f"$M_{{\\rm UV}} \\in {bl}$")
            bottom2 += vals
    ax2.set_xticks(x2)
    ax2.set_xticklabels([lbl for _, lbl in scens], rotation=12, ha="right")
    ax2.set_ylabel(r"Fractional contribution to $\dot{n}_{\rm ion}(z=7)$")
    ax2.set_ylim(0, 1.02)
    ax2.set_title(r"$z=7$ Luminosity-Bin Attribution Across Models")
    ax2.grid(axis="y", alpha=0.2)

    fig.tight_layout()
    fig.subplots_adjust(bottom=0.22)
    fig.savefig(FIG_DIR / "fig5_population_attribution.png")
    plt.close(fig)


def main():
    summary = json.loads((RES_DIR / "summary.json").read_text())
    fig1_reion_histories(summary)
    fig2_shapley_sobol(summary)
    fig3_sinks_clumping(summary)
    fig4_bayesian_posteriors(summary)
    fig5_population_attribution(summary)
    print(f"Saved 5 figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
