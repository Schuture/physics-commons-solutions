#!/usr/bin/env python3
"""
Generate publication-quality diagnostic figures for PC-000853.
Reads results/summary.json and *.npz.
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
    post = pop["posterior_population_attribution"]
    cond = pop["conditional_viable_models"]
    rej = pop["contrast_rejected_models"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2))

    # Left panel: z=7 posterior credible intervals (free-luminosity models) vs conditional viable fixed-relation models
    post_rows = [
        ("H6 5D Prior (uniform box)",          post["H6_full5D_prior"],                                       True),
        ("H6_full5D (Baseline)",               post["H6_full5D_by_likelihood"]["Baseline_PR4_Cain25a"],       False),
        ("H6_full5D (AltE, +D24 C_obs)",       post["H6_full5D_by_likelihood"]["AltE_Baseline_plus_D24_Cobs"],False),
        ("H6_Mlim13_4D (Baseline, M=-13)",     post["H6_Mlim13_4D_Baseline_PR4_Cain25a"],                     False),
        ("H3_Mz_C6.2 (Baseline, M=-13)",       post["H3_Mz_C6.2_Baseline"],                                   False),
        ("H4_Mlim_C3 (Baseline, η=γ=0)",       post["H4_Mlim_C3_Baseline"],                                   False),
        ("H1_Mslope_C3 (Baseline, γ=0)",       post["H1_Mslope_C3_Baseline"],                                 False),
    ]
    cond_rows = [
        ("Flat G26 (H0_C3 / H2_C12)",          cond["H2_zevol_C12_G26"]),
        ("Jecmen+26 V.5 ([-22,-12], C=3)",     cond["Jecmen26_SecV5_M22_M12"]),
        ("Model 22 (σ_ξ=0.35+Jec26, C=3)",     cond["22_S24b_s035_Jec26_C3"]),
        ("Path A (ξ₀/(1-f)+Pap25, C=3)",       cond["PathA_xi0corr_Pap25Tab3_C3"]),
    ]

    n_p = len(post_rows)
    n_c = len(cond_rows)
    y_post = np.arange(n_c + 1, n_c + 1 + n_p)[::-1]
    y_cond = np.arange(0, n_c)[::-1]

    col_gt18 = "#0b6e99"
    col_1814 = "#d95f02"
    dy = 0.16

    for idx, (lbl, rec, is_prior) in enumerate(post_rows):
        y = y_post[idx]
        qg = rec["frac_faint_gt_M18_by_z"]["7"]["q05_16_50_84_95"]
        qm = rec["frac_M18_to_M14_by_z"]["7"]["q05_16_50_84_95"]
        cg = "#666666" if is_prior else col_gt18
        cm = "#999999" if is_prior else col_1814
        # 5-95% thin, 16-84% thick, median dot
        ax1.plot([qg[0], qg[4]], [y + dy, y + dy], color=cg, lw=1.2, alpha=0.65)
        ax1.plot([qg[1], qg[3]], [y + dy, y + dy], color=cg, lw=4.0, alpha=0.90,
                 label=(r"$M_{\rm UV} > -18$ (16–84% / 5–95%)" if idx == 1 else None))
        ax1.plot(qg[2], y + dy, "o", color="white", mec=cg, mew=1.6, ms=5.5, zorder=5)

        ax1.plot([qm[0], qm[4]], [y - dy, y - dy], color=cm, lw=1.2, alpha=0.65)
        ax1.plot([qm[1], qm[3]], [y - dy, y - dy], color=cm, lw=4.0, alpha=0.90,
                 label=(r"$M_{\rm UV} \in [-18,-14]$ (16–84% / 5–95%)" if idx == 1 else None))
        ax1.plot(qm[2], y - dy, "s", color="white", mec=cm, mew=1.5, ms=5.0, zorder=5)

    for idx, (lbl, rec) in enumerate(cond_rows):
        y = y_cond[idx]
        fg = rec["frac_faint_gt_M18_by_z"]["7"]
        fm = rec["frac_M18_to_M14_by_z"]["7"]
        ax1.plot(fg, y + dy, "D", color=col_gt18, ms=6.2, zorder=6,
                 label=(r"Conditional point value ($>-18$)" if idx == 0 else None))
        ax1.plot(fm, y - dy, "^", color=col_1814, ms=6.2, zorder=6,
                 label=(r"Conditional point value ($[-18,-14]$)" if idx == 0 else None))

    ax1.axhline(n_c, color="black", ls="--", lw=0.9, alpha=0.6)
    ax1.axvline(0.50, color="black", ls=":", lw=1.2, alpha=0.8)
    ax1.text(0.51, n_c + n_p + 0.82, "50% threshold", fontsize=7.6, color="#333333", va="top")
    ax1.text(0.02, n_c + 0.14, "Free-luminosity Bayesian posteriors", fontsize=7.6, style="italic", color="#222222")
    ax1.text(0.02, n_c - 0.35, "Conditional on fixed relation (viable)", fontsize=7.6, style="italic", color="#222222")

    all_y = list(y_post) + list(y_cond)
    all_lbls = [x[0] for x in post_rows] + [x[0] for x in cond_rows]
    ax1.set_yticks(all_y)
    ax1.set_yticklabels(all_lbls, fontsize=8.2)
    ax1.set_xlim(0.0, 1.02)
    ax1.set_ylim(-0.7, n_c + n_p + 0.98)
    ax1.set_xlabel(r"Fractional contribution to $\dot{n}_{\rm ion}(z=7)$")
    ax1.set_title(r"$z=7$ Population Share: Posteriors vs Fixed Relations")
    ax1.grid(axis="x", alpha=0.25)
    ax1.legend(loc="lower left", fontsize=7.1, framealpha=0.94)

    # Right panel: z=5-14 faint-galaxy share (M_UV > -18): H6_full5D posterior bands vs conditional viable models
    zs = np.array(pop["z_evals"], dtype=float)
    h6b = post["H6_full5D_by_likelihood"]["Baseline_PR4_Cain25a"]["frac_faint_gt_M18_by_z"]
    h6e = post["H6_full5D_by_likelihood"]["AltE_Baseline_plus_D24_Cobs"]["frac_faint_gt_M18_by_z"]

    b16 = np.array([h6b[str(int(z))]["q05_16_50_84_95"][1] for z in zs])
    b50 = np.array([h6b[str(int(z))]["q05_16_50_84_95"][2] for z in zs])
    b84 = np.array([h6b[str(int(z))]["q05_16_50_84_95"][3] for z in zs])
    e16 = np.array([h6e[str(int(z))]["q05_16_50_84_95"][1] for z in zs])
    e50 = np.array([h6e[str(int(z))]["q05_16_50_84_95"][2] for z in zs])
    e84 = np.array([h6e[str(int(z))]["q05_16_50_84_95"][3] for z in zs])

    ax2.fill_between(zs, b16, b84, color="#008080", alpha=0.22, label=r"H6_full5D Baseline (16–84%)")
    ax2.plot(zs, b50, color="#006666", lw=2.0, label=r"H6_full5D Baseline (median)")
    ax2.fill_between(zs, e16, e84, facecolor="none", edgecolor="#7b3294", hatch="///", alpha=0.45, lw=0.8,
                     label=r"H6_full5D AltE +D24 $C_{\rm obs}$ (16–84%, med dashed)")
    ax2.plot(zs, e50, color="#7b3294", ls="--", lw=1.6)

    for key, lbl, col, ls in [
        ("H2_zevol_C12_G26",          r"Flat G26 (H0_C3 / H2_C12, cond.)",      "#08306b", "-"),
        ("Jecmen26_SecV5_M22_M12",    r"Jecmen+26 Sec. V.5 ([-22,-12], cond.)", "#8c510a", ":"),
        ("22_S24b_s035_Jec26_C3",     r"Model 22 ($\sigma_\xi=0.35$+Jec26, cond.)", "#d95f02", "--"),
        ("PathA_xi0corr_Pap25Tab3_C3",r"Path A ($\xi_0/(1-f)$+Pap25, cond.)",   "#1b7837", "-."),
    ]:
        vals = np.array([cond[key]["frac_faint_gt_M18_by_z"][str(int(z))] for z in zs])
        ax2.plot(zs, vals, color=col, ls=ls, lw=1.7, label=lbl)

    m24_vals = np.array([rej["Munoz24_crisis"]["frac_faint_gt_M18_by_z"][str(int(z))] for z in zs])
    ax2.plot(zs, m24_vals, color="#d62728", ls=":", lw=1.3, alpha=0.8, label=r"Muñoz+24 crisis (rejected, $\chi^2=96.6$)")
    ax2.axhline(0.50, color="black", ls=":", lw=1.2, alpha=0.8)

    ax2.set_xlim(4.8, 14.2)
    ax2.set_ylim(0.08, 1.03)
    ax2.set_xlabel("Redshift $z$")
    ax2.set_ylabel(r"Faint-galaxy share $f(M_{\rm UV} > -18)$ of $\dot{n}_{\rm ion}(z)$")
    ax2.set_title(r"Faint-Galaxy Share ($z=5$–$14$): Data Do Not Fix Dominance")
    ax2.grid(alpha=0.25)
    ax2.legend(loc="lower right", fontsize=6.9, ncol=1, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig5_population_attribution.png")
    plt.close(fig)


def fig6_pathA_jecmen26_sensitivity(summary: dict) -> None:
    d = np.load(RES_DIR / "model_histories.npz")
    bp = np.load(RES_DIR / "bayesian_posteriors.npz")
    z = d["z"]
    zb = bp["z"]
    sw = summary["module3_matrix"]["pathA_sigma_xi_sweep"]
    jrep = summary["module3_matrix"]["jecmen26_secV5_reproduction"]
    j_t2e4 = next(r for r in jrep if r["label"] == "Jec26_V5_G26_T2e4_M12_P18")
    h2_c12 = next(r for r in summary["module6_bayesian"]["Baseline_PR4_Cain25a"] if r["model"] == "H2_zevol_C12")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))

    # Left panel: Path A chi^2 and z_end vs assumed sigma_xi at T=1e4 K, C=3
    sigs = np.array([r["sigma_xi_dex"] for r in sw])
    chis = np.array([r["chi2"]["Baseline_PR4_Cain25a"]["total"] for r in sw])
    zends = np.array([r["z_end"] for r in sw])

    ax1.plot(sigs, chis, "o-", color="#1f77b4", lw=2.0, ms=6.5, label=r"Path A ($C=3, 10^4$K, S24b Eq. 4): $\chi^2$")
    ax1.axhline(j_t2e4["chi2"]["Baseline_PR4_Cain25a"]["total"], color="#2ca02c", ls="--", lw=1.4,
                label=rf"Jecmen+26 Sec. V.5 ($\sigma_\xi=0, 2\times 10^4$K, $M_{{\rm lim}}=-12$): $\chi^2={j_t2e4['chi2']['Baseline_PR4_Cain25a']['total']:.1f}$")
    ax1.axhline(h2_c12["chi2_min"], color="#9467bd", ls=":", lw=1.5,
                label=rf"Path B H2_zevol_C12 (fitted): $\chi^2={h2_c12['chi2_min']:.1f}$")
    ax1.axvspan(0.13, 0.31, color="#ff7f0e", alpha=0.14, label=r"Papovich+25 Table 3 $\sigma_\xi$ ($0.13$–$0.31$ dex)")
    ax1.axvline(0.35, color="#d62728", ls="-.", lw=1.2, label=r"Assumed $\sigma_\xi=0.35$ dex (Model 22)")
    ax1.set_yscale("log")
    ax1.set_ylim(4.0, 700.0)
    ax1.set_xlim(-0.02, 0.43)
    ax1.set_xlabel(r"Assumed lognormal $\xi_{\rm ion}$ scatter $\sigma_\xi$ [dex]")
    ax1.set_ylabel(r"Baseline $\chi^2_{\rm tot}$ ($n_{\rm data}=15$)", color="#1f77b4")
    ax1.tick_params(axis="y", labelcolor="#1f77b4")
    ax1.grid(alpha=0.25, which="both")

    ax1r = ax1.twinx()
    ax1r.plot(sigs, zends, "s--", color="#d62728", lw=1.6, ms=5.5, label=r"$z_{\rm end}$ ($Q_{\rm HII}=0.99$)")
    ax1r.set_ylabel(r"End of reionization $z_{\rm end}$", color="#d62728")
    ax1r.tick_params(axis="y", labelcolor="#d62728")
    ax1r.set_ylim(5.05, 6.45)

    ax1.set_title(r"Path A Sensitivity to Assumed $\sigma_\xi$ ($C=3, 10^4$K)")
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1r.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=6.5, framealpha=0.94)

    # Right panel: x_HI(z) comparison of Model 09, Model 22, Jecmen+26 V.5 repro, C=12 breakdown, and Path B
    if "09_S24b_Jecmen26_C3_xHI" in d:
        ax2.plot(z, d["09_S24b_Jecmen26_C3_xHI"], color="#ff7f0e", ls="--", label=r"Model 09: S24b Eq. 4, $\sigma_\xi=0, C=3, 10^4$K ($\chi^2=153.6$)")
    if "22_S24b_s035_Jec26_C3_xHI" in d:
        ax2.plot(z, d["22_S24b_s035_Jec26_C3_xHI"], color="#1f77b4", ls="-", label=r"Model 22: + assumed $\sigma_\xi=0.35$ dex ($\chi^2=13.2$)")
    if "Jec26_V5_G26_T2e4_M12_P18_xHI" in d:
        ax2.plot(z, d["Jec26_V5_G26_T2e4_M12_P18_xHI"], color="#2ca02c", ls="-.", label=r"Jecmen+26 V.5 ($\sigma_\xi=0, 2\times 10^4$K, $z\sim 6.5\,\xi_{\rm ion}, M_{\rm lim}=-12$)")
    if "Jec26_V5_G26_C12_T1e4_M12_xHI" in d:
        ax2.plot(z, d["Jec26_V5_G26_C12_T1e4_M12_xHI"], color="#d62728", ls=":", lw=2.0, label=r"Jecmen+26 V.5 inputs at $C=12, 10^4$K ($\chi^2=1156$)")
    if "H2_zevol_C12_xHI" in bp:
        xq = np.quantile(bp["H2_zevol_C12_xHI"], [0.16, 0.50, 0.84], axis=0)
        ax2.fill_between(zb, xq[0], xq[2], color="#9467bd", alpha=0.20, label=r"Path B H2_zevol_C12 (68% post., $\chi^2=6.1$)")
        ax2.plot(zb, xq[1], color="#6a3d9a", lw=1.8)

    for data, mk, col, lbl in [
        (ol.XHI_UMEDA25, "o", "black", "Umeda+25"),
        (ol.XHI_DUROVCIKOVA24, "s", "#2b5c8f", "Ďurovčíková+24"),
        (ol.XHI_GAIKWAD23, "^", "#006600", "Gaikwad+23"),
    ]:
        ax2.errorbar([p.z for p in data], [p.val for p in data],
                     yerr=[[p.err_lo for p in data], [p.err_hi for p in data]],
                     fmt=mk, color=col, ms=4.8, capsize=2.8, ls="none", label=lbl, zorder=10)

    ax2.set_xlim(4.8, 11.2)
    ax2.set_ylim(-0.04, 1.06)
    ax2.set_xlabel("Redshift $z$")
    ax2.set_ylabel(r"Neutral hydrogen fraction $x_{\rm HI}(z)$")
    ax2.set_title(r"Jecmen+26 Sec. V.5 Reproduction vs Path A ($\sigma_\xi$) & Path B")
    ax2.grid(alpha=0.25)
    ax2.legend(loc="lower right", fontsize=6.7, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig6_pathA_jecmen26_sensitivity.png")
    plt.close(fig)


def main():
    summary = json.loads((RES_DIR / "summary.json").read_text())
    fig1_reion_histories(summary)
    fig2_shapley_sobol(summary)
    fig3_sinks_clumping(summary)
    fig4_bayesian_posteriors(summary)
    fig5_population_attribution(summary)
    fig6_pathA_jecmen26_sensitivity(summary)
    print(f"Saved 6 figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
