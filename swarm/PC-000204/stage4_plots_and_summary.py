#!/usr/bin/env python3
"""
Stage 4: Generate publication-quality diagnostic plots and a unified summary JSON
(error budget + scheme/truncation spread + key tables) from Stages 1-3 outputs.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

HC = 197.3269804


def cov_ellipse(ax, mean, cov, n_std=1.0, **kwargs):
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2.0 * n_std * np.sqrt(np.maximum(vals, 0.0))
    ell = Ellipse(xy=mean, width=w, height=h, angle=theta, **kwargs)
    ax.add_patch(ell)


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(script_dir, "data")
    fig_dir = os.path.join(script_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    s1 = json.load(open(os.path.join(data_dir, "stage1_pwqc_results.json")))
    s2 = json.load(open(os.path.join(data_dir, "stage2_eft_results.json")))
    s3 = json.load(open(os.path.join(data_dir, "stage3_stm_3n_results.json")))
    sy = json.load(open(os.path.join(data_dir, "stage3_yamaguchi_results.json")))

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # ---------- Fig 1: PWQC 6x6 Correlation Matrix + 283-292 MeV Comparison ----------
    fig = plt.figure(figsize=(15.4, 4.7))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 1.0, 0.055, 1.28], wspace=0.40,
                          left=0.055, right=0.985, top=0.89, bottom=0.145)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    cax = fig.add_subplot(gs[0, 2])
    ax2 = fig.add_subplot(gs[0, 3])
    labels6 = [r"$a_t^{-1}$", r"$r_{0,t}$", r"$\kappa_t$", r"$a_s^{-1}$", r"$r_{0,s}$", r"$\kappa_s$"]
    for ax, ens, title in [(ax0, "D251", r"D251 ($M_\pi = 283.2$ MeV) corr."),
                           (ax1, "J250", r"J250 ($M_\pi = 199.4$ MeV) corr.")]:
        corr = np.array(s1["combined_correlated"][ens]["corr_tot"])
        im = ax.imshow(corr, vmin=-1, vmax=1, cmap="RdBu_r")
        ax.set_xticks(range(6)); ax.set_xticklabels(labels6)
        ax.set_yticks(range(6)); ax.set_yticklabels(labels6)
        ax.set_title(title)
        ax.grid(False)
        for i in range(6):
            for j in range(6):
                ax.text(j, i, f"{corr[i, j]:+.2f}", ha="center", va="center",
                        color="white" if abs(corr[i, j]) > 0.55 else "black", fontsize=7.5)
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Total correlation", fontsize=8.5)
    cb.ax.tick_params(labelsize=8)

    ax = ax2
    comp = s1["comparison_283_295_MeV"]
    pts = [
        ("BaSc D251\n(283 MeV, a=0.064 fm)", comp["BaSc_D251_2611"]["kappa_t_MeV"][0], comp["BaSc_D251_2611"]["kappa_t_MeV"][1],
         comp["BaSc_D251_2611"]["kappa_s_MeV"][0], comp["BaSc_D251_2611"]["kappa_s_MeV"][1], "C0", "o"),
        ("Zhang Lüscher\n(292 MeV, a=0.105 fm)", comp["Zhang_2605_Luscher"]["kappa_t_MeV"][0],
         [comp["Zhang_2605_Luscher"]["kappa_t_MeV"][2], comp["Zhang_2605_Luscher"]["kappa_t_MeV"][1]],
         comp["Zhang_2605_Luscher"]["kappa_s_MeV"][0],
         [comp["Zhang_2605_Luscher"]["kappa_s_MeV"][2], comp["Zhang_2605_Luscher"]["kappa_s_MeV"][1]], "C1", "s"),
        ("Zhang NPHF-A\n(292 MeV, w/ OPE)", comp["Zhang_2605_NPHF_A"]["kappa_t_MeV"][0],
         [comp["Zhang_2605_NPHF_A"]["kappa_t_MeV"][2], comp["Zhang_2605_NPHF_A"]["kappa_t_MeV"][1]],
         comp["Zhang_2605_NPHF_A"]["kappa_s_MeV"][0],
         [comp["Zhang_2605_NPHF_A"]["kappa_s_MeV"][2], comp["Zhang_2605_NPHF_A"]["kappa_s_MeV"][1]], "C3", "^"),
        ("Zhang NPHF-B\n(292 MeV, no OPE)", comp["Zhang_2605_NPHF_B"]["kappa_t_MeV"][0],
         [comp["Zhang_2605_NPHF_B"]["kappa_t_MeV"][2], comp["Zhang_2605_NPHF_B"]["kappa_t_MeV"][1]],
         comp["Zhang_2605_NPHF_B"]["kappa_s_MeV"][0],
         [comp["Zhang_2605_NPHF_B"]["kappa_s_MeV"][2], comp["Zhang_2605_NPHF_B"]["kappa_s_MeV"][1]], "C2", "v"),
    ]
    for lbl, kt, kte, ks, kse, col, mk in pts:
        xerr = np.array([[kte[0]], [kte[1]]]) if isinstance(kte, list) else kte
        yerr = np.array([[kse[0]], [kse[1]]]) if isinstance(kse, list) else kse
        ax.errorbar(kt, ks, xerr=xerr, yerr=yerr, fmt=mk, color=col, markersize=7, capsize=3, label=lbl)
    ax.plot([-120, 0], [-120, 0], "k--", lw=0.8, alpha=0.5, label=r"SU(4): $\kappa_t = \kappa_s$")
    ax.set_xlabel(r"Deuteron pole $\kappa_t$ [MeV] (virtual $<0$)")
    ax.set_ylabel(r"Dineutron pole $\kappa_s$ [MeV] (virtual $<0$)")
    ax.set_title(r"$M_\pi \approx 283$–$292$ MeV comparison")
    ax.legend(fontsize=7.2, loc="upper left")
    pos1 = ax1.get_position()
    cax.set_position([pos1.x1 + 0.012, pos1.y0, 0.013, pos1.height])
    fig.savefig(os.path.join(fig_dir, "fig1_correlation_and_283MeV_comparison.png"), dpi=200)
    plt.close(fig)

    # ---------- Fig 2: Borromean Triton-Binding Plane (LO pole vs LO a_i^-1 scheme) ----------
    fig, ax = plt.subplots(figsize=(7.6, 5.9))
    bb = s3["borromean_boundary_LO"]
    at_b = np.array([r["a_inv_t_MeV"] for r in bb])
    as_b = np.array([r["a_inv_s_crit_MeV"] for r in bb])
    ok_b = np.isfinite(as_b)
    ax.plot(at_b[ok_b], as_b[ok_b], "k-", lw=2.0, label=r"LO STM $B_3=0$ boundary ($\gamma_i=\kappa_i$, $\kappa_*=67.4$ MeV)")
    ax.fill_between(np.append(at_b[ok_b], 60.0), np.append(as_b[ok_b], -230.0), 20, color="C0", alpha=0.07)

    bba = s3["borromean_boundary_LO_ainv"]
    at_ba = np.array([r["a_inv_t_MeV"] for r in bba])
    as_ba = np.array([r["a_inv_s_crit_MeV"] for r in bba])
    ok_ba = np.isfinite(as_ba)
    ax.plot(at_ba[ok_ba], as_ba[ok_ba], "k--", lw=1.6, alpha=0.85, label=r"LO STM $B_3=0$ boundary ($\gamma_i=a_i^{-1}$, $\kappa_*=73.2$ MeV)")

    ax.axhline(0, color="gray", lw=0.8, ls=":")
    ax.axvline(0, color="gray", lw=0.8, ls=":")

    # Overlay Weinberg corr_L400 trajectory in both (kappa_t, kappa_s) and (a_t^-1, a_s^-1)
    tr = s3["trajectories_3N"]["corr_L400"]["central_rows"]
    ax.plot([r["kappa_t_MeV"] for r in tr], [r["kappa_s_MeV"] for r in tr], "m-", lw=1.9,
            label=r"Weinberg NLO corr L400 in $(\kappa_t,\kappa_s)$")
    ax.plot([r["a_inv_t_MeV"] for r in tr], [r["a_inv_s_MeV"] for r in tr], "m--", lw=1.6, alpha=0.85,
            label=r"Weinberg NLO corr L400 in $(a_t^{-1},a_s^{-1})$")

    # Overlay J250 & D251 in pole-momentum plane, PLUS J250 in (a_t^-1, a_s^-1) showing scheme shift across boundary!
    for ens, col, lbl in [("J250", "C2", r"J250 ($199$ MeV, $\kappa_i$ PWQC corr., 68%)"),
                          ("D251", "C1", r"D251 ($283$ MeV, $\kappa_i$ PWQC corr., 68%)")]:
        c = s1["combined_correlated"][ens]
        m6 = np.array(c["mean"])
        cov6 = np.array(c["cov_tot"])
        m2 = np.array([m6[2], m6[5]])
        cov2 = cov6[np.ix_([2, 5], [2, 5])]
        ax.plot(m2[0], m2[1], "o", color=col, ms=7, zorder=5, label=lbl)
        cov_ellipse(ax, m2, cov2, n_std=1.0, edgecolor=col, facecolor=col, alpha=0.20, lw=1.5)

    # J250 in (a_t^-1, a_s^-1)
    cj = s1["combined_correlated"]["J250"]
    m6j = np.array(cj["mean"]); cov6j = np.array(cj["cov_tot"])
    m2j_a = np.array([m6j[0] * HC, m6j[3] * HC])
    cov2j_a = cov6j[np.ix_([0, 3], [0, 3])] * (HC**2)
    ax.plot(m2j_a[0], m2j_a[1], "s", color="C2", mfc="white", mew=1.8, ms=7, zorder=6,
            label=r"J250 ($199$ MeV, $a_i^{-1}$ PWQC corr.: unbound)")
    cov_ellipse(ax, m2j_a, cov2j_a, n_std=1.0, edgecolor="C2", facecolor="none", ls="--", lw=1.2, alpha=0.8)
    ax.annotate("", xy=(m2j_a[0], m2j_a[1] + 4.0), xytext=(m6j[2], m6j[5] - 4.0),
                arrowprops=dict(arrowstyle="->", color="C2", lw=1.2, ls=":"))

    # Physical, C103, Zhang292
    ax.errorbar(45.8, -8.44, xerr=4.6, yerr=0.62, fmt="*", color="black", ms=11, capsize=3, zorder=6, label=r"Phys (138 MeV, $\kappa_i$)")
    ax.errorbar(-95.1, -150.0, xerr=8.3, yerr=17.0, fmt="D", color="C4", ms=6, capsize=3, label=r"C103 (709 MeV, $\kappa_i$)")
    zl = comp["Zhang_2605_Luscher"]
    zn = comp["Zhang_2605_NPHF_A"]
    ax.errorbar(zl["kappa_t_MeV"][0], zl["kappa_s_MeV"][0],
                xerr=[[zl["kappa_t_MeV"][2]], [zl["kappa_t_MeV"][1]]],
                yerr=[[zl["kappa_s_MeV"][2]], [zl["kappa_s_MeV"][1]]], fmt="s", color="C3", ms=6, capsize=3, label="Zhang Lüscher (292 MeV)")
    ax.errorbar(zn["kappa_t_MeV"][0], zn["kappa_s_MeV"][0],
                xerr=[[zn["kappa_t_MeV"][2]], [zn["kappa_t_MeV"][1]]],
                yerr=[[zn["kappa_s_MeV"][2]], [zn["kappa_s_MeV"][1]]], fmt="^", color="C5", ms=6, capsize=3, label="Zhang NPHF-A (292 MeV)")

    ax.text(-145, -35, "Borromean\nquadrant\n($d, nn$ unbound)", fontsize=8.5, color="0.3",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.80))
    ax.set_xlim(-155, 60)
    ax.set_ylim(-255, 15)
    ax.set_xlabel(r"Triplet LO 2N scale $\gamma_t \in \{\kappa_t, a_t^{-1}\}$ [MeV] ($>0$ bound, $<0$ virtual)")
    ax.set_ylabel(r"Singlet LO 2N scale $\gamma_s \in \{\kappa_s, a_s^{-1}\}$ [MeV] ($>0$ bound, $<0$ virtual)")
    ax.set_title(r"3N Borromean Boundary: LO $\kappa_i$ vs. LO $a_i^{-1}$ Scheme Spread (pionless EFT)")
    ax.legend(fontsize=6.6, loc="lower left", framealpha=0.92, labelspacing=0.26, handlelength=2.0)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_borromean_plane.png"), dpi=200)
    plt.close(fig)

    # ---------- Fig 3: B_d, B_3 (with LO scheme spread), a_nd^{3/2}, a_nd^{1/2} vs M_pi ----------
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.8))
    ax = axes[0]
    trc = s3["trajectories_3N"]["corr_L400"]["central_rows"]
    trd = s3["trajectories_3N"]["diag_L400"]["central_rows"]
    mp_c = np.array([r["Mpi_MeV"] for r in trc])
    b3_pol = np.array([r["B3_tot_LO_MeV"] for r in trc])
    b3_ain = np.array([r["B3_tot_LO_ainv_MeV"] for r in trc])
    b3_nlo = np.array([r["B3_NLO_MeV"] + r["B_d_MeV"] if r["B3_NLO_MeV"] > 0 else 0.0 for r in trc])
    ax.plot(mp_c, [r["B_d_MeV"] for r in trc], "k--", lw=1.7, label=r"$B_d$ (corr L400; 2.35 MeV at $M_\pi^{\rm phys}$)")
    ax.fill_between(mp_c, np.minimum(b3_pol, b3_ain), np.maximum(b3_pol, b3_ain), color="C0", alpha=0.14,
                    label=r"LO 2N-input scheme spread ($\kappa_i$ vs. $a_i^{-1}$)")
    ax.plot(mp_c, b3_pol, "C0-", lw=2.0, label=r"$B_3$ tot LO ($\kappa_i$ input; unbinds 255.2 MeV)")
    ax.plot(mp_c, b3_ain, "C4--", lw=1.8, label=r"$B_3$ tot LO ($a_i^{-1}$ input; unbinds 240.4 MeV)")
    ax.plot(mp_c, b3_nlo, "C1-.", lw=1.8, label=r"$B_3$ tot NLO@1 GeV (unbinds 248.6 MeV)")
    ax.plot([r["Mpi_MeV"] for r in trd], [r["B3_tot_LO_MeV"] for r in trd], "C0:", lw=1.3, label=r"$B_3$ tot LO ($\kappa_i$, diag L400)")
    ax.plot([138.1], [2.2246], "k*", ms=9, label=r"Exp $B_d=2.225$, $B_3=8.482$ MeV")
    ax.plot([138.1], [8.482], "C0*", ms=9)
    # Discrete ensembles: LO pole + NDA 3N, plus open marker for LO a_inv (unbound at J250!)
    for nm, mk in [("J250_PWQC_corr", "o"), ("D251_PWQC_corr", "s")]:
        e = s3["ensembles_3N"][nm]
        ylo = e["NDA_3N_Lam500"]["c3N_-1"]["B3_LO_MeV"]
        yhi = e["NDA_3N_Lam500"]["c3N_+1"]["B3_LO_MeV"]
        yc = e["B3_LO_central_MeV"]
        ax.errorbar(e["Mpi_MeV"], yc, yerr=[[max(yc - ylo, 0)], [max(yhi - yc, 0)]],
                    fmt=mk, color="C2", ms=6.5, capsize=4,
                    label=r"J250 / D251 LO($\kappa_i$) + NDA 3N" if nm.startswith("J") else None)
    ax.plot([199.4], [0.0], "v", color="C4", mfc="white", mew=1.6, ms=7,
            label=r"J250 LO($a_i^{-1}$) & Yamaguchi (unbound)")
    ax.set_xlabel(r"$M_\pi$ [MeV]")
    ax.set_ylabel(r"Binding energy [MeV]")
    ax.set_title(r"Deuteron & Triton Binding vs. $M_\pi$ (Scheme Spread)")
    ax.set_xlim(135, 305)
    ax.set_ylim(-0.4, 12.2)
    ax.legend(fontsize=6.8, loc="upper right", framealpha=0.92)

    ax = axes[1]
    mp_sc = np.array([r["Mpi_MeV"] for r in trc if np.isfinite(r["a_q_NLO_fm"]) and r["a_q_NLO_fm"] < 60])
    aq_lo = np.array([r["a_q_LO_fm"] for r in trc if np.isfinite(r["a_q_NLO_fm"]) and r["a_q_NLO_fm"] < 60])
    aq_nl = np.array([r["a_q_NLO_fm"] for r in trc if np.isfinite(r["a_q_NLO_fm"]) and r["a_q_NLO_fm"] < 60])
    ah_lo = np.array([r["a_half_LO_fm"] for r in trc if np.isfinite(r["a_q_NLO_fm"]) and r["a_q_NLO_fm"] < 60])
    ah_nl = np.array([r["a_half_NLO_fm"] for r in trc if np.isfinite(r["a_q_NLO_fm"]) and r["a_q_NLO_fm"] < 60])
    ax.plot(mp_sc, aq_lo, "C0--", lw=1.6, label=r"$a_{nd}^{3/2}$ LO (no LO 3NF)")
    ax.plot(mp_sc, aq_nl, "C0-", lw=2.0, label=r"$a_{nd}^{3/2}$ NLO ($Z$-param)")
    ax.plot(mp_sc, ah_lo, "C3--", lw=1.6, label=r"$a_{nd}^{1/2}$ LO ($\kappa_i$, fixed $\kappa_*$)")
    ax.plot(mp_sc, ah_nl, "C3-", lw=2.0, label=r"$a_{nd}^{1/2}$ NLO (fixed $H_0^{(1)}$)")
    ax.errorbar(138.1, 6.35, yerr=0.02, fmt="o", color="C0", ms=6, capsize=3, label=r"Exp $a_{nd}^{3/2}=6.35(2)$ fm")
    ax.errorbar(138.1, 0.65, yerr=0.04, fmt="s", color="C3", ms=6, capsize=3, label=r"Exp $a_{nd}^{1/2}=0.65(4)$ fm")
    ax.set_xlabel(r"$M_\pi$ [MeV]")
    ax.set_ylabel(r"$nd$ scattering length [fm]")
    ax.set_title(r"Quartet & Doublet $nd$ Scattering Lengths ($M_\pi < M_\pi^\star$)")
    ax.set_xlim(135, 225)
    ax.set_ylim(-2, 40)
    ax.legend(fontsize=7.6, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_3n_vs_mpi.png"), dpi=200)
    plt.close(fig)

    # ---------- Fig 4: Cutoff Convergence & Physical-Point K_{B3,tot} Scheme/Cutoff Audit (2x2) ----------
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2))
    bc = s3["borromean_cutoff_convergence"]
    lams = [r["Lam"] for r in bc]

    # Panel (a): Off-anchor Borromean B3 (symlog)
    ax = axes[0, 0]
    ax.plot(lams, [r["B3_LO"] for r in bc], "C0-o", lw=1.9, label=r"LO ($H_0^{\rm LO}(\Lambda)$)")
    ax.plot(lams, [r["B3_NLO_same_r"] for r in bc], "C1-s", lw=1.9, label=r"NLO (fixed $r_i=r_i^{\rm phys}$, unbound)")
    ax.plot(lams, [r["B3_NLO_var_r"] for r in bc], "C3-^", lw=1.9, label=r"NLO ($r_t=2.0, r_s=3.0$ fm)")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1.0, linscale=1.15)
    ax.set_ylim(-0.08, 300)
    ax.set_yticks([0.0, 0.5, 1.0, 10.0, 100.0])
    ax.set_yticklabels(["0", "0.5", "1", "10", "100"])
    ax.set_xlabel(r"STM UV cutoff $\Lambda$ [MeV]")
    ax.set_ylabel(r"Borromean $B_3$ [MeV] (symlog)")
    ax.set_title(r"(a) $B_3$ at $(a_t^{-1},a_s^{-1})=(-20,-50)$ MeV")
    ax.legend(fontsize=7.6, loc="upper left")

    # Panel (b): Perturbative Delta K3 exposing log (same-r) vs linear (var-r) UV divergence
    ax = axes[0, 1]
    ax.plot(lams, [r["K3_LO"] for r in bc], "C0-o", lw=1.9, label=r"$K_3^{\rm LO}$ ($28.8 \to 25.9$ MeV)")
    ax.plot(lams, [r["dK3_NLO_same_r"] for r in bc], "C1-s", lw=1.9, label=r"$\Delta K_3^{\rm NLO}$ (same-$r$, $\sim -\ln\Lambda$)")
    ax.plot(lams, [r["dK3_NLO_var_r"] for r in bc], "C3-^", lw=1.9, label=r"$\Delta K_3^{\rm NLO}$ (var-$r$, $\sim +\Lambda$)")
    ax.axhline(0.0, color="k", ls=":", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel(r"STM UV cutoff $\Lambda$ [MeV]")
    ax.set_ylabel(r"$K_3^{\rm LO}$ or $\Delta K_3^{\rm NLO}$ [MeV]")
    ax.set_title(r"(b) Fixed-$H_0^{(1)}$ Off-Anchor UV Behavior")
    ax.legend(fontsize=7.6, loc="upper left")

    # Panel (c): Physical-point doublet a_nd^{1/2}
    ax = axes[1, 0]
    dc = [r for r in s3["doublet_convergence"] if r["N"] == 160]
    lams_d = [r["Lam"] for r in dc]
    ax.plot(lams_d, [r["a_half_LO_fm"] for r in dc], "C0-o", lw=1.9, label=r"$a_{nd}^{1/2}$ LO ($\kappa_i$ input)")
    ax.plot(lams_d, [r["a_half_NLO_fm"] for r in dc], "C1-s", lw=1.9, label=r"$a_{nd}^{1/2}$ NLO ($Z$-param)")
    ax.axhline(0.65, color="k", ls="--", lw=1.0, label=r"Exp $a_{nd}^{1/2}=0.65(4)$ fm")
    ax.axhspan(0.61, 0.69, color="k", alpha=0.1)
    ax.set_xscale("log")
    ax.set_ylim(0.25, 1.05)
    ax.set_xlabel(r"STM UV cutoff $\Lambda$ [MeV]")
    ax.set_ylabel(r"$a_{nd}^{1/2}$ [fm]")
    ax.set_title(r"(c) Physical-point Doublet $a_{nd}^{1/2}$ (Fixed $2N$ Scales)")
    ax.legend(fontsize=7.6, loc="center right", bbox_to_anchor=(0.98, 0.56))

    # Panel (d): Physical-point K_{B3,tot} across LO/NLO schemes and UV cutoff (Weinberg_corr_L400, dr=0)
    ax = axes[1, 1]
    ka = s3["phys_K_scheme_cutoff_audit_corr_L400"]
    lams_k = [r["Lam_MeV"] for r in ka]
    ax.plot(lams_k, [r["K_tot_LO_pole"] for r in ka], "C0-o", lw=2.0, label=r"LO ($\kappa_i$ input, UV-converged)")
    ax.plot(lams_k, [r["K_tot_LO_ainv"] for r in ka], "C4-^", lw=2.0, label=r"LO ($a_i^{-1}$ input, UV-converged)")
    ax.plot(lams_k, [r["K_tot_NLO_Z"] for r in ka], "C1-s", lw=1.9, label=r"NLO ($Z$, fixed $H_0^{(1)}$, $\ln\Lambda$ drift)")
    ax.plot(lams_k, [r["K_tot_NLO_ERE"] for r in ka], "C3--d", lw=1.7, label=r"NLO (ERE, fixed $H_0^{(1)}$, $\ln\Lambda$ drift)")
    y3 = sy["anchored_yamaguchi_3nf"]
    y3_lo = min(r["phys_K_corr_L400"]["dr_zero"]["K_B3_tot"] for r in y3)
    y3_hi = max(r["phys_K_corr_L400"]["dr_zero"]["K_B3_tot"] for r in y3)
    ax.axhspan(y3_lo, y3_hi, color="0.3", alpha=0.18,
               label=rf"Yamaguchi+3NF ($B_3=8.482$, $\beta_3=200\text{{--}}600$): $[{y3_lo:.2f},{y3_hi:.2f}]$")
    ky0 = sy["phys_K_yamaguchi_corr_L400"]["dr_zero"]["K_B3_tot"]
    ax.axhline(ky0, color="0.35", ls=":", lw=1.4, label=rf"Yamaguchi no-3NF: ${ky0:.2f}$")
    ax.set_xscale("log")
    ax.set_ylim(-2.02, -0.40)
    ax.set_xlabel(r"STM UV cutoff $\Lambda$ [MeV]")
    ax.set_ylabel(r"$K_{B_3,\rm tot}$ (corr L400, $dr_i/dM_\pi=0$)")
    ax.set_title(r"(d) $K_{B_3,\rm tot}$ Scheme & Cutoff Dependence")
    ax.legend(fontsize=6.7, loc="lower left", framealpha=0.92, labelspacing=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_cutoff_convergence.png"), dpi=200)
    plt.close(fig)

    print(f"Saved 4 figures to {fig_dir}/")

    # Derived summary reading exact values directly from Stage 3 & Yamaguchi JSONs (zero hardcoded floats)
    k_table = {}
    for k, v in s3["phys_derivatives"].items():
        k_table[k] = {
            "K_d": v["K_d"],
            "K_d_LO_ainv": v["K_d_LO_ainv"],
            "K_aq_LO": v["K_aq_LO"],
            "K_aq_NLO": v["K_aq_NLO"],
            "K_B3_minus_Bd_LO": v["K_t_LO"],
            "K_B3_minus_Bd_LO_ainv": v["K_t_LO_ainv"],
            "K_B3_minus_Bd_NLO": v["K_t_NLO"],
            "K_B3_tot_LO": v["K_t_tot_LO"],
            "K_B3_tot_LO_ainv": v["K_t_tot_LO_ainv"],
            "K_B3_tot_NLO": v["K_t_tot_NLO"],
            "dBd_dMpi_MeV_per_MeV": v["dBd_dMpi_MeV_per_MeV"],
            "dB3_sep_dMpi_LO": v["dB3_dMpi_LO_MeV_per_MeV"],
            "dB3_tot_dMpi_LO": v["dB3_tot_dMpi_LO_MeV_per_MeV"],
            "K_B3_minus_Bd_3N_NDA_Lam500": v["K_t_3N_NDA_Lam500"],
            "K_B3_tot_3N_NDA_Lam500": v["K_t_tot_3N_NDA_Lam500"],
            "K_B3_tot_3N_NDA_Lam500_ainv": v["K_t_tot_3N_NDA_Lam500_ainv"],
            "da_half_dMpi_NLO_fm_per_MeV": v["da_half_dMpi_NLO_fm_per_MeV"],
        }

    j250_e = s3["ensembles_3N"]["J250_PWQC_corr"]
    j250_t3 = s3["ensembles_3N"]["J250_Tab3_diag"]
    j250_a = s3["ensembles_3N_ainv"]["J250_PWQC_corr"]
    j250_t3a = s3["ensembles_3N_ainv"]["J250_Tab3_diag"]
    d251_e = s3["ensembles_3N"]["D251_PWQC_corr"]
    d251_a = s3["ensembles_3N_ainv"]["D251_PWQC_corr"]
    ymap = {r["name"]: r for r in sy["doublet_ensembles"]}
    t400 = s3["trajectories_3N"]["corr_L400"]
    t450 = s3["trajectories_3N"]["corr_L450"]
    td400 = s3["trajectories_3N"]["diag_L400"]
    k400 = s3["phys_derivatives"]["Weinberg_corr_L400"]

    err_budget = {
        "J250_B3_MeV": {
            "LO_pole_central": j250_e["B3_LO_central_MeV"],
            "LO_pole_MC_mean_std": [j250_e["B3_LO_mean_MeV"], j250_e["B3_LO_std_MeV"]],
            "LO_pole_P_bound": j250_e["P_bound_LO"],
            "LO_pole_64GeV": s3["j250_uv_convergence"][-1]["B3_LO_MeV"],
            "LO_pole_NDA_3N_Lam500_band": [j250_e["NDA_3N_Lam500"]["c3N_-1"]["B3_LO_MeV"], j250_e["NDA_3N_Lam500"]["c3N_+1"]["B3_LO_MeV"]],
            "LO_ainv_central": j250_a["B3_LO_central_MeV"],
            "LO_ainv_max_ev_thr": j250_a["max_ev_thr_central"],
            "LO_ainv_MC_mean_std": [j250_a["B3_LO_mean_MeV"], j250_a["B3_LO_std_MeV"]],
            "LO_ainv_P_bound": j250_a["P_bound_LO"],
            "LO_ainv_Tab3_max_ev_thr": j250_t3a["max_ev_thr_central"],
            "NLO_1GeV_central": j250_e["B3_NLO_central_MeV"],
            "NLO_1GeV_P_bound": j250_e["P_bound_NLO"],
            "corr_vs_Tab3_diag_shift_LO_pole": j250_e["B3_LO_central_MeV"] - j250_t3["B3_LO_central_MeV"],
            "yamaguchi_Tab3_max_ev_thr": ymap["J250_199_Tab3"]["max_ev_thr"],
            "yamaguchi_PWQC_corr_max_ev_thr": ymap["J250_199_PWQC_corr"]["max_ev_thr"],
            "yamaguchi_3nf_PWQC_corr_max_ev_thr_band": [
                min(r["J250_PWQC_corr_max_ev_thr"] for r in sy["anchored_yamaguchi_3nf"]),
                max(r["J250_PWQC_corr_max_ev_thr"] for r in sy["anchored_yamaguchi_3nf"]),
            ],
            "note": "Binding at J250 is scheme-dependent at LO (bound in kappa_i input, unbound in a_i^-1 input and Yamaguchi/Yamaguchi+3NF); single lattice spacing a=0.0642 fm.",
        },
        "D251_B3_MeV": {
            "LO_pole_central": d251_e["B3_LO_central_MeV"],
            "LO_pole_P_bound": d251_e["P_bound_LO"],
            "LO_ainv_central": d251_a["B3_LO_central_MeV"],
            "LO_ainv_P_bound": d251_a["P_bound_LO"],
            "LO_ainv_max_ev_thr": d251_a["max_ev_thr_central"],
            "D251_vs_Zhang292_Luscher_delta_kappa_MeV": [comp["Zhang_2605_Luscher"]["kappa_t_MeV"][0] - s1["combined_correlated"]["D251"]["mean"][2],
                                                         comp["Zhang_2605_Luscher"]["kappa_s_MeV"][0] - s1["combined_correlated"]["D251"]["mean"][5]],
            "D251_vs_Zhang292_NPHF_A_delta_kappa_MeV": [comp["Zhang_2605_NPHF_A"]["kappa_t_MeV"][0] - s1["combined_correlated"]["D251"]["mean"][2],
                                                        comp["Zhang_2605_NPHF_A"]["kappa_s_MeV"][0] - s1["combined_correlated"]["D251"]["mean"][5]],
        },
        "Borromean_window_MeV": {
            "corr_L400_central_Mpi_d": t400["central_Mpi_star_d_MeV"],
            "corr_L400_central_Mpi_t_LO_pole": t400["central_Mpi_star_t_LO_MeV"],
            "corr_L400_central_Delta_LO_pole": t400["central_Delta_Borr_LO_MeV"],
            "corr_L400_central_Mpi_t_LO_ainv": t400["central_Mpi_star_t_LO_ainv_MeV"],
            "corr_L400_central_Delta_LO_ainv": t400["central_Delta_Borr_LO_ainv_MeV"],
            "corr_L400_central_Mpi_t_NLO_1GeV": t400["central_Mpi_star_t_NLO_MeV"],
            "corr_L400_central_Delta_NLO_1GeV": t400["central_Delta_Borr_NLO_MeV"],
            "corr_L400_central_Mpi_t_yamaguchi": sy["borromean_window_yamaguchi"]["corr_L400"]["Mpi_star_t_MeV"],
            "corr_L400_central_Delta_yamaguchi": sy["borromean_window_yamaguchi"]["corr_L400"]["Delta_Borr_MeV"],
            "corr_L400_central_Mpi_t_yamaguchi_3nf_band": [
                min(r["borromean_window"]["corr_L400"]["Mpi_star_t_MeV"] for r in sy["anchored_yamaguchi_3nf"]),
                max(r["borromean_window"]["corr_L400"]["Mpi_star_t_MeV"] for r in sy["anchored_yamaguchi_3nf"]),
            ],
            "corr_L400_central_Delta_yamaguchi_3nf_band": [
                min(r["borromean_window"]["corr_L400"]["Delta_Borr_MeV"] for r in sy["anchored_yamaguchi_3nf"]),
                max(r["borromean_window"]["corr_L400"]["Delta_Borr_MeV"] for r in sy["anchored_yamaguchi_3nf"]),
            ],
            "corr_L400_LO_pole_8GeV": s3["borromean_window_audit_corr_L400"]["cutoff_convergence"][-1]["Mpi_star_t_LO_pole_MeV"],
            "corr_L400_LO_ainv_8GeV": s3["borromean_window_audit_corr_L400"]["cutoff_convergence"][-1]["Mpi_star_t_LO_ainv_MeV"],
            "corr_L400_NDA_3N_LO_pole": s3["borromean_window_audit_corr_L400"]["NDA_3N_Lam500"]["LO_pole"],
            "corr_L400_NDA_3N_LO_ainv": s3["borromean_window_audit_corr_L400"]["NDA_3N_Lam500"]["LO_ainv"],
            "corr_L400_filtered_MC_Mpi_d": t400["Mpi_star_d_MeV"],
            "corr_L400_filtered_MC_Mpi_t_LO_pole": t400["Mpi_star_t_LO_MeV"],
            "corr_L400_filtered_MC_Mpi_t_LO_ainv": t400["Mpi_star_t_LO_ainv_MeV"],
            "corr_L400_filtered_MC_Mpi_t_NLO": t400["Mpi_star_t_NLO_MeV"],
            "cutoff_shift_L400_to_L450_central_Mpi_t_LO_pole": t450["central_Mpi_star_t_LO_MeV"] - t400["central_Mpi_star_t_LO_MeV"],
            "cutoff_shift_L400_to_L450_central_Mpi_t_LO_ainv": t450["central_Mpi_star_t_LO_ainv_MeV"] - t400["central_Mpi_star_t_LO_ainv_MeV"],
            "corr_vs_diag_L400_central_shift_Mpi_t_LO_pole": t400["central_Mpi_star_t_LO_MeV"] - td400["central_Mpi_star_t_LO_MeV"],
        },
        "K_B3_tot_corr_L400": {
            "LO_pole_1GeV": k400["K_t_tot_LO"],
            "LO_ainv_1GeV": k400["K_t_tot_LO_ainv"],
            "NLO_Z_1GeV": k400["K_t_tot_NLO"],
            "NLO_ERE_1GeV": s3["phys_K_scheme_cutoff_audit_corr_L400"][1]["K_tot_NLO_ERE"],
            "LO_pole_8GeV": s3["phys_K_scheme_cutoff_audit_corr_L400"][-1]["K_tot_LO_pole"],
            "LO_ainv_8GeV": s3["phys_K_scheme_cutoff_audit_corr_L400"][-1]["K_tot_LO_ainv"],
            "NLO_Z_8GeV": s3["phys_K_scheme_cutoff_audit_corr_L400"][-1]["K_tot_NLO_Z"],
            "yamaguchi_dr_zero": sy["phys_K_yamaguchi_corr_L400"]["dr_zero"]["K_B3_tot"],
            "yamaguchi_dr_corr_L400": sy["phys_K_yamaguchi_corr_L400"]["dr_corr_L400"]["K_B3_tot"],
            "yamaguchi_3nf_dr_zero_band": [
                min(r["phys_K_corr_L400"]["dr_zero"]["K_B3_tot"] for r in sy["anchored_yamaguchi_3nf"]),
                max(r["phys_K_corr_L400"]["dr_zero"]["K_B3_tot"] for r in sy["anchored_yamaguchi_3nf"]),
            ],
            "yamaguchi_3nf_dr_corr_L400_band": [
                min(r["phys_K_corr_L400"]["dr_corr_L400"]["K_B3_tot"] for r in sy["anchored_yamaguchi_3nf"]),
                max(r["phys_K_corr_L400"]["dr_corr_L400"]["K_B3_tot"] for r in sy["anchored_yamaguchi_3nf"]),
            ],
            "NDA_3N_LO_pole": k400["K_t_tot_3N_NDA_Lam500"],
            "NDA_3N_LO_ainv": k400["K_t_tot_3N_NDA_Lam500_ainv"],
            "scheme_truncation_span_1GeV": [
                float(min(k400["K_t_tot_NLO"][0], k400["K_t_tot_LO"][0], k400["K_t_tot_LO_ainv"][0])),
                float(max(k400["K_t_tot_NLO"][0], k400["K_t_tot_LO"][0], k400["K_t_tot_LO_ainv"][0])),
            ],
            "corr_slope_check": s3["phys_K_corr_slope_check_corr_L400"],
        },
    }

    summary = {
        "phys_quartet_LO_fm": s3["quartet_convergence"][-1]["a_lo_fm"],
        "phys_quartet_NLO_fm": s3["quartet_convergence"][-1]["a_nlo_fm"],
        "phys_quartet_N2LO_fm": s3["quartet_convergence"][-1]["a_n2lo_fm"],
        "yamaguchi_quartet_fm": sy["quartet_phys"]["a_q_fm"],
        "efimov_ratios": s3["efimov_ratios"],
        "su4_borromean_crit_MeV": s3["su4_borromean_crit_MeV"],
        "su4_borromean_crit_L4000_MeV": s3["su4_borromean_crit_L4000_MeV"],
        "su4_borromean_crit_ainv_MeV": s3["su4_borromean_crit_ainv_MeV"],
        "dlogB3sep_dlogkstar": s3["dlogB3sep_dlogkstar"],
        "dlogB3tot_dlogkstar": s3["dlogB3tot_dlogkstar"],
        "K_B3sep_3N_NDA_Lam500": s3["K_B3sep_3N_NDA_Lam500"],
        "K_B3tot_3N_NDA_Lam500": s3["K_B3tot_3N_NDA_Lam500"],
        "K_B3sep_3N_NDA_Lam500_ainv": s3["K_B3sep_3N_NDA_Lam500_ainv"],
        "K_B3tot_3N_NDA_Lam500_ainv": s3["K_B3tot_3N_NDA_Lam500_ainv"],
        "phys_K_table": k_table,
        "error_budget": err_budget,
    }
    out_path = os.path.join(data_dir, "stage4_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
