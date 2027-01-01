#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-007591 from saved JSON outputs.

Reads only results_summary.json, extra_checks.json, and data/AL_eff_tables.npz
(no external cache dependency). Writes PNGs to figures/.
"""
import json
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.8,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 180,
})


def load_json(name):
    with open(os.path.join(HERE, name)) as f:
        return json.load(f)


def fig1_forensic_ladder(res, ext):
    """Left: NHW23/ACT 20-pt forensic & 2M++ covariance ladder (exact P-ACT-LB chain).
    Right: Per-point chi2 decomposition at fiducial GR (Om=0.311, sigma8=0.815).
    """
    ladder = res.get("ladder", [])
    keep_idx = [0, 1, 3, 5, 7, 9, 11, 12, 13, 14, 15, 16, 17]
    has_ladder = len(ladder) > max(keep_idx)
    short_labels = [
        "P-ACT-LB (no $f\\sigma_8$)",
        "P-ACT-LB + 20 pts (exact)",
        "19 pts (drop Howlett+15 dup)",
        "19 pts (drop Said+20)",
        "18 pts (drop Said, Turner)",
        "17 pts (drop Said, Turner, Boruah)",
        "16 pts (drop all 4 legacy PV)",
        "11 pts (clean RSD only)",
        "20 pts + 2M++ cov ($\\rho=0.481$)",
        "20 pts + 2M++ cov ($\\rho=0.700$)",
        "20 pts: both raw ($\\rho=0.413$)",
        "20 pts: both J10-lin ($\\rho=0.442$)",
        "DESI PV + 11 clean RSD",
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.4), gridspec_kw={"width_ratios": [1.28, 1.0]})

    if has_ladder:
        rows = [ladder[i] for i in keep_idx]
        y = np.arange(len(rows))[::-1]
        means = np.array([r["mean"] for r in rows])
        em = np.array([r["em"] for r in rows])
        ep = np.array([r["ep"] for r in rows])
        sigs = np.array([r["sigma_from_055"] for r in rows])
        colors = []
        for i, s in zip(keep_idx, sigs):
            if i == 1:
                colors.append("#c0392b")
            elif i == 17:
                colors.append("#1f77b4")
            elif i in (13, 14, 15, 16):
                colors.append("#d68910")
            else:
                colors.append("#2c3e50")

        ax1.axvline(0.55, color="#196f3d", ls="--", lw=1.4, label="GR ($\\gamma=0.55$)")
        for yi, m, l, u, c, s, bf in zip(y, means, em, ep, colors, sigs, [r["log10_bf10"] for r in rows]):
            ax1.errorbar(m, yi, xerr=[[l], [u]], fmt="o", color=c, ms=5.5, lw=1.6, capsize=3)
            ax1.text(0.735, yi, f"{s:+.2f}$\\sigma$ (BF {bf:+.2f})", va="center", ha="left", fontsize=7.6, color=c)
        ax1.set_yticks(y)
        ax1.set_yticklabels(short_labels)
        ax1.set_xlim(0.535, 0.815)
        ax1.set_xlabel("$\\gamma$ (flat $\\Lambda$CDM, $a=1$ norm, P-ACT-LB)")
        ax1.set_title("A. Forensic Audit & 2M++ Covariance Ladder")
        ax1.legend(loc="upper center", bbox_to_anchor=(0.45, -0.14), frameon=True)
        ax1.grid(axis="x", alpha=0.25)
    else:
        ax1.text(0.5, 0.5, "Optional LAMBDA chains not present\n(run download_data.py --with-lambda)",
                 ha="center", va="center", transform=ax1.transAxes, fontsize=9.5)
        ax1.set_title("A. Forensic Audit & 2M++ Covariance Ladder")
        ax1.axis("off")

    # Right panel: per-point pull at GR and dchi2(0.63 - GR)
    pts = sorted(ext["nhw23_decomposition"]["points"], key=lambda p: p["dchi2_063_minus_GR"])
    names = [f"{p['name']} ($z={p['z']:.3g}$)" for p in pts]
    dchi2 = np.array([p["dchi2_063_minus_GR"] for p in pts])
    yp = np.arange(len(pts))[::-1]
    bc = ["#c0392b" if d < -1.0 else ("#2980b9" if d > 0.5 else "#7f8c8d") for d in dchi2]
    ax2.barh(yp, dchi2, color=bc, height=0.72, alpha=0.88)
    ax2.axvline(0.0, color="k", lw=0.9)
    ax2.set_yticks(yp)
    ax2.set_yticklabels(names, fontsize=7.6)
    ax2.set_xlabel("$\\Delta\\chi^2 = \\chi^2(\\gamma=0.63) - \\chi^2(\\gamma=0.55)$")
    ax2.set_title("B. Per-Point Contribution (20-pt NHW23/ACT)")
    ax2.grid(axis="x", alpha=0.25)
    tot_d = ext["nhw23_decomposition"]["total_dchi2"]
    ax2.text(0.02, 0.03, f"Net $\\Delta\\chi^2$ = {tot_d:+.2f}\n(Said+20 = {ext['nhw23_decomposition']['points'][3]['dchi2_063_minus_GR']:+.2f})",
             transform=ax2.transAxes, fontsize=7.8, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc"))

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_forensic_ladder.png"))
    plt.close(fig)


def fig2_normalization_mechanism(res, ext):
    """Left: A_L^eff(Omega_m=0.30, gamma) under a=1 vs a*=0.01 + R(L) spread.
    Middle: Binned P-ACT-LB chi2 shifts relative to gamma~0.55.
    Right: Normalization flip on CMB-only / CMB+lens / CMB+lens+BAO.
    """
    al = np.load(os.path.join(HERE, "data", "AL_eff_tables.npz"))
    i30 = int(np.argmin(np.abs(al["om_g"] - 0.30)))
    g_g = al["g_g"]
    m = (g_g >= 0.0) & (g_g <= 1.2)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.2, 4.3))

    ax1.plot(g_g[m], al["AL_a1"][i30, m], color="#c0392b", lw=2.0, label="$a=1$ norm (NHW23 / ACT)")
    ax1.plot(g_g[m], al["AL_astar"][i30, m], color="#1f77b4", lw=2.0, label="$a_*=0.01$ norm (physical)")
    # Overlay direct EH98 R(L=150) dots & [50,1000] bars
    for nm, col, mk in [("a1", "#c0392b", "o"), ("astar", "#1f77b4", "s")]:
        pr = ext["direct_27pt_clkk"]["profiles"][nm]
        gs = [r["gamma"] for r in pr if r["gamma"] <= 1.05]
        r150 = [r["R_150"] for r in pr if r["gamma"] <= 1.05]
        ax1.scatter(gs, r150, color=col, marker=mk, s=26, zorder=4, label=f"EH98 $R(L=150)$ ({nm})")
    ax1.axhline(1.0, color="k", ls=":", lw=1.0)
    ax1.axvline(0.55, color="#196f3d", ls="--", lw=1.2)
    ax1.axhspan(1.0606 - 0.0366, 1.0606 + 0.0366, color="#f39c12", alpha=0.14, label="P-ACT-L $A_L = 1.061\\pm0.037$")
    ax1.set_xlabel("$\\gamma$")
    ax1.set_ylabel("$A_L^{\\mathrm{eff}} = C_L^{\\kappa\\kappa}(\\gamma)/C_L^{\\kappa\\kappa}(\\mathrm{GR})$")
    ax1.set_title("A. CMB Lensing Amplitude vs. Norm")
    ax1.legend(loc="best", fontsize=7.2, frameon=True)
    ax1.grid(alpha=0.25)

    bins = ext["binned_pactlb_chi2"]
    if bins:
        gb = np.array([b["g_mean"] for b in bins])
        c_cmb = np.array([b["chi2_CMB"] for b in bins]) - bins[0]["chi2_CMB"]
        c_lens = np.array([b["chi2_lens"] for b in bins]) - bins[0]["chi2_lens"]
        c_bao = np.array([b["chi2_BAO"] for b in bins]) - bins[0]["chi2_BAO"]
        c_tot = np.array([b["chi2_tot"] for b in bins]) - bins[0]["chi2_tot"]
        ax2.plot(gb, c_cmb, "-o", color="#8e44ad", lw=1.8, ms=4.5, label="$\\Delta\\chi^2_{\\mathrm{CMB}}$")
        ax2.plot(gb, c_lens, "-s", color="#c0392b", lw=1.8, ms=4.5, label="$\\Delta\\chi^2_{\\mathrm{lens}}$ (rises!)")
        ax2.plot(gb, c_bao, "-^", color="#2980b9", lw=1.8, ms=4.5, label="$\\Delta\\chi^2_{\\mathrm{BAO}}$ (drops!)")
        ax2.plot(gb, c_tot, "--k", lw=1.4, label="$\\Delta\\chi^2_{\\mathrm{tot}}$")
        ax2.axhline(0.0, color="k", ls=":", lw=0.9)
        ax2.set_xlabel("$\\gamma$ (bin mean, P-ACT-LB, $a=1$)")
        ax2.set_ylabel("$\\Delta\\langle\\chi^2\\rangle$ vs. $\\gamma\\approx0.55$")
        ax2.set_title("B. Exact P-ACT-LB $\\chi^2$ Breakdown")
        ax2.legend(loc="upper left", fontsize=7.6, frameon=True)
        ax2.grid(alpha=0.25)

    na = res["norm_audit"]
    pairs = [
        ("P-ACT\n(primary)", na[0], na[1]),
        ("P-ACT-L\n(+CMB lens)", na[2], na[3]),
        ("P-ACT-LB\n(+DR1 BAO)", na[4], na[5]),
        ("P-ACT-LB\n(+DR2 BAO)", na[6], na[7]),
    ]
    yp = np.arange(len(pairs))[::-1]
    ax3.axvline(0.55, color="#196f3d", ls="--", lw=1.3, label="GR ($\\gamma=0.55$)")
    for yi, (lbl, r1, ra) in zip(yp, pairs):
        ax3.errorbar(r1["gamma_mean"], yi + 0.14, xerr=[[r1["gamma_em"]], [r1["gamma_ep"]]],
                     fmt="o", color="#c0392b", ms=5.5, lw=1.6, capsize=3, label="$a=1$ norm" if yi == 3 else None)
        ax3.errorbar(ra["gamma_mean"], yi - 0.14, xerr=[[ra["gamma_em"]], [ra["gamma_ep"]]],
                     fmt="s", color="#1f77b4", ms=5.5, lw=1.6, capsize=3, label="$a_*=0.01$ norm" if yi == 3 else None)
    ax3.set_yticks(yp)
    ax3.set_yticklabels([p[0] for p in pairs])
    ax3.set_xlim(-0.02, 0.80)
    ax3.set_xlabel("$\\gamma$ (flat prior $U[0,2]$, no $f\\sigma_8$)")
    ax3.set_title("C. Normalization Flip Without $f\\sigma_8$")
    ax3.legend(loc="lower right", fontsize=7.6, frameon=True)
    ax3.grid(axis="x", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_normalization_mechanism.png"))
    plt.close(fig)


def fig3_joint_constraints(res):
    """Side-by-side comparison of main 7D MCMC joint constraints under both a=1 and a*=0.01."""
    mm = res["main_mcmc"]
    n_half = len(mm) // 2
    a1_rows = mm[:n_half]
    as_rows = mm[n_half:]
    order = [0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 13, 14, 15, 16, 17]
    labels = [
        "P-ACT-L + DR1 BAO + 20 pts (NHW23/ACT)",
        "P-ACT-L + DR2 BAO + 20 pts (NHW23/ACT)",
        "P-ACT-L + DR2 BAO + 17 pts (no S,T,B)",
        "P-ACT-L + DR2 BAO + DESI PV",
        "P-ACT-L + DR2 BAO + DESI PV + KiDS-L",
        "P-ACT-L + DR1 SF+BAO + DESI PV",
        "P-ACT-L + DR1 SF+BAO(no BGS) + DESI PV",
        "FLAGSHIP: DR1 SF+BAO + DESI PV + KiDS-L",
        "DR2 BAO + DESI PV + clean RSD + KiDS-L",
        "eBOSS16(LRG+QSO) + DESI PV + KiDS-L",
        "FLAGSHIP + DES Y6 ($z_{\\mathrm{WL}}=0.45$)",
        "DR1 SF+BAO + DESI PV + DES Y6 (no KiDS)",
        "DR1 SF+BAO + DESI PV + KiDS COSEBIs",
        "FLAGSHIP + Boruah+20 raw",
        "FLAGSHIP + Boruah+20 J10-lin",
        "FLAGSHIP + Said+20",
    ]
    fig, ax = plt.subplots(figsize=(10.4, 6.5))
    y = np.arange(len(order))[::-1]
    ax.axvline(0.55, color="#196f3d", ls="--", lw=1.6, label="GR flat $\\Lambda$CDM ($\\gamma=0.55$)")
    ax.axhspan(y[7] - 0.42, y[7] + 0.42, color="#d6eaf8", alpha=0.55, zorder=0)
    for yi, idx in zip(y, order):
        r1 = a1_rows[idx]
        ra = as_rows[idx]
        ax.errorbar(r1["gamma_mean"], yi + 0.16, xerr=[[r1["gamma_em"]], [r1["gamma_ep"]]],
                    fmt="o", color="#c0392b", ms=5.0, lw=1.5, capsize=2.8,
                    label="$a=1$ norm (NHW23/ACT)" if idx == 0 else None)
        ax.errorbar(ra["gamma_mean"], yi - 0.16, xerr=[[ra["gamma_em"]], [ra["gamma_ep"]]],
                    fmt="s", color="#1f77b4", ms=5.0, lw=1.5, capsize=2.8,
                    label="$a_*=0.01$ norm (physical)" if idx == 0 else None)
        ax.text(0.748, yi - 0.15, f"{ra['sigma_from_055']:+.2f}$\\sigma$ (BF {ra['log10_bf10']:+.2f})",
                va="center", ha="left", fontsize=7.2, color="#1f77b4")
        ax.text(0.748, yi + 0.17, f"{r1['sigma_from_055']:+.2f}$\\sigma$ (BF {r1['log10_bf10']:+.2f})",
                va="center", ha="left", fontsize=7.2, color="#c0392b")

    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(0.39, 0.875)
    ax.set_xlabel("$\\gamma$ (7D flat-$\\Lambda$CDM MCMC, $4\\times40$k–$50$k samples)")
    ax.set_title("Joint Constraints on $\\gamma$: Legacy 20-pt Compilation vs. Independent DESI + KiDS-Legacy + DES Y6")
    ax.legend(loc="lower left", frameon=True)
    ax.grid(axis="x", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_joint_constraints.png"))
    plt.close(fig)


def fig4_sensitivity_and_convergence(res, ext):
    """Left: Sensitivity tests on FLAGSHIP (a*=0.01 norm).
    Right: Numerical & MCMC convergence (spline grid, chain length, growth grid).
    """
    sens = res["sensitivity"]
    # Pick key astar sensitivity rows
    sens_rows = [r for r in sens if r["norm"] == "astar"]
    # Prepend flagship astar from main_mcmc
    flag_as = [r for r in res["main_mcmc"] if r["norm"] == "astar" and "FLAGSHIP]" in r["label"]][0]
    rows = [flag_as] + sens_rows
    short = [
        "FLAGSHIP (consensus DESI PV, broad IA)",
        "DESI PV: CF (Turner+25)",
        "DESI PV: PS (Qin+25)",
        "DESI PV: MLF (Lai+25)",
        "+ DES Y6 ($z_{\\mathrm{WL}}=0.00$)",
        "+ DES Y6 ($z_{\\mathrm{WL}}=0.30$)",
        "+ DES Y6 ($z_{\\mathrm{WL}}=0.45$)",
        "+ DES Y6 ($z_{\\mathrm{WL}}=0.60$)",
        "+ Pantheon+ SN PV ($0.73\\pm0.22$)",
        "+ 2M++ hier. (B raw, S raw)",
        "KiDS gauss $A_{\\mathrm{IA}} + T_{\\mathrm{AGN}}$",
        "KiDS no IA + DMO",
        "Wide prior $U[-0.5, 2.5]$",
        "W-ACT-L (no high-$\\ell$ Planck)*",
    ]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), gridspec_kw={"width_ratios": [1.3, 1.0]})
    y = np.arange(len(rows))[::-1]
    ax1.axvline(0.55, color="#196f3d", ls="--", lw=1.4, label="GR ($\\gamma=0.55$)")
    for yi, r in zip(y, rows):
        c = "#1f77b4" if yi == y[0] else "#34495e"
        ax1.errorbar(r["gamma_mean"], yi, xerr=[[r["gamma_em"]], [r["gamma_ep"]]],
                     fmt="s" if yi == y[0] else "o", color=c, ms=5.3, lw=1.5, capsize=2.8)
        ax1.text(0.648, yi, f"{r['gamma_mean']:.3f}$\\pm${r['gamma_std']:.3f} ({r['sigma_from_055']:+.2f}$\\sigma$)",
                 va="center", ha="left", fontsize=7.5, color=c)
    ax1.set_yticks(y)
    ax1.set_yticklabels(short, fontsize=8.0)
    ax1.set_xlim(0.43, 0.765)
    ax1.set_xlabel("$\\gamma$ ($a_*=0.01$ physical norm)")
    ax1.set_title("A. Sensitivity Suite (All Consistent with GR)")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.45, -0.14), frameon=True, ncol=1)
    ax1.grid(axis="x", alpha=0.25)

    # Right: MCMC length + KiDS spline + ell_eff/EH98 convergence
    cm = res["convergence"]["mcmc_length"]
    cs = res["convergence"]["kids_spline"]
    al_s = ext["AL_eff_sensitivity"]
    labels_c = (
        [f"MCMC 4x{r['n_prod_per_chain']//1000}k" for r in cm]
        + [f"Spline {r['grid']}" for r in cs]
        + [f"$A_L$ {r['setting']}" for r in al_s]
    )
    vals_c = (
        [r["mean"] for r in cm]
        + [r["mean"] for r in cs]
        + [r["flagship_astar_mean"] for r in al_s]
    )
    errs_c = (
        [r["std"] for r in cm]
        + [r["std"] for r in cs]
        + [r["flagship_astar_std"] for r in al_s]
    )
    yc = np.arange(len(labels_c))[::-1]
    ax2.axvline(0.55, color="#196f3d", ls="--", lw=1.3)
    ax2.axvline(cm[-1]["mean"], color="#1f77b4", ls=":", lw=1.1, label=f"4x100k ref ({cm[-1]['mean']:.4f})")
    for i, (yi, v, e) in enumerate(zip(yc, vals_c, errs_c)):
        col = "#1f77b4" if i < len(cm) else ("#8e44ad" if i < len(cm) + len(cs) else "#d68910")
        ax2.errorbar(v, yi, xerr=e, fmt="o", color=col, ms=4.8, lw=1.4, capsize=2.5)
        ax2.text(0.585, yi, f"{v:.4f}$\\pm${e:.4f}", va="center", ha="left", fontsize=7.2, color=col)
    ax2.set_yticks(yc)
    ax2.set_yticklabels(labels_c, fontsize=7.9)
    ax2.set_xlim(0.455, 0.652)
    ax2.set_xlabel("FLAGSHIP $\\gamma$ ($a_*=0.01$ norm)")
    ax2.set_title("B. Numerical & MCMC Convergence")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), fontsize=7.6, frameon=True)
    ax2.grid(axis="x", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_sensitivity_and_convergence.png"))
    plt.close(fig)


def main():
    res = load_json("results_summary.json")
    ext = load_json("extra_checks.json")
    fig1_forensic_ladder(res, ext)
    fig2_normalization_mechanism(res, ext)
    fig3_joint_constraints(res)
    fig4_sensitivity_and_convergence(res, ext)
    print("Generated 4 figures in", FIG_DIR)


if __name__ == "__main__":
    main()
