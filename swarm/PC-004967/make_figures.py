#!/usr/bin/env python3
"""Generate publication-grade summary figures for PC-004967 directly from
corrected ob_avg data/summary.json, data/curves/, and kernel diagnostics.
"""
import glob
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from theory_and_validate import build_scalar_kernel_2d

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def load_summary():
    with open(os.path.join(DATA_DIR, "summary.json")) as f:
        return json.load(f)


def get_pts(summary, key, T_min=None):
    pts = [x for x in summary["series"].get(key, [])
           if x.get("tau_alpha") is not None and math.isfinite(x["tau_alpha"]) and x["tau_alpha"] > 0]
    if T_min is not None:
        pts = [x for x in pts if x["T"] >= T_min - 1e-12]
    pts.sort(key=lambda x: -x["T"])
    return pts


def plot_fig1_persistence(summary):
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    specs = [
        ("S4_avg_z1_esh", "Original $z_0=1$: Exp $E_0$+ceil (ob_avg)\n($E_0\\sim\\mathrm{Exp}(0.3), \\sigma_{\\rm mec}=2, z_0=1$)", axes[0, 0]),
        ("S1_avg_z05_esh", "Sub-critical baseline: Uniform (ob_avg)\n($\\sigma_Y=1, z_0=0.5 < z_{0,c}$)", axes[0, 1]),
        ("S2_avg_z03_esh", "Sub-critical Weibull $\\sigma_Y$ (ob_avg)\n($\\sigma_Y\\sim\\mathrm{Exp}(0.5), z_0=0.3$)", axes[1, 0]),
        ("S4_avg_z05_esh", "Sub-critical Exp $E_0$+ceil (ob_avg)\n($E_0\\sim\\mathrm{Exp}(0.3), \\sigma_{\\rm mec}=2, z_0=0.5$)", axes[1, 1]),
    ]
    for ser, title, ax in specs:
        files = sorted(glob.glob(os.path.join(DATA_DIR, "curves", f"{ser}_L64_T*_P.csv")))
        files = [fp for fp in files if "_2x_P.csv" not in fp]
        def get_T(fp):
            base = os.path.basename(fp)
            return float(base.split("_T")[1].split("_P.csv")[0])
        files.sort(key=get_T, reverse=True)
        pts = get_pts(summary, f"{ser}_L64")
        cmap = plt.cm.viridis(np.linspace(0.08, 0.92, max(len(files), 1)))
        for fp, c in zip(files, cmap):
            T = get_T(fp)
            arr = np.loadtxt(fp, delimiter=",", skiprows=1)
            t, P = arr[:, 0], arr[:, 1]
            idx = np.where((P[:-1] >= np.e**-1) & (P[1:] <= np.e**-1))[0]
            if len(idx) == 0:
                continue
            i = idx[0]
            f = (P[i] - np.e**-1) / (P[i] - P[i + 1])
            tau = math.exp(math.log(t[i]) * (1 - f) + math.log(t[i + 1]) * f)
            recs = [x for x in pts if abs(x["T"] - T) < 1e-6]
            b = recs[0]["beta_10_90"] if recs else float("nan")
            ax.semilogx(t / tau, P, lw=1.8, color=c, label=f"T={T:.3g} ($\\beta$={b:.2f})")
        x = np.geomspace(1e-3, 10, 200)
        ax.semilogx(x, np.exp(-x), "k--", lw=1.1, alpha=0.6, label="$\\beta=1$ exp.")
        ax.semilogx(x, np.exp(-x**0.65), "r:", lw=1.2, alpha=0.7, label="$\\beta=0.65$ KWW")
        ax.axhline(np.e**-1, color="gray", ls="-", lw=0.6, alpha=0.5)
        ax.set_xlim(1e-3, 8)
        ax.set_ylim(0, 1.02)
        ax.set_xlabel("$t / \\tau_\\alpha$")
        ax.set_ylabel("$P(t)$")
        ax.set_title(title, fontsize=9.8)
        ax.legend(fontsize=7.3, frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_persistence_collapse.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig2_beta_and_SE(summary):
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.8))
    palette = [
        ("S1_avg_z1_esh_L64",  "#888888", "o", ":",  "Uniform $z_0=1$ (ob_avg, fluidized)"),
        ("S2_avg_z1_esh_L64",  "#e377c2", "v", ":",  "Weibull $\\sigma_Y, z_0=1$ (ob_avg, fluidized)"),
        ("S4_avg_z1_esh_L64",  "#ff7f0e", "s", "--", "Exp $E_0$+ceil, $z_0=1$ (ob_avg)"),
        ("S1_avg_z05_esh_L64", "#222222", "o", "-",  "Uniform $z_0=0.5$ (ob_avg, glassy base)"),
        ("S2_avg_z03_esh_L64", "#d62728", "^", "-",  "Weibull $\\sigma_Y, z_0=0.3$ (ob_avg)"),
        ("S4_avg_z05_esh_L64", "#1f77b4", "D", "-",  "Exp $E_0$+ceil, $z_0=0.5$ (ob_avg)"),
    ]
    legend_handles = []
    legend_labels = []
    for key, col, mk, ls, lab in palette:
        s = get_pts(summary, key)
        if not s:
            continue
        tau = np.array([x["tau_alpha"] for x in s])
        b = np.array([x["beta_10_90"] for x in s])
        bse = np.array([x.get("beta_10_90_se") or 0.0 for x in s])
        dh = np.array([x["D_hop_tau"] for x in s])
        dhse = np.array([x.get("D_hop_tau_se") or 0.0 for x in s])
        do = np.array([x["D_onsite_tau"] for x in s])
        dose = np.array([x.get("D_onsite_tau_se") or 0.0 for x in s])
        chi = np.array([x["chi4_peak"] for x in s])

        h = axes[0, 0].errorbar(tau, b, yerr=bse, color=col, marker=mk, ls=ls, ms=5.5, lw=1.6, label=lab)
        legend_handles.append(h)
        legend_labels.append(lab)
        axes[0, 1].errorbar(tau, dh / dh[0], yerr=dhse / dh[0], color=col, marker=mk, ls=ls, ms=5.5, lw=1.6)
        axes[1, 0].errorbar(tau, do / do[0], yerr=dose / do[0], color=col, marker=mk, ls=ls, ms=5.5, lw=1.6)
        axes[1, 1].loglog(tau, chi, color=col, marker=mk, ls=ls, ms=5.5, lw=1.6)

    # Also plot exact tensorial uniform baseline from tensor_reference
    tref = summary.get("tensor_reference", {}).get("S7_tens_unif_L64", {}).get("points", [])
    if tref:
        tref = sorted(tref, key=lambda x: -x["T"])
        tau = np.array([x["tau_alpha"] for x in tref])
        b = np.array([x["beta_10_90"] for x in tref])
        dh = np.array([x["D_hop_tau"] for x in tref])
        do = np.array([x["D_onsite_tau"] for x in tref])
        chi = np.array([x["chi4_peak"] for x in tref])
        h = axes[0, 0].plot(tau, b, color="#2ca02c", marker="P", ls="-.", ms=5.5, lw=1.3, label="Uniform tensor baseline")
        legend_handles.append(h[0])
        legend_labels.append("Uniform tensor baseline")
        axes[0, 1].plot(tau, dh / dh[0], color="#2ca02c", marker="P", ls="-.", ms=5.5, lw=1.3)
        axes[1, 0].plot(tau, do / do[0], color="#2ca02c", marker="P", ls="-.", ms=5.5, lw=1.3)
        axes[1, 1].loglog(tau, chi, color="#2ca02c", marker="P", ls="-.", ms=5.5, lw=1.3)

    band = axes[0, 0].axhspan(0.56, 0.72, color="gold", alpha=0.18, label="Published MD band (0.56–0.72)")
    axes[0, 0].set_xscale("log")
    axes[0, 0].set_ylim(0.48, 1.01)
    axes[0, 0].set_xlabel("$\\tau_\\alpha$")
    axes[0, 0].set_ylabel("Stretching exponent $\\beta$ (fit [0.1, 0.9])")
    axes[0, 0].set_title("(a) KWW persistence stretching (ob_avg, $L=64$)")

    xg = np.geomspace(1e1, 1e8, 50)
    axes[0, 1].plot(xg, (xg / xg[0]) ** 0.17, "k--", lw=1.1, alpha=0.6, label="3D KA $\\xi=0.83$ (slope $0.17$)")
    axes[0, 1].set_xscale("log")
    axes[0, 1].set_yscale("log")
    axes[0, 1].set_xlabel("$\\tau_\\alpha$")
    axes[0, 1].set_ylabel("$D_{\\rm hop}\\tau_\\alpha / (D_{\\rm hop}\\tau_\\alpha)_{\\rm hi}$")
    axes[0, 1].set_title("(b) Rule 1a: mobile hopping tracer ($D_{\\rm hop}\\tau_\\alpha$)")

    axes[1, 0].plot(xg, (xg / xg[0]) ** 0.25, "k--", lw=1.1, alpha=0.6, label="2D/3D R10 $\\xi=0.75$ (slope $0.25$)")
    axes[1, 0].set_xscale("log")
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_xlabel("$\\tau_\\alpha$")
    axes[1, 0].set_ylabel("$D_{\\rm onsite}\\tau_\\alpha / (D_{\\rm onsite}\\tau_\\alpha)_{\\rm hi}$")
    axes[1, 0].set_title("(c) Rule 1b: on-site rate proxy ($D_{\\rm onsite}\\tau_\\alpha$)")

    axes[1, 1].set_xlabel("$\\tau_\\alpha$")
    axes[1, 1].set_ylabel("$\\chi_4^*$")
    axes[1, 1].set_title("(d) Dynamic susceptibility peak $\\chi_4^*$")

    for ax in axes.ravel():
        ax.grid(alpha=0.22, which="both")
    axes[0, 0].legend(handles=[band], labels=["Published MD band (0.56–0.72)"], fontsize=7.3, frameon=False, loc="lower left")
    axes[0, 1].legend(fontsize=7.3, frameon=False, loc="upper left")
    axes[1, 0].legend(fontsize=7.3, frameon=False, loc="upper left")
    fig.legend(legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 0.995),
               ncol=3, fontsize=7.5, frameon=False)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(os.path.join(FIG_DIR, "fig2_beta_SE_chi4.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig3_controls(summary):
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.2))

    # Panel (a): Original z0=1 Exp E0+ceil: Eshelby vs MF shuffled (ob_avg)
    for key, col, ls, lab in [
        ("S4_avg_z1_esh_L64", "#ff7f0e", "-",  "Eshelby (ob_avg, $z_0=1$)"),
        ("S4_avg_z1_mf_L64",  "#8c564b", "--", "MF shuffled (ob_avg, $z_0=1$)"),
    ]:
        s = get_pts(summary, key)
        if not s:
            continue
        axes[0].errorbar([1 / x["T"] for x in s], [x["D_hop_tau"] for x in s],
                         yerr=[x.get("D_hop_tau_se") or 0.0 for x in s], color=col, ls=ls, marker="s", label=lab)
    axes[0].set_xlabel("$1/T$")
    axes[0].set_ylabel("$D_{\\rm hop}\\tau_\\alpha$")
    axes[0].set_title("(a) Exp $E_0$+ceil ($z_0=1$): Eshelby vs MF")
    axes[0].legend(frameon=False, fontsize=7.8)
    axes[0].grid(alpha=0.25)

    # Panel (b): Sub-critical z0=0.5 Exp E0+ceil: D_onsite*tau Eshelby vs MF
    for key, col, ls, lab in [
        ("S4_avg_z05_esh_L64", "#1f77b4", "-",  "Eshelby (ob_avg, $z_0=0.5$)"),
        ("S4_avg_z05_mf_L64",  "#17becf", "--", "MF shuffled (ob_avg, $z_0=0.5$)"),
        ("S1_avg_z05_esh_L64", "#222222", ":",  "Uniform baseline ($z_0=0.5$)"),
    ]:
        s = get_pts(summary, key)
        if not s:
            continue
        axes[1].errorbar([1 / x["T"] for x in s], [x["D_onsite_tau"] for x in s],
                         yerr=[x.get("D_onsite_tau_se") or 0.0 for x in s], color=col, ls=ls, marker="D", label=lab)
    axes[1].set_xlabel("$1/T$")
    axes[1].set_ylabel("$D_{\\rm onsite}\\tau_\\alpha$")
    axes[1].set_title("(b) Exp $E_0$+ceil ($z_0=0.5$): $D_{\\rm onsite}\\tau_\\alpha$")
    axes[1].legend(frameon=False, fontsize=7.6)
    axes[1].grid(alpha=0.25)

    # Panel (c): Sub-critical z0=0.3 Weibull: D_hop*tau and beta Eshelby vs MF
    for key, col, ls, lab in [
        ("S2_avg_z03_esh_L64", "#d62728", "-",  "Eshelby (ob_avg, $z_0=0.3$)"),
        ("S2_avg_z03_mf_L64",  "#9467bd", "--", "MF shuffled (ob_avg, $z_0=0.3$)"),
    ]:
        s = get_pts(summary, key)
        if not s:
            continue
        axes[2].errorbar([1 / x["T"] for x in s], [x["D_hop_tau"] for x in s],
                         yerr=[x.get("D_hop_tau_se") or 0.0 for x in s], color=col, ls=ls, marker="^", label=lab)
    axes[2].set_xlabel("$1/T$")
    axes[2].set_ylabel("$D_{\\rm hop}\\tau_\\alpha$")
    axes[2].set_title("(c) Weibull $\\sigma_Y$ ($z_0=0.3$): Eshelby vs MF")
    axes[2].legend(frameon=False, fontsize=7.8)
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_controls_eshelby_vs_mf_none.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig4_kernel_comparison(summary):
    """Compare ob_avg vs ob_sym vs legacy ob_sample: sumG2(psi), tau_alpha, and beta."""
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))

    # Panel (a): Off-site sum G^2 vs orientation angle psi
    psis = [(0.5 * math.pi) * o / 36 for o in range(36)]
    psi_deg = [p * 180.0 / math.pi for p in psis]
    for mode, col, ls, lab in [
        ("ob_avg",    "#1f77b4", "-",  "Four-site avg (ob_avg, OB App. B)"),
        ("ob_sym",    "#ff7f0e", "--", "Phase-filtered (ob_sym)"),
        ("ob_sample", "#d62728", ":",  "Point-sampled (ob_sample, legacy)"),
    ]:
        s2 = []
        for p in psis:
            G, _ = build_scalar_kernel_2d(64, p, mode)
            fl = G.ravel()
            s2.append(float(np.sum(fl[1:] ** 2)))
        axes[0].plot(psi_deg, s2, color=col, ls=ls, lw=2.0, label=lab)
    axes[0].axhline(0.50, color="k", ls="-.", lw=1.0, alpha=0.6, label="Continuum 2D Eshelby (0.50)")
    axes[0].axhline(0.4734, color="#2ca02c", ls=":", lw=1.2, alpha=0.8, label="Projected tensor kernel (0.473)")
    axes[0].set_xlabel("Orientation angle $\\psi$ (deg)")
    axes[0].set_ylabel("Off-site $\\sum_{r\\neq 0} G^2$")
    axes[0].set_title("(a) Kernel coupling strength vs orientation")
    axes[0].set_ylim(0, 0.72)
    axes[0].legend(fontsize=6.9, frameon=False, loc="upper center")
    axes[0].grid(alpha=0.25)

    # Panel (b) & (c): S2 (T=0.20, 0.05) and S4 (T=0.25, 0.055) across ob_sample, ob_sym, ob_avg (all z0=1, L=64)
    leg = summary.get("legacy_ob_sample_reference", {})
    def find_T(pts, Ttarget):
        for r in pts:
            if abs(r["T"] - Ttarget) < 1e-6:
                return r
        return None

    labels = ["ob_sample\n(legacy)", "ob_sym\n(sym.)", "ob_avg\n(OB App. B)"]
    x = np.arange(3)
    s2_pts = [
        find_T(leg.get("S2_wsig05_z1_esh_L64", {}).get("points", []), 0.05),
        find_T(summary["series"].get("S2_sym_z1_esh_L64", []), 0.05),
        find_T(summary["series"].get("S2_avg_z1_esh_L64", []), 0.05),
    ]
    s4_pts = [
        find_T(leg.get("S4_expE0c_esh_L64", {}).get("points", []), 0.055),
        find_T(summary["series"].get("S4_sym_z1_esh_L64", []), 0.055),
        find_T(summary["series"].get("S4_avg_z1_esh_L64", []), 0.055),
    ]
    if all(s2_pts) and all(s4_pts):
        w = 0.34
        axes[1].bar(x - w/2, [p["tau_alpha"] for p in s2_pts], width=w, color="#d62728", alpha=0.85, label="Weibull S2 ($T=0.05, z_0=1$)")
        axes[1].bar(x + w/2, [p["tau_alpha"] for p in s4_pts], width=w, color="#1f77b4", alpha=0.85, label="Exp $E_0$+ceil S4 ($T=0.055, z_0=1$)")
        axes[1].set_yscale("log")
        axes[1].set_xticks(x); axes[1].set_xticklabels(labels, fontsize=8.2)
        axes[1].set_ylabel("$\\tau_\\alpha$ at $L=64$")
        axes[1].set_title("(b) Low-$T$ relaxation time vs kernel")
        axes[1].legend(fontsize=7.3, frameon=False)
        axes[1].grid(alpha=0.25, axis="y")

        axes[2].bar(x - w/2, [p["beta_10_90"] for p in s2_pts], width=w, color="#d62728", alpha=0.85, label="Weibull S2 ($T=0.05, z_0=1$)")
        axes[2].bar(x + w/2, [p["beta_10_90"] for p in s4_pts], width=w, color="#1f77b4", alpha=0.85, label="Exp $E_0$+ceil S4 ($T=0.055, z_0=1$)")
        axes[2].set_ylim(0.5, 1.03)
        axes[2].set_xticks(x); axes[2].set_xticklabels(labels, fontsize=8.2)
        axes[2].set_ylabel("$\\beta_{10\\text{--}90}$ at $L=64$")
        axes[2].set_title("(c) Low-$T$ stretching exponent vs kernel")
        axes[2].legend(fontsize=7.3, frameon=False, loc="upper left")
        axes[2].grid(alpha=0.25, axis="y")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_kernel_comparison.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig5_equilibration(summary):
    """Compare 1x vs 2x doubled burn-in at L=64 across primary ob_avg series."""
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.2))
    configs = [
        ("S4_avg_z1_esh_L64",  "Exp $E_0$+ceil ($z_0=1$, ob_avg)", axes[0]),
        ("S4_avg_z05_esh_L64", "Exp $E_0$+ceil ($z_0=0.5$, ob_avg)", axes[1]),
    ]
    for key, label, row_ax in configs:
        p1 = get_pts(summary, key)
        p2 = sorted(summary.get("burnin_2x", {}).get(key, []), key=lambda x: -x["T"])
        for pts, col, mk, ls, tag in [
            (p1, "#1f77b4", "o", "-",  "Equilibrated (1x burn-in)"),
            (p2, "#d62728", "s", "--", "Doubled burn-in (2x)"),
        ]:
            if not pts:
                continue
            invT = [1.0 / x["T"] for x in pts]
            row_ax[0].errorbar(invT, [x["tau_alpha"] for x in pts],
                               yerr=[x.get("tau_alpha_se") or 0.0 for x in pts],
                               color=col, marker=mk, ls=ls, ms=5.5, lw=1.5, label=tag)
            row_ax[1].errorbar(invT, [x["beta_10_90"] for x in pts],
                               yerr=[x.get("beta_10_90_se") or 0.0 for x in pts],
                               color=col, marker=mk, ls=ls, ms=5.5, lw=1.5, label=tag)
            row_ax[2].errorbar(invT, [x["D_hop_tau"] for x in pts],
                               yerr=[x.get("D_hop_tau_se") or 0.0 for x in pts],
                               color=col, marker=mk, ls=ls, ms=5.5, lw=1.5, label=tag)
        row_ax[0].set_yscale("log")
        row_ax[0].set_ylabel("$\\tau_\\alpha$")
        row_ax[1].set_ylabel("$\\beta_{10\\text{--}90}$")
        row_ax[2].set_ylabel("$D_{\\rm hop}\\tau_\\alpha$")
        row_ax[0].set_title(f"{label}: $\\tau_\\alpha$")
        row_ax[1].set_title(f"{label}: $\\beta$")
        row_ax[2].set_title(f"{label}: $D_{{\\rm hop}}\\tau_\\alpha$")
        for ax in row_ax:
            ax.set_xlabel("$1/T$")
            ax.grid(alpha=0.25)
        row_ax[0].legend(fontsize=7.5, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_equilibration_doubling.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    summary = load_summary()
    plot_fig1_persistence(summary)
    plot_fig2_beta_and_SE(summary)
    plot_fig3_controls(summary)
    plot_fig4_kernel_comparison(summary)
    plot_fig5_equilibration(summary)
    print("Saved 5 figures to", FIG_DIR)
