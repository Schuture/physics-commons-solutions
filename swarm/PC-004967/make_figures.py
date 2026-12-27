#!/usr/bin/env python3
"""Generate publication-grade summary figures for PC-004967 directly from
data/summary.json, data/summary_original.json, data/equilibrated_*.jsonl,
and data/curves/.
"""
import glob
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def load_summary():
    with open(os.path.join(DATA_DIR, "summary.json")) as f:
        return json.load(f)


def load_original():
    p = os.path.join(DATA_DIR, "summary_original.json")
    if os.path.exists(p):
        with open(p) as f:
            return json.load(f)
    return None


def get_pts(summary, key, T_min=None):
    pts = [x for x in summary["series"].get(key, [])
           if x.get("tau_alpha") is not None and math.isfinite(x["tau_alpha"]) and x["tau_alpha"] > 0]
    if T_min is not None:
        pts = [x for x in pts if x["T"] >= T_min - 1e-12]
    pts.sort(key=lambda x: -x["T"])
    return pts


def plot_fig1_persistence(summary):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    specs = [
        ("S1_unif_esh", "Baseline uniform\n($\\sigma_Y=1, K=1$)", axes[0], None),
        ("S2_wsig05_z1_esh", "Pure-Eshelby Weibull (equilibrated)\n($\\sigma_Y \\sim \\mathrm{Exp}(0.5), z_0=1, T\\geq 0.05$)", axes[1], 0.05),
        ("S4_expE0c_esh", "Hybrid core barrier + ceiling (equilibrated)\n($E_0 \\sim \\mathrm{Exp}(0.3), \\sigma_{\\rm mec}=2$)", axes[2], None),
    ]
    for ser, title, ax, T_min in specs:
        files = sorted(glob.glob(os.path.join(DATA_DIR, "curves", f"{ser}_L64_T*_P.csv")))
        # Exclude _2x curves from fig1
        files = [fp for fp in files if "_2x_P.csv" not in fp]
        def get_T(fp):
            base = os.path.basename(fp)
            return float(base.split("_T")[1].split("_P.csv")[0])
        if T_min is not None:
            files = [fp for fp in files if get_T(fp) >= T_min - 1e-9]
        files.sort(key=get_T, reverse=True)
        pts = get_pts(summary, f"{ser}_L64")
        cmap = plt.cm.viridis(np.linspace(0.1, 0.9, max(len(files), 1)))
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
        ax.semilogx(x, np.exp(-x**0.6), "r:", lw=1.2, alpha=0.7, label="$\\beta=0.6$ KWW")
        ax.axhline(np.e**-1, color="gray", ls="-", lw=0.6, alpha=0.5)
        ax.set_xlim(1e-3, 8)
        ax.set_ylim(0, 1.02)
        ax.set_xlabel("$t / \\tau_\\alpha$")
        ax.set_ylabel("$P(t)$")
        ax.set_title(title, fontsize=10.0)
        ax.legend(fontsize=7.3, frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_persistence_collapse.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig2_beta_and_SE(summary):
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.8))
    palette = [
        ("S1_unif_esh_L64", None, "#444444", "o", "-", "Uniform baseline (scalar)"),
        ("S7_tens_unif_L64", None, "#888888", "s", "-", "Uniform baseline (tensor)"),
        ("S2_wsig05_z1_esh_L64", 0.05, "#d62728", "^", "-", "Weibull $\\sigma_Y$ ($z_0=1$, eq., $T\\geq 0.05$)"),
        ("S4_expE0c_esh_L64", None, "#1f77b4", "D", "-", "Exp $E_0$+ceil ($\\sigma_{\\rm mec}=2$, eq.)"),
        ("S5_gE0c_esh_L64", None, "#2ca02c", "P", "--", "Gauss $E_0$+ceil (short burn-in)"),
        ("S7_tens_gE0c_L64", None, "#17becf", "X", "--", "Tensor Gauss $E_0$+ceil (short burn-in)"),
        ("S6_gsig07_esh_L64", None, "#9467bd", "*", ":", "Gauss $\\sigma_Y$ (soft)"),
        ("S6_lnK10_esh_L64", None, "#8c564b", "h", ":", "Lognorm $K$ (soft)"),
    ]
    legend_handles = []
    legend_labels = []
    for key, T_min, col, mk, ls, lab in palette:
        s = get_pts(summary, key, T_min=T_min)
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

        h = axes[0, 0].errorbar(tau, b, yerr=bse, color=col, marker=mk, ls=ls, ms=5.5, lw=1.5, label=lab)
        legend_handles.append(h)
        legend_labels.append(lab)
        axes[0, 1].errorbar(tau, dh / dh[0], yerr=dhse / dh[0], color=col, marker=mk, ls=ls, ms=5.5, lw=1.5)
        axes[1, 0].errorbar(tau, do / do[0], yerr=dose / do[0], color=col, marker=mk, ls=ls, ms=5.5, lw=1.5)
        axes[1, 1].loglog(tau, chi, color=col, marker=mk, ls=ls, ms=5.5, lw=1.5)

    # Mark L=128 check at T=0.032 for S2 Weibull
    s2_128 = summary.get("fss", {}).get("FSS_wsig05_T0032_check", [])
    if s2_128 and s2_128[0].get("tau_alpha"):
        h128 = axes[0, 0].plot(s2_128[0]["tau_alpha"], s2_128[0]["beta_10_90"],
                               marker="*", ms=11, color="#d62728", mec="k", mew=0.6, ls="none",
                               label="Weibull $L=128, T=0.032$ (short burn-in)")
        legend_handles.append(h128[0])
        legend_labels.append("Weibull $L=128, T=0.032$ (short burn-in)")

    band = axes[0, 0].axhspan(0.56, 0.72, color="gold", alpha=0.18, label="Published MD band (0.56–0.72)")
    axes[0, 0].set_xscale("log")
    axes[0, 0].set_ylim(0.45, 0.98)
    axes[0, 0].set_xlabel("$\\tau_\\alpha$")
    axes[0, 0].set_ylabel("Stretching exponent $\\beta$ (fit [0.1, 0.9])")
    axes[0, 0].set_title("(a) KWW persistence stretching ($L=64$)")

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
    fig.tight_layout(rect=[0, 0, 1, 0.91])
    fig.savefig(os.path.join(FIG_DIR, "fig2_beta_SE_chi4.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig3_controls(summary):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    # Panel (a): Pure-Eshelby Weibull vs mf_shuffled (equilibrated T >= 0.05)
    for key, col, ls, lab in [
        ("S2_wsig05_z1_esh_L64", "#d62728", "-", "Eshelby (eq., $T\\geq 0.05$)"),
        ("S2_wsig05_z1_mf_L64", "#1f77b4", "--", "MF shuffled (eq.)"),
    ]:
        s = get_pts(summary, key, T_min=0.05)
        if not s:
            continue
        axes[0].errorbar([1 / x["T"] for x in s], [x["D_hop_tau"] for x in s],
                         yerr=[x.get("D_hop_tau_se") or 0.0 for x in s], color=col, ls=ls, marker="o", label=lab)
    axes[0].set_xlabel("$1/T$")
    axes[0].set_ylabel("$D_{\\rm hop} \\tau_\\alpha$")
    axes[0].set_title("(a) Weibull $\\sigma_Y$: Eshelby vs MF ($L=64$)")
    axes[0].legend(frameon=False, fontsize=8.0)
    axes[0].grid(alpha=0.25)

    # Panel (b): Hybrid exp_E0_cap vs mf_shuffled vs none (equilibrated)
    for key, col, ls, lab in [
        ("S4_expE0c_esh_L64", "#1f77b4", "-", "Eshelby ($\\sigma_{\\rm mec}=2$, eq.)"),
        ("S4_expE0c_mf_L64", "#ff7f0e", "--", "MF shuffled (eq.)"),
        ("S4_expE0c_none_L64", "#2ca02c", ":", "No interaction ($T>0.3$)"),
    ]:
        s = get_pts(summary, key)
        if not s:
            continue
        axes[1].semilogy([1 / x["T"] for x in s], [x["tau_alpha"] for x in s], color=col, ls=ls, marker="s", label=lab)
    axes[1].axvline(1.0 / 0.3, color="#2ca02c", ls=":", alpha=0.5, lw=1.0, label="Trap $T_g=\\bar{E}_0=0.3$")
    axes[1].set_xlabel("$1/T$")
    axes[1].set_ylabel("$\\tau_\\alpha$")
    axes[1].set_title("(b) Exp $E_0$: stress+ceiling restores ergodicity")
    axes[1].legend(fontsize=7.5, frameon=False)
    axes[1].grid(alpha=0.25)

    # Panel (c): Hybrid exp_E0_cap D_onsite*tau vs mf_shuffled (equilibrated)
    for key, col, ls, lab in [
        ("S4_expE0c_esh_L64", "#1f77b4", "-", "Eshelby ($\\sigma_{\\rm mec}=2$, eq.)"),
        ("S4_expE0c_mf_L64", "#ff7f0e", "--", "MF shuffled (eq.)"),
    ]:
        s = get_pts(summary, key)
        if not s:
            continue
        axes[2].errorbar([1 / x["T"] for x in s], [x["D_onsite_tau"] for x in s],
                         yerr=[x.get("D_onsite_tau_se") or 0.0 for x in s], color=col, ls=ls, marker="^", label=lab)
    axes[2].set_xlabel("$1/T$")
    axes[2].set_ylabel("$D_{\\rm onsite} \\tau_\\alpha$")
    axes[2].set_title("(c) Exp $E_0$: $D_{\\rm onsite}\\tau_\\alpha$ Eshelby vs MF")
    axes[2].legend(fontsize=8.0, frameon=False)
    axes[2].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_controls_eshelby_vs_mf_none.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig4_fss(summary):
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.9))
    specs = [
        ("FSS_unif_T004", "#444444", "o", "Uniform ($T=0.04$)"),
        ("FSS_wsig05_T008", "#d62728", "^", "Weibull $\\sigma_Y$ ($T=0.08$)"),
        ("FSS_expE0c_T015", "#1f77b4", "D", "Exp $E_0$+ceil ($T=0.15$)"),
        ("FSS_gE0c_T009", "#2ca02c", "P", "Gauss $E_0$+ceil ($T=0.09$)"),
    ]
    for ser, col, mk, lab in specs:
        pts = sorted(summary.get("fss", {}).get(ser, []), key=lambda x: x["L"])
        if not pts:
            continue
        Ls = [r["L"] for r in pts]
        bs = [r["beta_10_90"] for r in pts]; bse = [r.get("beta_10_90_se") or 0.0 for r in pts]
        dos = [r["D_onsite_tau"] for r in pts]; dose = [r.get("D_onsite_tau_se") or 0.0 for r in pts]
        dhs = [r["D_hop_tau"] for r in pts]; dhse = [r.get("D_hop_tau_se") or 0.0 for r in pts]
        axes[0].errorbar(Ls, bs, yerr=bse, color=col, marker=mk, lw=1.5, label=lab)
        axes[1].errorbar(Ls, dos, yerr=dose, color=col, marker=mk, lw=1.5, label=lab)
        axes[2].errorbar(Ls, dhs, yerr=dhse, color=col, marker=mk, lw=1.5, label=lab)
    for ax, yl, tt in zip(axes, ["$\\beta$ (fit [0.1, 0.9])", "$D_{\\rm onsite}\\tau_\\alpha$", "$D_{\\rm hop}\\tau_\\alpha$"],
                          ["(a) $\\beta$ vs $L$", "(b) $D_{\\rm onsite}\\tau_\\alpha$ vs $L$", "(c) $D_{\\rm hop}\\tau_\\alpha$ vs $L$"]):
        ax.set_xscale("log", base=2)
        ax.set_xticks([16, 32, 64, 128])
        ax.set_xticklabels(["16", "32", "64", "128"])
        ax.set_xlabel("System size $L$")
        ax.set_ylabel(yl)
        ax.set_title(tt)
        ax.grid(alpha=0.25)
    axes[0].set_ylim(0.52, 0.96)
    axes[0].legend(fontsize=6.9, frameon=False, ncol=1, loc="center right", bbox_to_anchor=(0.99, 0.67))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_finite_size_scaling.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig5_equilibration(summary, orig):
    """Compare original short burn-in vs 1x equilibrated vs 2x doubled burn-in at L=64."""
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.2))
    configs = [
        ("S2_wsig05_z1_esh_L64", 0.05, "Weibull $\\sigma_Y$ (S2, $L=64$)", axes[0]),
        ("S4_expE0c_esh_L64", None, "Exp $E_0$ + ceiling (S4, $L=64$)", axes[1]),
    ]
    for key, T_min, label, row_ax in configs:
        p1 = get_pts(summary, key, T_min=T_min)
        p2 = sorted(summary.get("burnin_2x", {}).get(key, []), key=lambda x: -x["T"])
        po = get_pts(orig, key, T_min=T_min) if orig else []
        for pts, col, mk, ls, tag in [
            (po, "#999999", "x", ":", "Original short burn-in"),
            (p1, "#1f77b4", "o", "-", "Equilibrated (1x burn-in)"),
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
    orig = load_original()
    plot_fig1_persistence(summary)
    plot_fig2_beta_and_SE(summary)
    plot_fig3_controls(summary)
    plot_fig4_fss(summary)
    plot_fig5_equilibration(summary, orig)
    print("Saved 5 figures to", FIG_DIR)
