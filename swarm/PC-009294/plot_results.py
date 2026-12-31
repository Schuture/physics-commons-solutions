#!/usr/bin/env python3
"""Regenerate the four figures from the retained PC-009294 tables."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from analyze import DEFAULT_PREFIX, retained_points
from compare_rules import primary, primary_and_mmsd

INK = "#172b42"
GRID = "#d6dee6"
GRAY = "#586b7c"
RULES = {
    0.0: ("#194f8c", "o", "Unrestricted"),
    0.5: ("#c65314", "s", "50% planar"),
    0.8: ("#00806e", "^", "80% planar"),
}
MMSD1_STYLE = ("#754083", "D", "50% planar, scaled step")
plt.rcParams.update({
    "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
    "font.size": 10.5, "axes.titlesize": 12, "axes.titleweight": "bold",
    "axes.labelsize": 11, "axes.labelcolor": INK, "axes.titlecolor": INK,
    "text.color": INK, "xtick.color": GRAY, "ytick.color": GRAY,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#a4b0be", "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 0.65,
    "legend.fontsize": 9.5, "legend.frameon": False, "savefig.dpi": 180,
})


def layout(titles, labels, ys, width=12.4):
    fig, axes = plt.subplots(1, len(titles), figsize=(width, 4.18))
    for ax, title, xlabel, ylabel in zip(axes, titles, labels, ys):
        ax.set_title(title, loc="left", pad=11)
        ax.set_xlabel(xlabel, labelpad=5)
        ax.set_ylabel(ylabel, labelpad=4)
        ax.grid(axis="y")
    return fig, axes


def finish(fig, path, footnote, shared_key=True):
    if shared_key:
        handles = [Line2D([], [], color=c, marker=m, lw=1.6, ms=6, label=label)
                   for c, m, label in RULES.values()]
        fig.legend(handles=handles, ncol=3, loc="lower center",
                   bbox_to_anchor=(0.5, 0.05), columnspacing=3)
    fig.text(0.5, 0.019, footnote, ha="center", va="bottom", fontsize=9.2, color=GRAY)
    fig.tight_layout(rect=(0, 0.13 if shared_key else 0.07, 1, 1), w_pad=2)
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def relaxation(points, frag, directory):
    fig, axes = layout(
        ["A   Relaxation curves", "B   Packing near the crossing", "C   Pressure near the crossing"],
        [r"Packing fraction $\phi$", r"$\phi/\phi_g$", r"$Z/Z_g$"],
        [r"$\log_{10}\tau_\alpha$  (sweeps)", r"$\log_{10}\tau_\alpha$", r"$\log_{10}\tau_\alpha$"])
    tstar = 5.5
    ref = frag.loc[frag.log10_tau_star == tstar].set_index("f_P")
    for ax in axes:
        ax.axhline(tstar, lw=1, color=GRAY, ls=(0, (3, 3)))
    for ax in axes[1:]:
        ax.axvline(1, lw=1, color=GRAY, ls=(0, (3, 3)))
        ax.set_ylim(3.75, 6.0)
    for fp, g in points.groupby("f_P"):
        c, m, label = RULES[fp]
        g = g.sort_values("phi")
        axes[0].errorbar(g.phi, g.log10_tau1, yerr=g.log10_tau1_se, color=c,
                         fmt=m+"-", lw=1.6, ms=5, capsize=2)
        r = ref.loc[fp]
        chosen = g.loc[g.phi.isin([float(x) for x in r.fit_phi.split()])]
        assert len(chosen) == 5
        for ax, x, scale in [(axes[1], chosen.phi, r.phi_g_quad),
                             (axes[2], chosen.Z_exp, r.Z_g_quad)]:
            # Use the fitted crossing for both the normalization and the slope.
            u = x / scale
            domain = np.linspace(u.min(), u.max(), 200)
            model = np.polyfit(u - 1, chosen.log10_tau1, 2)
            ax.plot(domain, np.polyval(model, domain - 1), lw=1.8, color=c)
            ax.errorbar(u, chosen.log10_tau1, yerr=chosen.log10_tau1_se,
                        color=c, fmt=m, ms=5, capsize=2, mec="white", mew=0.55)
    axes[0].set_ylim(2.97, 6.0)
    axes[0].set_xticks([0.45, 0.50, 0.55, 0.60])
    axes[1].set_xticks([0.90, 0.94, 0.98, 1.02])
    axes[2].set_xticks([0.6, 0.7, 0.8, 0.9, 1.0, 1.1])
    finish(fig, directory / "fig1_tau_and_angell.png",
           r"$N=512$ with swaps.   Points show measured times with one SE.   Panels B and C show local quadratic fits at $\log_{10}\tau_\alpha^*=5.5$.")


def slopes(frag, rel, directory):
    fig, axes = layout(
        ["A   Packing slope", "B   Pressure slope", "C   Relative-time packing slope"],
        [r"$\log_{10}\tau_\alpha^*$", r"$\log_{10}\tau_\alpha^*$",
         r"$\log_{10}(\tau_\alpha/\tau_0)^*$"],
        [r"$m_\phi$", r"$m_Z$", r"$m_\phi^{\rm rel}$"])
    for ax in axes[:2]:
        ax.axvline(5.5, color=GRAY, lw=1, ls=(0, (3, 3)))
        ax.set_xticks([4.5, 5.0, 5.3, 5.5, 5.7])
    for ax, data, target, measure in [
        (axes[0], frag.loc[frag.log10_tau_star >= 4.5], "log10_tau_star", "m_phi"),
        (axes[1], frag.loc[frag.log10_tau_star >= 4.5], "log10_tau_star", "m_Z"),
        (axes[2], rel.loc[rel.log10_rel_star <= 1.9], "log10_rel_star", "m_phi_rel"),
    ]:
        for (fp, mmsd), group in data.groupby(["f_P", "mmsd"]):
            if mmsd == 1:
                col, mk, _ = MMSD1_STYLE
                ls = "--"
                ms = 5.0
            else:
                col, mk, _ = RULES[fp]
                ls = "-"
                ms = 5.5
            g = group.sort_values(target)
            ax.errorbar(g[target], g[measure+"_quad"], yerr=g[measure+"_se"],
                        color=col, fmt=mk+ls, lw=1.5, ms=ms, capsize=3, elinewidth=1.3)
    axes[2].set_xticks([1.0, 1.3, 1.6, 1.9])
    handles = [Line2D([], [], color=c, marker=m, lw=1.6, ms=6, label=label)
               for c, m, label in RULES.values()]
    handles.insert(2, Line2D([], [], color=MMSD1_STYLE[0], marker=MMSD1_STYLE[1],
                             ls="--", lw=1.6, ms=5.5, label=MMSD1_STYLE[2]))
    fig.legend(handles=handles, ncol=4, loc="lower center",
               bbox_to_anchor=(0.5, 0.05), columnspacing=2.0)
    fig.text(0.5, 0.019,
             "Archived shared targets (mmsd=1 ends at 5.3).   Bars show one conditional bootstrap SE at fixed abscissas.",
             ha="center", va="bottom", fontsize=9.2, color=GRAY)
    fig.tight_layout(rect=(0, 0.13, 1, 1), w_pad=2)
    fig.savefig(directory / "fig2_fragility_vs_taustar.png", facecolor="white")
    plt.close(fig)


def controls(points, frag, directory):
    fig, axes = layout(
        ["A   Subpopulation times", "B   Stretched exponential", "C   Size and diameter law"],
        [r"Packing fraction $\phi$", r"$\log_{10}\tau_\alpha$  (sweeps)", "Planar fraction"],
        [r"$\tau_{\rm planar}/\tau_{\rm free}$", r"$\beta$", r"$m_\phi$ at $\log_{10}\tau_\alpha^*=5.0$"])
    sel = points.loc[(points.N == 512) & (points.dist == "power3") & (points.f_R == 0)]
    for (fp, match), g in sel.groupby(["f_P", "mmsd"]):
        c, marker, label = RULES[fp]
        g = g.sort_values("phi")
        if fp > 0:
            r = g.dropna(subset=["planar_free_ratio"])
            axes[0].plot(r.phi, r.planar_free_ratio, marker=marker, color=c if not match else "#754083",
                         lw=1.5, ms=5, ls="--" if match else "-",
                         label=label + (", scaled step" if match else ""))
        if not match:
            axes[1].plot(g.log10_tau1, g.beta1, color=c, marker=marker, lw=1.5, ms=5, label=label)
    axes[0].legend(loc="upper left", fontsize=8.7)
    axes[0].set_ylim(1.95, 4.75)
    axes[0].set_xticks([0.45, 0.50, 0.55, 0.60])
    axes[1].legend(loc="upper right", fontsize=8.7)
    cases = frag.loc[(frag.log10_tau_star == 5.0) & (frag.mmsd == 0)
                     & (frag.f_R == 0) & frag.f_P.isin([0, 0.5])]
    for (dist, n), g in cases.groupby(["dist", "N"]):
        g = g.sort_values("f_P")
        color, marker = {256: ("#a5374d", "v"), 512: ("#194f8c", "o"),
                         1000: ("#00806e", "^")}[n] if dist == "power3" else ("#754083", "s")
        axes[2].errorbar(g.f_P, g.m_phi_quad, yerr=g.m_phi_se, marker=marker, color=color,
                         ls="--" if dist == "uniform" else "-", capsize=3,
                         label=f"{n}, " + (r"$\sigma^{-3}$" if dist == "power3" else "uniform"))
    axes[2].set_xticks([0, 0.5], labels=["0%", "50%"])
    axes[2].set_xlim(-0.11, 0.61)
    axes[2].set_ylim(14.6, 18.4)
    axes[2].legend(loc="upper left", ncol=1, fontsize=8.4)
    finish(fig, directory / "fig3_decoupling_and_fss.png",
           r"All particles are eligible to swap.   The scaled planar step uses $\ell_p=\sqrt{3/2}\,\ell_f$.   Panel C shows conditional standard errors.",
           shared_key=False)


def pressure(points, directory):
    fig, axes = layout(
        ["A   Pressure from contact gaps", "B   Overlap fluctuations"],
        [r"Packing fraction $\phi$", r"Packing fraction $\phi$"],
        [r"$Z=P/(\rho k_B T)$", r"Peak $\chi_4$"], width=9.7)
    model = points.sort_values("phi").drop_duplicates("phi")
    axes[0].plot(model.phi, model.Z_BMCSL, color=GRAY, lw=1.3, ls="--", label="BMCSL approximation")
    axes[0].legend(loc="upper left")
    for fp, g in points.groupby("f_P"):
        c, m, _ = RULES[fp]
        g = g.sort_values("phi")
        axes[0].plot(g.phi, g.Z_exp, color=c, marker=m, ms=6, ls="none", mec="white", mew=0.5)
        axes[1].plot(g.phi, g.chi4_star, color=c, marker=m, lw=1.6, ms=5)
    axes[1].set_ylim(bottom=0)
    for ax in axes:
        ax.set_xticks([0.44, 0.48, 0.52, 0.56, 0.60])
    finish(fig, directory / "fig4_eos_and_chi4.png",
           r"Groups with fitted $\tau_\alpha$ only.   The susceptibility uses a displacement cutoff of 0.3 mean diameters.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefix", default=DEFAULT_PREFIX)
    ap.add_argument("--fig-dir", type=Path, default=Path(__file__).resolve().parent / "figures")
    args = ap.parse_args()
    args.fig_dir.mkdir(parents=True, exist_ok=True)

    def read(suffix):
        return pd.read_csv(f"{args.prefix}_{suffix}.csv", float_precision="round_trip")

    pts = retained_points(read("points")).dropna(subset=["log10_tau1"])
    frag, rel = read("fragility"), read("fragility_rel")
    relaxation(primary(pts), primary(frag), args.fig_dir)
    slopes(primary_and_mmsd(frag), primary_and_mmsd(rel), args.fig_dir)
    controls(pts, frag, args.fig_dir)
    pressure(primary(pts), args.fig_dir)
    print("Regenerated figures 1–4.")


if __name__ == "__main__":
    main()
