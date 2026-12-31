#!/usr/bin/env python3
"""Generate publication-quality figures for the scaled-up PC-011566 test."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

INK, BLUE, TEAL, RUST, PURPLE = "#192D42", "#256396", "#00766D", "#AD4820", "#6B4C9A"
MUTED, LIGHT, BAND = "#5C6E7E", "#DCE4E9", "#F8DA93"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5,
    "axes.labelcolor": INK, "axes.edgecolor": LIGHT, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": INK, "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titleweight": "bold", "axes.titlepad": 10,
    "legend.frameon": False,
})

MODEL_COLORS = {0: BLUE, 1: TEAL, 2: RUST}
MODEL_NAMES = {0: "IPL12", 1: "IPL6", 2: "TLJ"}


def read_rows(path: Path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def pretty_label(lbl: str) -> str:
    m, t = lbl.split("_Tp")
    return f"{m.upper()} ({t})"


def plot_ji_test(data: Path, figures: Path):
    modes = [r for r in read_rows(data / "scaled_modes.csv")
             if r["keep"] == "True" and r["chi_pos"] == "True"]
    comp = read_rows(data / "scaled_comparison.csv")
    ens_order = [
        "ipl12_Tp0.70", "ipl12_Tp0.35", "ipl12_Tp0.18",
        "ipl6_Tp0.35", "ipl6_Tp0.09",
        "tlj_Tp0.70", "tlj_Tp0.18",
    ]
    ens_info = {lbl: json.loads((data / f"scaled_ens_{lbl}.json").read_text()) for lbl in ens_order}

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.9))
    fig.subplots_adjust(top=0.86, bottom=0.22, left=0.06, right=0.985, wspace=0.30)

    # Panel A: Nonlinear mode scatter in (u, x) across the 3 interactions
    ax = axes[0]
    ax.set_title("A  Nonlinear modes & Ji band", loc="left")
    lo, hi = math.sqrt(8.0 / 3.0), math.sqrt(3.0)
    ax.axhspan(lo, hi, color=BAND, alpha=0.85, zorder=0)
    ax.axhline(lo, color=RUST, lw=0.9, ls="--", zorder=1)
    ax.axhline(hi, color=RUST, lw=0.9, ls="-", zorder=1)
    ax.axvline(0.04, color=MUTED, lw=0.8, ls=":", zorder=1)
    ax.axvline(0.16, color=MUTED, lw=0.8, ls=":", zorder=1)

    for m_idx in (0, 1, 2):
        sub = [r for r in modes if ens_info[r["label"]]["model"] == m_idx]
        us = np.array([float(r["u"]) for r in sub])
        xs = np.array([float(r["x"]) for r in sub])
        in_b = (us >= 0.04) & (us <= 0.16) & (xs >= lo) & (xs <= hi)
        ax.scatter(us[~in_b], xs[~in_b], s=14, alpha=0.45, color=MODEL_COLORS[m_idx],
                   edgecolors="none", zorder=2)
        ax.scatter(us[in_b], xs[in_b], s=36, color=MODEL_COLORS[m_idx],
                   edgecolors=INK, linewidths=0.8, zorder=4)
    ax.set_xlim(0.02, 0.22)
    ax.set_ylim(0.5, 3.6)
    ax.set_xlabel(r"Reduced frequency $u = \omega/\omega_D$")
    ax.set_ylabel(r"$x = |\kappa|/(\omega\sqrt{\chi})$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, fontsize=8.5, handles=[
        Line2D([], [], marker="o", color=BLUE, lw=0, ms=5, label="IPL12"),
        Line2D([], [], marker="o", color=TEAL, lw=0, ms=5, label="IPL6"),
        Line2D([], [], marker="o", color=RUST, lw=0, ms=5, label="TLJ"),
        Patch(fc=BAND, ec=RUST, lw=0.8, label=r"Band $[\sqrt{8/3},\sqrt{3}]$"),
    ])

    # Panel B: Direct vs Ji density in matched bin [0.05W, 0.70W), dmin=1e-4 W, at Lambda=0.025 and 0.040
    ax = axes[1]
    ax.set_title(r"B  Direct vs Ji ($E \in [0.05, 0.70)W$)", loc="left")
    ax.set_xscale("log")
    ax.set_yscale("log")
    xs_all, ys_all = [], []
    for lam, mk, filled in ((0.025, "o", True), (0.040, "s", False)):
        sub = [r for r in comp if abs(float(r["Lambda"]) - lam) < 1e-6
               and r["bin"] == "W_0.05_0.70" and r["dmin_frac"] == "1e-04"]
        for r in sub:
            if not r["n0_band"] or float(r["n0_band"]) <= 0:
                continue
            xval = float(r["n0_band"])
            yval = float(r["n0_direct_1b"])
            xlo = float(r["n0_band_lo"]) if r["n0_band_lo"] else xval
            xhi = float(r["n0_band_hi"]) if r["n0_band_hi"] else xval
            ylo = float(r["n0_direct_1b_lo"])
            yhi = float(r["n0_direct_1b_hi"])
            col = MODEL_COLORS[int(r["model"])]
            mfc = col if filled else "white"
            if yval > 0:
                xs_all.append(xval); ys_all.append(yval)
                ax.errorbar(xval, yval,
                            xerr=[[max(0, xval - xlo)], [max(0, xhi - xval)]],
                            yerr=[[max(0, yval - ylo)], [max(0, yhi - yval)]],
                            fmt=mk, color=col, mfc=mfc, mec=col, ms=6, elinewidth=1.0, capsize=2, zorder=4)
            else:
                # Upper bound arrow when K=0
                xs_all.append(xval); ys_all.append(yhi)
                ax.scatter([xval], [yhi], marker="v", color=col, alpha=0.65, s=35, zorder=3)
    if xs_all and ys_all:
        lo_lim = min(min(xs_all), min(ys_all)) * 0.25
        hi_lim = max(max(xs_all), max(ys_all)) * 4.0
        grid = np.logspace(math.log10(lo_lim), math.log10(hi_lim), 50)
        ax.plot(grid, grid, color=INK, ls="--", lw=1.0, label="1:1")
        ax.plot(grid, 10 * grid, color=MUTED, ls=":", lw=0.8)
        ax.plot(grid, 0.1 * grid, color=MUTED, ls=":", lw=0.8)
        ax.set_xlim(lo_lim, hi_lim)
        ax.set_ylim(lo_lim, hi_lim)
    ax.set_xlabel(r"Ji band prediction $\widehat{n}_{\rm Ji}$")
    ax.set_ylabel(r"Direct TLS density $\widehat{n}_{\rm direct}$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, fontsize=8.5, handles=[
        Line2D([], [], marker="o", color=INK, mfc=INK, lw=0, ms=5.5, label=r"$\Lambda=0.025$"),
        Line2D([], [], marker="s", color=INK, mfc="white", lw=0, ms=5.5, label=r"$\Lambda=0.040$"),
        Line2D([], [], marker="v", color=MUTED, lw=0, ms=5.5, label="95% upper ($K=0$)"),
        Line2D([], [], color=INK, ls="--", lw=1.0, label="1:1 (dotted: 10×)"),
    ])

    # Panel C: Direct / Ji ratio across ensembles at Lambda=0.025 and 0.040
    ax = axes[2]
    ax.set_title(r"C  Ratio $\widehat{n}_{\rm direct}/\widehat{n}_{\rm Ji}$", loc="left")
    ax.set_xscale("log")
    ax.axvline(1.0, color=INK, ls="--", lw=1.0, zorder=1)
    y_pos = np.arange(len(ens_order))
    ax.set_yticks(y_pos, [pretty_label(l) for l in ens_order])
    ax.set_ylim(len(ens_order) - 0.4, -0.6)
    for y in y_pos:
        ax.axhline(y, color=LIGHT, lw=0.7, zorder=-1)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=6)

    for lam, dy, mk, filled in ((0.025, -0.14, "o", True), (0.040, 0.14, "s", False)):
        sub = {r["label"]: r for r in comp if abs(float(r["Lambda"]) - lam) < 1e-6
               and r["bin"] == "W_0.05_0.70" and r["dmin_frac"] == "1e-04"}
        for idx, lbl in enumerate(ens_order):
            r = sub.get(lbl)
            if not r or not r["ratio_1b"] or float(r["ratio_1b"]) <= 0:
                continue
            val = float(r["ratio_1b"])
            rlo = float(r["ratio_1b_lo"]) if r["ratio_1b_lo"] else val
            rhi = float(r["ratio_1b_hi"]) if r["ratio_1b_hi"] else val
            col = MODEL_COLORS[int(r["model"])]
            mfc = col if filled else "white"
            ax.errorbar(val, idx + dy,
                        xerr=[[max(0, val - rlo)], [max(0, rhi - val)]],
                        fmt=mk, color=col, mfc=mfc, mec=col, ms=6, elinewidth=1.0, capsize=2, zorder=4)
    ax.set_xlabel(r"$\widehat{n}_{\rm direct} / \widehat{n}_{\rm Ji}$ (95% K+f CI)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, fontsize=8.5, handles=[
        Line2D([], [], marker="o", color=INK, mfc=INK, lw=0, ms=5.5, label=r"$\Lambda=0.025$"),
        Line2D([], [], marker="s", color=INK, mfc="white", lw=0, ms=5.5, label=r"$\Lambda=0.040$"),
    ])

    fig.savefig(figures / "fig3_scaled_ji_test.png", dpi=180, facecolor="white")
    plt.close(fig)


def plot_microscopic_diagnosis(data: Path, figures: Path):
    hits = read_rows(data / "scaled_tls_hits.csv")
    summary = json.loads((data / "scaled_summary.json").read_text())

    # Choose Lambda=0.040 (or 0.025 if more populated) for strict hits
    hits_04 = [h for h in hits if abs(float(h["Lambda"]) - 0.040) < 1e-6 and h["passes_strict"] == "True"]
    hits_025 = [h for h in hits if abs(float(h["Lambda"]) - 0.025) < 1e-6 and h["passes_strict"] == "True"]
    use_hits = hits_04 if len(hits_04) >= len(hits_025) else hits_025
    use_lam = 0.040 if len(hits_04) >= len(hits_025) else 0.025

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.9))
    fig.subplots_adjust(top=0.86, bottom=0.22, left=0.065, right=0.985, wspace=0.33)

    # Panel A: Actual MEP barrier Vb / Vb_SPM vs effective MEP quartic stiffness chi_MEP / chi_QLM
    ax = axes[0]
    ax.set_title(rf"A  MEP vs quartic SPM ($\Lambda={use_lam:.3f}$)", loc="left")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.axvline(1.0, color=MUTED, ls="--", lw=0.9)
    ax.axhline(1.0, color=MUTED, ls="--", lw=0.9)
    for m_idx in (0, 1, 2):
        sub = [h for h in use_hits if int(h["model"]) == m_idx]
        if not sub:
            continue
        ax.scatter([float(h["chi_mep_over_chi_qlm"]) for h in sub],
                   [float(h["Vb_over_Vb_spm"]) for h in sub],
                   s=42, color=MODEL_COLORS[m_idx], edgecolors="white", lw=0.6,
                   label=f"{MODEL_NAMES[m_idx]} ({len(sub)})", zorder=4)
    ax.set_xlabel(r"Effective anharmonicity $\chi_{\rm MEP} / \chi_*$")
    ax.set_ylabel(r"Barrier ratio $V_b / V_b^{\rm SPM}$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, fontsize=8.5)

    # Panel B: QLM-hop spatial overlap vs path curvilinearity s_max / delta
    ax = axes[1]
    ax.set_title("B  QLM overlap & path curvilinearity", loc="left")
    ax.axhline(0.5, color=MUTED, ls=":", lw=0.9)
    ax.axvline(1.0, color=MUTED, ls="--", lw=0.9)
    for m_idx in (0, 1, 2):
        sub = [h for h in use_hits if int(h["model"]) == m_idx and h["max_ov_nonlin_qlm"]]
        if not sub:
            continue
        ax.scatter([float(h["curvilinearity"]) for h in sub],
                   [float(h["max_ov_nonlin_qlm"]) for h in sub],
                   s=42, color=MODEL_COLORS[m_idx], edgecolors="white", lw=0.6,
                   label=f"{MODEL_NAMES[m_idx]} ({len(sub)})", zorder=4)
    ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel(r"Curvilinearity $s_{\max} / \delta$")
    ax.set_ylabel(r"Max overlap $|\hat{\mathbf{e}}_{\rm hop}\cdot\mathbf{z}_{\rm QLM}|$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, fontsize=8.5)

    # Panel C: Exact 1D WKB action along NEB MEP vs Ji's quartic SPM action ln(W/E)
    ax = axes[2]
    ax.set_title(r"C  Exact WKB action vs SPM $\ln(W/E)$", loc="left")
    all_strict = [h for h in hits if h["passes_strict"] == "True"]
    xs_wkb, ys_wkb = [], []
    for m_idx in (0, 1, 2):
        sub = [h for h in all_strict if int(h["model"]) == m_idx]
        if not sub:
            continue
        xv = [float(h["S_wkb_spm"]) for h in sub]
        yv = [float(h["S_wkb_exact"]) for h in sub]
        xs_wkb.extend(xv); ys_wkb.extend(yv)
        ax.scatter(xv, yv, s=36, alpha=0.85, color=MODEL_COLORS[m_idx], edgecolors="white", lw=0.5,
                   label=f"{MODEL_NAMES[m_idx]} ({len(sub)})", zorder=4)
    if xs_wkb and ys_wkb:
        gmax = max(xs_wkb) * 1.15
        g = np.linspace(0.0, gmax, 50)
        ax.plot(g, g, color=INK, ls="--", lw=1.0, label="1:1 (SPM)")
        ax.plot(g, 5.0 * g, color=MUTED, ls=":", lw=0.9, label="5× SPM")
        ax.set_xlim(0.0, gmax)
        ax.set_ylim(0.0, max(ys_wkb) * 1.12)
    ax.set_xlabel(r"SPM WKB action $\ln(W/E)$")
    ax.set_ylabel(r"Exact NEB 1D WKB action $S_{\rm WKB}^{\rm exact}$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, fontsize=8.3)

    fig.savefig(figures / "fig4_microscopic_breakdown.png", dpi=180, facecolor="white")
    plt.close(fig)


def make_scaled_plots(root: Path):
    data, figures = root / "data", root / "figures"
    figures.mkdir(exist_ok=True)
    plot_ji_test(data, figures)
    plot_microscopic_diagnosis(data, figures)


if __name__ == "__main__":
    make_scaled_plots(Path(__file__).resolve().parent)
