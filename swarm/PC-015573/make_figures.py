#!/usr/bin/env python3
"""Generate publication-quality figures for PC-015573 solution.md."""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main-json", required=True)
    ap.add_argument("--verify-json", required=True)
    ap.add_argument("--extra-json", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    res = json.loads(Path(args.main_json).read_text())
    ver = json.loads(Path(args.verify_json).read_text())
    ext = json.loads(Path(args.extra_json).read_text())
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11,
        "legend.fontsize": 8.2, "figure.dpi": 150,
    })

    # ---------- Fig 1: Release-history e-values across 3 SN lineages ----------
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.4), sharey=True)
    mat = res["matrix_36"]
    lineages = [
        ("Pantheon lineage", "Pantheon", "Pantheon+"),
        ("DES lineage", "DESY5", "DES-Dovekie"),
        ("Union lineage", "Union3", "Union3.1"),
    ]
    cmbs = ["Planck2015", "Planck2018_PR3", "CamSpec_PR4"]
    cmb_lbl = {"Planck2015": "P15", "Planck2018_PR3": "P18", "CamSpec_PR4": "PR4"}
    for ax, (title, sn1, sn2) in zip(axes, lineages):
        x = np.arange(6)
        labels, v1, v2 = [], [], []
        for s in (sn1, sn2):
            s_short = "Dovekie" if s == "DES-Dovekie" else s
            for c in cmbs:
                labels.append(f"{s_short}\n{cmb_lbl[c]}")
                v1.append(mat[f"DR1|{s}|{c}"]["E_mix_PLR"])
                v2.append(mat[f"DR2|{s}|{c}"]["E_mix_PLR"])
        w = 0.36
        ax.bar(x - w / 2, v1, w, color="#4c78a8", label="DESI DR1")
        ax.bar(x + w / 2, v2, w, color="#e45756", label="DESI DR2")
        ax.axhline(20.0, color="k", ls="--", lw=1.2, label="Threshold 20 ($\\alpha=0.05$)")
        ax.axhline(1.0, color="gray", ls=":", lw=0.9)
        ax.set_yscale("log")
        ax.set_ylim(0.02, 250)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=7.6)
        ax.set_title(title)
        ax.axvline(2.5, color="gray", ls="-", lw=0.8, alpha=0.55)
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel(r"$E_{\mathrm{mix\text{-}PLR}}$ (Default $30\times30$ box)")
    axes[0].legend(loc="upper left", frameon=True)
    fig.suptitle("Multi-Probe Composite-Null E-values Across Release Histories (No Double Counting)", y=1.01)
    fig.tight_layout()
    fig.savefig(out / "fig1_release_history.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- Fig 2: Method comparison + Composite-null audit ----------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.6))
    sns_show = ["Pantheon+", "DES-Dovekie", "Union3.1", "DESY5"]
    x = np.arange(len(sns_show))
    w = 0.19
    e_plr = [mat[f"DR2|{s}|CamSpec_PR4"]["E_mix_PLR"] for s in sns_show]
    bf_b = [mat[f"DR2|{s}|CamSpec_PR4"]["BF_broad"] for s in sns_show]
    e_ui = [res["ui_cross_probe"][s]["E_UI_avg3"] for s in sns_show]
    e_ind = [res["indep_product"][s]["E_prod_indep"] for s in sns_show]
    ax1.bar(x - 1.5 * w, e_plr, w, label=r"$E_{\mathrm{mix\text{-}PLR}}$", color="#e45756")
    ax1.bar(x - 0.5 * w, bf_b, w, label=r"$\mathrm{BF}_{\mathrm{broad}}$", color="#f58518")
    ax1.bar(x + 0.5 * w, e_ui, w, label=r"$\bar{E}_{\mathrm{UI}}$ (cross-probe)", color="#54a24b")
    ax1.bar(x + 1.5 * w, e_ind, w, label=r"$E_{\mathrm{BAO}} E_{\mathrm{SN}} E_{\mathrm{CMB}}$ (indep)", color="#4c78a8")
    ax1.axhline(20.0, color="k", ls="--", lw=1.2)
    ax1.axhline(1.0, color="gray", ls=":", lw=0.9)
    ax1.set_yscale("log")
    ax1.set_ylim(5e-4, 300)
    ax1.set_xticks(x)
    ax1.set_xticklabels(sns_show)
    ax1.set_ylabel("E-value / Bayes factor")
    ax1.set_title("(a) Construction Comparison (DR2 + CamSpec PR4)")
    ax1.legend(loc="upper left", fontsize=8)
    ax1.grid(axis="y", alpha=0.25)

    # Panel (b): Interior IS verification of E_PLR & BF_broad vs Type-I errors!
    isi = ext["is_interior_m074_m085"]
    pkeys = list(isi.keys())
    xp = np.arange(len(pkeys))
    m_plr = [isi[k]["E_PLR_mean"] for k in pkeys]
    s_plr = [2.0 * isi[k]["E_PLR_se"] for k in pkeys]
    m_bf = [isi[k]["BF_mean"] for k in pkeys]
    s_bf = [2.0 * isi[k]["BF_se"] for k in pkeys]
    ax2.errorbar(xp - 0.08, m_plr, yerr=s_plr, fmt="o", color="#e45756", capsize=3,
                 label=r"IS $\mathbb{E}[E_{\mathrm{PLR}}(-0.74,-0.85)]$ ($\pm 2$ SE)")
    ax2.errorbar(xp + 0.08, m_bf, yerr=s_bf, fmt="s", color="#f58518", capsize=3,
                 label=r"IS $\mathbb{E}[\mathrm{BF}_{\mathrm{broad}}(-0.74,-0.85)]$ ($\pm 2$ SE)")
    ax2.axhline(1.0, color="k", ls="--", lw=1.2, label="Exact invariance (= 1)")
    ax2.set_ylim(0.94, 1.06)
    ax2.set_xticks(xp)
    ax2.set_xticklabels(["Planck18\nlensing", "DESI\ncomp.", "Low-$\\Omega_m$\nhigh-$h$", "High-$\\Omega_m$\nlow-$h$", "SH0ES\n$h=0.73$"], fontsize=8)
    ax2.set_ylabel(r"Null expectation $\mathbb{E}_{\Lambda\mathrm{CDM},\,\phi^*}[E]$")
    ax2.set_title(r"(b) Nonlinear IS Audit ($\mathrm{DR2}+\mathrm{Union3.1}+\mathrm{PR4}$)")
    ax2.legend(loc="lower right", fontsize=8)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "fig2_methods_and_null_audit.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- Fig 3: Prior sensitivity & weight/LRG2 sensitivity ----------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.5))
    ps = res["prior_sensitivity"]
    pkeys = ["Narrow", "Default", "Wide", "Ong", "Thawing", "Freezing"]
    xp = np.arange(len(pkeys))
    for s, col, mk in [("Pantheon+", "#4c78a8", "o"), ("DES-Dovekie", "#e45756", "s"),
                       ("Union3.1", "#54a24b", "^"), ("DESY5", "#f58518", "d")]:
        ax1.plot(xp, [ps[s][k] for k in pkeys], marker=mk, lw=1.6, color=col, label=s)
    ax1.axhline(20.0, color="k", ls="--", lw=1.2)
    ax1.set_yscale("log")
    ax1.set_ylim(0.004, 600)
    ax1.set_xticks(xp)
    ax1.set_xticklabels(pkeys, rotation=15)
    ax1.set_ylabel(r"$E_{\mathrm{mix\text{-}PLR}}$")
    ax1.set_title("(a) Prior-Specification Sensitivity (DR2 + CamSpec PR4)")
    ax1.legend(loc="lower left")
    ax1.grid(axis="y", alpha=0.25)

    sq = res["sequential_summary"]
    w2s = [0.0, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.75, 0.9, 1.0]
    for lname, lbl, col in [("Pantheon_lineage", "Pantheon+ (DR1→DR2)", "#4c78a8"),
                            ("DES_lineage", "DES-Dovekie (DR1→DR2)", "#e45756"),
                            ("Union_lineage", "Union3.1 (DR1→DR2)", "#54a24b")]:
        scan = sq[lname]["w_DR2_scan_latest_SN"]
        ax2.plot(w2s, [scan[f"{w2:.3f}"] for w2 in w2s], marker="o", lw=1.8, color=col, label=lbl)
    for s, col in [("Pantheon+", "#4c78a8"), ("DES-Dovekie", "#e45756"), ("Union3.1", "#54a24b")]:
        ax2.plot([1.0], [res["lrg2_removed"][s]["E_mix_PLR"]], marker="o", ms=9, mfc="none", mec=col, mew=1.8)
    ax2.plot([], [], marker="o", ms=8, mfc="none", mec="k", ls="none", label="DR2 without LRG2")
    ax2.axhline(20.0, color="k", ls="--", lw=1.2)
    ax2.axvline(0.5, color="gray", ls=":", lw=1.0)
    ax2.set_yscale("log")
    ax2.set_ylim(0.1, 40)
    ax2.set_xlabel(r"Historical weight $w_{\mathrm{DR2}}$ ($w_{\mathrm{DR1}} = 1 - w_{\mathrm{DR2}}$)")
    ax2.set_ylabel(r"Weighted average $E_{\mathrm{mix\text{-}PLR}}$")
    ax2.set_title("(b) Weight Sensitivity & LRG2 Removal (CamSpec PR4)")
    ax2.legend(loc="center left", fontsize=8)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "fig3_sensitivity.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- Fig 4: Convergence ----------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.1))
    cg = res["convergence"]["grid_n"]
    mc = ext["midpoint_convergence"]
    ns = [15, 30, 60, 120]
    for s, col in [("Pantheon+", "#4c78a8"), ("DES-Dovekie", "#e45756"),
                   ("Union3.1", "#54a24b"), ("DESY5", "#f58518")]:
        vals = [cg[s][str(n)] for n in ns]
        rel = [abs(v / vals[-1] - 1.0) for v in vals]
        ax1.plot(ns, np.maximum(rel, 1e-6), marker="o", color=col, lw=1.5, label=f"{s} (endpoint)")
        mvals = [mc[s][str(n)] for n in [15, 30, 60]]
        mrel = [abs(v / mvals[-1] - 1.0) for v in mvals]
        ax1.plot([15, 30, 60], np.maximum(mrel, 1e-6), marker="^", ls="--", color=col, lw=1.2)
    ax1.plot([], [], ls="--", marker="^", color="k", label="Midpoint (vs mid60)")
    ax1.set_yscale("log")
    ax1.set_xlabel("Grid points per axis $n$ ($n \\times n$ grid)")
    ax1.set_ylabel(r"Rel. diff. (endpoint vs $n=120$; mid vs $n=60$)")
    ax1.set_title("(a) Prior-Grid Convergence (Default Box)")
    ax1.legend(fontsize=7.5)
    ax1.grid(alpha=0.25)

    cgh = res["convergence"]["gh_order"]
    qs = [1, 3, 5, 7]
    for s, col in [("DES-Dovekie", "#e45756"), ("Union3.1", "#54a24b"), ("DESY5", "#f58518")]:
        vals = [cgh[s][str(q)]["BF_broad"] for q in qs]
        rel = [abs(v / vals[-1] - 1.0) for v in vals]
        ax2.plot(qs, np.maximum(rel, 1e-8), marker="s", color=col, label=s)
    ax2.set_yscale("log")
    ax2.set_xlabel("3D Gauss-Hermite order $q$ ($q^3$ nodes)")
    ax2.set_ylabel(r"$|\mathrm{BF}(q) / \mathrm{BF}(7) - 1|$")
    ax2.set_title("(b) Nuisance-Integral Convergence")
    ax2.legend()
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "fig4_convergence.png", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote 4 figures to {out}")


if __name__ == "__main__":
    main()
