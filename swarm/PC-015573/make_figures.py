#!/usr/bin/env python3
"""Generate publication-quality figures for revised PC-015573 solution.md."""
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
        "legend.fontsize": 8.0, "figure.dpi": 150,
    })

    # ---------- Fig 1: Release-history PRIMARY proved E_fiss across 3 SN lineages ----------
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.5), sharey=True)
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
        labels, v1, e1, v2, e2 = [], [], [], [], []
        for s in (sn1, sn2):
            s_short = "Dovekie" if s == "DES-Dovekie" else s
            for c in cmbs:
                labels.append(f"{s_short}\n{cmb_lbl[c]}")
                v1.append(mat[f"DR1|{s}|{c}"]["E_fiss"])
                e1.append(mat[f"DR1|{s}|{c}"]["E_fiss_se"])
                v2.append(mat[f"DR2|{s}|{c}"]["E_fiss"])
                e2.append(mat[f"DR2|{s}|{c}"]["E_fiss_se"])
        w = 0.36
        ax.bar(x - w / 2, v1, w, yerr=e1, capsize=2, color="#4c78a8", label="DESI DR1", error_kw={"lw": 0.9})
        ax.bar(x + w / 2, v2, w, yerr=e2, capsize=2, color="#e45756", label="DESI DR2", error_kw={"lw": 0.9})
        ax.axhline(20.0, color="k", ls="--", lw=1.2, label=r"Threshold 20 ($\alpha=0.05$)")
        ax.axhline(1.0, color="gray", ls=":", lw=0.9)
        ax.set_yscale("log")
        ax.set_ylim(0.05, 80)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=7.6)
        ax.set_title(title)
        ax.axvline(2.5, color="gray", ls="-", lw=0.8, alpha=0.55)
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel(r"Proved finite-sample $\bar{E}_{\mathrm{fiss}}$ ($\tau=\sqrt{2}$, Default box)")
    axes[0].legend(loc="upper left", frameon=True)
    fig.suptitle(r"Multi-Probe Proved Composite-Null E-Values ($\bar{E}_{\mathrm{fiss}}$) Across Release Histories", y=1.01)
    fig.tight_layout()
    fig.savefig(out / "fig1_release_history.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- Fig 2: Proved vs Approx Constructions + Null Audit ----------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.7))
    sns_show = ["Pantheon+", "DES-Dovekie", "Union3.1", "DESY5"]
    x = np.arange(len(sns_show))
    w = 0.15
    e_fiss = [mat[f"DR2|{s}|CamSpec_PR4"]["E_fiss"] for s in sns_show]
    e_uim = [res["ui_mix_cross_probe"][s]["E_UI_mix_avg2_BS"] for s in sns_show]
    e_pf = [res["proved_per_probe_product"][s]["E_prod_fiss"] for s in sns_show]
    r_plr = [mat[f"DR2|{s}|CamSpec_PR4"]["R_mix_PLR"] for s in sns_show]
    r_ind = [res["approx_per_probe_plr_product"][s]["R_prod_indep"] for s in sns_show]

    ax1.bar(x - 2.0 * w, e_fiss, w, label=r"$\bar{E}_{\mathrm{fiss}}$ (proved primary)", color="#e45756")
    ax1.bar(x - 1.0 * w, e_uim, w, label=r"$\bar{E}_{\mathrm{UI,mix}}$ (proved det.)", color="#54a24b")
    ax1.bar(x + 0.0 * w, e_pf, w, label=r"$E_{\mathrm{prod}}^{\mathrm{fiss}}$ (proved per-probe)", color="#72b7b2")
    ax1.bar(x + 1.0 * w, r_plr, w, label=r"$R_{\mathrm{mix\text{-}PLR}}$ (approx., not e-val)", color="#f58518", hatch="//", edgecolor="k", lw=0.5)
    ax1.bar(x + 2.0 * w, r_ind, w, label=r"$R_{\mathrm{prod}}^{\mathrm{indep}}$ (approx., not e-val)", color="#4c78a8", hatch="//", edgecolor="k", lw=0.5)
    ax1.axhline(20.0, color="k", ls="--", lw=1.2)
    ax1.axhline(1.0, color="gray", ls=":", lw=0.9)
    ax1.set_yscale("log")
    ax1.set_ylim(5e-3, 250)
    ax1.set_xticks(x)
    ax1.set_xticklabels(sns_show)
    ax1.set_ylabel("Statistic value (DR2 + CamSpec PR4)")
    ax1.set_title("(a) Proved E-Values (solid) vs Approx. PLR Benchmarks (hatched)")
    ax1.legend(loc="upper left", fontsize=7.4)
    ax1.grid(axis="y", alpha=0.25)

    # Panel (b): Null-expectation audit: E_fiss << 1 across 6 phi* vs R_PLR > 1 violation!
    fn = ver["fission_null_audit"]
    pkeys = list(fn.keys())
    xp = np.arange(len(pkeys) + 1)
    m_fiss = [fn[k]["E_fiss_mean"] for k in pkeys]
    s_fiss = [2.0 * fn[k]["E_fiss_se"] for k in pkeys]
    ax2.errorbar(xp[:-1], m_fiss, yerr=s_fiss, fmt="o", color="#54a24b", capsize=3.5, lw=1.5,
                 label=r"Proved $\mathbb{E}_{H_0}[E_{\mathrm{fiss}}]$ ($\pm 2$ SE, $N=1000$)")
    rev_pt = ver["plr_violation_audit"]["reviewer_point_DR2_Union3_PR4"]
    ax2.errorbar([xp[-1]], [rev_pt["exact_nonlinear_IS_mean"]],
                 yerr=[2.0 * rev_pt["exact_nonlinear_IS_se"]], fmt="D", color="#e45756", capsize=3.5, lw=1.5,
                 label=r"Approx. $R_{\mathrm{PLR}}(-0.67,0.48)$ ($\pm 2$ SE, tilted IS)")
    ax2.axhline(1.0, color="k", ls="--", lw=1.2, label="Validity ceiling (= 1)")
    ax2.set_ylim(0.0, 1.15)
    ax2.set_xticks(xp)
    lbl_map = {
        "Planck18_lensing": "Planck18\nlensing",
        "DESI_compromise": "DESI\ncomp.",
        "LowOm_highh": "Low-$\\Omega_m$\nhigh-$h$",
        "HighOm_lowh": "High-$\\Omega_m$\nlow-$h$",
        "SH0ES_h073": "SH0ES\n$h=0.73$",
        "Corner_highOm": "Corner\n$\\Omega_m=0.45$",
        "Corner_lowOm": "Corner\n$(0.18,0.52)$",
    }
    ax2.set_xticklabels([lbl_map.get(k, k) for k in pkeys] + ["$R_{\\mathrm{PLR}}$\n$(-0.67,0.48)$"], fontsize=7.0)
    ax2.set_ylabel(r"Null expectation $\mathbb{E}_{\Lambda\mathrm{CDM},\,\phi^*}[\cdot]$")
    ax2.set_title(r"(b) Composite-Null Audit: Proved $E_{\mathrm{fiss}} < 1$ vs Approx. $R_{\mathrm{PLR}} > 1$")
    ax2.legend(loc="center left", fontsize=7.6)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "fig2_methods_and_null_audit.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- Fig 3: Prior sensitivity & weight/LRG2 sensitivity (PRIMARY E_fiss) ----------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5))
    ps = res["prior_sensitivity_E_fiss"]
    pkeys = ["Narrow", "Default", "Wide", "Ong", "Thawing", "Freezing", "Unconstrained"]
    xp = np.arange(len(pkeys))
    for s, col, mk in [("Pantheon+", "#4c78a8", "o"), ("DES-Dovekie", "#e45756", "s"),
                       ("Union3.1", "#54a24b", "^"), ("DESY5", "#f58518", "d")]:
        vals = [ps[s][k]["E_fiss"] for k in pkeys]
        errs = [ps[s][k]["E_fiss_se"] for k in pkeys]
        ax1.errorbar(xp, vals, yerr=errs, marker=mk, lw=1.6, capsize=2.5, color=col, label=s)
    ax1.axhline(20.0, color="k", ls="--", lw=1.2, label="Threshold 20")
    ax1.axhline(1.0, color="gray", ls=":", lw=0.9)
    ax1.set_yscale("log")
    ax1.set_ylim(0.05, 60)
    ax1.set_xticks(xp)
    ax1.set_xticklabels(["Narrow", "Default", "Wide", "Ong", "Thawing", "Freezing", "Unconstr."], rotation=18, fontsize=8.2)
    ax1.set_ylabel(r"Proved $\bar{E}_{\mathrm{fiss}}$ ($\tau=\sqrt{2}$)")
    ax1.set_title("(a) Prior-Domain Sensitivity of $\\bar{E}_{\\mathrm{fiss}}$ (DR2 + CamSpec PR4)")
    ax1.legend(loc="lower left", fontsize=7.8)
    ax1.grid(axis="y", alpha=0.25)

    sq = res["sequential_summary"]
    w2s = [0.0, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.75, 0.9, 1.0]
    for lname, lbl, col in [("Pantheon_lineage", "Pantheon+ (DR1→DR2)", "#4c78a8"),
                            ("DES_lineage", "DES-Dovekie (DR1→DR2)", "#e45756"),
                            ("Union_lineage", "Union3.1 (DR1→DR2)", "#54a24b")]:
        scan = sq[lname]["w_DR2_scan_E_fiss"]
        ax2.plot(w2s, [scan[f"{w2:.3f}"] for w2 in w2s], marker="o", lw=1.8, color=col, label=lbl)
    for s, col in [("Pantheon+", "#4c78a8"), ("DES-Dovekie", "#e45756"), ("Union3.1", "#54a24b")]:
        ax2.plot([1.0], [res["lrg2_removed"][s]["E_fiss"]], marker="o", ms=9, mfc="none", mec=col, mew=1.8)
    ax2.plot([], [], marker="o", ms=8, mfc="none", mec="k", ls="none", label="DR2 without LRG2")
    ax2.axhline(20.0, color="k", ls="--", lw=1.2)
    ax2.axhline(1.0, color="gray", ls=":", lw=0.9)
    ax2.axvline(0.5, color="gray", ls=":", lw=1.0)
    ax2.set_yscale("log")
    ax2.set_ylim(0.15, 35)
    ax2.set_xlabel(r"Historical weight $w_{\mathrm{DR2}}$ ($w_{\mathrm{DR1}} = 1 - w_{\mathrm{DR2}}$)")
    ax2.set_ylabel(r"Weighted average $\bar{E}_{\mathrm{fiss}}$")
    ax2.set_title("(b) Weight Sensitivity & LRG2 Removal (CamSpec PR4)")
    ax2.legend(loc="center left", fontsize=8.0)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "fig3_sensitivity.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- Fig 4: Convergence (E_fiss draws + GH nuisance quadrature) ----------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.2))
    cf = res["convergence"]["fiss_draws"]
    ms = [200, 600, 1200, 2400]
    for s, col, mk in [("Pantheon+", "#4c78a8", "o"), ("DES-Dovekie", "#e45756", "s"),
                       ("Union3.1", "#54a24b", "^"), ("DESY5", "#f58518", "d")]:
        ref_v = cf[s]["is_2400"]["E_fiss"]
        vals = [cf[s][f"is_{m}"]["E_fiss"] / ref_v for m in ms]
        errs = [cf[s][f"is_{m}"]["se"] / ref_v for m in ms]
        ax1.errorbar(ms, vals, yerr=errs, marker=mk, lw=1.5, capsize=3, color=col, label=s)
        dm = cf[s]["direct_mc_3000"]
        ax1.errorbar([2950], [dm["E_fiss"] / ref_v], yerr=[dm["se"] / ref_v], marker=mk, mfc="none",
                     ms=7.5, capsize=3, color=col)
    ax1.plot([], [], marker="o", mfc="none", mec="k", ls="none", label="Direct MC (M=3000)")
    ax1.axhline(1.0, color="k", ls="--", lw=1.0)
    ax1.set_ylim(0.75, 1.25)
    ax1.set_xlabel("Antithetic draws $M$ (Focused IS vs Direct MC)")
    ax1.set_ylabel(r"Ratio $\bar{E}_{\mathrm{fiss}}(M) / \bar{E}_{\mathrm{fiss}}(\mathrm{IS}_{2400})$")
    ax1.set_title(r"(a) $\bar{E}_{\mathrm{fiss}}$ Monte Carlo & Direct-MC Convergence")
    ax1.legend(loc="lower right", fontsize=7.6)
    ax1.grid(alpha=0.25)

    cgh = res["convergence"]["gh_order"]
    qs = [1, 3, 5, 7]
    for s, col in [("DES-Dovekie", "#e45756"), ("Union3.1", "#54a24b"), ("DESY5", "#f58518")]:
        vals = [cgh[s][str(q)]["E_prof_broad"] for q in qs]
        rel = [abs(v / vals[-1] - 1.0) for v in vals]
        ax2.plot(qs, np.maximum(rel, 1e-8), marker="s", color=col, label=s)
    ax2.set_yscale("log")
    ax2.set_xlabel("3D Gauss-Hermite order $q$ ($q^3$ nodes)")
    ax2.set_ylabel(r"$|E_{\mathrm{prof}}(q) / E_{\mathrm{prof}}(7) - 1|$")
    ax2.set_title(r"(b) 3D Nuisance-Integral Convergence ($E_{\mathrm{prof}}$)")
    ax2.legend()
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "fig4_convergence.png", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote 4 figures to {out}")


if __name__ == "__main__":
    main()
