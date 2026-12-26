#!/usr/bin/env python3
"""Generate publication-quality summary figures from results/benchmarks.json."""

from __future__ import annotations

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    res = json.load(open(os.path.join(HERE, "results", "benchmarks.json")))
    fig_dir = os.path.join(HERE, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 8.5,
        "figure.dpi": 140,
    })

    # Fig 1: Exp 1 — Unbiased SGWB recovery across estimators (null & injected) + 4-band
    e1 = res["exp1"]
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    methods_ord = ["oracle", "net_proj_raw", "sdet_proj", "j_gnp_qml"]
    labels = ["Oracle\n(no CBC)", "Net proj\n(no debias)", "Single-det\nproj (SVD)", "J-GNP-QML\n(debiased)"]
    colors = ["#4c72b0", "#c44e52", "#dd8452", "#55a868"]
    for idx, (cname, title) in enumerate([("null_0", r"Null ($\Omega_{\rm ref}=0$; notch $\sigma=8.1\times10^{-10}$)"), ("inj_1.5e-10", r"Injected ($\Omega_{\rm ref}=1.5\times10^{-10}$); notch $\sigma=8.4\times10^{-10}$")]):
        ax = axes[idx]
        mc = e1["mc_200_comparison"][cname]
        xs = np.arange(len(methods_ord))
        biases = [mc[m]["bias"] * 1e11 for m in methods_ord]
        errs = [mc[m]["std"] / np.sqrt(mc[m]["n_mc"]) * 1e11 for m in methods_ord]
        ax.bar(xs, biases, yerr=errs, color=colors, capsize=4, edgecolor="k", linewidth=0.6, alpha=0.9)
        ax.axhline(0.0, color="k", linewidth=0.8, linestyle="--")
        ax.set_xticks(xs)
        ax.set_xticklabels(labels, fontsize=8.5)
        ax.set_ylabel(r"Mean bias $\hat{\Omega}-\Omega_{\rm true}$ [$10^{-11}$]")
        ax.set_title(title, fontsize=10)
        ax.grid(axis="y", alpha=0.3)

    ax = axes[2]
    fb = e1["mc_200_comparison"]["inj_1.5e-10"]["four_band_j_gnp_qml"]
    edges = fb["edges_Hz"]
    blabels = [f"{int(edges[i])}-{int(edges[i+1])}\nHz" for i in range(len(edges) - 1)]
    xs4 = np.arange(len(blabels))
    mu = np.array(fb["mean"])
    sd = np.array(fb["std"])
    psd = np.array(fb["pred_std"])
    z_mean = (mu - 1.5e-10) / (psd / np.sqrt(200.0))
    ratio_sd = sd / psd
    ax.bar(xs4 - 0.17, z_mean, width=0.32, color="#55a868", edgecolor="k", linewidth=0.5, label=r"Mean bias / SE (expect $\sim\mathcal{N}(0,1)$)")
    ax.bar(xs4 + 0.17, ratio_sd, width=0.32, color="#4c72b0", edgecolor="k", linewidth=0.5, label=r"Empirical $\sigma_{\rm MC}$ / exact $\sigma_{\rm pred}$")
    ax.axhline(0.0, color="k", linewidth=0.7)
    ax.axhline(1.0, color="#4c72b0", linestyle="--", linewidth=0.9, alpha=0.8)
    ax.set_xticks(xs4)
    ax.set_xticklabels(blabels, fontsize=8.5)
    ax.set_ylim(-1.5, 2.2)
    ax.set_ylabel("Normalized residual / std ratio")
    ax.set_title("4-band J-GNP-QML calibration (200 draws)", fontsize=10)
    ax.legend(loc="lower left", fontsize=7.5, frameon=True)
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_overlapping_recovery.png"))
    plt.close(fig)

    # Fig 2: Exp 1c — 1-yr DOF-removed fraction profile d(tr P_par)/df & 1-yr raw bias
    f1c = e1["one_year_trace_bias_forecast"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    ax = axes[0]
    fp = np.array(f1c["f_pop_sample"])
    prof = np.array(f1c["f_proj_profile_sample"])
    ax.loglog(fp, np.maximum(prof, 1e-12), color="#c44e52", linewidth=2.0, label=r"$10^5$ BBH + $3\times10^5$ BNS yr$^{-1}$")
    ax.set_xlabel("Frequency [Hz]")
    ax.set_ylabel("Fraction of real DOF projected out")
    ax.set_title("Spectral profile of projected DOF fraction (1 yr)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    ax = axes[1]
    labels_b, vals_b = [], []
    for kd, rows in f1c["by_population"].items():
        for n_str, r in rows["forecasts_1yr"].items():
            labels_b.append(f"{kd.upper()}\n{float(n_str):.0e}/yr")
            vals_b.append(abs(r["raw_bias_over_sigma_1yr"]))
    xs = np.arange(len(labels_b))
    ax.bar(xs, vals_b, color=["#4c72b0", "#4c72b0", "#dd8452", "#dd8452"], edgecolor="k", linewidth=0.6)
    ax.axhline(1.0, color="k", linestyle="--", label=r"$1\sigma_{\rm 1yr}$")
    ax.axhline(5.0, color="#c44e52", linestyle=":", label=r"$5\sigma_{\rm 1yr}$ detection threshold")
    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels(labels_b)
    ax.set_ylabel(r"$|\Delta\Omega_{\rm bias}^{\rm raw}| / \sigma_{\rm 1yr}$ (no debiasing)")
    ax.set_title("1-yr un-debiased network projection bias")
    ax.legend()
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_oneyr_trace_bias.png"))
    plt.close(fig)

    # Fig 3: Exp 2 — Waveform systematics mitigation: |bias/sigma| vs sigma inflation
    e2 = res["exp2"]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    cnames = ["hom_bbh", "precess_fp4.0", "tidal_pn_bns"]
    clabels = ["HOM (3,3)+(2,1)\nBBH", "Precession+SO\nBBH (fp=4)", "Tidal+3.5PN\nBNS"]
    m_keys = ["naive_sub", "j_gnp_qml_std", "fmin_20Hz", "ext_cheb8", "ext_cheb16", "ext_cheb8_plus_phys"]
    m_labels = ["Naive sub", "J-GNP std", "f>=20 Hz cut", "Ext Cheb-8", "Ext Cheb-16", "Ext Cheb-8+Phys"]
    m_cols = ["#8c8c8c", "#c44e52", "#dd8452", "#4c72b0", "#8172b3", "#55a868"]
    w = 0.13
    xs = np.arange(len(cnames))
    ax = axes[0]
    for j, (mk, ml, mc) in enumerate(zip(m_keys, m_labels, m_cols)):
        ys = [max(abs(e2["mismatch_families"][cn]["methods_zero_noise"][mk]["bias_over_sigma"]), 1e-3) for cn in cnames]
        ax.bar(xs + (j - 2.5) * w, ys, width=w, color=mc, label=ml, edgecolor="k", linewidth=0.4)
    ax.axhline(1.0, color="k", linestyle="--", linewidth=0.9)
    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels(clabels)
    ax.set_ylim(1e-3, 3.5e3)
    ax.set_ylabel(r"$|\Delta\Omega_{\rm sys}| / \sigma_{\Omega}$ (zero-noise)")
    ax.set_title("Waveform-systematic bias across methods (128 s)")
    ax.legend(ncol=3, fontsize=7.2, loc="upper center")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[1]
    for cn, lbl, mrk in [("hom_bbh", "HOM BBH", "o"), ("precess_fp4.0", "Precess BBH (fp=4)", "s"), ("tidal_pn_bns", "Tidal+3.5PN BNS", "^")]:
        orders = [0, 4, 8, 12, 16]
        keys = ["j_gnp_qml_std", "ext_cheb4", "ext_cheb8", "ext_cheb12", "ext_cheb16"]
        ys = [max(abs(e2["mismatch_families"][cn]["methods_zero_noise"][k]["bias_over_sigma"]), 1e-4) for k in keys]
        ax.semilogy(orders, ys, marker=mrk, linewidth=2, markersize=6, label=lbl)
    ax.axhline(1.0, color="k", linestyle="--", linewidth=0.8, label=r"$1\sigma$")
    ax.set_xlabel("Blind log-f Chebyshev spline order r")
    ax.set_ylabel(r"$|\Delta\Omega_{\rm sys}| / \sigma_{\Omega}$")
    ax.set_title("Systematic suppression vs. Chebyshev order")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_waveform_systematics.png"))
    plt.close(fig)

    # Fig 4: Exp 4 — Asymptotic scaling & convergence (T/df and eps_ov)
    e4 = res["exp4"]
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0))
    ax = axes[0]
    sc = e4["scaling_sparse_vs_dense"]
    ns_s = [r["N"] for r in sc]
    ts_s = [r["sparse_time_s"] for r in sc]
    ns_d = [r["N"] for r in sc if "dense_time_s" in r]
    ts_d = [r["dense_time_s"] for r in sc if "dense_time_s" in r]
    ax.loglog(ns_s, ts_s, "o-", color="#55a868", linewidth=2, label=f"Sparse cluster (slope {e4['scaling_exponent_sparse']:.2f})")
    ax.loglog(ns_d, ts_d, "s--", color="#c44e52", linewidth=2, label=f"Dense global (slope {e4['scaling_exponent_dense']:.2f})")
    ax.set_xlabel("Number of signals N")
    ax.set_ylabel("Wall time [s] (1 CPU core)")
    ax.set_title("Scaling: cluster projection + debias + cov")
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)

    ax = axes[1]
    ce = e4["convergence_eps_ov"]
    eps_v = [r["eps_ov"] for r in ce if r["eps_ov"] > 0]
    err_v = [max(r["rel_err_vs_dense"], 1e-16) for r in ce if r["eps_ov"] > 0]
    ax.loglog(eps_v, err_v, "o-", color="#4c72b0", linewidth=2)
    ax.annotate("Exact dense\n(1 cluster, 0 err)", xy=(0.002, 1e-16), xytext=(0.005, 3e-13),
                arrowprops=dict(arrowstyle="->", color="k", lw=0.8), fontsize=7.5)
    ax.set_xlabel(r"Overlap clustering threshold $\epsilon_{\rm ov}$")
    ax.set_ylabel("Rel. error in trace bias vs. dense")
    ax.set_title("Clustering threshold convergence")
    ax.grid(True, which="both", alpha=0.3)

    ax = axes[2]
    rb = res["exp0"]["rb_bns_512s_convergence"]
    ax.loglog([r["n_bins"] for r in rb], [max(r["abs_dlogl"], 1e-12) for r in rb], "o-", color="#8172b3", linewidth=2)
    ax.axhline(0.01, color="k", linestyle="--", label=r"$|\Delta \ln L|=0.01$")
    ax.set_xlabel("Relative-binning bins (512 s BNS, 128k full)")
    ax.set_ylabel(r"$|\ln L_{\rm RB} - \ln L_{\rm full}|$")
    ax.set_title("RB accuracy (up to 1000x fewer bins)")
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_scaling_convergence.png"))
    plt.close(fig)

    print("Saved 4 figures to", fig_dir)


if __name__ == "__main__":
    main()
