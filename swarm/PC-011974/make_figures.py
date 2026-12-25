#!/usr/bin/env python3
"""Generate publication-quality figures for PC-011974 from data/results.json and data/arrays.npz."""
from __future__ import annotations
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.8,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def main():
    res = json.load(open(os.path.join(DATA_DIR, "results.json")))
    arr = np.load(os.path.join(DATA_DIR, "arrays.npz"))

    # -------- Fig 1: TDI-2.0 waveform/echo anatomy + Mass-ladder SNR --------
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4))
    ax = axes[0]
    t = arr["fig1_t"]
    hp = arr["fig1_hp"] / np.max(np.abs(arr["fig1_hp"]))
    A = arr["fig1_A"] / np.max(np.abs(arr["fig1_T"]))
    T = arr["fig1_T"] / np.max(np.abs(arr["fig1_T"]))
    ax.plot(t, hp, color="0.45", lw=1.2, ls="--", label=r"Normalized strain $h_+(t)$")
    ax.plot(t, A, color="#1f77b4", lw=1.1, alpha=0.9, label=r"TDI-2.0 $A(t)$")
    ax.plot(t, T, color="#d62728", lw=1.1, alpha=0.85, label=r"TDI-2.0 $T(t)$ (loud above $f_*$)")
    dt_lo, dt_hi = res["exp1"]["dt_mix_s"]
    ax.axvspan(dt_lo, dt_hi, color="0.80", alpha=0.55, zorder=0, label=rf"Mixing window $[{dt_lo:.1f}, {dt_hi:.1f}]$ s")
    ax.axvline(0.0, color="k", lw=0.9, ls=":")
    ax.set_xlim(-60, 140)
    ax.set_xlabel(r"$t - t_{\rm start}$ [s]  ($M_{\rm det}=3\times10^5\,M_\odot$)")
    ax.set_ylabel("Normalized amplitude")
    ax.set_title("TDI-2.0 Mixing & 7-Link Causal Echo")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    ax = axes[1]
    ml = res["exp2"]["mass_ladder"]
    keys = ["1e5_det", "3e5_det", "1e6_det", "3e5_src_z4", "1e6_src_z4", "3e7_det"]
    labels = [r"$10^5$" + "\n(det)", r"$3\!\times\!10^5$" + "\n(det)", r"$10^6$" + "\n(det)",
              r"$3\!\times\!10^5$" + "\n($z\!=\!4$)", r"$10^6$" + "\n($z\!=\!4$)", r"$3\!\times\!10^7$" + "\n(det)"]
    x = np.arange(len(keys))
    def get_ratio(k, m):
        den = ml[k]["snr_tdi_smooth_oracle"]
        if m == "str70":
            return ml[k]["snr_strain_crop70"] / 260.0
        return ml[k][m]["snr"] / den

    ax.plot(x, [get_ratio(k, "str70") for k in keys], "k--o", ms=5, lw=1.2, label="Strain crop (+70 s) / 260")
    ax.plot(x, [get_ratio(k, "crop_AE") for k in keys], color="#8c564b", marker="v", ms=5, lw=1.3, label="Crop AE (no T)")
    ax.plot(x, [get_ratio(k, "crop_AET") for k in keys], color="#7f7f7f", marker="s", ms=5.5, lw=1.5, label="Crop AET (exact horizon)")
    ax.plot(x, [get_ratio(k, "tdi_proj_post") for k in keys], color="#1f77b4", marker="^", ms=6, lw=1.6, label=r"$\mathtt{tdi\_proj\_post}$ (0 pre-RD data)")
    ax.plot(x, [get_ratio(k, "tdi_pin_raw") for k in keys], color="#2ca02c", marker="D", ms=5.5, lw=1.8, label=r"$\mathtt{tdi\_pin\_raw}$ (0 smoothness)")
    ax.plot(x, [get_ratio(k, "gp_rbf_k-1") for k in keys], color="#d62728", marker="o", ms=5.5, lw=1.8, ls="-.", label=r"$\mathtt{joint\_gp}$ (RBF, $k\!=\!-1$)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Retained SNR / Oracle TDI-2.0 SNR")
    ax.set_title(r"Retained Early Post-Merger SNR Across MBHB Masses")
    ax.legend(loc="lower right", frameon=True, framealpha=0.9, ncol=1)
    fig.savefig(os.path.join(FIG_DIR, "fig1_tdi_echo_and_snr.png"))
    plt.close(fig)

    # -------- Fig 2: Exact P-P plots (N_mc = 200) --------
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1), sharey=True)
    panel_cfg = [
        ("crop_AET", r"Baseline: $\mathtt{crop\_AET}$ ($N=200$)"),
        ("tdi_pin_raw", r"$\mathtt{tdi\_pin\_raw}$ ($N=200$, exact 0-bias)"),
        ("gp_rbf_k-1", r"$\mathtt{joint\_gp}$ RBF $k=-1$ ($N=200$, EB)"),
    ]
    colors = {"f": "#1f77b4", "tau": "#d62728", "Ap": "#2ca02c", "phip": "#9467bd"}
    pnames = {"f": r"$f_{220}$", "tau": r"$\tau_{220}$", "Ap": r"$A_+$", "phip": r"$\phi_+$"}
    grid = np.linspace(0, 1, 200)
    # 95% and 68% KS bands for N=200
    n_mc = 200
    b95 = 1.36 / np.sqrt(n_mc)
    b68 = 0.99 / np.sqrt(n_mc)
    for ax, (mk, title) in zip(axes, panel_cfg):
        ax.fill_between(grid, np.clip(grid - b95, 0, 1), np.clip(grid + b95, 0, 1), color="0.88", label="95% KS band")
        ax.fill_between(grid, np.clip(grid - b68, 0, 1), np.clip(grid + b68, 0, 1), color="0.78", label="68% KS band")
        ax.plot([0, 1], [0, 1], "k--", lw=1.0)
        for pk in ("f", "tau", "Ap", "phip"):
            qs = np.sort(arr[f"pp_{mk}_{pk}"])
            cdf = np.arange(1, len(qs) + 1) / len(qs)
            ksp = res["exp4"]["pp_results"][mk]["metrics"][pk]["ks_p"]
            ax.step(qs, cdf, where="post", color=colors[pk], lw=1.5, label=f"{pnames[pk]} ($p={ksp:.2f}$)")
        ax.set_title(title)
        ax.set_xlabel("Credible quantile")
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.legend(loc="upper left", frameon=True, framealpha=0.9)
    axes[0].set_ylabel("Empirical CDF")
    fig.savefig(os.path.join(FIG_DIR, "fig2_pp_calibration.png"))
    plt.close(fig)

    # -------- Fig 3: Waveform family bias & C^k continuity ablation --------
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.4))
    ax = axes[0]
    fams = ["pn_imr", "bob_imr", "adversarial_burst"]
    flabs = ["PN-IMR\n(matched)", "BOB-IMR\n(mismatched)", "Adversarial\nburst"]
    methods = [
        ("naive_zero_pad", "naive zero-pad", "0.25", "X"),
        ("imr_mismatched", "IMR (mismatched)", "#8c564b", "v"),
        ("imr_plus_gp", "IMR + GP resid", "#e377c2", "P"),
        ("tdi_proj_post", r"$\mathtt{tdi\_proj\_post}$", "#1f77b4", "^"),
        ("tdi_pin_raw", r"$\mathtt{tdi\_pin\_raw}$", "#2ca02c", "D"),
        ("gp_rbf_k-1", r"GP RBF ($k\!=\!-1$)", "#d62728", "o"),
        ("gp_m72_k2", r"GP M72 ($k\!=\!2$)", "#ff7f0e", "s"),
        ("wavelet_td_N60", "Wavelet TD (60)", "#17becf", "<"),
        ("wavelet_fd_N60", "Wavelet FD (60)", "#9467bd", ">"),
    ]
    w_bar = 0.085
    xc = np.arange(len(fams))
    for idx, (m, mlb, col, mk) in enumerate(methods):
        vals = [max(1e-3, max(res["exp3"][f][m]["bias_f_sig"], res["exp3"][f][m]["bias_tau_sig"])) for f in fams]
        ax.scatter(xc + (idx - 4) * w_bar, vals, color=col, marker=mk, s=42, label=mlb, zorder=3)
    ax.axhline(1.0, color="k", ls=":", lw=1.0, label=r"$1\sigma$ threshold")
    ax.set_yscale("log")
    ax.set_ylim(5e-4, 4e2)
    ax.set_xticks(xc); ax.set_xticklabels(flabs)
    ax.set_ylabel(r"Max zero-noise bias $\max(|\Delta f|/\sigma_f, |\Delta\tau|/\sigma_\tau)$")
    ax.set_title("Bias Across Pre-Ringdown Waveform Families")
    ax.legend(loc="upper left", fontsize=7.0, ncol=2, frameon=True, framealpha=0.92)

    ax = axes[1]
    conts = ["none", "C0", "C1", "C2", "C3", "Cinf"]
    cx = np.arange(len(conts))
    ax.plot(cx, [max(1e-3, max(res["exp5"][c]["tdi_pin_raw"]["bias_f_sig"], res["exp5"][c]["tdi_pin_raw"]["bias_tau_sig"])) for c in conts],
            color="#2ca02c", marker="D", lw=1.7, label=r"$\mathtt{tdi\_pin\_raw}$ bias ($\sigma$)")
    ax.plot(cx, [max(1e-3, max(res["exp5"][c]["gp_m72_k-1"]["bias_f_sig"], res["exp5"][c]["gp_m72_k-1"]["bias_tau_sig"])) for c in conts],
            color="#d62728", marker="o", lw=1.6, label=r"GP M72 ($k\!=\!-1$) bias ($\sigma$)")
    ax.plot(cx, [max(1e-3, max(res["exp5"][c]["gp_m72_k2"]["bias_f_sig"], res["exp5"][c]["gp_m72_k2"]["bias_tau_sig"])) for c in conts],
            color="#ff7f0e", marker="s", lw=1.5, ls="--", label=r"GP M72 ($k\!=\!2$) bias ($\sigma$)")
    ax.plot(cx, [max(1e-3, max(res["exp5"][c]["wavelet_fd_N60"]["bias_f_sig"], res["exp5"][c]["wavelet_fd_N60"]["bias_tau_sig"])) for c in conts],
            color="#9467bd", marker=">", lw=1.5, ls="-.", label=r"Wavelet FD bias ($\sigma$)")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_ylim(5e-4, 5e2)
    ax.set_xticks(cx); ax.set_xticklabels([r"jump", r"$C^0$", r"$C^1$", r"$C^2$", r"$C^3$", r"$C^\infty$"])
    ax.set_ylabel(r"Max zero-noise bias ($\sigma$)")
    ax.set_title(r"Smoothness Ablation at $t_{\rm start}$ (TDI-2.0)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)
    fig.savefig(os.path.join(FIG_DIR, "fig3_waveform_family_and_smoothness.png"))
    plt.close(fig)

    # -------- Fig 4: Overtones, 4-mode precision, and realistic imperfections --------
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.3))
    ax = axes[0]
    ts_keys = ["t_start_0M", "t_start_5M", "t_start_10M"]
    tx = np.arange(len(ts_keys))
    w = 0.20
    for i, (m, lb, col) in enumerate([
        ("crop_AET", "Crop AET", "#7f7f7f"),
        ("tdi_proj_post", r"$\mathtt{tdi\_proj\_post}$", "#1f77b4"),
        ("tdi_pin_raw", r"$\mathtt{tdi\_pin\_raw}$", "#2ca02c"),
        ("gp_rbf_k-1", r"GP RBF ($k\!=\!-1$)", "#d62728"),
    ]):
        vals = [res["exp6"]["overtone_220+221"][tk][m]["lnB_220_to_220+221"] for tk in ts_keys]
        ax.bar(tx + (i - 1.5) * w, vals, width=w, color=col, label=lb, alpha=0.9)
    ax.set_xticks(tx); ax.set_xticklabels([r"$t_{\rm start}=0M$", r"$t_{\rm start}=5M$", r"$t_{\rm start}=10M$"])
    ax.set_ylabel(r"$\ln \mathcal{B}_{220}^{220+221}$ (amplitude-marginalized)")
    ax.set_title(r"Overtone $(2,2,1)$ Evidence ($M_{\rm det}=3\!\times\!10^5\,M_\odot$)")
    ax.set_yscale("symlog", linthresh=5.0)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    ax = axes[1]
    cases = ["orbiting_unequal_noise", "drifting_extreme", "nonstat_burst", "gap_post_15_25s", "gap_pre_and_post"]
    clabs = ["Orbiting +\nuneq. noise", "Drifting\nextreme", "Nonstat.\n4x burst", "10 s gap\n(post)", "2x10 s gap\n(pre+post)"]
    cx = np.arange(len(cases))
    w = 0.26
    ax.bar(cx - w, [res["exp7"][c]["crop_AET"]["snr"] for c in cases], width=w, color="#7f7f7f", label="Crop AET")
    ax.bar(cx, [res["exp7"][c]["tdi_pin_raw"]["snr"] for c in cases], width=w, color="#2ca02c", label=r"$\mathtt{tdi\_pin\_raw}$")
    ax.bar(cx + w, [res["exp7"][c]["gp_rbf_k-1"]["snr"] for c in cases], width=w, color="#d62728", label=r"GP RBF ($k\!=\!-1$)")
    ax.set_xticks(cx); ax.set_xticklabels(clabs, fontsize=8.0)
    ax.set_ylabel("Retained SNR")
    ax.set_title("Robustness: Orbiting, Nonstationarity & Data Gaps")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)
    fig.savefig(os.path.join(FIG_DIR, "fig4_overtone_and_imperfections.png"))
    plt.close(fig)

    # -------- Fig 5: Convergence (T_pre, SVD spectrum, basis K, dt) --------
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 3.9))
    ax = axes[0]
    tp_keys = ["0", "40", "80", "100", "160", "240"]
    tps = [int(k) for k in tp_keys]
    ax.plot(tps, [res["exp8"]["T_pre_convergence"][k]["tdi_pin_raw"]["snr"] for k in tp_keys],
            "o-", color="#2ca02c", lw=1.6, label=r"$\mathtt{tdi\_pin\_raw}$")
    ax.plot(tps, [res["exp8"]["T_pre_convergence"][k]["gp_rbf_k-1"]["snr"] for k in tp_keys],
            "s--", color="#d62728", lw=1.6, label=r"GP RBF ($k\!=\!-1$)")
    ax.axhline(res["exp1"]["snr_crop_unequal"]["AET"], color="0.45", ls=":", label="Crop AET")
    ax.set_xlabel(r"Pre-ringdown window $T_{\rm pre}$ [s]")
    ax.set_ylabel("Retained SNR")
    ax.set_title(r"Convergence vs $T_{\rm pre}$")
    ax.legend(loc="lower right", frameon=True, framealpha=0.9)

    ax = axes[1]
    sp = arr["svd_proj_post"]
    se = arr["svd_pin_raw"]
    ax.semilogy(np.arange(1, len(sp) + 1), sp, color="#1f77b4", lw=1.6, label=rf"$\mathtt{{tdi\_proj\_post}}$ (rank {res['exp1']['rank_proj_post']})")
    ax.semilogy(np.arange(1, len(se) + 1), se, color="#2ca02c", lw=1.6, label=rf"$\mathtt{{tdi\_pin\_raw}}$ (rank {res['exp1']['rank_pin_raw']})")
    ax.axhline(1e-10, color="k", ls=":", lw=1.0, label="SVD cutoff $10^{-10}$")
    ax.set_xlabel("Singular value index")
    ax.set_ylabel(r"$s_i / s_1$ of $C^{-1/2} M_{\rm pre}$")
    ax.set_title("Pre-Ringdown TDI Subspace Spectrum")
    ax.set_ylim(1e-16, 2)
    ax.legend(loc="lower left", frameon=True, framealpha=0.9)

    ax = axes[2]
    bs = res["exp8"]["bspline_convergence"]
    bk = sorted(bs.keys(), key=lambda s: int(s.split("=")[1]))
    bkv = [int(s.split("=")[1]) for s in bk]
    wv = res["exp8"]["wavelet_convergence"]
    wk = sorted(wv.keys(), key=lambda s: int(s.split("=")[1]))
    wkv = [int(s.split("=")[1]) for s in wk]
    ax.semilogy(bkv, [max(1e-3, max(bs[k]["bias_f_sig"], bs[k]["bias_tau_sig"])) for k in bk], "o-", color="#ff7f0e", lw=1.6, label="B-spline (deg 5)")
    ax.semilogy(wkv, [max(1e-3, max(wv[k]["bias_f_sig"], wv[k]["bias_tau_sig"])) for k in wk], "s--", color="#17becf", lw=1.6, label="Sine-Gaussian wavelets")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel("Pre-ringdown basis size $K$ (per pol.)")
    ax.set_ylabel(r"Max zero-noise bias ($\sigma$)")
    ax.set_title("Basis-Size Convergence")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)
    fig.savefig(os.path.join(FIG_DIR, "fig5_convergence.png"))
    plt.close(fig)
    print(f"Saved 5 figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
