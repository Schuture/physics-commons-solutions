#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-011975 from data/exp{A,B,C,D}.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FIGS = HERE / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def plot_expA():
    f = DATA / "expA.json"
    if not f.exists():
        return
    d = json.loads(f.read_text())

    # Fig 1: Masking ratio vs merger-time separation & cross-source relocation bar chart
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    reg = d["fisher_overlap_regimes"]
    dtcs = np.array([max(1.0, r["dtc_s"]) for r in reg])  # plot 0s at 1s with label
    ax = axes[0]
    for tk, lbl, mk in [
        ("dphi_m2", r"$\delta\varphi_{-2}$ ($-1$PN)", "o-"),
        ("dphi_0", r"$\delta\varphi_{0}$ ($0$PN)", "s-"),
        ("dphi_2", r"$\delta\varphi_{2}$ ($1$PN)", "^-"),
        ("df_220", r"$\delta f_{220}$ (ringdown)", "D-"),
        ("dtau_220", r"$\delta\tau_{220}$ (damping)", "v-"),
    ]:
        vals = [r[tk]["R"] for r in reg]
        ax.semilogx(dtcs, vals, mk, label=lbl, lw=1.6, ms=5.5)
    vals_w = [r["rd_2param"]["sqrt_w_min"] for r in reg]
    ax.semilogx(dtcs, vals_w, "k--", label=r"2-param RD $\sqrt{w_{\min}}$", lw=1.5)
    ax.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"Merger-time separation $\Delta t_c$ [s] ($\Delta t_c=0$ shown at $1$)")
    ax.set_ylabel(r"Masking ratio $\mathcal{R}$")
    ax.set_title("LISA TDI-1.5 (A,E,T) Masking Ratio (2 MBHBs)")
    ax.set_ylim(0.65, 1.03)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", frameon=True)

    # Panel B: Cross-source relocation
    ax = axes[1]
    rel = d["relocation_tests"]
    labels = [f"{r['tgr_param']}\n({r['mbhb1_inj_sigma']:.0f}$\\sigma$)" for r in rel]
    x = np.arange(len(labels))
    w = 0.36
    z_pp = [abs(r["pp_mbhb2_z_spurious"]) for r in rel]
    z_j = [abs(r["joint_gr1_tgr2_z_spurious"]) for r in rel]
    ax.bar(x - w/2, z_pp, w, label="Two-step PP on MBHB #2", color="#d62728", alpha=0.88)
    ax.bar(x + w/2, z_j, w, label="Joint (GR1 + TGR2)", color="#1f77b4", alpha=0.88)
    ax.axhline(3.0, color="black", ls="--", lw=1.1, label=r"$3\sigma$ false-positive threshold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel(r"Spurious $|z|$ on GR-true MBHB #2")
    ax.set_title("Cross-Source Relocation of Missed Deviation")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left", frameon=True)

    fig.tight_layout()
    fig.savefig(FIGS / "fig1_masking_and_relocation.png")
    plt.close(fig)


def plot_expB():
    f = DATA / "expB.json"
    if not f.exists():
        return
    d = json.loads(f.read_text())
    cal = d["df220_calibration"]

    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))
    # Panel A: Null P-P plot
    ax = axes[0]
    null = cal["0sig"]
    for key, lbl, col, ls in [
        ("GF", f"GF-TGR (KS p={null['GF']['ks_pval']:.2f})", "#1f77b4", "-"),
        ("PP", f"PP-bestfit (KS p={null['PP']['ks_pval']:.2f})", "#d62728", "--"),
        ("PP_sub2", f"Local S={{2}} (KS p={null['PP_sub2']['ks_pval']:.2f})", "#2ca02c", "-."),
    ]:
        cdfs = np.sort(np.asarray(null[key]["cdfs"]))
        y = np.arange(1, len(cdfs) + 1) / len(cdfs)
        ax.step(cdfs, y, where="post", label=lbl, color=col, ls=ls, lw=1.8)
    ax.plot([0, 1], [0, 1], "k:", lw=1.0)
    ax.set_xlabel("Posterior CDF at true $\\delta f_{220} = 0$")
    ax.set_ylabel("Empirical cumulative fraction")
    ax.set_title(f"Null GR P-P Plot (N={null['n_real']})")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper left")

    # Panel B: 90% Credible-interval coverage vs injected amplitude
    ax = axes[1]
    amps = [float(k.replace("sig", "")) for k in cal]
    order = np.argsort(amps)
    amps_s = [amps[i] for i in order]
    keys_s = [list(cal.keys())[i] for i in order]
    for key, lbl, col, mk in [
        ("GF", "GF-TGR", "#1f77b4", "o-"),
        ("PP", "PP-bestfit ($S=\\emptyset$)", "#d62728", "s--"),
        ("PP_sub2", "Local refit ($S=\\{2\\}$)", "#2ca02c", "^-."),
    ]:
        cov = [cal[k][key]["cov90"] for k in keys_s]
        err = [math.sqrt(max(1e-6, c * (1 - c)) / cal[k]["n_real"]) for k, c in zip(keys_s, cov)]
        ax.errorbar(amps_s, cov, yerr=err, fmt=mk, color=col, lw=1.6, ms=5.5, capsize=3, label=lbl)
    ax.axhline(0.90, color="k", ls=":", lw=1.1, label="Nominal 90%")
    ax.set_xlabel(r"Injected $\delta f_{220} / \sigma_{\mathrm{GF}}$")
    ax.set_ylabel("Empirical 90% CI coverage")
    ax.set_title("Coverage Breakdown Under Missed Deviation")
    ax.set_ylim(-0.04, 1.05)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left")

    # Panel C: Detection power (|z| > 3) vs injected amplitude
    ax = axes[2]
    for key, lbl, col, mk in [
        ("GF", "GF-TGR", "#1f77b4", "o-"),
        ("PP", "PP-bestfit ($S=\\emptyset$)", "#d62728", "s--"),
        ("PP_sub2", "Local refit ($S=\\{2\\}$)", "#2ca02c", "^-."),
    ]:
        det = [cal[k][key]["rate_z_gt_3"] for k in keys_s]
        err = [math.sqrt(max(1e-6, c * (1 - c)) / cal[k]["n_real"]) for k, c in zip(keys_s, det)]
        ax.errorbar(amps_s, det, yerr=err, fmt=mk, color=col, lw=1.6, ms=5.5, capsize=3, label=lbl)
    ax.set_xlabel(r"Injected $\delta f_{220} / \sigma_{\mathrm{GF}}$")
    ax.set_ylabel(r"Detection rate ($|z| > 3$)")
    ax.set_title("Power Loss (False-Negative Rate) vs True Amplitude")
    ax.set_ylim(-0.04, 1.05)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right")

    fig.tight_layout()
    fig.savefig(FIGS / "fig2_calibration_pp_coverage_power.png")
    plt.close(fig)


def plot_expC():
    f = DATA / "expC.json"
    if not f.exists():
        return
    d = json.loads(f.read_text())
    rows = [r for r in d["rows"] if r["K_splines"] == 12 and r["mult_sig"] > 0]

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.3))
    ax = axes[0]
    for tk, mk_base, lbl_tk in [("df_220", "o", r"$\delta f_{220}$"), ("dphi_m2", "s", r"$\delta\varphi_{-2}$")]:
        for td, col in [(2.0, "#d62728"), (5.0, "#ff7f0e"), (10.0, "#1f77b4")]:
            sub = sorted([r for r in rows if r["tgr_param"] == tk and r["T_days"] == td], key=lambda x: x["mult_sig"])
            if not sub:
                continue
            x = [r["psd_ratio_band"] - 1.0 for r in sub]
            y = [r["z_ratio_allS_vs_GF"] for r in sub]
            ls = "-" if tk == "df_220" else "--"
            ax.plot(x, y, marker=mk_base, linestyle=ls, color=col, lw=1.5, ms=5.5,
                    label=f"{lbl_tk}, $T_{{\\rm seg}}={td:.0f}$ d")
    xg = np.linspace(0, 16.0, 300)
    ax.plot(xg, 1.0 / np.sqrt(1.0 + xg), "k:", lw=1.4, label=r"$(1 + \Delta S_{\rm band}/S)^{-1/2}$")
    ax.set_xscale("symlog", linthresh=0.2)
    ax.set_xlabel(r"Measured band-avg PSD inflation $\Delta S_{\rm band}/S$")
    ax.set_ylabel(r"$z_{\mathrm{all}\,S,\ \mathrm{fixed\ PSD}}\ /\ z_{\mathrm{GF}}$")
    ax.set_title("PSD-Induced Significance Loss (Even With All Sources Freed)")
    ax.set_ylim(0.18, 1.08)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", fontsize=7.5, ncol=2)

    ax = axes[1]
    fsup = DATA / "convergence_supplement.json"
    if fsup.exists():
        mc = json.loads(fsup.read_text())["clean_expC_mcmc"]
        title_sfx = "Clean Init at Step-1 MAP"
    else:
        mc = d["mcmc_psd_check"]
        title_sfx = "raw"
    fr = np.array(mc["psd_profile_freqs_mhz"])
    ax.plot(fr, mc["psd_ratio_gr_profile"], color="#d62728", lw=1.8, label="Step-1 GR-only GF PSD")
    ax.plot(fr, mc["psd_ratio_gf_profile"], color="#1f77b4", lw=1.8, ls="--", label="Joint TGR GF PSD")
    ax.axvline(4.35, color="gray", ls=":", lw=1.2, label=r"$f_{220} \approx 4.35$ mHz")
    ax.axhline(1.0, color="k", ls=":", lw=0.9)
    ax.set_xlim(1.0, 10.0)
    ax.set_xlabel("Frequency [mHz]")
    ax.set_ylabel(r"Fitted $S_{AE}(f)\ /\ S_{AE,\mathrm{true}}(f)$")
    ax.set_title(f"Spline PSD Absorption ($M_z=5\\times10^6 M_\\odot$, $T_{{\\rm seg}}=2$ d, $50\\sigma$; {title_sfx})")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right")

    fig.tight_layout()
    fig.savefig(FIGS / "fig3_noise_psd_absorption.png")
    plt.close(fig)


def main():
    plot_expA()
    plot_expB()
    plot_expC()
    print("Generated figures in", FIGS)


if __name__ == "__main__":
    main()
