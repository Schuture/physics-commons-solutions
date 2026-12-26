#!/usr/bin/env python3
"""
Generate publication-quality summary figures for PC-002464 directly from
submission/PC-002464/data/*.json (zero recomputation required).

Usage:
  python3 submission/PC-002464/make_figures.py
"""

import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 150,
})


def load(name):
    with open(os.path.join(DATA_DIR, f"{name}.json")) as f:
        return json.load(f)


def make_fig1(exp1, exp3):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.3))

    # Panel (a): Frequency-domain H^1 sensitivity S0, S1 vs spin a/M
    ax = axes[0]
    rows = exp3["spectral_classification"]
    spins = sorted(set(r["a_spin"] for r in rows))
    styles = [
        ("A_halo_C0.05", "Family A: Halo ($\\mathcal{C}=0.05$)", "C0", "o"),
        ("B1_sph_rB15_e1e-3", "Family B1: Sph. bump ($r_B=15M$)", "C3", "s"),
        ("B2_eq_rB15_e1e-3", "Family B2: Eq. bump ($r_B=15M$)", "C1", "^"),
        ("C_osc_k10_e1e-2", "Family C: High-$k$ osc ($k=10$)", "C2", "D"),
    ]
    for lbl, name, col, mk in styles:
        sub = {r["a_spin"]: r for r in rows if r["label"] == lbl}
        s0 = [sub[a]["S0_H1"] for a in spins]
        s1 = [sub[a]["S1_H1"] for a in spins]
        ax.semilogy(spins, s0, color=col, marker=mk, ls="-", lw=1.8, ms=5.5, label=f"{name} ($n=0$)")
        ax.semilogy(spins, s1, color=col, marker=mk, ls="--", lw=1.3, ms=4.5, alpha=0.8)
    ax.set_xlabel("Dimensionless Kerr spin $a/M$")
    ax.set_ylabel("Sensitivity $\\mathcal{S}_n^{(H^1)} = |\\Delta\\omega_{22n}| / \\|\\delta V\\|_{H^1}$")
    ax.set_title("(a) Kerr QNM $H^1$ Sensitivity (solid: $n=0$, dashed: $n=1$)")
    ax.set_xlim(-0.03, 0.98)
    ax.set_ylim(2e-3, 1.0e2)
    ax.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel (b): Teukolsky Long-Range Amplification Trap
    ax = axes[1]
    trap = exp3["teukolsky_amplification_trap"]
    rB = np.array([t["rB"] for t in trap])
    m_sn = np.array([t["M_unitary_SN"] for t in trap])
    m_tk = np.array([t["M_naive_Teukolsky"] for t in trap])
    ratios = np.array([t["inflation_ratio"] for t in trap])
    ax.loglog(rB, m_tk, "C3-s", lw=2.0, ms=6.5, label="Naive raw Teukolsky $s=-2$ ($\\delta V$ in $c_0$)")
    ax.loglog(rB, m_sn, "C0-o", lw=2.0, ms=6.5, label="Unitary short-range Sasaki–Nakamura")
    # Reference (r_B/5)^4 slope anchored at rB=5 for Teukolsky
    ax.loglog(rB, m_tk[0] * (rB / rB[0]) ** 4, "k:", lw=1.3, label="Peeling scaling $\\propto r_B^4$")
    for x_i, y_i, rat in zip(rB, m_tk, ratios):
        lbl_r = f"{rat/1e6:.1f}M$\\times$" if rat >= 1e6 else (f"{rat/1e3:.0f}k$\\times$" if rat >= 1e4 else f"{rat:.0f}$\\times$")
        ax.annotate(lbl_r, (x_i, y_i), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8.5, color="C3")
    ax.set_xlabel("Bump tortoise radius $r_B / M$ ($a/M=0.7,\\;\\epsilon=10^{-4}$)")
    ax.set_ylabel("Time-domain white-noise mismatch $\\mathcal{M}$")
    ax.set_title("(b) Teukolsky Long-Range Amplification Trap ($R^{\\mathrm{out}}/R^{\\mathrm{in}}\\sim r^4$)")
    ax.set_xticks(rB)
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.legend(loc="lower right", frameon=True, framealpha=0.9)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig1_spectral_instability_and_trap.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"  [saved] {out}")


def make_fig2(exp2, exp45):
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    blocks = exp45["spins"]
    spins = [b["a_spin"] for b in blocks]

    def get_series(label, fn):
        vals = []
        for b in blocks:
            c = [x for x in b["cases"] if x["label"] == label][0]
            vals.append(fn(c))
        return vals

    # Panel (a): Kerr Spin Stabilization Across All Families (LISA Critical SNR, after redshift)
    ax = axes[0]
    curves = [
        ("A_halo_C0.01", "Halo $\\mathcal{C}=0.01$ ($[10,110]M$)", "C0", "o", ":", "SNR_D10_stretch"),
        ("A_halo_C0.05", "Halo $\\mathcal{C}=0.05$ ($[10,110]M$)", "C0", "o", "-", "SNR_D10_stretch"),
        ("A_halo_C0.05", "Halo $\\mathcal{C}=0.05$ ($[30,110]M$ post)", "C0", "x", "--", "SNR_D10_post_30_110"),
        ("A_halo_C0.10", "Halo $\\mathcal{C}=0.10$ ($[10,110]M$)", "C4", "s", "-", "SNR_D10_stretch"),
        ("B1_sph_rB15_e1e-3", "Sph. bump $r_B=15M,\\,\\epsilon=10^{-3}$", "C3", "^", "-", "SNR_D10_stretch"),
        ("B1_sph_rB15_e1e-2", "Sph. bump $r_B=15M,\\,\\epsilon=10^{-2}$", "C3", "v", "--", "SNR_D10_stretch"),
        ("B2_eq_rB15_e1e-3", "Eq. bump $r_B=15M,\\,\\epsilon=10^{-3}$", "C1", "d", "-", "SNR_D10_stretch"),
        ("C_osc_k10_e1e-2", "High-$k$ osc $k=10,\\,\\epsilon=10^{-2}$", "C2", "P", "-", "SNR_D10_stretch"),
    ]
    for lbl, name, col, mk, ls, key in curves:
        ys = get_series(lbl, lambda c, k=key: c["faithfulness"]["lisa"][k])
        ax.semilogy(spins, ys, color=col, marker=mk, ls=ls, lw=1.8, ms=5.5, label=name)
    # Detector SNR horizon bands
    ax.axhspan(10, 50, color="gray", alpha=0.18, label="LIGO A+ ($10\\text{--}50$)")
    ax.axhspan(50, 1000, color="C9", alpha=0.10, label="ET-D ($50\\text{--}10^3$)")
    ax.axhspan(100, 10000, color="C8", alpha=0.10, label="LISA ($10^2\\text{--}10^4$)")
    ax.set_xlabel("Dimensionless Kerr spin $a/M$")
    ax.set_ylabel("LISA $\\mathrm{SNR}_{\\mathrm{crit}}$ ($D=10$, after mass redshift)")
    ax.set_title("(a) Kerr Spin Dependence of Distinguishability Horizon")
    ax.set_ylim(10, 2.5e5)
    ax.set_xlim(-0.03, 0.98)
    ax.legend(loc="lower right", fontsize=6.9, ncol=2, frameon=True, framealpha=0.92)

    # Panel (b): Start-time u_0 causal amplification & Vacuum-Kerr parameter biases
    ax = axes[1]
    b07 = [b for b in blocks if abs(b["a_spin"] - 0.7) < 1e-6][0]
    b09 = [b for b in blocks if abs(b["a_spin"] - 0.9) < 1e-6][0]
    plot_items = [
        (b07, "B1_sph_rB15_e1e-3", "$a=0.7$ Sph. bump ($\\epsilon=10^{-3}$)", "C3", "o", "-"),
        (b07, "B1_sph_rB15_e1e-2", "$a=0.7$ Sph. bump ($\\epsilon=10^{-2}$)", "C3", "s", "--"),
        (b07, "B2_eq_rB15_e1e-3", "$a=0.7$ Eq. bump ($\\epsilon=10^{-3}$)", "C1", "^", "-"),
        (b07, "A_halo_C0.05", "$a=0.7$ Halo ($\\mathcal{C}=0.05$)", "C0", "D", "-"),
        (b09, "A_halo_C0.05", "$a=0.9$ Halo ($\\mathcal{C}=0.05$)", "C4", "v", "-"),
    ]
    for blk, lbl, name, col, mk, ls in plot_items:
        c = [x for x in blk["cases"] if x["label"] == lbl][0]
        scan = c["u0_scan"]
        u0s = [s["u0"] for s in scan]
        snrs = [s["SNR_D10_stretch"] for s in scan]
        ax.semilogy(u0s, snrs, color=col, marker=mk, ls=ls, lw=1.8, ms=5.5, label=name)
    ax.axvline(30.0, color="k", ls=":", lw=1.2, alpha=0.7, label="Causal echo $u \\approx 2 r_B = 30M$")
    ax.set_xlabel("Ringdown fit start time $u_0 / M$ (after peak strain)")
    ax.set_ylabel("LISA $\\mathrm{SNR}_{\\mathrm{crit}}$ ($D=10$, after redshift)")
    ax.set_title("(b) Causal Echo Window Dependence ($[u_0, 120M]$)")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.34), fontsize=7.6, frameon=True, framealpha=0.92)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig2_observational_spin_tradeoff.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"  [saved] {out}")


def make_fig3(exp2, exp6):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.3))

    # Panel (a): Nonspinning a=0 Spieksma et al. benchmark (MH = 1.0)
    ax = axes[0]
    sp = [r for r in exp2["spieksma_a0_halo_scan"] if abs(r["MH"] - 1.0) < 1e-6]
    Cs = np.array([r["C"] for r in sp])
    s_un = np.array([r["snr_D10_unredshifted"] for r in sp])
    s_re = np.array([r["snr_D10_redshifted"] for r in sp])
    ax.loglog(Cs, s_un, "C3-s", lw=2.0, ms=6.5, label="Unredshifted ($M_f$ fixed)")
    ax.loglog(Cs, s_re, "C0-o", lw=2.0, ms=6.5, label="After vacuum mass redshift ($\\alpha_z \\approx Z_h$)")
    ax.loglog(Cs, 1.6 / Cs, "k--", lw=1.3, label="$D=10$ fit $1.6/\\mathcal{C}$ (Spieksma et al. $\\propto 1/\\mathcal{C}$)")
    ax.set_xlabel("Halo compactness $\\mathcal{C} = M_H / a_H$ ($a=0,\\;M_H=M$)")
    ax.set_ylabel("LISA $\\mathrm{SNR}_{\\mathrm{crit}}$ ($D=10$)")
    ax.set_title("(a) $a=0$ Hernquist Benchmark vs. Spieksma et al. (2025)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92)

    # Panel (b): Multi-axis Convergence (2+1D Teukolsky, SN TD, SDIRK3 dt^3)
    ax = axes[1]
    # Plot SDIRK3 dt convergence + SN TD relative error vs beyond-production (76, 3072, 520)
    sd = exp6["sdirk3_dt"]
    dts = np.array([r["dt_M"] for r in sd])
    errs = np.array([r["rel_L2_err_vs_expm"] for r in sd])
    ax.loglog(dts, errs, "C0-o", lw=2.0, ms=6.5, label="2+1D SDIRK3 $L^2$ error vs. exact $\\mathrm{expm}$")
    ax.loglog(dts, errs[0] * (dts / dts[0]) ** 3, "k:", lw=1.4, label="Exact 3rd-order slope $\\propto \\Delta t^3$")

    # Add inset or second curve for 6C SN TD convergence vs du_M (relative to finest Nsig=76)
    td = exp6["sn_timedomain_obs"]
    for a_t, lbl, name, col, mk in [
        (0.7, "A_halo_C0.05", "SN TD $M_{\\mathrm{fix}}$ rel. err ($a=0.7$ Halo $\\mathcal{C}=0.05$)", "C2", "s"),
        (0.9, "A_halo_C0.05", "SN TD $M_{\\mathrm{str}}$ rel. err ($a=0.9$ Halo $\\mathcal{C}=0.05$)", "C4", "D"),
        (0.7, "B1_sph_rB15_e1e-2", "SN TD $M_{\\mathrm{str}}$ rel. err ($a=0.7$ Bump $\\epsilon=10^{-2}$)", "C3", "^"),
    ]:
        sub = [r for r in td if r["label"] == lbl and abs(r["a_spin"] - a_t) < 1e-6]
        use_fix = (a_t == 0.7 and "Halo" in name)
        ref_val = sub[-1]["M_lisa_fix"] if use_fix else sub[-1]["M_lisa_stretch"]
        du_vals = [r["du_M"] for r in sub[:-1]]
        rel_e = [max(abs((r["M_lisa_fix"] if use_fix else r["M_lisa_stretch"]) - ref_val) / ref_val, 1e-12) for r in sub[:-1]]
        ax.loglog(du_vals, rel_e, color=col, marker=mk, ls="--", lw=1.8, ms=6.0, label=name)

    ax.set_xlabel("Time step $\\Delta t / M$ or FFT grid spacing $\\Delta u / M$")
    ax.set_ylabel("Relative error vs. exact / beyond-production")
    ax.set_title("(b) Temporal & Time-Domain Convergence (Beyond Production)")
    ax.set_ylim(2e-7, 5e-1)
    ax.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig3_benchmarks_and_convergence.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"  [saved] {out}")


def main():
    exp1 = load("exp1_vacuum_benchmark")
    exp2 = load("exp2_a0_benchmarks")
    exp3 = load("exp3_spectral_instability")
    exp45 = load("exp45_observational_implications")
    exp6 = load("exp6_convergence")
    make_fig1(exp1, exp3)
    make_fig2(exp2, exp45)
    make_fig3(exp2, exp6)
    print("All figures generated cleanly.")


if __name__ == "__main__":
    main()
