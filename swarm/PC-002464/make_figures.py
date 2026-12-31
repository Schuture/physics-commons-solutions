#!/usr/bin/env python3
"""
Generate publication-quality summary figures for PC-002464 directly from
data/*.json (zero recomputation required).

Usage (from submission directory):
  python3 make_figures.py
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
    "legend.fontsize": 8.3,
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
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))

    # Panel (a): Frequency-domain H^1 sensitivity S0, S1 vs spin a/M (uniform g0 = 2.0M)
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
    ax.set_title("(a) Kerr QNM $H^1$ Sensitivity ($g_0=2M$; solid $n=0$, dashed $n=1$)")
    ax.set_xlim(-0.03, 0.98)
    ax.set_ylim(2e-3, 1.5e2)
    ax.legend(loc="lower left", fontsize=7.5, frameon=True, framealpha=0.92)

    # Panel (b): Teukolsky Long-Range Amplification Trap
    ax = axes[1]
    trap = exp3["teukolsky_amplification_trap"]
    rB = np.array([t["rB"] for t in trap])
    m_sn = np.array([t["M_unitary_SN"] for t in trap])
    m_tk = np.array([t["M_naive_Teukolsky"] for t in trap])
    ratios = np.array([t["inflation_ratio"] for t in trap])
    ax.loglog(rB, m_tk, "C3-s", lw=2.0, ms=6.5, label="Naive raw Teukolsky $s=-2$ ($\\delta V$ in $c_0$)")
    ax.loglog(rB, m_sn, "C0-o", lw=2.0, ms=6.5, label="Short-range Sasaki–Nakamura ($g_0=2M$)")
    ax.loglog(rB, m_tk[0] * (rB / rB[0]) ** 4, "k:", lw=1.3, label="Peeling scaling $\\propto r_B^4$")
    for x_i, y_i, rat in zip(rB, m_tk, ratios):
        lbl_r = f"{rat/1e6:.1f}M$\\times$" if rat >= 1e6 else (f"{rat/1e3:.0f}k$\\times$" if rat >= 1e4 else f"{rat:.0f}$\\times$")
        dx = -14 if x_i >= 19.0 else 0
        ax.annotate(lbl_r, (x_i, y_i), textcoords="offset points", xytext=(dx, 8), ha="center", fontsize=8.5, color="C3")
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
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.6))
    blocks = exp45["spins"]
    spins = [b["a_spin"] for b in blocks]

    def get_series(label, fn):
        vals = []
        for b in blocks:
            c = [x for x in b["cases"] if x["label"] == label][0]
            vals.append(fn(c))
        return vals

    # Panel (a): Peak-referenced, spin+mass refitted LISA SNR_crit (D=10) on same footing as detector ranges
    ax = axes[0]
    curves = [
        ("A_halo_C0.05", "Halo $\\mathcal{C}=0.05$ ($[10,110]M$, free-$a$)", "C0", "o", "-", "SNR_D10_free_a_10_110_peak"),
        ("A_halo_C0.05", "Halo $\\mathcal{C}=0.05$ ($[30,110]M$, free-$a$)", "C0", "x", "--", "SNR_D10_post_free_a_30_110_peak"),
        ("A_halo_C0.10", "Halo $\\mathcal{C}=0.10$ ($[10,110]M$, free-$a$)", "C4", "s", "-", "SNR_D10_free_a_10_110_peak"),
        ("B1_sph_rB15_e1e-3", "Sph. bump $r_B=15M,\\,\\epsilon=10^{-3}$ ($[10,110]M$)", "C3", "^", "-", "SNR_D10_free_a_10_110_peak"),
        ("B1_sph_rB15_e1e-2", "Sph. bump $r_B=15M,\\,\\epsilon=10^{-2}$ ($[10,110]M$)", "C3", "v", "--", "SNR_D10_free_a_10_110_peak"),
        ("B2_eq_rB15_e1e-3", "Eq. bump $r_B=15M,\\,\\epsilon=10^{-3}$ ($[10,110]M$)", "C1", "d", "-", "SNR_D10_free_a_10_110_peak"),
        ("C_osc_k10_e1e-2", "High-$k$ osc $k=10,\\,\\epsilon=10^{-2}$ ($[10,110]M$)", "C2", "P", "-", "SNR_D10_free_a_10_110_peak"),
    ]
    for lbl, name, col, mk, ls, key in curves:
        ys = get_series(lbl, lambda c, k=key: c["faithfulness"]["lisa"][k])
        ax.semilogy(spins, ys, color=col, marker=mk, ls=ls, lw=1.8, ms=5.5, label=name)
    ax.axhspan(10, 50, color="gray", alpha=0.18, label="LIGO A+ (10–50)")
    ax.axhspan(50, 1000, color="C9", alpha=0.10, label="ET-D (50–$10^3$)")
    ax.axhspan(100, 10000, color="C8", alpha=0.10, label="LISA ($10^2$–$10^4$)")
    ax.set_xlabel("Dimensionless Kerr spin $a/M$")
    ax.set_ylabel("Peak-referenced LISA $\\mathrm{SNR}_{\\mathrm{crit,peak}}$ ($D=10$, signed free-$a_f$)")
    ax.set_title("(a) Spin Dependence on Peak-Referenced Total Ringdown Footing")
    ax.set_ylim(2.5, 3.5e6)
    ax.set_xlim(-0.03, 0.98)
    ax.legend(loc="lower right", fontsize=6.1, ncol=2, frameon=True, framealpha=0.94)

    # Panel (b): Start-time u_0 scan comparing Peak-Referenced (solid) vs Window (dotted) SNR_crit!
    ax = axes[1]
    b07 = [b for b in blocks if abs(b["a_spin"] - 0.7) < 1e-6][0]
    b09 = [b for b in blocks if abs(b["a_spin"] - 0.9) < 1e-6][0]
    plot_items = [
        (b07, "B1_sph_rB15_e1e-3", "$a=0.7$ Sph. bump ($\\epsilon=10^{-3}$)", "C3", "o"),
        (b07, "B1_sph_rB15_e1e-2", "$a=0.7$ Sph. bump ($\\epsilon=10^{-2}$)", "C3", "s"),
        (b07, "A_halo_C0.05", "$a=0.7$ Halo ($\\mathcal{C}=0.05$)", "C0", "D"),
        (b09, "A_halo_C0.05", "$a=0.9$ Halo ($\\mathcal{C}=0.05$)", "C4", "v"),
    ]
    for blk, lbl, name, col, mk in plot_items:
        c = [x for x in blk["cases"] if x["label"] == lbl][0]
        scan = c["u0_scan"]
        u0s = [s["u0"] for s in scan]
        snrs_pk = [s["SNR_D10_free_a_peak"] for s in scan]
        snrs_win = [s["SNR_D10_free_a_win"] for s in scan]
        ax.semilogy(u0s, snrs_pk, color=col, marker=mk, ls="-", lw=1.9, ms=5.5, label=f"{name} (peak)")
        ax.semilogy(u0s, snrs_win, color=col, marker=mk, ls=":", lw=1.2, ms=4.0, alpha=0.7)
    ax.axvline(30.0, color="k", ls="--", lw=1.1, alpha=0.7, label="Causal echo $u \\approx 2 r_B = 30M$")
    ax.set_xlabel("Ringdown fit start time $u_0 / M$ (after peak strain)")
    ax.set_ylabel("LISA $\\mathrm{SNR}_{\\mathrm{crit}}$ ($D=10$, free-$M_f,a_f$)")
    ax.set_title("(b) Start-Time $u_0$ Scan (solid: peak-ref., dotted: window)")
    ax.legend(loc="upper left", fontsize=7.4, frameon=True, framealpha=0.92)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig2_observational_spin_tradeoff.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"  [saved] {out}")


def make_fig3(exp2, exp6):
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))

    # Panel (a): Nonspinning a=0 Spieksma et al. benchmark (MH = 1.0, exact RW g0=0)
    ax = axes[0]
    sp = [r for r in exp2["spieksma_a0_halo_scan"] if abs(r["MH"] - 1.0) < 1e-6]
    Cs = np.array([r["C"] for r in sp])
    s_un_pk = np.array([r["snr_D10_unredshifted_peak"] for r in sp])
    s_re_pk = np.array([r["snr_D10_redshifted_peak"] for r in sp])
    s_un_win = np.array([r["snr_D10_unredshifted_win"] for r in sp])
    ax.loglog(Cs, s_un_pk, "C3-s", lw=2.0, ms=6.2, label="Unredshifted, peak-ref. ($M_f$ fixed)")
    ax.loglog(Cs, s_un_win, "C3:s", lw=1.3, ms=4.5, alpha=0.7, label="Unredshifted, window $[10,95]M$")
    ax.loglog(Cs, s_re_pk, "C0-o", lw=2.0, ms=6.2, label="After vacuum mass redshift, peak-ref.")
    pref = float(np.median(Cs * s_un_pk))
    ax.loglog(Cs, pref / Cs, "k--", lw=1.2, label=f"Scaling ${pref:.1f}/\\mathcal{{C}}$ (Spieksma et al. $\\propto 1/\\mathcal{{C}}$)")
    ax.set_xlabel("Halo compactness $\\mathcal{C} = M_H / a_H$ ($a=0,\\;M_H=M$)")
    ax.set_ylabel("LISA $\\mathrm{SNR}_{\\mathrm{crit}}$ ($D=10$)")
    ax.set_title("(a) $a=0$ Hernquist Benchmark vs. Spieksma et al. (2025)")
    ax.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel (b): Multi-axis Convergence (SDIRK3 dt^3 + SN TD relative error vs beyond-production)
    ax = axes[1]
    sd = exp6["sdirk3_dt"]
    dts = np.array([r["dt_M"] for r in sd])
    errs = np.array([r["rel_L2_err_vs_expm"] for r in sd])
    ax.loglog(dts, errs, "C0-o", lw=2.0, ms=6.5, label="2+1D SDIRK3 $L^2$ error vs. exact $\\mathrm{expm}$")
    ax.loglog(dts, errs[0] * (dts / dts[0]) ** 3, "k:", lw=1.4, label="Exact 3rd-order slope $\\propto \\Delta t^3$")

    td = exp6["sn_timedomain_obs"]
    for a_t, lbl, name, col, mk, key in [
        (0.0, "B1_sph_rB15_e1e-3", "SN TD $\\mathcal{M}_{\\mathrm{free-}a}$ ($a=0$ Bump $\\epsilon=10^{-3}$)", "C1", "v", "M_lisa_free_a_10_110"),
        (0.7, "A_halo_C0.05", "SN TD $\\mathcal{M}_{\\mathrm{fix}}$ ($a=0.7$ Halo $\\mathcal{C}=0.05$)", "C2", "s", "M_lisa_fix"),
        (0.9, "A_halo_C0.05", "SN TD $\\mathcal{M}_{\\mathrm{str}}$ ($a=0.9$ Halo $\\mathcal{C}=0.05$)", "C4", "D", "M_lisa_stretch"),
        (0.7, "B1_sph_rB15_e1e-2", "SN TD $\\mathcal{M}_{\\mathrm{free-}a}$ ($a=0.7$ Bump $\\epsilon=10^{-2}$)", "C3", "^", "M_lisa_free_a_10_110"),
    ]:
        sub = [r for r in td if r["label"] == lbl and abs(r["a_spin"] - a_t) < 1e-6]
        ref_val = sub[-1][key]
        du_vals = [r["du_M"] for r in sub[:-1]]
        rel_e = [max(abs(r[key] - ref_val) / max(ref_val, 1e-16), 1e-12) for r in sub[:-1]]
        ax.loglog(du_vals, rel_e, color=col, marker=mk, ls="--", lw=1.8, ms=6.0, label=name)

    ax.set_xlabel("Time step $\\Delta t / M$ or FFT grid spacing $\\Delta u / M$")
    ax.set_ylabel("Relative error vs. exact / beyond-production")
    ax.set_title("(b) Temporal & Time-Domain Convergence (Beyond Production)")
    ax.set_ylim(2e-7, 5e-1)
    ax.legend(loc="upper left", fontsize=7.5, frameon=True, framealpha=0.92)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig3_benchmarks_and_convergence.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"  [saved] {out}")


def make_fig4(exp45):
    """Dedicated revision figure: Spin-refit & peak-referencing breakdown + g_0-sensitivity audit."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    blocks = exp45["spins"]
    spins = [b["a_spin"] for b in blocks]

    # Panel (a): Halo C=0.05 [30,110]M: fix-a win -> free-a win -> free-a peak (+ legacy sn_direct free-a win/peak)
    ax = axes[0]
    fix_w, free_w, free_pk = [], [], []
    for b in blocks:
        c = [x for x in b["cases"] if x["label"] == "A_halo_C0.05"][0]["faithfulness"]["lisa"]
        fix_w.append(c["SNR_D10_post_30_110_win"])
        free_w.append(c["SNR_D10_post_free_a_30_110_win"])
        free_pk.append(c["SNR_D10_post_free_a_30_110_peak"])
    ax.semilogy(spins, fix_w, "C0:s", lw=1.6, ms=5.5, label="Teuk. src ($g_0=2M$): fix-$a$ window")
    ax.semilogy(spins, free_w, "C0--o", lw=1.9, ms=6.0, label="Teuk. src ($g_0=2M$): free-$a$ window")
    ax.semilogy(spins, free_pk, "C0-o", lw=2.3, ms=6.5, label="Teuk. src ($g_0=2M$): free-$a$ peak-ref.")

    # Legacy piecewise + sn_direct cross-check (pick default g0 at each spin: 0 for a<=0.6, 2a for a>0.6)
    leg = exp45["legacy_piecewise_crosscheck"]
    leg_def = [r for r in leg if not (abs(r["a_spin"] - 0.7) < 1e-6 and abs(r["g0_val"]) < 1e-6)]
    leg_a = [r["a_spin"] for r in leg_def]
    leg_fw = [r["SNR10_free_a_30_110_win"] for r in leg_def]
    leg_fp = [r["SNR10_free_a_30_110_peak"] for r in leg_def]
    ax.semilogy(leg_a, leg_fw, "C3--^", lw=1.5, ms=5.2, label="Legacy SN src (0/$2a$): free-$a$ window")
    ax.semilogy(leg_a, leg_fp, "C3-^", lw=1.9, ms=5.8, label="Legacy SN src (0/$2a$): free-$a$ peak-ref.")
    ax.axhspan(100, 10000, color="C8", alpha=0.12, label="LISA total ringdown ($10^2$–$10^4$)")
    ax.set_xlabel("Dimensionless Kerr spin $a/M$")
    ax.set_ylabel("LISA $\\mathrm{SNR}_{\\mathrm{crit}}$ ($D=10$, Halo $\\mathcal{C}=0.05$, $[30,110]M$)")
    ax.set_title("(a) Loss of Monotonicity under Spin Refitting & Peak Referencing")
    ax.set_xlim(-0.03, 0.98)
    ax.legend(loc="lower right", fontsize=7.2, frameon=True, framealpha=0.92)

    # Panel (b): Explicit g_0-sensitivity audit across g_0 in {0, 2a, 2.0M, 3.0M} (Teukolsky source, free-a peak)
    ax = axes[1]
    audit = exp45["g0_sensitivity_audit"]
    for lbl, base_name, col, ls_base, key in [
        ("A_halo_C0.05", "Halo $\\mathcal{C}=0.05$ ($[30,110]M$)", "C0", "-", "SNR10_free_a_30_110_peak"),
        ("B1_sph_rB15_e1e-3", "Bump $r_B=15M,\\,\\epsilon=10^{-3}$ ($[10,110]M$)", "C3", "-", "SNR10_free_a_10_110_peak"),
        ("C_osc_k10_e1e-2", "High-$k$ osc $k=10$ ($[10,110]M$)", "C2", "-", "SNR10_free_a_10_110_peak"),
    ]:
        # Plot g0=2.0 (solid), g0=3.0 (dashed), g0=0 (a<=0.7, markers), g0=2a (a>=0.7, stars)
        for g_lbl, mk, ls, lw, alpha in [
            ("g0_2.0", "o", "-", 2.0, 1.0),
            ("g0_3.0", "s", "--", 1.3, 0.8),
            ("g0_0", "x", ":", 1.3, 0.85),
            ("g0_2a", "^", "-.", 1.2, 0.8),
        ]:
            sub = sorted([r for r in audit if r["label"] == lbl and r["g0_label"] == g_lbl], key=lambda x: x["a_spin"])
            if not sub:
                continue
            xs = [r["a_spin"] for r in sub]
            ys = [r[key] for r in sub]
            tag = f"{base_name}" if g_lbl == "g0_2.0" else None
            ax.semilogy(xs, ys, color=col, marker=mk, ls=ls, lw=lw, ms=5.0, alpha=alpha, label=tag)
    # Add dummy legend entries for gauge styles
    ax.plot([], [], "k-o", lw=1.8, ms=4.5, label="$g_0=2.0M$ (default)")
    ax.plot([], [], "k--s", lw=1.2, ms=4.2, label="$g_0=3.0M$")
    ax.plot([], [], "k:x", lw=1.2, ms=4.8, label="$g_0=0$ ($a\\leq 0.7$)")
    ax.plot([], [], "k-.^", lw=1.2, ms=4.2, label="$g_0=2a$ ($a\\geq 0.7$)")
    ax.set_xlabel("Dimensionless Kerr spin $a/M$")
    ax.set_ylabel("Peak-referenced LISA $\\mathrm{SNR}_{\\mathrm{crit,peak}}$ ($D=10$, free-$a$)")
    ax.set_title("(b) $g_0$-Dependence Audit ($g_0$-Invariant Teukolsky Source)")
    ax.set_xlim(-0.03, 0.98)
    ax.set_ylim(4e2, 2.5e6)
    ax.legend(loc="upper left", fontsize=6.8, ncol=2, frameon=True, framealpha=0.94)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig4_spin_refit_and_g0_audit.png")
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
    make_fig4(exp45)
    print("All 4 figures generated cleanly.")


if __name__ == "__main__":
    main()
