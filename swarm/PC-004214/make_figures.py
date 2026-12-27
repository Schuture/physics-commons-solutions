"""Generate publication-quality diagnostic figures for PC-004214."""

from __future__ import annotations

import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")


def make_fig1():
    b = json.load(open(os.path.join(DATA, "benchmark_lopez2022.json")))
    mr = json.load(open(os.path.join(DATA, "linear_mass_ratio.json")))
    an = json.load(open(os.path.join(DATA, "analytic_asymptotics.json")))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2), constrained_layout=True)

    # (a) Lopez+22 Fig. 2 benchmark
    ax = axes[0]
    Aes = [r["A_e"] for r in b["fig2"]]
    ap = [r["a_PFI"]["gamma_max"] for r in b["fig2"]]
    pp = [r["p_PFI"]["gamma_max"] for r in b["fig2"]]
    lit_ap = [r["lopez2022_a_PFI"] for r in b["fig2"]]
    x = np.arange(len(Aes))
    ax.bar(x - 0.18, ap, 0.34, label="a-PFI (this work)", color="#c0392b")
    ax.bar(x + 0.18, pp, 0.34, label="p-PFI (this work)", color="#2980b9")
    ax.scatter(x - 0.18, lit_ap, marker="o", s=65, facecolor="none", edgecolor="black", lw=1.8, zorder=5, label="López+22 (a-PFI)")
    ax.scatter([0 + 0.18], [0.14], marker="s", s=55, facecolor="none", edgecolor="black", lw=1.8, zorder=5, label="López+22 (p-PFI)")
    ax.set_xticks(x)
    ax.set_xticklabels([f"$A_e={a:.1f}$" for a in Aes])
    ax.set_ylabel(r"$\gamma_{\max} / \Omega_p$")
    ax.set_title(r"(a) López+22 Fig. 2 Benchmark ($\mu=1836$)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")

    # (b) Fig. 3 / App A flip at Ap=0.1, Ae=1.0
    ax = axes[1]
    for mu_s, col, mk in [("1836", "#1f77b4", "o"), ("100", "#ff7f0e", "s"), ("25", "#d62728", "^")]:
        d = b["fig3_dominance"][mu_s]["Ae_1.0"]
        betas = d["betas"]
        diff = [row[0] for row in d["diff_a_minus_p"]]
        ax.plot(betas, diff, marker=mk, color=col, lw=1.8, label=rf"$\mu={mu_s}$")
    ax.axhline(0.0, color="k", ls="--", lw=1.0)
    ax.set_xlabel(r"$\beta_{p\parallel} = \beta_{e\parallel}$")
    ax.set_ylabel(r"$\Delta\gamma_{\max} = \gamma_{\max}(\mathrm{a\text{-}PFI}) - \gamma_{\max}(\mathrm{p\text{-}PFI})$ [$\Omega_p$]")
    ax.set_title(r"(b) a-PFI vs p-PFI Flip ($A_p=0.1, A_e=1.0$)")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    # (c) p -> e back-reaction scaling vs mu
    ax = axes[2]
    mus = [r["mu"] for r in mr["p_to_e_back_reaction"]]
    shifts = [abs(r["shift_pct"]) for r in mr["p_to_e_back_reaction"]]
    norm_dx = [100.0 * r["norm_dXp_over_Xe"] for r in an["high_mu_decoupling"]]
    ax.loglog(mus, shifts, "o-", lw=2.0, color="#8e44ad", label=r"a-EFI $\gamma_{\max}$ shift ($A_p=0.15$ vs $1.0$)")
    ax.loglog(mus, norm_dx, "s--", lw=1.6, color="#16a085", label=r"$\|\Delta \mathbf{X}_p\| / \|\mathbf{X}_e\|$ (at $k d_e\sim 0.9$)")
    # Reference mu^-1.3 slope
    m_ref = np.array([25.0, 1836.0])
    ax.loglog(m_ref, shifts[0] * (m_ref / 25.0) ** (-1.37), ":", color="k", lw=1.2, label=r"$\propto \mu^{-1.37}$")
    ax.set_xlabel(r"Mass ratio $\mu = m_p/m_e$")
    ax.set_ylabel(r"Proton $\to$ electron effect (%)")
    ax.set_title(r"(c) High-$\mu$ Decoupling at a-EFI Scale")
    ax.legend(fontsize=7.8)
    ax.grid(True, which="both", alpha=0.3)

    fig.savefig(os.path.join(BASE, "fig1_lopez_benchmark_and_mu.png"), dpi=160)
    plt.close(fig)


def make_fig2():
    d4 = np.load(os.path.join(DATA, "linear_4d_map.npz"))
    am = json.load(open(os.path.join(DATA, "a_efi_marginal_hires.json")))
    bk = json.load(open(os.path.join(DATA, "linear_bikappa.json")))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2), constrained_layout=True)

    # (a) 4D -> 3D sub-EFI collapse vs Lambda_tot
    ax = axes[0]
    bes, Aes = d4["beta_e"], d4["A_e"]
    BE, AE = np.meshgrid(bes, Aes, indexing="ij")
    Lam_e = 0.5 * BE * (1.0 - AE)
    mask = Lam_e <= 0.62
    colors = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728", "#9467bd"]
    for i, (bp, Ap) in enumerate(d4["p_states"]):
        Lam_p = 0.5 * bp * (1.0 - Ap)
        Lam_tot = Lam_p + Lam_e
        g_pp = d4[f"g_pp_{i}"]
        g_ap = d4[f"g_ap_{i}"]
        ax.scatter(Lam_tot[mask], g_pp[mask], s=26, color=colors[i], alpha=0.85, label=rf"p-PFI ($\beta_p={bp:g}, A_p={Ap:g}$)")
        ax.scatter(Lam_tot[mask], g_ap[mask], s=18, color=colors[i], marker="x", alpha=0.55)
    ax.axvline(1.0, color="k", ls="--", lw=1.0, label=r"Fluid $\Lambda_{\rm tot}=1$")
    ax.set_xlabel(r"Total firehose parameter $\Lambda_{\rm tot} = \Lambda_p + \Lambda_e$")
    ax.set_ylabel(r"$\gamma_{\max} / \Omega_p$")
    ax.set_title(r"(a) Sub-EFI ($\Lambda_e\leq 0.62$) Collapse ($\mu=1836$)")
    ax.set_xlim(0.2, 1.7)
    ax.set_ylim(-0.01, 0.30)
    ax.legend(fontsize=6.8, loc="upper left")
    ax.grid(alpha=0.3)

    # (b) a-EFI marginal threshold curve
    ax = axes[1]
    be = np.array([r["beta_e"] for r in am])
    a18 = np.array([r["Ae_marg_1836_hires"] for r in am])
    a25 = np.array([r["Ae_marg_25_hires"] for r in am])
    afit = np.array([r["Ae_fit_Peters26"] for r in am])
    ax.plot(be, a18, "o-", color="#1f77b4", lw=2.0, label=r"Exact $\mu=1836$ ($\gamma=10^{-3}\Omega_e$)")
    ax.plot(be, a25, "^--", color="#d62728", lw=1.5, label=r"Exact $\mu=25$ ($\gamma=10^{-3}\Omega_e$)")
    ax.plot(be, afit, ":", color="k", lw=1.8, label=r"$1 - 1.29/\beta_{e\parallel}^{0.97}$ (Peters+26 plot)")
    ax.set_xlabel(r"$\beta_{e\parallel}$")
    ax.set_ylabel(r"$A_e^{\rm marg} = T_{e\perp}/T_{e\parallel}$")
    ax.set_title(r"(b) Marginal Oblique a-EFI Threshold")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # (c) Bi-kappa suppression & flip
    ax = axes[2]
    klabs = ["4", "8", "20", "inf"]
    xk = np.arange(len(klabs))
    c0 = bk["cases"][0]["by_kappa"]  # Ae=1.0
    c1 = bk["cases"][1]["by_kappa"]  # Ae=0.4
    ax.plot(xk, [c0[k]["a_PFI"]["gamma_max"] for k in klabs], "o-", color="#d62728", lw=1.8, label=r"a-PFI ($A_e=1.0$)")
    ax.plot(xk, [c0[k]["p_PFI"]["gamma_max"] for k in klabs], "s--", color="#1f77b4", lw=1.8, label=r"p-PFI ($A_e=1.0$)")
    ax.plot(xk, [c1[k]["a_PFI"]["gamma_max"] for k in klabs], "^-", color="#e67e22", lw=1.8, label=r"a-PFI ($A_e=0.4$)")
    ax.plot(xk, [c1[k]["p_PFI"]["gamma_max"] for k in klabs], "d--", color="#2980b9", lw=1.8, label=r"p-PFI ($A_e=0.4$)")
    ax.set_xticks(xk)
    ax.set_xticklabels([r"$\kappa=4$", r"$\kappa=8$", r"$\kappa=20$", r"$\kappa=\infty$"])
    ax.set_ylabel(r"$\gamma_{\max} / \Omega_p$")
    ax.set_title(r"(c) Bi-$\kappa$ Effect ($\beta_p=\beta_e=2.5, A_p=0.1$)")
    ax.legend(fontsize=7.6)
    ax.grid(alpha=0.3)

    fig.savefig(os.path.join(BASE, "fig2_4d_collapse_and_bikappa.png"), dpi=160)
    plt.close(fig)


def make_fig3():
    ql = json.load(open(os.path.join(DATA, "ql_ebm_results.json")))
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.4), constrained_layout=True)

    # (a) Non-expanding Lopez+22 Case 1/2/3 at mu=1836
    ax = axes[0, 0]
    for name, lbl, col, ls in [
        ("L22_c1_pOnly_mu1836", "Case 1 p-only ($A_e=1$)", "#1f77b4", "--"),
        ("L22_c2_joint_mu1836", "Case 2 joint ($A_e=0.4$)", "#d62728", "-"),
        ("L22_c2_uncoup_mu1836", "Case 2 uncoupled-add", "#2ca02c", ":"),
        ("L22_c3_joint_mu1836", "Case 3 joint ($A_e=0.3$)", "#9467bd", "-"),
    ]:
        if name not in ql:
            continue
        h = ql[name]["history"]
        ax.plot(h["t"], h["A_p"], ls=ls, color=col, lw=1.9, label=lbl + r" [$A_p$]")
        if name in ("L22_c2_joint_mu1836", "L22_c3_joint_mu1836"):
            ax.plot(h["t"], h["A_e"], ls="-.", color=col, lw=1.2, alpha=0.8, label=lbl + r" [$A_e$]")
    ax.set_xlabel(r"$t \Omega_p$")
    ax.set_ylabel(r"Temperature anisotropy $A_s = T_{s\perp}/T_{s\parallel}$")
    ax.set_title(r"(a) Non-Expanding López+22 Ablations ($\mu=1836$)")
    ax.legend(fontsize=7.0, ncol=2)
    ax.grid(alpha=0.3)

    # (b) Expanding 4-way ablations at tau_exp=520, mu=1836
    ax = axes[0, 1]
    a_cgl = np.linspace(1.0, 2.5, 100)
    ax.plot(a_cgl, a_cgl ** (-2), color="k", ls=":", lw=1.3, label=r"Pure CGL ($a_\perp^{-2}$)")
    for name, lbl, col, ls in [
        ("EXP_b1_t520_mu1836_joint", "joint", "#d62728", "-"),
        ("EXP_b1_t520_mu1836_p_only", "p-only ($A_e=1$)", "#1f77b4", "--"),
        ("EXP_b1_t520_mu1836_uncoupled_add", "uncoupled-add", "#2ca02c", "-."),
        ("EXP_b1_t520_mu1836_e_only", "e-only ($A_p=1$)", "#ff7f0e", ":"),
    ]:
        if name not in ql:
            continue
        h = ql[name]["history"]
        if name != "EXP_b1_t520_mu1836_e_only":
            ax.plot(h["a_perp"], h["A_p"], ls=ls, color=col, lw=1.9, label=f"{lbl} [$A_p$]")
        if name in ("EXP_b1_t520_mu1836_joint", "EXP_b1_t520_mu1836_e_only"):
            ax.plot(h["a_perp"], h["A_e"], ls=ls, color=col, lw=1.2, alpha=0.65, label=f"{lbl} [$A_e$]")
    ax.set_xlabel(r"Expansion factor $a_\perp = 1 + t/\tau_{\rm exp}$")
    ax.set_ylabel(r"$A_s = T_{s\perp}/T_{s\parallel}$")
    ax.set_title(r"(b) Expanding Box 4-Way Ablation ($\tau_{\rm exp}\Omega_{p0}=520, \mu=1836$)")
    ax.legend(fontsize=7.0, ncol=2)
    ax.grid(alpha=0.3)

    # (c) Wave power evolution
    ax = axes[1, 0]
    for name, lbl, col in [
        ("EXP_b1_t520_mu1836_joint", "joint", "#d62728"),
        ("EXP_b1_t520_mu1836_p_only", "p-only", "#1f77b4"),
        ("EXP_b1_t520_mu1836_uncoupled_add", "uncoupled-add", "#2ca02c"),
    ]:
        if name not in ql:
            continue
        h = ql[name]["history"]
        Wp = np.array(h["W_p_ap"]) + np.array(h["W_p_pp"])
        We = np.array(h["W_e_ap"]) + np.array(h["W_e_pp"])
        ax.semilogy(h["a_perp"], np.maximum(Wp, 1e-8), color=col, lw=1.9, label=f"{lbl} $W_p$")
        if name != "EXP_b1_t520_mu1836_p_only":
            ax.semilogy(h["a_perp"], np.maximum(We, 1e-8), color=col, ls="--", lw=1.2, alpha=0.75, label=f"{lbl} $W_e$")
    if "EXP_b1_t520_mu1836_e_only" in ql:
        h = ql["EXP_b1_t520_mu1836_e_only"]["history"]
        We = np.array(h["W_e_ap"]) + np.array(h["W_e_pp"])
        ax.semilogy(h["a_perp"], np.maximum(We, 1e-8), color="#ff7f0e", ls=":", lw=1.7, label=r"e-only $W_e$")
    ax.set_xlabel(r"$a_\perp$")
    ax.set_ylabel(r"Wave energy $\langle\delta B^2\rangle / B_0(t)^2$")
    ax.set_title(r"(c) Proton- and Electron-Scale Wave Power")
    ax.set_ylim(1e-7, 2.0)
    ax.legend(fontsize=7.0, ncol=2)
    ax.grid(True, which="both", alpha=0.3)

    # (d) Phase trajectory in (beta_p_par, A_p) across mass ratios
    ax = axes[1, 1]
    for name, lbl, col, ls in [
        ("EXP_b1_t520_mu1836_joint", r"joint $\mu=1836$", "#d62728", "-"),
        ("EXP_b1_t520_mu100_joint", r"joint $\mu=100$", "#ff7f0e", "--"),
        ("EXP_b1_t520_mu25_joint", r"joint $\mu=25$", "#9467bd", "-."),
        ("EXP_b1_t520_mu1836_p_only", r"p-only $\mu=1836$", "#1f77b4", ":"),
    ]:
        if name not in ql:
            continue
        h = ql[name]["history"]
        ax.plot(h["beta_p_par"], h["A_p"], ls=ls, color=col, lw=1.9, label=lbl)
    bp_ref = np.linspace(1.0, 4.5, 100)
    ax.plot(bp_ref, 1.0 - 2.0 / bp_ref, "k--", lw=1.0, label=r"Fluid $\Lambda_p=1$")
    ax.plot(bp_ref, 1.0 - 0.7 / bp_ref, "k:", lw=1.0, label=r"$\Lambda_p=0.35$")
    ax.set_xlabel(r"$\beta_{p\parallel}$")
    ax.set_ylabel(r"$A_p = T_{p\perp}/T_{p\parallel}$")
    ax.set_title(r"(d) Expanding Phase Track vs $\mu$")
    ax.set_xlim(0.9, 4.6)
    ax.set_ylim(0.25, 1.03)
    ax.legend(fontsize=7.3)
    ax.grid(alpha=0.3)

    fig.savefig(os.path.join(BASE, "fig3_ql_nonexp_and_exp_ablations.png"), dpi=160)
    plt.close(fig)


def make_fig4():
    ql = json.load(open(os.path.join(DATA, "ql_ebm_results.json")))
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4), constrained_layout=True)

    # (a) Slower expansion & unequal beta
    ax = axes[0]
    for name, lbl, col, ls in [
        ("EXP_b1_t5000_mu1836_joint", r"$\tau=5000$ joint ($A_p$)", "#d62728", "-"),
        ("EXP_b1_t5000_mu1836_p_only", r"$\tau=5000$ p-only ($A_p$)", "#1f77b4", "--"),
        ("EXP_bp05_be15_t520_mu1836_joint", r"$(0.5,1.5)$ joint ($A_p$)", "#2ca02c", "-"),
        ("EXP_bp05_be15_t520_mu1836_p_only", r"$(0.5,1.5)$ p-only ($A_p$)", "#2ca02c", ":"),
        ("EXP_bp15_be05_t520_mu1836_joint", r"$(1.5,0.5)$ joint ($A_p$)", "#9467bd", "-"),
        ("EXP_bp15_be05_t520_mu1836_p_only", r"$(1.5,0.5)$ p-only ($A_p$)", "#9467bd", ":"),
    ]:
        if name not in ql:
            continue
        h = ql[name]["history"]
        ax.plot(h["a_perp"], h["A_p"], ls=ls, color=col, lw=1.7, label=lbl)
    ax.set_xlabel(r"Expansion factor $a_\perp$")
    ax.set_ylabel(r"$A_p = T_{p\perp}/T_{p\parallel}$")
    ax.set_title(r"(a) Slower Expansion & Unequal $(\beta_{p0},\beta_{e0})$ ($\mu=1836$)")
    ax.legend(fontsize=7.2)
    ax.grid(alpha=0.3)

    # (b) Expanding-box numerical convergence of A_p
    ax = axes[1]
    for name, lbl, col, ls in [
        ("EXP_b1_t520_mu1836_joint", "base (8×10, dt=0.08, r=8)", "#1f77b4", "-"),
        ("CONV_EXP_dt_fine", "dt_fine (dt=0.04, r=4)", "#d62728", "--"),
        ("CONV_EXP_grid_fine", "grid_fine (12×14, r=4)", "#2ca02c", "-."),
        ("CONV_EXP_seed_1e8", "seed=1e-8 (r=8)", "#ff7f0e", ":"),
        ("CONV_EXP_eq_seed", "equal seed/mode (r=8)", "#9467bd", (0, (3, 1, 1, 1))),
        ("CONV_EXP_r1_fine_joint", "r1_fine (12×14, dt=0.04, r=1)", "#17becf", (0, (5, 1))),
    ]:
        if name not in ql:
            continue
        h = ql[name]["history"]
        ax.plot(h["a_perp"], h["A_p"], ls=ls, color=col, lw=1.6, label=lbl)
    ax.set_xlabel(r"$a_\perp$")
    ax.set_ylabel(r"$A_p = T_{p\perp}/T_{p\parallel}$")
    ax.set_title(r"(b) Expanding QL Convergence of $A_p$ ($\tau_{\rm exp}\Omega_{p0}=520$)")
    ax.legend(fontsize=6.9)
    ax.grid(alpha=0.3)

    # (c) Matched electron-scale wave peak W_{e,pk}: e-only vs uncoupled-add vs joint
    ax = axes[2]
    matched_specs = [
        ("base\n(r=8)", "EXP_b1_t520_mu1836_joint", "EXP_b1_t520_mu1836_e_only", "EXP_b1_t520_mu1836_uncoupled_add"),
        ("dt_fine\n(r=4)", "CONV_EXP_dt_fine", "CONV_EXP_dt_fine_e_only", "CONV_EXP_dt_fine_uncoupled"),
        ("grid_fine\n(r=4)", "CONV_EXP_grid_fine", "CONV_EXP_grid_fine_e_only", "CONV_EXP_grid_fine_uncoupled"),
        ("seed 1e-8\n(r=8)", "CONV_EXP_seed_1e8", "CONV_EXP_seed_1e8_e_only", None),
        ("eq_seed\n(r=8)", "CONV_EXP_eq_seed", "CONV_EXP_eq_seed_e_only", None),
        ("r1_base\n(r=1)", "CONV_EXP_r1_base_joint", "CONV_EXP_r1_base_e_only", "CONV_EXP_r1_base_uncoupled"),
        ("r1_fine\n(r=1)", "CONV_EXP_r1_fine_joint", "CONV_EXP_r1_fine_e_only", "CONV_EXP_r1_fine_uncoupled"),
    ]
    xs, labs, we_j, we_e, ux, we_u = [], [], [], [], [], []
    for idx, (lbl, jn, en, un) in enumerate(matched_specs):
        if jn not in ql or en not in ql:
            continue
        xs.append(idx)
        labs.append(lbl)
        wj = ql[jn]["summary"]["W_e_peak"]
        we = ql[en]["summary"]["W_e_peak"]
        we_j.append(wj)
        we_e.append(we)
        if un and un in ql:
            ux.append(idx)
            we_u.append(ql[un]["summary"]["W_e_peak"])
    xs = np.array(xs)
    ax.semilogy(xs, we_e, "^-", color="#ff7f0e", lw=1.7, ms=7, label="matched e-only", zorder=4)
    if ux:
        ax.semilogy(ux, we_u, "s", color="#2ca02c", ms=6.5, label="matched uncoupled-add", zorder=4)
    ax.semilogy(xs, we_j, "o-", color="#d62728", lw=1.7, ms=7, label="joint", zorder=4)
    for x0, wj, we in zip(xs, we_j, we_e):
        ax.vlines(x0, wj, we, color="gray", lw=0.9, ls=":", zorder=1)
        ax.text(x0, we * 1.28, f"{we/wj:.1f}×", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#333333")
    ax.set_xticks(xs)
    ax.set_xticklabels(labs, fontsize=7.4)
    ax.set_xlim(-0.45, len(xs) - 0.55)
    ax.set_ylabel(r"Peak electron-scale $W_{e,\rm pk} = \max\langle\delta B_e^2\rangle/B_0^2$")
    ax.set_title(r"(c) Matched $W_{e,\rm pk}$ & Suppression Ratio ($\mu=1836$)")
    ax.set_ylim(2e-4, 2.5e-1)
    ax.legend(fontsize=7.3, loc="lower left")
    ax.grid(True, which="both", alpha=0.3)

    fig.savefig(os.path.join(BASE, "fig4_convergence_and_slower_exp.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated 4 figures in", BASE)
