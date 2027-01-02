#!/usr/bin/env python3
"""Generate Figure 6 (FLR-MHD theory vs stacked PSP breaks & slope steepening) for PC-006666.

Reads theory_flrmhd.json and stacked_results.json from the submitted folder and writes
figures/fig6_theory_vs_data.png.
"""

import os
import json
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(description="Generate figures/fig6_theory_vs_data.png.")
    ap.add_argument("--theory", type=str, default=os.path.join(SCRIPT_DIR, "theory_flrmhd.json"))
    ap.add_argument("--stacked", type=str, default=os.path.join(SCRIPT_DIR, "stacked_results.json"))
    ap.add_argument("--out-fig", type=str, default=os.path.join(SCRIPT_DIR, "figures", "fig6_theory_vs_data.png"))
    args = ap.parse_args()

    with open(args.theory) as f:
        th = json.load(f)
    with open(args.stacked) as f:
        st = json.load(f)

    sc = np.array(th["sc_grid"], dtype=float)
    x1m_th = 1.0 - sc
    h2_05 = np.array(th["h2_roots"]["tau_0.5"], dtype=float)
    h2_10 = np.array(th["h2_roots"]["tau_1.0"], dtype=float)
    h2_20 = np.array(th["h2_roots"]["tau_2.0"], dtype=float)
    h3_10 = np.array(th["h3_roots"]["tau_1.0"], dtype=float)
    h1 = x1m_th ** 0.25

    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})
    fig, ax = plt.subplots(1, 2, figsize=(11.6, 4.4))

    # Panel (a): FLR-MHD theory vs stacked PSP breaks
    ax[0].plot(x1m_th, h1, "k--", lw=1.8, label=r"H1: $(1-|\sigma_c|)^{1/4}$ (Meyrand+21)")
    ax[0].plot(x1m_th, h2_10, color="#1f77b4", lw=2.0, label=r"H2: Exact Bessel LGS07 ($\tau=1$)")
    ax[0].fill_between(x1m_th, h2_05, h2_20, color="#1f77b4", alpha=0.16, label=r"H2: $\tau = T_i/T_e \in [0.5, 2.0]$")
    ax[0].plot(x1m_th, h3_10, color="#d62728", ls="-.", lw=1.8, label=r"H3: Kinematic $v_A/v_{\rm ph}=|\sigma_c|$")

    # Stacked k_tot*rho_i (sl25, beta_i <= 0.5)
    bt = st["ktot_beta05"]["bins"]
    xt = np.array([b["one_m_sc"] for b in bt], dtype=float)
    yt = np.array([b["sl25"] for b in bt], dtype=float)
    lt = np.array([b["sl25_ci95"][0] for b in bt], dtype=float)
    ht = np.array([b["sl25_ci95"][1] for b in bt], dtype=float)
    ax[0].errorbar(
        xt, yt, yerr=[np.maximum(0.0, yt - lt), np.maximum(0.0, ht - yt)],
        fmt="s-", color="#2ca02c", ms=5.5, capsize=3, lw=1.6,
        label=r"PSP $k_{{\rm tot},1}\rho_i$ ($\mathrm{sl}=2.5,\ \beta_i\leq 0.5$)",
    )

    # Narrow-angle stacked k_perp*rho_i (theta in [25, 55] deg)
    bp = st["kperp_narrow_th"]["bins"]
    xp = np.array([b["one_m_sc"] for b in bp], dtype=float)
    yp = np.array([b["sl25"] for b in bp], dtype=float)
    lp = np.array([b["sl25_ci95"][0] for b in bp], dtype=float)
    hp = np.array([b["sl25_ci95"][1] for b in bp], dtype=float)
    ax[0].errorbar(
        xp, yp, yerr=[np.maximum(0.0, yp - lp), np.maximum(0.0, hp - yp)],
        fmt="^-", color="#9467bd", ms=5.5, capsize=3, lw=1.6,
        label=r"PSP $k_{\perp,1}\rho_i$ ($\theta\in[25^\circ, 55^\circ]$)",
    )

    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xlim(0.03, 1.0)
    ax[0].set_ylim(0.08, 3.0)
    ax[0].set_xlabel(r"$1 - |\sigma_c|$")
    ax[0].set_ylabel(r"$k_1\rho_i$")
    ax[0].set_title("(a) FLR-MHD theory vs stacked PSP breaks")
    ax[0].legend(fontsize=7.6, loc="upper left")

    # Panel (b): Both alpha_I and alpha_T steepen with |sigma_c| (beta_i <= 0.5)
    sc_b = np.array([b["sc_med"] for b in bt], dtype=float)
    aI = np.array([b["sh_aI"] for b in bt], dtype=float)
    aT = np.array([b["sh_aT"] for b in bt], dtype=float)
    aT_lo = np.array([b["sh_aT_ci95"][0] for b in bt], dtype=float)
    aT_hi = np.array([b["sh_aT_ci95"][1] for b in bt], dtype=float)
    aK = np.array([b["sh_aK"] for b in bt], dtype=float)
    msl = np.array([b["max_slope"] for b in bt], dtype=float)

    ax[1].plot(sc_b, aI, "o-", color="#1f77b4", lw=1.7, ms=5.5, label=r"Inertial slope $\alpha_I$ (stacked)")
    ax[1].plot(sc_b, msl, "^--", color="#ff7f0e", lw=1.6, ms=5.5, label=r"Peak local slope $\max(-\mathrm{d}\log P/\mathrm{d}\log k)$")
    ax[1].plot(sc_b, aK, "v:", color="#2ca02c", lw=1.5, ms=5.5, label=r"Sub-ion slope $\alpha_K$")
    ax[1].axvline(0.4, color="gray", ls="--", lw=1.2, label=r"$|\sigma_c| = 0.4$")
    ax[1].errorbar(
        sc_b, aT, yerr=[np.maximum(0.0, aT - aT_lo), np.maximum(0.0, aT_hi - aT)],
        fmt="s-", color="#d62728", lw=1.8, ms=5.5, capsize=3,
        label=r"Transition slope $\alpha_T$ (95% CI)",
    )
    ax[1].set_xlabel(r"$|\sigma_c|$")
    ax[1].set_ylabel(r"Spectral index $\alpha$")
    ax[1].set_ylim(0.65, 4.35)
    ax[1].set_title(r"(b) Both $\alpha_I$ and $\alpha_T$ steepen with $|\sigma_c|$ ($\beta_i \leq 0.5$)")
    ax[1].legend(fontsize=7.0, loc="lower right", framealpha=0.95)

    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(args.out_fig)), exist_ok=True)
    fig.savefig(args.out_fig)
    plt.close(fig)
    print(f"SAVED {args.out_fig}")


if __name__ == "__main__":
    main()
