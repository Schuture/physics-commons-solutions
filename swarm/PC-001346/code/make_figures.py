#!/usr/bin/env python3
"""Generate publication-quality summary figures for submission/PC-001346/."""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DAT = "submission/PC-001346/data"
OUT = "submission/PC-001346"


def make_fig1():
    """Fig 1: Microscopic T-dependent effective couplings in Jung et al.'s KA2D model."""
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1), dpi=180)

    # Panel (a): Dimensionless interfacial coupling J_eff(T) across Routes A & B3 (exact Ising sigma=+/-1)
    ax = axes[0]
    T_grid = np.linspace(0.015, 0.35, 200)
    a0 = 0.9852
    J_slab = (a0 / 4.0) * 0.272 / T_grid
    J_slab_lo = (a0 / 4.0) * (0.272 - 0.017) / T_grid
    J_slab_hi = (a0 / 4.0) * (0.272 + 0.017) / T_grid
    J_strain = (a0 / 4.0) * 0.155 / T_grid
    J_ent = 0.125 * np.log(36.2 / (T_grid * 10.16))

    # Load Route A Stevenson 2D exact bf_int (corrected Ising convention!)
    T_st, J_sub, J_wca = [], [], []
    with open(os.path.join(DAT, "routeA_exact.log")) as f:
        for line in f:
            if line.startswith("STEV2D"):
                d = dict(tok.split("=") for tok in line.split() if "=" in tok)
                T_st.append(float(d["T"]))
                J_sub.append(float(d["J_sub"]))
                J_wca.append(float(d["J_wca"]))
    ax.fill_between(T_grid, J_slab_lo, J_slab_hi, color="#1f77b4", alpha=0.20)
    ax.plot(T_grid, J_slab, "-", color="#1f77b4", lw=2.0, label=r"Matched slab $J_{\rm slab} = (a_0/4)\gamma_{\rm int}/T$ ($\gamma_{\rm int}=0.272$)")
    ax.plot(T_grid, J_strain, "--", color="#2ca02c", lw=1.8, label=r"Strain bound $J_{\min}=(a_0/4)\gamma_{\rm strain}/T$ ($\gamma_{\rm strain}=0.155$)")
    ax.plot(T_grid, J_ent, ":", color="#7f7f7f", lw=1.8, label=r"Entropic RFOT $\frac{1}{8}\ln(\bar\alpha^\uparrow/\pi e\rho)$")
    ax.plot(T_st, J_sub, "o", color="#d62728", ms=5.5, label=r"2D Stevenson $J_{\rm sub}(T)$ (exact Ising)")
    ax.axhline(0.2747, color="k", ls="-.", lw=1.0, alpha=0.6, label=r"2D tri. Ising $J_c^{\rm tri}=\frac{1}{4}\ln 3$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.005, 0.40); ax.set_ylim(0.08, 20)
    ax.set_xlabel("Temperature $T$"); ax.set_ylabel(r"Dimensionless Ising coupling $J_{\rm eff}(T)$")
    ax.set_title("(a) Interfacial coupling $J_{\\rm eff}(T)$")
    ax.legend(fontsize=6.7, loc="lower left", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # Panel (b): Random-field variance (binary-normalized Delta_h = 4*sigma_h^2)
    ax = axes[1]
    sc33 = np.loadtxt(os.path.join(DAT, "sc_exact_N33.dat"))
    sc44 = np.loadtxt(os.path.join(DAT, "sc_exact_N44.dat"))
    # Naive unprojected Stevenson 4*sig_h_sp^2 (binary normalization matching Delta_h = c_V^IS)
    T_st2, dh_sp = [], []
    with open(os.path.join(DAT, "routeA_exact.log")) as f:
        for line in f:
            if line.startswith("STEV2D"):
                d = dict(tok.split("=") for tok in line.split() if "=" in tok)
                T_st2.append(float(d["T"]))
                dh_sp.append(4.0 * (float(d["sig_h_sp"]) ** 2))
    ax.plot(T_st2, dh_sp, "s--", color="#d62728", ms=4.5, lw=1.5, label=r"Bare Stevenson $4\sigma_{h,\rm sp}^2 \propto 1/T^2$")
    # Projected S_ee^perp(k_min) from N=176, 352, 704
    T_p176 = [0.35, 0.23, 0.148, 0.120, 0.111]
    S_p176 = [0.178, 0.302, 0.748, 0.921, 0.812]
    T_p352 = [0.35, 0.148, 0.120]
    S_p352 = [0.167, 0.597, 0.877]
    T_p704 = [0.155, 0.120]
    S_p704 = [0.381, 1.062]
    ax.plot(T_p176, S_p176, "^-", color="#1f77b4", ms=6, lw=1.4, label=r"Projected $\beta^2 S_{ee}^\perp(k_{\min})$ ($N=176$)")
    ax.plot(T_p352, S_p352, "v", color="#9467bd", ms=6, label=r"Projected $\beta^2 S_{ee}^\perp(k_{\min})$ ($N=352$)")
    ax.plot(T_p704, S_p704, "D", color="#e377c2", ms=6, label=r"Projected $\beta^2 S_{ee}^\perp(k_{\min})$ ($N=704$)")
    ax.plot(sc44[:, 0], np.maximum(1e-4, sc44[:, 9]), "o-", color="#2ca02c", ms=4, lw=1.4, label=r"Exact $\Delta_h^{\rm exact}(T)$ ($N=44$ PA)")
    ax.plot(sc33[:, 0], np.maximum(1e-4, sc33[:, 9]), "x:", color="#ff7f0e", ms=4.5, lw=1.2, label=r"Exact $\Delta_h^{\rm exact}(T)$ ($N=33$ PA)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.004, 0.40); ax.set_ylim(5e-4, 3000)
    ax.set_xlabel("Temperature $T$"); ax.set_ylabel(r"Random-field variance $\Delta_h(T) = 4\sigma_h^2$")
    ax.set_title("(b) Collapse of $\\Delta_h(T)$ upon projection")
    ax.legend(fontsize=6.8, loc="lower left", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # Panel (c): Imry-Ma ratio r_h(T) = sigma_h / J_eff -> 0 vs bare constant r_h (consistent Ising/Ising!)
    ax = axes[2]
    dh_fit = 0.80 * T_grid / (T_grid + 0.06)
    rh_full = (0.5 * np.sqrt(dh_fit)) / J_slab
    rh_min = (0.5 * np.sqrt(0.85)) / J_strain  # double worst case!
    rh_ent = (0.5 * np.sqrt(dh_fit)) / J_ent
    rh_bare = np.full_like(T_grid, 2.094)
    ax.plot(T_grid, rh_bare, "--", color="#d62728", lw=2.0, label=r"Constant-$R$ / bare Stevenson ($r_h \approx 2.09$)")
    ax.plot(T_grid, rh_ent, ":", color="#7f7f7f", lw=1.8, label=r"Purely entropic RFOT ($\gamma_E=0$)")
    ax.plot(T_grid, rh_min, "-.", color="#2ca02c", lw=2.0, label=r"Double worst-case ($\gamma_{\rm strain}$, $\Delta_h=0.85$)")
    ax.plot(T_grid, rh_full, "-", color="#1f77b4", lw=2.2, label=r"Microscopic KA2D ($\gamma_{\rm int}=0.272$, $\Delta_h^{\rm exact}$)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.01, 0.35); ax.set_ylim(0.01, 5.0)
    ax.set_xlabel("Temperature $T$"); ax.set_ylabel(r"Imry-Ma ratio $r_h(T) = \sigma_h(T)/J_{\rm eff}(T)$")
    ax.set_title("(c) Vanishing $r_h(T) \\to 0$ as $T \\to 0$")
    ax.legend(fontsize=6.9, loc="lower right", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "fig1_microscopic_couplings.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    """Fig 2: Exact 2D RFIM Imry-Ma scaling (L<=512), length-scale hierarchy, and T_K(N) reconciliation."""
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1), dpi=180)

    # Panel (a): Exact ln(xi_IM) vs 1/r_h^2 on square (z=4) & triangular (z=6) up to L=512
    ax = axes[0]
    sq_rh = np.array([1.50, 1.25, 1.00, 0.85])
    sq_xi = np.array([22.6, 39.1, 98.7, 217.2])
    sq_er = np.array([0.5, 0.9, 3.1, 7.0])
    tr_rh = np.array([2.20, 1.85, 1.60, 1.40])
    tr_xi = np.array([34.6, 68.3, 130.6, 278.8])
    tr_er = np.array([0.8, 1.7, 5.1, 22.2])
    rb_rh = np.array([1.85, 1.60])
    rb_xi = np.array([60.4, 111.6])
    rb_er = np.array([1.4, 2.3])

    x_sq = 1.0 / (sq_rh ** 2)
    x_tr = 1.0 / (tr_rh ** 2)
    x_rb = 1.0 / (rb_rh ** 2)
    xx_sq = np.linspace(0.35, 1.48, 50)
    xx_tr = np.linspace(0.18, 0.56, 50)
    ax.errorbar(x_sq, np.log(sq_xi), yerr=sq_er / sq_xi, fmt="s", color="#ff7f0e", ms=6, capsize=3, label=r"2D square ($z=4$, $L\leq 512$)")
    ax.plot(xx_sq, 2.076 + 2.433 * xx_sq, "--", color="#ff7f0e", lw=1.6, label=r"$2.08 + 2.43/r_h^2$")
    ax.errorbar(x_tr, np.log(tr_xi), yerr=tr_er / tr_xi, fmt="o", color="#1f77b4", ms=6, capsize=3, label=r"2D triangular ($z=6$, $L\leq 512$)")
    ax.plot(xx_tr, 2.097 + 7.126 * xx_tr, "-", color="#1f77b4", lw=1.8, label=r"$2.10 + 7.13/r_h^2$")
    ax.errorbar(x_rb, np.log(rb_xi), yerr=rb_er / rb_xi, fmt="^", color="#2ca02c", ms=6, capsize=3, label="Triangular + RB ($r_J=0.25$)")
    ax.set_xlabel(r"$1 / r_h^2 = (J_{\rm eff}/\sigma_h)^2$")
    ax.set_ylabel(r"$\ln \xi_{\rm IM}(r_h)$")
    ax.set_title("(a) Exact 2D RFIM Imry-Ma law")
    ax.legend(fontsize=7.2, loc="lower right", frameon=True)
    ax.grid(True, alpha=0.25)

    # Panel (b): Length-scale hierarchy xi_IM(T) vs xi_PTS(T) vs Jung et al. box sizes L
    ax = axes[1]
    Tg = np.linspace(0.012, 0.25, 200)
    a0 = 0.9852
    Jf = (a0 / 4.0) * 0.272 / Tg
    Jm = (a0 / 4.0) * 0.155 / Tg
    dh = 0.80 * Tg / (Tg + 0.06)
    rf = (0.5 * np.sqrt(dh)) / Jf
    rm = (0.5 * np.sqrt(0.85)) / Jm
    l10_xi_full = (2.097 + 7.126 / (rf ** 2)) / np.log(10)
    l10_xi_min = (2.097 + 7.126 / (rm ** 2)) / np.log(10)
    l10_xi_bare = np.full_like(Tg, (2.097 + 7.126 / (2.094 ** 2)) / np.log(10))
    # RFOT mosaic length xi_PTS(T) ~ beta*Upsilon / s_c_bulk(T)
    sc_b = 6.8 * Tg / (1.0 + 4.2 * Tg)
    l10_pts = np.log10((0.272 / Tg) / sc_b)
    ax.plot(Tg, np.minimum(25, l10_xi_full), "-", color="#1f77b4", lw=2.2, label=r"$\log_{10}\xi_{\rm IM}(T)$ (micro. KA2D)")
    ax.plot(Tg, np.minimum(25, l10_xi_min), "-.", color="#2ca02c", lw=1.8, label=r"$\log_{10}\xi_{\rm IM}(T)$ (double worst-case)")
    ax.plot(Tg, l10_xi_bare, "--", color="#d62728", lw=1.8, label=r"$\log_{10}\xi_{\rm IM}$ (const-$R$ RFIM $\approx 41$)")
    ax.plot(Tg, l10_pts, ":", color="k", lw=2.0, label=r"$\log_{10}\xi_{\rm PTS}(T) \sim \beta\Upsilon/s_c$")
    ax.axhspan(np.log10(6.08), np.log10(8.04), color="gold", alpha=0.35, label="Jung et al. boxes ($N=44$–$77$)")
    ax.set_xlim(0.01, 0.25); ax.set_ylim(0.5, 22)
    ax.set_xlabel("Temperature $T$"); ax.set_ylabel(r"$\log_{10}(\xi / \sigma_{11})$")
    ax.set_title("(b) Super-exponential $\\xi_{\\rm IM} \\gg \\xi_{\\rm PTS} \\to \\infty$")
    ax.legend(fontsize=6.8, loc="upper right", frameon=True)
    ax.grid(True, alpha=0.25)

    # Panel (c): Ergodic coexistence <m^2> = (chi_tot + N*m^2)/N across L=8,14,24,48 vs exact max-flow
    ax = axes[2]
    Ns = np.array([64, 196, 576, 2304])
    m2_full = np.array([1.000, 1.000, 1.000, 0.950])
    m2_bctt = np.array([1.000, 1.000, 1.000, 0.978])
    m2_minJ = np.array([1.000, 0.999, 0.999, 0.942])
    m2_ctrl = np.array([0.898, 0.656, 0.295, 0.037])
    Ns_mf = np.array([64, 144, 256, 576, 1024, 2304])
    m2_mf = np.array([0.948, 0.826, 0.655, 0.390, 0.253, 0.092])
    ax.plot(Ns, m2_full, "o-", color="#1f77b4", lw=2.0, ms=6, label=r"Micro. 2D RFIM+RBIM ($J=1.24, T=0.05$)")
    ax.plot(Ns, m2_bctt, "s--", color="#9467bd", lw=1.8, ms=5.5, label=r"+ BCTT18 ($J_4=0.05, J_{\rm af}=0.15$)")
    ax.plot(Ns, m2_minJ, "^:", color="#2ca02c", lw=1.8, ms=6, label=r"Lower-bound $J_{\min}=0.79$ ($T=0.05$)")
    ax.plot(Ns, m2_ctrl, "D-", color="#d62728", lw=2.2, ms=6, label=r"Constant-$R$ MC ($r_h=2.20$, breaks up!)")
    ax.plot(Ns_mf, m2_mf, "x--", color="#ff7f0e", lw=1.4, ms=5.5, label=r"Exact $T=0$ max-flow ($r_h=2.20$)")
    ax.set_xscale("log"); ax.set_ylim(0.0, 1.12)
    ax.set_xlabel("System size $N = L^2$"); ax.set_ylabel(r"Coexistence $\overline{\langle m^2\rangle} = (\chi_{\rm tot}+N\bar m^2)/N$")
    ax.set_title("(c) Single-domain survival vs Imry-Ma breakup")
    ax.legend(fontsize=6.5, loc="lower left", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "fig2_imry_ma_and_reconciliation.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Figures saved to submission/PC-001346/.")
