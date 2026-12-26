#!/usr/bin/env python3
"""Generate two clean diagnostic figures for PC-013267 (single-core, Agg backend)."""
import json, math, os
import numpy as np
from scipy import special
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

def main():
    d = json.load(open("submission/PC-013267/kovacs_rmm_results_clean.json"))
    ex = json.load(open("submission/PC-013267/kovacs_rmm_extra.json"))
    # Ensure extra rev01 uses exact chi_pi_rev = A_rev + 2*R1, chi_delta_rev = A_rev - 2*R1
    for r in ex["model_c2_strong"]:
        r["chi_pi_rev"] = r["A_rev"] + 2.0 * r["chi_t_over_m2_rev"]
        r["chi_delta_rev"] = r["A_rev"] - 2.0 * r["chi_t_over_m2_rev"]

    # --- Figure 1: Model B2 commutation + zero-mode fraction + trimer shift ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0), dpi=160)

    # Panel (a): Reversed-limit R1 = chi_t/m^2 vs L (showing >10sigma excess above chi0=0.5)
    ax = axes[0]
    rev = d["model_b2"]["rev"]
    Ls = [r["L"] for r in rev]
    R1s = [r["chi_t_over_m2_rev"] for r in rev]
    R1e = [r["chi_t_over_m2_rev_err"] for r in rev]
    ax.errorbar(Ls, R1s, yerr=R1e, fmt="o-", color="#1f77b4", capsize=3, label=r"MCMC $m\to 0^+$ ($Q\in\{0,1\}$)")
    ax.axhline(0.5, color="k", ls="--", lw=1.2, label=r"Kovács free-gas $\chi_0 = 0.5$")
    ax.axhline(d["model_b2"]["chi_t_m2_mayer_O3"], color="#d62728", ls=":", lw=1.4,
               label=r"Mayer $O(\chi_0^3)$ trimer: $0.5821$")
    # Add 2x convergence check at L=3.0
    rc = d["conv_check_b2_L3_2x"]
    ax.errorbar([3.06], [rc["chi_t_over_m2_rev"]], yerr=[rc["chi_t_over_m2_rev_err"]],
                fmt="s", color="#2ca02c", capsize=3, label=r"$L=3.0$ ($2\times$ stats, indep. seed)")
    ax.set_xlabel(r"Box size $L$ ($T=1$ units)")
    ax.set_ylabel(r"$\lim_{m\to 0}\chi_t(m,V_4)/m^2 = \Delta_{\mathrm{rev}}/4$")
    ax.set_title(r"(a) Trimer shift in Kovács RMM ($\chi_0=0.5, A=4$)")
    ax.set_ylim(0.47, 0.62)
    ax.legend(fontsize=7.5, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel (b): chi_pi, chi_delta, Delta vs zero-mode fraction (reversed vs physical)
    ax = axes[1]
    pts = d["model_b2"]["phys"] + ex["model_b2_low_zm"]
    pts_big = [r for r in pts if r["L"] >= 3.5]
    zmf = [r["zm_frac"] for r in pts_big]
    ax.errorbar(zmf, [r["chi_pi"] for r in pts_big], yerr=[r["chi_pi_err"] for r in pts_big],
                fmt="o", color="#1f77b4", capsize=2.5, label=r"$\chi_\pi$ (full $Q$, $L\geq 3.5$)")
    ax.errorbar(zmf, [r["chi_delta"] for r in pts_big], yerr=[r["chi_delta_err"] for r in pts_big],
                fmt="^", color="#ff7f0e", capsize=2.5, label=r"$\chi_\delta$ (full $Q$, $L\geq 3.5$)")
    ax.errorbar(zmf, [r["Delta"] for r in pts_big], yerr=[r["Delta_err"] for r in pts_big],
                fmt="s", color="#2ca02c", capsize=2.5, label=r"$\Delta_{\pi\delta}$ (full $Q$, $L\geq 3.5$)")
    rv = rev[-1]  # L=4.0 rev
    ax.axhspan(rv["chi_pi_rev"] - rv["chi_pi_rev_err"], rv["chi_pi_rev"] + rv["chi_pi_rev_err"], color="#1f77b4", alpha=0.18)
    ax.axhline(rv["chi_pi_rev"], color="#1f77b4", ls="--", lw=1.0)
    ax.axhspan(rv["chi_delta_rev"] - rv["chi_delta_rev_err"], rv["chi_delta_rev"] + rv["chi_delta_rev_err"], color="#ff7f0e", alpha=0.18)
    ax.axhline(rv["chi_delta_rev"], color="#ff7f0e", ls="--", lw=1.0)
    ax.axhspan(rv["Delta_rev"] - rv["Delta_rev_err"], rv["Delta_rev"] + rv["Delta_rev_err"], color="#2ca02c", alpha=0.18)
    ax.axhline(rv["Delta_rev"], color="#2ca02c", ls="--", lw=1.0)
    ax.set_xlabel(r"Exact zero-mode fraction $4\langle|Q|\rangle/(m^2 V_4 \Delta_{\pi\delta})$")
    ax.set_ylabel(r"Susceptibility ($T=1$ units)")
    ax.set_title(r"(b) Mode transfer vs. $m\to 0^+$ limit (bands)")
    ax.set_xlim(0.15, 1.03)
    ax.legend(fontsize=7.2, loc="center left")
    ax.grid(alpha=0.25)

    # Panel (c): Spectral spike rho(lambda) d(log10 lambda) at L=3.5, B2 (physical vs m=0^+)
    ax = axes[2]
    rv35 = [r for r in rev if abs(r["L"] - 3.5) < 1e-9][0]
    he = np.array(rv35["hist_log10_edges"])
    hc = 0.5 * (he[:-1] + he[1:])
    ax.plot(hc, rv35["hist_rho0_dlog10"], "k--", lw=1.4, label=r"$Q=0, m=0^+$ (molecules)")
    cols = {0.3: "#1f77b4", 0.1: "#ff7f0e", 0.03: "#2ca02c"}
    for r in d["model_b2"]["phys"]:
        if abs(r["L"] - 3.5) < 1e-9 and "hist_rho_dlog10" in r:
            y = np.array(r["hist_rho_dlog10"])
            mask = y > 0
            ax.plot(hc[mask], y[mask], color=cols[r["m"]], lw=1.3, label=fr"Full $Q$, $m={r['m']:.2f}$")
    ax.set_yscale("log")
    ax.set_xlabel(r"$\log_{10}\lambda$")
    ax.set_ylabel(r"$\rho(\lambda)\,d\lambda / d(\log_{10}\lambda)$")
    ax.set_title(r"(c) Molecular bulk vs. IR spike ($L=3.5$)")
    ax.set_xlim(-12.5, 1.5)
    ax.set_ylim(1e-5, 2.0)
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig("submission/PC-013267/fig_commutation_rmm.png", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 2: IR-marginal C2-strong divergence & Q=0 bias vs Ding Eq. (44) ---
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.9), dpi=160)

    ax = axes[0]
    c2 = ex["model_c2_strong"]
    Lc = [r["L"] for r in c2]
    ax.errorbar(Lc, [r["chi_t_over_m2_rev"] for r in c2], yerr=[r["chi_t_over_m2_rev_err"] for r in c2],
                fmt="o-", color="#1f77b4", capsize=3, label=r"$R_1=\chi_t/m^2$ (MCMC)")
    ax.plot(Lc, [r["chi_t_m2_mayer_O3_box"] for r in c2], "--", color="#1f77b4", alpha=0.7,
            label=r"Mayer $O(\chi_0^3)$: $\chi_0+\frac{\chi_0^3}{4}J_2(L)^2$")
    ax.errorbar(Lc, [r["A_rev"] for r in c2], yerr=[r["A_rev_err"] for r in c2],
                fmt="s-", color="#d62728", capsize=3, label=r"$A_{\mathrm{rev}}$ (MCMC)")
    ax.plot(Lc, [r["A_rev_mayer_O2_box"] for r in c2], ":", color="#d62728", alpha=0.8,
            label=r"Mayer $O(\chi_0^2)$: $\chi_0^2 J_2(L)$")
    ax.axhline(0.5, color="k", ls="-.", lw=0.9, label=r"$\chi_0=0.5$")
    ax.set_xlabel(r"Box size $L$ ($p=1.5, \chi_0=0.5, A=1.2, r_0=0.5$)")
    ax.set_ylabel(r"Reversed-limit observables ($T=1$)")
    ax.set_title(r"(a) IR divergence for $w(r)\sim r^{-3/2}$ ($J_2(L)\sim\ln L$)")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(alpha=0.25)

    ax = axes[1]
    R1_ref = d["model_b2"]["rev"][-1]["chi_t_over_m2_rev"]  # 0.5558
    xs = np.linspace(0.01, 4.0, 200)
    ax.plot(xs, 4.0 * R1_ref * special.i1e(xs) / special.i0e(xs), "k-", lw=1.4,
            label=r"Ding Eq. (44): $4R_1 I_1(x)/I_0(x)$")
    ax.axhline(4.0 * R1_ref, color="k", ls="--", lw=1.0, label=r"Full $Q$-summed $\Delta_{\mathrm{rev}}=4R_1$")
    q0_x = [R1_ref * r["L"]**3 * r["m"]**2 for r in ex["model_b2_q0"]]
    q0_y = [r["Delta"] for r in ex["model_b2_q0"]]
    q0_e = [r["Delta_err"] for r in ex["model_b2_q0"]]
    ax.errorbar(q0_x, q0_y, yerr=q0_e, fmt="o", color="#d62728", capsize=3, ms=6,
                label=r"MCMC $Q=0$ only (Model B2)")
    ax.set_xlabel(r"$x = R_1 V_4 m^2$ ($\simeq \chi_t V_4$)")
    ax.set_ylabel(r"$\Delta_{\pi\delta}$ ($T=1$ units)")
    ax.set_title(r"(b) Fixed-$Q=0$ bias vs. full $Q$-summed (Model B2)")
    ax.legend(fontsize=7.8, loc="lower right")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig("submission/PC-013267/fig_ir_marginal_and_q0.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved fig_commutation_rmm.png and fig_ir_marginal_and_q0.png")

if __name__ == "__main__":
    main()
