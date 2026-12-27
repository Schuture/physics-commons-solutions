#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-010588 from results_pc010588.json."""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_pc010588 as A


def main():
    with open(os.path.join(HERE, "results_pc010588.json")) as f:
        R = json.load(f)
    fig_dir = os.path.join(HERE, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # ------------------------------------------------------------------
    # Fig 1: Exact background evolution + literal 10^-46.1 comparison
    # ------------------------------------------------------------------
    bf = R["part1"]["best_fit_input"]
    bf_lp = R["part1"]["best_fit_solution"]["log10_phi_i"]
    res_bf = A.integrate_bg(10.0**bf_lp, 0.0, **bf, z_start=1e4, rtol=1e-12, dense=True)
    res_lit = A.integrate_bg(10.0**(-46.1), 0.0, **bf, z_start=1e4, rtol=1e-12, dense=True)
    zs = np.logspace(-3, 0.5, 1200)
    Ns = -np.log(1.0 + zs)
    vphi = 10.0 ** bf["log10_v"]
    lam = bf["mu2"] / vphi**2

    def get_curves(res):
        phis, phips = res["sol"].sol(Ns)
        Vs = bf["V0"] - 0.5 * bf["mu2"] * phis**2 + 0.25 * lam * phis**4
        Oms = np.array([A.omega_and_d(math.exp(n), bf["Om_m"], bf["h"])[0] for n in Ns])
        E2s = (Oms + Vs / 3.0) / (1.0 - phips**2 / 6.0)
        Ks = 0.5 * E2s * phips**2
        ws = (Ks - Vs) / (Ks + Vs)
        rhos = (Ks + Vs) / (Ks[-1] + Vs[-1])  # normalize to z=0 approx
        rhos = (Ks + Vs) / res["rho_DE0"]
        return ws, rhos, phis / vphi

    w_bf, r_bf, pv_bf = get_curves(res_bf)
    w_li, r_li, pv_li = get_curves(res_lit)

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
    axes[0].semilogx(zs, w_bf, "C0-", lw=2, label=r"Actual root: $\log_{10}(\phi_i/M_P)=-20.39$ ($\ln=-46.95$)")
    axes[0].semilogx(zs, w_li, "C3--", lw=1.8, label=r"Literal text: $\log_{10}(\phi_i/M_P)=-46.1$ (frozen)")
    axes[0].axhline(-1.0, color="k", ls=":", lw=1)
    axes[0].set_xlabel(r"Redshift $z$")
    axes[0].set_ylabel(r"$w_\phi(z)$")
    axes[0].set_title("Equation of state")
    axes[0].legend(fontsize=7.5, loc="upper right")

    axes[1].semilogx(zs, r_bf, "C0-", lw=2, label="Actual root")
    axes[1].semilogx(zs, r_li, "C3--", lw=1.8, label=r"Literal $10^{-46.1}M_P$")
    axes[1].set_xlabel(r"Redshift $z$")
    axes[1].set_ylabel(r"$\rho_{\rm DE}(z)/\rho_{\rm DE}(0)$")
    axes[1].set_title("Dark-energy density evolution")

    axes[2].semilogx(zs, pv_bf, "C0-", lw=2, label=r"Actual root ($\phi/v_\phi$)")
    axes[2].axhline(1.0, color="0.5", ls=":", lw=1, label=r"Minimum $v_\phi$")
    axes[2].set_xlabel(r"Redshift $z$")
    axes[2].set_ylabel(r"$\phi(z)/v_\phi$")
    axes[2].set_title("Rolling & oscillation near $v_\phi$")
    axes[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_background_and_audit.png"), dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Required log10(phi_i/M_P) vs -m^2/H0^2 + sensitivity window
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    mu2_grid = np.geomspace(200, 16000, 35)
    lp_grid = []
    for m2 in mu2_grid:
        lnG = A.linear_logG(float(m2), bf["Om_m"], bf["V0"], bf["h"])
        dphi_eff = min(vphi, math.sqrt(2.0 * 0.23 / float(m2)))
        lp_grid.append(math.log10(dphi_eff) - lnG / math.log(10.0))
    axes[0].plot(mu2_grid, lp_grid, "C0-", lw=2, label=r"Linear-mode approx. ($v_\phi=0.039\,M_P$)")
    ci = R["part1"]["ci_95_scan"]
    axes[0].scatter([c["mu2"] for c in ci if not math.isnan(c["log10_phi_i_exact"])],
                    [c["log10_phi_i_exact"] for c in ci if not math.isnan(c["log10_phi_i_exact"])],
                    c="C1", s=28, zorder=5, label="Exact ODE shooting roots")
    axes[0].axvspan(251, 3000, color="gold", alpha=0.18, label="Gialamas 95% CI prior range")
    axes[0].axhline(-20.39, color="C0", ls=":", lw=1)
    axes[0].axhline(-46.1, color="C3", ls="--", lw=1, label=r"Literal text $-46.1$ ($\mu^2/H_0^2\simeq 1.36\times10^4$)")
    axes[0].set_xscale("log")
    axes[0].set_xlabel(r"$-m^2 / H_0^2$")
    axes[0].set_ylabel(r"$\log_{10}(\phi_i^{\rm req} / M_P)$")
    axes[0].set_title(r"Required initial displacement vs. hilltop curvature")
    axes[0].legend(fontsize=7.5, loc="lower left")

    bw = R["part1"]["bf_window"]
    dlps = [b["d_log10_phi_i"] for b in bw]
    axes[1].plot(dlps, [b["w0"] for b in bw], "C0-o", ms=4, lw=2, label=r"$w_\phi(z=0)$")
    axes[1].set_xlabel(r"$\Delta \log_{10}(\phi_i / \phi_i^{\rm (bf)})$")
    axes[1].set_ylabel(r"$w_\phi(z=0)$", color="C0")
    ax2 = axes[1].twinx()
    ax2.plot(dlps, [b["E2_0"] for b in bw], "C3-s", ms=4, lw=1.6, label=r"$E^2(0)$")
    ax2.axhline(1.0, color="C3", ls=":", lw=0.8)
    ax2.set_ylabel(r"$H^2(0)/H_0^2$", color="C3")
    axes[1].set_title(r"Sensitivity around best fit ($\phi_i^{\rm (bf)} = 4.06\times10^{-21}M_P$)")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_curvature_and_sensitivity.png"), dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: Stochastic inflation equilibrium P_eq and H_inf bounds
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    # Smooth scan for equilibrium curve
    H_eV_s = np.geomspace(5e-4, 1e10, 45)
    lP_act, lP_lit = [], []
    for HeV in H_eV_s:
        lP_act.append(A.fp_equilibrium_survival(10.0**bf_lp, bf["mu2"], bf["log10_v"], bf["h"], float(HeV), dps=60)["log10_P"])
        lP_lit.append(A.fp_equilibrium_survival(10.0**(-46.1), bf["mu2"], bf["log10_v"], bf["h"], float(HeV), dps=60)["log10_P"])
    axes[0].semilogx(H_eV_s * 1e-9, lP_act, "C0-", lw=2, label=r"Actual best fit ($\phi_i=4.1\times10^{-21}M_P$)")
    axes[0].semilogx(H_eV_s * 1e-9, lP_lit, "C3--", lw=2, label=r"Literal text ($\phi_i=10^{-46.1}M_P$)")
    axes[0].axvline(R["part2c_stochastic"]["fp_eq_global_max"]["H_opt_GeV"], color="0.4", ls=":", lw=1, label=r"$H_{\rm opt}=6.20$ meV")
    axes[0].set_ylim(-60, 0)
    axes[0].set_xlabel(r"$H_{\rm inf}$ [GeV]")
    axes[0].set_ylabel(r"$\log_{10} P_{\rm eq}(|\phi| \leq \phi_{\rm req})$")
    axes[0].set_title("Fokker–Planck equilibrium survival probability")
    axes[0].legend(fontsize=7.5, loc="upper right")

    # Finite-N diffusion H_inf_max comparison bar chart
    db = R["part2c_stochastic"]["diffusion_H_max_bounds"]
    labels = ["Literal\n$10^{-46.1}M_P$", "Actual BF\n$4.1\\times10^{-21}M_P$", "95% CI\n($-m^2=251H_0^2$)"]
    vals = [math.log10(db["literal_46p1"]["H_inf_max_GeV"]),
            math.log10(db["actual_bf"]["H_inf_max_GeV"]),
            math.log10(db["ci95_low_mu2_251"]["H_inf_max_GeV"])]
    colors = ["C3", "C0", "C2"]
    heights = [v - (-32.0) for v in vals]
    axes[1].bar(labels, heights, bottom=-32.0, color=colors, alpha=0.82, width=0.55)
    axes[1].axhline(math.log10(R["part2c_stochastic"]["H_BBN_GeV"]), color="k", ls="--", lw=1.6, label=r"BBN floor $H_{\rm BBN}=7.5\times10^{-24}$ GeV")
    axes[1].axhline(math.log10(R["part2c_stochastic"]["H_BK18_GeV"]), color="purple", ls=":", lw=1.6, label=r"BK18 ceiling ($r<0.036$)")
    axes[1].set_ylabel(r"$\log_{10}(H_{\rm inf}^{\max}\ /\ {\rm GeV})$")
    axes[1].set_ylim(-32, 18)
    axes[1].set_title(r"Finite-$N_{\min}$ diffusion upper bound on $H_{\rm inf}$")
    axes[1].legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_stochastic_and_bbn.png"), dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: Non-minimal coupling xi bounds + late-time ISW
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    xt = R["part2a_nonminimal"]["xi_table"]
    xis = [r["xi"] for r in xt if r["xi"] > 0]
    bd_r = [r["BD_ratio_kmu_over_k0"] for r in xt if r["xi"] > 0]
    bd_r3 = [r["BD_ratio_k3_over_k0"] for r in xt if r["xi"] > 0]
    damp = [r["damping_RD_MD_pure"] for r in xt if r["xi"] > 0]
    axes[0].loglog(xis, bd_r, "C0-o", lw=2, ms=4, label=r"BD ratio $\delta\phi(k_\mu)/\delta\phi(k_0)$")
    axes[0].loglog(xis, bd_r3, "C1-^", lw=1.6, ms=4, label=r"BD ratio $\delta\phi(3a_0H_0)/\delta\phi(k_0)$")
    axes[0].loglog(xis, [1.0 / max(d, 1e-30) for d in damp], "C2-s", lw=1.8, ms=4, label=r"RD+MD damping only ($1/\mathrm{damp}$)")
    axes[0].axvline(R["part2a_nonminimal"]["xi_llr_95_cav_signed_neg"], color="C3", ls="--", lw=1.4, label=r"LLR 95% Cavendish (BF: $\xi<0.013$)")
    axes[0].axvline(R["part2a_nonminimal"]["xi_cassini_95_onesided_bf"], color="purple", ls=":", lw=1.4, label=r"Cassini 95% (BF: $\xi<0.060$)")
    axes[0].axvline(0.1875, color="0.4", ls="-.", lw=1.2, label=r"Heavy threshold $\xi=3/16$")
    axes[0].set_xlabel(r"Non-minimal coupling $\xi$")
    axes[0].set_ylabel("Ratio / Damping factor")
    axes[0].set_title(r"$\frac{1}{2}\xi R \phi^2$: damping vs. inhomogeneity & GR bounds")
    axes[0].legend(fontsize=7.2, loc="upper left")

    it = R["part2d_isw_gw"]["isw_table"]
    ks = [r["k_over_a0H0"] for r in it]
    isws = [abs(r["ISW_DeltaT_over_T"]) for r in it]
    drhos = [abs(r["drho_DE0_over_rho_DE0"]) for r in it]
    axes[1].loglog(ks, isws, "C0-o", lw=2, ms=4, label=r"$|(\Delta T/T)_{\rm ISW}|$ (single-mode) for $\delta\phi_i/\phi_i=1$")
    axes[1].loglog(ks, drhos, "C1-s", lw=1.8, ms=4, label=r"$|\delta\rho_{\rm DE}(0)/\rho_{\rm DE}(0)|$")
    axes[1].axhline(3e-5, color="k", ls="--", lw=1.2, label=r"Low-$\ell$ CMB scale $\sim 3\times 10^{-5}$")
    axes[1].axvline(math.sqrt(bf["mu2"]), color="0.5", ls=":", lw=1.2, label=r"$k_\mu = \mu a_0 \simeq 54.3\,a_0 H_0$")
    axes[1].set_xlabel(r"$k / (a_0 H_0)$")
    axes[1].set_ylabel("Amplitude (for $\\delta\\phi_i/\\phi_i=1$)")
    axes[1].set_title("Late-time isocurvature & ISW perturbation")
    axes[1].legend(fontsize=7.2, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_nonminimal_and_isw.png"), dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 5: Low-scale long-duration inflation window for light xi R phi^2 / 2
    # ------------------------------------------------------------------
    from scipy.optimize import brentq
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    lsw = R["part2a_nonminimal"]["low_scale_window"]
    xi_grid = np.geomspace(1e-12, 0.16, 120)

    def match_H(xi_v, lp_target):
        def eq(logH):
            Hv = 10.0**logH
            Ns, _ = A.n_min_efolds(Hv)
            s, _, _ = A.sigma_end_inflation(float(xi_v), Hv, Ns)
            return math.log10(s) - lp_target
        try:
            return 10.0 ** brentq(eq, -45.0, 17.5, xtol=1e-9)
        except Exception:
            return float("nan")

    H_bf = np.array([match_H(x, bf_lp) for x in xi_grid])
    H_bf_lo = np.array([match_H(x, bf_lp - 0.5) for x in xi_grid])
    H_bf_hi = np.array([match_H(x, bf_lp + 0.5) for x in xi_grid])
    lp_ci_hi = [c for c in R["part1"]["ci_95_scan"] if c["mu2"] == 251 and abs(c["log10_v"] - (-1.11)) < 0.01][0]["log10_phi_i_exact"]
    H_ci = np.array([match_H(x, lp_ci_hi) for x in xi_grid])
    H_lit = np.array([match_H(x, -46.1) for x in xi_grid])

    ax = axes[0]
    ax.fill_between(xi_grid, H_bf_lo, H_bf_hi, color="C0", alpha=0.22, label=r"Actual BF $\pm 0.5$ dex ($P=0.75$)")
    ax.loglog(xi_grid, H_bf, "C0-", lw=2.0, label=r"Actual BF ($\phi_i=4.1\times10^{-21}M_P$)")
    ax.loglog(xi_grid, H_ci, "C2--", lw=1.6, label=r"95% CI shallow ($\mu^2=251H_0^2$)")
    ax.loglog(xi_grid, H_lit, "C3-.", lw=1.6, label=r"Literal $10^{-46.1}M_P$ (excluded)")

    H_bbn = R["part2c_stochastic"]["H_BBN_GeV"]
    H_bk = R["part2c_stochastic"]["H_BK18_GeV"]
    xi_isw = lsw["xi_max_isw_1mode"]
    xi_llr = R["part2a_nonminimal"]["xi_llr_95_cav_signed_neg"]
    xi_cas = R["part2a_nonminimal"]["xi_cassini_95_onesided_bf"]
    ax.axhline(H_bbn, color="k", ls="--", lw=1.2)
    ax.axhline(H_bk, color="0.35", ls=":", lw=1.2)
    ax.axhspan(1e-32, H_bbn, color="0.82", alpha=0.35)
    ax.axhspan(H_bk, 1e18, color="0.82", alpha=0.35)
    ax.axvline(xi_isw, color="C1", ls="--", lw=1.3, label=r"Single-mode ISW ($\xi=8.5\times10^{-5}$)")
    ax.axvline(xi_llr, color="C3", ls="--", lw=1.3, label=r"LLR Cavendish ($\xi<0.013$)")
    ax.axvline(xi_cas, color="purple", ls=":", lw=1.3, label=r"Cassini 95% ($\xi<0.060$)")
    ax.axvspan(xi_llr, 0.3, color="C3", alpha=0.08)

    # Mark reviewer benchmark xi=1e-5 and high-scale H=1e13 GeV
    bm_1e5 = [b for b in lsw["benchmark_table"] if abs(b["xi"] - 1e-5) < 1e-12][0]
    ax.plot(1e-5, bm_1e5["H_inf_GeV"], "C0*", ms=10, mec="k", mew=0.6, zorder=6)
    ax.annotate(r"$\xi=10^{-5}$, $H=0.56$ MeV", xy=(1e-5, bm_1e5["H_inf_GeV"]),
                xytext=(3e-11, 2e1), fontsize=7.5,
                arrowprops=dict(arrowstyle="->", color="k", lw=0.8))
    ax.plot(R["part2a_nonminimal"]["xi_match_H1e13_actual_bf"], 1e13, "C3X", ms=7.5, zorder=6)
    ax.annotate(r"$H=10^{13}$ GeV ($\xi=0.110$)", xy=(R["part2a_nonminimal"]["xi_match_H1e13_actual_bf"], 1e13),
                xytext=(1e-11, 2e4), fontsize=7.2, color="C3",
                arrowprops=dict(arrowstyle="->", color="C3", lw=0.8))
    ax.text(2e-12, H_bbn * 0.03, r"BBN floor $H_{\rm BBN}$", fontsize=7.5)
    ax.text(2e-12, H_bk * 0.04, r"BK18 ceiling $H_{\rm BK18}$", fontsize=7.5)
    ax.set_xlim(1e-12, 0.22)
    ax.set_ylim(1e-31, 1e16)
    ax.set_xlabel(r"Non-minimal coupling $\xi$")
    ax.set_ylabel(r"Inflationary Hubble scale $H_{\rm inf}$ [GeV]")
    ax.set_title(r"Light-field $\frac{1}{2}\xi R\phi^2$ matching: $\sigma_{\rm end}(H_0^{-1}) = \phi_i^{\rm req}$")
    ax.legend(fontsize=6.0, loc="lower left", bbox_to_anchor=(0.01, 0.16), framealpha=0.95)

    # Panel 2: Required e-folds N_forget / N_eq and fluctuation ratios vs xi
    ax2 = axes[1]
    xi_p2 = np.geomspace(1e-7, 0.16, 120)
    tilts = np.array([A.tilt_exact(float(x)) for x in xi_p2])
    N_fgt = np.log(1.0 / (10.0**bf_lp)) / tilts
    N_eq = 1.0 / (2.0 * tilts)
    fluc_k0 = np.sqrt(2.0 * tilts)
    rms_15 = np.sqrt(np.maximum(5.0**(2.0 * tilts) - 1.0, 0.0))

    l1, = ax2.loglog(xi_p2, N_fgt, "C0-", lw=2.0, label=r"$N_{\rm forget}$ ($\phi_{\rm pre}=M_P$)")
    l2, = ax2.loglog(xi_p2, N_eq, "C0--", lw=1.5, label=r"$N_{\rm eq} = 1/(2\gamma)$")
    ax2.axvline(xi_isw, color="C1", ls="--", lw=1.2)
    ax2.axvline(xi_llr, color="C3", ls="--", lw=1.2)
    ax2.axvline(xi_cas, color="purple", ls=":", lw=1.2)
    ax2.set_xlabel(r"Non-minimal coupling $\xi$")
    ax2.set_ylabel(r"Required inflation e-folds $N_{\rm tot}$", color="C0")
    ax2.set_xlim(1e-7, 0.18)
    ax2.set_ylim(1, 1e9)

    ax2r = ax2.twinx()
    l3, = ax2r.loglog(xi_p2, fluc_k0, "C1-", lw=1.8, label=r"$\delta\phi(k_0)/\sigma_{\rm end} = \sqrt{2\gamma}$")
    l4, = ax2r.loglog(xi_p2, rms_15, "C3-.", lw=1.6, label=r"$\mathrm{rms}(\delta\phi/\phi)_{k\in[1,5]a_0 H_0}$")
    ax2r.axhline(lsw["delta_isw_1mode_limit"], color="C1", ls=":", lw=1.1)
    ax2r.set_ylabel(r"Relative fluctuation amplitude $\delta\phi/\phi$", color="C1")
    ax2r.set_ylim(1e-4, 10)
    ax2.set_title("Required duration vs. Hubble-patch inhomogeneity")
    ax2.legend([l1, l2, l3, l4], [l.get_label() for l in (l1, l2, l3, l4)], fontsize=7.0, loc="lower center", bbox_to_anchor=(0.47, 0.02), framealpha=0.95)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig5_nonminimal_lowscale_window.png"), dpi=160)
    plt.close(fig)
    print(f"Wrote 5 figures to {fig_dir}")


if __name__ == "__main__":
    main()
