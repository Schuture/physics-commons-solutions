"""Generate publication-quality summary figures for PC-003873 from data/*.json."""

from __future__ import annotations

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def load(name: str) -> dict:
    with open(os.path.join(DATA, name)) as f:
        return json.load(f)


def make_fig1() -> None:
    d = load("01_theory_and_limiting_cases.json")
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=150)

    # (a) Poschl-Teller exact vs ODE + bounds
    ax = axes[0]
    pt = d["limiting_cases"]["poschl_teller_sweep"]
    ktau = np.array([r["k_tau"] for r in pt])
    M_ex = np.array([r["M_exact"] for r in pt])
    M_ode = np.array([r["M_ode"] for r in pt])
    delta = d["limiting_cases"]["delta"]
    kt_fine = np.logspace(np.log10(0.04), np.log10(25.0), 300)
    # Since (M_crit - delta)/delta = 1/(k*tau)
    ax.loglog(kt_fine, 1.0 / kt_fine, "k-", lw=2.0, label=r"Exact PT: $(M_c-\delta)/\delta=(k\tau)^{-1}$")
    ax.loglog(ktau, (M_ode - delta) / delta, "o", color="#d95f02", ms=6, mfc="none", mew=1.8, label="Riccati ODE (DOP853)")
    # Mark Perryman & Wieczorek tanh-ramp case (lambda_max=3, eps_c=4/3 => k*tau=0.5, (M_c-delta)/delta=2)
    ax.loglog([0.5], [2.0], "D", color="#377eb8", ms=6.2, zorder=5, label=r"Perryman–Wieczorek ($\lambda_{\max}=3,\ \varepsilon_c=4/3$)")
    # Parabola ratio plot? Show ratio M_c/M_parab on inset or skew in panel (b)
    ax.set_xlabel(r"$k\tau$ (pulse width $\times$ half-relaxation rate)")
    ax.set_ylabel(r"Normalized excess threshold $(M_{\rm crit}-\delta)/\delta$")
    ax.set_title(r"(a) Exact $\mathrm{sech}^2$ threshold: impulsive $\leftrightarrow$ slow")
    ax.text(0.055, 4.2, r"Impulsive limit" "\n" r"$I_{\rm imp}=2\sqrt{\delta/\sigma_0}$",
            fontsize=7.8, ha="left", va="top", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax.text(1.8, 0.055, r"Slow/small limit" "\n" r"(matches arXiv:2602.19696)",
            fontsize=7.8, ha="left", va="bottom", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.1, loc="upper right", framealpha=0.92)

    # (b) Cubic heteroclinic: Cor 3.1 diverges while Thm 1 -> Sobolev limit
    ax = axes[1]
    cb = d["limiting_cases"]["cubic_heteroclinic_sweep"]
    eps = np.array([r["eps_tilde"] for r in cb])
    ax.loglog(eps, [r["gamma_ode"] for r in cb], "o", color="#1b9e77", ms=6.5, label="Exact ODE")
    ax.loglog(eps, [r["gamma_schrodinger"] for r in cb], "k-", lw=1.8, label="Theorem 1 (Schrödinger)")
    ax.loglog(eps, [r["gamma_cor31_sinet"] for r in cb], "--", color="#e7298a", lw=1.8, label="Cor. 3.1 (arXiv:2602.19696)")
    ax.loglog(eps, [r["gamma_no_overshoot"] for r in cb], ":", color="#7570b3", lw=1.5, label="No-overshoot boundary")
    ax.axhline(cb[0]["gamma_sobolev_safe_volume"], color="#377eb8", ls="-.", lw=1.5, label=r"Safe-volume $\frac{2}{3}\sqrt{\delta/\sigma_0}$ (HLT 1998)")
    ax.set_xlabel(r"Timescale ratio $\tilde{\epsilon}$ (cubic heteroclinic)")
    ax.set_ylabel(r"Critical coupling $\tilde{\gamma}_c$")
    ax.set_title("(b) Non-small / fast cubic-pulse breakdown of Cor. 3.1")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6.8, loc="lower left", framealpha=0.94)

    # (c) Convergence table
    ax = axes[2]
    gc = d["convergence"]["poschl_teller_grid_convergence"]
    dt = np.array([r["dt"] for r in gc])
    e2 = np.array([r["rel_err_order2"] for r in gc])
    e4 = np.array([r["rel_err_order4"] for r in gc])
    ax.loglog(dt, e2, "s-", color="#377eb8", label="2nd-order FD (slope 2)")
    ax.loglog(dt, e4, "o-", color="#d95f02", label="4th-order FD (slope 4)")
    # Reference slopes
    ax.loglog(dt, e2[0] * (dt / dt[0]) ** 2, "k:", alpha=0.5, lw=1.0)
    ax.loglog(dt, e4[0] * (dt / dt[0]) ** 4, "k--", alpha=0.5, lw=1.0)
    ax.set_xlabel(r"Grid spacing $\Delta t$")
    ax.set_ylabel(r"Relative error $|M_c - M_{\rm exact}| / M_{\rm exact}$")
    ax.set_title(r"(c) Schrödinger convergence ($N=201$–$6401$)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_theorem1_validation.png"), dpi=160)
    plt.close(fig)


def make_fig2() -> None:
    d2 = load("02_amoc_amazon.json")
    d3 = load("03_gis_wais_amoc.json")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=150)

    # (a) AMOC -> Amazon
    ax = axes[0]
    r4 = d2["gamma_c_r1e4"]
    eps = np.array([r["eps"] for r in r4])
    ax.plot(eps, [r["gamma_4d_full"] for r in r4], "o-", color="#1b9e77", lw=2.0, ms=5.5, label=r"4D ODE ($r=10^{-4}$)")
    ax.plot(eps, [r["gamma_thm1_2d"] for r in r4], "k--", lw=1.6, label=r"Theorem 1 ($r=10^{-4}$)")
    ax.plot(eps, [r["gamma_res31_sinet"] for r in r4], ":", color="#e7298a", lw=2.0, label=r"Result 3.1 ($r=10^{-4}$)")
    ax.axhline(r4[0]["gamma_no_overshoot"], color="#7570b3", ls="-.", lw=1.2, label="No-overshoot")
    r2 = d2["gamma_c_r1e2"]
    e2 = np.array([r["eps"] for r in r2])
    ax.plot(e2, [r["gamma_4d"] for r in r2], "s", color="#d95f02", ms=6.5, label=r"4D ODE ($r=10^{-2}$)")
    ax.plot(e2, [r["gamma_thm1"] for r in r2], "x", color="black", ms=8, mew=2.0, label=r"Theorem 1 ($r=10^{-2}$)")
    ax.plot(e2, [r["gamma_res31"] for r in r2], "^", color="#e7298a", ms=6, mfc="none", label=r"Result 3.1 ($r=10^{-2}$)")
    ax.set_xlabel(r"Timescale separation $\epsilon = \theta_{\rm veg}/\theta_{\rm diff}$")
    ax.set_ylabel(r"Critical coupling $\gamma_c$ (mm day$^{-1}$ / unit $Q$)")
    ax.set_title(r"(a) AMOC $\to$ Amazon (arXiv:2602.19696 Sec. 4.1)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper left")

    # (b) GIS -> AMOC
    ax = axes[1]
    sw = d3["part_3a_gis_amoc"]["sweep"]
    eg = np.array([r["eps"] for r in sw])
    ax.plot(eg, [r["gamma_3d"] for r in sw], "o-", color="#1b9e77", lw=2.0, ms=5.5, label="3D ODE (GIS+AMOC)")
    ax.plot(eg, [r["gamma_thm1"] for r in sw], "k--", lw=1.6, label="Theorem 1 (Schrödinger)")
    ax.plot(eg, [r["gamma_res31"] for r in sw], ":", color="#e7298a", lw=2.0, label="Result 3.1 (arXiv:2602.19696)")
    ax.plot(eg, [r["gamma_no_overshoot"] for r in sw], "-.", color="#7570b3", lw=1.2, label="No-overshoot")
    ax.axhline(d3["part_3a_gis_amoc"]["gamma_sobolev_all_speeds"], color="#377eb8", ls="--", lw=1.3,
               label=fr"Safe-volume $\gamma \leq {d3['part_3a_gis_amoc']['gamma_sobolev_all_speeds']:.2f}$ (HLT 1998)")
    ax.axhline(3.8, color="grey", ls=":", lw=1.2, label=r"Ref. $\gamma=3.8$ (window 542 yr)")
    ax.set_xlabel(r"Timescale ratio $\epsilon = \theta_{\rm diff}/\theta_{\rm melt}$")
    ax.set_ylabel(r"Critical coupling $\gamma_c$")
    ax.set_ylim(0, 12.5)
    ax.set_title(r"(b) GIS $\to$ AMOC (arXiv:2602.19696 Sec. 4.2)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_amoc_amazon_and_gis_amoc.png"), dpi=160)
    plt.close(fig)


def make_fig3() -> None:
    d3 = load("03_gis_wais_amoc.json")["part_3b_gis_wais_amoc"]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.5), dpi=150)

    # (a) 5-box Cimatoribus stabilization region (reproduction of Sinet et al. 2024 Fig. 2d)
    ax = axes[0]
    cw = d3["cim_stab_window_PN1000"]
    ps = np.array([r["PS"] for r in cw])
    lo = np.array([r["cim_dt_min"] for r in cw])
    hi = np.array([r["cim_dt_max"] for r in cw])
    mid = np.array([r["cim_dt_mid"] for r in cw])
    hw_t = np.array([r["thm1_half_width"] for r in cw])
    hw_n = np.array([r["no_ov_half_width"] for r in cw])
    ax.fill_betweenx(ps, lo, hi, color="#1b9e77", alpha=0.28, label="5-box safe (repro. ESD 15:859 Fig. 2d)")
    ax.plot(lo, ps, "o-", color="#1b9e77", lw=1.7, ms=3.8)
    ax.plot(hi, ps, "o-", color="#1b9e77", lw=1.7, ms=3.8)
    ax.plot(mid, ps, "s--", color="#00441b", lw=1.4, ms=3.8, label=r"5-box midpoint ($-147$ yr tip $\to -95$ yr)")
    tips = d3["cim_stab_region_tips_PN1000"]
    ax.plot([tips["dt_max_at_PS_min_yr"]], [tips["PS_min_yr"]], "*", color="#e41a1c", ms=10, zorder=5,
            label=fr"Small-$P_S$ tip ({tips['dt_max_at_PS_min_yr']:.0f} yr; pub. $\approx -150$ yr)")
    m_n = hw_n > 0
    if np.any(m_n):
        ax.plot(-hw_n[m_n], ps[m_n], ":", color="#e41a1c", lw=1.5, label="No-overshoot (sym. around 0)")
        ax.plot(hw_n[m_n], ps[m_n], ":", color="#e41a1c", lw=1.5)
    m_t = hw_t > 0
    if np.any(m_t):
        ax.plot(-hw_t[m_t], ps[m_t], "--", color="#377eb8", lw=1.4, label="Thm 1 1D fold (sym. around 0)")
        ax.plot(hw_t[m_t], ps[m_t], "--", color="#377eb8", lw=1.4)
    ax.axvline(0.0, color="grey", lw=0.8, alpha=0.6)
    ax.set_xlabel(r"Peak delay $\Delta t_{\max}$ (yr; $<0$: WAIS peaks before GIS)")
    ax.set_ylabel(r"WAIS collapse duration $P_S$ (yr)")
    ax.set_ylim(0, 1700)
    ax.set_title(r"(a) 5-box AMOC suppression ($P_N=1000$ yr; ESD 15:859 Fig. 2d)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=6.8, loc="lower right", framealpha=0.92)

    # (b) Rate scaling of midpoint in 5-box vs linearized differential lag & internal same-box ablation
    ax = axes[1]
    rs = d3["cim_rate_scaling_lag_shift"]
    r_vals = np.array([r["r_scale"] for r in rs])
    m_vals = np.array([r["dt_mid_norm"] for r in rs])
    tau_diff = d3["cim_impulse_lag"]["excess_lag_S_minus_N_yr"]
    ax.plot(r_vals, m_vals, "o-", color="#d95f02", lw=2.0, ms=6.5,
            label=r"5-box midpoint $\Delta t_{\max}^{\rm mid}(r)$ (ext. ESD 15:859 Fig. 4)")
    r_line = np.linspace(0.0, 0.62, 100)
    ax.plot(r_line, -tau_diff * r_line, "--", color="#377eb8", lw=1.8,
            label=fr"Linearized lag $-r(\tau_S-\tau_N) = -{tau_diff:.1f}\,r$ yr")
    sb = d3["cim_same_box_ablation_PN1000"]
    sb_1000 = [r for r in sb if abs(r["PS"] - 1000.0) < 1e-6]
    if sb_1000:
        ax.plot([1.0], [sb_1000[0]["same_box_dt_mid"]], "D", color="#1b9e77", ms=8.5, zorder=5,
                label=fr"5-box same-box ablation ($F_S=0$, mid {sb_1000[0]['same_box_dt_mid']:+.1f} yr)")
    ax.axhline(0.0, color="k", ls=":", lw=1.2, label="Thm 1 1D-fold parity (0 yr)")
    ax.set_xlabel(r"Forcing rate scaling $r$ (normalized to $P_N=P_S=1000$ yr)")
    ax.set_ylabel(r"Window midpoint $\Delta t_{\max}^{\rm mid}$ (normalized yr)")
    ax.set_xlim(0.0, 1.06)
    ax.set_ylim(-120, 25)
    ax.set_title(r"(b) Dynamical origin of 5-box negative shift ($\tau_S-\tau_N=+190.4$ yr)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.3, loc="lower left", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_competing_gis_wais.png"), dpi=160)
    plt.close(fig)


def make_fig4() -> None:
    d4 = load("04_bidirectional_gis_amoc.json")
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4), dpi=150)

    # (a) Theorem 2 divergence + exact fold shift
    ax = axes[0]
    dv = d4["theorem2_checks"]["fold_divergence_eps16_dT3"]
    dF = np.array([r["F_c_minus_nu"] for r in dv])
    tr = np.array([r["tau_eff_ratio"] for r in dv])
    ax.loglog(dF, tr, "o-", color="#d95f02", lw=2.0, ms=6, label=r"$\tau_{\rm eff}/\tau_{\rm melt}$ (exact Thm 2)")
    c_asy = dv[-1]["product_tau_sqrt_dF"]
    ax.loglog(dF, c_asy / np.sqrt(dF), "k--", lw=1.4, label=fr"${c_asy:.3f}\,(F_c-\nu)^{{-1/2}}$")
    ax.set_xlabel(r"Distance to AMOC fold $F_c - \nu$")
    ax.set_ylabel(r"Effective GIS timescale ratio $\tau_{\rm eff}/\tau_{\rm melt}$")
    ax.set_title(r"(a) Diverging GIS inertia ($\epsilon=1.6, \Delta T_{\rm off}=3\,^\circ$C)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)

    # (b) Critical GIS overshoot duration (lowest tipping D_T) + re-entrant rescue markers
    ax = axes[1]
    cd = d4["critical_duration_curves"]
    Tp = np.array([r["T_peak"] for r in cd])
    ax.plot(Tp, [r["D_T_poschl_teller_yr"] for r in cd], "k--", lw=1.6, label=r"Thm 1 PT ($\Delta T_{\rm off}=0$)")
    ax.plot(Tp, [r["D_T_uncoupled_yr"] for r in cd], "o-", color="#e41a1c", lw=1.8, ms=5, label=r"Uncoupled ODE ($0\,^\circ$C)")
    for dTo, col in [(1, "#feb24c"), (2, "#377eb8"), (3, "#1b9e77"), (4, "#54278f")]:
        ys = np.array([r[f"dT{dTo}"]["first_tip_yr"] if r[f"dT{dTo}"]["first_tip_yr"] is not None else np.nan for r in cd], dtype=float)
        rs = np.array([r[f"dT{dTo}"]["reentry_rescue_yr"] if r[f"dT{dTo}"]["reentry_rescue_yr"] is not None else np.nan for r in cd], dtype=float)
        ax.plot(Tp, ys, "s-", color=col, lw=1.7, ms=5.0, label=fr"$\Delta T_{{\rm off}}={dTo}\,^\circ$C (1st tip)")
        if np.any(np.isfinite(rs)):
            ax.plot(Tp, rs, "^", color=col, ms=6.0, mfc="white", mew=1.5)
    # Legend marker for re-entrant rescue triangles
    ax.plot([], [], "^", color="k", ms=5.5, mfc="white", mew=1.3, label=r"Re-entrant rescue ($\Delta$)")
    ax.set_xlabel(r"Peak global warming $T_{\rm peak}$ ($^\circ$C)")
    ax.set_ylabel(r"Overshoot duration $D_T$ (yr)")
    ax.set_ylim(400, 3550)
    ax.set_title(r"(b) First tip & rescue ($\epsilon=1.6, \theta_{\rm melt}=112.5$ yr)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=6.5, loc="upper right", ncol=2, framealpha=0.94)

    # (c) Phase diagram in (T_peak, D_T) at eps=1.6, dT_off=3.0 C (symmetric) — pcolormesh on exact bin edges
    ax = axes[2]
    grid = d4["phase_eps16_dT3_sym"]
    Tps = np.array(sorted({r["T_peak"] for r in grid}), dtype=float)
    DTs = np.array(sorted({r["D_T_yr"] for r in grid}), dtype=float)
    def edges(v):
        e = np.empty(len(v) + 1)
        e[1:-1] = 0.5 * (v[:-1] + v[1:])
        e[0] = v[0] - 0.5 * (v[1] - v[0])
        e[-1] = v[-1] + 0.5 * (v[-1] - v[-2])
        return e
    cmap_dict = {
        "00_neither": 0,
        "00_pre_suppressed": 1,
        "10_gis_only": 2,
        "10_gis_only_safe_amoc_ov": 3,
        "01_amoc_rescue": 4,
        "11_cascade": 5,
    }
    labels_short = ["Neither", "Pre-supp.", "GIS only", "GIS+safe AMOC", "AMOC rescue", "Cascade"]
    colors = ["#deebf7", "#74c476", "#fb6a4a", "#fdae6b", "#9e9ac8", "#67000d"]
    Z = np.zeros((len(DTs), len(Tps)), dtype=int)
    for r in grid:
        Z[int(np.where(DTs == r["D_T_yr"])[0][0]), int(np.where(Tps == r["T_peak"])[0][0])] = cmap_dict[r["regime"]]
    ax.pcolormesh(edges(Tps), edges(DTs), Z, cmap=ListedColormap(colors), vmin=-0.5, vmax=5.5, edgecolors="white", linewidth=0.5)
    ax.set_xticks(Tps)
    ax.set_xticklabels([f"{x:.1f}" for x in Tps], fontsize=7.2)
    ax.set_yticks(DTs)
    ax.set_yticklabels([f"{int(y)}" for y in DTs], fontsize=7.5)
    ax.set_xlabel(r"Peak warming $T_{\rm peak}$ ($^\circ$C)")
    ax.set_ylabel(r"Overshoot duration $D_T$ (yr)")
    ax.set_title(r"(c) Regimes ($\epsilon=1.6, \theta_{\rm melt}=112.5$ yr, $\Delta T_{\rm off}=3\,^\circ$C)")
    handles = [plt.Rectangle((0, 0), 1, 1, color=colors[i], label=labels_short[i]) for i in sorted(np.unique(Z))]
    ax.legend(handles=handles, fontsize=6.8, loc="lower left", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig4_bidirectional_gis_amoc.png"), dpi=160)
    plt.close(fig)


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated fig1–fig4 in", HERE)


if __name__ == "__main__":
    main()
