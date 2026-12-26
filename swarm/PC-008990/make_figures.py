"""Generate 4 publication-quality figures for PC-008990."""

from __future__ import annotations

import json
import math
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ebm_pdi_mhd as ebm


def _style():
    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.6,
        "legend.fontsize": 7.6,
        "figure.dpi": 150,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "lines.linewidth": 1.7,
    })


def make_fig1(spaw: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.4, 8.2))

    # (a) Exact analytical f_work(M_A, alpha)
    ax = axs[0, 0]
    rm = spaw["regime_map"]
    MA = np.array(rm["MA_grid"])
    al = np.array(rm["alpha_grid"])
    Z = np.array(rm["f_work_map"])
    X, Y = np.meshgrid(MA, al, indexing="ij")
    cf = ax.contourf(X, Y, Z, levels=np.linspace(0.0, 1.0, 11), cmap="viridis")
    cs = ax.contour(X, Y, Z, levels=[0.2, 0.333, 0.5, 0.667, 0.8], colors=["white", "cyan", "yellow", "orange", "red"], linewidths=1.5)
    ax.clabel(cs, fmt=lambda v: f"{v*100:.0f}%", fontsize=7.8)
    aw = (3.0 * MA + 1.0) / (MA + 1.0)
    ax.plot(MA, aw, "w--", lw=1.8, label=r"Undamped WKB $\alpha_{\rm WKB}=(3M_A+1)/(M_A+1)$")
    ax.axvline(1.0, color="white", ls=":", lw=1.1)
    ax.set_xscale("log")
    ax.set_ylim(1.05, 8.0)
    ax.set_xlabel(r"Alfvén Mach number $M_A = u / v_A$")
    ax.set_ylabel(r"Wave-energy decay exponent $\alpha = -d\ln\mathcal{E}_w/d\ln r$")
    ax.set_title(r"(a) Exact local mechanical-work fraction $f_{\rm work}(M_A,\alpha)$")
    fig.colorbar(cf, ax=ax, label=r"$f_{\rm work} = 1 - f_{\rm heat}$")
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.8)

    # (b) Local f_work(r) profiles across Badman+2026 & Rivera+2024
    ax = axs[0, 1]
    for key, lbl, col, ls in [
        ("badman_exp30", r"Badman+26 exp $L_d=30\,R_\odot$", "#1f77b4", "-"),
        ("badman_exp60", r"Badman+26 exp $L_d=60\,R_\odot$", "#2ca02c", "-"),
        ("badman_pow15", r"Badman+26 power $\Gamma_0=1.5$", "#d62728", "-"),
        ("badman_kolm05", r"Badman+26 Kolm. $C=0.5$", "#9467bd", "--"),
        ("rivera_pow10", r"Rivera+24 power $\Gamma_0=1.0$", "#ff7f0e", "-."),
    ]:
        p = spaw["profiles"][key]
        ax.semilogx(p["r_rs_prof"], p["f_work_loc_prof"], ls=ls, color=col, label=lbl)
    ax.axhline(1.0 / 3.0, color="gray", ls=":", lw=1.0, label=r"$M_A\gg 1, \alpha\to\infty$ floor ($1/3$)")
    ax.axhline(0.20, color="k", ls=":", lw=0.8, label=r"$M_A=1, \alpha\to\infty$ floor ($1/5$)")
    ax.set_xlabel(r"Heliocentric distance $r$ ($R_\odot$)")
    ax.set_ylabel(r"Local $f_{\rm work}(r)$")
    ax.set_ylim(0, 1.02)
    ax.set_title("(b) Radial work fraction along PSP/SolO streams")
    ax.legend(fontsize=7.0, loc="best")

    # (c) MC observational envelopes
    ax = axs[1, 0]
    mc = spaw["monte_carlo"]
    labels = [
        "Rivera+24\n(phys. $\\Delta W_w$)",
        "Badman+26\n(power $0.5$–$2.5$)",
        "Badman+26\n(exp $20$–$100\\,R_\\odot$)",
        "Rivera+24\n($W_{wp}/(W_{wp}+W_{th})$)",
    ]
    stats = [
        mc["rivera2024_fast_stream"]["f_work_phys_constrained_27"],
        mc["badman2026_pch_stream"]["mc_power_Ld_0.5_2.5_f_work"],
        mc["badman2026_pch_stream"]["mc_exp_Ld_20_100Rs_f_work"],
        mc["rivera2024_fast_stream"]["wp_over_wp_plus_wth"],
    ]
    yi = np.arange(len(labels))
    meds = [s["median"] for s in stats]
    err_lo = [s["median"] - s["p16"] for s in stats]
    err_hi = [s["p84"] - s["median"] for s in stats]
    err_lo90 = [s["median"] - s["p05"] for s in stats]
    err_hi90 = [s["p95"] - s["median"] for s in stats]
    ax.errorbar(meds, yi, xerr=[err_lo90, err_hi90], fmt="none", ecolor="#bbbbbb", elinewidth=3.5, capsize=0, label="5–95th pct")
    ax.errorbar(meds, yi, xerr=[err_lo, err_hi], fmt="o", color="#1f77b4", ecolor="#1f77b4", elinewidth=2.0, capsize=4, label="Median & 16–84th pct")
    ax.axvline(0.50, color="gray", ls="--", lw=1.0)
    ax.axvline(1.0 / 3.0, color="red", ls=":", lw=1.0, label=r"$1/3$ floor")
    ax.set_yticks(yi)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.0)
    ax.set_xlabel(r"Integrated mechanical-work fraction $f_{\rm work} = 1 - f_{\rm heat}$")
    ax.set_title("(c) Monte Carlo envelopes ($N=10^5$ Rivera+24; 400 ODE Badman+26)")
    ax.legend(fontsize=7.2, loc="lower right")

    # (d) Ding+2026 SPAW naive vs transverse-only ratio
    ax = axs[1, 1]
    sc = spaw["monte_carlo"]["ding2026_spaw_correction"]
    # Remove duplicate peak cap
    seen = set()
    th, rat = [], []
    for row in sc:
        k = round(row["theta_max_deg"], 1)
        if k not in seen:
            seen.add(k)
            th.append(row["theta_max_deg"])
            rat.append((row["naive_total_over_spaw_pw"] - 1.0) * 100.0)
    ax.plot(th, rat, "o-", color="#d62728", markersize=6.0)
    for t_, r_ in zip(th, rat):
        ax.annotate(f"+{r_:.1f}%", (t_, r_), textcoords="offset points", xytext=(-4, 7), fontsize=7.6)
    ax.set_xlabel(r"SPAW max deflection angle $\theta_{\max}$ (deg)")
    ax.set_ylabel(r"Naive $\delta B^2 / \delta B_\perp^2 - 1$ (%)")
    ax.set_title(r"(d) Ding+2026 overestimate from including $\delta B_r$ in $p_w, S_w$")

    fig.suptitle("PC-008990 Part 1: Exact SPAW Wave-Action Partition & Observational Envelopes", fontsize=12, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.915])
    fig.savefig(out_dir / "fig1_spaw_wkb_regime_and_obs.png")
    plt.close(fig)


def make_fig2(res: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.4, 8.2))

    # (a) Derby (1978) linear PDI benchmark
    ax = axs[0, 0]
    Ks = np.linspace(0.2, 3.2, 200)
    cols = ["#1f77b4", "#ff7f0e", "#2ca02c"]
    for c, col in zip(res["derby1978_benchmark"]["cases"], cols):
        gs = [ebm.exact_pdi_growth_rate(float(k), c["eta0"], c["beta_p"]) for k in Ks]
        ax.plot(Ks, gs, color=col, label=rf"Exact $\eta_0={c['eta0']:.1f},\beta_p={c['beta_p']:.1f}$")
        ax.scatter([c["K_peak"]], [c["gamma_mhd_measured"]], color=col, marker="D", s=55, zorder=6,
                   label=rf"MHD $\gamma={c['gamma_mhd_measured']:.3f}$ ({c['rel_err']*100:.1f}%)")
    ax.set_xlabel(r"Acoustic wavenumber $K = k / k_0$")
    ax.set_ylabel(r"PDI growth rate $\gamma / \omega_0$")
    ax.set_title("(a) Derby (1978) linear PDI benchmark")
    ax.legend(fontsize=6.9, loc="upper right")

    # (b) Exact comoving wave budget time evolution (beta=0.15, eta0=0.6, tau=80)
    ax = axs[0, 1]
    r = res["runs"]["beta_0.15_eta0.6_tau80"]
    h = r["history"]
    t = np.array(h["t"])
    Ew0 = r["Ew0"]
    ax.plot(t, (Ew0 - np.array(h["VE_w"])) / Ew0, "k-", label=r"Total wave loss $\Delta\mathcal{E}_w$")
    ax.plot(t, np.array(h["W_exp_perp"]) / Ew0, "#1f77b4", label=r"Mean-flow work $W_{\rm exp,\perp}$")
    ax.plot(t, np.array(h["W_wp_to_x"]) / Ew0, "#ff7f0e", label=r"Ponderomotive $\to$ comp. $W_{wp\to x}$")
    ax.plot(t, np.array(h["Q_heat_perp"]) / Ew0, "#d62728", label=r"Direct $\perp$ heating $Q_\perp$")
    ax.plot(t, np.array(h["Q_heat_par"]) / Ew0, "#9467bd", ls="--", label=r"Compressive heating $Q_\parallel$")
    ax.set_xlabel(r"Time $t\,\omega_0$")
    ax.set_ylabel(r"Cumulative energy / $\mathcal{E}_w(0)$")
    ax.set_title(r"(b) Exact EBM wave budget ($\beta_p=0.15,\eta_0=0.6,\tau_{\rm exp}=80$)")
    ax.legend(fontsize=7.2, loc="upper left")

    # (c) Density rms & d|B| rms evolution across polarizations
    ax = axs[1, 0]
    for key, lbl, col, ls in [
        ("pol_circular_pure_out", "Circular ($\\sigma_c=1$)", "#1f77b4", "-"),
        ("pol_arc_sb_pure_out", "Arc-polarized SB", "#d62728", "-"),
        ("pol_linear_pure_out", "Linear ($\\delta|B|\\ne 0$)", "#2ca02c", "--"),
        ("ch_balanced_in1.0", "Balanced ($\\sigma_c=0$)", "#9467bd", "-."),
    ]:
        rr = res["runs"][key]
        ax.plot(rr["history"]["t"], rr["history"]["rho_rms"], ls=ls, color=col, label=f"{lbl}: $\\delta\\rho/\\rho$")
    ax.set_xlabel(r"Time $t\,\omega_0$")
    ax.set_ylabel(r"Density fluctuation $\delta\rho_{\rm rms} / \rho_0$")
    ax.set_title(r"(c) Compressive density fluctuations ($\beta_p=0.20,\eta_0=0.6,\tau=80$)")
    ax.legend(fontsize=7.2, loc="upper left")

    # (d) Cross-helicity sigma_c(t) & d|B| rms evolution
    ax = axs[1, 1]
    for key, lbl, col, ls in [
        ("beta_0.05_eta0.6_tau80", r"$\beta_p=0.05$", "#d62728", "-"),
        ("beta_0.15_eta0.6_tau80", r"$\beta_p=0.15$", "#ff7f0e", "-"),
        ("beta_0.30_eta0.6_tau80", r"$\beta_p=0.30$", "#2ca02c", "-"),
        ("beta_0.60_eta0.6_tau80", r"$\beta_p=0.60$", "#1f77b4", "-"),
        ("beta_1.00_eta0.6_tau80", r"$\beta_p=1.00$", "#9467bd", "-"),
    ]:
        rr = res["runs"][key]
        ax.plot(rr["history"]["t"], rr["history"]["sigma_c"], ls=ls, color=col, label=lbl)
    ax.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"Time $t\,\omega_0$")
    ax.set_ylabel(r"Normalized cross-helicity $\sigma_c$")
    ax.set_title(r"(d) PDI Alfvénicity decay vs. plasma $\beta_p$ ($\eta_0=0.6,\tau=80$)")
    ax.legend(fontsize=7.3, loc="lower left")

    fig.suptitle("PC-008990 Part 2: 1D Compressible Expanding-Box MHD Parametric Decay", fontsize=12, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.915])
    fig.savefig(out_dir / "fig2_ebm_derby_and_timeseries.png")
    plt.close(fig)


def _stacked_bars(ax, labels, runs_list, title):
    xi = np.arange(len(labels))
    fw = np.array([r["f_work_of_dEw"] for r in runs_list])
    qp = np.array([r["f_heat_perp_of_dEw"] for r in runs_list])
    qpar = np.array([r["f_heat_par_of_dEw"] for r in runs_list])
    rem = np.maximum(0.0, 1.0 - fw - qp - qpar)
    ax.bar(xi, fw * 100, color="#1f77b4", label=r"Work $W_{\rm exp,\perp}$")
    ax.bar(xi, qp * 100, bottom=fw * 100, color="#d62728", label=r"$\perp$ heat $Q_\perp$")
    ax.bar(xi, qpar * 100, bottom=(fw + qp) * 100, color="#ff7f0e", label=r"Comp. heat $Q_\parallel$")
    ax.bar(xi, rem * 100, bottom=(fw + qp + qpar) * 100, color="#9467bd", label=r"Un-diss. comp.")
    # Overlay compressive pathway marker
    fcomp = np.array([r["f_comp_path_of_dEw"] * 100 for r in runs_list])
    ax.plot(xi, fcomp, "ko--", markersize=5, lw=1.2, label=r"Comp. path $W_{wp\to x}$")
    ax.set_xticks(xi)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel(r"Share of wave energy loss $\Delta\mathcal{E}_w$ (%)")
    ax.set_ylim(0, 108)
    ax.set_title(title, fontsize=9.8)


def make_fig3(res: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.4, 8.0))
    runs = res["runs"]

    _stacked_bars(
        axs[0, 0],
        ["0.05", "0.15", "0.30", "0.60", "1.00"],
        [runs[f"beta_{b:.2f}_eta0.6_tau80"] for b in (0.05, 0.15, 0.30, 0.60, 1.00)],
        r"(a) Partition vs. plasma $\beta_p$ ($\eta_0=0.6,\tau_{\rm exp}=80$)",
    )
    axs[0, 0].set_xlabel(r"Plasma beta $\beta_p$")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, ncol=5, fontsize=8.0, loc="upper center", bbox_to_anchor=(0.5, 0.955))

    _stacked_bars(
        axs[0, 1],
        ["0.30", "0.60", "1.00", "1.40"],
        [runs[f"eta_{e:.2f}_beta0.2_tau80"] for e in (0.30, 0.60, 1.00, 1.40)],
        r"(b) Partition vs. pump amplitude $\eta_0$ ($\beta_p=0.2,\tau_{\rm exp}=80$)",
    )
    axs[0, 1].set_xlabel(r"Initial amplitude $\eta_0 = \delta B_0 / B_0$")

    _stacked_bars(
        axs[1, 0],
        ["No exp.", r"$\tau=200$", r"$\tau=80$", r"$\tau=30$"],
        [runs[k] for k in ("exp_noexp_eta0.6_beta0.2", "exp_tau200_eta0.6_beta0.2", "exp_tau80_eta0.6_beta0.2", "exp_tau30_eta0.6_beta0.2")],
        r"(c) Partition vs. expansion timescale $\tau_{\rm exp}\omega_0$ ($\eta_0=0.6,\beta_p=0.2$)",
    )

    _stacked_bars(
        axs[1, 1],
        ["Circ.\n$\\sigma_c=1$", "Arc\nSB", "Linear\n$\\delta|B|>0$", "Part.\nin=0.5", "Bal.\n$\\sigma_c=0$"],
        [runs[k] for k in ("pol_circular_pure_out", "pol_arc_sb_pure_out", "pol_linear_pure_out", "ch_partial_in0.5", "ch_balanced_in1.0")],
        r"(d) Polarization & cross-helicity ablation ($\eta_0=0.6,\beta_p=0.2,\tau=80$)",
    )

    fig.suptitle(r"PC-008990: 1D Expanding-Box MHD Energy Partition & Compressive Share ($t_{\rm end}\omega_0=120$)", fontsize=11.8, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.915])
    fig.savefig(out_dir / "fig3_ebm_partition_sweeps.png")
    plt.close(fig)


def make_fig4(spaw: dict, res: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(1, 3, figsize=(14.4, 4.4))

    # (a) SPAW ODE grid convergence
    ax = axs[0]
    sc = spaw["convergence"]
    ax.semilogx([r["n_pts"] for r in sc], [r["f_work"] for r in sc], "o-", color="#1f77b4", label=r"$f_{\rm work}$ (Badman exp30)")
    ax.set_xlabel(r"Radial grid points $N_r$")
    ax.set_ylabel(r"$f_{\rm work}$", color="#1f77b4")
    axr = ax.twinx()
    axr.loglog([r["n_pts"] for r in sc], [r["budget_rel_err"] for r in sc], "s--", color="#d62728", label="Budget rel. err")
    axr.set_ylabel("Budget rel. err", color="#d62728")
    ax.set_title("(a) Stage-1 WKB ODE convergence")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = axr.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.3, loc="center right")

    # (b) EBM grid / dt / box convergence
    ax = axs[1]
    cv = res["convergence"]
    grid_rows = [r for r in cv if r["label"] in ("N_256", "N_512_base", "N_1024_fine", "dt_0.008", "box_M8")]
    xi = np.arange(len(grid_rows))
    ax.plot(xi, [r["f_work"] for r in grid_rows], "o-", color="#1f77b4", label=r"$f_{\rm work}$")
    ax.plot(xi, [r["f_heat"] for r in grid_rows], "s--", color="#d62728", label=r"$f_{\rm heat}$")
    ax.plot(xi, [r["f_comp_path"] for r in grid_rows], "^:", color="#ff7f0e", label=r"$f_{\rm comp,path}$")
    ax.set_xticks(xi)
    ax.set_xticklabels([r["label"].replace("_", "\n") for r in grid_rows], fontsize=7.5)
    ax.set_ylabel("Fraction of $\\Delta\\mathcal{E}_w$")
    ax.set_ylim(0, 0.75)
    ax.set_title(r"(b) EBM grid, $\Delta t$, & box-length convergence")
    ax.legend(fontsize=7.3, loc="best")

    # (c) Dissipation convergence (mu_v = eta_res)
    ax = axs[2]
    drows = sorted([r for r in cv if r["label"] in ("diss_2e-3", "N_512_base", "diss_8e-3")], key=lambda z: z["mu_v"])
    xs = [r["mu_v"] for r in drows]
    ax.semilogx(xs, [r["f_work"] for r in drows], "o-", color="#1f77b4", label=r"$f_{\rm work}$")
    ax.semilogx(xs, [r["f_heat"] for r in drows], "s--", color="#d62728", label=r"$f_{\rm heat}$")
    ax.semilogx(xs, [r["f_comp_path"] for r in drows], "^:", color="#ff7f0e", label=r"$f_{\rm comp,path}$")
    ax.set_xlabel(r"Diffusivity $\mu_v = \eta_{\rm res}$")
    ax.set_ylabel("Fraction of $\\Delta\\mathcal{E}_w$")
    ax.set_ylim(0, 0.75)
    ax.set_title(r"(c) EBM viscosity/resistivity sensitivity")
    ax.legend(fontsize=7.3, loc="best")

    fig.suptitle("PC-008990: Numerical Convergence & Dissipation-Coefficient Sensitivity", fontsize=11.8, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(out_dir / "fig4_convergence_PC008990.png")
    plt.close(fig)


def main():
    _style()
    base = pathlib.Path("submission/PC-008990")
    spaw = json.loads((base / "data" / "spaw_wkb_results.json").read_text())
    res = json.loads((base / "data" / "ebm_pdi_results.json").read_text())
    make_fig1(spaw, base)
    make_fig2(res, base)
    make_fig3(res, base)
    make_fig4(spaw, res, base)
    print("Generated 4 figures in", base)


if __name__ == "__main__":
    main()
