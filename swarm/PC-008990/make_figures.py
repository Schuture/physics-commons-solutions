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
        "font.size": 9.1,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.4,
        "legend.fontsize": 7.3,
        "figure.dpi": 150,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "lines.linewidth": 1.65,
    })


def make_fig1(spaw: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.6, 8.4))

    # (a) Exact analytical f_work(M_A, alpha)
    ax = axs[0, 0]
    rm = spaw["regime_map"]
    MA = np.array(rm["MA_grid"])
    al = np.array(rm["alpha_grid"])
    Z = np.array(rm["f_work_map"])
    X, Y = np.meshgrid(MA, al, indexing="ij")
    cf = ax.contourf(X, Y, Z, levels=np.linspace(0.0, 1.0, 11), cmap="viridis")
    cs = ax.contour(
        X, Y, Z,
        levels=[0.2, 0.333, 0.5, 0.667, 0.8],
        colors=["white", "cyan", "yellow", "orange", "red"],
        linewidths=1.5,
    )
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
    ax.legend(loc="upper left", fontsize=6.9, framealpha=0.8)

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
    ax.legend(fontsize=6.9, loc="best")

    # (c) MC observational envelopes + Rivera+24 central ratio & positivity-only comparison
    ax = axs[1, 0]
    mc = spaw["monte_carlo"]
    riv = mc["rivera2024_fast_stream"]
    central_riv = riv["f_work_central_ratio"]
    labels = [
        "Rivera+24\n(pos. $\\Delta W_w>0$)",
        "Rivera+24\n(cut $\\Delta W_w\\geq W_{wp}$)",
        "Badman+26\n(power $0.5$–$2.5$)",
        "Badman+26\n(exp $20$–$100\\,R_\\odot$)",
        "Rivera+24\n($W_{wp}/(W_{wp}+W_{th})$)",
    ]
    stats = [
        riv["f_work_positivity_only_27"],
        riv["f_work_phys_constrained_27"],
        mc["badman2026_pch_stream"]["mc_power_Ld_0.5_2.5_f_work"],
        mc["badman2026_pch_stream"]["mc_exp_Ld_20_100Rs_f_work"],
        riv["wp_over_wp_plus_wth"],
    ]
    yi = np.arange(len(labels))
    meds = [s["median"] for s in stats]
    err_lo = [s["median"] - s["p16"] for s in stats]
    err_hi = [s["p84"] - s["median"] for s in stats]
    err_lo90 = [s["median"] - s["p05"] for s in stats]
    # Clip visual 95th bar of positivity-only row at x=1.08 with arrow annotation
    x_cap = 1.08
    err_hi90 = [min(s["p95"], x_cap) - s["median"] for s in stats]
    ax.errorbar(
        meds, yi, xerr=[err_lo90, err_hi90],
        fmt="none", ecolor="#bbbbbb", elinewidth=3.5, capsize=0, label="5–95th pct",
    )
    ax.errorbar(
        meds, yi, xerr=[err_lo, err_hi],
        fmt="o", color="#1f77b4", ecolor="#1f77b4", elinewidth=2.0, capsize=4,
        label="Gaussian MC med & 16–84th",
    )
    # Show Rivera+24 central value ratio (1.88/3.9 = 0.482) directly on both Rivera rows
    ax.scatter(
        [central_riv, central_riv], [0, 1],
        marker="D", s=46, color="#d62728", zorder=6,
        label=f"Rivera+24 central 1.88/3.9 = {central_riv:.3f}",
    )
    ax.annotate(
        f"p95 = {stats[0]['p95']:.2f} →", (1.06, 0.0),
        xytext=(0.82, 0.28), fontsize=6.9, color="#555555",
    )
    ax.axvline(1.0, color="k", ls="-", lw=0.8, alpha=0.5)
    ax.axvline(0.50, color="gray", ls="--", lw=1.0)
    ax.axvline(1.0 / 3.0, color="red", ls=":", lw=1.0, label=r"$1/3$ floor")
    ax.set_yticks(yi)
    ax.set_yticklabels(labels, fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(0, x_cap)
    ax.set_xlabel(r"Integrated mechanical-work fraction $f_{\rm work}$")
    ax.set_title("(c) Observational envelopes & Rivera+24 Gaussian-cut shift")
    ax.legend(fontsize=6.6, loc="lower right", framealpha=0.9)

    # (d) Ding+2026 SPAW naive vs transverse-only ratio
    ax = axs[1, 1]
    sc = spaw["monte_carlo"]["ding2026_spaw_correction"]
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
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_dir / "fig1_spaw_wkb_regime_and_obs.png")
    plt.close(fig)


def make_fig2(res: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.6, 8.4))

    # (a) Derby (1978) linear PDI benchmark
    ax = axs[0, 0]
    Ks = np.linspace(0.2, 3.2, 200)
    cols = ["#1f77b4", "#ff7f0e", "#2ca02c"]
    for c, col in zip(res["derby1978_benchmark"]["cases"], cols):
        gs = [ebm.exact_pdi_growth_rate(float(k), c["eta0"], c["beta_p"]) for k in Ks]
        ax.plot(Ks, gs, color=col, label=rf"Exact $\eta_0={c['eta0']:.1f},\beta_p={c['beta_p']:.1f}$")
        ax.scatter(
            [c["K_peak"]], [c["gamma_mhd_measured"]], color=col, marker="D", s=55, zorder=6,
            label=rf"MHD $\gamma={c['gamma_mhd_measured']:.3f}$ ({c['rel_err']*100:.1f}%)",
        )
    ax.set_xlabel(r"Acoustic wavenumber $K = k / k_0$")
    ax.set_ylabel(r"PDI growth rate $\gamma / \omega_0$")
    ax.set_title("(a) Derby (1978) linear PDI benchmark")
    ax.legend(fontsize=6.7, loc="upper right")

    # (b) Exact comoving wave budget time evolution at baseline vs no-PDI damped pump
    ax = axs[0, 1]
    r = res["runs"]["eta_0.60_beta0.2_tau80"]
    h = r["history"]
    t = np.array(h["t"])
    Ew0 = r["Ew0"]
    nu = r["params"]["mu_v"]
    tau = r["params"]["tau_exp"]
    # Analytic no-PDI damped pump cumulative curves at each diagnostic time
    W_p = np.array([ebm.damped_pump_baseline(nu, tau, float(tt))["W_pump_over_E0"] if tt > 0 else 0.0 for tt in t])
    Q_p = np.array([ebm.damped_pump_baseline(nu, tau, float(tt))["Q_pump_over_E0"] if tt > 0 else 0.0 for tt in t])
    ax.plot(t, (Ew0 - np.array(h["VE_w"])) / Ew0, "k-", label=r"Total wave loss $\Delta\mathcal{E}_w$")
    ax.plot(t, np.array(h["W_exp_perp"]) / Ew0, "#1f77b4", label=r"Work $W_{\rm exp,\perp}$ (EBM)")
    ax.plot(t, W_p, "#1f77b4", ls=":", lw=1.4, label=r"No-PDI pump work $W_{\rm pump}$")
    ax.plot(t, np.array(h["Q_heat_perp"]) / Ew0, "#d62728", label=r"Direct $\perp$ heat $Q_\perp$ (EBM)")
    ax.plot(t, Q_p, "#d62728", ls=":", lw=1.4, label=r"No-PDI pump heat $Q_{\rm pump}$")
    ax.plot(t, np.array(h["W_wp_to_x"]) / Ew0, "#ff7f0e", label=r"Comp. path $W_{wp\to x}$")
    ax.plot(t, np.array(h["Q_heat_par"]) / Ew0, "#9467bd", ls="--", label=r"Comp. heat $Q_\parallel$")
    ax.set_xlabel(r"Time $t\,\omega_0$")
    ax.set_ylabel(r"Cumulative energy / $\mathcal{E}_w(0)$")
    ax.set_title(r"(b) Baseline EBM vs. damped pump ($\beta_p=0.2,\eta_0=0.6,\tau=80,\nu=4\times 10^{-3}$)", fontsize=9.1)
    ax.legend(fontsize=6.5, loc="upper left", ncol=2)

    # (c) Density rms evolution across polarizations (explicitly noting nu)
    ax = axs[1, 0]
    for key, lbl, col, ls in [
        ("pol_circular_pure_out", r"Circ. ($\sigma_c=1, \nu=4\times 10^{-3}$)", "#1f77b4", "-"),
        ("pol_circular_mv8e-3", r"Circ. ($\sigma_c=1, \nu=8\times 10^{-3}$)", "#17becf", ":"),
        ("pol_arc_sb_pure_out", r"Arc SB ($\nu=8\times 10^{-3}$)", "#d62728", "-"),
        ("pol_linear_pure_out", r"Linear ($\delta|B|\ne 0, \nu=8\times 10^{-3}$)", "#2ca02c", "--"),
        ("ch_balanced_in1.0", r"Balanced ($\sigma_c=0, \nu=8\times 10^{-3}$)", "#9467bd", "-."),
    ]:
        rr = res["runs"][key]
        ax.plot(rr["history"]["t"], rr["history"]["rho_rms"], ls=ls, color=col, label=lbl)
    ax.set_xlabel(r"Time $t\,\omega_0$")
    ax.set_ylabel(r"Density fluctuation $\delta\rho_{\rm rms} / \rho_0$")
    ax.set_title(r"(c) Compressive density fluctuations ($\beta_p=0.20,\eta_0=0.6,\tau=80$)")
    ax.legend(fontsize=6.8, loc="upper right")

    # (d) Cross-helicity sigma_c(t) vs plasma beta_p
    ax = axs[1, 1]
    for key, lbl, col, ls in [
        ("beta_0.05_eta0.6_tau80", r"$\beta_p=0.05$ ($\nu=6\times 10^{-3}$)", "#d62728", "-"),
        ("beta_0.15_eta0.6_tau80", r"$\beta_p=0.15$ ($\nu=6\times 10^{-3}$)", "#ff7f0e", "-"),
        ("beta_0.30_eta0.6_tau80", r"$\beta_p=0.30$ ($\nu=4\times 10^{-3}$)", "#2ca02c", "-"),
        ("beta_0.60_eta0.6_tau80", r"$\beta_p=0.60$ ($\nu=4\times 10^{-3}$)", "#1f77b4", "-"),
        ("beta_1.00_eta0.6_tau80", r"$\beta_p=1.00$ ($\nu=4\times 10^{-3}$)", "#9467bd", "-"),
    ]:
        rr = res["runs"][key]
        ax.plot(rr["history"]["t"], rr["history"]["sigma_c"], ls=ls, color=col, label=lbl)
    ax.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"Time $t\,\omega_0$")
    ax.set_ylabel(r"Normalized cross-helicity $\sigma_c$")
    ax.set_title(r"(d) PDI Alfvénicity decay vs. plasma $\beta_p$ ($\eta_0=0.6,\tau=80$)")
    ax.legend(fontsize=6.9, loc="lower left")

    fig.suptitle("PC-008990 Part 2: 1D Compressible Expanding-Box MHD Parametric Decay", fontsize=12, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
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
    # Overlay no-PDI damped-pump analytical work baseline for each run's exact (nu, tau_exp)
    fwp = np.array([r["f_work_pump"] * 100 for r in runs_list])
    ax.scatter(
        xi, fwp, marker="_", s=340, linewidths=2.6, color="white", zorder=6,
    )
    ax.scatter(
        xi, fwp, marker="D", s=34, facecolor="#ffff66", edgecolor="black", linewidths=0.9, zorder=7,
        label=r"No-PDI damped-pump $f_{\rm work,pump}$",
    )
    # Overlay compressive pathway marker
    fcomp = np.array([r["f_comp_path_of_dEw"] * 100 for r in runs_list])
    ax.plot(xi, fcomp, "ko--", markersize=4.5, lw=1.2, zorder=5, label=r"Comp. path $W_{wp\to x}$")
    ax.set_xticks(xi)
    ax.set_xticklabels(labels, fontsize=7.2)
    ax.set_ylabel(r"Share of wave energy loss $\Delta\mathcal{E}_w$ (%)")
    ax.set_ylim(0, 108)
    ax.set_title(title, fontsize=9.6)


def make_fig3(res: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.8, 8.4))
    runs = res["runs"]

    _stacked_bars(
        axs[0, 0],
        ["0.05\n(6e-3)", "0.15\n(6e-3)", "0.30\n(4e-3)", "0.60\n(4e-3)", "1.00\n(4e-3)"],
        [runs[f"beta_{b:.2f}_eta0.6_tau80"] for b in (0.05, 0.15, 0.30, 0.60, 1.00)],
        r"(a) Partition vs. $\beta_p$ ($\eta_0=0.6,\tau=80$; $\nu$ in parens)",
    )
    axs[0, 0].set_xlabel(r"Plasma beta $\beta_p$ (diffusivity $\nu$)")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, ncol=3, fontsize=7.8, loc="upper center", bbox_to_anchor=(0.5, 0.958))

    _stacked_bars(
        axs[0, 1],
        ["0.30\n(4e-3)", "0.60\n(4e-3)", "1.00\n(6e-3)", "1.40\n(6e-3)"],
        [runs[f"eta_{e:.2f}_beta0.2_tau80"] for e in (0.30, 0.60, 1.00, 1.40)],
        r"(b) Partition vs. $\eta_0$ ($\beta_p=0.2,\tau=80$; $\nu$ in parens)",
    )
    axs[0, 1].set_xlabel(r"Initial amplitude $\eta_0 = \delta B_0 / B_0$ (diffusivity $\nu$)")

    _stacked_bars(
        axs[1, 0],
        ["No exp.\n(4e-3)", r"$\tau=200$" + "\n(4e-3)", r"$\tau=80$" + "\n(4e-3)", r"$\tau=30$" + "\n(4e-3)"],
        [runs[k] for k in ("exp_noexp_eta0.6_beta0.2", "exp_tau200_eta0.6_beta0.2", "exp_tau80_eta0.6_beta0.2", "exp_tau30_eta0.6_beta0.2")],
        r"(c) Partition vs. expansion $\tau_{\rm exp}\omega_0$ ($\eta_0=0.6,\beta_p=0.2,\nu=4\times 10^{-3}$)",
    )

    _stacked_bars(
        axs[1, 1],
        ["Circ.\n(4e-3)", "Circ.\n(8e-3)", "Arc SB\n(8e-3)", "Linear\n(8e-3)", "Part. in\n(8e-3)", "Bal.\n(8e-3)"],
        [runs[k] for k in ("pol_circular_pure_out", "pol_circular_mv8e-3", "pol_arc_sb_pure_out", "pol_linear_pure_out", "ch_partial_in0.5", "ch_balanced_in1.0")],
        r"(d) Polarization & cross-helicity ($\eta_0=0.6,\beta_p=0.2,\tau=80$)",
    )

    fig.suptitle(
        r"PC-008990: 1D EBM Partition vs. No-PDI Damped-Pump Baseline ($t_{\rm end}\omega_0=120$)",
        fontsize=11.6, y=0.995,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.895])
    fig.savefig(out_dir / "fig3_ebm_partition_sweeps.png")
    plt.close(fig)


def make_fig4(spaw: dict, res: dict, hlld: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.7))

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
    ax.legend(h1 + h2, l1 + l2, fontsize=7.1, loc="center right")

    # (b) EBM grid / dt / box convergence + damped-pump baseline line
    ax = axs[1]
    cv = res["convergence"]
    grid_rows = [r for r in cv if r["label"] in ("N_256", "N_512_base", "N_1024_fine", "dt_0.008", "box_M8")]
    xi = np.arange(len(grid_rows))
    ax.axhline(grid_rows[0]["f_work_pump"], color="#1f77b4", ls=":", lw=1.3, alpha=0.8, label=r"No-PDI pump $f_{\rm work,pump}=0.522$")
    ax.plot(xi, [r["f_work"] for r in grid_rows], "o-", color="#1f77b4", label=r"$f_{\rm work}$ (EBM)")
    ax.plot(xi, [r["f_heat"] for r in grid_rows], "s--", color="#d62728", label=r"$f_{\rm heat}$ (EBM)")
    ax.plot(xi, [r["f_comp_path"] for r in grid_rows], "^:", color="#ff7f0e", label=r"$f_{\rm comp,path}$")
    ax.set_xticks(xi)
    ax.set_xticklabels([r["label"].replace("_", "\n") for r in grid_rows], fontsize=7.4)
    ax.set_ylabel("Fraction of $\\Delta\\mathcal{E}_w$")
    ax.set_ylim(0, 0.72)
    ax.set_title(r"(b) EBM grid, $\Delta t$, & box-length convergence")
    ax.legend(fontsize=6.8, loc="center right")

    # (c) Dissipation sensitivity vs smooth no-PDI damped-pump baseline + nu=0 HLLD limit
    ax = axs[2]
    curve = res["damped_pump_baseline"]["analytic_curve_tau80"]
    c_nu = np.array([z["nu"] for z in curve])
    c_fw = np.array([z["f_work_pump"] for z in curve])
    c_fh = np.array([z["f_heat_pump"] for z in curve])
    m_c = (c_nu >= 1.5e-3) & (c_nu <= 1.0e-2)
    ax.semilogx(c_nu[m_c], c_fw[m_c], color="#1f77b4", ls=":", lw=1.6, alpha=0.85, label=r"No-PDI pump $f_{\rm work,pump}$")
    ax.semilogx(c_nu[m_c], c_fh[m_c], color="#d62728", ls=":", lw=1.6, alpha=0.85, label=r"No-PDI pump $f_{\rm heat,pump}$")

    drows = sorted([r for r in cv if r["label"] in ("diss_2e-3", "N_512_base", "diss_8e-3")], key=lambda z: z["mu_v"])
    xs = [r["mu_v"] for r in drows]
    ax.semilogx(xs, [r["f_work"] for r in drows], "o-", color="#1f77b4", label=r"EBM $f_{\rm work}$")
    ax.semilogx(xs, [r["f_heat"] for r in drows], "s--", color="#d62728", label=r"EBM $f_{\rm heat}$")
    ax.semilogx(xs, [r["f_comp_path"] for r in drows], "^-.", color="#ff7f0e", label=r"EBM $f_{\rm comp,path}$")

    # Left-panel break showing inviscid shock-capturing nu=0 (HLLD, N=1024) limit
    h0 = hlld["convergence_and_sensitivity"]["conv_N1024_hlld"]
    x0 = 1.05e-3
    ax.axvline(1.42e-3, color="gray", ls="-", lw=0.9, alpha=0.6)
    ax.scatter([x0], [1.0], marker="o", s=34, facecolor="white", edgecolor="#1f77b4", linewidths=1.3, zorder=6)
    ax.scatter([x0], [0.0], marker="s", s=30, facecolor="white", edgecolor="#d62728", linewidths=1.3, zorder=6)
    ax.scatter([x0], [h0["f_work"]], marker="D", s=46, color="#1f77b4", edgecolor="k", linewidths=0.7, zorder=7)
    ax.scatter([x0], [h0["f_heat_irrev"]], marker="D", s=42, color="#d62728", edgecolor="k", linewidths=0.7, zorder=7)
    ax.scatter([x0], [h0["f_comp_path"]], marker="^", s=48, color="#ff7f0e", edgecolor="k", linewidths=0.7, zorder=7)
    ax.plot([x0, xs[0]], [h0["f_work"], drows[0]["f_work"]], color="#1f77b4", ls="-", lw=0.9, alpha=0.45)
    ax.plot([x0, xs[0]], [h0["f_heat_irrev"], drows[0]["f_heat"]], color="#d62728", ls="--", lw=0.9, alpha=0.45)
    ax.plot([x0, xs[0]], [h0["f_comp_path"], drows[0]["f_comp_path"]], color="#ff7f0e", ls="-.", lw=0.9, alpha=0.45)

    # Annotate PDI shifts at nu=0 and nu=2e-3
    ax.annotate(
        r"$\Delta f_w=-0.143$", (2.0e-3, 0.605), xytext=(2.45e-3, 0.675),
        fontsize=6.9, color="#1f77b4",
        arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.85),
    )
    ax.text(x0, 0.91, r"$\nu=0$" + "\n(HLLD)", ha="center", va="top", fontsize=6.8, color="#333333")
    ax.set_xticks([x0, 2e-3, 4e-3, 8e-3])
    ax.set_xticklabels([r"$0$" + "\n(HLLD)", r"$2\!\times\!10^{-3}$", r"$4\!\times\!10^{-3}$", r"$8\!\times\!10^{-3}$"], fontsize=7.6)
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel(r"Diffusivity $\nu = \mu_v = \eta_{\rm res}$ ($\tau_{\rm exp}=80, t_{\rm end}=120$)")
    ax.set_ylabel("Fraction of $\\Delta\\mathcal{E}_w$")
    ax.set_ylim(-0.04, 1.06)
    ax.set_xlim(8.5e-4, 1.02e-2)
    ax.set_title(r"(c) EBM vs. no-PDI pump across $\nu$ & $\nu=0$ HLLD")
    ax.legend(fontsize=6.4, loc="upper right", ncol=2, framealpha=0.92)

    fig.suptitle("PC-008990: Numerical Convergence & No-PDI Damped-Pump Sensitivity", fontsize=11.6, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(out_dir / "fig4_convergence_PC008990.png")
    plt.close(fig)


def main():
    _style()
    base = pathlib.Path(__file__).resolve().parent
    spaw = json.loads((base / "data" / "spaw_wkb_results.json").read_text())
    res = json.loads((base / "data" / "ebm_pdi_results.json").read_text())
    hlld = json.loads((base / "data" / "ebm_hlld_results.json").read_text())
    make_fig1(spaw, base)
    make_fig2(res, base)
    make_fig3(res, base)
    make_fig4(spaw, res, hlld, base)
    print("Generated 4 figures in", base)


if __name__ == "__main__":
    main()
