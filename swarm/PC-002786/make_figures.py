#!/usr/bin/env python3
"""
PC-002786 Figure Generator:
  1. figures/fig1_energetics_and_sparc.png
  2. figures/fig2_outflows_and_resolution.png
  3. figures/fig3_mergers_and_phase_diagram.png

Usage:
  OPENBLAS_NUM_THREADS=1 python3 submission/PC-002786/make_figures.py
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

BASE = Path(__file__).resolve().parent
RES = BASE / "results"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9.2,
    "ytick.labelsize": 9.2,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def make_fig1(en: dict, sparc: pd.DataFrame):
    pb = en["phase_boundaries"]
    M2 = 10.0 ** np.array(pb["logM200"])
    b = pb["boundaries"]
    s26_bkt = np.array(pb["shinozaki_burkert_eps001"])

    strict = sparc[
        (sparc["n_cnfw"] >= 0.25) & (sparc["dchi2_gain"] >= 1.0)
        & (sparc["red_chi2"] < 5.0) & (sparc["eps_eff"] <= 1.0)
    ].copy()

    fig = plt.figure(figsize=(13.2, 5.2))
    gs = GridSpec(1, 3, width_ratios=[1.35, 0.95, 0.95], wspace=0.30)

    # Panel (a): M*_crit vs M200
    ax = fig.add_subplot(gs[0])
    ax.plot(M2, s26_bkt, "k--", lw=2.0, label="Shinozaki+26 Burkert (ε=1%)")
    ax.fill_between(
        M2, b["z0_eta1.8_n0.5_eps0.01_c_m2sig"], b["z0_eta1.8_n0.5_eps0.01_c_p2sig"],
        color="#1f77b4", alpha=0.17, label=r"coreNFW $n=0.5$, $c(M)\pm2\sigma$"
    )
    ax.plot(M2, b["z0_eta1.8_n0.5_eps0.01"], color="#1f77b4", lw=2.2, label=r"coreNFW $n=0.5$, $z=0$ (ε=1%)")
    ax.plot(M2, b["z0_eta1.8_n0.25_eps0.01"], color="#2ca02c", lw=1.5, ls="-.", label=r"coreNFW $n=0.25$, $z=0$ (ε=1%)")
    ax.plot(M2, b["z0_eta1.8_n1.0_eps0.01"], color="#9467bd", lw=1.5, ls=":", label=r"coreNFW $n=1.0$, $z=0$ (ε=1%)")
    ax.plot(M2, b["z6.0_eta1.8_n0.5_eps0.01"], color="#d62728", lw=2.0, ls="-", label=r"coreNFW $n=0.5$, $z=6$ (ε=1%)")

    sc = ax.scatter(
        strict["M200_cnfw"], strict["M_star_Msun"],
        c=np.clip(strict["n_cnfw"], 0.25, 1.0), cmap="viridis",
        s=30, alpha=0.88, edgecolors="k", linewidths=0.35, zorder=5,
        label=f"SPARC strict cored (N={len(strict)})"
    )
    cb = fig.colorbar(sc, ax=ax, pad=0.015, aspect=26)
    cb.set_label(r"SPARC $n_{\rm coreNFW}$", fontsize=9)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e7, 2e11); ax.set_ylim(1e1, 3e10)
    ax.set_xlabel(r"$M_{200}\;[M_\odot]$")
    ax.set_ylabel(r"Critical / Observed $M_\star\;[M_\odot]$")
    ax.set_title(r"(a) Static Energetics: Burkert vs. coreNFW + $\Delta W_{\rm bar-DM}$")
    ax.legend(loc="lower right", fontsize=7.6, framealpha=0.92)

    # Panel (b): SPARC empirical eps_eff histogram
    ax2 = fig.add_subplot(gs[1])
    eps_pct = strict["eps_eff"].values * 100.0
    bins = np.geomspace(0.05, 100.0, 22)
    ax2.hist(eps_pct, bins=bins, color="#3b82b6", edgecolor="white", alpha=0.85, label=f"M/L=0.5 (N={len(strict)})")
    med = en["sparc_summary"]["median_eps_strict"] * 100.0
    q25, q75 = np.array(en["sparc_summary"]["iqr_eps_strict"]) * 100.0
    ax2.axvspan(q25, q75, color="#ff7f0e", alpha=0.18, label=f"IQR [{q25:.2f}%, {q75:.2f}%]")
    ax2.axvline(med, color="#d62728", lw=2.0, label=f"Median {med:.2f}%")
    ml = en["sparc_ml_sensitivity"]
    ax2.axvline(ml["ML_0.4"]["median_eps"] * 100.0, color="#2ca02c", lw=1.4, ls="--",
                label=f"M/L=0.4 med {ml['ML_0.4']['median_eps']*100:.2f}%")
    ax2.axvline(ml["ML_0.7"]["median_eps"] * 100.0, color="#9467bd", lw=1.4, ls="--",
                label=f"M/L=0.7 med {ml['ML_0.7']['median_eps']*100:.2f}%")
    ax2.set_xscale("log")
    ax2.set_xlim(0.05, 60.0)
    ax2.set_xlabel(r"Effective SN coupling $\varepsilon_{\rm eff}$ [%]")
    ax2.set_ylabel("SPARC galaxies")
    ax2.set_title(r"(b) SPARC-Calibrated $\varepsilon_{\rm eff}$ (Chabrier)")
    ax2.legend(loc="upper right", fontsize=7.6, framealpha=0.92)

    # Panel (c): Delta W_{bar-DM} / Delta W_DM
    ax3 = fig.add_subplot(gs[2])
    mratio = (strict["M_star_Msun"] + strict["M_gas_Msun"]) / strict["M200_cnfw"]
    wratio = strict["dW_bar_dm_erg"] / strict["dW_dm_erg"]
    ax3.scatter(mratio, wratio, c=strict["n_cnfw"], cmap="viridis", s=34, alpha=0.9,
                edgecolors="k", linewidths=0.35)
    med_w = en["sparc_summary"]["median_dW_bar_over_dm"]
    ax3.axhline(med_w, color="#d62728", lw=1.8, ls="--", label=f"Median = {med_w:.3f}")
    ax3.axhline(1.0, color="k", lw=1.0, ls=":", label=r"$\Delta W_{\rm bar-DM}=\Delta W_{\rm DM}$")
    ax3.set_xscale("log"); ax3.set_yscale("log")
    ax3.set_xlabel(r"$M_{\rm bar} / M_{200}$")
    ax3.set_ylabel(r"$\Delta W_{\rm bar-DM} / \Delta W_{\rm DM}$")
    ax3.set_title(r"(c) Baryon–DM Coupling Energy Term")
    ax3.legend(loc="upper left", fontsize=8.0, framealpha=0.92)

    fig.subplots_adjust(left=0.06, right=0.985, bottom=0.13, top=0.89)
    fig.savefig(FIG / "fig1_energetics_and_sparc.png", dpi=180)
    plt.close(fig)


def make_fig2(en: dict, nbody: dict, supp: dict):
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.4))

    # Panel (a): tau/t_dyn impulsive -> adiabatic + PG12 1-cycle curve
    ax = axes[0]
    ts = supp["local_recycling_outflows"]["tau_sweep"]
    tt = np.array([r["tau_over_tdyn"] for r in ts])
    n_tau = np.array([r["n_fit"] for r in ts])
    r150_tau = np.array([r["rho_150_over_nfw"] for r in ts])
    ax.plot(tt, 1.0 - r150_tau, "o-", color="#1f77b4", lw=2.0, ms=6,
            label=r"$N$-body: $1 - \rho_{150}/\rho_{\rm NFW}$ ($R_{\rm out}=5a_g$)")
    ax.plot(tt, n_tau, "s--", color="#ff7f0e", lw=1.6, ms=5,
            label=r"$N$-body: coreNFW $n_{\rm fit}$ (pre-reion cap $\leq 0.23\,t_{\rm orb}$)")
    pg = en["pg12_1cycle_benchmark"]["ramp_sweep"]
    pg_x = np.array([max(r["tau_over_T0"], 0.03) for r in pg])
    pg_y = np.array([r["dE_over_E0"] / en["pg12_1cycle_benchmark"]["analytic_impulsive_dE_over_E0"] for r in pg])
    ax.plot(pg_x, pg_y, "^:", color="k", lw=1.5, ms=5, label=r"PG12 1-cycle $\Delta E/\Delta E_{\rm imp}$")
    ax.set_xscale("log")
    ax.set_xlim(0.03, 5.5); ax.set_ylim(-0.04, 1.12)
    ax.set_xlabel(r"Outflow timescale $\tau_{\rm burst} / t_{\rm orb}$")
    ax.set_ylabel("Heating efficiency / coreness")
    ax.set_title("(a) Impulsive–Adiabatic Transition")
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.92)

    # Panel (b): EDGE timing sweep vs 2407.14579 Eq. (3)
    ax = axes[1]
    ev2 = supp["local_recycling_outflows"]["edge_timing_v2"]
    colors = ["#1f77b4", "#d62728", "#2ca02c"]
    markers = ["o", "s", "D"]
    short = {
        "M1e9_fixMtot3e6_eps005": r"$10^9$, fix $M_\star=3\times10^6$",
        "M1e9_fixMpre3e5_eps005": r"$10^9$, fix $M_{\star,\rm pre}=3\times10^5$",
        "M1e8_fixMtot3e5_eps005": r"$10^8$, fix $M_\star=3\times10^5$",
    }
    for (k, d), col, mk in zip(ev2.items(), colors, markers):
        xs = np.array([r["f_post_over_pre"] for r in d["rows"]])
        ys = np.log10([r["rho_150"] for r in d["rows"]])
        ax.plot(xs, ys, marker=mk, color=col, lw=1.8, ms=6,
                label=f"{short.get(k, k)} (m={d['slope_m']:+.2f})")
    xf = np.geomspace(0.04, 12.0, 50)
    lx = np.log10(xf)
    ax.plot(xf, -0.24 * lx + 8.08, "k--", lw=1.6, label=r"EDGE1 (2407.14579): $m=-0.24$")
    ax.plot(xf, -0.30 * lx + 8.32, "k:", lw=1.6, label=r"EDGE2 (2407.14579): $m=-0.30$")
    ax.set_xscale("log")
    ax.set_xlabel(r"$M_{\star,\rm post} / M_{\star,\rm pre}$")
    ax.set_ylabel(r"$\log_{10}[\rho_{\rm DM}(150\,{\rm pc})\;/\;M_\odot\,{\rm kpc}^{-3}]$")
    ax.set_title("(b) Star-Formation Timing vs. EDGE Eq. (3)")
    ax.legend(loc="lower left", fontsize=7.1, framealpha=0.92)

    # Panel (c): Numerical softening / Power-radius artifact
    ax = axes[2]
    sw = nbody["validation_and_convergence"]["softening_artifact"]
    eps_pc = np.array([r["eps_pc"] for r in sw])
    n_sw = np.array([r["n_fit"] for r in sw])
    r_sw = np.array([r["rho_150_over_nfw"] for r in sw])
    ax.plot(eps_pc, n_sw, "o-", color="#d62728", lw=2.1, ms=6, label=r"Fake $n_{\rm coreNFW}$ (zero baryons)")
    ax.plot(eps_pc, r_sw, "s--", color="#1f77b4", lw=1.8, ms=5.5, label=r"$\rho_{150} / \rho_{\rm NFW}$")
    ax.axhline(0.30, color="#7f7f7f", lw=1.2, ls=":", label=r"Core threshold $n=0.30$")
    iso1m = [r for r in nbody["validation_and_convergence"]["isolated_N"] if r["N"] == 1000000][0]
    ax.scatter([2.0], [iso1m["rho_150_over_nfw"]], marker="*", s=130, color="#2ca02c", zorder=6,
               label=fr"$N=10^6$ iso 10 Gyr ($\rho/\rho_{{\rm NFW}}={iso1m['rho_150_over_nfw']:.3f}$)")
    ax.set_xscale("log")
    ax.set_xlim(1.5, 420.0); ax.set_ylim(-0.04, 1.12)
    ax.set_xlabel(r"Force softening $\epsilon$ [pc] ($M_{200}=10^8\,M_\odot$)")
    ax.set_ylabel(r"Measured $n_{\rm fit}$ or $\rho_{150}/\rho_{\rm NFW}$")
    ax.set_title("(c) Softening Artifact (10 Gyr Isolated NFW)")
    ax.legend(loc="center left", fontsize=7.4, framealpha=0.92)

    fig.subplots_adjust(left=0.055, right=0.985, bottom=0.14, top=0.88, wspace=0.27)
    fig.savefig(FIG / "fig2_outflows_and_resolution.png", dpi=180)
    plt.close(fig)


def make_fig3(en: dict, sparc: pd.DataFrame, supp: dict):
    fig = plt.figure(figsize=(13.2, 5.2))
    gs = GridSpec(1, 2, width_ratios=[1.05, 1.22], wspace=0.27)

    # Panel (a): Jitter-free Experiment B (single mergers + SCF3D + EPS ensembles)
    ax = fig.add_subplot(gs[0])
    jfm = supp["jitter_free_mergers"]
    f0 = jfm["null_q0"]
    qs = np.array([0.0] + [r["q"] for r in jfm["single_q_sweep"]])
    ns_q = np.array([f0["n_fit"]] + [r["n_fit"] for r in jfm["single_q_sweep"]])
    rs_q = np.array([f0["rho_150_over_nfw"]] + [r["rho_150_over_nfw"] for r in jfm["single_q_sweep"]])

    x_pos = np.arange(len(qs))
    ax.plot(x_pos, ns_q, "o-", color="#d62728", lw=2.0, ms=6.5, label=r"Single merger $n_{\rm fit}$ (cusp-frame)")
    ax.plot(x_pos, 1.0 - rs_q, "s--", color="#1f77b4", lw=1.7, ms=5.5, label=r"Single merger $1 - \rho_{150}/\rho_{\rm NFW}$")

    # Overlay 3D SCF cross-checks at q=0.10 (idx 4) and q=0.20 (idx 5)
    for scf_row in jfm["scf3d_crosscheck"]:
        idx = 4 if abs(scf_row["q"] - 0.10) < 0.01 else 5
        ax.scatter([idx + 0.08], [scf_row["scf3d"]["n_fit"]], marker="*", s=110, color="#9467bd", zorder=6,
                   label=r"3D SCF ($l_{\max}=4$) $n_{\rm fit}$ (off-origin $c_{\rm off}=1.9$–$3.7$ kpc)" if idx == 4 else None)

    # EPS ensembles to the right of a vertical divider
    ens_keys = ["M1e7_z6", "M1e8_z6", "M1e9_z6", "M1e8_z0"]
    ens_lbls = [r"$10^7$" + "\n" + r"$z=6$", r"$10^8$" + "\n" + r"$z=6$", r"$10^9$" + "\n" + r"$z=6$", r"$10^8$" + "\n" + r"$z=0$"]
    x_ens0 = len(qs) + 0.6
    ax.axvline(len(qs) - 0.15, color="k", lw=1.0, ls="--", alpha=0.5)
    rng = np.random.default_rng(7)
    for j, ek in enumerate(ens_keys):
        ed = jfm["eps_ensembles"][ek]
        vals = np.array([r["n_fit"] for r in ed["rows"]])
        xj = x_ens0 + j
        ax.scatter(xj + rng.uniform(-0.14, 0.14, len(vals)), vals, color="#ff7f0e", alpha=0.55, s=22, zorder=4)
        q25, q75 = ed["n_iqr"]
        ax.plot([xj, xj], [q25, q75], color="#b24700", lw=3.0, zorder=5)
        ax.scatter([xj], [ed["n_median"]], color="#b24700", marker="_", s=140, linewidths=2.5, zorder=6,
                   label="EPS median & IQR (N=12)" if j == 0 else None)

    ax.axhline(0.30, color="#7f7f7f", lw=1.1, ls=":", label=r"Core threshold $n=0.30$")
    ax.set_xticks(list(x_pos) + [x_ens0 + j for j in range(len(ens_keys))])
    ax.set_xticklabels([f"{q:.2f}" if q > 0 else "0\n(null)" for q in qs] + ens_lbls, fontsize=8.0)
    ax.set_ylim(-0.04, max(0.85, float(max(max(ns_q), max(jfm["eps_ensembles"][k]["n_max"] for k in ens_keys))) * 1.12))
    ax.set_xlabel(r"Single-merger ratio $q=M_{\rm sub}/M_{200}$  |  Fakhouri+10 EPS ensembles ($M_{200}$, $z$)")
    ax.set_ylabel(r"coreNFW $n_{\rm fit}$ or $1 - \rho_{150}/\rho_{\rm NFW}$")
    ax.set_title(r"(a) Minor-Merger Heating (Jitter-Free Frame, Zero SN)")
    ax.legend(loc="upper left", fontsize=7.4, framealpha=0.92)

    # Panel (b): Unified (M200, M*) phase diagram
    ax2 = fig.add_subplot(gs[1])
    pb = en["phase_boundaries"]
    M2 = 10.0 ** np.array(pb["logM200"])
    b = pb["boundaries"]
    ax2.plot(M2, pb["shinozaki_burkert_eps001"], "k--", lw=1.8, label="Shinozaki+26 Burkert (ε=1%)")
    ax2.plot(M2, b["z0_eta1.8_n0.5_eps0.01"], color="#1f77b4", lw=2.0, label=r"coreNFW $n=0.5$, $z=0$ (ε=1%)")
    ax2.plot(M2, b["z0_eta1.8_n0.5_eps0.05"], color="#2ca02c", lw=1.7, ls="-.", label=r"coreNFW $n=0.5$, $z=0$ (ε=5%)")
    ax2.plot(M2, b["z6.0_eta1.8_n0.5_eps0.01"], color="#d62728", lw=1.8, ls=":", label=r"coreNFW $n=0.5$, $z=6$ (ε=1%)")

    # Overlay SPARC dwarfs in soft background
    strict = sparc[
        (sparc["n_cnfw"] >= 0.25) & (sparc["dchi2_gain"] >= 1.0)
        & (sparc["red_chi2"] < 5.0) & (sparc["eps_eff"] <= 1.0)
    ]
    ax2.scatter(strict["M200_cnfw"], strict["M_star_Msun"], c="#aaaaaa", s=16, alpha=0.55,
                zorder=2, label=f"SPARC cored (N={len(strict)})")

    # Overlay local-recycling N-body grid (grid_v2), slightly offset horizontally so both eps are visible
    gv2 = supp["local_recycling_outflows"]["grid_v2"]
    for eps_val, mk, xfac, lbl in [(0.0078, "o", 0.78, r"$N$-body ε=0.78% (SPARC med)"), (0.05, "s", 1.28, r"$N$-body ε=5% (strong)")]:
        sub = [r for r in gv2 if abs(r["eps_eff"] - eps_val) < 1e-4]
        sc = ax2.scatter(
            [r["M200"] * xfac for r in sub], [r["M_star"] for r in sub],
            c=[np.clip(r["n_fit"], 0.0, 1.0) for r in sub], vmin=0.0, vmax=1.0, cmap="plasma",
            marker=mk, s=78, edgecolors="k", linewidths=0.8, zorder=5,
            label=lbl
        )
        for r in sub:
            if r["n_fit"] >= 0.30:
                ax2.annotate(f"{r['n_fit']:.2f}", (r["M200"] * xfac, r["M_star"]),
                             textcoords="offset points", xytext=(7, 3), fontsize=6.8, color="#222222")
    cb = fig.colorbar(sc, ax=ax2, pad=0.015, aspect=26)
    cb.set_label(r"$N$-body $n_{\rm coreNFW}$ ($R_{\rm out}=5a_g$)", fontsize=9)

    ax2.axvspan(1e7, 1e8, color="#ff7f0e", alpha=0.09, label=r"UFD merger-floor regime ($M_{200}\lesssim10^8$)")
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(5e6, 2e11); ax2.set_ylim(5e1, 3e10)
    ax2.set_xlabel(r"$M_{200}\;[M_\odot]$")
    ax2.set_ylabel(r"$M_\star\;[M_\odot]$")
    ax2.set_title(r"(b) Unified $(M_{200}, M_\star)$ Core-Formation Phase Diagram")
    ax2.legend(loc="lower right", fontsize=7.2, framealpha=0.92)

    fig.subplots_adjust(left=0.06, right=0.985, bottom=0.14, top=0.89)
    fig.savefig(FIG / "fig3_mergers_and_phase_diagram.png", dpi=180)
    plt.close(fig)


def main():
    en = json.loads((RES / "energetics_phase_boundary.json").read_text())
    sparc = pd.read_csv(RES / "sparc_corenfw_fits.csv")
    nbody = json.loads((RES / "nbody_suite_results.json").read_text())
    supp = json.loads((RES / "supplement_results.json").read_text())
    make_fig1(en, sparc)
    make_fig2(en, nbody, supp)
    make_fig3(en, sparc, supp)
    print("Generated 3 figures in", FIG)


if __name__ == "__main__":
    main()
