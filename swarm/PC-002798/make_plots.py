"""Generate publication-grade summary figures for PC-002798 from data/*.json."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE, "data")
FIG_DIR = os.path.join(BASE, "figs")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11.5,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def load(name):
    with open(os.path.join(DATA_DIR, name)) as f:
        return json.load(f)


def fig1_forecasts():
    fc = load("forecasts_summary.json")
    sw = fc["kmax_prior_sweep"]
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.5), sharey=True)
    prior_styles = [
        ("conservative", "Conservative ($b_\\psi\\sim\\mathcal{N}(0,5^2)$)", "#1f77b4", "-"),
        ("conservative_bpsi_wide", "Conservative (wide $b_\\psi$, $\\sigma=10^3$)", "#17becf", "--"),
        ("sbp", "SBP-like ($\\sigma_{b_2}=0.35,\\sigma_{b_\\psi}=50$)", "#ff7f0e", "-"),
        ("tight_quad", "Tight quad ($\\sigma_{b_2,b_{G2}}=0.1$)", "#2ca02c", "-"),
        ("tight_all_bias", "Tight all bias ($\\sigma_b=0.05$)", "#9467bd", "-."),
        ("fixed_bias", "Fixed bias (CV floor)", "#444444", ":"),
    ]
    for ax, (sname, title) in zip(axes, [("DESI_Y5", "DESI-Y5-like ($71\\,h^{-3}\\mathrm{Gpc}^3$)"),
                                         ("Euclid", "Euclid-like ($44\\,h^{-3}\\mathrm{Gpc}^3$)"),
                                         ("MegaMapper", "MegaMapper-like ($154\\,h^{-3}\\mathrm{Gpc}^3$)")]):
        rows = sw[sname]
        ks = [r["k_max_B"] for r in rows]
        for pk, lbl, col, ls in prior_styles:
            ys = [r["B02"][pk] for r in rows]
            ax.plot(ks, ys, label=lbl, color=col, linestyle=ls, marker="o", markersize=3.5, lw=1.6)
        ax.axhline(46, color="crimson", ls="--", lw=1.2, alpha=0.85, label="Planck 2018 ($\\approx 46$)")
        ax.axhline(21, color="darkred", ls=":", lw=1.1, alpha=0.8, label="CMB-S4 ($\\approx 21$)")
        ax.axhline(1, color="black", ls="-", lw=0.8, alpha=0.4)
        ax.set_yscale("log")
        ax.set_ylim(0.5, 2500)
        ax.set_xlim(0.055, 0.41)
        ax.set_xlabel(r"$k_{\max}^B\;[h\,\mathrm{Mpc}^{-1}]$")
        ax.set_title(title)
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_ylabel(r"Marginalized $\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$ ($P_{0,2,4}+B_{0,2}$)")
    axes[2].legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)
    fig.suptitle(r"Marginalized $\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$ vs. $k_{\max}^B$ and Bias Priors (Tree-Level $B$, 1-Loop $P$)", y=1.02)
    fig.savefig(os.path.join(FIG_DIR, "fig1_sigma_vs_kmax.png"))
    plt.close(fig)


def fig2_bpsi_and_greedy():
    ver = load("verification_summary.json")
    fc = load("forecasts_summary.json")
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

    # Panel 1: b_psi(b1) comparison
    ax = axes[0]
    bp = ver["b_psi_comparison"]
    b1s = [r["b1"] for r in bp]
    ax.plot(b1s, [r["b_psi_FL"] for r in bp], "o-", color="#d62728", lw=1.8, label="Field-level EFT (2511.14677 Eq. 62)")
    ax.plot(b1s, [r["b_psi_RG_z0"] for r in bp], "s--", color="#ff7f0e", lw=1.6, label="+RG shift to $\\Lambda=0$ ($z=0$)")
    ax.plot(b1s, [r["b_psi_PBS_R3"] for r in bp], "^:", color="#1f77b4", lw=1.6, label="PBS ($R=3\\,h^{-1}\\mathrm{Mpc}$)")
    ax.axhspan(-5, 5, color="green", alpha=0.25, label="2512.04266 prior $\\mathcal{N}(0,5^2)$")
    ax.axhline(0, color="k", lw=0.7, alpha=0.5)
    ax.set_xlabel(r"Linear bias $b_1$")
    ax.set_ylabel(r"Equilateral PNG bias $b_\psi$ ($k_{\mathrm{NL}}=0.45$)")
    ax.set_title(r"$b_\psi(b_1)$: Field-Level vs. PBS vs. Prior")
    ax.legend(fontsize=7.8, loc="lower left")
    ax.grid(True, alpha=0.25)

    # Panel 2: sigma(f_NL^eq) vs sigma(b_psi) (showing fNL=0 vs fNL=50!)
    ax = axes[1]
    bps = fc["b_psi_sweep"]
    for key, lbl, col, ls in [
        ("DESI_Y5_zero_fNL0", "DESI-Y5 ($b_\\psi=0, f_{\\rm NL}=0$)", "#1f77b4", "-"),
        ("DESI_Y5_field_level_fNL50", "DESI-Y5 (Eq. 62, $f_{\\rm NL}=50$)", "#1f77b4", "--"),
        ("MegaMapper_zero_fNL0", "MegaMapper ($b_\\psi=0, f_{\\rm NL}=0$)", "#d62728", "-"),
        ("MegaMapper_field_level_fNL0", "MegaMapper (Eq. 62, $f_{\\rm NL}=0$)", "#ff7f0e", ":"),
        ("MegaMapper_field_level_fNL50", "MegaMapper (Eq. 62, $f_{\\rm NL}=50$)", "#d62728", "--"),
    ]:
        if key not in bps:
            continue
        xs, ys = [], []
        for r in bps[key]:
            sv = 1e5 if r["sigma_bpsi"] == "inf" else float(r["sigma_bpsi"])
            if sv >= 0.001:
                xs.append(sv); ys.append(r["sigma_fNL_eq"])
        ax.plot(xs, ys, marker="o", ms=3.5, color=col, ls=ls, label=lbl)
    ax.axvline(5.0, color="green", ls=":", lw=1.2, alpha=0.8, label="$\\sigma_{b_\\psi}=5$")
    ax.axvline(50.0, color="orange", ls=":", lw=1.2, alpha=0.8, label="$\\sigma_{b_\\psi}=50$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Prior width $\sigma(b_\psi)$ (rightmost = $\infty$)")
    ax.set_ylabel(r"Marginalized $\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_title(r"Sensitivity to $b_\psi$ Prior Width")
    ax.legend(fontsize=6.8, loc="lower left", framealpha=0.92)
    ax.grid(True, which="both", alpha=0.25)

    # Panel 3: Greedy marginalization (MM_z2.4 vs DESI_LRG2)
    ax = axes[2]
    gr = fc["greedy_marginalization"]
    for key, lbl, col, ls in [
        ("DESI_LRG2", "DESI LRG2 (cons.)", "#1f77b4", "-"),
        ("MM_z2.4", "MegaMapper $z=2.4$ (cons.)", "#d62728", "-"),
    ]:
        ys = gr[key]["conservative_sigmas"]
        ax.plot(range(len(ys)), ys, marker="o", color=col, ls=ls, ms=3.5, label=lbl)
    ys_f = gr["MM_z2.4"]["flat_sigmas"]
    ax.plot(range(len(ys_f)), ys_f, "s--", color="#d62728", ms=3, alpha=0.7, label="MegaMapper $z=2.4$ (flat)")
    ax.set_yscale("log")
    ax.set_xlabel("Number of marginalized nuisance parameters (greedy)")
    ax.set_ylabel(r"$\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_title(r"Greedy Marginalization (cf. 2603.22415)")
    ax.legend(fontsize=7.8)
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_bpsi_and_greedy.png"))
    plt.close(fig)


def fig3_modelling_bias():
    mb = load("modelling_bias.json")
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))

    # Panel 1: Omitted 1-loop B bias (tree B fit to exact 1L real B)
    ax = axes[0]
    rows_1l = mb["omitted_1loop_B_bias"]
    for bn, col, mk in [("PTC_z061", "#1f77b4", "o"), ("DESI_LRG2", "#2ca02c", "s"),
                        ("MM_z2.4", "#ff7f0e", "^"), ("MM_z3.2", "#d62728", "D")]:
        sub = [r for r in rows_1l if r["bin"] == bn and r["prior"] == "conservative"]
        ax.plot([r["k_max_B"] for r in sub], [abs(r["ratio_real"]) for r in sub],
                marker=mk, color=col, lw=1.6, label=f"{bn} (cons., real 1L)")
        sub_s = [r for r in rows_1l if r["bin"] == bn and r["prior"] == "sbp"]
        ax.plot([r["k_max_B"] for r in sub_s], [abs(r["ratio_real"]) for r in sub_s],
                marker=mk, color=col, lw=1.0, ls="--", alpha=0.7)
    ax.axhline(1.0, color="k", ls="--", lw=1.1, label=r"$|\Delta f_{\mathrm{NL}}|/\sigma = 1$")
    ax.set_yscale("log")
    ax.set_ylim(0.05, 50)
    ax.set_xlabel(r"$k_{\max}^B\;[h\,\mathrm{Mpc}^{-1}]$")
    ax.set_ylabel(r"$|\Delta f_{\mathrm{NL}}^{\mathrm{eq}}| / \sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_title("Omitted 1-Loop $B$ Bias (solid: cons., dash: SBP)")
    ax.legend(fontsize=6.8, loc="lower left", framealpha=0.92)
    ax.grid(True, which="both", alpha=0.25)

    # Panel 2: Calibrated 2-loop B bias (anchored to PTChallenge 2507.22110)
    ax = axes[1]
    rows_2l = mb["calibrated_2loop_survey_bias"]
    for sn, law, pr, col, ls, lbl in [
        ("DESI_Y5", "disp", "conservative", "#1f77b4", "-", "DESI-Y5 ($k_{\\mathrm{NL}}\\propto D^{-1}$, cons.)"),
        ("MegaMapper", "disp", "conservative", "#d62728", "-", "MegaMapper ($k_{\\mathrm{NL}}\\propto D^{-1}$, cons.)"),
        ("MegaMapper", "disp", "sbp", "#ff7f0e", "--", "MegaMapper ($k_{\\mathrm{NL}}\\propto D^{-1}$, SBP)"),
        ("MegaMapper", "delta2", "conservative", "#2ca02c", "-.", "MegaMapper ($\\Delta^2_{\\rm lin}=1$, cons.)"),
    ]:
        sub = [r for r in rows_2l if r["survey"] == sn and r["kNL_law"] == law and r["prior"] == pr]
        ax.plot([r["k_max_B"] for r in sub], [abs(r["ratio"]) for r in sub],
                marker="o", ms=3.5, color=col, ls=ls, lw=1.6, label=lbl)
    ax.axhline(1.0, color="k", ls="--", lw=1.1)
    ax.set_yscale("log")
    ax.set_ylim(0.01, 100)
    ax.set_xlabel(r"$k_{\max}^B\;[h\,\mathrm{Mpc}^{-1}]$")
    ax.set_ylabel(r"$|\Delta f_{\mathrm{NL}}^{\mathrm{eq}}| / \sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_title("Calibrated 2-Loop $B$ Bias (PTC-anchored)")
    ax.legend(fontsize=6.8, loc="lower left", framealpha=0.92)
    ax.grid(True, which="both", alpha=0.25)

    # Panel 3: Theoretical-error marginalized sigma(fNL_eq) + IR/FoG bar comparison
    ax = axes[2]
    for sn, law, col, ls, lbl in [
        ("MegaMapper", "disp", "#d62728", "-", "MM stat. only (cons.)"),
        ("MegaMapper", "disp", "#d62728", "--", "MM + 2L th. err ($k_{\\rm NL}\\propto D^{-1}$)"),
        ("MegaMapper", "delta2", "#2ca02c", "--", "MM + 2L th. err ($\\Delta^2=1$)"),
    ]:
        sub = [r for r in rows_2l if r["survey"] == sn and r["kNL_law"] == law and r["prior"] == "conservative"]
        y = [r["sigma"] for r in sub] if ls == "-" else [r["sigma_th_marg"] for r in sub]
        ax.plot([r["k_max_B"] for r in sub], y, marker="o", ms=3.5, color=col, ls=ls, lw=1.6, label=lbl)
    sub_sbp = [r for r in rows_2l if r["survey"] == "MegaMapper" and r["kNL_law"] == "disp" and r["prior"] == "sbp"]
    ax.plot([r["k_max_B"] for r in sub_sbp], [r["sigma_th_marg"] for r in sub_sbp],
            "s:", color="#ff7f0e", ms=3.5, lw=1.5, label="MM + 2L th. err (SBP, $D^{-1}$)")
    ax.axhline(46, color="crimson", ls=":", lw=1.1, label="Planck 2018 ($\\approx 46$)")
    ax.axhline(21, color="darkred", ls=":", lw=1.0, label="CMB-S4 ($\\approx 21$)")
    ax.set_yscale("log")
    ax.set_ylim(5, 250)
    ax.set_xlabel(r"$k_{\max}^B\;[h\,\mathrm{Mpc}^{-1}]$")
    ax.set_ylabel(r"$\sigma_{\mathrm{tot}}(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_title("Theory-Error-Marginalized Floor (MegaMapper)")
    ax.legend(fontsize=7.3, loc="upper right")
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_modelling_bias.png"))
    plt.close(fig)


def fig4_roadmap():
    rm = load("roadmap_O1.json")
    mb = load("modelling_bias.json")
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Left: Safe-region curve (sigma vs |delta|/sigma for MegaMapper 2L disp & delta2)
    ax = axes[0]
    rows_2l = mb["calibrated_2loop_survey_bias"]
    for sn, law, pr, col, mk, lbl in [
        ("DESI_Y5", "disp", "conservative", "#1f77b4", "o", "DESI-Y5 cons. ($D^{-1}$)"),
        ("MegaMapper", "disp", "conservative", "#d62728", "s", "MegaMapper cons. ($D^{-1}$)"),
        ("MegaMapper", "disp", "sbp", "#ff7f0e", "^", "MegaMapper SBP ($D^{-1}$)"),
        ("MegaMapper", "delta2", "sbp", "#2ca02c", "D", "MegaMapper SBP ($\\Delta^2=1$)"),
    ]:
        sub = [r for r in rows_2l if r["survey"] == sn and r["kNL_law"] == law and r["prior"] == pr]
        ax.plot([r["sigma"] for r in sub], [abs(r["ratio"]) for r in sub],
                marker=mk, color=col, lw=1.6, label=lbl)
        for r in sub:
            if r["k_max_B"] in (0.10, 0.20, 0.30, 0.40):
                ax.annotate(f"{r['k_max_B']:.2f}", (r["sigma"], abs(r["ratio"])),
                            fontsize=6.3, xytext=(3, 2), textcoords="offset points", color=col)
    ax.axvspan(0.1, 46, ymin=0, ymax=0.5, color="green", alpha=0.07)
    ax.axvline(46, color="crimson", ls="--", lw=1.1, label="Planck ($\\sigma=46$)")
    ax.axhline(1.0, color="k", ls="--", lw=1.1, label="$|\\Delta|/\\sigma=1$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(5, 800); ax.set_ylim(0.01, 100)
    ax.set_xlabel(r"Statistical $\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_ylabel(r"2-Loop Bias $|\Delta f_{\mathrm{NL}}^{\mathrm{eq}}| / \sigma$")
    ax.set_title("Feasible Region: Precision vs. 2-Loop Bias")
    ax.legend(fontsize=7.6, loc="lower left")
    ax.grid(True, which="both", alpha=0.25)

    # Right: Roadmap to O(1)
    ax = axes[1]
    styles = [
        ("MegaMapper_baseline", "conservative", "#1f77b4", "-", "MM baseline (cons.)"),
        ("MegaMapper_baseline", "sbp", "#1f77b4", "--", "MM baseline (SBP)"),
        ("StageV_V500_z3.2", "sbp", "#ff7f0e", "-", "$V=500,z=3.2,n=2\\times10^{-3}$ (SBP)"),
        ("StageV_V1000_z4.0", "sbp", "#d62728", "-", "$V=1000,z=4,n=2\\times10^{-3}$ (SBP)"),
        ("StageV_V1000_z4.0", "tight_all_bias", "#9467bd", "--", "$V=1000,z=4$ (tight $\\sigma_b=0.05$)"),
        ("CV_limit_V1000_z4", "fixed_bias", "#222222", ":", "$V=1000,z=4$ CV limit (fixed bias)"),
    ]
    for cfg, pr, col, ls, lbl in styles:
        sub = [r for r in rm if r["config"] == cfg and r["prior"] == pr]
        ax.plot([r["k_max_B"] for r in sub], [r["sigma_fNL_eq"] for r in sub],
                marker="o", ms=3.5, color=col, ls=ls, lw=1.6, label=lbl)
    ax.axhline(46, color="crimson", ls="--", lw=1.0, alpha=0.7)
    ax.axhline(1.0, color="k", ls="-", lw=1.0, alpha=0.5, label="$\\sigma=1$ target")
    ax.set_yscale("log")
    ax.set_ylim(0.2, 200)
    ax.set_xlabel(r"$k_{\max}^B\;[h\,\mathrm{Mpc}^{-1}]$")
    ax.set_ylabel(r"Marginalized $\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_title(r"Survey & Prior Roadmap Toward $\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})\sim\mathcal{O}(1)$")
    ax.legend(fontsize=7.3, loc="upper right")
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_phase_diagram_O1.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_forecasts()
    fig2_bpsi_and_greedy()
    fig3_modelling_bias()
    fig4_roadmap()
    print("All 4 figures saved to", FIG_DIR)
