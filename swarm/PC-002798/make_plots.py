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
                                         ("MegaMapper", "MegaMapper ($154\\,h^{-3}\\mathrm{Gpc}^3$, Tab. 2 fid. 29M)")]):
        rows = sw[sname]
        ks = [r["k_max_B"] for r in rows]
        for pk, lbl, col, ls in prior_styles:
            ys = [r["B02"][pk] for r in rows]
            ax.plot(ks, ys, label=lbl, color=col, linestyle=ls, marker="o", markersize=3.5, lw=1.6)
        if sname == "MegaMapper":
            if "MegaMapper_Sailer21" in sw:
                ys_s = [r["B02"]["conservative"] for r in sw["MegaMapper_Sailer21"]]
                ax.plot(ks, ys_s, label="Sailer+21 (Tab. 2 $\\bar n$, Eq. 3 $b_1$, cons.)",
                        color="#8c564b", linestyle="--", marker="s", markersize=3.0, lw=1.4)
            if "MegaMapper_Ideal" in sw:
                ys_i = [r["B02"]["conservative"] for r in sw["MegaMapper_Ideal"]]
                ax.plot(ks, ys_i, label="Ferraro+19 Tab. 1 ideal (88M, cons.)",
                        color="#e377c2", linestyle="-.", marker="^", markersize=3.2, lw=1.5)
        ax.axhline(46, color="crimson", ls="--", lw=1.2, alpha=0.85, label="Planck 2018 ($\\approx 46$)")
        ax.axhline(21, color="darkred", ls=":", lw=1.1, alpha=0.8, label="CMB-S4 ($\\approx 21$)")
        ax.axhline(1, color="black", ls="-", lw=0.8, alpha=0.4)
        ax.set_yscale("log")
        ax.set_ylim(0.5, 6500)
        ax.set_xlim(0.055, 0.41)
        ax.set_xlabel(r"$k_{\max}^B\;[h\,\mathrm{Mpc}^{-1}]$")
        ax.set_title(title)
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_ylabel(r"Marginalized $\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$ ($P_{0,2,4}+B_{0,2}$)")
    axes[2].legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.5)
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
        ("MegaMapper", "disp", "#d62728", "-", "MM Tab. 2 stat. only (cons.)"),
        ("MegaMapper", "disp", "#d62728", "--", "MM Tab. 2 + 2L th. err ($k_{\\rm NL}\\propto D^{-1}$)"),
        ("MegaMapper", "delta2", "#2ca02c", "--", "MM Tab. 2 + 2L th. err ($\\Delta^2=1$)"),
    ]:
        sub = [r for r in rows_2l if r["survey"] == sn and r["kNL_law"] == law and r["prior"] == "conservative"]
        y = [r["sigma"] for r in sub] if ls == "-" else [r["sigma_th_marg"] for r in sub]
        ax.plot([r["k_max_B"] for r in sub], y, marker="o", ms=3.5, color=col, ls=ls, lw=1.6, label=lbl)
    sub_sbp = [r for r in rows_2l if r["survey"] == "MegaMapper" and r["kNL_law"] == "disp" and r["prior"] == "sbp"]
    ax.plot([r["k_max_B"] for r in sub_sbp], [r["sigma_th_marg"] for r in sub_sbp],
            "s:", color="#ff7f0e", ms=3.5, lw=1.5, label="MM Tab. 2 + 2L th. err (SBP, $D^{-1}$)")
    sub_id = [r for r in rows_2l if r["survey"] == "MegaMapper_Ideal" and r["kNL_law"] == "disp" and r["prior"] == "conservative"]
    if sub_id:
        ax.plot([r["k_max_B"] for r in sub_id], [r["sigma_th_marg"] for r in sub_id],
                "^--", color="#9467bd", ms=3.5, lw=1.5, label="MM Tab. 1 ideal + 2L th. err (cons., $D^{-1}$)")
    ax.axhline(46, color="crimson", ls=":", lw=1.1, label="Planck 2018 ($\\approx 46$)")
    ax.axhline(21, color="darkred", ls=":", lw=1.0, label="CMB-S4 ($\\approx 21$)")
    ax.set_yscale("log")
    ax.set_ylim(5, 250)
    ax.set_xlabel(r"$k_{\max}^B\;[h\,\mathrm{Mpc}^{-1}]$")
    ax.set_ylabel(r"$\sigma_{\mathrm{tot}}(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_title("Theory-Error-Marginalized Floor (MegaMapper)")
    ax.legend(fontsize=6.6, loc="upper right")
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
        ("MegaMapper", "disp", "conservative", "#d62728", "s", "MM Tab. 2 fid. cons. ($D^{-1}$)"),
        ("MegaMapper", "disp", "sbp", "#ff7f0e", "^", "MM Tab. 2 fid. SBP ($D^{-1}$)"),
        ("MegaMapper_Ideal", "disp", "conservative", "#9467bd", "v", "MM Tab. 1 ideal cons. ($D^{-1}$)"),
        ("MegaMapper", "delta2", "sbp", "#2ca02c", "D", "MM Tab. 2 fid. SBP ($\\Delta^2=1$)"),
    ]:
        sub = [r for r in rows_2l if r["survey"] == sn and r["kNL_law"] == law and r["prior"] == pr]
        if not sub:
            continue
        ax.plot([r["sigma"] for r in sub], [abs(r["ratio"]) for r in sub],
                marker=mk, color=col, lw=1.6, label=lbl)
        for r in sub:
            if r["k_max_B"] in (0.10, 0.20, 0.30, 0.40):
                off = (3, 2)
                if pr == "sbp" and law == "disp" and r["k_max_B"] in (0.30, 0.40):
                    off = (-20, -2)
                elif sn == "MegaMapper_Ideal" and r["k_max_B"] == 0.10:
                    off = (-18, -8)
                ax.annotate(f"{r['k_max_B']:.2f}", (r["sigma"], abs(r["ratio"])),
                            fontsize=6.3, xytext=off, textcoords="offset points", color=col)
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


def fig5_convergence_and_waterfall():
    ct = load("convergence_tables.json")["B_triangle_binning_all_bins"]
    fc = load("forecasts_summary.json")
    wf = fc["assumption_waterfall"]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.7))

    # Left: All-survey triangle-binning convergence (M0 center_closed vs M1 all_bins_keff)
    ax = axes[0]
    series = [
        ("MegaMapper_kB020", "MegaMapper ($k_{\\max}^B=0.20$)", "#d62728", "o"),
        ("DESI_Y5_kB015",    "DESI-Y5 ($k_{\\max}^B=0.15$)",    "#1f77b4", "s"),
        ("Euclid_kB015",     "Euclid ($k_{\\max}^B=0.15$)",     "#2ca02c", "^"),
        ("Euclid_kB040",     "Euclid ($k_{\\max}^B=0.40$)",     "#9467bd", "D"),
    ]
    for tag, lbl, col, mk in series:
        rows = ct[tag]
        m0 = [r for r in rows if r["mode"] == "center_closed"]
        m1 = [r for r in rows if r["mode"] == "all_bins_keff"]
        ref = [r["combined_B02"] for r in m1 if abs(r["dk_B"] - 0.005) < 1e-6][0]
        ax.plot([r["dk_B"] for r in m0], [r["combined_B02"] / ref for r in m0],
                color=col, marker=mk, ls="-", lw=1.6, ms=4.5, label=lbl + " (M0)")
        ax.plot([r["dk_B"] for r in m1], [r["combined_B02"] / ref for r in m1],
                color=col, marker=mk, ls="--", lw=1.1, ms=3.5, alpha=0.65)
    ax.axhline(1.0, color="k", lw=0.9, ls=":")
    ax.axhspan(0.99, 1.01, color="gray", alpha=0.12, label="$\\pm 1\\%$ continuum band")
    ax.axvline(0.005, color="darkgreen", ls="-.", lw=1.1, alpha=0.8, label="Prod. $\\Delta k_B=0.005$")
    ax.invert_xaxis()
    ax.set_xlabel(r"Triangle bin width $\Delta k_B\;[h\,\mathrm{Mpc}^{-1}]$ (finer $\rightarrow$)")
    ax.set_ylabel(r"$\sigma(f_{\mathrm{NL}}^{\mathrm{eq}}) / \sigma_{\mathrm{M1}}(\Delta k_B=0.005)$ ($P+B_{0,2}$)")
    ax.set_title("Binning Convergence: Center-Closed M0 (solid) vs. $k_{\\rm eff}$ M1 (dash)")
    ax.set_ylim(0.85, 1.06)
    ax.legend(fontsize=7.3, loc="lower right", framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # Right: Step-by-step assumption waterfall to arXiv:2307.04992 & arXiv:2211.14899
    ax = axes[1]
    w23 = wf["to_2307_04992"]
    w22 = wf["to_2211_14899"]
    b_40 = w22["branch_Tab1_rescaled_40M"]["zgrow_FoG"]
    b_88 = w22["branch_Tab1_88M"]["zgrow_FoG"]
    labels = [
        "Baseline\nTab. 2 (29M)\nB024 0.25/0.20",
        "Tab. 1 ideal\n(88M, 4-bin)\nB024 0.25/0.20",
        "2307: 2-bin\nMMo (131M)\nB024 tree cut",
        "2307: +fixed\nlead stoch.\n(our code)",
        "2307 pub.\nMMo Tree-B\n/ 1L-B",
        "2211: 40M\nz-grow FoG\nB0 14p B/C",
        "2211: Tab.1 88M\nz-grow FoG\nB0 14p B/C",
        "2211 pub.\n(+Q0) B0\nB / C",
    ]
    xs = np.arange(len(labels))
    vals_a = [
        w23["step0_fiducial_Tab2_4bin_B024"],
        w23["step1_Tab1_4bin_B024"],
        w23["step3_mmo_2bin_tree_kmax_cons"],
        w23["step4b_mmo_2bin_2307_priors"],
        w23["pub_2307_MMo_treeB"],
        b_40["single_14p_B"],
        b_88["single_14p_B"],
        w22["pub_2211_B"],
    ]
    colors = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728", "#8c564b", "#17becf", "#9467bd", "#555555"]
    ax.bar(xs, vals_a, width=0.62, color=colors, alpha=0.88, edgecolor="black", lw=0.6)
    ax.plot(4, w23["pub_2307_MMo_1LB"], "v", color="gold", mec="black", ms=7.5, zorder=5, label="2307 1L-B (17.7)")
    ax.plot(5, b_40["joint_14p_B"], "o", mfc="white", mec="#0b6e78", mew=1.5, ms=6.2, zorder=6, label=f"2211 joint eq+orth B ({b_40['joint_14p_B']:.1f} / {b_88['joint_14p_B']:.1f})")
    ax.plot(6, b_88["joint_14p_B"], "o", mfc="white", mec="#5b2c6f", mew=1.5, ms=6.2, zorder=6)
    ax.plot(5, b_40["single_14p_C"], "s", color="cyan", mec="black", ms=5.8, zorder=5, label=f"2211 40M 14p C ({b_40['single_14p_C']:.1f})")
    ax.plot(6, b_88["single_14p_C"], "^", color="violet", mec="black", ms=6.3, zorder=5, label=f"2211 88M 14p C ({b_88['single_14p_C']:.1f})")
    ax.plot(7, w22["pub_2211_C"], "D", color="lime", mec="black", ms=5.8, zorder=5, label="2211 pub. C (17)")
    for xi, v in zip(xs, vals_a):
        ax.text(xi, v + 0.9, f"{v:.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.axhline(46, color="crimson", ls="--", lw=1.1, label="Planck ($\\approx 46$)")
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=6.3)
    ax.set_ylim(0, 68)
    ax.set_ylabel(r"MegaMapper $\sigma(f_{\mathrm{NL}}^{\mathrm{eq}})$")
    ax.set_title("Assumption Waterfall: Tab. 2 $\\rightarrow$ 2307.04992 & 2211.14899")
    ax.legend(fontsize=6.3, loc="upper right", framealpha=0.92)
    ax.grid(True, axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_convergence_and_waterfall.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_forecasts()
    fig2_bpsi_and_greedy()
    fig3_modelling_bias()
    fig4_roadmap()
    fig5_convergence_and_waterfall()
    print("All 5 figures saved to", FIG_DIR)
