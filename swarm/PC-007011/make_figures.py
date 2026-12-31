#!/usr/bin/env python3
"""Generate publication-quality figures for PC-007011 from saved JSON/NPZ outputs."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 10.3,
    "legend.fontsize": 7.3,
    "figure.dpi": 160,
})


def fig1_pb_cuts(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.9), sharex=True)
    k_vals = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]

    for col, shape in enumerate(["local", "equilateral"]):
        p = f"pb_results_{shape}.json"
        if not os.path.exists(p):
            continue
        r = json.load(open(p))
        r6 = r.get("no_bstoch_ablation", None)
        ab = json.load(open(f"ablations_{shape}.json")) if os.path.exists(f"ablations_{shape}.json") else None
        ax_s, ax_b = axes[0, col], axes[1, col]

        sP = [r["P_only"]["gb3"][f"{k:.2f}"]["sig_model"] for k in k_vals]
        sPB8 = [r["PB_full"]["gb3"][f"{k:.2f}_{k:.2f}"]["sig_model"] for k in k_vals]
        sAs8 = [r["PB_full"]["gb3"][f"0.20_{k:.2f}"]["sig_model"] for k in k_vals]

        if shape == "local":
            ax_s.plot(k_vals, sP, "o--", color="#6c757d", label=r"$P(k)$ only (flat $f_{\rm NL}$)")
        ax_s.plot(k_vals, sPB8, "s-", color="#1f77b4", lw=2.0, label=r"$P(k)+B(k)$ matched (8p, flat $B_{\rm stoch}$)")
        ax_s.plot(k_vals, sAs8, "^-", color="#d62728", lw=2.0, label=r"$P(0.20)+B(k)$ asym. (8p)")
        if r6 is not None:
            sPB6 = [r6["PB_full"]["gb3"][f"{k:.2f}_{k:.2f}"]["sig_model"] for k in k_vals]
            ax_s.plot(k_vals, sPB6, "s:", color="#1f77b4", lw=1.3, alpha=0.6, label=r"$P(k)+B(k)$ matched (6p, no $B_{\rm stoch}$)")
        if ab is not None:
            k_oc = [0.10, 0.14, 0.18]
            sOC2 = [ab["cov_and_prior_ablation"][f"{k:.2f}_{k:.2f}"]["PBOC2_sig"] for k in k_oc]
            ax_s.plot(k_oc, sOC2, "d:", color="#2ca02c", lw=1.7, label=r"$P(k)+B(k)+\mathrm{OC}_2$ (8p)")

        ax_s.set_title(f"{shape.capitalize()} model ($f_{{\\rm NL}}^{{\\rm true}}=0$, 8p flat priors, $n_{{\\rm mock}}={r['n_mock']}$)")
        ax_s.set_ylabel(r"$\sigma_{\rm flat}(f_{\mathrm{NL}})$")
        ax_s.grid(alpha=0.3)
        ax_s.legend(frameon=False)

        for mt, col_m, mk, lbl in [
            ("grav", "#1f77b4", "o", "FastPM grav (8p matched)"),
            ("gb3", "#ff7f0e", "s", "FastPM+cubic (8p matched)"),
            ("gb3_poiss", "#d62728", "^", "FastPM+cubic+Poisson (8p matched)"),
        ]:
            bs = [r["PB_full"][mt][f"{k:.2f}_{k:.2f}"]["bias_over_sig_model"] for k in k_vals]
            se = [r["PB_full"][mt][f"{k:.2f}_{k:.2f}"]["bias_over_sig_se"] for k in k_vals]
            ax_b.errorbar(k_vals, bs, yerr=se, fmt=f"{mk}-", color=col_m, capsize=3, lw=1.8, label=lbl)

        bs_as = [r["PB_full"]["gb3_poiss"][f"0.20_{k:.2f}"]["bias_over_sig_model"] for k in k_vals]
        se_as = [r["PB_full"]["gb3_poiss"][f"0.20_{k:.2f}"]["bias_over_sig_se"] for k in k_vals]
        ax_b.errorbar(k_vals, bs_as, yerr=se_as, fmt="v--", color="#9467bd", capsize=3, lw=1.5,
                      label="FastPM+cubic+Poisson (8p P(0.20)+B)")

        if r6 is not None:
            bs6 = [r6["PB_full"]["gb3_poiss"][f"{k:.2f}_{k:.2f}"]["bias_over_sig_model"] for k in k_vals]
            ax_b.plot(k_vals, bs6, "x:", color="#8c564b", lw=1.4, alpha=0.85,
                      label=r"6p no-$B_{\rm stoch}$ (FastPM+cubic+Poiss)")

        ax_b.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14, label=r"$|\Delta f_{\mathrm{NL}}/\sigma| \leq 0.25$")
        ax_b.axhline(0.0, color="k", lw=0.7)
        ax_b.set_xlabel(r"$k_{\max}\;[h\,\mathrm{Mpc}^{-1}]$")
        ax_b.set_ylabel(r"$\Delta f_{\mathrm{NL}} / \sigma_{\rm flat}(f_{\mathrm{NL}})$")
        ax_b.set_ylim(-1.6, 0.65) if shape == "local" else ax_b.set_ylim(-0.35, 1.75)
        ax_b.grid(alpha=0.3)
        ax_b.legend(frameon=True, framealpha=0.88, edgecolor="none", fontsize=6.9, loc="best")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_pb_scale_cuts.png"))
    plt.close(fig)


def fig2_sm_flp(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.2))
    any_data = False
    for col, shape in enumerate(["local", "equilateral"]):
        p_sm = f"sm_pure_n48_{shape}.json"
        if not os.path.exists(p_sm):
            continue
        any_data = True
        r = json.load(open(p_sm))
        cfgs = r["configs"]
        keys = list(cfgs.keys())
        x = np.arange(len(keys))
        xlbl = [k.replace("kF", "k_F=").replace("_kS", "\nk_S=") for k in keys]
        ax_s, ax_b = axes[0, col], axes[1, col]

        s_pf = [cfgs[k]["P_full"]["sig_G"] for k in keys]
        s_om = [cfgs[k]["P_plus_wOM"]["sig_G"] for k in keys]
        s_sm = [cfgs[k]["P_plus_wSM"]["sig_G"] if "P_plus_wSM" in cfgs[k] else np.nan for k in keys]

        w = 0.25
        ax_s.bar(x - w, s_pf, width=w, color="#6c757d", label=r"$P(0.14)$ (hyb baseline)")
        ax_s.bar(x, s_om, width=w, color="#1f77b4", label=r"$P(0.14) + w\,O(M)_{LHH}^{\rm cal}$")
        ax_s.bar(x + w, np.nan_to_num(s_sm, nan=0.0), width=w, color="#9467bd", label=r"$P(0.14) + w\,\mathrm{SM}_{\exp(-M)}^{\rm cal}$")
        ax_s.set_xticks(x); ax_s.set_xticklabels(xlbl, fontsize=8)
        ax_s.set_ylim(0, 92 if shape == "local" else 1350)
        ax_s.set_title(f"{shape.capitalize()} model: pure $(L,H,H)$ recovery ($N=48^3, k_P=0.14, f_{{\\rm NL}}=0$)")
        ax_s.set_ylabel(r"Godambe $\sigma_G(f_{\mathrm{NL}})$ (Gauss prior)")
        ax_s.grid(axis="y", alpha=0.3)
        ax_s.legend(frameon=False, fontsize=7.6, loc="upper right", ncol=1)

        for mt, col_m, mk, lbl, dx in [
            ("grav", "#1f77b4", "o", "grav (wO(M))", -0.10),
            ("gb3", "#ff7f0e", "s", "gb3 (wO(M))", 0.0),
            ("gb3_poiss", "#d62728", "^", "poiss (wO(M))", +0.10),
        ]:
            bs = [cfgs[k]["P_plus_wOM"][mt]["b_over_s"] for k in keys]
            se = [cfgs[k]["P_plus_wOM"][mt]["b_over_s_se"] for k in keys]
            ax_b.errorbar(x + dx, bs, yerr=se, fmt=f"{mk}-", color=col_m, capsize=3, lw=1.6, label=lbl)
        ax_b.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
        ax_b.axhline(0.0, color="k", lw=0.7)
        ax_b.set_xticks(x); ax_b.set_xticklabels(xlbl, fontsize=8)
        ax_b.set_ylabel(r"$\Delta f_{\mathrm{NL}} / \sigma_G(f_{\mathrm{NL}})$")
        ax_b.grid(alpha=0.3)
        ax_b.legend(frameon=False, fontsize=7.6)

    if any_data:
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig2_sm_flp_recovery.png"))
    plt.close(fig)


def fig3_convergence_and_hmc(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.1))
    if os.path.exists("fastpm_convergence.json"):
        c = json.load(open("fastpm_convergence.json"))
        kc = c["k_centers"]
        ax = axes[0]
        for nm, st in [("PM64_s10", "o--"), ("PM96_s10", "s-"), ("PM96_s20", "^:")]:
            if nm in c["configs"]:
                ax.plot(kc, c["configs"][nm]["P_over_P128"], st, label=f"{nm} ($P/P_{{128}}$)")
        ax.axhline(1.0, color="k", lw=0.8)
        ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
        ax.set_ylabel(r"$P(k) / P_{\mathrm{PM128}}(k)$")
        ax.set_title("FastPM resolution & timestep convergence")
        ax.set_ylim(0.74, 1.04)
        ax.grid(alpha=0.3)
        ax.legend(frameon=False)

    ax2 = axes[1]
    if os.path.exists("hmc_map_vs_exact_n32.json"):
        rows = json.load(open("hmc_map_vs_exact_n32.json"))
        loc = [r for r in rows if r["shape"] == "local"][0]
        labels = ["MAP\n(no det)", "MAP +\nWiener det", "Exact 3D\nYoshida HMC"]
        vals = [loc["mean_s_map"], loc["mean_s_map_wiener"], loc["mean_s_hmc"]]
        errs = [0.0, 0.0, loc["se_s_hmc_across_boxes"]]
        cols = ["#d62728", "#ff7f0e", "#2ca02c"]
        ax2.bar(np.arange(3), vals, yerr=errs, color=cols, capsize=4, width=0.55)
        ax2.axhline(0.0, color="k", lw=0.8)
        ax2.set_xticks(np.arange(3)); ax2.set_xticklabels(labels)
        ax2.set_ylabel(r"Mean score $\partial_{f_{\rm NL}}\ln\mathcal{L}$ ($f_{\rm NL}^{\rm true}=0$)")
        ax2.set_title(r"Local FLI Laplace bias ($N=32^3$, $k_F=0.095$)")
        ax2.grid(axis="y", alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_convergence_and_hmc.png"))
    plt.close(fig)


def fig4_ablations(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    if not os.path.exists("bonus_ablations.json"):
        return
    ba = json.load(open("bonus_ablations.json"))
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.3))

    ax = axes[0]
    ks = [0.06, 0.09, 0.12, 0.15, 0.18]
    for nb, col, mk in [("1e-04", "#d62728", "o"), ("3e-04", "#ff7f0e", "s"), ("1e-03", "#1f77b4", "^")]:
        bl8 = [ba["nbar_ablation"]["local"][nb][f"{k:.2f}"]["pb_bs"] for k in ks]
        be8 = [ba["nbar_ablation"]["equilateral"][nb][f"{k:.2f}"]["pb_bs"] for k in ks]
        ax.plot(ks, bl8, f"{mk}-", color=col, lw=1.8, label=f"8p local $\\bar{{n}}={nb}$")
        ax.plot(ks, be8, f"{mk}--", color=col, lw=1.4, alpha=0.85, label=f"8p equil $\\bar{{n}}={nb}$")
    # Overlay 6p no-B_stoch at nbar=1e-4 to show what marginalizing B_stoch removes
    if "pb_6p_bs" in ba["nbar_ablation"]["local"]["1e-04"]["0.18"]:
        bl6 = [ba["nbar_ablation"]["local"]["1e-04"][f"{k:.2f}"]["pb_6p_bs"] for k in ks]
        be6 = [ba["nbar_ablation"]["equilateral"]["1e-04"][f"{k:.2f}"]["pb_6p_bs"] for k in ks]
        ax.plot(ks, bl6, "x:", color="#7f7f7f", lw=1.3, label=r"6p no-$B_{\rm stoch}$ ($\bar{n}=10^{-4}$)")
        ax.plot(ks, be6, "+:", color="#7f7f7f", lw=1.3)
    ax.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
    ax.axhline(0.0, color="k", lw=0.7)
    ax.set_xlabel(r"$k_{\max}\;[h\,\mathrm{Mpc}^{-1}]$ (matched $P+B$, $\Delta k_B=0.03$, $f_{\rm NL}=0$)")
    ax.set_ylabel(r"$\Delta f_{\mathrm{NL}} / \sigma_{\rm flat}(f_{\mathrm{NL}})$")
    ax.set_title(r"Density scaling: 8p (with $B_{\rm stoch}$) vs 6p (no $B_{\rm stoch}$)")
    ax.set_ylim(-2.6, 2.6)
    ax.grid(alpha=0.3)
    ax.legend(frameon=True, framealpha=0.88, edgecolor="none", fontsize=6.5, ncol=2, loc="upper left")

    ax2 = axes[1]
    labels = ["fixed_univ", "prior_0.5", "prior_1.0", "prior_2.0", "flat_bphi"]
    x = np.arange(len(labels))
    x_lbl = ["univ.\nfixed", r"$\sigma=0.5$", r"$\sigma=1.0$", r"$\sigma=2.0$", "flat\n" + r"$b_\phi$"]
    for kp, col, mk in [("0.18_0.10", "#d62728", "^"), ("0.14_0.14", "#1f77b4", "s"), ("0.18_0.18", "#2ca02c", "o")]:
        y1 = [ba["bphi_prior_ablation"][kp][l]["sig"] for l in labels]
        y2 = [ba["bphi_prior_ablation"][kp][l]["sig_flat_fnl"] for l in labels]
        ax2.plot(x, y1, f"{mk}-", color=col, lw=1.8, label=f"({kp}) 8p $f_{{\\rm NL}}$ prior 100")
        ax2.plot(x, y2, f"{mk}--", color=col, lw=1.3, alpha=0.75, label=f"({kp}) 8p flat $f_{{\\rm NL}}$")
    ax2.set_xticks(x)
    ax2.set_xticklabels(x_lbl)
    ax2.set_ylabel(r"$\sigma(f_{\mathrm{NL}}^{\mathrm{loc}})$ at $f_{\mathrm{NL}}=50$")
    ax2.set_title(r"$b_\phi$ prior sensitivity (8p with $B_{\rm stoch}$, cf. 2410.18039)")
    ax2.grid(alpha=0.3)
    ax2.legend(frameon=False, fontsize=6.9)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_ablations.png"))
    plt.close(fig)


def fig5_nonzero_and_bstoch(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    if not (os.path.exists("pb_nonzero_results_local.json") and os.path.exists("ablations_local.json")):
        return
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.0))

    # Panel A (top-left): Stochastic bispectrum prior sensitivity sweep (Poisson-centered N(1, sig_c^2) & zero-centered N(0, sig_c^2))
    ax1 = axes[0, 0]
    sig_lbls = ["fixed", "0.1", "0.2", "0.3", "0.5", "1", "2", "5", "10", "flat"]
    x_sc = np.arange(len(sig_lbls))
    ab_l = json.load(open("ablations_local.json"))
    ab_e = json.load(open("ablations_equilateral.json"))

    for ab, suite, col, mk, lbl in [
        (ab_l, "fnl_zero", "#1f77b4", "o", r"Local $f_{\rm NL}=0$ (Poiss-ctr $\mathcal{N}(1,\sigma_c^2)$)"),
        (ab_l, "fnl_nonzero_pos", "#1f77b4", "s", r"Local $f_{\rm NL}=+50$ (Poiss-ctr)"),
        (ab_e, "fnl_zero", "#d62728", "^", r"Equil $f_{\rm NL}=0$ (Poiss-ctr, uncon)"),
        (ab_e, "fnl_nonzero_pos", "#d62728", "v", r"Equil $f_{\rm NL}=+500$ (Poiss-ctr, uncon)"),
    ]:
        sw = ab["bstoch_prior_sweep"][suite]["poisson_centered_1_1"]
        ys = [sw[s]["ratio"] for s in sig_lbls]
        ls = "-" if suite == "fnl_zero" else "--"
        ax1.plot(x_sc, ys, f"{mk}{ls}", color=col, lw=1.7, ms=5, label=lbl)
    # Monotone-prefix curve for equil f_NL=0 & +500 (smooth, no k=0.18 non-monotone cliff)
    sw_e0p = ab_e["bstoch_prior_sweep"]["fnl_zero"]["poisson_centered_1_1"]
    sw_ep = ab_e["bstoch_prior_sweep"]["fnl_nonzero_pos"]["poisson_centered_1_1"]
    ax1.plot(x_sc, [sw_e0p[s]["mono_ratio"] for s in sig_lbls], "d:", color="#9467bd", lw=1.4, ms=4, label=r"Equil $f_{\rm NL}=0$ (Poiss-ctr, monotone)")
    ax1.plot(x_sc, [sw_ep[s]["mono_ratio"] for s in sig_lbls], "p:", color="#ff7f0e", lw=1.4, ms=4, label=r"Equil $f_{\rm NL}=+500$ (Poiss-ctr, monotone)")
    # Zero-centered diagnostic for f_NL=0 local
    sw_l0 = ab_l["bstoch_prior_sweep"]["fnl_zero"]["zero_centered_0_0"]
    ax1.plot(x_sc, [sw_l0[s]["ratio"] for s in sig_lbls], "x:", color="#1f77b4", lw=1.2, alpha=0.65, label=r"Local $f_{\rm NL}=0$ (zero-ctr $\mathcal{N}(0,\sigma_c^2)$)")
    ax1.axhline(1.0, color="k", lw=0.7)
    ax1.set_xticks(x_sc); ax1.set_xticklabels(sig_lbls, fontsize=8.0)
    ax1.set_xlabel(r"Prior width $\sigma_c$ on $(A_{\rm shot,0}, B_{\rm shot})$")
    ax1.set_ylabel(r"Cutoff gain $\sigma_{\rm matched} / \sigma_{\rm asym}$ ($\tau=0.25$)")
    ax1.set_title(r"Gain vs $(A_{\rm shot,0}, B_{\rm shot})$ prior width (gb3_poiss)")
    ax1.set_ylim(0.96, 1.98)
    ax1.grid(alpha=0.3)
    ax1.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6.3, loc="upper left")

    # Panel B (top-right): Nonzero-PNG nonlinear signal recovery (8-param flat vs Gauss f_NL prior)
    ax2 = axes[0, 1]
    cuts_show = ["0.08_0.08", "0.10_0.10", "0.14_0.14", "0.18_0.18", "0.20_0.18"]
    xlbl = ["0.08\n(eq)", "0.10\n(eq)", "0.14\n(eq)", "0.18\n(eq)", "0.20+0.18\n(asym)"]
    x = np.arange(len(cuts_show))
    nz_l = json.load(open("pb_nonzero_results_local.json"))["signal_recovery_from_zero"]
    nz_e = json.load(open("pb_nonzero_results_equilateral.json"))["signal_recovery_from_zero"]
    ax2.errorbar(x - 0.14, [nz_l[c]["flat"]["gb3_poiss"]["bias_over_sig"] for c in cuts_show],
                 yerr=[nz_l[c]["flat"]["gb3_poiss"]["bias_over_sig_se"] for c in cuts_show],
                 fmt="s-", color="#1f77b4", capsize=3, lw=1.7, label=r"Local $+50$: 8p flat (gb3_poiss)")
    ax2.errorbar(x - 0.04, [nz_e[c]["flat"]["gb3_poiss"]["bias_over_sig"] for c in cuts_show],
                 yerr=[nz_e[c]["flat"]["gb3_poiss"]["bias_over_sig_se"] for c in cuts_show],
                 fmt="^-", color="#d62728", capsize=3, lw=1.7, label=r"Equil $+500$: 8p flat (gb3_poiss)")
    ax2.plot(x + 0.06, [nz_l[c]["flat"]["gb3"]["bias_over_sig"] for c in cuts_show],
             "o--", color="#1f77b4", lw=1.2, alpha=0.75, label=r"Local $+50$: 8p flat (gb3)")
    ax2.plot(x + 0.14, [nz_e[c]["flat"]["gb3"]["bias_over_sig"] for c in cuts_show],
             "v--", color="#d62728", lw=1.2, alpha=0.75, label=r"Equil $+500$: 8p flat (gb3)")
    ax2.plot(x, [nz_l[c]["gauss"]["exact_model"]["bias_over_sig"] for c in cuts_show],
             "x:", color="#555555", lw=1.4, label="Gauss prior: exact model (local $+50$)")
    ax2.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
    ax2.axhline(0.0, color="k", lw=0.7)
    ax2.set_xticks(x); ax2.set_xticklabels(xlbl, fontsize=8.2)
    ax2.set_ylabel(r"$(\hat{f}_{\mathrm{NL}} - f_{\mathrm{NL}}^{\mathrm{true}}) / \sigma$")
    ax2.set_title(r"Nonzero-PNG nonlinear recovery (8p with flat $B_{\rm stoch}$)")
    ax2.set_ylim(-0.48, 0.56)
    ax2.grid(alpha=0.3)
    ax2.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6.6, loc="lower left")

    # Panel C (bottom-left): Clipping vs pure-Poisson component separation (from bstoch_diagnostics.json)
    ax3 = axes[1, 0]
    if os.path.exists("bstoch_diagnostics.json"):
        diag = json.load(open("bstoch_diagnostics.json"))
        comp = diag["clipping_vs_poisson"]["shapes"]["equilateral"]
        ks_c = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]
        for nm, col, mk, ls, lbl in [
            ("gb3", "#2ca02c", "o", "--", "Unclipped FastPM+cubic (gb3)"),
            ("gb3_clip", "#ff7f0e", "s", "-", r"Void-rectified max(1+$\delta_g$,0) Gauss (gb3_clip)"),
            ("gb3_poiss", "#d62728", "^", "-", "Void-rectified Poisson (gb3_poiss)"),
            ("poiss_only", "#1f77b4", "d", "-", "Pure Poisson (gb3_poiss - gb3_clip)"),
            ("2lpt_clip", "#9467bd", "v", ":", "2LPT void-rectified Gauss (2lpt_clip)"),
        ]:
            ys = [comp[f"{k:.2f}"][nm]["bs"] for k in ks_c]
            es = [comp[f"{k:.2f}"][nm]["bs_se"] for k in ks_c]
            ax3.errorbar(ks_c, ys, yerr=es, fmt=f"{mk}{ls}", color=col, capsize=2.5, lw=1.6, label=lbl)
        ax3.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
        ax3.axhline(0.0, color="k", lw=0.7)
        ax3.set_xlabel(r"Matched $k_{\max}\;[h\,\mathrm{Mpc}^{-1}]$ (Equilateral, 8p flat)")
        ax3.set_ylabel(r"$\Delta f_{\mathrm{NL}}^{\mathrm{eq}} / \sigma_{\rm flat}$")
        ax3.set_title("Bias separation: void-clipping vs pure Poisson (32 boxes)")
        ax3.set_ylim(-0.30, 0.56)
        ax3.grid(alpha=0.3)
        ax3.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6.5, loc="upper left")

        # Panel D (bottom-right): Extended-k scale-cut test (N_g=96^3, k_P<=0.285, k_B<=0.24)
        ax4 = axes[1, 1]
        ext = diag["extended_k_n96"]
        kB96 = ext["kB_grid"]
        kP96 = ext["kP_grid"]
        for sh, col, mk in [("local", "#1f77b4", "o"), ("equilateral", "#d62728", "^")]:
            shd = ext["shapes"][sh]
            pb_p = [shd["PB_8p_flat"]["gb3_poiss"][f"{k:.3f}_{k:.3f}"]["bs"] for k in kB96]
            pb_p_se = [shd["PB_8p_flat"]["gb3_poiss"][f"{k:.3f}_{k:.3f}"]["bs_se"] for k in kB96]
            pb_g = [shd["PB_8p_flat"]["gb3"][f"{k:.3f}_{k:.3f}"]["bs"] for k in kB96]
            as_p = [shd["PB_8p_flat"]["gb3_poiss"][f"0.285_{k:.3f}"]["bs"] for k in kB96]
            ax4.errorbar(kB96, pb_p, yerr=pb_p_se, fmt=f"{mk}-", color=col, capsize=2.5, lw=1.7,
                         label=f"{sh.capitalize()} 8p matched (gb3_poiss)")
            ax4.plot(kB96, pb_g, f"{mk}--", color=col, lw=1.2, alpha=0.7,
                     label=f"{sh.capitalize()} 8p matched (gb3)")
            ax4.plot(kB96, as_p, f"{mk}:", color=col, lw=1.3, alpha=0.9,
                     label=f"{sh.capitalize()} 8p $P(0.285)+B(k)$ (gb3_poiss)")
        ax4.axvline(0.18, color="k", ls=":", lw=1.0, label="Baseline $k_B$ ceiling (0.18)")
        ax4.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
        ax4.axhline(0.0, color="k", lw=0.7)
        ax4.set_xlabel(r"$k_B\;[h\,\mathrm{Mpc}^{-1}]$ ($N_g=96^3$, $k_{\rm ic}=0.285$, $\Delta k_B=0.03$)")
        ax4.set_ylabel(r"$\Delta f_{\mathrm{NL}} / \sigma_{\rm flat}$")
        ax4.set_title(r"Extended-$k$ test beyond $0.18\,h/\mathrm{Mpc}$ (8p flat)")
        ax4.set_ylim(-0.42, 1.80)
        ax4.grid(alpha=0.3)
        ax4.legend(frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.3, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig5_nonzero_and_thresholds.png"))
    plt.close(fig)


def fig6_nonpoisson_and_2d(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    if not (os.path.exists("nonpoisson_test.json") and os.path.exists("ablations_local.json")):
        return
    np_d = json.load(open("nonpoisson_test.json"))
    ab_l = json.load(open("ablations_local.json"))
    ab_e = json.load(open("ablations_equilateral.json"))

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))

    # Panel A: 2D single-term A_shot0 vs B_shot decomposition (zero-centered, k=0.18 |bias/sig|)
    ax0 = axes[0]
    cats = ["A=0_B=0", "A=flat_B=0", "A=0_B=flat", "A=flat_B=flat"]
    clbl = ["6p\n(none)", r"7p $A_{\rm shot,0}$" + "\nonly", r"7p $B_{\rm shot}$" + "\nonly", "8p\n(both)"]
    x0 = np.arange(len(cats))
    w = 0.20
    g_l0 = ab_l["bstoch_prior_sweep"]["fnl_zero"]["bstoch_2d_grid"]["zero_centered_0_0"]
    g_lp = ab_l["bstoch_prior_sweep"]["fnl_nonzero_pos"]["bstoch_2d_grid"]["zero_centered_0_0"]
    g_e0 = ab_e["bstoch_prior_sweep"]["fnl_zero"]["bstoch_2d_grid"]["zero_centered_0_0"]
    g_ep = ab_e["bstoch_prior_sweep"]["fnl_nonzero_pos"]["bstoch_2d_grid"]["zero_centered_0_0"]
    ax0.bar(x0 - 1.5*w, [abs(g_l0[c]["k018_bs"]) for c in cats], width=w, color="#1f77b4", label=r"Local $f_{\rm NL}=0$")
    ax0.bar(x0 - 0.5*w, [abs(g_lp[c]["k018_bs"]) for c in cats], width=w, color="#6baed6", label=r"Local $f_{\rm NL}=+50$")
    ax0.bar(x0 + 0.5*w, [abs(g_e0[c]["k018_bs"]) for c in cats], width=w, color="#d62728", label=r"Equil $f_{\rm NL}=0$")
    ax0.bar(x0 + 1.5*w, [abs(g_ep[c]["k018_bs"]) for c in cats], width=w, color="#fc9272", label=r"Equil $f_{\rm NL}=+500$")
    ax0.axhline(0.25, color="#2ca02c", ls="--", lw=1.2, label=r"$|\Delta f_{\rm NL}/\sigma| = 0.25$")
    ax0.set_yscale("log")
    ax0.set_ylim(0.02, 7.0)
    ax0.set_xticks(x0); ax0.set_xticklabels(clbl, fontsize=8.3)
    ax0.set_ylabel(r"$|\Delta f_{\rm NL} / \sigma|$ at matched $k=0.18\,h/\mathrm{Mpc}$")
    ax0.set_title(r"Single-term role: $B_{\rm shot}$ (local) vs $A_{\rm shot,0}$ (equil)")
    ax0.grid(axis="y", alpha=0.3)
    ax0.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6.8, loc="upper right")

    # Panel B: Non-Poisson tracers under Poisson-centered EFT prior N(1, sig_c^2) at k=0.18
    ax1 = axes[1]
    scs = ["fixed", "0.1", "0.5", "1", "2", "5", "flat"]
    xs = np.arange(len(scs))
    for tr, col, mk, lbl in [
        ("poiss", "#2ca02c", "o", "Poisson (1.00/nbar)"),
        ("sat_local", "#d62728", "s", "Super-Poisson sat_local (1.83/nbar)"),
        ("sub_erlang", "#1f77b4", "^", "Sub-Poisson sub_erlang (0.60/nbar)"),
    ]:
        ys_l = [np_d["shapes"]["local"][tr]["poisson_centered_prior_sweep_8p"][s]["k018_bs"] for s in scs]
        ys_e = [np_d["shapes"]["equilateral"][tr]["poisson_centered_prior_sweep_8p"][s]["k018_bs"] for s in scs]
        ax1.plot(xs, ys_l, f"{mk}-", color=col, lw=1.6, ms=4.5, label=f"{lbl} (loc)")
        ax1.plot(xs, ys_e, f"{mk}--", color=col, lw=1.3, ms=4.0, alpha=0.8, label=f"{lbl} (eq)")
    ax1.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
    ax1.axhline(0.0, color="k", lw=0.7)
    ax1.set_xticks(xs); ax1.set_xticklabels(scs, fontsize=8.3)
    ax1.set_xlabel(r"Poisson-centered prior width $\sigma_c$ in $\mathcal{N}(1, \sigma_c^2)$")
    ax1.set_ylabel(r"$\Delta f_{\rm NL}/\sigma$ at matched $k=0.18\;h/\mathrm{Mpc}$")
    ax1.set_title(r"Why tight Poisson priors fail on non-Poisson tracers")
    ax1.set_ylim(-2.5, 2.5)
    ax1.text(0.97, 0.94, r"sat_local @ fixed: $+6.1\sigma$ (eq), $-6.5\sigma$ (loc)",
             transform=ax1.transAxes, fontsize=6.6, color="#d62728", va="top", ha="right")
    ax1.grid(alpha=0.3)
    ax1.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6.1, loc="lower right")

    # Panel C: Finite-size 1-halo sat_1halo (R_1h = 3.5 Mpc/h): 8p vs 10p (+k^2-stoch)
    ax2 = axes[2]
    ks = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]
    for sh, col, mk, sgn_lbl in [("local", "#1f77b4", "o", "Local"), ("equilateral", "#d62728", "^", "Equil")]:
        d8 = np_d["shapes"][sh]["sat_1halo"]["model_8p_flat"]["diag"]
        d10 = np_d["shapes"][sh]["sat_1halo"]["model_10p_k2stoch_flat"]["diag"]
        ax2.errorbar(ks, [d8[f"{k:.2f}"]["bs"] for k in ks], yerr=[d8[f"{k:.2f}"]["bs_se"] for k in ks],
                     fmt=f"{mk}--", color=col, capsize=2.5, lw=1.6, alpha=0.85, label=f"{sgn_lbl}: 8p tree-stoch")
        ax2.errorbar(ks, [d10[f"{k:.2f}"]["bs"] for k in ks], yerr=[d10[f"{k:.2f}"]["bs_se"] for k in ks],
                     fmt=f"{mk}-", color=col, capsize=2.5, lw=2.0, label=f"{sgn_lbl}: 10p +$k^2$-stoch")
    ax2.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14, label=r"$|\Delta f_{\rm NL}/\sigma| \leq 0.25$")
    ax2.axhline(0.0, color="k", lw=0.7)
    ax2.set_xlabel(r"Matched $k_{\max}\;[h\,\mathrm{Mpc}^{-1}]$ (sat_1halo, $R_{\rm 1h}=3.5\,h^{-1}\mathrm{Mpc}$)")
    ax2.set_ylabel(r"$\Delta f_{\rm NL}/\sigma_{\rm flat}$")
    ax2.set_title(r"1-halo scale-dep. noise: 8p vs 10p ($+k^2$)")
    ax2.set_ylim(-0.72, 0.92)
    ax2.grid(alpha=0.3)
    ax2.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6.8, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig6_nonpoisson_and_2d.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_pb_cuts()
    fig2_sm_flp()
    fig3_convergence_and_hmc()
    fig4_ablations()
    fig5_nonzero_and_bstoch()
    fig6_nonpoisson_and_2d()
    print("Generated figures in figures/")
