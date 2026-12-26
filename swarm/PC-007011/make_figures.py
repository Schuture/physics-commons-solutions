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
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.0,
    "figure.dpi": 160,
})


def fig1_pb_cuts(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6), sharex=True)
    k_vals = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]

    for col, shape in enumerate(["local", "equilateral"]):
        p = f"pb_results_{shape}.json"
        if not os.path.exists(p):
            continue
        r = json.load(open(p))
        ab = json.load(open(f"ablations_{shape}.json")) if os.path.exists(f"ablations_{shape}.json") else None
        ax_s, ax_b = axes[0, col], axes[1, col]

        sP = [r["P_only"]["gb3"][f"{k:.2f}"]["sig_model"] for k in k_vals]
        sPB = [r["PB_full"]["gb3"][f"{k:.2f}_{k:.2f}"]["sig_model"] for k in k_vals]
        sAs = [r["PB_full"]["gb3"][f"0.20_{k:.2f}"]["sig_model"] for k in k_vals]

        ax_s.plot(k_vals, sP, "o--", color="#6c757d", label=r"$P(k)$ only")
        ax_s.plot(k_vals, sPB, "s-", color="#1f77b4", lw=2, label=r"$P(k)+B(k)$ matched")
        ax_s.plot(k_vals, sAs, "^-", color="#d62728", lw=2, label=r"$P(0.20)+B(k)$ asym.")
        if ab is not None:
            k_oc = [0.10, 0.14, 0.18]
            sOC2 = [ab["cov_and_prior_ablation"][f"{k:.2f}_{k:.2f}"]["PBOC2_sig"] for k in k_oc]
            ax_s.plot(k_oc, sOC2, "d:", color="#2ca02c", lw=1.8, label=r"$P(k)+B(k)+\mathrm{OC}_2$")

        ax_s.set_title(f"{shape.capitalize()} PNG ($L=1\\,h^{{-1}}$Gpc, $z=0.5$, $\\bar{{n}}=3\\times 10^{{-4}}$)")
        ax_s.set_ylabel(r"$\sigma(f_{\mathrm{NL}})$")
        ax_s.grid(alpha=0.3)
        ax_s.legend(frameon=False)

        for mt, col_m, mk, lbl in [
            ("grav", "#1f77b4", "o", "FastPM grav (matched P+B)"),
            ("gb3", "#ff7f0e", "s", "FastPM+cubic (matched P+B)"),
            ("gb3_poiss", "#d62728", "^", "FastPM+cubic+Poisson (matched P+B)"),
        ]:
            bs = [r["PB_full"][mt][f"{k:.2f}_{k:.2f}"]["bias_over_sig_model"] for k in k_vals]
            se = [r["PB_full"][mt][f"{k:.2f}_{k:.2f}"]["bias_over_sig_se"] for k in k_vals]
            ax_b.errorbar(k_vals, bs, yerr=se, fmt=f"{mk}-", color=col_m, capsize=3, lw=1.7, label=lbl)

        bs_p = [r["P_only"]["gb3_poiss"][f"{k:.2f}"]["bias_over_sig_model"] for k in k_vals]
        ax_b.plot(k_vals, bs_p, "x--", color="#6c757d", label="FastPM+cubic+Poisson (P only)")
        ax_b.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14, label=r"$|\Delta f_{\mathrm{NL}}/\sigma| \leq 0.25$")
        ax_b.axhline(0.0, color="k", lw=0.7)
        ax_b.set_xlabel(r"$k_{\max}\;[h\,\mathrm{Mpc}^{-1}]$")
        ax_b.set_ylabel(r"$\Delta f_{\mathrm{NL}} / \sigma(f_{\mathrm{NL}})$")
        ax_b.set_ylim(-2.6, 1.0) if shape == "local" else ax_b.set_ylim(-0.6, 3.1)
        ax_b.grid(alpha=0.3)
        ax_b.legend(frameon=False, fontsize=7.4, loc="best")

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
        ax_s.set_title(f"{shape.capitalize()} PNG: pure $(L,H,H)$ recovery ($N=48^3, k_P=0.14$)")
        ax_s.set_ylabel(r"Godambe $\sigma_G(f_{\mathrm{NL}})$")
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
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.1))

    # Left: nbar scaling of Poisson bias at k = 0.06..0.18 (matched P+B, dkB=0.030)
    ax = axes[0]
    ks = [0.06, 0.09, 0.12, 0.15, 0.18]
    for nb, col, mk in [("1e-04", "#d62728", "o"), ("3e-04", "#ff7f0e", "s"), ("1e-03", "#1f77b4", "^")]:
        bl = [ba["nbar_ablation"]["local"][nb][f"{k:.2f}"]["pb_bs"] for k in ks]
        be = [ba["nbar_ablation"]["equilateral"][nb][f"{k:.2f}"]["pb_bs"] for k in ks]
        ax.plot(ks, bl, f"{mk}-", color=col, lw=1.7, label=f"local $\\bar{{n}}={nb}$")
        ax.plot(ks, be, f"{mk}--", color=col, lw=1.4, alpha=0.8, label=f"equil $\\bar{{n}}={nb}$")
    ax.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
    ax.axhline(0.0, color="k", lw=0.7)
    ax.set_xlabel(r"$k_{\max}\;[h\,\mathrm{Mpc}^{-1}]$ (matched $P+B$, $\Delta k_B=0.03$)")
    ax.set_ylabel(r"$\Delta f_{\mathrm{NL}} / \sigma(f_{\mathrm{NL}})$")
    ax.set_title("Shot-noise density scaling (Poisson vs Gaussian model)")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=7.0, ncol=2)

    # Right: b_phi prior sensitivity @ f_NL=50
    ax2 = axes[1]
    labels = ["fixed_univ", "prior_0.5", "prior_1.0", "prior_2.0", "flat_bphi"]
    x = np.arange(len(labels))
    x_lbl = ["univ.\nfixed", r"$\sigma=0.5$", r"$\sigma=1.0$", r"$\sigma=2.0$", "flat\n" + r"$b_\phi$"]
    for kp, col, mk in [("0.18_0.10", "#d62728", "^"), ("0.14_0.14", "#1f77b4", "s"), ("0.18_0.18", "#2ca02c", "o")]:
        y1 = [ba["bphi_prior_ablation"][kp][l]["sig"] for l in labels]
        y2 = [ba["bphi_prior_ablation"][kp][l]["sig_flat_fnl"] for l in labels]
        ax2.plot(x, y1, f"{mk}-", color=col, lw=1.8, label=f"({kp}) $f_{{\\rm NL}}$ prior 100")
        ax2.plot(x, y2, f"{mk}--", color=col, lw=1.3, alpha=0.75, label=f"({kp}) flat $f_{{\\rm NL}}$")
    ax2.set_xticks(x)
    ax2.set_xticklabels(x_lbl)
    ax2.set_ylabel(r"$\sigma(f_{\mathrm{NL}}^{\mathrm{loc}})$ at $f_{\mathrm{NL}}=50$")
    ax2.set_title(r"$b_\phi$ prior sensitivity (cf. Sullivan & Chen 2025)")
    ax2.grid(alpha=0.3)
    ax2.legend(frameon=False, fontsize=7.0)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_ablations.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_pb_cuts()
    fig2_sm_flp()
    fig3_convergence_and_hmc()
    fig4_ablations()
    print("Generated figures in figures/")
