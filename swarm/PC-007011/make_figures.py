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
    "axes.titlesize": 10.5,
    "legend.fontsize": 7.6,
    "figure.dpi": 160,
})


def fig1_pb_cuts(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.8), sharex=True)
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

        if shape == "local":
            ax_s.plot(k_vals, sP, "o--", color="#6c757d", label=r"$P(k)$ only (flat $f_{\rm NL}$)")
        ax_s.plot(k_vals, sPB, "s-", color="#1f77b4", lw=2, label=r"$P(k)+B(k)$ matched")
        ax_s.plot(k_vals, sAs, "^-", color="#d62728", lw=2, label=r"$P(0.20)+B(k)$ asym.")
        if ab is not None:
            k_oc = [0.10, 0.14, 0.18]
            sOC2 = [ab["cov_and_prior_ablation"][f"{k:.2f}_{k:.2f}"]["PBOC2_sig"] for k in k_oc]
            ax_s.plot(k_oc, sOC2, "d:", color="#2ca02c", lw=1.8, label=r"$P(k)+B(k)+\mathrm{OC}_2$")

        ax_s.set_title(f"{shape.capitalize()} model ($f_{{\\rm NL}}^{{\\rm true}}=0$, flat $f_{{\\rm NL}}$ prior, $n_{{\\rm mock}}={r['n_mock']}$)")
        ax_s.set_ylabel(r"$\sigma_{\rm flat}(f_{\mathrm{NL}})$")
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

        bs_as = [r["PB_full"]["gb3_poiss"][f"0.20_{k:.2f}"]["bias_over_sig_model"] for k in k_vals]
        se_as = [r["PB_full"]["gb3_poiss"][f"0.20_{k:.2f}"]["bias_over_sig_se"] for k in k_vals]
        ax_b.errorbar(k_vals, bs_as, yerr=se_as, fmt="v--", color="#9467bd", capsize=3, lw=1.5,
                      label="FastPM+cubic+Poisson (P(0.20)+B)")

        bs_p = [r["P_only"]["gb3_poiss"][f"{k:.2f}"]["bias_over_sig_model"] for k in k_vals]
        ax_b.plot(k_vals, bs_p, "x:", color="#6c757d", label="FastPM+cubic+Poisson (P only)")
        ax_b.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14, label=r"$|\Delta f_{\mathrm{NL}}/\sigma| \leq 0.25$")
        ax_b.axhline(0.0, color="k", lw=0.7)
        ax_b.set_xlabel(r"$k_{\max}\;[h\,\mathrm{Mpc}^{-1}]$")
        ax_b.set_ylabel(r"$\Delta f_{\mathrm{NL}} / \sigma_{\rm flat}(f_{\mathrm{NL}})$")
        ax_b.set_ylim(-3.4, 0.8) if shape == "local" else ax_b.set_ylim(-0.6, 3.6)
        ax_b.grid(alpha=0.3)
        ax_b.legend(frameon=False, fontsize=7.0, loc="best")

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
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.1))

    ax = axes[0]
    ks = [0.06, 0.09, 0.12, 0.15, 0.18]
    for nb, col, mk in [("1e-04", "#d62728", "o"), ("3e-04", "#ff7f0e", "s"), ("1e-03", "#1f77b4", "^")]:
        bl = [ba["nbar_ablation"]["local"][nb][f"{k:.2f}"]["pb_bs"] for k in ks]
        be = [ba["nbar_ablation"]["equilateral"][nb][f"{k:.2f}"]["pb_bs"] for k in ks]
        ax.plot(ks, bl, f"{mk}-", color=col, lw=1.7, label=f"local $\\bar{{n}}={nb}$")
        ax.plot(ks, be, f"{mk}--", color=col, lw=1.4, alpha=0.8, label=f"equil $\\bar{{n}}={nb}$")
    ax.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
    ax.axhline(0.0, color="k", lw=0.7)
    ax.set_xlabel(r"$k_{\max}\;[h\,\mathrm{Mpc}^{-1}]$ (matched $P+B$, $\Delta k_B=0.03$, $f_{\rm NL}=0$)")
    ax.set_ylabel(r"$\Delta f_{\mathrm{NL}} / \sigma(f_{\mathrm{NL}})$")
    ax.set_title("Shot-noise density scaling (Poisson vs Gaussian model)")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=7.0, ncol=2)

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


def fig5_nonzero_and_thresholds(out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    if not (os.path.exists("pb_nonzero_results_local.json") and os.path.exists("pb_nonzero_results_equilateral.json")):
        return
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))

    # Top row: Nonzero-f_NL signal recovery & bias/sigma (flat vs Andrews+2026 Gaussian prior)
    cuts_show = ["0.08_0.08", "0.10_0.10", "0.20_0.08", "0.20_0.10", "0.20_0.12"]
    xlbl = ["0.08\n(eq)", "0.10\n(eq)", "0.20+0.08\n(asym)", "0.20+0.10\n(asym)", "0.20+0.12\n(asym)"]
    x = np.arange(len(cuts_show))
    for col, (shape, f_lbl) in enumerate([("local", "+50"), ("equilateral", "+500")]):
        nz = json.load(open(f"pb_nonzero_results_{shape}.json"))
        sr = nz["signal_recovery_from_zero"]
        ax = axes[0, col]
        f_flat_poiss = [sr[c]["flat"]["gb3_poiss"]["bias_over_sig"] for c in cuts_show]
        e_flat_poiss = [sr[c]["flat"]["gb3_poiss"]["bias_over_sig_se"] for c in cuts_show]
        f_flat_gb3 = [sr[c]["flat"]["gb3"]["bias_over_sig"] for c in cuts_show]
        f_g_poiss = [sr[c]["gauss"]["gb3_poiss"]["bias_over_sig"] for c in cuts_show]
        e_g_poiss = [sr[c]["gauss"]["gb3_poiss"]["bias_over_sig_se"] for c in cuts_show]
        f_g_exact = [sr[c]["gauss"]["exact_model"]["bias_over_sig"] for c in cuts_show]

        ax.errorbar(x - 0.14, f_flat_poiss, yerr=e_flat_poiss, fmt="s-", color="#1f77b4", capsize=3, lw=1.8, label="Flat prior: FastPM+cubic+Poiss")
        ax.plot(x - 0.05, f_flat_gb3, "o--", color="#2ca02c", lw=1.4, label="Flat prior: FastPM+cubic (Gauss noise)")
        ax.errorbar(x + 0.08, f_g_poiss, yerr=e_g_poiss, fmt="^-", color="#d62728", capsize=3, lw=1.8, label="Gauss prior: FastPM+cubic+Poiss")
        ax.plot(x + 0.16, f_g_exact, "x:", color="#7f7f7f", lw=1.6, label="Gauss prior: zero-mismatch exact model")
        ax.axhspan(-0.25, 0.25, color="#2ca02c", alpha=0.14)
        ax.axhline(0.0, color="k", lw=0.7)
        ax.set_xticks(x); ax.set_xticklabels(xlbl, fontsize=8.2)
        ax.set_ylabel(r"$(\hat{f}_{\mathrm{NL}} - f_{\mathrm{NL}}^{\mathrm{true}}) / \sigma$")
        ax.set_title(f"Nonzero-PNG suite: {shape.capitalize()} ($f_{{\\rm NL}}^{{\\rm true}}={f_lbl}$, $n_{{\\rm mock}}={nz['n_mock']}$)")
        if shape == "equilateral":
            ax.set_ylim(-0.46, 0.39)
        else:
            ax.set_ylim(-0.76, 0.33)
        ax.grid(alpha=0.3)
        ax.legend(frameon=True, framealpha=0.88, edgecolor="none", fontsize=6.9, loc="upper left" if shape == "equilateral" else "upper right")

    # Bottom-left: Cutoff gain vs bias threshold tau (flat vs Gauss prior, f_NL=0 & nonzero)
    ax3 = axes[1, 0]
    for shape, col_m in [("local", "#1f77b4"), ("equilateral", "#d62728")]:
        ab = json.load(open(f"ablations_{shape}.json"))
        rows_f = ab["fine_threshold_sweep"]["flat"]["gb3_poiss"]
        rows_g = ab["fine_threshold_sweep"]["gauss"]["gb3_poiss"]
        ax3.step([r["thr"] for r in rows_f], [r["ratio"] for r in rows_f], where="post",
                 color=col_m, lw=2.0, label=f"{shape.capitalize()} flat prior ($f_{{\\rm NL}}=0$, 128 boxes)")
        ax3.step([r["thr"] for r in rows_g], [r["ratio"] for r in rows_g], where="post",
                 color=col_m, lw=1.3, ls="--", alpha=0.7, label=f"{shape.capitalize()} Gauss prior ($f_{{\\rm NL}}=0$)")
        nz = json.load(open(f"pb_nonzero_results_{shape}.json"))
        sw_nz = nz["threshold_sweep"]["gb3_poiss"]
        th_nz = [float(t) for t in sw_nz if sw_nz[t]["ratio"] is not None]
        rt_nz = [sw_nz[f"{t:.2f}"]["ratio"] for t in th_nz]
        ax3.plot(th_nz, rt_nz, "o", color=col_m, ms=4.5, alpha=0.85, label=f"{shape.capitalize()} flat prior (nonzero $f_{{\\rm NL}}$)")
    ax3.axvline(0.25, color="k", ls=":", lw=1.0)
    ax3.set_xlabel(r"Bias threshold $\tau = |\Delta f_{\mathrm{NL}} / \sigma|_{\max}$")
    ax3.set_ylabel(r"Cutoff gain $\sigma_{\rm matched} / \sigma_{\rm asym}$")
    ax3.set_title("Asymmetric $P+B$ gain vs bias threshold (FastPM+cubic+Poisson)")
    ax3.set_xlim(0.15, 0.50); ax3.set_ylim(0.98, 1.38)
    ax3.grid(alpha=0.3)
    ax3.legend(frameon=True, framealpha=0.88, edgecolor="none", fontsize=6.7, loc="upper right")

    # Bottom-right: Bootstrap uncertainty & n_mock convergence at tau = 0.25
    ax4 = axes[1, 1]
    nms = [32, 64, 96, 128]
    for shape, col_m, dx in [("local", "#1f77b4", -2.2), ("equilateral", "#d62728", +2.2)]:
        ab = json.load(open(f"ablations_{shape}.json"))
        nc = ab["nmock_convergence_gb3_poiss"]
        xs = [n + dx for n in nms if str(n) in nc]
        ys = [nc[str(n)]["ratio"] for n in nms if str(n) in nc]
        lo68 = [nc[str(n)]["ratio"] - nc[str(n)]["boot_q16"] for n in nms if str(n) in nc]
        hi68 = [nc[str(n)]["boot_q84"] - nc[str(n)]["ratio"] for n in nms if str(n) in nc]
        lo90 = [nc[str(n)]["ratio"] - nc[str(n)]["boot_q05"] for n in nms if str(n) in nc]
        hi90 = [nc[str(n)]["boot_q95"] - nc[str(n)]["ratio"] for n in nms if str(n) in nc]
        ax4.errorbar(xs, ys, yerr=[lo90, hi90], fmt="none", ecolor=col_m, alpha=0.35, lw=2.5, capsize=0)
        ax4.errorbar(xs, ys, yerr=[lo68, hi68], fmt="o-", color=col_m, capsize=4, lw=1.8, label=f"{shape.capitalize()} (point, 68% & 90% boot CI)")
        jb = ab["joint_mock_cov_bootstrap_gb3_poiss_025"]
        ax4.errorbar([150 + dx], [jb["median"]], yerr=[[jb["median"] - jb["q16"]], [jb["q84"] - jb["median"]]],
                     fmt="D", color=col_m, capsize=4, ms=6, label=f"{shape.capitalize()} joint (mock+cov) 68% CI")
    ax4.set_xticks([32, 64, 96, 128, 150])
    ax4.set_xticklabels(["32", "64", "96", "128", "128\n(mock+cov)"])
    ax4.set_xlim(22, 162)
    ax4.set_xlabel(r"Number of FastPM mock boxes $n_{\rm mock}$ ($\tau=0.25$, flat prior)")
    ax4.set_ylabel(r"Cutoff gain $\sigma_{\rm matched} / \sigma_{\rm asym}$")
    ax4.set_title("Bootstrap uncertainty & sample-size convergence")
    ax4.set_ylim(0.90, 1.38)
    ax4.grid(alpha=0.3)
    ax4.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6.9, loc="lower left")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig5_nonzero_and_thresholds.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_pb_cuts()
    fig2_sm_flp()
    fig3_convergence_and_hmc()
    fig4_ablations()
    fig5_nonzero_and_thresholds()
    print("Generated figures in figures/")
