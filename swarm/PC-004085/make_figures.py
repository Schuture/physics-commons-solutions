#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-004085 from verified JSON outputs."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "figure.dpi": 150,
})

# Okabe-Ito colorblind-safe palette
C_PCA = "#0072B2"
C_RRR = "#E69F00"
C_PIB = "#D55E00"
C_NL_AE = "#56B4E9"
C_NL_PIB = "#CC79A7"
C_RAND = "#7F7F7F"
C_RGC = "#009E73"
C_SHUF = "#444444"


def load(fn):
    with open(os.path.join(HERE, fn)) as f:
        return json.load(f)


def fig1_theory_and_rare_events():
    th = load("theory_results.json")
    loom = load("dynamic_loom_results.json")

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.9))

    # Panel A: 1/f^2 natural field mode selection curves
    p = th["theorem_1_natural_1d_spectrum"]["params"]
    k = np.linspace(0.0005, 4.0, 1000)
    S = (k ** 2 + p["k0"] ** 2) ** (-p["alpha"] / 2.0)
    S /= S[0]
    C_dyn = np.exp(-0.5 * (k * p["sigma_v"] * p["dt"]) ** 2 - (p["gamma0"] + p["D"] * k ** 2) * p["dt"])
    sc_pca = S
    sc_past_ib = S / (S + p["sigma_n2"])
    sc_rrr = (S ** 2 * C_dyn ** 2) / (S + p["sigma_n2"])
    sc_rrr /= sc_rrr.max()
    sc_pib = (S / (S + p["sigma_n2"])) * (C_dyn ** 2)
    sc_pib /= sc_pib.max()

    ax = axes[0]
    ax.semilogy(k, np.maximum(sc_pca, 1e-4), "--", color=C_PCA, lw=2, label="Past-PCA variance $S(k)$")
    ax.semilogy(k, np.maximum(sc_past_ib, 1e-4), ":", color=C_NL_AE, lw=2.2, label="Past-IB SNR $S/(S+\\sigma_n^2)$")
    ax.semilogy(k, np.maximum(sc_rrr, 1e-4), "-", color=C_RRR, lw=2, label="MSE-RRR (norm.)")
    ax.semilogy(k, np.maximum(sc_pib, 1e-4), "-", color=C_PIB, lw=2.2, label="Gaussian-PIB $\\rho^2(k)$ (norm.)")
    ax.axhline(0.5, color="#bbb", lw=0.9, ls="--")
    ax.set_xlabel("Spatial frequency $k$")
    ax.set_ylabel("Normalized selection score")
    ax.set_title("A. Thm 1: $1/f^2$ mode selection\n($k_0=0.05$: PIB 1.39 vs RRR 0.050)")
    ax.set_xlim(0, 2.5)
    ax.set_ylim(3e-4, 1.8)
    ax.legend(fontsize=7.5, loc="lower left")

    # Panel B: Theorem 2 linear rare-event canonical correlation vs eps
    t2 = th["theorem_2_rare_event_omission"]["theorem_2_linear_fixed_rank"]
    eps = np.array([r["eps"] for r in t2["sweep"]])
    rho_mix = np.array([r["rho_mix_rare_theory"] for r in t2["sweep"]])
    ax = axes[1]
    ax.semilogx(eps, rho_mix, "o-", color=C_PIB, lw=2, label="Rare event $\\rho_{\\mathrm{mix}}(\\epsilon)$")
    ax.axhline(t2["rho_K"], color=C_PCA, ls="--", lw=1.8, label=f"Rank-$K=3$ cutoff $\\rho_K={t2['rho_K']:.2f}$")
    ax.axvline(t2["eps_star_theory"], color=C_RGC, ls=":", lw=1.8, label=f"$\\epsilon^*={t2['eps_star_theory']:.3f}$")
    # Overlay MC points
    mc_eps = [0.01, 0.20]
    mc_sel = [t2["mc_checks_N50000"][str(e)]["rare_selected_topK"] for e in mc_eps]
    mc_y = [np.interp(e, eps, rho_mix) for e in mc_eps]
    ax.scatter(mc_eps, mc_y, s=95, marker="s", zorder=5,
               c=["#B22222" if not s else "#009E73" for s in mc_sel],
               edgecolor="k", label="MC $N=50$k (red=dropped)")
    ax.set_xlabel("Rare event probability $\\epsilon$")
    ax.set_ylabel("Mixture canonical correlation $\\rho_{\\mathrm{mix}}$")
    ax.set_title("B. Thm 2: Linear rare-event drop\n($\\rho_{\\mathrm{rare}}=0.99$ dropped for $\\epsilon<\\epsilon^*$)")
    ax.legend(fontsize=7.3, loc="upper left")

    # Panel C: Dynamic 2D+t balanced zero-mean loom detection vs eps
    rows = loom["balanced_zero_mean_loom"]
    ep_l = [r["eps_loom_train"] for r in rows]
    ax = axes[2]
    for mn, lbl, col, mk in [
        ("past_pca", "Past-PCA", C_PCA, "o"),
        ("mse_rrr", "MSE-RRR", C_RRR, "^"),
        ("gaussian_pib", "Gaussian-PIB", C_PIB, "s"),
    ]:
        ys = [r["metrics"][mn]["is_loom_auroc"] for r in rows]
        ax.semilogx(ep_l, ys, marker=mk, color=col, lw=2, label=lbl)
    nl_ep = [r["eps_loom_train"] for r in rows if "nl_pib" in r["metrics"]]
    nl_y = [r["metrics"]["nl_pib"]["is_loom_auroc"] for r in rows if "nl_pib" in r["metrics"]]
    ax.semilogx(nl_ep, nl_y, "D--", color=C_NL_PIB, lw=1.8, label="Nonlinear-PIB")
    if "oracle_full" in rows[-1]["metrics"]:
        orc = rows[-1]["metrics"]["oracle_full"]["is_loom_auroc"]
        ax.axhline(orc, color="#555", ls=":", lw=1.5, label=f"Oracle full $X_p$ ({orc:.2f})")
    ax.axhline(0.5, color="#bbb", ls="--", lw=0.9)
    ax.set_xlabel("Training loom probability $\\epsilon$")
    ax.set_ylabel("Held-out loom AUROC (MLP probe)")
    ax.set_title("C. 2D+t $1/f^2$ balanced rare loom\n(zero-mean expanding target, $K=8$)")
    ax.set_ylim(0.45, 1.02)
    ax.legend(fontsize=7.3, loc="best")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_theory_and_rare_events.png"), bbox_inches="tight")
    plt.close(fig)


def fig2_cross_species_rgc():
    marm = load("marmoset_G6_L8_results.json")
    mus = load("mouse_G6_L8_results.json")

    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0))
    order = [
        ("past_pca", "Past-PCA", C_PCA),
        ("nl_ae", "NL-AE ($\\Delta t=0$)", C_NL_AE),
        ("random", "Random", C_RAND),
        ("nl_mse", "NL-MSE", "#F0B400"),
        ("mse_rrr", "MSE-RRR", C_RRR),
        ("gaussian_pib_main", "Gaussian-PIB", C_PIB),
        ("nl_pib_b2", "NL-PIB ($\\beta=2$)", C_NL_PIB),
        ("nl_pib_b8", "NL-PIB ($\\beta=8$)", "#882255"),
        ("shuffled_pib", "Shuffled-PIB", C_SHUF),
    ]

    for col_i, (d, sp) in enumerate([(marm, "Marmoset ($n=45$)"), (mus, "Mouse ($n=45$)")]):
        ax = axes[0, col_i]
        byk = d["rgc_eval"]["by_K"]["8"]
        xs = np.arange(len(order))
        means = [byk[k]["cc_norm_ln"][0] for k, _, _ in order]
        sems = [byk[k]["cc_norm_ln"][1] for k, _, _ in order]
        cols = [c for _, _, c in order]
        ax.bar(xs, means, yerr=sems, color=cols, alpha=0.9, capsize=3, edgecolor="k", linewidth=0.5)
        orc = d["rgc_eval"]["by_K"]["32"]["oracle_full_Xp"]["cc_norm_ln"][0]
        ax.axhline(orc, color=C_RGC, ls="--", lw=1.6, label=f"Oracle $X_p$ ($d_p=288$): {orc:.3f}")
        ax.set_xticks(xs)
        ax.set_xticklabels([l for _, l, _ in order], rotation=35, ha="right", fontsize=8)
        ax.set_ylabel("Held-out $\\mathrm{CC}_{\\mathrm{norm}}$ (LN)")
        ax.set_title(f"{'A' if col_i==0 else 'B'}. {sp}: zero-shot $K=8$ decoding")
        ax.set_ylim(0, 0.78)
        ax.legend(fontsize=8, loc="upper right")

        # Bottom row: Cell-type dissociation
        ax = axes[1, col_i]
        bct = d["rgc_eval"]["by_cell_type_K8"]
        cts = [ct for ct in bct if ct != "unclassified"]
        w = 0.25
        xct = np.arange(len(cts))
        for j, (mk, lbl, col) in enumerate([
            ("past_pca", "Past-PCA", C_PCA),
            ("mse_rrr", "MSE-RRR", C_RRR),
            ("gaussian_pib_main", "Gaussian-PIB", C_PIB),
        ]):
            ax.bar(xct + (j - 1) * w, [bct[ct]["cc_norm_ln"][mk] for ct in cts], width=w,
                   color=col, edgecolor="k", linewidth=0.5, label=lbl)
        ax.set_xticks(xct)
        ax.set_xticklabels([f"{ct}\n($n={bct[ct]['n']}$)" for ct in cts], fontsize=8)
        ax.set_ylabel("Mean $\\mathrm{CC}_{\\mathrm{norm}}$ ($K=8$)")
        ax.set_title(f"{'C' if col_i==0 else 'D'}. {sp}: cell-type dissociation")
        ax.set_ylim(0, 0.85)
        ax.legend(fontsize=8, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_cross_species_rgc.png"), bbox_inches="tight")
    plt.close(fig)


def fig3_mechanisms_and_convergence():
    abl = load("marmoset_ablations.json")
    conv = load("marmoset_convergence_controls.json")
    marm = load("marmoset_G6_L8_results.json")
    mus = load("mouse_G6_L8_results.json")

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 3.9))

    # Panel A: Photoreceptor noise sweep (STA energy vs CC_norm)
    ns = abl["ablation_2_photoreceptor_noise"]
    sn = [r["sigma_n"] for r in ns]
    ax = axes[0]
    ax.plot(sn, [r["sta_energy_K8"]["past_pca"] for r in ns], "o--", color=C_PCA, lw=2, label="STA: Past-PCA")
    ax.plot(sn, [r["sta_energy_K8"]["gaussian_pib"] for r in ns], "s-", color=C_PIB, lw=2, label="STA: Gaussian-PIB")
    ax.plot(sn, [r["sta_energy_K8"]["mse_rrr"] for r in ns], "^:", color=C_RRR, lw=1.8, label="STA: MSE-RRR")
    ax.set_xlabel("Input photoreceptor noise $\\sigma_n$ (std units)")
    ax.set_ylabel("WN STA energy fraction ($K=8$)")
    ax.set_title("A. Noise pulls PIB STA energy up\n(8.2$\\times$, marmoset)")
    ax2 = ax.twinx()
    ax2.plot(sn, [r["cc_norm_ln_K8"]["gaussian_pib"]["mean"] for r in ns], "s--", color="#882255", lw=1.5, alpha=0.8, label="$\\mathrm{CC}_n$: PIB (right)")
    ax2.axhline(ns[0]["cc_norm_ln_K8"]["past_pca"]["mean"], color=C_PCA, ls=":", lw=1.3, alpha=0.7)
    ax2.set_ylabel("$\\mathrm{CC}_{\\mathrm{norm}}$ (PIB, dashed)", color="#882255")
    ax2.set_ylim(0.35, 0.65)
    ax2.spines["top"].set_visible(False)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=6.9, loc="center left", bbox_to_anchor=(0.01, 0.72), facecolor="white", framealpha=0.85, edgecolor="none")

    # Panel B: Convergence & OFF parasol dynamic power dependence in Past-PCA
    cc_rows = conv["convergence"]
    labels = ["G6,L8\nN=40k", "G6,L8\nN=80k", "G8,L8\nN=40k", "G6,L12\nN=40k"]
    x = np.arange(len(labels))
    ax = axes[1]
    ax.plot(x, [r["cc_norm_K8"]["past_pca"][0] for r in cc_rows], "o-", color=C_PCA, lw=2, label="Past-PCA (all)")
    ax.plot(x, [r["cc_norm_K8"]["mse_rrr"][0] for r in cc_rows], "^-", color=C_RRR, lw=2, label="MSE-RRR (all)")
    ax.plot(x, [r["cc_norm_K8"]["gaussian_pib"][0] for r in cc_rows], "s-", color=C_PIB, lw=2, label="Gaussian-PIB (all)")
    ax.plot(x, [r["by_type_K8"]["past_pca"]["OFF parasol"] for r in cc_rows], "o:", color=C_NL_AE, lw=2, label="PCA: OFF parasol")
    ax.plot(x, [r["by_type_K8"]["gaussian_pib"]["OFF parasol"] for r in cc_rows], "s:", color="#882255", lw=1.8, label="PIB: OFF parasol")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Held-out $\\mathrm{CC}_{\\mathrm{norm}}$ ($K=8$)")
    ax.set_title("B. Resolution/window convergence\n(PIB flat; PCA parasol tracks $\\omega>0$)")
    ax.set_ylim(0.05, 0.86)
    ax.legend(fontsize=6.7, loc="upper right", ncol=2, columnspacing=0.8, frameon=True, facecolor="white", framealpha=0.85, edgecolor="none")

    # Panel C: Matched-locality behavioral probe (ON/OFF rectified K=8 vs real RGC pop)
    beh = conv["matched_locality_behavior_K8_rect"]
    fkeys = ["local_lum", "local_contrast", "local_edge", "local_abs_dIdt", "local_mean_dIdt", "gaze_speed", "saccade_or_cut"]
    flbls = ["Lum", "Contrast", "Edge", "|dI/dt|", "dI/dt", "Speed", "Sacc/cut"]
    xf = np.arange(len(fkeys))
    w = 0.2
    ax = axes[2]
    for j, (mk, lbl, col) in enumerate([
        ("past_pca", "Past-PCA", C_PCA),
        ("gaussian_pib", "Gaussian-PIB", C_PIB),
        ("pib_diff_target", "PIB ($\\Delta X$)", C_RRR),
        ("real_rgc_pop_lag", "Real RGC pop", C_RGC),
    ]):
        ax.bar(xf + (j - 1.5) * w, [beh[fk][mk] for fk in fkeys], width=w, color=col,
               edgecolor="k", linewidth=0.4, label=lbl)
    ax.set_xticks(xf)
    ax.set_xticklabels(flbls, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Scene-blocked CV $R^2$")
    ax.set_title("C. Feature decoding (ON/OFF rect., $K=8$)\nvs real marmoset RGC population")
    ax.set_ylim(0, 1.08)
    ax.legend(fontsize=7.0, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_mechanisms_and_convergence.png"), bbox_inches="tight")
    plt.close(fig)


def fig4_activity_vs_stimulus():
    sal = load("salamander_activity_results.json")
    marm = load("marmoset_G6_L8_results.json")
    mus = load("mouse_G6_L8_results.json")

    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.8))

    # Panel A: Salamander decomposition (Durian et al. 2026 dataset)
    cfgs = [
        ("N=4, 17ms", sal["summary"]["N4"]["dt1_17ms"]),
        ("N=4, 100ms", sal["summary"]["N4"]["dt6_100ms"]),
        ("N=6, 17ms", sal["summary"]["N6"]["dt1_17ms"]),
        ("N=6, 100ms", sal["summary"]["N6"]["dt6_100ms"]),
    ]
    x = np.arange(len(cfgs))
    w = 0.27
    ax = axes[0]
    ax.bar(x - w, [c["stim_driven_fraction_mm"] for _, c in cfgs], width=w, color=C_RGC, edgecolor="k", lw=0.5, label="Stim-driven (MM, cross-trial)")
    ax.bar(x, [c["same_trial_auto_sum_over_full_mm"] for _, c in cfgs], width=w, color=C_PCA, edgecolor="k", lw=0.5, label="Single-cell auto-MI (MM)")
    ax.bar(x + w, [c["pcg_lomo_transfer_stim"][0] for _, c in cfgs], width=w, color=C_PIB, edgecolor="k", lw=0.5, label="PCG LOMO transfer (stim)")
    ax.set_xticks(x)
    ax.set_xticklabels([l for l, _ in cfgs], fontsize=8.5)
    ax.set_ylabel("Fraction of full $I(\\sigma_t; \\sigma_{t+\\Delta t})$")
    ax.set_title("A. Salamander activity-PIB audit\n(Durian et al. 2026 dataset, 93 RGCs)")
    ax.set_ylim(0, 1.30)
    ax.legend(fontsize=7.5, loc="upper center", ncol=2, columnspacing=0.9)

    # Panel B: Mammalian Act-PIB vs Stim-PIB readout subspace overlap & cross-transfer
    ax = axes[1]
    labels = ["Subspace\n$\\langle\\cos^2\\theta\\rangle$", "Stim$\\to$Act\n$I(Z; R_{t+\\Delta t})$ ratio", "Act$\\to$Stim\n$I(Z; X_{t+\\Delta t})$ ratio"]
    xm = np.arange(3)
    w = 0.30
    ma = marm["activity_vs_stimulus_pib"]
    mu = mus["activity_vs_stimulus_pib"]
    v_ma = [ma["subspace_overlap_mean_cos2"], ma["heldout_I_on_future_activity_bits"]["ratio_stim_over_act"], ma["heldout_I_on_future_stimulus_bits"]["ratio_act_over_stim"]]
    v_mu = [mu["subspace_overlap_mean_cos2"], mu["heldout_I_on_future_activity_bits"]["ratio_stim_over_act"], mu["heldout_I_on_future_stimulus_bits"]["ratio_act_over_stim"]]
    ax.bar(xm - w / 2, v_ma, width=w, color=C_PIB, edgecolor="k", lw=0.5, label="Marmoset ($n=24, K=6$)")
    ax.bar(xm + w / 2, v_mu, width=w, color=C_PCA, edgecolor="k", lw=0.5, label="Mouse ($n=24, K=6$)")
    ax.plot([-0.4, 0.4], [0.25, 0.25], "k--", lw=1.4, label="Random overlap (0.25)")
    ax.plot([0.6, 2.4], [1.0, 1.0], "k:", lw=1.4, label="Parity (1.0)")
    ax.set_xticks(xm)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylabel("Overlap / cross-transfer ratio")
    ax.set_title("B. Activity-PIB vs Stimulus-PIB readout\n(same RGCs, held-out natural movie)")
    ax.set_ylim(0, 1.32)
    ax.legend(fontsize=7.4, loc="upper center", ncol=2, columnspacing=0.9)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_activity_vs_stimulus.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig1_theory_and_rare_events()
    fig2_cross_species_rgc()
    fig3_mechanisms_and_convergence()
    fig4_activity_vs_stimulus()
    print("Generated 4 figures in", FIG_DIR)
