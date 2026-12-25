"""Generate publication-grade figures for PC-010838 from saved JSON results."""

from __future__ import annotations

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
})

RES_DIR = "submission/PC-010838/results"
FIG_DIR = "submission/PC-010838/figures"
os.makedirs(FIG_DIR, exist_ok=True)


def fig1_theorems() -> None:
    th = json.load(open(f"{RES_DIR}/theorems.json"))
    t2 = json.load(open(f"{RES_DIR}/theorem2_exact.json"))
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

    # (A) Theorem 1: A vs C distributions of d2 and Z_cross
    ax = axes[0, 0]
    sA, sC = th["theorem1"]["summary"]["A"], th["theorem1"]["summary"]["C"]
    labels = ["$d_2$ (bits/bin)\n[×100]", "$\\hat{m}_{\\rm pop}$", "$Z_{\\rm cross}$"]
    # Cleaner: show two normalized side-by-side panels via dual axis!
    ax.bar([0 - 0.17, 1 - 0.17], [sA["d2"]["mean"] * 100, sA["m_pop"]["mean"] * 1], width=0.32,
           yerr=[sA["d2"]["sd"] * 100, sA["m_pop"]["sd"]], capsize=3, color="#2b6cb0", label="Coupled OU (A)")
    ax.bar([0 + 0.17, 1 + 0.17], [sC["d2"]["mean"] * 100, sC["m_pop"]["mean"] * 1], width=0.32,
           yerr=[sC["d2"]["sd"] * 100, sC["m_pop"]["sd"]], capsize=3, color="#d97706", label="Private colored OU (C)")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["$100\\,d_2$ (bits/bin)", "$\\hat{m}_{\\rm pop}$"])
    ax.set_ylabel("Univariate metric value")
    ax.set_title(f"(a) Thm. 1: Univariate AUC = {th['theorem1']['auc_univariate_features']:.2f}, BRC AUC = {th['theorem1']['auc_brc_Z_cross']:.2f}")
    ax2 = ax.twinx()
    ax2.bar([2 - 0.17], [sA["Z_cross"]["mean"]], width=0.32, yerr=[sA["Z_cross"]["sd"]], capsize=3, color="#2b6cb0")
    ax2.bar([2 + 0.17], [sC["Z_cross"]["mean"]], width=0.32, yerr=[sC["Z_cross"]["sd"]], capsize=3, color="#d97706")
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["$100\\,d_2$", "$\\hat{m}_{\\rm pop}$", "$Z_{\\rm cross}$"])
    ax2.set_ylabel("$Z_{\\rm cross}$ (right axis)")
    ax.legend(loc="upper left", frameon=False)
    ax.set_ylim(0, 2.0)

    # (B) Theorem 2: Exact Lyapunov+expm c_ii and c_ij for Model A vs Model B
    ax = axes[0, 1]
    sl = t2["sample_lags"]
    ks = [r["k"] for r in sl]
    ax.plot(ks, [r["c_ii_A"] for r in sl], "o-", color="#2b6cb0", ms=6, label="$C_{ii}(k)$ Coupled sym. OU (A)")
    ax.plot(ks, [r["c_ii_B"] for r in sl], "x--", color="#dc2626", ms=7, mew=1.8, label="$C_{ii}(k)$ Filtered shared OU (B)")
    ax.plot(ks, [r["c_ij_A"] for r in sl], "s-", color="#0f766e", ms=6, label="$C_{ij}(k)$ Coupled sym. OU (A)")
    ax.plot(ks, [r["c_ij_B"] for r in sl], "+--", color="#d97706", ms=8, mew=1.8, label="$C_{ij}(k)$ Filtered shared OU (B)")
    ax.set_xlabel("Lag $k$ ($\\Delta t = 0.25$)")
    ax.set_ylabel("Exact covariance")
    ax.set_title(f"(b) Thm. 2: $\\max|C_A-C_B| = {t2['max_abs_cov_diff_AB_all_lags']:.1e}$, KL = {t2['joint_KL_AB_nats_n5_T20']:.1e}")
    ax.legend(frameon=False)

    # (C) Corollary 2a: Q_cross = c_cross(1)/c_cross(0)
    ax = axes[1, 0]
    cr = th["corollary2a"]["rows"]
    ms = [r["m"] for r in cr]
    ax.plot(ms, [r["Q_branch_emp"] for r in cr], "o", color="#2b6cb0", ms=6.5, label="Branching empirical")
    ax.plot(ms, [r["Q_branch_th"] for r in cr], "-", color="#2b6cb0", alpha=0.7, label="Exact $1/m$")
    ax.plot(ms, [r["Q_shared_emp"] for r in cr], "s", color="#dc2626", ms=6.5, label="Shared Cox empirical")
    ax.plot(ms, [r["Q_shared_th"] for r in cr], "--", color="#dc2626", alpha=0.7, label="Exact $m$ (Bochner $\\leq 1$)")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel("Branching ratio $m$ (or $\\rho_{\\rm in}$)")
    ax.set_ylabel("$Q_{\\rm cross} = c_{\\rm cross}(1) / c_{\\rm cross}(0)$")
    ax.set_title("(c) Cor. 2a: Causal jump beats shared latent bound")
    ax.legend(frameon=False)

    # (D) Bartlett SE calibration vs tau_in / T
    ax = axes[1, 1]
    br = th["bartlett_calibration"]["rows"]
    x = [r["tau_over_T"] for r in br]
    ax.plot(x, [r["mc_sd"] for r in br], "ko-", label="Monte Carlo SD", ms=5)
    ax.plot(x, [r["exact_bartlett_sd"] for r in br], "s--", color="#2b6cb0", label="Exact Bartlett SD", ms=5)
    ax.plot(x, [r["emp_flattop_sd_med"] for r in br], "^:", color="#0f766e", label="Emp. flat-top SD (median)", ms=5)
    ax.set_xlabel("$\\tau_{\\rm in} / T$")
    ax.set_ylabel("SD of $S_X$")
    ax.set_title("(d) Colored-noise Bartlett SE calibration")
    ax.legend(frameon=False, loc="upper left")
    ax_in = ax.inset_axes([0.50, 0.16, 0.46, 0.40])
    ax_in.plot(x, [r["fpr_emp_flattop_alpha05"] for r in br], "^-", color="#0f766e", ms=4, label="Flat-top")
    ax_in.plot(x, [r["fpr_timeshift_alpha05_50rep"] for r in br], "o--", color="#d97706", ms=3.5, label="Time-shift")
    ax_in.axhline(0.05, color="k", ls=":", lw=0.9)
    ax_in.set_ylim(0, 0.16)
    ax_in.set_xlabel("$\\tau_{\\rm in}/T$", fontsize=7)
    ax_in.set_ylabel("FPR ($\\alpha=0.05$)", fontsize=7)
    ax_in.tick_params(labelsize=6.5)

    plt.tight_layout()
    plt.savefig(f"{FIG_DIR}/fig1_theorems.png")
    plt.close(fig)


def fig2_benchmarks() -> None:
    bm = json.load(open(f"{RES_DIR}/benchmarks.json"))
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.8))

    # (A) Exp 1: Baseline invariance (near_1.5x detection rate & baseline_m0 FPR)
    ax = axes[0, 0]
    e1 = bm["exp1"]["rows"]
    cfgs = ["fast_base", "mid_base", "slow_base"]
    clabs = ["Fast\n($\\xi_0=1.20$)", "Mid\n($\\xi_0=0.51$)", "Slow\n($\\xi_0=0.16$)"]
    x = np.arange(len(cfgs))
    w = 0.22
    near = {(r["config"]): r for r in e1 if r["condition"] == "near_1.5x"}
    priv = {(r["config"]): r for r in e1 if r["condition"] == "priv_col_1.5x"}
    ax.bar(x - w, [near[c]["rate_fixed_cut"] for c in cfgs], w, color="#94a3b8", label="Fixed cutoff ($\\xi<0.25$)")
    ax.bar(x, [near[c]["rate_uni_mr"] for c in cfgs], w, color="#d97706", label="Univ. MR ratio")
    ax.bar(x + w, [near[c]["rate_brc_causal"] for c in cfgs], w, color="#2b6cb0", label="BRC (causal)")
    ax.set_xticks(x)
    ax.set_xticklabels(clabs)
    ax.set_ylabel("Detection rate (TPR) at $\\tau = 1.5\\tau^*$")
    ax.set_ylim(0, 1.32)
    ax.set_title("(a) Arbitrary baseline invariance (near-critical TPR)")
    ax.legend(frameon=False, loc="upper center", ncol=2)

    # (B) Exp 1: Private colored-input FPR across baselines
    ax = axes[0, 1]
    ax.bar(x - w, [priv[c]["rate_d2"] for c in cfgs], w, color="#dc2626", label="Univariate $d_2$")
    ax.bar(x, [priv[c]["rate_uni_mr"] for c in cfgs], w, color="#d97706", label="Univ. MR ratio")
    ax.bar(x + w, [priv[c]["rate_brc_causal"] for c in cfgs], w, color="#2b6cb0", label="BRC (causal)")
    ax.axhline(0.05, color="k", ls=":", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(clabs)
    ax.set_ylabel("False-positive rate (private colored input)")
    ax.set_ylim(0, 1.32)
    ax.set_title("(b) Adversarial private colored input at $\\tau_{\\rm in}=1.5\\tau^*$")
    ax.legend(frameon=False, loc="upper center", ncol=3)

    # (C) Exp 2 heatmap: BRC (causal) positive call rate across (f, m)
    e2 = bm["exp2"]
    fs = sorted(set(r["f"] for r in e2["rows"]))
    ms = sorted(set(r["m"] for r in e2["rows"]))
    grid_brc = np.zeros((len(fs), len(ms)))
    grid_uni = np.zeros((len(fs), len(ms)))
    for r in e2["rows"]:
        i = fs.index(r["f"])
        j = ms.index(r["m"])
        grid_brc[i, j] = r["rate_brc_causal"]
        grid_uni[i, j] = r["rate_uni_mr"]

    for ax, mat, ttl in [
        (axes[1, 0], grid_brc, "(c) BRC (causal) call rate: $f$ vs $m$ ($m^*=0.888$)"),
        (axes[1, 1], grid_uni, "(d) Univ. MR call rate: $f$ vs $m$ ($m^*=0.888$)"),
    ]:
        im = ax.imshow(mat, origin="lower", aspect="auto", vmin=0, vmax=1, cmap="viridis")
        ax.set_yticks(range(len(fs)))
        ax.set_yticklabels([f"{f:.2f}" for f in fs])
        ax.set_xticks(range(len(ms)))
        ax.set_xticklabels([f"{m:.2f}" for m in ms], rotation=35, ha="right")
        ax.set_xlabel("Branching ratio $m$")
        ax.set_ylabel("Sampling fraction $f = n/N$")
        ax.set_title(ttl)
        # Mark boundary m* between 0.85 (idx 2) and 0.90 (idx 3)
        j_star = np.interp(e2["m_star"], ms, np.arange(len(ms)))
        ax.axvline(j_star, color="w", ls="--", lw=1.6)
        for i in range(len(fs)):
            for j in range(len(ms)):
                v = mat[i, j]
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6.5,
                        color="k" if v > 0.55 else "w")
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    plt.tight_layout()
    plt.savefig(f"{FIG_DIR}/fig2_benchmarks.png")
    plt.close(fig)


def fig3_colored_and_conv() -> None:
    bm = json.load(open(f"{RES_DIR}/benchmarks.json"))
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6))

    e3 = bm["exp3"]["rows"]
    # (A) Private self-branching FPR vs tau_in / tau_0
    ax = axes[0, 0]
    for kind, title_lbl in [("priv_selfbranch", "Private self-branching")]:
        sub = sorted([r for r in e3 if r["kind"] == kind], key=lambda r: r["tau_in_over_tau0"])
        xs = [r["tau_in_over_tau0"] for r in sub]
        ax.plot(xs, [r["fpr_uni_mr"] for r in sub], "o-", color="#d97706", label="Univ. MR ratio")
        ax.plot(xs, [r["fpr_d2"] for r in sub], "s--", color="#dc2626", label="Univariate $d_2$")
        ax.plot(xs, [r["fpr_brc_none"] for r in sub], "^-.", color="#0f766e", label="BRC (Gates 1+2)")
        ax.plot(xs, [r["fpr_brc_causal"] for r in sub], "D-", color="#2b6cb0", label="BRC (Gates 1+2+3a)")
    ax.axvline(bm["exp3"]["kappa"], color="gray", ls=":", lw=1.0, label="$\\kappa=3$")
    ax.axhline(0.025, color="k", ls="--", lw=0.8, alpha=0.6)
    ax.set_xscale("log")
    ax.set_xlabel("Input timescale ratio $\\tau_{\\rm in} / \\tau_0$")
    ax.set_ylabel("False-positive rate")
    ax.set_ylim(-0.03, 1.05)
    ax.set_title("(a) Private colored input (self-branching)")
    ax.legend(frameon=False, loc="center right")

    # (B) Shared Cox FPR vs tau_in / tau_0
    ax = axes[0, 1]
    sub = sorted([r for r in e3 if r["kind"] == "shared_cox"], key=lambda r: r["tau_in_over_tau0"])
    xs = [r["tau_in_over_tau0"] for r in sub]
    ax.plot(xs, [r["fpr_uni_mr"] for r in sub], "o-", color="#d97706", label="Univ. MR ratio")
    ax.plot(xs, [r["fpr_d2"] for r in sub], "s--", color="#dc2626", label="Univariate $d_2$")
    ax.plot(xs, [r["fpr_brc_none"] for r in sub], "^-.", color="#0f766e", label="BRC (Gates 1+2)")
    ax.plot(xs, [r["fpr_brc_causal"] for r in sub], "D-", color="#2b6cb0", label="BRC (Gates 1+2+3a)")
    ax.axvline(bm["exp3"]["kappa"], color="gray", ls=":", lw=1.0)
    ax.axhline(0.025, color="k", ls="--", lw=0.8, alpha=0.6)
    ax.set_xscale("log")
    ax.set_xlabel("Shared input timescale ratio $\\tau_{\\rm in} / \\tau_0$")
    ax.set_ylabel("False-positive rate")
    ax.set_ylim(-0.03, 1.05)
    ax.set_title("(b) Shared common colored input (Cox)")
    ax.legend(frameon=False, loc="upper left")

    # (C) T convergence at m=0.95 (f=0.05, N=1000)
    ax = axes[1, 0]
    tc = sorted([r for r in bm["exp4"]["T_conv"] if r["m"] == 0.95], key=lambda r: r["T"])
    Ts = [r["T"] for r in tc]
    ax.errorbar(Ts, [r["mean_tau_cross"] for r in tc], yerr=[r["sd_tau_cross"] for r in tc],
                fmt="o-", color="#2b6cb0", capsize=3, label="$\\hat{\\tau}_{\\rm cross} \\pm$ SD ($m=0.95$)")
    ax.axhline(tc[0]["true_tau"], color="#dc2626", ls="--", label=f"True $\\tau = {tc[0]['true_tau']:.2f}$ bins")
    ax.set_xscale("log")
    ax.set_xlabel("Recording length $T$ (bins)")
    ax.set_ylabel("Estimated $\\hat{\\tau}_{\\rm cross}$ (bins)")
    ax.set_title("(c) Convergence in $T$ ($N=1000, f=0.05$)")
    ax.legend(frameon=False)

    # (D) N convergence: fixed f=0.05 vs fixed n=50 (m=0.95, T=100000)
    ax = axes[1, 1]
    for mode, col, mk, lbl in [
        ("fixed_f_0.05", "#2b6cb0", "o-", "Fixed fraction $f=0.05$"),
        ("fixed_n_50", "#dc2626", "s--", "Fixed count $n=50$"),
    ]:
        nc = sorted([r for r in bm["exp4"]["N_conv"] if r["mode"] == mode and r["m"] == 0.95], key=lambda r: r["N"])
        ax.plot([r["N"] for r in nc], [r["mean_Z_cross"] for r in nc], mk, color=col, ms=6, label=lbl)
    ax.axhline(1.96, color="k", ls=":", lw=0.9, label="$z_{0.975}=1.96$")
    ax.set_xscale("log")
    ax.set_xlabel("Network size $N$")
    ax.set_ylabel("Mean $Z_{\\rm cross}$ ($m=0.95, T=10^5$)")
    ax.set_title("(d) Finite-size scaling: fixed $f$ vs fixed $n$")
    ax.legend(frameon=False)

    plt.tight_layout()
    plt.savefig(f"{FIG_DIR}/fig3_colored_and_conv.png")
    plt.close(fig)


def fig4_cortical() -> None:
    co = json.load(open(f"{RES_DIR}/cortical.json"))
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6))

    # (A) Watson BWRat17_121912 ACC cross-ACF decay (dt=10ms) for Awake vs Non-REM vs REM
    ax = axes[0, 0]
    w1 = co["watson_sleep_wake"]["watson_bwrat17_121912"]["dt_10ms"]
    for st, col in [("Awake", "#2b6cb0"), ("Non-REM", "#dc2626"), ("REM", "#0f766e")]:
        if st in w1 and "c_cross_norm" in w1[st]:
            cc = w1[st]["c_cross_norm"]
            lags_ms = np.arange(len(cc)) * 10.0
            ax.plot(lags_ms[1:], cc[1:], "o-", ms=3.5, color=col,
                    label=f"{st} ($\\tau_\\times={w1[st]['tau_cross_ms']:.0f}$ ms)")
    ax.axhline(0, color="k", ls=":", lw=0.8)
    ax.set_xlabel("Lag (ms)")
    ax.set_ylabel("$c_{\\rm cross}(k) / c_{\\rm cross}(1)$")
    ax.set_title("(a) Rat ACC (Watson 2016, 121912): Cross-ACF")
    ax.legend(frameon=False)

    # (B) Watson both sessions: raw vs 30s block-demeaned tau_cross (reveals Awake drift pedestal!)
    ax = axes[0, 1]
    sessions = [k for k in ["watson_bwrat17_121912", "watson_bwrat17_121712"] if k in co["watson_sleep_wake"]]
    x = np.arange(len(sessions))
    bw = 0.20
    aw_raw = [co["watson_sleep_wake"][s]["dt_10ms"]["Awake"]["tau_cross_ms"] for s in sessions]
    aw_bd30 = [co["watson_sleep_wake"][s]["block_demean_10ms"]["Awake"]["30s"]["tau_cross_ms"] for s in sessions]
    nr_raw = [co["watson_sleep_wake"][s]["dt_10ms"]["Non-REM"]["tau_cross_ms"] for s in sessions]
    nr_bd30 = [co["watson_sleep_wake"][s]["block_demean_10ms"]["Non-REM"]["30s"]["tau_cross_ms"] for s in sessions]
    ax.bar(x - 1.5 * bw, aw_raw, bw, color="#2b6cb0", label="Awake (raw)")
    ax.bar(x - 0.5 * bw, aw_bd30, bw, color="#93c5fd", edgecolor="#2b6cb0", lw=0.8, label="Awake (30 s demean)")
    ax.bar(x + 0.5 * bw, nr_raw, bw, color="#dc2626", label="Non-REM (raw)")
    ax.bar(x + 1.5 * bw, nr_bd30, bw, color="#fca5a5", edgecolor="#dc2626", lw=0.8, label="Non-REM (30 s demean)")
    ax.set_xticks(x)
    ax.set_xticklabels([s.replace("watson_", "") for s in sessions])
    ax.set_ylabel("$\\hat{\\tau}_{\\rm cross}$ (ms)")
    ax.set_title("(b) Rat ACC: raw vs 30 s demeaned ($\\Delta t=10$ ms)")
    ax.legend(frameon=False, fontsize=7.2)

    # (C) Time-shift adversarial control on real cortical recordings (Z_cross real vs shifted)
    ax = axes[1, 0]
    ts_keys = list(co["timeshift_adversarial"].keys())
    labels = [k.replace("watson_", "W:").replace("steinmetz_", "S:").replace("bwrat17_", "R") for k in ts_keys]
    x = np.arange(len(ts_keys))
    z_real, z_sh = [], []
    for k in ts_keys:
        v = co["timeshift_adversarial"][k]
        ks = list(v.keys())
        z_real.append(v[ks[0]]["Z_cross_bartlett"])
        z_sh.append(v[ks[1]]["Z_cross_bartlett"])
    ax.bar(x - 0.18, z_real, 0.34, color="#2b6cb0", label="Real spikes")
    ax.bar(x + 0.18, z_sh, 0.34, color="#d97706", label="Time-shifted (null)")
    ax.axhline(1.96, color="k", ls=":", lw=0.9, label="$z_{0.975}=1.96$")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=22, ha="right", fontsize=7.8)
    ax.set_ylabel("$Z_{\\rm cross}$ (Bartlett)")
    ax.set_title("(c) Real vs time-shifted cortical controls ($\\Delta t=10$ ms)")
    ax.legend(frameon=False)

    # (D) Subsampling invariance on real mouse cortex (Steinmetz 2019) — major cortical areas
    ax = axes[1, 1]
    show_areas = ["steinmetz_richards_ORB", "steinmetz_cori_VISp", "steinmetz_cori_MOs", "steinmetz_cori_ACA", "steinmetz_cori_SUB"]
    for k in show_areas:
        if k not in co["subsampling_check"]:
            continue
        rows = co["subsampling_check"][k]
        fr = [r["frac"] for r in rows]
        tc_m = [r["tau_cross_mean_ms"] for r in rows]
        tc_s = [r["tau_cross_sd_ms"] for r in rows]
        lbl = k.replace("steinmetz_", "")
        ax.errorbar(fr, tc_m, yerr=tc_s, fmt="o-", capsize=3, ms=4.5, label=lbl)
    ax.set_xlabel("Subsampled fraction of recorded units")
    ax.set_ylabel("$\\hat{\\tau}_{\\rm cross}$ (ms)")
    ax.set_ylim(0, 380)
    ax.set_title("(d) Subsampling invariance in mouse cortex")
    ax.legend(frameon=False, loc="upper right", fontsize=7.5)

    plt.tight_layout()
    plt.savefig(f"{FIG_DIR}/fig4_cortical.png")
    plt.close(fig)


def main() -> None:
    fig1_theorems()
    fig2_benchmarks()
    fig3_colored_and_conv()
    fig4_cortical()
    print(f"Saved 4 figures to {FIG_DIR}/")


if __name__ == "__main__":
    main()
