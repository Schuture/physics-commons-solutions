#!/usr/bin/env python3
"""Generate publication-quality diagnostic & results figures for PC-012772."""
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--fig-dir", required=True)
    args = ap.parse_args()
    dd, fd = args.data_dir, args.fig_dir
    os.makedirs(fd, exist_ok=True)

    # Fig 1: Suite-1 calibrated kernels vs mu3 = m3 / M12 (p_ej2, gamma, K_eff, f_triple)
    s1 = [r for r in json.load(open(os.path.join(dd, "kernels_suite1.json"))) if r["yt_bin"] == "hier_1.5_4.0"]
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.8), sharex=True)
    colors = {1.0: "#1f77b4", 3.0: "#2ca02c", 10.0: "#ff7f0e", 100.0: "#d62728"}
    for q in [1.0, 3.0, 10.0, 100.0]:
        sub = sorted([r for r in s1 if abs(r["q"] - q) < 1e-6], key=lambda r: r["mu3"])
        if not sub:
            continue
        mu = np.array([r["mu3"] for r in sub])
        c = colors[q]
        lbl = f"$q={int(q)}$"
        axes[0, 0].errorbar(mu, [r["p_ej2"] for r in sub], yerr=[r["p_ej2_se"] for r in sub], fmt="o-", color=c, label=lbl, ms=4)
        axes[0, 1].errorbar(mu, [r["gamma"] for r in sub], yerr=[r["gamma_se"] for r in sub], fmt="o-", color=c, label=lbl, ms=4)
        k100 = np.array([r["K_cap100"] if r["K_cap100"] > 0 else np.nan for r in sub])
        axes[1, 0].plot(mu, k100, "o-", color=c, label=lbl, ms=4)
        axes[1, 1].plot(mu, [r["f_triple"] for r in sub], "o-", color=c, label=lbl, ms=4)
    mu_th = np.logspace(-3, 2, 200)
    for lam, ls in [(2.0, "--"), (4.0, ":")]:
        p2_th = np.exp(-lam * mu_th / (1 + mu_th)) / (2 * np.exp(-lam * 0.5 / (1 + mu_th)) + np.exp(-lam * mu_th / (1 + mu_th)))
        axes[0, 0].plot(mu_th, p2_th, ls=ls, color="k", alpha=0.6, label=rf"Eq.(77) $\lambda={lam:.0f}$")
    axes[0, 0].set_ylabel(r"Interloper ejection prob. $p_3$")
    axes[0, 1].axhline(1.0, ls="--", color="k", alpha=0.5, label=r"$\gamma=1$ (flat)")
    axes[0, 1].axhline(2.0, ls=":", color="k", alpha=0.5, label=r"$\gamma=2$ (thermal)")
    axes[0, 1].set_ylabel(r"Fitted $P(j)=\gamma j^{\gamma-1}$ slope $\gamma$")
    axes[1, 0].set_yscale("log")
    axes[1, 0].axhline(4.0, ls="--", color="k", alpha=0.5, label=r"2404.08416 $\mathcal{K}(1)=4$")
    axes[1, 0].set_ylabel(r"$\mathcal{K}_{\rm eff}=\langle (E/E_{\rm unp})^{16/9}\mathbf{1}_{r\leq 100}\rangle$")
    axes[1, 1].set_ylabel(r"Long-lived triple fraction $f_{\rm triple}$")
    for ax in axes.flat:
        ax.set_xscale("log")
        ax.grid(True, alpha=0.25)
    axes[1, 0].set_xlabel(r"$\mu_3 = m_3 / (m_1 + m_2)$")
    axes[1, 1].set_xlabel(r"$\mu_3 = m_3 / (m_1 + m_2)$")
    axes[0, 0].legend(fontsize=7.5, ncol=2)
    axes[0, 1].legend(fontsize=7.5, ncol=2)
    axes[1, 0].legend(fontsize=7.5)
    fig.suptitle("Suite 1: Calibrated Early RD Three-Body Kernels ($y/x \\in [1.5, 4.0]$)", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(fd, "fig1_suite1_kernels.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Suite-2 early-halo cross section & Carr+2026 light-interloper threshold test
    s2 = read_csv(os.path.join(dd, "halo_threshold_suite2.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3))
    sub = sorted([r for r in s2 if float(r["q"]) == 1.0 and abs(float(r["j0"]) - 0.01) < 1e-6 and abs(float(r["v_inf"]) - 0.1) < 1e-6], key=lambda r: float(r["mu3"]))
    if sub:
        mu = np.array([float(r["mu3"]) for r in sub])
        ax1.loglog(mu, [max(1e-3, float(r["sigma_pert_j"])) for r in sub], "o-", label=r"Sim $|\Delta j|\geq j_0$")
        ax1.loglog(mu, [max(1e-3, float(r["sigma_tau10"])) for r in sub], "s-", label=r"Sim $\tau$ shift $\geq 10\times$")
        ax1.loglog(mu, [max(1e-3, float(r["sigma_strong"])) for r in sub], "^-", label=r"Sim $j_f\geq 10 j_0$ / swap / ion")
        ax1.loglog(mu, [float(r["sigma_eq49"]) for r in sub], "k--", label=r"2404.08416 Eq.(49)")
        ax1.axvline(0.01, color="gray", ls=":", alpha=0.8, label=r"$\mu_3 = j_0 = 10^{-2}$")
        ax1.set_xlabel(r"$\mu_3 = m_3 / M_{12}$")
        ax1.set_ylabel(r"Perturbation cross section $\sigma_{\rm pert} / (\pi a_0^2)$")
        ax1.legend(fontsize=8)
        ax1.grid(True, alpha=0.25)

        ax2.loglog(mu, [float(r["ratio_tau10_to_eq49"]) for r in sub], "s-", label=r"$j_0=10^{-2}, v_\infty=0.1$")
        for j0_t, col, extra in [(0.001, "#2ca02c", " (9–41% badE)"), (0.1, "#d62728", "")]:
            st = sorted([r for r in s2 if float(r["q"]) == 1.0 and abs(float(r["j0"]) - j0_t) < 1e-6 and abs(float(r["v_inf"]) - 0.1) < 1e-6], key=lambda r: float(r["mu3"]))
            if st:
                ax2.loglog([float(r["mu3"]) for r in st], [float(r["ratio_tau10_to_eq49"]) for r in st], "o--", color=col, label=rf"$j_0={j0_t}, v_\infty=0.1${extra}")
        ax2.axhline(1.0, color="k", ls="--", alpha=0.6)
        ax2.set_yticks([0.5, 1.0, 2.0, 4.0, 6.0, 8.0])
        ax2.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax2.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax2.set_xlabel(r"$\mu_3 = m_3 / M_{12}$")
        ax2.set_ylabel(r"$\sigma_{\rm sim}(\tau\times 10) / \sigma_{\rm Eq.(49)}$")
        ax2.legend(fontsize=8)
        ax2.grid(True, alpha=0.25)
    fig.suptitle("Suite 2: Early-Halo Perturbation Cross Section vs Light-Interloper Breakdown", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(fd, "fig2_suite2_threshold.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Total R_E3(z=0) vs R_E2(z=0) and vs 2404.08416 on fine 19-point f_PBH grid
    # Empirical P(j) primary curves + shaded flat/thermal tail band + dotted legacy PL comparison
    ln = read_csv(os.path.join(dd, "rates_lognormal.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.5))
    cmap = plt.cm.viridis
    sigs = [0.05, 0.3, 0.6, 1.0, 1.5, 2.0]
    for idx, sig in enumerate(sigs):
        sub = sorted([r for r in ln if abs(float(r["sigma"]) - sig) < 1e-6 and abs(float(r["z"]) - 0.0) < 1e-6], key=lambda r: float(r["f_pbh"]))
        if not sub:
            continue
        fs = np.array([float(r["f_pbh"]) for r in sub])
        r_e2 = np.array([float(r["R_E2"]) for r in sub])
        r_cal = np.array([float(r["R_E3_cal"]) for r in sub])
        r_fl = np.array([float(r["R_E3_cal_flat"]) for r in sub])
        r_th = np.array([float(r["R_E3_cal_thermal"]) for r in sub])
        r_pl = np.array([float(r["R_E3_cal_pl"]) for r in sub])
        r_24 = np.array([float(r["R_E3_2404_g1"]) for r in sub])
        col = cmap(idx / (len(sigs) - 1))
        ax1.loglog(fs, r_cal / r_e2, "-", color=col, lw=1.9, label=rf"$\sigma={sig}$")
        ax1.fill_between(fs, np.minimum(r_fl, r_th) / r_e2, np.maximum(r_fl, r_th) / r_e2, color=col, alpha=0.18)
        if sig in (0.05, 2.0):
            ax1.loglog(fs, r_pl / r_e2, ":", color=col, lw=1.2, alpha=0.85)
        ax2.loglog(fs, r_cal / r_24, "-", color=col, lw=1.9, label=rf"$\sigma={sig}$")
        ax2.fill_between(fs, np.minimum(r_fl, r_th) / r_24, np.maximum(r_fl, r_th) / r_24, color=col, alpha=0.18)
    ax1.axhline(1.0, color="k", ls="--", alpha=0.7)
    ax1.plot([], [], "k:", lw=1.2, label=r"Power-law $P(j)$ ($\sigma=0.05, 2.0$)")
    ax1.set_xlabel(r"$f_{\rm PBH}$")
    ax1.set_ylabel(r"$R_{\rm E3}^{\rm (cal)} / R_{\rm E2}$ at $z=0$ ($R_{\rm E2}=S_{\rm E}S_{\rm L}R_{\rm E2}^{(0)}$)")
    ax1.legend(fontsize=7.5, ncol=2, loc="lower right")
    ax1.grid(True, alpha=0.25)

    ax2.axhline(1.0, color="k", ls="--", alpha=0.7)
    ax2.set_xlabel(r"$f_{\rm PBH}$")
    ax2.set_ylabel(r"$R_{\rm E3}^{\rm (cal)} / R_{\rm E3}^{\rm (2404)}$ at $z=0$")
    ax2.legend(fontsize=8, ncol=2)
    ax2.grid(True, alpha=0.25)
    fig.suptitle(r"Early Three-Body Merger Rate (Empirical $P(j)$, shaded $\beta_{\rm low}\in[1,2]$ band; fixed $S_{\rm L}$ Eq. 60)", fontsize=11.0)
    fig.tight_layout()
    fig.savefig(os.path.join(fd, "fig3_rates_crossover.png"), dpi=160)
    plt.close(fig)

    # Fig 4: 2D differential ratio log10(d^2 R_E3 / d^2 R_E2) in (m1, m2) plane at z=0
    dp = np.load(os.path.join(dd, "diff_rates_m1_m2.npz"))
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.8))
    panels = [("ln06", "0p1", r"Lognormal $\sigma=0.6, f=0.1$"),
              ("ln15", "0p1", r"Lognormal $\sigma=1.5, f=0.1$"),
              ("plm05", "0p1", r"Power-law $\gamma=-0.5, f=0.1$")]
    for ax, (tag, fkey, title) in zip(axes, panels):
        m = dp[f"{tag}_m"]
        r3 = dp[f"{tag}_f{fkey}_R3cal"]
        r2 = dp[f"{tag}_f{fkey}_R2"]
        with np.errstate(divide="ignore", invalid="ignore"):
            lr = np.log10(np.where(r2 > 0, r3 / r2, np.nan))
        im = ax.pcolormesh(m, m, lr, vmin=-2.5, vmax=2.5, cmap="RdBu_r", shading="auto")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.contour(m, m, lr, levels=[0.0], colors="k", linewidths=1.3)
        r2_no_key = f"{tag}_f{fkey}_R2_noSL"
        if r2_no_key in dp:
            r2_no = dp[r2_no_key]
            with np.errstate(divide="ignore", invalid="ignore"):
                lr_no = np.log10(np.where(r2_no > 0, r3 / r2_no, np.nan))
            ax.contour(m, m, lr_no, levels=[0.0], colors="k", linestyles="--", linewidths=1.2)
        ax.set_xlabel(r"$m_1\,[M_\odot]$")
        ax.set_ylabel(r"$m_2\,[M_\odot]$")
        ax.set_title(title, fontsize=10)
        fig.colorbar(im, ax=ax, label=r"$\log_{10}(R_{\rm E3}^{\rm (cal)}/R_{\rm E2})$")
    fig.suptitle(r"Component-Mass Crossover Map ($z=0$, empirical $P(j)$; solid: $S_{\rm L}$ Eq. 60, dashed: $S_{\rm L}=1$)", fontsize=11.0)
    fig.tight_layout()
    fig.savefig(os.path.join(fd, "fig4_diff_m1_m2_map.png"), dpi=160)
    plt.close(fig)

    # Fig 5: Measured empirical P(j) CDF vs rejected global power-law fit + crossover shift with uncertainties
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4))
    by_qm = {(r["q"], r["mu3"]): r for r in s1}
    cases = [
        (1.0, 0.5, "#1f77b4", r"$q=1, \mu_3=0.5$"),
        (1.0, 0.001, "#2ca02c", r"$q=1, \mu_3=10^{-3}$"),
        (10.0, 0.5, "#ff7f0e", r"$q=10, \mu_3=0.5$"),
        (100.0, 10.0, "#d62728", r"$q=100, \mu_3=10$"),
    ]
    j_line = np.logspace(-5, 0, 300)
    for q, mu, col, lbl in cases:
        r = by_qm[(q, mu)]
        jp = np.array(r["j_cdf_p"])
        jv = np.array(r["j_cdf_vals"])
        gam = r["gamma"]
        blo = r["beta_low"]
        ax1.loglog(jv, jp, "o-", color=col, ms=3.2, lw=1.6, label=rf"{lbl} ($\beta_{{\rm lo}}={blo:.2f}$)")
        ax1.loglog(j_line, j_line ** gam, "--", color=col, lw=1.1, alpha=0.75)
    ax1.plot([], [], "k--", lw=1.1, label=r"Global power-law fit $F(j)=j^\gamma$")
    ax1.set_xlim(3e-5, 1.05)
    ax1.set_ylim(5e-3, 1.2)
    ax1.set_xlabel(r"Final angular momentum $j$")
    ax1.set_ylabel(r"Empirical CDF $F(j) = P(J \leq j)$")
    ax1.legend(fontsize=7.5, loc="lower right")
    ax1.grid(True, alpha=0.25)

    cr = read_csv(os.path.join(dd, "crossover_summary.csv"))
    boot_path = os.path.join(dd, "crossover_bootstrap.csv")
    boot_map = {}
    if os.path.exists(boot_path):
        for r in read_csv(boot_path):
            boot_map[(round(float(r["sigma"]), 2), round(float(r["z"]), 1))] = float(r["boot_sd"])
    sigs_arr = np.array(sigs)
    f_cal, f_lo, f_hi, f_pl, f_amb = [], [], [], [], []
    for s in sigs:
        sub = {r["model"]: r for r in cr if abs(float(r["sigma"]) - s) < 1e-6 and abs(float(r["z"]) - 0.0) < 1e-6}
        fc = float(sub["cal"]["f_crit"])
        slo = float(sub["cal"]["f_crit_sys_lo"])
        shi = float(sub["cal"]["f_crit_sys_hi"])
        bsd = boot_map.get((round(s, 2), 0.0), 0.0)
        f_cal.append(fc)
        f_lo.append(fc - np.hypot(fc - slo, bsd))
        f_hi.append(fc + np.hypot(shi - fc, bsd))
        f_pl.append(float(sub["cal_pl"]["f_crit"]))
        f_amb.append(float(sub["amb"]["f_crit"]))
    f_orig = [0.136, 0.115, 0.078, 0.039, 0.016, 0.0069]
    ax2.semilogy(sigs_arr, f_cal, "o-", color="#1f77b4", lw=2.0, label=r"Empirical $P(j)$ (fixed $S_{\rm L}$ Eq. 60)")
    ax2.fill_between(sigs_arr, f_lo, f_hi, color="#1f77b4", alpha=0.22, label=r"Bootstrap + tail/CDF (excl. $S_{\rm L}$)")
    ax2.semilogy(sigs_arr, f_amb, "d-.", color="#2ca02c", lw=1.4, label=r"Empirical $P(j)$ + amb. floor")
    ax2.semilogy(sigs_arr, f_pl, "s--", color="#ff7f0e", lw=1.4, label=r"Power-law $P(j)$ (exact root)")
    ax2.semilogy(sigs_arr, f_orig, "^:", color="gray", lw=1.2, alpha=0.8, label=r"Original 7-pt interp. PL")
    ax2.set_xlabel(r"Lognormal width $\sigma$ ($m_c = 10\,M_\odot, z=0$)")
    ax2.set_ylabel(r"Crossover abundance $f_{\rm PBH,crit}$ ($R_{\rm E3}=R_{\rm E2}$)")
    ax2.legend(fontsize=7.3, loc="lower left")
    ax2.grid(True, alpha=0.25)
    fig.suptitle(r"Empirical $P(j)$ vs Power-Law Fit and Resulting $z=0$ Crossover Shift", fontsize=11.5)
    fig.tight_layout()
    fig.savefig(os.path.join(fd, "fig5_empirical_pj.png"), dpi=160)
    plt.close(fig)

    # Fig 6: Late-halo suppression S_L sensitivity (R_E2 = S_E * S_L * R_E2^(0), S_L not applied to R_E3)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5))
    sel_sigs = [(0.05, "#440154"), (0.6, "#31688e"), (1.5, "#35b779"), (2.0, "#e69f00")]
    for sig, col in sel_sigs:
        sub = sorted([r for r in ln if abs(float(r["sigma"]) - sig) < 1e-6 and abs(float(r["z"]) - 0.0) < 1e-6], key=lambda r: float(r["f_pbh"]))
        if not sub:
            continue
        fs = np.array([float(r["f_pbh"]) for r in sub])
        rat_sl = np.array([float(r["ratio_E3cal_E2"]) for r in sub])
        rat_nosub = np.array([float(r["ratio_E3cal_E2_noSub"]) for r in sub])
        rat_nosl = np.array([float(r["ratio_E3cal_E2_noSL"]) for r in sub])
        ax1.loglog(fs, rat_sl, "-", color=col, lw=2.0, label=rf"$\sigma={sig}$")
        ax1.loglog(fs, rat_nosub, "-.", color=col, lw=1.2, alpha=0.85)
        ax1.loglog(fs, rat_nosl, "--", color=col, lw=1.4, alpha=0.9)
    ax1.axhline(1.0, color="k", ls=":", lw=1.2, alpha=0.8)
    ax1.plot([], [], "k-", lw=2.0, label=r"$S_{\rm L}$ Eq.(60) (with subhalos)")
    ax1.plot([], [], "k-.", lw=1.2, label=r"$S_{\rm L}^{\rm no\text{-}sub}$ (isolated halos only)")
    ax1.plot([], [], "k--", lw=1.4, label=r"$S_{\rm L}=1$ (switched off / both ch.)")
    ax1.set_xlim(1e-3, 1.05)
    ax1.set_ylim(2e-3, 3e2)
    ax1.set_xlabel(r"$f_{\rm PBH}$")
    ax1.set_ylabel(r"$R_{\rm E3}^{\rm (cal)} / R_{\rm E2}$ at $z=0$ ($m_c=10\,M_\odot$)")
    ax1.legend(fontsize=7.3, ncol=2, loc="upper left")
    ax1.grid(True, alpha=0.25)

    f_nosub, f_2x, f_05x, f_part, f_htherm, f_nosl = [], [], [], [], [], []
    for s in sigs:
        sub = {r["model"]: r for r in cr if abs(float(r["sigma"]) - s) < 1e-6 and abs(float(r["z"]) - 0.0) < 1e-6}
        f_nosub.append(float(sub["cal_noSub"]["f_crit"]))
        f_2x.append(float(sub["cal_2xSL"]["f_crit"]))
        f_05x.append(float(sub["cal_05xSL"]["f_crit"]))
        f_part.append(float(sub["cal_partialSL_weak"]["f_crit"]))
        f_htherm.append(float(sub["cal_halo_therm"]["f_crit"]))
        v_ns = float(sub["cal_noSL"]["f_crit"])
        f_nosl.append(v_ns if np.isfinite(v_ns) else np.nan)

    ax2.semilogy(sigs_arr, f_cal, "o-", color="#1f77b4", lw=2.0, label=r"Baseline $S_{\rm L}$ Eq.(60) on $R_{\rm E2}$ only")
    ax2.fill_between(sigs_arr, f_lo, f_hi, color="#1f77b4", alpha=0.25, label=r"Quoted boot+tail/CDF (excl. $S_{\rm L}$)")
    ax2.fill_between(sigs_arr, f_05x, f_2x, color="#9ecae1", alpha=0.30, label=r"Factor-of-2 $S_{\rm L}$ band ($0.5\times$–$2\times$)")
    ax2.semilogy(sigs_arr, f_nosub, "s-.", color="#d62728", lw=1.6, label=r"Isolated halos only ($S_{\rm L}^{\rm no\text{-}sub}$, Eqs. 55–59)")
    ax2.semilogy(sigs_arr, f_part, "d:", color="#9467bd", lw=1.5, label=r"Partial $S_{\rm L}$ on $\mu_3<0.1$ in $R_{\rm E3}$")
    ax2.semilogy(sigs_arr, f_htherm, "^--", color="#ff7f0e", lw=1.6, label=r"Halo-thermalized $R_{\rm E3}$ ($1-S_{\rm L}\to F=j^2$)")
    # Plot S_L=1: only sigma=2.0 crosses <= 1; show upward-arrow markers at f=1 for sigma <= 1.5
    ax2.semilogy([2.0], [f_nosl[-1]], "v", color="k", ms=8, zorder=6, label=r"$S_{\rm L}=1$ ($>1$ for $\sigma\leq 1.5$; $0.198$ at $\sigma=2.0$)")
    for s_no in sigs[:-1]:
        ax2.annotate("", xy=(s_no, 1.42), xytext=(s_no, 0.96), arrowprops=dict(arrowstyle="->", color="k", lw=1.2))
    ax2.axhline(1.0, color="k", ls="--", lw=1.0, alpha=0.6)
    ax2.text(0.05, 1.58, r"$S_{\rm L}=1$: no crossover for $f_{\rm PBH}\leq 1$ ($\sigma\leq 1.5$)", fontsize=7.6, color="k")
    ax2.set_ylim(3.5e-3, 2.35)
    ax2.set_xlabel(r"Lognormal width $\sigma$ ($m_c = 10\,M_\odot, z=0$)")
    ax2.set_ylabel(r"Crossover abundance $f_{\rm PBH,crit}$ ($R_{\rm E3}=R_{\rm E2}$)")
    ax2.legend(fontsize=6.6, loc="lower left")
    ax2.grid(True, alpha=0.25)
    fig.suptitle(r"Sensitivity of $R_{\rm E3}=R_{\rm E2}$ Crossover to Late-Halo Suppression $S_{\rm L}$ ($z=0$)", fontsize=11.5)
    fig.tight_layout()
    fig.savefig(os.path.join(fd, "fig6_SL_sensitivity.png"), dpi=160)
    plt.close(fig)

    # Fig 7: Direct 3-body halo-scattering test of asymmetric S_L (42,000 encounters)
    hr_path = os.path.join(dd, "halo_replenish_test.json")
    if os.path.exists(hr_path):
        hr = json.load(open(hr_path))
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
        s_rows = hr["strong_v0p1_rp2_by_j0"]
        f_rows = hr["flyby_v0p1_rp2_to_15_by_j0"]
        js_s = np.array([r["j0"] for r in s_rows])
        js_f = np.array([r["j0"] for r in f_rows])

        ax1.semilogx(js_s, [r["P_tau_gt_10t0"] for r in s_rows], "o-", color="#d62728", lw=2.0, ms=5, label=r"Strong ($r_p \leq 2\,a_0$): $P(\tau_f > 10\,\tau_0)$")
        ax1.semilogx(js_s, [r["P_tau_lt_0p1t0"] for r in s_rows], "o--", color="#d62728", mfc="white", lw=1.5, ms=5, label=r"Strong ($r_p \leq 2\,a_0$): $P(\tau_f < 0.1\,\tau_0)$")
        ax1.semilogx(js_f, [r["P_tau_gt_10t0"] for r in f_rows], "s-", color="#1f77b4", lw=2.0, ms=5, label=r"Flyby ($2 < r_p/a_0 \leq 15$): $P(\tau_f > 10\,\tau_0)$")
        ax1.semilogx(js_f, [r["P_tau_lt_0p1t0"] for r in f_rows], "s--", color="#1f77b4", mfc="white", lw=1.5, ms=5, label=r"Flyby ($2 < r_p/a_0 \leq 15$): $P(\tau_f < 0.1\,\tau_0)$")
        ax1.axvspan(0.008, 0.025, color="gray", alpha=0.14)
        ax1.text(0.014, 0.52, r"$R_{\rm E2}$ zone", rotation=90, ha="center", va="center", fontsize=8, color="#444444")
        ax1.text(0.0046, 0.21, f"{hr['total_ionizations']} / {hr['total_encounters']:,} ionizations\nStrong: " + r"$\beta_{\rm lo}=1.8$–$2.3$ ($F\to j^2$)", fontsize=7.5, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.92))
        ax1.set_xlim(0.004, 1.15)
        ax1.set_ylim(-0.04, 1.32)
        ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax1.set_xlabel(r"Pre-encounter angular momentum $j_0$ ($q=1, \mu_3=0.5, v_\infty=0.1$)")
        ax1.set_ylabel(r"Probability per encounter")
        ax1.legend(fontsize=7.0, ncol=2, loc="upper center", framealpha=0.95)
        ax1.grid(True, alpha=0.25)

        kr = hr["merger_kernel_ratios_post_over_pre"]
        j_all = [0.010, 0.0139, 0.020, 0.050]
        k_all = [f"jmin_{v:.4f}" for v in j_all]
        j_e2 = [0.010, 0.020, 0.050]
        k_e2 = [f"jmin_{v:.4f}" for v in j_e2]

        pops = [
            ("E3_thermal_F_j2", r"$E3$ thermal ($F=j^2$)", "#2ca02c", "o"),
            ("E3_S1_equal_mass", r"$E3$ Suite-1 ($\mu_3=0.5$)", "#1f77b4", "s"),
            ("E3_S1_light_mu3_0p01", r"$E3$ light ($\mu_3=0.01$)", "#9467bd", "D"),
        ]
        for key_p, lbl, col, mk in pops:
            yf = [kr[k]["flyby_rp_2_to_15"][key_p]["ratio_surv"] for k in k_all]
            ef = [kr[k]["flyby_rp_2_to_15"][key_p]["se_surv"] for k in k_all]
            ys = [kr[k]["strong_rp_le_2"][key_p]["ratio_surv"] for k in k_all]
            es = [kr[k]["strong_rp_le_2"][key_p]["se_surv"] for k in k_all]
            ax2.errorbar(j_all, yf, yerr=ef, fmt=mk + "-", color=col, lw=1.9, ms=5.5, capsize=2.5, label=lbl)
            ax2.errorbar(j_all, ys, yerr=es, fmt=mk + "--", color=col, mfc="white", lw=1.4, ms=5.5, capsize=2.5)

        yf_e2 = [kr[k]["flyby_rp_2_to_15"]["E2_delta"]["ratio_full"] for k in k_e2]
        ef_e2 = [kr[k]["flyby_rp_2_to_15"]["E2_delta"]["se_full"] for k in k_e2]
        ys_e2 = [kr[k]["strong_rp_le_2"]["E2_delta"]["ratio_full"] for k in k_e2]
        es_e2 = [kr[k]["strong_rp_le_2"]["E2_delta"]["se_full"] for k in k_e2]
        ax2.errorbar(j_e2, yf_e2, yerr=ef_e2, fmt="^-", color="k", lw=1.9, ms=6.0, capsize=2.5, label=r"$E2$-like ($j_0 = j_{\min}$)")
        ax2.errorbar(j_e2, ys_e2, yerr=es_e2, fmt="^--", color="k", mfc="white", lw=1.4, ms=6.0, capsize=2.5)

        ax2.axhline(1.0, color="gray", ls=":", lw=1.2)
        ax2.plot([], [], "-", color="#555555", lw=1.9, label=r"Solid: flyby ($2 < r_p/a_0 \leq 15$)")
        ax2.plot([], [], "--", color="#555555", lw=1.4, label=r"Dashed: strong ($r_p \leq 2\,a_0$)")
        ax2.set_xscale("log")
        ax2.set_yscale("log")
        ax2.set_xlim(0.0085, 0.058)
        ax2.set_xticks([0.01, 0.014, 0.02, 0.03, 0.05])
        ax2.set_xticklabels(["0.01", "0.014", "0.02", "0.03", "0.05"])
        ax2.xaxis.set_minor_formatter(plt.NullFormatter())
        ax2.set_ylim(1.5e-4, 3.8)
        ax2.set_xlabel(r"Minimum merging angular momentum $j_{\min} = (E_{\min}/E_{\rm ref})^{4/7}$")
        ax2.set_ylabel(r"Post / pre merger-rate kernel $\mathcal{M}_{\rm post} / \mathcal{M}_{\rm pre}$")
        ax2.legend(fontsize=6.9, ncol=2, loc="lower right")
        ax2.grid(True, alpha=0.25)
        fig.suptitle(r"Direct 3-Body Halo-Scattering Test: $R_{\rm E2}$ Disruption vs $R_{\rm E3}$ Replenishment", fontsize=11.5)
        fig.tight_layout()
        fig.savefig(os.path.join(fd, "fig7_halo_replenish.png"), dpi=160)
        plt.close(fig)
        print("Saved 7 figures to", fd)
    else:
        print("Saved 6 figures to", fd)


if __name__ == "__main__":
    main()
