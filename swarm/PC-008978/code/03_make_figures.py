#!/usr/bin/env python3
"""
Generate 5 publication-quality figures for PC-008978 from saved CSV/NPZ outputs.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({"font.size": 9.2, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})


def main():
    sm = np.load(os.path.join(DATA_DIR, "smoluchowski_profiles.npz"))
    pl = np.load(os.path.join(DATA_DIR, "powerlaw_ar_profile.npz"))
    hmi_g = pd.read_csv(os.path.join(DATA_DIR, "smoluchowski_hmi_comparison.csv"))
    sens = pd.read_csv(os.path.join(DATA_DIR, "smoluchowski_sensitivity_q0.csv"))
    sg_prof = pd.read_csv(os.path.join(DATA_DIR, "sg2d_profiles.csv"))
    smaps = np.load(os.path.join(DATA_DIR, "sg2d_sample_maps.npz"))
    res_t = pd.read_csv(os.path.join(DATA_DIR, "resolution_shift_test.csv"))
    an_lin = pd.read_csv(os.path.join(DATA_DIR, "analytical_linear_response.csv"))

    phi = sm["phi"]
    dlog = float(sm["dlog"])
    yr = sm["dec_yr"]
    acts = sm["acts"]

    # ------------------------------------------------------------------
    # Fig 1: SILSO Cycles 23-25 total QS flux & K0*S crossover sensitivity
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.2, 6.7))
    ax1.fill_between(yr, 0, acts * 180.0, color="gray", alpha=0.20, label="SILSO 13-mo SSN (V2.0)")
    ax1.set_ylabel("Smoothed SSN $R_z$")
    ax1.set_xlabel("Year")
    ax1.set_title("(a) Coupled Smoluchowski PDE: quiet-Sun total unsigned flux (Cycles 23–25, full Sun = 2× visible disk)")
    ax1_r = ax1.twinx()
    ax1_r.plot(yr, sm["tot_flux_raw_q0"] / 1e23, color="#66c2a5", lw=0.85, alpha=0.72, label="Raw monthly SILSO ($q=0$)")
    ax1_r.plot(yr, sm["tot_flux_q0"] / 1e23, color="#1b9e77", lw=2.1, label="13-mo smoothed ($q=0$)")
    ax1_r.plot(yr, sm["tot_flux_q3"] / 1e23, color="#d95f02", lw=1.8, ls="--", label="13-mo smoothed ($q=0.30$)")
    # Jin+2026 Table 1 HMI monthly ranges (x2 for full Sun): C24 [0.89, 2.13]e23, C25 [0.87, 2.53]e23
    ax1_r.fill_between([2010.25, 2019.95], 0.89, 2.13, color="#377eb8", alpha=0.11,
                       label=r"HMI C24 2×Table 1 [0.89, 2.13]$\times10^{23}$ (2.40×)")
    ax1_r.fill_between([2019.95, 2025.45], 0.87, 2.53, color="#984ea3", alpha=0.11,
                       label=r"HMI C25 2×Table 1 [0.87, 2.53]$\times10^{23}$ (2.91×)")
    ax1_r.set_ylabel(r"Total QS flux [$10^{23}$ Mx, full Sun]")
    ax1_r.set_ylim(0.55, 3.05)
    l1, lb1 = ax1.get_legend_handles_labels()
    l2, lb2 = ax1_r.get_legend_handles_labels()
    ax1_r.legend(l1 + l2, lb1 + lb2, fontsize=7.3, loc="upper left", ncol=2, framealpha=0.93)

    ax2.plot(phi, sm["corr_q0"], color="#1b9e77", lw=2.2,
             label=r"Baseline $q=0$ (calibrated $\Phi_c=9.92\times10^{18}$ Mx)")
    ax2.plot(phi, sm["corr_q3"], color="#d95f02", lw=1.8, ls="--",
             label=r"Baseline $q=0.30$ ($\Phi_c=1.01\times10^{19}$ Mx)")
    klo_val = float(sm["phi_c_klo"]) / 1e18
    khi_val = float(sm["phi_c_khi"]) / 1e19
    ax2.plot(phi, sm["corr_klo"], color="#7570b3", lw=1.6, ls=":",
             label=rf"$K_0/3$ or $S/3$ ($q=0$, $\Phi_c={klo_val:.2f}\times10^{{18}}$ Mx)")
    ax2.plot(phi, sm["corr_khi"], color="#a65628", lw=1.6, ls="-.",
             label=rf"$3K_0$ or $3S$ ($q=0$, $\Phi_c={khi_val:.2f}\times10^{{19}}$ Mx)")
    ax2.axhline(0, color="k", ls=":", lw=1.0)
    ax2.axvline(1.1e19, color="#377eb8", ls="--", lw=1.1, label=r"HMI $\Phi_c \approx 1.1\times10^{19}$ Mx (Jin+2026)")
    ax2.axvline(3.2e19, color="#e41a1c", ls="-.", lw=1.1, label=r"MDI $\Phi_c \approx 3.2\times10^{19}$ Mx (Jin+2011)")
    ax2.set_xscale("log"); ax2.set_xlim(2e17, 2e21); ax2.set_ylim(-1.08, 1.08)
    ax2.set_xlabel(r"Element unsigned magnetic flux $\Phi$ [Mx]")
    ax2.set_ylabel(r"Cycle correlation $r(\Phi, R_z)$")
    ax2.set_title(r"(b) Opposite-phase sign reversal persists across $3\times$ $K_0$ or source-rate shifts (calibrated $\Phi_c$)")
    ax2.legend(fontsize=7.3, loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_cycle23_25_and_phase.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Solar-min vs Solar-max flux PDF & pure q=0 ablation
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.7))
    p_min = 2.0 * sm["n_min_q0"] / (phi * dlog)
    p_max = 2.0 * sm["n_max_q0"] / (phi * dlog)
    pl_max = 2.0 * pl["n_max"] / (pl["phi"] * float(pl["dlog"]))
    ax1.loglog(phi, p_min, color="#377eb8", lw=2.1, label="Min ($q=0$, Gauss AR)")
    ax1.loglog(phi, p_max, color="#e41a1c", lw=2.0, ls="--", label="Max ($q=0$, Gauss AR)")
    ax1.loglog(pl["phi"], pl_max, color="#7570b3", lw=1.9, ls="-.", label=r"Max ($q=0$, PL AR $\Phi^{-2.0}$)")
    pr1 = np.geomspace(1e18, 1.5e19, 20)
    i1 = int(np.argmin(np.abs(phi - 3e18)))
    ax1.loglog(pr1, p_min[i1] * (pr1 / phi[i1]) ** (-1.75), "k:", lw=1.4, label=r"Slope $-1.75$ (Noble+2026 $\alpha$)")
    pr2 = np.geomspace(5e19, 8e20, 20)
    i2 = int(np.argmin(np.abs(pl["phi"] - 1.5e20)))
    ax1.loglog(pr2, pl_max[i2] * (pr2 / pl["phi"][i2]) ** (-2.5), color="#555555", ls=(0, (3, 1, 1, 1)), lw=1.3, label=r"Slope $-2.5$ (high-flux guide)")
    ax1.set_xlim(2e17, 3e21); ax1.set_ylim(1e-22, max(p_min.max(), p_max.max()) * 3)
    ax1.set_xlabel(r"Unsigned flux $\Phi$ [Mx]"); ax1.set_ylabel(r"$dN/d\Phi$ [Mx$^{-1}$, full Sun]")
    ax1.set_title("(a) Flux PDF: Gauss vs power-law AR tail ($q=0$)")
    ax1.legend(fontsize=7.3, loc="lower left", framealpha=0.92)

    order_tags = ["base_q0", "K0/3", "3*K0", "can_ratio=0.0", "can_ratio=0.3", "can_ratio=2.0",
                  "kernel_p=0.0", "kernel_p=1.0", "nu_f0=0.15", "nu_f0=0.80",
                  "gamma_f=0.10", "gamma_f=0.60", "mu_ar=19.6", "mu_ar=20.6"]
    ss = sens.set_index("tag").loc[order_tags].reset_index()
    y = np.arange(len(ss))
    cols = ["#1b9e77" if t == "base_q0" else ("#7570b3" if t == "can_ratio=0.0" else ("#377eb8" if t in ("K0/3", "3*K0") else "#d95f02"))
            for t in ss["tag"]]
    ax2.barh(y, ss["anti_chg_pct"], color=cols, alpha=0.88)
    # Corrected Jin+2026 Sec. 5 target relative to solar min: -20.6% (C24) to -23.5% (C25); exact r_Jin=30% => -23.1%
    ax2.axvspan(-23.53, -20.59, color="#4daf4a", alpha=0.22, label=r"Jin+2026 C24–25 ($-20.6\%$ to $-23.5\%$ vs min)")
    ax2.axvline(-23.08, color="k", ls="--", lw=1.2, label=r"$r_{\rm Jin}=30\%$ vs max ($\equiv -23.1\%$ vs min)")
    ax2.axvline(0.0, color="gray", lw=0.9)
    ax2.set_yticks(y); ax2.set_yticklabels(ss["tag"], fontsize=7.6)
    ax2.set_xlim(-28.5, 2)
    ax2.set_ylim(-0.7, len(ss) + 1.3)
    ax2.set_xlabel(r"Antiphase flux drop relative to min $d_{\min}$ [%]")
    ax2.set_title("(b) Pure $q=0$ parameter & mechanism ablation")
    ax2.legend(fontsize=7.0, loc="upper left", framealpha=0.94)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_dpl_and_ablation.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: 2D synthetic magnetograms + sparse sg2d + controlled clustering
    # ------------------------------------------------------------------
    fig = plt.figure(figsize=(11.4, 7.1))
    gs = fig.add_gridspec(2, 6, height_ratios=[1.0, 1.15])
    for j, (key, title) in enumerate([("min_HMI", "Solar Min — HMI (0.5\"/px, σ=8.1 G)"),
                                      ("max_HMI", "Solar Max ($q=0$) — HMI (0.5\"/px)"),
                                      ("max_MDI", "Solar Max ($q=0$) — MDI (2.0\"/px, σ=16 G)")]):
        ax = fig.add_subplot(gs[0, 2 * j:2 * j + 2])
        im = ax.imshow(smaps[key].T, origin="lower", cmap="RdBu_r", vmin=-80, vmax=80, extent=[0, 200, 0, 200])
        ax.set_title(title, fontsize=8.8)
        ax.set_xlabel("x [arcsec]")
        if j == 0:
            ax.set_ylabel("y [arcsec]")
        if j == 2:
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label(r"$B_{\rm LOS}$ [G]", fontsize=8)

    ax_p = fig.add_subplot(gs[1, :3])
    sp0 = sg_prof[sg_prof["q_tag"] == "q0"]
    for inst, col, mk, lbl in [("true", "#333333", "o", r"True ($1.51\times10^{19}$ Mx)"),
                               ("HMI", "#1b9e77", "s", r"HMI ($1.46\times10^{19}$ Mx)"),
                               ("MDI", "#e41a1c", "^", r"MDI ($1.35\times10^{19}$ Mx)")]:
        si = sp0[sp0["inst"] == inst].dropna(subset=["rel_chg"])
        ax_p.errorbar(si["phi_Mx"], si["rel_chg"] * 100.0, yerr=si["rel_se"] * 100.0,
                      fmt=mk + "-", color=col, lw=1.8, ms=4.8, capsize=2.5, label=lbl)
    ax_p.axhline(0, color="k", ls=":", lw=1.0)
    ax_p.axhspan(-23.53, -20.59, color="#4daf4a", alpha=0.22, label=r"Jin+2026 C24–25 ($-21\%$ to $-24\%$)")
    ax_p.axvline(1.1e19, color="#1b9e77", ls="--", lw=1.0, alpha=0.6)
    ax_p.axvline(3.2e19, color="#e41a1c", ls="--", lw=1.0, alpha=0.6)
    ax_p.set_xscale("log"); ax_p.set_xlim(5e17, 1.8e20); ax_p.set_ylim(-65, 220)
    ax_p.set_xlabel(r"Detected feature flux $\Phi$ [Mx]")
    ax_p.set_ylabel(r"Solar-max change $\Delta\Phi/\Phi_{\min}$ [%]")
    ax_p.set_title("(d) Sparse 2D sim ($q=0$, ~143 elem.): no upward MDI shift")
    ax_p.legend(fontsize=7.0, loc="upper left", framealpha=0.92)

    ax_r = fig.add_subplot(gs[1, 3:])
    c_order = ["uniform_1.5x", "mixed_lane_1.5x", "rosette_sig1.2_c4_1.5", "rosette_sig1.6_c6_1.5", "rosette_sig1.6_c6_3.0"]
    c_labels = ["Uniform\n1.5×", "Mixed lane\n1.5×", "Rosette\n(1.2\",c=4)", "Rosette\n(1.6\",c=6,1.5×)", "Rosette\n(1.6\",c=6,3.0×)"]
    xp = np.arange(len(c_order))
    bw = 0.20
    for k, (inst, col, lbl) in enumerate([("true", "#333333", "True particles"),
                                          ("HMI_ModL", "#377eb8", "HMI Mod-L (6 G)"),
                                          ("HMI_pre", "#1b9e77", "HMI pre-2016 (8 G)"),
                                          ("MDI", "#e41a1c", "MDI (2\"/px, 16 G)")]):
        vals = [float(res_t[(res_t["case"] == c) & (res_t["inst"] == inst)]["phi_c_Mx"].iloc[0]) / 1e19 for c in c_order]
        ax_r.bar(xp + (k - 1.5) * bw, vals, width=bw, color=col, alpha=0.88, label=lbl)
    ax_r.axhline(1.1, color="#1b9e77", ls="--", lw=1.0, alpha=0.7)
    ax_r.axhline(3.2, color="#e41a1c", ls="-.", lw=1.0, alpha=0.7)
    ax_r.set_xticks(xp); ax_r.set_xticklabels(c_labels, fontsize=7.6)
    ax_r.set_ylim(0, 3.65)
    ax_r.set_ylabel(r"Apparent crossover $\Phi_c$ [$10^{19}$ Mx]")
    ax_r.set_title("(e) Controlled clustering: blending drives upward $\\Phi_c$ shift")
    ax_r.legend(fontsize=7.1, loc="upper left", ncol=2, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_mdi_hmi_synthetic_maps.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: HMI-Consistent Attribution Phase Diagram (Points 2 & 3)
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7))

    # Panel (a): Raw monthly SILSO (exact apples-to-apples cadence with Jin+2026 Table 1 monthly ranges)
    g_raw = hmi_g[hmi_g["forcing"] == "raw_monthly"]
    p_c25_rj = g_raw.pivot(index="q", columns="far_ratio", values="c25_ext_rjin_pct")
    p_c24_rj = g_raw.pivot(index="q", columns="far_ratio", values="c24_ext_rjin_pct")
    p_c25_rat = g_raw.pivot(index="q", columns="far_ratio", values="c25_ext_rat")
    p_c24_rat = g_raw.pivot(index="q", columns="far_ratio", values="c24_ext_rat")
    Xr, Yr = np.meshgrid(p_c25_rj.columns.to_numpy(), p_c25_rj.index.to_numpy())

    im1 = ax1.contourf(Xr, Yr, p_c25_rj.to_numpy(), levels=np.linspace(12, 64, 14), cmap="YlOrRd", extend="both")
    ax1.contour(Xr, Yr, p_c25_rj.to_numpy(), levels=[30.77], colors=["k"], linewidths=2.2)
    ax1.contour(Xr, Yr, p_c24_rj.to_numpy(), levels=[25.93], colors=["#1f78b4"], linewidths=2.0, linestyles="--")
    ax1.contour(Xr, Yr, p_c25_rj.to_numpy(), levels=[42.86], colors=["#444444"], linewidths=1.3, linestyles=":")
    cs_r24 = ax1.contour(Xr, Yr, p_c24_rat.to_numpy(), levels=[2.40], colors=["#00e5ff"], linewidths=2.0)
    cs_r25 = ax1.contour(Xr, Yr, p_c25_rat.to_numpy(), levels=[2.91], colors=["#00ff88"], linewidths=2.0, linestyles="-.")
    ax1.annotate("C24 2.40× &\nC25 2.91×", xy=(0.86, 0.52), xytext=(0.43, 0.61),
                 arrowprops=dict(arrowstyle="->", color="white", lw=1.2), fontsize=7.2,
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.90))
    ax1.scatter([0.875, 0.80], [0.121, 0.219], c=["#00ff88", "#00e5ff"], edgecolors="k", s=58, zorder=6)
    ax1.annotate(r"C24 (0.80, $q=0.22$)", xy=(0.80, 0.219), xytext=(1.10, 0.26),
                 arrowprops=dict(arrowstyle="->", color="k", lw=1.0), fontsize=7.2,
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.88))
    ax1.annotate(r"C25 (0.875, $q=0.12$)", xy=(0.875, 0.121), xytext=(1.22, 0.11),
                 arrowprops=dict(arrowstyle="->", color="k", lw=1.0), fontsize=7.2,
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.88))
    ax1.plot([], [], color="k", lw=2.2, label=r"C25 $r_{\rm Jin}=30.8\%$ ($d_{\min}=-23.5\%$)")
    ax1.plot([], [], color="#1f78b4", ls="--", lw=2.0, label=r"C24 $r_{\rm Jin}=25.9\%$ ($d_{\min}=-20.6\%$)")
    ax1.plot([], [], color="#444444", ls=":", lw=1.4, label=r"Old $d_{\min}=-30\%$ ($\equiv r_{\rm Jin}=42.9\%$)")
    ax1.plot([], [], color="#009eb3", lw=2.0, label=r"HMI Table 1: C24 $2.40\times$ (solid)")
    ax1.plot([], [], color="#009e55", ls="-.", lw=2.0, label=r"HMI Table 1: C25 $2.91\times$ (dash-dot)")
    fig.colorbar(im1, ax=ax1, label=r"C25 extreme-month $r_{\rm Jin}=(\min-\max)/\max$ [%]")
    ax1.set_xlabel(r"AR dispersal / SSD source ratio $F_{\rm AR}/F_{\rm SSD}$")
    ax1.set_ylabel(r"Dynamical SSD quenching $q$")
    ax1.set_title("(a) Raw monthly SILSO vs HMI Table 1 & Sec. 5 (C24/C25)")
    ax1.legend(fontsize=6.7, loc="upper right", framealpha=0.93, facecolor="white")

    # Panel (b): 13-mo smoothed SILSO (full 371-mo 15%-quantile + C24/C25 extreme-month ratio contours)
    g_sm = hmi_g[hmi_g["forcing"] == "smoothed_13mo"]
    p_f_rj = g_sm.pivot(index="q", columns="far_ratio", values="full_q_rjin_pct")
    p_s24_rat = g_sm.pivot(index="q", columns="far_ratio", values="c24_ext_rat")
    p_s25_rat = g_sm.pivot(index="q", columns="far_ratio", values="c25_ext_rat")
    Xs, Ys = np.meshgrid(p_f_rj.columns.to_numpy(), p_f_rj.index.to_numpy())

    im2 = ax2.contourf(Xs, Ys, p_f_rj.to_numpy(), levels=np.linspace(10, 62, 14), cmap="YlOrRd", extend="both")
    ax2.contour(Xs, Ys, p_f_rj.to_numpy(), levels=[30.0], colors=["k"], linewidths=2.2)
    ax2.contour(Xs, Ys, p_f_rj.to_numpy(), levels=[25.93], colors=["#1f78b4"], linewidths=1.8, linestyles="--")
    ax2.contour(Xs, Ys, p_f_rj.to_numpy(), levels=[42.86], colors=["#444444"], linewidths=1.3, linestyles=":")
    cs_sr24 = ax2.contour(Xs, Ys, p_s24_rat.to_numpy(), levels=[2.40], colors=["#00e5ff"], linewidths=2.0)
    cs_sr25 = ax2.contour(Xs, Ys, p_s25_rat.to_numpy(), levels=[2.91], colors=["#00ff88"], linewidths=2.0, linestyles="-.")
    ax2.clabel(cs_sr24, fmt="C24 2.40×", fontsize=7.4, inline=True, manual=[(1.15, 0.44)])
    ax2.clabel(cs_sr25, fmt="C25 2.91×", fontsize=7.4, inline=True, manual=[(1.28, 0.28)])
    ax2.scatter([0.875, 1.20], [0.293, 0.173], c=["#00ff88", "#ffdd00"], edgecolors="k", s=58, zorder=6)
    ax2.annotate(r"base (0.875, $q=0.29$)", xy=(0.875, 0.293), xytext=(0.43, 0.10),
                 arrowprops=dict(arrowstyle="->", color="k", lw=1.0), fontsize=7.2,
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.88))
    ax2.annotate(r"HMI-ext (1.20, $q=0.17$)", xy=(1.20, 0.173), xytext=(1.50, 0.25),
                 arrowprops=dict(arrowstyle="->", color="k", lw=1.0), fontsize=7.2,
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.88))
    ax2.plot([], [], color="k", lw=2.2, label=r"Target $r_{\rm Jin}=30.0\%$ ($d_{\min}=-23.1\%$)")
    ax2.plot([], [], color="#1f78b4", ls="--", lw=1.8, label=r"C24 $r_{\rm Jin}=25.9\%$ ($d_{\min}=-20.6\%$)")
    ax2.plot([], [], color="#444444", ls=":", lw=1.4, label=r"Old $d_{\min}=-30\%$ ($\equiv r_{\rm Jin}=42.9\%$)")
    ax2.plot([], [], color="#009eb3", lw=2.0, label=r"Smoothed C24 $2.40\times$ (solid)")
    ax2.plot([], [], color="#009e55", ls="-.", lw=2.0, label=r"Smoothed C25 $2.91\times$ (dash-dot)")
    fig.colorbar(im2, ax=ax2, label=r"Full 371-mo 15%-quantile $r_{\rm Jin}$ [%]")
    ax2.set_xlabel(r"AR dispersal / SSD source ratio $F_{\rm AR}/F_{\rm SSD}$")
    ax2.set_ylabel(r"Dynamical SSD quenching $q$")
    ax2.set_title("(b) 13-mo smoothed SILSO: corrected target lowers $q$ by ~2×")
    ax2.legend(fontsize=6.7, loc="upper right", framealpha=0.93, facecolor="white")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_quenching_vs_cancellation.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 5: Exact analytical Jacobian decomposition
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.4))
    p_lin = an_lin["phi_Mx"].to_numpy()
    ok = (p_lin >= 2e17) & (p_lin <= 1e21)
    ax1.plot(p_lin[ok], an_lin["rel_lin_ar_q0"].to_numpy()[ok], color="#1b9e77", lw=2.2,
             label=r"$q=0$, $K_c/K=1$ ($\Phi_c^{\rm lin}=7.62\times10^{18}$ Mx)")
    ax1.plot(p_lin[ok], an_lin["rel_lin_ar_can0"].to_numpy()[ok], color="#7570b3", lw=2.0, ls="--",
             label=r"$q=0$, $K_c/K=0$ (merge-only; min $-0.51$)")
    ax1.plot(p_lin[ok], -an_lin["rel_lin_ssd"].to_numpy()[ok], color="#d95f02", lw=1.8, ls=":",
             label=r"Pure SSD quenching ($-v_{\rm SSD}/n_0$)")
    ax1.axhline(0, color="k", lw=0.9)
    ax1.set_xscale("log"); ax1.set_xlim(2e17, 3e20); ax1.set_ylim(-1.6, 2.5)
    ax1.set_xlabel(r"Element unsigned flux $\Phi$ [Mx]")
    ax1.set_ylabel(r"Normalized linear response $\delta n / (n_0\,\delta\mathrm{act})$")
    ax1.set_title("(a) Exact steady-state linear response ($-J^{-1}$)")
    ax1.legend(fontsize=7.3, loc="upper left", framealpha=0.92)

    ok2 = (p_lin >= 2e17) & (p_lin <= 1.5e19)
    ax2.plot(p_lin[ok2], an_lin["cancel_scav_from_hi"].to_numpy()[ok2], color="#e41a1c", lw=2.1, label="Cancellation scavenging")
    ax2.plot(p_lin[ok2], an_lin["merge_scav_from_hi"].to_numpy()[ok2], color="#7570b3", lw=2.0, ls="--", label="Same-polarity merge sweep-up")
    ax2.plot(p_lin[ok2], an_lin["frag_feed_from_hi"].to_numpy()[ok2], color="#377eb8", lw=2.0, label="Fragmentation supply from $>\\Phi_c$")
    ax2.plot(p_lin[ok2], an_lin["cancel_res_feed_from_hi"].to_numpy()[ok2], color="#ff7f00", lw=1.6, ls="-.", label="Cancellation residual feed")
    ax2.axhline(0, color="k", lw=0.9)
    ax2.set_xscale("log"); ax2.set_xlim(2e17, 1.5e19)
    ax2.set_xlabel(r"Element unsigned flux $\Phi$ [Mx]")
    ax2.set_ylabel(r"Rate perturbation from $\Phi\geq\Phi_c$ debris [day$^{-1}$]")
    ax2.set_title(r"(b) Scavenging beats fragmentation supply below $\Phi_c$")
    ax2.legend(fontsize=7.3, loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_analytical_decomposition.png"))
    plt.close(fig)
    print("Generated all 5 PC-008978 figures successfully.")


if __name__ == "__main__":
    main()
