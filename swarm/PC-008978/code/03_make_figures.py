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

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
DATA_DIR = os.path.join(ROOT, "submission/PC-008978/data")
FIG_DIR = os.path.join(ROOT, "submission/PC-008978/figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({"font.size": 9.3, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})


def main():
    sm = np.load(os.path.join(DATA_DIR, "smoluchowski_profiles.npz"))
    pl = np.load(os.path.join(DATA_DIR, "powerlaw_ar_profile.npz"))
    grid = pd.read_csv(os.path.join(DATA_DIR, "smoluchowski_2d_grid.csv"))
    sens = pd.read_csv(os.path.join(DATA_DIR, "smoluchowski_sensitivity_q0.csv"))
    sg_prof = pd.read_csv(os.path.join(DATA_DIR, "sg2d_profiles.csv"))
    smaps = np.load(os.path.join(DATA_DIR, "sg2d_sample_maps.npz"))
    res_t = pd.read_csv(os.path.join(DATA_DIR, "resolution_shift_test.csv"))
    an_lin = pd.read_csv(os.path.join(DATA_DIR, "analytical_linear_response.csv"))

    phi = sm["phi"]
    dlog = float(sm["dlog"])
    yr = sm["dec_yr"]
    acts = sm["acts"]

    # Fig 1: SILSO Cycles 23-25 driving total QS flux & weak vs strong population modulation
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.0, 6.5))
    ax1.fill_between(yr, 0, acts * 180.0, color="gray", alpha=0.22, label="SILSO 13-mo SSN (V2.0)")
    ax1.set_ylabel("Smoothed SSN $R_z$")
    ax1.set_xlabel("Year")
    ax1.set_title("(a) Coupled Smoluchowski PDE: quiet-Sun total unsigned flux (Cycles 23–25)")
    ax1_r = ax1.twinx()
    ax1_r.plot(yr, sm["tot_flux_q0"] / 1e23, color="#1b9e77", lw=2.0, label="Pure surface ($q=0$)")
    ax1_r.plot(yr, sm["tot_flux_q3"] / 1e23, color="#d95f02", lw=1.8, ls="--", label="With quenching ($q=0.30$)")
    ax1_r.axhspan(0.94, 1.44, color="#377eb8", alpha=0.10, label=r"Jin+2011 C23 [0.94, 1.44]$\times10^{23}$ Mx")
    ax1_r.set_ylabel(r"Total QS flux [$10^{23}$ Mx]")
    ax1_r.set_ylim(0.55, 2.35)
    l1, lb1 = ax1.get_legend_handles_labels(); l2, lb2 = ax1_r.get_legend_handles_labels()
    ax1_r.legend(l1 + l2, lb1 + lb2, fontsize=7.6, loc="upper left", ncol=2, framealpha=0.92)

    ax2.plot(phi, sm["corr_q0"], color="#1b9e77", lw=2.2, label=r"Pure surface ($q=0$, $\Phi_c=9.92\times10^{18}$ Mx)")
    ax2.plot(phi, sm["corr_q3"], color="#d95f02", lw=2.0, ls="--", label=r"With quenching ($q=0.30$, $\Phi_c=1.01\times10^{19}$ Mx)")
    ax2.axhline(0, color="k", ls=":", lw=1.1)
    ax2.axvline(1.1e19, color="#377eb8", ls="--", lw=1.2, label=r"HMI $\Phi_c \approx 1.1\times10^{19}$ Mx (Jin+2026)")
    ax2.axvline(3.2e19, color="#e41a1c", ls="-.", lw=1.2, label=r"MDI $\Phi_c \approx 3.2\times10^{19}$ Mx (Jin+2011)")
    ax2.set_xscale("log"); ax2.set_xlim(2e17, 2e21); ax2.set_ylim(-1.08, 1.08)
    ax2.set_xlabel(r"Element unsigned magnetic flux $\Phi$ [Mx]")
    ax2.set_ylabel(r"Cycle correlation $r(\Phi, R_z)$")
    ax2.set_title("(b) Flux-dependent phase reversal from a constant local SSD source")
    ax2.legend(fontsize=7.6, loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_cycle23_25_and_phase.png"))
    plt.close(fig)

    # Fig 2: Solar-min vs Solar-max flux PDF (Gauss AR vs Power-Law AR) & pure q=0 ablation
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5))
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

    ss = sens[sens["tag"].isin(["base_q0", "can_ratio=0.0", "can_ratio=0.3", "can_ratio=2.0",
                                "kernel_p=0.0", "kernel_p=1.0", "nu_f0=0.15", "nu_f0=0.80",
                                "gamma_f=0.10", "gamma_f=0.60", "mu_ar=19.6", "mu_ar=20.6"])].copy()
    y = np.arange(len(ss))
    cols = ["#1b9e77" if t == "base_q0" else ("#7570b3" if t == "can_ratio=0.0" else "#d95f02") for t in ss["tag"]]
    ax2.barh(y, ss["anti_chg_pct"], color=cols, alpha=0.88)
    ax2.axvline(-30.0, color="k", ls="--", lw=1.2, label=r"Observed $\approx-30\%$ (Jin+2026)")
    ax2.axvline(0.0, color="gray", lw=0.9)
    ax2.set_yticks(y); ax2.set_yticklabels(ss["tag"], fontsize=7.9)
    ax2.set_xlim(-34, 2)
    ax2.set_xlabel("Antiphase flux change at solar max [%]")
    ax2.set_title("(b) Pure $q=0$ parameter & mechanism ablation")
    ax2.legend(fontsize=7.6, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_dpl_and_ablation.png"))
    plt.close(fig)

    # Fig 3: 2D synthetic magnetograms + sparse sg2d curve + clustered resolution-shift test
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
    ax_p.axhline(-30, color="gray", ls="--", lw=1.0, alpha=0.65)
    ax_p.axvline(1.1e19, color="#1b9e77", ls="--", lw=1.0, alpha=0.6)
    ax_p.axvline(3.2e19, color="#e41a1c", ls="--", lw=1.0, alpha=0.6)
    ax_p.set_xscale("log"); ax_p.set_xlim(5e17, 1.8e20); ax_p.set_ylim(-65, 220)
    ax_p.set_xlabel(r"Detected feature flux $\Phi$ [Mx]")
    ax_p.set_ylabel(r"Solar-max change $\Delta\Phi/\Phi_{\min}$ [%]")
    ax_p.set_title("(d) Sparse 2D sim ($q=0$, ~143 elem.): no upward MDI shift")
    ax_p.legend(fontsize=7.3, loc="upper left", framealpha=0.92)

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

    # Fig 4: 2D Attribution Phase Diagram (q vs F_AR/F_SSD) — quenching vs cancellation degeneracy!
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4))
    piv_anti = grid.pivot(index="q", columns="far_ratio", values="anti_chg_pct")
    piv_tot = grid.pivot(index="q", columns="far_ratio", values="tot_max_1e23") / grid.pivot(index="q", columns="far_ratio", values="tot_min_1e23")
    X, Y = np.meshgrid(piv_anti.columns.to_numpy(), piv_anti.index.to_numpy())
    im1 = ax1.contourf(X, Y, piv_anti.to_numpy(), levels=np.linspace(-48, -8, 17), cmap="RdYlBu")
    cs1 = ax1.contour(X, Y, piv_anti.to_numpy(), levels=[-30.0], colors=["k"], linewidths=2.2)
    ax1.clabel(cs1, fmt="−30%%", fontsize=8.5)
    fig.colorbar(im1, ax=ax1, label="Antiphase flux change [%]")
    ax1.set_xlabel(r"AR dispersal / SSD source ratio $F_{\rm AR}/F_{\rm SSD}$")
    ax1.set_ylabel(r"Dynamical SSD quenching $q$")
    ax1.set_title("(a) Antiphase weak-flux reduction (target: −30%)")

    im2 = ax2.contourf(X, Y, piv_tot.to_numpy(), levels=np.linspace(1.5, 3.7, 23), cmap="viridis")
    cs2 = ax2.contour(X, Y, piv_tot.to_numpy(), levels=[1.65, 2.0, 2.5], colors=["white"], linewidths=1.7)
    ax2.clabel(cs2, fmt="%.2f×", fontsize=7.8)
    cs1b = ax2.contour(X, Y, piv_anti.to_numpy(), levels=[-30.0], colors=["red"], linewidths=2.2, linestyles="--")
    ax2.plot([], [], color="red", ls="--", lw=2.2, label=r"$\Delta F_{\rm anti}=-30\%$ (Jin+2026)")
    ax2.plot([], [], color="white", lw=1.7, label=r"$F_{\max}/F_{\min}$ contours (C23 obs: $1.53\times$)")
    fig.colorbar(im2, ax=ax2, label=r"Total QS flux ratio $F_{\max}/F_{\min}$")
    ax2.set_xlabel(r"AR dispersal / SSD source ratio $F_{\rm AR}/F_{\rm SSD}$")
    ax2.set_ylabel(r"Dynamical SSD quenching $q$")
    ax2.set_title(r"(b) Joint constraint breaks $(q, F_{\rm AR})$ degeneracy")
    ax2.legend(fontsize=7.3, loc="upper right", framealpha=0.88, facecolor="#222222", labelcolor="white")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_quenching_vs_cancellation.png"))
    plt.close(fig)

    # Fig 5: Exact analytical Jacobian decomposition (merge vs cancel vs frag vs quenching)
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
