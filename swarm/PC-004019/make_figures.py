#!/usr/bin/env python3
"""
Generate publication-quality summary figures for PC-004019 from pc004019_results.json.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def make_all_figures():
    d = json.load(open(os.path.join(RES_DIR, "pc004019_results.json")))

    # --- Figure 1: 5-Tier Observable Ablation + Held-Out FLIMFLAM DR1 & FRB 20220610A ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8))

    # Left panel: Cumulative 5-tier ablation (Delta LOO-ELPD_DM & CRPS_DM on N=133 and multi-obs 64)
    abl = d["module2_ablation"]
    keys = ["T0_dm_z", "T1_dm_z_fg", "T2_dm_z_fg_ba", "T3_dm_z_fg_ba_rm", "T4_full"]
    labels = ["T0\nDM+$z$\n(2-comp)", "T1\n+Gfinder", "T2\n+$b/a$", "T3\n+RM", "T4\n+$\\tau$ (Full)"]
    x = np.arange(len(keys))
    d_elpd = [abl[k]["delta_elpd_vs_T0_all"] for k in keys]
    d_se = [abl[k]["delta_elpd_se_all"] for k in keys]
    w68_m = [abl[k]["subset_multi64"]["med_w68_dmh"] for k in keys]
    crps_m = [abl[k]["subset_multi64"]["crps_dm"] for k in keys]

    ax1b = ax1.twinx()
    bars = ax1.bar(x - 0.16, d_elpd, width=0.32, yerr=d_se, capsize=3.5, color="steelblue", alpha=0.88,
                   label="$\\Delta\\mathrm{ELPD}_{\\rm LOO,DM}$ vs 2-comp T0 (all 133)")
    ln1 = ax1b.plot(x + 0.16, w68_m, "ro-", lw=2.2, ms=6.5, label="Median 68% width $\\mathrm{DM}_{\\rm host}$ (multi-obs 64)")
    ln2 = ax1b.plot(x + 0.16, crps_m, "s--", color="darkorange", lw=1.8, ms=5.5, label="$\\mathrm{CRPS}_{\\rm DM}$ (multi-obs 64)")

    ax1.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.5)
    ax1.set_ylabel("$\\Delta\\mathrm{ELPD}_{\\rm LOO,DM}$ vs 2-comp T0 (Higher = Better)", color="steelblue")
    ax1.set_ylim(-3.2, 13.8)
    ax1b.set_ylabel("DM Width / CRPS [$\\mathrm{pc\\,cm^{-3}}$]", color="crimson")
    ax1b.set_ylim(58, 198)
    ax1.set_title("5-Tier Observable Ablation (Matched 2-Comp Baseline)")
    ax1.grid(True, axis="y", alpha=0.25)
    # Combined legend
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, fontsize=7.2, loc="upper left", framealpha=0.93)

    # Right panel: Held-out FLIMFLAM DR1 8 FRBs — blind T4 predicted DM_host vs T0 and FLIMFLAM+spec
    ff = d["module4_holdout_flimflam_and_220610A"]["flimflam_sightlines"]
    y_pos = np.arange(len(ff))
    fnames = [r["frb_id"].replace("FRB", "") for r in ff]
    t0_med = [r["T0_dm_z"]["dm_host"]["q50"] for r in ff]
    t0_lo = [r["T0_dm_z"]["dm_host"]["q50"] - r["T0_dm_z"]["dm_host"]["q16"] for r in ff]
    t0_hi = [r["T0_dm_z"]["dm_host"]["q84"] - r["T0_dm_z"]["dm_host"]["q50"] for r in ff]
    bl_med = [r["T4_blind"]["dm_host"]["q50"] for r in ff]
    bl_lo = [r["T4_blind"]["dm_host"]["q50"] - r["T4_blind"]["dm_host"]["q16"] for r in ff]
    bl_hi = [r["T4_blind"]["dm_host"]["q84"] - r["T4_blind"]["dm_host"]["q50"] for r in ff]
    sp_med = [r["T4_plus_flimflam"]["dm_host"]["q50"] for r in ff]
    sp_lo = [r["T4_plus_flimflam"]["dm_host"]["q50"] - r["T4_plus_flimflam"]["dm_host"]["q16"] for r in ff]
    sp_hi = [r["T4_plus_flimflam"]["dm_host"]["q84"] - r["T4_plus_flimflam"]["dm_host"]["q50"] for r in ff]
    ref_h = [r["ref_flimflam"]["dm_host_implied"] for r in ff]

    ax2.errorbar(t0_med, y_pos + 0.24, xerr=[t0_lo, t0_hi], fmt="o", color="gray", alpha=0.65, ms=4.5, capsize=2.5, label="T0 DM+$z$ (2-comp, 68% CI)")
    ax2.errorbar(bl_med, y_pos, xerr=[bl_lo, bl_hi], fmt="s", color="crimson", ms=5.5, capsize=3.0, label="T4 Blind (no FLIMFLAM spec.)")
    ax2.errorbar(sp_med, y_pos - 0.24, xerr=[sp_lo, sp_hi], fmt="^", color="C0", ms=5.5, capsize=2.5, label="T4 + FLIMFLAM spec.")
    ax2.scatter(ref_h, y_pos, marker="*", s=75, color="black", zorder=5, label="FLIMFLAM DR1 residual ref.")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(fnames, fontsize=8.5)
    ax2.set_xlabel("Rest-Frame $\\mathrm{DM}_{\\rm host+src}$ [$\\mathrm{pc\\,cm^{-3}}$]")
    ax2.set_title("Held-Out FLIMFLAM DR1 (Trained on 125 Non-FF FRBs)")
    ax2.set_xlim(0, max(max(bl_med) + max(bl_hi), max(ref_h)) * 1.15)
    ax2.grid(True, axis="x", alpha=0.25)
    ax2.legend(fontsize=7.3, loc="lower right", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_ablation_and_flimflam.png"), dpi=160)
    plt.close(fig)

    # --- Figure 2: SBC Empirical Coverage & Redshift Identifiability Phase Map ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.6))

    # Left panel: SBC Empirical 68% & 90% coverage across well-specified, selection, and heavy-tail mocks
    m5 = d["module5_sbc_and_identifiability"]
    scenarios = [
        ("Well-Spec.\n(N=400)", m5["sbc_well_specified_N400"]),
        ("High-$\\tau$ Sel.\n(Uncorr.)", m5["sbc_tau_sel15_uncorrected"]),
        ("High-$\\tau$ Sel.\n(Corrected)", m5["sbc_tau_sel15_corrected"]),
        ("Heavy-Tail\nHost ($t_4$)", m5["sbc_misspecified_heavy_t4"]),
    ]
    xs = np.arange(len(scenarios))
    w = 0.24
    for j, (comp, col, lbl) in enumerate([("dm_host", "crimson", "$\\mathrm{DM}_{\\rm host+src}$"),
                                          ("dm_fg", "darkorange", "$\\mathrm{DM}_{\\rm fg,halo}$"),
                                          ("dm_igm", "C0", "$\\mathrm{DM}_{\\rm IGM}$")]):
        c68 = [sc[1][comp]["cov68"] for sc in scenarios]
        e68 = [sc[1][comp]["cov68_se"] for sc in scenarios]
        c90 = [sc[1][comp]["cov90"] for sc in scenarios]
        ax1.bar(xs + (j - 1) * w, c68, width=w, yerr=e68, capsize=2.5, color=col, alpha=0.85, label=f"{lbl} (68% CI)")
        ax1.scatter(xs + (j - 1) * w, c90, marker="D", s=32, color=col, edgecolor="k", lw=0.6, zorder=5)
    ax1.axhline(0.68, color="k", ls="--", lw=1.2, label="Nominal 68% / 90% (diamonds)")
    ax1.axhline(0.90, color="k", ls=":", lw=1.2)
    ax1.set_xticks(xs)
    ax1.set_xticklabels([s[0] for s in scenarios], fontsize=8.5)
    ax1.set_ylim(0.40, 1.02)
    ax1.set_ylabel("Empirical Coverage Probability")
    ax1.set_title("Simulation-Based Calibration (SBC): 68% & 90% Coverage")
    ax1.grid(True, axis="y", alpha=0.25)
    ax1.legend(fontsize=7.3, loc="lower left", ncol=2, framealpha=0.92)

    # Right panel: Identifiability phase map — fractional variance reduction & 68% width vs redshift z
    pm = m5["identifiability_phase_map"]
    zs = [r["z"] for r in pm["Full_real_scat"]]
    for rkey, col, ls, mk, lbl in [
        ("FG_plus_ba",      "C0",         "--", "s", "FG + Host $b/a$ only"),
        ("Full_real_scat",  "crimson",    "-",  "o", "Full Joint (real $\\sigma_{\\rm RM},\\sigma_\\tau$)"),
        ("Full_tight_0.5x", "darkgreen",  "-.", "^", "Full Joint ($0.5\\times$ intrinsic scatter)"),
    ]:
        fvr = [100.0 * r["fvr_dm_host"] for r in pm[rkey]]
        ax2.plot(zs, fvr, color=col, ls=ls, marker=mk, lw=2.2, ms=6.0, label=lbl)
    ax2.axhline(50.0, color="gray", ls=":", lw=1.0, label="50% variance reduction threshold")
    ax2.axvline(1.015, color="purple", ls="--", lw=1.1, alpha=0.75, label="FRB 20220610A ($z=1.015$)")
    ax2.set_xlabel("Host Redshift $z$")
    ax2.set_ylabel("Posterior Variance Reduction on $\\mathrm{DM}_{\\rm host+src}$ [%]")
    ax2.set_title("Identifiability Phase Map Across Redshift & Scatter")
    ax2.set_ylim(0, 95)
    ax2.set_xlim(0.0, 1.28)
    ax2.grid(True, alpha=0.25)
    ax2.legend(fontsize=7.6, loc="upper right", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_sbc_and_identifiability.png"), dpi=160)
    plt.close(fig)

    # --- Figure 3: Multi-Grid & Dispersed-Start MCMC Convergence + Mock Hyperparameter Refitting ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7))

    # Left panel: 4 dispersed chains + 4 quadrature grids (MCMC posterior medians & 68% CIs for f_IGM & f_halo)
    m6 = d["module6_convergence"]
    disp = m6["dispersed_starts_fiducial"]
    qrows = [r for r in m6["quadrature_mcmc"] if "mcmc_f_igm" in r]
    ext = m6["mcmc_chain_length"]["extended_4x11000"]

    y_lbls = []
    fi_m, fi_lo, fi_hi = [], [], []
    fh_m, fh_lo, fh_hi = [], [], []
    for pc in disp:
        y_lbls.append(f"Chain {pc['chain']}\n(start {pc['start']['f_igm']:.2f}/{pc['start']['f_halo']:.2f})")
        m_i = pc["medians"]["f_igm"]; c_i = pc["ci68"]["f_igm"]
        m_h = pc["medians"]["f_halo"]; c_h = pc["ci68"]["f_halo"]
        fi_m.append(m_i); fi_lo.append(m_i - c_i[0]); fi_hi.append(c_i[1] - m_i)
        fh_m.append(m_h); fh_lo.append(m_h - c_h[0]); fh_hi.append(c_h[1] - m_h)
    for qr in qrows:
        y_lbls.append(f"Grid: {qr['level']}\n({qr['n_h']},{qr['n_fg']},{qr['n_mw']})")
        mi = qr["mcmc_f_igm"]; mh = qr["mcmc_f_halo"]
        fi_m.append(mi["q50"]); fi_lo.append(mi["q50"] - mi["q16"]); fi_hi.append(mi["q84"] - mi["q50"])
        fh_m.append(mh["q50"]); fh_lo.append(mh["q50"] - mh["q16"]); fh_hi.append(mh["q84"] - mh["q50"])
    y_lbls.append("Extended\n4x11k (s=9090)")
    fi_m.append(ext["f_igm"]); fi_lo.append(ext["f_igm"] - ext["f_igm_ci68"][0]); fi_hi.append(ext["f_igm_ci68"][1] - ext["f_igm"])
    fh_m.append(ext["f_halo"]); fh_lo.append(ext["f_halo"] - ext["f_halo_ci68"][0]); fh_hi.append(ext["f_halo_ci68"][1] - ext["f_halo"])

    yp = np.arange(len(y_lbls))
    ax1.errorbar(fi_m, yp + 0.14, xerr=[fi_lo, fi_hi], fmt="o", color="C0", ms=5.2, capsize=2.8, label="$f_{\\rm IGM}$ (68% CI)")
    ax1.errorbar(fh_m, yp - 0.14, xerr=[fh_lo, fh_hi], fmt="s", color="crimson", ms=5.0, capsize=2.8, label="$f_{\\rm halo}$ (68% CI)")
    ax1.axvline(0.50, color="gray", ls="--", lw=1.0, alpha=0.8, label="Prior bound $f_{\\rm halo} \\leq 0.50$")
    ax1.axhline(3.5, color="k", ls=":", lw=0.8, alpha=0.5)
    ax1.set_yticks(yp)
    ax1.set_yticklabels(y_lbls, fontsize=7.6)
    ax1.set_xlabel("Posterior Cosmic Baryon Fraction")
    ax1.set_title("Dispersed-Start & Multi-Grid MCMC Convergence")
    ax1.set_xlim(0.35, 0.65)
    ax1.grid(True, axis="x", alpha=0.25)
    ax1.legend(fontsize=7.3, loc="upper right", framealpha=0.92)

    # Right panel: Realistic Mock Hyperparameter Refitting (Module 5B: 8 catalog-matched + 2 SpecFG40 mocks)
    m5b = d["module5b_mock_hyperparam_refit"]["individual_mocks"]
    ym = np.arange(len(m5b))
    mlbls = [r["label"].replace("CatMock_", "").replace("_", " ") for r in m5b]
    for idx_m, mr in enumerate(m5b):
        ri = mr["recovered"]["f_igm"]; rh = mr["recovered"]["f_halo"]; rd = mr["recovered"]["f_d_total"]
        ti = mr["true"]["f_igm"]; th = mr["true"]["f_halo"]; td = mr["true"]["f_d_total"]
        ax2.errorbar(ri["q50"], idx_m + 0.16, xerr=[[ri["q50"] - ri["q16"]], [ri["q84"] - ri["q50"]]],
                     fmt="o", color="C0", ms=4.8, capsize=2.5, label="$f_{\\rm IGM}$ refit" if idx_m == 0 else None)
        ax2.scatter([ti], [idx_m + 0.16], marker="*", s=65, color="navy", zorder=5, label="$f_{\\rm IGM}$ true" if idx_m == 0 else None)
        ax2.errorbar(rh["q50"], idx_m - 0.16, xerr=[[rh["q50"] - rh["q16"]], [rh["q84"] - rh["q50"]]],
                     fmt="s", color="crimson", ms=4.5, capsize=2.5, label="$f_{\\rm halo}$ refit" if idx_m == 0 else None)
        ax2.scatter([th], [idx_m - 0.16], marker="*", s=65, color="darkred", zorder=5, label="$f_{\\rm halo}$ true" if idx_m == 0 else None)
        ax2.errorbar(rd["q50"], idx_m, xerr=[[rd["q50"] - rd["q16"]], [rd["q84"] - rd["q50"]]],
                     fmt="^", color="seagreen", ms=4.5, capsize=2.0, alpha=0.85, label="$f_d = f_{\\rm IGM}+f_{\\rm halo}$" if idx_m == 0 else None)
        ax2.scatter([td], [idx_m], marker="x", s=38, color="darkgreen", zorder=5)
    ax2.axhline(3.5, color="k", ls=":", lw=0.8, alpha=0.5)
    ax2.axhline(7.5, color="k", ls="--", lw=1.0, alpha=0.6)
    ax2.set_yticks(ym)
    ax2.set_yticklabels(mlbls, fontsize=7.8)
    ax2.set_xlabel("Cosmic Baryon Fraction (Refit 68% CI vs. Truth ★)")
    ax2.set_title("Hyperparameter Refitting on Realistic Mocks ($N=133$)")
    ax2.set_xlim(0.0, 1.02)
    ax2.set_ylim(-0.7, len(m5b) + 1.2)
    ax2.grid(True, axis="x", alpha=0.25)
    ax2.legend(fontsize=7.0, loc="upper left", ncol=3, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_convergence_and_mock_refit.png"), dpi=160)
    plt.close(fig)
    print(f"Saved figures to {FIG_DIR}")


if __name__ == "__main__":
    make_all_figures()
