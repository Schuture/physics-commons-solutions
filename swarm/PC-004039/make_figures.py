"""Generate publication-grade figures for PC-004039."""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def load_all():
    with open(os.path.join(HERE, "bifrost_data.json")) as f:
        bd = json.load(f)
    with open(os.path.join(HERE, "results.json")) as f:
        res = json.load(f)
    return bd, res


def make_fig1(bd, res):
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))

    # (a) Fig. B1 exact 60 points + MC ensemble + cliff vs uniform + steady-state
    ax = axes[0]
    b1 = bd["fig_b1"]
    xs_all, ys_all = [], []
    for fk, ms in b1["f_wind_groups"].items():
        fv = float(fk)
        xs_all.extend([fv] * len(ms))
        ys_all.extend(ms)
    ax.scatter(xs_all, ys_all, marker="x", s=22, color="0.25", alpha=0.65, linewidths=0.9,
               label="BIFROST App. B (60 runs)")
    s2 = res["stage2_fwind_anomaly"]
    fv = np.array(s2["f_vals"])
    ax.plot(fv, s2["bifrost_obs_mean"], "ko-", lw=1.6, ms=4.5,
            label=f"BIFROST mean ({s2['bifrost_ols_mean'][0]:.3f})")
    mc = s2["mc_cliff"]
    mc_d = s2["mc_spitzer_delayed"]
    mc_p3 = s2["mc_phase3_bh"]
    ab_map = {r["step"]: r["slope"] for r in s2["ablation_rows"]}
    s_a5_exact = float(np.polyfit(np.log10(fv), np.log10(mc["mean"]), 1)[0])
    s_a9_exact = float(np.polyfit(np.log10(fv), np.log10(mc_p3["mean"]), 1)[0])
    ax.fill_between(fv, mc["p05"], mc["p95"], color="#1f77b4", alpha=0.12, label="Cal. 2-phase MC A5 (5–95%)")
    ax.plot(fv, mc["mean"], color="#1f77b4", lw=1.9, ls="-",
            label=f"Cal. 2-phase MC A5 ({s_a5_exact:.3f})")
    ax.plot(fv, s2["curves"]["A4_cliff_ODE"], color="#ff7f0e", lw=1.6, ls=":",
            label=f"Cal. 2-phase ODE A4 ({ab_map['A4_plus_600Msun_cliff_ODE']:.3f})")
    ax.plot(fv, mc_d["mean"], color="#2ca02c", lw=1.5, ls="-.",
            label=f"Cal. Spitzer-del. MC A8 ({ab_map['A8_cal_spitzer_delayed_MC_mean']:.3f})")
    ax.fill_between(fv, mc_p3["p05"], mc_p3["p95"], color="#9467bd", alpha=0.14)
    ax.plot(fv, mc_p3["mean"], color="#7b3294", lw=2.0, ls="-",
            label=f"Cal. 3-phase BH 7.5 Myr A9 ({s_a9_exact:.3f})")
    ax.plot(fv, s2["mc_uniform"]["mean"], color="#d62728", lw=1.5, ls="--",
            label=f"MC uniform A6 ({ab_map['A6_full_MC_uniform_mean']:.3f})")
    m_f1 = s2["bifrost_obs_mean"][3]
    ax.plot(fv, m_f1 * fv ** (-1.0 / 2.1), color="0.45", lw=1.1, ls=":",
            label="Steady-state ($-1/2.1 = -0.476$)")
    ax.axhline(600.0, color="0.55", lw=0.9, ls="--", alpha=0.75, label=r"$600\,M_\odot$ boost cliff")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Wind boost factor $f_{\rm wind}$ (for $m>600\,M_\odot$)")
    ax.set_ylabel(r"Final IMBH mass $M_\bullet$ [$M_\odot$]")
    ax.set_title(r"(a) I3D5Z5 ($Z=0.1\,Z_\odot$): $M_\bullet$ vs $f_{\rm wind}$")
    ax.set_ylim(280, 2600)
    ax.set_xlim(0.1, 10.0)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.4)
    ax.grid(True, which="both", alpha=0.2)

    # (b) Factorial slope decomposition bar chart (calibrated models only)
    ax = axes[1]
    ab = {r["step"]: r["slope"] for r in s2["ablation_rows"]}
    labels = [
        "BIFROST Fig. B1\nmean (obs)",
        "BIFROST Fig. B1\nmax (obs)",
        "A0: Steady state\n($C=0$)",
        "A3: 2-phase+ejecta\n(uniform boost)",
        "A4: 2-phase+$600M_\\odot$\ncliff (ODE)",
        "A6: 2-phase MC\nuniform (mean)",
        "A5: 2-phase MC\ncliff (mean)",
        "A8: Cal. Spitzer-del.\nMC cliff (mean)",
        "A9: Cal. 3-phase BH\n7.5 Myr (ODE)",
        "A9: Cal. 3-phase BH\n7.5 Myr MC (mean)",
        "A7: HD9Z1 pred\n(no cliff hit)",
        "A7: HD9Z2 pred\n(no cliff hit)",
        "Fig. 5 $Z$=0.1→1\n(obs vs $Z^{0.74}$)",
    ]
    vals = [
        s2["bifrost_ols_mean"][0],
        s2["bifrost_ols_max"][0],
        ab["A0_steady_state_const_C0"],
        ab["A3_plus_ejecta_C03_uniform"],
        ab["A4_plus_600Msun_cliff_ODE"],
        ab["A6_full_MC_uniform_mean"],
        s_a5_exact,
        ab["A8_cal_spitzer_delayed_MC_mean"],
        ab["A9_cal_phase3_BH_7p5Myr_ODE"],
        s_a9_exact,
        ab["A7_HD9Z1_prediction_600cliff"],
        ab["A7_HD9Z2_prediction_600cliff"],
        res["stage1_calibration"]["high_Z_effective_wind_slope_I3D5"]["bifrost_fig5_slope_vs_Z074"],
    ]
    cols = ["k", "0.35", "#9467bd", "#d62728", "#ff7f0e", "#e377c2", "#1f77b4", "#2ca02c", "#7b3294", "#c2a5cf", "#8c564b", "#a6761d", "#bcbd22"]
    y_pos = np.arange(len(labels))
    ax.barh(y_pos, vals, color=cols, alpha=0.88, edgecolor="none", height=0.70)
    ax.axvline(s2["bifrost_ols_mean"][0], color="k", ls="--", lw=1.0, alpha=0.7)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.0)
    ax.invert_yaxis()
    ax.set_xlabel(r"Effective power-law slope $d\log_{10} M_\bullet / d\log_{10} W$")
    ax.set_title("(b) Calibrated decomposition of $-0.12$ slope")
    for yp, v in zip(y_pos, vals):
        ax.text(v - 0.012, yp, f"{v:.3f}",
                va="center", ha="right", color="black", fontsize=6.7, fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.72, pad=0.4))
    ax.set_xlim(-0.74, 0.03)
    ax.grid(axis="x", alpha=0.25)

    # (c) Leave-one-metallicity-out validation on Fig. 5 (23 detected points across 3 Sigma_h)
    ax = axes[2]
    df_lo = pd.read_csv(os.path.join(HERE, "lozo_table.csv"))
    c_map = {6.34e4: ("#e69f00", "o", r"$\Sigma_h=6.3\times10^4$"),
             1.366e5: ("#7b3294", "s", r"$\Sigma_h=1.4\times10^5$"),
             2.943e5: ("#008837", "^", r"$\Sigma_h=2.9\times10^5$")}
    df_f5 = pd.read_csv(os.path.join(HERE, "fig5_fit_table.csv"))
    for sh, (col, mk, lbl) in c_map.items():
        s_obs = df_f5[np.isclose(df_f5["Sigma_h"], sh, rtol=1e-2)].sort_values("Z_rel")
        s_lo = df_lo[np.isclose(df_lo["Sigma_h"], sh, rtol=1e-2)].sort_values("Z_heldout")
        ax.plot(s_obs["Z_rel"], s_obs["M_obs"], mk, color=col, ms=5.5, label=f"BIFROST {lbl}")
        ax.plot(s_lo["Z_heldout"], s_lo["M_pred_lozo"], "-", color=col, lw=1.7, alpha=0.85)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Metallicity $Z / Z_\odot$")
    ax.set_ylabel(r"IMBH mass $M_\bullet$ [$M_\odot$]")
    rmse = res["stage1_calibration"]["lozo_rmse_dex"]
    ax.set_title(f"(c) Fig. 5 LOZO CV (RMSE = {rmse:.3f} dex)")
    ax.set_ylim(120, 2300)
    ax.legend(loc="lower left", frameon=True, framealpha=0.9, fontsize=7.2)
    ax.grid(True, which="both", alpha=0.2)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_fwind_anomaly.png"))
    plt.close(fig)


def make_fig2(bd, res):
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))

    # (a) HD9Z1 Fig. C1 (prior Rantala+2026 Z=0.01 Z_sun cap benchmark) vs ODE
    ax = axes[0]
    c1 = bd["fig_c1"]
    for i, curve in enumerate(c1["uncapped"]):
        ts = [p[0] for p in curve]; ms = [p[1] for p in curve]
        ax.plot(ts, ms, color="#1f77b4", alpha=0.45, lw=1.2, label="Rantala+26 Fig. C1 uncapped" if i == 0 else None)
    for i, curve in enumerate(c1["capped"]):
        ts = [p[0] for p in curve]; ms = [p[1] for p in curve]
        ax.plot(ts, ms, color="#e6ab02", alpha=0.55, lw=1.2, label=r"Rantala+26 Fig. C1 cap $1.5\times10^{-4}$" if i == 0 else None)
    ts = res["stage3_windcap_and_reconcile"]["ts_fig2a"]
    ax.plot(ts["t"], ts["uncap_m"], color="#08519c", lw=2.2, ls="-", label="ODE Vink18 uncapped")
    ax.plot(ts["cap_t"], ts["cap_m"], color="#b15928", lw=2.2, ls="-", label=r"ODE cap $1.5\times10^{-4}$")
    ax.plot(ts["gieles_t"], ts["gieles_m"], color="#2ca02c", lw=1.8, ls="--", label=r"Gieles+18 ($f=3$, unscaled)")
    ax.plot(ts["gieles_z_t"], ts["gieles_z_m"], color="#9467bd", lw=1.8, ls=":", label=r"Gieles+18 ($f=3, Z^{0.8}$)")
    ax.set_yscale("log")
    ax.set_xlim(0, 4.0)
    ax.set_ylim(100, 3.5e4)
    ax.set_xlabel("Time $t$ [Myr]")
    ax.set_ylabel(r"Stellar mass $m_\star$ [$M_\odot$]")
    ax.set_title(r"(a) Prior $Z=0.01\,Z_\odot$ benchmark (Rantala+26 Fig. C1)")
    ax.legend(loc="lower right", fontsize=6.5, frameon=True, framealpha=0.9)
    ax.grid(True, which="both", alpha=0.2)

    # (b) Critical wind cap mdot_max,crit(Sigma_h, Z) for 25k SMS runaway
    ax = axes[1]
    df_w = pd.read_csv(os.path.join(HERE, "windcap_grid.csv"))
    df_w = df_w[df_w["Sigma_h"] >= 3.1e4]
    sigs = np.sort(df_w["Sigma_h"].unique())
    zs = np.sort(df_w["Z_rel"].unique())
    piv25 = df_w.pivot(index="Z_rel", columns="Sigma_h", values="mdot_crit_25k").values
    Z_log = np.log10(zs)
    S_log = np.log10(sigs)
    arr = np.where(np.isfinite(piv25) & (piv25 > 0), np.log10(piv25), np.nan)
    im = ax.pcolormesh(S_log, Z_log, arr, shading="auto", cmap="viridis", vmin=-5.0, vmax=-2.0)
    cbar = fig.colorbar(im, ax=ax, pad=0.02)
    cbar.set_label(r"$\log_{10}(\dot{m}_{\rm max,crit,25k}\,[M_\odot\,\mathrm{yr}^{-1}])$")
    arr_fill = np.where(np.isfinite(arr), arr, -9.0)
    cs1 = ax.contour(S_log, Z_log, arr_fill, levels=[np.log10(1.5e-4)], colors=["#ff3333"], linewidths=2.0)
    ax.clabel(cs1, fmt={np.log10(1.5e-4): r"cap $1.5\times10^{-4}$"}, fontsize=7.5)
    piv_unc = df_w.pivot(index="Z_rel", columns="Sigma_h", values="M_uncapped").values
    ax.contour(S_log, Z_log, piv_unc, levels=[7000.0], colors=["white"], linewidths=1.5, linestyles=["--"])
    sh_v = np.log10(res["stage3_windcap_and_reconcile"]["sh_v25_scaled"])
    ax.scatter([sh_v], [np.log10(0.50)], marker="*", s=140, color="#ff3333", edgecolor="k", zorder=10,
               label=r"Vergara+25 ($Z=0.01\approx0.50\,Z_\odot$)")
    ax.scatter([np.log10(3.15e6)], [np.log10(0.01)], marker="D", s=45, color="cyan", edgecolor="k", zorder=10,
               label=r"BIFROST HD9Z1 ($0.01\,Z_\odot$)")
    ax.text(5.55, -1.5, "Supply-limited\n($<2.5\\times10^4\\,M_\\odot$\neven as cap$\\to 0$)",
            ha="center", va="center", fontsize=7.5, color="0.35",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="0.75", alpha=0.9))
    ax.set_xlabel(r"$\log_{10}(\Sigma_h\,[M_\odot\,\mathrm{pc}^{-2}])$")
    ax.set_ylabel(r"$\log_{10}(Z / Z_\odot)$")
    ax.set_title(r"(b) Critical cap for $>2.5\times10^4\,M_\odot$ (extrapolated)")
    ax.legend(loc="lower left", fontsize=6.6, frameon=True, framealpha=0.88)

    # (c) Matched-metallicity Vergara+2025 vs Rantala+2026 bridge
    ax = axes[2]
    df_r = pd.read_csv(os.path.join(HERE, "vergara_rantala_reconciliation.csv"))
    sel = [
        "V1_Vergara_like_Z050_cap_sec_lateR_t467",
        "V2_drop_lateR_to_bifrostZAMS",
        "V3_drop_tlife_467_to_400",
        "V4_drop_cluster_to_HD9_scale",
        "V5_add_primary_ejecta_C03_both",
        "V6_remove_wind_cap_MATCHED_Z050",
        "V6b_remove_wind_cap_GENEC_Z071",
        "V7_BIFROST_HD9Z1_mismatched_Z001_cap",
        "V8_BIFROST_HD9Z1_mismatched_Z001_uncap",
    ]
    sub = df_r.set_index("case").loc[sel]
    short_lbl = [
        "V1: Vergara-like\n($Z=0.50$, cap, $t=4.67$)",
        "V2: → BIFROST $R_{\\rm ZAMS}$",
        "V3: → $t=4.0$ Myr",
        "V4: → HD9 cluster scale",
        "V5: → $C=0.3$ both ejecta",
        "V6: → UNCAP ($Z=0.50$)",
        "V6b: → UNCAP ($Z=0.71$)",
        "V7: HD9Z1 cap ($Z=0.01$)",
        "V8: HD9Z1 uncap ($Z=0.01$)",
    ]
    yp = np.arange(len(sel))
    vals = sub["m_final_base"].values
    bcols = ["#d62728", "#e377c2", "#ff7f0e", "#ffbb78", "#bcbd22", "#1f77b4", "#08519c", "#e6ab02", "#2ca02c"]
    ax.barh(yp, vals, color=bcols, height=0.68, alpha=0.9)
    ax.set_xscale("log")
    ax.set_yticks(yp)
    ax.set_yticklabels(short_lbl, fontsize=7.2)
    ax.invert_yaxis()
    ax.axvline(56997.0, color="k", ls=":", lw=1.0, label="Vergara+25 N-body (57k)")
    ax.set_xlabel(r"Final pre-collapse mass $m_{\rm final}$ [$M_\odot$]")
    ax.set_title("(c) Matched-$Z$ re-evaluation (Vergara+25 vs Rantala+26)")
    ax.set_xlim(200, 1.4e5)
    for y_i, v in zip(yp, vals):
        ax.text(v * 1.07, y_i, f"{v:,.0f}", va="center", ha="left", fontsize=6.8)
    ax.legend(loc="lower right", fontsize=6.8, frameon=True)
    ax.grid(axis="x", which="both", alpha=0.2)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_windcap_bifurcation.png"))
    plt.close(fig)


def make_fig3(res):
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.2))
    df_f = pd.read_csv(os.path.join(HERE, "collapse_fate_grid.csv"))
    df_45 = pd.read_csv(os.path.join(HERE, "im3_45cell_validation.csv"))
    sigs = np.sort(df_f["Sigma_h"].unique())
    zs = np.sort(df_f["Z_rel"].unique())
    S_log, Z_log = np.log10(sigs), np.log10(zs)

    fate_order = ["CC_BH", "PPISN_BH", "PISN_disrupt", "DC_IMBH", "GR_instab_SMS"]
    fate_colors = ["#8da0cb", "#fc8d62", "#e41a1c", "#1b9e77", "#6a3d9a"]
    fate_labels = [
        r"CC BH ($M_{\rm He}<32\,M_\odot$)",
        r"PPISN BH ($32$–$64\,M_\odot$)",
        r"PISN disrupt ($64$–$135\,M_\odot$)",
        r"Direct-collapse IMBH",
        r"GR-instab. SMS (Nagele+23)",
    ]
    cmap = ListedColormap(fate_colors)
    norm = BoundaryNorm(np.arange(-0.5, len(fate_order) + 0.5, 1.0), cmap.N)
    f_to_i = {f: i for i, f in enumerate(fate_order)}

    # Exact Rantala+2026 Eq. (9) Sigma_crit(Z) curve for Z in [0.01, 1.0]
    z_eq9 = np.logspace(-2.0, 0.0, 200)
    lsc_eq9 = np.where(z_eq9 < 0.126, 0.0386 * np.log10(z_eq9) + 4.53, 0.91 * np.log10(z_eq9) + 5.22)

    for ax, col_name, m_col, ttl, show_im3 in [
        (axes[0, 0], "fate_vink18", "m_vink18", "(a) Uncapped Vink18 + Costa+21 WR post-MS", True),
        (axes[0, 1], "fate_cap1p5e4", "m_cap1p5e4", r"(b) LBV-capped ($\dot{m}_{\rm max}=1.5\times10^{-4}$, WR uncapped)", False),
        (axes[1, 0], "fate_sabhahit_kink_Z08", "m_sabhahit_kink_Z08", r"(c) Illustrative Sabhahit+23/25 kink + WR post-MS", False),
    ]:
        piv_f = df_f.pivot(index="Z_rel", columns="Sigma_h", values=col_name).map(lambda x: f_to_i.get(x, 0)).values
        piv_m = df_f.pivot(index="Z_rel", columns="Sigma_h", values=m_col).values
        ax.pcolormesh(S_log, Z_log, piv_f, shading="nearest", cmap=cmap, norm=norm, alpha=0.88)
        cs = ax.contour(S_log, Z_log, np.log10(np.maximum(piv_m, 1.0)),
                        levels=[2.5, 3.0, 3.5, 4.0, 4.4], colors=["k"], linewidths=0.85, alpha=0.65)
        ax.clabel(cs, fmt=lambda v: f"$10^{{{v:.1f}}}$", fontsize=6.6)
        # Overlay Rantala+2026 Eq. (9) IMBH threshold & calibrated domain boundary
        ax.plot(lsc_eq9, np.log10(z_eq9), color="white", lw=2.3, ls="-", zorder=6)
        ax.plot(lsc_eq9, np.log10(z_eq9), color="k", lw=1.3, ls="--", zorder=7,
                label=r"Rantala+26 Eq. (9) $\Sigma_{\rm crit}(Z)$")
        ax.axhline(-2.0, color="white", lw=0.9, ls=":", alpha=0.9)
        ax.axvline(np.log10(3.95e6), color="white", lw=0.9, ls=":", alpha=0.9)
        if show_im3:
            if "fate_parsec_hybrid" in df_f.columns:
                piv_ph = df_f.pivot(index="Z_rel", columns="Sigma_h", values="fate_parsec_hybrid").isin(
                    ["DC_IMBH", "GR_instab_SMS"]
                ).astype(float).values
                ax.contour(S_log, Z_log, piv_ph, levels=[0.5], colors=["#ffea00"], linewidths=1.8, linestyles=["-"], zorder=8)
                ax.plot([], [], color="#ffea00", lw=1.8, ls="-", label=r"PARSEC $\leq 600\,M_\odot$ hybrid (44/45)")
            det = df_45[df_45["BIFROST_has_IMBH"] == 1]
            ndet = df_45[df_45["BIFROST_has_IMBH"] == 0]
            ax.scatter(np.log10(det["Sigma_h"]), np.log10(det["Z_rel"]), s=24, marker="o",
                       facecolor="cyan", edgecolor="k", lw=0.6, zorder=9, label="BIFROST IM3 IMBH (23)")
            ax.scatter(np.log10(ndet["Sigma_h"]), np.log10(ndet["Z_rel"]), s=30, marker="x",
                       color="k", lw=1.2, zorder=9, label="BIFROST IM3 none (22)")
            ax.legend(loc="lower right", fontsize=6.4, frameon=True, framealpha=0.92)
        else:
            ax.legend(loc="lower right", fontsize=6.8, frameon=True, framealpha=0.88)
        ax.set_xlabel(r"$\log_{10}(\Sigma_h\,[M_\odot\,\mathrm{pc}^{-2}])$")
        ax.set_ylabel(r"$\log_{10}(Z / Z_\odot)$")
        ax.set_title(ttl)

    # Panel (d): (f_R, C_ej) sensitivity at HD9Z1 capped
    ax = axes[1, 1]
    df_s = pd.read_csv(os.path.join(HERE, "radius_ejecta_sensitivity.csv"))
    sub = df_s[df_s["cluster"] == "HD9Z1_cap1p5"]
    piv_ms = sub.pivot(index="C_ej", columns="f_R", values="m_foc_gR035").values
    fr_u = np.sort(sub["f_R"].unique())
    ce_u = np.sort(sub["C_ej"].unique())
    im = ax.pcolormesh(np.log10(fr_u), ce_u, piv_ms / 1e3, shading="nearest", cmap="plasma")
    cbar = fig.colorbar(im, ax=ax, pad=0.02)
    cbar.set_label(r"$m_{\rm final}$ [$10^3\,M_\odot$]")
    for i, cv in enumerate(ce_u):
        for j, frv in enumerate(fr_u):
            val = piv_ms[i, j] / 1e3
            ax.text(np.log10(frv), cv, f"{val:.1f}k", ha="center", va="center",
                    fontsize=7.3, fontweight="bold",
                    color="white" if val < 0.55 * (piv_ms.max() + piv_ms.min()) / 1e3 else "black")
    ax.set_xticks(np.log10(fr_u))
    ax.set_xticklabels([f"{int(x)}x" for x in fr_u])
    ax.set_xlabel(r"Radius inflation $f_R = R/R_{\rm ZAMS}$ ($\gamma_R=0.35$)")
    ax.set_ylabel(r"Collisional mass-loss constant $C$ (Eq. 2)")
    ax.set_title(r"(d) HD9Z1 capped: $(f_R, C)$ sensitivity ($49.2$k = GR onset, $Z=0.01\,Z_\odot$)")

    handles = [Patch(facecolor=c, label=l, edgecolor="0.3") for c, l in zip(fate_colors, fate_labels)]
    fig.legend(handles=handles, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.03), frameon=True, fontsize=8.0)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(os.path.join(HERE, "fig3_collapse_fates.png"))
    plt.close(fig)


def make_fig4(res):
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.1))

    # (a) ODE tolerance convergence (smooth, stripping IM3D3Z9, Filippov cliff)
    ax = axes[0]
    df_t = pd.read_csv(os.path.join(HERE, "ode_tol_convergence.csv"))
    sub = df_t.iloc[:-1]
    ax.loglog(sub["rtol"], np.maximum(sub["rel_err_smooth"], 1e-16), "o-", lw=1.8, label="Smooth MS+WR (I3D5Z5)")
    ax.loglog(sub["rtol"], np.maximum(sub["rel_err_strip"], 1e-16), "^-.", lw=1.7, label="Envelope strip (IM3D3Z9)")
    ax.loglog(sub["rtol"], np.maximum(sub["rel_err_cliff"], 1e-16), "s--", lw=1.7, label=r"Filippov $600M_\odot$ cliff (exact 0)")
    ax.set_xlabel(r"ODE relative tolerance $\mathrm{rtol}$ ($\mathrm{atol} = 0.01\,\mathrm{rtol}$)")
    ax.set_ylabel(r"Relative error $|m - m_{\rm ref}| / m_{\rm ref}$")
    ax.set_title(r"(a) ODE convergence (vs $\mathrm{rtol}=10^{-11}$)")
    ax.legend(frameon=True, fontsize=7.0)
    ax.grid(True, which="both", alpha=0.25)

    # (b) MC ensemble convergence
    ax = axes[1]
    df_m = pd.read_csv(os.path.join(HERE, "mc_convergence.csv"))
    ax.errorbar(df_m["n_mc"], df_m["mean_f1"], yerr=df_m["sem_f1"], fmt="o-", lw=1.8, capsize=4,
                label=r"$f_{\rm wind}=1$ (mean $\pm$ SEM)")
    ax.errorbar(df_m["n_mc"], df_m["mean_f8"], yerr=df_m["sem_f8"], fmt="s--", lw=1.8, capsize=4,
                label=r"$f_{\rm wind}=8$ (mean $\pm$ SEM)")
    ax.set_xscale("log")
    ax.set_xlabel(r"Monte Carlo realizations $N_{\rm MC}$")
    ax.set_ylabel(r"Final IMBH mass $M_\bullet$ [$M_\odot$]")
    ax.set_title(r"(b) Poisson-chain MC convergence ($10^3\to10^5$)")
    ax.legend(frameon=True, fontsize=7.5)
    ax.grid(True, which="both", alpha=0.25)

    # (c) 45-cell IM3 detection/non-detection comparison: stochastic MC f_IMBH(>300) vs BIFROST Fig. 3
    ax = axes[2]
    df_45 = pd.read_csv(os.path.join(HERE, "im3_45cell_validation.csv"))
    c_map = {
        1.37e4: ("#1f77b4", "v", r"$1.4\times10^4$"),
        2.94e4: ("#d62728", "D", r"$2.9\times10^4$"),
        6.34e4: ("#e69f00", "o", r"$6.3\times10^4$"),
        1.366e5: ("#7b3294", "s", r"$1.4\times10^5$"),
        2.943e5: ("#008837", "^", r"$2.9\times10^5$"),
    }
    for sh, (col, mk, lbl) in c_map.items():
        sub45 = df_45[np.isclose(df_45["Sigma_h"], sh, rtol=1e-2)].sort_values("Z_rel")
        ax.plot(sub45["Z_rel"], sub45["BIFROST_f_IMBH_gt300"], mk + ":", color=col, ms=4.8, alpha=0.75,
                label=f"Fig. 3 {lbl}")
        ax.plot(sub45["Z_rel"], sub45["mc_f_IMBH_gt300"], "-", color=col, lw=1.7)
    ax.set_xscale("log")
    ax.set_ylim(-0.05, 1.07)
    ax.set_xlabel(r"Metallicity $Z / Z_\odot$")
    ax.set_ylabel(r"$f_{\rm IMBH}(M_\bullet > 300\,M_\odot)$")
    ax.set_title("(c) IM3 $f_{\\rm IMBH}$: MC (solid) vs Fig. 3 (dotted)")
    ax.legend(loc="lower left", ncol=2, fontsize=6.4, frameon=True, framealpha=0.9)
    ax.grid(True, which="both", alpha=0.2)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig4_verification_convergence.png"))
    plt.close(fig)


def main():
    bd, res = load_all()
    make_fig1(bd, res)
    make_fig2(bd, res)
    make_fig3(res)
    make_fig4(res)
    print("Generated fig1..fig4 in", HERE)


if __name__ == "__main__":
    main()
