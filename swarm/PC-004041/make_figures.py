#!/usr/bin/env python3
"""
Generate publication-quality diagnostic figures for PC-004041 from the saved
catalog, censored Bayesian demographics, and revised like-for-like host-dispersion
coupled 3-channel co-evolution outputs.
"""

import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CATALOG_CSV = os.path.join(SCRIPT_DIR, "bh_nsc_dynamical_catalog.csv")
DEMO_JSON = os.path.join(SCRIPT_DIR, "demographics_results.json")
COEV_JSON = os.path.join(SCRIPT_DIR, "coevolution_results.json")


def load_data():
    rows = []
    with open(CATALOG_CSV) as f:
        for r in csv.DictReader(f):
            rows.append({
                "object": r["object"],
                "galtype": int(r["galtype"]),
                "log_mstar": float(r["log_mstar"]) if r["log_mstar"] != "" else np.nan,
                "log_q": float(r["log_q"]),
                "bh_ul": int(r["bh_ulimit"]),
                "nsc_ul": int(r["nsc_ulimit"]),
                "err": np.hypot(float(r["err_log_mbh"]), float(r["err_log_mnsc"])),
            })
    demo = json.load(open(DEMO_JSON))
    coev = json.load(open(COEV_JSON))
    return rows, demo, coev


def make_fig1(rows, demo):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.3), dpi=160)

    intact = [r for r in rows if r["galtype"] in (1, 2)]
    for gt, col, lbl in [(2, "#c0392b", "ETG"), (1, "#1f6fb2", "LTG")]:
        det = [r for r in intact if r["galtype"] == gt and r["bh_ul"] == 0 and r["nsc_ul"] == 0]
        bul = [r for r in intact if r["galtype"] == gt and r["bh_ul"] == 1 and r["nsc_ul"] == 0]
        nul = [r for r in intact if r["galtype"] == gt and r["bh_ul"] == 0 and r["nsc_ul"] == 1]

        ax1.errorbar([r["log_mstar"] for r in det], [r["log_q"] for r in det],
                     yerr=[r["err"] for r in det], fmt="o", color=col, ms=6.2, elinewidth=1.0,
                     capsize=2, label=f"{lbl} det (N={len(det)})", zorder=5)
        if bul:
            ax1.scatter([r["log_mstar"] for r in bul], [r["log_q"] for r in bul],
                        marker="v", s=44, facecolors="none", edgecolors=col, lw=1.4,
                        label=f"{lbl} BH UL (N={len(bul)})", zorder=4)
        if nul:
            ax1.scatter([r["log_mstar"] for r in nul], [r["log_q"] for r in nul],
                        marker="^", s=44, facecolors="none", edgecolors=col, lw=1.4,
                        label=f"{lbl} NSC UL (N={len(nul)})", zorder=4)

    # Overlay E4_morph_f1 (Scope I censored), GSH20 T9 - NSB20 Eq 1 reference, and det-only E1
    xg = np.linspace(8.8, 11.8, 200)
    e4 = demo["scope1_nucleated"]["E4_morph_f1"]["params"]
    a_etg = e4["alpha_ETG"]["q05_16_50_84_95"][2]
    d_ltg = e4["delta_LTG"]["q05_16_50_84_95"][2]
    beta = e4["beta"]["q05_16_50_84_95"][2]
    sig = e4["sigma"]["q05_16_50_84_95"][2]

    mu_etg = a_etg + beta * (xg - 10.0)
    mu_ltg = a_etg + d_ltg + beta * (xg - 10.0)
    ax1.plot(xg, mu_etg, "-", color="#c0392b", lw=2.2, label=rf"Censored E4: ETG ($\beta={beta:.2f}$)")
    ax1.fill_between(xg, mu_etg - sig, mu_etg + sig, color="#c0392b", alpha=0.10)
    ax1.plot(xg, mu_ltg, "-", color="#1f6fb2", lw=2.2, label=rf"Censored E4: LTG ($\Delta_{{\rm LTG}}={d_ltg:.2f}$)")
    ax1.fill_between(xg, mu_ltg - sig, mu_ltg + sig, color="#1f6fb2", alpha=0.10)

    # GSH20 Table 9 - NSB20 Eq 1 reference lines (dotted)
    cmp = demo["gsh20_nsb20_comparison"]["gsh20_table9_minus_nsb20_eq1"]
    ax1.plot(xg, cmp["implied_log_q_etg_1e10"] + cmp["implied_slope_etg"] * (xg - 10.0),
             ":", color="#922b21", lw=1.4, alpha=0.85, label="GSH20 T9 - NSB20 Eq.1 (ETG/LTG)")
    ax1.plot(xg, cmp["implied_log_q_ltg_1e10"] + cmp["implied_slope_ltg"] * (xg - 10.0),
             ":", color="#154360", lw=1.4, alpha=0.85)

    e1d = demo["det_only_fit"]["E1_powlaw_f1"]["params"]
    mu_det = e1d["alpha"]["q05_16_50_84_95"][2] + e1d["beta"]["q05_16_50_84_95"][2] * (xg - 10.0)
    ax1.plot(xg, mu_det, "--", color="0.35", lw=1.5, label="Detections-only bias (E1)")

    ax1.axhline(0.0, color="k", ls="-", lw=0.7, alpha=0.35)
    ax1.axvspan(9.0, 10.0, color="gold", alpha=0.10, zorder=0)
    ax1.set_xlim(8.7, 11.9)
    ax1.set_ylim(-4.0, 5.8)
    ax1.set_xlabel(r"$\log_{10}(M_\star / M_\odot)$", fontsize=11)
    ax1.set_ylabel(r"$\log_{10}(M_{\rm BH} / M_{\rm NSC})$", fontsize=11)
    ax1.set_title(f"Local Dynamical BH+NSC Census & Censored Scaling (N={len(intact)})", fontsize=11)
    ax1.legend(fontsize=6.9, ncol=2, loc="upper left", framealpha=0.92)
    ax1.grid(alpha=0.22)

    # Panel 2: Morphology-stratified 2D identifiability frontier in low-mass bins
    # (Replaces confounded pooled ETG+LTG heatmap with separate ETG and LTG posteriors;
    #  contours use exact 2D HPD credible-mass levels enclosing 68% and 95% of posterior probability)
    def hpd_levels(P_raw, masses=(0.95, 0.68)):
        p = np.asarray(P_raw, dtype=float)
        p = p / np.sum(p)
        order = np.argsort(p.ravel())[::-1]
        cdf = np.cumsum(p.ravel()[order])
        lvls = []
        for m in masses:
            idx = min(int(np.searchsorted(cdf, m)), len(order) - 1)
            lvls.append(float(p.ravel()[order[idx]]))
        return p, lvls

    def plot_posterior_2d(ax, gk, cmap, edge_col, lw=1.8, fill=True, ls="-", label=None):
        f_g = np.array(gk["f_grid"])
        mu_g = np.array(gk["mu_grid"])
        P, (lvl95, lvl68) = hpd_levels(gk["post_2d_coarse"], masses=(0.95, 0.68))
        F, MU = np.meshgrid(f_g, mu_g, indexing="ij")
        if fill:
            ax.contourf(MU, F, P, levels=[lvl95, lvl68, float(np.max(P)) * 1.01], cmap=cmap, alpha=0.45)
        ax.contour(MU, F, P, levels=[lvl95, lvl68], colors=[edge_col, edge_col],
                   linewidths=[lw * 0.7, lw], linestyles=[":", ls])
        if label:
            ax.plot([], [], ls, color=edge_col, lw=lw, label=label)

    plot_posterior_2d(ax2, demo["identifiability"]["bin_9p0_10p0_ETG"],
                      "Reds", "#b02a20", lw=2.0, fill=True, ls="-",
                      label=r"ETG $9.0$–$10.0$ (N=6: 5 det, 1 UL; 68/95% HPD)")
    plot_posterior_2d(ax2, demo["identifiability"]["bin_8p8_10p0_LTG"],
                      "Blues", "#1f6fb2", lw=2.0, fill=True, ls="-",
                      label=r"LTG $8.8$–$10.0$ (N=9: 1 det, 8 UL; 68/95% HPD)")
    # Also show 9.0-10.0 LTG (0 det, 8 UL) exact 68% HPD contour as dashed navy
    gk_ltg9 = demo["identifiability"]["bin_9p0_10p0_LTG"]
    P9, (lvl95_9, lvl68_9) = hpd_levels(gk_ltg9["post_2d_coarse"], masses=(0.95, 0.68))
    F9, MU9 = np.meshgrid(np.array(gk_ltg9["f_grid"]), np.array(gk_ltg9["mu_grid"]), indexing="ij")
    ax2.contour(MU9, F9, P9, levels=[lvl68_9], colors=["#0b3c5d"], linewidths=[1.8], linestyles=["--"])
    ax2.plot([], [], "--", color="#0b3c5d", lw=1.8, label=r"LTG $9.0$–$10.0$ (N=8: 0 det, 8 UL; 68% HPD)")

    ax2.axvline(-0.60, color="0.40", ls=":", lw=1.4, label=r"GSH20 global det med ($0.25$)")
    ax2.axvline(-1.38, color="#8b1a1a", ls="-.", lw=1.3, label=r"ETG $9.0$–$10.0$ KM/det med ($0.042$)")
    ax2.set_xlim(-4.4, -0.3)
    ax2.set_ylim(0.04, 1.0)
    ax2.set_xlabel(r"Conditional Median $\mu = \langle \log_{10}(M_{\rm BH}/M_{\rm NSC}) \rangle$", fontsize=11)
    ax2.set_ylabel(r"BH Occupation Inside NSCs $f_{\rm BH|NSC}$", fontsize=11)
    ax2.set_title(r"Morphology-Stratified 2D Identifiability ($10^{8.8}$–$10^{10}\,M_\odot$)", fontsize=11)
    ax2.legend(fontsize=7.6, loc="lower left", framealpha=0.92)
    ax2.grid(alpha=0.22)

    fig.tight_layout()
    out1 = os.path.join(SCRIPT_DIR, "fig1_demographics_censored.png")
    fig.savefig(out1, dpi=160)
    plt.close(fig)
    print(f"Wrote {out1}")


def make_fig2(rows, coev):
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.8), dpi=160)

    # Panel 1: Analytical Proposition 1 (Bondi separatrix vs Torque attractor)
    ax = axes[0]
    m_rat = np.logspace(0.0, 1.4, 250)
    q_crit = 0.02
    for q0, ls in [(0.008, "-"), (0.015, "--"), (0.022, "-"), (0.030, "--")]:
        denom = q0 + (q_crit - q0) * m_rat
        ok = denom > 1e-4
        q_b = (q0 * q_crit) / denom[ok]
        ok2 = q_b < 5.0
        col = "#c0392b" if q0 > q_crit else "#1f6fb2"
        ax.loglog(m_rat[ok][ok2], q_b[ok2], ls, color=col, lw=1.9,
                  label=f"Bondi $q_0={q0}$" if q0 in (0.008, 0.022) else None)
    ax.axhline(q_crit, color="k", ls=":", lw=1.3, label=r"Bondi separatrix $q_{\rm crit}=\epsilon_{\rm SF}/\kappa_B$")
    nu = 1.0 / 6.0
    k_over_e = 0.15
    for q0 in [1e-3, 0.5]:
        q_t = (k_over_e + (q0 ** (1.0 - nu) - k_over_e) * (m_rat ** (nu - 1.0))) ** (1.0 / (1.0 - nu))
        ax.loglog(m_rat, q_t, "-.", color="#1e8449", lw=1.8,
                  label=r"Torque ($\nu=1/6$) $\to q_*$" if q0 == 1e-3 else None)
    ax.set_xlabel(r"In-situ NSC Growth Factor $M_{\rm NSC}/M_{\rm NSC,0}$", fontsize=10)
    ax.set_ylabel(r"Mass Ratio $q = M_{\rm BH}/M_{\rm NSC}$", fontsize=10)
    ax.set_title("Prop. 1: Bondi Bifurcation vs Torque Attractor", fontsize=10.5)
    ax.set_ylim(5e-4, 3.0)
    ax.legend(fontsize=7.6, loc="lower left")
    ax.grid(alpha=0.22, which="both")

    # Panel 2: Best coupled model (coupled_Torque_Light) with like-for-like host sigma_* vs data
    ax = axes[1]
    best = coev["calibrated_models"]["coupled_Torque_Light"]
    lm_e = np.array([p["log_mstar"] for p in best["etg_profile"]])
    qe50 = np.array([p["log_q_50"] for p in best["etg_profile"]])
    qe16 = np.array([p["log_q_16"] for p in best["etg_profile"]])
    qe84 = np.array([p["log_q_84"] for p in best["etg_profile"]])
    ql50 = np.array([p["log_q_50"] for p in best["ltg_profile"]])
    ql16 = np.array([p["log_q_16"] for p in best["ltg_profile"]])
    ql84 = np.array([p["log_q_84"] for p in best["ltg_profile"]])

    ax.plot(lm_e, qe50, "-", color="#c0392b", lw=2.2, label="Coupled Torque: ETG med (16-84%)")
    ax.fill_between(lm_e, qe16, qe84, color="#c0392b", alpha=0.14)
    ax.plot(lm_e, ql50, "-", color="#1f6fb2", lw=2.2, label="Coupled Torque: LTG med (16-84%)")
    ax.fill_between(lm_e, ql16, ql84, color="#1f6fb2", alpha=0.14)

    intact = [r for r in rows if r["galtype"] in (1, 2)]
    for gt, col in [(2, "#c0392b"), (1, "#1f6fb2")]:
        det = [r for r in intact if r["galtype"] == gt and r["bh_ul"] == 0 and r["nsc_ul"] == 0]
        bul = [r for r in intact if r["galtype"] == gt and r["bh_ul"] == 1 and r["nsc_ul"] == 0]
        ax.scatter([r["log_mstar"] for r in det], [r["log_q"] for r in det], color=col, s=26, zorder=5)
        ax.scatter([r["log_mstar"] for r in bul], [r["log_q"] for r in bul], marker="v", facecolors="none", edgecolors=col, s=28, zorder=4)
    ax.axhline(0.0, color="k", ls=":", lw=1.0)
    ax.set_xlim(8.75, 11.85)
    ax.set_ylim(-3.8, 3.0)
    ax.set_xlabel(r"$\log_{10}(M_\star / M_\odot)$", fontsize=10)
    ax.set_ylabel(r"$\log_{10}(M_{\rm BH}/M_{\rm NSC})$", fontsize=10)
    ax.set_title(r"Coupled Model (Like-for-Like Host $\sigma_\star$) vs Data", fontsize=10.3)
    ax.legend(fontsize=7.6, loc="upper left")
    ax.grid(alpha=0.22)

    # Panel 3: Fixed-parameter process switch-off effects (at full coupled_Torque_Light fitted parameters)
    ax = axes[2]
    ab = coev["fixed_param_switchoff"]
    base43 = ab["full_coupled"]["ll_scope1_43"]
    base54 = ab["full_coupled"]["ll_scope2_54"]
    n_nuc = sum(1 for r in rows if r["galtype"] in (1, 2) and r["nsc_ul"] == 0)
    n_all = sum(1 for r in rows if r["galtype"] in (1, 2))
    items = [
        ("No Binary\nScouring",     "no_binary_scour"),
        ("No GW\nRecoil",           "no_gw_recoil"),
        ("No AGN\nMom. Cap",        "no_agn_mom_cap"),
        ("No BH Tidal\nDisr. GCs",  "no_bh_tidal_disr"),
        ("No NSC\nSN Floor",        "no_nsc_sn_boost"),
    ]
    labels = [it[0] for it in items]
    d43 = [-(ab[it[1]]["ll_scope1_43"] - base43) for it in items]
    d54 = [-(ab[it[1]]["ll_scope2_54"] - base54) for it in items]
    y_pos = np.arange(len(labels))
    h = 0.36
    ax.barh(y_pos - h / 2, d43, height=h, color="#2980b9", label=f"Scope I (N={n_nuc} nucleated)")
    ax.barh(y_pos + h / 2, d54, height=h, color="#c0392b", label=f"Scope II (N={n_all} all intact)")
    ax.axvline(0.0, color="k", lw=0.8, alpha=0.6)
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(-0.5, 400.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel(r"Fixed-Param $-\Delta \ln \mathcal{L}$ When Switched Off", fontsize=9.5)
    ax.set_title("Fixed-Parameter Process Switch-Off Effects", fontsize=10.2)
    ax.legend(fontsize=7.8, loc="lower right")
    ax.grid(alpha=0.22, axis="x")

    fig.tight_layout()
    out2 = os.path.join(SCRIPT_DIR, "fig2_coevolution_channels.png")
    fig.savefig(out2, dpi=160)
    plt.close(fig)
    print(f"Wrote {out2}")


def main():
    rows, demo, coev = load_data()
    make_fig1(rows, demo)
    make_fig2(rows, coev)


if __name__ == "__main__":
    main()
