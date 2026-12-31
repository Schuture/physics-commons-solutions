"""Generate compact publication-quality diagnostic figures for PC-015784."""

from __future__ import annotations

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def make_plots(data_dir: str | None = None, out_dir: str | None = None):
    if data_dir is None:
        data_dir = SCRIPT_DIR
    if out_dir is None:
        out_dir = data_dir
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(data_dir, "results_summary.json")) as f:
        res = json.load(f)

    # Load extra diagnostics if present
    ed_path = os.path.join(data_dir, "extra_diagnostics.json")
    ed = {}
    if os.path.exists(ed_path):
        with open(ed_path) as f:
            ed = json.load(f)
    pos_piv = ed.get("position_pivot_diagnostics")

    # Fig 1: Arc-peak vs 20-site arc-median M_2D,low & M_tot,low + Nonlinear validation
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3))
    ax = axes[0]
    if pos_piv is not None:
        h20 = pos_piv["hst_20site_9slope"]
        gh = [r["gamma_2d"] for r in h20]
        ax.fill_between(
            gh, [r["m2d_nl"]["p25"] / 1e8 for r in h20], [r["m2d_nl"]["p75"] / 1e8 for r in h20],
            color="#1f77b4", alpha=0.18, label="HST 20-site IQR",
        )
        ax.plot(gh, [r["m2d_nl"]["median"] / 1e8 for r in h20], color="#1f77b4", ls="-", lw=2.2, marker="o", ms=4.2,
                label="HST 20-site median")
        ax.plot(gh, [r["m2d_nl"]["peak"] / 1e8 for r in h20], color="#1f77b4", ls="--", lw=1.4, marker="o", ms=3.0, mfc="white",
                label="HST arc peak (-0.90\", -0.26\")")
        for tn, col, mk in [("JWST", "#2ca02c", "s"), ("Euclid", "#d62728", "^")]:
            trows = pos_piv["jwst_euclid_20site"][tn]["rows"]
            gt = [r["gamma_2d"] for r in trows]
            ax.plot(gt, [r["m2d_nl"]["median"] / 1e8 for r in trows], color=col, ls="-", lw=2.0, marker=mk, ms=4.2,
                    label=f"{tn} 20-site median")
            ax.plot(gt, [r["m2d_nl"]["peak"] / 1e8 for r in trows], color=col, ls="--", lw=1.3, marker=mk, ms=3.0, mfc="white",
                    label=f"{tn} arc peak")
    else:
        for tier_name, color, ls in [("HST", "#1f77b4", "-"), ("JWST", "#2ca02c", "-"), ("Euclid", "#d62728", "-")]:
            tbl = res["exp1_selection"]["gamma_sweep"][tier_name]["sie_shear_mult"]
            ax.plot([r["gamma_2d"] for r in tbl], [r["m2d_low_msun"] / 1e8 for r in tbl],
                    color=color, ls=ls, lw=2, marker="o", ms=4, label=f"{tier_name} arc peak")
    ax.set_xlabel(r"Deflection-based slope $\Gamma_{\rm 2D}(R_{\rm piv}=0.6\,\mathrm{kpc})$")
    ax.set_ylabel(r"$M_{\rm 2D,low}(<0.6\,\mathrm{kpc})\;[10^8\,M_\odot]$ ($\Delta\chi^2=25$)")
    ax.set_yscale("log")
    ax.set_ylim(1.8e-1, 3.6e1)
    ax.invert_xaxis()
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=6.2, loc="upper left", ncol=2, framealpha=0.94)
    ax.set_title(r"$M_{\rm 2D,low}(<0.6\,\mathrm{kpc})$: arc peak vs 20-site median")

    ax = axes[1]
    if pos_piv is not None:
        h20 = pos_piv["hst_20site_9slope"]
        gh = [r["gamma_2d"] for r in h20]
        ax.fill_between(
            gh, [r["mtot_nl"]["p25"] / 1e8 for r in h20], [r["mtot_nl"]["p75"] / 1e8 for r in h20],
            color="#1f77b4", alpha=0.18, label="HST 20-site IQR",
        )
        ax.plot(gh, [r["mtot_nl"]["median"] / 1e8 for r in h20], color="#1f77b4", ls="-", lw=2.2, marker="o", ms=4.2,
                label="HST 20-site median")
        ax.plot(gh, [r["mtot_nl"]["peak"] / 1e8 for r in h20], color="#1f77b4", ls="--", lw=1.4, marker="o", ms=3.0, mfc="white",
                label="HST arc peak")
        for tn, col, mk in [("JWST", "#2ca02c", "s"), ("Euclid", "#d62728", "^")]:
            trows = pos_piv["jwst_euclid_20site"][tn]["rows"]
            gt = [r["gamma_2d"] for r in trows]
            ax.plot(gt, [r["mtot_nl"]["median"] / 1e8 for r in trows], color=col, ls="-", lw=2.0, marker=mk, ms=4.2,
                    label=f"{tn} 20-site median")
            ax.plot(gt, [r["mtot_nl"]["peak"] / 1e8 for r in trows], color=col, ls="--", lw=1.3, marker=mk, ms=3.0, mfc="white",
                    label=f"{tn} arc peak")
    else:
        for tier_name, color in [("HST", "#1f77b4"), ("JWST", "#2ca02c"), ("Euclid", "#d62728")]:
            tbl = res["exp1_selection"]["gamma_sweep"][tier_name]["sie_shear_mult"]
            ax.plot([r["gamma_2d"] for r in tbl], [r["m_tot_low_msun"] / 1e8 for r in tbl],
                    color=color, lw=2, marker="s", ms=4, label=f"{tier_name} arc peak")
    ax.set_xlabel(r"$\Gamma_{\rm 2D}(R_{\rm piv}=0.6\,\mathrm{kpc})$")
    ax.set_ylabel(r"$M_{\rm tot,low}\;[10^8\,M_\odot]$ ($\Delta\chi^2=25$)")
    ax.set_yscale("log")
    ax.invert_xaxis()
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=6.6, loc="lower left", framealpha=0.92)
    ax.set_title("Total-mass sensitivity: arc peak vs 20-site median")

    ax = axes[2]
    nl = res["exp3_nonlinear_validation"]["points"]
    for cls, col, mk in [("cored", "#9467bd", "o"), ("nfw", "#1f77b4", "s"), ("collapsed", "#ff7f0e", "^")]:
        sub = [p for p in nl if p["profile"] == cls]
        ax.scatter([p["dchi2_schur"] for p in sub], [p["dchi2_nl"] for p in sub],
                   c=col, marker=mk, s=22, alpha=0.75, label=cls)
    mx = max([p["dchi2_schur"] for p in nl] + [p["dchi2_nl"] for p in nl]) * 1.05
    ax.plot([0, mx], [0, mx], "k--", lw=1.2, label="1:1 Schur = NL")
    ax.set_xlim(0, min(mx, 140)); ax.set_ylim(0, min(mx, 140))
    ax.set_xlabel(r"Schur-complement $\Delta\chi^2_{\rm pen}$")
    ax.set_ylabel(r"Nonlinear refit $\Delta\chi^2_{\rm NL}$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    ax.set_title("Nonlinear injection–recovery validation")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig_selection_validation.png"), dpi=140)
    plt.close(fig)

    # Fig 4: Position dependence across all 258 HST sites, Effective Pivot Radius, & Robustness Checks
    if pos_piv is not None:
        pos_rob = ed.get("position_robustness_checks")
        if pos_rob is not None:
            fig, axes_2d = plt.subplots(2, 2, figsize=(11.6, 8.2))
            axes = [axes_2d[0, 0], axes_2d[0, 1], axes_2d[1, 0], axes_2d[1, 1]]
        else:
            fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.2))
        sa = pos_piv["site_arrays_hst258"]
        I_rel = np.array(sa["I_over_peak"], dtype=float)

        ax = axes[0]
        prof_specs = [
            ("-0.15", r"Cored ($\Gamma_{\rm 2D}=-0.15$)", "#9467bd", "o"),
            ("-0.6", r"NFW ($\Gamma_{\rm 2D}=-0.60$)", "#1f77b4", "s"),
            ("-1.45", r"Collapsed ($\Gamma_{\rm 2D}=-1.45$)", "#ff7f0e", "^"),
            ("-1.75", r"Steep ($\Gamma_{\rm 2D}=-1.75$)", "#d62728", "D"),
        ]
        # Quartile medians in I/I_peak
        q_edges = np.quantile(I_rel, [0.0, 0.25, 0.50, 0.75, 1.0])
        for gk, lbl, col, mk in prof_specs:
            vals = np.array(sa["m2d_nl_4"][gk], dtype=float)
            ax.scatter(I_rel, vals, color=col, s=9, alpha=0.22, edgecolors="none")
            qx, qy = [], []
            for qi in range(4):
                lo, hi = q_edges[qi], q_edges[qi + 1]
                m = (I_rel >= lo) & (I_rel <= hi if qi == 3 else I_rel < hi)
                qx.append(float(np.median(I_rel[m])))
                qy.append(float(np.median(vals[m])))
            ax.plot(qx, qy, color=col, lw=2.2, marker=mk, ms=5.5, label=lbl)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([0.15, 0.2, 0.3, 0.5, 0.7, 1.0])
        ax.get_xaxis().set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2g"))
        ax.set_xlabel(r"Local arc brightness $I(\mathbf{x}_p) / I_{\rm peak}$ (258 HST sites)")
        ax.set_ylabel(r"$M_{\rm 2D,low}(<0.6\,\mathrm{kpc})\;[10^8\,M_\odot]$ (NL Schur)")
        ax.set_xlim(0.11, 1.12)
        ax.set_ylim(0.42, 7.2)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.2, loc="lower left", framealpha=0.92)
        ax.set_title("(a) Position dependence vs local arc brightness")

        ax = axes[1]
        sc = pos_piv["pivot_radius_analysis"]["std_dex_curves_for_plot"]
        R_p = np.array(sc["R_kpc"], dtype=float)
        pa = pos_piv["pivot_radius_analysis"]
        jw_t = pos_piv["jwst_euclid_20site"]["JWST"]
        eu_t = pos_piv["jwst_euclid_20site"]["Euclid"]
        ax.plot(R_p, sc["hst_peak_nl9"], color="#1f77b4", ls="--", lw=1.7,
                label=f"HST arc peak (NL, $R^*={pa['hst_peak_nl9']['R_star_kpc']:.2f}$ kpc)")
        ax.plot(R_p, sc["hst_med20_nl9"], color="#1f77b4", ls="-", lw=2.2,
                label=f"HST 20-site med (NL, $R^*={pa['hst_med20_nl9']['R_star_kpc']:.2f}$ kpc)")
        ax.plot(R_p, sc["hst_med258_lin9"], color="#17becf", ls=":", lw=2.0,
                label=f"HST 258-site med (LIN, $R^*={pa['hst_med258_lin9']['R_star_kpc']:.2f}$ kpc)")
        ax.plot(R_p, sc["jwst_peak_nl9"], color="#2ca02c", ls="--", lw=1.5,
                label=f"JWST arc peak (NL, $R^*={jw_t['R_star_peak_nl9']['R_star_kpc']:.2f}$ kpc)")
        ax.plot(R_p, sc["jwst_med20_nl9"], color="#2ca02c", ls="-", lw=2.0,
                label=f"JWST 20-site med (NL, $R^*={jw_t['R_star_med20_nl9']['R_star_kpc']:.2f}$ kpc)")
        ax.plot(R_p, sc["euclid_med20_nl9"], color="#d62728", ls="-", lw=2.0,
                label=f"Euclid 20-site med (NL, $R^*={eu_t['R_star_med20_nl9']['R_star_kpc']:.2f}$ kpc)")
        ax.axvline(0.6, color="k", ls=":", lw=1.1, alpha=0.7)
        ax.text(0.57, 0.015, "0.6 kpc", fontsize=7.5, color="#333333", ha="right")
        ax.set_xscale("log")
        ax.set_xticks([0.2, 0.4, 0.6, 1.0, 1.5, 2.0, 3.0])
        ax.get_xaxis().set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2g"))
        ax.set_xlim(0.15, 3.0)
        ax.set_ylim(0.0, 0.45)
        ax.set_xlabel(r"Aperture radius $R$ [kpc]")
        ax.set_ylabel(r"Slope spread $\mathrm{std}(\log_{10} M_{\rm 2D,low}(<R))$ [dex]")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=6.8, loc="upper right", framealpha=0.94)
        ax.set_title(r"(b) Effective pivot radius $R^*$ (9-slope, position & tier)")

        ax = axes[2]
        h20 = pos_piv["hst_20site_9slope"]
        gh9 = [r["gamma_2d"] for r in h20]
        ax.plot(gh9, [r["m2d_nl"]["peak"] / 1e8 for r in h20], color="#1f77b4", ls="--", lw=1.8, marker="o", ms=4, mfc="white",
                label=r"Arc peak, $R=0.6$ kpc (1.57$\times$)")
        ax.plot(gh9, [r["m2d_nl"]["median"] / 1e8 for r in h20], color="#d62728", ls="-", lw=2.2, marker="s", ms=4.5,
                label=r"20-site med, $R=0.6$ kpc (2.83$\times$)")
        h258l = pos_piv["hst_258site_lin_9slope"]
        ax.plot([r["gamma_2d"] for r in h258l], [r["m2d_lin"]["median"] / 1e8 for r in h258l],
                color="#ff7f0e", ls=":", lw=1.8, marker="^", ms=4, label=r"258-site med LIN, $R=0.6$ kpc (2.21$\times$)")
        ap11 = [a for a in pa["aperture_scan_hst"] if abs(a["R_kpc"] - 1.1) < 1e-6][0]
        ax.plot(gh9, [ap11["hst_20med_nl_9"][str(gv)] / 1e8 for gv in gh9],
                color="#2ca02c", ls="-", lw=2.2, marker="D", ms=4.5,
                label=r"20-site med, $R=1.1$ kpc (1.49$\times$)")
        ax.set_xlabel(r"Deflection-based slope $\Gamma_{\rm 2D}(0.6\,\mathrm{kpc})$")
        ax.set_ylabel(r"$M_{\rm 2D,low}(<R)\;[10^8\,M_\odot]$ ($\Delta\chi^2=25$)")
        ax.set_yscale("log")
        ax.set_ylim(0.70, 9.2)
        ax.invert_xaxis()
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.0, loc="upper left", framealpha=0.94)
        ax.set_title(r"(c) HST $M_{\rm 2D,low}(<R)$: $0.6$ vs $1.1$ kpc")

        if pos_rob is not None:
            ax = axes[3]
            sm = pos_rob["smooth_single_sersic_20site"]
            vp = pos_rob["full_vp_noiseless_5site"]
            g4 = [-0.15, -0.60, -1.45, -1.75]
            g4_keys = ["-0.15", "-0.6", "-1.45", "-1.75"]
            ax.plot(g4, [r["peak_m2d_nl"] / 1e8 for r in sm["rows"]], color="#2ca02c", ls="--", lw=1.6, marker="o", ms=4, mfc="white",
                    label=f"Smooth 1-Sérsic arc peak ($R^*={sm['R_star_peak_nl4']['R_star_kpc']:.2f}$ kpc)")
            ax.plot(g4, [r["med20_m2d_nl"] / 1e8 for r in sm["rows"]], color="#2ca02c", ls="-", lw=2.2, marker="o", ms=4.8,
                    label=f"Smooth 1-Sérsic 20-med ($R^*={sm['R_star_med20_nl4']['R_star_kpc']:.2f}$ kpc)")
            vp0 = vp["sites"][0]
            ax.plot(g4, [vp0["by_gamma"][gk]["m2d_vp"] / 1e8 for gk in g4_keys], color="#9467bd", ls="--", lw=1.6, marker="s", ms=4, mfc="white",
                    label=f"Exact full-VP arc peak ($R^*={vp0['R_star_vp4']['R_star_kpc']:.2f}$ kpc)")
            ax.plot(g4, [vp["median_5site_m2d_vp"][gk] / 1e8 for gk in g4_keys], color="#9467bd", ls="-", lw=2.3, marker="s", ms=5.0,
                    label=f"Exact full-VP 5-site med ($R^*={vp['median_5site_R_star_vp4']['R_star_kpc']:.2f}$ kpc)")
            # Faint individual off-peak full-VP sites
            for st in vp["sites"][1:]:
                ax.plot(g4, [st["by_gamma"][gk]["m2d_vp"] / 1e8 for gk in g4_keys], color="#9467bd", ls=":", lw=0.9, alpha=0.45)
            ax.set_xlabel(r"Deflection-based slope $\Gamma_{\rm 2D}(0.6\,\mathrm{kpc})$")
            ax.set_ylabel(r"$M_{\rm 2D,low}(<0.6\,\mathrm{kpc})\;[10^8\,M_\odot]$ ($\Delta Q=25$)")
            ax.set_yscale("log")
            ax.set_ylim(0.75, 9.5)
            ax.invert_xaxis()
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=6.9, loc="upper left", framealpha=0.94)
            ax.set_title(r"(d) Robustness: smooth source & exact full-VP refits")

        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig_position_pivot.png"), dpi=140)
        plt.close(fig)

    # Fig 2: Collective boost across DM models + Hierarchical likelihood bias
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    ax = axes[0]
    all_models = list(res["exp4_collective"]["models"].keys())
    x = np.arange(len(all_models))
    for i, m in enumerate(all_models):
        mv = res["exp4_collective"]["models"][m]
        b = 100.0 * mv["boost_vs_bank_single"]
        e = 100.0 * mv["boost_vs_bank_single_err"]
        col = "#1f77b4" if "CDM" in m else ("#2ca02c" if "WDM" in m else "#d62728")
        if mv.get("boost_vs_bank_undetermined", False):
            # Show undetermined null-FPR-dominated model transparently as hollow/hatched marker + annotation
            ax.errorbar(i, b, yerr=e, fmt="o", color="#7f7f7f", mfc="white", capsize=3, lw=1.2, zorder=4)
            ax.text(i, 64.0, f"undet.\n({b:+.0f}%±{e:.0f}%)", ha="center", va="bottom", fontsize=7.0, color="#444444",
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.9), zorder=5)
        else:
            ax.bar(i, b, yerr=e, color=col, capsize=3, alpha=0.85)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_ylim(-25.0, 82.0)
    ax.set_xticks(x); ax.set_xticklabels(all_models, rotation=25, ha="right", fontsize=8.5)
    ax.set_ylabel("Collective boost vs per-(site, bin) bank single [%]")
    ax.grid(True, axis="y", alpha=0.3)
    ax.set_title("Sub-threshold collective boost (HST, $N_{\\rm mock}=2000$)")

    ax = axes[1]
    surv = res["exp4_collective"]["survey_bias_tests"]
    labels = [s["label"] for s in surv]
    xs = np.arange(len(labels))
    w = 0.25
    b_naive = [s["bias_fsub_naive_nfw"] for s in surv]
    b_dd = [s["bias_fsub_dd_single"] for s in surv]
    b_coll = [s["bias_fsub_dd_coll"] for s in surv]
    ax.bar(xs - w, b_naive, width=w, color="#d62728", label="Naive NFW $P_{\\rm det}$")
    ax.bar(xs, b_dd, width=w, color="#ff7f0e", label="Density-dep. single $P_{\\rm det}$")
    ax.bar(xs + w, b_coll, width=w, color="#2ca02c", label="Density-dep. + collective $P_{\\rm det}$")
    ax.axhline(1.0, color="k", ls="--", lw=1.0, label="Unbiased ($\\hat{f}_{\\rm sub}/f_{\\rm true}=1$)")
    ax.set_ylim(0.0, max(max(b_naive), max(b_dd), 1.8) * 1.25)
    ax.set_xticks(xs); ax.set_xticklabels(labels, rotation=18, ha="right", fontsize=8.5)
    ax.set_ylabel(r"Recovered $\hat{f}_{\rm sub} / f_{\rm sub,true}$")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper right", ncol=2, framealpha=0.92)
    ax.set_title("Hierarchical Poisson inference bias (100 HST lenses)")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig_collective_bias.png"), dpi=140)
    plt.close(fig)

    # Fig 3: Multipole-suppression comparison with Kollmann et al. (arXiv:2510.17956)
    ed_path = os.path.join(data_dir, "extra_diagnostics.json")
    if os.path.exists(ed_path):
        with open(ed_path) as f:
            ed = json.load(f)
        koll = ed.get("kollmann_multipole_comparison")
        nl_pix = ed.get("kollmann_nonlinear_multipole_refits")
        nl_fix = ed.get("kollmann_fixed_src_epl_nonlinear")
        if koll is not None:
            fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))
            ax = axes[0]
            rows20 = koll["arc_20site_median_comparison"]
            g20 = [r["gamma_2d"] for r in rows20]
            ax.plot(g20, [r["pix_m134_over_ss_median"] for r in rows20], "o-", color="#1f77b4", lw=2,
                    label="20-site linear median (pix src, $m=1,3,4$)")
            ax.plot(g20, [r["fixsrc_m134eta_over_ss_median"] for r in rows20], "s--", color="#ff7f0e", lw=2,
                    label=r"20-site linear median (fixed src, $m=1,3,4+\eta$)")
            if nl_pix is not None:
                c3e9 = [c for c in nl_pix["cases"] if c["regime"] == "fixed_Mtot_3e9"]
                ax.plot([c["gamma_2d"] for c in c3e9], [max(c["ret_m134"], 0.0) for c in c3e9], "^:", color="#2ca02c", lw=1.8, ms=6,
                        label=r"Nonlinear refit ($M_{\rm tot}=3\times10^9$, pix, $m=1,3,4$)")
            if nl_fix is not None:
                onr = [c for c in nl_fix["cases"] if c["dr_arcsec"] == 0.0]
                ax.plot([c["gamma_2d"] for c in onr], [c["ret_m134"] for c in onr], "D-", color="#d62728", lw=1.8, ms=5,
                        label=r"Nonlinear EPL refit ($M_{\rm tot}=3\times10^9$, fixed src)")
            ax.invert_xaxis()
            ax.set_ylim(-0.02, 0.95)
            ax.set_xlabel(r"Deflection-based inner slope $\Gamma_{\rm 2D}(R_{\rm piv}=0.6\,\mathrm{kpc})$")
            ax.set_ylabel(r"Multipole signal retention $\Delta\chi^2_{m1,3,4} / \Delta\chi^2_{\rm smooth}$")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=7.3, loc="upper left", framealpha=0.92)
            ax.set_title("On-ring multipole resistance vs inner slope")

            ax = axes[1]
            sw = koll.get("offset_radial_sweep", [])
            for pname, lbl, col, mk in [
                ("steep_-1.75", r"Steep ($\Gamma_{\rm 2D}=-1.75$)", "#d62728", "^"),
                ("coll_-1.45", r"Collapsed ($\Gamma_{\rm 2D}=-1.45$)", "#ff7f0e", "s"),
                ("nfw_-0.60", r"NFW ($\Gamma_{\rm 2D}=-0.60$)", "#1f77b4", "o"),
            ]:
                sub = [r for r in sw if r["profile"] == pname]
                if sub:
                    drs = [r["dr_arcsec"] for r in sub]
                    ax.plot(drs, [r["fixsrc_m134_over_ss"] for r in sub], marker=mk, ls="-", color=col, lw=2,
                            label=f"{lbl} (fixed src)")
                    ax.plot(drs, [r["pix_m134_over_ss"] for r in sub], marker=mk, ls="--", color=col, lw=1.4, alpha=0.75,
                            label=f"{lbl} (pix src)")
            if nl_fix is not None:
                off1 = [c for c in nl_fix["cases"] if c["dr_arcsec"] == 1.0]
                if off1:
                    ax.scatter([1.0], [off1[0]["ret_m134"]], color="#000000", marker="*", s=90, zorder=6,
                               label=r"Nonlinear EPL steep @ 1.0'' ($0.068$)")
            ax.set_xlabel(r"Radial offset $\Delta r$ outside arc peak [arcsec]")
            ax.set_ylabel(r"$m=1,3,4$ signal retention vs smooth model")
            ax.set_ylim(0.0, 0.90)
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=6.8, loc="upper right", framealpha=0.92)
            ax.set_title("Loss of steep-profile protection off the Einstein ring")

            fig.tight_layout()
            fig.savefig(os.path.join(out_dir, "fig_multipole_kollmann.png"), dpi=140)
            plt.close(fig)


if __name__ == "__main__":
    make_plots()
