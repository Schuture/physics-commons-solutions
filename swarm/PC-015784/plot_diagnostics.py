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

    # Fig 1: Iso-detectability M_2D,low vs Gamma_2D + Total-mass boost + Nonlinear validation
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    for tier_name, color, ls in [("HST", "#1f77b4", "-"), ("JWST", "#2ca02c", "-"), ("Euclid", "#d62728", "-")]:
        tbl = res["exp1_selection"]["gamma_sweep"][tier_name]["sie_shear_mult"]
        g = [r["gamma_2d"] for r in tbl]
        ml = [r["m2d_low_msun"] / 1e8 for r in tbl]
        ax.plot(g, ml, color=color, ls=ls, lw=2, marker="o", ms=4, label=f"{tier_name} (SIE+shear+m3,4+src)")
    tbl_fix = res["exp1_selection"]["gamma_sweep"]["HST"]["fixed_all"]
    ax.plot([r["gamma_2d"] for r in tbl_fix], [r["m2d_low_msun"] / 1e8 for r in tbl_fix],
            color="#1f77b4", ls="--", lw=1.5, label="HST (matched-filter bound)")
    ax.set_xlabel(r"Deflection-based slope $\Gamma_{\rm 2D}(R_{\rm piv}=0.6\,\mathrm{kpc})$")
    ax.set_ylabel(r"$M_{\rm 2D,low}(<0.6\,\mathrm{kpc})\;[10^8\,M_\odot]$ ($\Delta\chi^2=25$)")
    ax.set_yscale("log")
    ax.set_ylim(5e-2, 1.6e1)
    ax.invert_xaxis()
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2, loc="upper left", framealpha=0.92)
    ax.set_title("Iso-detectability at fixed $R_{\\rm piv}=0.6$ kpc")

    ax = axes[1]
    for tier_name, color in [("HST", "#1f77b4"), ("JWST", "#2ca02c"), ("Euclid", "#d62728")]:
        tbl = res["exp1_selection"]["gamma_sweep"][tier_name]["sie_shear_mult"]
        g = [r["gamma_2d"] for r in tbl]
        mt = [r["m_tot_low_msun"] / 1e8 for r in tbl]
        ax.plot(g, mt, color=color, lw=2, marker="s", ms=4, label=tier_name)
    ax.set_xlabel(r"$\Gamma_{\rm 2D}(R_{\rm piv}=0.6\,\mathrm{kpc})$")
    ax.set_ylabel(r"$M_{\rm tot,low}\;[10^8\,M_\odot]$ ($\Delta\chi^2=25$)")
    ax.set_yscale("log")
    ax.invert_xaxis()
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    ax.set_title("Total-mass sensitivity vs inner slope")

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
