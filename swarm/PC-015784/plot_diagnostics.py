"""Generate compact publication-quality diagnostic figures for PC-015784."""

from __future__ import annotations

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def make_plots(data_dir: str = "submission/PC-015784", out_dir: str = "submission/PC-015784"):
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(data_dir, "results_summary.json")) as f:
        res = json.load(f)

    # Fig 1: Iso-detectability M_2D,low vs Gamma_2D + Total-mass boost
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
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2))
    ax = axes[0]
    models = list(res["exp4_collective"]["models"].keys())
    x = np.arange(len(models))
    boosts = [100.0 * res["exp4_collective"]["models"][m]["boost_vs_bank_single"] for m in models]
    errs = [100.0 * res["exp4_collective"]["models"][m]["boost_vs_bank_single_err"] for m in models]
    colors = ["#1f77b4" if "CDM" in m else ("#2ca02c" if "WDM" in m else "#d62728") for m in models]
    ax.bar(x, boosts, yerr=errs, color=colors, capsize=3, alpha=0.85)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(models, rotation=25, ha="right", fontsize=8.5)
    ax.set_ylabel("Collective boost vs 258-site bank single [%]")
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


if __name__ == "__main__":
    make_plots()
