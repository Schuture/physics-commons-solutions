#!/usr/bin/env python3
"""Generate publication-quality figures from data/results_summary.json,
extra_checks.json, and results_arrays.npz into figures/.
"""
import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import eval_legendre, lpmv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cmb_core as cc

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def main():
    res = json.load(open(os.path.join(DATA_DIR, "results_summary.json")))
    arr = np.load(os.path.join(DATA_DIR, "results_arrays.npz"))
    ec_path = os.path.join(DATA_DIR, "extra_checks.json")
    ec = json.load(open(ec_path)) if os.path.exists(ec_path) else None
    cl_th = cc.load_planck_theory(lmax=64)

    plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "legend.fontsize": 8.0, "figure.dpi": 150})

    # ------------------------------------------------------------------
    # Fig 1: Power spectra D_l^{EE}, D_l^{TE}, D_l^{BB} (block TE_fid=0 + MD marg)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(3, 1, figsize=(8.4, 8.6), sharex=True)
    ls = np.arange(2, 21)
    dl_fac = ls * (ls + 1) / (2 * np.pi)
    colors = {
        "pr3_smica_hm": "#1f77b4",
        "pr3_comm_hm": "#ff7f0e",
        "pr3_nilc_hm": "#2ca02c",
        "pr4_100x143_common": "#8c564b",
        "pr4_100x143_lollipop": "#d62728",
    }
    labels = {
        "pr3_smica_hm": "PR3 SMICA HM (0.56)",
        "pr3_comm_hm": "PR3 Commander HM (0.56)",
        "pr3_nilc_hm": "PR3 NILC HM (0.56)",
        "pr4_100x143_common": "PR4 100×143 TF-cal (com 0.64)",
        "pr4_100x143_lollipop": "PR4 100×143 TF-cal (Lol 0.41)",
    }

    ax = axes[0]
    sm = res["pipelines"]["pr3_smica_hm"]
    mu = np.array(sm["cl_gcr_mean"]["EE"])[ls] * dl_fac
    sd = np.array(sm["cl_gcr_std"]["EE"])[ls] * dl_fac
    ax.fill_between(ls, mu - sd, mu + sd, color="#dddddd", alpha=0.7, label="SMICA T-constrained ±1σ")
    ax.plot(ls, cl_th["EE"][ls] * dl_fac, "k--", lw=1.4, label=r"Planck 2018 $\Lambda$CDM ($\tau=0.0544$)")
    lol = np.loadtxt(os.path.join(DATA_DIR, "cl_lolEB_NPIPE.dat"))
    cov_lol = np.load(os.path.join(DATA_DIR, "clcov_lolEB_NPIPE_lmax64.npz"))["cov"]
    ax.errorbar(ls + 0.16, lol[:19, 1] * dl_fac, yerr=np.sqrt(np.diag(cov_lol)[:19]) * dl_fac,
                fmt="s", ms=3.8, color="black", lw=1.0, capsize=2, label="PR4 Lollipop EE (0.41)")
    for k in colors:
        if k in res["pipelines"]:
            p = res["pipelines"][k]
            ck = "cl_obs_smicaT" if "cl_obs_smicaT" in p else "cl_obs"
            ax.plot(ls, np.array(p[ck]["EE"])[ls] * dl_fac, "o-", ms=3.4, lw=1.1, color=colors[k], label=labels[k])
    ax.axhline(0, color="gray", lw=0.6)
    ax.set_ylabel(r"$D_\ell^{EE}\ [\mu\mathrm{K}^2]$")
    ax.set_ylim(-0.04, 0.24)
    ax.legend(ncol=2, loc="upper right", frameon=True)
    ax.set_title(r"Block-diagonal ($C_\ell^{TE,\mathrm{fid}}=0$), monopole/dipole-marginalized xQML spectra")

    ax = axes[1]
    mu = np.array(sm["cl_gcr_mean"]["TE"])[ls] * dl_fac
    sd = np.array(sm["cl_gcr_std"]["TE"])[ls] * dl_fac
    ax.fill_between(ls, mu - sd, mu + sd, color="#dddddd", alpha=0.7)
    ax.plot(ls, cl_th["TE"][ls] * dl_fac, "k--", lw=1.4)
    for k in colors:
        if k in res["pipelines"]:
            p = res["pipelines"][k]
            ck = "cl_obs_smicaT" if "cl_obs_smicaT" in p else "cl_obs"
            ax.plot(ls, np.array(p[ck]["TE"])[ls] * dl_fac, "o-", ms=3.4, lw=1.1, color=colors[k])
    ax.axhline(0, color="gray", lw=0.6)
    ax.set_ylabel(r"$D_\ell^{TE}\ [\mu\mathrm{K}^2]$")
    ax.set_ylim(-5.5, 5.5)

    ax = axes[2]
    for k in colors:
        if k in res["pipelines"]:
            p = res["pipelines"][k]
            ck = "cl_obs_smicaT" if "cl_obs_smicaT" in p else "cl_obs"
            ax.plot(ls, np.array(p[ck]["BB"])[ls] * dl_fac, "o-", ms=3.4, lw=1.1, color=colors[k])
    ax.axhline(0, color="gray", lw=0.6)
    ax.set_ylabel(r"$D_\ell^{BB}\ [\mu\mathrm{K}^2]$ (null)")
    ax.set_xlabel(r"Multipole $\ell$")
    ax.set_ylim(-0.04, 0.06)
    ax.set_xticks(ls)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_spectra.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Distributions of log10 S_{1/2} (unc vs T-constrained GCR vs obs)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(9.4, 7.0))
    panels = [
        (axes[0, 0], "EE_scal_32",   r"$\log_{10}(S_{1/2}^{EE}\ [\mu\mathrm{K}^4])$  (scalar $E$, $\ell=2..32$)"),
        (axes[0, 1], "EE_scal_3_32", r"$\log_{10}(S_{1/2}^{EE}\ [\mu\mathrm{K}^4])$  (scalar $E$, $\ell=3..32$, no quad.)"),
        (axes[1, 0], "TE_32",        r"$\log_{10}(S_{1/2}^{TE}\ [\mu\mathrm{K}^4])$  ($\ell=2..32$)"),
        (axes[1, 1], "EE_loc_3_10",  r"$\log_{10}(S_{1/2}^{\hat{E}\hat{E}}\ [\mu\mathrm{K}^4])$  (local $\hat{E}$, $\ell=3..10$)"),
    ]
    for ax, sk, xlabel in panels:
        u = np.log10(np.maximum(arr[f"smica_unc_{sk}"], 1e-30))
        g = np.log10(np.maximum(arr[f"smica_gcr_{sk}"], 1e-30))
        lo = min(u.min(), g.min())
        hi = max(u.max(), g.max())
        # Expand range to show PR4 obs clearly if lower than SMICA distribution
        for pk in ("pr3_smica_hm", "pr3_comm_hm", "pr3_nilc_hm", "pr4_100x143_common", "pr4_100x143_lollipop"):
            if pk in res["pipelines"]:
                v = res["pipelines"][pk]["unconstrained"][sk]["log10_obs"]
                lo = min(lo, v - 0.15); hi = max(hi, v + 0.15)
        bins = np.linspace(lo, hi, 60)
        ax.hist(u, bins=bins, density=True, alpha=0.40, color="#1f77b4", label="Unconstrained ΛCDM+noise")
        ax.hist(g, bins=bins, density=True, alpha=0.40, color="#ff7f0e", label="T-constrained GCR+noise")
        for pk, col, ls_style, short in [
            ("pr3_smica_hm", "#1f77b4", "-", "SMICA"),
            ("pr3_comm_hm", "#ff7f0e", "--", "Comm"),
            ("pr3_nilc_hm", "#2ca02c", ":", "NILC"),
            ("pr4_100x143_common", "#8c564b", "-.", "PR4 com"),
            ("pr4_100x143_lollipop", "#d62728", "-", "PR4 Lol"),
        ]:
            if pk in res["pipelines"]:
                v = res["pipelines"][pk]["unconstrained"][sk]["log10_obs"]
                pte_g = res["pipelines"][pk]["cond_gcr_masked"][sk]["pte_gt_pct"]
                ax.axvline(v, color=col, ls=ls_style, lw=1.6, label=f"{short} ({pte_g:.1f}%)")
        if sk in ("EE_scal_32", "EE_scal_3_32", "EE_loc_3_10") and sk in res["lollipop_pr4"]:
            v = res["lollipop_pr4"][sk]["chi2_plus_noise_approx"]["log10_obs"]
            pte_l = res["lollipop_pr4"][sk]["chi2_plus_noise_approx"]["pte_gt_pct"]
            ax.axvline(v, color="black", ls="-", lw=1.4, label=f"Lol off. ({pte_l:.1f}%)")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Probability density")
        ax.legend(fontsize=6.8, loc="best")
    fig.suptitle(r"Observed $S_{1/2}$ vs unconstrained and $T$-constrained PR3 SMICA HM ensembles (20k MC; % = $T$-constr. PTE $>S_{\rm obs}$)", y=0.99)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_s12_distributions.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: Two-point angular correlation functions C^{XY}(theta)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.2), sharex=True)
    th_deg = np.linspace(0.0, 180.0, 361)
    x = np.cos(np.deg2rad(th_deg))
    specs = [
        (axes[0, 0], "TT", 30, r"$C^{TT}(\theta)\ [\mu\mathrm{K}^2]$  ($\ell\leq 30$)", False),
        (axes[0, 1], "EE", 32, r"$C^{EE}(\theta)\ [\mu\mathrm{K}^2]$  (scalar, $\ell\leq 32$)", False),
        (axes[1, 0], "TE", 32, r"$C^{TE}(\theta)\ [\mu\mathrm{K}^2]$  ($\ell\leq 32$)", False),
        (axes[1, 1], "TQ", 32, r"$C^{TQ}(\theta)\ [\mu\mathrm{K}^2]$  ($\ell\leq 32$)", True),
    ]
    for ax, sp, lm, ylab, is_tq in specs:
        def eval_curve(cl_arr):
            y = np.zeros_like(x)
            for l in range(2, lm + 1):
                w = (2 * l + 1) / (4 * np.pi)
                if is_tq:
                    w /= math.sqrt((l + 2) * (l + 1) * l * (l - 1))
                    y += w * cl_arr[l] * lpmv(2, l, x)
                else:
                    y += w * cl_arr[l] * eval_legendre(l, x)
            return y
        ck_th = "TE" if is_tq else sp
        ax.axvspan(60, 180, color="#f2f2f2", alpha=0.85, zorder=0)
        ax.axhline(0, color="gray", lw=0.6)
        ax.plot(th_deg, eval_curve(cl_th[ck_th]), "k--", lw=1.3, label=r"Planck 2018 $\Lambda$CDM")
        ax.plot(th_deg, eval_curve(np.array(sm["cl_obs"][ck_th])), color="#1f77b4", lw=1.4, label="PR3 SMICA HM")
        ax.plot(th_deg, eval_curve(np.array(res["pipelines"]["pr3_comm_hm"]["cl_obs"][ck_th])),
                color="#ff7f0e", lw=1.0, alpha=0.85, label="PR3 Comm HM")
        if sp in ("EE", "TE", "TQ"):
            ax.plot(th_deg, eval_curve(np.array(res["pipelines"]["pr4_100x143_common"]["cl_obs_smicaT"][ck_th])),
                    color="#8c564b", lw=1.2, alpha=0.9, label="PR4 100×143 TF-cal (com)")
            ax.plot(th_deg, eval_curve(np.array(res["pipelines"]["pr4_100x143_lollipop"]["cl_obs_smicaT"][ck_th])),
                    color="#d62728", lw=1.3, alpha=0.95, label="PR4 100×143 TF-cal (Lol)")
        ax.set_ylabel(ylab)
        if ax in (axes[1, 0], axes[1, 1]):
            ax.set_xlabel(r"Angular separation $\theta$ [deg]")
        ax.legend(fontsize=7.0, loc="best")
    fig.suptitle(r"Reconstructed angular two-point correlation functions (shaded: $S_{1/2}$ range $\theta\geq 60^\circ$)", y=0.99)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_ctheta.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: Convergence & Sensitivity (lmax, sky coverage, tau)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.8))
    ax = axes[0]
    mns = res["convergence"]["master_nside"]
    for ns_k, col, lms in [("ns16", "#1f77b4", [10, 15, 20, 32]),
                           ("ns32", "#ff7f0e", [10, 15, 20, 32, 40, 48]),
                           ("ns64", "#2ca02c", [10, 15, 20, 32, 40, 48])]:
        vals = [mns[ns_k]["lmax_table"][str(l)]["TE"] for l in lms]
        ax.plot(lms, vals, "o-", color=col, label=f"TE MASTER {ns_k}")
    if ec is not None and "pr4_100x143_lollipop" in ec["cum_lmax"]:
        cm = ec["cum_lmax"]["pr4_100x143_lollipop"]
        ax.plot(cm["lmax"], cm["TE"], "s--", ms=3, color="#d62728", label="TE xQML PR4 (Lol)")
    ax.axvline(32, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"$\ell_{\max}$")
    ax.set_ylabel(r"$S_{1/2}^{TE}\ [\mu\mathrm{K}^4]$")
    ax.set_title(r"Convergence in $\ell_{\max}$ and $N_{\rm side}$")
    ax.legend(fontsize=7.2)

    ax = axes[1]
    ms_items = [("hm_common", res["pipelines"]["pr3_smica_hm"])] + list(res["masks_sweep"].items())
    fskys = [it[1]["fsky_p"] for it in ms_items]
    order = np.argsort(fskys)
    fskys = [fskys[i] for i in order]
    for sk, col, lbl in [("EE_scal_32", "#1f77b4", "EE scalar (2..32)"),
                         ("EE_scal_3_32", "#9467bd", "EE scalar (3..32)"),
                         ("TE_32", "#d62728", "TE (2..32)"),
                         ("EE_loc_3_10", "#2ca02c", "EE local (3..10)")]:
        ys = [ms_items[i][1]["cond_gcr_masked"][sk]["pte_gt_pct"] for i in order]
        ax.plot(fskys, ys, "o-", color=col, label=lbl)
    ax.axhline(50, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"Polarization sky fraction $f_{\rm sky}$")
    ax.set_ylabel(r"$T$-constrained PTE ($S>S_{\rm obs}$) [%]")
    ax.set_ylim(-2, 102)
    ax.set_title("Sky-coverage sensitivity (SMICA HM)")
    ax.legend(fontsize=7.0)

    ax = axes[2]
    ts = res["tau_sweep"]
    taus = sorted(float(k) for k in ts)
    for sk, col, lbl in [("EE_scal_32", "#1f77b4", "EE scalar (2..32)"),
                         ("TE_32", "#d62728", "TE (2..32)"),
                         ("EE_loc_3_10", "#2ca02c", "EE local (3..10)")]:
        ys = [ts[f"{t:.4f}"]["cond_gcr_masked"][sk]["pte_gt_pct"] for t in taus]
        ax.plot(taus, ys, "o-", color=col, label=lbl)
    ax.axvline(0.0544, color="gray", ls=":", lw=0.9, label=r"$\tau=0.0544$")
    ax.set_xlabel(r"Reionization optical depth $\tau$")
    ax.set_ylabel(r"$T$-constrained PTE ($S>S_{\rm obs}$) [%]")
    ax.set_ylim(-2, 102)
    ax.set_title(r"Sensitivity to $\tau$ (bump scaling)", fontsize=10.5)
    ax.legend(fontsize=7.0)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_sensitivity_convergence.png"), bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)

    print("Saved 4 figures to", FIG_DIR)


if __name__ == "__main__":
    main()
