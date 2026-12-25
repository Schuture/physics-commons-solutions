#!/usr/bin/env python3
"""
Master reproduction script for PC-001033:
  "Lepton universality tests in charged- and neutral-current beauty decays"

Runs:
  1. cc_formfactors_and_eft.py -> results/cc_results.json
  2. nc_bsll_global_fit.py     -> results/nc_results.json
  3. Generates 4 summary figures in figures/

Usage (single core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    <path> submission/PC-001033/run_all.py
Pass --plots-only to regenerate figures from existing results/*.json.
"""

import argparse
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RES = HERE / "results"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def cov_ellipse(ax, mean, cov2, scale=1.515, **kwargs):
    """scale=1.515 for 2D 68.3% CL (sqrt(2.30)), 2.448 for 95% CL (sqrt(5.99))."""
    vals, vecs = np.linalg.eigh(cov2)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2.0 * scale * np.sqrt(np.maximum(vals, 0.0))
    el = Ellipse(xy=mean, width=w, height=h, angle=theta, **kwargs)
    ax.add_patch(el)
    return el


def make_figures():
    cc_in = json.load(open(DATA / "cc_inputs.json"))
    cc = json.load(open(RES / "cc_results.json"))
    nc_in = json.load(open(DATA / "nc_inputs.json"))
    nc = json.load(open(RES / "nc_results.json"))

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11,
        "legend.fontsize": 8.2,
        "figure.dpi": 160,
        "savefig.bbox": "tight",
    })

    # ------------------------------------------------------------------
    # Figure 1: CC R(D)-R(D*) plane + 7 FF x 4 dataset tension heatmap
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.2), gridspec_kw={"width_ratios": [1.18, 1.0]})
    ds_styles = [
        ("Published_nominal", "Published nominal (10)", "#1b4f72", "-", 0.20),
        ("Published_no_BaBar", "Published, no BaBar (8)", "#117864", "--", 0.14),
        ("Pub_plus_BaBarSL_prelim", "Pub + BaBar SL prelim (11)", "#b03a2e", "-.", 0.14),
        ("Pub_plus_all_prelim", "Pub + all 3 prelims (13)", "#7d3c98", ":", 0.10),
    ]
    for key, label, col, ls, alpha in ds_styles:
        g = cc["gls_results"][key]
        mu = np.array(g["mu"][:2])
        sd = np.array(g["sd"][:2])
        r12 = g["corr"][0][1]
        cov2 = np.array([[sd[0] ** 2, r12 * sd[0] * sd[1]],
                         [r12 * sd[0] * sd[1], sd[1] ** 2]])
        cov_ellipse(ax1, mu, cov2, scale=1.515, facecolor=col, edgecolor=col,
                    alpha=alpha, lw=1.6, linestyle=ls, label=f"{label} (68%)")
        cov_ellipse(ax1, mu, cov2, scale=1.515, facecolor="none", edgecolor=col,
                    lw=1.6, linestyle=ls)
        ax1.plot(mu[0], mu[1], marker="o", color=col, ms=4.8, zorder=5)

    # 7 SM/FF scenario points
    sm_order = [
        ("BLPRXP_2022", "BLPRXP 22", "^", "#d35400"),
        ("HQE_2025_LQCD_QCDSR", "HQE25 LQCD+SR", "s", "#e67e22"),
        ("HFLAV_2026_arith", "HFLAV 26.2", "*", "#000000"),
        ("FLAG_2024_2p1", "FLAG24 (2+1)", "D", "#2980b9"),
        ("HQE_2025_LQCD", "HQE25 LQCD", "v", "#27ae60"),
        ("DM_2024_LQCD", "DM 24 LQCD", "P", "#8e44ad"),
        ("FLAG_2024_2p1p1_mixed", "FLAG24 mixed", "X", "#7f8c8d"),
    ]
    for sk, slbl, mk, col in sm_order:
        s = cc_in["sm_scenarios"][sk]
        ax1.errorbar(s["RD"][0], s["RDstar"][0], xerr=s["RD"][1], yerr=s["RDstar"][1],
                     fmt=mk, color=col, ms=7 if mk == "*" else 5.5, capsize=2.2, lw=1.1,
                     label=f"SM: {slbl}", zorder=6)

    # EFT shift arrows from HFLAV 2026 SM
    bp = cc["best_fit_predictions"]
    x0, y0 = bp["SM"]["RD"], bp["SM"]["RDstar"]
    for ek, elbl, col in [("C_VL_best", r"$C_{VL}$", "#1b4f72"),
                          ("C_SR_best", r"$C_{SR}$", "#c0392b"),
                          ("C_T_best", r"$C_T$", "#16a085")]:
        x1, y1 = bp[ek]["RD"], bp[ek]["RDstar"]
        ax1.annotate("", xy=(x1, y1), xytext=(x0, y0),
                     arrowprops=dict(arrowstyle="->", color=col, lw=1.35, alpha=0.85))
        ax1.text(x1 + 0.002, y1 + (0.003 if ek != "C_T_best" else 0.002), elbl, color=col, fontsize=8.5, fontweight="bold")

    ax1.set_xlabel(r"$R(D)$")
    ax1.set_ylabel(r"$R(D^*)$")
    ax1.set_xlim(0.275, 0.408)
    ax1.set_ylim(0.238, 0.314)
    ax1.set_title(r"Charged-Current $R(D)$--$R(D^*)$ Plane (68% CL)")
    ax1.grid(alpha=0.25)
    ax1.legend(loc="upper left", ncol=2, fontsize=6.9, frameon=True, framealpha=0.9)

    # Right panel: heatmap
    ds_keys = ["Published_nominal", "Published_no_BaBar", "Pub_plus_BaBarSL_prelim", "Pub_plus_all_prelim"]
    ds_lbls = ["Pub.\nnom.", "Pub.\nno BaBar", "Pub.+\nBaBarSL*", "Pub.+\nall prelim*"]
    sm_keys = [k for k, _, _, _ in sm_order]
    sm_lbls = [l for _, l, _, _ in sm_order]
    mat = np.array([[cc["sm_matrix"][d][s]["3D_sigma"] for d in ds_keys] for s in sm_keys])
    im = ax2.imshow(mat, cmap="YlOrRd", vmin=0.5, vmax=4.3, aspect="auto")
    for i in range(len(sm_keys)):
        for j in range(len(ds_keys)):
            v2 = cc["sm_matrix"][ds_keys[j]][sm_keys[i]]["2D_sigma"]
            val = mat[i, j]
            tc = "white" if val > 2.9 else "black"
            ax2.text(j, i, f"{val:.2f}σ\n({v2:.2f})", ha="center", va="center", color=tc, fontsize=7.8)
    ax2.set_xticks(range(len(ds_lbls)))
    ax2.set_xticklabels(ds_lbls)
    ax2.set_yticks(range(len(sm_lbls)))
    ax2.set_yticklabels(sm_lbls)
    ax2.set_title(r"3D SM Tension $Z_{\rm SM}$ (2D in parens)")
    cb = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cb.set_label(r"$Z_{\rm SM}$ [$\sigma$]")

    fig.tight_layout()
    fig.savefig(FIG / "cc_rd_rdst_plane.png")
    fig.savefig(FIG / "cc_rd_rdst_plane.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 2: CC correlation sweep, LOCO, and EFT 1D pulls
    # ------------------------------------------------------------------
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.3))
    f_vals = sorted([float(k.split("_")[1]) for k in cc["corr_scan"].keys()])
    z_vals = [cc["corr_scan"][f"f_{f:.2f}"]["Z_SM"] for f in f_vals]
    rd_vals = [cc["corr_scan"][f"f_{f:.2f}"]["mu"][0] for f in f_vals]
    rd_errs = [cc["corr_scan"][f"f_{f:.2f}"]["sd"][0] for f in f_vals]
    ax1.plot(f_vals, z_vals, "o-", color="#1b4f72", lw=1.8, label=r"$Z_{\rm SM}$ (3D, HFLAV)")
    ax1.axhline(3.0, color="gray", ls="--", lw=0.9, alpha=0.7)
    ax1.set_xlabel(r"Cross-exp. FF/$D^{**}$ syst. corr. $f_{\rm corr}$")
    ax1.set_ylabel(r"$Z_{\rm SM}$ [$\sigma$]", color="#1b4f72")
    ax1.tick_params(axis="y", labelcolor="#1b4f72")
    ax1.set_ylim(0.8, 4.1)
    ax1b = ax1.twinx()
    ax1b.errorbar(f_vals, rd_vals, yerr=rd_errs, fmt="s--", color="#b03a2e", lw=1.3, ms=4, capsize=2.5, label=r"$R(D)$")
    ax1b.set_ylabel(r"$R(D)$ GLS mean", color="#b03a2e")
    ax1b.tick_params(axis="y", labelcolor="#b03a2e")
    ax1b.set_ylim(0.285, 0.395)
    ax1.set_title("Shared-Syst. Correlation Sweep")
    ax1.grid(alpha=0.25)

    # Panel 2: LOCO
    loco_items = [
        ("Nominal\n(all 10)", cc["gls_results"]["Published_nominal"]["SM_HFLAV"]["sigma"], "#1b4f72"),
        ("Drop\nBaBar", cc["loco"]["drop_BaBar"]["Z_SM"], "#b03a2e"),
        ("Drop\nBelle II", cc["loco"]["drop_Belle II"]["Z_SM"], "#2980b9"),
        ("Drop\nLHCb", cc["loco"]["drop_LHCb"]["Z_SM"], "#27ae60"),
        ("Drop\nBelle", cc["loco"]["drop_Belle"]["Z_SM"], "#d35400"),
    ]
    xs = np.arange(len(loco_items))
    bars = ax2.bar(xs, [x[1] for x in loco_items], color=[x[2] for x in loco_items], width=0.62, edgecolor="black", lw=0.6)
    for b, (_, v, _) in zip(bars, loco_items):
        ax2.text(b.get_x() + b.get_width() / 2, v + 0.08, f"{v:.2f}σ", ha="center", va="bottom", fontsize=8.3)
    ax2.axhline(3.0, color="gray", ls="--", lw=0.9, alpha=0.7)
    ax2.set_xticks(xs)
    ax2.set_xticklabels([x[0] for x in loco_items], fontsize=8.2)
    ax2.set_ylabel(r"$Z_{\rm SM}$ (HFLAV 26.2) [$\sigma$]")
    ax2.set_ylim(0, 4.15)
    ax2.set_title("Leave-One-Collaboration-Out")
    ax2.grid(axis="y", alpha=0.25)

    # Panel 3: 1D WET pulls
    wc_list = [("C_VL_real", r"$C_{VL}$"), ("C_VR_real", r"$C_{VR}$"), ("C_SL_real", r"$C_{SL}$"),
               ("C_SR_real", r"$C_{SR}$"), ("C_T_real", r"$C_T$"),
               ("R2_SL_eq_p4rT", r"real $R_2$"), ("S1_SL_eq_m4rT", r"real $S_1$")]
    ys = np.arange(len(wc_list))
    offsets = [-0.24, -0.08, 0.08, 0.24]
    configs = [
        ("Published_nominal", "BLPRXP_2022", "Pub + BLPRXP", "#d35400"),
        ("Published_nominal", "HFLAV_2026_arith", "Pub + HFLAV26", "#1b4f72"),
        ("Published_nominal", "HQE_2025_LQCD", "Pub + HQE25", "#27ae60"),
        ("Pub_plus_BaBarSL_prelim", "HFLAV_2026_arith", "+BaBarSL* + HFLAV", "#b03a2e"),
    ]
    for off, (dn, sn, lbl, col) in zip(offsets, configs):
        pulls = [cc["eft_fits"][dn][sn]["1D_real"][wk]["pull"] for wk, _ in wc_list]
        ax3.barh(ys + off, pulls, height=0.15, color=col, label=lbl)
    ax3.axvline(3.0, color="gray", ls="--", lw=0.9, alpha=0.7)
    ax3.set_yticks(ys)
    ax3.set_yticklabels([w[1] for w in wc_list])
    ax3.invert_yaxis()
    ax3.set_xlabel(r"$\sqrt{\Delta\chi^2}$ Pull over SM [$\sigma$]")
    ax3.set_xlim(0, 5.1)
    ax3.set_title("1D Real WET / Leptoquark Pulls")
    ax3.grid(axis="x", alpha=0.25)
    ax3.legend(loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2, fontsize=7.4, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(FIG / "cc_systematics_and_eft.png")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 3: All 18 NC LFU ratios normalized to SM prediction
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(9.6, 6.8))
    items = nc_in["lfu_ratios"]
    lfu_sm = nc["checks"]["lfu_sm"]
    n_it = len(items)
    y_pos = np.arange(n_it)
    exp_colors = {"LHCb": "#1b4f72", "CMS": "#b03a2e", "Belle": "#117864"}

    ax.axvline(1.0, color="black", lw=1.2, ls="--", zorder=1)
    for i, it in enumerate(items):
        sm_v = lfu_sm[it["id"]]
        qe = it["qed_sm_err"]
        hi = math.sqrt(it["stat_hi"] ** 2 + it["syst_hi"] ** 2 + qe ** 2)
        lo = math.sqrt(it["stat_lo"] ** 2 + it["syst_lo"] ** 2 + qe ** 2)
        val = it["val"]
        if it["obs"] == "R":
            r_c = val / sm_v
            e_hi = hi / sm_v
            e_lo = lo / sm_v
        else:
            # Convert R^-1 directly to R for visual comparison (note fit uses exact R^-1!)
            r_c = (1.0 / val) / sm_v
            e_hi = (lo / (val * (val - lo))) / sm_v if val > lo else 0.5
            e_lo = (hi / (val * (val + hi))) / sm_v
        col = exp_colors.get(it["experiment"], "#555555")
        ax.errorbar(r_c, i, xerr=[[e_lo], [e_hi]], fmt="o", color=col, ms=5.5, capsize=2.5, lw=1.4, zorder=3)

    labels = [f"{it['id'].replace('_', ' ')}  [{it['q2_min']:.2f}–{it['q2_max']:.1f}]" for it in items]
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlabel(r"$R_X^{\rm exp} / R_X^{\rm SM}$  (fit uses exact $R_X^{-1}$ where published)")
    ax.set_xlim(0.2, 2.05)
    ax.set_title(r"All 18 Published Neutral-Current $b \to s \ell^+\ell^-$ LFU Ratios (6 Hadrons, through Apr 2026)")
    ax.grid(axis="x", alpha=0.25)
    # Legend for experiments
    for ex, col in exp_colors.items():
        ax.plot([], [], "o", color=col, label=ex)
    ax.legend(loc="lower right", frameon=True)
    sm_info = nc["lfu_only_sm"]
    ax.text(1.33, 1.3, rf"Pure LFU SM: $\chi^2/\mathrm{{dof}} = {sm_info['chi2']:.2f}/{sm_info['dof']}$ ($p = {sm_info['p']:.2f}$)",
            fontsize=8.6, bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#cccccc"))

    fig.tight_layout()
    fig.savefig(FIG / "nc_lfu_18obs_summary.png")
    fig.savefig(FIG / "nc_lfu_18obs_summary.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 4: NC sensitivity (QED, high-q2, charm-loop) + Joint MD vs DD
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2), gridspec_kw={"width_ratios": [1.15, 1.0]})
    sens_keys = [
        ("baseline_LCSR_QED1", "Baseline (18 obs, LCSR+DM)"),
        ("LQCD_only_DM", "LQCD-only DM FFs"),
        ("no_QED_err", "No QED uncertainty"),
        ("QED_err_x3", "QED uncertainty ×3"),
        ("meson_only_no_RpK", r"Meson-only (drop $R_{pK}$)"),
        ("drop_Rphi", r"Drop $R_\phi$ (3 bins)"),
        ("drop_Belle", "Drop Belle (5 bins)"),
        ("no_high_q2", r"Drop high-$q^2$ (13 obs)"),
        ("nonlocal_C9U_p1.0", r"Non-local $C_9^U = +1.0$"),
        ("nonlocal_C9U_m1.0", r"Non-local $C_9^U = -1.0$"),
        ("nonlocal_C9U_m1.5", r"Non-local $C_9^U = -1.5$"),
    ]
    ax1.axvline(0.0, color="black", ls="--", lw=1.0)
    for i, (sk, lbl) in enumerate(sens_keys):
        d = nc["lfu_sensitivity"][sk]
        b = d["best"]
        lo, hi = d["ci95"]
        col = "#b03a2e" if "nonlocal" in sk else ("#d35400" if sk == "no_high_q2" else "#1b4f72")
        ax1.errorbar(b, i, xerr=[[b - lo], [hi - b]], fmt="o", color=col, ms=5.0, capsize=3.0, lw=1.5)
    ax1.set_yticks(range(len(sens_keys)))
    ax1.set_yticklabels([x[1] for x in sens_keys], fontsize=8.4)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"$\Delta C_9^{\mu - e}$  (1D profile, 95% CL)")
    ax1.set_xlim(-0.62, 0.36)
    ax1.set_title("Pure LFU Sensitivity & Non-Local Cross-Term")
    ax1.grid(axis="x", alpha=0.25)

    # Right panel: Joint MD vs DD profiled 68% and 95% for dC9_mue and dC10_mue
    prof_order = [
        ("MD_LQCD_LCSR_DM", "MD (LQCD+LCSR)", "#1b4f72"),
        ("MD_LQCD_only_DM", "MD (LQCD-only)", "#2980b9"),
        ("MD_LCSR_plus_CMS2024", "MD (+CMS 2024)", "#117864"),
        ("DD_LQCD_LCSR_DM_C9U0", r"DD ($C_9^U\!=\!0$, LCSR)", "#b03a2e"),
        ("DD_LQCD_only_DM_C9U0", r"DD ($C_9^U\!=\!0$, LQCD)", "#e67e22"),
    ]
    ax2.axvline(0.0, color="black", ls="--", lw=1.0)
    y_offsets = []
    y_labels = []
    row = 0
    for pk, plbl, col in prof_order:
        if pk not in nc["joint_profiles"]:
            continue
        p9 = nc["joint_profiles"][pk]["dC9_mue"]
        p10 = nc["joint_profiles"][pk]["dC10_mue"]
        # Plot dC9_mue at row, dC10_mue at row+0.35
        for p, dy, mk in [(p9, -0.15, "o"), (p10, +0.15, "s")]:
            b = p["best"]
            lo68, hi68 = p["ci68"]
            lo95, hi95 = p["ci95"]
            if not (math.isnan(lo95) or math.isnan(hi95)):
                ax2.plot([lo95, hi95], [row + dy, row + dy], color=col, lw=1.3, alpha=0.75)
            elif not math.isnan(hi95):
                ax2.plot([-1.45, hi95], [row + dy, row + dy], color=col, lw=1.3, alpha=0.75, ls="--")
                ax2.plot(-1.45, row + dy, "<", color=col, ms=4.5)
            if not (math.isnan(lo68) or math.isnan(hi68)):
                ax2.plot([lo68, hi68], [row + dy, row + dy], color=col, lw=3.6)
            ax2.plot(b, row + dy, mk, color="white", mec=col, mew=1.4, ms=5.0, zorder=4)
        y_offsets.append(row)
        y_labels.append(plbl)
        row += 1
    ax2.set_yticks(y_offsets)
    ax2.set_yticklabels(y_labels, fontsize=8.4)
    ax2.invert_yaxis()
    ax2.set_xlabel("Profiled 68% (thick) / 95% (thin) CL")
    ax2.set_xlim(-1.55, 1.65)
    ax2.set_title(r"Joint Fits: $\Delta C_9^{\mu-e}$ (○) & $\Delta C_{10}^{\mu-e}$ (□)")
    ax2.grid(axis="x", alpha=0.25)

    # Tiny legend for circle/square
    ax2.plot([], [], "o", color="white", mec="black", mew=1.3, label=r"$\Delta C_9^{\mu-e}$")
    ax2.plot([], [], "s", color="white", mec="black", mew=1.3, label=r"$\Delta C_{10}^{\mu-e}$")
    ax2.legend(loc="lower right", frameon=True)

    fig.tight_layout()
    fig.savefig(FIG / "nc_eft_and_nonlocal.png")
    fig.savefig(FIG / "nc_eft_and_nonlocal.pdf")
    plt.close(fig)
    print(f"WROTE 4 figures to {FIG}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plots-only", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    if not args.plots_only:
        for script in ["cc_formfactors_and_eft.py", "nc_bsll_global_fit.py"]:
            print(f"\n>>> Running {script} ...")
            t1 = time.time()
            subprocess.run([sys.executable, str(HERE / script)], check=True)
            print(f"<<< {script} finished in {time.time() - t1:.1f}s")
    make_figures()
    print(f"\nALL DONE in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
