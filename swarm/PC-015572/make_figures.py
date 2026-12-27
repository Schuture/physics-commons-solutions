#!/usr/bin/env python3
"""Generate summary figures for PC-015572 from results_*.json."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)


def main():
    ev = json.loads((HERE / "results_evalues.json").read_text())
    d15 = json.loads((HERE / "results_desi15_psd.json").read_text())
    mk = json.loads((HERE / "results_synthetic_mocks.json").read_text())

    # Figure 1: DR1+DR2 combined e-values across all 4 Planck columns (released vs Table IV)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.2), sharey=True)
    bg_keys = ["c_bao", "a_mixed", "b_lens", "d_cmb"]
    bg_labels = ["(c) +lens+BAO\n(self-cons.)", "(a) Baseline\n(mixed)", "(b) +lensing\n(self-cons.)", "(d) CMB-only\n(self-cons.)"]
    stat_defs = [
        ("eq", "Equal avg (M1+M2)/2", "#1f77b4", "o"),
        ("M2", "DR2 alone", "#333333", "s"),
        ("nest", "Matrix nested Σ12=C2M", "#2ca02c", "D"),
        ("desi", "DESI check (reg.)", "#9467bd", "^"),
        ("pb_gam", "Per-bin γb C2M,b min", "#ff7f0e", "v"),
        ("1f_min", "1-frac min (α1 C1M)", "#d62728", "P"),
    ]
    for ax, dataset_key, title in [
        (axes[0], "released_cov_30x30", "Released Likelihood Covariance (30×30)"),
        (axes[1], "tableIV_cov_30x30", "DR2 Table IV Summary Covariance (30×30)"),
    ]:
        x = np.arange(len(bg_keys))
        ax.axhline(20.0, color="crimson", ls="--", lw=1.3, label="Threshold 20 (α=0.05)")
        for j, (sk, sl, col, mk_sym) in enumerate(stat_defs):
            vals = []
            for bk in bg_keys:
                r = ev[dataset_key][bk]
                if sk == "eq":
                    vals.append(r["model_free"]["equal_avg"])
                elif sk == "M2":
                    vals.append(r["model_free"]["M_DR2"])
                elif sk == "nest":
                    vals.append(r["exact_nested_C2M"]["M_exact_nested"])
                elif sk == "desi":
                    vals.append(r["desi_completions"]["regression_C1_diagA"]["M"])
                elif sk == "pb_gam":
                    vals.append(r["per_bin_worst_case"]["scaled_nested_C2M_gamma_0_1"]["M_min"])
                elif sk == "1f_min":
                    vals.append(r["one_fraction"]["M_min"])
            off = (j - 2.5) * 0.10
            ax.plot(x + off, vals, linestyle="", marker=mk_sym, color=col, markersize=7.5, label=sl)
        ax.set_yscale("log")
        ax.set_xticks(x)
        ax.set_xticklabels(bg_labels, fontsize=9)
        ax.set_title(title, fontsize=11)
        ax.grid(axis="y", alpha=0.3, which="both")
        ax.set_ylim(2.0, 2.5e4)
    axes[0].set_ylabel("Combined e-value M (log scale)", fontsize=10.5)
    axes[1].legend(fontsize=8.2, loc="upper left", frameon=True)
    fig.suptitle("DESI DR1+DR2 Combined E-values Across Planck 2018 Columns & Covariance Products", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG / "fig1_planck_and_models.png", dpi=160)
    plt.close(fig)

    # Figure 2: Canonical-correlation caps + pipeline offset tolerances + grid convergence
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4))
    ax = axes[0]
    rhos = sorted(float(r) for r in ev["released_cov_30x30"]["a_mixed"]["canonical_caps"].keys())
    for bk, lab, col in [("c_bao", "(c) +lens+BAO", "#1f77b4"), ("a_mixed", "(a) Baseline", "#222222"),
                         ("b_lens", "(b) +lensing", "#2ca02c"), ("d_cmb", "(d) CMB-only", "#d62728")]:
        cc = ev["released_cov_30x30"][bk]["canonical_caps"]
        ax.plot(rhos, [cc[f"{r:.2f}"]["full_min"] for r in rhos], "-o", color=col, ms=4.5, label=f"{lab} (full)")
        ax.plot(rhos, [cc[f"{r:.2f}"]["block_diag_min"] for r in rhos], "--", color=col, lw=1.0, alpha=0.7)
    ax.axhline(20.0, color="crimson", ls=":", lw=1.2)
    ax.axvline(0.709, color="gray", ls="-.", lw=0.9, label="α1=1/3 max σ=0.709")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 3e4)
    ax.set_xlabel("Canonical-correlation cap ρ")
    ax.set_ylabel("Worst-case M_joint")
    ax.set_title("PSD-Feasible Cap Bounds")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7.3, loc="lower left")

    ax = axes[1]
    b_keys = ["a_mixed", "b_lens", "d_cmb"]
    x = np.arange(len(b_keys))
    w = 0.20
    for j, (ok, ol, col) in enumerate([
        ("joint_1_3_coherent_11", "1-frac (1/3) DR2-off", "#d62728"),
        ("joint_1_3_common_mode_11", "1-frac (1/3) common", "#ff7f0e"),
        ("joint_nested_C2M_coherent_11", "Nested C2M DR2-off", "#2ca02c"),
        ("joint_desi_reg_coherent_11", "DESI check DR2-off", "#9467bd"),
    ]):
        offs = [ev["released_cov_30x30"][bk]["offsets"][ok] for bk in b_keys]
        vals = [o["b_star"] for o in offs]
        bdirs = [o["b_direct_to_20"] for o in offs]
        xpos = x + (j - 1.5) * w
        ax.bar(xpos, vals, width=w * 0.88, color=col, alpha=0.85, label=ol)
        for xp, v0, vd in zip(xpos, vals, bdirs):
            ax.plot([xp, xp], [v0, vd], color=col, ls=":", lw=1.0, alpha=0.75)
        ax.plot(xpos, bdirs, linestyle="", marker="o", mfc="white", mec=col, mew=1.6, markersize=5.8)
    ax.plot([], [], linestyle="", marker="o", mfc="white", mec="#333333", mew=1.6, markersize=5.8,
            label="Direct shift b_dir (M_obs=20)")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(["(a) Mixed", "(b) +lens", "(d) CMB-only"])
    ax.set_ylim(0.005, 1.8)
    ax.set_ylabel("Offset size (σ_DR2, log scale)")
    ax.set_title("Calib. Tolerance b* (bars) vs\nDirect Shift b_dir to M=20 (circles)")
    ax.grid(axis="y", alpha=0.3, which="both")
    ax.legend(fontsize=6.5, loc="upper left", ncol=2, frameon=True, columnspacing=0.8, handletextpad=0.4)

    ax = axes[2]
    lin = [r for r in ev["convergence"] if r["kind"] == "linspace"]
    mid = [r for r in ev["convergence"] if r["kind"] == "midpoint"]
    gau = [r for r in ev["convergence"] if r["kind"] == "gauss"]
    ax.plot([r["n"] for r in lin], [r["M_DR2"] for r in lin], "-o", color="#d62728", label="linspace (2607.28918)")
    ax.plot([r["n"] for r in mid], [r["M_DR2"] for r in mid], "-s", color="#1f77b4", label="midpoint")
    ax.plot([r["n"] for r in gau], [r["M_DR2"] for r in gau], "-^", color="#2ca02c", label="Gauss-Legendre")
    ax.axhline(gau[-1]["M_DR2"], color="#2ca02c", ls=":", lw=1.0)
    ax.set_xscale("log")
    ax.set_xlabel("Grid points per axis n (total G=n²)")
    ax.set_ylabel("M_DR2 (baseline a)")
    ax.set_title("Prior Quadrature Convergence")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7.8, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "fig2_caps_and_offsets.png", dpi=160)
    plt.close(fig)

    # Figure 3: DESI1.5 3-block PSD bridge + Synthetic Mock Fisher vs Mock cross-corrs
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    ax = axes[0]
    rhos_rec = [r["rho_rec"] for r in d15["psd_bridge_2x2_and_4x2"]["LRG2"]["by_rho_rec_2x2"]]
    for bn, col, off in [("LRG1", "#1f77b4", -0.008), ("LRG2", "#d62728", -0.003),
                         ("LRG3+ELG1", "#2ca02c", 0.003), ("ELG2", "#9467bd", 0.008)]:
        rows = d15["psd_bridge_2x2_and_4x2"][bn]["by_rho_rec_2x2"]
        lo = [r["r_iso_interval"][0] for r in rows]
        hi = [r["r_iso_interval"][1] for r in rows]
        ax.fill_between(np.array(rhos_rec) + off, lo, hi, color=col, alpha=0.14)
        ax.plot(np.array(rhos_rec) + off, lo, color=col, lw=1.2, ls="--")
        ax.plot(np.array(rhos_rec) + off, hi, color=col, lw=1.5, label=bn)
    ax.axhline(0.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel("Assumed DR1 pre- vs post-recon corr. ρ_rec")
    ax.set_ylabel("PSD-feasible r(q_iso^DR1, q_iso^DR2)")
    ax.set_title("3-Block PSD Bridge from DESI1.5 (100 EZmocks)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8.5, loc="lower left")

    ax = axes[1]
    scs = mk["scenarios"]
    y = np.arange(len(scs))
    r_iso_m = [r["corr_12_2x2"][0][0] for r in scs]
    r_iso_f = [r["fisher_sandwich"]["corr_12_2x2"][0][0] for r in scs]
    r_ap_m = [r["corr_12_2x2"][1][1] for r in scs]
    r_ap_f = [r["fisher_sandwich"]["corr_12_2x2"][1][1] for r in scs]
    pretty_names = {
        "S1_nested_footprint_ideal": "S1 Nested footprint",
        "S2_thinned_completeness_ideal": "S2 Thinned completeness",
        "S3_LRG2_hybrid_smin50to60_NL": "S3 LRG2 s_min 50→60 +NL",
        "S4_LRG2_hybrid_smin50to60_lin": "S4 LRG2 s_min 50→60 lin",
        "S5_prerecon_DR1_vs_postrecon_DR2": "S5 Pre-DR1 vs post-DR2",
        "S6_same_DR1_prerecon_vs_postrecon": "S6 Same-DR1 pre vs post",
        "S7_damping_mismatch_only_NL": "S7 Damping mismatch +NL",
    }
    labels = [pretty_names.get(r["name"], r["name"]) for r in scs]
    ax.scatter(r_iso_f, y + 0.14, marker="o", s=55, color="#1f77b4", label="r_iso (Fisher-sandwich)")
    ax.scatter(r_iso_m, y + 0.14, marker="x", s=55, color="#1f77b4", label="r_iso (Mock fits)")
    ax.scatter(r_ap_f, y - 0.14, marker="s", s=45, color="#d62728", label="r_AP (Fisher-sandwich)")
    ax.scatter(r_ap_m, y - 0.14, marker="+", s=65, color="#d62728", label="r_AP (Mock fits)")
    ax.axvline(0.388, color="#1f77b4", ls=":", lw=1.0, label="DESI1.5 LRG2 r_iso=0.388")
    ax.axvline(0.121, color="#d62728", ls=":", lw=1.0, label="DESI1.5 LRG2 r_AP=0.121")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0.05, 0.85)
    ax.set_xlabel("DR1–DR2 cross-correlation coefficient")
    ax.set_title("Synthetic Phase-Matched LRG2-like Mocks")
    ax.grid(axis="x", alpha=0.3)
    ax.legend(fontsize=7.1, loc="lower left", frameon=True)
    fig.tight_layout()
    fig.savefig(FIG / "fig3_desi15_and_mocks.png", dpi=160)
    plt.close(fig)
    print("Generated 3 figures in", FIG)


if __name__ == "__main__":
    main()
