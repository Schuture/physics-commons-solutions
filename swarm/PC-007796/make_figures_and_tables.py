"""
Generate publication-quality diagnostic figures and formatted summary tables from:
  - results/theory_and_synthetic.json
  - results/empirical_analysis.json
  - data/*_degrees.npz
"""

import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_fss

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(FIG_DIR, exist_ok=True)


def print_tables_and_plot():
    th_syn = json.load(open(os.path.join(RES_DIR, "theory_and_synthetic.json")))
    emp = json.load(open(os.path.join(RES_DIR, "empirical_analysis.json")))

    print("=========================================================================")
    print("TABLE 1: SYNTHETIC CONVERGENCE & PROTOCOL COMPARISON (N=5k..320k)")
    print("=========================================================================")
    syn = th_syn["synthetic_benchmark"]
    hdr = f"{'Model':16s} {'d_true':>7s} {'d_phys160':>10s} {'d_phys320':>10s} {'d_sub320':>9s} {'dE_sub320':>9s} {'-1/(g+1)':>9s} {'d_raw320':>9s} {'S_sub40':>7s} {'Cls40':>5s} {'OOS_err':>8s}"
    print(hdr)
    print("-" * len(hdr))
    for m, d in syn.items():
        if m == "qmin_sensitivity_tpl_40k":
            continue
        st = {r["N"]: r for r in d["size_table"]}
        r40 = st.get(40000, {})
        r320 = st.get(320000, {})
        p160 = d["phys_to_160k"]["d_phys"]
        p320 = d["phys_to_320k"]["d_phys"]
        oos = d.get("oos_20k_to_320k") or {}
        oos_sp = (oos.get("serafino_pruned_using_N") or {}).get("rel_err_r43", np.nan)
        print(f"{m:16s} {d['theory_d_phys']:+7.3f} {p160:+10.3f} {p320:+10.3f} "
              f"{r320.get('sub_d_pruned', np.nan):+9.3f} {r320.get('sub_dE_pruned', np.nan):+9.3f} "
              f"{r320.get('sub_theory_d', np.nan):+9.3f} {r320.get('sub_d_raw', np.nan):+9.3f} "
              f"{r40.get('sub_S', np.nan):7.2f} {str(r40.get('sub_class','?')):>5s} {oos_sp:+7.1%}")

    print("\n=========================================================================")
    print("TABLE 2: EMPIRICAL 5-DOMAIN PROTOCOL-ROBUST CLASSIFICATION (17 FAMILIES)")
    print("=========================================================================")
    hdr2 = (f"{'Domain':14s} {'Family':15s} {'N_ratio':>7s} {'beta':>5s} {'d_phys':>8s} {'d_norm':>8s} "
            f"{'d_kmax':>7s} {'rmseP':>6s} {'d_sub':>7s} {'dE_sub':>7s} {'-1/g+1':>7s} {'S_sub':>6s} {'ClsS':>4s} {'Class_Phys':24s}")
    print(hdr2)
    print("-" * len(hdr2))
    domain_order = ["Technological", "Informational", "Social", "Biological", "Transportation"]
    sorted_fams = sorted(emp.values(), key=lambda x: (domain_order.index(x["domain"]), x["family_id"]))
    for f in sorted_fams:
        pf = f["phys_fss"]
        ls = f["latest_subsample"] or {}
        print(f"{f['domain']:14s} {f['family_id']:15s} {pf['N_ratio']:7.1f} {pf['beta_dens']:5.2f} "
              f"{pf['d_phys']:+8.3f} {pf['d_norm']:+8.3f} {pf['d_kmax']:+7.3f} {pf['rmse_phys_fixed']:6.3f} "
              f"{ls.get('d_pruned', np.nan):+7.3f} {ls.get('dE_pruned', np.nan):+7.3f} "
              f"{ls.get('theory_d_pruned', np.nan):+7.3f} {ls.get('S_pruned', np.nan):6.2f} "
              f"{str(ls.get('serafino_class', '-')):>4s} {f['empirical_class']:24s}")

    # -------------------------------------------------------------------------
    # FIGURE 1: Theorem 2 Verification across ALL 17 real families + synthetic models
    # Panel A: d_sub vs -1/(gamma+1)  |  Panel B: dE_sub vs d_sub (showing gamma<1 bend at -1/2!)
    # Panel C: d_sub vs TRUE d_phys (zero correlation / systematic mismatch!)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    dom_colors = {
        "Technological": "#1f77b4", "Informational": "#ff7f0e",
        "Social": "#2ca02c", "Biological": "#d62728", "Transportation": "#9467bd",
    }

    # Panel A: d_sub vs gamma_mle + 1
    ax = axes[0]
    g_line = np.linspace(0.4, 8.0, 200)
    ax.plot(g_line + 1.0, -1.0 / (g_line + 1.0), "k-", lw=2, label=r"Theorem 2: $d_{\mathrm{sub}} = -(\gamma+1)^{-1}$")
    for f in sorted_fams:
        ls = f["latest_subsample"]
        if ls and np.isfinite(ls["d_pruned"]) and ls["gamma_mle"] < 8.0:
            ax.errorbar(ls["gamma_mle"] + 1.0, ls["d_pruned"], yerr=ls["d_pruned_err"],
                        fmt="o", color=dom_colors[f["domain"]], ms=6, capsize=2, alpha=0.9)
    # Synthetic fixed-cutoff TPL markers
    for m_key, lbl in [("tpl_fixed_g15", "Fixed-cutoff TPL ($K_c=150$)"),
                       ("tpl_fixed_kc1500", "Fixed-cutoff TPL ($K_c=1500$)"),
                       ("tpl_fixed_g07", "Fixed-cutoff TPL ($\\gamma=0.7$)")]:
        if m_key in syn:
            r40 = [r for r in syn[m_key]["size_table"] if r["N"] == 40000][0]
            ax.scatter(r40["gamma_csn"] + 1.0, r40["sub_d_pruned"], marker="*", s=140, color="black", zorder=5)
    ax.set_xscale("log")
    ax.set_xlabel(r"MLE exponent $\alpha = \gamma + 1$")
    ax.set_ylabel(r"Serafino pruned subsample exponent $d_{\mathrm{sub}}$")
    ax.set_title("(a) Subsample $d_{\\mathrm{sub}}$ follows $-(\\gamma+1)^{-1}$ tautology")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")

    # Panel B: dE_sub vs d_sub (showing piecewise saturation at dE = -1/2 for gamma < 1!)
    ax = axes[1]
    d_grid = np.linspace(-0.85, -0.05, 200)
    ax.plot(d_grid, d_grid, "k--", lw=1.2, alpha=0.6, label=r"$d_E = d$ ($\gamma > 1$)")
    ax.plot(d_grid, np.maximum(d_grid, -0.5), "k-", lw=2.0, label=r"Theorem 2: $d_{E,\mathrm{sub}} = -\min((\gamma+1)^{-1}, 1/2)$")
    for f in sorted_fams:
        ls = f["latest_subsample"]
        if ls and np.isfinite(ls["d_pruned"]) and np.isfinite(ls["dE_pruned"]):
            ax.scatter(ls["d_pruned"], ls["dE_pruned"], color=dom_colors[f["domain"]], s=45, zorder=4)
    if "tpl_fixed_g07" in syn:
        r40 = [r for r in syn["tpl_fixed_g07"]["size_table"] if r["N"] == 40000][0]
        ax.scatter(r40["sub_d_pruned"], r40["sub_dE_pruned"], marker="*", s=160, color="black", zorder=6, label="Fixed-cutoff $\\gamma=0.7$ ($d_E \\to -0.5$)")
    ax.set_xlabel(r"$d_{\mathrm{sub}}$ (pruned $n^*$)")
    ax.set_ylabel(r"$d_{E,\mathrm{sub}}$ (pruned $E^*$)")
    ax.set_title("(b) Exact $d_E$ saturation at $-1/2$ for $\\gamma < 1$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")

    # Panel C: True physical d_phys vs Serafino d_sub (diagonal = protocol consistency!)
    ax = axes[2]
    ax.plot([-1.0, 0.2], [-1.0, 0.2], "k--", lw=1.5, label=r"Protocol consistency ($d_{\mathrm{sub}} = d_{\mathrm{phys}}$)")
    ax.axvline(0.0, color="gray", lw=1.0, ls=":")
    plotted_doms = set()
    for f in sorted_fams:
        ls = f["latest_subsample"]
        pf = f["phys_fss"]
        if ls and np.isfinite(ls["d_pruned"]) and np.isfinite(pf["d_phys"]):
            dom = f["domain"]
            lbl = dom if dom not in plotted_doms else None
            plotted_doms.add(dom)
            ax.errorbar(pf["d_phys"], ls["d_pruned"], xerr=pf["d_phys_err"], yerr=ls["d_pruned_err"],
                        fmt="o", color=dom_colors[dom], ms=6, capsize=2, label=lbl)
            ax.annotate(f["family_id"].replace("_", " "), (pf["d_phys"], ls["d_pruned"]),
                        fontsize=6.5, xytext=(3, 2), textcoords="offset points", alpha=0.8)
    for m_key, m_lbl in [("tpl_fixed_kc1500", "TPL $K_c=1500$"), ("ba_m5", "BA"), ("cm_natural_g22", "CM $\\gamma=2.2$")]:
        if m_key in syn:
            r40 = [r for r in syn[m_key]["size_table"] if r["N"] == 40000][0]
            dp = syn[m_key]["phys_to_320k"]["d_phys"]
            ax.scatter(dp, r40["sub_d_pruned"], marker="*", s=130, color="black", zorder=6)
            ax.annotate(m_lbl, (dp, r40["sub_d_pruned"]), fontsize=7, fontweight="bold", xytext=(4, -8), textcoords="offset points")
    ax.set_xlabel(r"True physical growth / multi-size exponent $d_{\mathrm{phys}}$")
    ax.set_ylabel(r"Serafino subsample exponent $d_{\mathrm{sub}}$")
    ax.set_title("(c) Subsample $d_{\\mathrm{sub}}$ vs. true physical $d_{\\mathrm{phys}}$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower left")

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_theorem_and_protocol_mismatch.png"), dpi=180)
    plt.close()

    # -------------------------------------------------------------------------
    # FIGURE 2: Out-of-Sample Tail Prediction Errors (Serafino vs Static Null)
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(10.5, 5.0))
    labels_oos, err_ser_N, err_raw_N, err_static = [], [], [], []
    for f in sorted_fams:
        oos = f.get("oos_prediction")
        if oos and oos.get("valid") and oos.get("serafino_pruned_using_N") and oos.get("raw_subsample_using_N"):
            labels_oos.append(f"{f['family_id']}\n({oos['N_ratio']:.1f}x)")
            err_ser_N.append(abs(oos["serafino_pruned_using_N"]["rel_err_r43"]) * 100.0)
            err_raw_N.append(abs(oos["raw_subsample_using_N"]["rel_err_r43"]) * 100.0)
            err_static.append(abs(oos["static_null_d0"]["rel_err_r43"]) * 100.0)
    if labels_oos:
        x = np.arange(len(labels_oos))
        w = 0.27
        ax.bar(x - w, err_ser_N, width=w, label="Serafino pruned subsample ($d_{\\mathrm{sub}}$)", color="#d62728")
        ax.bar(x, err_raw_N, width=w, label="Raw induced subsample ($d_{\\mathrm{raw}} \\approx -1$)", color="#ff7f0e")
        ax.bar(x + w, err_static, width=w, label="Static no-growth baseline ($d = 0$)", color="#1f77b4")
        ax.set_yscale("log")
        ax.set_xticks(x)
        ax.set_xticklabels(labels_oos, rotation=40, ha="right", fontsize=8)
        ax.set_ylabel(r"Absolute relative error in $\langle k^4\rangle / \langle k^3\rangle$ (%)")
        ax.set_title("Out-of-sample upper-tail prediction error ($N_1 \\to N_{\\max}$ across empirical families)")
        ax.axhline(50.0, color="gray", ls="--", lw=1, alpha=0.6)
        ax.legend(fontsize=8.5)
        ax.grid(True, axis="y", alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(FIG_DIR, "fig2_oos_prediction_errors.png"), dpi=180)
    plt.close()

    print(f"\nSaved figures to {FIG_DIR}/")


if __name__ == "__main__":
    print_tables_and_plot()
