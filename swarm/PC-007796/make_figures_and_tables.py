"""
Generate publication-quality diagnostic figures and formatted summary tables from:
  - results/theory_and_synthetic.json
  - results/ensemble_physical_convergence.json
  - results/empirical_analysis.json
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def print_tables_and_plot():
    th_syn = json.load(open(os.path.join(RES_DIR, "theory_and_synthetic.json")))
    ens = json.load(open(os.path.join(RES_DIR, "ensemble_physical_convergence.json")))
    emp = json.load(open(os.path.join(RES_DIR, "empirical_analysis.json")))

    print("======================================================================================================")
    print("TABLE 1: SYNTHETIC R=10 ENSEMBLE CONVERGENCE & FITTED-EXPONENT OOS BENCHMARK (N=5k..320k)")
    print("======================================================================================================")
    hdr = (f"{'Model':16s} {'d_th':>6s} {'d_phys320':>12s} {'d_40_320':>12s} {'d_sub320':>12s} "
           f"{'dE_sub320':>9s} {'d_raw320':>8s} {'S_med(cls)':>18s} {'OOS_n* gmean / med [IQR]':>30s}")
    print(hdr)
    print("-" * len(hdr))
    for m, e in ens.items():
        s320 = e["sub_320k_summary"]
        ons = e["oos_fitted_using_nstar"]
        cls = s320["class_counts"]
        cls_str = f"{s320['S_sub']['median']:.2f}({cls['SSF']}S/{cls['WSF']}W/{cls['NSF']}N)" if np.isfinite(s320["S_sub"]["median"]) else f"infeas({cls['NSF']}N)"
        iqr = ons["iqr_rel_err"]
        print(f"{m:16s} {e['theory_d_phys']:+6.3f} "
              f"{e['d_phys_ens_to_320k']:+6.3f}+-{e['d_phys_ens_to_320k_err']:.3f} "
              f"{e['d_phys_ens_40k_to_320k']:+6.3f}+-{e['d_phys_ens_40k_to_320k_err']:.3f} "
              f"{s320['d_sub']['mean']:+6.3f}+-{s320['d_sub']['std']:.3f} "
              f"{s320['dE_sub']['mean']:+9.3f} {s320['d_raw']['mean']:+8.3f} {cls_str:>18s} "
              f"{ons['gmean_rel_err']:+6.1%} / {ons['median_rel_err']:+6.1%} [{iqr[0]:+5.1%},{iqr[1]:+6.1%}]")

    print("\n======================================================================================================")
    print("TABLE 2: EMPIRICAL 5-DOMAIN PROTOCOL-ROBUST CLASSIFICATION & OOS ERRORS (17 FAMILIES)")
    print("======================================================================================================")
    domain_order = ["Technological", "Informational", "Social", "Biological", "Transportation"]
    sorted_fams = sorted(emp.values(), key=lambda x: (domain_order.index(x["domain"]), x["family_id"]))
    hdr2 = (f"{'Domain':14s} {'Family':15s} {'N_rat':>6s} {'n*_rat':>6s} {'beta':>5s} {'d_phys':>7s} {'d_norm':>7s} "
            f"{'d_sub':>7s} {'err_n* [95% CI]':>24s} {'err_N [95% CI]':>24s} {'stat':>7s}")
    print(hdr2)
    print("-" * len(hdr2))
    for f in sorted_fams:
        pf = f["phys_fss"]
        ls = f["latest_subsample"] or {}
        oos = f["oos_prediction"]
        sNS = oos["serafino_pruned_using_nstar"]
        sN = oos["serafino_pruned_using_N"]
        st = oos["static_null_d0"]
        cns = sNS["rel_err_r43_ci95"]
        cn = sN["rel_err_r43_ci95"]
        print(f"{f['domain']:14s} {f['family_id']:15s} {oos['N_ratio']:6.1f} {oos['nstar_ratio']:6.1f} {pf['beta_dens']:5.2f} "
              f"{pf['d_phys']:+7.3f} {pf['d_norm']:+7.3f} {ls.get('d_pruned', np.nan):+7.3f} "
              f"{sNS['rel_err_r43']:+6.1%}[{cns[0]:+5.0%},{cns[1]:+6.0%}] "
              f"{sN['rel_err_r43']:+6.1%}[{cn[0]:+5.0%},{cn[1]:+6.0%}] {st['rel_err_r43']:+7.1%}")

    # -------------------------------------------------------------------------
    # FIGURE 1: Proposition 2 Check across ALL 17 real families + R=10 synthetic ensemble
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.9))
    dom_colors = {
        "Technological": "#1f77b4", "Informational": "#ff7f0e",
        "Social": "#2ca02c", "Biological": "#d62728", "Transportation": "#9467bd",
    }

    # Panel A: d_sub vs gamma_mle + 1
    ax = axes[0]
    g_line = np.linspace(0.4, 8.0, 200)
    ax.plot(g_line + 1.0, -1.0 / (g_line + 1.0), "k-", lw=2,
            label=r"Prop. 2 (leading order): $d_{\mathrm{sub}} = -(\gamma+1)^{-1}$")
    for f in sorted_fams:
        ls = f["latest_subsample"]
        if ls and np.isfinite(ls["d_pruned"]) and ls["gamma_mle"] < 8.0:
            ax.errorbar(ls["gamma_mle"] + 1.0, ls["d_pruned"], yerr=ls["d_pruned_err"],
                        fmt="o", color=dom_colors[f["domain"]], ms=6, capsize=2, alpha=0.9)
    for m_key in ("tpl_fixed_g15", "tpl_fixed_kc1500", "tpl_fixed_g07"):
        if m_key in ens:
            s320 = ens[m_key]["sub_320k_summary"]
            ax.scatter(s320["gamma_csn"]["median"] + 1.0, s320["d_sub"]["mean"],
                       marker="*", s=140, color="black", zorder=5)
    ax.set_xscale("log")
    ax.set_xlabel(r"MLE exponent $\alpha = \gamma + 1$")
    ax.set_ylabel(r"Serafino pruned subsample exponent $d_{\mathrm{sub}}$")
    ax.set_title(r"(a) Subsample $d_{\mathrm{sub}}$ tracks leading-order $-(\gamma+1)^{-1}$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")

    # Panel B: dE_sub vs d_sub (showing gamma < 1 saturation toward -1/2)
    ax = axes[1]
    d_grid = np.linspace(-0.85, -0.05, 200)
    ax.plot(d_grid, d_grid, "k--", lw=1.2, alpha=0.6, label=r"$d_E = d$ ($\gamma > 1$)")
    ax.plot(d_grid, np.maximum(d_grid, -0.5), "k-", lw=2.0,
            label=r"Prop. 2: $d_{E,\mathrm{sub}} = -\min((\gamma+1)^{-1}, 1/2)$")
    for f in sorted_fams:
        ls = f["latest_subsample"]
        if ls and np.isfinite(ls["d_pruned"]) and np.isfinite(ls["dE_pruned"]):
            ax.scatter(ls["d_pruned"], ls["dE_pruned"], color=dom_colors[f["domain"]], s=45, zorder=4)
    if "tpl_fixed_g07" in ens:
        s320 = ens["tpl_fixed_g07"]["sub_320k_summary"]
        ax.scatter(s320["d_sub"]["mean"], s320["dE_sub"]["mean"], marker="*", s=160,
                   color="black", zorder=6, label=r"Fixed-cutoff $\gamma=0.7$ ($d_E \to -0.5$)")
    ax.set_xlabel(r"$d_{\mathrm{sub}}$ (pruned $n^*$)")
    ax.set_ylabel(r"$d_{E,\mathrm{sub}}$ (pruned $E^*$)")
    ax.set_title(r"(b) Leading-order $d_E$ saturation near $-1/2$ for $\gamma < 1$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")

    # Panel C: Physical d_phys vs Serafino d_sub (using R=10 ensemble for synthetic stars!)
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
                        fontsize=6.3, xytext=(3, 2), textcoords="offset points", alpha=0.8)
    syn_annot = [
        ("tpl_fixed_g15", "TPL $K_c=150$", (6, -12)),
        ("tpl_fixed_kc1500", "TPL $K_c=1500$", (-62, -16)),
        ("ba_m5", "BA", (-18, 6)),
        ("cm_natural_g22", r"CM $\gamma=2.2$", (6, 4)),
    ]
    for m_key, m_lbl, ofs in syn_annot:
        if m_key in ens:
            dp = ens[m_key]["d_phys_ens_40k_to_320k"] if m_key.startswith("tpl") else ens[m_key]["d_phys_ens_to_320k"]
            dpe = ens[m_key]["d_phys_ens_40k_to_320k_err"] if m_key.startswith("tpl") else ens[m_key]["d_phys_ens_to_320k_err"]
            ds = ens[m_key]["sub_320k_summary"]["d_sub"]["mean"]
            ax.errorbar(dp, ds, xerr=dpe, fmt="*", ms=10, color="black", capsize=2, zorder=6)
            ax.annotate(m_lbl, (dp, ds), fontsize=7, fontweight="bold", xytext=ofs, textcoords="offset points")
    ax.set_xlabel(r"Physical growth / multi-size exponent $d_{\mathrm{phys}}$")
    ax.set_ylabel(r"Serafino subsample exponent $d_{\mathrm{sub}}$")
    ax.set_title(r"(c) Subsample $d_{\mathrm{sub}}$ vs. physical $d_{\mathrm{phys}}$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2, loc="lower left")

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_theorem_and_protocol_mismatch.png"), dpi=180)
    plt.close()

    # -------------------------------------------------------------------------
    # FIGURE 2: Out-of-Sample Tail Prediction Errors (Matching n2*/n1* vs Raw N2/N1 + 95% CIs)
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12.2, 8.2), sharex=True)
    labels_oos = []
    abs_nstar, abs_N, abs_stat = [], [], []
    signed_ns, lo_ns, hi_ns = [], [], []
    signed_N, lo_N, hi_N = [], [], []

    for f in sorted_fams:
        oos = f.get("oos_prediction")
        if oos and oos.get("valid") and oos.get("serafino_pruned_using_nstar") and oos.get("serafino_pruned_using_N"):
            sNS = oos["serafino_pruned_using_nstar"]
            sN = oos["serafino_pruned_using_N"]
            st = oos["static_null_d0"]
            labels_oos.append(f"{f['family_id']}\n(N:{oos['N_ratio']:.1f}x, n*:{oos['nstar_ratio']:.1f}x)")
            abs_nstar.append(max(abs(sNS["rel_err_r43"]) * 100.0, 0.1))
            abs_N.append(max(abs(sN["rel_err_r43"]) * 100.0, 0.1))
            abs_stat.append(max(abs(st["rel_err_r43"]) * 100.0, 0.1))

            e_ns = sNS["rel_err_r43"] * 100.0
            c_ns = [c * 100.0 for c in sNS["rel_err_r43_ci95"]]
            signed_ns.append(e_ns)
            lo_ns.append(max(0.0, e_ns - c_ns[0]))
            hi_ns.append(max(0.0, c_ns[1] - e_ns))

            e_n = sN["rel_err_r43"] * 100.0
            c_n = [c * 100.0 for c in sN["rel_err_r43_ci95"]]
            signed_N.append(e_n)
            lo_N.append(max(0.0, e_n - c_n[0]))
            hi_N.append(max(0.0, c_n[1] - e_n))

    x = np.arange(len(labels_oos))
    w = 0.27
    ax1.bar(x - w, abs_nstar, width=w, label=r"Serafino $d_{\mathrm{sub}}$ with matching $n_2^*/n_1^*$", color="#c0392b")
    ax1.bar(x, abs_N, width=w, label=r"Serafino $d_{\mathrm{sub}}$ with raw $N_2/N_1$", color="#f39c12")
    ax1.bar(x + w, abs_stat, width=w, label=r"Static no-growth baseline ($d = 0$)", color="#2980b9")
    ax1.set_yscale("log")
    ax1.set_ylim(0.1, 600.0)
    ax1.set_ylabel(r"Abs. rel. error in $\langle k^4\rangle / \langle k^3\rangle$ (%)")
    ax1.set_title(r"(a) Out-of-sample tail-moment error ($N_1 \to N_{\max}$): matching $n_2^*/n_1^*$ vs. raw $N_2/N_1$ vs. static baseline")
    ax1.axhline(50.0, color="gray", ls="--", lw=1, alpha=0.6)
    ax1.legend(fontsize=8.5, ncol=3, loc="upper right")
    ax1.grid(True, axis="y", alpha=0.3)

    # Panel B: Signed error with 95% multinomial vertex-bootstrap CIs
    ax2.axhline(0.0, color="black", lw=1.1)
    ax2.errorbar(x - 0.14, signed_ns, yerr=[lo_ns, hi_ns], fmt="o", color="#c0392b", ms=5.5, capsize=3,
                 lw=1.3, label=r"Matching $n_2^*/n_1^*$ (point est. & 95% bootstrap CI)")
    ax2.errorbar(x + 0.14, signed_N, yerr=[lo_N, hi_N], fmt="s", color="#f39c12", ms=5.0, capsize=3,
                 lw=1.2, alpha=0.85, label=r"Raw $N_2/N_1$ (point est. & 95% bootstrap CI)")
    ax2.set_ylim(-115.0, 480.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels_oos, rotation=38, ha="right", fontsize=8)
    ax2.set_ylabel(r"Signed rel. error in $\langle k^4\rangle / \langle k^3\rangle$ (%)")
    ax2.set_title(r"(b) Signed extrapolation error with 95% single-snapshot vertex-bootstrap + $\sigma_{d_{\mathrm{sub}}}$ CIs (11/17 exclude 0% under $n_2^*/n_1^*$)")
    ax2.legend(fontsize=8.5, loc="upper center")
    ax2.grid(True, axis="y", alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_oos_prediction_errors.png"), dpi=180)
    plt.close()

    # -------------------------------------------------------------------------
    # FIGURE 5: Consistent R=10 Synthetic Fitted-Exponent OOS Spread Across All 10 Models
    # -------------------------------------------------------------------------
    model_order = [
        ("tpl_fixed_g07", r"Fixed TPL ($\gamma=0.7, K_c=300$)"),
        ("tpl_fixed_g15", r"Fixed TPL ($\gamma=1.5, K_c=150$)"),
        ("tpl_fixed_kc1500", r"Fixed TPL ($\gamma=1.5, K_c=1500$)"),
        ("lognorm_narrow", r"Log-normal narrow ($\sigma=0.8$)"),
        ("weibull_h06", r"Weibull ($h=0.6$)"),
        ("lognorm_wide", r"Log-normal wide ($\sigma=1.6$)"),
        ("weibull_h03", r"Weibull ($h=0.3$)"),
        ("ba_m5", r"Barabási–Albert ($m=5$)"),
        ("cm_natural_g22", r"Natural-cutoff CM ($\gamma=2.2$)"),
        ("cm_natural_g15", r"Simple CM ($\gamma=1.5$)"),
    ]
    fig, ax = plt.subplots(figsize=(11.2, 5.6))
    y_pos = np.arange(len(model_order))
    rng_jit = np.random.default_rng(7)
    ax.axvline(0.0, color="black", lw=1.2, ls="-")
    for idx, (m_key, m_lbl) in enumerate(model_order):
        e = ens[m_key]
        errs = np.array([row["rel_err_nstar"] * 100.0 for row in e["per_seed_oos"]], dtype=float)
        ons = e["oos_fitted_using_nstar"]
        q25, q75 = ons["iqr_rel_err"][0] * 100.0, ons["iqr_rel_err"][1] * 100.0
        med = ons["median_rel_err"] * 100.0
        gm = ons["gmean_rel_err"] * 100.0
        col = "#c0392b" if m_key.startswith(("tpl", "lognorm", "weibull")) else "#1f77b4"
        # IQR bar
        ax.barh(idx, q75 - q25, left=q25, height=0.45, color=col, alpha=0.25, edgecolor=col, lw=1.2)
        # Individual 10 seeds (jittered vertically)
        jit = rng_jit.uniform(-0.16, 0.16, size=len(errs))
        ax.scatter(errs, np.full_like(errs, idx) + jit, s=26, color=col, alpha=0.85, zorder=4)
        # Median vertical tick & geometric-mean diamond
        ax.plot([med, med], [idx - 0.24, idx + 0.24], color="black", lw=2.2, zorder=5)
        ax.scatter([gm], [idx], marker="D", s=48, color="black", facecolor="white", lw=1.5, zorder=6)
        cls = e["sub_320k_summary"]["class_counts"]
        cls_txt = f"320k: {cls['SSF']}S/{cls['WSF']}W/{cls['NSF']}N"
        ax.text(568.0, idx, cls_txt, va="center", ha="right", fontsize=7.8, color="#333333")

    ax.axvline(482.0, color="#cccccc", lw=0.9, ls=":")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in model_order], fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlim(-110.0, 575.0)
    ax.set_xlabel(r"Per-seed fitted-exponent OOS relative error in $\langle k^4\rangle / \langle k^3\rangle$ ($20\mathrm{k} \to 320\mathrm{k}$, matching $n_2^*/n_1^*$, %)")
    ax.set_title(r"Consistent $R=10$-seed synthetic OOS benchmark using each seed's fitted $d_{\mathrm{sub}}(20\mathrm{k})$")
    # Custom legend handles
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor="#c0392b", alpha=0.25, edgecolor="#c0392b", label=r"Fixed-cutoff / non-SF models ($d_{\mathrm{phys}}=0$): IQR & 10 seeds"),
        Patch(facecolor="#1f77b4", alpha=0.25, edgecolor="#1f77b4", label=r"Growing SF models ($d_{\mathrm{phys}}<0$): IQR & 10 seeds"),
        Line2D([0], [0], color="black", lw=2.2, label="Per-seed median"),
        Line2D([0], [0], marker="D", color="black", markerfacecolor="white", ls="none", ms=6.5, lw=1.5, label="Ensemble geometric-mean error"),
    ]
    ax.legend(handles=handles, fontsize=7.8, loc="lower center", bbox_to_anchor=(0.56, 0.02))
    ax.grid(True, axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig5_synthetic_ensemble_oos.png"), dpi=180)
    plt.close()

    print(f"\nSaved figures to {FIG_DIR}/")


if __name__ == "__main__":
    print_tables_and_plot()
