"""
Generate publication-quality diagnostic figures and formatted summary tables from:
  - results/theory_and_synthetic.json
  - results/ensemble_physical_convergence.json
  - results/empirical_analysis.json
  - results/oos_stratification_summary.json
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def _tier_order(tier):
    return {"PASS_STRICT": 0, "PASS_S3_ONLY": 1, "FAIL_S_GT_3": 2, "INFEASIBLE": 3}.get(tier, 4)


def print_tables_and_plot():
    th_syn = json.load(open(os.path.join(RES_DIR, "theory_and_synthetic.json")))
    ens = json.load(open(os.path.join(RES_DIR, "ensemble_physical_convergence.json")))
    emp = json.load(open(os.path.join(RES_DIR, "empirical_analysis.json")))
    strat = json.load(open(os.path.join(RES_DIR, "oos_stratification_summary.json")))

    print("======================================================================================================")
    print("TABLE 1: SYNTHETIC R=10 ENSEMBLE CONVERGENCE & FITTED-EXPONENT OOS BENCHMARK (N=5k..320k)")
    print("======================================================================================================")
    hdr = (f"{'Model':16s} {'d_th':>6s} {'d_phys320':>12s} {'d_40_320':>12s} {'d_sub320':>12s} "
           f"{'20k(S/W/N)':>11s} {'320k(S/W/N)':>11s} {'OOS_n* all gmean/med [IQR]':>28s} {'OOS_n* pass20k':>24s}")
    print(hdr)
    print("-" * len(hdr))
    for m, e in ens.items():
        s20 = e["sub_20k_summary"]
        s320 = e["sub_320k_summary"]
        ons = e["oos_fitted_using_nstar"]
        ops = e.get("oos_passing_strict_using_nstar", {"n_valid": 0})
        c20 = s20["class_counts"]
        c320 = s320["class_counts"]
        c20_str = f"{c20['SSF']}S/{c20['WSF']}W/{c20['NSF']}N"
        c320_str = f"{c320['SSF']}S/{c320['WSF']}W/{c320['NSF']}N"
        iqr = ons["iqr_rel_err"]
        if ops.get("n_valid", 0) > 0:
            piqr = ops["iqr_rel_err"]
            p_str = f"n={ops['n_valid']:2d} {ops['gmean_rel_err']:+6.1%}[{piqr[0]:+5.0%},{piqr[1]:+5.0%}]"
        else:
            p_str = "n= 0 (none pass 20k)"
        print(f"{m:16s} {e['theory_d_phys']:+6.3f} "
              f"{e['d_phys_ens_to_320k']:+6.3f}+-{e['d_phys_ens_to_320k_err']:.3f} "
              f"{e['d_phys_ens_40k_to_320k']:+6.3f}+-{e['d_phys_ens_40k_to_320k_err']:.3f} "
              f"{s320['d_sub']['mean']:+6.3f}+-{s320['d_sub']['std']:.3f} "
              f"{c20_str:>11s} {c320_str:>11s} "
              f"{ons['gmean_rel_err']:+6.1%}/{ons['median_rel_err']:+6.1%}[{iqr[0]:+5.1%},{iqr[1]:+5.1%}] "
              f"{p_str:>24s}")

    print("\n======================================================================================================")
    print("TABLE 2: EMPIRICAL 5-DOMAIN PROTOCOL-ROBUST CLASSIFICATION (17 FAMILIES)")
    print("======================================================================================================")
    domain_order = ["Technological", "Informational", "Social", "Biological", "Transportation"]
    sorted_fams = sorted(emp.values(), key=lambda x: (domain_order.index(x["domain"]), x["family_id"]))
    hdr2 = (f"{'Domain':14s} {'Family':15s} {'N_rat':>6s} {'n*_rat':>6s} {'beta':>5s} {'d_phys':>7s} {'d_norm':>7s} "
            f"{'d_sub':>7s} {'err_n* [95% CI]':>24s} {'err_N [95% CI]':>24s} {'early_cls':>12s}")
    print(hdr2)
    print("-" * len(hdr2))
    for f in sorted_fams:
        pf = f["phys_fss"]
        ls = f["latest_subsample"] or {}
        oos = f["oos_prediction"]
        sNS = oos["serafino_pruned_using_nstar"]
        sN = oos["serafino_pruned_using_N"]
        cns = sNS["rel_err_r43_ci95"]
        cn = sN["rel_err_r43_ci95"]
        print(f"{f['domain']:14s} {f['family_id']:15s} {oos['N_ratio']:6.1f} {oos['nstar_ratio']:6.1f} {pf['beta_dens']:5.2f} "
              f"{pf['d_phys']:+7.3f} {pf['d_norm']:+7.3f} {ls.get('d_pruned', np.nan):+7.3f} "
              f"{sNS['rel_err_r43']:+6.1%}[{cns[0]:+5.0%},{cns[1]:+6.0%}] "
              f"{sN['rel_err_r43']:+6.1%}[{cn[0]:+5.0%},{cn[1]:+6.0%}] {oos['early_tier']:>12s}")

    for stage_label, stage_key in [("TABLE 3: EARLY-TO-LATE OOS STRATIFIED BY STARTING SNAPSHOT (17 FAMILIES)", "early_to_late"),
                                   ("TABLE 4: MID-TO-LATE OOS STRATIFIED BY STARTING SNAPSHOT (14 FAMILIES)", "mid_to_late")]:
        print("\n======================================================================================================")
        print(stage_label)
        print("======================================================================================================")
        st = strat[stage_key]
        for grp_name, grp_key in [
            ("Strict Serafino pass (SSF/WSF)", "pass_strict_serafino"),
            ("Collapse S<=3 only (Z_ddE > 3)", "pass_S3_only_fail_Z"),
            ("Combined S<=3 (Strict + S<=3 only)", "pass_S3_combined"),
            ("Fail S>3 (feasible)", "fail_S_gt_3"),
            ("Infeasible (n* < ln N)", "fail_infeasible"),
            ("Combined failing (S>3 or infeas)", "fail_non_S3_combined"),
            ("All unconditional", "all_unconditional"),
        ]:
            g = st[grp_key]
            if g["n"] == 0:
                print(f"  {grp_name:36s}: n=0")
            else:
                nr = g["nstar_range"]
                Nr = g["N_range"]
                print(f"  {grp_name:36s}: n={g['n']:2d} | n*: [{nr[0]:+6.1%}, {nr[1]:+6.1%}] ({g['nstar_ci95_excludes_zero_count']}/{g['n']} excl 0%) "
                      f"| N: [{Nr[0]:+6.1%}, {Nr[1]:+6.1%}] ({g['N_ci95_excludes_zero_count']}/{g['n']} excl 0%)")

    # -------------------------------------------------------------------------
    # FIGURE 1: 2x2 Proposition 2 Check + Protocol Mismatch (Raw N AND Matching n*)
    # Encodes strict Serafino SSF/WSF (filled) vs NSF (hollow) across all 4 panels
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.0))
    dom_colors = {
        "Technological": "#1f77b4", "Informational": "#ff7f0e",
        "Social": "#2ca02c", "Biological": "#d62728", "Transportation": "#9467bd",
    }

    # Panel A: d_sub vs alpha = gamma + 1
    ax = axes[0, 0]
    g_line = np.linspace(0.4, 8.0, 200)
    ax.plot(g_line + 1.0, -1.0 / (g_line + 1.0), "k-", lw=2,
            label=r"Prop. 2 (leading order): $d_{\mathrm{sub}} = -(\gamma+1)^{-1}$")
    for f in sorted_fams:
        ls = f["latest_subsample"]
        if ls and np.isfinite(ls["d_pruned"]) and ls["gamma_mle"] < 8.0:
            col = dom_colors[f["domain"]]
            is_pass = ls["serafino_class"] in ("SSF", "WSF")
            ax.errorbar(ls["gamma_mle"] + 1.0, ls["d_pruned"], yerr=ls["d_pruned_err"],
                        fmt="o", color=col, markerfacecolor=(col if is_pass else "white"),
                        markeredgewidth=1.4, ms=6.2, capsize=2, alpha=0.95)
    for m_key in ("tpl_fixed_g15", "tpl_fixed_kc1500", "tpl_fixed_g07"):
        if m_key in ens:
            s320 = ens[m_key]["sub_320k_summary"]
            ax.scatter(s320["gamma_csn"]["median"] + 1.0, s320["d_sub"]["mean"],
                       marker="*", s=150, color="black", zorder=5)
    ax.set_xscale("log")
    ax.set_xlabel(r"MLE exponent $\alpha = \gamma + 1$")
    ax.set_ylabel(r"Serafino pruned subsample exponent $d_{\mathrm{sub}}$")
    ax.set_title(r"(a) Subsample $d_{\mathrm{sub}}$ tracks leading-order $-(\gamma+1)^{-1}$")
    ax.grid(True, alpha=0.3)
    handles_a = [
        Line2D([0], [0], color="black", lw=2, label=r"Prop. 2: $d_{\mathrm{sub}} = -(\gamma+1)^{-1}$"),
        Line2D([0], [0], marker="o", color="#444444", markerfacecolor="#444444", ls="none", ms=6, label="Largest snap passes SSF/WSF"),
        Line2D([0], [0], marker="o", color="#444444", markerfacecolor="white", markeredgewidth=1.4, ls="none", ms=6, label="Largest snap classified NSF"),
        Line2D([0], [0], marker="*", color="black", ls="none", ms=9, label=r"Synthetic fixed-cutoff TPL ($R=10$)"),
    ]
    ax.legend(handles=handles_a, fontsize=7.6, loc="lower right", framealpha=0.92)

    # Panel B: dE_sub vs d_sub (showing gamma < 1 saturation toward -1/2)
    ax = axes[0, 1]
    d_grid = np.linspace(-0.85, -0.05, 200)
    ax.plot(d_grid, d_grid, "k--", lw=1.2, alpha=0.6, label=r"$d_E = d$ ($\gamma > 1$)")
    ax.plot(d_grid, np.maximum(d_grid, -0.5), "k-", lw=2.0,
            label=r"Prop. 2: $d_{E,\mathrm{sub}} = -\min((\gamma+1)^{-1}, 1/2)$")
    for f in sorted_fams:
        ls = f["latest_subsample"]
        if ls and np.isfinite(ls["d_pruned"]) and np.isfinite(ls["dE_pruned"]):
            col = dom_colors[f["domain"]]
            is_pass = ls["serafino_class"] in ("SSF", "WSF")
            ax.scatter(ls["d_pruned"], ls["dE_pruned"], facecolor=(col if is_pass else "white"),
                       edgecolors=col, lw=1.4, s=48, zorder=4)
    if "tpl_fixed_g07" in ens:
        s320 = ens["tpl_fixed_g07"]["sub_320k_summary"]
        ax.scatter(s320["d_sub"]["mean"], s320["dE_sub"]["mean"], marker="*", s=165,
                   color="black", zorder=6, label=r"Fixed-cutoff $\gamma=0.7$ ($d_E \to -0.5$)")
    ax.set_xlabel(r"$d_{\mathrm{sub}}$ (pruned $n^*$)")
    ax.set_ylabel(r"$d_{E,\mathrm{sub}}$ (pruned $E^*$)")
    ax.set_title(r"(b) Leading-order $d_E$ saturation near $-1/2$ for $\gamma < 1$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="upper left", framealpha=0.92)

    # Panel C: Physical d_phys(N) vs Serafino d_sub (clean non-overlapping labels)
    ax = axes[1, 0]
    ax.plot([-1.0, 0.2], [-1.0, 0.2], "k--", lw=1.4, label=r"Consistency ($d_{\mathrm{sub}} = d_{\mathrm{phys}}$)")
    ax.axvline(0.0, color="gray", lw=1.0, ls=":")
    offsets_c = {
        "arxiv_hepth": (6, 5), "kegg_metabolic": (-24, 8), "arxiv_coauthor": (-62, 6),
        "arxiv_hepph": (6, 5), "debian_deps": (-22, -13), "biogrid_species": (6, 6),
        "collegemsg": (-54, -12), "caida_as": (7, -11), "sx_mathoverflow": (6, -5),
        "bitcoin_otc": (-56, -6), "sx_askubuntu": (6, 3), "bioplex_ppi": (7, 6),
        "air_transport": (7, -4), "china_transit": (-58, 3), "road_networks": (6, 4),
        "fb_orgs": (6, -12), "gnutella_p2p": (6, 6),
    }
    plotted_doms = set()
    for f in sorted_fams:
        ls = f["latest_subsample"]
        pf = f["phys_fss"]
        if ls and np.isfinite(ls["d_pruned"]) and np.isfinite(pf["d_phys"]):
            dom = f["domain"]
            col = dom_colors[dom]
            is_pass = ls["serafino_class"] in ("SSF", "WSF")
            lbl = dom if dom not in plotted_doms else None
            plotted_doms.add(dom)
            ax.errorbar(pf["d_phys"], ls["d_pruned"], xerr=pf["d_phys_err"], yerr=ls["d_pruned_err"],
                        fmt="o", color=col, markerfacecolor=(col if is_pass else "white"),
                        markeredgewidth=1.4, ms=6.2, capsize=2, label=lbl, zorder=4)
            ofs = offsets_c.get(f["family_id"], (4, 3))
            ax.annotate(f["family_id"].replace("_", " "), (pf["d_phys"], ls["d_pruned"]),
                        fontsize=6.6, xytext=ofs, textcoords="offset points",
                        fontweight=("bold" if is_pass else "normal"), alpha=0.88)
    syn_annot_c = [
        ("tpl_fixed_g15", "TPL $K_c=150$", (7, -4)),
        ("tpl_fixed_kc1500", "TPL $K_c=1500$", (-30, -14)),
        ("ba_m5", "BA", (-18, 6)),
        ("cm_natural_g22", r"CM $\gamma=2.2$", (-10, 7)),
    ]
    for m_key, m_lbl, ofs in syn_annot_c:
        if m_key in ens:
            dp = ens[m_key]["d_phys_ens_40k_to_320k"] if m_key.startswith("tpl") else ens[m_key]["d_phys_ens_to_320k"]
            dpe = ens[m_key]["d_phys_ens_40k_to_320k_err"] if m_key.startswith("tpl") else ens[m_key]["d_phys_ens_to_320k_err"]
            ds = ens[m_key]["sub_320k_summary"]["d_sub"]["mean"]
            ax.errorbar(dp, ds, xerr=dpe, fmt="*", ms=10, color="black", capsize=2, zorder=6)
            ax.annotate(m_lbl, (dp, ds), fontsize=6.9, fontweight="bold", xytext=ofs, textcoords="offset points")
    ax.set_xlim(-1.82, 0.45)
    ax.set_ylim(-0.72, 0.02)
    ax.set_xlabel(r"Physical growth / multi-size exponent $d_{\mathrm{phys}}$ (vs. raw $N$)")
    ax.set_ylabel(r"Serafino subsample exponent $d_{\mathrm{sub}}$ (vs. pruned $n^*$)")
    ax.set_title(r"(c) Subsample $d_{\mathrm{sub}}$ vs. physical $d_{\mathrm{phys}}(N)$ (filled: SSF/WSF)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.3, loc="lower left", ncol=2, framealpha=0.92)

    # Panel D: Apples-to-apples matching pruned n* physical exponent d_{n*,phys} vs d_sub
    ax = axes[1, 1]
    ax.plot([-0.85, 0.25], [-0.85, 0.25], "k--", lw=1.4, label=r"Matching-$n^*$ consistency ($d_{\mathrm{sub}} = d_{n^*,\mathrm{phys}}$)")
    ax.axvline(0.0, color="gray", lw=1.0, ls=":")
    offsets_d = {
        "kegg_metabolic": (6, 5), "sx_askubuntu": (-60, -11), "sx_mathoverflow": (-76, -5),
        "debian_deps": (-56, -11), "arxiv_hepth": (-54, 6), "arxiv_coauthor": (-62, 6),
        "bitcoin_otc": (6, -5), "arxiv_hepph": (-50, 6), "caida_as": (7, -9),
        "air_transport": (7, -4), "collegemsg": (-46, -11), "bioplex_ppi": (-56, 8),
        "china_transit": (-56, 5), "biogrid_species": (8, -11), "road_networks": (7, 4),
        "fb_orgs": (6, -12), "gnutella_p2p": (6, 6),
    }
    for f in sorted_fams:
        ls = f["latest_subsample"]
        pf = f["phys_fss"]
        if ls and np.isfinite(ls["d_pruned"]) and np.isfinite(pf.get("d_nstar_phys", np.nan)):
            col = dom_colors[f["domain"]]
            is_pass = ls["serafino_class"] in ("SSF", "WSF")
            dn = pf["d_nstar_phys"]
            dne = pf.get("d_nstar_phys_err", 0.0)
            ax.errorbar(dn, ls["d_pruned"], xerr=dne, yerr=ls["d_pruned_err"],
                        fmt="o", color=col, markerfacecolor=(col if is_pass else "white"),
                        markeredgewidth=1.4, ms=6.2, capsize=2, zorder=4)
            ofs = offsets_d.get(f["family_id"], (5, 3))
            ax.annotate(f["family_id"].replace("_", " "), (dn, ls["d_pruned"]),
                        fontsize=6.6, xytext=ofs, textcoords="offset points",
                        fontweight=("bold" if is_pass else "normal"), alpha=0.88)
    ax.set_xlim(-1.25, 0.58)
    ax.set_ylim(-0.72, 0.02)
    ax.set_xlabel(r"Physical growth exponent $d_{n^*,\mathrm{phys}}$ (regressed vs. matching pruned $n^*$)")
    ax.set_ylabel(r"Serafino subsample exponent $d_{\mathrm{sub}}$ (vs. pruned $n^*$)")
    ax.set_title(r"(d) Matching-$n^*$ $d_{\mathrm{sub}}$ vs. $d_{n^*,\mathrm{phys}}$ (4/5 SSF/WSF: $8\text{–}19\sigma$; CAIDA $Z_{n^*}=0.67$)", fontsize=9.8)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.6, loc="lower left", framealpha=0.92)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_theorem_and_protocol_mismatch.png"), dpi=180)
    plt.close()

    # -------------------------------------------------------------------------
    # FIGURE 2: Stratified Empirical OOS Tail Prediction Errors (Early-to-Late 17 & Mid-to-Late 14)
    # Separates Strict Serafino passing (SSF/WSF), S<=3 only (Z>3), and Failing (S>3 / infeasible)
    # -------------------------------------------------------------------------
    def _plot_stratified_oos(ax, stage_key, title_str, ylim):
        items = list(strat[stage_key]["all_unconditional"]["items"])
        # Sort by tier then family_id
        items.sort(key=lambda r: (_tier_order(r["early_tier"]), r["family_id"]))

        n_strict = sum(1 for r in items if r["early_tier"] == "PASS_STRICT")
        n_s3only = sum(1 for r in items if r["early_tier"] == "PASS_S3_ONLY")
        n_sgt3 = sum(1 for r in items if r["early_tier"] == "FAIL_S_GT_3")
        n_infeas = sum(1 for r in items if r["early_tier"] == "INFEASIBLE")

        x = np.arange(len(items))
        # Background shading by starting-snapshot tier
        ax.axvspan(-0.5, n_strict - 0.5, color="#e8f5e9", alpha=0.85, zorder=0)
        ax.axvspan(n_strict - 0.5, n_strict + n_s3only - 0.5, color="#fff8e1", alpha=0.85, zorder=0)
        ax.axvspan(n_strict + n_s3only - 0.5, len(items) - 0.5, color="#f5f5f5", alpha=0.85, zorder=0)
        ax.axvline(n_strict - 0.5, color="#2e7d32", ls="--", lw=1.2, zorder=1)
        ax.axvline(n_strict + n_s3only - 0.5, color="#b26a00", ls="--", lw=1.2, zorder=1)
        if n_sgt3 > 0 and n_infeas > 0:
            ax.axvline(n_strict + n_s3only + n_sgt3 - 0.5, color="#9e9e9e", ls=":", lw=1.0, zorder=1)

        ax.axhline(0.0, color="black", lw=1.1, zorder=2)

        labels = []
        for idx, r in enumerate(items):
            e_ns = r["err_nstar"] * 100.0
            c_ns = [c * 100.0 for c in r["err_nstar_ci95"]]
            lo_ns = max(0.0, e_ns - c_ns[0])
            hi_ns = max(0.0, c_ns[1] - e_ns)

            e_n = r["err_N"] * 100.0
            c_n = [c * 100.0 for c in r["err_N_ci95"]]
            lo_n = max(0.0, e_n - c_n[0])
            hi_n = max(0.0, c_n[1] - e_n)

            # Filled marker if CI excludes 0%, hollow marker if CI includes 0%
            mfc_ns = "#c0392b" if r["err_nstar_excl0"] else "white"
            mfc_n = "#e67e22" if r["err_N_excl0"] else "white"
            ax.errorbar(idx - 0.15, e_ns, yerr=[[lo_ns], [hi_ns]], fmt="o", color="#c0392b",
                        markerfacecolor=mfc_ns, markeredgewidth=1.4, ms=5.8, capsize=3, lw=1.3, zorder=4)
            ax.errorbar(idx + 0.15, e_n, yerr=[[lo_n], [hi_n]], fmt="s", color="#e67e22",
                        markerfacecolor=mfc_n, markeredgewidth=1.3, ms=5.0, capsize=3, lw=1.2, alpha=0.9, zorder=3)

            tag = r["early_serafino_class"] if r["early_tier"] == "PASS_STRICT" else (
                f"S={r['early_S_pruned']:.2f},Z={r['early_Z_ddE_pruned']:.1f}" if r["early_tier"] == "PASS_S3_ONLY" else (
                    ("S>3" if np.isfinite(r["early_S_pruned"]) else "S=nan") if r["early_tier"] == "FAIL_S_GT_3" else "infeas"
                )
            )
            short_start = r["early_label"]
            if len(short_start) > 12:
                short_start = short_start[:10] + ".."
            labels.append(f"{r['family_id']}\n({short_start}; {tag})")

        y_top = ylim[1]
        strict_lbl = f"Strict\n({n_strict}/{len(items)})" if n_strict == 1 else f"Strict SSF/WSF\n({n_strict}/{len(items)})"
        s3_lbl = f"S≤3 only\n({n_s3only}/{len(items)})" if n_s3only == 1 else f"S≤3 only (Z>3)\n({n_s3only}/{len(items)})"
        fail_s_lbl = "S>3/undef" if any(r["early_tier"] == "FAIL_S_GT_3" and not np.isfinite(r["early_S_pruned"]) for r in items) else "S>3"
        ax.text((n_strict - 1) / 2.0, y_top * 0.96, strict_lbl,
                ha="center", va="top", fontsize=7.4, fontweight="bold", color="#1b5e20")
        ax.text(n_strict + (n_s3only - 1) / 2.0, y_top * 0.96, s3_lbl,
                ha="center", va="top", fontsize=7.4, fontweight="bold", color="#8d4e00")
        ax.text(n_strict + n_s3only + (n_sgt3 + n_infeas - 1) / 2.0, y_top * 0.96,
                f"Failing starting snapshots: {fail_s_lbl} ({n_sgt3}) | infeasible ({n_infeas})",
                ha="center", va="top", fontsize=7.6, fontweight="bold", color="#424242")

        ax.set_xlim(-0.6, len(items) - 0.4)
        ax.set_ylim(ylim)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=36, ha="right", fontsize=7.6)
        ax.set_ylabel(r"Signed rel. error in $\langle k^4\rangle/\langle k^3\rangle$ (%)")
        ax.set_title(title_str, fontsize=10.2)
        ax.grid(True, axis="y", alpha=0.3)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(13.2, 9.8))
    _plot_stratified_oos(
        ax1, "early_to_late",
        r"(a) Early-to-late OOS extrapolation ($N_1 \to N_{\max}$, 17 families) stratified by starting-snapshot Serafino status",
        (-118.0, 520.0),
    )
    _plot_stratified_oos(
        ax2, "mid_to_late",
        r"(b) Mid-to-late OOS extrapolation ($N_{\mathrm{mid}} \to N_{\max}$, all 14 distinct mid snapshots) stratified by starting-snapshot status",
        (-118.0, 465.0),
    )
    legend_handles = [
        Line2D([0], [0], marker="o", color="#c0392b", markerfacecolor="#c0392b", ms=6, lw=1.3,
               label=r"Matching $n_2^*/n_1^*$ (filled: 95% CI excludes 0%)"),
        Line2D([0], [0], marker="o", color="#c0392b", markerfacecolor="white", markeredgewidth=1.4, ms=6, lw=1.3,
               label=r"Matching $n_2^*/n_1^*$ (hollow: 95% CI includes 0%)"),
        Line2D([0], [0], marker="s", color="#e67e22", markerfacecolor="#e67e22", ms=5.5, lw=1.2,
               label=r"Raw $N_2/N_1$ (filled: 95% CI excludes 0%)"),
        Line2D([0], [0], marker="s", color="#e67e22", markerfacecolor="white", markeredgewidth=1.3, ms=5.5, lw=1.2,
               label=r"Raw $N_2/N_1$ (hollow: 95% CI includes 0%)"),
    ]
    ax2.legend(handles=legend_handles, fontsize=7.8, ncol=1, loc="upper right", bbox_to_anchor=(0.992, 0.87), framealpha=0.94)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_oos_prediction_errors.png"), dpi=180)
    plt.close()

    # -------------------------------------------------------------------------
    # FIGURE 5: Consistent R=10 Synthetic Fitted-Exponent OOS Spread Across All 10 Models
    # Encodes starting-snapshot (N=20k) Serafino status per seed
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
    fig, ax = plt.subplots(figsize=(12.2, 5.8))
    y_pos = np.arange(len(model_order))
    rng_jit = np.random.default_rng(7)
    ax.axvline(0.0, color="black", lw=1.2, ls="-")
    for idx, (m_key, m_lbl) in enumerate(model_order):
        e = ens[m_key]
        rows = e["per_seed_oos"]
        ons = e["oos_fitted_using_nstar"]
        q25, q75 = ons["iqr_rel_err"][0] * 100.0, ons["iqr_rel_err"][1] * 100.0
        med = ons["median_rel_err"] * 100.0
        gm = ons["gmean_rel_err"] * 100.0
        col = "#c0392b" if m_key.startswith(("tpl", "lognorm", "weibull")) else "#1f77b4"
        ax.barh(idx, q75 - q25, left=q25, height=0.45, color=col, alpha=0.25, edgecolor=col, lw=1.2)
        jit = rng_jit.uniform(-0.16, 0.16, size=len(rows))
        for r_i, row in enumerate(rows):
            err_pct = row["rel_err_nstar"] * 100.0
            if row.get("pass_strict_20k", False):
                ax.scatter([err_pct], [idx + jit[r_i]], s=30, color=col, edgecolors=col, lw=0.8, alpha=0.9, zorder=4)
            elif row.get("pass_S3_20k", False):
                ax.scatter([err_pct], [idx + jit[r_i]], s=34, marker="^", facecolor="white", edgecolors=col, lw=1.2, zorder=4)
            else:
                ax.scatter([err_pct], [idx + jit[r_i]], s=28, marker="o", facecolor="white", edgecolors=col, lw=1.2, zorder=4)
        ax.plot([med, med], [idx - 0.24, idx + 0.24], color="black", lw=2.2, zorder=5)
        ax.scatter([gm], [idx], marker="D", s=48, color="black", facecolor="white", lw=1.5, zorder=6)
        c20 = e["sub_20k_summary"]["class_counts"]
        c320 = e["sub_320k_summary"]["class_counts"]
        n_p20 = c20["SSF"] + c20["WSF"]
        cls_txt = f"20k pass: {n_p20:2d}/10 | 320k: {c320['SSF']}S/{c320['WSF']}W/{c320['NSF']}N"
        ax.text(642.0, idx, cls_txt, va="center", ha="right", fontsize=7.6, color="#333333")

    ax.axvline(482.0, color="#cccccc", lw=0.9, ls=":")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in model_order], fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlim(-110.0, 650.0)
    ax.set_xlabel(r"Per-seed fitted-exponent OOS relative error in $\langle k^4\rangle / \langle k^3\rangle$ ($20\mathrm{k} \to 320\mathrm{k}$, matching $n_2^*/n_1^*$, %)")
    ax.set_title(r"Consistent $R=10$-seed synthetic OOS benchmark using each seed's fitted $d_{\mathrm{sub}}(20\mathrm{k})$ (by 20k Serafino status)")
    handles = [
        Patch(facecolor="#c0392b", alpha=0.25, edgecolor="#c0392b", label=r"Fixed-cutoff / non-SF ($d_{\mathrm{phys}}=0$): IQR"),
        Patch(facecolor="#1f77b4", alpha=0.25, edgecolor="#1f77b4", label=r"Growing SF ($d_{\mathrm{phys}}<0$): IQR"),
        Line2D([0], [0], marker="o", color="#444444", markerfacecolor="#444444", ls="none", ms=5.5, label=r"20k start passes strict SSF/WSF"),
        Line2D([0], [0], marker="^", color="#444444", markerfacecolor="white", markeredgewidth=1.2, ls="none", ms=6.0, label=r"20k start passes $S\leq 3$ only ($Z>3$)"),
        Line2D([0], [0], marker="o", color="#444444", markerfacecolor="white", markeredgewidth=1.2, ls="none", ms=5.5, label=r"20k start fails ($S>3$ or infeas)"),
        Line2D([0], [0], color="black", lw=2.2, label="Per-seed median"),
        Line2D([0], [0], marker="D", color="black", markerfacecolor="white", ls="none", ms=6.5, lw=1.5, label="Ensemble geometric mean"),
    ]
    ax.legend(handles=handles, fontsize=7.3, ncol=2, loc="lower center", bbox_to_anchor=(0.45, 0.01), framealpha=0.92)
    ax.grid(True, axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig5_synthetic_ensemble_oos.png"), dpi=180)
    plt.close()

    print(f"\nSaved figures to {FIG_DIR}/")


if __name__ == "__main__":
    print_tables_and_plot()
