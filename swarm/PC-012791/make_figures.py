"""Generate 4 publication-grade figures for PC-012791."""
from __future__ import annotations
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 10.5,
    "legend.fontsize": 7.6, "figure.dpi": 150,
})


def fig1_calibration_and_blind(cm):
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0))

    # Panel (a): Calibration to 12 Schneider+2020 failed-SN anchors + blind B25 m100 (Ch 3)
    # Bogus SRO 0.95 Eq. (9) points removed; s50WH07 spread reversal explicitly annotated!
    ax = axes[0]
    cal = cm["calibration"]["rows"]
    for r in cal:
        if r["eos"].startswith("sM"):
            c, mk = "#9467bd", "s"
        elif r["eos"].startswith("sP"):
            c, mk = "#d62728", "^"
        else:
            c, mk = "#1f77b4", "o"
        ax.loglog([r["t_obs"]], [r["t_pred_1p"]], marker=mk, color=c, ms=7.5, markeredgecolor="k", zorder=4)
    ax.scatter([], [], marker="o", c="#1f77b4", edgecolor="k", label="s40WH07 (LS180/SFHo/SRO/DD2)")
    ax.scatter([], [], marker="s", c="#9467bd", edgecolor="k", label=r"Skyrme $s_M$ (u75, s50)")
    ax.scatter([], [], marker="^", c="#d62728", edgecolor="k", label=r"Skyrme $s_P$ (u75, s50)")

    eta = cm["out_of_sample_tests"]["eta_acc_implied"]
    ax.loglog([eta["B25_m100_obs_s"]], [eta["B25_m100_fail_pred_s"]], marker="D", color="#2ca02c", ms=8.5,
              markeredgecolor="k", label="Out-of-sample: B25 m100 (Ch 3, SFHo)", zorder=6)

    gg = np.logspace(np.log10(0.18), np.log10(7.5), 50)
    ax.loglog(gg, gg, "k-", lw=1.2)
    ax.fill_between(gg, gg * 0.85, gg * 1.15, color="gray", alpha=0.14, label=r"$\pm 15\%$ band")

    # Explicit annotation of s50WH07 (xi=0.221) spread reversal (formatted dynamically)
    s50c = cm["calibration"]["spread_ordering_check"]["s50WH07_xi0.221"]
    ax.annotate(
        r"s50WH07 ($\xi_{2.5}=0.22$): spread reversed" "\n"
        f"pred $s_M$ {s50c['pred_env_sM_s'][0]:.2f}–{s50c['pred_env_sM_s'][1]:.2f} s > $s_P$ {s50c['pred_env_sP_s'][0]:.2f}–{s50c['pred_env_sP_s'][1]:.2f} s\n"
        f"(obs $s_M$ {s50c['obs_sM_s'][0]:.1f}–{s50c['obs_sM_s'][1]:.1f} s < $s_P$ {s50c['obs_sP_s'][0]:.1f}–{s50c['obs_sP_s'][1]:.1f} s)",
        xy=(s50c["obs_sM_s"][1], s50c["pred_env_sM_s"][1]), xytext=(0.48, 3.25),
        fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.3", fc="#fff8e6", ec="#c07000", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#c07000", lw=1.0),
    )

    ax.set_xlabel(r"Published $t_{\mathrm{BH}}$ [s]")
    ax.set_ylabel(r"Predicted failed-SN $t_{\mathrm{BH}}^{\mathrm{fail}}$ [s]")
    ax.set_title(f"(a) Failed-SN calibration ($\\beta={cm['calibration']['beta_1p']:.3f}$, med {cm['calibration']['med_abs_rel_err_1p']*100:.1f}%)")
    ax.set_xlim(0.18, 7.5)
    ax.set_ylim(0.18, 7.5)
    ax.grid(alpha=0.25, which="both")
    ax.legend(loc="lower right", fontsize=7.4, frameon=True)

    # Panel (b): Channel-label validation on SFHo (B25 3D + EA26 2D) + SRO 0.95 (m*=0.95) failure
    ax = axes[1]
    ea = cm["out_of_sample_tests"]["EA26_23"]
    bv = cm["out_of_sample_tests"]["Burrows25_21"]
    sro95 = cm["out_of_sample_tests"]["SRO_095_m0.95"]
    eta_b = cm["baseline_params"]["eta_acc"]
    t_rev = cm["baseline_params"]["t_rev_s"]
    t_ch3 = cm["baseline_params"]["t_Ch3_s"]

    all_pts = [(r["xi_25"], r["t_fail_SFHo_pred"]) for r in ea] + [
        (r["xi_25"], r["t_fail_SFHo_pred"]) for r in bv if r["t_fail_SFHo_pred"] is not None
    ]
    all_pts.sort(key=lambda p: p[0])
    xs_f = [p[0] for p in all_pts]
    ys_f = [p[1] for p in all_pts]
    ys_s = [t_rev + (tf - t_rev) / eta_b for tf in ys_f]

    ax.semilogy(xs_f, ys_f, "k--", lw=1.4, label=r"Model $t_{\mathrm{BH}}^{\mathrm{fail}}$ (SFHo)")
    ax.semilogy(xs_f, ys_s, color="#1f77b4", lw=2.0, label=rf"Model Ch 1 ($\eta_{{\rm acc}}={eta_b:.2f}$)")

    # Burrows+2025 points
    ch_styles = {
        "NS": ("#2ca02c", "o", "B25 3D NS (15)"),
        "BH_Ch1_BHSN": ("#d62728", "s", "B25 3D Ch 1 BHSN (2)"),
        "BH_Ch2_fallback": ("#ff7f0e", "D", "B25 3D Ch 2 fallback (1)"),
        "BH_Ch3_aborted": ("#9467bd", "^", "B25 3D Ch 3 aborted (1)"),
        "BH_Ch4_silent": ("#000000", "X", "B25 3D Ch 4 silent (2)"),
    }
    for ch, (col, mk, lbl) in ch_styles.items():
        pts = [r for r in bv if r["channel"] == ch]
        ax.scatter([p["xi_25"] for p in pts], [p["t_bh_or_max_s"] for p in pts], c=col, marker=mk,
                   s=58 if ch != "NS" else 34, edgecolor="k", label=lbl, zorder=5)

    # EA26 18 exact Fig. 5 BHSN points (xi_2.5, t_BH_obs) + 3 Ch1->Ch3 misses + 4 nonBH_2s models
    ea_bh = [r for r in ea if r["outcome"] == "BHSN_Ch1" and r.get("t_BH_obs_s") is not None]
    ea_bh_ok = [r for r in ea_bh if r["pred_channel_baseline"] == "Ch1"]
    ea_mis = [r for r in ea_bh if r["pred_channel_baseline"] == "Ch3"]
    ea_nb = [r for r in ea if r["outcome"] == "nonBH_2s"]
    ea_nb_ok = [r for r in ea_nb if r["pred_channel_baseline"] == "NS_or_Ch2"]
    ea_nb_fp = [r for r in ea_nb if r["pred_channel_baseline"] != "NS_or_Ch2"]
    ax.scatter([r["xi_25"] for r in ea_bh_ok], [r["t_BH_obs_s"] for r in ea_bh_ok],
               c="#6baed6", marker="o", s=34, edgecolor="#08519c", lw=0.8, zorder=6,
               label=f"EA26 2D Ch 1 obs ({len(ea_bh_ok)} ok)")
    ax.scatter([r["xi_25"] for r in ea_mis], [r["t_BH_obs_s"] for r in ea_mis],
               c="#6baed6", marker="o", s=56, edgecolor="#d62728", lw=1.6, zorder=7,
               label=f"EA26 33,56,60 obs Ch 1 ({min(r['t_BH_obs_s'] for r in ea_mis):.2f}–{max(r['t_BH_obs_s'] for r in ea_mis):.2f} s)")
    ax.scatter([r["xi_25"] for r in ea_mis], [r["t_fail_SFHo_pred"] for r in ea_mis],
               facecolors="none", edgecolors="#d62728", s=88, lw=1.6, zorder=7,
               label=r"EA26 33,56,60 pred $t_{\rm fail}$ (Ch 3 miss)")
    ax.scatter([r["xi_25"] for r in ea_nb_ok], [2.0] * len(ea_nb_ok),
               facecolors="#d9d9d9", edgecolors="#2ca02c", marker="^", s=46, lw=1.2, zorder=6,
               label=f"EA26 nonBH_2s ({len(ea_nb_ok)} ok / {len(ea_nb_fp)}→Ch 1)")
    ax.scatter([r["xi_25"] for r in ea_nb_fp], [2.0] * len(ea_nb_fp),
               facecolors="#d9d9d9", edgecolors="#d62728", marker="^", s=52, lw=1.4, zorder=6)
    for r in ea_mis:
        ax.plot([r["xi_25"], r["xi_25"]], [r["t_fail_SFHo_pred"] * 1.07, r["t_BH_obs_s"] * 0.93],
                ":", color="#d62728", lw=1.0, zorder=4)

    # Show genuine SRO 0.95 (m*=0.95) model prediction vs observed Ch 1 2D/3D collapse times
    ax.scatter([sro95["xi_25"]], [sro95["pred_fail_s18_s"]], marker="v", c="#ff7f0e", s=70, edgecolor="k", zorder=7,
               label=r"SRO 0.95 pred $t_{\rm fail}$ (Ch 3 miss)")
    ax.scatter([sro95["xi_25"], sro95["xi_25"]], [sro95["obs_2D_s"], sro95["obs_3D_s"]],
               marker="*", c="#17becf", s=110, edgecolor="k", zorder=7,
               label=f"SRO 0.95 obs Ch 1 (2D {sro95['obs_2D_s']:.2f}s, 3D ~{sro95['obs_3D_s']:.0f}s)")
    ax.annotate("", xy=(sro95["xi_25"], sro95["obs_3D_s"] * 0.93),
                xytext=(sro95["xi_25"], sro95["pred_fail_s18_s"] * 1.09),
                arrowprops=dict(arrowstyle="->", color="#ff7f0e", ls="--", lw=1.1))

    t_max = cm["baseline_params"]["t_max_s"]
    ea_base_ok = cm["out_of_sample_tests"]["channel_label_validation"]["baseline_EA26_tmax5"]["exact_channel_correct"]
    ea_base_tot = cm["out_of_sample_tests"]["channel_label_validation"]["baseline_EA26_tmax5"]["total"]
    ax.axhline(t_ch3, color="#9467bd", ls=":", lw=1.1)
    ax.axhline(t_max, color="gray", ls=":", lw=1.1)
    ax.text(0.01, t_ch3 * 1.07, f"Ch 3 cutoff ({t_ch3:.2f} s)", color="#9467bd", fontsize=7.4)
    ax.text(0.01, t_max * 1.08, rf"$t_{{\max}}={t_max:.0f}$ s", color="gray", fontsize=7.4)

    ax.set_xlabel(r"Compactness $\xi_{2.5}$")
    ax.set_ylabel(r"Collapse or max simulation time [s]")
    ax.set_title(f"(b) Channel-label test: EA26 exact {ea_base_ok}/{ea_base_tot}; SRO 0.95 miss")
    ax.set_xlim(-0.02, 0.88)
    ax.set_ylim(0.18, 15.0)
    ax.grid(alpha=0.25, which="both")
    ax.legend(loc="lower left", fontsize=5.8, frameon=True, ncol=2)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_calibration_and_blind.png"))
    plt.close(fig)


def fig2_eos_shifts_orthogonality(cm, da):
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 5.0))
    rows = cm["eos_boundary_shifts"]
    cut_span = da["head_to_head"]["self_cut_span_xi25"]

    # Panel (a): Ch 3 vs Ch 1 dxi_2.5 relative to SFHo (parameter-dependent estimates)
    ax = axes[0]
    lit = [r for r in rows if r["group"] == "literature_EOS"]
    lit.sort(key=lambda r: r["dxi_Ch3_vs_SFHo"])
    y = np.arange(len(lit))
    h = 0.36
    ax.barh(y - h / 2, [r["dxi_Ch3_vs_SFHo"] for r in lit], height=h, color="#9467bd", label=r"Ch 3 / Ch 1 ($s\approx 4.4$–$4.5$)")
    ax.barh(y + h / 2, [r["dxi_Ch1_vs_SFHo"] for r in lit], height=h, color="#1f77b4", label=r"Ch 1 / NS ($s\approx 3.5$–$3.8$)")
    ax.axvline(0.0, color="k", lw=0.9)
    ax.axvspan(-cut_span / 2.0, cut_span / 2.0, color="crimson", alpha=0.12,
               label=rf"Cross-suite span ($\pm {cut_span/2.0:.3f}$)")
    ax.set_yticks(y)
    ax.set_yticklabels([r["eos"].replace("_", " ") for r in lit], fontsize=8.8)
    ax.set_xlabel(r"Model $\Delta \xi_{2.5}$ relative to SFHo")
    ax.set_title("(a) Literature EOS shifts (param.-dep. est.)")
    ax.grid(alpha=0.25, axis="x")
    ax.legend(loc="lower right", fontsize=7.4, frameon=True)

    # Panel (b): Skyrme s_M vs s_P separation across Ch 3, Ch 1, Ch 2
    ax = axes[1]
    cats = ["Ch 3/Ch 1*\n$\\Delta\\xi_{2.5}$ (s≈4.4)", "Ch 1/NS\n$\\Delta\\xi_{2.5}$ (s≈3.65)", "Ch 2/NS\n$|\\Delta M_{\\max}(0)|$ [$M_\\odot$]"]
    orth = cm["orthogonality_sM_vs_sP"]
    raw_sm = [orth["Ch3_dxi_sM"], orth["Ch1_dxi_sM"], orth["Ch2_dM0_sM"]]
    raw_sp = [orth["Ch3_dxi_sP"], orth["Ch1_dxi_sP"], orth["Ch2_dM0_sP"]]
    v_sm = [abs(v) for v in raw_sm]
    v_sp = [abs(v) for v in raw_sp]
    xc = np.arange(3)
    w = 0.34
    ax.bar(xc - w / 2, v_sm, width=w, color="#1f77b4", edgecolor="k", label=r"Skyrme $s_M$ ($m^\star/m_n: 0.95\to 0.55$)")
    ax.bar(xc + w / 2, v_sp, width=w, color="#d62728", edgecolor="k", label=r"Skyrme $s_P$ ($P_{\rm SNM}^{(4)}: 100\to 150$)")
    for i, (a, ra, b, rb) in enumerate(zip(v_sm, raw_sm, v_sp, raw_sp)):
        lbl_a = f"{ra:+.3f}".replace("-", "−") if ra < 0 else f"{a:.3f}"
        lbl_b = f"{rb:+.3f}".replace("-", "−") if rb < 0 else f"{b:.3f}"
        ax.text(i - w / 2, a + 0.012, lbl_a, ha="center", fontsize=7.9)
        ax.text(i + w / 2, b + 0.012, lbl_b, ha="center", fontsize=7.9)
    ax.set_xticks(xc)
    ax.set_xticklabels(cats, fontsize=8.6)
    ax.set_ylabel(r"Model boundary span ($|\Delta\xi_{2.5}|$ or $|\Delta M_{\max}(0)|$)")
    ax.set_title(r"(b) $s_M$ vs $s_P$ by regime (low-$s$ fails; see text)")
    ax.set_ylim(0, 0.54)
    m55 = [r for r in rows if r["eos"] == "sM_m0.55"][0]
    ax.text(0.02, 0.96, f"*$m^\\star=0.55$ Ch 3:\nextrap. ($\\xi={m55['xi_Ch3']:.2f}, s={m55['s_Ch3']:.2f}$)",
            transform=ax.transAxes, fontsize=7.0, va="top", color="#444444")
    ax.grid(alpha=0.25, axis="y")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True)

    # Panel (c): 14-case parameter sensitivity sweep
    ax = axes[2]
    sw = cm["sensitivity_sweeps"]
    pnames = ["sM_span_m0.55_minus_m0.95", "sP_span_P150_minus_P100", "DD2_minus_LS180", "DD2_minus_LS220", "SRO_minus_SFHo"]
    plbls = [r"$s_M$ ($0.95\to 0.55$)*", r"$s_P$ ($100\to 150$)", "DD2 − LS180", "DD2 − LS220", "SRO − SFHo"]
    yp = np.arange(len(pnames))
    for i, pn in enumerate(pnames):
        c3 = [v["dxi_Ch3"] for v in sw[pn].values()]
        c1 = [v["dxi_Ch1"] for v in sw[pn].values()]
        b3 = sw[pn]["baseline"]["dxi_Ch3"]
        b1 = sw[pn]["baseline"]["dxi_Ch1"]
        ax.plot([min(c3), max(c3)], [i - 0.14, i - 0.14], color="#9467bd", lw=3.2, solid_capstyle="round")
        ax.scatter([b3], [i - 0.14], color="#9467bd", s=55, edgecolor="k", zorder=5, label=("Ch 3 sweep range" if i == 0 else None))
        ax.plot([min(c1), max(c1)], [i + 0.14, i + 0.14], color="#1f77b4", lw=3.2, solid_capstyle="round")
        ax.scatter([b1], [i + 0.14], color="#1f77b4", s=55, edgecolor="k", zorder=5, label=("Ch 1 sweep range" if i == 0 else None))
    ax.axvline(cut_span, color="crimson", ls="--", lw=1.3, label=f"Cross-suite span ({cut_span:.3f})")
    ax.set_yticks(yp)
    ax.set_yticklabels(plbls, fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel(r"Model $\Delta \xi_{2.5}$ shift (14-case sweep)")
    ax.set_title("(c) Parameter sensitivity (unvalidated cuts)")
    ax.grid(alpha=0.25, axis="x")
    ax.legend(loc="lower right", fontsize=7.4, frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_eos_shifts_orthogonality.png"))
    plt.close(fig)


def fig3_discordance_audit(da, cm):
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.9))

    # Panel (a): Misclassification of Ch 1 BHSNe (EA26 18 + B25 2) and Ch 4 silent (B25 2)
    # Corrected Maltsev Table 2: xi=0.314 and M_CO=5.6 removed (they are LOWER SN thresholds!)
    ax = axes[0]
    rules = [
        "OO11\n$\\xi>0.45$",
        "Maltsev 1-cut\n$\\xi>0.38$",
        "Maltsev T2 up\n$\\xi>0.544$",
        "Maltsev T2 up\n$\\xi>0.544$ or\n$M_{\\rm CO}>16.2$",
    ]
    keys = ["OO11_xi>0.45", "Maltsev_xi>0.38", "Maltsev_T2_upper_xi>0.544", "Maltsev_T2_upper_xi_or_MCO"]
    ea_mis = [da["ea26_23_confusion"][k]["frac"] * 100 for k in keys]
    bv_ch1 = [
        da["burrows_21_confusion"][k]["by_channel_pred_fail"]["BH_Ch1_BHSN"][0] / 2 * 100
        if k in da["burrows_21_confusion"] else np.nan
        for k in keys
    ]
    bv_ch4_miss = [
        (2 - da["burrows_21_confusion"][k]["by_channel_pred_fail"]["BH_Ch4_silent"][0]) / 2 * 100
        if k in da["burrows_21_confusion"] else np.nan
        for k in keys
    ]
    x = np.arange(len(rules))
    w = 0.25
    ax.bar(x[:3] - w, ea_mis[:3], width=w, color="#1f77b4", edgecolor="k", label="EA26 Ch 1 BHSNe → 'failed' (n=18)")
    ax.bar(x[:3], bv_ch1[:3], width=w, color="#d62728", edgecolor="k", label="B25 Ch 1 BHSNe → 'failed' (n=2)")
    ax.bar(x[:3] + w, bv_ch4_miss[:3], width=w, color="#333333", edgecolor="k", label="B25 Ch 4 silent → 'SN' (n=2)")
    # 4th group: EA26 only (M_CO not in Burrows+2025 Table 1)
    ax.bar([x[3] - w], [ea_mis[3]], width=w, color="#1f77b4", edgecolor="k")

    for i in range(3):
        ax.text(i - w, ea_mis[i] + 2, f"{ea_mis[i]:.0f}%", ha="center", fontsize=6.8)
        ax.text(i, bv_ch1[i] + 2, f"{bv_ch1[i]:.0f}%", ha="center", fontsize=6.8)
        ax.text(i + w, bv_ch4_miss[i] + 2, f"{bv_ch4_miss[i]:.0f}%", ha="center", fontsize=6.8)
    u_lbl = da["ea26_23_confusion"]["Maltsev_T2_upper_xi_or_MCO"]["BHSN_misclassified_as_failed"]
    ax.text(x[3] - w, ea_mis[3] + 2, f"{ea_mis[3]:.0f}%\n({u_lbl})", ha="center", fontsize=6.9)
    ax.text(x[3] + 0.14, 14.0, "B25:\nN/A\n(no $M_{\\rm CO}$)", ha="center", fontsize=6.7, color="#555555")

    ax.set_xticks(x)
    ax.set_xticklabels(rules, fontsize=8.3)
    ax.set_ylabel("Misclassification rate [%]")
    ax.set_xlim(-0.52, 3.55)
    ax.set_ylim(0, 140)
    ax.set_title("(a) Channel confusion by published threshold rules")
    ax.grid(alpha=0.25, axis="y")
    ax.legend(loc="upper center", ncol=1, fontsize=7.3, frameon=True)

    # Panel (b): Head-to-head comparison: model EOS shift estimates vs modeling / progenitor-set width
    ax = axes[1]
    sw = cm["sensitivity_sweeps"]
    labels = [
        r"Ch 3 est.: $s_M$ ($0.95\to 0.55$)*",
        r"Ch 3 est.: DD2 − LS180",
        r"Ch 3 est.: DD2 − LS220",
        r"Ch 3 est.: SRO − SFHo",
        r"Ch 1 est.: DD2 − LS180",
        r"Ch 1 est.: DD2 − LS220",
        r"Ch 1 est.: $s_M$ ($0.95\to 0.55$)",
        r"Ch 1 est.: $s_P$ ($100\to 150$)",
        r"Prog. set (S18 vs S16, 20$M_\odot$)",
        r"Cross-suite cut span (M25/B25/EA26)",
    ]
    vals = [
        sw["sM_span_m0.55_minus_m0.95"]["baseline"]["dxi_Ch3"],
        sw["DD2_minus_LS180"]["baseline"]["dxi_Ch3"],
        sw["DD2_minus_LS220"]["baseline"]["dxi_Ch3"],
        sw["SRO_minus_SFHo"]["baseline"]["dxi_Ch3"],
        sw["DD2_minus_LS180"]["baseline"]["dxi_Ch1"],
        sw["DD2_minus_LS220"]["baseline"]["dxi_Ch1"],
        sw["sM_span_m0.55_minus_m0.95"]["baseline"]["dxi_Ch1"],
        sw["sP_span_P150_minus_P100"]["baseline"]["dxi_Ch1"],
        da["head_to_head"]["prog_set_S18_vs_S16_M20_dxi25"],
        da["head_to_head"]["self_cut_span_xi25"],
    ]
    cols = ["#9467bd"] * 4 + ["#1f77b4"] * 4 + ["#ff7f0e", "#d62728"]
    y = np.arange(len(labels))
    ax.barh(y, vals, color=cols, edgecolor="k", height=0.65)
    for i, v in enumerate(vals):
        ax.text(v + 0.008, i, f"{v:.3f}", va="center", fontsize=8.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlabel(r"Shift width in compactness $|\Delta \xi_{2.5}|$")
    ax.set_xlim(0, max(vals) * 1.18)
    ax.set_title("(b) Model EOS shift estimates vs modeling width")
    ax.grid(alpha=0.25, axis="x")

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_discordance_audit.png"))
    plt.close(fig)


def fig4_multid_eos_audits(cm):
    """3-panel diagnostic figure visualizing the three out-of-sample physics audits:
    (a) Controlled 4-EOS 2D 60 Msun BHSN test (2411.11969 Table 1 + 2605.01405 SFHo)
    (b) Exact 18/18 2D BHSN post-revival cooling entropies (2605.01405 Fig. 6 vs 1D tracks)
    (c) Out-of-sample 1D crossing-mass audit on 11 literature EOSs (2001.10434 Fig. 13 bottom)
    """
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.9))

    # Panel (a): 60 Msun controlled multi-EOS 2D BHSN test
    ax = axes[0]
    ea25 = cm["out_of_sample_tests"]["EA25_60Msun_3EOS"]
    ea60 = [r for r in cm["out_of_sample_tests"]["EA26_23"] if r["M_ZAMS"] == 60.0][0]
    t_obs = [ea60["t_BH_obs_s"]] + [r["t_BHF_s"] for r in ea25["models"]]
    t_fail = [ea60["t_fail_SFHo_pred"]] + [r["t_fail_pred_s"] for r in ea25["models"]]
    t_bhsn = [ea60["t_multiD_eta023_s"]] + [r["t_BHSN_base_eta023_s"] for r in ea25["models"]]
    etas = [ea60["eta_acc_implied"]] + [r["eta_acc_implied_tsr"] for r in ea25["models"]]
    lbls = [
        f"SFHo\n(EA26)\n$\\eta_{{0.30}}$={etas[0]:.2f}",
        f"$m^\\star=0.95$\n(EA25)\n$\\eta_{{t_{{\\rm sr}}}}$={etas[1]:.2f}",
        f"$m^\\star=0.75$\n(EA25)\n$\\eta_{{t_{{\\rm sr}}}}$={etas[2]:.2f}",
        f"$m^\\star=0.55$\n(EA25)\n$\\eta_{{t_{{\\rm sr}}}}$={etas[3]:.2f}",
    ]

    x = np.arange(4)
    w = 0.25
    t_ch3 = cm["baseline_params"]["t_Ch3_s"]
    r_obs = ea25["obs_tBHF_ratio_m055_over_m095"]
    r_mod = ea25["pred_tBHSN_base_ratio_m055_over_m095"]
    ax.bar(x - w, t_fail, width=w, color="#8c8c8c", edgecolor="k", label=r"Model 1D $t_{\rm fail}$")
    ax.bar(x, t_obs, width=w, color="#1f77b4", edgecolor="k", label=rf"Obs. 2D $t_{{\rm BHF}}$ ($m_{{0.55}}/m_{{0.95}}$: {r_obs:.2f}$\times$)")
    ax.bar(x + w, t_bhsn, width=w, color="#ff7f0e", edgecolor="k", label=rf"Model const-$\eta$ ($m_{{0.55}}/m_{{0.95}}$: {r_mod:.2f}$\times$)")
    for i in range(4):
        ax.text(i - 0.03, t_obs[i] + 0.07, f"{t_obs[i]:.2f}s", ha="center", fontsize=6.3, color="#08519c", fontweight="bold")
    ax.axhline(t_ch3, color="#9467bd", ls=":", lw=1.1, label=f"Ch 3 cutoff ({t_ch3:.2f} s)")
    ax.annotate("Ch 3 miss\n(SFHo & m0.95)", xy=(-0.25, 0.52), xytext=(0.12, 2.05),
                ha="center", fontsize=7.2, color="#7b3294",
                arrowprops=dict(arrowstyle="->", color="#7b3294", lw=0.9))
    ax.annotate("", xy=(0.75, 0.48), xytext=(0.45, 1.98),
                arrowprops=dict(arrowstyle="->", color="#7b3294", lw=0.9))
    ax.set_xticks(x)
    ax.set_xticklabels(lbls, fontsize=7.6)
    ax.set_ylabel("Collapse time [s]")
    ax.set_ylim(0, 4.1)
    ax.set_title(r"(a) Controlled 2D $60\,M_\odot$ EOS test (EA25/26)")
    ax.grid(alpha=0.25, axis="y")
    ax.legend(loc="upper left", fontsize=6.8, frameon=True)

    # Panel (b): EA26 Fig. 6 2D cooling entropy vs 1D tracks
    ax = axes[1]
    cool = cm["out_of_sample_tests"]["EA26_2D_cooling_entropy_audit"]
    ea_bh = [r for r in cm["out_of_sample_tests"]["EA26_23"] if r.get("s_BH_obs_fig6") is not None]
    ts = np.array([r["t_BH_obs_s"] for r in ea_bh])
    s1d = np.array([r["s_cross"] for r in ea_bh])
    s2d = np.array([r["s_BH_obs_fig6"] for r in ea_bh])
    ax.axhspan(1.9, 2.5, color="#d62728", alpha=0.10, label=r"$s\leq 2.5$: $s_P \gtrsim s_M$ in $M_{\max}$")
    ax.scatter(ts, s1d, marker="^", c="#8c8c8c", edgecolor="k", s=42, label=r"1D-track pred $s_{\rm cross}$", zorder=4)
    ax.scatter(ts, s2d, marker="o", c="#1f77b4", edgecolor="k", s=50, label=r"Obs. 2D Fig. 6 $s_{\rm BH}$", zorder=5)
    for t_i, a_i, b_i in zip(ts, s1d, s2d):
        ax.plot([t_i, t_i], [b_i + 0.06, a_i - 0.06], ":", color="#1f77b4", lw=0.8, alpha=0.7)
    ax.annotate("20 & 27 $M_\\odot$\n($s_{2\\rm D}=2.17$–$2.24$)\n$s_P$ > $s_M$ in $M_{\\max}$",
                xy=(4.4, 2.22), xytext=(3.02, 2.86), fontsize=7.3,
                bbox=dict(boxstyle="round,pad=0.25", fc="#fff8e6", ec="#c07000", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#c07000", lw=0.9))
    ax.set_xlabel(r"Observed 2D collapse time $t_{\rm BH}$ [s]")
    ax.set_ylabel(r"PNS entropy at collapse $s$ [$k_B\,\mathrm{baryon}^{-1}$]")
    ax.set_title(rf"(b) 2D BHSN cooling: med $\Delta s={cool['ds_2D_minus_1D_median']:.2f}$, $r={cool['pearson_r_tBH_ds']:.2f}$")
    ax.set_xlim(0.4, 5.1)
    ax.set_ylim(1.9, 4.75)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", fontsize=7.2, frameon=True)

    # Panel (c): Out-of-sample 11-EOS crossing-mass check (2001.10434 Fig. 13 bottom)
    ax = axes[2]
    s40_aud = cm["out_of_sample_tests"]["s40WH07_11_lit_EOS_crossing_audit"]
    s40 = s40_aud["rows"]
    cal4 = [r for r in s40 if not r["unseen_in_beta_cal"]]
    uns7 = [r for r in s40 if r["unseen_in_beta_cal"]]
    ax.scatter([r["M_sim"] for r in cal4], [r["M_pred"] for r in cal4],
               marker="o", c="#1f77b4", edgecolor="k", s=58, label="4 cal. EOSs (LS180/SFHo/SRO/DD2)", zorder=5)
    ax.scatter([r["M_sim"] for r in uns7 if not r["below_099_Mmax_in_fig13"]],
               [r["M_pred"] for r in uns7 if not r["below_099_Mmax_in_fig13"]],
               marker="D", c="#2ca02c", edgecolor="k", s=56, label="Unseen EOSs (>0.99 $M_{\\max}$)", zorder=5)
    ax.scatter([r["M_sim"] for r in uns7 if r["below_099_Mmax_in_fig13"]],
               [r["M_pred"] for r in uns7 if r["below_099_Mmax_in_fig13"]],
               marker="s", c="#d62728", edgecolor="k", s=62, label="Unseen EOSs (<0.99 $M_{\\max}$)", zorder=6)
    gg = np.linspace(2.05, 2.64, 50)
    ax.plot(gg, gg, "k-", lw=1.1)
    ax.fill_between(gg, gg - 0.05, gg + 0.05, color="gray", alpha=0.14, label=r"$\pm 0.05\,M_\odot$")
    offsets = {
        "FSU_Gold": (-0.125, 0.085), "H_Shen": (-0.14, 0.035), "H_Shen_Lambda": (0.045, -0.075),
        "LS180": (0.02, -0.055), "DD2": (0.005, -0.095),
    }
    for r in s40:
        if r["eos"] in offsets:
            dx, dy = offsets[r["eos"]]
            lbl = r["eos"].replace("_", " ")
            if r["eos"] == "FSU_Gold":
                lbl += f"\n({r['dM_sim_minus_pred']:+.3f})"
            ax.annotate(lbl, xy=(r["M_sim"], r["M_pred"]), xytext=(r["M_sim"] + dx, r["M_pred"] + dy),
                        fontsize=7.2, arrowprops=dict(arrowstyle="->", color="#444444", lw=0.7))
    ax.set_xlabel(r"Published 1D GR $M_{\rm grav}^{\rm BH}$ [$M_\odot$]")
    ax.set_ylabel(r"Model crossing $M_{\rm cross}$ [$M_\odot$]")
    ax.set_title(rf"(c) s40WH07 11-EOS check (unseen med ${s40_aud['unseen7_med_abs_dM_Msun']:.3f}\,M_\odot$)")
    ax.set_xlim(2.07, 2.62)
    ax.set_ylim(2.07, 2.63)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", fontsize=6.8, frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_multid_eos_audits.png"))
    plt.close(fig)


if __name__ == "__main__":
    with open(os.path.join(OUT_DIR, "channel_model_results.json")) as f:
        cm = json.load(f)
    with open(os.path.join(OUT_DIR, "discordance_audit_results.json")) as f:
        da = json.load(f)
    fig1_calibration_and_blind(cm)
    fig2_eos_shifts_orthogonality(cm, da)
    fig3_discordance_audit(da, cm)
    fig4_multid_eos_audits(cm)
    print("Generated fig1..fig4.")
