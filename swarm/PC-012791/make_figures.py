"""Generate 3 publication-grade figures for PC-012791."""
from __future__ import annotations
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11,
    "legend.fontsize": 8.0, "figure.dpi": 150,
})


def fig1_calibration_and_blind(cm):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.7))

    # Panel (a): Calibration to 12 Schneider+2020 failed-SN anchors + blind SRO 0.95 & B25 m100!
    ax = axes[0]
    cal = cm["calibration"]["rows"]
    t_obs = np.array([r["t_obs"] for r in cal])
    t_1p = np.array([r["t_pred_1p"] for r in cal])
    colors = {"LS180": "#ff7f0e", "SFHo": "#1f77b4", "SRO": "#1f77b4", "DD2": "#2ca02c"}
    for r in cal:
        if r["eos"].startswith("sM"):
            c, mk = "#9467bd", "s"
        elif r["eos"].startswith("sP"):
            c, mk = "#d62728", "^"
        else:
            c, mk = "#1f77b4", "o"
        ax.loglog([r["t_obs"]], [r["t_pred_1p"]], marker=mk, color=c, ms=7.5, markeredgecolor="k", zorder=4)
    # Legend proxies
    ax.scatter([], [], marker="o", c="#1f77b4", edgecolor="k", label="s40WH07 (LS180/SFHo/SRO/DD2)")
    ax.scatter([], [], marker="s", c="#9467bd", edgecolor="k", label=r"Skyrme $s_M$ (u75, s50)")
    ax.scatter([], [], marker="^", c="#d62728", edgecolor="k", label=r"Skyrme $s_P$ (u75, s50)")
    # Blind failed/aborted points
    sro95 = cm["blind_tests"]["SRO_095"]
    ax.errorbar([sro95["obs_2D_s"]], [sro95["pred_fail_s18_s"]],
                xerr=[[sro95["obs_2D_s"] - sro95["obs_2D_2xres_s"]], [0.0]],
                fmt="*", color="#ff7f0e", ms=13, markeredgecolor="k", ecolor="#ff7f0e", lw=1.4,
                label="Blind: SRO 0.95 2D (bar=2x res)", zorder=6)
    ax.loglog([sro95["obs_3D_s"]], [sro95["pred_fail_s18_s"]], marker="*", color="#17becf", ms=12,
              markeredgecolor="k", label="Blind: SRO 0.95 3D (~1 s)", zorder=6)
    eta = cm["blind_tests"]["eta_acc_implied"]
    ax.loglog([eta["B25_m100_obs_s"]], [eta["B25_m100_fail_pred_s"]], marker="D", color="#2ca02c", ms=8,
              markeredgecolor="k", label="Blind: B25 m100 (Ch 3, SFHo)", zorder=6)
    gg = np.logspace(np.log10(0.18), np.log10(6.5), 50)
    ax.loglog(gg, gg, "k-", lw=1.2)
    ax.fill_between(gg, gg * 0.85, gg * 1.15, color="gray", alpha=0.14, label=r"$\pm 15\%$ band")
    ax.set_xlabel(r"Published $t_{\mathrm{BH}}$ [s]")
    ax.set_ylabel(r"Predicted failed-SN $t_{\mathrm{BH}}^{\mathrm{fail}}$ [s]")
    ax.set_title(f"(a) 1-param failed-SN calibration ($\\beta={cm['calibration']['beta_1p']:.3f}$, med err {cm['calibration']['med_abs_rel_err_1p']*100:.1f}%)")
    ax.set_xlim(0.18, 6.5); ax.set_ylim(0.18, 6.5)
    ax.grid(alpha=0.25, which="both")
    ax.legend(loc="upper left", fontsize=7.4, frameon=True)

    # Panel (b): Blind SFHo channel map (t_fail^SFHo vs observed t_BH / outcome for EA26 + Burrows25)
    ax = axes[1]
    ea = cm["blind_tests"]["EA26_23"]
    bv = cm["blind_tests"]["Burrows25_21"]
    eta_b = cm["baseline_params"]["eta_acc"]
    t_rev = cm["baseline_params"]["t_rev_s"]
    xg = np.linspace(0.10, 0.90, 200)
    # Plot t_BH^fail vs xi_2.5 for SFHo via power law normalized to m100/m40
    # Better: plot EA26 (18 BHSNe + 5 nonBH) and Burrows25 (6 BH + 15 NS) in (xi_2.5, t_BH or t_max)!
    t_ea_ch1 = [r["t_fail_SFHo_pred"] for r in ea if r["outcome"] == "BHSN_Ch1"]
    xi_ea_ch1 = [r["xi_25"] for r in ea if r["outcome"] == "BHSN_Ch1"]
    t_ea_nb = [r["t_fail_SFHo_pred"] for r in ea if r["outcome"] != "BHSN_Ch1"]
    xi_ea_nb = [r["xi_25"] for r in ea if r["outcome"] != "BHSN_Ch1"]
    # Plot predicted BHSN curve vs xi_2.5 (using EA26 exact t_fail_SFHo values sorted!)
    xs_s, ys_s = zip(*sorted(zip(xi_ea_ch1 + [r["xi_25"] for r in bv if r["t_fail_SFHo_pred"] is not None],
                                 [t_rev + (tf - t_rev) / eta_b for tf in (t_ea_ch1 + [r["t_fail_SFHo_pred"] for r in bv if r["t_fail_SFHo_pred"] is not None])])))
    xs_f, ys_f = zip(*sorted(zip([r["xi_25"] for r in bv if r["t_fail_SFHo_pred"] is not None] + xi_ea_ch1,
                                 [r["t_fail_SFHo_pred"] for r in bv if r["t_fail_SFHo_pred"] is not None] + t_ea_ch1)))
    ax.semilogy(xs_f, ys_f, "k--", lw=1.4, label=r"Model $t_{\mathrm{BH}}^{\mathrm{fail}}$ (SFHo)")
    ax.semilogy(xs_s, ys_s, color="#1f77b4", lw=2.0, label=rf"Model Ch 1 ($\eta_{{\rm acc}}={eta_b:.2f}$)")
    # Actual Burrows+2025 points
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
    # EA26 xi range band for 18 BHSNe
    tpts = cm["blind_tests"]["EA26_fig5_tbh_s"]
    ax.axvspan(min(xi_ea_ch1), max(xi_ea_ch1), ymin=0.25, ymax=0.75, color="#1f77b4", alpha=0.08, label=r"EA26 18 BHSNe $\xi_{2.5}$")
    ax.plot([min(xi_ea_ch1), max(xi_ea_ch1)], [max(tpts), min(tpts)], ":", color="#1f77b4", lw=1.6, label=r"EA26 endpoints (0.75–4.71 s)")
    ax.axhline(0.55, color="#9467bd", ls=":", lw=1.1)
    ax.axhline(5.0, color="gray", ls=":", lw=1.1)
    ax.text(0.55, 0.44, "Ch 3 (<0.55 s)", color="#9467bd", fontsize=7.5)
    ax.text(0.02, 5.5, "t_max = 5 s", color="gray", fontsize=7.5)
    ax.set_xlabel(r"Compactness $\xi_{2.5}$")
    ax.set_ylabel(r"Collapse or max simulation time [s]")
    ax.set_title("(b) Blind SFHo channel map: B25 (3D) + EA26 (2D)")
    ax.set_xlim(-0.02, 0.88); ax.set_ylim(0.22, 13.0)
    ax.grid(alpha=0.25, which="both")
    ax.legend(loc="lower left", fontsize=6.7, frameon=True, ncol=2)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_calibration_and_blind.png"))
    plt.close(fig)


def fig2_eos_shifts_orthogonality(cm):
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.9))
    rows = cm["eos_boundary_shifts"]

    # Panel (a): Ch 3 (early, s~4.3-5.0) vs Ch 1 (mid, s~3.2-3.5) dxi_2.5 relative to SFHo
    ax = axes[0]
    lit = [r for r in rows if r["group"] == "literature_EOS"]
    lit.sort(key=lambda r: r["dxi_Ch3_vs_SFHo"])
    y = np.arange(len(lit))
    h = 0.36
    ax.barh(y - h/2, [r["dxi_Ch3_vs_SFHo"] for r in lit], height=h, color="#9467bd", label=r"Ch 3 / Ch 1 ($s\approx 4.4$–$4.5$)")
    ax.barh(y + h/2, [r["dxi_Ch1_vs_SFHo"] for r in lit], height=h, color="#1f77b4", label=r"Ch 1 / NS ($s\approx 3.5$–$3.8$)")
    ax.axvline(0.0, color="k", lw=0.9)
    # Cross-suite self-cut span band (+/- 0.055 around 0)
    ax.axvspan(-0.055, 0.055, color="crimson", alpha=0.12, label=r"Code/suite span ($\pm 0.055$)")
    ax.set_yticks(y)
    ax.set_yticklabels([r["eos"].replace("_", " ") for r in lit], fontsize=8.8)
    ax.set_xlabel(r"$\Delta \xi_{2.5}$ relative to SFHo")
    ax.set_title("(a) Literature EOS boundary shifts")
    ax.grid(alpha=0.25, axis="x")
    ax.legend(loc="lower right", fontsize=7.6, frameon=True)

    # Panel (b): Skyrme s_M vs s_P orthogonality across Ch 3, Ch 1, Ch 2!
    ax = axes[1]
    sm = [r for r in rows if r["group"] == "sM"]
    sp = [r for r in rows if r["group"] == "sP"]
    # Plot Ch3 shift, Ch1 shift, and Ch2 cold mass shift side by side as normalized span bars!
    cats = ["Ch 3/Ch 1\n$\\Delta\\xi_{2.5}$ (s≈4.4)", "Ch 1/NS\n$\\Delta\\xi_{2.5}$ (s≈3.65)", "Ch 2/NS\n$\\Delta M_{\\max}(0)$ [$M_\\odot$]"]
    orth = cm["orthogonality_sM_vs_sP"]
    v_sm = [abs(orth["Ch3_dxi_sM"]), abs(orth["Ch1_dxi_sM"]), abs(orth["Ch2_dM0_sM"])]
    v_sp = [abs(orth["Ch3_dxi_sP"]), abs(orth["Ch1_dxi_sP"]), abs(orth["Ch2_dM0_sP"])]
    xc = np.arange(3)
    w = 0.34
    ax.bar(xc - w/2, v_sm, width=w, color="#1f77b4", edgecolor="k", label=r"Skyrme $s_M$ ($m^\star/m_n: 0.55\to 0.95$)")
    ax.bar(xc + w/2, v_sp, width=w, color="#d62728", edgecolor="k", label=r"Skyrme $s_P$ ($P_{\rm SNM}^{(4)}: 100\to 150$)")
    for i, (a, b) in enumerate(zip(v_sm, v_sp)):
        ax.text(i - w/2, a + 0.012, f"{a:.3f}", ha="center", fontsize=8.0)
        ax.text(i + w/2, b + 0.012, f"{b:.3f}", ha="center", fontsize=8.0)
    ax.set_xticks(xc)
    ax.set_xticklabels(cats, fontsize=8.8)
    ax.set_ylabel(r"Absolute channel boundary span ($\Delta\xi_{2.5}$ or $M_\odot$)")
    ax.set_title(r"(b) $s_M$ vs $s_P$ orthogonality by channel")
    ax.set_ylim(0, max(max(v_sm), max(v_sp)) * 1.24)
    ax.grid(alpha=0.25, axis="y")
    ax.legend(loc="upper right", fontsize=7.6, frameon=True)

    # Panel (c): Sensitivity sweep bands for key EOS shifts (Ch 3 & Ch 1)
    ax = axes[2]
    sw = cm["sensitivity_sweeps"]
    pnames = ["sM_span_m0.55_minus_m0.95", "sP_span_P150_minus_P100", "DD2_minus_LS180", "DD2_minus_LS220", "SRO_minus_SFHo"]
    plbls = [r"$s_M$ (0.55–0.95)", r"$s_P$ (150–100)", "DD2 − LS180", "DD2 − LS220", "SRO − SFHo"]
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
    ax.axvline(0.110, color="crimson", ls="--", lw=1.3, label=r"Cross-suite span (0.110)")
    ax.set_yticks(yp)
    ax.set_yticklabels(plbls, fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$\Delta \xi_{2.5}$ shift (13-case parameter sweep)")
    ax.set_title("(c) Robustness vs nuisance parameters")
    ax.grid(alpha=0.25, axis="x")
    ax.legend(loc="lower right", fontsize=7.6, frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_eos_shifts_orthogonality.png"))
    plt.close(fig)


def fig3_discordance_audit(da, cm):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.7))

    # Panel (a): Misclassification of Ch 1 BHSNe (EA26 18 + B25 2) and Ch 4 silent (B25 2) by threshold rules
    ax = axes[0]
    rules = ["OO11\n$\\xi>0.45$", "Maltsev\n$\\xi>0.38$", "Maltsev\n$\\xi>0.314$", "Maltsev\n$\\xi>0.544$"]
    keys = ["OO11_xi>0.45", "Maltsev_xi>0.38", "Maltsev_xi>0.314", "Maltsev_xi>0.544"]
    ea_mis = [da["ea26_23_confusion"][k]["frac"] * 100 for k in keys]
    bv_ch1 = [da["burrows_21_confusion"][k]["by_channel_pred_fail"]["BH_Ch1_BHSN"][0] / 2 * 100 for k in keys]
    bv_ch4_miss = [(2 - da["burrows_21_confusion"][k]["by_channel_pred_fail"]["BH_Ch4_silent"][0]) / 2 * 100 for k in keys]
    x = np.arange(len(rules))
    w = 0.25
    ax.bar(x - w, ea_mis, width=w, color="#1f77b4", edgecolor="k", label="EA26 Ch 1 BHSNe → 'failed' (n=18)")
    ax.bar(x, bv_ch1, width=w, color="#d62728", edgecolor="k", label="B25 Ch 1 BHSNe → 'failed' (n=2)")
    ax.bar(x + w, bv_ch4_miss, width=w, color="#333333", edgecolor="k", label="B25 Ch 4 silent → 'SN' (n=2)")
    for i in range(len(rules)):
        ax.text(i - w, ea_mis[i] + 2, f"{ea_mis[i]:.0f}%", ha="center", fontsize=7.5)
        ax.text(i, bv_ch1[i] + 2, f"{bv_ch1[i]:.0f}%", ha="center", fontsize=7.5)
        ax.text(i + w, bv_ch4_miss[i] + 2, f"{bv_ch4_miss[i]:.0f}%", ha="center", fontsize=7.5)
    ax.set_xticks(x); ax.set_xticklabels(rules, fontsize=8.8)
    ax.set_ylabel("Misclassification rate [%]")
    ax.set_ylim(0, 136)
    ax.set_title("(a) Channel confusion by 1-parameter threshold rules")
    ax.grid(alpha=0.25, axis="y")
    ax.legend(loc="upper center", ncol=1, fontsize=7.3, frameon=True)

    # Panel (b): Head-to-head comparison: EOS shift vs Code / Dim / Mass-loss / STIR shifts
    ax = axes[1]
    sw = cm["sensitivity_sweeps"]
    labels = [
        r"Ch 3 EOS: $s_M$ (0.55–0.95)",
        r"Ch 3 EOS: DD2 − LS180",
        r"Ch 3 EOS: DD2 − LS220",
        r"Ch 3 EOS: SRO − SFHo",
        r"Ch 1 EOS: DD2 − LS180",
        r"Ch 1 EOS: DD2 − LS220",
        r"Ch 1 EOS: $s_M$ (0.55–0.95)",
        r"Ch 1 EOS: $s_P$ (150–100)",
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
    cols = ["#9467bd"]*4 + ["#1f77b4"]*4 + ["#ff7f0e", "#d62728"]
    y = np.arange(len(labels))
    ax.barh(y, vals, color=cols, edgecolor="k", height=0.65)
    for i, v in enumerate(vals):
        ax.text(v + 0.008, i, f"{v:.3f}", va="center", fontsize=8.0)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel(r"Shift width in compactness $|\Delta \xi_{2.5}|$")
    ax.set_xlim(0, max(vals) * 1.18)
    ax.set_title("(b) EOS shifts vs modeling / mass-loss uncertainty")
    ax.grid(alpha=0.25, axis="x")

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_discordance_audit.png"))
    plt.close(fig)


if __name__ == "__main__":
    cm = json.load(open(os.path.join(OUT_DIR, "channel_model_results.json")))
    da = json.load(open(os.path.join(OUT_DIR, "discordance_audit_results.json")))
    fig1_calibration_and_blind(cm)
    fig2_eos_shifts_orthogonality(cm)
    fig3_discordance_audit(da, cm)
    print("Generated fig1..fig3 in work/PC-012791/")
