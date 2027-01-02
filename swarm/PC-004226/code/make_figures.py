"""
Publication-Quality Figure Generator for PC-004226.
Reads compact processed JSONs (`survey_results.json`, `convergence_results.json`)
and generates 4 multi-panel figures in `figures/`.
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import oblique_budget as ob

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "figure.dpi": 220,
    "savefig.bbox": "tight",
})


def load_data(data_dir):
    with open(os.path.join(data_dir, "survey_results.json")) as f:
        survey = json.load(f)
    conv_path = os.path.join(data_dir, "convergence_results.json")
    conv = json.load(open(conv_path)) if os.path.exists(conv_path) else None
    return survey, conv


def make_fig1(survey, out_dir):
    """Fig 1: Multi-encounter regime map of Q_par_ICW/LET and Q_obl_ICW/LET vs A_core."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0))

    # Extract arrays
    A_c = np.array([r["vdf_fit"]["A_core"] for r in survey])
    sig_pk = np.array([r["sig_lh_pk"] for r in survey])
    eps = np.array([r["cascade"]["eps_LET_med"] for r in survey])
    qpar = np.array([r["Q_par_ICW_bm_mean"] for r in survey])
    qpar_lo = np.array([r["Q_par_ICW_bm_ci95"][0] for r in survey])
    qpar_hi = np.array([r["Q_par_ICW_bm_ci95"][1] for r in survey])
    qrbf = np.array([r["Q_par_ICW_rbf_mean"] for r in survey])
    qobl = np.array([r["Q_obl_ICW_tot_best"] for r in survey])
    qobl_lo = np.array([r["Q_obl_LH_min"] + r["Q_obl_KAW_min"] for r in survey])
    qobl_hi = np.array([r["Q_obl_LH_max"] + r["Q_obl_KAW_max"] for r in survey])
    qobl_1530_lo = np.array([r.get("Q_obl_LH_15_30_min", r["Q_obl_LH_min"]) + r["Q_obl_KAW_cb"] for r in survey])
    qobl_1530_hi = np.array([r.get("Q_obl_LH_15_30_max", r["Q_obl_LH_max"]) + r["Q_obl_KAW_cb"] for r in survey])
    names = [r["name"] for r in survey]

    # Panel A: Q_par_ICW / LET vs A_core (symlog y-axis!)
    ax1.axhline(0, color="k", lw=1.0, ls="--", alpha=0.7)
    # Theoretical A/IC marginal stability transition band: A_crit = 1 / (1 - w/Op) for w/Op in [0.50, 0.72]
    ax1.axvspan(1.0 / (1.0 - 0.50), 1.0 / (1.0 - 0.72), color="#ffe6cc", alpha=0.55,
                label=r"A/IC threshold $A_c=(1-\omega/\Omega_p)^{-1}$" + "\n" + r"($\omega/\Omega_p\in[0.50, 0.72]$)")
    ax1.set_yscale("symlog", linthresh=0.05)

    y = qpar / eps
    ylo = np.maximum(y - qpar_lo / eps, 0.0)
    yhi = np.maximum(qpar_hi / eps - y, 0.0)
    sc1 = ax1.scatter(A_c, y, c=sig_pk, cmap="viridis", vmin=0.1, vmax=0.85,
                      s=80, edgecolor="k", lw=0.8, zorder=5, label="3D bi-Max (95% CI)")
    ax1.errorbar(A_c, y, yerr=[ylo, yhi], fmt="none", ecolor="0.3", elinewidth=1.1, capsize=3, zorder=4)
    ax1.scatter(A_c, qrbf / eps, marker="D", s=42, facecolors="none", edgecolors="#d62728",
                lw=1.3, zorder=6, label="Non-parametric 2D RBF")

    # Clean non-overlapping labels for key intervals
    offsets_a = {
        "E8_Bowen25": (10, 14), "E8_Ervin26": (-56, -8), "E10_IsoQuiet": (-16, -24),
        "E12_Gautam26": (10, -6), "E12_LateClean": (8, 4), "E14_PeriAniso": (8, 2),
        "E14_ModAniso": (-55, -6), "E17_HighBeta": (8, 4), "E21_NearIsoA": (10, -14),
        "E21_NearIsoB": (-46, 14), "E22_PeriIso": (8, 6), "E22_PeriAniso": (-48, -16),
        "E22_PostIso": (10, -18),
    }
    offsets_b = {
        "E8_Bowen25": (-56, 26), "E8_Ervin26": (-46, -16), "E10_IsoQuiet": (-10, -22),
        "E12_Gautam26": (10, -4), "E12_LateClean": (12, 6), "E14_PeriAniso": (10, -4),
        "E14_ModAniso": (-58, -4), "E17_HighBeta": (10, 4), "E21_NearIsoA": (8, 22),
        "E21_NearIsoB": (-22, 26), "E22_PeriIso": (10, 6), "E22_PeriAniso": (-52, 16),
        "E22_PostIso": (12, -18),
    }
    for i, nm in enumerate(names):
        dx, dy = offsets_a.get(nm, (5, 5))
        ax1.annotate(nm, (A_c[i], y[i]), xytext=(dx, dy), textcoords="offset points",
                     fontsize=7.0, color="0.15",
                     arrowprops=dict(arrowstyle="-", color="0.6", lw=0.5))

    ax1.set_xlim(0.4, 7.8)
    ax1.set_ylim(-14, 18)
    ax1.set_xlabel(r"3D Proton Core Anisotropy $A_{\rm core} = T_{\perp c}/T_{\parallel c}$")
    ax1.set_ylabel(r"Parallel Cyclotron Heating Ratio $Q_{\parallel\rm ICW} / \varepsilon_{\rm LET}$")
    ax1.set_title("(a) Parallel ICW Heating vs. Emission Transition ($M_A < 1$)")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.8)
    ax1.text(0.03, 0.94, "Net Proton Heating ($Q>0$)", transform=ax1.transAxes,
             color="#b22222", fontsize=8.5, fontweight="bold")
    ax1.text(0.58, 0.94, "A/IC Emission ($Q<0$ at bottom)", transform=ax1.transAxes,
             color="#1f4e79", fontsize=8.0, fontweight="bold")

    # Panel B: Oblique cyclotron heating Q_obl_ICW / LET vs A_core
    ax2.axhline(0, color="k", lw=1.0, ls="--", alpha=0.7)
    ax2.axvspan(1.0 / (1.0 - 0.50), 1.0 / (1.0 - 0.72), color="#ffe6cc", alpha=0.55)
    ax2.set_yscale("symlog", linthresh=0.05)

    yo = qobl / eps
    yolo = np.maximum(yo - qobl_lo / eps, 0.0)
    yohi = np.maximum(qobl_hi / eps - yo, 0.0)
    yo1530_lo = np.maximum(yo - qobl_1530_lo / eps, 0.0)
    yo1530_hi = np.maximum(qobl_1530_hi / eps - yo, 0.0)
    sc2 = ax2.scatter(A_c, yo, c=sig_pk, cmap="viridis", vmin=0.1, vmax=0.85,
                      s=85, marker="s", edgecolor="k", lw=0.8, zorder=6,
                      label=r"Filtered fit $Q_{\rm obl,ICW}(\theta_{kB}^*\in[15^\circ,30^\circ])$")
    ax2.errorbar(A_c, yo, yerr=[yo1530_lo, yo1530_hi], fmt="none", ecolor="0.15", elinewidth=2.1, capsize=3.5,
                 zorder=5, label=r"Filtered band $\theta_{kB}\in[15^\circ,30^\circ]$")
    ax2.errorbar(A_c, yo, yerr=[yolo, yohi], fmt="none", ecolor="0.55", elinewidth=0.9, capsize=2,
                 zorder=4, label=r"Full bracket $\theta_{kB}\in[0.1^\circ,60^\circ]$ + KAW")

    for i, nm in enumerate(names):
        dx, dy = offsets_b.get(nm, (5, 5))
        ax2.annotate(nm, (A_c[i], yo[i]), xytext=(dx, dy), textcoords="offset points",
                     fontsize=6.8, color="0.15",
                     arrowprops=dict(arrowstyle="-", color="0.6", lw=0.45))

    ax2.set_xlim(0.4, 7.8)
    ax2.set_ylim(-22, 14)

    cb = plt.colorbar(sc2, ax=ax2, pad=0.02)
    cb.set_label(r"Peak LH Circular Polarization $\sigma_{B,\rm pk}^{\rm LH}$")
    ax2.set_xlabel(r"3D Proton Core Anisotropy $A_{\rm core} = T_{\perp c}/T_{\parallel c}$")
    ax2.set_ylabel(r"Oblique Cyclotron Heating Ratio $Q_{\rm obl,ICW} / \varepsilon_{\rm LET}$")
    ax2.set_title(r"(b) Hot-Plasma Oblique Cyclotron Budget ($n=\pm 1$)")
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.2)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_regime_map_cyclotron.png"))
    plt.close(fig)


def make_fig2(survey, out_dir):
    """Fig 2: Multi-channel local proton heating budget across all 13 sub-Alfvenic intervals."""
    fig, ax = plt.subplots(figsize=(12.5, 6.2))
    idx = np.arange(len(survey))
    names = [f"{r['name']}\n($R={r['R_Rsun']:.1f}$, $A={r['vdf_fit']['A_core']:.2f}$)" for r in survey]

    eps_let = np.array([r["cascade"]["eps_LET_med"] for r in survey])
    eps_vk = np.array([r["cascade"]["eps_vK"] for r in survey])
    q_sh_u = np.array([r["Q_SH_int_med"] for r in survey])
    q_sh_35 = np.array([r["Q_SH_raw35_med"] for r in survey])
    q_sh_rms = np.array([r["Q_SH_rms_med"] for r in survey])
    q_par = np.array([r["Q_par_ICW_bm_mean"] for r in survey])
    q_rbf = np.array([r["Q_par_ICW_rbf_mean"] for r in survey])
    q_obl = np.array([r["Q_obl_ICW_tot_best"] for r in survey])
    q_el = np.array([r["Q_landau_e_cb"] for r in survey])

    # Plot cascade rates as shaded band / horizontal bars per interval
    ax.plot(idx, eps_let, "k-o", lw=2.0, ms=6, label=r"Turbulent Cascade $\varepsilon_{\rm LET}$ (median)", zorder=7)
    ax.plot(idx, eps_vk, "k--^", lw=1.2, ms=5, alpha=0.65, label=r"Turbulent Cascade $\varepsilon_{\rm vK}$", zorder=6)

    # Stochastic heating (intermittent unit-var vs literal 1/sqrt(35) vs RMS)
    ax.fill_between(idx, q_sh_u, q_sh_35, color="#ff9933", alpha=0.22,
                    label=r"Intermittent $Q_{\rm SH}^{\rm int}$ band ($1/\sqrt{70}$ to $1/\sqrt{35}$)")
    ax.plot(idx, q_sh_u, "-", color="#e67300", lw=1.6, marker="s", ms=5, label=r"$Q_{\rm SH}^{\rm int}$ ($1/\sqrt{70}$)")
    ax.plot(idx, q_sh_rms, ":", color="#2ca02c", lw=1.5, marker="v", ms=5, label=r"Non-intermittent $Q_{\rm SH}^{\rm rms}$")

    # Parallel ICW (color-coded by sign: red = heating > 0, blue = emission < 0)
    pos_p = q_par > 0
    neg_p = ~pos_p
    if pos_p.any():
        ax.scatter(idx[pos_p] - 0.14, np.abs(q_par[pos_p]), c="#d62728", marker="o", s=75,
                   edgecolor="k", lw=0.7, zorder=9, label=r"$Q_{\parallel\rm ICW} > 0$ (Heating, bi-Max)")
    if neg_p.any():
        ax.scatter(idx[neg_p] - 0.14, np.abs(q_par[neg_p]), c="#1f77b4", marker="o", s=75,
                   edgecolor="k", lw=0.7, zorder=9, label=r"$|Q_{\parallel\rm ICW}|$ with $Q<0$ (Emission)")

    # RBF non-parametric
    pos_r = q_rbf > 0
    if pos_r.any():
        ax.scatter(idx[pos_r] - 0.14, np.abs(q_rbf[pos_r]), facecolors="none", edgecolors="#d62728",
                   marker="D", s=48, lw=1.3, zorder=10, label=r"$Q_{\parallel\rm ICW}^{\rm RBF} > 0$ (2D RBF)")
    if (~pos_r).any():
        ax.scatter(idx[~pos_r] - 0.14, np.abs(q_rbf[~pos_r]), facecolors="none", edgecolors="#1f77b4",
                   marker="D", s=48, lw=1.3, zorder=10, label=r"$|Q_{\parallel\rm ICW}^{\rm RBF}|$ ($Q<0$)")

    # Oblique ICW total (red star if > 0, blue star if < 0), plus [15, 30] deg range bars
    q_15 = np.array([r["oblique_lh"]["15.0"]["Q_p_pos1"] + r["oblique_lh"]["15.0"]["Q_p_neg1"] for r in survey])
    q_30 = np.array([r["oblique_lh"]["30.0"]["Q_p_pos1"] + r["oblique_lh"]["30.0"]["Q_p_neg1"] for r in survey])
    for i in range(len(survey)):
        if np.sign(q_15[i]) == np.sign(q_30[i]) and q_15[i] != 0:
            col_b = "#ff1a1a" if q_obl[i] > 0 else "#0052cc"
            ax.plot([idx[i] + 0.14, idx[i] + 0.14], [min(abs(q_15[i]), abs(q_30[i])), max(abs(q_15[i]), abs(q_30[i]))],
                    color=col_b, lw=2.0, alpha=0.7, zorder=9)
    pos_o = q_obl > 0
    if pos_o.any():
        ax.scatter(idx[pos_o] + 0.14, np.abs(q_obl[pos_o]), c="#ff1a1a", marker="*", s=160,
                   edgecolor="k", lw=0.6, zorder=10, label=r"$Q_{\rm obl,ICW} > 0$ ($\theta_{kB}^*\in[15^\circ,30^\circ]$)")
    if (~pos_o).any():
        ax.scatter(idx[~pos_o] + 0.14, np.abs(q_obl[~pos_o]), c="#0052cc", marker="*", s=160,
                   edgecolor="k", lw=0.6, zorder=10, label=r"$|Q_{\rm obl,ICW}|$ ($Q<0$, $\theta_{kB}^*$)")

    # Electron Landau damping from oblique KAW + LH band
    ax.plot(idx, np.maximum(q_el, 1e-18), "-.", color="#9467bd", lw=1.2, ms=4, marker="x",
            alpha=0.8, label=r"Electron Landau $Q_e^{(0)}$ (CB KAW+LH)")

    ax.set_yscale("log")
    ax.set_ylim(1e-16, 1e-8)
    ax.set_xticks(idx)
    ax.set_xticklabels(names, rotation=32, ha="right", fontsize=8.0)
    ax.set_ylabel(r"Volumetric Heating / Cascade Rate $|Q|,\ \varepsilon_T\ [\mathrm{W\,m^{-3}}]$")
    ax.set_title("Local Proton Heating Budget Across 7 Sub-Alfvénic PSP Encounters (E8–E22, $R = 10.1$–$19.1\\,R_\\odot$)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="upper left", ncol=3, fontsize=7.6, frameon=True, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_heating_budget.png"))
    plt.close(fig)


def make_fig3(survey, out_dir):
    """Fig 3: Exact hot-plasma oblique dispersion, (C_par, sigma_B) obliquity constraint, and Q_p(theta_kB)."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.5, 4.6))

    # Pick E8_Ervin26 (anisotropic benchmark) and E21_NearIsoA (near-isotropic heating)
    by_name = {r["name"]: r for r in survey}
    r_e8 = by_name["E8_Ervin26"]
    r_e21 = by_name["E21_NearIsoA"]

    # Panel A: Filtered (sigma_B > 0.7) vs unfiltered (C_par, sigma_B) vs Vlasov-Maxwell model across theta_kB
    thetas_m = [0.1, 15.0, 30.0, 45.0, 60.0]
    ax1.axhspan(-0.05, 0.70, color="0.93", alpha=0.65, zorder=0)
    ax1.axhline(0.70, color="0.35", ls="--", lw=1.1, zorder=1)
    ax1.text(0.115, 0.715, r"Filter cutoff $\sigma_B^{\rm LH}>0.7$", fontsize=7.5, color="0.30")
    for rec, col, lbl in [(r_e21, "#d62728", f"Model E21 ($A_c={r_e21['vdf_fit']['A_core']:.2f}$)"),
                          (r_e8,  "#1f77b4", f"Model E8 ($A_c={r_e8['vdf_fit']['A_core']:.2f}$)")]:
        cs = [rec["oblique_lh"][str(t)]["C_par_w"] for t in thetas_m]
        ss = [rec["oblique_lh"][str(t)]["sigma_B_w"] for t in thetas_m]
        ax1.plot(cs, ss, "-o", color=col, lw=1.8, ms=5.5, zorder=3, label=lbl)
        for t, c_, s_ in zip(thetas_m, cs, ss):
            if rec is r_e21:
                off = {0.1: (4, 4), 15.0: (4, 4), 30.0: (5, -2), 45.0: (6, -6), 60.0: (6, -8)}.get(t, (4, 3))
                ax1.annotate(f"{int(round(t))}°", (c_, s_), xytext=off, textcoords="offset points", fontsize=7.5, color=col)

    # Overlay all 13 PSP intervals: bold filled = filtered (sigma_B > 0.7), open faint = unfiltered time-avg
    for r in survey:
        col = "#d62728" if r["Q_par_ICW_bm_mean"] > 0 else "#1f77b4"
        if r["name"] == "E10_IsoQuiet": col = "0.45"
        ax1.scatter(r["C_par_at_pk"], r["sig_lh_pk"], facecolors="none", edgecolors=col,
                    s=36, lw=0.9, alpha=0.50, zorder=4)
        c_f = r.get("C_par_lh_filt", r["C_par_at_pk"])
        s_f = r.get("sig_B_lh_filt", r["sig_lh_pk"])
        ax1.scatter(c_f, s_f, c=col, s=58, edgecolor="k", lw=0.7, zorder=6)
    ax1.set_xlabel(r"Magnetic Compressibility $C_\parallel = P_{B\parallel}/P_{B\perp}$")
    ax1.set_ylabel(r"Circular Polarization $\sigma_B^{\rm LH}$")
    ax1.set_title(r"(a) Filtered ($\sigma_B^{\rm LH}>0.7$) Obliquity Constraint $\theta_{kB}^*$")
    ax1.set_xlim(-0.005, 0.20)
    ax1.set_ylim(-0.05, 1.08)
    ax1.grid(True, alpha=0.25)
    handles = [
        Line2D([0],[0], color="#d62728", marker="o", ms=5, label="Vlasov-Maxwell (E21)"),
        Line2D([0],[0], color="#1f77b4", marker="o", ms=5, label="Vlasov-Maxwell (E8)"),
        Line2D([0],[0], marker="o", color="w", markerfacecolor="#d62728", markeredgecolor="k", ms=6.5, label=r"Filtered ($\sigma_B>0.7$), $Q>0$"),
        Line2D([0],[0], marker="o", color="w", markerfacecolor="#1f77b4", markeredgecolor="k", ms=6.5, label=r"Filtered ($\sigma_B>0.7$), $Q<0$"),
        Line2D([0],[0], marker="o", color="w", markerfacecolor="none", markeredgecolor="0.4", ms=5.5, label="Unfiltered time-avg"),
    ]
    ax1.legend(handles=handles, loc="lower right", fontsize=7.1, framealpha=0.92)

    # Panel B: Oblique dispersion frequency lifting w_r(k_par, theta) / Op vs k_par*di on E8!
    sp_e8 = ob.build_species_list(r_e8["vdf_fit"], r_e8["B0_nT"], Te_eV=r_e8["Te_eV"])
    Op8 = ob.QE * (r_e8["B0_nT"]*1e-9) / ob.MP
    vA8 = r_e8["vA_kms"] * 1e3
    di8 = vA8 / Op8
    rho8 = r_e8["vdf_fit"]["w_c_perp"] / Op8
    Ac8 = r_e8["vdf_fit"]["A_core"]
    w_crit8 = 1.0 - 1.0 / Ac8
    ax2.axhline(w_crit8, color="k", ls="--", lw=1.4, label=rf"E8 A/IC threshold $1-1/A_c = {w_crit8:.2f}$")
    colors_th = {0.1: "#1f77b4", 30.0: "#2ca02c", 60.0: "#ff7f0e", 75.0: "#d62728", 82.0: "#9467bd"}
    for th, col in colors_th.items():
        kpm = min(1.8, 3.6*(di8/rho8)/max(np.tan(np.radians(th)), 1e-3))
        kpdi = np.geomspace(0.08, kpm, 32)
        br = ob.trace_alfven_icw_branch(th, kpdi/np.cos(np.radians(th)), sp_e8, r_e8["B0_nT"], vA8, n_max=8)
        ok = br["ok"] > 0.5
        ax2.plot(kpdi[ok], br["omega_r"][ok]/Op8, color=col, lw=1.8, label=rf"$\theta_{{kB}}={th:.0f}^\circ$")
    ax2.set_xlabel(r"Parallel Wavenumber $k_\parallel d_i$")
    ax2.set_ylabel(r"Real Wave Frequency $\omega_r / \Omega_p$")
    ax2.set_title("(b) Oblique Dispersion Lifting Above A/IC Threshold (E8)")
    ax2.set_xlim(0.05, 1.8)
    ax2.set_ylim(0.0, 1.05)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="lower right", fontsize=7.6)

    # Panel C: Integrated Q_p^(+1)(theta_kB) / LET across theta_kB for E21_NearIsoA vs E8_Ervin26!
    ths_lh = [0.1, 15.0, 30.0, 45.0, 60.0]
    ths_tb = [45.0, 60.0, 75.0, 82.0, 86.0]
    ax3.axvspan(15.0, 30.0, color="#ffe6cc", alpha=0.45, zorder=0, label=r"Filtered LH band $[15^\circ,30^\circ]$")
    ax3.axhline(0, color="k", ls="--", lw=1.0)
    for rec, col, lbl in [(r_e21, "#d62728", "E21_NearIsoA"), (r_e8, "#1f77b4", "E8_Ervin26")]:
        eps = rec["cascade"]["eps_LET_med"]
        qlh = [(rec["oblique_lh"][str(t)]["Q_p_pos1"] + rec["oblique_lh"][str(t)]["Q_p_neg1"])/eps for t in ths_lh]
        qtb = [(rec["oblique_turb"][str(t)]["Q_p_pos1"] + rec["oblique_turb"][str(t)]["Q_p_neg1"])/eps for t in ths_tb]
        qel = [rec["oblique_turb"][str(t)]["Q_e_tot"]/eps for t in ths_tb]
        ax3.plot(ths_lh, qlh, "-o", color=col, lw=2.0, ms=6, label=f"{lbl}: LH band ($n=\\pm 1$)")
        ax3.plot(ths_tb, qtb, "--s", color=col, lw=1.5, ms=5, alpha=0.8, label=f"{lbl}: Turb. KAW ($n=\\pm 1$)")
    ax3.set_yscale("symlog", linthresh=0.05)
    ax3.set_ylim(-24, 55)
    ax3.set_xlabel(r"Wavevector Obliquity $\theta_{kB}$ [deg]")
    ax3.set_ylabel(r"Normalized Heating Rate $Q / \varepsilon_{\rm LET}$")
    ax3.set_title(r"(c) Oblique Cyclotron Heating vs. $\theta_{kB}$ (Real PSP Spectra)")
    ax3.grid(True, alpha=0.25)
    ax3.legend(loc="lower right", fontsize=6.6, framealpha=0.94)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig3_oblique_vlasov_physics.png"))
    plt.close(fig)


def make_fig4(survey, out_dir):
    """Fig 4: Resolution of Bowen+2025 vs Gautam+2026 paradox (spectra + sigma_c vs sigma_m)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9))
    by_name = {r["name"]: r for r in survey}

    # Panel A: Normalized sigma_B_LH(f / f_cp) for 4 archetype intervals!
    archetypes = [
        ("E12_Gautam26", "#1f77b4", "-",  f"E12 Gautam+26 ($A_c={by_name['E12_Gautam26']['vdf_fit']['A_core']:.2f}$, $Q_{{\\parallel}}<0$)"),
        ("E8_Ervin26",   "#2b8cbe", "--", f"E8 Bowen+25/Ervin+26 ($A_c={by_name['E8_Ervin26']['vdf_fit']['A_core']:.2f}$, $Q_{{\\parallel}}<0$)"),
        ("E21_NearIsoA", "#d62728", "-",  f"E21 NearIsoA ($A_c={by_name['E21_NearIsoA']['vdf_fit']['A_core']:.2f}$, $Q_{{\\parallel}}>0$)"),
        ("E22_PostIso",  "#ff7f0e", "-.", f"E22 PostIso ($A_c={by_name['E22_PostIso']['vdf_fit']['A_core']:.2f}$, $Q_{{\\parallel}}>0$)"),
        ("E10_IsoQuiet", "0.45",    ":",  "E10 IsoQuiet (ICW-quiet control)"),
    ]
    ax1.axhline(0, color="k", lw=0.8, ls="--")
    ax1.axvline(1.0, color="0.4", lw=0.9, ls=":")
    for nm, col, ls, lbl in archetypes:
        r = by_name[nm]
        fw = np.array(r["spec_compact"]["f_wav"])
        sB = np.array(r["spec_compact"]["sig_B"])
        ax1.plot(fw / r["f_cp_Hz"], sB, ls=ls, color=col, lw=1.9, label=lbl)
    ax1.set_xscale("log")
    ax1.set_xlim(0.15, 4.5)
    ax1.set_ylim(-0.35, 0.90)
    ax1.set_xlabel(r"Normalized Spacecraft Frequency $f_{\rm sc} / f_{cp}$")
    ax1.set_ylabel(r"FAC Circular Polarization $\sigma_B^{\rm LH}(f)$ (+1 = proton-LH)")
    ax1.set_title("(a) Proton-LH Polarization Peaks in BOTH Emission & Heating Streams")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="upper left", fontsize=7.6)

    # Panel B: Gautam+2026 (sigma_m vs sigma_c) plane color-coded by TRUE kinetic Q_par_ICW sign!
    sm_pk = np.array([r["sigma_m_peak"] for r in survey])
    sm_avg = np.array([r["sigma_m_avg"] for r in survey])
    sc = np.array([r["sigma_c"] for r in survey])
    qpar = np.array([r["Q_par_ICW_bm_mean"] for r in survey])

    # Use peak-band sigma_m (matches Gautam+2026 averaging over the coherent helicity departure band)
    # Wait: compute Gautam+2026 line sigma_c = -2.42 * sigma_m AND pure cyclotron sigma_c = -sigma_m!
    x_ln = np.linspace(-0.85, 0.85, 200)
    ax2.plot(x_ln, np.clip(-2.42 * x_ln, -1.05, 1.05), "k--", lw=1.5, label=r"Gautam+2026 fit: $\sigma_c = -2.42\,\sigma_m$")
    ax2.plot(x_ln, -x_ln, "0.6", ls=":", lw=1.2, label=r"Pure cyclotron limit: $\sigma_c = -\sigma_m$")
    ax2.axhline(0, color="0.5", lw=0.7); ax2.axvline(0, color="0.5", lw=0.7)

    # Fit through origin on our 13 intervals using peak-band sigma_m
    slope_pk = float(np.sum(sm_pk * sc) / max(np.sum(sm_pk**2), 1e-12))
    ax2.plot(x_ln, np.clip(slope_pk * x_ln, -1.05, 1.05), color="#2ca02c", ls="-.", lw=1.4,
             label=rf"This survey (13 intervals): $\sigma_c = {slope_pk:.2f}\,\sigma_{{m,\rm pk}}$")

    ann_b = {
        "E8_Ervin26": (-62, -16), "E12_Gautam26": (-56, 12), "E21_NearIsoA": (12, -22),
        "E17_HighBeta": (-72, -4), "E10_IsoQuiet": (8, -6), "E22_PeriIso": (-52, -18),
    }
    for i, r in enumerate(survey):
        if r["name"] == "E10_IsoQuiet":
            col, mk = "0.5", "s"
        elif qpar[i] > 0:
            col, mk = "#d62728", "o"
        else:
            col, mk = "#1f77b4", "^"
        ax2.scatter(sm_pk[i], sc[i], c=col, marker=mk, s=85, edgecolor="k", lw=0.8, zorder=6)
        if r["name"] in ann_b:
            dx, dy = ann_b[r["name"]]
            ax2.annotate(r["name"].replace("_", " "), (sm_pk[i], sc[i]),
                         xytext=(dx, dy), textcoords="offset points", fontsize=7.5,
                         arrowprops=dict(arrowstyle="-", color="0.55", lw=0.5))

    handles2 = [
        Line2D([0],[0], marker="o", color="w", markerfacecolor="#d62728", markeredgecolor="k", ms=8, label=r"Heating ($Q_{\parallel\rm ICW} > 0$)"),
        Line2D([0],[0], marker="^", color="w", markerfacecolor="#1f77b4", markeredgecolor="k", ms=8, label=r"Emission ($Q_{\parallel\rm ICW} < 0$)"),
        Line2D([0],[0], marker="s", color="w", markerfacecolor="0.5", markeredgecolor="k", ms=7, label="ICW-Quiet Control"),
        Line2D([0],[0], color="k", ls="--", lw=1.5, label=r"Gautam+2026: $\sigma_c=-2.42\,\sigma_m$"),
        Line2D([0],[0], color="#2ca02c", ls="-.", lw=1.4, label=rf"This survey: $\sigma_c={slope_pk:.2f}\,\sigma_{{m,\rm pk}}$"),
    ]
    ax2.set_xlim(-0.85, 0.90)
    ax2.set_ylim(-1.08, 1.08)
    ax2.set_xlabel(r"Dissipation-Band Reduced Magnetic Helicity $\sigma_{m,\rm pk}^{\rm RTN}$")
    ax2.set_ylabel(r"Inertial-Range Cross Helicity $\sigma_c$")
    ax2.set_title(r"(b) Helicity Degeneracy: Both $Q>0$ & $Q<0$ Follow $\sigma_c\cdot\sigma_m < 0$")
    ax2.grid(True, alpha=0.25)
    ax2.legend(handles=handles2, loc="upper right", fontsize=7.5)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig4_gautam_bowen_reconciliation.png"))
    plt.close(fig)


def main():
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.path.join(base, "data")
    fig_dir = os.path.join(base, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    survey, conv = load_data(data_dir)
    make_fig1(survey, fig_dir)
    make_fig2(survey, fig_dir)
    make_fig3(survey, fig_dir)
    make_fig4(survey, fig_dir)
    print(f"Generated 4 publication figures in {fig_dir}")


if __name__ == "__main__":
    main()
