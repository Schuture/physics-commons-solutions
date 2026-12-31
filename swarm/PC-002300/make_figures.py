"""Generate publication-quality figures for PC-002300 from results_pc002300.json.

Usage:
  python3 make_figures.py
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def make_fig1(res):
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.9), dpi=180)
    plt.subplots_adjust(wspace=0.28, left=0.055, right=0.985, top=0.87, bottom=0.14)

    # Panel A: Static Spectral Degeneracy (Model A vs Model B)
    ax = axes[0]
    p1 = res["part1_static_degeneracy"]
    E = np.array(p1["model_A"]["E_mid_keV"])
    sA = np.array(p1["model_A"]["inclinations"]["grazing"]["E2N_E"])
    sB = np.array(p1["model_B"]["inclinations"]["grazing"]["E2N_E"])
    fcol = p1["model_B"]["inclinations"]["grazing"]["orig_frac_all"][2]
    m = (E >= 3.0) & (E <= 25.0)
    sc = float(np.dot(sA[m], sB[m]) / np.dot(sB[m], sB[m]))
    ax.loglog(E, sA, "-", color="#2b6cb0", lw=2.2, label=r"Model A: Supercritical Funnel ($T_c=14$ keV, $\tau_c=3.8$)")
    ax.loglog(E, sc * sB, "--", color="#c53030", lw=2.0, label=rf"Model B: Wind-Scattered BW Column ($F_{{\rm col}}/F_{{\rm tot}}={fcol:.2f}, \tau_w=2.5$)")
    ax.axvspan(10.0, 25.0, color="gold", alpha=0.14, label=r"$>10$ keV Hard Excess Band")
    ax.set_xlim(0.5, 32.0)
    ax.set_ylim(2e-3, 1.5)
    ax.set_xlabel("Photon Energy $E$ [keV]", fontsize=10)
    ax.set_ylabel(r"Normalized $E F_E$ [arb. units]", fontsize=10)
    ax.set_title(rf"(a) Static Degeneracy (3–25 keV RMS = {100*p1['rms_frac_diff_3_25_grazing']:.1f}%)", fontsize=10)
    ax.legend(loc="lower left", fontsize=7.2, framealpha=0.88)
    ax.grid(True, which="both", alpha=0.22)

    # Panel B: Multi-Band Pulsation Dilution (3-25 keV NuSTAR vs 0.3-10 keV NICER/XMM)
    ax = axes[1]
    hw = res["part2_hidden_pulsar_window"]
    taus = [r["tau_wall"] for r in hw]
    colors = {"face_on": "#2f855a", "grazing": "#2b6cb0", "high_inc": "#c53030"}
    labels_325 = {
        "face_on": r"3–25 keV: Face-on ($i < 0.75\theta_f$)",
        "grazing": r"3–25 keV: Grazing ($i \approx \theta_f$)",
        "high_inc": r"3–25 keV: High-inc. ($i > 1.35\theta_f$)",
    }
    for iname in ["face_on", "grazing", "high_inc"]:
        pfs = [100 * r["inclinations"][iname]["PF_3_25"] for r in hw]
        ses = [100 * r["inclinations"][iname]["se_PF_3_25"] for r in hw]
        ax.errorbar(taus, pfs, yerr=ses, fmt="o-", color=colors[iname], lw=1.9, ms=4.5, capsize=2.5, label=labels_325[iname])
    # Overlay band-matched 0.3-10 keV (NICER/XMM) curves for face-on & grazing
    for iname, lbl_s in [("face_on", r"0.3–10 keV: Face-on"), ("grazing", r"0.3–10 keV: Grazing")]:
        pfs_s = [100 * r["inclinations"][iname]["PF_03_10"] for r in hw]
        ses_s = [100 * r["inclinations"][iname]["se_PF_03_10"] for r in hw]
        ax.errorbar(taus, pfs_s, yerr=ses_s, fmt="s--", color=colors[iname], mfc="white", lw=1.2, ms=4.0, capsize=2.0, alpha=0.85, label=lbl_s)

    ax.axhline(18.0, color="gray", ls="--", lw=1.2, label="NuSTAR 90% CL (<18%, NGC 4190)")
    ax.axhline(10.0, color="#6b46c1", ls="-.", lw=1.1, label="XMM (<10%, NGC 5055)")
    ax.axhline(7.0, color="black", ls=":", lw=1.2, label="NICER 90% CL (<7%, NGC 4190)")
    ax.set_xlabel(r"Supercritical Wind Wall Optical Depth $\tau_{\rm wall}$", fontsize=10)
    ax.set_ylabel(r"Observed Pulsed Fraction $\mathrm{PF}_{\rm obs}$ [%]", fontsize=10)
    ax.set_ylim(0, 72.0)
    ax.set_xlim(-0.4, 12.4)
    ax.set_title("(b) Multi-Band Pulsation Dilution (Model B)", fontsize=10)
    ax.legend(loc="upper right", fontsize=6.6, framealpha=0.90, ncol=1)
    ax.grid(True, alpha=0.25)

    # Panel C: >15 keV Hard-Excess Survival vs Compton Recoil Collapse
    ax = axes[2]
    labels_c = {"face_on": r"Face-on ($i < 0.75\theta_f$)", "grazing": r"Grazing ($i \approx \theta_f$)", "high_inc": r"High-inc. ($i > 1.35\theta_f$)"}
    for iname in ["face_on", "grazing", "high_inc"]:
        s15 = [r["inclinations"][iname]["F15_survival"] for r in hw]
        ax.plot(taus, s15, "s-", color=colors[iname], lw=1.9, ms=5, label=labels_c[iname])
    ws = res["part2_warm_wall_sensitivity"]
    ax.plot([6.0], [ws["high_inc"]["F15_survival"]], "*", color="orange", ms=11, label=r"Warm wall ($T_w=1.2$ keV, high-inc.)")
    ax.axvspan(6.0, 12.0, color="green", alpha=0.10, label=r"High-$\tau_w$ reflection regime ($\tau_w=6\text{–}12$)")
    ax.axhline(0.20, color="#c53030", ls="--", lw=1.2, label=r"Ho IX X-1 2024 $>15$ keV collapse")
    ax.set_yscale("log")
    ax.set_ylim(0.05, 2.2)
    ax.set_xlim(-0.4, 12.4)
    ax.set_xlabel(r"Supercritical Wind Wall Optical Depth $\tau_{\rm wall}$", fontsize=10)
    ax.set_ylabel(r"$15\text{–}30$ keV Flux Survival $F_{15-30}(\tau_w) / F_{15-30}(0)$", fontsize=10)
    ax.set_title(r"(c) Compton Recoil Collapse of $>15$ keV Tail ($T_w=0.5$ keV)", fontsize=10)
    ax.legend(loc="lower left", fontsize=6.9, framealpha=0.88)
    ax.grid(True, which="both", alpha=0.25)

    fig.suptitle("PC-002300: Static Degeneracy, Multi-Band Pulsation Dilution & Compton-Recoil >15 keV Collapse", fontsize=12, fontweight="bold", y=0.97)
    out_path = os.path.join(OUT_DIR, "fig1_degeneracy_and_hidden_window.png")
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig2(res):
    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.0), dpi=180)
    plt.subplots_adjust(wspace=0.30, left=0.055, right=0.985, top=0.87, bottom=0.14)

    # Panel A: Multi-Epoch Flux-Flux Variability Tracks (F_10-25 vs F_2-10, normalized to epoch 1)
    ax = axes[0]
    tr = res["part3_variability_tracks"]
    st = res["part3_variability_stats"]
    styles = [
        ("A1_mdot_cooling_funnel", "o-", "#2b6cb0", r"Model A1: $\dot{m}$-Cooling Funnel"),
        ("A2_precession_funnel",   "d:", "#805ad5", r"Model A2: Precession ($i: 12^\circ\to 45^\circ$)"),
        ("B1_mdot_wind_occult_col","s-", "#c53030", r"Model B1: Saturated Col. + Wind Occult."),
        ("B2_mdot_unocculted_col", "^--","#2f855a", r"Model B2: Unocculted PULX Column"),
    ]
    for k, fmt, col, lbl in styles:
        pts = tr[k]
        x = np.array([p["F_2_10"] for p in pts]) / pts[0]["F_2_10"]
        y = np.array([p["F_10_25"] for p in pts]) / pts[0]["F_10_25"]
        ax.plot(x, y, fmt, color=col, lw=2.0, ms=5.5, label=rf"{lbl} ($\alpha_{{\rm pre}}={st[k]['alpha_hard_pre_occult']:+.2f}$)")
    ax.fill_between([1.0, 3.2], [0.67, 0.67], [1.5, 1.5], color="gray", alpha=0.14, label=r"NGC 1313 X-1 / Ho IX archival ($F_{10-25}\lesssim 1.5\times$)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.2, 4.5)
    ax.set_ylim(0.08, 4.5)
    ax.set_xlabel(r"Relative Soft-Medium Flux $F_{2-10} / F_{2-10,0}$", fontsize=10)
    ax.set_ylabel(r"Relative Hard-Excess Flux $F_{10-25} / F_{10-25,0}$", fontsize=10)
    ax.set_title("(a) Multi-Epoch Flux-Flux Variability Tracks", fontsize=10)
    ax.legend(loc="lower right", fontsize=6.7, framealpha=0.88)
    ax.grid(True, which="both", alpha=0.25)

    # Panel B: Signed Short-Timescale Covariance Spectra with MC Uncertainties vs NGC 4190 ULX-1
    ax = axes[1]
    E = np.array(res["part1_static_degeneracy"]["model_A"]["E_mid_keV"])
    cov = res["part4_covariance_discriminant"]

    pos_styles = [
        ("ModelA_seed_fluct",       "--", "#2b6cb0", r"Model A: Hot-Disk Seed"),
        ("ModelB_col_fluct_tau2p5", "-",  "#c53030", r"Model B: Col. ($\tau_w=2.5$)"),
        ("ModelB_col_fluct_tau6",   "-.", "#d69e2e", r"Model B: Col. ($\tau_w=6.0$)"),
        ("ModelB_col_fluct_tau0",   ":",  "#2f855a", r"Model B: Col. ($\tau_w=0$)"),
    ]
    for k, ls, col, lbl in pos_styles:
        y = np.array(cov[k]["E2Cov_signed_norm"])
        ye = np.array(cov[k]["se_E2Cov_signed_norm"])
        m_p = y > 0
        g2 = cov[k]["Gamma_cov_2_22"]; sg2 = cov[k]["se_Gamma_cov_2_22"]
        ec = cov[k]["E_cut_cov_2_22_keV"]
        ax.loglog(E[m_p], y[m_p], ls, color=col, lw=1.9, label=rf"{lbl} ($\Gamma_{{2\text{{-}}22}}={g2:+.2f}\pm{sg2:.2f}, E_c={ec:.1f}$)")
        ax.fill_between(E[m_p], np.maximum(y[m_p] - ye[m_p], 1e-4), y[m_p] + ye[m_p], color=col, alpha=0.12)

    cv_tau = cov["ModelA_corona_tau_fluct"]
    yt = np.array(cv_tau["E2Cov_signed_norm"])
    yet = np.array(cv_tau["se_E2Cov_signed_norm"])
    mp_t = yt > 0
    mn_t = yt < 0
    g2_t = cv_tau["Gamma_cov_2_22"]; sg2_t = cv_tau["se_Gamma_cov_2_22"]
    g4_t = cv_tau["Gamma_cov_4_22"]; sg4_t = cv_tau["se_Gamma_cov_4_22"]
    ax.errorbar(E[mp_t], yt[mp_t], yerr=yet[mp_t], fmt="o-", color="#805ad5", lw=1.7, ms=3.8, capsize=2.0,
                label=rf"Model A $\delta\tau_c$ ($C>0$: $\Gamma_{{2\text{{-}}22}}={g2_t:+.2f}\pm{sg2_t:.2f}$, $\Gamma_{{4\text{{-}}22}}={g4_t:+.2f}\pm{sg4_t:.2f}$)")
    ax.errorbar(E[mn_t], -yt[mn_t], yerr=yet[mn_t], fmt="o:", color="#805ad5", mfc="white", lw=1.3, ms=4.2, capsize=2.0,
                label=rf"Model A $\delta\tau_c$ ($|C|$ where $C<0$, $E < E_{{\rm piv}}\approx {cv_tau['pivot_energy_keV']:.1f}$ keV)")
    if cv_tau["pivot_energy_keV"] is not None:
        ax.axvline(cv_tau["pivot_energy_keV"], color="#805ad5", ls="--", lw=1.0, alpha=0.55)

    e_obs = np.geomspace(1.0, 25.0, 120)
    y_obs = (e_obs ** (2.0 - 0.4)) * np.exp(-e_obs / 6.0)
    m_o = (e_obs >= 2.0) & (e_obs <= 25.0)
    y_obs /= np.trapezoid(y_obs[m_o] / e_obs[m_o], e_obs[m_o])
    ax.loglog(e_obs, y_obs, "k-", lw=2.3, alpha=0.70, label=r"NGC 4190 ULX-1 Obs. ($\Gamma=0.4\pm0.5, E_c=6^{+4}_{-2}$ keV)")

    ax.set_xlim(0.45, 28.0)
    ax.set_ylim(4e-3, 1.8)
    ax.set_xlabel("Photon Energy $E$ [keV]", fontsize=10)
    ax.set_ylabel(r"Normalized Signed Covariance $|E^2 C(E)|$", fontsize=10)
    ax.set_title("(b) Signed Covariance Spectrum & Soft-Band Pivot", fontsize=10)
    ax.legend(loc="lower right", fontsize=5.8, framealpha=0.90)
    ax.grid(True, which="both", alpha=0.25)

    # Panel C: Explicit-Definition Hard-Soft Lag Comparison (10-25 vs 2-10 keV)
    ax = axes[2]
    cv_irf = cov["ModelA_corona_tau_irf"]
    decomp = {r["label"]: r for r in cv_irf["parameter_decomposition"]}
    bare = decomp["Bare corona (tau_w=0, Tc=14, tauc=3.8)"]
    thick = decomp["Thick wall (tau_w=6.0, Tc=14, tauc=3.8)"]

    lag_rows = [
        ("Model A: Seed fluct.\n(mean $\\langle t_{\\rm ex}\\rangle$)", cov["ModelA_seed_fluct"]["hard_minus_soft_delay_rin_c"], cov["ModelA_seed_fluct"]["se_hard_minus_soft_delay_rin_c"], "#2b6cb0", "o", True),
        ("Model A: $\\tau_c=4.8$ static\n(perturbed-run mean)", cv_tau["lag_perturbed_run_mean_all_rin_c"], cv_tau["se_lag_perturbed_run_mean_all_rin_c"], "#718096", "s", False),
        ("Model B: Col. ($\\tau_w=0$)\n(mean $\\langle t_{\\rm ex}\\rangle$)", cov["ModelB_col_fluct_tau0"]["hard_minus_soft_delay_rin_c"], cov["ModelB_col_fluct_tau0"]["se_hard_minus_soft_delay_rin_c"], "#2f855a", "D", True),
        ("Model B: Col. ($\\tau_w=2.5$)\n(mean $\\langle t_{\\rm ex}\\rangle$)", cov["ModelB_col_fluct_tau2p5"]["hard_minus_soft_delay_rin_c"], cov["ModelB_col_fluct_tau2p5"]["se_hard_minus_soft_delay_rin_c"], "#c53030", "D", True),
        ("Model B: Col. ($\\tau_w=6.0$)\n(mean $\\langle t_{\\rm ex}\\rangle$)", cov["ModelB_col_fluct_tau6"]["hard_minus_soft_delay_rin_c"], cov["ModelB_col_fluct_tau6"]["se_hard_minus_soft_delay_rin_c"], "#d69e2e", "D", True),
        ("Model A $\\delta\\tau_c$ FD\n($\\Delta D/\\Delta N$, $3.8\\to4.8$)", cv_tau["hard_minus_soft_delay_rin_c"], cv_tau["se_hard_minus_soft_delay_rin_c"], "#805ad5", "^", True),
        ("Model A $\\delta\\tau_c$ IRF\n(bare corona, $\\tau_w=0$)", bare["lag_2_10"], bare["se_lag_2_10"], "#9f7aea", "o", True),
        ("Model A $\\delta\\tau_c$ IRF\n(fiducial, $\\tau_w=2.5$)", cv_irf["hard_minus_soft_delay_rin_c"], cv_irf["se_hard_minus_soft_delay_rin_c"], "#6b46c1", "o", True),
        ("Model A $\\delta\\tau_c$ IRF\n(thick wall, $\\tau_w=6.0$)", thick["lag_2_10"], thick["se_lag_2_10"], "#553c9a", "o", True),
    ]
    y_pos = np.arange(len(lag_rows))[::-1]
    ax.axvline(0.0, color="black", lw=1.1, ls="-")
    ax.axvspan(-10.2, 0.0, color="#c53030", alpha=0.05)
    ax.axvspan(0.0, 5.2, color="#2b6cb0", alpha=0.05)
    for yp, (lbl, val, se, col, mk, filled) in zip(y_pos, lag_rows):
        mfc = col if filled else "white"
        ax.errorbar(val, yp, xerr=se, fmt=mk, color=col, mfc=mfc, ms=6.0, lw=1.8, capsize=3.0)
        tx = val + se + 0.25 if val >= 0 else val - se - 0.25
        ha = "left" if val >= 0 else "right"
        ax.text(tx, yp, f"{val:+.2f}", va="center", ha=ha, fontsize=7.0, color=col, fontweight="bold" if filled else "normal")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in lag_rows], fontsize=7.3)
    ax.set_xlim(-10.2, 5.2)
    ax.set_ylim(-0.7, len(lag_rows) - 0.3)
    ax.set_xlabel(r"Hard$-$Soft Lag $\Delta\tau_{10\text{–}25,\,2\text{–}10}$ [$r_{\rm in}/c$]", fontsize=10)
    ax.set_title("(c) Explicit-Definition Lags (Soft $<$ 0 $<$ Hard)", fontsize=10)
    ax.text(-9.9, len(lag_rows) - 0.55, "Soft lag (Model B & Model A $\\delta\\tau_c$)", fontsize=7.0, color="#9b2c2c", ha="left", va="top")
    ax.text(4.9, len(lag_rows) - 0.55, "Hard lag", fontsize=7.0, color="#2b6cb0", ha="right", va="top")
    ax.grid(True, axis="x", alpha=0.25)

    fig.suptitle("PC-002300: Variability Tracks, Signed Covariance Spectra & Explicit-Definition Lags", fontsize=12, fontweight="bold", y=0.97)
    out_path = os.path.join(OUT_DIR, "fig2_variability_and_covariance.png")
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    with open(os.path.join(OUT_DIR, "results_pc002300.json")) as f:
        res = json.load(f)
    make_fig1(res)
    make_fig2(res)
