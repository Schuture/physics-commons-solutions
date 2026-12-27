"""Generate publication-quality figures for PC-002300 from results_pc002300.json.

Usage:
  python3 submission/PC-002300/make_figures.py
"""

import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = "submission/PC-002300"


def make_fig1(res):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7), dpi=180)
    plt.subplots_adjust(wspace=0.30, left=0.055, right=0.98, top=0.88, bottom=0.14)

    # Panel A: Static Spectral Degeneracy (Model A vs Model B)
    ax = axes[0]
    p1 = res["part1_static_degeneracy"]
    E = np.array(p1["model_A"]["E_mid_keV"])
    sA = np.array(p1["model_A"]["inclinations"]["grazing"]["E2N_E"])
    sB = np.array(p1["model_B"]["inclinations"]["grazing"]["E2N_E"])
    # Rescale B slightly to match A on 3-25 keV for visual degeneracy overlay
    m = (E >= 3.0) & (E <= 25.0)
    sc = float(np.dot(sA[m], sB[m]) / np.dot(sB[m], sB[m]))
    ax.loglog(E, sA, "-", color="#2b6cb0", lw=2.2, label=r"Model A: Supercritical Funnel ($T_c=14$ keV, $\tau_c=3.8$)")
    ax.loglog(E, sc * sB, "--", color="#c53030", lw=2.0, label=r"Model B: Wind-Scattered BW Column ($F_{\rm col}/F_{\rm tot}=0.44, \tau_w=2.5$)")
    # Also show unocculted Becker-Wolff column template shape scaled at 15 keV
    ax.axvspan(10.0, 25.0, color="gold", alpha=0.14, label=r"$>10$ keV Hard Excess Band")
    ax.set_xlim(0.5, 32.0)
    ax.set_ylim(2e-3, 1.5)
    ax.set_xlabel("Photon Energy $E$ [keV]", fontsize=10)
    ax.set_ylabel(r"Normalized $E F_E$ [arb. units]", fontsize=10)
    ax.set_title(rf"(a) Static Degeneracy (3–25 keV RMS = {100*p1['rms_frac_diff_3_25_grazing']:.1f}%)", fontsize=10)
    ax.legend(loc="lower left", fontsize=7.3, framealpha=0.88)
    ax.grid(True, which="both", alpha=0.22)

    # Panel B: Hidden-Pulsar Survival Window (PF_obs vs tau_wall)
    ax = axes[1]
    hw = res["part2_hidden_pulsar_window"]
    taus = [r["tau_wall"] for r in hw]
    colors = {"face_on": "#2f855a", "grazing": "#2b6cb0", "high_inc": "#c53030"}
    labels = {"face_on": r"Face-on ($i < 0.75\theta_f$)", "grazing": r"Grazing ($i \approx \theta_f$)", "high_inc": r"High-inc. ($i > 1.35\theta_f$)"}
    for iname in ["face_on", "grazing", "high_inc"]:
        pfs = [100 * r["inclinations"][iname]["PF_3_25"] for r in hw]
        ses = [100 * r["inclinations"][iname]["se_PF_3_25"] for r in hw]
        ax.errorbar(taus, pfs, yerr=ses, fmt="o-", color=colors[iname], lw=1.8, capsize=3, label=labels[iname])
    ax.axhline(18.0, color="gray", ls="--", lw=1.2, label="NuSTAR PF limit (~18%, NGC 4190)")
    ax.axhline(7.0, color="black", ls=":", lw=1.2, label="NICER PF limit (~7%, NGC 4190)")
    ax.axhspan(0, 10.0, color="#3182ce", alpha=0.08)
    ax.set_xlabel(r"Supercritical Wind Wall Optical Depth $\tau_{\rm wall}$", fontsize=10)
    ax.set_ylabel(r"Observed 3–25 keV Pulsed Fraction $\mathrm{PF}_{\rm obs}$ [%]", fontsize=10)
    ax.set_ylim(0, 72.0)
    ax.set_xlim(-0.4, 12.4)
    ax.set_title("(b) Pulsation Dilution Through Wind Funnel (Model B)", fontsize=10)
    ax.legend(loc="upper right", fontsize=7.2, framealpha=0.88)
    ax.grid(True, alpha=0.25)

    # Panel C: >15 keV Hard-Excess Survival vs Compton Recoil Collapse
    ax = axes[2]
    for iname in ["face_on", "grazing", "high_inc"]:
        s15 = [r["inclinations"][iname]["F15_survival"] for r in hw]
        ax.plot(taus, s15, "s-", color=colors[iname], lw=1.9, ms=5, label=labels[iname])
    # Mark warm wall point at tau=6
    ws = res["part2_warm_wall_sensitivity"]
    ax.plot([6.0], [ws["high_inc"]["F15_survival"]], "*", color="orange", ms=11, label=r"Warm wall ($T_w=1.2$ keV, high-inc.)")
    ax.axvspan(4.0, 9.0, color="green", alpha=0.10, label="Hidden-Pulsar Window (face/graz)")
    ax.axhline(0.20, color="#c53030", ls="--", lw=1.2, label=r"Ho IX X-1 2024 $>15$ keV collapse")
    ax.set_yscale("log")
    ax.set_ylim(0.015, 2.0)
    ax.set_xlim(-0.4, 12.4)
    ax.set_xlabel(r"Supercritical Wind Wall Optical Depth $\tau_{\rm wall}$", fontsize=10)
    ax.set_ylabel(r"$15\text{–}30$ keV Flux Survival $F_{15-30}(\tau_w) / F_{15-30}(0)$", fontsize=10)
    ax.set_title(r"(c) Compton Recoil Collapse of $>15$ keV Tail ($T_w=0.5$ keV)", fontsize=10)
    ax.legend(loc="lower left", fontsize=7.0, framealpha=0.88)
    ax.grid(True, which="both", alpha=0.25)

    fig.suptitle("PC-002300: Static Degeneracy, Hidden-Pulsar Window & Compton-Recoil >15 keV Collapse", fontsize=12, fontweight="bold", y=0.97)
    out_path = f"{OUT_DIR}/fig1_degeneracy_and_hidden_window.png"
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig2(res):
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.9), dpi=180)
    plt.subplots_adjust(wspace=0.28, left=0.07, right=0.98, top=0.87, bottom=0.14)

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
        ax.plot(x, y, fmt, color=col, lw=2.0, ms=6, label=rf"{lbl} ($\alpha_{{\rm pre}}={st[k]['alpha_hard_pre_occult']:+.2f}$)")
    # Shade NGC 1313 X-1 suppressed-variability box (F_2-10 swings 3x while F_10-25 stays within 1.5x!)
    ax.fill_between([1.0, 3.2], [0.67, 0.67], [1.5, 1.5], color="gray", alpha=0.14, label=r"NGC 1313 X-1 / Ho IX archival ($F_{10-25}\lesssim 1.5\times$)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.2, 4.5)
    ax.set_ylim(0.08, 4.5)
    ax.set_xlabel(r"Relative Soft-Medium Flux $F_{2-10} / F_{2-10,0}$", fontsize=10)
    ax.set_ylabel(r"Relative Hard-Excess Flux $F_{10-25} / F_{10-25,0}$", fontsize=10)
    ax.set_title("(a) Multi-Epoch Flux-Flux Variability Discriminant", fontsize=10.5)
    ax.legend(loc="lower right", fontsize=7.5, framealpha=0.88)
    ax.grid(True, which="both", alpha=0.25)

    # Panel B: Short-Timescale Covariance Spectrum Discriminant vs NGC 4190 ULX-1 (Earnshaw+24)
    ax = axes[1]
    E = np.array(res["part1_static_degeneracy"]["model_A"]["E_mid_keV"])
    cov = res["part4_covariance_discriminant"]
    c_styles = [
        ("ModelA_seed_fluct",       "--", "#2b6cb0", r"Model A: Hot-Disk Seed Fluct."),
        ("ModelA_corona_tau_fluct", ":",  "#805ad5", r"Model A: Corona $\delta\tau_c$ (soft pivot!)"),
        ("ModelB_col_fluct_tau2p5", "-",  "#c53030", r"Model B: Wind-Scattered Col. ($\tau_w=2.5$)"),
        ("ModelB_col_fluct_tau0",   "-.", "#2f855a", r"Model B: Unocculted BW Col. ($\tau_w=0$)"),
    ]
    for k, ls, col, lbl in c_styles:
        y = np.array(cov[k]["E2Cov_norm"])
        ax.loglog(E, y, ls, color=col, lw=2.0, label=rf"{lbl} ($\Gamma={cov[k]['Gamma_cov_2_22']:+.2f}, E_c={min(cov[k]['E_cut_cov_keV'],99):.1f}$)")
    # Overlay Earnshaw+24 NGC 4190 ULX-1 empirical covariance cutoffpl (Gamma=0.4, E_cut=6.0 keV) normalized to 3-20 keV
    e_obs = np.geomspace(1.0, 25.0, 100)
    y_obs = (e_obs ** (2.0 - 0.4)) * np.exp(-e_obs / 6.0)
    y_obs /= np.trapezoid(y_obs / e_obs, e_obs)
    ax.loglog(e_obs, y_obs, "k-", lw=2.5, alpha=0.65, label=r"NGC 4190 ULX-1 Obs. Cov. ($\Gamma=0.4, E_c=6$ keV)")
    ax.set_xlim(0.7, 28.0)
    ax.set_ylim(2e-3, 1.5)
    ax.set_xlabel("Photon Energy $E$ [keV]", fontsize=10)
    ax.set_ylabel(r"Normalized Covariance Spectrum $E^2 C(E)$", fontsize=10)
    ax.set_title("(b) Short-Timescale Covariance Spectrum Discriminant", fontsize=10.5)
    ax.legend(loc="lower left", fontsize=7.3, framealpha=0.88)
    ax.grid(True, which="both", alpha=0.25)

    fig.suptitle("PC-002300: Breaking the >10 keV Static Degeneracy via Variability & Covariance", fontsize=12, fontweight="bold", y=0.97)
    out_path = f"{OUT_DIR}/fig2_variability_and_covariance.png"
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    res = json.load(open(f"{OUT_DIR}/results_pc002300.json"))
    make_fig1(res)
    make_fig2(res)
