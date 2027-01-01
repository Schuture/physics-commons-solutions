#!/usr/bin/env python3
"""
Generate publication-quality summary figures for PC-007595 from saved results.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from detector_models import (
    AUGER_PHOTON_LIMITS_95CL,
    AU_PER_PC,
    CM_PER_PC,
    KM3_DEC_DEG,
    KM3_MJD,
    KM3_RA_DEG,
    auger_relative_exposure_dec,
    gamma_gamma_mfp_kpc,
    mw_halo_los_factor_pc,
    source_zenith_deg,
)
from pbh_physics import E_SM_GAUSS, HawkingEngine

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def make_all_figures():
    p1 = json.load(open(os.path.join(RES_DIR, "part1_schwarzschild.json")))
    p2 = json.load(open(os.path.join(RES_DIR, "part2_quasiextremal.json")))

    # --- Figure 1: Part I (4D Schwarzschild LHAASO full-transit vs 10s & distance-marginalized rates) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Left panel: LHAASO-WCDA precursor significance vs burst distance b [AU]
    b_au = np.geomspace(50.0, 5e3, 200)
    b_pc = b_au / AU_PER_PC
    Y_45_1T = p1["lhaaso_transit"]["Y_lh_1TeV_45_cm2"]
    Y_45_100G = p1["lhaaso_transit"]["Y_lh_full_45_cm2"]
    dur_45 = p1["lhaaso_transit"]["dur_lt45deg_hr"] * 3600.0
    # 10s signal from kk_audit
    S10_ref = p1["klipfel_kaiser_1890AU_audit"]["LHAASO_10s_at_minz_1TeV"]
    S45_1T_ref = p1["klipfel_kaiser_1890AU_audit"]["LHAASO_3p5hr_1TeV"]
    S45_100G_ref = p1["klipfel_kaiser_1890AU_audit"]["LHAASO_3p5hr_100GeV"]

    def lm_sig(s, b):
        on = np.maximum(s + b, 1e-30)
        return np.sqrt(np.maximum(2.0 * (on * np.log(on / b) - s), 0.0))

    B_psf_10 = 0.20 * 1.44 * 10.0
    B_psf_45 = 0.20 * 1.44 * dur_45
    B_r68_45 = 0.20 * (np.pi * 1.5 ** 2) * dur_45
    B_r99_45 = 0.20 * (np.pi * 3.0 ** 2) * dur_45

    scale = (1890.0 / b_au) ** 2
    ax1.loglog(b_au, lm_sig(S45_100G_ref * scale, B_psf_45), "C0-", lw=2.2, label="3.5 hr transit, 0.1–30 TeV (PSF 1.2°)")
    ax1.loglog(b_au, lm_sig(S45_1T_ref * scale, B_psf_45), "C1-", lw=2.2, label="3.5 hr transit, 1–15 TeV 0.6eff (PSF 1.2°)")
    ax1.loglog(b_au, lm_sig(S45_1T_ref * scale, B_r68_45), "C2--", lw=1.8, label="3.5 hr transit, 1–15 TeV (R68=1.5°)")
    ax1.loglog(b_au, lm_sig(S45_1T_ref * scale, B_r99_45), "C3:", lw=1.8, label="3.5 hr transit, 1–15 TeV (R99=3.0°)")
    ax1.loglog(b_au, lm_sig(S10_ref * scale, B_psf_10), "k-.", lw=1.6, label="10 s window only (K&K 2605.26204)")
    ax1.axhline(5.0, color="gray", ls="--", lw=1.0, label="5σ threshold")
    ax1.axvline(1890.0, color="crimson", ls="--", lw=1.4, label="K&K b = 1890 AU")
    ax1.set_xlabel("PBH Burst Distance $b$ [AU]")
    ax1.set_ylabel("LHAASO-WCDA Precursor Significance [$\\sigma$]")
    ax1.set_title("Part I: Full 3.5 hr Transit vs 10 s Truncation")
    ax1.set_ylim(1e-2, 5e3)
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(fontsize=7.5, loc="lower left")

    # Right panel: Distance-marginalized expected KM3NeT events vs effective area bracket
    brackets = ["official_skyavg_90CL", "official_skyavg_1PeV", "airoldi_plenum_fiducial", "airoldi_zenith_max"]
    labels = ["ARCA21\n90% CL", "ARCA21\n1PeV-1EeV", "PLEνM\n(fiducial)", "Zenith\n(max)"]
    x_pos = np.arange(len(brackets))
    w = 0.25
    n_oort = [p1["distance_marginalized_bounds"][b]["N_KM3_r_lt_0.01pc_vetoR99_n181"] for b in brackets]
    n_1pc = [p1["distance_marginalized_bounds"][b]["N_KM3_r_lt_1pc_vetoR99_n181"] for b in brackets]
    n_mw = [p1["distance_marginalized_bounds"][b]["N_KM3_MW_halo_90CL_n181"] for b in brackets]
    ax2.bar(x_pos - w, n_oort, width=w, color="C3", label="$r < 0.01$ pc (Oort, vetoed)")
    ax2.bar(x_pos, n_1pc, width=w, color="C1", label="$r < 1$ pc (local, vetoed)")
    ax2.bar(x_pos + w, n_mw, width=w, color="C0", label="Full MW halo (90% CL)")
    ax2.axhline(1.0, color="k", ls="--", lw=1.2, label="1 observed event")
    ax2.set_yscale("log")
    ax2.set_ylim(1e-12, 1e1)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(labels, fontsize=8.5)
    ax2.set_ylabel("Expected KM3-230213A Events ($\\dot{n}_0 \\leq 181\\,\\mathrm{pc}^{-3}\\,\\mathrm{yr}^{-1}$)")
    ax2.set_title("Part I: Distance-Marginalized Upper Bounds (4D Schw.)")
    ax2.grid(True, axis="y", which="both", alpha=0.25)
    ax2.legend(fontsize=7.8, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_part1_schwarzschild.png"), dpi=160)
    plt.close(fig)

    # --- Figure 2: Part II (Quasi-Extremal RN PBH: Auger UHE photon limits vs Baker et al.) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Left panel: Integral Galactic UHE photon flux Phi_gamma(>E0) for Baker headline points vs Auger limits
    eng = HawkingEngine(include_dark_photon=True)
    E_uhe = np.unique(np.concatenate([
        np.geomspace(1e8, 2e11, 200),
        np.array([2e8, 3e8, 5e8, 1e9, 2e9, 3e9, 5e9, 1e10, 2e10]),
    ]))
    D_nodes = np.geomspace(1e8, 2e11, 14)
    D_aug = np.array([
        mw_halo_los_factor_pc(atten_mfp_kpc=gamma_gamma_mfp_kpc(float(e), "minimal"),
                              dec_weight_fn=auger_relative_exposure_dec)
        for e in D_nodes
    ])
    D_uhe = np.interp(np.log10(E_uhe), np.log10(D_nodes), D_aug)

    for tag, mD, r_e, col, lbl in [
        ("m15_baker_X", 1e15, 0.07, "crimson", "Baker '×' ($m_D=10^{15}$, $e_D=0.07e_{\\rm SM}$)"),
        ("m15_baker_P", 1e15, 0.24, "darkorange", "Baker '+' ($m_D=10^{15}$, $e_D=0.24e_{\\rm SM}$)"),
        ("m13_low",     1e13, 10**-3.4, "C0", "$m_D=10^{13}$, $e_D=10^{-3.4}e_{\\rm SM}$"),
    ]:
        ndot_k = p2["rn_parameter_scan"][tag]["ndot_KM3_exact_full_pc3yr"]
        _, tr = eng.solve_Mi_for_lifetime(mD, r_e * E_SM_GAUSS, Qstar_init=0.01)
        dNg = eng.rn_integrated_burst_spectrum(tr, E_uhe, tau_window_s=None, channel="gamma", n_time_nodes=120)
        # Cumulative integral > E0
        y_int = dNg * D_uhe
        seg = 0.5 * (y_int[1:] + y_int[:-1]) * np.diff(E_uhe)
        cum_gt = np.concatenate([np.cumsum(seg[::-1])[::-1], [1e-300]])
        phi_gt = ndot_k * (1.0e10 / (4.0 * np.pi * CM_PER_PC ** 2)) * cum_gt
        ax1.loglog(E_uhe / 1e9, phi_gt, color=col, lw=2.2, label=lbl)
        if tag == "m15_baker_X":
            # Also show strictly truncated [E0, 10 EeV] curve (zeroing all photons > 10 EeV)
            m10 = E_uhe <= 1e10
            seg10 = 0.5 * (y_int[m10][1:] + y_int[m10][:-1]) * np.diff(E_uhe[m10])
            cum10 = np.concatenate([np.cumsum(seg10[::-1])[::-1], [1e-300]])
            phi10 = ndot_k * (1.0e10 / (4.0 * np.pi * CM_PER_PC ** 2)) * cum10
            ax1.loglog(E_uhe[m10][:-1] / 1e9, phi10[:-1], color=col, lw=1.6, ls="--",
                       label="Baker '×' strictly truncated $\\leq 10$ EeV")

    E0_heco = [x[0] / 1e9 for x in AUGER_PHOTON_LIMITS_95CL[:3]]
    ul_heco = [x[1] for x in AUGER_PHOTON_LIMITS_95CL[:3]]
    E0_hyb = [x[0] / 1e9 for x in AUGER_PHOTON_LIMITS_95CL[3:]]
    ul_hyb = [x[1] for x in AUGER_PHOTON_LIMITS_95CL[3:]]
    ax1.errorbar(E0_heco, ul_heco, yerr=0.35 * np.array(ul_heco), uplims=True, fmt="bs", ms=5.5,
                 label="Auger HeCo+SD750m 95% UL (2205.14864)")
    ax1.errorbar(E0_hyb, ul_hyb, yerr=0.35 * np.array(ul_hyb), uplims=True, fmt="ko", ms=6.0,
                 label="Auger Hybrid 2024 95% UL (2406.07439)")
    ax1.set_xlim(0.15, 25.0)
    ax1.set_ylim(4e-4, 2.5e4)
    ax1.set_xlabel("Photon Energy Threshold $E_0$ [EeV]")
    ax1.set_ylabel("Integral Galactic Photon Flux $\\Phi_\\gamma(>E_0)$ [$\\mathrm{km}^{-2}\\,\\mathrm{sr}^{-1}\\,\\mathrm{yr}^{-1}$]")
    ax1.set_title("Part II: Galactic UHE Photons at $\\langle N_{\\rm KM3}\\rangle = 1$")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(fontsize=7.3, loc="upper right", framealpha=0.92)

    # Right panel: Multi-messenger upper bound on N_KM3 across (mD, eD) scan (sorted by Baker ratio)
    scan = p2["rn_parameter_scan"]
    pts_keys = sorted(
        [
            "m12_mid", "m12_low", "m13_mid", "m13_low", "m14_mid", "m14_low",
            "m15_e10", "m15_e1", "m15_baker_P", "m15_baker_X", "m15_minvalid", "m3e15_low", "m16_low"
        ],
        key=lambda k: scan[k]["ratio_KM3_IC_baker"],
        reverse=True,
    )
    ratios_B = [scan[k]["ratio_KM3_IC_baker"] for k in pts_keys]
    n_aug_max = [scan[k]["auger_uhe_photon"]["minimal"]["N_km3_max_95CL"] for k in pts_keys]
    n_nu_max = [scan[k]["N_km3_max_from_ICAug_95CL"] for k in pts_keys]
    ax2.loglog(ratios_B, n_aug_max, "ro-", lw=2.0, ms=5.5, label="95% UL from Auger UHE $\\gamma$ (MW NFW halo)")
    ax2.loglog(ratios_B, n_nu_max, "bs--", lw=1.8, ms=5.0, label="95% UL from IceCube 12.6yr + Auger $\\nu$")
    ax2.axhline(1.0, color="k", ls=":", lw=1.1, label="$\\langle N_{\\rm KM3}\\rangle = 1$")
    ax2.axhline(0.173, color="gray", ls="--", lw=1.0, label="KM3NeT 1$\\sigma$ FC lower bound (0.173)")
    # Highlight Baker 'x' and '+' cleanly without overlapping
    for tag, mk, xyoff in [
        ("m15_baker_X", "×", (8.5, 4.5e-5)),
        ("m15_baker_P", "+", (9.5, 2.5e-3)),
    ]:
        rb = scan[tag]["ratio_KM3_IC_baker"]
        na = scan[tag]["auger_uhe_photon"]["minimal"]["N_km3_max_95CL"]
        ax2.annotate(f"Baker '{mk}'", xy=(rb, na), xytext=xyoff,
                     arrowprops=dict(arrowstyle="->", color="crimson", lw=1.2),
                     fontsize=8.5, color="crimson", fontweight="bold")
    ax2.set_ylim(2e-5, 3.0)
    ax2.set_xlabel("Baker+ Burst-Rate Ratio $\\dot{n}_{\\rm KM3}/\\dot{n}_{\\rm IC}$ (1 PeV vs 35 PeV)")
    ax2.set_ylabel("Max Allowed KM3NeT Events $N_{\\rm KM3}^{\\max}$ (95% CL)")
    ax2.set_title("Part II: 1-PeV Fit vs UHE Multi-Messenger Bounds")
    ax2.invert_xaxis()
    ax2.set_xticks([70, 30, 10, 5, 3])
    ax2.get_xaxis().set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x:g}"))
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(fontsize=7.8, loc="lower left")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_part2_quasiextremal.png"), dpi=160)
    plt.close(fig)
    print(f"Saved figures to {FIG_DIR}")


if __name__ == "__main__":
    make_all_figures()
