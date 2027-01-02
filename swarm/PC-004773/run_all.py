"""
Master Reproducible Pipeline for PC-004773:
Physical Processes Limiting Maximum Accelerated Particle Energies Across Astrophysical Jet Classes.

Runs 100% offline & deterministically on 1 CPU core (~1-2 min), producing:
  - results_summary.json
  - fig1_unified_14site_limits.png
  - fig2_0p3c_shock_paradox.png
  - fig3_microquasar_grb_deconvolution.png

Exact command (from the submission directory):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
"""

import os
import json
import math
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from jet_sites_data import (
    C_LIGHT, E_CHARGE, M_E, M_P, SIGMA_T, H_PLANCK, K_BOLTZ,
    EV_TO_ERG, GEV_TO_ERG, TEV_TO_ERG, PEV_TO_ERG, EEV_TO_ERG,
    M_EC2_ERG, M_PC2_ERG, PC_TO_CM, KPC_TO_CM, YR_TO_S, U_CMB_CGS, T_CMB_K,
    FRII_HOTSPOTS, MICROQUASARS, GRB_AFTERGLOWS, syn_cutoff_energy_TeV
)
from stage1_limits_engine import (
    run_stage1_benchmarks, compute_all_8_limits_nonrel_shock, compute_all_8_limits_grb,
    invert_required_qlt_dB_B0, decompose_oka24_cygnus_a, araudo_Bmax_s_uG, proton_cooling_rate_s
)
from stage2_spectral_deconvolution import (
    za07_synchrotron_cutoff_exponents, solve_za07_2d_shock_pde, solve_hotspot_1d_pde,
    tau_gg_isotropic_bb, kn_ic_spectrum_bb, deconvolve_microquasars, compute_grb_ssc_masking
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def run_all_14_sites_unified(n_mc: int = 2000, seed: int = 4773):
    """
    Evaluate all 8 physical upper-energy limits (electrons AND protons) across all 14 jet sites:
      9 FR-II hotspots + 3 microquasars + 2 long GRBs + 1 Wu+26 Sec. V Fig. 5 short GRB (= 15 entries total,
      14 astrophysical jet sites + 1 simulated nearby short GRB).
    Includes deterministic Monte Carlo uncertainty propagation over independently allowed
    (B, v_sh, n_j) ranges for FR-II hotspots and microquasars.
    """
    rng = np.random.default_rng(seed)
    sites_out = {}
    paradox_rows = {}

    # 1. Nine FR-II radio-galaxy hotspots
    for name, h in FRII_HOTSPOTS.items():
        R_cm = h["R_pc"] * PC_TO_CM
        B_G = h["B_fid_uG"] * 1.0e-6
        rad = [(h["u_rad_cgs"], T_CMB_K * (1.0 + h["z"]))]
        res = compute_all_8_limits_nonrel_shock(
            name, R_cm=R_cm, v_sh_c=h["v_sh_c"], B_G=B_G,
            n_j_cm3=h["n_j_fid_cm3"], n_gas_cm3=h["n_j_fid_cm3"],
            Q_jet_erg_s=h["Q_jet_erg_s"], rad_components=rad,
            L_out_frac=0.5, dB_over_B0=0.5, q_turb=5.0 / 3.0,
            r_comp=4.0, B_up_uG=min(2.0, h["B_fid_uG"] / 10.0)
        )
        # Also evaluate shock-compressed upstream B_up = B_fid / 4 to show NRH drive sensitivity to upstream sigma_j!
        res_b4 = compute_all_8_limits_nonrel_shock(
            name + " (B_up=B/4)", R_cm=R_cm, v_sh_c=h["v_sh_c"], B_G=B_G,
            n_j_cm3=h["n_j_fid_cm3"], n_gas_cm3=h["n_j_fid_cm3"],
            Q_jet_erg_s=h["Q_jet_erg_s"], rad_components=rad,
            L_out_frac=0.5, dB_over_B0=0.5, q_turb=5.0 / 3.0,
            r_comp=4.0, B_up_uG=None
        )
        res["nrh_drive_Bup_B4"] = res_b4["nrh_drive_param"]
        res["sigma_j_Bup_B4"] = res_b4["sigma_j"]
        # QLT inversion for 0.3c-shock paradox (both Kolmogorov q=5/3 and Kraichnan q=3/2 at L_out = 0.5 R)
        qlt_kol = invert_required_qlt_dB_B0(R_cm, h["v_sh_c"], B_G, h["E_e_obs_TeV"], rad, L_out_frac=0.5, q_turb=5.0 / 3.0)
        qlt_kra = invert_required_qlt_dB_B0(R_cm, h["v_sh_c"], B_G, h["E_e_obs_TeV"], rad, L_out_frac=0.5, q_turb=3.0 / 2.0)

        # MC parameter propagation over B in B_range_uG and v_sh in v_sh_range_c
        B_lo, B_hi = h["B_range_uG"]
        v_lo, v_hi = h["v_sh_range_c"]
        B_s = np.exp(rng.uniform(math.log(B_lo), math.log(B_hi), n_mc))
        v_s = rng.uniform(v_lo, v_hi, n_mc)
        # Analytic exact scaling for fast vectorized MC:
        #   E_obs(B) = syn_cutoff_energy_TeV(nu_c, B, z) ~ B^(-1/2)
        #   E_bohm_sync(B, v_sh) ~ v_sh * B^(-1/2)
        #   E_qlt_kol(B, v_sh) ~ v_sh^(3/2) * B^(-5/4) * L_out^(-1/2)
        E_obs_mc = h["E_e_obs_TeV"] * ((B_s / h["B_fid_uG"]) ** (-0.5))
        E_bohm_mc = res["electron"]["L4_bohm_rad_TeV"] * (v_s / h["v_sh_c"]) * ((B_s / h["B_fid_uG"]) ** (-0.5))
        E_qlt_mc = res["electron"]["L6_qlt_kolm_rad_TeV"] * ((v_s / h["v_sh_c"]) ** 1.5) * ((B_s / h["B_fid_uG"]) ** (-1.25))
        # Required outer-scale dB/B0 under Kolmogorov QLT across MC draws:
        #   dB/B0 ~ (E_obs / E_qlt(dB=0.5))^(2/3) * 0.5
        dB_out_mc = 0.5 * ((E_obs_mc / E_qlt_mc) ** (2.0 / 3.0))

        res["class"] = "FR-II hotspot"
        res["nu_c_is_ul"] = h["nu_c_is_ul"]
        res["E_e_obs_TeV"] = h["E_e_obs_TeV"]
        res["E_e_obs_68_TeV"] = [float(np.percentile(E_obs_mc, 16)), float(np.percentile(E_obs_mc, 84))]
        res["E_e_bohm_68_TeV"] = [float(np.percentile(E_bohm_mc, 16)), float(np.percentile(E_bohm_mc, 84))]
        res["E_e_qlt_kol_68_TeV"] = [float(np.percentile(E_qlt_mc, 16)), float(np.percentile(E_qlt_mc, 84))]
        res["qlt_kolm_inversion"] = qlt_kol
        res["qlt_krai_inversion"] = qlt_kra
        res["qlt_kolm_dB_Lout_68"] = [float(np.percentile(dB_out_mc, 16)), float(np.percentile(dB_out_mc, 84))]
        res["araudo_Bmax_s_uG"] = araudo_Bmax_s_uG(h["nu_c_Hz"], h["v_sh_c"], 1.0e-4, r_comp=7.0)
        # Parameter requirements for quasi-perpendicular NRH confinement to match E_e_obs_TeV:
        # (a) Linear fastest-growing scale s_nrh = 2 pi / k_max (independent of B_up; linear in E_drive / xi_CR):
        ratio_obs_to_lin = h["E_e_obs_TeV"] / max(res["L7_perp_nrh_TeV"], 1e-30)
        E_drive_lin_req_GeV = 10.0 * ratio_obs_to_lin
        # (b) Nonlinear saturated scale s_sat = r_g(E_nrh, B) (Araudo+16 Eq. 24: E_c = E_nrh * B / (4 B_up)):
        B_up_used_uG = res["B_up_uG"]
        E_nrh_sat_req_GeV = (h["E_e_obs_TeV"] * 1.0e3) * (4.0 * B_up_used_uG / h["B_fid_uG"])
        B_up_sat_req_uG = 10.0 * h["B_fid_uG"] / (4.0 * h["E_e_obs_TeV"] * 1.0e3)
        # B threshold where E_perp_nrh_lin(B) == E_e_obs(B) (since E_lin ~ B^2 and E_obs ~ B^-0.5):
        B_eq_lin_10GeV_uG = h["B_fid_uG"] * ((h["E_e_obs_TeV"] / max(res["L7_perp_nrh_TeV"], 1e-30)) ** 0.4)
        # Araudo+18 Eq. (9) perpendicular NRH growth efficiency floor eta_min = 80 / M_A at B_up_sat_req_uG:
        v_A_sat_req = (B_up_sat_req_uG * 1.0e-6) / math.sqrt(4.0 * math.pi * h["n_j_fid_cm3"] * M_P)
        eta_min_at_Bup_sat = 80.0 / ((h["v_sh_c"] * C_LIGHT) / max(v_A_sat_req, 1e-30))
        res["perp_nrh_parameter_check"] = {
            "E_obs_over_L7_perp_nrh_lin": ratio_obs_to_lin,
            "E_drive_lin_req_GeV_at_xi0p1": E_drive_lin_req_GeV,
            "E_nrh_sat_req_GeV_at_Bup2uG": E_nrh_sat_req_GeV,
            "B_up_sat_req_uG_at_Enrh10GeV": B_up_sat_req_uG,
            "eta_min_growth_at_Bup_sat": eta_min_at_Bup_sat,
            "B_eq_lin_10GeV_uG": B_eq_lin_10GeV_uG,
            "fid_lin_10GeV_compatible_at_Bfid": bool(res["L7_perp_nrh_TeV"] <= h["E_e_obs_TeV"]) if h["nu_c_is_ul"] else False,
            "fid_sat_10GeV_2uG_compatible_at_Bfid": bool(res["L7_perp_nrh_sat_10GeV_TeV"] <= h["E_e_obs_TeV"]) if h["nu_c_is_ul"] else False,
        }
        if h["nu_c_is_ul"]:
            res["active_limit_electron"] = (
                "nu_c UL: consistent with isotropic Kolm. QLT cooling (dB/B0 UB <=0.39, <0.37, <0.13 at L_out=0.5R) "
                "or fiducial 10 GeV saturated perp-NRH (and linear perp-NRH for 3C 195N/403W, or Cyg A NW at B <= 143 uG / E_drive <= 8.9 GeV)"
            )
        else:
            res["active_limit_electron"] = (
                f"Isotropic Kolm. QLT cooling (dB/B0={qlt_kol['dB_B0_at_Lout']:.3f} at L_out=0.5R); "
                f"fiducial 10 GeV perp-NRH ({res['L7_perp_nrh_TeV']:.3f} TeV) falls {ratio_obs_to_lin:.1f}x short "
                f"(needs E_drive={E_drive_lin_req_GeV:.0f} GeV lin or B_up={B_up_sat_req_uG:.2f} uG sat)"
            )
        res["active_limit_proton"] = (
            "If perp-NRH tuned to E_e,obs: confined near <=E_e,obs (~TeV); "
            "if quasi-parallel QLT: QLT/Hillas/Q_B escape (33-138 PeV QLT, up to min(E_QB, E_Hillas))"
        )
        sites_out[name] = res
        paradox_rows[name] = {
            "v_sh_c": h["v_sh_c"], "B_uG": h["B_fid_uG"], "R_pc": h["R_pc"],
            "nu_c_is_ul": h["nu_c_is_ul"],
            "n_j_cm3": h["n_j_fid_cm3"], "sigma_j": res["sigma_j"], "M_A_up": res["M_A_up"],
            "nrh_drive_param": res["nrh_drive_param"],
            "nrh_drive_Bup_B4": res["nrh_drive_Bup_B4"],
            "sigma_j_Bup_B4": res["sigma_j_Bup_B4"],
            "E_obs_TeV": h["E_e_obs_TeV"], "E_bohm_TeV": res["electron"]["L4_bohm_rad_TeV"],
            "L7_perp_nrh_TeV": res["L7_perp_nrh_TeV"],
            "L7_perp_nrh_sat_10GeV_TeV": res["L7_perp_nrh_sat_10GeV_TeV"],
            "E_obs_over_perp_nrh_lin": ratio_obs_to_lin,
            "E_drive_lin_req_GeV": E_drive_lin_req_GeV,
            "E_nrh_sat_req_GeV": E_nrh_sat_req_GeV,
            "B_up_sat_req_uG": B_up_sat_req_uG,
            "L_out_over_rg": qlt_kol["L_out_over_rg"],
            "D_req_over_Bohm": qlt_kol["D_req_over_Bohm"],
            "dB_B0_at_rg": qlt_kol["dB_B0_at_rg"],
            "dB_B0_at_Lout_kolm": qlt_kol["dB_B0_at_Lout"],
            "dB_B0_at_Lout_kolm_68": res["qlt_kolm_dB_Lout_68"],
            "dB_B0_at_Lout_krai": qlt_kra["dB_B0_at_Lout"],
        }

    # 2. Three Galactic Microquasars
    # SS 433 outer shocks
    ss = MICROQUASARS["SS 433 (Outer Shocks)"]
    rad_ss = [(0.26 * EV_TO_ERG, T_CMB_K), (0.34 * EV_TO_ERG, 30.0), (0.40 * EV_TO_ERG, 3500.0)]
    res_ss = compute_all_8_limits_nonrel_shock(
        "SS 433 (Outer Shocks)", R_cm=ss["R_pc"] * PC_TO_CM, v_sh_c=ss["v_sh_c"],
        B_G=ss["B_fid_uG"] * 1e-6, n_j_cm3=ss["n_j_fid_cm3"], n_gas_cm3=ss["n_gas_cm3"],
        Q_jet_erg_s=ss["Q_jet_erg_s"], rad_components=rad_ss,
        L_out_frac=0.5, dB_over_B0=0.5, q_turb=5.0 / 3.0,
        age_s=ss["age_yr"] * YR_TO_S, r_comp=4.0, B_up_uG=3.0
    )
    qlt_ss_kol = invert_required_qlt_dB_B0(ss["R_pc"] * PC_TO_CM, ss["v_sh_c"], ss["B_fid_uG"] * 1e-6,
                                           ss["E_e_obs_TeV"], rad_ss, L_out_frac=0.5, q_turb=5.0 / 3.0)
    qlt_ss_kra = invert_required_qlt_dB_B0(ss["R_pc"] * PC_TO_CM, ss["v_sh_c"], ss["B_fid_uG"] * 1e-6,
                                           ss["E_e_obs_TeV"], rad_ss, L_out_frac=0.5, q_turb=3.0 / 2.0)
    # MC over B in [15, 25] uG, v_sh in [0.20, 0.26]c
    B_ss_mc = rng.uniform(15.0, 25.0, n_mc)
    v_ss_mc = rng.uniform(0.20, 0.26, n_mc)
    E_bohm_ss_mc = res_ss["electron"]["L4_bohm_rad_TeV"] * (v_ss_mc / ss["v_sh_c"]) * ((B_ss_mc / ss["B_fid_uG"]) ** (-0.5))
    # Non-circular forward Kolmogorov QLT check on SS 433 across the 6 detected FR-II cutoffs
    # (range 0.277-0.509, median 0.402; also record 0.375 and 0.500 for completeness):
    det_vals = sorted([paradox_rows[k]["dB_B0_at_Lout_kolm"] for k in FRII_HOTSPOTS if not FRII_HOTSPOTS[k]["nu_c_is_ul"]])
    det_med = float(np.median(det_vals))
    fwd_qlt = {"frii_6det_min": det_vals[0], "frii_6det_median": det_med, "frii_6det_max": det_vals[-1],
               "t_adv_yr": res_ss["electron"]["t_adv_yr"]}
    for lbl_k, dB_eval in [("dB_Lout_0p277_min6det", det_vals[0]), ("dB_Lout_0p375_all9med", 0.375),
                           ("dB_Lout_0p402_6detmed", det_med), ("dB_Lout_0p500", 0.500),
                           ("dB_Lout_0p509_max6det", det_vals[-1])]:
        r_fwd = compute_all_8_limits_nonrel_shock(
            f"SS 433 (Forward QLT {lbl_k})", R_cm=ss["R_pc"] * PC_TO_CM, v_sh_c=ss["v_sh_c"],
            B_G=ss["B_fid_uG"] * 1e-6, n_j_cm3=ss["n_j_fid_cm3"], n_gas_cm3=ss["n_gas_cm3"],
            Q_jet_erg_s=ss["Q_jet_erg_s"], rad_components=rad_ss,
            L_out_frac=0.5, dB_over_B0=dB_eval, q_turb=5.0 / 3.0,
            age_s=ss["age_yr"] * YR_TO_S, r_comp=4.0, B_up_uG=3.0
        )
        fwd_qlt[lbl_k + "_E_rad_TeV"] = r_fwd["electron"]["L6_qlt_kolm_rad_TeV"]
        fwd_qlt[lbl_k + "_E_tot_TeV"] = r_fwd["electron"]["L6_qlt_kolm_tot_TeV"]
    # Alternative scattering parameterizations that reach E_e >= 200 TeV in SS 433 without invoking Bell NRH:
    # Compute BOTH radiative-only (t_cool = 155.8 yr -> D/D_Bohm < 44.8) AND radiative+advective
    # (t_loss = (t_cool^-1 + t_adv^-1)^-1 = 118.9 yr with t_adv = 501.8 yr -> D/D_Bohm < 34.2):
    t_adv_ss_s = res_ss["electron"]["t_adv_yr"] * YR_TO_S
    t_acc_bohm_ss_s = 20.0 * ((C_LIGHT / 3.0) * (qlt_ss_kol["r_g_pc"] * PC_TO_CM)) / ((ss["v_sh_c"] * C_LIGHT) ** 2)
    t_cool_ss_s = qlt_ss_kol["D_req_over_Bohm"] * t_acc_bohm_ss_s
    t_loss_ss_s = 1.0 / (1.0 / t_cool_ss_s + 1.0 / t_adv_ss_s)
    D_req_tot_ss = t_loss_ss_s / t_acc_bohm_ss_s
    dB_Lout_tot_ss = math.sqrt((qlt_ss_kol["L_out_over_rg"] ** (2.0 / 3.0)) / D_req_tot_ss)
    ss_alt_scat = {
        "D_req_over_Bohm_rad_only": qlt_ss_kol["D_req_over_Bohm"],
        "D_req_over_Bohm_with_tadv": D_req_tot_ss,
        "dB_B0_at_rg_with_tadv": 1.0 / math.sqrt(D_req_tot_ss),
        "dB_B0_at_Lout_kolm_with_tadv": dB_Lout_tot_ss,
        "L_out_max_pc_at_6det_min_rad_only": qlt_ss_kol["r_g_pc"] * ((qlt_ss_kol["D_req_over_Bohm"] * (det_vals[0] ** 2)) ** 1.5),
        "L_out_max_pc_at_6det_med_rad_only": qlt_ss_kol["r_g_pc"] * ((qlt_ss_kol["D_req_over_Bohm"] * (det_med ** 2)) ** 1.5),
        "L_out_max_pc_at_6det_max_rad_only": qlt_ss_kol["r_g_pc"] * ((qlt_ss_kol["D_req_over_Bohm"] * (det_vals[-1] ** 2)) ** 1.5),
        "q_max_at_Lout0p5R_6det_min_rad_only": 1.0 + math.log(qlt_ss_kol["D_req_over_Bohm"] * (det_vals[0] ** 2)) / math.log(qlt_ss_kol["L_out_over_rg"]),
        "q_max_at_Lout0p5R_6det_med_rad_only": 1.0 + math.log(qlt_ss_kol["D_req_over_Bohm"] * (det_med ** 2)) / math.log(qlt_ss_kol["L_out_over_rg"]),
        "q_max_at_Lout0p5R_6det_max_rad_only": 1.0 + math.log(qlt_ss_kol["D_req_over_Bohm"] * (det_vals[-1] ** 2)) / math.log(qlt_ss_kol["L_out_over_rg"]),
        "L_out_max_pc_at_6det_min_with_tadv": qlt_ss_kol["r_g_pc"] * ((D_req_tot_ss * (det_vals[0] ** 2)) ** 1.5),
        "L_out_max_pc_at_6det_med_with_tadv": qlt_ss_kol["r_g_pc"] * ((D_req_tot_ss * (det_med ** 2)) ** 1.5),
        "L_out_max_pc_at_6det_max_with_tadv": qlt_ss_kol["r_g_pc"] * ((D_req_tot_ss * (det_vals[-1] ** 2)) ** 1.5),
        "q_max_at_Lout0p5R_6det_min_with_tadv": 1.0 + math.log(D_req_tot_ss * (det_vals[0] ** 2)) / math.log(qlt_ss_kol["L_out_over_rg"]),
        "q_max_at_Lout0p5R_6det_med_with_tadv": 1.0 + math.log(D_req_tot_ss * (det_med ** 2)) / math.log(qlt_ss_kol["L_out_over_rg"]),
        "q_max_at_Lout0p5R_6det_max_with_tadv": 1.0 + math.log(D_req_tot_ss * (det_vals[-1] ** 2)) / math.log(qlt_ss_kol["L_out_over_rg"]),
    }
    res_ss["forward_qlt_at_FRII_median"] = fwd_qlt
    res_ss["alternative_scattering_origins"] = ss_alt_scat
    res_ss["class"] = "Microquasar"
    res_ss["E_e_obs_TeV"] = ss["E_e_obs_TeV"]
    res_ss["E_p_obs_TeV"] = ss["E_p_obs_TeV"]
    res_ss["E_e_bohm_68_TeV"] = [float(np.percentile(E_bohm_ss_mc, 16)), float(np.percentile(E_bohm_ss_mc, 84))]
    res_ss["qlt_kolm_inversion"] = qlt_ss_kol
    res_ss["qlt_krai_inversion"] = qlt_ss_kra
    res_ss["active_limit_electron"] = (
        "Near-Bohm synchrotron cooling (D/D_Bohm < 44.8 rad-only / < 34.2 with t_adv=501.8 yr; rules out a transferred "
        "FR-II L_out=0.5R Kolmogorov spectrum, leaving origin of stronger scattering open: quasi-parallel Bell NRH "
        "candidate, smaller L_out <= 0.046-0.29 pc [0.069-0.43 pc rad-only], flatter q <= 1.16-1.36 [1.20-1.40 rad-only], or resonant CR waves)"
    )
    res_ss["active_limit_proton"] = (
        "Bell NRH growth (4.30 PeV if quasi-parallel) / magnetic-power & advective escape "
        "(17.7 PeV E_QB at eta_B=0.1 [10.6 PeV self-cons. adv. escape]; 28.9 PeV Bohm adv. escape at (20 uG, 10 pc) requires eta_B >= 0.27; illuminates 10^5 M_sun central cloud)"
    )
    sites_out["SS 433 (Outer Shocks)"] = res_ss
    paradox_rows["SS 433 (Outer Shocks)"] = {
        "v_sh_c": ss["v_sh_c"], "B_uG": ss["B_fid_uG"], "R_pc": ss["R_pc"],
        "n_j_cm3": ss["n_j_fid_cm3"], "sigma_j": res_ss["sigma_j"], "M_A_up": res_ss["M_A_up"],
        "nrh_drive_param": res_ss["nrh_drive_param"],
        "E_obs_TeV": ss["E_e_obs_TeV"], "E_bohm_TeV": res_ss["electron"]["L4_bohm_rad_TeV"],
        "L_out_over_rg": qlt_ss_kol["L_out_over_rg"],
        "D_req_over_Bohm": qlt_ss_kol["D_req_over_Bohm"],
        "dB_B0_at_rg": qlt_ss_kol["dB_B0_at_rg"],
        "dB_B0_at_Lout_kolm": qlt_ss_kol["dB_B0_at_Lout"],
        "dB_B0_at_Lout_krai": qlt_ss_kra["dB_B0_at_Lout"],
        "forward_qlt_at_FRII_median": res_ss["forward_qlt_at_FRII_median"],
        "alternative_scattering_origins": ss_alt_scat,
    }

    # V4641 Sgr
    v4 = MICROQUASARS["V4641 Sgr"]
    rad_v4 = [(0.26 * EV_TO_ERG, T_CMB_K), (0.64 * EV_TO_ERG, 30.0), (1.30 * EV_TO_ERG, 3500.0)]
    res_v4 = compute_all_8_limits_nonrel_shock(
        "V4641 Sgr", R_cm=v4["R_pc"] * PC_TO_CM, v_sh_c=v4["v_sh_c"],
        B_G=v4["B_fid_uG"] * 1e-6, n_j_cm3=v4["n_j_fid_cm3"], n_gas_cm3=v4["n_gas_cm3"],
        Q_jet_erg_s=v4["Q_jet_erg_s"], rad_components=rad_v4,
        L_out_frac=0.5, dB_over_B0=0.5, q_turb=5.0 / 3.0,
        age_s=v4["age_yr"] * YR_TO_S, r_comp=4.0, B_up_uG=1.0,
        shear_params=v4["shear_params"]
    )
    res_v4["class"] = "Microquasar"
    res_v4["E_e_obs_TeV"] = v4["E_e_obs_TeV"]
    res_v4["E_p_obs_TeV"] = v4["E_p_obs_TeV"]
    res_v4["active_limit_electron"] = "KN-IC + sync cooling & 55 pc transport (viable only if B <= 3 uG & D/D_Bohm ~ 1.6-31)"
    res_v4["active_limit_proton"] = "Hillas / diffusive escape (5.0-8.3 PeV at 3 uG) or jet-cocoon shear (6.76 PeV*zeta, 4.30 PeV cal. at 10 uG)"
    sites_out["V4641 Sgr"] = res_v4

    # Cygnus X-3 (explicitly reconciling Q_B = 1e38 erg/s magnetic-power ceiling with Kachelriess+25 local parameters)
    cx = MICROQUASARS["Cygnus X-3"]
    rad_cx = [(cx["u_rad_eV_cm3"] * EV_TO_ERG, cx["T_star_K"])]
    res_cx = compute_all_8_limits_nonrel_shock(
        "Cygnus X-3", R_cm=cx["R_cm_exact"], v_sh_c=cx["v_sh_c"],
        B_G=cx["B_fid_G"], n_j_cm3=cx["n_j_fid_cm3"], n_gas_cm3=cx["n_gas_cm3"],
        Q_jet_erg_s=cx["Q_jet_erg_s"], rad_components=rad_cx,
        L_out_frac=0.5, dB_over_B0=0.5, q_turb=5.0 / 3.0, r_comp=4.0, B_up_uG=cx["B_fid_uG"] / 4.0
    )
    # Self-consistent power/geometry/field budget reconciliation for Cygnus X-3:
    # Sustaining B=3.77e4 G across R=1e11 cm at v_sh=0.32c implies Q_B = (1/4) B^2 R^2 v_sh = 3.41e40 erg/s.
    # Evaluate exact self-consistent solutions (E_Hillas === E_QB) across Q_B = 1e38, 1e39, 2.6e39 (KL25 lambda*L_Edd), 3.41e40:
    cx_budget_cases = {}
    v_cx_c = cx["v_sh_c"]
    B_cx_kl = cx["B_fid_G"]
    R_cx_kl = cx["R_cm_exact"]
    E_p_unbud_TeV = res_cx["proton"]["L4_bohm_tot_TeV"]
    Q_B_min_unbud = (((E_p_unbud_TeV * TEV_TO_ERG) / (2.0 * E_CHARGE)) ** 2) * C_LIGHT / v_cx_c
    for tag, Q_B_val in [
        ("adopted_QB_1e38", 1.0e38),
        ("poynting_QB_1e39", 1.0e39),
        ("kl25_lamLEdd_QB_2p6e39", 2.6e39),
        ("implied_QB_3p41e40", res_cx["Q_B_implied_erg_s"]),
    ]:
        B_sc = math.sqrt(4.0 * Q_B_val / ((R_cx_kl ** 2) * v_cx_c * C_LIGHT))
        R_sc = math.sqrt(4.0 * Q_B_val / ((B_cx_kl ** 2) * v_cx_c * C_LIGHT))
        case_entry = {"Q_B_erg_s": Q_B_val}
        for mode, R_use, B_use in [("fix_R_adjust_B", R_cx_kl, B_sc), ("fix_B_adjust_R", R_sc, B_cx_kl)]:
            r_sc = compute_all_8_limits_nonrel_shock(
                f"Cygnus X-3 ({tag}, {mode})", R_cm=R_use, v_sh_c=v_cx_c, B_G=B_use,
                n_j_cm3=cx["n_j_fid_cm3"], n_gas_cm3=cx["n_gas_cm3"],
                Q_jet_erg_s=Q_B_val, rad_components=rad_cx,
                L_out_frac=0.5, dB_over_B0=0.5, q_turb=5.0 / 3.0, r_comp=4.0,
                B_up_uG=(B_use * 1.0e6) / 4.0, eta_B_QB=1.0
            )
            Ep_erg = r_sc["proton"]["L4_bohm_tot_TeV"] * TEV_TO_ERG
            pc = proton_cooling_rate_s(Ep_erg, B_use, cx["n_gas_cm3"], rad_cx)
            t_adv_sc = R_use / (v_cx_c * C_LIGHT / 4.0)
            r_tot_sc = pc["rate_tot"] + 1.0 / t_adv_sc
            case_entry[mode] = {
                "R_cm": R_use, "B_G": B_use,
                "E_Hillas_eq_QB_PeV": r_sc["L3_QB_TeV"] / 1.0e3,
                "E_e_bohm_GeV": r_sc["electron"]["L4_bohm_rad_TeV"] * 1.0e3,
                "E_p_active_PeV": r_sc["proton"]["L4_bohm_tot_TeV"] / 1.0e3,
                "frac_adv_esc": (1.0 / t_adv_sc) / r_tot_sc,
                "frac_p_syn": pc["rate_syn"] / r_tot_sc,
                "frac_pg": pc["rate_pg"] / r_tot_sc,
                "frac_pp": pc["rate_pp"] / r_tot_sc,
            }
        cx_budget_cases[tag] = case_entry
    E_p_active_cx_TeV = min(res_cx["L3_QB_TeV"], res_cx["L2_hillas_TeV"], res_cx["proton"]["L4_bohm_tot_TeV"])
    res_cx["proton"]["L_active_budget_capped_TeV"] = E_p_active_cx_TeV
    res_cx["proton"]["Q_B_min_for_unbudgeted_loss_esc_erg_s"] = Q_B_min_unbud
    res_cx["power_budget_reconciliation"] = cx_budget_cases
    res_cx["class"] = "Microquasar"
    res_cx["E_e_obs_TeV"] = cx["E_e_obs_TeV"]
    res_cx["E_p_obs_TeV"] = cx["E_p_obs_TeV"]
    res_cx["active_limit_electron"] = "Severe synchrotron + WR-star IC cooling (38.1 GeV Bohm burnoff at B=3.77e4 G; 163 GeV at power-matched B=2.04 kG)"
    res_cx["active_limit_proton"] = (
        f"Magnetic-power ceiling E_QB = {E_p_active_cx_TeV/1e3:.1f} PeV at adopted Q_B=1e38 erg/s "
        f"(self-consistent (B,R) advective-escape limit 11.2-11.6 PeV; unbudgeted local loss/esc 93.9 PeV requires "
        f"Q_B >= 2.3e39 erg/s and implied Q_B = 3.41e40 erg/s across R=1e11 cm; Poynting/Eddington Q_B = 1e39-2.6e39 erg/s gives 34-53 PeV)"
    )
    sites_out["Cygnus X-3"] = res_cx

    # 3. Relativistic GRB Afterglows (GRB 190114C, GRB 130427A, Wu+26 Sec. V Fig. 5 Short GRB)
    # Primary: self-consistent Wu+26 Eq. (5) B'^2 = 8 pi eps_B Gamma^2 n0 m_p c^2;
    # Sensitivity bracket: self-consistent Sari+98 B'^2 = 32 pi eps_B Gamma^2 n0 m_p c^2 (4x Eq. 3 rate).
    for name, cfg in GRB_AFTERGLOWS.items():
        res_g = compute_all_8_limits_grb(name, cfg, use_late=False, convention="wu26")
        res_g["sari98_consistent"] = compute_all_8_limits_grb(name, cfg, use_late=False, convention="sari98")
        res_g["class"] = "GRB afterglow"
        res_g["active_limit_electron"] = "PIC small-angle cavity radiative cooling (~30-119x below Bohm h nu_max; SSC-masked in long GRBs; safe from Sironi+13 saturation at sigma=1e-9)"
        res_g["active_limit_proton"] = "Sironi+13 Eqs. 16 & 20 upstream-magnetization saturation (3.30-6.96 PeV obs at sigma=1e-9; active in magnetized ISM), below unmagnetized (sigma->0) small-angle PIC dynamical ceiling (18.6-66.3 PeV Wu / 37.2-132.6 PeV Sari)"
        sites_out[name] = res_g

    # FR-II outer-scale sensitivity bracket across a full decade L_out / R in {0.1, 0.5, 1.0}
    lout_sens = {}
    for frac in [0.1, 0.5, 1.0]:
        dets_f, uls_f = [], {}
        for name, h in FRII_HOTSPOTS.items():
            rad_f = [(h["u_rad_cgs"], T_CMB_K * (1.0 + h["z"]))]
            qf = invert_required_qlt_dB_B0(h["R_pc"] * PC_TO_CM, h["v_sh_c"], h["B_fid_uG"] * 1e-6,
                                           h["E_e_obs_TeV"], rad_f, L_out_frac=frac, q_turb=5.0 / 3.0)
            if h["nu_c_is_ul"]:
                uls_f[name] = qf["dB_B0_at_Lout"]
            else:
                dets_f.append(qf["dB_B0_at_Lout"])
        dets_f.sort()
        lout_sens[f"L_out_{frac:.1f}R"] = {
            "6det_min": dets_f[0], "6det_median": float(np.median(dets_f)), "6det_max": dets_f[-1],
            "3ul_bounds": uls_f,
        }
    paradox_rows["_frii_Lout_sensitivity"] = lout_sens

    return sites_out, paradox_rows


def run_convergence_suite() -> dict:
    """
    Mandatory 4-axis convergence study including ONE resolution beyond fiducial on every axis:
      1. FR-II 1D PDE spatial & energy grid (nz, ng): (150,150), (300,300), (500,500) [fiducial], (800,800) [beyond]
      2. Microquasar CMB/ISRF tau_gg quadrature (n_eps, n_b): (20,4), (40,8), (80,12) [fiducial], (160,24) [beyond]
      3. Microquasar KN-IC spectrum quadrature (n_e, n_x): (50,14), (90,24), (140,36) [fiducial], (220,56) [beyond]
      4. Stage 1 MC uncertainty draws N_MC: 500, 2000 [fiducial], 8000 [beyond]
    """
    conv = {"pde_grid": [], "tau_gg_quad": [], "kn_ic_quad": [], "mc_draws": []}

    # 1. PDE grid convergence on pure Kardashev/CI cooling-break benchmark (gamma_max=1e8 so break cleanly separated
    #    from cutoff -> exact Delta_alpha = 0.5000!) AND finite-cutoff Cygnus A NW (gamma_max=1.28e6, beta_cut=4/3 & 1)
    for n in [150, 300, 500, 800]:
        r_ci = solve_hotspot_1d_pde(B0_uG=150.0, L_hs_pc=522.0, v_d_c=1.0/12.0, p=2.44,
                                    gamma_max=1.0e8, alpha_B=0.0, nz=n, ng=n)
        r_cut = solve_hotspot_1d_pde(B0_uG=150.0, L_hs_pc=522.0, v_d_c=1.0/12.0, p=2.44,
                                     gamma_max=1.28e6, beta_cut=4.0/3.0, alpha_B=0.0, nz=n, ng=n)
        conv["pde_grid"].append({
            "nz": n, "ng": n,
            "kardashev_delta_alpha_pde": r_ci["delta_alpha_pde"],
            "kardashev_delta_alpha_ana": r_ci["delta_alpha_ana"],
            "cyga_beta4over3_nu_c_app_pde_Hz": r_cut["nu_c_app_pde_Hz"],
            "cyga_beta4over3_nu_c_app_ana_Hz": r_cut["nu_c_app_ana_Hz"],
            "cyga_beta4over3_curv": r_cut["cutoff_curvature_dalpha_dlnnu"],
            "cyga_max_rel_err_pde_vs_ana": r_cut["max_rel_err_pde_vs_ana"],
        })

    # 2. tau_gg quadrature convergence at V4641 Sgr 800 TeV (d = 6.2 kpc)
    rad_v4 = [(0.26 * EV_TO_ERG, T_CMB_K), (0.64 * EV_TO_ERG, 30.0), (1.30 * EV_TO_ERG, 3500.0)]
    for ne, nb in [(20, 4), (40, 8), (80, 12), (160, 24)]:
        t800 = tau_gg_isotropic_bb(800.0, 6.2, rad_v4, n_eps=ne, n_b=nb)
        t1800 = tau_gg_isotropic_bb(1800.0, 6.2, rad_v4, n_eps=ne, n_b=nb)
        conv["tau_gg_quad"].append({"n_eps": ne, "n_b": nb, "tau_800TeV": t800, "tau_1800TeV": t1800})

    # 3. KN-IC spectrum quadrature convergence at V4641 Sgr (100 TeV & 800 TeV)
    E_test = np.array([10.0, 100.0, 800.0])
    for ne, nx in [(50, 14), (90, 24), (140, 36), (220, 56)]:
        sed = kn_ic_spectrum_bb(E_test, p_e=2.2, E_cut_e_TeV=1000.0, beta_e=1.0,
                                rad_components=rad_v4, n_e=ne, n_x=nx)
        conv["kn_ic_quad"].append({
            "n_e": ne, "n_x": nx,
            "F100_over_F10": float(sed[1] / sed[0]),
            "F800_over_F100": float(sed[2] / sed[1]),
        })

    # 4. MC uncertainty draws convergence on Cygnus A NW Kolmogorov QLT dB/B0 68% CI
    h = FRII_HOTSPOTS["Cyg A NW"]
    rad = [(h["u_rad_cgs"], T_CMB_K * (1.0 + h["z"]))]
    res_base = compute_all_8_limits_nonrel_shock(
        "Cyg A NW", R_cm=h["R_pc"] * PC_TO_CM, v_sh_c=h["v_sh_c"], B_G=h["B_fid_uG"] * 1e-6,
        n_j_cm3=h["n_j_fid_cm3"], n_gas_cm3=h["n_j_fid_cm3"], Q_jet_erg_s=h["Q_jet_erg_s"],
        rad_components=rad
    )
    for nmc in [500, 2000, 8000]:
        rng = np.random.default_rng(4773)
        B_s = np.exp(rng.uniform(math.log(50.0), math.log(390.0), nmc))
        v_s = rng.uniform(0.20, 0.50, nmc)
        E_obs_mc = h["E_e_obs_TeV"] * ((B_s / h["B_fid_uG"]) ** (-0.5))
        E_qlt_mc = res_base["electron"]["L6_qlt_kolm_rad_TeV"] * ((v_s / h["v_sh_c"]) ** 1.5) * ((B_s / h["B_fid_uG"]) ** (-1.25))
        dB_mc = 0.5 * ((E_obs_mc / E_qlt_mc) ** (2.0 / 3.0))
        conv["mc_draws"].append({
            "n_mc": nmc,
            "dB_Lout_q16": float(np.percentile(dB_mc, 16)),
            "dB_Lout_q50": float(np.percentile(dB_mc, 50)),
            "dB_Lout_q84": float(np.percentile(dB_mc, 84)),
        })

    return conv


def run_hotspot_damping_deconvolution() -> dict:
    """
    Systematic 1D PDE deconvolution for Cygnus A NW (B0=150 uG, L_hs=522 pc, v_d=c/12, p=2.44),
    implementing the exact Zirakashvili & Aharonian (2007, Eq. 19) synchrotron-cooling cutoff
    hierarchy beta_cut = alpha_diff + 1 for D(p) propto p^alpha_diff:
      - alpha_diff = 0   (energy-independent D):   beta_cut = 1,   beta_syn = 1/3
      - alpha_diff = 1/3 (Kolmogorov QLT, q=5/3):  beta_cut = 4/3, beta_syn = 2/5
      - alpha_diff = 1/2 (Kraichnan QLT, q=3/2):   beta_cut = 3/2, beta_syn = 3/7
      - alpha_diff = 1   (Bohm diffusion):         beta_cut = 2,   beta_syn = 1/2
    Tests uniform B, moderate damping (z_d=30 pc), rapid damping (z_d=2 pc, 4C 74.26-like),
    and no intrinsic cutoff (gamma_max = 1e8).
    """
    cases = {
        "uniform_beta1_Eindep": dict(z_damp_pc=1e9, alpha_B=0.0, beta_cut=1.0, gamma_max=1.28e6, alpha_diff=0.0),
        "uniform_beta4over3_KolmQLT": dict(z_damp_pc=1e9, alpha_B=0.0, beta_cut=4.0/3.0, gamma_max=1.28e6, alpha_diff=1.0/3.0),
        "uniform_beta3over2_KraiQLT": dict(z_damp_pc=1e9, alpha_B=0.0, beta_cut=1.5, gamma_max=1.28e6, alpha_diff=0.5),
        "uniform_beta2_Bohm": dict(z_damp_pc=1e9, alpha_B=0.0, beta_cut=2.0, gamma_max=1.28e6, alpha_diff=1.0),
        "moderate_damp_30pc_beta4over3": dict(z_damp_pc=30.0, alpha_B=1.0, beta_cut=4.0/3.0, gamma_max=1.28e6, alpha_diff=1.0/3.0),
        "rapid_damp_2pc_beta1_Eindep": dict(z_damp_pc=2.0, alpha_B=1.0, beta_cut=1.0, gamma_max=1.28e6, alpha_diff=0.0),
        "rapid_damp_2pc_beta4over3_KolmQLT": dict(z_damp_pc=2.0, alpha_B=1.0, beta_cut=4.0/3.0, gamma_max=1.28e6, alpha_diff=1.0/3.0),
        "rapid_damp_2pc_beta3over2_KraiQLT": dict(z_damp_pc=2.0, alpha_B=1.0, beta_cut=1.5, gamma_max=1.28e6, alpha_diff=0.5),
        "rapid_damp_2pc_beta2_Bohm": dict(z_damp_pc=2.0, alpha_B=1.0, beta_cut=2.0, gamma_max=1.28e6, alpha_diff=1.0),
        "no_intrinsic_cut_damp2pc": dict(z_damp_pc=2.0, alpha_B=1.0, beta_cut=1.0, gamma_max=1.0e8, alpha_diff=0.0),
    }
    out = {}
    curves = {}
    for k, kw in cases.items():
        kw_pde = {kk: vv for kk, vv in kw.items() if kk != "alpha_diff"}
        za = za07_synchrotron_cutoff_exponents(kw["alpha_diff"])
        r = solve_hotspot_1d_pde(B0_uG=150.0, L_hs_pc=522.0, v_d_c=1.0 / 12.0, p=2.44,
                                 nz=500, ng=500, **kw_pde)
        out[k] = {
            "alpha_diff": za["alpha_diff"],
            "beta_cut": za["beta_cut"],
            "beta_syn_asymp": za["beta_syn"],
            "delta_alpha_pde": r["delta_alpha_pde"],
            "delta_alpha_ana": r["delta_alpha_ana"],
            "E_br_GeV": r["E_br_GeV"],
            "nu_br_Hz": r["nu_br_Hz"],
            "nu_c_int_Hz": r["nu_c_int_Hz"],
            "nu_c_app_pde_Hz": r["nu_c_app_pde_Hz"],
            "nu_c_app_over_int": r["nu_c_app_over_int"],
            "cutoff_curvature_dalpha_dlnnu": r["cutoff_curvature_dalpha_dlnnu"],
            "max_rel_err_pde_vs_ana": r["max_rel_err_pde_vs_ana"],
        }
        curves[k] = {"nu_grid": r["nu_grid"], "Lnu_pde": r["Lnu_pde"], "alpha_pde": r["alpha_pde"]}
    return out, curves


def make_figures(sites: dict, paradox: dict, oka: dict, hs_curves: dict, mq: dict, grb_mask: dict):
    """Generate 3 publication-quality multi-panel diagnostic figures."""
    # --- Figure 1: Unified 14-Site Electron & Proton Limit Ladder + Oka+24 Cygnus A Decomposition ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.2), gridspec_kw={"width_ratios": [1.55, 1.0]})

    # Select representative sites spanning all 3 classes cleanly on y-axis (including all 3 nu_c-UL FR-II hotspots)
    ordered_sites = [
        "Cyg A NW", "3C 105S", "3C 195N", "3C 195S", "3C 227E", "3C 403W", "3C 445S",
        "SS 433 (Outer Shocks)", "V4641 Sgr", "Cygnus X-3",
        "GRB 190114C", "GRB 130427A", "Short GRB (Wu+26 Fig. 5)"
    ]
    y = np.arange(len(ordered_sites))
    y_labels = []
    ul_legend_done = False
    ll_legend_done = False
    sat_legend_done = False
    for i, name in enumerate(ordered_sites):
        s = sites[name]
        is_ul = s.get("nu_c_is_ul", False)
        is_ll = name.startswith("SS 433")
        y_labels.append(f"{name} ($\\nu_c$ UL)" if is_ul else (f"{name} ($E_e$ LL)" if is_ll else name))
        if s["class"] == "GRB afterglow":
            e_hillas = s["L1_L2_hillas_obs_TeV"]
            e_bohm = s["electron"]["L4_bohm_rad_obs_TeV"]
            e_micro = s["electron"]["L5_pic_rad_obs_TeV"]
            e_obs = None  # No directly measured electron cutoff in GRB afterglows
            p_sat = s["proton"]["L5_sironi13_sat_obs_1e9_TeV"]
            p_dyn = s["proton"]["L5_pic_dyn_obs_TeV"]
            ax1.plot([p_sat, p_dyn], [i, i], color="#2ca02c", lw=1.6, alpha=0.65, zorder=5)
            ax1.scatter([p_sat], [i], color="#2ca02c", marker="p", s=95, edgecolor="black", lw=0.7, zorder=8,
                        label=r"GRB proton $\sigma=10^{-9}$ saturation (Sironi+13)" if not sat_legend_done else "")
            sat_legend_done = True
            p_lim = p_dyn
        else:
            e_hillas = s["L2_hillas_TeV"]
            e_bohm = s["electron"]["L4_bohm_rad_TeV"]
            e_micro = s["electron"]["L6_qlt_kolm_tot_TeV"]
            e_obs = s["E_e_obs_TeV"]
            p_lim = min(s["L2_hillas_TeV"], s["L3_QB_TeV"], s["proton"]["L4_bohm_tot_TeV"])
        ax1.scatter([e_hillas], [i], color="#7f7f7f", marker="s", s=55, alpha=0.85,
                    label="Hillas bound $E_{\\rm Hillas}$" if i == 0 else "")
        ax1.scatter([e_bohm], [i], color="#1f77b4", marker="^", s=70,
                    label="Bohm radiative burnoff $E_{e,\\rm Bohm}$" if i == 0 else "")
        ax1.scatter([e_micro], [i], color="#ff7f0e", marker="D", s=60,
                    label="Microphysical limit (QLT / PIC small-angle)" if i == 0 else "")
        if e_obs is not None:
            if is_ul:
                ax1.scatter([e_obs], [i], color="#d62728", marker="<", s=90, facecolors="white", lw=1.8, zorder=7,
                            label=r"Upper limit $E_{e,\max}$ ($\nu_c$ UL)" if not ul_legend_done else "")
                ul_legend_done = True
            elif is_ll:
                ax1.scatter([e_obs], [i], color="#d62728", marker=">", s=90, facecolors="white", lw=1.8, zorder=7,
                            label=r"Lower limit $E_{e,\max}$ (SS 433)" if not ll_legend_done else "")
                ll_legend_done = True
            else:
                ax1.scatter([e_obs], [i], color="#d62728", marker="*", s=130, zorder=7,
                            label="Observed / inferred $E_{e,\\max}$" if i == 1 else "")
        ax1.scatter([p_lim], [i], color="#2ca02c", marker="o", facecolors="none", lw=2.0, s=75,
                    label="Proton ceiling ($\\min[Q_B,\\,\\rm Hillas,\\,loss/esc]$ / $\\sigma\\!\\to\\!0$ PIC dyn)" if i == 0 else "")

    ax1.axhline(6.5, color="black", ls=":", lw=1.0, alpha=0.6)
    ax1.axhline(9.5, color="black", ls=":", lw=1.0, alpha=0.6)
    ax1.set_xscale("log")
    ax1.set_xlim(5e-3, 5e8)
    ax1.set_ylim(-0.7, 15.0)
    ax1.set_yticks(y)
    ax1.set_yticklabels(y_labels, fontsize=8.8)
    ax1.set_xlabel("Particle Energy [TeV]", fontsize=11)
    ax1.set_title("Unified Active Upper-Energy Hierarchy Across 3 Jet Classes", fontsize=11.5)
    ax1.legend(fontsize=7.2, loc="upper left", ncol=1, frameon=True, framealpha=0.94)
    ax1.grid(True, which="both", alpha=0.25, axis="x")

    # Right panel: Oka+24 Cygnus A 9-decade shortfall exact decomposition waterfall
    stages = [
        "Oka+24 Hillas\n(30.2 EeV)",
        "Bohm Sync Wall\n(640 TeV)",
        "IR-Opt Cutoff UL\n($\\leq 0.83$ TeV)",
        "Oka+24 Quoted\n(30 GeV break)"
    ]
    vals_log = [
        math.log10(oka["E_Hillas_mid_EeV"] * 1e6),
        math.log10(oka["E_bohm_sync_TeV"]),
        math.log10(oka["E_cutoff_actual_TeV"]),
        math.log10(oka["E_oka24_obs_TeV"]),
    ]
    colors = ["#7f7f7f", "#1f77b4", "#ff7f0e", "#d62728"]
    bars = ax2.bar(np.arange(len(stages)), [v - (-2.0) for v in vals_log], bottom=-2.0,
                   color=colors, alpha=0.82, width=0.58, edgecolor="black")
    val_labels = [
        f"$10^{{{vals_log[0]:.2f}}}$ TeV",
        f"$10^{{{vals_log[1]:.2f}}}$ TeV",
        f"$\\leq 10^{{{vals_log[2]:.2f}}}$ TeV",
        f"$10^{{{vals_log[3]:.2f}}}$ TeV",
    ]
    for idx, (v, vlbl) in enumerate(zip(vals_log, val_labels)):
        ax2.text(idx, v + 0.2, vlbl, ha="center", va="bottom", fontsize=8.8, fontweight="bold")
    # Annotate exact decade drops between consecutive bars (reflecting Cyg A NW nu_c UL!)
    drops = [
        (0.5, 0.5 * (vals_log[0] + vals_log[1]), f"$-{oka['decades_1_bohm_radiative_wall']:.2f}$ dec\n(Bohm sync)"),
        (1.5, 0.5 * (vals_log[1] + vals_log[2]), f"$\\geq {oka['decades_2_microphysics_scattering_obliquity']:.2f}$ dec\n(Microphysics LB)"),
        (2.5, vals_log[2] - 0.55, f"$\\leq {oka['decades_3_break_vs_cutoff_misid']:.2f}$ dec\n(Break mis-ID UB)"),
    ]
    for xp, yp, txt in drops:
        ax2.annotate(txt, xy=(xp, yp), ha="center", va="center", fontsize=8.3,
                     bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="gray", alpha=0.92))
    ax2.set_xticks(np.arange(len(stages)))
    ax2.set_xticklabels(stages, fontsize=8.6)
    ax2.set_ylim(-2.0, 9.0)
    ax2.set_ylabel(r"$\log_{10}(E_e / \mathrm{TeV})$", fontsize=11)
    ax2.set_title("Oka+24 Cygnus A 9.00-Decade Shortfall ($B=95\\,\\mu$G)", fontsize=10.3)
    ax2.grid(True, alpha=0.25, axis="y")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig1_unified_14site_limits.png"), dpi=160)
    plt.close()

    # --- Figure 2: 0.3c-Shock Paradox (SS 433 vs 9 FR-II Hotspots) + FR-II 1D PDE Deconvolution ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.6))

    # Left panel: Scale separation L_out/r_g vs required D/D_Bohm with Kolmogorov & Kraichnan contours!
    lr_grid = np.geomspace(1e2, 2e9, 200)
    for dB_val, ls, col in [(1.0, "-", "#2ca02c"), (0.3, "--", "#ff7f0e"), (0.1, ":", "#d62728")]:
        ax1.loglog(lr_grid, (lr_grid ** (2.0 / 3.0)) / (dB_val ** 2), color=col, ls=ls, lw=1.8,
                   label=rf"Kolmogorov QLT ($q=5/3$), $\delta B/B_0 = {dB_val}$")
    ax1.loglog(lr_grid, (lr_grid ** 0.5) / (0.3 ** 2), color="#9467bd", ls="-.", lw=1.6,
               label=r"Kraichnan QLT ($q=3/2$), $\delta B/B_0 = 0.3$")
    ax1.axhline(1.0, color="black", ls="--", lw=1.2, alpha=0.6, label="Bohm limit ($D/D_{\\rm Bohm} = 1$)")

    det_lbl_done = False
    ul_lbl_done = False
    for name, pr in paradox.items():
        if name.startswith("_"):
            continue
        x_pt, y_pt = pr["L_out_over_rg"], pr["D_req_over_Bohm"]
        if name == "SS 433 (Outer Shocks)":
            ax1.scatter([x_pt], [y_pt], color="#1f77b4",
                        marker="*", s=220, zorder=8, edgecolor="black", label="SS 433 ($v_{\\rm sh}=0.26c$, $E_e>200$ TeV LL)")
            ax1.annotate("", xy=(x_pt * 0.45, y_pt * 0.32), xytext=(x_pt, y_pt),
                         arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.5), zorder=7)
            ax1.annotate("SS 433\n($E_e>200$ TeV)", (x_pt, y_pt),
                         xytext=(16, -24), textcoords="offset points", fontsize=9.0, fontweight="bold", color="#1f77b4")
        elif pr.get("nu_c_is_ul", False):
            sz = 95 if name == "Cyg A NW" else 72
            ax1.scatter([x_pt], [y_pt], facecolors="white", edgecolors="#d62728",
                        marker="D", s=sz, lw=1.9, zorder=8,
                        label="3 FR-II hotspots with $\\nu_c$ UL ($\\delta B/B_0$ UB)" if not ul_lbl_done else "")
            ul_lbl_done = True
            # Upper limit on nu_c -> LOWER bound on both L_out/r_g and D_req/D_Bohm (arrow up-right!)
            ax1.annotate("", xy=(x_pt * 2.4, y_pt * 3.5), xytext=(x_pt, y_pt),
                         arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2, alpha=0.85), zorder=7)
            ul_bbox = dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.84)
            if name == "Cyg A NW":
                ax1.annotate("Cyg A NW (UL)", (x_pt, y_pt),
                             xytext=(-86, -24), textcoords="offset points", fontsize=8.3,
                             fontweight="bold", color="#d62728", bbox=ul_bbox, zorder=9)
            elif name == "3C 403W":
                ax1.annotate("3C 403W (UL)", (x_pt, y_pt),
                             xytext=(-84, 8), textcoords="offset points", fontsize=8.0,
                             color="#d62728", bbox=ul_bbox, zorder=9)
            elif name == "3C 195N":
                ax1.annotate("3C 195N (UL)", (x_pt, y_pt),
                             xytext=(12, -32), textcoords="offset points", fontsize=8.0,
                             color="#d62728", bbox=ul_bbox, zorder=9)
        else:
            ax1.scatter([x_pt], [y_pt], color="#d62728",
                        marker="o", s=65, alpha=0.85, zorder=7,
                        label="6 Mack+09 FR-II hotspots with measured $\\nu_c$" if not det_lbl_done else "")
            det_lbl_done = True
    ax1.set_xlim(1e2, 2e9)
    ax1.set_ylim(0.5, 1e9)
    ax1.set_xlabel(r"Turbulence Scale Separation $L_{\rm out} / r_g(E_{e,\max})$", fontsize=11)
    ax1.set_ylabel(r"Required Scattering Ratio $D_{\rm req} / D_{\rm Bohm}$", fontsize=11)
    ax1.set_title(r"The $0.3c$-Shock Contrast: SS 433 vs. 9 FR-II Hotspots (QLT Scaling)", fontsize=10.8)
    ax1.legend(fontsize=7.6, loc="upper left", frameon=True)
    ax1.grid(True, which="both", alpha=0.25)

    # Right panel: FR-II 1D Advection-Cooling + Magnetic-Damping PDE spectra (corrected ZA07 beta_cut!)
    plot_hs = [
        ("uniform_beta4over3_KolmQLT", "#1f77b4", "-", r"Uniform $B$ ($\beta_{\rm cut}=4/3$, Kolm. QLT cooling)"),
        ("uniform_beta2_Bohm", "#1f77b4", "--", r"Uniform $B$ ($\beta_{\rm cut}=2$, Bohm cooling)"),
        ("uniform_beta1_Eindep", "#17becf", "-.", r"Uniform $B$ ($\beta_{\rm cut}=1$, $E$-indep. / exp)"),
        ("moderate_damp_30pc_beta4over3", "#ff7f0e", "-", r"Moderate damping ($z_d=30$ pc, $\beta_{\rm cut}=4/3$)"),
        ("rapid_damp_2pc_beta4over3_KolmQLT", "#2ca02c", "-", r"Rapid damping ($z_d=2$ pc, $\beta_{\rm cut}=4/3$): break erased"),
        ("no_intrinsic_cut_damp2pc", "#d62728", ":", r"No intrinsic cutoff ($\gamma_{\max}=10^8$, $z_d=2$ pc)"),
    ]
    for key, col, ls, lbl in plot_hs:
        c = hs_curves[key]
        nu = c["nu_grid"]
        nuLnu = nu * c["Lnu_pde"]
        norm10 = float(np.interp(1.0e10, nu, nuLnu))
        ax2.loglog(nu, nuLnu / norm10, color=col, ls=ls, lw=2.0, label=lbl)
    ax2.axvline(5.0e14, color="black", ls="--", lw=1.3, label=r"Cygnus A observed $\nu_c \leq 5\times 10^{14}$ Hz (UL)")
    ax2.set_xlim(1e9, 1e16)
    ax2.set_ylim(1e-3, 1e3)
    ax2.set_xlabel(r"Frequency $\nu$ [Hz]", fontsize=11)
    ax2.set_ylabel(r"Normalized $\nu L_\nu / (\nu L_\nu)_{10\text{ GHz}}$", fontsize=11)
    ax2.set_title("FR-II Hotspot 1D PDE: Cooling Break, Magnetic Damping & ZA07 Cutoffs", fontsize=10.6)
    ax2.legend(fontsize=7.5, loc="lower left", frameon=True)
    ax2.grid(True, which="both", alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_0p3c_shock_paradox.png"), dpi=160)
    plt.close()

    # --- Figure 3: Microquasar KN-IC / pp / CMB-gg Deconvolution + GRB SSC Masking ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.6))

    # Left panel: V4641 Sgr intrinsic vs CMB+ISRF attenuated leptonic & hadronic spectra + tau_gg
    E = mq["E_grid_TeV"]
    cv = mq["V4641_curves"]
    # Normalize each model at 100 TeV observed peak for shape comparison
    def norm100(arr, obs_ref):
        return arr / max(float(np.interp(100.0, E, obs_ref)), 1e-60)
    ax1.loglog(E, norm100(cv["sed_e1_int"], cv["sed_e1_obs"]), color="#1f77b4", ls="--", lw=1.6,
               label=r"Leptonic KN-IC ($E_{e,\rm cut}=1$ PeV, intrinsic)")
    ax1.loglog(E, norm100(cv["sed_e1_obs"], cv["sed_e1_obs"]), color="#1f77b4", ls="-", lw=2.3,
               label=r"Leptonic KN-IC ($E_{e,\rm cut}=1$ PeV, +CMB/ISRF $\gamma\gamma$)")
    ax1.loglog(E, norm100(cv["sed_p5_int"], cv["sed_p5_obs"]), color="#d62728", ls="--", lw=1.6,
               label=r"Hadronic $pp$ ($E_{p,\rm cut}=5$ PeV, intrinsic)")
    ax1.loglog(E, norm100(cv["sed_p5_obs"], cv["sed_p5_obs"]), color="#d62728", ls="-", lw=2.3,
               label=r"Hadronic $pp$ ($E_{p,\rm cut}=5$ PeV, +CMB/ISRF $\gamma\gamma$)")
    ax1.axvline(800.0, color="black", ls=":", lw=1.4,
                label=rf"LHAASO $E_{{\gamma,\max}} = 800$ TeV ($\tau_{{\gamma\gamma}}={mq['tau_gg_summary']['V4641_800TeV_CMB_only']:.2f}-{mq['tau_gg_summary']['V4641_800TeV_local_ISRF']:.2f}$)")
    ax1.set_xlim(1.0, 3000.0)
    ax1.set_ylim(1e-2, 5.0)
    ax1.set_xlabel(r"Gamma-Ray Energy $E_\gamma$ [TeV]", fontsize=11)
    ax1.set_ylabel(r"Normalized $E_\gamma^2 dN/dE_\gamma$ (at $100$ TeV obs)", fontsize=11)
    ax1.set_title(r"V4641 Sgr ($d=6.2$ kpc): Intrinsic Cutoff vs. KN & CMB $\gamma\gamma$ Absorption", fontsize=11)
    ax1.legend(fontsize=8.0, loc="lower left", frameon=True)
    ax1.grid(True, which="both", alpha=0.25)

    # Right panel: GRB 190114C vs Short GRB (Wu+26 Fig. 5) — PIC vs Bohm Synchrotron + SSC Masking!
    for key, col, lbl_base, scale in [
        ("GRB 190114C", "#d62728", "GRB 190114C ($n=1$ cm$^{-3}$, SSC masks gap)", 1.0),
        ("Short GRB (Wu+26 Fig. 5)", "#1f77b4", "Short GRB Wu+26 Fig. 5 ($n=10^{-3}$ cm$^{-3}$, gap exposed!)", 1e-2),
    ]:
        g = grb_mask[key]
        EeV = g["E_obs_eV"]
        n_ref = float(np.interp(1.0e5, EeV, g["tot_bohm"]))
        ax2.loglog(EeV / 1e9, (g["tot_bohm"] / n_ref) * scale, color=col, ls="--", lw=1.8,
                   label=f"{lbl_base}: Bohm")
        ax2.loglog(EeV / 1e9, (g["tot_pic"] / n_ref) * scale, color=col, ls="-", lw=2.3,
                   label=f"{lbl_base}: PIC small-angle")
    ax2.axvspan(0.1, 10.0, color="gray", alpha=0.14, label="Fermi-LAT cutoff band (0.1–10 GeV)")
    ax2.set_xlim(1e-5, 1e4)
    ax2.set_ylim(1e-6, 10.0)
    ax2.set_xlabel(r"Observer Photon Energy $h\nu_{\rm obs}$ [GeV]", fontsize=11)
    ax2.set_ylabel(r"Normalized $\nu F_\nu$ (offset for clarity)", fontsize=11)
    ax2.set_title("GRB Afterglows: Wu+26 PIC vs. Bohm Cutoff & SSC Masking", fontsize=11)
    ax2.legend(fontsize=7.6, loc="lower left", frameon=True)
    ax2.grid(True, which="both", alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig3_microquasar_grb_deconvolution.png"), dpi=160)
    plt.close()


def main():
    t0 = time.time()
    print("=== PC-004773 Unified Jet Maximum-Energy Pipeline ===")

    print("[1/5] Running Stage 1 benchmarks & Oka+24 Cygnus A 9-decade decomposition...")
    s1_bm = run_stage1_benchmarks()
    oka = s1_bm["B1_oka24_cygnus_a"]

    print("[2/5] Evaluating all 8 physical limits across all 14 jet sites (e^- & p^+)...")
    sites, paradox = run_all_14_sites_unified(n_mc=2000, seed=4773)

    print("[3/5] Running FR-II 1D PDE + 2D ZA07 shock-PDE cross-check, microquasar KN-IC/pp/gg, and GRB SSC masking...")
    hs_deconv, hs_curves = run_hotspot_damping_deconvolution()
    # Direct 2D (x, p) ZA07 Eqs. (1)-(2) verification across alpha_diff = 0, 1/3, 1/2, 1
    # (kappa = 1 and strong magnetic jump kappa = sqrt(11)) + beyond-fiducial convergence check
    za07_2d = {}
    for lbl_z, a_z in [("alpha0_Eindep", 0.0), ("alpha1over3_KolmQLT", 1.0 / 3.0),
                       ("alpha1over2_KraiQLT", 0.5), ("alpha1_Bohm", 1.0)]:
        za07_2d[lbl_z] = solve_za07_2d_shock_pde(a_z, kappa=1.0, nx_u=90, nx_d=120, n_p_lo=100, n_p_hi=360)
    za07_2d["alpha1over3_KolmQLT_kappa_sqrt11"] = solve_za07_2d_shock_pde(
        1.0 / 3.0, kappa=math.sqrt(11.0), nx_u=90, nx_d=120, n_p_lo=100, n_p_hi=360
    )
    za07_2d["alpha1_Bohm_kappa_sqrt11"] = solve_za07_2d_shock_pde(
        1.0, kappa=math.sqrt(11.0), nx_u=90, nx_d=120, n_p_lo=100, n_p_hi=360
    )
    za07_2d["convergence_KolmQLT_beyond"] = solve_za07_2d_shock_pde(
        1.0 / 3.0, kappa=1.0, nx_u=120, nx_d=160, n_p_lo=140, n_p_hi=500
    )
    za07_2d["convergence_Bohm_beyond"] = solve_za07_2d_shock_pde(
        1.0, kappa=1.0, nx_u=120, nx_d=160, n_p_lo=140, n_p_hi=500
    )
    mq_deconv = deconvolve_microquasars()
    grb_mask = {}
    grb_mask_summary = {}
    grb_mask_sari98_summary = {}
    for gname, gcfg in GRB_AFTERGLOWS.items():
        gm = compute_grb_ssc_masking(gname, gcfg, convention="wu26")
        grb_mask[gname] = gm
        grb_mask_summary[gname] = {k: v for k, v in gm.items() if not isinstance(v, np.ndarray)}
        gm_s = compute_grb_ssc_masking(gname, gcfg, convention="sari98")
        grb_mask_sari98_summary[gname] = {k: v for k, v in gm_s.items() if not isinstance(v, np.ndarray)}

    print("[4/5] Running convergence suite (4 main axes + 2D ZA07 grid, each one resolution beyond fiducial)...")
    conv = run_convergence_suite()

    print("[5/5] Generating figures & saving results_summary.json...")
    make_figures(sites, paradox, oka, hs_curves, mq_deconv, grb_mask)

    # Assemble clean JSON-serializable output (strip large arrays)
    mq_json = {k: v for k, v in mq_deconv.items() if k not in ("E_grid_TeV", "tau_gg_V4641_tot", "tau_gg_V4641_path_avg", "tau_gg_V4641_cmb", "tau_gg_SS433_tot", "V4641_curves")}
    results = {
        "runtime_s": time.time() - t0,
        "stage1_benchmarks": s1_bm,
        "convergence": conv,
        "unified_14_sites": sites,
        "0p3c_shock_paradox": paradox,
        "frii_pde_deconvolution": hs_deconv,
        "za07_2d_shock_pde_check": za07_2d,
        "microquasar_deconvolution": mq_json,
        "grb_ssc_masking": grb_mask_summary,
        "grb_ssc_masking_sari98_consistent": grb_mask_sari98_summary,
    }
    out_path = os.path.join(OUT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"\n=== DONE in {time.time() - t0:.2f} s! Saved {out_path} ===")
    print("\n--- Summary: 0.3c-Shock Paradox (SS 433 vs 9 FR-II Hotspots) ---")
    print(f"{'Site':22s} {'Flag':>4s} {'v/c':>5s} {'B[uG]':>6s} {'E_obs':>7s} {'E_Bohm':>8s} {'L_out/rg':>10s} {'D_req/DB':>10s} {'dB(rg)':>8s} {'dB(Lout)K':>10s} {'NRH_drv':>9s}")
    for name, p in paradox.items():
        if name.startswith("_"):
            continue
        flag = "UL" if p.get("nu_c_is_ul", False) else ("LL" if name.startswith("SS 433") else "DET")
        print(f"{name:22s} {flag:>4s} {p['v_sh_c']:5.2f} {p['B_uG']:6.1f} {p['E_obs_TeV']:7.2f} {p['E_bohm_TeV']:8.1f} "
              f"{p['L_out_over_rg']:10.2e} {p['D_req_over_Bohm']:10.2e} {p['dB_B0_at_rg']:8.2e} "
              f"{p['dB_B0_at_Lout_kolm']:10.3f} {p['nrh_drive_param']:9.2e}")

    print("\n--- Summary: GRB Protons (Sironi+13 Eqs. 16 & 20 vs. Unmagnetized PIC Dynamical) & SSC Masking ---")
    for name, g in grb_mask_summary.items():
        sp = sites[name]["proton"]
        print(f"  {name:22s}: Gamma={g['Gamma']:5.1f}, hnu_PIC={g['hnu_pic_GeV']:.3f} GeV, hnu_Bohm={g['hnu_bohm_GeV']:.2f} GeV, "
              f"E_p,sat(1e-9,obs)={sp['L5_sironi13_sat_obs_1e9_TeV']/1e3:.2f} PeV (up {sp['L5_sironi13_sat_up_1e9_TeV']/1e3:.2f} PeV) "
              f"vs E_p,PIC,dyn={sp['L5_pic_dyn_obs_TeV']/1e3:.2f} PeV | E_gap={g['E_gap_SSC_crossover_GeV']:.2f} GeV, "
              f"max_LAT_contrast={g['max_Bohm_to_PIC_contrast_LAT']:.2f}x at {g['E_max_contrast_GeV']:.2f} GeV")


if __name__ == "__main__":
    main()
