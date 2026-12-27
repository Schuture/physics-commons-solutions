"""
Master Reproducible Pipeline for PC-004773:
Physical Processes Limiting Maximum Accelerated Particle Energies Across Astrophysical Jet Classes.

Runs 100% offline & deterministically on 1 CPU core (~30-60 s), producing:
  - submission/PC-004773/results_summary.json
  - submission/PC-004773/fig1_unified_14site_limits.png
  - submission/PC-004773/fig2_0p3c_shock_paradox.png
  - submission/PC-004773/fig3_microquasar_grb_deconvolution.png

Exact command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004773/run_all.py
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
    invert_required_qlt_dB_B0, decompose_oka24_cygnus_a, araudo_Bmax_s_uG
)
from stage2_spectral_deconvolution import (
    solve_hotspot_1d_pde, tau_gg_isotropic_bb, kn_ic_spectrum_bb,
    deconvolve_microquasars, compute_grb_ssc_masking
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def run_all_14_sites_unified(n_mc: int = 2000, seed: int = 4773):
    """
    Evaluate all 8 physical upper-energy limits (electrons AND protons) across all 14 jet sites:
      9 FR-II hotspots + 3 microquasars + 2 long GRBs + 1 fiducial short GRB (= 15 entries total,
      14 astrophysical jet sites + 1 Wu+26 fiducial short GRB).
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
        res["E_e_obs_TeV"] = h["E_e_obs_TeV"]
        res["E_e_obs_68_TeV"] = [float(np.percentile(E_obs_mc, 16)), float(np.percentile(E_obs_mc, 84))]
        res["E_e_bohm_68_TeV"] = [float(np.percentile(E_bohm_mc, 16)), float(np.percentile(E_bohm_mc, 84))]
        res["E_e_qlt_kol_68_TeV"] = [float(np.percentile(E_qlt_mc, 16)), float(np.percentile(E_qlt_mc, 84))]
        res["qlt_kolm_inversion"] = qlt_kol
        res["qlt_krai_inversion"] = qlt_kra
        res["qlt_kolm_dB_Lout_68"] = [float(np.percentile(dB_out_mc, 16)), float(np.percentile(dB_out_mc, 84))]
        res["araudo_Bmax_s_uG"] = araudo_Bmax_s_uG(h["nu_c_Hz"], h["v_sh_c"], 1.0e-4, r_comp=7.0)
        res["active_limit_electron"] = "Large-scale MHD QLT cooling (dB/B0~0.2-0.7) OR quasi-perp NRH confinement"
        res["active_limit_proton"] = "Quasi-perp NRH confinement (~TeV) if perp; else QLT/Hillas escape (0.1-30 EeV)"
        sites_out[name] = res
        paradox_rows[name] = {
            "v_sh_c": h["v_sh_c"], "B_uG": h["B_fid_uG"], "R_pc": h["R_pc"],
            "n_j_cm3": h["n_j_fid_cm3"], "sigma_j": res["sigma_j"], "M_A_up": res["M_A_up"],
            "nrh_drive_param": res["nrh_drive_param"],
            "nrh_drive_Bup_B4": res["nrh_drive_Bup_B4"],
            "sigma_j_Bup_B4": res["sigma_j_Bup_B4"],
            "E_obs_TeV": h["E_e_obs_TeV"], "E_bohm_TeV": res["electron"]["L4_bohm_rad_TeV"],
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
    # Non-circular forward Kolmogorov QLT check on SS 433 at FR-II median outer-scale dB/B0 = 0.375 (and 0.50):
    res_ss_fwd_0375 = compute_all_8_limits_nonrel_shock(
        "SS 433 (Forward QLT dB=0.375)", R_cm=ss["R_pc"] * PC_TO_CM, v_sh_c=ss["v_sh_c"],
        B_G=ss["B_fid_uG"] * 1e-6, n_j_cm3=ss["n_j_fid_cm3"], n_gas_cm3=ss["n_gas_cm3"],
        Q_jet_erg_s=ss["Q_jet_erg_s"], rad_components=rad_ss,
        L_out_frac=0.5, dB_over_B0=0.375, q_turb=5.0 / 3.0,
        age_s=ss["age_yr"] * YR_TO_S, r_comp=4.0, B_up_uG=3.0
    )
    res_ss["forward_qlt_at_FRII_median"] = {
        "dB_Lout_0p375_E_rad_TeV": res_ss_fwd_0375["electron"]["L6_qlt_kolm_rad_TeV"],
        "dB_Lout_0p375_E_tot_TeV": res_ss_fwd_0375["electron"]["L6_qlt_kolm_tot_TeV"],
        "dB_Lout_0p500_E_rad_TeV": res_ss["electron"]["L6_qlt_kolm_rad_TeV"],
        "dB_Lout_0p500_E_tot_TeV": res_ss["electron"]["L6_qlt_kolm_tot_TeV"],
        "t_adv_yr": res_ss["electron"]["t_adv_yr"],
    }
    res_ss["class"] = "Microquasar"
    res_ss["E_e_obs_TeV"] = ss["E_e_obs_TeV"]
    res_ss["E_p_obs_TeV"] = ss["E_p_obs_TeV"]
    res_ss["E_e_bohm_68_TeV"] = [float(np.percentile(E_bohm_ss_mc, 16)), float(np.percentile(E_bohm_ss_mc, 84))]
    res_ss["qlt_kolm_inversion"] = qlt_ss_kol
    res_ss["qlt_krai_inversion"] = qlt_ss_kra
    res_ss["active_limit_electron"] = "Near-Bohm synchrotron cooling (D/D_Bohm <= 45; requires quasi-parallel Bell NRH amplification to dB/B0 >= 1.16)"
    res_ss["active_limit_proton"] = "Age / advective escape & Hillas (~4.3-29 PeV; illuminates 10^5 M_sun central cloud)"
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
    res_v4["active_limit_proton"] = "Hillas / diffusive escape (~8-10 PeV at 3 uG) or jet-cocoon shear (4.3 PeV at 10 uG)"
    sites_out["V4641 Sgr"] = res_v4

    # Cygnus X-3
    cx = MICROQUASARS["Cygnus X-3"]
    rad_cx = [(cx["u_rad_eV_cm3"] * EV_TO_ERG, cx["T_star_K"])]
    res_cx = compute_all_8_limits_nonrel_shock(
        "Cygnus X-3", R_cm=cx["R_cm_exact"], v_sh_c=cx["v_sh_c"],
        B_G=cx["B_fid_G"], n_j_cm3=cx["n_j_fid_cm3"], n_gas_cm3=cx["n_gas_cm3"],
        Q_jet_erg_s=cx["Q_jet_erg_s"], rad_components=rad_cx,
        L_out_frac=0.5, dB_over_B0=0.5, q_turb=5.0 / 3.0, r_comp=4.0, B_up_uG=cx["B_fid_uG"] / 4.0
    )
    res_cx["class"] = "Microquasar"
    res_cx["E_e_obs_TeV"] = cx["E_e_obs_TeV"]
    res_cx["E_p_obs_TeV"] = cx["E_p_obs_TeV"]
    res_cx["active_limit_electron"] = "Severe synchrotron + WR-star IC cooling (GeV cutoff; ~20 GeV Bohm burnoff)"
    res_cx["active_limit_proton"] = "Photopion (p-gamma on WR star) + pp + escape (~30-90 PeV, below ~300 PeV Hillas)"
    sites_out["Cygnus X-3"] = res_cx

    # 3. Relativistic GRB Afterglows (GRB 190114C, GRB 130427A, Fiducial Short GRB)
    # Primary: self-consistent Wu+26 Eq. (5) B'^2 = 8 pi eps_B Gamma^2 n0 m_p c^2;
    # Sensitivity bracket: self-consistent Sari+98 B'^2 = 32 pi eps_B Gamma^2 n0 m_p c^2 (4x Eq. 3 rate).
    for name, cfg in GRB_AFTERGLOWS.items():
        res_g = compute_all_8_limits_grb(name, cfg, use_late=False, convention="wu26")
        res_g["sari98_consistent"] = compute_all_8_limits_grb(name, cfg, use_late=False, convention="sari98")
        res_g["class"] = "GRB afterglow"
        res_g["active_limit_electron"] = "PIC small-angle cavity radiative cooling (~30-208x below Bohm h nu_max; SSC-masked in long GRBs)"
        res_g["active_limit_proton"] = "PIC small-angle cavity dynamical time (375-762x below Hillas, B'-convention invariant!)"
        sites_out[name] = res_g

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
    #    from cutoff -> exact Delta_alpha = 0.5000!) AND finite-cutoff Cygnus A NW (gamma_max=1.28e6)
    for n in [150, 300, 500, 800]:
        r_ci = solve_hotspot_1d_pde(B0_uG=150.0, L_hs_pc=522.0, v_d_c=1.0/12.0, p=2.44,
                                    gamma_max=1.0e8, alpha_B=0.0, nz=n, ng=n)
        r_cut = solve_hotspot_1d_pde(B0_uG=150.0, L_hs_pc=522.0, v_d_c=1.0/12.0, p=2.44,
                                     gamma_max=1.28e6, alpha_B=0.0, nz=n, ng=n)
        conv["pde_grid"].append({
            "nz": n, "ng": n,
            "kardashev_delta_alpha_pde": r_ci["delta_alpha_pde"],
            "kardashev_delta_alpha_ana": r_ci["delta_alpha_ana"],
            "cyga_nu_c_app_pde_Hz": r_cut["nu_c_app_pde_Hz"],
            "cyga_nu_c_app_ana_Hz": r_cut["nu_c_app_ana_Hz"],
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
    Systematic 1D PDE deconvolution for Cygnus A NW (B0=150 uG, L_hs=522 pc, v_d=c/12, p=2.44):
      Tests (a) uniform B (alpha_B=0, beta_cut=1 & beta_cut=2),
            (b) moderate post-shock damping (z_d = 30 pc, alpha_B=1),
            (c) rapid post-shock damping (z_d = 2 pc, alpha_B=1, analogous to 4C 74.26 Araudo+15!),
            (d) steep damping (z_d = 5 pc, alpha_B=1.5),
            (e) ultra-high gamma_max = 1e8 (testing whether cooling/damping alone can mimic a 5e14 Hz cutoff!).
    """
    cases = {
        "uniform_beta1": dict(z_damp_pc=1e9, alpha_B=0.0, beta_cut=1.0, gamma_max=1.28e6),
        "uniform_beta2_QLT": dict(z_damp_pc=1e9, alpha_B=0.0, beta_cut=2.0, gamma_max=1.28e6),
        "moderate_damp_30pc": dict(z_damp_pc=30.0, alpha_B=1.0, beta_cut=1.0, gamma_max=1.28e6),
        "rapid_damp_2pc_beta1": dict(z_damp_pc=2.0, alpha_B=1.0, beta_cut=1.0, gamma_max=1.28e6),
        "rapid_damp_2pc_beta2": dict(z_damp_pc=2.0, alpha_B=1.0, beta_cut=2.0, gamma_max=1.28e6),
        "no_intrinsic_cut_damp2pc": dict(z_damp_pc=2.0, alpha_B=1.0, beta_cut=1.0, gamma_max=1.0e8),
    }
    out = {}
    curves = {}
    for k, kw in cases.items():
        r = solve_hotspot_1d_pde(B0_uG=150.0, L_hs_pc=522.0, v_d_c=1.0 / 12.0, p=2.44,
                                 nz=500, ng=500, **kw)
        out[k] = {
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

    # Select representative sites spanning all 3 classes cleanly on y-axis
    ordered_sites = [
        "Cyg A NW", "3C 105S", "3C 195S", "3C 227E", "3C 403W", "3C 445S",
        "SS 433 (Outer Shocks)", "V4641 Sgr", "Cygnus X-3",
        "GRB 190114C", "GRB 130427A", "Short GRB (Fiducial)"
    ]
    y = np.arange(len(ordered_sites))
    for i, name in enumerate(ordered_sites):
        s = sites[name]
        if s["class"] == "GRB afterglow":
            e_hillas = s["L1_L2_hillas_obs_TeV"]
            e_bohm = s["electron"]["L4_bohm_rad_obs_TeV"]
            e_micro = s["electron"]["L5_pic_rad_obs_TeV"]
            e_obs = e_micro
            p_lim = s["proton"]["L5_pic_dyn_obs_TeV"]
        else:
            e_hillas = s["L2_hillas_TeV"]
            e_bohm = s["electron"]["L4_bohm_rad_TeV"]
            e_micro = s["electron"]["L6_qlt_kolm_tot_TeV"]
            e_obs = s["E_e_obs_TeV"]
            p_lim = min(s["L2_hillas_TeV"], s["proton"]["L4_bohm_tot_TeV"])
        ax1.scatter([e_hillas], [i], color="#7f7f7f", marker="s", s=55, alpha=0.85,
                    label="Hillas bound $E_{\\rm Hillas}$" if i == 0 else "")
        ax1.scatter([e_bohm], [i], color="#1f77b4", marker="^", s=70,
                    label="Bohm radiative burnoff $E_{e,\\rm Bohm}$" if i == 0 else "")
        ax1.scatter([e_micro], [i], color="#ff7f0e", marker="D", s=65,
                    label="Microphysical limit (QLT / PIC small-angle)" if i == 0 else "")
        ax1.scatter([e_obs], [i], color="#d62728", marker="*", s=130, zorder=7,
                    label="Observed / inferred $E_{e,\\max}$" if i == 0 else "")
        ax1.scatter([p_lim], [i], color="#2ca02c", marker="o", facecolors="none", lw=2.0, s=75,
                    label="Active proton ceiling $E_{p,\\max}$" if i == 0 else "")

    ax1.axhline(5.5, color="black", ls=":", lw=1.0, alpha=0.6)
    ax1.axhline(8.5, color="black", ls=":", lw=1.0, alpha=0.6)
    ax1.set_xscale("log")
    ax1.set_xlim(5e-3, 5e8)
    ax1.set_yticks(y)
    ax1.set_yticklabels(ordered_sites, fontsize=9.5)
    ax1.set_xlabel("Particle Energy [TeV]", fontsize=11)
    ax1.set_title("Unified Active Upper-Energy Hierarchy Across 3 Jet Classes", fontsize=11.5)
    ax1.legend(fontsize=8.0, loc="lower right", frameon=True)
    ax1.grid(True, which="both", alpha=0.25, axis="x")

    # Right panel: Oka+24 Cygnus A 9-decade shortfall exact decomposition waterfall
    stages = [
        "Oka+24 Hillas\n(30.2 EeV)",
        "Bohm Sync Wall\n(640 TeV)",
        "Actual IR-Opt Cutoff\n(0.83 TeV)",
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
    for idx, (v, st) in enumerate(zip(vals_log, stages)):
        ax2.text(idx, v + 0.2, f"$10^{{{v:.2f}}}$ TeV", ha="center", va="bottom", fontsize=9.0, fontweight="bold")
    # Annotate exact decade drops between consecutive bars
    drops = [
        (0.5, 0.5 * (vals_log[0] + vals_log[1]), f"$-{oka['decades_1_bohm_radiative_wall']:.2f}$ dec\n(Bohm sync)"),
        (1.5, 0.5 * (vals_log[1] + vals_log[2]), f"$-{oka['decades_2_microphysics_scattering_obliquity']:.2f}$ dec\n(Microphysics)"),
        (2.5, vals_log[2] - 0.15, f"$-{oka['decades_3_break_vs_cutoff_misid']:.2f}$ dec\n(Break mis-ID)"),
    ]
    for xp, yp, txt in drops:
        ax2.annotate(txt, xy=(xp, yp), ha="center", va="center", fontsize=8.5,
                     bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="gray", alpha=0.92))
    ax2.set_xticks(np.arange(len(stages)))
    ax2.set_xticklabels(stages, fontsize=8.8)
    ax2.set_ylim(-2.0, 9.0)
    ax2.set_ylabel(r"$\log_{10}(E_e / \mathrm{TeV})$", fontsize=11)
    ax2.set_title("Exact Decomposition of Oka+24 9.00-Decade Cygnus A Shortfall", fontsize=11)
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

    for name, pr in paradox.items():
        if name == "SS 433 (Outer Shocks)":
            ax1.scatter([pr["L_out_over_rg"]], [pr["D_req_over_Bohm"]], color="#1f77b4",
                        marker="*", s=220, zorder=8, edgecolor="black", label="SS 433 ($v_{\\rm sh}=0.26c$, Bell NRH active)")
            ax1.annotate("SS 433\n($E_e>200$ TeV)", (pr["L_out_over_rg"], pr["D_req_over_Bohm"]),
                         xytext=(15, 18), textcoords="offset points", fontsize=9.0, fontweight="bold", color="#1f77b4")
        elif name == "Cyg A NW":
            ax1.scatter([pr["L_out_over_rg"]], [pr["D_req_over_Bohm"]], color="#d62728",
                        marker="D", s=110, zorder=8, edgecolor="black", label="Cygnus A NW ($v_{\\rm sh}=0.33c$)")
            ax1.annotate("Cyg A NW", (pr["L_out_over_rg"], pr["D_req_over_Bohm"]),
                         xytext=(-52, -16), textcoords="offset points", fontsize=8.8, fontweight="bold", color="#d62728")
        else:
            ax1.scatter([pr["L_out_over_rg"]], [pr["D_req_over_Bohm"]], color="#d62728",
                        marker="o", s=65, alpha=0.82, zorder=7,
                        label="8 Mack+09 FR-II hotspots ($v_{\\rm sh}=0.33c$)" if name == "3C 105S" else "")
    ax1.set_xlim(1e2, 2e9)
    ax1.set_ylim(0.5, 1e9)
    ax1.set_xlabel(r"Turbulence Scale Separation $L_{\rm out} / r_g(E_{e,\max})$", fontsize=11)
    ax1.set_ylabel(r"Required Scattering Ratio $D_{\rm req} / D_{\rm Bohm}$", fontsize=11)
    ax1.set_title(r"Resolution of the $0.3c$-Shock Paradox: SS 433 vs. 9 FR-II Hotspots", fontsize=11)
    ax1.legend(fontsize=7.8, loc="upper left", frameon=True)
    ax1.grid(True, which="both", alpha=0.25)

    # Right panel: FR-II 1D Advection-Cooling + Magnetic-Damping PDE spectra (normalized at 10 GHz)
    plot_hs = [
        ("uniform_beta1", "#1f77b4", "-", r"Uniform $B$ ($\alpha_B=0, \beta_{\rm cut}=1$): $\Delta\alpha=0.50$ break"),
        ("uniform_beta2_QLT", "#1f77b4", "--", r"Uniform $B$ ($\alpha_B=0, \beta_{\rm cut}=2$, QLT cooling)"),
        ("moderate_damp_30pc", "#ff7f0e", "-", r"Moderate damping ($z_d=30$ pc, $\alpha_B=1$)"),
        ("rapid_damp_2pc_beta1", "#2ca02c", "-", r"Rapid damping ($z_d=2$ pc, $\beta_{\rm cut}=1$): break erased!"),
        ("no_intrinsic_cut_damp2pc", "#d62728", ":", r"No intrinsic cutoff ($\gamma_{\max}=10^8$, $z_d=2$ pc)"),
    ]
    for key, col, ls, lbl in plot_hs:
        c = hs_curves[key]
        nu = c["nu_grid"]
        nuLnu = nu * c["Lnu_pde"]
        norm10 = float(np.interp(1.0e10, nu, nuLnu))
        ax2.loglog(nu, nuLnu / norm10, color=col, ls=ls, lw=2.1, label=lbl)
    ax2.axvline(5.0e14, color="black", ls="--", lw=1.3, label=r"Cygnus A observed $\nu_c \leq 5\times 10^{14}$ Hz")
    ax2.set_xlim(1e9, 1e16)
    ax2.set_ylim(1e-3, 1e3)
    ax2.set_xlabel(r"Frequency $\nu$ [Hz]", fontsize=11)
    ax2.set_ylabel(r"Normalized $\nu L_\nu / (\nu L_\nu)_{10\text{ GHz}}$", fontsize=11)
    ax2.set_title("FR-II Hotspot 1D PDE: Cooling Break vs. Magnetic Damping vs. Cutoff", fontsize=11)
    ax2.legend(fontsize=7.8, loc="lower left", frameon=True)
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

    # Right panel: GRB 190114C vs Short GRB — PIC vs Bohm Synchrotron + SSC Masking!
    for key, col, lbl_base, scale in [
        ("GRB 190114C", "#d62728", "GRB 190114C ($n=1$ cm$^{-3}$, SSC masks gap)", 1.0),
        ("Short GRB (Fiducial)", "#1f77b4", "Short GRB ($n=10^{-3}$ cm$^{-3}$, gap exposed!)", 1e-2),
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

    print("[3/5] Running FR-II 1D PDE cooling/damping deconvolution, microquasar KN-IC/pp/gg, and GRB SSC masking...")
    hs_deconv, hs_curves = run_hotspot_damping_deconvolution()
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

    print("[4/5] Running 4-axis convergence suite (including one resolution beyond fiducial)...")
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
        "microquasar_deconvolution": mq_json,
        "grb_ssc_masking": grb_mask_summary,
        "grb_ssc_masking_sari98_consistent": grb_mask_sari98_summary,
    }
    out_path = os.path.join(OUT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"\n=== DONE in {time.time() - t0:.2f} s! Saved {out_path} ===")
    print("\n--- Summary: 0.3c-Shock Paradox (SS 433 vs 9 FR-II Hotspots) ---")
    print(f"{'Site':22s} {'v/c':>5s} {'B[uG]':>6s} {'E_obs':>7s} {'E_Bohm':>8s} {'L_out/rg':>10s} {'D_req/DB':>10s} {'dB(rg)':>8s} {'dB(Lout)K':>10s} {'NRH_drv':>9s}")
    for name, p in paradox.items():
        print(f"{name:22s} {p['v_sh_c']:5.2f} {p['B_uG']:6.1f} {p['E_obs_TeV']:7.2f} {p['E_bohm_TeV']:8.1f} "
              f"{p['L_out_over_rg']:10.2e} {p['D_req_over_Bohm']:10.2e} {p['dB_B0_at_rg']:8.2e} "
              f"{p['dB_B0_at_Lout_kolm']:10.3f} {p['nrh_drive_param']:9.2e}")

    print("\n--- Summary: GRB SSC Masking ---")
    for name, g in grb_mask_summary.items():
        print(f"  {name:22s}: Gamma={g['Gamma']:5.1f}, hnu_PIC={g['hnu_pic_GeV']:.3f} GeV, hnu_Bohm={g['hnu_bohm_GeV']:.2f} GeV, "
              f"E_gap={g['E_gap_SSC_crossover_GeV']:.2f} GeV, max_LAT_contrast={g['max_Bohm_to_PIC_contrast_LAT']:.2f}x at {g['E_max_contrast_GeV']:.2f} GeV")


if __name__ == "__main__":
    main()
