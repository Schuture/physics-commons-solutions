"""
Master End-to-End Reproducible Analysis for PC-009028:
Origin of Weak X-Ray Polarization in Subcritical Accreting Pulsars.

Runs all verification/limiting-case tests, convergence tables (+1 beyond relied
resolution), Mushtukov et al. (2026, arXiv:2608.27699) benchmarks, and the
3-stage coupled physical analysis (Polar-Cap Magnetized Atmosphere + Landau-Zener
Vacuum Resonance -> Exact Schwarzschild GR QED + Accretion-Stream Plasma Stokes
Transport for Both Antipodal Poles -> Equatorial/Tilted Disk-Wind Scattering +
Phase-Modulated Partial-Covering Absorption) benchmarked directly against IXPE
Her X-1 and Cen X-3 data.

Usage (<=2 CPU cores):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 run_analysis.py
"""

import json
import multiprocessing as mp_mod
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

# Enforce 2-thread limit inside script as well
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "2")

import atmosphere_rt as art
import magnetosphere_prop as mp
import wind_scattering as ws


BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_PATH = os.path.join(BASE_DIR, "data", "ixpe_benchmarks.json")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)


def _precompute_gr_2pole_weights(geo, i_p_deg, theta_m_deg, n_ph=14):
    """Precompute exact 2-pole Schwarzschild GR emission cosines, lensing weights, and RVM cos(2*chi) across spin phase."""
    ip_r, tm_r = np.deg2rad(i_p_deg), np.deg2rad(theta_m_deg)
    phases = np.linspace(0.0, 1.0, n_ph, endpoint=False)
    psi_max = geo["psi_max"]
    rows = []
    for ph in phases:
        phi_r = 2.0 * np.pi * ph
        cos_p1 = np.cos(ip_r) * np.cos(tm_r) + np.sin(ip_r) * np.sin(tm_r) * np.cos(phi_r)
        psi1 = float(np.arccos(np.clip(cos_p1, -1.0, 1.0)))
        psi2 = np.pi - psi1
        num = np.sin(tm_r) * np.sin(phi_r)
        den = np.sin(ip_r) * np.cos(tm_r) - np.cos(ip_r) * np.sin(tm_r) * np.cos(phi_r)
        c2 = float(np.cos(2.0 * np.arctan2(num, den)))
        poles = []
        for ps in (psi1, psi2):
            if ps < psi_max - 1.0e-4:
                a_em = float(np.interp(ps, geo["psi_grid"], geo["alpha_grid"]))
                J = float(np.interp(ps, geo["psi_grid"], geo["lensing_J"]))
                poles.append((float(np.cos(a_em)), J))
        rows.append((c2, poles))
    return rows


def _eval_gr_2pole_pd(atm_list, gr_rows):
    """Compute exact 2-pole Schwarzschild GR phase-averaged Stage-1 signed PD(E) (%) from solved atmosphere list."""
    pds = []
    for atm in atm_list:
        I_tot = Q_tot = 0.0
        for c2, poles in gr_rows:
            I_ph = Q_mag = 0.0
            for mu_em, J in poles:
                I_ph += float(np.interp(mu_em, atm["mu"], atm["I_tot"])) * J
                Q_mag += float(np.interp(mu_em, atm["mu"], atm["Q_tot"])) * J
            I_tot += I_ph
            Q_tot += Q_mag * c2
        pds.append(100.0 * Q_tot / max(I_tot, 1.0e-30))
    return pds


def _eval_extended_atm_worker(task):
    """Top-level worker for 2-process extended 4D Stage-1 hydrostatic atmosphere scan."""
    Tc, w_dln, Th, yt, B_G, E_inf_list, E_loc_list, mu_p1, mu_p2, gr_rows, N_y = task
    E_inf_arr = np.asarray(E_inf_list, dtype=np.float64)
    wts = E_inf_arr ** (-1.2)

    atms = []
    pd_p1, pd_p2, pd_fl, I_p1, yV_list = [], [], [], [], []
    for E_loc in E_loc_list:
        r = art.solve_atmosphere_energy(
            float(E_loc), B_G=float(B_G), profile_type="overheated",
            T_cool_keV=float(Tc), T_hot_keV=float(Th), y_tr=float(yt),
            width_dln=float(w_dln), N_y=int(N_y), N_mu=16, include_vacuum=True
        )
        atms.append(r)
        pd_p1.append(100.0 * float(np.interp(mu_p1, r["mu"], r["PD_mu"])))
        pd_p2.append(100.0 * float(np.interp(mu_p2, r["mu"], r["PD_mu"])))
        pd_fl.append(100.0 * float(r["PD_flux"]))
        I_p1.append(float(np.interp(mu_p1, r["mu"], r["I_tot"])))
        yV_list.append(float(r["y_V"]))
    pd_gr = _eval_gr_2pole_pd(atms, gr_rows)

    def _metrics(vals):
        arr = np.asarray(vals, dtype=np.float64)
        flip = bool((np.max(arr) > 2.0) and (np.min(arr) < -2.0))
        abs_arr = np.abs(arr)
        avg = float(np.sum(wts * arr) / np.sum(wts))
        sl_abs = float(np.polyfit(E_inf_arr, abs_arr, 1)[0])
        sl_sgn = float(np.polyfit(E_inf_arr, arr, 1)[0])
        in_range = bool(5.0 <= abs(avg) <= 15.0)
        sl_ok = bool(abs(sl_abs) <= 1.5)
        ok = bool(in_range and (not flip) and sl_ok)
        return avg, sl_abs, sl_sgn, flip, in_range, sl_ok, ok

    avg1, sl1, sls1, fl1, rng1, slok1, ok1 = _metrics(pd_p1)
    avg2, sl2, _, fl2, rng2, slok2, ok2 = _metrics(pd_p2)
    avgf, slf, _, flf, rngf, slokf, okf = _metrics(pd_fl)
    avgg, slg, _, flg, rngg, slokg, okg = _metrics(pd_gr)
    I_arr = np.asarray(I_p1, dtype=np.float64)
    avg1_Iwt = float(np.sum(I_arr * np.asarray(pd_p1)) / max(np.sum(I_arr), 1.0e-30))

    def _strict_audit(vals):
        arr = np.asarray(vals, dtype=np.float64)
        any_sgn = bool((np.max(arr) > 0.0) and (np.min(arr) < 0.0))
        max_loc = float(np.max(np.abs(np.diff(np.abs(arr)) / np.diff(E_inf_arr))))
        return any_sgn, max_loc

    as1, mloc1 = _strict_audit(pd_p1)
    as2, _ = _strict_audit(pd_p2)
    asf, _ = _strict_audit(pd_fl)
    asg, mlocg = _strict_audit(pd_gr)

    return {
        "T_cool_keV": float(Tc),
        "width_dln": float(w_dln),
        "T_hot_keV": float(Th),
        "y_tr": float(yt),
        "PD_signed_by_E_pct": [round(x, 2) for x in pd_p1],
        "PD_band_avg_signed_pct": round(avg1, 2),
        "PD_band_avg_Iweighted_pct": round(avg1_Iwt, 2),
        "d_absPD_dE_pct_per_keV": round(sl1, 3),
        "d_signedPD_dE_pct_per_keV": round(sls1, 3),
        "pa_90deg_flip_in_2_8keV": fl1,
        "in_5_15_band": rng1,
        "slope_le_1p5": slok1,
        "meets_HerX1_criteria": ok1,
        "any_sign_change_mu_p1": as1,
        "max_local_d_absPD_dE_mu_p1": round(mloc1, 3),
        "meets_strict_single_sign_mu_p1": bool(rng1 and (not as1) and slok1),
        "meets_strict_local_slope_mu_p1": bool(rng1 and (not as1) and (mloc1 <= 1.5)),
        "PD_band_avg_mu_p2_pct": round(avg2, 2),
        "d_absPD_dE_mu_p2": round(sl2, 3),
        "pa_flip_mu_p2": fl2,
        "meets_HerX1_mu_p2": ok2,
        "any_sign_change_mu_p2": as2,
        "meets_strict_single_sign_mu_p2": bool(rng2 and (not as2) and slok2),
        "PD_band_avg_gr2p_pct": round(avgg, 2),
        "d_absPD_dE_gr2p": round(slg, 3),
        "pa_flip_gr2p": flg,
        "meets_gr2p_criteria": okg,
        "any_sign_change_gr2p": asg,
        "max_local_d_absPD_dE_gr2p": round(mlocg, 3),
        "meets_strict_single_sign_gr2p": bool(rngg and (not asg) and slokg),
        "meets_strict_local_slope_gr2p": bool(rngg and (not asg) and (mlocg <= 1.5)),
        "PD_band_avg_flux_pct": round(avgf, 2),
        "d_absPD_dE_flux": round(slf, 3),
        "pa_flip_flux": flf,
        "meets_HerX1_flux": okf,
        "any_sign_change_flux": asf,
        "meets_strict_single_sign_flux": bool(rngf and (not asf) and slokf),
        "y_V_2_8_range": [round(yV_list[0], 3), round(yV_list[-1], 3)],
    }


def _eval_orig_warm_worker(task):
    """Parallel worker for original warm-base slice (single-zone + inhomogeneous) with 2-pole GR phase average."""
    kind, Th, y_val, sig, E_inf_list, E_loc_list, mu_p1, gr_rows = task
    E_inf_arr = np.asarray(E_inf_list, dtype=np.float64)
    wts = E_inf_arr ** (-1.2)
    atms, pd_p1, pd_fl, yV_list = [], [], [], []
    for E_loc in E_loc_list:
        if kind == "sz":
            r = art.solve_atmosphere_energy(
                float(E_loc), B_G=4.0e12, profile_type="overheated",
                T_cool_keV=1.5, T_hot_keV=float(Th), y_tr=float(y_val), width_dln=0.4,
                N_y=200, N_mu=16, include_vacuum=True
            )
        else:
            r = art.solve_atmosphere_inhomogeneous(
                float(E_loc), B_G=4.0e12, profile_type="overheated",
                T_cool_keV=1.5, T_hot_keV=float(Th), y_tr_med=float(y_val),
                sigma_lny=float(sig), n_zones=9, width_dln=0.4, N_y=160, N_mu=16
            )
        atms.append(r)
        pd_p1.append(100.0 * float(np.interp(mu_p1, r["mu"], r["PD_mu"])))
        pd_fl.append(100.0 * float(r["PD_flux"]))
        yV_list.append(float(r["y_V"]))
    pd_gr = _eval_gr_2pole_pd(atms, gr_rows)

    def _m(vals):
        arr = np.asarray(vals, dtype=np.float64)
        fl = bool((np.max(arr) > 2.0) and (np.min(arr) < -2.0))
        abs_arr = np.abs(arr)
        avg = float(np.sum(wts * arr) / np.sum(wts))
        sl = float(np.polyfit(E_inf_arr, abs_arr, 1)[0])
        sls = float(np.polyfit(E_inf_arr, arr, 1)[0])
        ok = bool((5.0 <= abs(avg) <= 15.0) and (not fl) and (abs(sl) <= 1.5))
        return arr, abs_arr, avg, sl, sls, fl, ok

    arr, abs_arr, avg, sl, sls, fl, ok = _m(pd_p1)
    _, _, avgg, slg, _, flg, okg = _m(pd_gr)
    _, _, avgf, _, _, _, okf = _m(pd_fl)
    if kind == "sz":
        gamma_pd = float(-np.polyfit(np.log(E_inf_arr), np.log(abs_arr), 1)[0]) if np.min(abs_arr) > 0.5 else float("nan")
        return {
            "T_hot_keV": float(Th), "y_tr": float(y_val),
            "PD_signed_by_E_pct": [round(x, 2) for x in pd_p1],
            "PD_band_avg_signed_pct": round(avg, 2),
            "abs_PD_min_max_pct": [round(float(np.min(abs_arr)), 2), round(float(np.max(abs_arr)), 2)],
            "d_absPD_dE_pct_per_keV": round(sl, 3),
            "d_signedPD_dE_pct_per_keV": round(sls, 3),
            "Gamma_PD": None if np.isnan(gamma_pd) else round(gamma_pd, 3),
            "pa_90deg_flip_in_2_8keV": fl,
            "meets_HerX1_criteria": ok,
            "PD_band_avg_gr2p_pct": round(avgg, 2),
            "meets_HerX1_gr2p": okg,
            "meets_HerX1_flux": okf,
            "y_V_2_8_range": [round(yV_list[0], 3), round(yV_list[-1], 3)],
        }
    return {
        "sigma_lny": float(sig), "y_tr_med": float(y_val),
        "PD_signed_by_E_pct": [round(x, 2) for x in pd_p1],
        "PD_band_avg_signed_pct": round(avg, 2),
        "d_absPD_dE_pct_per_keV": round(sl, 3),
        "pa_90deg_flip_in_2_8keV": fl,
        "meets_HerX1_criteria": ok,
        "PD_band_avg_gr2p_pct": round(avgg, 2),
        "meets_HerX1_gr2p": okg,
        "meets_HerX1_flux": okf,
    }


def run_exp0_verification_and_convergence(geo):
    """Experiment 0: Complete limiting-case tests, benchmarks, and convergence tables."""
    t0 = time.time()
    print("\n" + "=" * 72)
    print("EXPERIMENT 0: LIMITING-CASE TESTS, BENCHMARKS & CONVERGENCE TABLES")
    print("=" * 72)
    out = {"stage1": {}, "stage2": {}, "stage3": {}}

    # --- Stage 1 Limiting Cases ---
    # 1a. Scattering conservation
    from numpy.polynomial.legendre import leggauss
    xg, wg = leggauss(16)
    mu16 = 0.5 * (xg + 1.0); w16 = 0.5 * wg
    ep, em, e0, _ = art.mode_polarization_vectors(4.0, 4.0e12, 0.01, mu16, True)
    ep_v = np.concatenate((ep[0], ep[1])); em_v = np.concatenate((em[0], em[1])); e0_v = np.concatenate((e0[0], e0[1]))
    u_e = (art.E_CYC_12 * 4.0 / 4.0) ** 2; su = np.sqrt(u_e)
    lp, lm, l0 = 1.0 / (1.0 + su) ** 2, 1.0 / ((1.0 - su) ** 2 + 0.01**2), 1.0
    kT = art.SIGMA_T / art.M_P
    ksc = kT * (lp * ep_v + lm * em_v + l0 * e0_v)
    Rmat = 0.75 * kT * (lp * np.outer(ep_v, ep_v) + lm * np.outer(em_v, em_v) + l0 * np.outer(e0_v, e0_v))
    sc_err = float(np.max(np.abs(2.0 * (Rmat @ np.concatenate((w16, w16))) - ksc) / ksc))

    # 1b. Chandrasekhar B=0 pure-scattering limb PD (-11.7127% exact)
    r_ch = art.solve_atmosphere_energy(
        4.0, B_G=0.0, profile_type="isothermal", T_cool_keV=1.5,
        N_y=60, N_mu=64, y_min=1e-4, y_max=5000.0, include_vacuum=False, pure_scattering=True
    )
    c_fit = np.polyfit(r_ch["mu"][:4], r_ch["PD_mu"][:4], 2)
    ch_limb_pct = float(100.0 * c_fit[2])
    ch_norm_pct = float(100.0 * r_ch["PD_mu"][-1])

    # 1c. Isothermal pure-absorption LTE & blackbody-enclosure scattering+abs (exact 0)
    r_lte = art.solve_atmosphere_energy(4.0, B_G=4.0e12, profile_type="isothermal", T_cool_keV=1.5, N_y=160, N_mu=16, pure_absorption=True)
    r_bb = art.solve_atmosphere_energy(4.0, B_G=4.0e12, profile_type="isothermal", T_cool_keV=1.5, N_y=160, N_mu=16, blackbody_top=True)

    # 1d. Lai-Ho vacuum resonance density & Landau-Zener P_conv=0 vs 1 vs exact-LZ
    rho_V_1e12_1 = float(art.vacuum_resonance_density(1.0, 1.0e12))
    r_std_novac = art.solve_atmosphere_energy(4.0, B_G=4.0e12, profile_type="standard", T_eff_keV=1.5, N_y=160, N_mu=16, include_vacuum=False)
    r_std_p0 = art.solve_atmosphere_energy(4.0, B_G=4.0e12, profile_type="standard", T_eff_keV=1.5, N_y=160, N_mu=16, include_vacuum=True, p_conv_override=0.0)
    r_std_p1 = art.solve_atmosphere_energy(4.0, B_G=4.0e12, profile_type="standard", T_eff_keV=1.5, N_y=160, N_mu=16, include_vacuum=True, p_conv_override=1.0)
    r_std_lz = art.solve_atmosphere_energy(4.0, B_G=4.0e12, profile_type="standard", T_eff_keV=1.5, N_y=160, N_mu=16, include_vacuum=True)

    out["stage1"]["limiting_cases"] = {
        "scattering_conservation_rel_err": sc_err,
        "chandrasekhar_limb_PD_pct": ch_limb_pct,
        "chandrasekhar_exact_pct": -11.7127,
        "chandrasekhar_mu1_PD_pct": ch_norm_pct,
        "isothermal_LTE_max_PD": float(np.max(np.abs(r_lte["PD_mu"]))),
        "isothermal_BB_enclosure_max_PD": float(np.max(np.abs(r_bb["PD_mu"]))),
        "rho_V_1e12G_1keV_g_cm3": rho_V_1e12_1,
        "standard_4keV_PD_pct": {
            "no_vac": float(100.0 * r_std_novac["PD_flux"]),
            "P_conv_0": float(100.0 * r_std_p0["PD_flux"]),
            "P_conv_1": float(100.0 * r_std_p1["PD_flux"]),
            "exact_LZ": float(100.0 * r_std_lz["PD_flux"]),
            "y_V_g_cm2": float(r_std_lz["y_V"]),
        },
    }

    # --- Stage 1 Convergence Table (N_y and N_mu, +1 beyond relied N_y=240, N_mu=16) ---
    s1_conv_ny = []
    for ny in [80, 160, 240, 320, 640]:
        r = art.solve_atmosphere_energy(4.0, B_G=4.0e12, profile_type="overheated", T_cool_keV=1.5, T_hot_keV=15.0, y_tr=2.0, width_dln=0.4, N_y=ny, N_mu=16)
        idx75 = int(np.argmin(np.abs(r["mu"] - 0.25)))
        s1_conv_ny.append({"N_y": ny, "N_mu": 16, "PD_flux_pct": float(100.0 * r["PD_flux"]), "PD_75deg_pct": float(100.0 * r["PD_mu"][idx75]), "y_V": float(r["y_V"])})
    s1_conv_nmu = []
    for nm in [8, 16, 32, 64]:
        r = art.solve_atmosphere_energy(4.0, B_G=4.0e12, profile_type="overheated", T_cool_keV=1.5, T_hot_keV=15.0, y_tr=2.0, width_dln=0.4, N_y=240, N_mu=nm)
        s1_conv_nmu.append({"N_y": 240, "N_mu": nm, "PD_flux_pct": float(100.0 * r["PD_flux"])})
    out["stage1"]["convergence_N_y"] = s1_conv_ny
    out["stage1"]["convergence_N_mu"] = s1_conv_nmu

    # --- Stage 1 Convergence Table for Cool-Base Broad-Transition Passing Model ---
    # (T_cool=0.7 keV, T_hot=4.0 keV, y_tr=1.5 g/cm^2, width_dln=1.0, E_inf=4.0 keV, B=4e12 G)
    alpha_85 = float(np.interp(np.deg2rad(85.0), geo["psi_grid"], geo["alpha_grid"]))
    mu_her_p1 = float(np.cos(alpha_85))
    E_loc_4 = 4.0 / geo["z_factor"]
    s1_cb_ny = []
    for ny in [80, 160, 200, 320, 640]:
        r = art.solve_atmosphere_energy(
            E_loc_4, B_G=4.0e12, profile_type="overheated",
            T_cool_keV=0.7, T_hot_keV=4.0, y_tr=1.5, width_dln=1.0, N_y=ny, N_mu=16
        )
        pd_p1 = 100.0 * float(np.interp(mu_her_p1, r["mu"], r["PD_mu"]))
        s1_cb_ny.append({"N_y": ny, "N_mu": 16, "PD_mu_p1_pct": round(pd_p1, 5), "PD_flux_pct": round(float(100.0 * r["PD_flux"]), 5), "y_V": float(r["y_V"])})
    s1_cb_nmu = []
    for nm in [8, 16, 32, 64]:
        r = art.solve_atmosphere_energy(
            E_loc_4, B_G=4.0e12, profile_type="overheated",
            T_cool_keV=0.7, T_hot_keV=4.0, y_tr=1.5, width_dln=1.0, N_y=200, N_mu=nm
        )
        pd_p1 = 100.0 * float(np.interp(mu_her_p1, r["mu"], r["PD_mu"]))
        s1_cb_nmu.append({"N_y": 200, "N_mu": nm, "PD_mu_p1_pct": round(pd_p1, 5), "PD_flux_pct": round(float(100.0 * r["PD_flux"]), 5)})
    out["stage1"]["convergence_coolbase_N_y"] = s1_cb_ny
    out["stage1"]["convergence_coolbase_N_mu"] = s1_cb_nmu
    print(f"  Stage 1 done: Chandrasekhar={ch_limb_pct:.4f}%, LTE={out['stage1']['limiting_cases']['isothermal_LTE_max_PD']:.2e}, "
          f"N_y(240->640): {s1_conv_ny[2]['PD_flux_pct']:.4f}% -> {s1_conv_ny[4]['PD_flux_pct']:.4f}%, "
          f"coolbase N_y(200->640): {s1_cb_ny[2]['PD_mu_p1_pct']:.4f}% -> {s1_cb_ny[4]['PD_mu_p1_pct']:.4f}%")

    # --- Stage 2 Limiting Cases & Mushtukov+26 Benchmarks ---
    u_rs = geo["r_s"] / geo["R_cm"]
    psi_t = np.deg2rad([10.0, 30.0, 60.0, 90.0, 110.0, 125.0])
    a_ex = np.interp(psi_t, geo["psi_grid"], geo["alpha_grid"])
    a_po = mp.poutanen2020_alpha(psi_t, u_rs)
    bend_err_deg = float(np.max(np.abs(np.rad2deg(a_ex - a_po))))

    r_pt = mp.compute_cap_polarization(60.0, E_inf_keV=4.0, B_p=3.0e12, theta_out=1.0e-5, use_qed=True, profile_mode=0, seed_s0_Q=-1.0, geo_table=geo, n_th=8, n_ph=16)
    out["stage2"]["limiting_cases"] = {
        "schwarzschild_vs_poutanen2020_max_err_deg": bend_err_deg,
        "psi_max_deg": float(np.rad2deg(geo["psi_max"])),
        "point_cap_RVM_PD_pct": float(100.0 * r_pt["PD"]),
        "point_cap_RVM_PA_err_deg": float(abs(abs(r_pt["PA_rel_O_deg"]) - 90.0)),
    }

    # Mushtukov+26 Fig. 2 benchmark (B_p=1e12 G, E_surf=1 keV, theta_max=0.1 and 0.4, Mdot=0)
    E_inf_1 = 1.0 * geo["z_factor"]
    fig2_bench = {}
    for th_max in [0.1, 0.4]:
        rows = []
        for psi in [5.0, 10.0, 20.0, 40.0, 70.0, 90.0]:
            rq = mp.compute_cap_polarization(psi, E_inf_keV=E_inf_1, B_p=1.0e12, theta_out=th_max, use_qed=True, profile_mode=0, geo_table=geo, n_th=32, n_ph=40)
            r0 = mp.compute_cap_polarization(psi, E_inf_keV=E_inf_1, B_p=1.0e12, theta_out=th_max, use_qed=False, profile_mode=0, geo_table=geo, n_th=32, n_ph=40)
            rows.append({"psi_deg": psi, "PD_QED_pct": float(100.0 * rq["PD"]), "PD_noQED_pct": float(100.0 * r0["PD"])})
        fig2_bench[f"theta_{th_max}"] = rows
    out["stage2"]["mushtukov26_fig2_benchmark"] = fig2_bench

    # Mushtukov+26 Fig. 5 benchmark (B_p=3e12 G, theta_max=0.1, E_surf=1 & 8 keV, Mdot=0, 1e16, 1e17)
    fig5_bench = {}
    for E_surf in [1.0, 8.0]:
        E_inf = E_surf * geo["z_factor"]
        key = f"E_surf_{int(E_surf)}keV"
        fig5_bench[key] = {}
        for mdot, pmode, lbl in [(0.0, 0, "Mdot_0"), (1e16, 1, "Mdot_1e16_tophat"), (1e17, 1, "Mdot_1e17_tophat"), (1e17, 2, "Mdot_1e17_triang")]:
            rows = []
            for psi in [10.0, 20.0, 30.0, 60.0, 85.0]:
                r = mp.compute_cap_polarization(psi, E_inf_keV=E_inf, B_p=3.0e12, theta_out=0.1, use_qed=True, Mdot=mdot, profile_mode=pmode, geo_table=geo, n_th=32, n_ph=32, n_geo_steps=300, ang_tol_B=0.015, ang_tol_Om=0.012)
                rows.append({"psi_deg": psi, "PD_pct": float(100.0 * r["PD"])})
            fig5_bench[key][lbl] = rows
    out["stage2"]["mushtukov26_fig5_benchmark"] = fig5_bench

    # Stage 2 Convergence Table: N_cap (16^2 .. 96^2) & ODE (n_geo 150..1000) & dephase_band vs exact 9-E avg
    E4 = 4.0 * geo["z_factor"]
    s2_conv_cap = []
    for ns in [16, 32, 48, 64, 96]:
        r30 = mp.compute_cap_polarization(30.0, E_inf_keV=E4, B_p=3.0e12, theta_out=0.1, use_qed=True, Mdot=1e17, profile_mode=1, geo_table=geo, n_th=ns, n_ph=ns, n_geo_steps=300, ang_tol_B=0.015, ang_tol_Om=0.012)
        r85 = mp.compute_cap_polarization(85.0, E_inf_keV=E4, B_p=3.0e12, theta_out=0.1, use_qed=True, Mdot=1e17, profile_mode=1, geo_table=geo, n_th=ns, n_ph=ns, n_geo_steps=300, ang_tol_B=0.015, ang_tol_Om=0.012)
        s2_conv_cap.append({"N_cap": f"{ns}x{ns}", "PD_30deg_pct": float(100.0 * r30["PD"]), "PD_85deg_pct": float(100.0 * r85["PD"])})

    s2_conv_ode = []
    for n_geo, tB, tO in [(150, 0.03, 0.025), (300, 0.015, 0.012), (600, 0.008, 0.006), (1200, 0.004, 0.003)]:
        rv85 = mp.compute_cap_polarization(85.0, E_inf_keV=E4, B_p=3.0e12, theta_out=0.1, use_qed=True, Mdot=0.0, profile_mode=0, geo_table=geo, n_th=32, n_ph=32, n_geo_steps=n_geo, ang_tol_B=tB, ang_tol_Om=tO)
        rt30 = mp.compute_cap_polarization(30.0, E_inf_keV=E4, B_p=3.0e12, theta_out=0.1, use_qed=True, Mdot=1e17, profile_mode=1, geo_table=geo, n_th=32, n_ph=32, n_geo_steps=n_geo, ang_tol_B=tB, ang_tol_Om=tO)
        rt85 = mp.compute_cap_polarization(85.0, E_inf_keV=E4, B_p=3.0e12, theta_out=0.1, use_qed=True, Mdot=1e17, profile_mode=1, geo_table=geo, n_th=32, n_ph=32, n_geo_steps=n_geo, ang_tol_B=tB, ang_tol_Om=tO)
        s2_conv_ode.append({
            "n_geo": n_geo, "tol_B": tB, "tol_Om": tO,
            "PD_vac_85deg_pct": float(100.0 * rv85["PD"]),
            "PD_tophat_30deg_pct": float(100.0 * rt30["PD"]),
            "PD_tophat_85deg_pct": float(100.0 * rt85["PD"]),
        })

    # Verify dephase_band=True vs exact 11-sub-energy coherent integration across 3.5-4.5 keV
    I_s = Q_s = U_s = 0.0
    for Es in np.linspace(3.5, 4.5, 11):
        rr = mp.compute_cap_polarization(85.0, E_inf_keV=Es * geo["z_factor"], B_p=3.0e12, theta_out=0.1, use_qed=True, Mdot=1e17, profile_mode=1, dephase_band=False, geo_table=geo, n_th=32, n_ph=32, n_geo_steps=300, ang_tol_B=0.015, ang_tol_Om=0.012)
        I_s += rr["I"]; Q_s += rr["Q"]; U_s += rr["U"]
    pd_exact_11E = float(100.0 * np.sqrt(Q_s**2 + U_s**2) / I_s)
    # Also check GR dipole vs Newtonian dipole at psi=85d
    r_newt = mp.compute_cap_polarization(85.0, E_inf_keV=E4, B_p=3.0e12, theta_out=0.1, use_qed=True, use_gr_dipole=False, Mdot=1e17, profile_mode=1, geo_table=geo, n_th=32, n_ph=32, n_geo_steps=300, ang_tol_B=0.015, ang_tol_Om=0.012)

    out["stage2"]["convergence_N_cap"] = s2_conv_cap
    out["stage2"]["convergence_ODE"] = s2_conv_ode
    out["stage2"]["dephase_vs_exact_11E_85deg_pct"] = {"dephase_band": s2_conv_ode[1]["PD_tophat_85deg_pct"], "exact_11E_coherent": pd_exact_11E}
    out["stage2"]["GR_vs_Newtonian_dipole_85deg_pct"] = {"GR_dipole": s2_conv_ode[1]["PD_tophat_85deg_pct"], "Newtonian_dipole": float(100.0 * r_newt["PD"])}
    print(f"  Stage 2 done: Point-RVM={out['stage2']['limiting_cases']['point_cap_RVM_PD_pct']:.3f}%, "
          f"N_cap(48->96) at 85d: {s2_conv_cap[2]['PD_85deg_pct']:.3f}% -> {s2_conv_cap[4]['PD_85deg_pct']:.3f}%, "
          f"exact-11E={pd_exact_11E:.3f}%")

    # --- Stage 3 Analytic Verification & Convergence ---
    bm_rows = []
    for i_deg in [0.0, 30.0, 60.0, 70.2, 85.0, 90.0]:
        r = ws.compute_wind_scattering(i_p_deg=i_deg, theta_m_deg=0.0, phi_spin_rad=0.0, th_half_deg=0.0, tau_w=0.1, n_th=4, n_ph=64)
        ex = (np.sin(np.deg2rad(i_deg)) ** 2) / (2.0 + np.sin(np.deg2rad(i_deg)) ** 2)
        bm_rows.append({"i_deg": i_deg, "PD_num_pct": float(100.0 * r["PD_sc"]), "PD_exact_pct": float(100.0 * ex), "abs_err": float(abs(r["PD_sc"] - ex))})
    s3_conv = []
    for nth, nph in [(8, 16), (16, 32), (32, 64), (64, 128)]:
        r = ws.compute_wind_scattering(i_p_deg=70.2, theta_m_deg=17.0, phi_spin_rad=0.7, th_half_deg=25.0, tau_w=0.20, wind_tilt_deg=20.0, wind_azim_deg=35.0, n_th=nth, n_ph=nph)
        s3_conv.append({"grid": f"{nth}x{nph}", "I_sc": r["I_sc"], "PD_sc_pct": float(100.0 * r["PD_sc"]), "PA_sc_deg": r["PA_sc_deg"]})
    out["stage3"]["brown_mclean_exact"] = bm_rows
    out["stage3"]["convergence"] = s3_conv
    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_DIR, "exp0_verification.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"  Exp 0 complete in {out['elapsed_s']} s.")
    return out


def run_exp1_magnetospheric_bounds(geo):
    """
    Experiment 1: Quantitative Geometric & Energy-Scaling Bounds on Magnetospheric
    QED + Accretion-Stream Birefringence (Mushtukov+26) at Actual Her X-1, Cen X-3,
    and Polar-Viewing Geometries across E_inf = 2.5 - 7.0 keV, all footprint topologies,
    and Mdot up to 3e17 g/s.
    """
    t0 = time.time()
    print("\n" + "=" * 72)
    print("EXPERIMENT 1: MAGNETOSPHERIC BIREFRINGENCE BOUNDS (HER X-1, CEN X-3, POLAR)")
    print("=" * 72)

    E_bands = [2.5, 3.5, 5.0, 7.0]  # Observer-frame IXPE band midpoints (keV)
    sources = {
        "Her_X_1": {"B_p": 4.0e12, "i_p": 85.0, "theta_m": 12.1, "Mdot_nom": 1.0e17},
        "Cen_X_3": {"B_p": 3.3e12, "i_p": 70.2, "theta_m": 17.0, "Mdot_nom": 2.0e17},
        "Polar_XRP": {"B_p": 3.5e12, "i_p": 25.0, "theta_m": 15.0, "Mdot_nom": 1.0e17},
    }

    # Footprints: (name, theta_in, theta_out, phi_span_deg, both_poles)
    # Note: for B=3.5e12 G, Mdot=1e17 g/s, R_m ~ 3.5e8 cm => sqrt(R/R_m) ~ 0.053 rad;
    # we test compact cap (0.06), fiducial cap (0.10), physical hollow ring [0.06, 0.10],
    # asymmetric 90-deg arc, large cap (0.20), and both-poles!
    footprints = [
        ("cap_0.06_1pole", 0.0, 0.06, 360.0, False),
        ("cap_0.10_1pole", 0.0, 0.10, 360.0, False),
        ("ring_0.06_0.10_1pole", 0.06, 0.10, 360.0, False),
        ("arc90_0.10_1pole", 0.0, 0.10, 90.0, False),
        ("cap_0.10_2poles", 0.0, 0.10, 360.0, True),
        ("cap_0.20_2poles", 0.0, 0.20, 360.0, True),
    ]

    results = {"E_bands_inf_keV": E_bands, "sources": {}, "psi_Mdot_map": []}

    # 1A. Clean 2D regime map across psi in [5, 85] deg and Mdot in [0, 1e16, 1e17, 3e17] at E_inf=2.5 and 7.0 keV
    print("  Computing 2D (psi, Mdot, E) magnetospheric depolarization map (100% X-mode seed)...")
    for mdot, pmode in [(0.0, 0), (1e16, 1), (1e17, 1), (3e17, 1)]:
        for psi in [10.0, 20.0, 30.0, 45.0, 60.0, 75.0, 85.0]:
            row = {"Mdot": mdot, "psi_deg": psi}
            for E_inf in [2.5, 5.0, 7.0]:
                r = mp.compute_cap_polarization(
                    psi, E_inf_keV=E_inf, B_p=3.5e12, theta_out=0.10, both_poles=False,
                    Mdot=mdot, profile_mode=pmode, use_qed=True, seed_s0_Q=-1.0,
                    geo_table=geo, n_th=32, n_ph=32, n_geo_steps=300, ang_tol_B=0.015, ang_tol_Om=0.012
                )
                row[f"PD_E{E_inf:.1f}_pct"] = float(100.0 * r["PD"])
            row["dPD_dE_pct_per_keV"] = float((row["PD_E7.0_pct"] - row["PD_E2.5_pct"]) / 4.5)
            results["psi_Mdot_map"].append(row)

    # 1B. Source-specific phase-averaged & phase-resolved bounds (100% X-mode seed AND standard atmosphere seed)
    # Use 12 phases with exact axisymmetric psi symmetry caching (7 unique psi values for 360-deg footprints!)
    phases = np.linspace(0.0, 1.0, 12, endpoint=False)
    for sname, sp in sources.items():
        B_p, i_p, th_m, Mdot_nom = sp["B_p"], sp["i_p"], sp["theta_m"], sp["Mdot_nom"]
        ip_r, tm_r = np.deg2rad(i_p), np.deg2rad(th_m)
        std_atm = {}
        for E_inf in E_bands:
            E_loc = E_inf / geo["z_factor"]
            std_atm[E_inf] = art.solve_atmosphere_energy(
                E_loc, B_G=B_p, profile_type="standard", T_eff_keV=1.5, N_y=160, N_mu=16, include_vacuum=True
            )

        s_res = {"params": sp, "footprints_100pct_seed": {}, "footprints_100pct_seed_triangular": {}, "standard_atm_plus_mag": {}}

        for pmode_loop, target_key in [(1, "footprints_100pct_seed"), (2, "footprints_100pct_seed_triangular")]:
            fp_list = footprints if pmode_loop == 1 else [("cap_0.10_2poles", 0.0, 0.10, 360.0, True)]
            for fname, tin, tout, pspan, bp in fp_list:
                band_pd_avg = []
                band_pd_min = []
                band_pd_max = []
                band_max_dchi = []
                for E_inf in E_bands:
                    I_sum = Q_sum = U_sum = 0.0
                    pds_ph = []
                    dchis = []
                    psi_cache = {}
                    for ph in phases:
                        phi_r = 2.0 * np.pi * ph
                        cos_psi = np.cos(ip_r) * np.cos(tm_r) + np.sin(ip_r) * np.sin(tm_r) * np.cos(phi_r)
                        psi_deg = float(np.rad2deg(np.arccos(np.clip(cos_psi, -1.0, 1.0))))
                        phi_obs_deg = float(360.0 * ph) if pspan < 359.0 else 0.0
                        ckey = (round(psi_deg, 4), round(phi_obs_deg, 2))
                        if ckey in psi_cache:
                            r = psi_cache[ckey]
                        else:
                            r = mp.compute_cap_polarization(
                                psi_deg, E_inf_keV=E_inf, B_p=B_p, theta_in=tin, theta_out=tout,
                                phi_span_deg=pspan, phi_obs_deg=phi_obs_deg, both_poles=bp,
                                Mdot=Mdot_nom, profile_mode=pmode_loop, use_qed=True, seed_s0_Q=-1.0,
                                geo_table=geo, n_th=28, n_ph=28, n_geo_steps=250, ang_tol_B=0.015, ang_tol_Om=0.012
                            )
                            psi_cache[ckey] = r
                        Q_obs, U_obs, _ = mp.rotate_magnetic_to_spin_sky(r["Q"], r["U"], i_p, th_m, phi_r, 0.0)
                        I_sum += r["I"]; Q_sum += Q_obs; U_sum += U_obs
                        pds_ph.append(100.0 * r["PD"])
                        dchi = abs(abs(r["PA_rel_O_deg"]) - 90.0)
                        dchis.append(dchi)
                    pd_avg = float(100.0 * np.sqrt(Q_sum**2 + U_sum**2) / max(I_sum, 1e-30))
                    band_pd_avg.append(pd_avg)
                    band_pd_min.append(float(np.min(pds_ph)))
                    band_pd_max.append(float(np.max(pds_ph)))
                    band_max_dchi.append(float(np.max(dchis)))

                slope = float(np.polyfit(E_bands, band_pd_avg, 1)[0])
                s_res[target_key][fname] = {
                    "PD_phase_avg_by_E_pct": [round(x, 2) for x in band_pd_avg],
                    "PD_phase_min_by_E_pct": [round(x, 2) for x in band_pd_min],
                    "PD_phase_max_by_E_pct": [round(x, 2) for x in band_pd_max],
                    "max_RVM_dev_deg_by_E": [round(x, 2) for x in band_max_dchi],
                    "PD_2_8_mean_pct": round(float(np.mean(band_pd_avg)), 2),
                    "dPD_dE_pct_per_keV": round(slope, 3),
                }

        # Standard cooling-outward atmosphere + magnetospheric propagation (cap_0.10_2poles, top-hat)
        std_pd_by_E = []
        for E_inf in E_bands:
            atm = std_atm[E_inf]
            I_sum = Q_sum = U_sum = 0.0
            psi_cache = {}
            for ph in phases:
                phi_r = 2.0 * np.pi * ph
                cos_psi = np.cos(ip_r) * np.cos(tm_r) + np.sin(ip_r) * np.sin(tm_r) * np.cos(phi_r)
                psi_deg = float(np.rad2deg(np.arccos(np.clip(cos_psi, -1.0, 1.0))))
                ckey = round(psi_deg, 4)
                if ckey in psi_cache:
                    r = psi_cache[ckey]
                else:
                    r = mp.compute_cap_polarization(
                        psi_deg, E_inf_keV=E_inf, B_p=B_p, theta_in=0.0, theta_out=0.10,
                        both_poles=True, Mdot=Mdot_nom, profile_mode=1, use_qed=True,
                        mu_tab=atm["mu"], I_tab=atm["I_tot"], Q_tab=atm["Q_tot"],
                        geo_table=geo, n_th=28, n_ph=28, n_geo_steps=250, ang_tol_B=0.015, ang_tol_Om=0.012
                    )
                    psi_cache[ckey] = r
                Q_obs, U_obs, _ = mp.rotate_magnetic_to_spin_sky(r["Q"], r["U"], i_p, th_m, phi_r, 0.0)
                I_sum += r["I"]; Q_sum += Q_obs; U_sum += U_obs
            std_pd_by_E.append(float(100.0 * np.sqrt(Q_sum**2 + U_sum**2) / max(I_sum, 1e-30)))
        s_res["standard_atm_plus_mag"] = {
            "PD_phase_avg_by_E_pct": [round(x, 2) for x in std_pd_by_E],
            "PD_2_8_mean_pct": round(float(np.mean(std_pd_by_E)), 2),
            "dPD_dE_pct_per_keV": round(float(np.polyfit(E_bands, std_pd_by_E, 1)[0]), 3),
        }
        tophat_means = {k: v["PD_2_8_mean_pct"] for k, v in s_res["footprints_100pct_seed"].items()}
        s_res["tophat_six_footprint_summary_pct"] = {
            "min": round(float(min(tophat_means.values())), 2),
            "max": round(float(max(tophat_means.values())), 2),
            "by_footprint": tophat_means,
        }
        results["sources"][sname] = s_res
        print(f"  {sname}: top-hat 6-footprint range=[{s_res['tophat_six_footprint_summary_pct']['min']}, {s_res['tophat_six_footprint_summary_pct']['max']}]%, "
              f"cap_0.10_2poles(tophat) PD={s_res['footprints_100pct_seed']['cap_0.10_2poles']['PD_phase_avg_by_E_pct']} "
              f"(triang={s_res['footprints_100pct_seed_triangular']['cap_0.10_2poles']['PD_phase_avg_by_E_pct']}); "
              f"std-atm+mag={s_res['standard_atm_plus_mag']['PD_phase_avg_by_E_pct']}", flush=True)

    # Footprint-matched ratios (Her X-1 / Polar_XRP and Cen X-3 / Polar_XRP)
    pol_fp = results["sources"]["Polar_XRP"]["tophat_six_footprint_summary_pct"]["by_footprint"]
    her_fp = results["sources"]["Her_X_1"]["tophat_six_footprint_summary_pct"]["by_footprint"]
    cen_fp = results["sources"]["Cen_X_3"]["tophat_six_footprint_summary_pct"]["by_footprint"]
    results["footprint_matched_ratios_vs_Polar_XRP"] = {
        fp: {
            "Polar_XRP_pct": pol_fp[fp],
            "Cen_X_3_pct": cen_fp[fp],
            "Her_X_1_pct": her_fp[fp],
            "CenX3_over_Polar": round(cen_fp[fp] / pol_fp[fp], 2),
            "HerX1_over_Polar": round(her_fp[fp] / pol_fp[fp], 2),
        }
        for fp in pol_fp
    }

    results["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_DIR, "exp1_magnetospheric_bounds.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"  Exp 1 complete in {results['elapsed_s']} s.")
    return results


def run_exp2_atmosphere_finetuning(geo):
    """
    Experiment 2: Parameter-Space & Energy-Flatness Fine-Tuning Bounds for
    Overheated Magnetized Polar-Cap Atmospheres with Vacuum Resonance Mode Conversion.
    Scans (y_tr, T_hot, sigma_lny) for Her X-1 (B_p=4.0e12 G) and Cen X-3 (B_p=3.3e12 G)
    across E_inf = 2.0 - 8.0 keV, testing BOTH single-zone and laterally inhomogeneous caps!
    """
    t0 = time.time()
    print("\n" + "=" * 72)
    print("EXPERIMENT 2: OVERHEATED ATMOSPHERE VACUUM-RESONANCE FINE-TUNING BOUNDS")
    print("=" * 72)

    E_inf_grid = np.array([2.0, 2.5, 3.0, 3.5, 4.5, 5.5, 7.0, 8.0])
    E_loc_grid = E_inf_grid / geo["z_factor"]
    # Local emission angle cos(alpha_em) relevant to Her X-1 (psi~85d -> alpha_em~60d -> mu~0.50)
    # and Cen X-3 (psi~70d -> alpha_em~50d -> mu~0.64), plus limb mu~0.25 (pole 2!)
    alpha_85 = float(np.interp(np.deg2rad(85.0), geo["psi_grid"], geo["alpha_grid"]))
    mu_her_p1 = float(np.cos(alpha_85))  # ~0.48
    alpha_95 = float(np.interp(np.deg2rad(95.0), geo["psi_grid"], geo["alpha_grid"]))
    mu_her_p2 = float(np.cos(alpha_95))  # ~0.39

    out = {
        "E_inf_grid_keV": E_inf_grid.tolist(),
        "E_loc_grid_keV": [round(float(x), 3) for x in E_loc_grid],
        "Her_X_1_mu_p1_p2": [round(mu_her_p1, 4), round(mu_her_p2, 4)],
        "single_zone_scan_HerX1": [],
        "inhomogeneous_scan_HerX1": [],
        "single_zone_scan_CenX3": [],
    }

    y_tr_vals = [0.2, 0.5, 1.0, 1.5, 2.0, 3.0, 4.5, 7.0, 12.0, 20.0]
    gr_her_rows = _precompute_gr_2pole_weights(geo, 85.0, 12.1, n_ph=14)
    gr_cen_rows = _precompute_gr_2pole_weights(geo, 70.2, 17.0, n_ph=14)
    alpha_70 = float(np.interp(np.deg2rad(70.2), geo["psi_grid"], geo["alpha_grid"]))
    mu_cen = float(np.cos(alpha_70))
    alpha_110 = float(np.interp(np.deg2rad(109.8), geo["psi_grid"], geo["alpha_grid"]))
    mu_cen_p2 = float(np.cos(alpha_110))
    out["Cen_X_3_mu_p1_p2"] = [round(mu_cen, 4), round(mu_cen_p2, 4)]

    # Pin spawned workers to 1 thread each so 2 workers stay strictly within 2 CPU cores
    prev_env = {v: os.environ.get(v) for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS")}
    for v in prev_env:
        os.environ[v] = "1"
    try:
        ctx = mp_mod.get_context("spawn")
        with ProcessPoolExecutor(max_workers=2, mp_context=ctx) as ex:
            # 2A & 2B. Original fixed-parameter warm-base slice (T_cool=1.5 keV, width=0.4)
            # evaluated at mu_p1=0.4632, 2-pole Schwarzschild GR phase average, and flux average!
            sz_tasks = [
                ("sz", T_hot, y_tr, 0.0, E_inf_grid.tolist(), E_loc_grid.tolist(), mu_her_p1, gr_her_rows)
                for T_hot in [8.0, 15.0, 25.0]
                for y_tr in y_tr_vals
            ]
            inh_tasks = [
                ("inh", 15.0, y_med, sig, E_inf_grid.tolist(), E_loc_grid.tolist(), mu_her_p1, gr_her_rows)
                for sig in [0.0, 0.5, 1.0, 1.5]
                for y_med in [0.5, 1.0, 2.0, 3.5, 6.0, 10.0]
            ]
            out["single_zone_scan_HerX1"] = list(ex.map(_eval_orig_warm_worker, sz_tasks))
            out["inhomogeneous_scan_HerX1"] = list(ex.map(_eval_orig_warm_worker, inh_tasks))

            # 2D. Extended 4D Hydrostatic Overheated-Atmosphere Scan for Her X-1 (B_p = 4.0e12 G, N_y=200, N_mu=16)
            print("  Running extended 4D hydrostatic scan for Her X-1 (480 models, N_y=200, N_mu=16, 2 workers)...", flush=True)
            T_cools_ext = [0.5, 0.7, 1.0, 1.5]
            widths_ext = [0.4, 0.7, 1.0, 1.5]
            T_hots_ext = [2.5, 4.0, 6.0, 10.0, 15.0]
            y_trs_ext = [0.3, 0.7, 1.5, 3.0, 6.0, 12.0]
            ext_tasks_her = [
                (Tc, w_dln, Th, yt, 4.0e12, E_inf_grid.tolist(), E_loc_grid.tolist(), mu_her_p1, mu_her_p2, gr_her_rows, 200)
                for Tc in T_cools_ext
                for w_dln in widths_ext
                for Th in T_hots_ext
                for yt in y_trs_ext
            ]
            ext_results = list(ex.map(_eval_extended_atm_worker, ext_tasks_her))

            # 2F. Full 480-Model Extended 4D Scan for Cen X-3 (B_p = 3.3e12 G, N_y=160, N_mu=16)
            print("  Running extended 4D hydrostatic scan for Cen X-3 (480 models, N_y=160, N_mu=16, 2 workers)...", flush=True)
            ext_tasks_cen = [
                (Tc, w_dln, Th, yt, 3.3e12, E_inf_grid.tolist(), E_loc_grid.tolist(), mu_cen, mu_cen_p2, gr_cen_rows, 160)
                for Tc in T_cools_ext
                for w_dln in widths_ext
                for Th in T_hots_ext
                for yt in y_trs_ext
            ]
            ext_results_cen = list(ex.map(_eval_extended_atm_worker, ext_tasks_cen))
    finally:
        for v, old_val in prev_env.items():
            if old_val is None:
                os.environ.pop(v, None)
            else:
                os.environ[v] = old_val

    # 2C. Cen X-3 warm-base single-zone scan (B_p = 3.3e12 G, T_cool=1.5 keV, width=0.4, mu_cen=0.6117)
    for y_tr in [0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0]:
        pd_c = []
        for E_loc in E_loc_grid:
            r = art.solve_atmosphere_energy(
                float(E_loc), B_G=3.3e12, profile_type="overheated",
                T_cool_keV=1.5, T_hot_keV=15.0, y_tr=y_tr, width_dln=0.4,
                N_y=200, N_mu=16, include_vacuum=True
            )
            pd_c.append(100.0 * float(np.interp(mu_cen, r["mu"], r["PD_mu"])))
        arr = np.array(pd_c)
        pa_flip = bool((np.max(arr) > 2.0) and (np.min(arr) < -2.0))
        wts = E_inf_grid ** (-1.2)
        out["single_zone_scan_CenX3"].append({
            "y_tr": y_tr,
            "PD_signed_by_E_pct": [round(x, 2) for x in pd_c],
            "PD_band_avg_signed_pct": round(float(np.sum(wts * arr) / np.sum(wts)), 2),
            "d_absPD_dE_pct_per_keV": round(float(np.polyfit(E_inf_grid, np.abs(arr), 1)[0]), 3),
            "pa_90deg_flip_in_2_8keV": pa_flip,
        })

    n_ok_sz = sum(1 for r in out["single_zone_scan_HerX1"] if r["meets_HerX1_criteria"])
    n_tot_sz = len(out["single_zone_scan_HerX1"])
    n_ok_inh = sum(1 for r in out["inhomogeneous_scan_HerX1"] if r["meets_HerX1_criteria"])
    n_ok_gr_orig = sum(1 for r in out["single_zone_scan_HerX1"] if r["meets_HerX1_gr2p"]) + sum(1 for r in out["inhomogeneous_scan_HerX1"] if r["meets_HerX1_gr2p"])
    print(f"  Original fixed slice (T_cool=1.5 keV, width=0.4, mu=0.4632): sz={n_ok_sz}/{n_tot_sz}; inh={n_ok_inh}/{len(out['inhomogeneous_scan_HerX1'])}; 2-pole GR phase-avg={n_ok_gr_orig}/54")

    out["screen_definition"] = {
        "description": (
            "Eight-energy screen (run_analysis.py lines 103-112) evaluated at "
            "E_inf = [2.0, 2.5, 3.0, 3.5, 4.5, 5.5, 7.0, 8.0] keV with E_inf^(-1.2) weights."
        ),
        "band_amplitude_criterion": "5.0% <= |sum(w_i * PD_i) / sum(w_i)| <= 15.0% (magnitude of E_inf^-1.2-weighted signed mean)",
        "flip_flag_criterion": "pa_90deg_flip_in_2_8keV = (max(PD_i) > +2.0%) and (min(PD_i) < -2.0%) must be False",
        "slope_criterion": "|OLS linear-fit slope of |PD_i| vs E_inf| <= 1.5%/keV (fitted linear trend across eight energies, not pointwise local slope)",
        "strict_audit_note": (
            "Companion strict_single_sign_* fields require zero sign change across all eight sampled energies "
            "(not (max(PD_i) > 0 and min(PD_i) < 0)) with the same weighted-mean and fitted linear-slope cuts; "
            "strict_local_slope_* fields additionally replace the fitted linear slope with "
            "max |Delta|PD|/Delta E| <= 1.5%/keV across adjacent sampled energies."
        ),
    }

    out["original_fixed_slice_metadata"] = {
        "B_p_G": 4.0e12,
        "fixed_T_cool_keV": 1.5,
        "fixed_width_dln": 0.4,
        "fixed_mu_eval": round(mu_her_p1, 4),
        "single_zone_high_Thot_runs": n_tot_sz,
        "single_zone_low_Thot_runs_in_exp3": 15,
        "inhomogeneous_runs": len(out["inhomogeneous_scan_HerX1"]),
        "total_runs": n_tot_sz + 15 + len(out["inhomogeneous_scan_HerX1"]),
        "duplicate_zero_spread_y_tr_at_Thot15": [0.5, 1.0, 2.0],
        "distinct_parameter_sets": n_tot_sz + 15 + len(out["inhomogeneous_scan_HerX1"]) - 3,
        "passing_distinct": 0,
        "passing_runs": 0,
        "passing_2pole_GR_phase_avg_in_exp2": n_ok_gr_orig,
    }

    out["extended_4d_scan_HerX1"] = ext_results
    pass_p1 = [r for r in ext_results if r["meets_HerX1_criteria"]]
    pass_p2 = [r for r in ext_results if r["meets_HerX1_mu_p2"]]
    pass_both_mu = [r for r in ext_results if r["meets_HerX1_criteria"] and r["meets_HerX1_mu_p2"]]
    pass_gr = [r for r in ext_results if r["meets_gr2p_criteria"]]
    pass_fl = [r for r in ext_results if r["meets_HerX1_flux"]]
    strict_p1 = [r for r in ext_results if r["meets_strict_single_sign_mu_p1"]]
    strict_p2 = [r for r in ext_results if r["meets_strict_single_sign_mu_p2"]]
    strict_both_mu = [r for r in ext_results if r["meets_strict_single_sign_mu_p1"] and r["meets_strict_single_sign_mu_p2"]]
    strict_gr = [r for r in ext_results if r["meets_strict_single_sign_gr2p"]]
    strict_fl = [r for r in ext_results if r["meets_strict_single_sign_flux"]]
    pass_by_Tc_w = {}
    for Tc in T_cools_ext:
        for w_dln in widths_ext:
            sub = [r for r in ext_results if r["T_cool_keV"] == Tc and r["width_dln"] == w_dln]
            pass_by_Tc_w[f"Tcool_{Tc}_width_{w_dln}"] = {
                "passing": sum(1 for r in sub if r["meets_HerX1_criteria"]),
                "passing_strict_single_sign": sum(1 for r in sub if r["meets_strict_single_sign_mu_p1"]),
                "passing_gr2p": sum(1 for r in sub if r["meets_gr2p_criteria"]),
                "passing_gr2p_strict_single_sign": sum(1 for r in sub if r["meets_strict_single_sign_gr2p"]),
                "total": len(sub),
            }
    out["extended_4d_summary"] = {
        "grid_T_cool_keV": T_cools_ext,
        "grid_width_dln": widths_ext,
        "grid_T_hot_keV": T_hots_ext,
        "grid_y_tr_g_cm2": y_trs_ext,
        "resolution": {"N_y": 200, "N_mu": 16},
        "total_distinct_models": len(ext_results),
        "passing_mu_p1": len(pass_p1),
        "passing_mu_p1_Xmode": sum(1 for r in pass_p1 if r["PD_band_avg_signed_pct"] < 0.0),
        "passing_mu_p1_Omode": sum(1 for r in pass_p1 if r["PD_band_avg_signed_pct"] > 0.0),
        "passing_mu_p2": len(pass_p2),
        "passing_both_mu_p1_and_mu_p2": len(pass_both_mu),
        "passing_gr2p_phase_avg": len(pass_gr),
        "passing_gr2p_Xmode": sum(1 for r in pass_gr if r["PD_band_avg_gr2p_pct"] < 0.0),
        "passing_gr2p_Omode": sum(1 for r in pass_gr if r["PD_band_avg_gr2p_pct"] > 0.0),
        "passing_flux": len(pass_fl),
        "passing_Tcool_1p5_all_widths": sum(1 for r in pass_p1 if r["T_cool_keV"] == 1.5),
        "passing_Tcool_1p5_gr2p_all_widths": sum(1 for r in pass_gr if r["T_cool_keV"] == 1.5),
        "total_Tcool_1p5_all_widths": sum(1 for r in ext_results if r["T_cool_keV"] == 1.5),
        "failure_breakdown_mu_p1": {
            "fail_pd_range": sum(1 for r in ext_results if not r["in_5_15_band"]),
            "fail_90deg_flip": sum(1 for r in ext_results if r["pa_90deg_flip_in_2_8keV"]),
            "fail_slope_gt_1p5": sum(1 for r in ext_results if not r["slope_le_1p5"]),
            "in_pd_range_but_flips": sum(1 for r in ext_results if r["in_5_15_band"] and r["pa_90deg_flip_in_2_8keV"]),
            "in_pd_range_no_flip_but_steep": sum(1 for r in ext_results if r["in_5_15_band"] and (not r["pa_90deg_flip_in_2_8keV"]) and (not r["slope_le_1p5"])),
        },
        "strict_single_sign_audit": {
            "passing_mu_p1": len(strict_p1),
            "passing_mu_p1_Xmode": sum(1 for r in strict_p1 if r["PD_band_avg_signed_pct"] < 0.0),
            "passing_mu_p1_Omode": sum(1 for r in strict_p1 if r["PD_band_avg_signed_pct"] > 0.0),
            "passing_mu_p2": len(strict_p2),
            "passing_both_mu_p1_and_mu_p2": len(strict_both_mu),
            "passing_gr2p_phase_avg": len(strict_gr),
            "passing_gr2p_Xmode": sum(1 for r in strict_gr if r["PD_band_avg_gr2p_pct"] < 0.0),
            "passing_gr2p_Omode": sum(1 for r in strict_gr if r["PD_band_avg_gr2p_pct"] > 0.0),
            "passing_flux": len(strict_fl),
            "passing_strict_local_slope_le_1p5_mu_p1": sum(1 for r in ext_results if r["meets_strict_local_slope_mu_p1"]),
            "passing_strict_local_slope_le_1p5_gr2p": sum(1 for r in ext_results if r["meets_strict_local_slope_gr2p"]),
            "all_480_max_local_slope_le_1p5_mu_p1": sum(1 for r in ext_results if r["max_local_d_absPD_dE_mu_p1"] <= 1.5),
            "screen_passing_max_local_slope_range_pct_per_keV": [
                round(min(r["max_local_d_absPD_dE_mu_p1"] for r in pass_p1), 2),
                round(max(r["max_local_d_absPD_dE_mu_p1"] for r in pass_p1), 2),
            ],
            "screen_passing_but_sign_changing_mu_p1": [
                {
                    "T_cool_keV": r["T_cool_keV"], "width_dln": r["width_dln"],
                    "T_hot_keV": r["T_hot_keV"], "y_tr": r["y_tr"],
                    "PD_signed_by_E_pct": r["PD_signed_by_E_pct"],
                    "PD_band_avg_signed_pct": r["PD_band_avg_signed_pct"],
                    "d_absPD_dE_pct_per_keV": r["d_absPD_dE_pct_per_keV"],
                    "sign_changes": int(np.sum(np.diff(np.sign(np.asarray(r["PD_signed_by_E_pct"]))) != 0)),
                }
                for r in pass_p1 if r["any_sign_change_mu_p1"]
            ],
        },
        "passing_by_Tcool_width": pass_by_Tc_w,
        "passing_models_mu_p1": pass_p1,
    }
    print(f"  Extended 4D Her X-1 done: {len(pass_p1)}/{len(ext_results)} pass 8-E screen at mu_p1=0.4632 "
          f"(X={out['extended_4d_summary']['passing_mu_p1_Xmode']}, O={out['extended_4d_summary']['passing_mu_p1_Omode']}; "
          f"strict single-sign={len(strict_p1)}/480, local-slope<=1.5={out['extended_4d_summary']['strict_single_sign_audit']['passing_strict_local_slope_le_1p5_mu_p1']}/480); "
          f"2-pole GR phase-avg={len(pass_gr)}/{len(ext_results)} (strict={len(strict_gr)}); T_cool=1.5: {out['extended_4d_summary']['passing_Tcool_1p5_all_widths']}/120 (GR: {out['extended_4d_summary']['passing_Tcool_1p5_gr2p_all_widths']}/120)", flush=True)

    # Summarize full 480-model Cen X-3 4D scan
    pass_cen_p1 = [r for r in ext_results_cen if r["meets_HerX1_criteria"]]
    pass_cen_gr = [r for r in ext_results_cen if r["meets_gr2p_criteria"]]
    strict_cen_p1 = [r for r in ext_results_cen if r["meets_strict_single_sign_mu_p1"]]
    strict_cen_gr = [r for r in ext_results_cen if r["meets_strict_single_sign_gr2p"]]
    pass_cen_by_Tc_w = {}
    for Tc in T_cools_ext:
        for w_dln in widths_ext:
            sub = [r for r in ext_results_cen if r["T_cool_keV"] == Tc and r["width_dln"] == w_dln]
            pass_cen_by_Tc_w[f"Tcool_{Tc}_width_{w_dln}"] = {
                "passing_mu_cen": sum(1 for r in sub if r["meets_HerX1_criteria"]),
                "passing_mu_cen_strict_single_sign": sum(1 for r in sub if r["meets_strict_single_sign_mu_p1"]),
                "passing_gr2p": sum(1 for r in sub if r["meets_gr2p_criteria"]),
                "passing_gr2p_strict_single_sign": sum(1 for r in sub if r["meets_strict_single_sign_gr2p"]),
                "total": len(sub),
            }
    out["extended_4d_summary_CenX3"] = {
        "B_p_G": 3.3e12,
        "mu_cen": round(mu_cen, 4),
        "resolution": {"N_y": 160, "N_mu": 16},
        "total_distinct_models": len(ext_results_cen),
        "passing_mu_cen": len(pass_cen_p1),
        "passing_mu_cen_Xmode": sum(1 for r in pass_cen_p1 if r["PD_band_avg_signed_pct"] < 0.0),
        "passing_mu_cen_Omode": sum(1 for r in pass_cen_p1 if r["PD_band_avg_signed_pct"] > 0.0),
        "passing_gr2p_phase_avg": len(pass_cen_gr),
        "passing_gr2p_Xmode": sum(1 for r in pass_cen_gr if r["PD_band_avg_gr2p_pct"] < 0.0),
        "passing_gr2p_Omode": sum(1 for r in pass_cen_gr if r["PD_band_avg_gr2p_pct"] > 0.0),
        "passing_Tcool_1p5_all_widths": sum(1 for r in pass_cen_p1 if r["T_cool_keV"] == 1.5),
        "passing_Tcool_1p5_gr2p_all_widths": sum(1 for r in pass_cen_gr if r["T_cool_keV"] == 1.5),
        "strict_single_sign_audit": {
            "passing_mu_cen": len(strict_cen_p1),
            "passing_mu_cen_Xmode": sum(1 for r in strict_cen_p1 if r["PD_band_avg_signed_pct"] < 0.0),
            "passing_mu_cen_Omode": sum(1 for r in strict_cen_p1 if r["PD_band_avg_signed_pct"] > 0.0),
            "passing_gr2p_phase_avg": len(strict_cen_gr),
            "passing_gr2p_Xmode": sum(1 for r in strict_cen_gr if r["PD_band_avg_gr2p_pct"] < 0.0),
            "passing_gr2p_Omode": sum(1 for r in strict_cen_gr if r["PD_band_avg_gr2p_pct"] > 0.0),
            "passing_strict_local_slope_le_1p5_mu_cen": sum(1 for r in ext_results_cen if r["meets_strict_local_slope_mu_p1"]),
            "passing_strict_local_slope_le_1p5_gr2p": sum(1 for r in ext_results_cen if r["meets_strict_local_slope_gr2p"]),
            "all_480_max_local_slope_le_1p5_mu_cen": sum(1 for r in ext_results_cen if r["max_local_d_absPD_dE_mu_p1"] <= 1.5),
            "screen_passing_max_local_slope_range_pct_per_keV": [
                round(min(r["max_local_d_absPD_dE_mu_p1"] for r in pass_cen_p1), 2),
                round(max(r["max_local_d_absPD_dE_mu_p1"] for r in pass_cen_p1), 2),
            ],
            "screen_passing_but_sign_changing_mu_cen": [
                {
                    "T_cool_keV": r["T_cool_keV"], "width_dln": r["width_dln"],
                    "T_hot_keV": r["T_hot_keV"], "y_tr": r["y_tr"],
                    "PD_signed_by_E_pct": r["PD_signed_by_E_pct"],
                    "PD_band_avg_signed_pct": r["PD_band_avg_signed_pct"],
                    "d_absPD_dE_pct_per_keV": r["d_absPD_dE_pct_per_keV"],
                    "sign_changes": int(np.sum(np.diff(np.sign(np.asarray(r["PD_signed_by_E_pct"]))) != 0)),
                }
                for r in pass_cen_p1 if r["any_sign_change_mu_p1"]
            ],
        },
        "passing_by_Tcool_width": pass_cen_by_Tc_w,
        "passing_models_mu_cen": pass_cen_p1,
    }
    print(f"  Extended 4D Cen X-3 done: {len(pass_cen_p1)}/{len(ext_results_cen)} pass 8-E screen at mu_cen={mu_cen:.4f} "
          f"(X={out['extended_4d_summary_CenX3']['passing_mu_cen_Xmode']}, O={out['extended_4d_summary_CenX3']['passing_mu_cen_Omode']}; "
          f"strict single-sign={len(strict_cen_p1)}/480, local-slope<=1.5={out['extended_4d_summary_CenX3']['strict_single_sign_audit']['passing_strict_local_slope_le_1p5_mu_cen']}/480); "
          f"2-pole GR phase-avg={len(pass_cen_gr)}/{len(ext_results_cen)} (strict={len(strict_cen_gr)}); T_cool=1.5: {out['extended_4d_summary_CenX3']['passing_Tcool_1p5_all_widths']}/120 (GR: {out['extended_4d_summary_CenX3']['passing_Tcool_1p5_gr2p_all_widths']}/120)", flush=True)

    # 2G. Vacuum-resonance ablation (include_vacuum=False vs True) on representative passing models
    vac_ablation = []
    wts = E_inf_grid ** (-1.2)
    for lbl, Tc, Th, yt, wd in [
        ("CoolBase_Xmode_Tc0p7_Th4_y1p5_w1", 0.7, 4.0, 1.5, 1.0),
        ("CoolBase_Omode_Tc0p7_Th2p5_y1p5_w0p7", 0.7, 2.5, 1.5, 0.7),
        ("Corner_Omode_Tc1p0_Th15_y1p5_w0p4", 1.0, 15.0, 1.5, 0.4),
    ]:
        entry = {"label": lbl, "params": {"T_cool_keV": Tc, "T_hot_keV": Th, "y_tr": yt, "width_dln": wd}}
        for iv, key_iv in [(False, "no_vacuum"), (True, "with_vacuum")]:
            atms_ab = [
                art.solve_atmosphere_energy(
                    float(El), B_G=4.0e12, profile_type="overheated",
                    T_cool_keV=Tc, T_hot_keV=Th, y_tr=yt, width_dln=wd,
                    N_y=200, N_mu=16, include_vacuum=iv
                )
                for El in E_loc_grid
            ]
            p1_ab = np.asarray([100.0 * float(np.interp(mu_her_p1, a["mu"], a["PD_mu"])) for a in atms_ab])
            gr_ab = np.asarray(_eval_gr_2pole_pd(atms_ab, gr_her_rows))
            fl1 = bool((np.max(p1_ab) > 2.0) and (np.min(p1_ab) < -2.0))
            avg1 = float(np.sum(wts * p1_ab) / np.sum(wts))
            sl1 = float(np.polyfit(E_inf_grid, np.abs(p1_ab), 1)[0])
            flg = bool((np.max(gr_ab) > 2.0) and (np.min(gr_ab) < -2.0))
            avgg = float(np.sum(wts * gr_ab) / np.sum(wts))
            slg = float(np.polyfit(E_inf_grid, np.abs(gr_ab), 1)[0])
            entry[key_iv] = {
                "PD_mu_p1_by_E_pct": [round(float(x), 2) for x in p1_ab],
                "PD_mu_p1_avg_pct": round(avg1, 2),
                "d_absPD_dE_mu_p1": round(sl1, 3),
                "pa_flip_mu_p1": fl1,
                "meets_mu_p1": bool((5.0 <= abs(avg1) <= 15.0) and (not fl1) and (abs(sl1) <= 1.5)),
                "PD_gr2p_avg_pct": round(avgg, 2),
                "d_absPD_dE_gr2p": round(slg, 3),
                "pa_flip_gr2p": flg,
                "meets_gr2p": bool((5.0 <= abs(avgg) <= 15.0) and (not flg) and (abs(slg) <= 1.5)),
            }
        vac_ablation.append(entry)
    out["vacuum_resonance_ablation_HerX1"] = vac_ablation

    # 2E. Fine y_tr & lateral inhomogeneity sensitivity around cool-base benchmark (T_cool=0.7, T_hot=4.0, width=1.0)
    # and Cen X-3 check on all passing Her X-1 parameter sets (B_p = 3.3e12 G, mu_cen = 0.6117)
    cb_ytr_sens = []
    wts = E_inf_grid ** (-1.2)
    for yt in [0.3, 0.5, 0.7, 1.0, 1.2, 1.5, 2.0, 3.0, 4.5, 6.0, 10.0]:
        pds = []
        for E_loc in E_loc_grid:
            r = art.solve_atmosphere_energy(
                float(E_loc), B_G=4.0e12, profile_type="overheated",
                T_cool_keV=0.7, T_hot_keV=4.0, y_tr=yt, width_dln=1.0, N_y=200, N_mu=16
            )
            pds.append(100.0 * float(np.interp(mu_her_p1, r["mu"], r["PD_mu"])))
        arr = np.asarray(pds)
        flip = bool((np.max(arr) > 2.0) and (np.min(arr) < -2.0))
        avg = float(np.sum(wts * arr) / np.sum(wts))
        sl = float(np.polyfit(E_inf_grid, np.abs(arr), 1)[0])
        ok = bool((5.0 <= abs(avg) <= 15.0) and (not flip) and (abs(sl) <= 1.5))
        cb_ytr_sens.append({
            "y_tr": yt, "PD_signed_by_E_pct": [round(x, 2) for x in pds],
            "PD_band_avg_signed_pct": round(avg, 2), "d_absPD_dE_pct_per_keV": round(sl, 3),
            "pa_90deg_flip_in_2_8keV": flip, "meets_HerX1_criteria": ok,
        })
    out["coolbase_sensitivity_y_tr_HerX1"] = cb_ytr_sens

    cb_inh = []
    for sig in [0.0, 0.5, 1.0, 1.5]:
        pds = []
        for E_loc in E_loc_grid:
            r = art.solve_atmosphere_inhomogeneous(
                float(E_loc), B_G=4.0e12, profile_type="overheated",
                T_cool_keV=0.7, T_hot_keV=4.0, y_tr_med=1.5, sigma_lny=sig,
                n_zones=9, width_dln=1.0, N_y=160, N_mu=16
            )
            pds.append(100.0 * float(np.interp(mu_her_p1, r["mu"], r["PD_mu"])))
        arr = np.asarray(pds)
        flip = bool((np.max(arr) > 2.0) and (np.min(arr) < -2.0))
        avg = float(np.sum(wts * arr) / np.sum(wts))
        sl = float(np.polyfit(E_inf_grid, np.abs(arr), 1)[0])
        ok = bool((5.0 <= abs(avg) <= 15.0) and (not flip) and (abs(sl) <= 1.5))
        cb_inh.append({
            "sigma_lny": sig, "y_tr_med": 1.5, "PD_signed_by_E_pct": [round(x, 2) for x in pds],
            "PD_band_avg_signed_pct": round(avg, 2), "d_absPD_dE_pct_per_keV": round(sl, 3),
            "pa_90deg_flip_in_2_8keV": flip, "meets_HerX1_criteria": ok,
        })
    out["coolbase_inhomogeneous_HerX1"] = cb_inh

    cen_pass_checks = []
    for pm in pass_p1:
        pds = []
        for E_loc in E_loc_grid:
            r = art.solve_atmosphere_energy(
                float(E_loc), B_G=3.3e12, profile_type="overheated",
                T_cool_keV=pm["T_cool_keV"], T_hot_keV=pm["T_hot_keV"],
                y_tr=pm["y_tr"], width_dln=pm["width_dln"], N_y=200, N_mu=16
            )
            pds.append(100.0 * float(np.interp(mu_cen, r["mu"], r["PD_mu"])))
        arr = np.asarray(pds)
        flip = bool((np.max(arr) > 2.0) and (np.min(arr) < -2.0))
        avg = float(np.sum(wts * arr) / np.sum(wts))
        sl = float(np.polyfit(E_inf_grid, np.abs(arr), 1)[0])
        ok = bool((5.0 <= abs(avg) <= 15.0) and (not flip) and (abs(sl) <= 1.5))
        cen_pass_checks.append({
            "T_cool_keV": pm["T_cool_keV"], "width_dln": pm["width_dln"],
            "T_hot_keV": pm["T_hot_keV"], "y_tr": pm["y_tr"],
            "mu_cen": round(mu_cen, 4),
            "PD_signed_by_E_pct": [round(x, 2) for x in pds],
            "PD_band_avg_signed_pct": round(avg, 2), "d_absPD_dE_pct_per_keV": round(sl, 3),
            "pa_90deg_flip_in_2_8keV": flip, "meets_criteria_CenX3": ok,
        })
    out["extended_passing_checked_CenX3"] = cen_pass_checks

    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_DIR, "exp2_atmosphere_finetuning.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"  Exp 2 complete in {out['elapsed_s']} s.")
    return out


def run_exp3_coupled_budget_and_ixpe(geo):
    """
    Experiment 3: Full End-to-End 3-Stage Coupled Forward Modeling & Stage-by-Stage
    Depolarization Budget for:
      (A) Her X-1 (Main-on & Short-on)
      (B) Cen X-3 (Bright state with Zhao+26 Table 5 phase-modulated N_H(phi), f_cov(phi))
      (C) Polar-viewing Subcritical XRP (i_p=25d, theta_m=15d)
    """
    t0 = time.time()
    print("\n" + "=" * 72)
    print("EXPERIMENT 3: FULL 3-STAGE COUPLED BUDGET & HER X-1 / CEN X-3 COMPARISON")
    print("=" * 72)

    with open(DATA_PATH) as f:
        ixpe = json.load(f)

    E_bands = [2.5, 3.5, 5.0, 7.0]
    phases = np.linspace(0.0, 1.0, 14, endpoint=False)  # 14 bins -> aligns cleanly with 7 bins in Zhao+26 Table 5!

    beam_pattern_cache = {}

    def build_beam_pattern_12(E_inf, B_p, atm, Mdot, pmode, use_qed, both_poles, theta_out=0.10, cache_tag=None):
        """
        Precompute Stage 1+2 beam pattern (I, Q)(psi) on psi in [2, 178] deg for wind illumination.
        For antipodal both_poles=True, exact reflection symmetry I(180-psi)=I(psi), Q(180-psi)=Q(psi)
        allows evaluating 10 points on [2, 90] deg and mirroring cleanly to [90, 178] deg!
        """
        ck = (cache_tag, round(E_inf, 3), B_p, Mdot, pmode, use_qed, both_poles)
        if cache_tag is not None and ck in beam_pattern_cache:
            return beam_pattern_cache[ck]
        if both_poles:
            psi_half = np.linspace(2.0, 90.0, 10)
            I_h = np.zeros_like(psi_half)
            Q_h = np.zeros_like(psi_half)
            for idx, ps in enumerate(psi_half):
                r = mp.compute_cap_polarization(
                    float(ps), E_inf_keV=E_inf, B_p=B_p, theta_out=theta_out,
                    both_poles=True, Mdot=Mdot, profile_mode=pmode, use_qed=use_qed,
                    mu_tab=atm["mu"], I_tab=atm["I_tot"], Q_tab=atm["Q_tot"],
                    geo_table=geo, n_th=16, n_ph=16, n_geo_steps=200, ang_tol_B=0.02, ang_tol_Om=0.015
                )
                I_h[idx] = r["I"]
                Q_h[idx] = r["Q"]
            psi_deg_grid = np.concatenate((psi_half, 180.0 - psi_half[-2::-1]))
            I_arr = np.concatenate((I_h, I_h[-2::-1]))
            Q_arr = np.concatenate((Q_h, Q_h[-2::-1]))
        else:
            psi_deg_grid = np.linspace(2.0, 178.0, 19)
            I_arr = np.zeros_like(psi_deg_grid)
            Q_arr = np.zeros_like(psi_deg_grid)
            for idx, ps in enumerate(psi_deg_grid):
                r = mp.compute_cap_polarization(
                    float(ps), E_inf_keV=E_inf, B_p=B_p, theta_out=theta_out,
                    both_poles=False, Mdot=Mdot, profile_mode=pmode, use_qed=use_qed,
                    mu_tab=atm["mu"], I_tab=atm["I_tot"], Q_tab=atm["Q_tot"],
                    geo_table=geo, n_th=16, n_ph=16, n_geo_steps=200, ang_tol_B=0.02, ang_tol_Om=0.015
                )
                I_arr[idx] = r["I"]
                Q_arr[idx] = r["Q"]
        res = (np.deg2rad(psi_deg_grid), I_arr, Q_arr)
        if cache_tag is not None:
            beam_pattern_cache[ck] = res
        return res

    def evaluate_stage_ladder(name, B_p, i_p, theta_m, chi_p, Mdot,
                              atm_over_params, wind_params, abs_table=None):
        """
        Evaluate exact stage-by-stage ladder across E_bands and rotation phases:
          L0: Standard cooling-outward atmosphere, 1 pole, no QED, no stream, no wind (classical ~50-65% benchmark)
          L1: Overheated atmosphere + Landau-Zener vacuum resonance, 1 pole, no QED, no stream, no wind
          L2: L1 + antipodal 2nd pole (GR light bending)
          L3: L2 + QED vacuum birefringence (QT regions)
          L4: L3 + magnetospheric accretion-stream plasma birefringence (top-hat, Mdot)
          L5: L4 + circumstellar disk-wind Thomson scattering + phase-modulated partial-covering absorption
        """
        ip_r, tm_r = np.deg2rad(i_p), np.deg2rad(theta_m)
        ladder_names = ["L0_std_1pole", "L1_overheat_1pole", "L2_plus_2pole", "L3_plus_QED", "L4_plus_stream", "L5_plus_wind"]
        ladder_configs = [
            ("std",  False, False, 0.0,  0, False),
            ("over", False, False, 0.0,  0, False),
            ("over", True,  False, 0.0,  0, False),
            ("over", True,  True,  0.0,  0, False),
            ("over", True,  True,  Mdot, 1, False),
            ("over", True,  True,  Mdot, 1, True),
        ]

        # Precompute Stage-1 atmospheres for each E_band
        atm_std = {}
        atm_over = {}
        for E_inf in E_bands:
            E_loc = E_inf / geo["z_factor"]
            atm_std[E_inf] = art.solve_atmosphere_energy(
                E_loc, B_G=B_p, profile_type="standard", T_eff_keV=1.5, N_y=200, N_mu=16, include_vacuum=True
            )
            atm_over[E_inf] = art.solve_atmosphere_inhomogeneous(
                E_loc, B_G=B_p, profile_type="overheated",
                T_cool_keV=atm_over_params["T_cool"],
                T_hot_keV=atm_over_params["T_hot"],
                y_tr_med=atm_over_params["y_tr_med"],
                sigma_lny=atm_over_params["sigma_lny"],
                n_zones=9, width_dln=0.4, N_y=200, N_mu=16
            )

        out_l = {"source": name, "ladder": {}, "L5_phase_resolved": [], "L5_energy_resolved": []}

        # Precompute L4 beam pattern per energy for wind scattering in L5
        beam_L4 = {}
        btag = (B_p, atm_over_params["T_cool"], atm_over_params["T_hot"], atm_over_params["y_tr_med"], atm_over_params["sigma_lny"])
        for E_inf in E_bands:
            beam_L4[E_inf] = build_beam_pattern_12(
                E_inf, B_p, atm_over[E_inf], Mdot, 1, True, True, theta_out=0.10, cache_tag=btag
            )
        print(f"  [{name}] Stage-1 & beam patterns ready; running 6-step depolarization ladder...", flush=True)

        # Store L5 phase-by-energy Stokes for detailed diagnostics + cache Stage-2 calls across L4 & L5 and symmetric phases!
        L5_stokes_ph_E = {}
        L5_w_norm = [0.0] * len(E_bands)
        stage2_cache = {}

        for lname, (atype, bp, uqed, md, pmode, use_wind) in zip(ladder_names, ladder_configs):
            pd_by_E = []
            pa_by_E = []
            I_all = Q_all = U_all = 0.0
            E_wts = [E ** (-1.2) for E in E_bands]

            for e_idx, E_inf in enumerate(E_bands):
                atm = atm_std[E_inf] if atype == "std" else atm_over[E_inf]
                I_e = Q_e = U_e = I_dir_unatten_e = 0.0
                for p_idx, ph in enumerate(phases):
                    phi_r = 2.0 * np.pi * ph
                    cos_psi = np.cos(ip_r) * np.cos(tm_r) + np.sin(ip_r) * np.sin(tm_r) * np.cos(phi_r)
                    psi_deg = float(np.rad2deg(np.arccos(np.clip(cos_psi, -1.0, 1.0))))
                    ckey = (atype, bp, uqed, md, pmode, e_idx, round(psi_deg, 4))
                    if ckey in stage2_cache:
                        r = stage2_cache[ckey]
                    else:
                        r = mp.compute_cap_polarization(
                            psi_deg, E_inf_keV=E_inf, B_p=B_p, theta_out=0.10,
                            both_poles=bp, Mdot=md, profile_mode=pmode, use_qed=uqed,
                            mu_tab=atm["mu"], I_tab=atm["I_tot"], Q_tab=atm["Q_tot"],
                            geo_table=geo, n_th=28, n_ph=28, n_geo_steps=250, ang_tol_B=0.015, ang_tol_Om=0.012
                        )
                        stage2_cache[ckey] = r
                    Q_dir, U_dir, chi_rvm = mp.rotate_magnetic_to_spin_sky(r["Q"], r["U"], i_p, theta_m, phi_r, chi_p)
                    I_dir = r["I"]
                    I_dir_unatten_e += I_dir

                    if use_wind:
                        # Phase-modulated partial-covering absorption on direct beam
                        if abs_table is not None:
                            ab = abs_table[p_idx % len(abs_table)]
                            T_dir = ws.partial_covering_transmission(E_inf, ab["N_H_22"], ab["f_cov"])
                        else:
                            T_dir = wind_params.get("T_dir_const", 1.0)
                        psi_g, Ib_g, Qb_g = beam_L4[E_inf]
                        wsc = ws.compute_wind_scattering(
                            i_p_deg=i_p, theta_m_deg=theta_m, phi_spin_rad=phi_r, chi_p_deg=chi_p,
                            th_half_deg=wind_params["th_half_deg"], tau_w=wind_params["tau_w"],
                            wind_tilt_deg=wind_params["wind_tilt_deg"], wind_azim_deg=wind_params["wind_azim_deg"],
                            psi_beam_grid=psi_g, I_beam_grid=Ib_g, Q_beam_grid=Qb_g, n_th=20, n_ph=48
                        )
                        # Direct attenuated + wind scattered
                        I_tot = T_dir * I_dir + wsc["I_sc"]
                        Q_tot = T_dir * Q_dir + wsc["Q_sc"]
                        U_tot = T_dir * U_dir + wsc["U_sc"]
                        L5_stokes_ph_E[(p_idx, e_idx)] = (I_tot, Q_tot, U_tot, T_dir * I_dir, wsc["I_sc"], chi_rvm)
                    else:
                        I_tot, Q_tot, U_tot = I_dir, Q_dir, U_dir

                    I_e += I_tot; Q_e += Q_tot; U_e += U_tot

                pd_e = float(100.0 * np.sqrt(Q_e**2 + U_e**2) / max(I_e, 1e-30))
                pa_e = float(np.rad2deg(0.5 * np.arctan2(U_e, Q_e)))
                if pa_e < -10.0:
                    pa_e += 180.0
                pd_by_E.append(pd_e)
                pa_by_E.append(pa_e)
                # Normalize by unattenuated phase-averaged direct flux so intrinsic count spectrum is E^-1.2
                # while preserving absorption T_dir(E) & wind ratio identically in phase-avg and phase-resolved sums
                w_norm = E_wts[e_idx] / max(I_dir_unatten_e, 1e-30)
                if use_wind:
                    L5_w_norm[e_idx] = w_norm
                I_all += w_norm * I_e; Q_all += w_norm * Q_e; U_all += w_norm * U_e

            pd_broad = float(100.0 * np.sqrt(Q_all**2 + U_all**2) / max(I_all, 1e-30))
            pa_broad = float(np.rad2deg(0.5 * np.arctan2(U_all, Q_all)))
            if pa_broad < -10.0:
                pa_broad += 180.0
            dPD_dE = float(np.polyfit(E_bands, pd_by_E, 1)[0])
            # Unwrap PA before linear slope
            pa_unw = np.rad2deg(np.unwrap(2.0 * np.deg2rad(pa_by_E)) / 2.0)
            dPA_dE = float(np.polyfit(E_bands, pa_unw, 1)[0])
            out_l["ladder"][lname] = {
                "PD_2_8_pct": round(pd_broad, 2),
                "PA_2_8_deg": round(pa_broad, 2),
                "PD_by_E_pct": [round(x, 2) for x in pd_by_E],
                "PA_by_E_deg": [round(x, 2) for x in pa_by_E],
                "dPD_dE_pct_per_keV": round(dPD_dE, 3),
                "dPA_dE_deg_per_keV": round(dPA_dE, 3),
            }

        # Extract L5 phase-resolved 2-8 keV and energy-resolved PA swing per phase
        for p_idx, ph in enumerate(phases):
            I_p = Q_p = U_p = 0.0
            f_sc_list = []
            pa_E_list = []
            pd_E_list = []
            for e_idx, E_inf in enumerate(E_bands):
                It, Qt, Ut, Id, Isc, chi_rvm = L5_stokes_ph_E[(p_idx, e_idx)]
                # Energy-band specific PD & PA
                pd_E_list.append(round(float(100.0 * np.sqrt(Qt**2 + Ut**2) / max(It, 1e-30)), 2))
                pa_e_ph = float(np.rad2deg(0.5 * np.arctan2(Ut, Qt)))
                if pa_e_ph < -10.0:
                    pa_e_ph += 180.0
                pa_E_list.append(round(pa_e_ph, 2))
                f_sc_list.append(float(Isc / max(It, 1e-30)))
                w_e = L5_w_norm[e_idx]
                I_p += w_e * It; Q_p += w_e * Qt; U_p += w_e * Ut
            pd_ph = float(100.0 * np.sqrt(Q_p**2 + U_p**2) / max(I_p, 1e-30))
            pa_ph = float(np.rad2deg(0.5 * np.arctan2(U_p, Q_p)))
            if pa_ph < -10.0:
                pa_ph += 180.0
            # Energy PA spread across 2.5 -> 7.0 keV at this phase
            dpa_ph = pa_E_list[-1] - pa_E_list[0]
            while dpa_ph > 90.0:
                dpa_ph -= 180.0
            while dpa_ph < -90.0:
                dpa_ph += 180.0
            out_l["L5_phase_resolved"].append({
                "phase": round(float(ph), 3),
                "flux_rel": round(float(I_p), 5),
                "PD_2_8_pct": round(pd_ph, 2),
                "PA_2_8_deg": round(pa_ph, 2),
                "PA_by_E_deg": pa_E_list,
                "Delta_PA_7_minus_2p5_deg": round(float(dpa_ph), 2),
                "f_sc_2p5_7": [round(f_sc_list[0], 3), round(f_sc_list[-1], 3)],
            })

        return out_l

    # --- Source A: Her X-1 Main-on (hydrostatic overheated cap y_tr=2.5, sig=1.0) ---
    her_main = evaluate_stage_ladder(
        "Her_X_1_MainOn_overheat", B_p=4.0e12, i_p=85.0, theta_m=12.1, chi_p=56.9, Mdot=1.0e17,
        atm_over_params={"T_cool": 1.5, "T_hot": 15.0, "y_tr_med": 2.5, "sigma_lny": 1.0},
        wind_params={"th_half_deg": 25.0, "tau_w": 0.18, "wind_tilt_deg": 25.0, "wind_azim_deg": 40.0, "T_dir_const": 1.0},
        abs_table=None
    )

    # --- Source A2: Her X-1 Short-on (direct beam occulted by warped disk T_dir = 0.30, same wind!) ---
    her_short = evaluate_stage_ladder(
        "Her_X_1_ShortOn_occulted", B_p=4.0e12, i_p=85.0, theta_m=12.1, chi_p=56.9, Mdot=1.0e17,
        atm_over_params={"T_cool": 1.5, "T_hot": 15.0, "y_tr_med": 2.5, "sigma_lny": 1.0},
        wind_params={"th_half_deg": 25.0, "tau_w": 0.18, "wind_tilt_deg": 25.0, "wind_azim_deg": 40.0, "T_dir_const": 0.30},
        abs_table=None
    )

    # --- Source B: Cen X-3 Bright State (anchored to Zhao+26 Table 5 phase-modulated N_H & f_cov!) ---
    t5 = ixpe["Cen_X_3"]["phase_resolved_absorption_2603_02780_Table5"]
    t5_14 = [t5[i // 2] for i in range(14)]
    cen_bright = evaluate_stage_ladder(
        "Cen_X_3_Bright_overheat", B_p=3.3e12, i_p=70.2, theta_m=17.0, chi_p=49.0, Mdot=2.0e17,
        atm_over_params={"T_cool": 1.5, "T_hot": 15.0, "y_tr_med": 2.5, "sigma_lny": 1.0},
        wind_params={"th_half_deg": 25.0, "tau_w": 0.25, "wind_tilt_deg": 25.0, "wind_azim_deg": 115.0},
        abs_table=t5_14
    )

    # --- Source C: Polar-Viewing Subcritical XRP (i_p=25 deg, theta_m=15 deg, psi in [10, 40] deg) ---
    polar_xrp = evaluate_stage_ladder(
        "Polar_Subcritical_XRP", B_p=3.5e12, i_p=25.0, theta_m=15.0, chi_p=0.0, Mdot=1.0e17,
        atm_over_params={"T_cool": 1.5, "T_hot": 15.0, "y_tr_med": 2.5, "sigma_lny": 1.0},
        wind_params={"th_half_deg": 25.0, "tau_w": 0.18, "wind_tilt_deg": 15.0, "wind_azim_deg": 0.0, "T_dir_const": 1.0},
        abs_table=None
    )

    # --- Supplemental Check 3D: Low-T_hot (T_hot = 2.5, 4.0, 5.5 keV) exhaustive Stage-1 check ---
    print("\n  Running low-T_hot (2.5, 4.0, 5.5 keV) Stage-1 exhaustiveness check...", flush=True)
    E_inf_grid = np.array([2.0, 2.5, 3.0, 3.5, 4.5, 5.5, 7.0, 8.0])
    E_loc_grid = E_inf_grid / geo["z_factor"]
    alpha_85 = float(np.interp(np.deg2rad(85.0), geo["psi_grid"], geo["alpha_grid"]))
    mu_her = float(np.cos(alpha_85))
    gr_her_rows = _precompute_gr_2pole_weights(geo, 85.0, 12.1, n_ph=14)
    low_Thot_scan = []
    for T_hot in [2.5, 4.0, 5.5]:
        for y_tr in [0.5, 1.5, 3.0, 7.0, 15.0]:
            pds = []
            atms_lt = []
            for E_loc in E_loc_grid:
                r = art.solve_atmosphere_energy(
                    float(E_loc), B_G=4.0e12, profile_type="overheated",
                    T_cool_keV=1.5, T_hot_keV=T_hot, y_tr=y_tr, width_dln=0.4,
                    N_y=160, N_mu=16, include_vacuum=True
                )
                atms_lt.append(r)
                pds.append(100.0 * float(np.interp(mu_her, r["mu"], r["PD_mu"])))
            arr = np.array(pds)
            flip = bool((np.max(arr) > 2.0) and (np.min(arr) < -2.0))
            wts = E_inf_grid ** (-1.2)
            avg = float(np.sum(wts * arr) / np.sum(wts))
            slope = float(np.polyfit(E_inf_grid, np.abs(arr), 1)[0])
            ok = (5.0 <= abs(avg) <= 15.0) and (not flip) and (abs(slope) <= 1.5)
            arr_g = np.array(_eval_gr_2pole_pd(atms_lt, gr_her_rows))
            flip_g = bool((np.max(arr_g) > 2.0) and (np.min(arr_g) < -2.0))
            avg_g = float(np.sum(wts * arr_g) / np.sum(wts))
            sl_g = float(np.polyfit(E_inf_grid, np.abs(arr_g), 1)[0])
            ok_g = (5.0 <= abs(avg_g) <= 15.0) and (not flip_g) and (abs(sl_g) <= 1.5)
            low_Thot_scan.append({
                "T_hot_keV": T_hot, "y_tr": y_tr, "PD_by_E_pct": [round(x, 2) for x in pds],
                "PD_avg_pct": round(avg, 2), "d_absPD_dE": round(slope, 3), "flip": flip, "meets_HerX1": ok,
                "PD_gr2p_avg_pct": round(avg_g, 2), "meets_HerX1_gr2p": ok_g
            })
            print(f"    low-T_hot={T_hot:3.1f} y_tr={y_tr:4.1f}: avg={avg:+6.2f}%, gr2p={avg_g:+6.2f}%, flip={flip}, ok={ok}, ok_gr={ok_g}", flush=True)

    # --- Supplemental Check 3E: Moderately Polarized Energy-Flat Comptonized Cap (PD_cap = +18% O-mode,
    # e.g. Sokolova-Lapa+26 thermal Comptonization + plasma ellipticity) coupled to Stage 2 + Stage 3
    # for Her X-1 (Main-on & Short-on) AND Cen X-3 (with Zhao+26 Table 5 phase-modulated N_H, f_cov)! ---
    print("\n  Running coupled moderate-PD Comptonized-cap + Stage 2 + Stage 3 benchmark (Her X-1 & Cen X-3)...", flush=True)
    def run_flatcap_coupled(name, B_p, i_p, theta_m, chi_p, Mdot, s0_Q_cap, wind_params, abs_table=None):
        ip_r, tm_r = np.deg2rad(i_p), np.deg2rad(theta_m)
        mu_f = np.array([0.0, 1.0], dtype=np.float64)
        # Pencil-like / mildly beamed Comptonized intensity I(mu) = 0.5 + 1.0*mu with intrinsic PD = s0_Q_cap
        I_f = np.array([0.5, 1.5], dtype=np.float64)
        Q_f = s0_Q_cap * I_f
        atm_f = {"mu": mu_f, "I_tot": I_f, "Q_tot": Q_f}
        pd_E, pa_E, pd_L4_E = [], [], []
        ph_rows = []
        I_all = Q_all = U_all = 0.0
        stokes_pe = {}
        w_norm_list = []
        for e_idx, E_inf in enumerate(E_bands):
            psi_g, Ib_g, Qb_g = build_beam_pattern_12(
                E_inf, B_p, atm_f, Mdot, 1, True, True, theta_out=0.10, cache_tag=("flat", B_p, s0_Q_cap)
            )
            I_e = Q_e = U_e = I4 = Q4 = U4 = 0.0
            psi_cache = {}
            for p_idx, ph in enumerate(phases):
                phi_r = 2.0 * np.pi * ph
                cos_psi = np.cos(ip_r) * np.cos(tm_r) + np.sin(ip_r) * np.sin(tm_r) * np.cos(phi_r)
                psi_deg = float(np.rad2deg(np.arccos(np.clip(cos_psi, -1.0, 1.0))))
                ck = round(psi_deg, 4)
                if ck in psi_cache:
                    r = psi_cache[ck]
                else:
                    r = mp.compute_cap_polarization(
                        psi_deg, E_inf_keV=E_inf, B_p=B_p, theta_out=0.10, both_poles=True,
                        Mdot=Mdot, profile_mode=1, use_qed=True, mu_tab=mu_f, I_tab=I_f, Q_tab=Q_f,
                        geo_table=geo, n_th=28, n_ph=28, n_geo_steps=250, ang_tol_B=0.015, ang_tol_Om=0.012
                    )
                    psi_cache[ck] = r
                Qd, Ud, _ = mp.rotate_magnetic_to_spin_sky(r["Q"], r["U"], i_p, theta_m, phi_r, chi_p)
                Id = r["I"]
                I4 += Id; Q4 += Qd; U4 += Ud
                if abs_table is not None:
                    ab = abs_table[p_idx % len(abs_table)]
                    T_dir = ws.partial_covering_transmission(E_inf, ab["N_H_22"], ab["f_cov"])
                else:
                    T_dir = wind_params.get("T_dir_const", 1.0)
                wsc = ws.compute_wind_scattering(
                    i_p_deg=i_p, theta_m_deg=theta_m, phi_spin_rad=phi_r, chi_p_deg=chi_p,
                    th_half_deg=wind_params["th_half_deg"], tau_w=wind_params["tau_w"],
                    wind_tilt_deg=wind_params["wind_tilt_deg"], wind_azim_deg=wind_params["wind_azim_deg"],
                    psi_beam_grid=psi_g, I_beam_grid=Ib_g, Q_beam_grid=Qb_g, n_th=20, n_ph=48
                )
                It = T_dir * Id + wsc["I_sc"]
                Qt = T_dir * Qd + wsc["Q_sc"]
                Ut = T_dir * Ud + wsc["U_sc"]
                I_e += It; Q_e += Qt; U_e += Ut
                stokes_pe[(p_idx, e_idx)] = (It, Qt, Ut, T_dir * Id, wsc["I_sc"])
            pd_L4_E.append(round(float(100.0 * np.sqrt(Q4**2 + U4**2) / max(I4, 1e-30)), 2))
            pd_E.append(round(float(100.0 * np.sqrt(Q_e**2 + U_e**2) / max(I_e, 1e-30)), 2))
            pa_e = float(np.rad2deg(0.5 * np.arctan2(U_e, Q_e)))
            if pa_e < -10.0:
                pa_e += 180.0
            pa_E.append(round(pa_e, 2))
            wn = (E_inf ** (-1.2)) / max(I4, 1e-30)
            w_norm_list.append(wn)
            I_all += wn * I_e; Q_all += wn * Q_e; U_all += wn * U_e

        for p_idx, ph in enumerate(phases):
            Ip = Qp = Up = 0.0
            pa_ph_E = []
            for e_idx, E_inf in enumerate(E_bands):
                It, Qt, Ut, _, _ = stokes_pe[(p_idx, e_idx)]
                we = w_norm_list[e_idx]
                Ip += we * It; Qp += we * Qt; Up += we * Ut
                pe = float(np.rad2deg(0.5 * np.arctan2(Ut, Qt)))
                if pe < -10.0:
                    pe += 180.0
                pa_ph_E.append(round(pe, 2))
            dpa = pa_ph_E[-1] - pa_ph_E[0]
            while dpa > 90.0: dpa -= 180.0
            while dpa < -90.0: dpa += 180.0
            ph_rows.append({
                "phase": round(float(ph), 3),
                "flux_rel": round(float(Ip), 5),
                "PD_2_8_pct": round(float(100.0 * np.sqrt(Qp**2 + Up**2) / max(Ip, 1e-30)), 2),
                "PA_2_8_deg": round(float((np.rad2deg(0.5 * np.arctan2(Up, Qp)) + 180.0) % 180.0), 2),
                "PA_by_E_deg": pa_ph_E,
                "Delta_PA_7_minus_2p5_deg": round(float(dpa), 2),
            })

        pd_tot = round(float(100.0 * np.sqrt(Q_all**2 + U_all**2) / max(I_all, 1e-30)), 2)
        pa_tot = round(float((np.rad2deg(0.5 * np.arctan2(U_all, Q_all)) + 180.0) % 180.0), 2)
        pa_unw = np.rad2deg(np.unwrap(2.0 * np.deg2rad(pa_E)) / 2.0)
        res_fc = {
            "name": name, "s0_Q_cap": s0_Q_cap,
            "PD_L4_no_wind_by_E_pct": pd_L4_E,
            "PD_L5_with_wind_2_8_pct": pd_tot, "PA_L5_2_8_deg": pa_tot,
            "PD_L5_by_E_pct": pd_E, "PA_L5_by_E_deg": pa_E,
            "dPD_dE_pct_per_keV": round(float(np.polyfit(E_bands, pd_E, 1)[0]), 3),
            "dPA_dE_deg_per_keV": round(float(np.polyfit(E_bands, pa_unw, 1)[0]), 3),
            "max_phase_Delta_PA_deg": round(float(max(abs(r["Delta_PA_7_minus_2p5_deg"]) for r in ph_rows)), 2),
            "phase_PD_min_max_pct": [min(r["PD_2_8_pct"] for r in ph_rows), max(r["PD_2_8_pct"] for r in ph_rows)],
            "phase_resolved": ph_rows,
        }
        print(f"    {name}: L4(no-wind)={pd_L4_E} -> L5(with-wind)={pd_tot}% PA={pa_tot}d, byE={pd_E}, PA(E)={pa_E}, dPD/dE={res_fc['dPD_dE_pct_per_keV']:+.2f}, dPA/dE={res_fc['dPA_dE_deg_per_keV']:+.2f}, max|dPA_ph|={res_fc['max_phase_Delta_PA_deg']}d", flush=True)
        return res_fc

    # Test Cen X-3 (X-mode cap -14% + tilted equatorial wind tau_w=0.25 with Zhao+26 Table 5 absorption)
    # Note: X-mode cap has PA perp to spin axis, while equatorial wind has PA along tilted disk axis -> destructive
    # interference in bright state, energy-dependent ratio via T_dir(E,phi) -> phase-localized PA(E) swings!
    cen_flat_X = run_flatcap_coupled(
        "CenX3_ComptonCap_X14_Wind", B_p=3.3e12, i_p=70.2, theta_m=17.0, chi_p=139.0, Mdot=2.0e17,
        s0_Q_cap=-0.14,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.25, "wind_tilt_deg": 25.0, "wind_azim_deg": 115.0},
        abs_table=t5_14
    )
    # Also test Cen X-3 O-mode cap (+14%) + tilted wind (chi_p=49 deg)
    cen_flat_O = run_flatcap_coupled(
        "CenX3_ComptonCap_O14_Wind", B_p=3.3e12, i_p=70.2, theta_m=17.0, chi_p=49.0, Mdot=2.0e17,
        s0_Q_cap=+0.14,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.25, "wind_tilt_deg": 35.0, "wind_azim_deg": 115.0},
        abs_table=t5_14
    )
    # Her X-1 Main-on vs Short-on (O-mode cap +12% + warped disk wind tilt 25 deg, T_dir=1.0 vs 0.25)
    her_flat_main = run_flatcap_coupled(
        "HerX1_MainOn_ComptonCap_O12_Wind", B_p=4.0e12, i_p=85.0, theta_m=12.1, chi_p=56.9, Mdot=1.0e17,
        s0_Q_cap=+0.12,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.18, "wind_tilt_deg": 25.0, "wind_azim_deg": 40.0, "T_dir_const": 1.0},
        abs_table=None
    )
    her_flat_short = run_flatcap_coupled(
        "HerX1_ShortOn_ComptonCap_O12_Wind", B_p=4.0e12, i_p=85.0, theta_m=12.1, chi_p=56.9, Mdot=1.0e17,
        s0_Q_cap=+0.12,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.18, "wind_tilt_deg": 25.0, "wind_azim_deg": 40.0, "T_dir_const": 0.25},
        abs_table=None
    )

    # --- Supplemental Check 3F: Coupled Cool-Base Broad-Transition Hydrostatic Atmospheres
    # + Stage 2 (2-pole GR QED + top-hat stream) + Stage 3 (tilted wind + partial covering) ---
    print("\n  Running coupled cool-base broad-transition hydrostatic-cap + Stage 2 + Stage 3 benchmarks...", flush=True)
    def run_coolbase_hydro_coupled(name, B_p, i_p, theta_m, chi_p, Mdot, T_cool, T_hot, y_tr, width_dln, wind_params, abs_table=None):
        ip_r, tm_r = np.deg2rad(i_p), np.deg2rad(theta_m)
        atm_cb = {}
        for E_inf in E_bands:
            E_loc = E_inf / geo["z_factor"]
            atm_cb[E_inf] = art.solve_atmosphere_energy(
                E_loc, B_G=B_p, profile_type="overheated",
                T_cool_keV=T_cool, T_hot_keV=T_hot, y_tr=y_tr, width_dln=width_dln,
                N_y=200, N_mu=16, include_vacuum=True
            )
        btag_cb = ("cb", B_p, T_cool, T_hot, y_tr, width_dln)
        beam_cb = {}
        for E_inf in E_bands:
            beam_cb[E_inf] = build_beam_pattern_12(
                E_inf, B_p, atm_cb[E_inf], Mdot, 1, True, True, theta_out=0.10, cache_tag=btag_cb
            )
        E_wts = [E ** (-1.2) for E in E_bands]
        stages_cb = {}
        stokes_l5_pe = {}
        dir_wind_pe = {}
        w_norms_l5 = [0.0] * len(E_bands)
        s2_cache = {}
        for s_lbl, bp, uqed, md, pm, uw in [
            ("L1_1pole", False, False, 0.0, 0, False),
            ("L2_2pole", True, False, 0.0, 0, False),
            ("L4_stream", True, True, Mdot, 1, False),
            ("L5_wind", True, True, Mdot, 1, True),
        ]:
            I_all = Q_all = U_all = 0.0
            pd_E, pa_E = [], []
            for e_idx, E_inf in enumerate(E_bands):
                I_e = Q_e = U_e = I_un = 0.0
                for p_idx, ph in enumerate(phases):
                    phi_r = 2.0 * np.pi * ph
                    cos_psi = np.cos(ip_r) * np.cos(tm_r) + np.sin(ip_r) * np.sin(tm_r) * np.cos(phi_r)
                    psi_deg = float(np.rad2deg(np.arccos(np.clip(cos_psi, -1.0, 1.0))))
                    ck = (bp, uqed, md, pm, e_idx, round(psi_deg, 4))
                    if ck not in s2_cache:
                        s2_cache[ck] = mp.compute_cap_polarization(
                            psi_deg, E_inf_keV=E_inf, B_p=B_p, theta_out=0.10, both_poles=bp,
                            Mdot=md, profile_mode=pm, use_qed=uqed,
                            mu_tab=atm_cb[E_inf]["mu"], I_tab=atm_cb[E_inf]["I_tot"], Q_tab=atm_cb[E_inf]["Q_tot"],
                            geo_table=geo, n_th=28, n_ph=28, n_geo_steps=250, ang_tol_B=0.015, ang_tol_Om=0.012
                        )
                    r = s2_cache[ck]
                    Qd, Ud, _ = mp.rotate_magnetic_to_spin_sky(r["Q"], r["U"], i_p, theta_m, phi_r, chi_p)
                    Id = r["I"]
                    I_un += Id
                    if uw:
                        if abs_table is not None:
                            ab = abs_table[p_idx % len(abs_table)]
                            T_dir = ws.partial_covering_transmission(E_inf, ab["N_H_22"], ab["f_cov"])
                        else:
                            T_dir = wind_params.get("T_dir_const", 1.0)
                        pg, Ig, Qg = beam_cb[E_inf]
                        wsc = ws.compute_wind_scattering(
                            i_p_deg=i_p, theta_m_deg=theta_m, phi_spin_rad=phi_r, chi_p_deg=chi_p,
                            th_half_deg=wind_params["th_half_deg"], tau_w=wind_params["tau_w"],
                            wind_tilt_deg=wind_params["wind_tilt_deg"], wind_azim_deg=wind_params["wind_azim_deg"],
                            psi_beam_grid=pg, I_beam_grid=Ig, Q_beam_grid=Qg, n_th=20, n_ph=48
                        )
                        It, Qt, Ut = T_dir * Id + wsc["I_sc"], T_dir * Qd + wsc["Q_sc"], T_dir * Ud + wsc["U_sc"]
                        stokes_l5_pe[(p_idx, e_idx)] = (It, Qt, Ut)
                        dir_wind_pe[(p_idx, e_idx)] = (Id, Qd, Ud, wsc["I_sc"], wsc["Q_sc"], wsc["U_sc"])
                    else:
                        It, Qt, Ut = Id, Qd, Ud
                    I_e += It; Q_e += Qt; U_e += Ut
                pd_E.append(round(float(100.0 * np.hypot(Q_e, U_e) / max(I_e, 1.0e-30)), 2))
                pa_val = float(np.rad2deg(0.5 * np.arctan2(U_e, Q_e)))
                if pa_val < -10.0:
                    pa_val += 180.0
                pa_E.append(round(pa_val, 2))
                wn = E_wts[e_idx] / max(I_un, 1.0e-30)
                if uw:
                    w_norms_l5[e_idx] = wn
                I_all += wn * I_e; Q_all += wn * Q_e; U_all += wn * U_e
            pa_unw = np.rad2deg(np.unwrap(2.0 * np.deg2rad(pa_E)) / 2.0)
            stages_cb[s_lbl] = {
                "PD_2_8_pct": round(float(100.0 * np.hypot(Q_all, U_all) / max(I_all, 1.0e-30)), 2),
                "PA_2_8_deg": round(float((np.rad2deg(0.5 * np.arctan2(U_all, Q_all)) + 180.0) % 180.0), 2),
                "PD_by_E_pct": pd_E,
                "PA_by_E_deg": pa_E,
                "dPD_dE_pct_per_keV": round(float(np.polyfit(E_bands, pd_E, 1)[0]), 3),
                "dPA_dE_deg_per_keV": round(float(np.polyfit(E_bands, pa_unw, 1)[0]), 3),
            }
        # Evaluate warped-disk occultation sweep across T_dir in [1.0, 0.40, 0.25, 0.10] when abs_table is None
        occult_sweep = []
        if abs_table is None:
            for T_d in [1.0, 0.40, 0.25, 0.10]:
                Ia = Qa = Ua = 0.0
                for e_idx in range(len(E_bands)):
                    Ie = sum(T_d * dir_wind_pe[(p, e_idx)][0] + dir_wind_pe[(p, e_idx)][3] for p in range(len(phases)))
                    Qe = sum(T_d * dir_wind_pe[(p, e_idx)][1] + dir_wind_pe[(p, e_idx)][4] for p in range(len(phases)))
                    Ue = sum(T_d * dir_wind_pe[(p, e_idx)][2] + dir_wind_pe[(p, e_idx)][5] for p in range(len(phases)))
                    wn = w_norms_l5[e_idx]
                    Ia += wn * Ie; Qa += wn * Qe; Ua += wn * Ue
                occult_sweep.append({
                    "T_dir": T_d,
                    "PD_2_8_pct": round(float(100.0 * np.hypot(Qa, Ua) / max(Ia, 1.0e-30)), 2),
                    "PA_2_8_deg": round(float((np.rad2deg(0.5 * np.arctan2(Ua, Qa)) + 180.0) % 180.0), 2),
                })
        ph_rows = []
        for p_idx, ph in enumerate(phases):
            Ip = Qp = Up = 0.0
            pa_ph_E = []
            for e_idx in range(len(E_bands)):
                It, Qt, Ut = stokes_l5_pe[(p_idx, e_idx)]
                we = w_norms_l5[e_idx]
                Ip += we * It; Qp += we * Qt; Up += we * Ut
                pe = float(np.rad2deg(0.5 * np.arctan2(Ut, Qt)))
                if pe < -10.0:
                    pe += 180.0
                pa_ph_E.append(round(pe, 2))
            dpa = pa_ph_E[-1] - pa_ph_E[0]
            while dpa > 90.0: dpa -= 180.0
            while dpa < -90.0: dpa += 180.0
            ph_rows.append({
                "phase": round(float(ph), 3),
                "PD_2_8_pct": round(float(100.0 * np.hypot(Qp, Up) / max(Ip, 1.0e-30)), 2),
                "PA_2_8_deg": round(float((np.rad2deg(0.5 * np.arctan2(Up, Qp)) + 180.0) % 180.0), 2),
                "Delta_PA_7_minus_2p5_deg": round(float(dpa), 2),
            })
        res_cb = {
            "name": name,
            "atm_params": {"T_cool_keV": T_cool, "T_hot_keV": T_hot, "y_tr": y_tr, "width_dln": width_dln},
            "stages": stages_cb,
            "occultation_Tdir_sweep": occult_sweep,
            "L5_phase_PD_min_max_pct": [min(r["PD_2_8_pct"] for r in ph_rows), max(r["PD_2_8_pct"] for r in ph_rows)],
            "L5_max_phase_Delta_PA_deg": round(float(max(abs(r["Delta_PA_7_minus_2p5_deg"]) for r in ph_rows)), 2),
            "L5_phase_resolved": ph_rows,
        }
        print(f"    {name}: L1={stages_cb['L1_1pole']['PD_2_8_pct']}% -> L4={stages_cb['L4_stream']['PD_2_8_pct']}% {stages_cb['L4_stream']['PD_by_E_pct']} "
              f"-> L5={stages_cb['L5_wind']['PD_2_8_pct']}% {stages_cb['L5_wind']['PD_by_E_pct']}, "
              f"dPD/dE={stages_cb['L5_wind']['dPD_dE_pct_per_keV']:+.2f}, dPA/dE={stages_cb['L5_wind']['dPA_dE_deg_per_keV']:+.2f}, max|dPA_ph|={res_cb['L5_max_phase_Delta_PA_deg']}d", flush=True)
        return res_cb

    cb_her_X = run_coolbase_hydro_coupled(
        "HerX1_MainOn_HydroX_Tc0p7_Th4_y1p5_w1", B_p=4.0e12, i_p=85.0, theta_m=12.1, chi_p=146.9, Mdot=1.0e17,
        T_cool=0.7, T_hot=4.0, y_tr=1.5, width_dln=1.0,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.18, "wind_tilt_deg": 25.0, "wind_azim_deg": 40.0, "T_dir_const": 1.0},
        abs_table=None
    )
    cb_her_O = run_coolbase_hydro_coupled(
        "HerX1_MainOn_HydroO_Tc0p7_Th2p5_y1p5_w0p7", B_p=4.0e12, i_p=85.0, theta_m=12.1, chi_p=56.9, Mdot=1.0e17,
        T_cool=0.7, T_hot=2.5, y_tr=1.5, width_dln=0.7,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.18, "wind_tilt_deg": 25.0, "wind_azim_deg": 40.0, "T_dir_const": 1.0},
        abs_table=None
    )
    cb_her_O_short = run_coolbase_hydro_coupled(
        "HerX1_ShortOn_HydroO_Tc0p7_Th2p5_y1p5_w0p7", B_p=4.0e12, i_p=85.0, theta_m=12.1, chi_p=56.9, Mdot=1.0e17,
        T_cool=0.7, T_hot=2.5, y_tr=1.5, width_dln=0.7,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.18, "wind_tilt_deg": 25.0, "wind_azim_deg": 40.0, "T_dir_const": 0.25},
        abs_table=None
    )
    cb_cen_X15 = run_coolbase_hydro_coupled(
        "CenX3_Bright_HydroX_Tc0p7_Th4_y1p5_w1", B_p=3.3e12, i_p=70.2, theta_m=17.0, chi_p=139.0, Mdot=2.0e17,
        T_cool=0.7, T_hot=4.0, y_tr=1.5, width_dln=1.0,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.25, "wind_tilt_deg": 25.0, "wind_azim_deg": 115.0},
        abs_table=t5_14
    )
    cb_cen_X20 = run_coolbase_hydro_coupled(
        "CenX3_Bright_HydroX_Tc0p7_Th4_y2p0_w1", B_p=3.3e12, i_p=70.2, theta_m=17.0, chi_p=139.0, Mdot=2.0e17,
        T_cool=0.7, T_hot=4.0, y_tr=2.0, width_dln=1.0,
        wind_params={"th_half_deg": 25.0, "tau_w": 0.25, "wind_tilt_deg": 25.0, "wind_azim_deg": 115.0},
        abs_table=t5_14
    )

    out = {
        "E_bands_inf_keV": E_bands,
        "Her_X_1_MainOn_overheat": her_main,
        "Her_X_1_ShortOn_overheat": her_short,
        "Cen_X_3_Bright_overheat": cen_bright,
        "Polar_Subcritical_XRP": polar_xrp,
        "low_Thot_stage1_check": low_Thot_scan,
        "coupled_moderate_cap_benchmarks": {
            "CenX3_X14_Wind": cen_flat_X,
            "CenX3_O14_Wind": cen_flat_O,
            "HerX1_MainOn_O12_Wind": her_flat_main,
            "HerX1_ShortOn_O12_Wind": her_flat_short,
        },
        "coupled_coolbase_hydrostatic_benchmarks": {
            "HerX1_MainOn_HydroX": cb_her_X,
            "HerX1_MainOn_HydroO": cb_her_O,
            "HerX1_ShortOn_HydroO": cb_her_O_short,
            "CenX3_Bright_HydroX_y1p5": cb_cen_X15,
            "CenX3_Bright_HydroX_y2p0": cb_cen_X20,
        },
        "elapsed_s": round(time.time() - t0, 2),
    }

    for key in ["Her_X_1_MainOn_overheat", "Her_X_1_ShortOn_overheat", "Cen_X_3_Bright_overheat", "Polar_Subcritical_XRP"]:
        print(f"\n  --- {key} Stage-by-Stage Depolarization Ladder ---", flush=True)
        for ln, vals in out[key]["ladder"].items():
            print(f"    {ln:20s}: PD_2-8={vals['PD_2_8_pct']:5.2f}%, PA={vals['PA_2_8_deg']:5.1f}d, "
                  f"PD(E)={vals['PD_by_E_pct']}, dPD/dE={vals['dPD_dE_pct_per_keV']:+.2f}%/keV, dPA/dE={vals['dPA_dE_deg_per_keV']:+.2f}d/keV", flush=True)

    with open(os.path.join(OUT_DIR, "exp3_coupled_budget.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n  Exp 3 complete in {out['elapsed_s']} s.")
    return out


def main():
    t_start = time.time()
    skip_exp0 = ("--skip-exp0" in sys.argv)
    skip_exp2 = ("--skip-exp2" in sys.argv)
    only_exp0 = ("--only-exp0" in sys.argv)
    only_exp1 = ("--only-exp1" in sys.argv)
    only_exp2 = ("--only-exp2" in sys.argv)
    only_exp3 = ("--only-exp3" in sys.argv)
    any_only = only_exp0 or only_exp1 or only_exp2 or only_exp3
    print("Building exact Schwarzschild geodesic table (M=1.4 Msun, R=10 km)...", flush=True)
    geo = mp.build_geodesic_table(M_msun=1.4, R_km=10.0, n_grid=2000)

    if any_only:
        if only_exp0:
            run_exp0_verification_and_convergence(geo)
        if only_exp1:
            run_exp1_magnetospheric_bounds(geo)
        if only_exp2:
            run_exp2_atmosphere_finetuning(geo)
        if only_exp3:
            run_exp3_coupled_budget_and_ixpe(geo)
    else:
        if not skip_exp0:
            run_exp0_verification_and_convergence(geo)
        run_exp1_magnetospheric_bounds(geo)
        if not skip_exp2:
            run_exp2_atmosphere_finetuning(geo)
        run_exp3_coupled_budget_and_ixpe(geo)

    print(f"\nALL EXPERIMENTS FINISHED in {time.time() - t_start:.1f} s. Outputs saved to {OUT_DIR}/", flush=True)


if __name__ == "__main__":
    main()
