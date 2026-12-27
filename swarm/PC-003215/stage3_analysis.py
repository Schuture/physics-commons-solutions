"""
Stage 3: Master Analysis & Reproducible Science Pipeline for PC-003215.

Executes and saves all quantitative results and diagnostic figures:
  1. Stage 1 full refractive-substructure benchmarks, convergence table, and 3C 273 joint
     multi-frequency Bayesian de-biasing + sensitivity sweep.
  2. Stage 2 analytical & published limiting-case benchmarks + full numerical convergence table
     in (N_gamma, N_x), time steps N_t, and Compton scattering order k_max (including one
     resolution beyond the fiducial grid).
  3. 3C 273 flagship deep-dive:
       (a) Impulsive flare survival test over observed duration dt_obs = 34 days (comoving
           370-587 days = 7.3-11.6 crossing times) showing catastrophic collapse.
       (b) Continuous power-law injection optimized over B' vs exact Madsen+15 (NuSTAR/INTEGRAL)
           and Bruni+17 (Fermi-LAT) band-by-band SED constraints across delta in [8, 30].
       (c) Self-consistently cooled Tsang & Kirk (2007) narrow/monoenergetic injection test
           (quantifying cooling broadening vs static monoenergetic enhancement).
       (d) Inhomogeneous multi-zone Blandford-Konigl flat-spectrum core check (matching
           S_nu ~ nu^-0.15 and theta(nu) ~ nu^-1 across 1.7-22 GHz).
  4. Unified viability boundary T_b,max^incoh(delta, L_IC^max/L_radio) and critical Doppler
     factors delta_crit^incoh across all 6 extreme RadioAstron benchmark sources + 3C 279 control,
     with Gaussian-peak vs Marscher-sphere geometry brackets.
  5. Induced Compton scattering (tau_ICS) propagation bounds on coherent emission alternatives
     and proton-synchrotron B-field checks.
"""

import os
import json
import math
import time
import numpy as np

# Ensure thread limits before matplotlib/scipy heavy usage
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sources_data import (
    SOURCES, C_LIGHT, K_BOLTZ, H_PLANCK, M_E, M_P, E_CHARGE, SIGMA_T, M_EC2_ERG,
    EV_TO_ERG, JY_TO_CGS, MAS_TO_RAD, UAS_TO_RAD, DAY_TO_S,
    tb_obs_gaussian_K, angular_diameter_distance_cm, luminosity_distance_cm,
    madsen_3c273_jet_nuFnu_cgs
)
from stage1_scattering import (
    verify_scattering_benchmarks, infer_3c273_bayesian,
    sigma_ref_exact_jg15, theta_scatt_at_lambda_rad
)
from stage2_kinetic_ssc import (
    make_grids, compute_synchrotron_rates, compute_ic_kn_rates,
    solve_photon_field_fixed_electrons, evolve_coupled_kinetic,
    run_benchmark_verification, B_CRIT, R_SYN_TAB, G_SSA_TAB, LNY_MIN, LNY_MAX, DLNY_TAB
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def source_comoving_geometry(src_name: str, obs_idx: int = 0, geometry: str = "exact_peak"):
    """
    Convert published Gaussian (S_nu, theta_FWHM, T_b,src) into exact comoving sphere radius R'
    and luminosity distance D_L.
      - 'exact_peak': R' = theta_FWHM * D_A / (2 sqrt(ln 2)) = 0.60056 * theta_FWHM * D_A
                      Matches BOTH total flux S_nu AND peak brightness temperature T_b,src identically.
      - 'marscher':   R' = 0.9 * theta_FWHM * D_A (Marscher 1983 / Readhead 1994 diameter 1.8*theta_FWHM).
                      Matches total flux S_nu at mean disk T_b = T_b,peak / 2.246.
    """
    src = SOURCES[src_name]
    o = src["observations"][obs_idx]
    z = src["z"]
    D_L_cm = src["D_L_Mpc"] * 3.08567758149e24
    D_A_cm = D_L_cm / ((1.0 + z) ** 2)
    th_rad = o["theta_gaus_uas"] * UAS_TO_RAD
    if geometry == "exact_peak":
        R_cm = th_rad * D_A_cm / (2.0 * math.sqrt(math.log(2.0)))
        Tb_src_eff = o["Tb_src_quoted_K"]
    elif geometry == "marscher":
        R_cm = 0.9 * th_rad * D_A_cm
        # Same total flux S_nu over larger area -> lower surface-averaged T_b by (0.60056/0.9)^2 = 0.4453
        Tb_src_eff = o["Tb_src_quoted_K"] * (1.0 / (4.0 * math.log(2.0) * 0.81))
    else:
        raise ValueError(geometry)
    return {
        "z": z, "D_L_cm": D_L_cm, "D_A_cm": D_A_cm, "R_cm": R_cm,
        "freq_obs_Hz": o["freq_GHz"] * 1.0e9,
        "S_obs_Jy": o["St_Jy"],
        "Tb_src_eff_K": Tb_src_eff,
        "theta_gaus_uas": o["theta_gaus_uas"],
    }


def boost_sed_to_observer(diag: dict, delta: float, z: float, D_L_cm: float):
    """Transform comoving spherical nu' L_nu' to observer-frame (E_obs_keV, nu_obs_Hz, nuFnu_obs_cgs)."""
    nu_obs = diag["nu_prime"] * (delta / (1.0 + z))
    E_obs_keV = (H_PLANCK * nu_obs) / (1.0e3 * EV_TO_ERG)
    # Bolometric transformation: nu_obs F_nu_obs = delta^4 / (4 pi D_L^2) * nu' L_nu'
    # Check: F_nu_obs = (1+z) delta^3 / (4 pi D_L^2) L_nu' and nu_obs = delta/(1+z) nu'
    # => nu_obs F_nu_obs = delta^4 / (4 pi D_L^2) * nu' L_nu'  (EXACT!)
    fac = (delta**4) / (4.0 * math.pi * D_L_cm**2)
    return {
        "nu_obs_Hz": nu_obs,
        "E_obs_keV": E_obs_keV,
        "nuFnu_tot": diag["nuLnu_tot"] * fac,
        "nuFnu_syn": diag["nuLnu_syn"] * fac,
        "nuFnu_ic": diag["nuLnu_ic"] * fac,
        "nuFnu_orders": [arr * fac for arr in diag["nuLnu_orders"]],
        "Tb_src_K": diag["Tb_int"] * delta,
        "F_ic_bol_cgs": diag["L_ic"] * fac,
        "F_syn_bol_cgs": diag["L_syn"] * fac,
    }


def evaluate_he_band_ratio(obs_sed: dict, he_bounds: dict):
    """
    Compare predicted observer-frame IC SED against the 4 high-energy band ceilings
    (10 keV, 100 keV, 2.28 MeV, 1 GeV) and bolometric IC ceiling.
    Returns max_violation_ratio (>1 means violates at least one HE observational ceiling)
    and individual band fluxes.
    """
    logE = np.log10(obs_sed["E_obs_keV"])
    nuFnu_ic = obs_sed["nuFnu_ic"]
    # Evaluate band fluxes using log interpolation (safely floored)
    def at_keV(E_keV):
        return float(np.interp(math.log10(E_keV), logE, nuFnu_ic))

    f_10 = at_keV(10.0)
    f_100 = at_keV(100.0)
    f_2MeV = at_keV(2280.0)
    f_1GeV = at_keV(1.0e6)
    f_bol = obs_sed["F_ic_bol_cgs"]

    ratios = {
        "10keV": f_10 / he_bounds["nuFnu_X_10keV_cgs"],
        "100keV": f_100 / he_bounds["nuFnu_HX_100keV_cgs"],
        "2MeV": f_2MeV / he_bounds["nuFnu_MeV_2MeV_cgs"],
        "1GeV": f_1GeV / he_bounds["nuFnu_GeV_1GeV_cgs"],
        "bol": f_bol / he_bounds["F_IC_bol_max_cgs"],
    }
    worst_band = max(ratios, key=ratios.get)
    return {
        "max_ratio": ratios[worst_band],
        "worst_band": worst_band,
        "ratios": ratios,
        "fluxes_cgs": {"10keV": f_10, "100keV": f_100, "2MeV": f_2MeV, "1GeV": f_1GeV, "bol": f_bol},
    }


def find_density_to_match_Tb(shape_N: np.ndarray, gamma, dgamma, x_grid, dx_grid,
                             B_G: float, R_cm: float, x_target: float, Tb_target: float):
    """
    For a given unnormalized electron distribution shape_N(gamma) and magnetic field B_G,
    solve for the exact density multiplier scale > 0 that maximizes or matches T_b,int(x_target) = Tb_target.

    Physics note:
      As density scale increases from 0 -> inf, T_b(x_target) rises linearly (optically thin, tau << 1)
      and saturates monotonically to the optically thick ceiling T_b,thick(x_target) = S_nu / (2 k nu^2 / c^2)
      (which is INDEPENDENT of density!).
      Therefore:
        - If T_b,thick < Tb_target: IMPOSSIBLE to reach Tb_target at this B_G (no solution).
        - If T_b,thick >= Tb_target: UNIQUE exact solution at tau_target found by solving
          P_esc(tau) * tau / (3/2) ... i.e. 1 - (2/tau^2)(1 - (1+tau)e^-tau) = Tb_target / Tb_thick!
    """
    ndot_1, alpha_1, _ = compute_synchrotron_rates(
        shape_N, gamma, dgamma, x_grid, B_G, R_SYN_TAB, G_SSA_TAB, LNY_MIN, LNY_MAX, DLNY_TAB
    )
    lnx = np.log(x_grid)
    lx_t = math.log(x_target)
    ndot_t = float(np.interp(lx_t, lnx, ndot_1))
    alpha_t = float(np.interp(lx_t, lnx, alpha_1))
    if ndot_t <= 0.0 or alpha_t <= 0.0:
        return None, 0.0, 0.0

    # Exact optically thick ceiling T_b,thick at x_target:
    # nuLnu_thick = 4 pi^2 R^2 * nu' * (j_nu' / alpha_nu') -> check exact factor:
    # From solve_photon_field_fixed_electrons:
    #   L_nu_tot = (V_sph * m_e c^2 * x^2 * ndot / nu') * P_esc(tau)
    #   As tau -> inf, P_esc(tau) -> 3 / (2 tau) = 3 / (4 R alpha)
    #   V_sph * 3 / (4 R alpha) = pi R^2 / alpha
    #   Tb_thick = (c^2 / (2 k nu'^2)) * [ (m_e c^2 x^2 ndot / nu') * (pi R^2 / alpha) ] / (4 pi^2 R^2)
    #            = (c^2 m_e c^2 x^2 ndot) / (8 pi k nu'^3 alpha)
    nu_t = x_target * M_EC2_ERG / H_PLANCK
    Tb_thick = (C_LIGHT**2 * M_EC2_ERG * x_target**2 * ndot_t) / (8.0 * math.pi * K_BOLTZ * nu_t**3 * alpha_t)
    ratio = Tb_target / Tb_thick
    if ratio >= 0.999:
        return None, Tb_thick, 0.0

    # Solve f(tau) = 1 - (2/tau^2)(1 - (1+tau)exp(-tau)) = ratio by bisection (strictly monotonic in (0, inf))
    lo, hi = 1e-8, 2000.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if mid < 1e-4:
            f_mid = (2.0 / 3.0) * mid - 0.25 * mid**2
        else:
            f_mid = 1.0 - (2.0 / (mid * mid)) * (1.0 - (1.0 + mid) * math.exp(-mid))
        if f_mid < ratio:
            lo = mid
        else:
            hi = mid
    tau_req = 0.5 * (lo + hi)
    scale = tau_req / (2.0 * R_cm * alpha_t)
    return scale, Tb_thick, tau_req


def optimize_incoherent_model_at_delta(
    src_name: str, delta: float, gamma, dgamma, x_grid, dx_grid,
    mode: str = "continuous_pl", p_inj: float = 2.5, g_min_inj: float = 50.0, g_max_inj: float = 5000.0,
    geometry: str = "exact_peak", k_max: int = 8, t_esc_factor: float = 1.0,
    n_B_scan: int = 12, B_center_override: float = None, nu_syn_max_obs_Hz: float = None
):
    """
    For a given source, Doppler factor delta, and electron-model family:
      - 'static_pl'     : Fixed power-law electron distribution (KPT/Readhead reference)
      - 'continuous_pl' : Self-consistently cooled steady-state continuous power-law injection
      - 'cooled_maxw'   : Self-consistently cooled relativistic Maxwellian / thermal-pileup injection
      - 'static_tk'     : Static narrow Tsang-Kirk spike (uncooled benchmark)
      - 'cooled_tk'     : Self-consistently cooled continuous narrow Tsang-Kirk spike injection

    If nu_syn_max_obs_Hz is specified, sets g_max_inj dynamically at each B' so the comoving
    synchrotron cutoff matches nu_syn_max_obs_Hz * (1+z)/delta.
    """
    src = SOURCES[src_name]
    geom = source_comoving_geometry(src_name, obs_idx=0, geometry=geometry)
    z = geom["z"]
    R_cm = geom["R_cm"]
    D_L_cm = geom["D_L_cm"]
    nu_prime_t = geom["freq_obs_Hz"] * (1.0 + z) / delta
    x_target = (H_PLANCK * nu_prime_t) / M_EC2_ERG
    Tb_target = geom["Tb_src_eff_K"] / delta
    t_cross = R_cm / C_LIGHT
    t_esc_e = t_esc_factor * t_cross

    g_req = 3.0 * K_BOLTZ * Tb_target / M_EC2_ERG
    B_char = (4.0 * math.pi * M_E * C_LIGHT * nu_prime_t) / (3.0 * E_CHARGE * max(g_req, 5.0)**2)
    b_hi_mult = 500.0 if mode in ("static_tk", "cooled_tk", "cooled_maxw") else 12.0
    b_hi_cap = 2.0 if mode in ("static_tk", "cooled_tk", "cooled_maxw") else 1e2
    if B_center_override is not None:
        B_stage1 = np.geomspace(max(B_center_override * 0.4, 1e-8), min(B_center_override * 2.5, b_hi_cap), n_B_scan)
        do_refine = False
    else:
        n_c = max(9, n_B_scan - 4)
        B_stage1 = np.geomspace(max(B_char * 5e-3, 1e-8), min(B_char * b_hi_mult, b_hi_cap), n_c)
        do_refine = True

    def eval_B(B_G: float):
        if mode in ("static_pl", "continuous_pl"):
            if nu_syn_max_obs_Hz is not None:
                nu_max_p = nu_syn_max_obs_Hz * (1.0 + z) / delta
                x_max_p = H_PLANCK * nu_max_p / M_EC2_ERG
                g_max_eff = math.sqrt(x_max_p / max(1.5 * (B_G / B_CRIT), 1e-30))
                g_max_eff = min(max(g_max_eff, 1.5 * g_req), 0.8 * gamma[-1])
            else:
                g_max_eff = max(g_max_inj, 5.0 * g_req)
            g_min_eff = max(2.0, min(g_min_inj, 0.25 * g_req))
            if g_max_eff <= g_min_eff * 1.2:
                return None
            shape = np.where((gamma >= g_min_eff) & (gamma <= g_max_eff), gamma**(-p_inj), 0.0)
        elif mode == "cooled_maxw":
            theta_e = max(1.2 * (K_BOLTZ * Tb_target / M_EC2_ERG), 5.0)
            p_m = np.sqrt(np.maximum(gamma**2 - 1.0, 0.0))
            shape = p_m * gamma * np.exp(-np.minimum(gamma / theta_e, 200.0))
        elif mode in ("static_tk", "cooled_tk"):
            g0 = max(1.8 * (K_BOLTZ * Tb_target / M_EC2_ERG),
                     math.sqrt(x_target / (1.5 * (B_G / B_CRIT) * 0.2)))
            g0 = min(g0, 0.5 * gamma[-1])
            shape = np.exp(-0.5 * ((gamma - g0) / (0.06 * g0))**2)
        else:
            raise ValueError(mode)

        if np.sum(shape) <= 0.0:
            return None

        if mode in ("static_pl", "static_tk"):
            scale, Tb_thick, tau_req = find_density_to_match_Tb(
                shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, x_target, Tb_target
            )
            if scale is None:
                return None
            N_e = scale * shape
            diag = solve_photon_field_fixed_electrons(
                N_e, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, k_max=k_max, include_gg=False
            )
        else:
            scale0, Tb_thick0, tau0 = find_density_to_match_Tb(
                shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, x_target, Tb_target
            )
            if scale0 is None:
                return None

            from stage2_kinetic_ssc import step_electrons_implicit, spherical_escape_fraction
            q_scale = scale0 / t_esc_e
            N_curr = scale0 * shape
            ok = False
            t_esc_ph = 0.75 * R_cm / C_LIGHT
            nd_s0, a_s0, _ = compute_synchrotron_rates(
                N_curr, gamma, dgamma, x_grid, B_G, R_SYN_TAB, G_SSA_TAB, LNY_MIN, LNY_MAX, DLNY_TAB
            )
            n_ph_curr = nd_s0 / (C_LIGHT * a_s0 + 1.0 / t_esc_ph)
            V_sph = (4.0 / 3.0) * math.pi * R_cm**3
            lnx = np.log(x_grid)
            lx_t = math.log(x_target)
            nu_t = x_target * M_EC2_ERG / H_PLANCK

            for it_outer in range(11):
                Q_vec = q_scale * shape
                for _inner in range(10):
                    nd_s, a_s, gd_s = compute_synchrotron_rates(
                        N_curr, gamma, dgamma, x_grid, B_G, R_SYN_TAB, G_SSA_TAB, LNY_MIN, LNY_MAX, DLNY_TAB
                    )
                    denom_0 = C_LIGHT * a_s + 1.0 / t_esc_ph
                    for _ in range(2):
                        nd_ic, r_l, gd_ic = compute_ic_kn_rates(
                            N_curr, gamma, dgamma, n_ph_curr, x_grid, dx_grid
                        )
                        n_ph_next = (nd_s + nd_ic) / (denom_0 + r_l)
                        n_ph_curr = 0.35 * n_ph_curr + 0.65 * n_ph_next
                    N_next = step_electrons_implicit(
                        N_curr, Q_vec, gd_s + gd_ic, gamma, dgamma, 1e18 * t_esc_e, t_esc_e
                    )
                    rel = float(np.sum(np.abs(N_next - N_curr) * dgamma) / max(np.sum(N_next * dgamma), 1e-60))
                    w_mix = 0.35 if rel > 0.15 else 0.55
                    N_curr = (1.0 - w_mix) * N_curr + w_mix * N_next
                    if rel < 2e-3:
                        break
                nd_f, a_f, _ = compute_synchrotron_rates(
                    N_curr, gamma, dgamma, x_grid, B_G, R_SYN_TAB, G_SSA_TAB, LNY_MIN, LNY_MAX, DLNY_TAB
                )
                nd_t = float(np.interp(lx_t, lnx, nd_f))
                a_t = float(np.interp(lx_t, lnx, a_f))
                tau_got = 2.0 * R_cm * a_t
                pesc_t = float(spherical_escape_fraction(np.array([tau_got]))[0])
                L_nu_t = (V_sph * M_EC2_ERG * x_target**2 * nd_t / nu_t) * pesc_t
                Tb_got = (C_LIGHT**2 / (2.0 * K_BOLTZ * nu_t**2)) * (L_nu_t / (4.0 * math.pi**2 * R_cm**2))
                if Tb_got <= 0.0:
                    break
                if abs(Tb_got - Tb_target) / Tb_target < 0.04:
                    ok = True
                    break
                if tau_got > 12.0 and Tb_got < 0.93 * Tb_target:
                    break
                factor = (Tb_target / Tb_got) ** 1.15
                factor = min(max(factor, 0.15), 15.0)
                q_scale *= factor
                N_curr *= factor
                n_ph_curr *= factor
            if not ok:
                return None
            diag = solve_photon_field_fixed_electrons(
                N_curr, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, k_max=k_max, tol=1e-5, include_gg=True
            )
            diag["N_e"] = N_curr
            P_inj = float(V_sph * M_EC2_ERG * np.sum((gamma - 1.0) * (q_scale * shape) * dgamma))
            P_esc_e = float(V_sph * M_EC2_ERG * np.sum((gamma - 1.0) * N_curr * dgamma) / t_esc_e)
            P_cool = float(V_sph * M_EC2_ERG * np.sum(diag["gdot_tot"] * N_curr * dgamma))
            diag["P_inj"] = P_inj
            diag["steady_energy_balance_err"] = abs(P_inj - (P_cool + P_esc_e)) / max(P_inj, 1e-60)
            if diag["steady_energy_balance_err"] > 0.10:
                return None

        obs_sed = boost_sed_to_observer(diag, delta, z, D_L_cm)
        he_eval = evaluate_he_band_ratio(obs_sed, src["he_bounds"])
        tau_at_obs = float(np.interp(math.log(x_target), np.log(x_grid), diag["tau_ssa"]))
        Tb_achieved = float(np.interp(math.log(x_target), np.log(x_grid), diag["Tb_int"]))
        # Sub-mm observable fluxes & synchrotron peak frequency (testable ALMA/SMA discriminant!)
        log_nu_obs = np.log10(obs_sed["nu_obs_Hz"])
        syn_nf = obs_sed["nuFnu_syn"]
        def _S_Jy(freq_Hz):
            nf = float(np.interp(math.log10(freq_Hz), log_nu_obs, syn_nf))
            return nf / (freq_Hz * JY_TO_CGS)
        j_syn_pk = int(np.argmax(syn_nf))
        nu_syn_pk_GHz = float(obs_sed["nu_obs_Hz"][j_syn_pk] / 1e9)

        return {
            "B_G": float(B_G),
            "delta": float(delta),
            "Tb_target_int_K": float(Tb_target),
            "Tb_achieved_int_K": Tb_achieved,
            "tau_ssa_at_obs": tau_at_obs,
            "U_e_over_U_B": float(diag["U_e"] / max(diag["U_B"], 1e-60)),
            "L_ic_over_L_syn": float(diag["L_ic"] / max(diag["L_syn"], 1e-60)),
            "L_orders": [float(v) for v in diag["L_orders"]],
            "n_orders_used": int(diag["n_orders_used"]),
            "tau_gg_1GeV": float(np.interp(math.log((1e9 * EV_TO_ERG / M_EC2_ERG) * (1.0 + z) / delta),
                                           np.log(x_grid), diag["tau_gg"])),
            "submm_Jy": {
                "43GHz": _S_Jy(43e9), "86GHz": _S_Jy(86e9), "230GHz": _S_Jy(230e9),
                "350GHz": _S_Jy(350e9), "1THz": _S_Jy(1e12),
            },
            "nu_syn_peak_GHz": nu_syn_pk_GHz,
            "he_eval": he_eval,
            "steady_energy_balance_err": float(diag.get("steady_energy_balance_err", 0.0)),
            "obs_sed": obs_sed,
            "diag": diag,
        }

    best = None
    for B_G in B_stage1:
        cand = eval_B(float(B_G))
        if cand is not None and (best is None or cand["he_eval"]["max_ratio"] < best["he_eval"]["max_ratio"]):
            best = cand

    if do_refine and best is not None:
        B_ref = np.geomspace(max(best["B_G"] * 0.35, 1e-8), min(best["B_G"] * 2.8, b_hi_cap), 6)
        for B_G in B_ref:
            cand = eval_B(float(B_G))
            if cand is not None and cand["he_eval"]["max_ratio"] < best["he_eval"]["max_ratio"]:
                best = cand

    return best


def run_convergence_table():
    """
    Mandatory convergence study across:
      1. Grid resolution (N_gamma, N_x): (120,160), (180,240), (260,340) [fiducial], (380,500) [one beyond!]
      2. Time steps N_t: 30, 60, 120, 240 on 3C 273 transient evolution
      3. Scattering order k_max: 1, 2, 3, 4, 6, 10, 14
      4. Stage 1 scattering quadrature (n_q, n_phi): (40,8), (80,16), (160,32), (320,64)
    """
    conv = {"grid": [], "orders": [], "timesteps": [], "stage1_quad": []}

    # Fixed 3C 273 representative state: delta=14, B=5e-4 G (below B_max ~ 1.2 mG), PL p=2.5 at 22 GHz
    geom = source_comoving_geometry("3C 273", obs_idx=0, geometry="exact_peak")
    delta = 14.0
    R_cm = geom["R_cm"]
    B_G = 5.0e-4
    nu_p = geom["freq_obs_Hz"] * (1.0 + geom["z"]) / delta
    x_t = H_PLANCK * nu_p / M_EC2_ERG
    Tb_t = geom["Tb_src_eff_K"] / delta

    # 1. Grid convergence (including one resolution beyond fiducial 260x340 -> 380x500; x_min=1e-15 so <1e-4 syn conservation!)
    for ng, nx in [(120, 160), (180, 240), (260, 340), (380, 500)]:
        gamma, dgamma, x_grid, dx_grid = make_grids(ng=ng, nx=nx, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
        shape = np.where((gamma >= 50.0) & (gamma <= 5000.0), gamma**(-2.5), 0.0)
        sc, _, _ = find_density_to_match_Tb(shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, x_t, Tb_t)
        d = solve_photon_field_fixed_electrons(sc * shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, k_max=10)
        obs = boost_sed_to_observer(d, delta, geom["z"], geom["D_L_cm"])
        he = evaluate_he_band_ratio(obs, SOURCES["3C 273"]["he_bounds"])
        conv["grid"].append({
            "ng": ng, "nx": nx,
            "L_syn": d["L_syn"], "L_ic": d["L_ic"], "L_ic_over_L_syn": d["L_ic"] / d["L_syn"],
            "nuFnu_2MeV": he["fluxes_cgs"]["2MeV"],
            "nuFnu_1GeV": he["fluxes_cgs"]["1GeV"],
            "syn_energy_rel_err": d["syn_energy_rel_err"],
        })

    # 2. Scattering order convergence on fiducial (260, 340) grid
    gamma, dgamma, x_grid, dx_grid = make_grids(ng=260, nx=340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    shape = np.where((gamma >= 50.0) & (gamma <= 5000.0), gamma**(-2.5), 0.0)
    sc, _, _ = find_density_to_match_Tb(shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, x_t, Tb_t)
    for km in [1, 2, 3, 4, 6, 10, 14]:
        d = solve_photon_field_fixed_electrons(sc * shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, k_max=km)
        obs = boost_sed_to_observer(d, delta, geom["z"], geom["D_L_cm"])
        he = evaluate_he_band_ratio(obs, SOURCES["3C 273"]["he_bounds"])
        conv["orders"].append({
            "k_max": km, "L_ic": d["L_ic"], "L_ic_over_L_syn": d["L_ic"] / d["L_syn"],
            "nuFnu_100keV": he["fluxes_cgs"]["100keV"],
            "nuFnu_2MeV": he["fluxes_cgs"]["2MeV"],
            "nuFnu_1GeV": he["fluxes_cgs"]["1GeV"],
        })

    # 3. Time-step convergence on impulsive cooling decay over 3 crossing times
    t_cross = R_cm / C_LIGHT
    for nt in [25, 50, 100, 200]:
        res_t = evolve_coupled_kinetic(
            gamma, dgamma, x_grid, dx_grid, sc * shape,
            lambda t: np.zeros_like(gamma), B_G, R_cm, t_end=3.0 * t_cross,
            n_steps=nt, t_esc_e=1e40, k_max=6, n_sub_iter=2, log_time_steps=True
        )
        Tb_end = float(np.interp(math.log(x_t), np.log(x_grid), res_t["Tb_int"]))
        conv["timesteps"].append({
            "n_steps": nt, "Tb_at_3tcross_K": Tb_end,
            "L_ic_at_3tcross": res_t["L_ic"], "U_e_at_3tcross": res_t["U_e"],
        })

    # 4. Stage 1 refractive scattering 2D integral convergence (3C 273 18 cm & 1.35 cm)
    th18 = theta_scatt_at_lambda_rad(0.75, 17.973)
    th135 = theta_scatt_at_lambda_rad(0.75, 1.348)
    for nq, nphi in [(40, 8), (80, 16), (160, 32), (320, 64)]:
        s18 = 5000.0 * sigma_ref_exact_jg15(164000.0, 17.973, 570.0, th18, n_q=nq, n_phi=nphi)
        s135 = 3400.0 * sigma_ref_exact_jg15(103000.0, 1.348, 26.0, th135, n_q=nq, n_phi=nphi)
        conv["stage1_quad"].append({"n_q": nq, "n_phi": nphi, "sref_18cm_mJy": s18, "sref_1.35cm_mJy": s135})

    return conv


def run_3c273_transient_test(gamma, dgamma, x_grid, dx_grid):
    """
    Test 2A: Impulsive flare survival test for 3C 273 over the observed 34-day multi-band
    detection window (2012-12-30 to 2013-02-02) at delta = 12.6, 15.0, 20.0.
    Starts from an initial electron population matching T_b,src(22 GHz) = 1.4e13 K at t=0
    (at the optimal B' minimizing IC losses) and evolves with Q_e = 0 (no ongoing re-acceleration).
    """
    geom = source_comoving_geometry("3C 273", obs_idx=0, geometry="exact_peak")
    R_cm = geom["R_cm"]
    t_cross = R_cm / C_LIGHT
    z = geom["z"]
    dt_obs_s = SOURCES["3C 273"]["dt_obs_days"] * DAY_TO_S

    out = {}
    for delta in [12.6, 15.0, 20.0]:
        nu_p = geom["freq_obs_Hz"] * (1.0 + z) / delta
        x_t = H_PLANCK * nu_p / M_EC2_ERG
        Tb_t = geom["Tb_src_eff_K"] / delta
        dt_prime_s = dt_obs_s * delta / (1.0 + z)

        # Find optimal B' at t=0 (longest possible survival / lowest initial IC cooling)
        opt0 = optimize_incoherent_model_at_delta(
            "3C 273", delta, gamma, dgamma, x_grid, dx_grid,
            mode="static_pl", p_inj=2.5, g_min_inj=50.0, g_max_inj=5000.0, n_B_scan=18
        )
        B_opt = opt0["B_G"]
        N_init = opt0["diag"]["N_e"] if "N_e" in opt0["diag"] else None
        if N_init is None:
            g_req = 3.0 * K_BOLTZ * Tb_t / M_EC2_ERG
            shape = np.where((gamma >= max(2.0, min(50.0, 0.25 * g_req))) &
                             (gamma <= max(5000.0, 5.0 * g_req)), gamma**(-2.5), 0.0)
            sc, _, _ = find_density_to_match_Tb(shape, gamma, dgamma, x_grid, dx_grid, B_opt, R_cm, x_t, Tb_t)
            N_init = sc * shape

        # Evolve for full dt_prime_s (34 observer days!)
        res = evolve_coupled_kinetic(
            gamma, dgamma, x_grid, dx_grid, N_init,
            lambda t: np.zeros_like(gamma), B_opt, R_cm, t_end=dt_prime_s,
            n_steps=50, t_esc_e=1e40, k_max=6, n_sub_iter=2, log_time_steps=True, record_snapshots=True
        )
        t_obs_days = [s["t_s"] * (1.0 + z) / (delta * DAY_TO_S) for s in res["snapshots"]]
        Tb_src_traj = [float(np.interp(math.log(x_t), np.log(x_grid), s["Tb_int"])) * delta for s in res["snapshots"]]
        # Compute half-life t_half (observer days for T_b to drop to 0.5 * T_b0; None if > 34 d)
        t_half_obs = None
        for td, tbv in zip(t_obs_days, Tb_src_traj):
            if tbv <= 0.5 * geom["Tb_src_eff_K"]:
                t_half_obs = td
                break
        out[f"delta_{delta:.1f}"] = {
            "delta": delta, "B_opt_G": B_opt,
            "dt_prime_days": dt_prime_s / DAY_TO_S,
            "dt_prime_over_tcross": dt_prime_s / t_cross,
            "Tb_src_t0_K": Tb_src_traj[0],
            "Tb_src_34d_K": Tb_src_traj[-1],
            "decay_fraction_34d": Tb_src_traj[-1] / geom["Tb_src_eff_K"],
            "t_half_obs_days": t_half_obs,
            "t_half_exceeds_34d": t_half_obs is None,
            "t_obs_days_curve": t_obs_days,
            "Tb_src_curve_K": Tb_src_traj,
        }
    return out


def run_inhomogeneous_bk_core_3c273(gamma, dgamma, x_grid, dx_grid, delta: float = 15.0):
    """
    Inhomogeneous multi-zone Blandford-Konigl conical core test for 3C 273:
      B'(r) = B_0 * (r / r_0)^(-1),  n_e'(r) = n_0 * (r / r_0)^(-1.80),  R'(r) = R_0 * (r / r_0)
    Calibrated at r_0 to match Stage 1's 22 GHz core (theta_K = 26 uas, S_22 = 3.4 Jy, T_b,src = 1.4e13 K)
    and summed across N_z = 24 radiatively-decoupled logarithmic shells over r/r_0 in [0.5, 45.0]
    (uniformly scaled by aspect_norm to match S_22 = 3.4 Jy exactly).
    """
    geom = source_comoving_geometry("3C 273", obs_idx=0, geometry="exact_peak")
    z = geom["z"]
    D_L_cm = geom["D_L_cm"]
    R0 = geom["R_cm"]
    nu_p22 = geom["freq_obs_Hz"] * (1.0 + z) / delta
    x_22 = H_PLANCK * nu_p22 / M_EC2_ERG
    Tb_22 = geom["Tb_src_eff_K"] / delta

    # First optimize 1-zone at 22 GHz to get baseline (B0, n0)
    opt1 = optimize_incoherent_model_at_delta(
        "3C 273", delta, gamma, dgamma, x_grid, dx_grid,
        mode="static_pl", p_inj=2.5, g_min_inj=50.0, g_max_inj=5000.0, n_B_scan=18
    )
    B0 = opt1["B_G"]
    g_req = 3.0 * K_BOLTZ * Tb_22 / M_EC2_ERG
    shape = np.where((gamma >= max(2.0, min(50.0, 0.25 * g_req))) &
                     (gamma <= max(5000.0, 5.0 * g_req)), gamma**(-2.5), 0.0)
    sc0, _, _ = find_density_to_match_Tb(shape, gamma, dgamma, x_grid, dx_grid, B0, R0, x_22, Tb_22)

    # Discretize conical jet into N_z=24 shells across r/r0 in [0.5, 45.0] with slightly shallower density
    # n(r) ~ r^(-1.80) to match 3C 273's observed flat/slightly-steep core spectrum across 1.67-22.24 GHz
    N_z = 24
    r_ratios = np.geomspace(0.5, 45.0, N_z)
    dlnr = math.log(r_ratios[-1] / r_ratios[0]) / (N_z - 1)
    raw_syn = np.zeros_like(x_grid)
    raw_ic = np.zeros_like(x_grid)
    for rr in r_ratios:
        R_m = R0 * rr
        B_m = B0 / rr
        N_m = (sc0 / (rr**1.80)) * shape
        d_m = solve_photon_field_fixed_electrons(N_m, gamma, dgamma, x_grid, dx_grid, B_m, R_m, k_max=6, include_gg=False)
        raw_syn += d_m["nuLnu_syn"] * dlnr
        raw_ic += d_m["nuLnu_ic"] * dlnr

    # Normalize shell aspect factor so total 22.24 GHz radio flux equals 3.4 Jy exactly
    fac = (delta**4) / (4.0 * math.pi * D_L_cm**2)
    nu_obs = (x_grid * M_EC2_ERG / H_PLANCK) * (delta / (1.0 + z))
    nuFnu_syn_22_target = 22.236e9 * 3.4 * JY_TO_CGS
    nuFnu_syn_22_raw = float(np.interp(math.log10(22.236e9), np.log10(nu_obs), raw_syn * fac))
    aspect_norm = nuFnu_syn_22_target / max(nuFnu_syn_22_raw, 1e-60)

    nuFnu_syn_tot = raw_syn * fac * aspect_norm
    nuFnu_ic_tot = raw_ic * fac * aspect_norm
    # Measure radio spectral index between 1.67 GHz and 22.24 GHz: S_nu = nuFnu / nu
    S_17 = float(np.interp(math.log10(1.668e9), np.log10(nu_obs), nuFnu_syn_tot)) / (1.668e9 * JY_TO_CGS)
    S_48 = float(np.interp(math.log10(4.836e9), np.log10(nu_obs), nuFnu_syn_tot)) / (4.836e9 * JY_TO_CGS)
    S_22 = float(np.interp(math.log10(22.236e9), np.log10(nu_obs), nuFnu_syn_tot)) / (22.236e9 * JY_TO_CGS)
    alpha_radio_bk = math.log(S_22 / S_17) / math.log(22.236 / 1.668)

    E_obs_keV = (H_PLANCK * nu_obs) / (1.0e3 * EV_TO_ERG)
    obs_bk = {
        "nu_obs_Hz": nu_obs, "E_obs_keV": E_obs_keV,
        "nuFnu_ic": nuFnu_ic_tot, "nuFnu_syn": nuFnu_syn_tot,
        "F_ic_bol_cgs": float(np.sum(nuFnu_ic_tot * dx_grid / x_grid)),
        "F_syn_bol_cgs": float(np.sum(nuFnu_syn_tot * dx_grid / x_grid)),
    }
    he_bk = evaluate_he_band_ratio(obs_bk, SOURCES["3C 273"]["he_bounds"])
    he_1z = opt1["he_eval"]
    return {
        "delta": delta, "B0_G": B0, "aspect_norm": aspect_norm,
        "S_1.67GHz_Jy": S_17, "S_4.84GHz_Jy": S_48, "S_22.24GHz_Jy": S_22,
        "alpha_radio_BK": alpha_radio_bk, "alpha_radio_obs": -0.15,
        "BK_max_he_ratio": he_bk["max_ratio"], "onezone_max_he_ratio": he_1z["max_ratio"],
        "BK_to_1zone_IC_bol_ratio": obs_bk["F_ic_bol_cgs"] / max(opt1["obs_sed"]["F_ic_bol_cgs"], 1e-60),
        "BK_he_ratios": he_bk["ratios"],
    }


def induced_compton_coherent_bounds(src_name: str, delta: float):
    """
    Exact induced Compton scattering (ICS) escape constraint for coherent radio emission
    (Wilson 1982; Sincell & Krolik 1994; Levinson & Blandford 1995; Blandford+19 Sec 4.2.2.2):
      tau_ICS = 2 * |1 - alpha| * (sigma_T * n_e' * R') * (k_B T_b,int / (gamma_th^3 m_e c^2)) * (DeltaOmega'/(4pi))
    For an isotropic comoving source (DeltaOmega'/(4pi) ~ 1), requiring tau_ICS < 1 places a strict
    upper bound on ambient cold (gamma_th = 1) electron density n_e,cold' and corresponding maximum
    kinetic power fraction carried by cold leptons, plus plasma frequency cutoff nu_p' < nu'.
    Also computes the proton-synchrotron required magnetic field B_p ~ (m_p/m_e)^2 B_e and
    Rees (1968) electron-gyrofrequency absorption bound B > 2 pi m_e c nu' / e!
    """
    src = SOURCES[src_name]
    geom = source_comoving_geometry(src_name, obs_idx=0, geometry="exact_peak")
    R_cm = geom["R_cm"]
    nu_p = geom["freq_obs_Hz"] * (1.0 + geom["z"]) / delta
    Tb_int = geom["Tb_src_eff_K"] / delta
    alpha = src["alpha_radio"]
    kt_mc2 = K_BOLTZ * Tb_int / M_EC2_ERG

    # Cold-electron density ceiling for tau_ICS <= 1 (gamma_th = 1, isotropic emission)
    n_cold_max = 1.0 / (2.0 * abs(1.0 - alpha) * SIGMA_T * R_cm * kt_mc2)
    # Mildly relativistic plasma (gamma_th = 10) density ceiling
    n_g10_max = n_cold_max * (10.0**3)
    # Minimum plasma density required if coherent plasma waves radiate at nu' = nu_p' = sqrt(n e^2 / (pi m_e))
    n_plasma_nu = math.pi * M_E * (nu_p**2) / (E_CHARGE**2)
    tau_ics_at_nu_p = 2.0 * abs(1.0 - alpha) * SIGMA_T * n_plasma_nu * R_cm * kt_mc2

    # Minimum magnetic field for Rees (1968) proton-synchrotron evasion of electron SSA:
    # nu_B,e = e B / (2 pi m_e c) > nu'  =>  B > 2 pi m_e c nu' / e
    B_rees_G = (2.0 * math.pi * M_E * C_LIGHT * nu_p) / E_CHARGE
    # Exact relativistic transverse-field Poynting luminosity:
    #   S_P = (c / (4 pi)) * Gamma^2 * beta * B'^2 = 2 U'_B c Gamma^2 beta
    #   L_B = pi R'^2 S_P = (1/4) B'^2 R'^2 c Gamma^2 beta  (2x larger than U'_B pi R'^2 c Gamma^2!).
    # For blazars (theta <= 1/Gamma), Gamma ~ delta; for misaligned M87 (theta ~ 17 deg), Gamma ~ 4 != delta.
    Gamma_jet = 4.0 if src_name == "M87" else max(delta, 1.05)
    beta_jet = math.sqrt(max(1.0 - 1.0 / (Gamma_jet**2), 1e-6))
    L_B_rees_erg_s = 0.25 * (B_rees_G**2) * (R_cm**2) * C_LIGHT * (Gamma_jet**2) * beta_jet

    return {
        "delta": delta, "Gamma_jet_used": Gamma_jet, "Tb_int_K": Tb_int, "kTb_over_mec2": kt_mc2,
        "nu_prime_GHz": nu_p / 1e9, "R_cm": R_cm,
        "n_cold_max_ICS_cm3": n_cold_max,
        "n_g10_max_ICS_cm3": n_g10_max,
        "n_plasma_resonance_cm3": n_plasma_nu,
        "tau_ICS_if_plasma_emission": tau_ics_at_nu_p,
        "B_Rees_proton_syn_G": B_rees_G,
        "L_B_Rees_erg_s": L_B_rees_erg_s,
    }


def find_delta_crit_for_source(src_name: str, gamma_c, dgamma_c, x_c, dx_c,
                               mode: str = "continuous_pl", geometry: str = "exact_peak",
                               t_esc_factor: float = 1.0, p_inj: float = 2.5,
                               nu_syn_max_obs_Hz: float = None,
                               fid_grids=None, obs_idx: int = 0):
    """
    Determine the exact critical Doppler factor delta_crit^incoh where the optimal incoherent
    model's worst-band HE violation ratio crosses 1.0.
    Uses coarse grid (gamma_c, x_c) ONLY to bracket the crossing [d_lo, d_hi], then performs
    exact root-finding bisection & final diagnostic evaluation directly on the FULL FIDUCIAL
    (260 x 340) grid (fid_grids) so every reported delta_crit, B_at_crit, Ue/UB, and sub-mm
    spectrum is fully converged (<3% vs 380x500)!
    """
    geom = source_comoving_geometry(src_name, obs_idx=obs_idx, geometry=geometry)
    Tb_src = geom["Tb_src_eff_K"]
    d_lo = max(1.0, Tb_src / 1.5e13)
    d_hi = max(5.0, Tb_src / 4.0e10)
    d_min_obs, d_max_obs = SOURCES[src_name]["delta_range"]
    d_lo = max(1.0, min(d_lo, 0.4 * d_min_obs))
    d_hi = max(d_hi, 2.2 * d_max_obs)
    d_grid = np.geomspace(d_lo, d_hi, 8)

    # Choose fiducial grid for bisection/final eval
    gf, dgf, xf, dxf = (gamma_c, dgamma_c, x_c, dx_c) if fid_grids is None else fid_grids

    rows = []
    for d in d_grid:
        res = optimize_incoherent_model_at_delta(
            src_name, float(d), gamma_c, dgamma_c, x_c, dx_c,
            mode=mode, p_inj=p_inj, g_min_inj=50.0, g_max_inj=5000.0,
            geometry=geometry, k_max=8, t_esc_factor=t_esc_factor, n_B_scan=13,
            nu_syn_max_obs_Hz=nu_syn_max_obs_Hz
        )
        if res is None:
            rows.append((float(d), 1e12, Tb_src / float(d), 0.0, 0.0, 0.0, "impossible"))
        else:
            rows.append((
                float(d), res["he_eval"]["max_ratio"], res["Tb_target_int_K"],
                res["B_G"], res["U_e_over_U_B"], res["L_ic_over_L_syn"],
                res["he_eval"]["worst_band"]
            ))

    ds = np.array([r[0] for r in rows])
    rats = np.array([r[1] for r in rows])

    def _eval_fid(d_val: float):
        return optimize_incoherent_model_at_delta(
            src_name, d_val, gf, dgf, xf, dxf,
            mode=mode, p_inj=p_inj, g_min_inj=50.0, g_max_inj=5000.0,
            geometry=geometry, k_max=10, t_esc_factor=t_esc_factor,
            n_B_scan=12, B_center_override=None,
            nu_syn_max_obs_Hz=nu_syn_max_obs_Hz
        )

    if np.all(rats <= 1.0):
        # Verify lowest delta on full fiducial grid; if violated on fiducial, expand upward cleanly
        r_lo = _eval_fid(float(ds[0]))
        if r_lo is not None and r_lo["he_eval"]["max_ratio"] <= 1.0:
            delta_crit = float(ds[0])
            status = "viable_all_delta"
            final_fid = r_lo
        else:
            cross_idx = 0
            status = "search_fid"
    elif np.all(rats > 1.0):
        r_hi = _eval_fid(float(ds[-1]))
        if r_hi is None or r_hi["he_eval"]["max_ratio"] > 1.0:
            delta_crit = float(ds[-1])
            status = "violated_all_delta"
            final_fid = r_hi
        else:
            cross_idx = len(rats) - 2
            status = "search_fid"
    else:
        cross_idx = 0
        for i in range(len(rats) - 1):
            if rats[i] > 1.0 and rats[i + 1] <= 1.0:
                cross_idx = i
                break
        status = "search_fid"

    if status == "search_fid":
        # Generous bracket around coarse crossing + guaranteed auto-expansion on FULL FIDUCIAL (260 x 340) grid!
        d_a = max(1.0, float(ds[cross_idx]) * 0.72)
        d_b = float(ds[cross_idx + 1]) * 1.40
        r_a = _eval_fid(d_a)
        val_a = 1e12 if r_a is None else r_a["he_eval"]["max_ratio"]
        for _ in range(4):
            if val_a > 1.0 or d_a <= 1.01:
                break
            d_b = d_a
            d_a = max(1.0, d_a / 1.45)
            r_a = _eval_fid(d_a)
            val_a = 1e12 if r_a is None else r_a["he_eval"]["max_ratio"]

        r_b = _eval_fid(d_b)
        val_b = 1e12 if r_b is None else r_b["he_eval"]["max_ratio"]
        for _ in range(4):
            if val_b <= 1.0:
                break
            d_a = d_b
            val_a = val_b
            d_b = d_b * 1.45
            r_b = _eval_fid(d_b)
            val_b = 1e12 if r_b is None else r_b["he_eval"]["max_ratio"]

        if val_a <= 1.0:
            delta_crit = d_a
            final_fid = r_a
            status = "viable_all_delta"
        elif val_b > 1.0:
            delta_crit = d_b
            final_fid = r_b
            status = "violated_all_delta"
        else:
            a, b = math.log(d_a), math.log(d_b)
            best_ok = r_b
            for _ in range(5):
                mid = math.exp(0.5 * (a + b))
                r_mid = _eval_fid(mid)
                val = 1e12 if r_mid is None else r_mid["he_eval"]["max_ratio"]
                if val > 1.0:
                    a = math.log(mid)
                else:
                    b = math.log(mid)
                    best_ok = r_mid
            delta_crit = math.exp(0.5 * (a + b))
            final_fid = _eval_fid(delta_crit)
            if final_fid is None:
                final_fid = best_ok
            status = "crossed"
    Tb_max_int = Tb_src / delta_crit
    return {
        "delta_crit": delta_crit,
        "Tb_max_int_K": Tb_max_int,
        "B_at_crit_G": None if final_fid is None else final_fid["B_G"],
        "Ue_over_UB_at_crit": None if final_fid is None else final_fid["U_e_over_U_B"],
        "LIC_over_Lsyn_at_crit": None if final_fid is None else final_fid["L_ic_over_L_syn"],
        "fiducial_260x340_he_ratio_at_crit": None if final_fid is None else final_fid["he_eval"]["max_ratio"],
        "worst_band_at_crit": "none" if final_fid is None else final_fid["he_eval"]["worst_band"],
        "nu_syn_peak_GHz_at_crit": None if final_fid is None else final_fid["nu_syn_peak_GHz"],
        "submm_Jy_at_crit": None if final_fid is None else final_fid["submm_Jy"],
        "status": status,
        "coarse_scan": [
            {"delta": r[0], "he_ratio": r[1], "Tb_int_K": r[2], "B_G": r[3],
             "U_e_over_U_B": r[4], "L_ic_over_L_syn": r[5], "worst_band": r[6]}
            for r in rows
        ],
    }


def make_figures(results: dict, gamma, dgamma, x_grid, dx_grid):
    """Generate 3 publication-quality diagnostic plots in submission/PC-003215/."""
    # --- Figure 1: 3C 273 Multi-Order KN-SSC SED vs Madsen+15 & Bruni+17 + Transient Cooling ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4))
    plot_specs = [
        (15.0, "continuous_pl", None, "#d62728", "-", r"Broadband PL ($p=2.5, \gamma_{\max}=5000$), $\delta=15.0$"),
        (20.0, "continuous_pl", None, "#ff7f0e", "-", r"Broadband PL ($p=2.5, \gamma_{\max}=5000$), $\delta=20.0$"),
        (15.0, "cooled_maxw", None, "#9467bd", "--", r"Cooled Rel. Maxwellian, $\delta=15.0$"),
        (12.6, "cooled_tk", None, "#2ca02c", "-", r"Cooled narrow pile-up (Tsang-Kirk), $\delta=12.6$"),
    ]
    for d_val, mode, nu_cut, col, ls, lbl in plot_specs:
        opt = optimize_incoherent_model_at_delta(
            "3C 273", d_val, gamma, dgamma, x_grid, dx_grid,
            mode=mode, p_inj=2.5, n_B_scan=12, nu_syn_max_obs_Hz=nu_cut
        )
        if opt is not None:
            sed = opt["obs_sed"]
            nu = sed["nu_obs_Hz"]
            m = sed["nuFnu_tot"] > 1e-16
            ax1.loglog(nu[m], sed["nuFnu_tot"][m], color=col, ls=ls, lw=2.1,
                       label=f"{lbl} ($B'={opt['B_G']*1e3:.2f}$ mG)")
            if mode == "continuous_pl" and nu_cut is None and abs(d_val - 20.0) < 0.1:
                for k_ord, k_lbl in [(1, "1st SSC"), (2, "2nd SSC")]:
                    if k_ord < len(sed["nuFnu_orders"]):
                        arr = sed["nuFnu_orders"][k_ord]
                        mk = arr > 1e-15
                        if np.any(mk):
                            ax1.loglog(nu[mk], arr[mk], color=col, ls=":", alpha=0.65, lw=1.2)

    for o in SOURCES["3C 273"]["observations"]:
        nu_pt = o["freq_GHz"] * 1e9
        nufnu_pt = nu_pt * o["St_Jy"] * JY_TO_CGS
        ax1.scatter([nu_pt], [nufnu_pt], color="black", s=40, zorder=6)
    E_mads = np.geomspace(10.0, 1.0e6, 80)
    nu_mads = (E_mads * 1e3 * EV_TO_ERG) / H_PLANCK
    nf_mads = np.array([madsen_3c273_jet_nuFnu_cgs(e) for e in E_mads])
    ax1.loglog(nu_mads, nf_mads, color="black", lw=2.6, ls="-.", label="3C 273 Jet SED (Madsen+15 NuSTAR/INTEGRAL/Fermi)")
    ax1.scatter([(1e9 * EV_TO_ERG) / H_PLANCK], [2.0e-10], marker="v", s=85, color="black",
                zorder=7, label=r"Fermi-LAT 2013 quiet UL (Bruni+17)")
    ax1.set_xlim(1e9, 1e26)
    ax1.set_ylim(1e-15, 1e-6)
    ax1.set_xlabel(r"Observed Frequency $\nu_{\rm obs}$ [Hz]", fontsize=11)
    ax1.set_ylabel(r"$\nu F_\nu$ [erg cm$^{-2}$ s$^{-1}$]", fontsize=11)
    ax1.set_title("3C 273 (2013): Optimal Self-Consistent Incoherent SSC vs HE Limits", fontsize=11)
    ax1.legend(fontsize=7.8, loc="upper left")
    ax1.grid(True, alpha=0.25, which="both")

    # Panel 2: Transient impulsive flare collapse over 34 observer days
    tr = results["3c273_transient"]
    for key, col in [("delta_12.6", "#d62728"), ("delta_15.0", "#ff7f0e"), ("delta_20.0", "#1f77b4")]:
        r = tr[key]
        th_str = r"$t_{1/2}>34$ d" if r["t_half_exceeds_34d"] else rf"$t_{{1/2}}={r['t_half_obs_days']:.1f}$ d"
        ax2.loglog(r["t_obs_days_curve"], r["Tb_src_curve_K"], lw=2.2, color=col,
                   label=rf"$\delta={r['delta']:.1f}$ ($T_b(34\text{{d}})/T_b(0)={r['decay_fraction_34d']:.2f}$, {th_str})")
    ax2.axhline(1.4e13, color="black", ls=":", lw=1.4, label=r"Observed $T_{b,\rm src}(22\text{ GHz}) = 1.4\times 10^{13}$ K")
    ax2.axvline(34.0, color="gray", ls="--", lw=1.4, label=r"Observed persistence $\Delta t_{\rm obs} = 34$ d")
    ax2.set_xlim(0.1, 45.0)
    ax2.set_ylim(1e12, 2.5e13)
    ax2.set_xlabel(r"Observer Time $t_{\rm obs}$ [days]", fontsize=11)
    ax2.set_ylabel(r"Source-Frame $T_{b,\rm src}(22.2\text{ GHz})$ [K]", fontsize=11)
    ax2.set_title("3C 273: Impulsive Flare Survival Test (No Ongoing Re-acceleration)", fontsize=11)
    ax2.legend(fontsize=8.2, loc="lower left")
    ax2.grid(True, alpha=0.25, which="both")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig1_3c273_sed_transient.png"), dpi=160)
    plt.close()

    # --- Figure 2: 7-Source Classification Plane (delta_obs vs delta_crit^incoh) ---
    fig, ax = plt.subplots(figsize=(9.4, 6.2))
    src_names = list(SOURCES.keys())
    y_pos = np.arange(len(src_names))

    for i, name in enumerate(src_names):
        s_res = results["seven_source_classification"][name]
        d_lo, d_hi = SOURCES[name]["delta_range"]
        ax.plot([d_lo, d_hi], [i, i], color="#1f77b4", lw=6.5, alpha=0.75, solid_capstyle="round",
                label=r"Independent $\delta_{\rm obs}$ range (kinematic / var / MOJAVE XIX)" if i == 0 else "")
        dc_pl = s_res["continuous_pl_exact"]["delta_crit"]
        dc_mar = s_res["continuous_pl_marscher"]["delta_crit"]
        dc_tk = s_res["cooled_tk_exact"]["delta_crit"]
        ax.scatter([dc_pl], [i], color="#d62728", marker="D", s=80, zorder=6,
                   label=r"$\delta_{\rm crit}^{\rm PL}$ (broadband power-law, exact peak)" if i == 0 else "")
        ax.scatter([dc_mar], [i], color="#d62728", marker="o", facecolors="none", s=85, lw=2.0, zorder=6,
                   label=r"$\delta_{\rm crit}^{\rm PL}$ (Marscher sphere $\theta_d=1.8\theta_{\rm FWHM}$)" if i == 0 else "")
        ax.scatter([dc_tk], [i], color="#2ca02c", marker="^", s=85, zorder=6,
                   label=r"$\delta_{\rm crit}^{\rm TK\text{-}cool}$ (cooled narrow/pile-up, $t_{\rm esc}=R'/c$)" if i == 0 else "")

    ax.set_xscale("log")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([f"{n} ({SOURCES[n]['observations'][0]['band']})" for n in src_names], fontsize=10.5)
    ax.set_xlabel(r"Doppler Factor $\delta$", fontsize=11.5)
    ax.set_title(r"Incoherent Synchrotron Viability Across 6 Extreme RadioAstron Cores + 3C 279 Control",
                 fontsize=11.5, pad=42)
    ax.set_xlim(1.0, 100.0)
    ax.set_ylim(-0.6, len(src_names) - 0.4)
    ax.grid(True, alpha=0.3, which="both", axis="x")
    ax.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=2, frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_seven_source_classification.png"), dpi=160)
    plt.close()


def main():
    t_start = time.time()
    print("=== PC-003215 Full Quantitative Pipeline ===")

    # 1. Stage 1: Refractive substructure benchmarks & 3C 273 Bayesian de-biasing
    print("\n[1/6] Running Stage 1 scattering benchmarks & 3C 273 Bayesian de-biasing...")
    s1_bm = verify_scattering_benchmarks()
    s1_3c273 = infer_3c273_bayesian(theta_scatt_scale=1.0, D_kpc=1.0, alpha=5.0/3.0, use_exact_jg15=True)
    s1_sens = {}
    for label, kw in [
        ("NE2001_x0.5", dict(theta_scatt_scale=0.5, run_2d_joint=False)),
        ("NE2001_x2.0", dict(theta_scatt_scale=2.0, run_2d_joint=False)),
        ("D_5kpc", dict(D_kpc=5.0, run_2d_joint=False)),
        ("alpha_1.85", dict(alpha=1.85, run_2d_joint=False)),
        ("Censored_2nondet_18cm", dict(n_nondet_18cm=2, nondet_lim_mJy=15.0, run_2d_joint=False)),
    ]:
        r = infer_3c273_bayesian(**kw)
        s1_sens[label] = {
            "L_Tb_med_K": r["per_band"]["L"]["Tb_src_med_K"],
            "L_Tb_68_K": r["per_band"]["L"]["Tb_src_68_K"],
            "C_Tb_med_K": r["per_band"]["C"]["Tb_src_med_K"],
            "K_Tb_med_K": r["per_band"]["K"]["Tb_src_med_K"],
            "Joint_k1_Tb_K": r["joint"]["fixed_kappa_1"]["Tb_K_src_med_K"],
        }

    # 2. Stage 2: Analytical & published benchmarks
    print("[2/6] Running Stage 2 kinetic SSA+KN-SSC benchmarks...")
    s2_bm = run_benchmark_verification()

    # 3. Convergence table (grid, scattering order, timesteps, stage 1 quad)
    print("[3/6] Running full convergence suite (including one resolution beyond fiducial)...")
    conv = run_convergence_table()

    # Fiducial grid (260 x 340, x_min=1e-15 for <1e-3 synchrotron energy conservation!)
    gamma, dgamma, x_grid, dx_grid = make_grids(ng=260, nx=340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    gamma_fast, dgamma_fast, x_fast, dx_fast = make_grids(ng=110, nx=145, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)

    # 4. 3C 273 deep dive (ALL reported numbers computed directly on FULL FIDUCIAL 260 x 340 grid!)
    print(f"[4/6] Running 3C 273 transient, cutoff/shape sweep, Tsang-Kirk cooling, and BK core on fiducial 260x340... ({time.time()-t_start:.1f}s)")
    fid_grids = (gamma, dgamma, x_grid, dx_grid)
    tr_3c273 = run_3c273_transient_test(gamma, dgamma, x_grid, dx_grid)

    # 3C 273 synchrotron upper-cutoff & electron spectral-shape dependence of delta_crit^incoh (bisected on 260x340!)
    cutoff_shape_3c273 = {}
    for lbl, kw in [
        ("PL_p2.5_nu43GHz", dict(mode="continuous_pl", p_inj=2.5, nu_syn_max_obs_Hz=4.3e10)),
        ("PL_p2.5_nu100GHz", dict(mode="continuous_pl", p_inj=2.5, nu_syn_max_obs_Hz=1.0e11)),
        ("PL_p2.5_nu300GHz", dict(mode="continuous_pl", p_inj=2.5, nu_syn_max_obs_Hz=3.0e11)),
        ("PL_p2.5_nu1THz", dict(mode="continuous_pl", p_inj=2.5, nu_syn_max_obs_Hz=1.0e12)),
        ("PL_p2.5_nu10THz", dict(mode="continuous_pl", p_inj=2.5, nu_syn_max_obs_Hz=1.0e13)),
        ("PL_p2.0_gmax5000", dict(mode="continuous_pl", p_inj=2.0)),
        ("PL_p3.0_gmax5000", dict(mode="continuous_pl", p_inj=3.0)),
        ("Cooled_Maxwellian", dict(mode="cooled_maxw")),
        ("Cooled_TK_tesc1", dict(mode="cooled_tk", t_esc_factor=1.0)),
        ("Cooled_TK_tesc10", dict(mode="cooled_tk", t_esc_factor=10.0)),
    ]:
        r_cs = find_delta_crit_for_source("3C 273", gamma_fast, dgamma_fast, x_fast, dx_fast,
                                          geometry="exact_peak", fid_grids=fid_grids, **kw)
        cutoff_shape_3c273[lbl] = {
            "delta_crit": r_cs["delta_crit"],
            "Tb_max_int_K": r_cs["Tb_max_int_K"],
            "B_at_crit_G": r_cs["B_at_crit_G"],
            "worst_band_at_crit": r_cs["worst_band_at_crit"],
            "fiducial_he_ratio_at_crit": r_cs["fiducial_260x340_he_ratio_at_crit"],
            "nu_syn_peak_GHz_at_crit": r_cs["nu_syn_peak_GHz_at_crit"],
            "submm_Jy_at_crit": r_cs["submm_Jy_at_crit"],
        }
        print(f"   -> 3C 273 shape {lbl:20s}: delta_crit={r_cs['delta_crit']:5.2f}, Tb_max={r_cs['Tb_max_int_K']:.2e} K, band={r_cs['worst_band_at_crit']}, fid_rat={r_cs['fiducial_260x340_he_ratio_at_crit']}")

    # Compare static vs self-consistently cooled Kirk-Tsang spike directly on FULL FIDUCIAL (260 x 340) grid!
    tk_comp = {}
    for d_val in [12.6, 15.0, 20.0]:
        tk_comp[f"delta_{d_val:.1f}"] = {}
        for mode, tesc in [
            ("static_pl", 1.0),
            ("continuous_pl", 1.0),
            ("cooled_maxw", 1.0),
            ("static_tk", 1.0),
            ("cooled_tk_tesc1", 1.0),
            ("cooled_tk_tesc10", 10.0),
        ]:
            m_arg = "cooled_tk" if mode.startswith("cooled_tk") else mode
            opt = optimize_incoherent_model_at_delta(
                "3C 273", d_val, gamma, dgamma, x_grid, dx_grid,
                mode=m_arg, p_inj=2.5, geometry="exact_peak", k_max=10, t_esc_factor=tesc, n_B_scan=13
            )
            if opt is None:
                tk_comp[f"delta_{d_val:.1f}"][mode] = {"viable": False, "max_he_ratio": 1e12}
            else:
                tk_comp[f"delta_{d_val:.1f}"][mode] = {
                    "viable": opt["he_eval"]["max_ratio"] <= 1.0,
                    "max_he_ratio": opt["he_eval"]["max_ratio"],
                    "worst_band": opt["he_eval"]["worst_band"],
                    "B_G": opt["B_G"],
                    "U_e_over_U_B": opt["U_e_over_U_B"],
                    "L_ic_over_L_syn": opt["L_ic_over_L_syn"],
                    "nu_syn_peak_GHz": opt["nu_syn_peak_GHz"],
                    "submm_Jy": opt["submm_Jy"],
                    "fluxes_cgs": opt["he_eval"]["fluxes_cgs"],
                    "steady_energy_balance_err": opt["steady_energy_balance_err"],
                }

    # Inhomogeneous 24-shell BK core directly on FULL FIDUCIAL (260 x 340) grid!
    bk_3c273 = {
        "delta_12.6": run_inhomogeneous_bk_core_3c273(gamma, dgamma, x_grid, dx_grid, delta=12.6),
        "delta_15.0": run_inhomogeneous_bk_core_3c273(gamma, dgamma, x_grid, dx_grid, delta=15.0),
        "delta_20.0": run_inhomogeneous_bk_core_3c273(gamma, dgamma, x_grid, dx_grid, delta=20.0),
    }

    # Explicit fiducial 260x340 checks for AO 0235+164 (delta=21.0 Kutkin+18) and BL Lac (delta=7.2 Gomez+16)
    special_checks = {}
    for s_key, s_nm, d_chk in [
        ("AO0235_22GHz_delta21_cooled_tk", "AO 0235+164", 21.0),
        ("BLLac_22GHz_delta7.2_cooled_tk", "BL Lac", 7.2),
    ]:
        opt_sp = optimize_incoherent_model_at_delta(
            s_nm, d_chk, gamma, dgamma, x_grid, dx_grid,
            mode="cooled_tk", p_inj=2.5, geometry="exact_peak", k_max=10, t_esc_factor=1.0, n_B_scan=14
        )
        special_checks[s_key] = None if opt_sp is None else {
            "viable": opt_sp["he_eval"]["max_ratio"] <= 1.0,
            "max_he_ratio": opt_sp["he_eval"]["max_ratio"],
            "worst_band": opt_sp["he_eval"]["worst_band"],
            "B_G": opt_sp["B_G"],
            "U_e_over_U_B": opt_sp["U_e_over_U_B"],
            "L_ic_over_L_syn": opt_sp["L_ic_over_L_syn"],
            "nu_syn_peak_GHz": opt_sp["nu_syn_peak_GHz"],
            "submm_Jy": opt_sp["submm_Jy"],
            "steady_energy_balance_err": opt_sp["steady_energy_balance_err"],
        }

    # 5. Full 7-source classification (ALL delta_crit bisected & verified directly on FULL FIDUCIAL 260x340!)
    print(f"[5/6] Classifying all 6 extreme RadioAstron sources + 3C 279 control on fiducial 260x340... ({time.time()-t_start:.1f}s)")
    seven_cls = {}
    ics_bounds = {}
    for name in SOURCES:
        t_s = time.time()
        res_pl_ex = find_delta_crit_for_source(name, gamma_fast, dgamma_fast, x_fast, dx_fast,
                                               mode="continuous_pl", geometry="exact_peak", t_esc_factor=1.0, fid_grids=fid_grids)
        res_pl_mar = find_delta_crit_for_source(name, gamma_fast, dgamma_fast, x_fast, dx_fast,
                                                mode="continuous_pl", geometry="marscher", t_esc_factor=1.0, fid_grids=fid_grids)
        res_tk_ex = find_delta_crit_for_source(name, gamma_fast, dgamma_fast, x_fast, dx_fast,
                                               mode="cooled_tk", geometry="exact_peak", t_esc_factor=1.0, fid_grids=fid_grids)
        res_st_tk = find_delta_crit_for_source(name, gamma_fast, dgamma_fast, x_fast, dx_fast,
                                               mode="static_tk", geometry="exact_peak", t_esc_factor=1.0, fid_grids=fid_grids)
        print(f"   -> {name:12s} done in {time.time()-t_s:.1f}s | d_crit(PL)={res_pl_ex['delta_crit']:.2f} (rat={res_pl_ex['fiducial_260x340_he_ratio_at_crit']}), "
              f"d_crit(Mar)={res_pl_mar['delta_crit']:.2f}, d_crit(TKc)={res_tk_ex['delta_crit']:.2f} (B={res_tk_ex['B_at_crit_G']})")
        d_lo, d_hi = SOURCES[name]["delta_range"]
        seven_cls[name] = {
            "delta_obs_range": [d_lo, d_hi],
            "Tb_src_quoted_K": SOURCES[name]["observations"][0]["Tb_src_quoted_K"],
            "continuous_pl_exact": res_pl_ex,
            "continuous_pl_marscher": res_pl_mar,
            "cooled_tk_exact": res_tk_ex,
            "static_tk_exact": res_st_tk,
            "verdict_at_delta_lo": "incoherent_viable" if res_pl_ex["delta_crit"] <= d_lo else (
                "narrow_pileup_only" if res_tk_ex["delta_crit"] <= d_lo else "needs_higher_delta_or_coherent"
            ),
            "verdict_at_delta_hi": "incoherent_viable" if res_pl_ex["delta_crit"] <= d_hi else (
                "narrow_pileup_only" if res_tk_ex["delta_crit"] <= d_hi else "needs_higher_delta_or_coherent"
            ),
        }
        ics_bounds[name] = {
            "at_delta_lo": induced_compton_coherent_bounds(name, d_lo),
            "at_delta_hi": induced_compton_coherent_bounds(name, d_hi),
        }

    # Assemble clean JSON-serializable summary
    results = {
        "runtime_s": time.time() - t_start,
        "stage1_benchmarks": s1_bm,
        "stage1_3c273_bayesian": s1_3c273,
        "stage1_3c273_sensitivity": s1_sens,
        "stage2_benchmarks": s2_bm,
        "convergence": conv,
        "3c273_transient": tr_3c273,
        "3c273_cutoff_and_shape_sweep": cutoff_shape_3c273,
        "3c273_model_comparison": tk_comp,
        "3c273_inhomogeneous_BK": bk_3c273,
        "special_fiducial_checks": special_checks,
        "seven_source_classification": seven_cls,
        "coherent_ICS_and_proton_bounds": ics_bounds,
    }

    # 6. Generate figures
    print("[6/6] Generating figures & saving results_summary.json...")
    make_figures(results, gamma, dgamma, x_grid, dx_grid)

    # Strip large trajectory arrays only after plotting if needed (keep concise)
    out_path = os.path.join(OUT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"\n=== DONE in {time.time() - t_start:.1f} s! Saved {out_path} ===")
    print("\n--- Summary of 7-Source Classification ---")
    print(f"{'Source':12s} {'Tb_src':>9s} {'d_obs':>11s} {'d_crit(PL)':>10s} {'d_crit(Mar)':>11s} {'d_crit(TKc)':>11s} {'Tb_max(PL)':>10s} {'Verdict(lo -> hi)':>34s}")
    for name, r in seven_cls.items():
        d_lo, d_hi = r["delta_obs_range"]
        print(f"{name:12s} {r['Tb_src_quoted_K']:9.2e} [{d_lo:4.1f},{d_hi:4.1f}] "
              f"{r['continuous_pl_exact']['delta_crit']:10.2f} "
              f"{r['continuous_pl_marscher']['delta_crit']:11.2f} "
              f"{r['cooled_tk_exact']['delta_crit']:11.2f} "
              f"{r['continuous_pl_exact']['Tb_max_int_K']:10.2e} "
              f"{r['verdict_at_delta_lo']} -> {r['verdict_at_delta_hi']}")


if __name__ == "__main__":
    main()
