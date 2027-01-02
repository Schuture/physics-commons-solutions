"""
Stage 3: Master Analysis & Reproducible Science Pipeline for PC-003215.

Executes and saves all quantitative results and diagnostic figures (100% offline deterministic):
  1. Stage 1 full refractive-substructure benchmarks, convergence table, and 3C 273 joint
     multi-frequency Bayesian de-biasing + sensitivity sweep.
  2. Stage 2 analytical & published limiting-case benchmarks + full numerical convergence table
     in (N_gamma, N_x), time steps N_t, and Compton scattering order k_max (including one
     resolution beyond the fiducial grid).
  3. Direct band-integrated high-energy comparisons (PRIMARY) against the cited published
     X-ray integrated energy fluxes F(E1..E2) [erg cm^-2 s^-1] and Fermi-LAT integrated photon
     fluxes F_ph(E_min..E_max) [ph cm^-2 s^-1] in Sec. 2.2 (with zero assumed model photon index
     Gamma), paired with explicit conditional single-energy (monochromatic) cross-checks.
  4. Refined adaptive magnetic-field search (dense global log-scan up to max(50 G, 50*B_char),
     adaptive fill across every None<->valid cliff or >10x ratio jump, plus two-stage local zoom)
     and verified <=2% Doppler brackets [delta_lo_fail, delta_hi_pass] directly on converged
     (260, 340) (k_max=10), plus explicit B'-search convergence verification.
  5. Source-specific low-gamma_min transition analysis for 3C 273, BL Lac, B0529+483, and
     AO 0235+164 (computing exact transition cutoffs gamma_min,trans(delta_hi) and source-specific
     delta_crit brackets at gamma_min = 50, 75, 100, 150, 200, 300, 1000).
  6. 3C 273 flagship deep-dive (transient survival over 34 d, gamma_min & HE-ceiling scan across
     primary jet fit / Kalita+17 total XMM 2.5-10 keV / strictly contemporaneous Bruni+17 LAT
     0.1-300 GeV, cutoff & shape sweep, and 24-shell Blandford-Konigl conical core).
  7. Unified seven-source classification + cross-source HE variants + induced Compton scattering
     (tau_ICS) and exact Rees (1968) proton-synchrotron Poynting-power bounds.
"""

import os
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

# Ensure single-thread determinism before matplotlib/scipy/numba heavy usage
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
    madsen_3c273_jet_nuFnu_cgs, madsen_3c273_jet_band_erg,
    nuFnu_1GeV_from_Fermi_ph, fermi_pl_band_ph
)
from stage1_scattering import (
    verify_scattering_benchmarks, infer_3c273_bayesian,
    sigma_ref_exact_jg15, theta_scatt_at_lambda_rad
)
from stage2_kinetic_ssc import (
    make_grids, compute_synchrotron_rates, compute_ic_kn_rates, compute_gg_opacity,
    solve_photon_field_fixed_electrons, evolve_coupled_kinetic,
    step_electrons_implicit, spherical_escape_fraction,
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


def integrate_model_band(obs_sed: dict, E1_keV: float, E2_keV: float,
                         kind: str = "energy", n_pts: int = 200) -> float:
    """
    Integrate total observer-frame model SED over [E1_keV, E2_keV]:
      - kind == 'energy': int_{E1}^{E2} (nu F_nu / E) dE = int nu F_nu d(ln E)  [erg cm^-2 s^-1]
      - kind == 'photon': int_{E1}^{E2} (nu F_nu / E^2) dE = int (nu F_nu / E_erg) d(ln E) [ph cm^-2 s^-1]
    Uses total emergent SED (synchrotron + multi-order KN-SSC; identical to IC for E >= 0.3 keV).
    """
    logE = np.log10(obs_sed["E_obs_keV"])
    nf = obs_sed["nuFnu_tot"]
    E_d = np.geomspace(E1_keV, E2_keV, n_pts)
    nf_d = np.interp(np.log10(E_d), logE, nf)
    lnE = np.log(E_d)
    if kind == "energy":
        return float(np.trapezoid(nf_d, lnE))
    elif kind == "photon":
        E_erg = E_d * (1.0e3 * EV_TO_ERG)
        return float(np.trapezoid(nf_d / E_erg, lnE))
    raise ValueError(f"Unknown band kind: {kind}")


def evaluate_he_band_ratio(obs_sed: dict, he_bounds: dict = None,
                           he_bands: dict = None, eval_mode: str = "band_integrated"):
    """
    Compare predicted observer-frame SED against measured high-energy constraints.
      - eval_mode == 'band_integrated' (PRIMARY): compares exact model integrals F(E1..E2) and
        F_ph(E_min..E_max) directly against cited published band-integrated limits in `he_bands`.
      - eval_mode == 'monochromatic' (CONDITIONAL CROSS-CHECK): compares monochromatic nu F_nu(E)
        against single-energy ceilings in `he_bounds` derived under assumed photon indices Gamma.
    Always computes and returns monochromatic diagnostic fluxes (and ratios if he_bounds provided).
    """
    logE = np.log10(obs_sed["E_obs_keV"])
    nuFnu_ic = obs_sed["nuFnu_ic"]

    def at_keV(E_keV):
        return float(np.interp(math.log10(E_keV), logE, nuFnu_ic))

    fluxes = {
        "10keV": at_keV(10.0),
        "100keV": at_keV(100.0),
        "2MeV": at_keV(2280.0),
        "1GeV": at_keV(1.0e6),
        "bol": obs_sed["F_ic_bol_cgs"],
    }

    mono_ratios = {}
    if he_bounds is not None:
        key_map = [
            ("10keV", "nuFnu_X_10keV_cgs"),
            ("100keV", "nuFnu_HX_100keV_cgs"),
            ("2MeV", "nuFnu_MeV_2MeV_cgs"),
            ("1GeV", "nuFnu_GeV_1GeV_cgs"),
            ("bol", "F_IC_bol_max_cgs"),
        ]
        for band, hkey in key_map:
            ceil = he_bounds.get(hkey, None)
            if ceil is not None:
                mono_ratios[band] = fluxes[band] / ceil

    band_ratios = {}
    band_values = {}
    if he_bands is not None:
        for b in he_bands["bands"]:
            val = integrate_model_band(obs_sed, b["E1_keV"], b["E2_keV"], kind=b["kind"])
            band_values[b["name"]] = val
            band_ratios[b["name"]] = val / b["limit"]

    if eval_mode == "band_integrated":
        if not band_ratios:
            raise ValueError("eval_mode='band_integrated' requires non-empty he_bands.")
        ratios = band_ratios
    elif eval_mode == "monochromatic":
        if not mono_ratios:
            raise ValueError("eval_mode='monochromatic' requires non-empty he_bounds.")
        ratios = mono_ratios
    else:
        raise ValueError(f"Unknown eval_mode: {eval_mode}")

    worst_band = max(ratios, key=ratios.get)
    mono_worst = max(mono_ratios, key=mono_ratios.get) if mono_ratios else None
    band_worst = max(band_ratios, key=band_ratios.get) if band_ratios else None
    return {
        "eval_mode": eval_mode,
        "max_ratio": ratios[worst_band],
        "worst_band": worst_band,
        "ratios": ratios,
        "active_bands": list(ratios.keys()),
        "band_ratios": band_ratios,
        "band_values": band_values,
        "band_max_ratio": band_ratios[band_worst] if band_worst else None,
        "band_worst_band": band_worst,
        "mono_ratios": mono_ratios,
        "mono_max_ratio": mono_ratios[mono_worst] if mono_worst else None,
        "mono_worst_band": mono_worst,
        "fluxes_cgs": fluxes,
    }


def find_density_to_match_Tb(shape_N: np.ndarray, gamma, dgamma, x_grid, dx_grid,
                             B_G: float, R_cm: float, x_target: float, Tb_target: float):
    """
    For a given unnormalized electron distribution shape_N(gamma) and magnetic field B_G,
    solve for the exact density multiplier scale > 0 that matches T_b,int(x_target) = Tb_target.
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

    nu_t = x_target * M_EC2_ERG / H_PLANCK
    Tb_thick = (C_LIGHT**2 * M_EC2_ERG * x_target**2 * ndot_t) / (8.0 * math.pi * K_BOLTZ * nu_t**3 * alpha_t)
    ratio = Tb_target / Tb_thick
    if ratio >= 0.999:
        return None, Tb_thick, 0.0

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
    geometry: str = "exact_peak", k_max: int = 10, t_esc_factor: float = 1.0,
    n_B_scan: int = 22, B_center_override: float = None, nu_syn_max_obs_Hz: float = None,
    he_bounds_override: dict = None, he_bands_override: dict = None,
    eval_mode: str = "band_integrated", compute_final_gg: bool = False,
    obs_idx: int = 0, stop_if_viable: bool = False, B_hints: list = None
):
    """
    Globally optimize comoving magnetic field B' for a given source, Doppler factor delta,
    and electron-model family ('static_pl', 'continuous_pl', 'cooled_maxw', 'static_tk', 'cooled_tk').

    Refined three-stage B' search (never skips narrow high-B' islands or clips M87):
      - Range: [max(5e-3 * B_char, 1e-8 G), min(1000 * B_char, max(12 G, 50 * B_char))].
      - Stage 1: `n_B_scan` (default 22) log-spaced points scanned high-B' -> low-B' (optional
        exact early exit if `stop_if_viable=True` finds a verified <=1.0 solution; if B_hints is
        provided with stop_if_viable=True, hints are checked first).
      - Stage 1b: Adaptive 2-point geometric fill inside adjacent Stage-1 intervals where
        feasibility transitions (None <-> valid) OR where max_ratio jumps by > 20x near viability.
      - Stage 2: Local geometric zoom around global best B' (skipped during early-exit bisection
        only if global best ratio > 2.5; full two-stage zoom [0.65, 1.55] + [0.86, 1.16] otherwise).
    """
    src = SOURCES[src_name]
    he_bounds = src["he_bounds"] if he_bounds_override is None else he_bounds_override
    he_bands = src["he_bands"] if he_bands_override is None else he_bands_override
    geom = source_comoving_geometry(src_name, obs_idx=obs_idx, geometry=geometry)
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
    B_lo = max(B_char * 5e-3, 1e-8)
    B_hi = min(B_char * 1000.0, max(12.0, 50.0 * B_char))

    def eval_B(B_G: float):
        if mode in ("static_pl", "continuous_pl"):
            g_min_eff = max(2.0, float(g_min_inj))
            if nu_syn_max_obs_Hz is not None:
                nu_max_p = nu_syn_max_obs_Hz * (1.0 + z) / delta
                x_max_p = H_PLANCK * nu_max_p / M_EC2_ERG
                g_max_eff = math.sqrt(x_max_p / max(1.5 * (B_G / B_CRIT), 1e-30))
                g_max_eff = min(max(g_max_eff, 1.5 * max(g_req, g_min_eff)), 0.8 * gamma[-1])
            else:
                g_max_eff = min(float(g_max_inj), 0.8 * gamma[-1])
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
            diag["N_e"] = N_e
        else:
            scale0, Tb_thick0, tau0 = find_density_to_match_Tb(
                shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, x_target, Tb_target
            )
            if scale0 is None:
                return None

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
                N_curr, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, k_max=k_max, tol=1e-5, include_gg=False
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
        he_eval = evaluate_he_band_ratio(obs_sed, he_bounds=he_bounds, he_bands=he_bands, eval_mode=eval_mode)
        tau_at_obs = float(np.interp(math.log(x_target), np.log(x_grid), diag["tau_ssa"]))
        Tb_achieved = float(np.interp(math.log(x_target), np.log(x_grid), diag["Tb_int"]))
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
            "tau_gg_1GeV": 0.0,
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

    def _finish(b_res):
        if b_res is not None and compute_final_gg:
            tau_gg = compute_gg_opacity(b_res["diag"]["n_tot"], x_grid, dx_grid, R_cm)
            b_res["diag"]["tau_gg"] = tau_gg
            x_1GeV_p = (1e9 * EV_TO_ERG / M_EC2_ERG) * (1.0 + z) / delta
            b_res["tau_gg_1GeV"] = float(np.interp(math.log(x_1GeV_p), np.log(x_grid), tau_gg))
        return b_res

    # Optional fast exact viability check on B_hints during bisection interior steps
    if stop_if_viable and B_hints:
        for bh in B_hints:
            if bh is not None and B_lo <= bh <= B_hi:
                cand = eval_B(float(bh))
                if cand is not None and (best is None or cand["he_eval"]["max_ratio"] < best["he_eval"]["max_ratio"]):
                    best = cand
                if best is not None and best["he_eval"]["max_ratio"] <= 1.0:
                    return _finish(best)

    if B_center_override is not None:
        B_stage1 = np.geomspace(max(B_center_override * 0.4, 1e-8), min(B_center_override * 2.5, B_hi), n_B_scan)
        do_adaptive = False
    else:
        # Scan high-B' -> low-B' so high-B' viable islands trigger immediate exact exit when stop_if_viable=True
        B_stage1 = np.geomspace(B_lo, B_hi, max(18, n_B_scan))[::-1]
        do_adaptive = True

    cands = [None] * len(B_stage1)
    for i, B_G in enumerate(B_stage1):
        cand = eval_B(float(B_G))
        cands[i] = cand
        if cand is not None and (best is None or cand["he_eval"]["max_ratio"] < best["he_eval"]["max_ratio"]):
            best = cand
        if stop_if_viable and best is not None and best["he_eval"]["max_ratio"] <= 1.0:
            return _finish(best)

    if do_adaptive:
        # Stage 1b: adaptive 2-pt fill across feasibility cliffs (None <-> valid) or >20x jumps near viability
        for i in range(len(B_stage1) - 1):
            c1, c2 = cands[i], cands[i + 1]
            need_fill = ((c1 is None) != (c2 is None))
            if not need_fill and c1 is not None and c2 is not None:
                r1, r2 = c1["he_eval"]["max_ratio"], c2["he_eval"]["max_ratio"]
                if min(r1, r2) < 50.0 and max(r1, r2) / max(min(r1, r2), 1e-30) > 20.0:
                    need_fill = True
            if need_fill:
                for B_G in np.geomspace(B_stage1[i], B_stage1[i + 1], 4)[1:-1]:
                    cand = eval_B(float(B_G))
                    if cand is not None and (best is None or cand["he_eval"]["max_ratio"] < best["he_eval"]["max_ratio"]):
                        best = cand
                    if stop_if_viable and best is not None and best["he_eval"]["max_ratio"] <= 1.0:
                        return _finish(best)

        # Stage 2: local zoom around global best B'
        if best is not None:
            if stop_if_viable:
                if best["he_eval"]["max_ratio"] < 2.5:
                    b0 = best["B_G"]
                    for B_G in np.geomspace(max(b0 * 0.70, B_lo), min(b0 * 1.42, B_hi), 5):
                        cand = eval_B(float(B_G))
                        if cand is not None and cand["he_eval"]["max_ratio"] < best["he_eval"]["max_ratio"]:
                            best = cand
                        if best["he_eval"]["max_ratio"] <= 1.0:
                            return _finish(best)
            else:
                for mult_lo, mult_hi, n_loc in [(0.65, 1.55, 7), (0.86, 1.16, 5)]:
                    b0 = best["B_G"]
                    for B_G in np.geomspace(max(b0 * mult_lo, B_lo), min(b0 * mult_hi, B_hi), n_loc):
                        cand = eval_B(float(B_G))
                        if cand is not None and cand["he_eval"]["max_ratio"] < best["he_eval"]["max_ratio"]:
                            best = cand

    return _finish(best)


def run_convergence_table():
    """
    Mandatory convergence study across:
      1. Grid resolution (N_gamma, N_x): (120,160), (180,240), (260,340) [fiducial], (380,500) [one beyond!]
      2. Scattering order k_max: 1, 2, 3, 4, 6, 10, 14
      3. Time steps N_t: 25, 50, 100, 200 on 3C 273 transient evolution
      4. Stage 1 scattering quadrature (n_q, n_phi): (40,8), (80,16), (160,32), (320,64)
    """
    conv = {"grid": [], "orders": [], "timesteps": [], "stage1_quad": []}

    geom = source_comoving_geometry("3C 273", obs_idx=0, geometry="exact_peak")
    delta = 14.0
    R_cm = geom["R_cm"]
    B_G = 5.0e-4
    nu_p = geom["freq_obs_Hz"] * (1.0 + geom["z"]) / delta
    x_t = H_PLANCK * nu_p / M_EC2_ERG
    Tb_t = geom["Tb_src_eff_K"] / delta

    for ng, nx in [(120, 160), (180, 240), (260, 340), (380, 500)]:
        gamma, dgamma, x_grid, dx_grid = make_grids(ng=ng, nx=nx, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
        shape = np.where((gamma >= 50.0) & (gamma <= 5000.0), gamma**(-2.5), 0.0)
        sc, _, _ = find_density_to_match_Tb(shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, x_t, Tb_t)
        d = solve_photon_field_fixed_electrons(sc * shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, k_max=10)
        obs = boost_sed_to_observer(d, delta, geom["z"], geom["D_L_cm"])
        he = evaluate_he_band_ratio(obs, he_bounds=SOURCES["3C 273"]["he_bounds"],
                                    he_bands=SOURCES["3C 273"]["he_bands"], eval_mode="band_integrated")
        conv["grid"].append({
            "ng": ng, "nx": nx,
            "L_syn": d["L_syn"], "L_ic": d["L_ic"], "L_ic_over_L_syn": d["L_ic"] / d["L_syn"],
            "nuFnu_2MeV": he["fluxes_cgs"]["2MeV"],
            "nuFnu_1GeV": he["fluxes_cgs"]["1GeV"],
            "F_ph_LAT_0.1_300GeV": he["band_values"]["LAT_0.1_300GeV"],
            "syn_energy_rel_err": d["syn_energy_rel_err"],
        })

    gamma, dgamma, x_grid, dx_grid = make_grids(ng=260, nx=340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    shape = np.where((gamma >= 50.0) & (gamma <= 5000.0), gamma**(-2.5), 0.0)
    sc, _, _ = find_density_to_match_Tb(shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, x_t, Tb_t)
    for km in [1, 2, 3, 4, 6, 10, 14]:
        d = solve_photon_field_fixed_electrons(sc * shape, gamma, dgamma, x_grid, dx_grid, B_G, R_cm, k_max=km)
        obs = boost_sed_to_observer(d, delta, geom["z"], geom["D_L_cm"])
        he = evaluate_he_band_ratio(obs, he_bounds=SOURCES["3C 273"]["he_bounds"],
                                    he_bands=SOURCES["3C 273"]["he_bands"], eval_mode="band_integrated")
        conv["orders"].append({
            "k_max": km, "L_ic": d["L_ic"], "L_ic_over_L_syn": d["L_ic"] / d["L_syn"],
            "nuFnu_100keV": he["fluxes_cgs"]["100keV"],
            "nuFnu_2MeV": he["fluxes_cgs"]["2MeV"],
            "nuFnu_1GeV": he["fluxes_cgs"]["1GeV"],
        })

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

    th18 = theta_scatt_at_lambda_rad(0.75, 17.973)
    th135 = theta_scatt_at_lambda_rad(0.75, 1.348)
    for nq, nphi in [(40, 8), (80, 16), (160, 32), (320, 64)]:
        s18 = 5000.0 * sigma_ref_exact_jg15(164000.0, 17.973, 570.0, th18, n_q=nq, n_phi=nphi)
        s135 = 3400.0 * sigma_ref_exact_jg15(103000.0, 1.348, 26.0, th135, n_q=nq, n_phi=nphi)
        conv["stage1_quad"].append({"n_q": nq, "n_phi": nphi, "sref_18cm_mJy": s18, "sref_1.35cm_mJy": s135})

    return conv


def run_3c273_transient_test(gamma, dgamma, x_grid, dx_grid):
    """
    Impulsive flare survival test for 3C 273 over the observed 34-day detection window
    (2012-12-30 to 2013-02-02) at delta = 12.6, 15.0, 20.0 (gamma_min = 50) AND at
    delta = 15.0, 18.0 (gamma_min = 300), evolving with Q_e = 0 (no ongoing re-acceleration).
    """
    geom = source_comoving_geometry("3C 273", obs_idx=0, geometry="exact_peak")
    R_cm = geom["R_cm"]
    t_cross = R_cm / C_LIGHT
    z = geom["z"]
    dt_obs_s = SOURCES["3C 273"]["dt_obs_days"] * DAY_TO_S

    out = {}
    cases = [
        ("delta_12.6", 12.6, 50.0),
        ("delta_15.0", 15.0, 50.0),
        ("delta_20.0", 20.0, 50.0),
        ("delta_15.0_gmin300", 15.0, 300.0),
        ("delta_18.0_gmin300", 18.0, 300.0),
    ]
    for key, delta, g_min_val in cases:
        nu_p = geom["freq_obs_Hz"] * (1.0 + z) / delta
        x_t = H_PLANCK * nu_p / M_EC2_ERG
        dt_prime_s = dt_obs_s * delta / (1.0 + z)

        opt0 = optimize_incoherent_model_at_delta(
            "3C 273", delta, gamma, dgamma, x_grid, dx_grid,
            mode="static_pl", p_inj=2.5, g_min_inj=g_min_val, g_max_inj=5000.0,
            n_B_scan=26, eval_mode="band_integrated"
        )
        B_opt = opt0["B_G"]
        N_init = opt0["diag"]["N_e"]

        res = evolve_coupled_kinetic(
            gamma, dgamma, x_grid, dx_grid, N_init,
            lambda t: np.zeros_like(gamma), B_opt, R_cm, t_end=dt_prime_s,
            n_steps=50, t_esc_e=1e40, k_max=6, n_sub_iter=2, log_time_steps=True, record_snapshots=True
        )
        t_obs_days = [s["t_s"] * (1.0 + z) / (delta * DAY_TO_S) for s in res["snapshots"]]
        Tb_src_traj = [float(np.interp(math.log(x_t), np.log(x_grid), s["Tb_int"])) * delta for s in res["snapshots"]]
        t_half_obs = None
        for td, tbv in zip(t_obs_days, Tb_src_traj):
            if tbv <= 0.5 * geom["Tb_src_eff_K"]:
                t_half_obs = td
                break
        out[key] = {
            "delta": delta, "g_min_inj": g_min_val, "B_opt_G": B_opt,
            "initial_max_he_ratio": opt0["he_eval"]["max_ratio"],
            "initial_worst_band": opt0["he_eval"]["worst_band"],
            "initial_band_ratios": opt0["he_eval"]["band_ratios"],
            "initial_mono_max_ratio": opt0["he_eval"]["mono_max_ratio"],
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


def run_inhomogeneous_bk_core_3c273(gamma, dgamma, x_grid, dx_grid, delta: float = 15.0, g_min_inj: float = 50.0):
    """
    Inhomogeneous multi-zone Blandford-Konigl conical core test for 3C 273:
      B'(r) = B_0 * (r / r_0)^(-1),  n_e'(r) = n_0 * (r / r_0)^(-1.80),  R'(r) = R_0 * (r / r_0)
    Calibrated at r_0 to match Stage 1's 22 GHz core and summed across N_z = 24 radiatively-decoupled
    logarithmic shells over r/r_0 in [0.5, 45.0] (uniformly scaled by aspect_norm to match S_22 = 3.4 Jy).
    """
    geom = source_comoving_geometry("3C 273", obs_idx=0, geometry="exact_peak")
    z = geom["z"]
    D_L_cm = geom["D_L_cm"]
    R0 = geom["R_cm"]
    nu_p22 = geom["freq_obs_Hz"] * (1.0 + z) / delta
    x_22 = H_PLANCK * nu_p22 / M_EC2_ERG
    Tb_22 = geom["Tb_src_eff_K"] / delta

    opt1 = optimize_incoherent_model_at_delta(
        "3C 273", delta, gamma, dgamma, x_grid, dx_grid,
        mode="static_pl", p_inj=2.5, g_min_inj=g_min_inj, g_max_inj=5000.0,
        n_B_scan=26, eval_mode="band_integrated"
    )
    B0 = opt1["B_G"]
    shape = np.where((gamma >= g_min_inj) & (gamma <= 5000.0), gamma**(-2.5), 0.0)
    sc0, _, _ = find_density_to_match_Tb(shape, gamma, dgamma, x_grid, dx_grid, B0, R0, x_22, Tb_22)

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

    fac = (delta**4) / (4.0 * math.pi * D_L_cm**2)
    nu_obs = (x_grid * M_EC2_ERG / H_PLANCK) * (delta / (1.0 + z))
    nuFnu_syn_22_target = 22.236e9 * 3.4 * JY_TO_CGS
    nuFnu_syn_22_raw = float(np.interp(math.log10(22.236e9), np.log10(nu_obs), raw_syn * fac))
    aspect_norm = nuFnu_syn_22_target / max(nuFnu_syn_22_raw, 1e-60)

    nuFnu_syn_tot = raw_syn * fac * aspect_norm
    nuFnu_ic_tot = raw_ic * fac * aspect_norm
    S_17 = float(np.interp(math.log10(1.668e9), np.log10(nu_obs), nuFnu_syn_tot)) / (1.668e9 * JY_TO_CGS)
    S_48 = float(np.interp(math.log10(4.836e9), np.log10(nu_obs), nuFnu_syn_tot)) / (4.836e9 * JY_TO_CGS)
    S_22 = float(np.interp(math.log10(22.236e9), np.log10(nu_obs), nuFnu_syn_tot)) / (22.236e9 * JY_TO_CGS)
    alpha_radio_bk = math.log(S_22 / S_17) / math.log(22.236 / 1.668)

    E_obs_keV = (H_PLANCK * nu_obs) / (1.0e3 * EV_TO_ERG)
    obs_bk = {
        "nu_obs_Hz": nu_obs, "E_obs_keV": E_obs_keV,
        "nuFnu_tot": nuFnu_syn_tot + nuFnu_ic_tot,
        "nuFnu_ic": nuFnu_ic_tot, "nuFnu_syn": nuFnu_syn_tot,
        "F_ic_bol_cgs": float(np.sum(nuFnu_ic_tot * dx_grid / x_grid)),
        "F_syn_bol_cgs": float(np.sum(nuFnu_syn_tot * dx_grid / x_grid)),
    }
    he_bk = evaluate_he_band_ratio(obs_bk, he_bounds=SOURCES["3C 273"]["he_bounds"],
                                   he_bands=SOURCES["3C 273"]["he_bands"], eval_mode="band_integrated")
    he_1z = opt1["he_eval"]
    return {
        "delta": delta, "g_min_inj": g_min_inj, "B0_G": B0, "aspect_norm": aspect_norm,
        "S_1.67GHz_Jy": S_17, "S_4.84GHz_Jy": S_48, "S_22.24GHz_Jy": S_22,
        "alpha_radio_BK": alpha_radio_bk, "alpha_radio_obs": -0.15,
        "BK_max_he_ratio": he_bk["max_ratio"], "BK_worst_band": he_bk["worst_band"],
        "BK_band_ratios": he_bk["band_ratios"],
        "BK_mono_max_ratio": he_bk["mono_max_ratio"],
        "onezone_max_he_ratio": he_1z["max_ratio"],
        "BK_to_1zone_IC_bol_ratio": obs_bk["F_ic_bol_cgs"] / max(opt1["obs_sed"]["F_ic_bol_cgs"], 1e-60),
    }


def induced_compton_coherent_bounds(src_name: str, delta: float):
    """Exact induced Compton scattering (ICS) escape bounds & Rees (1968) proton-synchrotron Poynting power."""
    src = SOURCES[src_name]
    geom = source_comoving_geometry(src_name, obs_idx=0, geometry="exact_peak")
    R_cm = geom["R_cm"]
    nu_p = geom["freq_obs_Hz"] * (1.0 + geom["z"]) / delta
    Tb_int = geom["Tb_src_eff_K"] / delta
    alpha = src["alpha_radio"]
    kt_mc2 = K_BOLTZ * Tb_int / M_EC2_ERG

    n_cold_max = 1.0 / (2.0 * abs(1.0 - alpha) * SIGMA_T * R_cm * kt_mc2)
    n_g10_max = n_cold_max * (10.0**3)
    n_plasma_nu = math.pi * M_E * (nu_p**2) / (E_CHARGE**2)
    tau_ics_at_nu_p = 2.0 * abs(1.0 - alpha) * SIGMA_T * n_plasma_nu * R_cm * kt_mc2

    B_rees_G = (2.0 * math.pi * M_E * C_LIGHT * nu_p) / E_CHARGE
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
                               g_min_inj: float = 50.0, g_max_inj: float = 5000.0,
                               nu_syn_max_obs_Hz: float = None,
                               he_bounds_override: dict = None,
                               he_bands_override: dict = None,
                               eval_mode: str = "band_integrated",
                               fid_grids=None, obs_idx: int = 0,
                               rel_bracket_tol: float = 0.025):
    """
    Determine exact verified critical Doppler bracket [delta_lo_fail, delta_hi_pass] (relative
    width <= rel_bracket_tol, default 2%) directly on the FULL FIDUCIAL (260, 340) grid (k_max=10):
      1. Coarse (110, 145) 12-point scan + 4 coarse bisection steps localizes d_est and B_hint.
      2. Fiducial (260, 340) verifies d_a (failing across ALL B' in refined scan) and d_b (passing),
         auto-expanding if needed, and bisects until (d_b - d_a) / d_b <= rel_bracket_tol.
      3. Runs a full un-short-circuited refined B' optimization at the verified passing endpoint
         d_b (with gamma-gamma opacity) so every reported observable corresponds to a strictly
         verified viable (ratio <= 1.0) state, while delta_lo_fail verifies exclusion (ratio > 1.0
         or no steady-state solution).
    """
    geom = source_comoving_geometry(src_name, obs_idx=obs_idx, geometry=geometry)
    Tb_src = geom["Tb_src_eff_K"]
    d_lo_0 = max(1.0, Tb_src / 1.5e13)
    d_hi_0 = max(5.0, Tb_src / 3.5e10)
    d_min_obs, d_max_obs = SOURCES[src_name]["delta_range"]
    d_lo_0 = max(1.0, min(d_lo_0, 0.35 * d_min_obs))
    d_hi_0 = max(d_hi_0, 2.5 * d_max_obs)
    d_grid = np.geomspace(d_lo_0, d_hi_0, 10)

    gf, dgf, xf, dxf = (gamma_c, dgamma_c, x_c, dx_c) if fid_grids is None else fid_grids

    def _eval_c(d_val: float, hints=None):
        return optimize_incoherent_model_at_delta(
            src_name, d_val, gamma_c, dgamma_c, x_c, dx_c,
            mode=mode, p_inj=p_inj, g_min_inj=g_min_inj, g_max_inj=g_max_inj,
            geometry=geometry, k_max=8, t_esc_factor=t_esc_factor, n_B_scan=20,
            nu_syn_max_obs_Hz=nu_syn_max_obs_Hz, he_bounds_override=he_bounds_override,
            he_bands_override=he_bands_override, eval_mode=eval_mode, obs_idx=obs_idx,
            stop_if_viable=True, B_hints=hints
        )

    def _eval_f(d_val: float, stop_viable: bool = True, hints=None, final_gg: bool = False):
        return optimize_incoherent_model_at_delta(
            src_name, d_val, gf, dgf, xf, dxf,
            mode=mode, p_inj=p_inj, g_min_inj=g_min_inj, g_max_inj=g_max_inj,
            geometry=geometry, k_max=10, t_esc_factor=t_esc_factor, n_B_scan=22,
            nu_syn_max_obs_Hz=nu_syn_max_obs_Hz, he_bounds_override=he_bounds_override,
            he_bands_override=he_bands_override, eval_mode=eval_mode, obs_idx=obs_idx,
            stop_if_viable=stop_viable, B_hints=hints, compute_final_gg=final_gg
        )

    # Step 1: Coarse scan + coarse bisection
    rows = []
    b_hint = None
    for d in d_grid:
        res = _eval_c(float(d), hints=[b_hint] if b_hint is not None else None)
        if res is None:
            rows.append((float(d), 1e12, Tb_src / float(d), 0.0, "impossible"))
        else:
            r_v = res["he_eval"]["max_ratio"]
            rows.append((float(d), r_v, res["Tb_target_int_K"], res["B_G"], res["he_eval"]["worst_band"]))
            if r_v <= 1.0 and b_hint is None:
                b_hint = res["B_G"]

    ds = np.array([r[0] for r in rows])
    rats = np.array([r[1] for r in rows])

    if np.all(rats <= 1.0):
        d_a = float(ds[0])
        d_b = float(ds[0])
    elif np.all(rats > 1.0):
        d_a = float(ds[-2])
        d_b = float(ds[-1])
    else:
        cross_idx = 0
        for i in range(len(rats) - 1):
            if rats[i] > 1.0 and rats[i + 1] <= 1.0:
                cross_idx = i
        ca, cb = float(ds[cross_idx]), float(ds[cross_idx + 1])
        for _ in range(3):
            cm = math.sqrt(ca * cb)
            rc = _eval_c(cm, hints=[b_hint] if b_hint is not None else None)
            if rc is not None and rc["he_eval"]["max_ratio"] <= 1.0:
                cb = cm
                b_hint = rc["B_G"]
            else:
                ca = cm
        d_est = math.sqrt(ca * cb)
        d_a = max(1.0, d_est * 0.93)
        d_b = d_est * 1.08

    # Step 2: Fiducial (260, 340) bracketing & bisection
    hints = [b_hint] if b_hint is not None else []
    r_a = _eval_f(d_a, stop_viable=True, hints=hints)
    val_a = 1e12 if r_a is None else r_a["he_eval"]["max_ratio"]
    for _ in range(5):
        if val_a > 1.0 or d_a <= 1.01:
            break
        d_b, r_b, val_b = d_a, r_a, val_a
        hints = [r_a["B_G"]]
        d_a = max(1.0, d_a / 1.30)
        r_a = _eval_f(d_a, stop_viable=True, hints=hints)
        val_a = 1e12 if r_a is None else r_a["he_eval"]["max_ratio"]

    if d_b <= d_a:
        d_b = d_a * 1.15
    r_b = _eval_f(d_b, stop_viable=True, hints=hints)
    val_b = 1e12 if r_b is None else r_b["he_eval"]["max_ratio"]
    for _ in range(5):
        if val_b <= 1.0:
            break
        d_a, r_a, val_a = d_b, r_b, val_b
        d_b = d_b * 1.30
        r_b = _eval_f(d_b, stop_viable=True, hints=hints)
        val_b = 1e12 if r_b is None else r_b["he_eval"]["max_ratio"]

    if val_a <= 1.0:
        status = "viable_all_delta"
        d_lo_fail = d_a
        d_hi_pass = d_a
        fail_res = r_a
        pass_res = _eval_f(d_hi_pass, stop_viable=False, final_gg=True)
        delta_crit = d_a
    elif val_b > 1.0:
        status = "violated_all_delta"
        d_lo_fail = d_b
        d_hi_pass = d_b
        fail_res = r_b
        pass_res = r_b
        delta_crit = d_b
    else:
        hints = [r_b["B_G"]]
        while (d_b - d_a) / d_b > rel_bracket_tol:
            d_mid = math.sqrt(d_a * d_b)
            r_mid = _eval_f(d_mid, stop_viable=True, hints=hints)
            val_m = 1e12 if r_mid is None else r_mid["he_eval"]["max_ratio"]
            if val_m > 1.0:
                d_a, r_a, val_a = d_mid, r_mid, val_m
            else:
                d_b, r_b, val_b = d_mid, r_mid, val_m
                hints = [r_mid["B_G"]]
        status = "crossed"
        d_lo_fail = d_a
        d_hi_pass = d_b
        fail_res = r_a
        # Full un-short-circuited global B' optimization at verified passing endpoint d_hi_pass
        pass_res = _eval_f(d_hi_pass, stop_viable=False, final_gg=True)
        if pass_res is None:
            pass_res = r_b
        delta_crit = math.sqrt(d_lo_fail * d_hi_pass)

    Tb_max_int = Tb_src / delta_crit
    return {
        "eval_mode": eval_mode,
        "delta_crit": float(delta_crit),
        "delta_bracket": [float(d_lo_fail), float(d_hi_pass)],
        "delta_lo_fail": float(d_lo_fail),
        "delta_hi_pass": float(d_hi_pass),
        "ratio_at_delta_lo_fail": None if fail_res is None else float(fail_res["he_eval"]["max_ratio"]),
        "worst_band_at_fail": "no_solution" if fail_res is None else fail_res["he_eval"]["worst_band"],
        "ratio_at_delta_hi_pass": None if pass_res is None else float(pass_res["he_eval"]["max_ratio"]),
        "worst_band_at_pass": "none" if pass_res is None else pass_res["he_eval"]["worst_band"],
        "band_ratios_at_pass": {} if pass_res is None else pass_res["he_eval"]["band_ratios"],
        "mono_max_ratio_at_pass": None if pass_res is None else pass_res["he_eval"]["mono_max_ratio"],
        "mono_worst_band_at_pass": None if pass_res is None else pass_res["he_eval"]["mono_worst_band"],
        "Tb_max_int_K": float(Tb_max_int),
        "B_at_pass_G": None if pass_res is None else float(pass_res["B_G"]),
        "Ue_over_UB_at_pass": None if pass_res is None else float(pass_res["U_e_over_U_B"]),
        "LIC_over_Lsyn_at_pass": None if pass_res is None else float(pass_res["L_ic_over_L_syn"]),
        "tau_gg_1GeV_at_pass": None if pass_res is None else float(pass_res["tau_gg_1GeV"]),
        "active_bands": [] if pass_res is None else pass_res["he_eval"]["active_bands"],
        "nu_syn_peak_GHz_at_pass": None if pass_res is None else float(pass_res["nu_syn_peak_GHz"]),
        "submm_Jy_at_pass": None if pass_res is None else pass_res["submm_Jy"],
        "status": status,
        "coarse_scan": [
            {"delta": r[0], "he_ratio": r[1], "Tb_int_K": r[2], "B_G": r[3], "worst_band": r[4]}
            for r in rows
        ],
    }


def _pack_dcrit_short(r: dict) -> dict:
    return {
        "eval_mode": r["eval_mode"],
        "delta_crit": r["delta_crit"],
        "delta_bracket": r["delta_bracket"],
        "delta_lo_fail": r["delta_lo_fail"],
        "delta_hi_pass": r["delta_hi_pass"],
        "ratio_at_delta_lo_fail": r["ratio_at_delta_lo_fail"],
        "worst_band_at_fail": r["worst_band_at_fail"],
        "ratio_at_delta_hi_pass": r["ratio_at_delta_hi_pass"],
        "worst_band_at_pass": r["worst_band_at_pass"],
        "band_ratios_at_pass": r["band_ratios_at_pass"],
        "mono_max_ratio_at_pass": r["mono_max_ratio_at_pass"],
        "Tb_max_int_K": r["Tb_max_int_K"],
        "B_at_pass_G": r["B_at_pass_G"],
        "Ue_over_UB_at_pass": r["Ue_over_UB_at_pass"],
        "LIC_over_Lsyn_at_pass": r["LIC_over_Lsyn_at_pass"],
        "active_bands": r["active_bands"],
        "nu_syn_peak_GHz_at_pass": r["nu_syn_peak_GHz_at_pass"],
        "submm_Jy_at_pass": r["submm_Jy_at_pass"],
        "status": r["status"],
    }


def find_gmin_transition_at_delta(src_name: str, delta: float, gf, dgf, xf, dxf,
                                  he_bands_override: dict = None, eval_mode: str = "band_integrated"):
    """
    Directly bisect the source-specific minimum injection Lorentz factor transition
    [gmin_lo_fail, gmin_hi_pass] at fixed Doppler factor delta on the converged (260, 340) grid
    (p=2.5, gamma_max=5000, exact-peak geometry).
    """
    def _chk(gm, stop_v=True):
        return optimize_incoherent_model_at_delta(
            src_name, delta, gf, dgf, xf, dxf,
            mode="continuous_pl", p_inj=2.5, g_min_inj=float(gm), g_max_inj=5000.0,
            geometry="exact_peak", k_max=10, t_esc_factor=1.0, n_B_scan=22,
            he_bands_override=he_bands_override, eval_mode=eval_mode, stop_if_viable=stop_v
        )

    probe_grid = [50.0, 75.0, 100.0, 125.0, 150.0, 175.0, 200.0, 250.0, 300.0, 400.0]
    probe_out = {}
    g_lo, g_hi = None, None
    r_lo, r_hi = None, None
    for gm in probe_grid:
        res = _chk(gm, stop_v=True)
        rat = None if res is None else float(res["he_eval"]["max_ratio"])
        probe_out[f"gmin_{int(gm)}"] = {
            "viable": (res is not None and rat <= 1.0),
            "max_ratio": rat,
            "B_G": None if res is None else float(res["B_G"]),
            "worst_band": "no_solution" if res is None else res["he_eval"]["worst_band"],
        }
        if res is None or rat > 1.0:
            if g_hi is None:
                g_lo, r_lo = gm, res
        else:
            if g_hi is None:
                g_hi, r_hi = gm, res
                break

    if g_hi is None:
        return {
            "source": src_name, "delta": delta, "status": "excluded_all_probed_gmin",
            "gmin_bracket": None, "probes": probe_out,
        }
    if g_lo is None:
        r_hi_full = _chk(g_hi, stop_v=False)
        return {
            "source": src_name, "delta": delta, "status": "viable_at_min_probed_gmin",
            "gmin_bracket": [g_hi, g_hi], "probes": probe_out,
            "ratio_at_pass": float(r_hi_full["he_eval"]["max_ratio"]),
            "B_at_pass_G": float(r_hi_full["B_G"]),
        }

    while (g_hi - g_lo) > 3.0:
        gm_mid = 0.5 * (g_lo + g_hi)
        rm = _chk(gm_mid, stop_v=True)
        if rm is not None and rm["he_eval"]["max_ratio"] <= 1.0:
            g_hi, r_hi = gm_mid, rm
        else:
            g_lo, r_lo = gm_mid, rm

    r_hi_full = _chk(g_hi, stop_v=False)
    return {
        "source": src_name, "delta": delta, "status": "transition_bracketed",
        "gmin_bracket": [round(g_lo, 2), round(g_hi, 2)],
        "gmin_lo_fail": round(g_lo, 2), "gmin_hi_pass": round(g_hi, 2),
        "ratio_at_fail": None if r_lo is None else float(r_lo["he_eval"]["max_ratio"]),
        "ratio_at_pass": float(r_hi_full["he_eval"]["max_ratio"]),
        "B_at_pass_G": float(r_hi_full["B_G"]),
        "worst_band_at_pass": r_hi_full["he_eval"]["worst_band"],
        "submm_Jy_at_pass": r_hi_full["submm_Jy"],
        "probes": probe_out,
    }


def make_figures(results: dict, gamma, dgamma, x_grid, dx_grid):
    """Generate 3 publication-quality diagnostic figures."""
    # --- Figure 1: 3C 273 Multi-Order KN-SSC SED vs Measured HE Limits + Transient Cooling ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.6))
    plot_specs = [
        (15.0, "continuous_pl", 50.0, "#d62728", "-", r"Broadband PL ($\gamma_{\min}=50$), $\delta=15.0$"),
        (20.0, "continuous_pl", 50.0, "#ff7f0e", "-", r"Broadband PL ($\gamma_{\min}=50$), $\delta=20.0$"),
        (18.0, "continuous_pl", 300.0, "#1f77b4", "-.", r"High-$\gamma_{\min}$ PL ($\gamma_{\min}=300$), $\delta=18.0$"),
        (15.0, "cooled_maxw", 50.0, "#9467bd", "--", r"Cooled Rel. Maxwellian, $\delta=15.0$"),
        (12.6, "cooled_tk", 50.0, "#2ca02c", "-", r"Cooled narrow pile-up (Kirk–Tsang), $\delta=12.6$"),
    ]
    for d_val, mode, gmin_v, col, ls, lbl in plot_specs:
        opt = optimize_incoherent_model_at_delta(
            "3C 273", d_val, gamma, dgamma, x_grid, dx_grid,
            mode=mode, p_inj=2.5, g_min_inj=gmin_v, g_max_inj=5000.0,
            n_B_scan=26, eval_mode="band_integrated"
        )
        if opt is not None:
            sed = opt["obs_sed"]
            nu = sed["nu_obs_Hz"]
            m = sed["nuFnu_tot"] > 1e-16
            ax1.loglog(nu[m], sed["nuFnu_tot"][m], color=col, ls=ls, lw=2.0,
                       label=f"{lbl} ($B'={opt['B_G']*1e3:.1f}$ mG)")
            if mode == "continuous_pl" and gmin_v == 50.0 and abs(d_val - 20.0) < 0.1:
                for k_ord in (1, 2):
                    if k_ord < len(sed["nuFnu_orders"]):
                        arr = sed["nuFnu_orders"][k_ord]
                        mk = arr > 1e-15
                        if np.any(mk):
                            ax1.loglog(nu[mk], arr[mk], color=col, ls=":", alpha=0.65, lw=1.2)

    for o in SOURCES["3C 273"]["observations"]:
        nu_pt = o["freq_GHz"] * 1e9
        nufnu_pt = nu_pt * o["St_Jy"] * JY_TO_CGS
        ax1.scatter([nu_pt], [nufnu_pt], color="black", s=38, zorder=6)
    E_mads = np.geomspace(3.0, 1.0e6, 90)
    nu_mads = (E_mads * 1e3 * EV_TO_ERG) / H_PLANCK
    nf_mads = np.array([madsen_3c273_jet_nuFnu_cgs(e) for e in E_mads])
    ax1.loglog(nu_mads, nf_mads, color="black", lw=2.4, ls=":",
               label="3C 273 Jet Fit (Madsen+15, Jul 2012 archival)")
    # Highlight directly constrained energy bands: 3-10 keV, 80-150 keV, 0.1-300 GeV
    for e1, e2, col_b in [(3.0, 10.0, "#888888"), (80.0, 150.0, "#888888"), (1e5, 3e8, "#aaaaaa")]:
        ax1.axvspan((e1 * 1e3 * EV_TO_ERG) / H_PLANCK, (e2 * 1e3 * EV_TO_ERG) / H_PLANCK,
                    color=col_b, alpha=0.10, zorder=0)
    ax1.scatter([(1e9 * EV_TO_ERG) / H_PLANCK], [SOURCES["3C 273"]["he_bounds"]["nuFnu_GeV_1GeV_cgs"]],
                marker="v", s=85, color="black", zorder=7,
                label=r"Fermi-LAT 0.1–300 GeV env. (Bruni+17; $\Gamma=2$ ref. pt)")
    ax1.set_xlim(1e9, 1e26)
    ax1.set_ylim(1e-15, 1e-6)
    ax1.set_xlabel(r"Observed Frequency $\nu_{\rm obs}$ [Hz]", fontsize=11)
    ax1.set_ylabel(r"$\nu F_\nu$ [erg cm$^{-2}$ s$^{-1}$]", fontsize=11)
    ax1.set_title("3C 273 (2013): Optimal Self-Consistent Incoherent SSC vs Band-Integrated HE Limits", fontsize=10.2)
    ax1.legend(fontsize=7.2, loc="upper left")
    ax1.grid(True, alpha=0.25, which="both")

    # Panel 2: Transient impulsive flare collapse over 34 observer days
    tr = results["3c273_transient"]
    tr_styles = [
        ("delta_12.6", "#d62728", "-", r"$\delta=12.6,\ \gamma_{\min}=50$"),
        ("delta_15.0", "#ff7f0e", "-", r"$\delta=15.0,\ \gamma_{\min}=50$"),
        ("delta_20.0", "#1f77b4", "-", r"$\delta=20.0,\ \gamma_{\min}=50$"),
        ("delta_15.0_gmin300", "#2ca02c", "--", r"$\delta=15.0,\ \gamma_{\min}=300$"),
        ("delta_18.0_gmin300", "#9467bd", "--", r"$\delta=18.0,\ \gamma_{\min}=300$"),
    ]
    for key, col, ls, pfx in tr_styles:
        if key not in tr:
            continue
        r = tr[key]
        th_str = r"$t_{1/2}>34$ d" if r["t_half_exceeds_34d"] else rf"$t_{{1/2}}={r['t_half_obs_days']:.1f}$ d"
        ax2.loglog(r["t_obs_days_curve"], r["Tb_src_curve_K"], lw=2.1, color=col, ls=ls,
                   label=rf"{pfx} ($T_b(34\text{{d}})/T_b(0)={r['decay_fraction_34d']:.2f}$, {th_str})")
    ax2.axhline(1.4e13, color="black", ls=":", lw=1.4, label=r"Observed $T_{b,\rm src}(22\text{ GHz}) = 1.4\times 10^{13}$ K")
    ax2.axvline(34.0, color="gray", ls="--", lw=1.4, label=r"Observed persistence $\Delta t_{\rm obs} = 34$ d")
    ax2.set_xlim(0.1, 45.0)
    ax2.set_ylim(1e12, 2.5e13)
    ax2.set_xlabel(r"Observer Time $t_{\rm obs}$ [days]", fontsize=11)
    ax2.set_ylabel(r"Source-Frame $T_{b,\rm src}(22.2\text{ GHz})$ [K]", fontsize=11)
    ax2.set_title("3C 273: Impulsive Flare Survival Test (No Ongoing Re-acceleration)", fontsize=10.5)
    ax2.legend(fontsize=7.6, loc="lower left")
    ax2.grid(True, alpha=0.25, which="both")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig1_3c273_sed_transient.png"), dpi=160)
    plt.close()

    # --- Figure 2: 7-Source Classification Plane (Band-Integrated Verified Brackets) ---
    fig, ax = plt.subplots(figsize=(10.0, 6.5))
    src_names = list(SOURCES.keys())
    y_pos = np.arange(len(src_names))

    for i, name in enumerate(src_names):
        s_res = results["seven_source_classification"][name]
        d_lo, d_hi = SOURCES[name]["delta_range"]
        ax.plot([d_lo, d_hi], [i, i], color="#1f77b4", lw=6.5, alpha=0.72, solid_capstyle="round",
                label=r"Independent $\delta_{\rm obs}$ range (kinematic / var / MOJAVE XIX)" if i == 0 else "")
        dc_pl50 = s_res["continuous_pl_gmin50_exact"]["delta_crit"]
        dc_pl300 = s_res["continuous_pl_gmin300_exact"]["delta_crit"]
        dc_mar = s_res["continuous_pl_gmin50_marscher"]["delta_crit"]
        dc_tk = s_res["cooled_tk_exact"]["delta_crit"]
        ax.scatter([dc_pl50], [i], color="#d62728", marker="D", s=82, zorder=6,
                   label=r"$\delta_{\rm crit}^{\rm PL}$ ($\gamma_{\min}=50$, exact peak)" if i == 0 else "")
        ax.scatter([dc_pl300], [i], color="#ff7f0e", marker="s", s=78, zorder=7,
                   label=r"$\delta_{\rm crit}^{\rm PL}$ ($\gamma_{\min}=300$, exact peak)" if i == 0 else "")
        ax.scatter([dc_mar], [i], color="#d62728", marker="o", facecolors="none", s=88, lw=2.0, zorder=5,
                   label=r"$\delta_{\rm crit}^{\rm PL}$ ($\gamma_{\min}=50$, Marscher sphere)" if i == 0 else "")
        ax.scatter([dc_tk], [i], color="#2ca02c", marker="^", s=86, zorder=7,
                   label=r"$\delta_{\rm crit}^{\rm TK\text{-}cool}$ (cooled pile-up, $t'_{\rm esc}=R'/c$)" if i == 0 else "")
        # Also plot gamma_min=100 for the 4 low-cutoff benchmark sources to show B0529+483 crossing inside [12, 25]
        if name in results.get("source_specific_gmin_transitions", {}):
            t_info = results["source_specific_gmin_transitions"][name]
            if "gmin_100" in t_info["dcrit_by_gmin"]:
                dc_100 = t_info["dcrit_by_gmin"]["gmin_100"]["delta_crit"]
                ax.scatter([dc_100], [i], color="#9467bd", marker="P", s=74, zorder=8,
                           label=r"$\delta_{\rm crit}^{\rm PL}$ ($\gamma_{\min}=100$, exact peak)" if name == "3C 273" else "")

    ax.set_xscale("log")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([f"{n} ({SOURCES[n]['observations'][0]['band']})" for n in src_names], fontsize=10.5)
    ax.set_xlabel(r"Doppler Factor $\delta$", fontsize=11.5)
    ax.set_title(r"Incoherent Synchrotron Viability Across 6 Extreme RadioAstron Cores + 3C 279 Control (Band-Integrated HE Bounds)",
                 fontsize=10.1, pad=64)
    ax.set_xlim(1.0, 120.0)
    ax.set_ylim(-0.6, len(src_names) - 0.4)
    ax.grid(True, alpha=0.3, which="both", axis="x")
    ax.legend(fontsize=8.1, loc="upper center", bbox_to_anchor=(0.5, 1.16), ncol=2, frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_seven_source_classification.png"), dpi=160)
    plt.close()

    # --- Figure 3: 3C 273 gamma_min & HE-ceiling sensitivity + Sub-mm/far-IR spectral excess ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.3))
    gscan = results["3c273_gmin_and_he_scan"]
    gms_prim = sorted([int(k.split("_")[1]) for k in gscan["primary_madsen_jet_plus_bruni_fermi"]
                       if k.startswith("gmin_") and len(k.split("_")) == 2])
    dc_prim = [gscan["primary_madsen_jet_plus_bruni_fermi"][f"gmin_{gm}"]["delta_crit"] for gm in gms_prim]
    gms_totx = sorted([int(k.split("_")[1]) for k in gscan["total_xray_plus_bruni_fermi"]
                       if k.startswith("gmin_") and len(k.split("_")) == 2])
    dc_totx = [gscan["total_xray_plus_bruni_fermi"][f"gmin_{gm}"]["delta_crit"] for gm in gms_totx]
    gms_ferm = sorted([int(k.split("_")[1]) for k in gscan["contemporaneous_fermi_only"]
                       if k.startswith("gmin_") and len(k.split("_")) == 2])
    dc_ferm = [gscan["contemporaneous_fermi_only"][f"gmin_{gm}"]["delta_crit"] for gm in gms_ferm]

    ax1.axhspan(12.6, 20.0, color="#1f77b4", alpha=0.16, label=r"3C 273 allowed $\delta_{\rm obs} \in [12.6, 20.0]$")
    ax1.semilogx(gms_prim, dc_prim, "o-", color="#d62728", lw=2.3, ms=7,
                 label="Madsen+15 jet (3–10, 80–150 keV) + Bruni+17 LAT")
    ax1.semilogx(gms_totx, dc_totx, "s--", color="#ff7f0e", lw=2.0, ms=6.5,
                 label="Kalita+17 total XMM (2.5–10 keV) + INTEGRAL + LAT")
    ax1.semilogx(gms_ferm, dc_ferm, "^:", color="#2ca02c", lw=2.1, ms=7,
                 label="Strictly contemporaneous Bruni+17 LAT (0.1–300 GeV) ONLY")
    dc_tk_3c = results["seven_source_classification"]["3C 273"]["cooled_tk_exact"]["delta_crit"]
    ax1.axhline(dc_tk_3c, color="#2ca02c", ls="-.", lw=1.4, alpha=0.8,
                label=rf"Cooled Kirk–Tsang pile-up floor ($\delta_{{\rm crit}}={dc_tk_3c:.2f}$)")
    ax1.set_xlabel(r"Minimum Injection Lorentz Factor $\gamma_{\min}$ ($p=2.5,\ \gamma_{\max}=5000$)", fontsize=10.8)
    ax1.set_ylabel(r"Critical Doppler Factor $\delta_{\rm crit}^{\rm PL}$", fontsize=11)
    ax1.set_title(r"3C 273: Band-Integrated $\delta_{\rm crit}^{\rm PL}(\gamma_{\min})$ (Refined $B'$, 260$\times$340)", fontsize=10.2)
    ax1.set_ylim(5.0, 36.0)
    ax1.grid(True, alpha=0.28, which="both")
    ax1.legend(fontsize=7.6, loc="upper right")

    s230_prim = [gscan["primary_madsen_jet_plus_bruni_fermi"][f"gmin_{gm}"]["submm_Jy_at_pass"]["230GHz"] for gm in gms_prim]
    nupk_prim = [gscan["primary_madsen_jet_plus_bruni_fermi"][f"gmin_{gm}"]["nu_syn_peak_GHz_at_pass"] for gm in gms_prim]
    ax2.loglog(gms_prim, s230_prim, "o-", color="#d62728", lw=2.2, ms=7, label=r"3C 273 $S_{230\,{\rm GHz}}$ at $\delta_{\rm hi,pass}$ [Jy]")
    ax2.axhline(3.4, color="black", ls=":", lw=1.5, label=r"3C 273 observed 22 GHz core ($3.4$ Jy)")
    ax2_r = ax2.twinx()
    ax2_r.loglog(gms_prim, nupk_prim, "s--", color="#1f77b4", lw=2.0, ms=6.5, label=r"3C 273 $\nu_{\rm syn,peak}$ at $\delta_{\rm hi,pass}$ [GHz]")
    ax2.set_xlabel(r"Minimum Injection Lorentz Factor $\gamma_{\min}$", fontsize=10.8)
    ax2.set_ylabel(r"Predicted $230$ GHz Core Flux $S_{230}$ [Jy]", fontsize=10.8, color="#d62728")
    ax2_r.set_ylabel(r"Synchrotron Peak Frequency $\nu_{\rm syn,peak}$ [GHz]", fontsize=10.8, color="#1f77b4")
    ax2.set_title(r"Physical Cost of High-$\gamma_{\min}$ Escape: Inverted Sub-mm / Far-IR Excess", fontsize=10.5)
    ax2.grid(True, alpha=0.28, which="both")
    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2_r.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labels1 + labels2, fontsize=8.0, loc="upper left")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig3_gmin_and_he_sensitivity.png"), dpi=160)
    plt.close()


def _worker_classify_source(name: str):
    """Top-level worker for deterministic multi-core band-integrated classification of one source."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    t_s = time.time()
    gf, dgf, xf, dxf = make_grids(ng=260, nx=340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    gc, dgc, xc, dxc = make_grids(ng=110, nx=145, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    fg = (gf, dgf, xf, dxf)
    res_pl50 = find_delta_crit_for_source(name, gc, dgc, xc, dxc, mode="continuous_pl", geometry="exact_peak", g_min_inj=50.0, t_esc_factor=1.0, eval_mode="band_integrated", fid_grids=fg)
    res_pl300 = find_delta_crit_for_source(name, gc, dgc, xc, dxc, mode="continuous_pl", geometry="exact_peak", g_min_inj=300.0, t_esc_factor=1.0, eval_mode="band_integrated", fid_grids=fg)
    res_pl1000 = find_delta_crit_for_source(name, gc, dgc, xc, dxc, mode="continuous_pl", geometry="exact_peak", g_min_inj=1000.0, t_esc_factor=1.0, eval_mode="band_integrated", fid_grids=fg)
    res_pl_mar = find_delta_crit_for_source(name, gc, dgc, xc, dxc, mode="continuous_pl", geometry="marscher", g_min_inj=50.0, t_esc_factor=1.0, eval_mode="band_integrated", fid_grids=fg)
    res_tk_ex = find_delta_crit_for_source(name, gc, dgc, xc, dxc, mode="cooled_tk", geometry="exact_peak", t_esc_factor=1.0, eval_mode="band_integrated", fid_grids=fg)
    res_st_tk = find_delta_crit_for_source(name, gc, dgc, xc, dxc, mode="static_tk", geometry="exact_peak", t_esc_factor=1.0, eval_mode="band_integrated", fid_grids=fg)
    return name, time.time() - t_s, res_pl50, res_pl300, res_pl1000, res_pl_mar, res_tk_ex, res_st_tk


def _worker_dcrit_task(task: tuple):
    """Top-level worker for deterministic multi-core find_delta_crit_for_source calls."""
    tag, src_name, kw = task
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    gf, dgf, xf, dxf = make_grids(ng=260, nx=340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    gc, dgc, xc, dxc = make_grids(ng=110, nx=145, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    res = find_delta_crit_for_source(src_name, gc, dgc, xc, dxc, fid_grids=(gf, dgf, xf, dxf), **kw)
    return tag, res


def _worker_gmin_trans_task(task: tuple):
    tag, src_name, delta_val, hb_ov = task
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    gf, dgf, xf, dxf = make_grids(ng=260, nx=340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    return tag, find_gmin_transition_at_delta(src_name, delta_val, gf, dgf, xf, dxf,
                                              he_bands_override=hb_ov, eval_mode="band_integrated")


def main():
    t_start = time.time()
    n_workers = max(1, min(2, int(os.environ.get("PC_WORKERS", "2"))))
    print(f"=== PC-003215 Revised Quantitative Pipeline (Band-Integrated Primary + Refined B' + Verified Brackets; workers={n_workers}) ===")

    # 1. Stage 1: Refractive substructure benchmarks & 3C 273 Bayesian de-biasing
    print("\n[1/8] Running Stage 1 scattering benchmarks & 3C 273 Bayesian de-biasing...")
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
    print("[2/8] Running Stage 2 kinetic SSA+KN-SSC benchmarks...")
    s2_bm = run_benchmark_verification()

    # 3. Convergence table
    print("[3/8] Running full convergence suite (including one resolution beyond fiducial)...")
    conv = run_convergence_table()

    # Fiducial grid (260 x 340, x_min=1e-15)
    gamma, dgamma, x_grid, dx_grid = make_grids(ng=260, nx=340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)

    # 4. Full 7-source band-integrated classification with refined B' and verified <=2% brackets
    print(f"[4/8] Classifying all 6 extreme RadioAstron sources + 3C 279 control (band-integrated, 260x340)... ({time.time()-t_start:.1f}s)")
    seven_cls = {}
    ics_bounds = {}
    src_list = list(SOURCES.keys())
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            cls_outputs = []
            for out_s in ex.map(_worker_classify_source, src_list):
                cls_outputs.append(out_s)
                print(f"      finished {out_s[0]} in {out_s[1]:.1f}s (elapsed {time.time()-t_start:.1f}s)", flush=True)
    else:
        cls_outputs = [_worker_classify_source(name) for name in src_list]

    for name, dt_s, res_pl50, res_pl300, res_pl1000, res_pl_mar, res_tk_ex, res_st_tk in cls_outputs:
        print(f"   -> {name:12s} ({dt_s:4.1f}s) | "
              f"PL50={res_pl50['delta_bracket'][0]:.2f}-{res_pl50['delta_bracket'][1]:.2f}({res_pl50['worst_band_at_pass']}), "
              f"PL300={res_pl300['delta_bracket'][0]:.2f}-{res_pl300['delta_bracket'][1]:.2f}({res_pl300['worst_band_at_pass']}), "
              f"PL1k={res_pl1000['delta_bracket'][0]:.2f}-{res_pl1000['delta_bracket'][1]:.2f}, "
              f"Mar50={res_pl_mar['delta_bracket'][0]:.2f}-{res_pl_mar['delta_bracket'][1]:.2f}, "
              f"TKc={res_tk_ex['delta_bracket'][0]:.2f}-{res_tk_ex['delta_bracket'][1]:.2f}({res_tk_ex['worst_band_at_pass']})",
              flush=True)
        d_lo, d_hi = SOURCES[name]["delta_range"]

        def _verdict(d_val):
            if res_pl50["delta_hi_pass"] <= d_val:
                return "broadband_pl_gmin50_viable"
            if res_pl300["delta_hi_pass"] <= d_val:
                return "high_gmin_pl_or_pileup_viable"
            if res_tk_ex["delta_hi_pass"] <= d_val:
                return "narrow_pileup_only"
            return "excluded_all_homogeneous_incoherent"

        seven_cls[name] = {
            "delta_obs_range": [d_lo, d_hi],
            "Tb_src_quoted_K": SOURCES[name]["observations"][0]["Tb_src_quoted_K"],
            "he_bands_active": [b["name"] for b in SOURCES[name]["he_bands"]["bands"]],
            "he_bands_ref": SOURCES[name]["he_bands"]["ref"],
            "continuous_pl_gmin50_exact": res_pl50,
            "continuous_pl_gmin300_exact": res_pl300,
            "continuous_pl_gmin1000_exact": res_pl1000,
            "continuous_pl_gmin50_marscher": res_pl_mar,
            "cooled_tk_exact": res_tk_ex,
            "static_tk_exact": res_st_tk,
            "verdict_at_delta_lo": _verdict(d_lo),
            "verdict_at_delta_hi": _verdict(d_hi),
        }
        ics_bounds[name] = {
            "at_delta_lo": induced_compton_coherent_bounds(name, d_lo),
            "at_delta_hi": induced_compton_coherent_bounds(name, d_hi),
        }

    # 5. Source-specific gamma_min transitions, 3C 273 scans, cross-source HE variants, and mono comparison
    print(f"[5/8] Running source-specific gamma_min transitions, 3C 273 scans, HE variants & mono comparison... ({time.time()-t_start:.1f}s)")
    tr_3c273 = run_3c273_transient_test(gamma, dgamma, x_grid, dx_grid)

    # Direct transition bisection at delta_hi for all 4 low-gamma_min-excluded sources
    gtrans_tasks = [
        ("3C 273", "3C 273", 20.0, None),
        ("BL Lac", "BL Lac", 20.0, None),
        ("B0529+483", "B0529+483", 25.0, None),
        ("AO 0235+164", "AO 0235+164", 30.0, None),
        ("AO 0235+164_FermiOnly", "AO 0235+164", 30.0,
         SOURCES["AO 0235+164"]["he_bands_variants"]["contemporaneous_fermi_only"]),
    ]
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            gtrans_direct = dict(ex.map(_worker_gmin_trans_task, gtrans_tasks))
    else:
        gtrans_direct = dict(_worker_gmin_trans_task(t) for t in gtrans_tasks)
    for k, v in gtrans_direct.items():
        print(f"   -> gamma_min transition at delta_hi for {k:22s}: {v['status']}, bracket={v['gmin_bracket']}", flush=True)

    batch_tasks = []
    # Source-specific extra gamma_min delta_crit brackets (Point 1)
    for s_nm, gms in [
        ("3C 273", [10, 100, 150, 200, 500]),
        ("BL Lac", [100, 150, 200]),
        ("B0529+483", [75, 100, 150]),
        ("AO 0235+164", [100, 200]),
    ]:
        for gm in gms:
            batch_tasks.append((("src_gmin", s_nm, f"gmin_{gm}"), s_nm,
                                dict(mode="continuous_pl", geometry="exact_peak", g_min_inj=float(gm), eval_mode="band_integrated")))
    batch_tasks.append((("3c_prim", "gmin_300_tesc10"), "3C 273",
                        dict(mode="continuous_pl", geometry="exact_peak", g_min_inj=300.0, t_esc_factor=10.0, eval_mode="band_integrated")))

    # 3C 273 HE variants (band-integrated)
    for var_key, out_key in [("total_xray_plus_fermi", "total_xray_plus_bruni_fermi"),
                             ("contemporaneous_fermi_only", "contemporaneous_fermi_only")]:
        hb_v = SOURCES["3C 273"]["he_bands_variants"][var_key]
        hmono_v = SOURCES["3C 273"]["he_bounds_variants"][var_key]
        for gm in [50, 100, 200, 300, 500, 1000]:
            batch_tasks.append((("3c_var", out_key, f"gmin_{gm}"), "3C 273",
                                dict(mode="continuous_pl", geometry="exact_peak", g_min_inj=float(gm),
                                     he_bands_override=hb_v, he_bounds_override=hmono_v, eval_mode="band_integrated")))
        batch_tasks.append((("3c_var", out_key, "cooled_tk"), "3C 273",
                            dict(mode="cooled_tk", geometry="exact_peak",
                                 he_bands_override=hb_v, he_bounds_override=hmono_v, eval_mode="band_integrated")))

    # 3C 273 3x scaling sensitivity (band-integrated)
    for mult_lbl, mult_val in [("x0.33", 1.0 / 3.0), ("x3.0", 3.0)]:
        hb_s = {
            "bands": [dict(b, limit=b["limit"] * mult_val) for b in SOURCES["3C 273"]["he_bands"]["bands"]],
            "ref": f"3C 273 primary bands scaled x{mult_val:.3g}",
        }
        batch_tasks.append((("3c_scale", mult_lbl, "gmin_50"), "3C 273",
                            dict(mode="continuous_pl", g_min_inj=50.0, he_bands_override=hb_s, eval_mode="band_integrated")))
        batch_tasks.append((("3c_scale", mult_lbl, "gmin_300"), "3C 273",
                            dict(mode="continuous_pl", g_min_inj=300.0, he_bands_override=hb_s, eval_mode="band_integrated")))

    # 3C 273 upper-cutoff & shape sweep (band-integrated)
    for lbl, kw in [
        ("PL_p2.5_gmin50_nu43GHz", dict(mode="continuous_pl", p_inj=2.5, g_min_inj=50.0, nu_syn_max_obs_Hz=4.3e10)),
        ("PL_p2.5_gmin50_nu100GHz", dict(mode="continuous_pl", p_inj=2.5, g_min_inj=50.0, nu_syn_max_obs_Hz=1.0e11)),
        ("PL_p2.5_gmin50_nu300GHz", dict(mode="continuous_pl", p_inj=2.5, g_min_inj=50.0, nu_syn_max_obs_Hz=3.0e11)),
        ("PL_p2.5_gmin50_nu1THz", dict(mode="continuous_pl", p_inj=2.5, g_min_inj=50.0, nu_syn_max_obs_Hz=1.0e12)),
        ("PL_p2.5_gmin50_nu10THz", dict(mode="continuous_pl", p_inj=2.5, g_min_inj=50.0, nu_syn_max_obs_Hz=1.0e13)),
        ("PL_p2.0_gmin50_gmax5000", dict(mode="continuous_pl", p_inj=2.0, g_min_inj=50.0)),
        ("PL_p3.0_gmin50_gmax5000", dict(mode="continuous_pl", p_inj=3.0, g_min_inj=50.0)),
        ("Cooled_Maxwellian", dict(mode="cooled_maxw")),
        ("Cooled_TK_tesc10", dict(mode="cooled_tk", t_esc_factor=10.0)),
    ]:
        batch_tasks.append((("3c_shape", lbl), "3C 273", dict(geometry="exact_peak", eval_mode="band_integrated", **kw)))

    # Cross-source HE variants (band-integrated)
    he_variant_meta = [
        ("AO0235_contemporaneous_fermi_only", "AO 0235+164", "contemporaneous_fermi_only",
         [("gmin50", "continuous_pl", 50.0), ("gmin300", "continuous_pl", 300.0),
          ("gmin1000", "continuous_pl", 1000.0), ("cooled_tk", "cooled_tk", 50.0)]),
        ("B0529_with_assumed_xray_1e11", "B0529+483", "with_assumed_xray_1e11",
         [("gmin50", "continuous_pl", 50.0), ("gmin100", "continuous_pl", 100.0),
          ("gmin300", "continuous_pl", 300.0), ("cooled_tk", "cooled_tk", 50.0)]),
        ("M87_chandra_2014_point", "M87", "chandra_2014_point",
         [("gmin50", "continuous_pl", 50.0), ("gmin300", "continuous_pl", 300.0),
          ("cooled_tk", "cooled_tk", 50.0)]),
    ]
    for v_lbl, s_nm, v_key, modes in he_variant_meta:
        hb_v = SOURCES[s_nm]["he_bands_variants"][v_key]
        hmono_v = SOURCES[s_nm]["he_bounds_variants"][v_key]
        for m_lbl, m_mode, gm_val in modes:
            batch_tasks.append((("he_var", v_lbl, m_lbl), s_nm,
                                dict(mode=m_mode, g_min_inj=gm_val, he_bands_override=hb_v,
                                     he_bounds_override=hmono_v, eval_mode="band_integrated")))

    # Point 3: Direct monochromatic vs band-integrated comparison brackets (refined B', 260x340)
    mono_comp_specs = [
        ("3C273_PL50_primary", "3C 273", dict(mode="continuous_pl", g_min_inj=50.0, eval_mode="monochromatic")),
        ("3C273_PL50_LAT_only", "3C 273", dict(mode="continuous_pl", g_min_inj=50.0, eval_mode="monochromatic",
                                               he_bounds_override=SOURCES["3C 273"]["he_bounds_variants"]["contemporaneous_fermi_only"])),
        ("3C273_PL300_primary", "3C 273", dict(mode="continuous_pl", g_min_inj=300.0, eval_mode="monochromatic")),
        ("3C273_cooled_tk_primary", "3C 273", dict(mode="cooled_tk", g_min_inj=50.0, eval_mode="monochromatic")),
        ("BLLac_PL50", "BL Lac", dict(mode="continuous_pl", g_min_inj=50.0, eval_mode="monochromatic")),
        ("BLLac_cooled_tk", "BL Lac", dict(mode="cooled_tk", g_min_inj=50.0, eval_mode="monochromatic")),
        ("B0529_PL50", "B0529+483", dict(mode="continuous_pl", g_min_inj=50.0, eval_mode="monochromatic")),
        ("B0529_PL100", "B0529+483", dict(mode="continuous_pl", g_min_inj=100.0, eval_mode="monochromatic")),
        ("AO0235_PL300", "AO 0235+164", dict(mode="continuous_pl", g_min_inj=300.0, eval_mode="monochromatic")),
        ("AO0235_cooled_tk", "AO 0235+164", dict(mode="cooled_tk", g_min_inj=50.0, eval_mode="monochromatic")),
        ("M87_PL300", "M87", dict(mode="continuous_pl", g_min_inj=300.0, eval_mode="monochromatic")),
    ]
    for m_tag, s_nm, m_kw in mono_comp_specs:
        batch_tasks.append((("mono_comp", m_tag), s_nm, m_kw))

    print(f"   Dispatching {len(batch_tasks)} refined 260x340 bracket tasks across {n_workers} workers...", flush=True)
    if n_workers > 1:
        batch_out = {}
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for idx_b, (tag_b, res_b) in enumerate(ex.map(_worker_dcrit_task, batch_tasks), 1):
                batch_out[tag_b] = res_b
                if idx_b % 10 == 0 or idx_b == len(batch_tasks):
                    print(f"      batch {idx_b}/{len(batch_tasks)} done (elapsed {time.time()-t_start:.1f}s)", flush=True)
    else:
        batch_out = dict(_worker_dcrit_task(t) for t in batch_tasks)

    # Assemble source-specific gamma_min transitions
    src_gmin_transitions = {}
    for s_nm, extra_gms in [
        ("3C 273", [100, 150, 200]),
        ("BL Lac", [100, 150, 200]),
        ("B0529+483", [75, 100, 150]),
        ("AO 0235+164", [100, 200]),
    ]:
        by_gm = {
            "gmin_50": _pack_dcrit_short(seven_cls[s_nm]["continuous_pl_gmin50_exact"]),
            "gmin_300": _pack_dcrit_short(seven_cls[s_nm]["continuous_pl_gmin300_exact"]),
            "gmin_1000": _pack_dcrit_short(seven_cls[s_nm]["continuous_pl_gmin1000_exact"]),
        }
        for gm in extra_gms:
            by_gm[f"gmin_{gm}"] = _pack_dcrit_short(batch_out[("src_gmin", s_nm, f"gmin_{gm}")])
        src_gmin_transitions[s_nm] = {
            "delta_obs_range": list(SOURCES[s_nm]["delta_range"]),
            "transition_at_delta_hi": gtrans_direct[s_nm],
            "dcrit_by_gmin": by_gm,
        }
    src_gmin_transitions["AO 0235+164"]["transition_at_delta_hi_fermi_only"] = gtrans_direct["AO 0235+164_FermiOnly"]

    # Assemble 3C 273 gamma_min & HE scan
    gmin_he_3c273 = {
        "primary_madsen_jet_plus_bruni_fermi": {},
        "total_xray_plus_bruni_fermi": {},
        "contemporaneous_fermi_only": {},
        "ceiling_scaling_sensitivity_3x": {"x0.33": {}, "x3.0": {}},
    }
    prim_reuse = {
        50: seven_cls["3C 273"]["continuous_pl_gmin50_exact"],
        300: seven_cls["3C 273"]["continuous_pl_gmin300_exact"],
        1000: seven_cls["3C 273"]["continuous_pl_gmin1000_exact"],
    }
    for gm in [10, 50, 100, 150, 200, 300, 500, 1000]:
        r = prim_reuse[gm] if gm in prim_reuse else batch_out[("src_gmin", "3C 273", f"gmin_{gm}")]
        gmin_he_3c273["primary_madsen_jet_plus_bruni_fermi"][f"gmin_{gm}"] = _pack_dcrit_short(r)
        print(f"   -> 3C 273 primary gmin={gm:4d}: [{r['delta_lo_fail']:.2f}, {r['delta_hi_pass']:.2f}] ({r['worst_band_at_pass']}), "
              f"B={r['B_at_pass_G']*1e3:.2f} mG, S230={r['submm_Jy_at_pass']['230GHz']:.2f} Jy", flush=True)
    gmin_he_3c273["primary_madsen_jet_plus_bruni_fermi"]["gmin_300_tesc10"] = _pack_dcrit_short(batch_out[("3c_prim", "gmin_300_tesc10")])

    for out_key in ("total_xray_plus_bruni_fermi", "contemporaneous_fermi_only"):
        for gm in [50, 100, 200, 300, 500, 1000]:
            gmin_he_3c273[out_key][f"gmin_{gm}"] = _pack_dcrit_short(batch_out[("3c_var", out_key, f"gmin_{gm}")])
        gmin_he_3c273[out_key]["cooled_tk"] = _pack_dcrit_short(batch_out[("3c_var", out_key, "cooled_tk")])
        print(f"   -> 3C 273 {out_key}: g50={gmin_he_3c273[out_key]['gmin_50']['delta_bracket']}, "
              f"g300={gmin_he_3c273[out_key]['gmin_300']['delta_bracket']}, "
              f"TKc={gmin_he_3c273[out_key]['cooled_tk']['delta_bracket']}", flush=True)

    for mult_lbl in ("x0.33", "x3.0"):
        gmin_he_3c273["ceiling_scaling_sensitivity_3x"][mult_lbl]["gmin_50"] = _pack_dcrit_short(batch_out[("3c_scale", mult_lbl, "gmin_50")])
        gmin_he_3c273["ceiling_scaling_sensitivity_3x"][mult_lbl]["gmin_300"] = _pack_dcrit_short(batch_out[("3c_scale", mult_lbl, "gmin_300")])

    cutoff_shape_3c273 = {}
    for lbl in ["PL_p2.5_gmin50_nu43GHz", "PL_p2.5_gmin50_nu100GHz", "PL_p2.5_gmin50_nu300GHz",
                "PL_p2.5_gmin50_nu1THz", "PL_p2.5_gmin50_nu10THz", "PL_p2.0_gmin50_gmax5000",
                "PL_p3.0_gmin50_gmax5000", "Cooled_Maxwellian", "Cooled_TK_tesc10"]:
        r_cs = batch_out[("3c_shape", lbl)]
        cutoff_shape_3c273[lbl] = _pack_dcrit_short(r_cs)
    cutoff_shape_3c273["PL_p2.5_gmin50_gmax5000"] = _pack_dcrit_short(seven_cls["3C 273"]["continuous_pl_gmin50_exact"])
    cutoff_shape_3c273["Cooled_TK_tesc1"] = _pack_dcrit_short(seven_cls["3C 273"]["cooled_tk_exact"])

    he_variants = {}
    for v_lbl, s_nm, v_key, modes in he_variant_meta:
        hb_v = SOURCES[s_nm]["he_bands_variants"][v_key]
        he_variants[v_lbl] = {"ref": hb_v["ref"], "thresholds": {}}
        for m_lbl, _, _ in modes:
            he_variants[v_lbl]["thresholds"][m_lbl] = _pack_dcrit_short(batch_out[("he_var", v_lbl, m_lbl)])
        print(f"   -> Variant {v_lbl}: " + ", ".join(f"{k}={v['delta_bracket']}"
                                                     for k, v in he_variants[v_lbl]["thresholds"].items()), flush=True)

    mono_comparison = {}
    for m_tag, _, _ in mono_comp_specs:
        mono_comparison[m_tag] = _pack_dcrit_short(batch_out[("mono_comp", m_tag)])

    # 6. Head-to-head 3C 273 model comparison, BK core, B'-convergence checks & special fiducial checks
    print(f"[6/8] Running 3C 273 model comparison, BK core, B'-search convergence & special checks... ({time.time()-t_start:.1f}s)")
    tk_comp = {}
    for d_val in [12.6, 15.0, 18.0, 20.0]:
        tk_comp[f"delta_{d_val:.1f}"] = {}
        for mode_lbl, m_arg, gm_arg, tesc in [
            ("static_pl_gmin50", "static_pl", 50.0, 1.0),
            ("continuous_pl_gmin50", "continuous_pl", 50.0, 1.0),
            ("continuous_pl_gmin300_tesc1", "continuous_pl", 300.0, 1.0),
            ("continuous_pl_gmin300_tesc10", "continuous_pl", 300.0, 10.0),
            ("cooled_maxw", "cooled_maxw", 50.0, 1.0),
            ("static_tk", "static_tk", 50.0, 1.0),
            ("cooled_tk_tesc1", "cooled_tk", 50.0, 1.0),
            ("cooled_tk_tesc10", "cooled_tk", 50.0, 10.0),
        ]:
            opt = optimize_incoherent_model_at_delta(
                "3C 273", d_val, gamma, dgamma, x_grid, dx_grid,
                mode=m_arg, p_inj=2.5, g_min_inj=gm_arg, g_max_inj=5000.0,
                geometry="exact_peak", k_max=10, t_esc_factor=tesc, n_B_scan=22,
                eval_mode="band_integrated", compute_final_gg=True
            )
            if opt is None:
                tk_comp[f"delta_{d_val:.1f}"][mode_lbl] = {"viable": False, "max_he_ratio": 1e12}
            else:
                tk_comp[f"delta_{d_val:.1f}"][mode_lbl] = {
                    "viable": opt["he_eval"]["max_ratio"] <= 1.0,
                    "max_he_ratio": opt["he_eval"]["max_ratio"],
                    "worst_band": opt["he_eval"]["worst_band"],
                    "band_ratios": opt["he_eval"]["band_ratios"],
                    "mono_max_ratio": opt["he_eval"]["mono_max_ratio"],
                    "mono_worst_band": opt["he_eval"]["mono_worst_band"],
                    "B_G": opt["B_G"],
                    "U_e_over_U_B": opt["U_e_over_U_B"],
                    "L_ic_over_L_syn": opt["L_ic_over_L_syn"],
                    "tau_gg_1GeV": opt["tau_gg_1GeV"],
                    "nu_syn_peak_GHz": opt["nu_syn_peak_GHz"],
                    "submm_Jy": opt["submm_Jy"],
                    "fluxes_cgs": opt["he_eval"]["fluxes_cgs"],
                    "steady_energy_balance_err": opt["steady_energy_balance_err"],
                }

    bk_3c273 = {
        "delta_12.6": run_inhomogeneous_bk_core_3c273(gamma, dgamma, x_grid, dx_grid, delta=12.6, g_min_inj=50.0),
        "delta_15.0": run_inhomogeneous_bk_core_3c273(gamma, dgamma, x_grid, dx_grid, delta=15.0, g_min_inj=50.0),
        "delta_20.0": run_inhomogeneous_bk_core_3c273(gamma, dgamma, x_grid, dx_grid, delta=20.0, g_min_inj=50.0),
    }

    # Explicit B'-search convergence verification (Point 2) comparing n_B_scan=22 vs n_B_scan=44
    b_conv_checks = {}
    for c_lbl, s_nm, d_chk, m_chk, gm_chk, emode in [
        ("B0529_d24_gmin100_band", "B0529+483", 24.0, "continuous_pl", 100.0, "band_integrated"),
        ("B0529_d24_gmin100_mono", "B0529+483", 24.0, "continuous_pl", 100.0, "monochromatic"),
        ("3C273_d8.33138_cooled_tk_band", "3C 273", 8.33138, "cooled_tk", 50.0, "band_integrated"),
        ("3C273_d8.33138_cooled_tk_mono", "3C 273", 8.33138, "cooled_tk", 50.0, "monochromatic"),
    ]:
        r22 = optimize_incoherent_model_at_delta(
            s_nm, d_chk, gamma, dgamma, x_grid, dx_grid,
            mode=m_chk, p_inj=2.5, g_min_inj=gm_chk, g_max_inj=5000.0,
            geometry="exact_peak", k_max=10, t_esc_factor=1.0, n_B_scan=22, eval_mode=emode
        )
        r44 = optimize_incoherent_model_at_delta(
            s_nm, d_chk, gamma, dgamma, x_grid, dx_grid,
            mode=m_chk, p_inj=2.5, g_min_inj=gm_chk, g_max_inj=5000.0,
            geometry="exact_peak", k_max=10, t_esc_factor=1.0, n_B_scan=44, eval_mode=emode
        )
        b_conv_checks[c_lbl] = {
            "nB22": None if r22 is None else {"ratio": r22["he_eval"]["max_ratio"], "B_G": r22["B_G"], "worst_band": r22["he_eval"]["worst_band"]},
            "nB44": None if r44 is None else {"ratio": r44["he_eval"]["max_ratio"], "B_G": r44["B_G"], "worst_band": r44["he_eval"]["worst_band"]},
        }
        print(f"   -> B-conv {c_lbl:32s}: nB22={b_conv_checks[c_lbl]['nB22']} vs nB44={b_conv_checks[c_lbl]['nB44']}", flush=True)

    hb_ao2015_bands = {
        "bands": [
            {"name": "LAT_0.1_100GeV", "E1_keV": 1.0e5, "E2_keV": 1.0e8, "kind": "photon",
             "limit": 4.0e-7, "status": "contemporaneous (Vlasyuk+24 Fig 4 Dec 2015 Fermi-LAT <=4e-7)"},
        ],
        "ref": "Vlasyuk+24 (2411.01497) Fig 4 Dec 2015 Fermi-LAT 0.1-100 GeV <= 4e-7 ph cm^-2 s^-1",
    }
    hb_ao2015_mono = {
        "nuFnu_X_10keV_cgs": None, "nuFnu_HX_100keV_cgs": None, "nuFnu_MeV_2MeV_cgs": None,
        "nuFnu_GeV_1GeV_cgs": nuFnu_1GeV_from_Fermi_ph(4.0e-7, 2.0, 0.1, 100.0),
        "F_IC_bol_max_cgs": None,
        "ref": "Vlasyuk+24 (2411.01497) Fig 4 Dec 2015 Fermi-LAT <= 4e-7 ph cm^-2 s^-1 (Gamma>=2.0)",
    }

    special_checks = {}
    sp_list = [
        ("3C273_d26.5_gmin50_LAT_only", "3C 273", 26.5, "continuous_pl", 50.0,
         SOURCES["3C 273"]["he_bands_variants"]["contemporaneous_fermi_only"],
         SOURCES["3C 273"]["he_bounds_variants"]["contemporaneous_fermi_only"], 0),
        ("B0529_d24.5_gmin100", "B0529+483", 24.5, "continuous_pl", 100.0, None, None, 0),
        ("B0529_d24.0_gmin100", "B0529+483", 24.0, "continuous_pl", 100.0, None, None, 0),
        ("AO0235_22GHz_delta21_cooled_tk_XF", "AO 0235+164", 21.0, "cooled_tk", 50.0, None, None, 0),
        ("AO0235_22GHz_delta21_cooled_tk_FermiOnly", "AO 0235+164", 21.0, "cooled_tk", 50.0,
         SOURCES["AO 0235+164"]["he_bands_variants"]["contemporaneous_fermi_only"],
         SOURCES["AO 0235+164"]["he_bounds_variants"]["contemporaneous_fermi_only"], 0),
        ("AO0235_22GHz_delta25.5_cooled_tk_XF", "AO 0235+164", 25.5, "cooled_tk", 50.0, None, None, 0),
        ("AO0235_22GHz_delta30_gmin300_XF", "AO 0235+164", 30.0, "continuous_pl", 300.0, None, None, 0),
        ("AO0235_22GHz_delta30_gmin300_FermiOnly", "AO 0235+164", 30.0, "continuous_pl", 300.0,
         SOURCES["AO 0235+164"]["he_bands_variants"]["contemporaneous_fermi_only"],
         SOURCES["AO 0235+164"]["he_bounds_variants"]["contemporaneous_fermi_only"], 0),
        ("AO0235_2015_5GHz_delta21_cooled_tk_Fermi15", "AO 0235+164", 21.0, "cooled_tk", 50.0, hb_ao2015_bands, hb_ao2015_mono, 1),
        ("AO0235_2015_5GHz_delta30_cooled_tk_Fermi15", "AO 0235+164", 30.0, "cooled_tk", 50.0, hb_ao2015_bands, hb_ao2015_mono, 1),
        ("BLLac_22GHz_delta7.2_cooled_tk", "BL Lac", 7.2, "cooled_tk", 50.0, None, None, 0),
        ("BLLac_22GHz_delta7.2_gmin300", "BL Lac", 7.2, "continuous_pl", 300.0, None, None, 0),
        ("BLLac_22GHz_delta7.2_gmin1000", "BL Lac", 7.2, "continuous_pl", 1000.0, None, None, 0),
        ("BLLac_22GHz_delta16.5_gmin300", "BL Lac", 16.5, "continuous_pl", 300.0, None, None, 0),
        ("3C273_22GHz_delta18_gmin300", "3C 273", 18.0, "continuous_pl", 300.0, None, None, 0),
        ("B0529_22GHz_delta18_gmin300", "B0529+483", 18.0, "continuous_pl", 300.0, None, None, 0),
    ]
    for s_key, s_nm, d_chk, m_chk, gm_chk, hb_ov, hm_ov, o_idx in sp_list:
        opt_sp = optimize_incoherent_model_at_delta(
            s_nm, d_chk, gamma, dgamma, x_grid, dx_grid,
            mode=m_chk, p_inj=2.5, g_min_inj=gm_chk, g_max_inj=5000.0,
            geometry="exact_peak", k_max=10, t_esc_factor=1.0, n_B_scan=22,
            he_bands_override=hb_ov, he_bounds_override=hm_ov,
            eval_mode="band_integrated", compute_final_gg=True, obs_idx=o_idx
        )
        special_checks[s_key] = None if opt_sp is None else {
            "viable": opt_sp["he_eval"]["max_ratio"] <= 1.0,
            "max_he_ratio": opt_sp["he_eval"]["max_ratio"],
            "worst_band": opt_sp["he_eval"]["worst_band"],
            "band_ratios": opt_sp["he_eval"]["band_ratios"],
            "band_values": opt_sp["he_eval"]["band_values"],
            "mono_max_ratio": opt_sp["he_eval"]["mono_max_ratio"],
            "mono_worst_band": opt_sp["he_eval"]["mono_worst_band"],
            "B_G": opt_sp["B_G"],
            "U_e_over_U_B": opt_sp["U_e_over_U_B"],
            "L_ic_over_L_syn": opt_sp["L_ic_over_L_syn"],
            "nu_syn_peak_GHz": opt_sp["nu_syn_peak_GHz"],
            "submm_Jy": opt_sp["submm_Jy"],
            "steady_energy_balance_err": opt_sp["steady_energy_balance_err"],
        }
        print(f"   -> Special {s_key:44s}:",
              None if opt_sp is None else f"viable={opt_sp['he_eval']['max_ratio']<=1.0} band={opt_sp['he_eval']['max_ratio']:.3f}({opt_sp['he_eval']['worst_band']}) mono={opt_sp['he_eval']['mono_max_ratio']:.3f} B={opt_sp['B_G']*1e3:.1f}mG S230={opt_sp['submm_Jy']['230GHz']:.2f}Jy",
              flush=True)

    results = {
        "runtime_s": time.time() - t_start,
        "primary_eval_mode": "band_integrated",
        "stage1_benchmarks": s1_bm,
        "stage1_3c273_bayesian": s1_3c273,
        "stage1_3c273_sensitivity": s1_sens,
        "stage2_benchmarks": s2_bm,
        "convergence": conv,
        "B_search_convergence_checks": b_conv_checks,
        "source_specific_gmin_transitions": src_gmin_transitions,
        "monochromatic_vs_band_comparison": mono_comparison,
        "3c273_transient": tr_3c273,
        "3c273_gmin_and_he_scan": gmin_he_3c273,
        "3c273_cutoff_and_shape_sweep": cutoff_shape_3c273,
        "3c273_model_comparison": tk_comp,
        "3c273_inhomogeneous_BK": bk_3c273,
        "he_variant_classifications": he_variants,
        "special_fiducial_checks": special_checks,
        "seven_source_classification": seven_cls,
        "coherent_ICS_and_proton_bounds": ics_bounds,
    }

    out_path = os.path.join(OUT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    # 7. Generate figures
    print(f"[7/8] Generating figures (JSON already saved to {out_path})... ({time.time()-t_start:.1f}s)")
    make_figures(results, gamma, dgamma, x_grid, dx_grid)

    print(f"\n[8/8] === DONE in {time.time() - t_start:.1f} s! Saved {out_path} ===")
    print("\n--- Summary of 7-Source Classification (260x340, Direct Band-Integrated HE Bounds, Verified <=2% Brackets) ---")
    print(f"{'Source':12s} {'d_obs':>11s} {'PL(g50)':>15s} {'PL(g300)':>15s} {'PL(g1k)':>15s} {'Mar(g50)':>15s} {'TKc':>15s}")
    for name, r in seven_cls.items():
        d_lo, d_hi = r["delta_obs_range"]
        def _fb(m):
            b = r[m]["delta_bracket"]
            return f"[{b[0]:5.2f},{b[1]:5.2f}]"
        print(f"{name:12s} [{d_lo:4.1f},{d_hi:4.1f}] "
              f"{_fb('continuous_pl_gmin50_exact'):>15s} "
              f"{_fb('continuous_pl_gmin300_exact'):>15s} "
              f"{_fb('continuous_pl_gmin1000_exact'):>15s} "
              f"{_fb('continuous_pl_gmin50_marscher'):>15s} "
              f"{_fb('cooled_tk_exact'):>15s}")


if __name__ == "__main__":
    main()
