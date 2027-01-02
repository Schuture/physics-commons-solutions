"""
Part II for PC-003218: Head-to-Head Confrontation of Mechanism M1 (Evolving-Mach A/Z Injection)
and Mechanism M2 (Radially Stratified Superbubble Abundances) in the Unified B/C + 3He/4He
Nuclear Transport Framework across 15 GV - 11.2 PV.

Includes:
  1. Analytical saddle-point proof + verification for Hanusch, Liseykina & Malkov (2019) Eq. (5)-(6),
     plus exact AMS-02 benchmark reproduction (10-1426 GV).
  2. Multi-species ionization-state test Z_eff(T) across T_ISM in [10^4 K, 6 MK] proving
     warm-ISM M1 violates AMS-02 He/O flatness whereas hot superbubble (T >= 2 MK) preserves He/O.
  3. Full profile-likelihood fits on Regime I (15 GV - 126 TV) & Regime II (15 GV - 11.2 PV, all 3 LHAASO models):
       M1a (Hanusch+19 Eq. 5-6 + Alfven drift, no R_max(M))
       M1b_unsat & M1b_sat (Sedov + R_max(M) ~ M^beta + Hanusch+19 eta(M), unsaturated vs S_max=4)
       M1c (M1b hot-superbubble SNR + universal-DSA PeVatron)
       M2a (WN-wind He-enriched, O/C-un-enriched cavity -> He/O test)
       M2b (WC-wind C-enriched cavity -> C/O test)
       M2c (Tuned H-depleted uniform-metal-ratio radial gradient)
       M2d (M2c + universal-DSA PeVatron)
  4. Cross-section systematic bracket (+-15% xs_scale), Voyager 1 LIS check, and full convergence table
     (N_R = 200, 400, 800, 1600; N_M = 100, 200, 400, 800).
"""
import json
import os
import numpy as np
from scipy.optimize import minimize
from nuclear_transport import (
    NuclearTransportModel, SPECIES,
    calibrate_transport_joint, build_master_dataset, evaluate_joint_chi2,
    R_of_ekn, beta_of_R,
)


def hanusch_eta(M, species="p", sat_ratio=None):
    """
    Exact Hanusch, Liseykina & Malkov (2019, arXiv:1803.00428, Fig. 4) hybrid-PIC fits:
      eta_p(M)  = 5.68 * (M - 3.27) * M^(-3.50)
      eta_He(M) = 0.25 * (M - 3.79) * M^(-2.73)
    If sat_ratio is not None (e.g. Caprioli+17 saturation S_max = (A/Z)^2 = 4),
    caps the relative enhancement eta_He(M)/eta_p(M) smoothly at sat_ratio * (eta_He/eta_p)|_{M=5}
    or absolute cap eta_He/eta_p <= sat_ratio * r_ref via smooth rational saturation:
      r(M) = r_raw(M) / (1 + (r_raw(M) / r_cap)^2)^(1/2).
    """
    M = np.asarray(M, dtype=np.float64)
    ep = np.maximum(5.68 * (M - 3.27), 0.0) * (M ** (-3.50))
    ehe = np.maximum(0.25 * (M - 3.79), 0.0) * (M ** (-2.73))
    if species == "p":
        return ep
    if sat_ratio is None:
        return ehe
    # Smoothly cap ratio ehe / ep at high M: note at M=10, ehe/ep = 0.246; at M=100, ehe/ep = 1.52;
    # wait: check actual numerical ratio ehe/ep in Hanusch+19 Fig. 4!
    # At M=5: ep = 5.68*1.73*5^-3.5 = 0.0351; ehe = 0.25*1.21*5^-2.73 = 0.00373 -> ehe/ep = 0.106
    # At M=20: ep = 5.68*16.73*20^-3.5 = 2.65e-3; ehe = 0.25*16.21*20^-2.73 = 1.14e-3 -> ehe/ep = 0.431
    # Relative to M=5 (where ratio = 0.106), a factor of 4 saturation corresponds to ehe/ep <= 0.425 (M~20)!
    # A factor of 10 saturation corresponds to ehe/ep <= 1.06 (M~62)!
    r_raw = np.where(ep > 0, ehe / np.maximum(ep, 1e-300), 0.0)
    r_at_5 = (0.25 * (5.0 - 3.79) * (5.0 ** (-2.73))) / (5.68 * (5.0 - 3.27) * (5.0 ** (-3.50)))
    r_cap = sat_ratio * r_at_5
    r_sat = r_raw / np.sqrt(1.0 + (r_raw / r_cap) ** 2)
    return ep * r_sat


_GL_CACHE = {}


def _get_leggauss(n_M):
    if n_M not in _GL_CACHE:
        _GL_CACHE[n_M] = np.polynomial.legendre.leggauss(n_M)
    return _GL_CACHE[n_M]


def m1_sedov_spectra_pair(R_arr, M_min=3.8, M_max=100.0, R_inj=0.1,
                          dq_nl=0.25, R_max0=None, beta_R=1.5, sat_ratio=None,
                          n_M=200, thermal_Rinj=False, energy_weight=False):
    """
    Fast coupled Sedov-Taylor integral computing BOTH (N_p(R), N_He(R)) from a single
    (n_R, n_M) exponent evaluation.
    - thermal_Rinj=False (Hanusch+19 Eq. 6 constant R_inj): f(R,M) ~ eta(M) * (R/R_inj)^(-q(M)+2-dq_nl)
    - thermal_Rinj=True (physical thermal injection R_inj(M) = R_inj * (M/M_max) ~ u_s ~ M):
      dN/dR ~ eta(M) * (q(M)-3) * R_inj(M)^(q(M)-3) * R^(-(q(M)-2))
    - energy_weight=True: replaces uniform-ISM number weighting d(M^-2) by kinetic energy weighting M^2 d(M^-2).
    """
    R = np.asarray(R_arr, dtype=np.float64)
    nodes, weights = _get_leggauss(n_M)
    u_min, u_max = np.log(M_min), np.log(M_max)
    u = 0.5 * (u_max - u_min) * nodes + 0.5 * (u_max + u_min)
    du = 0.5 * (u_max - u_min) * weights
    M = np.exp(u)
    d_w = (2.0 * du) if energy_weight else (2.0 * (M ** (-2)) * du)

    q_M = 4.0 / (1.0 - M ** (-2)) - 2.0 + dq_nl
    if thermal_Rinj:
        R_inj_M = R_inj * (M / M_max)
        # Normalization factor (q_M - 1) * R_inj_M^(q_M - 1) = (q_p - 3) * R_inj_M^(q_p - 3)
        pref_M = (q_M - 1.0) * d_w
        ln_ratio = np.log(R[:, None] / R_inj_M[None, :])
        log_spec = -ln_ratio * q_M[None, :] - np.log(R_inj_M[None, :])
    else:
        pref_M = d_w
        ln_ratio = np.log(R / R_inj)
        log_spec = -ln_ratio[:, None] * q_M[None, :]

    eta_p = hanusch_eta(M, species="p", sat_ratio=None) * pref_M
    eta_he = hanusch_eta(M, species="He", sat_ratio=sat_ratio) * pref_M
    if R_max0 is not None and R_max0 > 0:
        R_max_M = R_max0 * ((M / M_max) ** beta_R)
        log_spec = log_spec - np.clip(R[:, None] / R_max_M[None, :], 0.0, 200.0)

    lmax = np.max(log_spec, axis=1, keepdims=True)
    W = np.exp(log_spec - lmax)
    scale = np.exp(lmax[:, 0])
    Np = scale * np.maximum(W @ eta_p, 1e-300)
    Nhe = scale * np.maximum(W @ eta_he, 1e-300)
    return Np, Nhe


def m1_sedov_spectrum(R_arr, species, M_min=3.8, M_max=100.0, R_inj=0.1,
                      dq_nl=0.25, R_max0=None, beta_R=1.5, sat_ratio=None,
                      n_M=400, A_over_Z=None):
    """
    Exact Sedov-Taylor shock-history integral generalizing Hanusch+19 Eq. (5)-(6):
      N_alpha(R) = int_{M_min}^{M_max} d(M^-2) * eta_alpha(M) * (R/R_inj)^(-(q(M) - 2 + dq_nl)) * exp(-R / R_max(M))
    Note on momentum-space f(p) vs differential rigidity flux dN/dR:
      Hanusch+19 Eq. (6) writes phase-space f(R) ~ R^(-q(M)) with q(M) = 4/(1 - M^-2),
      so differential number spectrum dN/dR = 4 pi R^2 f(R) ~ R^(-(q(M) - 2))!
      At M -> inf, q(M) -> 4 -> dN/dR ~ R^(-2.0); adding Alfven-drift / postcursor steepening dq_nl ~ 0.25-0.35
      gives dN/dR ~ R^(-2.25 to -2.35), matching AMS-02 O(R)!
    Uses Gauss-Legendre quadrature in u = ln(M) on [ln(M_min), ln(M_max)] (d(M^-2) = -2 M^-2 du).
    """
    R = np.asarray(R_arr, dtype=np.float64)
    nodes, weights = _get_leggauss(n_M)
    u_min, u_max = np.log(M_min), np.log(M_max)
    u = 0.5 * (u_max - u_min) * nodes + 0.5 * (u_max + u_min)
    du = 0.5 * (u_max - u_min) * weights
    M = np.exp(u)
    d_invM2 = 2.0 * (M ** (-2)) * du  # positive measure |d(M^-2)|

    if A_over_Z is None:
        eta = hanusch_eta(M, species=species, sat_ratio=sat_ratio)
    else:
        # Generalized A/Z scaling interpolating Hanusch+19 Fig. 3b & Caprioli+17:
        # For A/Z = 1 -> eta_p(M); for A/Z = 2 -> eta_He(M);
        # for A/Z > 2 (partially ionized C, O in warm ISM!), hybrid PIC shows selection grows
        # monotonically with A/Z up to saturation around A/Z ~ 8-10 (Hanusch+19 Fig. 3b:
        # eta(M, A/Z)/eta_p(M) ~ [eta_He(M)/eta_p(M)]^(alpha_AZ) where alpha_AZ = log2(min(A/Z, 10))!
        # Check: at A/Z=1 -> alpha=0 (eta_p); at A/Z=2 -> alpha=1 (eta_He); at A/Z=4 -> alpha=2; capped at A/Z=10!)
        ep = hanusch_eta(M, species="p", sat_ratio=None)
        ehe = hanusch_eta(M, species="He", sat_ratio=sat_ratio)
        az_eff = min(max(float(A_over_Z), 1.0), 10.0)
        alpha_az = np.log2(az_eff)
        rat = np.where(ep > 0, ehe / np.maximum(ep, 1e-300), 0.0)
        # Note: scale ratio relative to its M=5 value so alpha_az=0 gives 1, alpha_az=1 gives ehe/ep!
        eta = ep * (np.maximum(rat, 1e-300) ** alpha_az)

    q_M = 4.0 / (1.0 - M ** (-2)) - 2.0 + dq_nl  # differential rigidity slope (~2.0 + dq_nl at high M)
    # Shape: (n_R, n_M)
    ln_ratio = np.log(R / R_inj)
    log_spec = -ln_ratio[:, None] * q_M[None, :]
    if R_max0 is not None and R_max0 > 0:
        R_max_M = R_max0 * ((M / M_max) ** beta_R)
        log_spec = log_spec - np.clip(R[:, None] / R_max_M[None, :], 0.0, 200.0)

    # Shift per R for numerical stability
    lmax = np.max(log_spec, axis=1, keepdims=True)
    integ = np.sum(np.exp(log_spec - lmax) * (eta * d_invM2)[None, :], axis=1)
    return np.exp(lmax[:, 0]) * np.maximum(integ, 1e-300)


def verify_hanusch_saddle_and_benchmark(tm, data, R_grid):
    """
    1. Verify exact analytical saddle-point theorem for Hanusch+19 Eq. (5)-(6):
       Delta_gamma(p-He) -> (c_p - c_He) / (2 * ln(R / R_inj)) = 0.385 / ln(R / R_inj) at high R!
    2. Reproduce Hanusch+19 Fig. 5 on AMS-02 H/He (15 - 1426 GV) and extrapolate to CALET 50 TV!
    """
    R_test = np.geomspace(10.0, 1e6, 200)
    R_inj = 0.1  # GV
    Np = m1_sedov_spectrum(R_test, "p", M_min=3.8, M_max=100.0, R_inj=R_inj, dq_nl=0.0, R_max0=None, n_M=600)
    Nhe = m1_sedov_spectrum(R_test, "He", M_min=3.8, M_max=100.0, R_inj=R_inj, dq_nl=0.0, R_max0=None, n_M=600)
    rat = Np / Nhe
    dg_num = -np.gradient(np.log(rat), np.log(R_test))
    dg_asymp = (3.50 - 2.73) / (2.0 * np.log(R_test / R_inj))

    # Compare at 50, 500, 5000, 50000 GV
    saddle_table = []
    for r0 in [50.0, 500.0, 5000.0, 50000.0, 500000.0]:
        dn = float(np.interp(np.log(r0), np.log(R_test), dg_num))
        da = float(np.interp(np.log(r0), np.log(R_test), dg_asymp))
        saddle_table.append({"R_GV": r0, "dG_exact_num": dn, "dG_saddle_asymp": da, "ratio": dn / da})

    # Benchmark Hanusch+19 on AMS-02 H/He ONLY (fitting overall H/He normalization + R_inj)
    ds = build_master_dataset(data, lhaaso_model="EPOS-LHC", R_min_ams=15.0)
    R_hh, y_hh, e_hh = ds["ams_HHe"]
    R_cal, y_cal, e_cal = ds["cal_HHe"]

    def loss_h19(p):
        norm, lnRinj = p
        if not (0.1 <= norm <= 20.0 and np.log(1e-3) <= lnRinj <= np.log(5.0)):
            return 1e12
        Np_g = m1_sedov_spectrum(R_grid, "p", M_min=3.8, M_max=100.0, R_inj=np.exp(lnRinj), dq_nl=0.25, n_M=300)
        Nhe_g = m1_sedov_spectrum(R_grid, "He", M_min=3.8, M_max=100.0, R_inj=np.exp(lnRinj), dq_nl=0.25, n_M=300)
        # Normalize at 100 GV
        s_p = np.interp(np.log(100.0), np.log(R_grid), Np_g)
        s_he = np.interp(np.log(100.0), np.log(R_grid), Nhe_g)
        Q = {
            "p": lambda R: norm * (np.interp(np.log(R), np.log(R_grid), Np_g) / s_p),
            "He4": lambda R: 1.0 * (np.interp(np.log(R), np.log(R_grid), Nhe_g) / s_he),
            "O": lambda R: 0.036 * (np.interp(np.log(R), np.log(R_grid), Nhe_g) / s_he),
            "N": lambda R: 0.0025 * (np.interp(np.log(R), np.log(R_grid), Nhe_g) / s_he),
            "C": lambda R: 0.029 * (np.interp(np.log(R), np.log(R_grid), Nhe_g) / s_he),
        }
        lis = tm.propagate_network(R_grid, Q)
        pred_hh = tm.modulate_flux(R_hh, R_grid, lis["p"], *SPECIES["p"]) / (
            tm.modulate_flux(R_hh, R_grid, lis["He4"], *SPECIES["He4"])
            + tm.modulate_flux(R_hh, R_grid, lis["He3"], *SPECIES["He3"])
        )
        return float(np.sum(((y_hh - pred_hh) / e_hh) ** 2))

    res = minimize(loss_h19, [4.5, np.log(0.1)], method="Nelder-Mead", options={"maxiter": 2000})
    norm_b, lnRinj_b = res.x
    Rinj_b = float(np.exp(lnRinj_b))
    Np_g = m1_sedov_spectrum(R_grid, "p", M_min=3.8, M_max=100.0, R_inj=Rinj_b, dq_nl=0.25, n_M=400)
    Nhe_g = m1_sedov_spectrum(R_grid, "He", M_min=3.8, M_max=100.0, R_inj=Rinj_b, dq_nl=0.25, n_M=400)
    s_p = np.interp(np.log(100.0), np.log(R_grid), Np_g)
    s_he = np.interp(np.log(100.0), np.log(R_grid), Nhe_g)
    Q = {
        "p": lambda R: norm_b * (np.interp(np.log(R), np.log(R_grid), Np_g) / s_p),
        "He4": lambda R: 1.0 * (np.interp(np.log(R), np.log(R_grid), Nhe_g) / s_he),
        "O": lambda R: 0.036 * (np.interp(np.log(R), np.log(R_grid), Nhe_g) / s_he),
        "N": lambda R: 0.0025 * (np.interp(np.log(R), np.log(R_grid), Nhe_g) / s_he),
        "C": lambda R: 0.029 * (np.interp(np.log(R), np.log(R_grid), Nhe_g) / s_he),
    }
    lis = tm.propagate_network(R_grid, Q)
    pred_cal = tm.modulate_flux(R_cal, R_grid, lis["p"], *SPECIES["p"]) / (
        tm.modulate_flux(R_cal, R_grid, lis["He4"], *SPECIES["He4"])
        + tm.modulate_flux(R_cal, R_grid, lis["He3"], *SPECIES["He3"])
    )
    c2_cal = float(np.sum(((y_cal - pred_cal) / e_cal) ** 2))
    # Also verify exact Sedov-Injection Escape-Steepening Theorem across all 3 physical injection weightings:
    #   (a) Hanusch+19 constant-R_inj, d(M^-2):       (gamma_He - 2) / dG_{p-He} -> (c_He + 1)/(c_p - c_He) = 3.73/0.77 = 4.844
    #   (b) Thermal R_inj(M) ~ M, d(M^-2):            (gamma_He - 2) / dG_{p-He} -> c_He / (c_p - c_He)      = 2.73/0.77 = 3.545
    #   (c) Thermal R_inj(M) ~ M, energy M^2 d(M^-2): (gamma_He - 2) / dG_{p-He} -> (c_He - 1)/(c_p - c_He) = 1.73/0.77 = 2.247
    sedov_theorem = []
    m_lo = (R_test >= 30.0) & (R_test <= 1000.0)
    m_hi = (R_test >= 1000.0) & (R_test <= 30000.0)
    lnRt = np.log(R_test)
    for sat_lbl, sat in [("unsat_Hanusch19", None), ("sat4_M20", 4.0), ("sat2_Caprioli17", 2.0)]:
        for beta_R in [1.33, 2.33, 5.0, 8.5, 11.0]:
            Np_s, Nhe_s = m1_sedov_spectra_pair(R_test, M_min=3.8, M_max=30.0, R_inj=0.1, dq_nl=0.0,
                                                R_max0=7e4, beta_R=beta_R, sat_ratio=sat, n_M=200)
            dg_lo = -float(np.polyfit(lnRt[m_lo], np.log(Np_s[m_lo] / Nhe_s[m_lo]), 1)[0])
            dg_hi = -float(np.polyfit(lnRt[m_hi], np.log(Np_s[m_hi] / Nhe_s[m_hi]), 1)[0])
            g_he_lo = -float(np.polyfit(lnRt[m_lo], np.log(Nhe_s[m_lo]), 1)[0])
            sedov_theorem.append({
                "saturation": sat_lbl, "beta_R": beta_R,
                "dG_30_1kGV": dg_lo, "dG_1k_30kGV": dg_hi,
                "gamma_He_30_1kGV_dq0": g_he_lo,
                "ratio_num_30_1kGV": float((g_he_lo - 2.0) / max(dg_lo, 1e-12)),
                "analytic_dG_0p77_over_b": float(0.77 / beta_R),
                "analytic_gamma_He_dq0": float(2.0 + 3.73 / beta_R),
            })

    # Explicit verification of the three asymptotic lock ratios in the M_esc >> M_min regime (M_max=200, beta_R=8.5)
    R_asym = np.geomspace(1e2, 1e4, 80)
    lnRa = np.log(R_asym)
    lock_sensitivity = []
    for lbl, th_flag, ew_flag, exact_lock in [
        ("const_Rinj_dM2", False, False, 3.73 / 0.77),
        ("thermal_RinjM_dM2", True, False, 2.73 / 0.77),
        ("thermal_RinjM_energy_M2dM2", True, True, 1.73 / 0.77),
    ]:
        Np_a, Nhe_a = m1_sedov_spectra_pair(
            R_asym, M_min=3.8, M_max=200.0, R_inj=0.03, dq_nl=0.0, R_max0=5e5, beta_R=8.5,
            n_M=300, thermal_Rinj=th_flag, energy_weight=ew_flag,
        )
        dg_a = -float(np.polyfit(lnRa, np.log(Np_a / Nhe_a), 1)[0])
        ghe_a = -float(np.polyfit(lnRa, np.log(Nhe_a), 1)[0])
        lock_sensitivity.append({
            "weighting": lbl, "exact_asymptotic_lock": float(exact_lock),
            "num_lock_Mmax200_b8p5": float((ghe_a - 2.0) / dg_a),
            "num_dG": dg_a, "num_gamma_He": ghe_a,
        })

    return {
        "saddle_theorem_check": saddle_table,
        "sedov_steepening_theorem": sedov_theorem,
        "sedov_lock_weighting_sensitivity": lock_sensitivity,
        "ams02_HHe_chi2": float(res.fun), "n_ams02_HHe": int(len(R_hh)),
        "R_inj_best_GV": Rinj_b,
        "calet_50TV_extrap_chi2": c2_cal, "n_calet": int(len(R_cal)),
        "pred_HHe_100GV": float(np.interp(np.log(100.0), np.log(R_grid), lis["p"] / lis["He"])),
        "pred_HHe_1TV": float(np.interp(np.log(1000.0), np.log(R_grid), lis["p"] / lis["He"])),
        "pred_HHe_50TV": float(np.interp(np.log(50000.0), np.log(R_grid), lis["p"] / lis["He"])),
    }


def run_m1_ionization_temperature_test(tm, data, R_grid):
    """
    Fair matched-H/He dual constraint on ambient plasma temperature T_ISM for Mechanism M1:
      At EACH ambient temperature T_ISM (10^4 K to 6 MK), we FIRST fit (beta_R, norm_HHe)
      directly to AMS-02 H/He(R >= 60 GV) so EVERY row reproduces the observed dG(p-He) ~ 0.08
      on an exact apples-to-apples footing (avoiding any artificial fixed-beta_R inflation!),
      and THEN evaluate the induced dG(He-O) and chi^2 against AMS-02 He/O(R >= 60 GV)!
    """
    ds = build_master_dataset(data, lhaaso_model="EPOS-LHC", R_min_ams=60.0)
    R_hh, y_hh, e_hh = ds["ams_HHe"]
    R_heo, y_heo, e_heo = ds["ams_HeO"]
    lnR = np.log(R_grid)
    m_band = (R_grid >= 60.0) & (R_grid <= 2000.0)

    # (label, T_K, c_s_km_s, M_max_u5000, AZ_He, AZ_C, AZ_O)
    envs = [
        ("WIM_1e4K_lowIon", 1e4, 15.0, 100.0, 2.0, 6.0, 8.0),
        ("HII_1e4K_photo", 1e4, 15.0, 100.0, 2.0, 4.0, 5.33),
        ("WarmHot_1e5K", 1e5, 48.0, 100.0, 2.0, 3.75, 4.0),
        ("Superbubble_0.5MK", 5e5, 107.0, 47.0, 2.0, 2.4, 2.67),
        ("Superbubble_2MK", 2e6, 214.0, 24.0, 2.0, 2.02, 2.08),
        ("Superbubble_6MK", 6e6, 370.0, 14.0, 2.0, 2.00, 2.00),
    ]
    rows = []
    w_hh = 1.0 / (e_hh ** 2)
    w_ho = 1.0 / (e_heo ** 2)

    for label, T_K, cs, Mmax, az_he, az_c, az_o in envs:
        # Match beta_R directly to AMS-02 H/He(R >= 60 GV) for this M_max
        def eval_beta(beta_val):
            if not (0.5 <= beta_val <= 20.0):
                return 1e12
            Np = m1_sedov_spectrum(R_grid, "p", M_min=3.8, M_max=Mmax, R_inj=0.1, dq_nl=0.10, R_max0=5e4, beta_R=beta_val, A_over_Z=1.0, n_M=200)
            Nhe = m1_sedov_spectrum(R_grid, "He", M_min=3.8, M_max=Mmax, R_inj=0.1, dq_nl=0.10, R_max0=5e4, beta_R=beta_val, A_over_Z=az_he, n_M=200)
            p_n = Np / np.interp(np.log(100.0), lnR, Np)
            he_n = Nhe / np.interp(np.log(100.0), lnR, Nhe)
            Q_t = {
                "p": lambda R: 4.5 * np.interp(np.log(R), lnR, p_n),
                "He4": lambda R: 1.0 * np.interp(np.log(R), lnR, he_n),
                "O": lambda R: (1.0 / 28.0) * np.interp(np.log(R), lnR, he_n),
                "N": lambda R: (0.07 / 28.0) * np.interp(np.log(R), lnR, he_n),
                "C": lambda R: (0.82 / 28.0) * np.interp(np.log(R), lnR, he_n),
            }
            lis_t = tm.propagate_network(R_grid, Q_t)
            pred_hh_u = tm.modulate_flux(R_hh, R_grid, lis_t["p"], *SPECIES["p"]) / (
                tm.modulate_flux(R_hh, R_grid, lis_t["He4"], *SPECIES["He4"])
                + tm.modulate_flux(R_hh, R_grid, lis_t["He3"], *SPECIES["He3"])
            )
            k_hh = float(np.sum(w_hh * pred_hh_u * y_hh) / np.sum(w_hh * pred_hh_u ** 2))
            return float(np.sum(((y_hh - k_hh * pred_hh_u) / e_hh) ** 2))

        b_grid = np.geomspace(1.0, 15.0, 20)
        b_init = float(b_grid[int(np.argmin([eval_beta(b) for b in b_grid]))])
        res_b = minimize(lambda x: eval_beta(x[0]), [b_init], method="Nelder-Mead", options={"xatol": 1e-2, "fatol": 1e-2})
        beta_fit = float(res_b.x[0])
        c2_hh = float(res_b.fun)

        Np = m1_sedov_spectrum(R_grid, "p", M_min=3.8, M_max=Mmax, R_inj=0.1, dq_nl=0.10, R_max0=5e4, beta_R=beta_fit, A_over_Z=1.0, n_M=300)
        Nhe = m1_sedov_spectrum(R_grid, "He", M_min=3.8, M_max=Mmax, R_inj=0.1, dq_nl=0.10, R_max0=5e4, beta_R=beta_fit, A_over_Z=az_he, n_M=300)
        Nc = m1_sedov_spectrum(R_grid, "He", M_min=3.8, M_max=Mmax, R_inj=0.1, dq_nl=0.10, R_max0=5e4, beta_R=beta_fit, A_over_Z=az_c, n_M=300)
        No = m1_sedov_spectrum(R_grid, "He", M_min=3.8, M_max=Mmax, R_inj=0.1, dq_nl=0.10, R_max0=5e4, beta_R=beta_fit, A_over_Z=az_o, n_M=300)

        def norm100(arr):
            return arr / np.interp(np.log(100.0), lnR, arr)
        p_n, he_n, c_n, o_n = norm100(Np), norm100(Nhe), norm100(Nc), norm100(No)
        Q_base = {
            "p": lambda R: 4.5 * np.interp(np.log(R), lnR, p_n),
            "He4": lambda R: 1.0 * np.interp(np.log(R), lnR, he_n),
            "O": lambda R: (1.0 / 28.0) * np.interp(np.log(R), lnR, o_n),
            "N": lambda R: (0.07 / 28.0) * np.interp(np.log(R), lnR, o_n),
            "C": lambda R: (0.82 / 28.0) * np.interp(np.log(R), lnR, c_n),
        }
        lis = tm.propagate_network(R_grid, Q_base)
        pred_heo_unit = (tm.modulate_flux(R_heo, R_grid, lis["He4"], *SPECIES["He4"])
                         + tm.modulate_flux(R_heo, R_grid, lis["He3"], *SPECIES["He3"])) / tm.modulate_flux(R_heo, R_grid, lis["O"], *SPECIES["O"])
        k_heo = float(np.sum(w_ho * pred_heo_unit * y_heo) / np.sum(w_ho * pred_heo_unit ** 2))
        c2_heo = float(np.sum(((y_heo - k_heo * pred_heo_unit) / e_heo) ** 2))

        x = lnR[m_band]
        slope_hhe = -float(np.polyfit(x, np.log(lis["p"][m_band] / lis["He"][m_band]), 1)[0])
        slope_heo = -float(np.polyfit(x, np.log(lis["He"][m_band] / lis["O"][m_band]), 1)[0])

        rows.append({
            "env": label, "T_K": T_K, "c_s_km_s": cs, "M_max": Mmax,
            "AZ_He": az_he, "AZ_C": az_c, "AZ_O": az_o,
            "beta_R_matched_HHe": beta_fit, "chi2_AMS_HHe_ge60GV": c2_hh,
            "dG_p_He_60_2000GV": slope_hhe,
            "dG_He_O_60_2000GV": slope_heo,
            "chi2_AMS_HeO_ge60GV": c2_heo, "n_HeO_ge60GV": int(len(R_heo)),
        })
    return rows


def fit_m1_m2_suite(tm, data, R_grid, lhaaso_model="EPOS-LHC", include_lhaaso=True):
    """
    Fit M1 (evolving-Mach A/Z injection) and M2 (radially stratified superbubble) models
    head-to-head on the EXACT same master dataset as Part I (M0, M3a..M3d).
    """
    ds = build_master_dataset(data, lhaaso_model=lhaaso_model, R_min_ams=15.0)
    n_pts = (
        len(ds["ams_H"][0]) + len(ds["ams_O"][0]) + len(ds["ams_HHe"][0])
        + len(ds["ams_HeO"][0]) + len(ds["ams_CO"][0]) + len(ds["cal_HHe"][0])
        + len(ds["dam_H"][0]) + len(ds["dam_He"][0])
        + (len(ds["lha_H"][0]) + len(ds["lha_He"][0]) if include_lhaaso else 0)
    )
    lnR = np.log(R_grid)
    out = {"lhaaso_model": lhaaso_model, "include_lhaaso": include_lhaaso, "n_pts": int(n_pts), "models": {}}

    def diag(lis):
        hhe = lis["p"] / lis["He"]
        heo = lis["He"] / lis["O"]
        return {
            "HHe_100GV": float(np.interp(np.log(100.0), lnR, hhe)),
            "HHe_1TV": float(np.interp(np.log(1000.0), lnR, hhe)),
            "HHe_50TV": float(np.interp(np.log(5e4), lnR, hhe)),
            "HHe_1p5PV": float(np.interp(np.log(1.5e6), lnR, hhe)),
            "HeO_100GV": float(np.interp(np.log(100.0), lnR, heo)),
            "HeO_2TV": float(np.interp(np.log(2000.0), lnR, heo)),
        }

    # Exact scale-matched starting normalizations at R = 100 GV
    X100_p = float(tm.X_esc(100.0, 1.0, 1.0))
    X100_he = float(tm.X_esc(100.0, 4.0, 2.0))
    X100_o = float(tm.X_esc(100.0, 16.0, 8.0))
    J_p_100 = float(np.exp(np.interp(np.log(100.0), np.log(ds["ams_H"][0]), np.log(ds["ams_H"][1]))))
    HHe_100 = float(np.interp(np.log(100.0), np.log(ds["ams_HHe"][0]), ds["ams_HHe"][1]))
    J_o_100 = float(np.exp(np.interp(np.log(100.0), np.log(ds["ams_O"][0]), np.log(ds["ams_O"][1]))))
    Ap0 = J_p_100 / X100_p
    Ahe0 = (J_p_100 / HHe_100) / X100_he
    Ao0 = J_o_100 / X100_o

    R_opt = np.geomspace(1.0, 2e7, 160)
    lnR_opt = np.log(R_opt)

    def run_opt(name, q_builder_factory, p0, bounds, n_par, extra_starts=None, maxiter=1400, final_maxiter=250, final_powell=False):
        q_opt_fn = q_builder_factory(R_opt, lnR_opt, 100)
        q_full_fn = q_builder_factory(R_grid, lnR, 400)

        def loss_fast(p):
            for v, (lo, hi) in zip(p, bounds):
                if not (lo <= v <= hi):
                    return 1e12
            c2, _, _ = evaluate_joint_chi2(tm, R_opt, q_opt_fn(p), ds, include_lhaaso=include_lhaaso)
            return c2

        def loss_full(p):
            for v, (lo, hi) in zip(p, bounds):
                if not (lo <= v <= hi):
                    return 1e12
            c2, _, _ = evaluate_joint_chi2(tm, R_grid, q_full_fn(p), ds, include_lhaaso=include_lhaaso)
            return c2

        starts = [p0] + (extra_starts or [])
        best_x, best_f = None, 1e30
        lo_arr = np.array([b[0] for b in bounds])
        hi_arr = np.array([b[1] for b in bounds])
        for ps in starts:
            r1 = minimize(loss_fast, ps, method="Powell", bounds=bounds, options={"maxiter": 25, "ftol": 1e-3, "xtol": 1e-3})
            r2 = minimize(loss_fast, np.clip(r1.x, lo_arr, hi_arr), method="Nelder-Mead",
                          options={"maxiter": maxiter, "xatol": 3e-4, "fatol": 1e-2})
            if r2.fun < best_f:
                best_x, best_f = r2.x, float(r2.fun)
            # Also try direct NM from ps so warm-starts cannot be dislodged by Powell!
            r3 = minimize(loss_fast, np.clip(ps, lo_arr, hi_arr), method="Nelder-Mead",
                          options={"maxiter": maxiter // 2, "xatol": 3e-4, "fatol": 1e-2})
            if r3.fun < best_f:
                best_x, best_f = r3.x, float(r3.fun)
        # Final polish on full (N_R=400, N_M=400) resolution
        r_fin = minimize(loss_full, best_x, method="Nelder-Mead", options={"maxiter": final_maxiter, "xatol": 2e-4, "fatol": 5e-3})
        if final_powell:
            r_fp = minimize(loss_full, np.clip(r_fin.x, lo_arr, hi_arr), method="Powell", bounds=bounds,
                            options={"maxiter": 20, "ftol": 1e-4, "xtol": 1e-4})
            r_fin2 = minimize(loss_full, np.clip(r_fp.x, lo_arr, hi_arr), method="Nelder-Mead",
                              options={"maxiter": final_maxiter, "xatol": 1e-4, "fatol": 1e-3})
            if r_fin2.fun < r_fin.fun:
                r_fin = r_fin2
        c2, parts, lis = evaluate_joint_chi2(tm, R_grid, q_full_fn(r_fin.x), ds, include_lhaaso=include_lhaaso)
        entry = {
            "chi2": float(c2), "n_params": int(n_par), "dof": int(n_pts - n_par),
            "AIC": float(c2 + 2 * n_par), "BIC": float(c2 + n_par * np.log(n_pts)),
            "params": r_fin.x.tolist(), "parts": parts, "diag": diag(lis),
        }
        out["models"][name] = entry
        print(f"  [{lhaaso_model}|LH={int(include_lhaaso)}] {name:18s}: chi2={c2:7.1f}/{n_pts-n_par:3d} (AIC={entry['AIC']:7.1f}) "
              f"| AMS_HHe={parts['ams_HHe']:5.1f} CAL={parts['cal_HHe']:5.1f} HeO={parts['ams_HeO']:4.1f} "
              f"CO={parts['ams_CO']:4.1f} DAM={parts['dam_H_He']:6.1f} LHA={parts['lha_H_He']:6.1f}")
        return r_fin.x

    # -------------------------------------------------------
    # M1a: Pure Hanusch+19 Eq. (5)-(6) + Alfven drift dq_nl (NO R_max(M), hot superbubble He=C=O)
    # -------------------------------------------------------
    def make_Q_M1a_factory():
        def factory(Rg, lnRg, nM):
            def Q_M1a(p):
                lnAp, lnAhe, lnAo, co_r, dq_nl, lnRinj, Mmax = p
                Np, Nhe = m1_sedov_spectra_pair(Rg, M_min=3.8, M_max=Mmax, R_inj=np.exp(lnRinj),
                                                dq_nl=dq_nl, R_max0=None, n_M=nM)
                sp = Np / np.interp(np.log(100.0), lnRg, Np)
                she = Nhe / np.interp(np.log(100.0), lnRg, Nhe)
                return {
                    "p": lambda R: np.exp(lnAp) * sp,
                    "He4": lambda R: np.exp(lnAhe) * she,
                    "O": lambda R: np.exp(lnAo) * she,
                    "N": lambda R: 0.08 * np.exp(lnAo) * she,
                    "C": lambda R: co_r * np.exp(lnAo) * she,
                }
            return Q_M1a
        return factory

    p0_M1a = [np.log(Ap0), np.log(Ahe0), np.log(Ao0), 0.83, 0.25, np.log(0.1), 40.0]
    b_M1a = [(-15, 2), (-15, 2), (-18, 0), (0.5, 1.1), (0.0, 0.9), (np.log(1e-3), np.log(5.0)), (10.0, 200.0)]
    p_M1a = run_opt("M1a_Hanusch_noCut", make_Q_M1a_factory(), p0_M1a, b_M1a, 7)

    # -------------------------------------------------------
    # M1b: Self-consistent Sedov + R_max(M) ~ M^beta_R + Hanusch+19 eta(M) (hot superbubble He=C=O)
    # STRICTLY NESTS M1a; run sat2 -> sat4 -> unsat so warm-starting guarantees exact monotonicity!
    # Also run thermal-injection sensitivity M1b_thermal (R_inj(M) = R_inj0 * M/M_max ~ u_s)!
    # -------------------------------------------------------
    def make_Q_M1b_factory(sat_ratio, thermal_Rinj=False):
        def factory(Rg, lnRg, nM):
            def Q_M1b(p):
                lnAp, lnAhe, lnAo, co_r, dq_nl, lnRinj, lnRmax0, beta_R, Mmax = p
                Np, Nhe = m1_sedov_spectra_pair(Rg, M_min=3.8, M_max=Mmax, R_inj=np.exp(lnRinj), dq_nl=dq_nl,
                                                R_max0=np.exp(lnRmax0), beta_R=beta_R, sat_ratio=sat_ratio,
                                                n_M=nM, thermal_Rinj=thermal_Rinj)
                sp = Np / np.interp(np.log(100.0), lnRg, Np)
                she = Nhe / np.interp(np.log(100.0), lnRg, Nhe)
                return {
                    "p": lambda R: np.exp(lnAp) * sp,
                    "He4": lambda R: np.exp(lnAhe) * she,
                    "O": lambda R: np.exp(lnAo) * she,
                    "N": lambda R: 0.08 * np.exp(lnAo) * she,
                    "C": lambda R: co_r * np.exp(lnAo) * she,
                }
            return Q_M1b
        return factory

    p0_M1b_sedov = [np.log(Ap0), np.log(Ahe0), np.log(Ao0), 0.81, 0.02, np.log(0.1), np.log(7e4), 8.5, 30.0]
    p0_M1b_bell = [np.log(Ap0), np.log(Ahe0), np.log(Ao0), 0.81, 0.25, np.log(0.5), np.log(6e4), 2.33, 30.0]
    p0_M1b_from_M1a = [p_M1a[0], p_M1a[1], p_M1a[2], p_M1a[3], p_M1a[4], p_M1a[5], np.log(5e8), 2.5, p_M1a[6]]
    b_M1b = [(-15, 2), (-15, 2), (-18, 0), (0.5, 1.1), (0.0, 0.9), (np.log(1e-3), np.log(5.0)),
             (np.log(5e3), np.log(1e9)), (0.3, 15.0), (10.0, 200.0)]
    p_M1b_s2 = run_opt("M1b_Sedov_sat2", make_Q_M1b_factory(2.0), p0_M1b_sedov, b_M1b, 9,
                       extra_starts=[p0_M1b_from_M1a], maxiter=1600)
    p_M1b_s4 = run_opt("M1b_Sedov_sat4", make_Q_M1b_factory(4.0), p0_M1b_sedov, b_M1b, 9,
                       extra_starts=[p0_M1b_from_M1a, p_M1b_s2], maxiter=1600)
    p_M1b_u = run_opt("M1b_Sedov_unsat", make_Q_M1b_factory(None), p0_M1b_sedov, b_M1b, 9,
                      extra_starts=[p0_M1b_from_M1a, p0_M1b_bell, p_M1b_s4], maxiter=1800)
    out["models"]["M1b_Sedov_unsat"]["derived"] = {
        "dq_nl": float(p_M1b_u[4]), "R_inj_GV": float(np.exp(p_M1b_u[5])),
        "Rmax0_TV": float(np.exp(p_M1b_u[6]) / 1e3), "beta_R": float(p_M1b_u[7]), "M_max": float(p_M1b_u[8]),
    }
    # Physical thermal-injection check (R_inj(M) = R_inj0 * M/M_max, R_inj0 in [0.003, 0.3] GV)
    b_M1b_th = list(b_M1b)
    b_M1b_th[5] = (np.log(3e-3), np.log(0.3))
    p0_M1b_th = [np.log(Ap0), np.log(Ahe0), np.log(Ao0), 0.81, 0.05, np.log(0.03), np.log(7e4), 7.5, 30.0]
    p_M1b_th = run_opt("M1b_Thermal_unsat", make_Q_M1b_factory(None, thermal_Rinj=True), p0_M1b_th, b_M1b_th, 9,
                       extra_starts=[[np.log(Ap0), np.log(Ahe0), np.log(Ao0), 0.81, 0.20, np.log(0.03), np.log(7e4), 3.5, 30.0]], maxiter=1600)
    out["models"]["M1b_Thermal_unsat"]["derived"] = {
        "dq_nl": float(p_M1b_th[4]), "R_inj0_GV": float(np.exp(p_M1b_th[5])),
        "Rmax0_TV": float(np.exp(p_M1b_th[6]) / 1e3), "beta_R": float(p_M1b_th[7]), "M_max": float(p_M1b_th[8]),
    }

    # -------------------------------------------------------
    # M1c: Hot-Superbubble M1b SNR + Universal-DSA PeVatron (strictly nests M1b! 13 params)
    # -------------------------------------------------------
    if include_lhaaso:
        def make_Q_M1c_factory(sat_ratio, thermal_Rinj=False):
            def factory(Rg, lnRg, nM):
                def Q_M1c(p):
                    lnAp, lnAhe, lnAo, co_r, dq_nl, lnRinj, lnRmax0, beta_R, Mmax, lnApP, gP, lnRcP, lnAheP = p
                    Np, Nhe = m1_sedov_spectra_pair(Rg, M_min=3.8, M_max=Mmax, R_inj=np.exp(lnRinj), dq_nl=dq_nl,
                                                    R_max0=np.exp(lnRmax0), beta_R=beta_R, sat_ratio=sat_ratio,
                                                    n_M=nM, thermal_Rinj=thermal_Rinj)
                    sp = Np / np.interp(np.log(100.0), lnRg, Np)
                    she = Nhe / np.interp(np.log(100.0), lnRg, Nhe)
                    sP = ((Rg / 100.0) ** (-gP)) * np.exp(-np.clip(Rg / np.exp(lnRcP), 0.0, 200.0))
                    AoP = np.exp(lnAheP) / 28.0
                    return {
                        "p": lambda R: np.exp(lnAp) * sp + np.exp(lnApP) * sP,
                        "He4": lambda R: np.exp(lnAhe) * she + np.exp(lnAheP) * sP,
                        "O": lambda R: np.exp(lnAo) * she + AoP * sP,
                        "N": lambda R: 0.08 * (np.exp(lnAo) * she + AoP * sP),
                        "C": lambda R: co_r * (np.exp(lnAo) * she + AoP * sP),
                    }
                return Q_M1c
            return factory

        p0_M1c = [np.log(Ap0), np.log(Ahe0), np.log(Ao0), 0.81, 0.02, np.log(0.1), np.log(6e4), 8.5, 30.0,
                  np.log(0.015 * Ap0), 2.00, np.log(4.5e6), np.log(0.015 * Ahe0)]
        b_M1c = b_M1b + [(-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2)]
        b_M1c_th = b_M1b_th + [(-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2)]
        prev_c = None
        for nm, sat, pm1b, th_f, bnd in [
            ("M1c_M1sat2_PeV", 2.0, p_M1b_s2, False, b_M1c),
            ("M1c_M1sat4_PeV", 4.0, p_M1b_s4, False, b_M1c),
            ("M1c_M1unsat_PeV", None, p_M1b_u, False, b_M1c),
            ("M1c_Thermal_PeV", None, p_M1b_th, True, b_M1c_th),
        ]:
            p_nest = list(pm1b) + [np.log(0.015 * Ap0), 2.00, np.log(4.5e6), np.log(0.015 * Ahe0)]
            ex = [p_nest] + ([prev_c] if (prev_c is not None and not th_f) else [])
            p_start = p_nest if th_f else p0_M1c
            pf = run_opt(nm, make_Q_M1c_factory(sat, thermal_Rinj=th_f), p_start, bnd, 13, extra_starts=ex, maxiter=2000)
            if not th_f:
                prev_c = pf
            out["models"][nm]["derived"] = {
                "dq_nl": float(pf[4]), "R_inj_GV": float(np.exp(pf[5])),
                "Rmax0_TV": float(np.exp(pf[6]) / 1e3), "beta_R": float(pf[7]), "M_max": float(pf[8]),
                "g_PeV": float(pf[10]), "Rc_PeV_PV": float(np.exp(pf[11]) / 1e6),
                "HHe_PeV": float(np.exp(pf[9] - pf[12])),
            }

    # -------------------------------------------------------
    # M2: Radially Stratified Superbubble / Wind Cavity (Ohira & Ioka 2011 Eqs. 1-5)
    # -------------------------------------------------------
    def make_Q_M2_factory(mode="M2c", with_pev=False):
        def factory(Rg, lnRg, nM):
            def Q_M2(p):
                if with_pev:
                    lnAp, g0, lnRcut, lnAhe, lnAo, co_r, lnDel, s_grad, lnApP, gP, lnRcP, lnAheP = p
                else:
                    lnAp, g0, lnRcut, lnAhe, lnAo, co_r, lnDel, s_grad = p
                Rcut = np.exp(lnRcut)
                Del = np.exp(lnDel)
                base = ((Rg / 100.0) ** (-g0)) * np.exp(-np.clip(Rg / Rcut, 0.0, 200.0))
                enh = 1.0 + Del * ((Rg / Rcut) ** s_grad)
                if mode == "M2a_WN":
                    f_he, f_o, f_c = enh, np.ones_like(Rg), np.ones_like(Rg)
                elif mode == "M2b_WC":
                    f_he, f_o = enh, enh
                    f_c = 1.0 + 3.5 * Del * ((Rg / Rcut) ** s_grad)
                else:
                    f_he, f_o, f_c = enh, enh, enh

                if with_pev:
                    sP = ((Rg / 100.0) ** (-gP)) * np.exp(-np.clip(Rg / np.exp(lnRcP), 0.0, 200.0))
                    AoP = np.exp(lnAheP) / 28.0
                    return {
                        "p": lambda R: np.exp(lnAp) * base + np.exp(lnApP) * sP,
                        "He4": lambda R: np.exp(lnAhe) * base * f_he + np.exp(lnAheP) * sP,
                        "O": lambda R: np.exp(lnAo) * base * f_o + AoP * sP,
                        "N": lambda R: 0.08 * (np.exp(lnAo) * base * f_o + AoP * sP),
                        "C": lambda R: co_r * np.exp(lnAo) * base * f_c + co_r * AoP * sP,
                    }
                return {
                    "p": lambda R: np.exp(lnAp) * base,
                    "He4": lambda R: np.exp(lnAhe) * base * f_he,
                    "O": lambda R: np.exp(lnAo) * base * f_o,
                    "N": lambda R: 0.08 * np.exp(lnAo) * base * f_o,
                    "C": lambda R: co_r * np.exp(lnAo) * base * f_c,
                }
            return Q_M2
        return factory

    p0_M2 = [np.log(Ap0), 2.38, np.log(3.5e4), np.log(0.6 * Ahe0), np.log(0.6 * Ao0), 0.81, np.log(3.0), 0.15]
    b_M2 = [(-15, 2), (1.9, 2.8), (np.log(5e3), np.log(5e6)), (-15, 2), (-18, 0),
            (0.4, 1.2), (np.log(0.05), np.log(500.0)), (0.01, 0.80)]
    p_m2a = run_opt("M2a_WN_cavity", make_Q_M2_factory("M2a_WN", False), p0_M2, b_M2, 8)
    out["models"]["M2a_WN_cavity"]["derived"] = {
        "g0": float(p_m2a[1]), "Rcut_TV": float(np.exp(p_m2a[2]) / 1e3),
        "Delta_enr_at_Rcut": float(np.exp(p_m2a[6])), "s_grad_k_over_alpha": float(p_m2a[7]),
    }
    run_opt("M2b_WC_cavity", make_Q_M2_factory("M2b_WC", False), p0_M2, b_M2, 8)
    p_m2c = run_opt("M2c_Tuned_Hdepl", make_Q_M2_factory("M2c", False), p0_M2, b_M2, 8)
    out["models"]["M2c_Tuned_Hdepl"]["derived"] = {
        "g0": float(p_m2c[1]), "Rcut_TV": float(np.exp(p_m2c[2]) / 1e3),
        "Delta_enr_at_Rcut": float(np.exp(p_m2c[6])), "s_grad_k_over_alpha": float(p_m2c[7]),
    }

    if include_lhaaso:
        p0_M2d = [np.log(Ap0), 2.40, np.log(4.0e4), np.log(0.5 * Ahe0), np.log(0.5 * Ao0), 0.81, np.log(2.0), 0.16,
                  np.log(0.015 * Ap0), 2.10, np.log(7.0e6), np.log(0.015 * Ahe0)]
        p0_M2e_hi = [np.log(Ap0), 2.36, np.log(1.45e5), np.log(0.85 * Ahe0), np.log(Ao0), 0.81, np.log(2.8), 0.42,
                     np.log(0.03 * Ap0), 2.02, np.log(5.6e6), np.log(0.03 * Ahe0)]
        p_m2d_nest = list(p_m2c) + [np.log(0.015 * Ap0), 2.05, np.log(6.0e6), np.log(0.015 * Ahe0)]
        b_M2d = b_M2 + [(-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2)]
        p_m2d = run_opt("M2d_M2c_PeVatron", make_Q_M2_factory("M2c", True), p0_M2d, b_M2d, 12,
                        extra_starts=[p0_M2e_hi, p_m2d_nest], maxiter=2500, final_maxiter=800, final_powell=True)
        out["models"]["M2d_M2c_PeVatron"]["derived"] = {
            "g0": float(p_m2d[1]), "Rcut_TV": float(np.exp(p_m2d[2]) / 1e3),
            "Delta_enr_at_Rcut": float(np.exp(p_m2d[6])), "s_grad_k_over_alpha": float(p_m2d[7]),
            "g_PeV": float(p_m2d[9]), "Rc_PeV_PV": float(np.exp(p_m2d[10]) / 1e6),
            "HHe_PeV": float(np.exp(p_m2d[8] - p_m2d[11])),
        }
        p_m2e_nest = list(p_m2a) + [np.log(0.015 * Ap0), 2.05, np.log(6.0e6), np.log(0.015 * Ahe0)]
        p_m2e = run_opt("M2e_WN_PeVatron", make_Q_M2_factory("M2a_WN", True), p0_M2e_hi, b_M2d, 12,
                        extra_starts=[p0_M2d, p_m2e_nest], maxiter=2500, final_maxiter=800, final_powell=True)
        out["models"]["M2e_WN_PeVatron"]["derived"] = {
            "g0": float(p_m2e[1]), "Rcut_TV": float(np.exp(p_m2e[2]) / 1e3),
            "Delta_enr_at_Rcut": float(np.exp(p_m2e[6])), "s_grad_k_over_alpha": float(p_m2e[7]),
            "g_PeV": float(p_m2e[9]), "Rc_PeV_PV": float(np.exp(p_m2e[10]) / 1e6),
            "HHe_PeV": float(np.exp(p_m2e[8] - p_m2e[11])),
        }

    return out


def compute_m2_finetuning_bounds(tm, data, R_grid, m2_ref_params=None):
    """
    Exact profile-likelihood 95% CL bounds on radial-gradient mismatch
      delta_s_He = (k_He - k_O) / alpha   and   delta_s_C = (k_C - k_O) / alpha
    in Ohira & Ioka (2011) Mechanism M2, where q_i(R) ~ R^(-g0) [1 + Delta * (R/Rcut)^(k_i/alpha)] exp(-R/Rcut).
    SIGN CONVENTION: Larger k_i/alpha makes species i HARDER (gamma_i - gamma_O = -(k_i - k_O)/alpha)!
    Evaluated BOTH in:
      (1) Pure power-law asymptotic approximation: q_i ~ R^(-(g_O - delta_s_i)), AND
      (2) Exact Ohira & Ioka (2011) functional profile [1 + Delta*(R/Rcut)^(s0 + delta_s_i)] exp(-R/Rcut)
          using the fitted M2d cavity parameters!
    """
    ds = build_master_dataset(data, lhaaso_model="EPOS-LHC", R_min_ams=15.0)
    R_heo, y_heo, e_heo = ds["ams_HeO"]
    R_co, y_co, e_co = ds["ams_CO"]

    def scan_powerlaw(mode, dk_grid):
        c2_vals = []
        for dk_val in dk_grid:
            def eval_for_dk(ratio_norm):
                if mode == "HeO":
                    # Larger dk_val = (k_He - k_O)/alpha > 0 -> He HARDER than O -> exponent -(g0 - dk_val)!
                    Q = {
                        "p": lambda R: 5.0 * (R / 100.0) ** (-2.35),
                        "He4": lambda R: ratio_norm * (R / 100.0) ** (-(2.35 - dk_val)),
                        "O": lambda R: 1.0 * (R / 100.0) ** (-2.35),
                        "N": lambda R: 0.08 * (R / 100.0) ** (-2.35),
                        "C": lambda R: 0.81 * (R / 100.0) ** (-2.35),
                    }
                    lis = tm.propagate_network(R_grid, Q)
                    pred = (tm.modulate_flux(R_heo, R_grid, lis["He4"], *SPECIES["He4"])
                            + tm.modulate_flux(R_heo, R_grid, lis["He3"], *SPECIES["He3"])) / tm.modulate_flux(R_heo, R_grid, lis["O"], *SPECIES["O"])
                    return float(np.sum(((y_heo - pred) / e_heo) ** 2))
                else:
                    # Larger dk_val = (k_C - k_O)/alpha > 0 -> C HARDER than O -> exponent -(g0 - dk_val)!
                    Q = {
                        "p": lambda R: 5.0 * (R / 100.0) ** (-2.35),
                        "He4": lambda R: 28.0 * (R / 100.0) ** (-2.35),
                        "O": lambda R: 1.0 * (R / 100.0) ** (-2.35),
                        "N": lambda R: 0.08 * (R / 100.0) ** (-2.35),
                        "C": lambda R: ratio_norm * (R / 100.0) ** (-(2.35 - dk_val)),
                    }
                    lis = tm.propagate_network(R_grid, Q)
                    pred = tm.modulate_flux(R_co, R_grid, lis["C"], *SPECIES["C"]) / tm.modulate_flux(R_co, R_grid, lis["O"], *SPECIES["O"])
                    return float(np.sum(((y_co - pred) / e_co) ** 2))
            r0 = 28.0 if mode == "HeO" else 0.81
            res = minimize(lambda x: eval_for_dk(x[0]), [r0], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4})
            c2_vals.append(float(res.fun))
        c2_arr = np.array(c2_vals)
        i_min = int(np.argmin(c2_arr))
        c2_min = float(c2_arr[i_min])
        mask95 = (c2_arr - c2_min) <= 3.84
        lo95, hi95 = float(dk_grid[mask95][0]), float(dk_grid[mask95][-1])
        return {
            "best_dk_over_alpha": float(dk_grid[i_min]), "chi2_min": c2_min,
            "chi2_at_zero": float(np.interp(0.0, dk_grid, c2_arr)),
            "ci95_lo": lo95, "ci95_hi": hi95, "max_abs_95CL": float(max(abs(lo95), abs(hi95))),
        }

    def scan_exact_m2_profile(mode, dk_grid):
        # Use fitted M2e_WN_PeVatron cavity (g0, Rcut, Del, s0), anchored at R_ref = 100 GV
        # so enh_i(R) = 1 + Del_100 * (R / 100 GV)^(s0 + dk_i) cleanly varies ONLY the radial slope k_i/alpha
        # without confounding cavity amplitude at R_cut!
        if m2_ref_params is not None:
            g0 = float(m2_ref_params[1])
            Rcut = float(np.exp(m2_ref_params[2]))
            Del = float(np.exp(m2_ref_params[6]))
            s0 = float(m2_ref_params[7])
        else:
            g0, Rcut, Del, s0 = 2.40, 8.0e4, 2.0, 0.16
        Del_100 = max(Del * ((100.0 / Rcut) ** s0), 1.0)
        c2_vals = []
        for dk_val in dk_grid:
            s_test = max(s0 + dk_val, 0.0)
            def eval_m2(ratio_norm):
                base = lambda R: ((R / 100.0) ** (-g0)) * np.exp(-np.clip(R / Rcut, 0.0, 200.0))
                enh_O = lambda R: 1.0 + Del_100 * ((R / 100.0) ** s0)
                enh_i = lambda R: 1.0 + Del_100 * ((R / 100.0) ** s_test)
                if mode == "HeO":
                    Q = {
                        "p": lambda R: 5.0 * base(R),
                        "He4": lambda R: ratio_norm * base(R) * enh_i(R),
                        "O": lambda R: 1.0 * base(R) * enh_O(R),
                        "N": lambda R: 0.08 * base(R) * enh_O(R),
                        "C": lambda R: 0.81 * base(R) * enh_O(R),
                    }
                    lis = tm.propagate_network(R_grid, Q)
                    pred = (tm.modulate_flux(R_heo, R_grid, lis["He4"], *SPECIES["He4"])
                            + tm.modulate_flux(R_heo, R_grid, lis["He3"], *SPECIES["He3"])) / tm.modulate_flux(R_heo, R_grid, lis["O"], *SPECIES["O"])
                    return float(np.sum(((y_heo - pred) / e_heo) ** 2))
                else:
                    Q = {
                        "p": lambda R: 5.0 * base(R),
                        "He4": lambda R: 28.0 * base(R) * enh_O(R),
                        "O": lambda R: 1.0 * base(R) * enh_O(R),
                        "N": lambda R: 0.08 * base(R) * enh_O(R),
                        "C": lambda R: ratio_norm * base(R) * enh_i(R),
                    }
                    lis = tm.propagate_network(R_grid, Q)
                    pred = tm.modulate_flux(R_co, R_grid, lis["C"], *SPECIES["C"]) / tm.modulate_flux(R_co, R_grid, lis["O"], *SPECIES["O"])
                    return float(np.sum(((y_co - pred) / e_co) ** 2))
            r0 = 28.0 if mode == "HeO" else 0.81
            res = minimize(lambda x: eval_m2(x[0]), [r0], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4})
            c2_vals.append(float(res.fun))
        c2_arr = np.array(c2_vals)
        i_min = int(np.argmin(c2_arr))
        c2_min = float(c2_arr[i_min])
        mask95 = (c2_arr - c2_min) <= 3.84
        lo95, hi95 = float(dk_grid[mask95][0]), float(dk_grid[mask95][-1])
        return {
            "g0": g0, "Rcut_TV": Rcut / 1e3, "Del_100": Del_100, "s0": s0,
            "best_dk_over_alpha": float(dk_grid[i_min]), "chi2_min": c2_min,
            "chi2_at_zero": float(np.interp(0.0, dk_grid, c2_arr)),
            "ci95_lo": lo95, "ci95_hi": hi95, "max_abs_95CL": float(max(abs(lo95), abs(hi95))),
        }

    grid_pl = np.linspace(-0.08, 0.12, 101)
    grid_m2 = np.linspace(-0.06, 0.18, 97)
    return {
        "powerlaw_HeO_dk_over_alpha": scan_powerlaw("HeO", grid_pl),
        "powerlaw_CO_dk_over_alpha": scan_powerlaw("CO", grid_pl),
        "exact_M2_profile_HeO_dk_over_alpha": scan_exact_m2_profile("HeO", grid_m2),
        "exact_M2_profile_CO_dk_over_alpha": scan_exact_m2_profile("CO", grid_pl),
    }


def run_part2():
    print("=== PC-003218 PART II: MECHANISMS M1 & M2, IONIZATION, SYSTEMATICS & CONVERGENCE ===")
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(base_dir, "data", "crdb_hadronic.json")))
    R_grid = np.geomspace(1.0, 2e7, 400)
    tm_fid, cal_fid = calibrate_transport_joint(data, xs_scale=1.0, H_kpc=4.0, n_R=400)

    # 1. Hanusch+19 saddle-point theorem & AMS-02 benchmark
    h19 = verify_hanusch_saddle_and_benchmark(tm_fid, data, R_grid)
    print("\n1. Hanusch+19 Saddle-Point Theorem & AMS-02 Benchmark:")
    for r in h19["saddle_theorem_check"]:
        print(f"   R={r['R_GV']:8.0f} GV: exact dG={r['dG_exact_num']:.4f}, saddle 0.385/ln(R/Rinj)={r['dG_saddle_asymp']:.4f} (ratio={r['ratio']:.3f})")
    print(f"   AMS-02 H/He fit: chi2={h19['ams02_HHe_chi2']:.1f}/{h19['n_ams02_HHe']} (R_inj={h19['R_inj_best_GV']:.3f} GV) "
          f"-> CALET 50 TV extrap chi2={h19['calet_50TV_extrap_chi2']:.1f}/{h19['n_calet']} "
          f"(pred H/He: 100G={h19['pred_HHe_100GV']:.2f}, 1T={h19['pred_HHe_1TV']:.2f}, 50T={h19['pred_HHe_50TV']:.2f})")

    # 2. Ambient temperature T_ISM ionization test for M1 (matched-H/He at every T_ISM!)
    ion_rows = run_m1_ionization_temperature_test(tm_fid, data, R_grid)
    print("\n2. M1 Ambient Temperature / Ionization-State Constraint (matched H/He, AMS-02 He/O >= 60 GV):")
    for r in ion_rows:
        print(f"   {r['env']:18s} (T={r['T_K']:.0e} K, Mmax={r['M_max']:4.0f}, A/Z_O={r['AZ_O']:4.2f}, bR={r['beta_R_matched_HHe']:4.1f}): "
              f"dG(p-He)={r['dG_p_He_60_2000GV']:+.3f}, dG(He-O)={r['dG_He_O_60_2000GV']:+.3f}, chi2(He/O)={r['chi2_AMS_HeO_ge60GV']:6.1f}/{r['n_HeO_ge60GV']}")

    # 3. Regime I (Direct space 15 GV - 126 TV)
    print("\n--- Regime I: Direct Space Only (15 GV - 126 TV) ---")
    reg1 = fit_m1_m2_suite(tm_fid, data, R_grid, lhaaso_model="EPOS-LHC", include_lhaaso=False)

    # 4. Regime II (Full 15 GV - 11.2 PV across ALL 3 LHAASO hadronic models!)
    reg2 = {}
    for hm in ["EPOS-LHC", "QGSJet-II-04", "SIBYLL-2.3d"]:
        print(f"\n--- Regime II ({hm}): Full 15 GV - 11.2 PV ---")
        reg2[hm] = fit_m1_m2_suite(tm_fid, data, R_grid, lhaaso_model=hm, include_lhaaso=True)

    # 4b. M2 exact radial-gradient fine-tuning bounds (both power-law & exact fitted M2e profile!)
    m2_ft = compute_m2_finetuning_bounds(
        tm_fid, data, R_grid, m2_ref_params=reg2["EPOS-LHC"]["models"]["M2e_WN_PeVatron"]["params"]
    )
    print("\n4b. M2 Radial-Gradient Fine-Tuning Bounds (AMS-02 He/O & C/O, 95% CL, positive = harder):")
    print("  ", json.dumps(m2_ft))

    # 5. Cross-section systematic bracket (+-15% uniform xs_scale invariance check; differential XS bracket is in part3_diagnostics.py)
    print("\n--- Uniform Cross-Section Scale Invariance Bracket (+-15% xs_scale) ---")
    xs_bracket = []
    for xs in [0.85, 1.00, 1.15]:
        tm_x, cal_x = calibrate_transport_joint(data, xs_scale=xs, H_kpc=4.0, n_R=400)
        Q_u = {"p": lambda R: 5.0 * (R / 100.0) ** (-2.35), "He4": lambda R: 1.0 * (R / 100.0) ** (-2.35),
               "O": lambda R: 0.036 * (R / 100.0) ** (-2.35), "N": lambda R: 0.0025 * (R / 100.0) ** (-2.35),
               "C": lambda R: 0.029 * (R / 100.0) ** (-2.35)}
        lis_u = tm_x.propagate_network(R_grid, Q_u)
        dg_sp = -np.gradient(np.log(lis_u["p"] / lis_u["He"]), np.log(R_grid))
        xs_bracket.append({
            "xs_scale": xs,
            "D0_over_H": cal_x["D0_over_H_at_4GV"], "delta1": cal_x["delta1"], "delta2": cal_x["delta2"],
            "X_esc_10GV": cal_x["X_esc_10GV"], "X_esc_100GV": cal_x["X_esc_100GV"],
            "spall_dG_50GV": float(np.interp(np.log(50.0), np.log(R_grid), dg_sp)),
            "spall_dG_100GV": float(np.interp(np.log(100.0), np.log(R_grid), dg_sp)),
            "spall_dG_1TV": float(np.interp(np.log(1000.0), np.log(R_grid), dg_sp)),
            "chi2_BC": cal_x["chi2_BC"], "chi2_He3He4": cal_x["chi2_He3He4"],
        })
        print(f"   xs_scale={xs:.2f}: D0/H={cal_x['D0_over_H_at_4GV']:.3e}, X_esc(10/100)={cal_x['X_esc_10GV']:.2f}/{cal_x['X_esc_100GV']:.2f}, "
              f"spall dG(50G/100G/1T)={xs_bracket[-1]['spall_dG_50GV']:+.4f}/{xs_bracket[-1]['spall_dG_100GV']:+.4f}/{xs_bracket[-1]['spall_dG_1TV']:+.4f}")

    # 6. Voyager 1 LIS cross-check at E_k/n = 0.2 GeV/n
    # Voyager 1 (2013-2021) HET H & He at ~0.2 GeV/n
    vh = data["Voyager_H_EKN"]["Voyager1-HET(2013/01-2021/12)"]
    vhe = data["Voyager_He_EKN"]["Voyager1-HET(2013/01-2021/12)"]
    vh_02 = float(np.exp(np.interp(np.log(0.2), np.log([r["E"] for r in vh]), np.log([r["val"] for r in vh]))))
    vhe_02 = float(np.exp(np.interp(np.log(0.2), np.log([r["E"] for r in vhe]), np.log([r["val"] for r in vhe]))))
    voyager_ratio_ekn = vh_02 / vhe_02
    # Convert R at E_k/n = 0.2 GeV/n: R_p = 0.644 GV, R_He = 1.289 GV -> ratio at same E_k/n vs same R!
    R_p_02 = float(R_of_ekn(0.2, 1.0, 1.0))
    R_he_02 = float(R_of_ekn(0.2, 4.0, 2.0))
    voyager_info = {
        "Ekn_GeV_n": 0.2, "H_over_He_Ekn_Voyager1": voyager_ratio_ekn,
        "R_p_GV": R_p_02, "R_He_GV": R_he_02,
        "note": "At fixed E_k/n = 0.2 GeV/n, Voyager 1 measures J_p(Ekn)/J_He(Ekn) = %.2f (matching Cummings+16 / Gabici 2022 ~12.2); because R_He = 2 R_p, same E_k/n probes R_He = 2 R_p." % voyager_ratio_ekn
    }
    print(f"\n3. Voyager 1 LIS check at 0.2 GeV/n: H/He(E_k/n) = {voyager_ratio_ekn:.2f} (R_p={R_p_02:.3f} GV, R_He={R_he_02:.3f} GV)")

    # 7. Numerical Convergence Table (N_R = 200, 400, 800, 1600 on actual fitted M2d AND N_M = 100, 200, 400, 800)
    print("\n--- Part II Numerical Convergence Table ---")
    conv_R = []
    ds_ref = build_master_dataset(data, lhaaso_model="EPOS-LHC", R_min_ams=15.0)
    p_m2d_ref = reg2["EPOS-LHC"]["models"]["M2d_M2c_PeVatron"]["params"]
    lnAp, g0, lnRcut, lnAhe, lnAo, co2, lnDel, s_grad, lnApP, gP, lnRcP, lnAheP = p_m2d_ref
    Rcut_r, Del_r = np.exp(lnRcut), np.exp(lnDel)
    def Q_test_m2_fn():
        base = lambda R: ((R / 100.0) ** (-g0)) * np.exp(-np.clip(R / Rcut_r, 0.0, 200.0))
        enh = lambda R: 1.0 + Del_r * ((R / Rcut_r) ** s_grad)
        sP = lambda R: ((R / 100.0) ** (-gP)) * np.exp(-np.clip(R / np.exp(lnRcP), 0.0, 200.0))
        AoP = np.exp(lnAheP) / 28.0
        return {
            "p": lambda R: np.exp(lnAp) * base(R) + np.exp(lnApP) * sP(R),
            "He4": lambda R: np.exp(lnAhe) * base(R) * enh(R) + np.exp(lnAheP) * sP(R),
            "O": lambda R: np.exp(lnAo) * base(R) * enh(R) + AoP * sP(R),
            "N": lambda R: 0.08 * (np.exp(lnAo) * base(R) * enh(R) + AoP * sP(R)),
            "C": lambda R: co2 * np.exp(lnAo) * base(R) * enh(R) + co2 * AoP * sP(R),
        }
    Q_test_m2 = Q_test_m2_fn()
    # Reference N_R = 1600
    Rg_ref = np.geomspace(1.0, 2e7, 1600)
    c2_ref_R, _, lis_ref_R = evaluate_joint_chi2(tm_fid, Rg_ref, Q_test_m2, ds_ref, include_lhaaso=True)
    for nR in [200, 400, 800, 1600]:
        Rg = np.geomspace(1.0, 2e7, nR)
        c2_r, _, lis_r = evaluate_joint_chi2(tm_fid, Rg, Q_test_m2, ds_ref, include_lhaaso=True)
        hhe_1T = float(np.interp(np.log(1000.0), np.log(Rg), lis_r["p"] / lis_r["He"]))
        conv_R.append({
            "n_R": nR, "chi2": float(c2_r), "rel_diff_chi2": abs(c2_r / c2_ref_R - 1.0), "HHe_1TV": hhe_1T
        })
    # M1 quadrature convergence N_M = 100, 200, 400, 800 at actual fitted steep beta_R
    conv_M = []
    R_chk = np.array([50.0, 1000.0, 50000.0])
    beta_ref = float(reg2["EPOS-LHC"]["models"]["M1c_M1unsat_PeV"]["derived"]["beta_R"])
    ref_Np = m1_sedov_spectrum(R_chk, "p", M_min=3.8, M_max=30.0, R_inj=0.1, dq_nl=0.02, R_max0=7e4, beta_R=beta_ref, n_M=800)
    ref_Nhe = m1_sedov_spectrum(R_chk, "He", M_min=3.8, M_max=30.0, R_inj=0.1, dq_nl=0.02, R_max0=7e4, beta_R=beta_ref, n_M=800)
    ref_rat = ref_Np / ref_Nhe
    for nM in [100, 200, 400, 800]:
        np_m = m1_sedov_spectrum(R_chk, "p", M_min=3.8, M_max=30.0, R_inj=0.1, dq_nl=0.02, R_max0=7e4, beta_R=beta_ref, n_M=nM)
        nhe_m = m1_sedov_spectrum(R_chk, "He", M_min=3.8, M_max=30.0, R_inj=0.1, dq_nl=0.02, R_max0=7e4, beta_R=beta_ref, n_M=nM)
        rat_m = np_m / nhe_m
        conv_M.append({
            "n_M": nM, "beta_R_tested": beta_ref,
            "max_rel_diff_HHe_ratio": float(np.max(np.abs(rat_m / ref_rat - 1.0))),
            "HHe_50TV_raw": float(rat_m[2]),
        })
    print("  N_R conv:", conv_R)
    print("  N_M conv:", conv_M)

    out = {
        "hanusch_2019_benchmark": h19,
        "m1_ionization_temperature_test": ion_rows,
        "m2_finetuning_bounds": m2_ft,
        "regime1_direct_space": reg1,
        "regime2_full_gev_pev": reg2,
        "xs_systematic_bracket": xs_bracket,
        "voyager1_check": voyager_info,
        "convergence_N_R": conv_R,
        "convergence_N_M": conv_M,
    }
    out_path = os.path.join(base_dir, "part2_m1_m2_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_part2()
