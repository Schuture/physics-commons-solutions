#!/usr/bin/env python3
"""
Analytical Theory for PC-008983:
  Pillar 1: Exact 3D constant-|B| reversal identity, volume-fraction Markov bound,
            1D oblique exact WKB invariant Lambda = A0^2 * alpha0 (with two-state mean-phase
            feasibility constraint sqrt(1+D^2) <= 1/(1-2f)), and Parker-spiral modification.
  Pillar 2: Exact 2nd-order ponderomotive magnetosonic eigenmode projection for initially
            non-constant-|B| (linearly polarized) oblique seeds -> relaxation rate vs beta and theta.
  Pillar 3: Exact linear non-WKB EBM 2x2 ODE eigenmode solution (underdamped eps0 < 2, critical
            eps0 = 2, overdamped eps0 > 2 slow-mode asymptotics, and separate eps0 >> 2 freezing limit).
  Pillar 4: Heuristic 6x6 1D parallel circular-wave linearized MHD parametric decay & beat
            instability dispersion + cumulative e-folding estimate N_PDI(A0, eps0, beta0).
Outputs summary JSON/CSV files to data/ alongside this script.
"""
import json, math, os
import numpy as np
import pandas as pd
from scipy.special import j0
from scipy.optimize import brentq, minimize_scalar

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(SCRIPT_DIR, "data")
os.makedirs(OUT_DIR, exist_ok=True)
GAMMA = 5.0 / 3.0

# ------------------------------------------------------------------
# PILLAR 1: Constant-|B| geometry & WKB invariant Lambda = A0^2*alpha0
# ------------------------------------------------------------------
def _lam_sin(al):
    # Sinusoidal phase phi = phi_m cos(xi): <cos phi> = J0(phi_m) = 1/sqrt(1+D^2)
    # Reversal condition B_par(phi_m) = 0 <=> -cos(phi_m) = cot^2(theta)/sqrt(1+D^2) = J0(phi_m)/al^2
    pm = brentq(lambda p: -j0(p) / math.cos(p) - al * al, math.pi / 2 + 1e-12, 2.404825557695772)
    D2 = 1.0 / (j0(pm) ** 2) - 1.0
    A2 = D2 * (al * al / (1.0 + al * al))
    return A2 * al

def _lam_tri(al):
    # Triangle / piecewise-linear phase phi: <cos phi> = sin(phi_m)/phi_m = 1/sqrt(1+D^2)
    # Reversal condition: -cos(phi_m) = cot^2(theta)/sqrt(1+D^2) = (sin(phi_m)/phi_m)/al^2
    pm = brentq(lambda p: -(math.sin(p) / p) / math.cos(p) - al * al, math.pi / 2 + 1e-12, math.pi - 1e-12)
    D2 = (pm / math.sin(pm)) ** 2 - 1.0
    A2 = D2 * (al * al / (1.0 + al * al))
    return A2 * al

def _lam_two_state(al, f):
    # Two-state (maximally steepened switchback) of fixed filling fraction f in (0, 1/2):
    # Fraction (1-f) at phi = 0 (ambient), fraction f split equally at +/-phi_1 in [0, pi] (<sin phi> = 0).
    # Mean-phase identity: <cos phi> = (1-f) + f cos(phi_1) = 1/sqrt(1+D^2).
    # Mean-phase feasibility constraint (cos(phi_1) >= -1):
    #   sqrt(1+D^2) <= 1/(1 - 2*f)  <=>  Lambda <= Lambda_max^2st(al; f) = 4*f*(1-f)/(1-2*f)^2 * al^3/(1+al^2).
    # Zero-crossing (touching 90 deg) envelope B_par(phi_1) = 0:
    #   cos(phi_1) = -cot^2(theta)/sqrt(1+D^2) = -1/(al^2 * sqrt(1+D^2))
    #   => sqrt(1+D^2) = (1 + f/al^2)/(1-f)
    #   => Lambda_90^2st(al; f) = f * ((2-f)*al^2 + f) / (al * (1-f)^2).
    # Simultaneous feasibility and zero-crossing (Lambda_90^2st <= Lambda_max^2st) requires al >= sqrt(1 - 2*f).
    s1D2 = (1.0 + f / (al * al)) / (1.0 - f)
    if s1D2 > 1.0 / (1.0 - 2.0 * f) + 1e-15:
        return np.inf
    D2 = s1D2 * s1D2 - 1.0
    A2 = D2 * (al * al / (1.0 + al * al))
    return A2 * al

def _lam_two_state_max(al, f):
    # Exact upper Lambda ceiling from mean-phase constraint sqrt(1+D^2) <= 1/(1-2f):
    D2_max = 4.0 * f * (1.0 - f) / ((1.0 - 2.0 * f) ** 2)
    return D2_max * (al ** 3) / (1.0 + al * al)

def _verify_two_state_trajectory(f, al0, Lam):
    # Enforce mean-phase constraint sqrt(1+D^2) <= 1/(1-2f) along accessible radial WKB trajectory alpha in (0, al0].
    s_max = 1.0 / (1.0 - 2.0 * f)
    al_star = math.sqrt(1.0 - 2.0 * f)
    lam_crit = 2.0 * f / math.sqrt(1.0 - 2.0 * f)
    lam_max_al0 = _lam_two_state_max(al0, f)
    lam_90_al0 = _lam_two_state(al0, f) if al0 >= al_star else None

    def s_of_al(al):
        return math.sqrt(1.0 + Lam * (1.0 + al * al) / (al ** 3))

    def cphi1_of_al(al):
        return (1.0 / s_of_al(al) - (1.0 - f)) / f

    def Bpar_of_al(al):
        s = s_of_al(al)
        return (1.0 + al * al * s * cphi1_of_al(al)) / (1.0 + al * al)

    def theta_defl_of_al(al):
        Bpar = Bpar_of_al(al)
        Bmag = math.sqrt(1.0 + Lam / al)
        return math.degrees(math.acos(max(-1.0, min(1.0, Bpar / Bmag))))

    s_at_al0 = s_of_al(al0)
    s_at_alstar = s_of_al(al_star)
    cphi_at_alstar = cphi1_of_al(al_star)

    feasible_anywhere = (Lam <= lam_max_al0 + 1e-15)
    f_c = 0.5 * (3.0 - math.sqrt(5.0))
    if f <= f_c:
        lam_lo = lam_crit
    else:
        al_m = math.sqrt(f / (2.0 - f))
        lam_lo = _lam_two_state(min(al0, al_m), f) if al0 > al_star else float("inf")
    strict_rev_feasible = (al0 > al_star) and (Lam > lam_lo) and (Lam <= lam_max_al0)
    al_feas = None
    a_feas = None
    al_cross = None
    a_cross = None
    min_Bpar_feasible = None
    max_theta_feasible_deg = None

    if feasible_anywhere:
        # Find alpha_feas in (0, al0] where sqrt(1+D^2) = 1/(1-2f), i.e., Lam_max(al_feas) = Lam
        if abs(Lam - lam_max_al0) < 1e-14:
            al_feas = al0
        else:
            al_feas = float(brentq(lambda a: _lam_two_state_max(a, f) - Lam, 1e-9, al0))
        a_feas = al0 / al_feas
        # Optimize B_par/B0 and theta_defl over the entire feasible interval [al_feas, al0]
        # (handles both f <= f_c and the interior-minimum regime f > f_c, plus non-monotonic |B| effects)
        if al0 - al_feas < 1e-14:
            al_min_Bpar = al_feas
            min_Bpar_feasible = float(Bpar_of_al(al_feas))
            max_theta_feasible_deg = float(theta_defl_of_al(al_feas))
        else:
            res_bp = minimize_scalar(Bpar_of_al, bounds=(al_feas, al0), method="bounded", options={"xatol": 1e-12})
            cand_bp = [(Bpar_of_al(al_feas), al_feas), (Bpar_of_al(al0), al0), (float(res_bp.fun), float(res_bp.x))]
            min_Bpar_feasible, al_min_Bpar = min(cand_bp, key=lambda x: x[0])
            min_Bpar_feasible = float(min_Bpar_feasible)
            res_th = minimize_scalar(lambda a: -theta_defl_of_al(a), bounds=(al_feas, al0), method="bounded", options={"xatol": 1e-12})
            max_theta_feasible_deg = float(max(theta_defl_of_al(al_feas), theta_defl_of_al(al0), -float(res_th.fun)))
        if strict_rev_feasible:
            if Bpar_of_al(al0) < 0.0:
                al_cross = al0
            else:
                # Bracket strictly between al_min_Bpar (where B_par < 0) and al0 (where B_par >= 0)
                al_cross = float(brentq(Bpar_of_al, al_min_Bpar, al0))
            a_cross = al0 / al_cross

    return {
        "f": float(f),
        "alpha0": float(al0),
        "Lambda": float(Lam),
        "alpha_star": float(al_star),
        "Lambda_crit_touch90": float(lam_crit),
        "Lambda_90_at_alpha0": float(lam_90_al0) if lam_90_al0 is not None else None,
        "Lambda_max_at_alpha0": float(lam_max_al0),
        "mean_phase_bound_s_max": float(s_max),
        "sqrt_1pD2_at_alpha0": float(s_at_al0),
        "Bpar_over_B0_at_alpha0": float(Bpar_of_al(al0)),
        "sqrt_1pD2_at_alpha_star": float(s_at_alstar),
        "cos_phi1_at_alpha_star": float(cphi_at_alstar),
        "feasible_at_alpha_star": bool(s_at_alstar <= s_max + 1e-12),
        "feasible_anywhere_on_a_ge_1": bool(feasible_anywhere),
        "strict_reversal_feasible_on_a_ge_1": bool(strict_rev_feasible),
        "alpha_cross_90": al_cross,
        "a_cross_90": a_cross,
        "alpha_feas_min": al_feas,
        "a_feas_max": a_feas,
        "min_Bpar_over_B0_feasible": min_Bpar_feasible,
        "max_theta_defl_feasible_deg": max_theta_feasible_deg,
    }

def compute_pillar1():
    res_s = minimize_scalar(_lam_sin, bounds=(0.05, 50.0), method="bounded", options={"xatol": 1e-12})
    res_t = minimize_scalar(_lam_tri, bounds=(0.05, 50.0), method="bounded", options={"xatol": 1e-12})
    al_s, lam_s = float(res_s.x), float(res_s.fun)
    al_t, lam_t = float(res_t.x), float(res_t.fun)

    # Exact two-state (maximally steepened switchback) zero-crossing envelope and strict-reversal window
    # for fixed filling fraction f in [0.05, 0.30] (all <= f_c = (3 - sqrt(5))/2 ~= 0.381966):
    #   Zero-crossing envelope: Lambda_90(al; f) = f * ((2-f)*al^2 + f) / (al * (1-f)^2),
    #   Mean-phase ceiling:     Lambda_max(al; f) = 4*f*(1-f)/(1-2*f)^2 * al^3 / (1 + al^2).
    #   Feasibility of zero-crossing requires Lambda_90 <= Lambda_max <=> al >= sqrt(1-2*f) = alpha_star.
    #   For 0 < f <= f_c, dLambda_90/dal > 0 on [alpha_star, inf), so the minimum of the feasible zero-crossing
    #   envelope is Lambda_crit = 2*f/sqrt(1-2*f) at alpha_star = sqrt(1-2*f), where cos(phi_1) = -1 and B_par = 0
    #   (touching 90 deg only; no Lambda > Lambda_crit is feasible at alpha = alpha_star).
    #   Enforcing sqrt(1+D^2) <= 1/(1-2f) along alpha(a) = alpha0/a in (0, alpha0], feasible strict reversal
    #   (B_par < 0 and sqrt(1+D^2) <= 1/(1-2f)) occurs at some a >= 1 iff:
    #     alpha0 > sqrt(1-2*f)  AND  2*f/sqrt(1-2*f) < Lambda <= Lambda_max(alpha0; f).
    two_state = {}
    for f in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]:
        al_min = math.sqrt(max(1.0 - 2.0 * f, 1e-15))
        # Verify numerical minimum on [al_min, 50] matches exact closed form
        res_2 = minimize_scalar(lambda a: _lam_two_state(a, f), bounds=(al_min, 50.0), method="bounded", options={"xatol": 1e-12})
        lam_bnd = _lam_two_state(al_min, f)
        if lam_bnd <= res_2.fun:
            al_star, lam_star = al_min, lam_bnd
        else:
            al_star, lam_star = float(res_2.x), float(res_2.fun)
        lam_exact = 2.0 * f / math.sqrt(1.0 - 2.0 * f)
        assert abs(lam_star - lam_exact) < 1e-12, f"Mismatch for f={f}: {lam_star} vs {lam_exact}"
        assert abs(_lam_two_state_max(al_min, f) - lam_exact) < 1e-12
        two_state[f"f={f:.2f}"] = {
            "Lambda_crit_touch90": float(lam_star),
            "Lambda_crit_exact": float(lam_exact),
            "alpha_star": float(al_star),
            "theta_star_deg": float(math.degrees(math.atan(al_star))),
            "A_star": float(math.sqrt(lam_star / al_star)),
            "mean_phase_s_max": float(1.0 / (1.0 - 2.0 * f)),
            "Lambda_max_coeff_D2max": float(4.0 * f * (1.0 - f) / ((1.0 - 2.0 * f) ** 2)),
            "strict_reversal_iff_fixed_f": "alpha0 > alpha_star and Lambda_crit_touch90 < Lambda <= Lambda_max(alpha0; f)"
        }

    # Worked trajectory examples enforcing sqrt(1+D^2) <= 1/(1-2f), including f > f_c interior-minimum check:
    ex_f025_Lam075 = _verify_two_state_trajectory(0.25, 1.0, 0.75)
    ex_f025_Lam200 = _verify_two_state_trajectory(0.25, 1.0, 2.00)
    ex_f025_alstar = _verify_two_state_trajectory(0.25, math.sqrt(0.5), 0.75)
    ex_f045_int    = _verify_two_state_trajectory(0.45, 1.0, 2.60)
    assert not ex_f025_Lam075["feasible_at_alpha_star"]
    assert ex_f025_Lam075["strict_reversal_feasible_on_a_ge_1"]
    assert not ex_f025_Lam200["feasible_anywhere_on_a_ge_1"]
    assert not ex_f025_alstar["feasible_anywhere_on_a_ge_1"]
    assert ex_f045_int["strict_reversal_feasible_on_a_ge_1"] and ex_f045_int["min_Bpar_over_B0_feasible"] < 0.0

    # Parker spiral evolution of A(a) and theta(a):
    # B0(a) = B00 * (cos(psi0) a^-2, sin(psi0) a^-1, 0), |B0(a)|/B00 = a^-2 * sqrt(cos^2 psi0 + a^2 sin^2 psi0)
    # WKB wave action conservation (Hollweg 1974 / Mallet+21 / Squire+22) for super-Alfvenic radial flow U = const:
    #   In radial flow, E_w / omega_A * Vol = const => since k_par(a) = k.b0_hat and v_A(a) = |B0(a)|/sqrt(rho0(a)) ~ a^-1 sqrt(cos^2+a^2 sin^2):
    #   Actually in our EBM equations with radial U = const and Parker spiral B0:
    #   Wavevector k(a) = (1, alpha0/a, 0) (choosing k_y in the Parker spiral plane, OR out-of-plane k_z = alpha0/a).
    #   For out-of-plane / in-plane obliquity:
    #     cos(theta(a)) = (k(a) . B0(a)) / (|k(a)| |B0(a)|)
    #     In-plane (k_y = alpha0/a): k.B0 / B00 = (cos(psi0) + alpha0*sin(psi0)) * a^-2  (EXACTLY proportional to a^-2!)
    #     Wait: check! k_x B_0x + (k_y/a) B_0y = 1*(cos psi0 a^-2) + (alpha0/a)*(sin psi0 a^-1) = (cos psi0 + alpha0 sin psi0)*a^-2!
    #     Meanwhile |k(a)| = sqrt(1 + alpha0^2/a^2) -> 1, and |B0(a)| = a^-2 sqrt(cos^2 psi0 + a^2 sin^2 psi0) -> a^-1 sin(psi0)!
    #     Therefore cos(theta(a)) -> (cos psi0 + alpha0 sin psi0) / (a * sin psi0) -> 0 as a -> inf,
    #     i.e., theta(a) -> 90 deg (PERPENDICULAR!) instead of pancaking to 0 deg!!
    parker_rows = []
    for psi_deg in [0.0, 10.0, 20.0, 30.0]:
        psi = math.radians(psi_deg)
        cpsi, spsi = math.cos(psi), math.sin(psi)
        for al0 in [2.0, 4.0, 8.0]:
            a_grid = np.linspace(1.0, 20.0, 400)
            k_dot_b = (cpsi + al0 * spsi) * a_grid**(-2)
            kmag = np.sqrt(1.0 + (al0 / a_grid)**2)
            Bmag = a_grid**(-2) * np.sqrt(cpsi**2 + (a_grid * spsi)**2)
            cth = np.clip(k_dot_b / (kmag * Bmag), -1.0, 1.0)
            sth = np.sqrt(1.0 - cth**2)
            th_deg = np.degrees(np.arccos(cth))
            # WKB A(a)/A0 for U >> vA: wave action |dB|^2 / (rho0^(1/2) * |B0| * ...) -> wait:
            # In EBM with U=const: |dB| ~ a^-3/2 * (Bmag / Bmag(1))^(1/2)? No: in EBM,
            # d_t(dB_z) = B0.grad(u_z) - (a_dot/a) dB_z => d_t(a dB_z) = a (B0.grad) u_z, and
            # d_t(u_z) = (1/rho0)(B0.grad) dB_z - (a_dot/a) u_z => d_t(a u_z) = a (a^2/rho00)(B0.grad) dB_z.
            # So for z-polarized Alfven wave in Parker spiral: u_z ~ b_z ~ a^-1/2 (EXACTLY!), so dB_z ~ a^-3/2,
            # hence A(a)/A0 = (dB_z / |B0(a)|) / (dB_z0 / B00) = a^(1/2) / sqrt(cpsi^2 + a^2 spsi^2)!
            A_ratio = np.sqrt(a_grid) / np.sqrt(cpsi**2 + (a_grid * spsi)**2)
            # Effective A(a)*sin(theta(a)) / A0
            Asin = A_ratio * sth
            im = int(np.argmax(Asin))
            parker_rows.append({
                "psi0_deg": psi_deg, "alpha0": al0,
                "a_at_max_Asin": float(a_grid[im]),
                "max_Asin_over_A0": float(Asin[im]),
                "theta_at_a16_deg": float(th_deg[np.argmin(np.abs(a_grid - 16.0))]),
                "A_ratio_at_a16": float(A_ratio[np.argmin(np.abs(a_grid - 16.0))])
            })

    # Exact Trans-Alfvenic Stratified Wind Theorem (verified algebraically):
    # Steady flux tube S(r), mass flux rho*U*S = const, magnetic flux B0*S = const,
    # WKB wave-action flux (dB^2/mu0)*(U+vA)^2*S/vA = const, constant lab frequency omega = k_par*(U+vA),
    # transverse stretching k_perp ~ S^(-1/2):
    #   A^2(r) ~ S / (vA * (1 + M_A)^2),   alpha(r) = k_perp/k_par ~ vA*(1 + M_A) / S^(1/2)
    #   => Lambda(r) = A^2(r) * alpha(r) = Lambda(r0) * sqrt(S(r)/S(r0)) * (1+M_A0)/(1+M_A(r))
    #                                    = Lambda(r0) * [M_A(r)/(1+M_A(r))] * [(1+M_A0)/M_A0] * sqrt(U0/U(r))
    trans_alfvenic = []
    for MA0, U_ratio in [(0.02, 0.04), (0.05, 0.10), (0.10, 0.20), (0.30, 0.40), (1.0, 0.70), (3.0, 0.95)]:
        boost_asymp = ((1.0 + MA0) / MA0) * math.sqrt(U_ratio)
        trans_alfvenic.append({
            "MA0": MA0, "U0_over_Uinf": U_ratio,
            "Lambda_inf_over_Lambda0": float(boost_asymp),
            "req_alpha0_at_A0_0.1_for_Lam1.2": float(1.2 / (0.01 * boost_asymp)),
            "req_alpha0_at_A0_0.2_for_Lam1.2": float(1.2 / (0.04 * boost_asymp)),
        })

    return {
        "sinusoidal_arc": {
            "Lambda_crit": lam_s,
            "alpha_star": al_s,
            "theta_star_deg": float(math.degrees(math.atan(al_s))),
            "A_star": float(math.sqrt(lam_s / al_s)),
            "iff_condition": "alpha0 >= alpha_star"
        },
        "triangle_arc": {
            "Lambda_crit": lam_t,
            "alpha_star": al_t,
            "theta_star_deg": float(math.degrees(math.atan(al_t))),
            "A_star": float(math.sqrt(lam_t / al_t)),
            "iff_condition": "alpha0 >= alpha_star"
        },
        "two_state_steepened": two_state,
        "two_state_worked_examples": {
            "f0.25_alpha0_1_Lambda_0.75": ex_f025_Lam075,
            "f0.25_alpha0_1_Lambda_2.00_infeasible": ex_f025_Lam200,
            "f0.25_alpha0_alstar_Lambda_0.75_infeasible": ex_f025_alstar,
        },
        "parker_spiral": parker_rows,
        "trans_alfvenic": trans_alfvenic
    }

# ------------------------------------------------------------------
# PILLAR 3: Exact linear EBM 2x2 eigenmodes & overdamped asymptotics
# ------------------------------------------------------------------
def compute_pillar3():
    rows = []
    for eps0 in [1.0, 2.0, 3.0, 5.0, 10.0]:
        if eps0 < 2.0:
            regime = "underdamped"
            lam_slow_re = -0.5
            lam_fast_re = -0.5
            omega_ln_a = math.sqrt(1.0 / (eps0 * eps0) - 0.25)
            r_plus = None
            sr_asymp = None
        elif abs(eps0 - 2.0) < 1e-12:
            regime = "critical_jordan"
            lam_slow_re = -0.5
            lam_fast_re = -0.5
            omega_ln_a = 0.0
            r_plus = 1.0
            sr_asymp = 0.0
        else:
            regime = "overdamped"
            disc = math.sqrt(0.25 - 1.0 / (eps0 * eps0))
            lam_slow_re = -0.5 + disc
            lam_fast_re = -0.5 - disc
            omega_ln_a = 0.0
            r_plus = eps0 * abs(lam_slow_re)
            sr_asymp = (r_plus * r_plus - 1.0) / (r_plus * r_plus + 1.0)
            assert abs(sr_asymp - (-math.sqrt(1.0 - 4.0 / (eps0 * eps0)))) < 1e-12
        rows.append({
            "eps0": float(eps0),
            "regime": regime,
            "lambda_slow_real": float(lam_slow_re),
            "lambda_fast_real": float(lam_fast_re),
            "omega_ln_a": float(omega_ln_a),
            "slow_mode_u_over_b_ratio_r_plus": r_plus,
            "sigma_c_a_to_inf": 0.0 if eps0 >= 2.0 else None,
            "sigma_r_a_to_inf": sr_asymp,
            "dB_over_B0_slow_exponent": float(1.0 + lam_slow_re),
        })
    return rows

# ------------------------------------------------------------------
# PILLAR 2: Magnetosonic eigenmode projection for non-constant-|B| seeds
# ------------------------------------------------------------------
def compute_pillar2():
    rows = []
    for th_deg in [20.0, 35.0, 45.0, 60.0, 70.0, 80.0]:
        th = math.radians(th_deg)
        c, s = math.cos(th), math.sin(th)
        for beta in [0.05, 0.10, 0.20, 0.25, 0.50, 0.80, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0]:
            s2 = 0.5 * GAMMA * beta
            M = np.array([[0, 1, 0, 0], [s2, 0, 0, -s], [0, 0, 0, -c], [0, -s, -c, 0]], dtype=float)
            evals, evecs = np.linalg.eig(M)
            order = np.argsort(evals.real)
            evals = evals[order].real
            evecs = evecs[:, order].real
            V0 = np.array([0.0, 0.0, 1.0 / s, -1.0 / s])
            coeffs = np.linalg.solve(evecs, V0)
            W = np.diag([s2, 1.0, 1.0, 1.0])
            E_tot = float(0.5 * V0 @ W @ V0)
            E_frac = [float(0.5 * (coeffs[i]**2) * (evecs[:, i] @ W @ evecs[:, i]) / E_tot) for i in range(4)]
            dB2_frac = [float(-s * coeffs[i] * evecs[3, i]) for i in range(4)]
            # Weighted mean separation speed of dB^2 excess from Alfven core v_A cos(th):
            # Effective trapped relaxation time tau_relax_eff / (L_pkt / v_A) = sum(|dB2_i| / |lam_i - c|) / sum(|dB2_i|)
            seps = [abs(evals[i] - c) for i in range(4)]
            tau_eff = sum(abs(dB2_frac[i]) / seps[i] for i in range(4)) / sum(abs(dB2_frac[i]) for i in range(4))
            rows.append({
                "theta_deg": th_deg, "alpha": math.tan(th), "beta": beta,
                "cs": float(evals[2]), "vAcos": c, "cf": float(evals[3]),
                "sep_s": float(seps[2]), "sep_f": float(seps[3]),
                "dB2_minus_f": dB2_frac[0], "dB2_minus_s": dB2_frac[1],
                "dB2_plus_s": dB2_frac[2], "dB2_plus_f": dB2_frac[3],
                "E_plus_s": E_frac[2], "E_plus_f": E_frac[3],
                "tau_relax_norm": float(tau_eff),
                "tau_relax_asymp_highbeta": float(GAMMA * beta / (c * s * s))
            })
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT_DIR}/analytic_pillar2_relaxation.csv", index=False)
    return rows

# ------------------------------------------------------------------
# PILLAR 4: Heuristic 1D parallel circular-wave 6x6 PDI/Beat estimate
# ------------------------------------------------------------------
def pdi_gamma_max(A, beta):
    s2 = 0.5 * GAMMA * beta
    if A < 1e-4:
        return 0.0, 1.0
    # Dense scan around resonant band k in [0.5, 4.5]
    k_grid = np.concatenate([np.linspace(0.5, 0.99, 25), np.linspace(1.01, 3.5, 80), np.linspace(3.6, 6.0, 25)])
    gmax, kb = 0.0, 1.0
    for k in k_grid:
        ik = 1j * k
        L = np.array([
            [ ik,       -ik,        0,    0,    0,    0],
            [-ik*s2,     ik,        0,    0, -ik*A,   0],
            [  0,         0,       ik,   -1,   ik,   -1],
            [ -A,         A,        1,   ik,    1,   ik],
            [  0,     -ik*A,       ik,   -1,   ik,   -1],
            [  0,        -A,        1,   ik,    1,   ik],
        ], dtype=complex)
        g = float(np.max(np.linalg.eigvals(L).real))
        if g > gmax:
            gmax, kb = g, float(k)
    return gmax, kb

def compute_pillar4():
    # Compute cumulative PDI/Beat e-folding integral I(beta0) = int_1^{a_*} (gamma(A0*sqrt(a), beta(a))/omega_A) da/a
    # for benchmark seed A0 = 0.50, alpha0 = 8.0, reversal onset a_* ~ 4.0 (where A(a_*) = 1.0)
    # Note: N_PDI(eps0, beta0) = I(beta0) / eps0!
    # Also compute oblique suppression factor (for parallel PDI vs oblique propagation, k_par = k0 cos th,
    # Wait: in our 1.5D oblique EBM, omega_A = k_x v_A(a) = const/a, so omega_A dt = da / (eps0 * a) identically!)
    rows = []
    A0 = 0.50
    a_star = 4.0 # where WKB A(a) = A0*sqrt(a) = 1.0 (onset of large-amplitude reversal)
    a_grid = np.linspace(1.0, a_star, 40)
    for cb_mode in [0, 1]:
        for beta0 in [0.05, 0.10, 0.25, 0.50, 1.0, 1.5, 2.5, 5.0]:
            g_vals = []
            for a in a_grid:
                Aa = A0 * math.sqrt(a)
                ba = beta0 if cb_mode == 1 else beta0 * (a**(4.0 - 2.0 * GAMMA))
                g, _ = pdi_gamma_max(Aa, ba)
                g_vals.append(g / a)
            I_val = float(np.trapezoid(g_vals, a_grid) if hasattr(np, "trapezoid") else np.trapz(g_vals, a_grid))
            # Predicted critical eps0 for N_PDI = ln(A0 / noise) ~ ln(0.5 / 5e-4) = 6.91 (or 5.0 for nonlinear onset)
            eps_crit_N7 = I_val / 6.91
            eps_crit_N5 = I_val / 5.0
            rows.append({
                "const_beta": cb_mode, "beta0": beta0, "A0": A0, "a_star": a_star,
                "I_PDI_integral": I_val,
                "eps_crit_N5": eps_crit_N5,
                "eps_crit_N7": eps_crit_N7
            })
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT_DIR}/analytic_pillar4_pdi.csv", index=False)

    # Diagnostic comparison of continuous-k vs discrete k_pkt=4 box modes (k/k0 = m/4) on a in [1, 4]
    # for the adiabatic benchmark (A0=0.50), documenting why beta0=1.0 has zero discrete parallel beat growth on [1, 4]:
    disc_check = []
    for beta0 in [0.05, 0.10, 0.25, 0.50, 1.0, 2.5]:
        g_disc_vals = []
        g_cont_max = 0.0
        k_cont_at_max = 1.0
        g_disc_max = 0.0
        for a in a_grid:
            Aa = A0 * math.sqrt(a)
            ba = beta0 * (a ** (4.0 - 2.0 * GAMMA))
            gc, kc = pdi_gamma_max(Aa, ba)
            if gc > g_cont_max:
                g_cont_max, k_cont_at_max = gc, kc
            s2 = 0.5 * GAMMA * ba
            gd = 0.0
            for m in range(1, 25):
                k = m / 4.0
                ik = 1j * k
                L = np.array([
                    [ ik,       -ik,        0,    0,    0,    0],
                    [-ik*s2,     ik,        0,    0, -ik*Aa,  0],
                    [  0,         0,       ik,   -1,   ik,   -1],
                    [-Aa,        Aa,        1,   ik,    1,   ik],
                    [  0,     -ik*Aa,      ik,   -1,   ik,   -1],
                    [  0,       -Aa,        1,   ik,    1,   ik],
                ], dtype=complex)
                g_m = float(np.max(np.linalg.eigvals(L).real))
                if g_m > gd:
                    gd = g_m
            if gd > g_disc_max:
                g_disc_max = gd
            g_disc_vals.append(gd / a)
        I_disc = float(np.trapezoid(g_disc_vals, a_grid) if hasattr(np, "trapezoid") else np.trapz(g_disc_vals, a_grid))
        disc_check.append({
            "beta0": beta0,
            "max_gamma_cont_over_wA": float(g_cont_max),
            "k_over_k0_at_cont_max": float(k_cont_at_max),
            "max_gamma_kp4_discrete_over_wA": float(g_disc_max),
            "I_PDI_kp4_discrete": I_disc,
            "eps_crit_N5_kp4_discrete": I_disc / 5.0
        })
    b1 = [r for r in disc_check if abs(r["beta0"] - 1.0) < 1e-12][0]
    assert b1["max_gamma_kp4_discrete_over_wA"] < 1e-12, f"Expected zero discrete kp=4 growth at beta0=1.0 on [1,4], got {b1}"
    return rows, disc_check

if __name__ == "__main__":
    p1 = compute_pillar1()
    p2 = compute_pillar2()
    p3 = compute_pillar3()
    p4, p4_disc = compute_pillar4()
    with open(f"{OUT_DIR}/analytic_summary.json", "w") as f:
        json.dump({"pillar1": p1, "pillar3": p3, "pillar4": p4, "pillar4_discrete_kp4_check": p4_disc}, f, indent=2)
    print("Pillar 1 summary:")
    print("  Sinusoidal arc Lambda_crit =", round(p1["sinusoidal_arc"]["Lambda_crit"], 4), "at alpha* =", round(p1["sinusoidal_arc"]["alpha_star"], 3))
    print("  Triangle arc   Lambda_crit =", round(p1["triangle_arc"]["Lambda_crit"], 4), "at alpha* =", round(p1["triangle_arc"]["alpha_star"], 3))
    print("  Two-state steepened (touching-90 envelope min):", {k: round(v["Lambda_crit_touch90"], 3) for k, v in p1["two_state_steepened"].items()})
    ex = p1["two_state_worked_examples"]["f0.25_alpha0_1_Lambda_0.75"]
    print(f"  Worked example (f=1/4, alpha0=1, Lambda=3/4): s(alpha*)={ex['sqrt_1pD2_at_alpha_star']:.4f}>2 (infeasible at alpha*); "
          f"feasible strict reversal on a in ({ex['a_cross_90']:.4f}, {ex['a_feas_max']:.4f}], max theta={ex['max_theta_defl_feasible_deg']:.2f} deg")
    print("Pillar 3 overdamped linear EBM asymptotics:")
    for r in p3:
        if r["regime"] == "overdamped":
            print(f"  eps0={r['eps0']:4.1f}: lam+={r['lambda_slow_real']:.4f}, lam-={r['lambda_fast_real']:.4f}, r+={r['slow_mode_u_over_b_ratio_r_plus']:.4f}, sr_inf={r['sigma_r_a_to_inf']:.4f}")
    print("Pillar 4 heuristic parallel-CP PDI estimate (adiabatic, A0=0.5, a*=4):")
    for r in p4:
        if r["const_beta"] == 0:
            print(f"  beta0={r['beta0']:4.2f}: I_PDI={r['I_PDI_integral']:.4f}, eps_crit(N=5)={r['eps_crit_N5']:.4f}, eps_crit(N=7)={r['eps_crit_N7']:.4f}")
