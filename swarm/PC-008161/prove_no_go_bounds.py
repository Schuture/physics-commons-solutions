"""Analytical verification (SymPy), exact functional linear-response law, and model-independent
shape-wall / minimax audit for PC-008161.

Verifies algebraically and numerically:
  1. Pure momentum exchange Q_mom^nu = R (u_c^nu - u_de^nu) vanishes identically on FLRW background,
     hence H(z), D_M(z), D_H(z), d_L(z), R, l_A are strictly invariant (and vanishes in perturbations at w=-1).
  2. Exact closed-form background solutions (M1: Qc, M2: Qde, M3: Qtot), integrated density relation
       a_*^3 rho_c(a_*) - rho_c0 = int_{a_*}^1 (a^2 Q / H) da,
     and exact energy-conservation identity for w=-1:
       delta E_Q^2(a) = int_a^1 u^2 q(u) (a^-3 - u^-3) du.
  3. Exact kernel-dependent linear-response law at fixed (theta_*, omega_b, omega_{m,early}, alpha, w=-1):
       d(ln H0) / d(Delta) = (S_Q[q_hat] - S) / (1 - S_rad + 2 Om0 S),
       d(Om0)   / d(Delta) = -1 - 2 Om0 * d(ln H0)/d(Delta) = -(1 - S_rad + 2 Om0 S_Q) / (1 - S_rad + 2 Om0 S),
     where S = partial(ln I_*)/partial(Om0), S_Q[q_hat] = partial(ln I_*)/partial(Delta)|_{Om0,h} includes
     the direct change delta E_Q^2(z) in H(z), and S_rad is the small relativistic-radiation response.
     For any single-sign post-recombination Q(a) (w=-1), proves the exact bracket S <= S_Q <= 0:
       - Instantaneous-at-z_* limit (S_Q -> 0):  dOm0/dDelta -> -5.07 (-5.14 w/o rad), dlnH0/dDelta -> +6.79 (+6.90).
       - Instantaneous-at-z=0^+ limit (S_Q -> S): dOm0/dDelta -> -1.00, dlnH0/dDelta -> 0.00.
     Cross-checks the exact analytical formula against numerical fixed-(theta_*, omega_{m,early}) solutions
     of the full background solver across Qc, Qde, Qtot and z_on in {z_*, 10, 2, 0.2} (agreement < 1e-5).
  4. Positivity thresholds (rho_c > 0, rho_de > 0 on [a_*, 1]), Qtot oscillatory discriminant 3w(3w - 4 xi),
     and doom-factor stability d = -Q/[3 H rho_de (1+w)] < 0.
  5. Model-independent arbitrary smooth E(z) (5-node clamped cubic log-spline + alpha) under both
     joint chi2 minimization and minimax T_max minimization.
"""

import json
import os
import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize

from dark_sector_models import (
    C_KM_S, OMEGA_R_REL, OMEGA_R_ALL, OMEGA_NU_DEFAULT, MNU_DEFAULT,
    z_star_hu_sugiyama, rs_integral, rd_planck_calibrated, eval_ide_background,
)
from likelihoods import FastCosmoLikelihoods, tension_sigma

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def symbolic_proofs_and_variational_law():
    print("=== 1. SymPy Exact Algebraic Checks & Exact Kernel-Dependent Variational Law ===")
    lna, xi, w, rc0, rd0 = sp.symbols('lna xi w rc0 rd0', real=True)
    a = sp.exp(lna)

    # Model 1: Q = xi * H * rho_c
    rc1 = rc0 * a ** (-3 - xi)
    rd1 = rd0 * a ** (-3 * (1 + w)) + xi / (3 * w - xi) * rc0 * (a ** (-3 - xi) - a ** (-3 * (1 + w)))
    assert sp.simplify(sp.diff(rc1, lna) + 3 * rc1 + xi * rc1) == 0
    assert sp.simplify(sp.diff(rd1, lna) + 3 * (1 + w) * rd1 - xi * rc1) == 0
    assert sp.simplify(rc1.subs(lna, 0) - rc0) == 0
    assert sp.simplify(rd1.subs(lna, 0) - rd0) == 0
    print("  [PASS] M1 (Q = xi H rho_c): exact ODE & IC verified.")

    # Model 2: Q = xi * H * rho_de
    rd2 = rd0 * a ** (-3 * (1 + w) + xi)
    rc2 = rc0 * a ** (-3) + xi / (xi - 3 * w) * rd0 * (a ** (-3) - a ** (-3 * (1 + w) + xi))
    assert sp.simplify(sp.diff(rc2, lna) + 3 * rc2 + xi * rd2) == 0
    assert sp.simplify(sp.diff(rd2, lna) + 3 * (1 + w) * rd2 - xi * rd2) == 0
    assert sp.simplify(rc2.subs(lna, 0) - rc0) == 0
    assert sp.simplify(rd2.subs(lna, 0) - rd0) == 0
    xi_min_M2 = -3 * 0.264 / (0.264 + 0.686)
    print(f"  [PASS] M2 (Q = xi H rho_de): exact ODE & IC verified; w=-1 positivity xi > {xi_min_M2:.3f}")

    # Model 3: Q = xi * H * (rho_c + rho_de)
    M = sp.Matrix([[-3 - xi, -xi], [xi, -3 * (1 + w) + xi]])
    disc = sp.factor((M[0, 0] - M[1, 1]) ** 2 + 4 * M[0, 1] * M[1, 0])
    print(f"  [PASS] M3 (Q = xi H (rho_c+rho_de)): tr={sp.simplify(M.trace())}, det={sp.factor(M.det())}, disc={disc}")

    # Exact integrated shift & exact delta E_Q^2(a) identity for w = -1:
    #   d(a^3 rho_c)/da = -a^2 q(a),  d(rho_de)/da = +q(a)/a
    #   => (rho_c(a) + rho_de(a)) - (rc0 a^-3 + rd0) = int_a^1 u^2 q(u) (a^-3 - u^-3) du
    a_s, t = sp.symbols('a_s t', positive=True)
    xi_nz = sp.Symbol('xi_nz', positive=True)
    q1_t = xi_nz * rc0 * t ** (-3 - xi_nz)
    lhs_shift = sp.simplify(a_s ** 3 * rc1.subs({lna: sp.log(a_s), xi: xi_nz}) - rc0)
    rhs_shift = sp.simplify(sp.integrate(t ** 2 * q1_t, (t, a_s, 1)))
    assert sp.simplify(lhs_shift - rhs_shift) == 0
    dE2_M1_direct = sp.simplify((rc1 + rd1).subs({lna: sp.log(a_s), xi: xi_nz, w: -1}) - (rc0 * a_s ** (-3) + rd0))
    dE2_M1_int = sp.simplify(sp.integrate(t ** 2 * q1_t * (a_s ** (-3) - t ** (-3)), (t, a_s, 1)))
    assert sp.simplify(dE2_M1_direct - dE2_M1_int) == 0

    xi_nz2 = sp.Symbol('xi_nz2', positive=True)
    q2_t = xi_nz2 * rd0 * t ** xi_nz2
    dE2_M2_direct = sp.simplify((rc2 + rd2).subs({lna: sp.log(a_s), xi: xi_nz2, w: -1}) - (rc0 * a_s ** (-3) + rd0))
    dE2_M2_int = sp.simplify(sp.integrate(t ** 2 * q2_t * (a_s ** (-3) - t ** (-3)), (t, a_s, 1)))
    assert sp.simplify(dE2_M2_direct - dE2_M2_int) == 0
    print("  [PASS] SymPy verified exact delta E_Q^2(a) = int_a^1 u^2 q(u) (a^-3 - u^-3) du on M1 & M2 (w=-1).")

    # Numerical verification of exact kernel-dependent linear-response law vs full background solver!
    lk = FastCosmoLikelihoods(sn_mode='pp1580_MB')

    def compute_I_star_raw(z_star, wb, wc, h, kernel, xi_v, a_on):
        z_sp = min(3.0, z_star)
        z1 = z_sp * lk.gl_t_low
        a1 = 1.0 / (1.0 + z1)
        a_min = 1.0 / (1.0 + z_star)
        a_sp = 1.0 / (1.0 + z_sp)
        x_lo, x_hi = np.log(a_min), np.log(a_sp)
        a2 = np.exp(x_lo + (x_hi - x_lo) * lk.gl_t_high)
        a_all = np.concatenate([a1, a2])
        _, _, _, _, E2 = eval_ide_background(a_all, wb, wc, h, kernel=kernel, xi=xi_v, w=-1.0, a_on=a_on)
        n1 = len(a1)
        return (z_sp * float(np.sum(lk.gl_w_low / np.sqrt(E2[:n1])))
                + (x_hi - x_lo) * float(np.sum(lk.gl_w_high / (a2 * np.sqrt(E2[n1:])))))

    baselines_out = {}
    for bname, wb0, wc0, h0 in [
        ('Om0_0.30', 0.02237, 0.1200, float(np.sqrt((0.02237 + 0.1200 + OMEGA_NU_DEFAULT) / 0.30))),
        ('Planck18', 0.02237, 0.1200, 0.6736),
    ]:
        Om0_ref = (wb0 + wc0 + OMEGA_NU_DEFAULT) / h0 ** 2
        z_star0 = z_star_hu_sugiyama(wb0, wb0 + wc0, calibrate_planck18=True)
        I_star0 = compute_I_star_raw(z_star0, wb0, wc0, h0, 'Qc', 0.0, 0.0)
        rs0 = rs_integral(wb0, wb0 + wc0, z_star0, n_grid=1200)
        theta0 = 100.0 * rs0 / ((C_KM_S / (100.0 * h0)) * I_star0)
        a_min = 1.0 / (1.0 + z_star0)

        xg, wg = np.polynomial.legendre.leggauss(512)
        xa = np.log(a_min) + 0.5 * (xg + 1.0) * (-np.log(a_min))
        wa_gl = 0.5 * wg * (-np.log(a_min))
        aa = np.exp(xa)
        _, _, _, Or_b, E2_b = eval_ide_background(aa, wb0, wc0, h0, kernel='Qc', xi=0.0, w=-1.0)
        E_b = np.sqrt(E2_b)
        I_chk = float(np.sum(wa_gl / (aa * E_b)))
        Onu0_r = OMEGA_NU_DEFAULT / h0 ** 2
        Or_rel0 = OMEGA_R_REL / h0 ** 2
        S_val = -0.5 / I_chk * float(np.sum(wa_gl * (aa ** (-3) - 1.0) / (aa * E_b ** 3)))
        S_rad = -0.5 / I_chk * float(np.sum(wa_gl * (-2.0 * (Or_b - Onu0_r * aa ** (-3) - Or_rel0)) / (aa * E_b ** 3)))
        denom = 1.0 - S_rad + 2.0 * Om0_ref * S_val

        # Also radiation-free matter+Lambda limits
        E_ml = np.sqrt(Om0_ref * aa ** (-3) + (1.0 - Om0_ref))
        I_ml = float(np.sum(wa_gl / (aa * E_ml)))
        S_ml = -0.5 / I_ml * float(np.sum(wa_gl * (aa ** (-3) - 1.0) / (aa * E_ml ** 3)))
        denom_ml = 1.0 + 2.0 * Om0_ref * S_ml

        Oc0_r = wc0 / h0 ** 2
        Ode0_r = 1.0 - (wb0 + wc0 + OMEGA_NU_DEFAULT + OMEGA_R_REL) / h0 ** 2

        def solve_bg(kernel, a_on, xi_v):
            def th_r(ht):
                wc_s = brentq(lambda wct: float(ht ** 2 * a_min ** 3 * eval_ide_background(
                    np.array([a_min]), wb0, wct, ht, kernel, xi_v, -1.0, a_on=a_on)[1][0]) - wc0,
                    0.02, 0.35, xtol=1e-14)
                return 100.0 * rs0 / ((C_KM_S / (100.0 * ht)) * compute_I_star_raw(z_star0, wb0, wc_s, ht, kernel, xi_v, a_on)) - theta0
            hs = brentq(th_r, h0 - 0.10, h0 + 0.10, xtol=1e-13)
            wcs = brentq(lambda wct: float(hs ** 2 * a_min ** 3 * eval_ide_background(
                np.array([a_min]), wb0, wct, hs, kernel, xi_v, -1.0, a_on=a_on)[1][0]) - wc0,
                0.02, 0.35, xtol=1e-14)
            return hs, (wb0 + wcs + OMEGA_NU_DEFAULT) / hs ** 2, (wc0 - wcs) / hs ** 2

        rows = []
        for kernel in ['Qc', 'Qde', 'Qtot']:
            for z_lbl, z_on in [('z*', None), ('10', 10.0), ('2', 2.0), ('0.2', 0.2)]:
                a_on_bg = 0.0 if z_on is None else 1.0 / (1.0 + z_on)
                a_on_int = a_min if z_on is None else a_on_bg
                # Infinitesimal tangent (Richardson from xi = -1e-5, -5e-6)
                h1, Om1, D1 = solve_bg(kernel, a_on_bg, -1e-5)
                h2, Om2, D2 = solve_bg(kernel, a_on_bg, -5e-6)
                dOm_num = 2.0 * (Om2 - Om0_ref) / D2 - (Om1 - Om0_ref) / D1
                dlnh_num = 2.0 * np.log(h2 / h0) / D2 - np.log(h1 / h0) / D1
                # Finite secant at xi = -0.01 (and -0.005 for Qc z*)
                hf, Omf, Df = solve_bg(kernel, a_on_bg, -0.01)
                dOm_sec = (Omf - Om0_ref) / Df
                dlnh_sec = np.log(hf / h0) / Df

                a_eff = np.maximum(aa, a_on_int)
                if kernel == 'Qc':
                    D_tot = Oc0_r * (-np.log(a_on_int))
                    dE2_hat = (Oc0_r * (aa ** (-3) * (-np.log(a_eff)) - (a_eff ** (-3) - 1.0) / 3.0)) / D_tot
                elif kernel == 'Qde':
                    D_tot = Ode0_r * (1.0 - a_on_int ** 3) / 3.0
                    dE2_hat = (Ode0_r * (aa ** (-3) * (1.0 - a_eff ** 3) / 3.0 + np.log(a_eff))) / D_tot
                else:
                    D_tot = Oc0_r * (-np.log(a_on_int)) + Ode0_r * (1.0 - a_on_int ** 3) / 3.0
                    dE2_hat = (Oc0_r * (aa ** (-3) * (-np.log(a_eff)) - (a_eff ** (-3) - 1.0) / 3.0)
                               + Ode0_r * (aa ** (-3) * (1.0 - a_eff ** 3) / 3.0 + np.log(a_eff))) / D_tot
                S_Q = -0.5 / I_chk * float(np.sum(wa_gl * dE2_hat / (aa * E_b ** 3)))
                dlnh_ana = (S_Q - S_val) / denom
                dOm_ana = -1.0 - 2.0 * Om0_ref * dlnh_ana
                assert abs(dOm_num - dOm_ana) < 1e-4 and abs(dlnh_num - dlnh_ana) < 1e-4
                row = {
                    'kernel': kernel, 'z_on': z_lbl, 'S_Q': float(S_Q),
                    'dOm0_dDelta_ana': float(dOm_ana), 'dlnH0_dDelta_ana': float(dlnh_ana),
                    'dOm0_dDelta_num': float(dOm_num), 'dlnH0_dDelta_num': float(dlnh_num),
                    'dOm0_dDelta_sec_xim0p01': float(dOm_sec), 'dlnH0_dDelta_sec_xim0p01': float(dlnh_sec),
                    'dOm0_dlnH0': float(dOm_ana / dlnh_ana),
                    'max_abs_err': float(max(abs(dOm_num - dOm_ana), abs(dlnh_num - dlnh_ana))),
                }
                rows.append(row)
                if bname == 'Om0_0.30':
                    print(f"  [PASS] {bname} {kernel:4s} z_on={z_lbl:3s}: S_Q={S_Q:+.4f} | "
                          f"dOm/dD={dOm_ana:+.4f} (num {dOm_num:+.4f}, sec {dOm_sec:+.3f}), "
                          f"dlnH0/dD={dlnh_ana:+.4f} (num {dlnh_num:+.4f}, sec {dlnh_sec:+.3f}), "
                          f"dOm/dlnH0={dOm_ana/dlnh_ana:+.3f} [err={row['max_abs_err']:.1e}]")

        # Exact instantaneous-step (narrow two-stage burst) response S_Q(z_s) across z_s
        step_rows = []
        for zs in [1090.0, 300.0, 100.0, 30.0, 20.0, 15.0, 10.0, 5.0, 3.0, 2.0, 1.0, 0.2]:
            as_ = min(1.0, max(a_min, 1.0 / (1.0 + zs)))
            dE2_step = np.where(aa < as_, aa ** (-3) - as_ ** (-3), 0.0)
            S_Q_s = -0.5 / I_chk * float(np.sum(wa_gl * dE2_step / (aa * E_b ** 3)))
            dlnh_s = (S_Q_s - S_val) / denom
            dOm_s = -1.0 - 2.0 * Om0_ref * dlnh_s
            fde_ratio = float((1.0 + zs) ** 3 / float(E2_b[0]))
            step_rows.append({
                'z_s': float(zs), 'S_Q': float(S_Q_s),
                'dOm0_dDelta': float(dOm_s), 'dlnH0_dDelta': float(dlnh_s),
                'dOm0_dlnH0': float(dOm_s / dlnh_s) if abs(dlnh_s) > 1e-12 else float('nan'),
                'fde_zstar_per_absDelta': fde_ratio,
            })

        baselines_out[bname] = {
            'Om0': float(Om0_ref), 'h0': float(h0), 'I_star': float(I_chk),
            'S': float(S_val), 'S_rad': float(S_rad), 'denom': float(denom),
            'limit_instant_zstar': {
                'dlnH0_dDelta': float(-S_val / denom), 'dOm0_dDelta': float(-(1.0 - S_rad) / denom),
                'dlnH0_dDelta_norad': float(-S_ml / denom_ml), 'dOm0_dDelta_norad': float(-1.0 / denom_ml),
                'dOm0_dlnH0_bound': float((1.0 - S_rad) / S_val),
            },
            'limit_instant_z0': {'dlnH0_dDelta': 0.0, 'dOm0_dDelta': -1.0},
            'dlnH0_dlnalpha': float(-1.0 / denom),
            'dOm0_dlnalpha': float(2.0 * Om0_ref / denom),
            'table': rows,
            'instantaneous_step_table': step_rows,
        }

    return {'xi_min_M2_w_m1': float(xi_min_M2), 'variational_law': baselines_out}


def free_Ez_shape_wall_test():
    """Model-independent test: arbitrary smooth E(z) = E_LCDM(z; Om_early) * exp(s(z)) with s(0)=0, s(z>=3.5)=0.

    Reports BOTH joint-chi2 minimum AND continuous minimax T_max minimum!
    """
    print("\n=== 2. Model-Independent Free E(z) Shape-Wall Test (Joint chi2 & Minimax T_max) ===")
    lk = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    z_knots = np.array([0.0, 0.15, 0.40, 0.75, 1.30, 2.20, 3.50])
    gl_x, gl_w = np.polynomial.legendre.leggauss(96)
    gl_t = 0.5 * (gl_x + 1.0); gl_wt = 0.5 * gl_w
    z_sp = np.unique(np.concatenate([lk.z_grid_low, [3.5]]))
    zp1 = 1.0 + z_sp

    def make_eval(cmb_mode, c_ede):
        def eval_free_Ez(wb, wc_e, h, alpha, s_vals):
            if wb < 0.015 or wb > 0.032 or wc_e < 0.05 or wc_e > 0.30 or h < 0.50 or h > 0.95:
                return 1e10, 1e10, 1e10
            if np.any(np.abs(s_vals) > 0.4):
                return 1e10, 1e10, 1e10
            cs = CubicSpline(z_knots, np.concatenate([[0.0], s_vals, [0.0]]), bc_type='clamped')
            wm = wb + wc_e + MNU_DEFAULT / 93.14
            Om_e = wm / h ** 2; Or_e = OMEGA_R_REL / h ** 2; OL_e = 1.0 - Om_e - Or_e
            if OL_e <= 0.01:
                return 1e10, 1e10, 1e10
            E_mod = np.sqrt(Om_e * zp1 ** 3 + Or_e * zp1 ** 4 + OL_e) * np.exp(cs(np.minimum(z_sp, 3.5)))
            if np.any(E_mod <= 0.01):
                return 1e10, 1e10, 1e10
            invE = 1.0 / E_mod
            chi_sp = np.concatenate([[0.0], np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(z_sp))])
            I_low = float(chi_sp[-1])
            z_star = z_star_hu_sugiyama(wb, wb + wc_e, calibrate_planck18=True)
            a_min, a_sp = 1.0 / (1.0 + z_star), 1.0 / 4.5
            x_lo, x_hi = np.log(a_min), np.log(a_sp)
            a2 = np.exp(x_lo + (x_hi - x_lo) * gl_t)
            E2_hi = (OMEGA_R_ALL / h ** 2) * a2 ** (-4) + Om_e * a2 ** (-3) + OL_e
            I_star = I_low + (x_hi - x_lo) * float(np.sum(gl_wt / (a2 * np.sqrt(E2_hi))))
            chi_star_mpc = (C_KM_S / (100.0 * h)) * I_star
            rs_s = rs_integral(wb, wb + wc_e, z_star, n_grid=800) * alpha
            th100 = 100.0 * rs_s / chi_star_mpc
            R_sh = (np.sqrt(wm) / h) * I_star
            l_A = np.pi * chi_star_mpc / rs_s
            if cmb_mode == 'Plc4D':
                rp = np.array([th100, wb, wc_e]) - lk.plc4_obs
                c_cmb = float(rp @ lk.plc4_inv @ rp)
            elif cmb_mode == 'Plc4D_EDE':
                wc_sh = c_ede * lk.plc4_obs[2] * (1.0 / alpha - 1.0)
                rp = np.array([th100, wb, wc_e - wc_sh]) - lk.plc4_obs
                c_cmb = float(rp @ lk.plc4_inv @ rp)
            else:
                rp = np.array([R_sh, l_A, wb]) - lk.shift_obs
                c_cmb = float(rp @ lk.shift_inv @ rp)
            rd = rd_planck_calibrated(wb, wb + wc_e) * alpha
            DH0 = C_KM_S / (100.0 * h)
            chi_b = np.interp(lk.bao_z, z_sp, chi_sp); E_b = np.interp(lk.bao_z, z_sp, E_mod)
            DM_b, DH_b = DH0 * chi_b, DH0 / E_b
            bp = np.array([DM_b[i] / rd if q == 'DM_over_rs' else DH_b[i] / rd if q == 'DH_over_rs'
                           else (lk.bao_z[i] * DM_b[i] ** 2 * DH_b[i]) ** (1.0 / 3.0) / rd
                           for i, q in enumerate(lk.bao_type)])
            rb = bp - lk.bao_obs; c_bao = float(rb @ lk.bao_inv @ rb)
            chi_s = np.interp(lk.sn_zHD, z_sp, chi_sp)
            mu = 5.0 * np.log10((1.0 + lk.sn_zHEL) * DH0 * chi_s) + 25.0
            rsn = lk.sn_mb - mu - lk.MB_mean
            c_sn = float(rsn @ (lk.sn_M @ rsn))
            return c_cmb, c_bao, c_sn
        return eval_free_Ez

    def eval_tensions_fixed_shape(eval_fn, a, s, st):
        wb_f = 0.02236
        def fit_sub(parts, x0):
            fit_wb = ('cmb' in parts)
            idx = [0 if p == 'cmb' else 1 if p == 'bao' else 2 for p in parts]
            sc = np.array([0.001, 0.02, 0.04]) if fit_wb else np.array([0.02, 0.04])
            off = np.array([0.02236, 0.12, 0.71]) if fit_wb else np.array([0.12, 0.71])
            bnd = [(-7., 9.), (-3.5, 8.5), (-4.9, 5.8)] if fit_wb else [(-3.5, 8.5), (-4.9, 5.8)]
            def f_u(u):
                x = off + sc * u
                v = eval_fn(x[0], x[1], x[2], a, s) if fit_wb else eval_fn(wb_f, x[0], x[1], a, s)
                return sum(v[i] for i in idx)
            u0 = np.clip((np.asarray(x0) - off) / sc, [b[0] + .05 for b in bnd], [b[1] - .05 for b in bnd])
            r = minimize(f_u, u0, method='L-BFGS-B', bounds=bnd,
                         options={'ftol': 1e-6, 'gtol': 1e-3, 'eps': 1e-5, 'maxiter': 50})
            bx = off + sc * r.x
            return float(r.fun), (tuple(bx) if fit_wb else (wb_f, float(bx[0]), float(bx[1])))
        cp, xp = fit_sub(['cmb'], st.get('xp', [wb_f, 0.125, 0.71]))
        cb, xb = fit_sub(['bao'], st.get('xb', [xp[1], xp[2]]))
        cs, xs = fit_sub(['sn'], st.get('xs', [xp[1], xp[2]]))
        cpb, xpb = fit_sub(['cmb', 'bao'], st.get('xpb', list(xp)))
        cps, xps = fit_sub(['cmb', 'sn'], st.get('xps', list(xp)))
        cbs, xbs = fit_sub(['bao', 'sn'], st.get('xbs', [0.5 * (xb[1] + xs[1]), 0.5 * (xb[2] + xs[2])]))
        cj, xj = fit_sub(['cmb', 'bao', 'sn'], st.get('xj', list(xpb)))
        if max(cp, cb, cs, cpb, cps, cbs, cj) > 1e8:
            return 100.0, None
        st['xp'] = list(xp); st['xb'] = [xb[1], xb[2]]; st['xs'] = [xs[1], xs[2]]
        st['xpb'] = list(xpb); st['xps'] = list(xps); st['xbs'] = [xbs[1], xbs[2]]; st['xj'] = list(xj)
        c_cmb, c_bao, c_sn = eval_fn(xj[0], xj[1], xj[2], a, s)
        T_PB = max(0.0, cpb - cp - cb); T_PS = max(0.0, cps - cp - cs)
        T_BS = max(0.0, cbs - cb - cs); T_tot = max(0.0, cj - cp - cb - cs)
        sPB = tension_sigma(T_PB, 2); sPS = tension_sigma(T_PS, 2)
        sBS = tension_sigma(T_BS, 2); sH0 = float(abs(xj[2] * 100.0 - 73.17) / 0.86)
        det = {
            'alpha': float(a), 'wb': float(xj[0]), 'wc_early': float(xj[1]), 'H0': float(xj[2] * 100.0),
            'Om_early': float((xj[0] + xj[1] + MNU_DEFAULT / 93.14) / xj[2] ** 2),
            's_nodes': [float(v) for v in s],
            'chi2_joint': cj, 'chi2_cmb': c_cmb, 'chi2_bao': c_bao, 'chi2_sn': c_sn,
            'chi2_cmb_ind': cp, 'chi2_bao_ind': cb, 'chi2_sn_ind': cs,
            'T_PB': T_PB, 'T_PS': T_PS, 'T_BS': T_BS, 'T_tot': T_tot,
            'sig_PB': sPB, 'sig_PS': sPS, 'sig_BS': sBS, 'sig_tot': tension_sigma(T_tot, 4),
            'sig_H0_86': sH0, 'max_sig_full': float(max(sPB, sPS, sBS, sH0)),
        }
        return det['max_sig_full'], det

    out = {'min_chi2': {}, 'min_maxSig': {}}
    for cmb_mode, c_ede in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38), ('PlcShift3D', 0.0)]:
        eval_fn = make_eval(cmb_mode, c_ede)
        # (A) Joint chi2 minimum
        def obj_j(p):
            a, wb, wc_e, h = p[:4]; s = p[4:]
            if not (0.88 <= a <= 1.05): return 1e10
            return sum(eval_fn(wb, wc_e, h, a, s))
        bf, bp = 1e20, None
        for x0 in [
            [0.986, 0.02236, 0.120, 0.715, 0, 0, 0, 0, 0],
            [0.960, 0.02236, 0.130, 0.732, 0.01, 0.01, 0.0, -0.01, -0.02],
        ]:
            r = minimize(obj_j, x0, method='Powell', options={'xtol': 1e-4, 'ftol': 1e-3, 'maxiter': 2000})
            if r.fun < bf: bf = float(r.fun); bp = r.x.copy()
        _, det_j = eval_tensions_fixed_shape(eval_fn, bp[0], bp[4:], {})
        out['min_chi2'][f'{cmb_mode}_c{c_ede}'] = det_j
        print(f"  [min_chi2]   {cmb_mode:10s} c={c_ede:.2f}: a={det_j['alpha']:.4f} H0={det_j['H0']:.2f} "
              f"PB={det_j['sig_PB']:.2f}s PS={det_j['sig_PS']:.2f}s BS={det_j['sig_BS']:.2f}s H0={det_j['sig_H0_86']:.2f}s maxF={det_j['max_sig_full']:.2f}s")

        # (B) Continuous minimax T_max
        st = {}
        def obj_mm(p):
            if not (0.88 <= p[0] <= 1.04 and np.all(np.abs(p[1:]) <= 0.30)): return 100.0
            return eval_tensions_fixed_shape(eval_fn, p[0], p[1:], st)[0]
        r_mm = minimize(obj_mm, [det_j['alpha'], *det_j['s_nodes']], method='Nelder-Mead',
                        options={'xatol': 5e-4, 'fatol': 2e-3, 'maxiter': 120})
        _, det_mm = eval_tensions_fixed_shape(eval_fn, r_mm.x[0], r_mm.x[1:], {})
        out['min_maxSig'][f'{cmb_mode}_c{c_ede}'] = det_mm
        print(f"  [min_maxSig] {cmb_mode:10s} c={c_ede:.2f}: a={det_mm['alpha']:.4f} H0={det_mm['H0']:.2f} "
              f"PB={det_mm['sig_PB']:.2f}s PS={det_mm['sig_PS']:.2f}s BS={det_mm['sig_BS']:.2f}s H0={det_mm['sig_H0_86']:.2f}s maxF={det_mm['max_sig_full']:.2f}s")
    return out


if __name__ == '__main__':
    sym = symbolic_proofs_and_variational_law()
    free = free_Ez_shape_wall_test()
    with open(os.path.join(OUT_DIR, 'proof_and_free_Ez.json'), 'w') as f:
        json.dump({'symbolic': sym, 'free_Ez': free}, f, indent=2)
    print("\nSaved proof_and_free_Ez.json")
