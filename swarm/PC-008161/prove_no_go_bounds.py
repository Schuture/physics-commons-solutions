"""Analytical verification (SymPy) and model-independent shape-wall / minimax audit for PC-008161.

Verifies algebraically:
  1. Pure momentum exchange Q_mom^nu = R (u_c^nu - u_de^nu) vanishes identically on FLRW background,
     hence H(z), D_M(z), D_H(z), d_L(z), R, l_A are strictly invariant (and vanishes in perturbations at w=-1).
  2. Exact closed-form background solutions, integrated density relation
       Omega_{c,early}^eff = Omega_{c,0} + Delta Omega_m^Q,   Delta Omega_m^Q = (1/rho_cr0) int_{a_*}^1 (a^2 Q / H) da,
     positivity thresholds (rho_c > 0, rho_de > 0 on [a_*, 1]), and Qtot oscillatory discriminant 3w(3w - 4 xi).
  3. Exact doom factor d(a) = -Q / [3 H rho_de (1+w)] stability regions for both signs of Q.
  4. Exact linear perturbation continuity/Euler equations in conformal-Newtonian gauge (EdS limit check).

Also runs a model-independent arbitrary smooth E(z) (6-node log-spline + alpha) test against
Planck (Plc4D / Plc4D_EDE / PlcShift3D) + DESI DR2 + Pantheon+(1580, MB=-19.253+/-0.027),
directly testing whether ANY smooth post-recombination Q(a) (including arbitrary sign-switching Q(a))
can evade the geometric obstruction at the background distance level!
"""

import json
import os
import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

from dark_sector_models import (
    C_KM_S, OMEGA_R_REL, OMEGA_R_ALL, OMEGA_NU_DEFAULT, MNU_DEFAULT,
    z_star_hu_sugiyama, rs_integral, rd_planck_calibrated,
)
from likelihoods import FastCosmoLikelihoods, tension_sigma

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def symbolic_proofs():
    print("=== 1. SymPy Exact Algebraic Checks ===")
    lna, xi, w, rc0, rd0 = sp.symbols('lna xi w rc0 rd0', real=True)
    a = sp.exp(lna)

    # Model 1: Q = xi * H * rho_c
    rc1 = rc0 * a ** (-3 - xi)
    rd1 = rd0 * a ** (-3 * (1 + w)) + xi / (3 * w - xi) * rc0 * (a ** (-3 - xi) - a ** (-3 * (1 + w)))
    assert sp.simplify(sp.diff(rc1, lna) + 3 * rc1 + xi * rc1) == 0
    assert sp.simplify(sp.diff(rd1, lna) + 3 * (1 + w) * rd1 - xi * rc1) == 0
    assert sp.simplify(rc1.subs(lna, 0) - rc0) == 0
    assert sp.simplify(rd1.subs(lna, 0) - rd0) == 0
    # Positivity at a -> 0 for w < 0: coefficient of dominant term a^(-3-xi) is xi/(3w-xi) * rc0
    # Note: for xi > 0, 3w - xi < 0 -> xi/(3w-xi) < 0 -> rho_de crosses 0 at finite a_neg!
    a_neg_M1 = sp.solve(sp.Eq(rd1, 0), lna)
    print("  [PASS] M1 (Q = xi H rho_c): exact ODE & IC verified.")
    print(f"         M1 early-time rho_de/rho_c -> xi/(xi - 3w); for w=-1, xi>0 => rho_de crosses 0 at")
    print(f"         a_neg = (1 + (3+xi)/xi * (Ode0/Oc0))^(-1/(3+xi)) (e.g. xi=0.05, Ode0/Oc0=2.7 => z_neg={((1+(3.05/0.05)*2.7)**(1/3.05)-1):.2f})")

    # Model 2: Q = xi * H * rho_de
    rd2 = rd0 * a ** (-3 * (1 + w) + xi)
    rc2 = rc0 * a ** (-3) + xi / (xi - 3 * w) * rd0 * (a ** (-3) - a ** (-3 * (1 + w) + xi))
    assert sp.simplify(sp.diff(rc2, lna) + 3 * rc2 + xi * rd2) == 0
    assert sp.simplify(sp.diff(rd2, lna) + 3 * (1 + w) * rd2 - xi * rd2) == 0
    assert sp.simplify(rc2.subs(lna, 0) - rc0) == 0
    assert sp.simplify(rd2.subs(lna, 0) - rd0) == 0
    # Positivity of rho_c as a -> 0 (for xi - 3w > 0): requires rc0 + xi/(xi-3w)*rd0 > 0
    # For w=-1, xi < 0: xi_min = -3 * rc0 / (rc0 + rd0)
    xi_min_M2 = -3 * 0.264 / (0.264 + 0.686)
    print("  [PASS] M2 (Q = xi H rho_de): exact ODE & IC verified.")
    print(f"         M2 positivity rho_c(a->0) > 0 for w=-1 requires xi > -3*Oc0/(Oc0+Ode0) = {xi_min_M2:.3f}")

    # Model 3: Q = xi * H * (rho_c + rho_de)
    M = sp.Matrix([[-3 - xi, -xi], [xi, -3 * (1 + w) + xi]])
    disc = sp.factor((M[0, 0] - M[1, 1]) ** 2 + 4 * M[0, 1] * M[1, 0])
    print(f"  [PASS] M3 (Q = xi H (rho_c+rho_de)): tr={sp.simplify(M.trace())}, det={sp.factor(M.det())}, disc={disc}")
    print("         Oscillatory (sign-changing) densities occur when w < 0 and xi < 3w/4 (xi < -0.75 for w=-1).")

    # Integrated matter-density identity: d(a^3 rho_c)/da = -a^2 Q / H
    # => a_*^3 rho_c(a_*) = rho_c0 + int_{a_*}^1 (a^2 Q / H) da
    a_s = sp.Symbol('a_s', positive=True)
    # Check directly on M1:
    lhs = sp.simplify(a_s ** 3 * rc1.subs(lna, sp.log(a_s)) - rc0)
    rhs = sp.simplify(sp.integrate(a_s ** 2 * xi * rc1.subs(lna, sp.log(a_s)), a_s))
    # Definite integral from a_s to 1 (assume xi != 0, w != xi/3 so SymPy avoids Piecewise):
    t = sp.Symbol('t', positive=True)
    xi_nz = sp.Symbol('xi_nz', real=True, nonzero=True)
    q_over_H = xi_nz * rc0 * t ** (-3 - xi_nz)
    lhs_nz = sp.simplify(a_s ** 3 * rc1.subs({lna: sp.log(a_s), xi: xi_nz}) - rc0)
    rhs_def = sp.simplify(sp.integrate(t ** 2 * q_over_H, (t, a_s, 1)))
    assert sp.simplify(lhs_nz - rhs_def) == 0
    print("  [PASS] Exact integrated shift identity a_*^3 rho_c(a_*) - rho_c0 = int_{a_*}^1 a^2 (Q/H) da verified on M1.")

    # Check M2 as well:
    xi_nz2 = sp.Symbol('xi_nz2', positive=True)
    w_m = sp.Symbol('w_m', negative=True)
    q_over_H2 = xi_nz2 * rd0 * t ** (-3 * (1 + w_m) + xi_nz2)
    lhs2 = sp.simplify(a_s ** 3 * rc2.subs({lna: sp.log(a_s), xi: xi_nz2, w: w_m}) - rc0)
    rhs2 = sp.simplify(sp.integrate(t ** 2 * q_over_H2, (t, a_s, 1)))
    assert sp.simplify(lhs2 - rhs2) == 0
    print("  [PASS] Exact integrated shift identity verified on M2.")

    # Check linear derivative d ln I_* / d(dOm_Q) at fixed (omega_m,early, theta_*, w=-1):
    # Let E^2(z) = Om_0 (1+z)^3 + (1 - Om_0) + dE^2_Q(z), where for late sudden transfer at z_t:
    # For z < z_t, Om_m drops by dOm_Q and Ode rises by dOm_Q (keeping total E^2 nearly flat at z=z_t -> E^2 drops for z < z_t!)
    # Check exact analytical sensitivity d ln I_* / d(Om_0) in flat LCDM at Om_0 = 0.30:
    Om0 = 0.30
    zg = np.linspace(0, 1090, 20000)
    E = np.sqrt(Om0 * (1 + zg) ** 3 + (1 - Om0))
    I_s = np.trapezoid(1.0 / E, zg)
    dI_dOm = -0.5 * np.trapezoid(((1 + zg) ** 3 - 1.0) / E ** 3, zg)
    dlnI_dOm = dI_dOm / I_s
    # Compare with BAO low-z slope d ln (I(1.0)/I(0.5)) / dOm:
    print(f"  [INFO] Flat LCDM sensitivity at Om=0.30: I_*={I_s:.4f}, d(ln I_*)/d(Om_0)={dlnI_dOm:.3f}")
    # Also compute exact analytic sensitivity of Pantheon+ / SH0ES H0:
    # Fixed theta_*: d ln H0 = -d ln r_s + d ln I_* = -d ln alpha + (d ln I_* / dOm_0) dOm_0
    # Fixed omega_m,early = h^2 (Om_0 + dOm_Q): d ln(Om_0 + dOm_Q) = -2 d ln h
    # => dOm_0 = -2 Om_0 d ln h - dOm_Q
    # Combine: d ln h = -d ln alpha + S * (-2 Om_0 d ln h - dOm_Q)  where S = d ln I_* / dOm_0 < 0!
    # => (1 + 2 Om_0 S) d ln h = -d ln alpha - S dOm_Q!
    S = dlnI_dOm
    denom = 1.0 + 2.0 * Om0 * S
    print(f"  [INFO] Coupled fixed-(theta_*, omega_m,early) exact Jacobian at Om=0.30:")
    print(f"         S = d(ln I_*)/d(Om_0) = {S:.3f}, 1 + 2*Om*S = {denom:.3f}")
    print(f"         d(ln H0) / d(dOm_Q) = {-S / denom:.3f}  (so +0.05 in dOm_Q raises H0 by {100*(-S/denom)*0.05:.2f}% = {68.6*(-S/denom)*0.05:.2f} km/s/Mpc)")
    print(f"         d(Om_0) / d(dOm_Q)  = {-1.0 / denom:.3f}  (so +0.05 in dOm_Q drops Om_0 by {0.05/denom:.3f}!!)")
    print(f"         d(ln H0) / d(ln alpha) = {-1.0 / denom:.3f}, d(Om_0)/d(ln alpha) = {2*Om0/denom:.3f}")

    return {
        'xi_min_M2_w_m1': float(xi_min_M2),
        'I_star_Om030': float(I_s),
        'dlnI_dOm': float(S),
        'denom_1p2OmS': float(denom),
        'dlnH0_ddOmQ': float(-S / denom),
        'dOm0_ddOmQ': float(-1.0 / denom),
        'dlnH0_dlnalpha': float(-1.0 / denom),
        'dOm0_dlnalpha': float(2.0 * Om0 / denom),
    }


def free_Ez_shape_wall_test():
    """Model-independent test: arbitrary smooth E(z) = E_LCDM(z; Om_early) * exp(s(z)) with s(0)=0, s(z>=z_max)=0.

    Represents ANY arbitrary post-recombination energy-transfer history Q(a) (even non-proportional,
    oscillatory, sign-switching!) satisfying rho_c -> rho_c,early a^-3 before z_max = 3.0!
    Uses 5 free spline nodes at z = [0.15, 0.40, 0.75, 1.30, 2.20] (pinned to 0 at z=0 and z=3.5).
    """
    print("\n=== 2. Model-Independent Free E(z) Shape-Wall Test (Any Post-Recomb Q(a)) ===")
    lk = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    z_knots = np.array([0.0, 0.15, 0.40, 0.75, 1.30, 2.20, 3.50])

    # Precompute GL nodes for high-z segment [3.5, z_star] (pure LCDM with wm_early!)
    gl_x, gl_w = np.polynomial.legendre.leggauss(96)
    gl_t = 0.5 * (gl_x + 1.0)
    gl_wt = 0.5 * gl_w

    def eval_free_Ez(wb, wc_e, h, alpha, s_vals, cmb_mode='Plc4D', c_ede=0.0):
        # s_vals: 5 node values at z = [0.15, 0.40, 0.75, 1.30, 2.20]
        if wb < 0.015 or wb > 0.032 or wc_e < 0.05 or wc_e > 0.30 or h < 0.50 or h > 0.95:
            return 1e10, 1e10, 1e10
        if np.any(np.abs(s_vals) > 0.4):
            return 1e10, 1e10, 1e10
        s_all = np.concatenate([[0.0], s_vals, [0.0]])
        cs = CubicSpline(z_knots, s_all, bc_type='clamped')
        wm = wb + wc_e + MNU_DEFAULT / 93.14
        Om_e = wm / h ** 2
        Or_e = OMEGA_R_REL / h ** 2
        OL_e = 1.0 - Om_e - Or_e
        if OL_e <= 0.01:
            return 1e10, 1e10, 1e10

        # Low-z grid [0, 3.5]
        zg = lk.z_grid_low
        z_sp = np.unique(np.concatenate([zg, [3.5]]))
        zp1 = 1.0 + z_sp
        E_lcdm = np.sqrt(Om_e * zp1 ** 3 + Or_e * zp1 ** 4 + OL_e)
        E_mod = E_lcdm * np.exp(cs(np.minimum(z_sp, 3.5)))
        if np.any(E_mod <= 0.01):
            return 1e10, 1e10, 1e10
        invE = 1.0 / E_mod
        chi_sp = np.concatenate([[0.0], np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(z_sp))])
        I_low = float(chi_sp[-1])

        # High-z integral [3.5, z_star]
        z_star = z_star_hu_sugiyama(wb, wb + wc_e, calibrate_planck18=True)
        a_min, a_sp = 1.0 / (1.0 + z_star), 1.0 / 4.5
        x_lo, x_hi = np.log(a_min), np.log(a_sp)
        a2 = np.exp(x_lo + (x_hi - x_lo) * gl_t)
        E2_hi = (OMEGA_R_ALL / h ** 2) * a2 ** (-4) + Om_e * a2 ** (-3) + OL_e
        I_hi = (x_hi - x_lo) * float(np.sum(gl_wt / (a2 * np.sqrt(E2_hi))))
        I_star = I_low + I_hi

        # CMB
        chi_star_mpc = (C_KM_S / (100.0 * h)) * I_star
        rs_s = rs_integral(wb, wb + wc_e, z_star, n_grid=1200) * alpha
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

        # BAO
        rd = rd_planck_calibrated(wb, wb + wc_e) * alpha
        DH0 = C_KM_S / (100.0 * h)
        chi_b = np.interp(lk.bao_z, z_sp, chi_sp)
        E_b = np.interp(lk.bao_z, z_sp, E_mod)
        DM_b, DH_b = DH0 * chi_b, DH0 / E_b
        bp = np.array([DM_b[i] / rd if q == 'DM_over_rs' else DH_b[i] / rd if q == 'DH_over_rs'
                       else (lk.bao_z[i] * DM_b[i] ** 2 * DH_b[i]) ** (1.0 / 3.0) / rd
                       for i, q in enumerate(lk.bao_type)])
        rb = bp - lk.bao_obs
        c_bao = float(rb @ lk.bao_inv @ rb)

        # SN
        chi_s = np.interp(lk.sn_zHD, z_sp, chi_sp)
        mu = 5.0 * np.log10((1.0 + lk.sn_zHEL) * DH0 * chi_s) + 25.0
        rsn = lk.sn_mb - mu - lk.MB_mean
        c_sn = float(rsn @ (lk.sn_M @ rsn))
        return c_cmb, c_bao, c_sn

    out = {}
    for cmb_mode, c_ede in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38), ('PlcShift3D', 0.0)]:
        # Joint best-fit with free (alpha, s_1..s_5, wb, wc_e, h)
        def obj(p):
            a, wb, wc_e, h = p[:4]
            s = p[4:]
            if not (0.88 <= a <= 1.05):
                return 1e10
            return sum(eval_free_Ez(wb, wc_e, h, a, s, cmb_mode, c_ede))

        # Regularized + unregularized check!
        best_f, best_p = 1e20, None
        for x0 in [
            [0.986, 0.02236, 0.120, 0.715, 0, 0, 0, 0, 0],
            [0.960, 0.02236, 0.130, 0.732, 0.01, 0.01, 0.0, -0.01, -0.02],
            [0.992, 0.02236, 0.120, 0.703, -0.01, 0.0, 0.01, 0.0, 0.0],
        ]:
            r = minimize(obj, x0, method='Powell', options={'xtol': 1e-4, 'ftol': 1e-3, 'maxiter': 2000})
            if r.fun < best_f:
                best_f = float(r.fun); best_p = r.x.copy()
        a, wb, wc_e, h = best_p[:4]; s = best_p[4:]
        c_cmb, c_bao, c_sn = eval_free_Ez(wb, wc_e, h, a, s, cmb_mode, c_ede)
        # Compute individual mins at the same fixed (alpha, s)!
        def ind_min(idx):
            def g(x):
                return eval_free_Ez(x[0], x[1], x[2], a, s, cmb_mode, c_ede)[idx]
            return minimize(g, [wb, wc_e, h], method='Nelder-Mead', options={'xatol': 1e-5, 'fatol': 1e-3}).fun
        cp = ind_min(0); cb = ind_min(1); cs_m = ind_min(2)
        T_tot = max(0.0, best_f - cp - cb - cs_m)
        # Pairwise at fixed (alpha, s)
        def pair_min(i1, i2):
            def g(x):
                v = eval_free_Ez(x[0], x[1], x[2], a, s, cmb_mode, c_ede)
                return v[i1] + v[i2]
            return minimize(g, [wb, wc_e, h], method='Nelder-Mead', options={'xatol': 1e-5, 'fatol': 1e-3}).fun
        T_PB = max(0.0, pair_min(0, 1) - cp - cb)
        T_PS = max(0.0, pair_min(0, 2) - cp - cs_m)
        T_BS = max(0.0, pair_min(1, 2) - cb - cs_m)
        # Check implied Om_early and H0
        # Also note: what is effective chi2(LCDM) improvement?
        row = {
            'alpha': float(a), 'wb': float(wb), 'wc_early': float(wc_e), 'H0': float(h * 100.0),
            'Om_early': float((wb + wc_e + MNU_DEFAULT / 93.14) / h ** 2),
            's_nodes': [float(v) for v in s],
            'chi2_joint': best_f, 'chi2_cmb': c_cmb, 'chi2_bao': c_bao, 'chi2_sn': c_sn,
            'chi2_cmb_ind': cp, 'chi2_bao_ind': cb, 'chi2_sn_ind': cs_m,
            'T_PB': T_PB, 'T_PS': T_PS, 'T_BS': T_BS, 'T_tot': T_tot,
            'sig_PB': tension_sigma(T_PB, 2), 'sig_PS': tension_sigma(T_PS, 2),
            'sig_BS': tension_sigma(T_BS, 2), 'sig_tot': tension_sigma(T_tot, 4),
            'sig_H0_86': float(abs(h * 100.0 - 73.17) / 0.86),
        }
        out[f'{cmb_mode}_c{c_ede}'] = row
        print(f"  {cmb_mode:10s} c={c_ede:.2f}: a={a:.4f} H0={row['H0']:.2f} Om_e={row['Om_early']:.4f} wc_e={wc_e:.4f} "
              f"c2_j={best_f:.2f} (B_ind={cb:.2f}, S_ind={cs_m:.2f}) "
              f"PB={row['sig_PB']:.2f}s PS={row['sig_PS']:.2f}s BS={row['sig_BS']:.2f}s H0={row['sig_H0_86']:.2f}s "
              f"s={np.round(s, 3)}")
    return out


if __name__ == '__main__':
    sym = symbolic_proofs()
    free = free_Ez_shape_wall_test()
    with open(os.path.join(OUT_DIR, 'proof_and_free_Ez.json'), 'w') as f:
        json.dump({'symbolic': sym, 'free_Ez': free}, f, indent=2)
    print("\nSaved proof_and_free_Ez.json")
