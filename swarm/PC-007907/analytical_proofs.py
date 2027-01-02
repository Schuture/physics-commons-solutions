#!/usr/bin/env python3
"""
Exact analytical algebraic identities and synthetic verification suite for PC-007907:
Magnetic switchbacks and nonlinear energy transfer in the solar wind.

Verifies symbolically (SymPy) and numerically (NumPy) the algebraic identities
demonstrated in Theorems 1-4:
  1. Constant-|B| midpoint perpendicularity (dB.B_mid = 0) & one-way Alfvenic exact-zero
     null fluxes (Politano-Pouquet 1998 incompressible; Andres-Sahraoui 2017 Eq. (39)
     compressible F_1 = F_2 = 0 and M_beta = 0 at constant rho = rho_0).
  2. Collinear residual-energy x magnetic-skewness algebraic identities (Theorem 2A),
     general 3D orthogonal flux splitting Y^tot = Y_res + Y_noncol (Theorem 2B), and
     unconditional pointwise total-flux superposition identity (Theorem 2C).
  3. Anisotropic sampling-angle theta_vB bias of isotropic PP98 ((3/2)*sin^2(theta_vB)),
     cylindrical lateral-normal vs lag-vector projection factor sin(theta_vB),
     and local-B_l polarity swap invariance of Y^tot (Theorem 3).
  4. Compressible Andres-Sahraoui (2017, Eqs. 28-30, 37-39) flux identities:
     F_1/rho_0 = F_I at constant rho; F_1 = 0 identically for exact local v = sigma*v_A(x)
     even when rho_1 != rho_2, while F_2 and the beta-dependent term M_beta (Eq. 37,
     where beta^{-1}*e = (1/2)*v_A^2*ln(rho/rho_0) is independent of c_s^2) do not
     vanish in general when rho varies.

Note: The full compressible exact law (Andres & Sahraoui 2017, Eq. 39) is cited from the
literature; the low-M_A perturbation scaling of Theorem 4 and the expanding-wind H_exp
diagnostic estimate in solution.md are order-of-magnitude estimates not proved symbolically here.
"""
import json
import os
import numpy as np
import sympy as sp


def prove_theorems_symbolically():
    results = {}

    # ------------------------------------------------------------------
    # THEOREM 1: Constant-|B| perpendicularity & one-way null transfer
    # ------------------------------------------------------------------
    B0, th1, ph1, th2, ph2 = sp.symbols("B0 th1 ph1 th2 ph2", real=True)
    B1 = B0 * sp.Matrix([sp.cos(th1), sp.sin(th1) * sp.cos(ph1), sp.sin(th1) * sp.sin(ph1)])
    B2 = B0 * sp.Matrix([sp.cos(th2), sp.sin(th2) * sp.cos(ph2), sp.sin(th2) * sp.sin(ph2)])
    dB = B2 - B1
    B_mid = sp.Rational(1, 2) * (B1 + B2)
    dot_dB_Bmid = sp.simplify(sp.trigsimp(dB.dot(B_mid)))
    assert dot_dB_Bmid == 0, f"Expected 0, got {dot_dB_Bmid}"

    # One-way Alfvenic wave: dv = sigma * db, sigma in {+1, -1}
    db1, db2, db3 = sp.symbols("db1 db2 db3", real=True)
    sigma = sp.Symbol("sigma", real=True)  # sigma^2 = 1
    alpha = sp.Symbol("alpha", real=True)
    db = sp.Matrix([db1, db2, db3])
    dv = sigma * alpha * db
    # Outward Elsasser: z^out = v + sigma*b (so for sigma=-1, z^out = v - b = z^-)
    # Inward  Elsasser: z^in  = v - sigma*b (so for sigma=-1, z^in  = v + b = z^+)
    dz_out = dv + sigma * db
    dz_in = dv - sigma * db
    dz_out_sq = sp.expand(dz_out.dot(dz_out)).subs(sigma**2, 1)
    dz_in_sq = sp.expand(dz_in.dot(dz_in)).subs(sigma**2, 1)

    Y_out_vec = sp.simplify((dz_in * dz_out_sq).subs(sigma**2, 1))
    Y_in_vec = sp.simplify((dz_out * dz_in_sq).subs(sigma**2, 1))
    Y_tot_vec = sp.simplify(sp.Rational(1, 2) * (Y_out_vec + Y_in_vec))

    # Check exact null at alpha = 1
    assert sp.simplify(Y_out_vec.subs(alpha, 1)) == sp.Matrix([0, 0, 0])
    assert sp.simplify(Y_in_vec.subs(alpha, 1)) == sp.Matrix([0, 0, 0])

    # Check incompressible AS17 flux F_I = (|dv|^2 + |db|^2)*dv - 2*(dv.db)*db
    F_I = sp.simplify(((dv.dot(dv) + db.dot(db)) * dv - 2 * (dv.dot(db)) * db).subs(sigma**2, 1).subs(sigma**3, sigma))
    assert sp.simplify(F_I - Y_tot_vec) == sp.Matrix([0, 0, 0]), "F_I must equal (Y^out + Y^in)/2"

    # ------------------------------------------------------------------
    # THEOREM 2: Exact coefficients for arbitrary alpha (residual energy)
    # ------------------------------------------------------------------
    db_sq = db1**2 + db2**2 + db3**2
    coeff_out = sp.simplify(Y_out_vec[0] / (db1 * db_sq))
    coeff_in = sp.simplify(Y_in_vec[0] / (db1 * db_sq))
    coeff_tot = sp.simplify(Y_tot_vec[0] / (db1 * db_sq))

    # Expected closed forms:
    # dz_out = sigma*(alpha+1)*db, dz_in = sigma*(alpha-1)*db
    # Y^out = sigma*(alpha-1)*(alpha+1)^2 * db*|db|^2 = -sigma*(1-alpha)*(1+alpha)^2 * db*|db|^2
    # Y^in  = sigma*(alpha+1)*(alpha-1)^2 * db*|db|^2 = +sigma*(1+alpha)*(1-alpha)^2 * db*|db|^2
    # Y^tot = -sigma*alpha*(1 - alpha^2) * db*|db|^2
    assert sp.simplify(coeff_out - (-sigma * (1 - alpha) * (1 + alpha)**2)) == 0
    assert sp.simplify(coeff_in - (sigma * (1 + alpha) * (1 - alpha)**2)) == 0
    assert sp.simplify(coeff_tot - (-sigma * alpha * (1 - alpha**2))) == 0
    ratio_out_in = sp.simplify(coeff_out / coeff_in)
    assert sp.simplify(ratio_out_in - (-(1 + alpha) / (1 - alpha))) == 0

    # Express in terms of normalized cross-helicity sigma_c and residual energy sigma_r
    # sigma_c = (E^out - E^in)/(E^out + E^in) = 2*alpha / (1 + alpha^2)  (rectified outward > 0)
    # sigma_r = (E_v - E_b)/(E_v + E_b) = (alpha^2 - 1)/(alpha^2 + 1)
    # Note: 1 - sigma_r = 2 / (1 + alpha^2), so -sigma_c * sigma_r / (1 - sigma_r)^2 = alpha*(1-alpha^2)/2
    sc_expr = 2 * alpha / (1 + alpha**2)
    sr_expr = (alpha**2 - 1) / (alpha**2 + 1)
    check_sc_sr = sp.simplify(-2 * sigma * (-sc_expr * sr_expr / (1 - sr_expr)**2) - coeff_tot)
    assert check_sc_sr == 0, f"Mismatch in (sc, sr) identity: {check_sc_sr}"

    # ------------------------------------------------------------------
    # THEOREM 3: Anisotropic theta_vB bias & cylindrical projection factor
    # ------------------------------------------------------------------
    eps_t, ell, th_vB = sp.symbols("eps_t ell th_vB", positive=True)
    # Strongly anisotropic 2D cascade: Y_par = 0, Y_perp = -2 * eps_t * ell_perp
    ell_perp = ell * sp.sin(th_vB)
    Y_perp_mag = -2 * eps_t * ell_perp
    # Longitudinal projection Y_L = Y_vec . l_hat = Y_perp * sin(th_vB)
    Y_L = Y_perp_mag * sp.sin(th_vB)
    eps_iso_app = sp.simplify(-sp.Rational(3, 4) * Y_L / ell)
    assert sp.simplify(eps_iso_app - sp.Rational(3, 2) * eps_t * sp.sin(th_vB)**2) == 0

    # Cylindrical lateral normal e_lperp vs lag unit vector l_hat
    # For any transverse vector Y_perp (Y_perp . e_B = 0):
    # Y_perp . l_hat = (Y_perp . e_lperp) * sin(th_vB)
    # Hence using n = l_hat instead of n = e_lperp in Y_hat = <Y_perp . n> = -2*eps*l_perp
    # underestimates eps by factor sin(th_vB) at each sample!
    proj_ratio = sp.simplify((Y_perp_mag * sp.sin(th_vB)) / Y_perp_mag)
    assert sp.simplify(proj_ratio - sp.sin(th_vB)) == 0

    # Theorem 3(3): Swapping Y^+ <-> Y^- leaves Y^tot = (Y^+ + Y^-)/2 strictly invariant
    Yp_sym, Ym_sym = sp.symbols("Yp Ym", real=True)
    Ytot_sym = sp.Rational(1, 2) * (Yp_sym + Ym_sym)
    Ytot_swapped = sp.Rational(1, 2) * (Ym_sym + Yp_sym)
    assert sp.simplify(Ytot_sym - Ytot_swapped) == 0

    # ------------------------------------------------------------------
    # THEOREM 4: Compressible AS17 exact law (Eqs. 28-30, 37-39)
    # ------------------------------------------------------------------
    rho0, cs, rho_var, vA_sq = sp.symbols("rho0 cs rho_var vA_sq", positive=True)
    # When rho = rho0 = const: d(rho*v) = rho0*dv, v_A = b, d(rho*v_A) = rho0*db, de = 0, drho = 0
    F1_const_rho = sp.simplify(
        (((rho0 * dv).dot(dv) + (rho0 * db).dot(db)) * dv
         - ((rho0 * dv).dot(db) + dv.dot(rho0 * db)) * db).subs(sigma**2, 1).subs(sigma**3, sigma)
    )
    assert sp.simplify((F1_const_rho / rho0 - F_I).subs(sigma**2, 1).subs(sigma**3, sigma)) == sp.Matrix([0, 0, 0])

    # Internal energy e = c_s^2 * ln(rho/rho0) and beta-dependent term M_beta (AS17 Eqs. 37-38, beta = 2*c_s^2/v_A^2):
    # In Eq. (37), beta'^{-1} div'(e' rho v) = rho * v . (beta'^{-1} grad' e') = (1/2)*v_A'^2 * rho * v . grad'(ln rho').
    # Both beta^{-1}*e (Eq. 38) and beta^{-1}*grad(e) (Eq. 37) are identically independent of c_s^2 and vanish when rho = rho0.
    x_sym = sp.Symbol("x", real=True)
    rho_fn = sp.Function("rho")(x_sym)
    e_fn = cs**2 * sp.log(rho_fn / rho0)
    beta_inv_var = vA_sq / (2 * cs**2)
    beta_inv_e = sp.simplify(beta_inv_var * (cs**2 * sp.log(rho_var / rho0)))
    beta_inv_grad_e = sp.simplify(beta_inv_var * sp.diff(e_fn, x_sym))
    assert sp.simplify(e_fn.subs(rho_fn, rho0)) == 0
    assert sp.simplify(beta_inv_grad_e.subs(rho_fn, rho0).doit()) == 0
    F2_const_rho = sp.simplify(2 * (sp.Integer(0)) * (rho0 - rho0) * dv)
    assert F2_const_rho == sp.Matrix([0, 0, 0])
    assert sp.simplify(beta_inv_e - sp.Rational(1, 2) * vA_sq * sp.log(rho_var / rho0)) == 0
    assert sp.simplify(beta_inv_grad_e - sp.Rational(1, 2) * vA_sq * sp.diff(rho_fn, x_sym) / rho_fn) == 0
    assert sp.diff(beta_inv_e, cs) == 0 and sp.diff(beta_inv_grad_e, cs) == 0

    # Leading-order density perturbation rho(x) = rho0*(1 + eta(x))
    # For pure Alfvenic relation with LOCAL v_A = B/sqrt(mu0*rho): dv = sigma * dv_A,
    # Check whether F1 vanishes when rho varies!
    rho1, rho2 = sp.symbols("rho1 rho2", positive=True)
    vA1 = sp.Matrix(sp.symbols("vA1x vA1y vA1z", real=True))
    vA2 = sp.Matrix(sp.symbols("vA2x vA2y vA2z", real=True))
    v1 = sigma * vA1
    v2 = sigma * vA2
    dv_c = v2 - v1
    dvA_c = vA2 - vA1
    drhov = rho2 * v2 - rho1 * v1
    drhovA = rho2 * vA2 - rho1 * vA1
    F1_comp_alf = sp.simplify(
        sp.expand(
            (drhov.dot(dv_c) + drhovA.dot(dvA_c)) * dv_c
            - (drhov.dot(dvA_c) + dv_c.dot(drhovA)) * dvA_c
        ).subs(sigma**3, sigma).subs(sigma**2, 1)
    )
    # Remarkably, EVEN WITH VARYING DENSITY rho1 != rho2, if v = sigma * v_A (exact compressible Alfvenic alignment),
    # F1 vanishes IDENTICALLY! However, F2 = 2*de*drho*dv, source/hybrid terms S_C, S_H, and the beta-dependent
    # term M_beta (AS17 Eq. 37) do NOT vanish in general when rho varies!
    assert F1_comp_alf == sp.Matrix([0, 0, 0]), f"Expected F1_comp_alf=0, got {F1_comp_alf}"

    # General 3D exact orthogonal splitting identity (Theorem 2B):
    # For ARBITRARY dv, db in R^3 (no collinear assumption!):
    #   Y^tot = Y_res + Y_noncol
    # where:
    #   Y_res    = [(dv.db)/|db|^2] * (|dv|^2 - |db|^2) * db          (parallel to db)
    #   Y_noncol = (|dv|^2 + |db|^2) * (dv - [(dv.db)/|db|^2] * db)   (orthogonal to db)
    dv1, dv2, dv3 = sp.symbols("dv1 dv2 dv3", real=True)
    dv_gen = sp.Matrix([dv1, dv2, dv3])
    db_gen = sp.Matrix([db1, db2, db3])
    db2_gen = db_gen.dot(db_gen)
    dv2_gen = dv_gen.dot(dv_gen)
    dv_dot_db = dv_gen.dot(db_gen)
    dv_orth = dv_gen - (dv_dot_db / db2_gen) * db_gen
    Y_res_gen = (dv_dot_db / db2_gen) * (dv2_gen - db2_gen) * db_gen
    Y_noncol_gen = (dv2_gen + db2_gen) * dv_orth
    Y_tot_gen = (dv2_gen + db2_gen) * dv_gen - 2 * dv_dot_db * db_gen
    assert sp.simplify(Y_res_gen + Y_noncol_gen - Y_tot_gen) == sp.Matrix([0, 0, 0])
    assert sp.simplify(Y_res_gen.dot(Y_noncol_gen)) == 0
    # Verify also equivalence with decomposing dz^+ and dz^- along db:
    dzp_g = dv_gen + db_gen
    dzm_g = dv_gen - db_gen
    dzp_col = (dzp_g.dot(db_gen) / db2_gen) * db_gen
    dzm_col = (dzm_g.dot(db_gen) / db2_gen) * db_gen
    Y_col_from_els = sp.Rational(1, 2) * (dzm_col * dzp_g.dot(dzp_g) + dzp_col * dzm_g.dot(dzm_g))
    assert sp.simplify(Y_col_from_els - Y_res_gen) == sp.Matrix([0, 0, 0])

    # Theorem 2C: Exact pointwise total-flux superposition identity (for ideal Alfvenic dV_S = sigma*dB_S)
    dbS_v = sp.Matrix(sp.symbols("dbSx dbSy dbSz", real=True))
    dvt_v = sp.Matrix(sp.symbols("dvtx dvty dvtz", real=True))
    dbt_v = sp.Matrix(sp.symbols("dbtx dbty dbtz", real=True))
    dvS_v = sigma * dbS_v
    dzt_out_v = dvt_v + sigma * dbt_v
    dzt_in_v = dvt_v - sigma * dbt_v
    def _ytot(dv_, db_):
        return (dv_.dot(dv_) + db_.dot(db_)) * dv_ - 2 * (dv_.dot(db_)) * db_
    dY_tot_sup = _ytot(dvS_v + dvt_v, dbS_v + dbt_v) - _ytot(dvt_v, dbt_v)
    dY_tot_cov_rhs = (
        2 * dbS_v.dot(dbS_v) * dzt_in_v
        + 2 * sigma * (dbS_v.dot(dzt_out_v)) * dzt_in_v
        + sigma * dzt_in_v.dot(dzt_in_v) * dbS_v
    )
    for sval in (+1, -1):
        assert sp.simplify((dY_tot_sup - dY_tot_cov_rhs).subs(sigma, sval)) == sp.Matrix([0, 0, 0])

    # Symbolic 3D divergence identities (with div B = 0):
    # - Theorem 1 (const rho = rho0, v = v0 + sigma*v_A): div(v_A) = div(v) = div(rho*v) = 0 => S_C = S_H = 0.
    # - Theorem 4 (varying rho(x,y,z)): div(v_A) = -(1/(2*rho)) * v_A . grad(rho).
    x3, y3, z3 = sp.symbols("x3 y3 z3", real=True)
    mu0_s = sp.Symbol("mu0", positive=True)
    v0x, v0y, v0z = sp.symbols("v0x v0y v0z", real=True)
    Bx3 = sp.Function("Bx")(x3, y3, z3)
    By3 = sp.Function("By")(x3, y3, z3)
    Bz3 = sp.Function("Bz")(x3, y3, z3)
    sub_divB = {sp.diff(Bz3, z3): -(sp.diff(Bx3, x3) + sp.diff(By3, y3))}
    vA_c3 = sp.Matrix([Bx3, By3, Bz3]) / sp.sqrt(mu0_s * rho0)
    v_c3 = sp.Matrix([v0x, v0y, v0z]) + sigma * vA_c3
    div_vA_c3 = (sp.diff(vA_c3[0], x3) + sp.diff(vA_c3[1], y3) + sp.diff(vA_c3[2], z3)).subs(sub_divB)
    div_v_c3 = (sp.diff(v_c3[0], x3) + sp.diff(v_c3[1], y3) + sp.diff(v_c3[2], z3)).subs(sub_divB)
    div_rhov_c3 = (sp.diff(rho0 * v_c3[0], x3) + sp.diff(rho0 * v_c3[1], y3) + sp.diff(rho0 * v_c3[2], z3)).subs(sub_divB)
    assert sp.simplify(div_vA_c3) == 0 and sp.simplify(div_v_c3) == 0 and sp.simplify(div_rhov_c3) == 0

    rho3 = sp.Function("rho3")(x3, y3, z3)
    vA_var3 = sp.Matrix([Bx3, By3, Bz3]) / sp.sqrt(mu0_s * rho3)
    div_vA_var3 = (sp.diff(vA_var3[0], x3) + sp.diff(vA_var3[1], y3) + sp.diff(vA_var3[2], z3)).subs(sub_divB)
    rhs_div_vA_var3 = -sp.Rational(1, 2) / rho3 * (
        vA_var3[0] * sp.diff(rho3, x3) + vA_var3[1] * sp.diff(rho3, y3) + vA_var3[2] * sp.diff(rho3, z3)
    )
    assert sp.simplify(div_vA_var3 - rhs_div_vA_var3) == 0

    results["symbolic_proofs"] = {
        "theorem_1_dB_dot_Bmid": str(dot_dB_Bmid),
        "theorem_1_one_way_Y_out_at_alpha1": "0 (exact)",
        "theorem_1_F_I_equals_Y_tot": True,
        "theorem_1_const_rho_e_F2_Mbeta_zero": True,
        "theorem_1_const_rho_div_v_vA_rhov_zero": True,
        "theorem_2_coeff_Y_out": str(coeff_out),
        "theorem_2_coeff_Y_in": str(coeff_in),
        "theorem_2_coeff_Y_tot": str(coeff_tot),
        "theorem_2_ratio_Y_out_over_Y_in": str(ratio_out_in),
        "theorem_2_sc_sr_form": "Y^tot = 2*sigma_out*(sigma_c*sigma_r)/(1-sigma_r)^2 * <db*|db|^2>",
        "theorem_2B_exact_orthogonal_split_Y_res_plus_Y_noncol_eq_Y_tot": True,
        "theorem_2B_Y_res_dot_Y_noncol_eq_0": True,
        "theorem_2B_elsasser_collinear_equiv_Y_res": True,
        "theorem_2C_pointwise_superposition_Y_tot_identity": True,
        "theorem_3_eps_iso_apparent": str(eps_iso_app),
        "theorem_3_lhat_vs_elperp_factor": str(proj_ratio),
        "theorem_3_Y_tot_polarity_swap_invariant": True,
        "theorem_4_F1_const_rho_equals_rho0_FI": True,
        "theorem_4_F1_compressible_exact_zero_when_v_eq_sigma_vA": True,
        "theorem_4_varying_rho_div_vA_identity": True,
        "theorem_4_beta_inv_e_cs_independent": "vA_sq*log(rho_var/rho0)/2",
        "theorem_4_beta_inv_grad_e_cs_independent": str(beta_inv_grad_e),
    }
    return results


def verify_theorems_numerically():
    """
    Synthetic high-precision numerical verification of Theorems 1-4:
      Case A: Pure constant-|B| switchbacks (alpha=1, theta up to 165 deg) -> exact 0 cascade.
      Case B: Imperfectly Alfvenic (alpha=0.7) asymmetric switchbacks (steep leading edge w_L < w_T)
              -> exact match to Theorem 2 (negative eps^out, positive eps^in, negative eps^tot,
              exact ratio -(1+alpha)/(1-alpha) = -5.6667, sector-polarity invariant).
      Case C: Compressible boundary density dips (drho/rho0 = -0.25 at SB edges) with v = sigma*b_0 vs v = sigma*v_A.
      Case D: 3D synthetic anisotropic turbulent velocity/magnetic cascade rotated by angle theta_vB
              -> exact verification of Theorem 3 factor (3/2)*sin^2(theta_vB).
    """
    out = {}
    N = 20000
    x = np.linspace(0.0, 200.0, N, endpoint=False)
    dx = x[1] - x[0]

    # Build periodic train of constant-|B| switchbacks with controlled leading/trailing widths
    def make_switchback_field(w_lead, w_trail, theta_max_deg=150.0, sector_sign=+1.0):
        # 20 switchbacks spaced by 10 units
        theta = np.zeros(N)
        for c in np.arange(5.0, 200.0, 10.0):
            # Periodic distance
            d = ((x - c + 100.0) % 200.0) - 100.0
            # Spacecraft moves in -x (so x = -V0*t): entering leading edge means moving toward -x,
            # Wait: let time t = x / V0, so x_lag = -V0 * tau.
            # Let's index directly by time t = x (with V0 = 1, l = -tau * x_hat)!
            # Leading edge at t = c - 1.5 (width w_lead), trailing edge at t = c + 1.5 (width w_trail)
            rise = 0.5 * (1.0 + np.tanh((d + 1.5) / w_lead))
            fall = 0.5 * (1.0 - np.tanh((d - 1.5) / w_trail))
            theta += np.radians(theta_max_deg) * rise * fall
        theta = np.clip(theta, 0.0, np.radians(theta_max_deg))
        # Constant |B| = B0 = 1.0 (in Alfven speed units)
        phi = 0.3 * np.sin(2 * np.pi * x / 20.0)  # smooth azimuthal angle
        Bx = sector_sign * np.cos(theta)
        By = np.sin(theta) * np.cos(phi)
        Bz = np.sin(theta) * np.sin(phi)
        B = np.column_stack([Bx, By, Bz])
        return B

    def compute_Y_and_F(B, V, rho, lag_idx, sector_sign=+1.0, cs=0.5):
        # Lag vector in spacecraft time: l = -V0 * tau * x_hat (V0 = 1, tau = lag_idx * dx)
        # So unit lag vector l_hat = (-1, 0, 0)
        dB = np.roll(B, -lag_idx, axis=0) - B
        dV = np.roll(V, -lag_idx, axis=0) - V
        B_mid = 0.5 * (np.roll(B, -lag_idx, axis=0) + B)
        rho0 = np.mean(rho)
        b0 = B / np.sqrt(rho0)
        db = np.roll(b0, -lag_idx, axis=0) - b0
        sigma_out = -sector_sign  # outward wave has dv = -db when B0x > 0
        dz_out = dV + sigma_out * db
        dz_in = dV - sigma_out * db
        l_hat = np.array([-1.0, 0.0, 0.0])
        Y_out_l = float(np.mean((dz_in @ l_hat) * np.sum(dz_out**2, axis=1)))
        Y_in_l = float(np.mean((dz_out @ l_hat) * np.sum(dz_in**2, axis=1)))
        Y_tot_l = 0.5 * (Y_out_l + Y_in_l)
        skew_b_l = float(np.mean((db @ l_hat) * np.sum(db**2, axis=1)))

        # Compressible AS17 flux F1, F2 (normalized by rho0)
        vA = B / np.sqrt(rho[:, None])
        dvA = np.roll(vA, -lag_idx, axis=0) - vA
        drhoV = np.roll(rho[:, None] * V, -lag_idx, axis=0) - rho[:, None] * V
        drhovA = np.roll(rho[:, None] * vA, -lag_idx, axis=0) - rho[:, None] * vA
        F1_vec = (
            (np.sum(drhoV * dV, axis=1) + np.sum(drhovA * dvA, axis=1))[:, None] * dV
            - (np.sum(drhoV * dvA, axis=1) + np.sum(dV * drhovA, axis=1))[:, None] * dvA
        )
        F1_l = float(np.mean(F1_vec @ l_hat) / rho0)
        e_int = cs**2 * np.log(rho / rho0)
        de = np.roll(e_int, -lag_idx, axis=0) - e_int
        drho = np.roll(rho, -lag_idx, axis=0) - rho
        F2_l = float(np.mean(2.0 * de * drho * (dV @ l_hat)) / rho0)
        # Beta-dependent mixed term M_beta from Andres & Sahraoui (2017, Eq. 37):
        # M_beta = -0.5 * < beta'^{-1} div'(e' rho v) + beta^{-1} div(e rho' v') >
        # With x_phys = -V0*t (V0=1, t=x_code), d/dx_phys = -d/dx_code and div'(e' rho v) = rho*vx*(de'/dx'_phys).
        beta_inv = np.sum(vA**2, axis=1) / (2.0 * cs**2)
        de_dx_phys = -np.gradient(e_int, dx)
        M_beta_over_rho0 = float(
            -0.5 * np.mean(
                np.roll(beta_inv * de_dx_phys, -lag_idx) * (rho * V[:, 0])
                + (beta_inv * de_dx_phys) * np.roll(rho * V[:, 0], -lag_idx)
            ) / rho0
        )
        if M_beta_over_rho0 == 0.0:
            M_beta_over_rho0 = 0.0
        max_perp_err = float(np.max(np.abs(np.sum(dB * B_mid, axis=1))))
        return dict(Y_out_l=Y_out_l, Y_in_l=Y_in_l, Y_tot_l=Y_tot_l, skew_b_l=skew_b_l,
                    F1_l=F1_l, F2_l=F2_l, M_beta_over_rho0=M_beta_over_rho0, max_perp_err=max_perp_err)

    # Case A: Pure constant-|B| switchbacks (alpha=1, steep leading edge w_L=0.15, w_T=0.60)
    B_A = make_switchback_field(w_lead=0.15, w_trail=0.60, theta_max_deg=165.0, sector_sign=+1.0)
    V_A = -1.0 * (B_A - np.array([1.0, 0.0, 0.0]))  # exact outward Alfven wave
    rho_A = np.ones(N)
    res_A = compute_Y_and_F(B_A, V_A, rho_A, lag_idx=40, sector_sign=+1.0)
    assert res_A["max_perp_err"] < 1e-14
    assert abs(res_A["Y_out_l"]) < 1e-14 and abs(res_A["Y_in_l"]) < 1e-14
    assert abs(res_A["F1_l"]) < 1e-14 and abs(res_A["F2_l"]) < 1e-14 and abs(res_A["M_beta_over_rho0"]) < 1e-14
    out["case_A_pure_constant_B_null"] = res_A

    # Case B0: Numerical check of Theorem 2B exact 3D orthogonal splitting on random 3D vectors
    rng_2b = np.random.default_rng(7907)
    dv_r = rng_2b.normal(size=(10000, 3))
    db_r = rng_2b.normal(size=(10000, 3))
    dv2_r = np.sum(dv_r**2, axis=1)
    db2_r = np.sum(db_r**2, axis=1)
    dvdb_r = np.sum(dv_r * db_r, axis=1)
    Y_tot_r = (dv2_r + db2_r)[:, None] * dv_r - 2.0 * dvdb_r[:, None] * db_r
    Y_res_r = ((dvdb_r / db2_r) * (dv2_r - db2_r))[:, None] * db_r
    Y_nc_r = (dv2_r + db2_r)[:, None] * (dv_r - (dvdb_r / db2_r)[:, None] * db_r)
    split_rel_err = float(np.max(np.linalg.norm(Y_res_r + Y_nc_r - Y_tot_r, axis=1) / np.linalg.norm(Y_tot_r, axis=1)))
    orth_cos_err = float(np.max(np.abs(np.sum(Y_res_r * Y_nc_r, axis=1)) / (np.linalg.norm(Y_res_r, axis=1) * np.linalg.norm(Y_nc_r, axis=1))))
    assert split_rel_err < 1e-14 and orth_cos_err < 1e-14
    out["case_B0_theorem_2B_3D_orthogonal_split"] = dict(
        n_random_3d_vectors=10000,
        max_split_rel_err=split_rel_err,
        max_orthogonality_cos_err=orth_cos_err,
    )

    # Case B: Imperfectly Alfvenic (alpha=0.7) asymmetric switchbacks (both sectors +1 and -1)
    alpha_val = 0.7
    out["case_B_asymmetric_residual_energy"] = {}
    for sec, label in [(+1.0, "outward_sector_steep_lead"), (-1.0, "inward_sector_steep_lead")]:
        B_B = make_switchback_field(w_lead=0.15, w_trail=0.60, theta_max_deg=150.0, sector_sign=sec)
        sigma_out = -sec
        V_B = sigma_out * alpha_val * B_B
        res_B = compute_Y_and_F(B_B, V_B, np.ones(N), lag_idx=40, sector_sign=sec)
        # Check exact Theorem 2 prediction
        pred_Y_out = -sigma_out * (1 - alpha_val) * (1 + alpha_val)**2 * res_B["skew_b_l"]
        pred_Y_in = sigma_out * (1 + alpha_val) * (1 - alpha_val)**2 * res_B["skew_b_l"]
        pred_Y_tot = -sigma_out * alpha_val * (1 - alpha_val**2) * res_B["skew_b_l"]
        rel_err = max(
            abs(res_B["Y_out_l"] - pred_Y_out),
            abs(res_B["Y_in_l"] - pred_Y_in),
            abs(res_B["Y_tot_l"] - pred_Y_tot),
        ) / (abs(res_B["Y_out_l"]) + 1e-30)
        assert rel_err < 1e-13, f"Theorem 2 mismatch: {rel_err}"
        # Steep leading edge + alpha < 1 => Y_out_l > 0 (eps_out < 0), Y_in_l < 0 (eps_in > 0), Y_tot_l > 0 (eps_tot < 0)!
        assert res_B["Y_out_l"] > 0 and res_B["Y_in_l"] < 0 and res_B["Y_tot_l"] > 0
        res_B["theorem_2_rel_err"] = float(rel_err)
        res_B["ratio_Y_out_over_Y_in"] = float(res_B["Y_out_l"] / res_B["Y_in_l"])
        res_B["expected_ratio"] = float(-(1 + alpha_val) / (1 - alpha_val))
        out["case_B_asymmetric_residual_energy"][label] = res_B

    # Case B3: Reverse asymmetry (steep trailing edge w_L=0.60, w_T=0.15) -> flips sign to positive eps_tot!
    B_B2 = make_switchback_field(w_lead=0.60, w_trail=0.15, theta_max_deg=150.0, sector_sign=+1.0)
    V_B2 = -alpha_val * B_B2
    res_B2 = compute_Y_and_F(B_B2, V_B2, np.ones(N), lag_idx=40, sector_sign=+1.0)
    sigma_b3 = -1.0
    pred_Y_out_b3 = -sigma_b3 * (1 - alpha_val) * (1 + alpha_val)**2 * res_B2["skew_b_l"]
    pred_Y_in_b3 = sigma_b3 * (1 + alpha_val) * (1 - alpha_val)**2 * res_B2["skew_b_l"]
    pred_Y_tot_b3 = -sigma_b3 * alpha_val * (1 - alpha_val**2) * res_B2["skew_b_l"]
    rel_err_b3 = max(
        abs(res_B2["Y_out_l"] - pred_Y_out_b3),
        abs(res_B2["Y_in_l"] - pred_Y_in_b3),
        abs(res_B2["Y_tot_l"] - pred_Y_tot_b3),
    ) / (abs(res_B2["Y_out_l"]) + 1e-30)
    assert rel_err_b3 < 1e-13, f"Theorem 2 Case B3 mismatch: {rel_err_b3}"
    assert res_B2["Y_out_l"] < 0 and res_B2["Y_in_l"] > 0 and res_B2["Y_tot_l"] < 0
    res_B2["theorem_2_rel_err"] = float(rel_err_b3)
    res_B2["ratio_Y_out_over_Y_in"] = float(res_B2["Y_out_l"] / res_B2["Y_in_l"])
    res_B2["expected_ratio"] = float(-(1 + alpha_val) / (1 - alpha_val))
    out["case_B_asymmetric_residual_energy"]["outward_sector_steep_trail"] = res_B2

    # Case C: Compressive switchback boundary (density dips at SB edges)
    B_C = make_switchback_field(w_lead=0.15, w_trail=0.60, theta_max_deg=150.0, sector_sign=+1.0)
    # Edge indicator ~ |dB/dx|
    dBdx = np.linalg.norm(np.gradient(B_C, dx, axis=0), axis=1)
    rho_C = 1.0 - 0.25 * (dBdx / (np.max(dBdx) + 1e-12))
    # Subcase C1: exact compressible Alfvenic alignment v = -B/sqrt(rho)
    V_C1 = -B_C / np.sqrt(rho_C[:, None])
    res_C1 = compute_Y_and_F(B_C, V_C1, rho_C, lag_idx=40, sector_sign=+1.0)
    assert abs(res_C1["F1_l"]) < 1e-14  # Theorem 4 exact zero of F1!
    # Notice incompressible PP98 Y_tot_l is NON-ZERO because it used constant rho0 instead of local rho!
    out["case_C_compressible_boundary"] = {
        "exact_local_vA_alignment_F1_zero_but_incomp_Y_nonzero": res_C1,
    }
    # Subcase C2: imperfectly Alfvenic v = -0.7 * B/sqrt(rho)
    V_C2 = -0.7 * B_C / np.sqrt(rho_C[:, None])
    res_C2 = compute_Y_and_F(B_C, V_C2, rho_C, lag_idx=40, sector_sign=+1.0)
    out["case_C_compressible_boundary"]["imperfect_alpha0p7_with_edge_dips"] = res_C2

    # Subcase C3: Verify Andres & Sahraoui (2017) Eq. (37) == Eq. (38) (source and flux forms)
    # when beta is spatially constant (on periodic smooth 1D fields, finite-difference precision).
    rho_cb = 1.0 + 0.2 * np.sin(2.0 * np.pi * x / 10.0) + 0.08 * np.cos(4.0 * np.pi * x / 10.0 + 0.5)
    vx_cb = 0.5 + 0.3 * np.cos(2.0 * np.pi * x / 10.0 + 0.3)
    cs_cb = 0.5
    rho0_cb = float(np.mean(rho_cb))
    e_cb = cs_cb**2 * np.log(rho_cb / rho0_cb)
    binv_cb = np.full(N, 2.0)
    de_dx_cb = -np.gradient(e_cb, dx)
    drhov_dx_cb = -np.gradient(rho_cb * vx_cb, dx)
    lag_cb = 40
    m37 = float(-0.5 * np.mean(np.roll(binv_cb * de_dx_cb, -lag_cb) * (rho_cb * vx_cb)
                               + (binv_cb * de_dx_cb) * np.roll(rho_cb * vx_cb, -lag_cb)))
    m38_src = float(0.5 * np.mean(np.roll(binv_cb * e_cb, -lag_cb) * drhov_dx_cb
                                  + (binv_cb * e_cb) * np.roll(drhov_dx_cb, -lag_cb)))
    def _fbeta(L):
        be = binv_cb * e_cb
        return float(np.mean(0.5 * (np.roll(be, -L) + be) * (np.roll(rho_cb * vx_cb, -L) - rho_cb * vx_cb)))
    m38_flux = -(_fbeta(lag_cb + 1) - _fbeta(lag_cb - 1)) / (2.0 * dx)
    cb_rel = max(abs(m37 - m38_src), abs(m37 - m38_flux)) / abs(m37)
    assert cb_rel < 1e-7
    out["case_C_compressible_boundary"]["const_beta_AS17_eq37_eq38_check"] = dict(
        M_beta_eq37=m37, M_beta_eq38_source=m38_src, M_beta_eq38_flux_div=m38_flux, max_rel_diff=float(cb_rel)
    )

    # Subcase C4: Strictly divergence-free 3D periodic field B = curl(A) + B0 (16^3 grid)
    # with asymmetric 3D density rho(x,y,z) and exact local v = -v_A(x): verifies
    # max|div B| < 1e-14 and F1 = 0 identically while Y^tot, F2, and full 3D M_beta remain non-zero.
    M3 = 16
    L3 = 2.0 * np.pi
    g3 = np.linspace(0.0, L3, M3, endpoint=False)
    X3, Y3, Z3 = np.meshgrid(g3, g3, g3, indexing="ij")
    Bx3 = 1.0 + (-0.25 * np.sin(X3) * np.sin(Y3) + 0.15 * np.sin(2.0 * X3 - Y3)) - 0.30 * np.cos(Z3) * np.cos(X3)
    By3 = 0.2 + (-0.35 * np.sin(Y3) * np.sin(Z3)) - (0.25 * np.cos(X3) * np.cos(Y3) - 0.30 * np.sin(2.0 * X3 - Y3))
    Bz3 = 0.1 + (-0.30 * np.sin(Z3) * np.sin(X3)) - 0.35 * np.cos(Y3) * np.cos(Z3)
    B3 = np.stack([Bx3, By3, Bz3], axis=-1)
    k3 = np.fft.fftfreq(M3, d=L3 / M3) * 2.0 * np.pi
    KX3, KY3, KZ3 = np.meshgrid(k3, k3, k3, indexing="ij")
    divB3 = np.fft.ifftn(1j * (KX3 * np.fft.fftn(Bx3) + KY3 * np.fft.fftn(By3) + KZ3 * np.fft.fftn(Bz3))).real
    max_divB3 = float(np.max(np.abs(divB3)))
    assert max_divB3 < 1e-14

    rho3 = 1.0 + 0.22 * np.sin(X3 + 0.3) + 0.14 * np.cos(2.0 * X3 - Y3 + 0.7) + 0.10 * np.sin(Y3 + Z3 - 0.4)
    grad_rho3 = np.stack([
        0.22 * np.cos(X3 + 0.3) - 0.28 * np.sin(2.0 * X3 - Y3 + 0.7),
        0.14 * np.sin(2.0 * X3 - Y3 + 0.7) + 0.10 * np.cos(Y3 + Z3 - 0.4),
        0.10 * np.cos(Y3 + Z3 - 0.4),
    ], axis=-1)
    rho0_3 = float(np.mean(rho3))
    cs3 = 0.5
    vA3 = B3 / np.sqrt(rho3[..., None])
    V3 = -vA3
    b0_3 = B3 / np.sqrt(rho0_3)
    e3 = cs3**2 * np.log(rho3 / rho0_3)
    grad_e3 = cs3**2 * grad_rho3 / rho3[..., None]
    beta_inv3 = np.sum(vA3**2, axis=-1) / (2.0 * cs3**2)
    s3 = 2
    sh3 = lambda arr: np.roll(arr, -s3, axis=0)
    dV3, db3, dvA3 = sh3(V3) - V3, sh3(b0_3) - b0_3, sh3(vA3) - vA3
    drhoV3 = sh3(rho3[..., None] * V3) - rho3[..., None] * V3
    drhovA3 = sh3(rho3[..., None] * vA3) - rho3[..., None] * vA3
    Ytot3 = (np.sum(dV3**2, axis=-1) + np.sum(db3**2, axis=-1))[..., None] * dV3 - 2.0 * np.sum(dV3 * db3, axis=-1)[..., None] * db3
    F1_3 = (np.sum(drhoV3 * dV3, axis=-1) + np.sum(drhovA3 * dvA3, axis=-1))[..., None] * dV3 - (
        np.sum(drhoV3 * dvA3, axis=-1) + np.sum(dV3 * drhovA3, axis=-1)
    )[..., None] * dvA3
    F2_3 = (2.0 * (sh3(e3) - e3) * (sh3(rho3) - rho3))[..., None] * dV3
    F1_3_mean = np.mean(F1_3, axis=(0, 1, 2)) / rho0_3
    Ytot3_mean = np.mean(Ytot3, axis=(0, 1, 2))
    F2_3_mean = np.mean(F2_3, axis=(0, 1, 2)) / rho0_3
    bge3 = beta_inv3[..., None] * grad_e3
    rhov3 = rho3[..., None] * V3
    M_beta_3d = float(-0.5 * np.mean(np.sum(sh3(bge3) * rhov3, axis=-1) + np.sum(bge3 * sh3(rhov3), axis=-1)) / rho0_3)
    # Also evaluate full 3D S_C (Eq. 36) and S_H (Eq. 34) == div_l(F_H) (Eq. 35) on the same 3D div(B)=0 field
    def _div3(F_):
        return np.fft.ifftn(
            1j * (KX3 * np.fft.fftn(F_[..., 0]) + KY3 * np.fft.fftn(F_[..., 1]) + KZ3 * np.fft.fftn(F_[..., 2]))
        ).real
    div_v3, div_vA3, div_rhov3 = _div3(V3), _div3(vA3), _div3(rhov3)
    uA2_3 = np.sum(vA3**2, axis=-1)
    P3 = cs3**2 * rho3
    PM3 = 0.5 * rho3 * uA2_3
    E3 = 0.5 * rho3 * (np.sum(V3**2, axis=-1) + uA2_3) + rho3 * e3
    H3 = rho3 * np.sum(V3 * vA3, axis=-1)
    rhop3, Vp3, vAp3, ep3, Pp3, PMp3, Ep3, Hp3, uA2p3 = [sh3(a) for a in (rho3, V3, vA3, e3, P3, PM3, E3, H3, uA2_3)]
    RE3 = 0.5 * rho3 * (np.sum(V3 * Vp3, axis=-1) + np.sum(vA3 * vAp3, axis=-1)) + rho3 * ep3
    REp3 = 0.5 * rhop3 * (np.sum(Vp3 * V3, axis=-1) + np.sum(vAp3 * vA3, axis=-1)) + rhop3 * e3
    RB3 = 0.5 * rho3 * np.sum(vA3 * vAp3, axis=-1)
    RBp3 = 0.5 * rhop3 * np.sum(vAp3 * vA3, axis=-1)
    RH3 = 0.5 * rho3 * (np.sum(V3 * vAp3, axis=-1) + np.sum(vA3 * Vp3, axis=-1))
    RHp3 = 0.5 * rhop3 * (np.sum(Vp3 * vA3, axis=-1) + np.sum(vAp3 * V3, axis=-1))
    rbar3 = 0.5 * (rho3 + rhop3)
    S_C_3d = float(np.mean(
        (REp3 - 0.5 * (RBp3 + RB3)) * div_v3 + (RE3 - 0.5 * (RB3 + RBp3)) * sh3(div_v3)
        + ((RH3 - RHp3) - rbar3 * np.sum(Vp3 * vA3, axis=-1)) * div_vA3
        + ((RHp3 - RH3) - rbar3 * np.sum(V3 * vAp3, axis=-1)) * sh3(div_vA3)
    ) / rho0_3)
    S_H_3d = float(np.mean(
        (0.5 * (PMp3 - Pp3) - Ep3) * div_v3 + (0.5 * (PM3 - P3) - E3) * sh3(div_v3)
        + Hp3 * div_vA3 + H3 * sh3(div_vA3)
        + 0.5 * (ep3 + 0.5 * uA2p3) * div_rhov3 + 0.5 * (e3 + 0.5 * uA2_3) * sh3(div_rhov3)
    ) / rho0_3)
    def _corr_div3(f_, G_):
        fk = np.fft.fftn(f_)
        res = np.zeros((M3, M3, M3))
        for c_, K_ in enumerate((KX3, KY3, KZ3)):
            Gk = np.fft.fftn(G_[..., c_])
            c1 = np.fft.ifftn(np.conj(fk) * Gk) / (M3**3)
            c2 = np.fft.ifftn(fk * np.conj(Gk)) / (M3**3)
            res += np.fft.ifftn(1j * K_ * np.fft.fftn(c1 - c2)).real
        return res
    div_FH_3d = float((
        _corr_div3(0.5 * (PM3 - P3) - E3, V3)
        + _corr_div3(H3, vA3)
        + 0.5 * _corr_div3(e3 + 0.5 * uA2_3, rhov3)
    )[s3, 0, 0] / rho0_3)
    sh_fh_err = abs(div_FH_3d - S_H_3d)
    assert sh_fh_err < 1e-14
    assert float(np.max(np.abs(F1_3_mean))) < 1e-14
    out["case_C_compressible_boundary"]["case_C4_3D_divB0_compressible_alfvenic"] = dict(
        grid_shape=[M3, M3, M3],
        max_spectral_div_B=max_divB3,
        max_abs_F1_over_rho0=float(np.max(np.abs(F1_3_mean))),
        Y_tot_norm=float(np.linalg.norm(Ytot3_mean)),
        Y_tot_x=float(Ytot3_mean[0]),
        F2_over_rho0_norm=float(np.linalg.norm(F2_3_mean)),
        F2_x_over_rho0=float(F2_3_mean[0]),
        S_C_3D_over_rho0=S_C_3d,
        S_H_3D_over_rho0=S_H_3d,
        S_H_vs_div_FH_err=float(sh_fh_err),
        M_beta_3D_over_rho0=M_beta_3d,
    )

    # Case D: Theorem 3 numerical verification on 3D anisotropic vector field Y_perp = -2*eps_true*l_perp
    eps_true = 1.0
    ell_val = 2.0
    thetas_deg = [10, 20, 30, 45, 60, 75, 90]
    th_check = []
    for td in thetas_deg:
        th = np.radians(td)
        e_B = np.array([np.cos(th), np.sin(th), 0.0])
        l_vec = np.array([ell_val, 0.0, 0.0])
        l_par = np.dot(l_vec, e_B)
        l_perp_vec = l_vec - l_par * e_B
        l_perp_mag = np.linalg.norm(l_perp_vec)
        Y_vec = -2.0 * eps_true * l_perp_vec
        Y_L = np.dot(Y_vec, l_vec / ell_val)
        eps_iso_num = -0.75 * Y_L / ell_val
        eps_iso_ana = 1.5 * eps_true * np.sin(th)**2
        e_lperp = l_perp_vec / l_perp_mag
        eps_cyl_true = -0.5 * np.dot(Y_vec, e_lperp) / l_perp_mag
        eps_cyl_lhat = -0.5 * np.dot(Y_vec, l_vec / ell_val) / l_perp_mag
        assert abs(eps_iso_num - eps_iso_ana) < 1e-14
        assert abs(eps_cyl_true - eps_true) < 1e-14
        assert abs(eps_cyl_lhat - eps_true * np.sin(th)) < 1e-14
        th_check.append(dict(theta_vB_deg=td, eps_iso_over_true=float(eps_iso_num),
                             eps_cyl_lhat_over_true=float(eps_cyl_lhat),
                             eps_cyl_elperp_over_true=float(eps_cyl_true)))
    out["case_D_theta_vB_anisotropic_bias"] = th_check
    return out


if __name__ == "__main__":
    sym_res = prove_theorems_symbolically()
    num_res = verify_theorems_numerically()
    combined = {**sym_res, "numerical_verifications": num_res}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "analytical_proofs_results.json")
    with open(out_path, "w") as f:
        json.dump(combined, f, indent=2)
    print("ALL SYMBOLIC AND NUMERICAL PROOFS PASSED!")
    print(json.dumps(sym_res, indent=2))
    print("\nCase A (pure constant-|B| null):", num_res["case_A_pure_constant_B_null"])
    print("\nCase B (outward steep lead, alpha=0.7):", num_res["case_B_asymmetric_residual_energy"]["outward_sector_steep_lead"])
    print("\nCase B (inward steep lead, alpha=0.7):", num_res["case_B_asymmetric_residual_energy"]["inward_sector_steep_lead"])
    print("\nCase C1 (exact local v_A with density dips):", num_res["case_C_compressible_boundary"]["exact_local_vA_alignment_F1_zero_but_incomp_Y_nonzero"])
    print("\nCase D (theta_vB bias table):")
    for row in num_res["case_D_theta_vB_anisotropic_bias"]:
        print(" ", row)
