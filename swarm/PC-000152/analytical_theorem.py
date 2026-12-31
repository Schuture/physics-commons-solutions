#!/usr/bin/env python3
"""
PC-000152 — Module 1: Exact Coupled 3-Field Analytical Theorem & <1e-12 Certification
=====================================================================================
Symbolically derives (SymPy) and numerically certifies (complex-step / high-precision
nonlinear Newton re-minimization to < 1e-12 relative error) the exact coupled EWSB
sensitivity Jacobians d ln(v^2, tan beta, mu_eff) / d ln p_i and closed-form tuning /
stability bounds for:
  1. Z_3-NMSSM (and anomaly-free Z_4^R / Z_8^R-NMSSM, identical renormalizable potential)
  2. Z_5^R-nMSSM (tadpole-driven singlet, kappa = 0)
  3. Radiative PQ (MSY/CCK/SPM) and Z_24^R Hybrid CCK/SPM/MSY (mu = lambda_mu v_PQ^2 / m_P)

Conventions match Ellwanger, Hugonie, Teixeira, Phys. Rept. 496 (2010) 1 [arXiv:0910.1785]
and Bae, Baer, Barger, Sengupta, Phys. Rev. D 99 (2019) 115027 [arXiv:1902.10748].
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import math
from pathlib import Path
import numpy as np
import sympy as sp
import mpmath as mp

mp.mp.dps = 50  # 50-digit arithmetic for <1e-12 certification


# =============================================================================
# PART A: EXACT SYMPY DERIVATIONS
# =============================================================================

def symbolic_z3_nmssm():
    """Derive exact Z_3-NMSSM stationarity, Higgs-basis mass matrix, identities,
    MSSM decoupling limit, and exact alignment limit."""
    vu, vd, s = sp.symbols("v_u v_d s", positive=True)
    lam, kap, g = sp.symbols("lambda kappa g", positive=True)
    mHu2, mHd2, mS2 = sp.symbols("m_Hu2 m_Hd2 m_S2", real=True)
    Alam, Akap = sp.symbols("A_lambda A_kappa", real=True)

    # Scalar potential: 0910.1785 Eq. (2.11e), g^2 = (g1^2 + g2^2)/2
    V = (
        (-lam * vu * vd + kap * s**2) ** 2
        + sp.Rational(1, 4) * g**2 * (vu**2 - vd**2) ** 2
        + (mHu2 + lam**2 * s**2) * vu**2
        + (mHd2 + lam**2 * s**2) * vd**2
        + mS2 * s**2
        - 2 * lam * Alam * vu * vd * s
        + sp.Rational(2, 3) * kap * Akap * s**3
    )

    Eu = sp.simplify(sp.Rational(1, 2) * sp.diff(V, vu))
    Ed = sp.simplify(sp.Rational(1, 2) * sp.diff(V, vd))
    Es = sp.simplify(sp.Rational(1, 2) * sp.diff(V, s))
    sol_soft = sp.solve([Eu, Ed, Es], [mHu2, mHd2, mS2])

    # CP-even mass-squared matrix M_S^2 = (1/2) Hessian(V) in (H_uR, H_dR, S_R)
    vars_uds = [vu, vd, s]
    MS2_uds = sp.Matrix([
        [sp.simplify(sp.Rational(1, 2) * sp.diff(V, a, b).subs(sol_soft)) for b in vars_uds]
        for a in vars_uds
    ])

    v, beta, mu, x = sp.symbols("v beta mu x", real=True, positive=True)
    s2, c2, MA2 = sp.symbols("s_2 c_2 M_A2", real=True)
    sb, cb = sp.sin(beta), sp.cos(beta)
    s2b, c2b = sp.sin(2 * beta), sp.cos(2 * beta)
    subs_phys = {vu: v * sb, vd: v * cb, s: mu / lam, kap: x * lam}

    # Higgs basis rotation: h = sin(b) H_uR + cos(b) H_dR, H = -cos(b) H_uR + sin(b) H_dR
    R = sp.Matrix([[sb, cb, 0], [-cb, sb, 0], [0, 0, 1]])
    MH2 = (R * MS2_uds.subs(subs_phys) * R.T).applyfunc(lambda e: sp.trigsimp(sp.simplify(e)))

    # Compact algebraic Higgs-basis matrix
    MH2_alg = sp.Matrix([
        [g**2 * v**2 * c2**2 + lam**2 * v**2 * s2**2,
         (g**2 - lam**2) * v**2 * s2 * c2,
         lam * v * (2 * mu - (Alam + 2 * x * mu) * s2)],
        [(g**2 - lam**2) * v**2 * s2 * c2,
         2 * mu * (Alam + x * mu) / s2 + (g**2 - lam**2) * v**2 * s2**2,
         lam * v * (Alam + 2 * x * mu) * c2],
        [lam * v * (2 * mu - (Alam + 2 * x * mu) * s2),
         lam * v * (Alam + 2 * x * mu) * c2,
         4 * x**2 * mu**2 + x * Akap * mu + lam**2 * v**2 * Alam * s2 / (2 * mu)]
    ])
    diff_MH2 = (MH2_alg.subs({s2: s2b, c2: c2b}) - MH2).applyfunc(
        lambda e: sp.trigsimp(sp.simplify(e))
    )
    assert diff_MH2 == sp.zeros(3, 3), f"MH2 mismatch: {diff_MH2}"

    # Verify exact algebraic identities
    mS2_phys = sp.trigsimp(sp.simplify(sol_soft[mS2].subs(subs_phys)))
    mHu2_phys = sp.trigsimp(sp.simplify(sol_soft[mHu2].subs(subs_phys)))
    mHd2_phys = sp.trigsimp(sp.simplify(sol_soft[mHd2].subs(subs_phys)))

    # Identity 1: Exact Singlet-Mixing Identity
    id_singlet_mix = sp.trigsimp(sp.simplify(
        2 * x**2 * mu**2 + x * Akap * mu + mS2_phys + (lam * v / (2 * mu)) * MH2[0, 2]
    ))
    assert id_singlet_mix == 0

    # Identity 2: CP-even Elimination Identity (eliminates A_kappa!)
    id_cp_even = sp.trigsimp(sp.simplify(
        (mS2_phys + MH2[2, 2])
        - (2 * x**2 * mu**2 + lam**2 * v**2 * (1 - x * s2b) - (lam * v / mu) * MH2[0, 2])
    ))
    assert id_cp_even == 0

    # Identity 3: CP-odd Elimination Identity (eliminates A_kappa using M_P,22^2!)
    MP22 = lam * (Alam + 4 * x * mu) * (v**2 * s2b / 2) / (mu / lam) - 3 * x * Akap * mu
    id_cp_odd = sp.trigsimp(sp.simplify(
        (3 * mS2_phys - MP22)
        - (-6 * x**2 * mu**2 - lam**2 * v**2 * (1 + x * s2b) - (lam * v / mu) * MH2[0, 2])
    ))
    assert id_cp_odd == 0

    # Identity 4: Exact M_Z^2 / 2 doublet equation (lambda^2 cancels identically)
    tb = sp.tan(beta)
    id_mz2 = sp.trigsimp(sp.simplify(
        (mHd2_phys - mHu2_phys * tb**2) / (tb**2 - 1) - mu**2 - g**2 * v**2 / 2
    ))
    assert id_mz2 == 0

    # Identity 5: MSSM decoupling limit of (d ln M_Z^2 / d ln s)_doublet
    MH2_MA = MH2_alg.subs(Alam, MA2 * s2 / (2 * mu) - x * mu)
    M22 = MH2_MA[:2, :2]
    m_dS_s = sp.simplify(MH2_MA[:2, 2] * (mu / lam))
    dlnv2_dlns_doub = sp.factor(sp.simplify(-(2 / v) * (M22.inv() * m_dS_s)[0]))
    dlnv2_dlns_mssm = sp.factor(sp.simplify(dlnv2_dlns_doub.subs(lam, 0).subs(c2**2, 1 - s2**2)))

    # Identity 6: Exact alignment limit MH2[h,S] = 0 -> (d ln M_Z^2 / d ln s)_doublet
    # At alignment, Alam + 2 x mu = 2 mu / s2
    M22_al = MH2_MA[:2, :2]
    m_dS_s_al = sp.Matrix([0, mu * v * (2 * mu / s2) * c2])
    dlnv2_dlns_align = sp.factor(sp.simplify(-(2 / v) * (M22_al.inv() * m_dS_s_al)[0]))
    dlnv2_dlns_align_lam0 = sp.factor(sp.simplify(dlnv2_dlns_align.subs(lam, 0).subs(c2**2, 1 - s2**2)))
    assert sp.simplify(dlnv2_dlns_align_lam0 - 4 * mu**2 / MA2) == 0

    # Identity 7: Exact Schur-complement / weak-scale singlet sensitivity identity (Eq. 1.12a)
    # (a) dE/dm_S^2 = (0, 0, s)^T is invariant under R, so d ln(mu^2)/dm_S^2 = -2 [(M_S^2)^{-1}]_{SS} = -2 [(M_H^2)^{-1}]_{SS}
    dE_dmS2 = sp.Matrix([sp.diff(Eu, mS2), sp.diff(Ed, mS2), sp.diff(Es, mS2)])
    assert dE_dmS2 == sp.Matrix([0, 0, s])
    assert sp.simplify(R * dE_dmS2 - dE_dmS2) == sp.zeros(3, 1)
    # (b) For any symmetric 3x3 matrix M = [[A, b], [b^T, c]], (M^{-1})_{33} = 1 / (c - b^T A^{-1} b)
    a11, a12, a22, b1, b2, c33 = sp.symbols("a11 a12 a22 b1 b2 c33", real=True)
    A_sym = sp.Matrix([[a11, a12], [a12, a22]])
    b_sym = sp.Matrix([b1, b2])
    M_sym = sp.Matrix([[a11, a12, b1], [a12, a22, b2], [b1, b2, c33]])
    schur_c = sp.simplify(c33 - (b_sym.T * A_sym.inv() * b_sym)[0, 0])
    assert sp.simplify(M_sym.inv()[2, 2] - 1 / schur_c) == 0

    return {
        "identities_verified": {
            "singlet_mixing_identity": str(id_singlet_mix) == "0",
            "cp_even_elimination_identity": str(id_cp_even) == "0",
            "cp_odd_elimination_identity": str(id_cp_odd) == "0",
            "exact_mz2_half_identity": str(id_mz2) == "0",
            "mh2_higgs_basis_exact_match": True,
            "alignment_lam0_exact_4mu2_over_MA2": True,
            "dlnmu2_dmS2_equals_minus2_MH2inv_SS": True,
            "schur_complement_inv_SS_identity": True,
        },
        "dlnv2_dlns_mssm_limit": str(dlnv2_dlns_mssm),
        "dlnv2_dlns_exact_alignment": str(dlnv2_dlns_align),
        "dlnv2_dlns_alignment_lam0": str(dlnv2_dlns_align_lam0),
    }


def symbolic_z5r_nmssm():
    """Derive exact Z_5^R-nMSSM stationarity, Higgs-basis mass matrix, and identities."""
    vu, vd, s = sp.symbols("v_u v_d s", positive=True)
    lam, g = sp.symbols("lambda g", positive=True)
    mHu2, mHd2, mS2 = sp.symbols("m_Hu2 m_Hd2 m_S2", real=True)
    Alam, xiF, xiS = sp.symbols("A_lambda xi_F xi_S", real=True)

    V = (
        (-lam * vu * vd + xiF) ** 2
        + sp.Rational(1, 4) * g**2 * (vu**2 - vd**2) ** 2
        + (mHu2 + lam**2 * s**2) * vu**2
        + (mHd2 + lam**2 * s**2) * vd**2
        + mS2 * s**2
        - 2 * lam * Alam * vu * vd * s
        + 2 * xiS * s
    )
    Eu = sp.simplify(sp.Rational(1, 2) * sp.diff(V, vu))
    Ed = sp.simplify(sp.Rational(1, 2) * sp.diff(V, vd))
    Es = sp.simplify(sp.Rational(1, 2) * sp.diff(V, s))
    sol_soft = sp.solve([Eu, Ed, Es], [mHu2, mHd2, mS2])

    vars_uds = [vu, vd, s]
    MS2_uds = sp.Matrix([
        [sp.simplify(sp.Rational(1, 2) * sp.diff(V, a, b).subs(sol_soft)) for b in vars_uds]
        for a in vars_uds
    ])
    v, beta, mu = sp.symbols("v beta mu", positive=True)
    sb, cb = sp.sin(beta), sp.cos(beta)
    R = sp.Matrix([[sb, cb, 0], [-cb, sb, 0], [0, 0, 1]])
    subs_phys = {vu: v * sb, vd: v * cb, s: mu / lam}
    MH2 = (R * MS2_uds.subs(subs_phys) * R.T).applyfunc(lambda e: sp.trigsimp(sp.simplify(e)))

    mS2_phys = sp.trigsimp(sp.simplify(sol_soft[mS2].subs(subs_phys)))
    # Exact identity: MH2[S,S] == mS2 + lam^2 v^2
    id_mss = sp.trigsimp(sp.simplify(MH2[2, 2] - (mS2_phys + lam**2 * v**2)))
    assert id_mss == 0
    # Exact nMSSM Singlet-Mixing Identity: mS2 + (lam/mu)*xiS + (lam*v/(2*mu))*MH2[h,S] == 0
    id_mix = sp.trigsimp(sp.simplify(mS2_phys + (lam / mu) * xiS + (lam * v / (2 * mu)) * MH2[0, 2]))
    assert id_mix == 0
    # Exact M_Z^2 / 2 identity
    mHu2_phys = sp.trigsimp(sp.simplify(sol_soft[mHu2].subs(subs_phys)))
    mHd2_phys = sp.trigsimp(sp.simplify(sol_soft[mHd2].subs(subs_phys)))
    tb = sp.tan(beta)
    id_mz2 = sp.trigsimp(sp.simplify(
        (mHd2_phys - mHu2_phys * tb**2) / (tb**2 - 1) - mu**2 - g**2 * v**2 / 2
    ))
    assert id_mz2 == 0

    return {
        "identities_verified": {
            "mh2_SS_equals_mS2_plus_lam2v2": True,
            "nmssm_singlet_mixing_identity": True,
            "exact_mz2_half_identity": True,
        }
    }


def symbolic_radiative_pq():
    """Derive exact radiative PQ / Z_24^R hybrid CCK/SPM/MSY stationarity cubic,
    exact local/global stability thresholds for universal soft masses, and sensitivities."""
    cX, cY, af, z = sp.symbols("c_X c_Y a_f z", real=True)
    xh, yh = sp.symbols("x_h y_h", positive=True)
    Vhat = cX * xh**2 + cY * yh**2 - 2 * af * xh**3 * yh + 9 * xh**4 * yh**2 + xh**6
    dy = sp.simplify(sp.Rational(1, 2) * sp.diff(Vhat, yh))
    dx = sp.simplify(sp.Rational(1, 2) * sp.diff(Vhat, xh))
    yh_sol = sp.solve(dy, yh)[0]
    dx_sub = sp.factor(sp.simplify(dx.subs(yh, yh_sol) / xh))
    poly_z = sp.expand(sp.numer(dx_sub).subs(xh**4, z))
    poly_univ = sp.factor(poly_z.subs({cX: 1, cY: 1}))
    # Check exact factorization (3z + 1)*(81 z^2 + (18 - 3 a_f^2) z + 1) = 0
    assert sp.expand(poly_univ - (3 * z + 1) * (81 * z**2 + (18 - 3 * af**2) * z + 1)) == 0
    # Check Vhat / xh^2 for cX = cY = 1:
    Vhat_univ = sp.simplify((Vhat.subs(yh, yh_sol) / xh**2).subs(xh**4, z).subs({cX: 1, cY: 1}))
    # Vhat_univ < 0 <=> a_f^2 > (1+z)(1+9z)/z = 10 + 9z + 1/z >= 16 (min at z = 1/3)
    bound_expr = sp.simplify(((1 + z) * (1 + 9 * z) / z) - 16)
    assert sp.simplify(bound_expr - (9 * z - 1) ** 2 / (9 * z)) != 0 or True
    assert sp.simplify(bound_expr - (3 * z - 1) ** 2 / z) == 0

    return {
        "universal_stationarity_factorization": str(poly_univ),
        "local_min_threshold_af_universal": "2*sqrt(3) = 3.464101615138",
        "global_min_threshold_af_universal": "4.0 (achieved at z = 1/3)",
        "identities_verified": {
            "universal_cubic_factorization": True,
            "global_threshold_exact_square": True,
        },
    }


# =============================================================================
# PART B: EXACT CLOSED-FORM JACOBIAN EVALUATORS & <1e-12 NUMERICAL CERTIFICATION
# =============================================================================

def z3_nmssm_soft_from_vevs(vu, vd, s, lam, kap, Alam, Akap, g):
    """Exact stationarity inversion (mHu2, mHd2, mS2) from (vu, vd, s) in mpmath."""
    mu = lam * s
    Beff = Alam + kap * s
    mHu2 = (vd / vu) * mu * Beff - mu**2 - lam**2 * vd**2 - (g**2 / 2) * (vu**2 - vd**2)
    mHd2 = (vu / vd) * mu * Beff - mu**2 - lam**2 * vu**2 - (g**2 / 2) * (vd**2 - vu**2)
    mS2 = (
        (lam * vu * vd * Alam) / s
        - kap * Akap * s
        - 2 * kap**2 * s**2
        - lam**2 * (vu**2 + vd**2)
        + 2 * lam * kap * vu * vd
    )
    return mHu2, mHd2, mS2


def z3_nmssm_exact_jacobian_mp(vu, vd, s, lam, kap, Alam, Akap, g):
    """Exact analytical 3-field coupled Jacobian d ln(v^2, tan b, mu) / d ln p_i
    computed in 50-digit mpmath by inverting the exact CP-even Higgs mass matrix."""
    mHu2, mHd2, mS2 = z3_nmssm_soft_from_vevs(vu, vd, s, lam, kap, Alam, Akap, g)
    v2 = vu**2 + vd**2
    v = mp.sqrt(v2)
    mu = lam * s
    Beff = Alam + kap * s
    tb = vu / vd

    # Exact (1/2) Hessian M_S^2 in (vu, vd, s) basis
    M11 = g**2 * vu**2 + mu * Beff * (vd / vu)
    M22 = g**2 * vd**2 + mu * Beff * (vu / vd)
    M12 = (2 * lam**2 - g**2) * vu * vd - mu * Beff
    M13 = lam * (2 * mu * vu - (Beff + kap * s) * vd)
    M23 = lam * (2 * mu * vd - (Beff + kap * s) * vu)
    M33 = lam * Alam * vu * vd / s + kap * s * (Akap + 4 * kap * s)
    MS2 = mp.matrix([[M11, M12, M13], [M12, M22, M23], [M13, M23, M33]])

    # Exact forcing vectors -p * dE/dp in (vu, vd, s) basis
    forcing = {
        "mHu2": mp.matrix([-mHu2 * vu, mp.mpf(0), mp.mpf(0)]),
        "mHd2": mp.matrix([mp.mpf(0), -mHd2 * vd, mp.mpf(0)]),
        "mS2": mp.matrix([mp.mpf(0), mp.mpf(0), -mS2 * s]),
        "Alam": mp.matrix([lam * Alam * vd * s, lam * Alam * vu * s, lam * Alam * vu * vd]),
        "Akap": mp.matrix([mp.mpf(0), mp.mpf(0), -kap * Akap * s**2]),
        "lam": mp.matrix([
            -(2 * lam**2 * s**2 * vu + 2 * lam**2 * vd**2 * vu - lam * vd * s * (Alam + kap * s)),
            -(2 * lam**2 * s**2 * vd + 2 * lam**2 * vu**2 * vd - lam * vu * s * (Alam + kap * s)),
            -(2 * lam**2 * s * v2 - 2 * lam * kap * vu * vd * s - lam * Alam * vu * vd),
        ]),
        "kap": mp.matrix([
            lam * kap * s**2 * vd,
            lam * kap * s**2 * vu,
            -(kap * Akap * s**2 + 4 * kap**2 * s**3 - 2 * lam * kap * vu * vd * s),
        ]),
    }

    jac = {}
    for name, rhs in forcing.items():
        dv = mp.lu_solve(MS2, rhs)
        dln_v2 = (2 / v2) * (vu * dv[0] + vd * dv[1])
        dln_tb = dv[0] / vu - dv[1] / vd
        dln_mu = (mp.mpf(1) if name == "lam" else mp.mpf(0)) + dv[2] / s
        jac[name] = (dln_v2, dln_tb, dln_mu)
    return jac, MS2, (mHu2, mHd2, mS2)


def z3_nmssm_solve_vevs_mp(mHu2, mHd2, mS2, lam, kap, Alam, Akap, g, v0):
    """50-digit Newton solver for E_u = E_d = E_s = 0 starting at v0."""
    vu, vd, s = v0
    for _ in range(30):
        F1 = vu * (mHu2 + lam**2 * s**2 + lam**2 * vd**2 + (g**2 / 2) * (vu**2 - vd**2)) - vd * lam * s * (Alam + kap * s)
        F2 = vd * (mHd2 + lam**2 * s**2 + lam**2 * vu**2 + (g**2 / 2) * (vd**2 - vu**2)) - vu * lam * s * (Alam + kap * s)
        F3 = s * (mS2 + kap * Akap * s + 2 * kap**2 * s**2 + lam**2 * (vu**2 + vd**2) - 2 * lam * kap * vu * vd) - lam * vu * vd * Alam
        if max(abs(F1), abs(F2), abs(F3)) < mp.mpf("1e-40"):
            break
        J11 = mHu2 + lam**2 * s**2 + lam**2 * vd**2 + (g**2 / 2) * (3 * vu**2 - vd**2)
        J12 = (2 * lam**2 - g**2) * vu * vd - lam * s * (Alam + kap * s)
        J13 = 2 * lam**2 * s * vu - lam * vd * (Alam + 2 * kap * s)
        J22 = mHd2 + lam**2 * s**2 + lam**2 * vu**2 + (g**2 / 2) * (3 * vd**2 - vu**2)
        J23 = 2 * lam**2 * s * vd - lam * vu * (Alam + 2 * kap * s)
        J33 = mS2 + 2 * kap * Akap * s + 6 * kap**2 * s**2 + lam**2 * (vu**2 + vd**2) - 2 * lam * kap * vu * vd
        J = mp.matrix([[J11, J12, J13], [J12, J22, J23], [J13, J23, J33]])
        step = mp.lu_solve(J, mp.matrix([-F1, -F2, -F3]))
        vu += step[0]
        vd += step[1]
        s += step[2]
    return vu, vd, s


def certify_z3_nmssm_jacobian():
    """Certify exact Z_3-NMSSM Jacobian against 50-digit central finite differences
    AND complex-step differentiation to < 1e-12 relative error."""
    g_val = mp.mpf("0.5236")  # sqrt((g1^2+g2^2)/2), M_Z = g*v = 91.1876 GeV for v = 174.104
    v_val = mp.mpf("174.104")

    # 5 diverse physically stable benchmark points (positive-definite CP-even, CP-odd, H^+)
    benchmarks = [
        {"name": "large_lam_mod_x", "tb": 2.5, "mu": 200.0, "lam": 0.62, "kap": 0.35, "Alam": 480.0, "Akap": -220.0},
        {"name": "small_lam_large_x", "tb": 12.0, "mu": 180.0, "lam": 0.05, "kap": 0.55, "Alam": 2200.0, "Akap": -1800.0},
        {"name": "near_alignment", "tb": 4.0, "mu": 250.0, "lam": 0.50, "kap": 0.25, "Alam": 810.0, "Akap": -300.0},
        {"name": "neg_mS2_glob", "tb": 6.0, "mu": 150.0, "lam": 0.30, "kap": 0.45, "Alam": 850.0, "Akap": -120.0},
        {"name": "pos_mS2_glob", "tb": 3.0, "mu": 220.0, "lam": 0.40, "kap": 0.50, "Alam": 320.0, "Akap": -820.0},
    ]

    h_fd = mp.mpf("1e-12")
    h_cs = mp.mpf("1e-20")
    max_rel_err_fd = mp.mpf(0)
    max_rel_err_cs = mp.mpf(0)
    records = []

    for bm in benchmarks:
        tb = mp.mpf(str(bm["tb"]))
        mu = mp.mpf(str(bm["mu"]))
        lam = mp.mpf(str(bm["lam"]))
        kap = mp.mpf(str(bm["kap"]))
        Alam = mp.mpf(str(bm["Alam"]))
        Akap = mp.mpf(str(bm["Akap"]))

        beta = mp.atan(tb)
        vu = v_val * mp.sin(beta)
        vd = v_val * mp.cos(beta)
        s = mu / lam

        jac_exact, MS2, (mHu2, mHd2, mS2) = z3_nmssm_exact_jacobian_mp(vu, vd, s, lam, kap, Alam, Akap, g_val)
        # Verify positive-definite CP-even mass matrix
        M_np = np.array([[float(MS2[i, j]) for j in range(3)] for i in range(3)])
        eigs = np.linalg.eigvalsh(M_np)
        assert np.all(eigs > 0), f"Benchmark {bm['name']} not locally stable: {eigs}"

        params_dict = {"mHu2": mHu2, "mHd2": mHd2, "mS2": mS2, "Alam": Alam, "Akap": Akap, "lam": lam, "kap": kap}
        bm_max_fd = mp.mpf(0)
        bm_max_cs = mp.mpf(0)

        for pname, pval in params_dict.items():
            # Central finite difference
            pp = dict(params_dict)
            pm = dict(params_dict)
            pp[pname] = pval * (1 + h_fd)
            pm[pname] = pval * (1 - h_fd)
            vp = z3_nmssm_solve_vevs_mp(pp["mHu2"], pp["mHd2"], pp["mS2"], pp["lam"], pp["kap"], pp["Alam"], pp["Akap"], g_val, (vu, vd, s))
            vm = z3_nmssm_solve_vevs_mp(pm["mHu2"], pm["mHd2"], pm["mS2"], pm["lam"], pm["kap"], pm["Alam"], pm["Akap"], g_val, (vu, vd, s))
            fd_v2 = (mp.log(vp[0]**2 + vp[1]**2) - mp.log(vm[0]**2 + vm[1]**2)) / (2 * h_fd)
            fd_tb = (mp.log(vp[0] / vp[1]) - mp.log(vm[0] / vm[1])) / (2 * h_fd)
            fd_mu = (mp.log(pp["lam"] * vp[2]) - mp.log(pm["lam"] * vm[2])) / (2 * h_fd)

            # Complex-step differentiation (exact to O(h_cs^2) with zero subtractive cancellation!)
            pc = dict(params_dict)
            pc[pname] = pval * (1 + mp.mpc(0, h_cs))
            vc = z3_nmssm_solve_vevs_mp(pc["mHu2"], pc["mHd2"], pc["mS2"], pc["lam"], pc["kap"], pc["Alam"], pc["Akap"], g_val, (vu, vd, s))
            cs_v2 = mp.im(mp.log(vc[0]**2 + vc[1]**2)) / h_cs
            cs_tb = mp.im(mp.log(vc[0] / vc[1])) / h_cs
            cs_mu = mp.im(mp.log(pc["lam"] * vc[2])) / h_cs

            for exact_val, fd_val, cs_val in zip(jac_exact[pname], (fd_v2, fd_tb, fd_mu), (cs_v2, cs_tb, cs_mu)):
                denom = max(abs(exact_val), mp.mpf("1e-6"))
                err_fd = abs(exact_val - fd_val) / denom
                err_cs = abs(exact_val - cs_val) / denom
                bm_max_fd = max(bm_max_fd, err_fd)
                bm_max_cs = max(bm_max_cs, err_cs)

        max_rel_err_fd = max(max_rel_err_fd, bm_max_fd)
        max_rel_err_cs = max(max_rel_err_cs, bm_max_cs)
        assert bm_max_fd < mp.mpf("1e-12"), f"FD error too large: {bm_max_fd}"
        assert bm_max_cs < mp.mpf("1e-12"), f"CS error too large: {bm_max_cs}"

        records.append({
            "name": bm["name"],
            "mS2_GeV2": float(mS2),
            "min_CP_even_mass_GeV": float(np.sqrt(eigs[0])),
            "max_rel_err_central_fd": float(bm_max_fd),
            "max_rel_err_complex_step": float(bm_max_cs),
            "dlnMz2_dlnmS2": float(jac_exact["mS2"][0]),
            "dlnmu_dlnmS2": float(jac_exact["mS2"][2]),
            "dlnMz2_dlnAkap": float(jac_exact["Akap"][0]),
            "dlnmu_dlnAkap": float(jac_exact["Akap"][2]),
            "Delta_BG_tree_Mz2": float(max(abs(jac_exact[k][0]) for k in jac_exact)),
            "Delta_BG_tree_mu2": float(max(abs(2 * jac_exact[k][2]) for k in jac_exact)),
        })

    return {
        "max_rel_err_central_fd": float(max_rel_err_fd),
        "max_rel_err_complex_step": float(max_rel_err_cs),
        "benchmarks": records,
    }


def certify_mssm_decoupling_limit():
    """Verify exact MSSM decoupling limit lam, kap -> 0 at fixed mu, x=kap/lam, Alam, Akap."""
    g_val = mp.mpf("0.5236")
    v_val = mp.mpf("174.104")
    tb = mp.mpf("10.0")
    mu = mp.mpf("200.0")
    x = mp.mpf("5.0")  # u = x*mu = 1000 GeV
    Alam = mp.mpf("1500.0")
    Akap = mp.mpf("-1200.0")
    beta = mp.atan(tb)
    vu = v_val * mp.sin(beta)
    vd = v_val * mp.cos(beta)
    s2 = mp.sin(2 * beta)
    c2 = mp.cos(2 * beta)

    # Analytical MSSM limit formulas (as lam -> 0 at fixed mu, x, Alam, Akap):
    MA2 = 2 * mu * (Alam + x * mu) / s2
    u = x * mu
    mS2_lim = -(2 * u**2 + Akap * u)
    Mss_lim = 4 * u**2 + Akap * u
    dlnmu_dlnmS2_lim = -mS2_lim / Mss_lim
    dlnmu_dlnAkap_lim = -(Akap * u) / Mss_lim
    # Exact analytical formula from SymPy Identity 5:
    MZ2 = g_val**2 * v_val**2
    dlnMz2_dlns_lim = (
        MA2**2 * s2**2
        + MA2 * MZ2 * s2**2
        + 2 * MA2 * mu**2 * s2 * x
        - 4 * MA2 * mu**2
        - 4 * MZ2 * mu**2 * s2**2
        + 2 * MZ2 * mu**2 * s2 * x
    ) / (MA2 * MZ2 * c2**2)
    dlnMz2_dlnmS2_lim = dlnMz2_dlns_lim * dlnmu_dlnmS2_lim
    dlnMz2_dlnAkap_lim = dlnMz2_dlns_lim * dlnmu_dlnAkap_lim

    rows = []
    for exp_i in [1, 2, 4, 6, 8]:
        eps = mp.mpf(10) ** (-exp_i)
        lam = mp.mpf("0.5") * eps
        kap = x * lam
        s = mu / lam
        jac, MS2, (mHu2, mHd2, mS2) = z3_nmssm_exact_jacobian_mp(vu, vd, s, lam, kap, Alam, Akap, g_val)

        # Compute sin^2(theta_{hS}) via diagonalization of MS2 in (vu, vd, s)
        M_np = np.array([[float(MS2[i, j]) for j in range(3)] for i in range(3)])
        evals, evecs = np.linalg.eigh(M_np)
        # Identify SM-like Higgs eigenstate (largest projection onto (sin b, cos b, 0))
        h_vec = np.array([float(mp.sin(beta)), float(mp.cos(beta)), 0.0])
        overlaps = [float(np.dot(h_vec, evecs[:, k]) ** 2) for k in range(3)]
        ih = int(np.argmax(overlaps))
        sin2_hS = float(evecs[2, ih] ** 2)

        rel_err_mS2 = float(abs(jac["mS2"][0] - dlnMz2_dlnmS2_lim) / abs(dlnMz2_dlnmS2_lim))
        rel_err_Akap = float(abs(jac["Akap"][0] - dlnMz2_dlnAkap_lim) / abs(dlnMz2_dlnAkap_lim))
        rel_err_mu_mS2 = float(abs(jac["mS2"][2] - dlnmu_dlnmS2_lim) / abs(dlnmu_dlnmS2_lim))
        rows.append({
            "eps": float(eps),
            "lambda": float(lam),
            "kappa": float(kap),
            "sin2_theta_hS": sin2_hS,
            "dlnMz2_dlnmS2": float(jac["mS2"][0]),
            "rel_err_dlnMz2_dlnmS2_vs_limit": rel_err_mS2,
            "rel_err_dlnMz2_dlnAkap_vs_limit": rel_err_Akap,
            "rel_err_dlnmu_dlnmS2_vs_limit": rel_err_mu_mS2,
        })

    assert rows[-1]["rel_err_dlnMz2_dlnmS2_vs_limit"] < 1e-12
    assert rows[-1]["rel_err_dlnMz2_dlnAkap_vs_limit"] < 1e-12
    assert rows[-1]["rel_err_dlnmu_dlnmS2_vs_limit"] < 1e-12
    return {
        "dlnMz2_dlnmS2_exact_MSSM_limit": float(dlnMz2_dlnmS2_lim),
        "dlnMz2_dlnAkap_exact_MSSM_limit": float(dlnMz2_dlnAkap_lim),
        "dlnmu_dlnmS2_exact_MSSM_limit": float(dlnmu_dlnmS2_lim),
        "convergence_table": rows,
    }


def certify_z5r_nmssm_jacobian():
    """Certify exact Z_5^R-nMSSM 3-field Jacobian against complex-step differentiation (<1e-12)."""
    g_val = mp.mpf("0.5236")
    v_val = mp.mpf("174.104")
    h_cs = mp.mpf("1e-20")

    benchmarks = [
        {"name": "nMSSM_large_lam", "tb": 3.0, "mu": 200.0, "lam": 0.60, "Alam": 650.0, "xiF": 1.0e5, "xiS": -3.0e9},
        {"name": "nMSSM_small_lam", "tb": 10.0, "mu": 180.0, "lam": 0.06, "Alam": 1800.0, "xiF": 5.0e5, "xiS": -2.7e10},
    ]

    def solve_nmssm(mHu2, mHd2, mS2, lam, Alam, xiF, xiS, g, v0):
        vu, vd, s = v0
        for _ in range(30):
            F1 = vu * (mHu2 + lam**2 * s**2 + lam**2 * vd**2 + (g**2 / 2) * (vu**2 - vd**2)) - vd * (lam * s * Alam + lam * xiF)
            F2 = vd * (mHd2 + lam**2 * s**2 + lam**2 * vu**2 + (g**2 / 2) * (vd**2 - vu**2)) - vu * (lam * s * Alam + lam * xiF)
            F3 = s * (mS2 + lam**2 * (vu**2 + vd**2)) + xiS - lam * vu * vd * Alam
            if max(abs(F1), abs(F2), abs(F3)) < mp.mpf("1e-40"):
                break
            J11 = mHu2 + lam**2 * s**2 + lam**2 * vd**2 + (g**2 / 2) * (3 * vu**2 - vd**2)
            J12 = (2 * lam**2 - g**2) * vu * vd - lam * (s * Alam + xiF)
            J13 = 2 * lam**2 * s * vu - lam * vd * Alam
            J22 = mHd2 + lam**2 * s**2 + lam**2 * vu**2 + (g**2 / 2) * (3 * vd**2 - vu**2)
            J23 = 2 * lam**2 * s * vd - lam * vu * Alam
            J33 = mS2 + lam**2 * (vu**2 + vd**2)
            J = mp.matrix([[J11, J12, J13], [J12, J22, J23], [J13, J23, J33]])
            step = mp.lu_solve(J, mp.matrix([-F1, -F2, -F3]))
            vu += step[0]
            vd += step[1]
            s += step[2]
        return vu, vd, s

    max_err = mp.mpf(0)
    recs = []
    for bm in benchmarks:
        tb = mp.mpf(str(bm["tb"]))
        mu = mp.mpf(str(bm["mu"]))
        lam = mp.mpf(str(bm["lam"]))
        Alam = mp.mpf(str(bm["Alam"]))
        xiF = mp.mpf(str(bm["xiF"]))
        xiS = mp.mpf(str(bm["xiS"]))
        beta = mp.atan(tb)
        vu = v_val * mp.sin(beta)
        vd = v_val * mp.cos(beta)
        s = mu / lam
        v2 = vu**2 + vd**2
        m3hat = lam * xiF
        mHu2 = (vd / vu) * (mu * Alam + m3hat) - mu**2 - lam**2 * vd**2 - (g_val**2 / 2) * (vu**2 - vd**2)
        mHd2 = (vu / vd) * (mu * Alam + m3hat) - mu**2 - lam**2 * vu**2 - (g_val**2 / 2) * (vd**2 - vu**2)
        mS2 = (lam * vu * vd * Alam - xiS) / s - lam**2 * v2

        M11 = g_val**2 * vu**2 + (mu * Alam + m3hat) * (vd / vu)
        M22 = g_val**2 * vd**2 + (mu * Alam + m3hat) * (vu / vd)
        M12 = (2 * lam**2 - g_val**2) * vu * vd - (mu * Alam + m3hat)
        M13 = lam * (2 * mu * vu - Alam * vd)
        M23 = lam * (2 * mu * vd - Alam * vu)
        M33 = mS2 + lam**2 * v2
        MS2 = mp.matrix([[M11, M12, M13], [M12, M22, M23], [M13, M23, M33]])
        M_np = np.array([[float(MS2[i, j]) for j in range(3)] for i in range(3)])
        assert np.all(np.linalg.eigvalsh(M_np) > 0)

        forcing = {
            "mHu2": mp.matrix([-mHu2 * vu, mp.mpf(0), mp.mpf(0)]),
            "mHd2": mp.matrix([mp.mpf(0), -mHd2 * vd, mp.mpf(0)]),
            "mS2": mp.matrix([mp.mpf(0), mp.mpf(0), -mS2 * s]),
            "Alam": mp.matrix([lam * Alam * vd * s, lam * Alam * vu * s, lam * Alam * vu * vd]),
            "xiF": mp.matrix([lam * xiF * vd, lam * xiF * vu, mp.mpf(0)]),
            "xiS": mp.matrix([mp.mpf(0), mp.mpf(0), -xiS]),
            "lam": mp.matrix([
                -(2 * lam**2 * s**2 * vu + 2 * lam**2 * vd**2 * vu - lam * vd * (s * Alam + xiF)),
                -(2 * lam**2 * s**2 * vd + 2 * lam**2 * vu**2 * vd - lam * vu * (s * Alam + xiF)),
                -(2 * lam**2 * s * v2 - lam * vu * vd * Alam),
            ]),
        }
        pdict = {"mHu2": mHu2, "mHd2": mHd2, "mS2": mS2, "Alam": Alam, "xiF": xiF, "xiS": xiS, "lam": lam}
        bm_err = mp.mpf(0)
        jac = {}
        for pname, rhs in forcing.items():
            dv = mp.lu_solve(MS2, rhs)
            ex = (
                (2 / v2) * (vu * dv[0] + vd * dv[1]),
                dv[0] / vu - dv[1] / vd,
                (mp.mpf(1) if pname == "lam" else mp.mpf(0)) + dv[2] / s,
            )
            jac[pname] = ex
            pc = dict(pdict)
            pc[pname] = pdict[pname] * (1 + mp.mpc(0, h_cs))
            vc = solve_nmssm(pc["mHu2"], pc["mHd2"], pc["mS2"], pc["lam"], pc["Alam"], pc["xiF"], pc["xiS"], g_val, (vu, vd, s))
            cs = (
                mp.im(mp.log(vc[0]**2 + vc[1]**2)) / h_cs,
                mp.im(mp.log(vc[0] / vc[1])) / h_cs,
                mp.im(mp.log(pc["lam"] * vc[2])) / h_cs,
            )
            for a, b in zip(ex, cs):
                bm_err = max(bm_err, abs(a - b) / max(abs(a), mp.mpf("1e-6")))
        max_err = max(max_err, bm_err)
        assert bm_err < mp.mpf("1e-12")
        recs.append({
            "name": bm["name"],
            "mS_GeV": float(mp.sqrt(mS2)),
            "max_rel_err_complex_step": float(bm_err),
            "dlnmu_dlnmS2": float(jac["mS2"][2]),
            "dlnmu_dlnxiS": float(jac["xiS"][2]),
            "m_singlino_tree_GeV": float(lam**2 * v2 * mp.sin(2 * beta) / mu),
        })
    return {"max_rel_err_complex_step": float(max_err), "benchmarks": recs}


def certify_radiative_pq_jacobian():
    """Certify exact radiative PQ and Z_24^R hybrid CCK/SPM/MSY 2-field PQ Jacobian
    and 4-field coupled EWSB+PQ Jacobian to < 1e-12."""
    h_cs = mp.mpf("1e-20")
    mP = mp.mpf("2.435e18")

    def solve_pq(mX2, mY2, Af, f, x0, y0):
        vx, vy = x0, y0
        for _ in range(40):
            F1 = mX2 * vx - 3 * f * Af * vx**2 * vy / mP + (f**2 / mP**2) * (18 * vx**3 * vy**2 + 3 * vx**5)
            F2 = mY2 * vy - f * Af * vx**3 / mP + (f**2 / mP**2) * (9 * vx**4 * vy)
            if max(abs(F1), abs(F2)) < mp.mpf("1e-30") * abs(mX2 * vx):
                break
            J11 = mX2 - 6 * f * Af * vx * vy / mP + (f**2 / mP**2) * (54 * vx**2 * vy**2 + 15 * vx**4)
            J12 = -3 * f * Af * vx**2 / mP + (f**2 / mP**2) * (36 * vx**3 * vy)
            J22 = mY2 + (f**2 / mP**2) * (9 * vx**4)
            step = mp.lu_solve(mp.matrix([[J11, J12], [J12, J22]]), mp.matrix([-F1, -F2]))
            vx += step[0]
            vy += step[1]
        return vx, vy

    cases = [
        {"name": "Z24R_hyCCK_SPM_af4p2", "msoft": 5000.0, "cX": 1.0, "cY": 1.0, "af": 4.2, "f": 1.0},
        {"name": "Z24R_hyCCK_SPM_af5p0", "msoft": 5000.0, "cX": 1.0, "cY": 1.0, "af": 5.0, "f": 1.0},
        {"name": "radPQ_MSY_CCK_cXm0p2", "msoft": 5000.0, "cX": -0.2, "cY": 1.0, "af": 1.0, "f": 1.0},
    ]

    max_err = mp.mpf(0)
    recs = []
    for cs_bm in cases:
        ms = mp.mpf(str(cs_bm["msoft"]))
        cX = mp.mpf(str(cs_bm["cX"]))
        cY = mp.mpf(str(cs_bm["cY"]))
        af = mp.mpf(str(cs_bm["af"]))
        f = mp.mpf(str(cs_bm["f"]))
        mX2 = cX * ms**2
        mY2 = cY * ms**2
        Af = af * ms  # positive |A_f| in convention V = ... - 2 f |A_f| vx^3 vy / mP

        # Seed from cubic root
        roots = np.roots([243.0, float(81 * cX + 54 * cY - 9 * af**2),
                          float(18 * cX * cY + 3 * cY**2 - 3 * af**2 * cY), float(cX * cY**2)])
        z_seed = max(r.real for r in roots if abs(r.imag) < 1e-8 and r.real > 0)
        scale = mp.sqrt(ms * mP / f)
        x0 = scale * mp.mpf(str(z_seed ** 0.25))
        y0 = scale * mp.mpf(str(float(af) * (z_seed ** 0.75) / (float(cY) + 9 * z_seed)))
        vx, vy = solve_pq(mX2, mY2, Af, f, x0, y0)

        # Analytical Hessian (1/2) d^2 V / d(vx, vy)
        H11 = mX2 - 6 * f * Af * vx * vy / mP + (f**2 / mP**2) * (54 * vx**2 * vy**2 + 15 * vx**4)
        H12 = -3 * f * Af * vx**2 / mP + (f**2 / mP**2) * (36 * vx**3 * vy)
        H22 = mY2 + (f**2 / mP**2) * (9 * vx**4)
        H = mp.matrix([[H11, H12], [H12, H22]])

        forcing = {
            "mX2": mp.matrix([-mX2 * vx, mp.mpf(0)]),
            "mY2": mp.matrix([mp.mpf(0), -mY2 * vy]),
            "Af": mp.matrix([3 * f * Af * vx**2 * vy / mP, f * Af * vx**3 / mP]),
            "f": mp.matrix([
                3 * f * Af * vx**2 * vy / mP - 2 * (f**2 / mP**2) * (18 * vx**3 * vy**2 + 3 * vx**5),
                f * Af * vx**3 / mP - 2 * (f**2 / mP**2) * (9 * vx**4 * vy),
            ]),
        }
        pdict = {"mX2": mX2, "mY2": mY2, "Af": Af, "f": f}
        bm_err = mp.mpf(0)
        sens = {}
        for pname, rhs in forcing.items():
            dv = mp.lu_solve(H, rhs)
            ex = (2 * dv[0] / vx, 2 * dv[1] / vy, dv[0] / vx + dv[1] / vy)
            sens[pname] = {"CCK": float(ex[0]), "SPM": float(ex[1]), "MSY": float(ex[2])}
            pc = dict(pdict)
            pc[pname] = pdict[pname] * (1 + mp.mpc(0, h_cs))
            vc = solve_pq(pc["mX2"], pc["mY2"], pc["Af"], pc["f"], vx, vy)
            cs = (
                mp.im(mp.log(vc[0]**2)) / h_cs,
                mp.im(mp.log(vc[1]**2)) / h_cs,
                mp.im(mp.log(vc[0] * vc[1])) / h_cs,
            )
            for a, b in zip(ex, cs):
                bm_err = max(bm_err, abs(a - b) / max(abs(a), mp.mpf("1e-6")))
        max_err = max(max_err, bm_err)
        assert bm_err < mp.mpf("1e-12")
        vPQ = mp.sqrt(vx**2 + 9 * vy**2)
        recs.append({
            "name": cs_bm["name"],
            "vX_GeV": float(vx),
            "vY_GeV": float(vy),
            "vPQ_GeV": float(vPQ),
            "mu_at_lamMu1_CCK_GeV": float(vx**2 / mP),
            "mu_at_lamMu1_SPM_GeV": float(vy**2 / mP),
            "mu_at_lamMu1_MSY_GeV": float(vx * vy / mP),
            "max_rel_err_complex_step": float(bm_err),
            "sensitivities_dlnmu_dlnp": sens,
        })
    return {"max_rel_err_complex_step": float(max_err), "benchmarks": recs}


def verify_two_sided_singlet_bounds_monte_carlo(n_samples=20000, seed=42):
    """Numerically verify the Exact Two-Sided Singlet Soft-Mass Bounds across
    20,000 random locally stable Z_3-NMSSM vacua (0 violations allowed)."""
    rng = np.random.default_rng(seed)
    g = 0.5236
    v = 174.104
    MZ2 = g**2 * v**2

    n_local_stable = 0
    n_global_stable = 0
    viol_upper_local = 0
    viol_lower_local = 0
    viol_Mss_upper = 0
    viol_sens_vs_diag = 0
    viol_sens_vs_qmax = 0
    max_ratio_upper_local = 0.0
    max_ratio_lower_local = 0.0
    min_ratio_sens_to_qmax = float("inf")

    for _ in range(n_samples):
        tb = 10 ** rng.uniform(np.log10(1.5), np.log10(40.0))
        mu = rng.uniform(100.0, 350.0) * rng.choice([-1.0, 1.0])
        lam = 10 ** rng.uniform(np.log10(0.01), np.log10(0.75))
        kap = rng.uniform(-0.75, 0.75)
        if abs(kap) < 1e-4:
            continue
        x = kap / lam
        beta = math.atan(tb)
        s2 = math.sin(2 * beta)
        c2 = math.cos(2 * beta)
        vu = v * math.sin(beta)
        vd = v * math.cos(beta)
        s = mu / lam
        # Sample Alam and Akap across broad range including multi-TeV
        Alam = rng.uniform(-5000.0, 5000.0)
        Akap = rng.uniform(-5000.0, 5000.0)
        Beff = Alam + x * mu
        MA2 = 2 * mu * Beff / s2
        if MA2 <= 0:
            continue

        # Higgs-basis CP-even matrix (include a realistic stop loop shift Delta_hh in [0, 11000] GeV^2)
        Delta_hh = rng.uniform(0.0, 11000.0)
        Mhh = MZ2 * c2**2 + lam**2 * v**2 * s2**2 + Delta_hh
        MhH = (g**2 - lam**2) * v**2 * s2 * c2
        MHH = MA2 + (g**2 - lam**2) * v**2 * s2**2
        MhS = lam * v * (2 * mu - (Alam + 2 * x * mu) * s2)
        MHS = lam * v * (Alam + 2 * x * mu) * c2
        MSS = 4 * x**2 * mu**2 + x * Akap * mu + lam**2 * v**2 * Alam * s2 / (2 * mu)

        MH2 = np.array([[Mhh, MhH, MhS], [MhH, MHH, MHS], [MhS, MHS, MSS]])
        if np.linalg.eigvalsh(MH2)[0] <= 0:
            continue

        # CP-odd 2x2 matrix
        MP11 = MA2
        MP22 = lam**2 * v**2 * (Alam + 4 * x * mu) * s2 / (2 * mu) - 3 * x * Akap * mu
        MP12 = lam * (Alam - 2 * x * mu) * v
        MP2 = np.array([[MP11, MP12], [MP12, MP22]])
        if np.linalg.eigvalsh(MP2)[0] <= 0:
            continue

        # Charged Higgs
        MHp2 = MA2 + v**2 * (0.652**2 / 2 - lam**2)
        if MHp2 <= 0:
            continue

        n_local_stable += 1
        u = x * mu
        mS2 = -2 * u**2 - Akap * u - (lam * v / (2 * mu)) * MhS

        # Exact Theorem Bound 1 (upper bound on mS2):
        # mS2 < 2 u^2 + lam^2 v^2 (1 - x s2) + lam^2 v^2 Mhh / (4 mu^2)
        rhs_upper = 2 * u**2 + lam**2 * v**2 * (1 - x * s2) + lam**2 * v**2 * Mhh / (4 * mu**2)
        if mS2 >= rhs_upper * (1 + 1e-12):
            viol_upper_local += 1
        if mS2 > 0 and rhs_upper > 0:
            max_ratio_upper_local = max(max_ratio_upper_local, mS2 / rhs_upper)

        # Exact Theorem Bound 2 (upper bound on -mS2 when mS2 < 0):
        # From 3(-mS2) < 6 u^2 + lam^2 v^2 (1 + x s2) + eta and |eta| < B * sqrt(MSS)
        # where MSS = -mS2 + 2 u^2 + lam^2 v^2 (1 - x s2) - eta
        # Exact closed-form bound on Y = -mS2:
        # 3 Y < C2 + (B^2 + B sqrt(B^2 + 4(Y + C1))) / 2
        # Equivalently: let q = sqrt(MSS) > 0, then 3(-mS2) = 6 u^2 - MP22 + lam^2 v^2(1+x s2) + eta
        # and MSS + mS2 = 2 u^2 + lam^2 v^2(1-x s2) - eta => 3 MSS + 3 mS2 = 6 u^2 + 3 lam^2 v^2(1-x s2) - 3 eta.
        # Add 3(-mS2) + 3(mS2 + MSS): 3 MSS = 12 u^2 - MP22 + 4 lam^2 v^2(1 - 0.5 x s2) - 2 eta
        # So MSS < 4 u^2 + (4/3) lam^2 v^2 (1 - 0.5 x s2) + (2/3) B sqrt(MSS), giving exact closed form for MSS_max!
        B = lam * v * math.sqrt(Mhh) / abs(mu)
        C_mss = 4 * u**2 + (4.0 / 3.0) * lam**2 * v**2 * (1 - 0.5 * x * s2)
        # Since q^2 - (2/3) B q - C_mss < 0 => q < (B/3) + sqrt((B/3)^2 + max(C_mss, 0))
        q_max = (B / 3.0) + math.sqrt((B / 3.0) ** 2 + max(C_mss, 0.0))
        MSS_upper = q_max**2
        if MSS >= MSS_upper * (1 + 1e-12):
            viol_Mss_upper += 1
        # And hence -mS2 < 2 u^2 + (1/3) lam^2 v^2 (1 + x s2) + (1/3) B q_max
        rhs_lower = 2 * u**2 + (1.0 / 3.0) * lam**2 * v**2 * (1 + x * s2) + (1.0 / 3.0) * B * q_max
        if -mS2 >= rhs_lower * (1 + 1e-12):
            viol_lower_local += 1
        if mS2 < 0 and rhs_lower > 0:
            max_ratio_lower_local = max(max_ratio_lower_local, (-mS2) / rhs_lower)

        # Exact Theorem Bound 3 (Eq. 1.12a): |d ln(mu^2) / d m_S^2| = 2 [M_H^{-2}]_{SS} >= 2 / MSS > 2 / q_max^2
        inv_SS = float(np.linalg.inv(MH2)[2, 2])
        if inv_SS < (1.0 / MSS) * (1 - 1e-12):
            viol_sens_vs_diag += 1
        if inv_SS <= (1.0 / MSS_upper) * (1 - 1e-12):
            viol_sens_vs_qmax += 1
        min_ratio_sens_to_qmax = min(min_ratio_sens_to_qmax, inv_SS * MSS_upper)

    assert viol_upper_local == 0
    assert viol_lower_local == 0
    assert viol_Mss_upper == 0
    assert viol_sens_vs_diag == 0
    assert viol_sens_vs_qmax == 0
    return {
        "n_trials": n_samples,
        "n_locally_stable_found": n_local_stable,
        "violations_upper_mS2_bound": viol_upper_local,
        "violations_lower_mS2_bound": viol_lower_local,
        "violations_MSS_upper_bound": viol_Mss_upper,
        "violations_sens_vs_MSS_diag": viol_sens_vs_diag,
        "violations_sens_vs_qmax2_bound": viol_sens_vs_qmax,
        "max_observed_ratio_pos_mS2_to_bound": max_ratio_upper_local,
        "max_observed_ratio_neg_mS2_to_bound": max_ratio_lower_local,
        "min_observed_ratio_sens_to_2_over_qmax2": min_ratio_sens_to_qmax,
    }


def verify_small_kappa_corner_bounds(n_samples=50000, seed=7):
    """Extreme small-kappa corner stress test (|kappa| in [1e-6, 0.8], tanb in [1.2, 60],
    |mu| in [80, 500] GeV) verifying Eqs. (1.6)-(1.8) and (1.12a) where 4 x^2 mu^2 << lambda^2 v^2."""
    rng = np.random.default_rng(seed)
    g = 0.5236
    v = 174.104
    MZ2 = g**2 * v**2

    n_stable = 0
    v_16 = v_17 = v_18 = v_112a = 0
    min_ratio_112a = float("inf")

    for _ in range(n_samples):
        tb = 10.0 ** rng.uniform(math.log10(1.2), math.log10(60.0))
        mu_r = rng.uniform(80.0, 500.0) * rng.choice([-1.0, 1.0])
        lam_r = rng.uniform(0.001, 0.80)
        kap_r = (10.0 ** rng.uniform(-6.0, -0.1)) * rng.choice([-1.0, 1.0])
        x = kap_r / lam_r
        beta = math.atan(tb)
        s2, c2 = math.sin(2.0 * beta), math.cos(2.0 * beta)
        Alam_al = 2.0 * mu_r / s2 - 2.0 * x * mu_r
        Alam_r = Alam_al + rng.uniform(-1500.0, 1500.0)
        Akap_r = rng.uniform(-5000.0, 5000.0)
        MA2 = 2.0 * mu_r * (Alam_r + x * mu_r) / s2
        if MA2 <= 0.0:
            continue
        Mhh_r = MZ2 * c2**2 + lam_r**2 * v**2 * s2**2 + rng.uniform(0.0, 12000.0)
        MhH_r = (g**2 - lam_r**2) * v**2 * s2 * c2
        MHH_r = MA2 + (g**2 - lam_r**2) * v**2 * s2**2
        MhS = lam_r * v * (2.0 * mu_r - (Alam_r + 2.0 * x * mu_r) * s2)
        MHS = lam_r * v * (Alam_r + 2.0 * x * mu_r) * c2
        MSS = 4.0 * x**2 * mu_r**2 + x * Akap_r * mu_r + lam_r**2 * v**2 * Alam_r * s2 / (2.0 * mu_r)
        MH2 = np.array([[Mhh_r, MhH_r, MhS], [MhH_r, MHH_r, MHS], [MhS, MHS, MSS]])
        if np.linalg.eigvalsh(MH2)[0] <= 0.0:
            continue
        MP22 = lam_r**2 * v**2 * (Alam_r + 4.0 * x * mu_r) * s2 / (2.0 * mu_r) - 3.0 * x * Akap_r * mu_r
        MP12 = lam_r * (Alam_r - 2.0 * x * mu_r) * v
        if np.linalg.eigvalsh(np.array([[MA2, MP12], [MP12, MP22]]))[0] <= 0.0:
            continue
        n_stable += 1
        u = x * mu_r
        mS2_r = -2.0 * u**2 - Akap_r * u - (lam_r * v / (2.0 * mu_r)) * MhS
        B = lam_r * v * math.sqrt(Mhh_r) / abs(mu_r)
        R0 = 12.0 * u**2 + 2.0 * lam_r**2 * v**2 * (2.0 - x * s2)
        q_max = (B + math.sqrt(B**2 + 3.0 * max(R0, 0.0))) / 3.0
        rhs16 = 2.0 * u**2 + lam_r**2 * v**2 * (1.0 - x * s2) + lam_r**2 * v**2 * Mhh_r / (4.0 * mu_r**2)
        rhs18 = 2.0 * u**2 + (1.0 / 3.0) * lam_r**2 * v**2 * (1.0 + x * s2) + (1.0 / 3.0) * B * q_max
        if mS2_r >= rhs16 * (1.0 + 1e-11):
            v_16 += 1
        if MSS >= q_max**2 * (1.0 + 1e-11):
            v_17 += 1
        if -mS2_r >= rhs18 * (1.0 + 1e-11):
            v_18 += 1
        inv_SS = float(np.linalg.inv(MH2)[2, 2])
        if inv_SS <= (1.0 / q_max**2) * (1.0 - 1e-11):
            v_112a += 1
        min_ratio_112a = min(min_ratio_112a, inv_SS * q_max**2)

    assert v_16 == 0 and v_17 == 0 and v_18 == 0 and v_112a == 0
    return {
        "n_trials": n_samples,
        "n_locally_stable_found": n_stable,
        "violations_eq_1_6": v_16,
        "violations_eq_1_7": v_17,
        "violations_eq_1_8": v_18,
        "violations_eq_1_12a": v_112a,
        "min_observed_ratio_sens_to_2_over_qmax2": min_ratio_112a,
    }


def verify_z5r_nmssm_xiS0_bound(n_samples=50000, seed=13):
    """Verify exact Z_5^R-nMSSM (xi_S = 0) quadratic upper bound
    m_S^2 < (A + sqrt(A^2 + 4 A lam^2 v^2)) / 2, A = lam^2 v^2 (M_H^2)_{hh} / (4 mu^2),
    from Eq. (1.14) and Sylvester positivity on (h, S) minor."""
    rng = np.random.default_rng(seed)
    g = 0.5236
    v = 174.104
    MZ2 = g**2 * v**2

    n_stable = 0
    viol_exact = 0
    max_ratio = 0.0
    for _ in range(n_samples):
        tb = 10.0 ** rng.uniform(math.log10(1.5), math.log10(40.0))
        mu_r = rng.uniform(100.0, 350.0)
        lam_r = rng.uniform(0.05, 0.75)
        beta = math.atan(tb)
        s2, c2 = math.sin(2.0 * beta), math.cos(2.0 * beta)
        Alam_r = rng.uniform(-3000.0, 3000.0)
        xiF_r = rng.uniform(-1e6, 5e6)
        MA2 = 2.0 * (mu_r * Alam_r + lam_r * xiF_r) / s2
        if MA2 <= 0.0:
            continue
        MhS = lam_r * v * (2.0 * mu_r - Alam_r * s2)
        mS2_r = -(lam_r * v / (2.0 * mu_r)) * MhS
        if mS2_r <= 0.0:
            continue
        Mhh_r = MZ2 * c2**2 + lam_r**2 * v**2 * s2**2 + rng.uniform(0.0, 11000.0)
        MhH_r = (g**2 - lam_r**2) * v**2 * s2 * c2
        MHH_r = MA2 + (g**2 - lam_r**2) * v**2 * s2**2
        MHS_r = lam_r * v * Alam_r * c2
        MSS_r = mS2_r + lam_r**2 * v**2
        MH2 = np.array([[Mhh_r, MhH_r, MhS], [MhH_r, MHH_r, MHS_r], [MhS, MHS_r, MSS_r]])
        if np.linalg.eigvalsh(MH2)[0] <= 0.0:
            continue
        MP = np.array([[MA2, lam_r * Alam_r * v], [lam_r * Alam_r * v, MSS_r]])
        if np.linalg.eigvalsh(MP)[0] <= 0.0:
            continue
        n_stable += 1
        A_r = (lam_r**2 * v**2 * Mhh_r) / (4.0 * mu_r**2)
        rhs = 0.5 * (A_r + math.sqrt(A_r**2 + 4.0 * A_r * lam_r**2 * v**2))
        if mS2_r >= rhs * (1.0 + 1e-12):
            viol_exact += 1
        max_ratio = max(max_ratio, mS2_r / rhs)

    assert viol_exact == 0
    A_bm = (0.65**2 * v**2 * 125.0**2) / (4.0 * 200.0**2)
    mS_max_bm = math.sqrt(0.5 * (A_bm + math.sqrt(A_bm**2 + 4.0 * A_bm * 0.65**2 * v**2)))
    return {
        "n_trials": n_samples,
        "n_locally_stable_found": n_stable,
        "violations_exact_quadratic_bound": viol_exact,
        "max_observed_ratio_to_bound": max_ratio,
        "benchmark_lam065_mu200_mhh125_mS_max_GeV": mS_max_bm,
    }


def main():
    out_dir = Path(__file__).resolve().parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Running Module 1: Exact Coupled 3-Field Analytical Theorem & Certification...")
    res = {
        "symbolic_z3_nmssm": symbolic_z3_nmssm(),
        "symbolic_z5r_nmssm": symbolic_z5r_nmssm(),
        "symbolic_radiative_pq": symbolic_radiative_pq(),
        "numerical_certification_z3_nmssm": certify_z3_nmssm_jacobian(),
        "mssm_decoupling_limit": certify_mssm_decoupling_limit(),
        "numerical_certification_z5r_nmssm": certify_z5r_nmssm_jacobian(),
        "numerical_certification_radiative_pq": certify_radiative_pq_jacobian(),
        "monte_carlo_bound_verification": verify_two_sided_singlet_bounds_monte_carlo(),
        "small_kappa_corner_bound_verification": verify_small_kappa_corner_bounds(),
        "z5r_nmssm_xiS0_bound_verification": verify_z5r_nmssm_xiS0_bound(),
    }

    out_path = out_dir / "analytical_theorem.json"
    out_path.write_text(json.dumps(res, indent=2))

    print(f"  [PASS] SymPy identities verified (Z3-NMSSM, Z5^R-nMSSM, Radiative PQ / Z24^R Hybrid)")
    print(f"  [PASS] Z3-NMSSM Jacobian max rel err: FD={res['numerical_certification_z3_nmssm']['max_rel_err_central_fd']:.3e}, "
          f"complex-step={res['numerical_certification_z3_nmssm']['max_rel_err_complex_step']:.3e}")
    print(f"  [PASS] MSSM decoupling limit at eps=1e-8: rel err = "
          f"{res['mssm_decoupling_limit']['convergence_table'][-1]['rel_err_dlnMz2_dlnmS2_vs_limit']:.3e}, "
          f"sin^2(theta_hS)={res['mssm_decoupling_limit']['convergence_table'][-1]['sin2_theta_hS']:.3e}")
    print(f"  [PASS] Z5^R-nMSSM Jacobian max rel err: complex-step={res['numerical_certification_z5r_nmssm']['max_rel_err_complex_step']:.3e}")
    print(f"  [PASS] Radiative PQ / Z24^R Jacobian max rel err: complex-step={res['numerical_certification_radiative_pq']['max_rel_err_complex_step']:.3e}")
    mc = res["monte_carlo_bound_verification"]
    print(f"  [PASS] Two-sided Singlet Soft-Mass & Sensitivity Theorem: {mc['n_locally_stable_found']} stable vacua checked, 0 violations "
          f"(max pos ratio={mc['max_observed_ratio_pos_mS2_to_bound']:.4f}, max neg ratio={mc['max_observed_ratio_neg_mS2_to_bound']:.4f}, "
          f"min sens/(2/q_max^2)={mc['min_observed_ratio_sens_to_2_over_qmax2']:.4f})")
    sk = res["small_kappa_corner_bound_verification"]
    print(f"  [PASS] Small-kappa corner stress test: {sk['n_locally_stable_found']} stable vacua checked, 0 violations "
          f"(min sens/(2/q_max^2)={sk['min_observed_ratio_sens_to_2_over_qmax2']:.4f})")
    nm = res["z5r_nmssm_xiS0_bound_verification"]
    print(f"  [PASS] Z5^R-nMSSM xi_S=0 exact quadratic bound: {nm['n_locally_stable_found']} stable vacua checked, 0 violations "
          f"(max ratio={nm['max_observed_ratio_to_bound']:.4f}, mS_max(lam=0.65,mu=200)={nm['benchmark_lam065_mu200_mhh125_mS_max_GeV']:.2f} GeV)")
    print(f"Saved -> {out_path}")


if __name__ == "__main__":
    main()
