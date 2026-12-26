#!/usr/bin/env python3
"""
Exact symbolic and high-precision numerical verification for PC-005189:
Linear well-posedness of the 2D Hibler viscous-plastic sea-ice equations
(standard plastic branch zeta = P/(2 Delta) and Lemieux-Tremblay tanh
regularization zeta = K P tanh[1/(2 K Delta)] with fixed K > 0).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-005189/verify_hibler.py

Outputs:
    submission/PC-005189/results.json
    submission/PC-005189/summary_tables.txt
    submission/PC-005189/phase_diagram.png
"""
import json
import os
import time
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.linalg import expm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def chi_c_exact(e):
    """Exact critical divergence ratio chi_c(e) = div(D)/Delta."""
    if e <= 1.0 / np.sqrt(3.0):
        return (e**2 - 1.0) / (e**2 + 1.0)
    return 0.5 * (1.0 - np.sqrt(1.0 + 1.0 / e**2))


def chi_to_dh(chi, e):
    """Unit Frobenius-norm principal strain (d1 >= d2) for given chi_D = div/Delta."""
    y = np.sqrt(max(0.0, 1.0 - chi**2))
    d1 = 0.5 * (chi + e * y)
    d2 = 0.5 * (chi - e * y)
    n = np.hypot(d1, d2)
    return d1 / n, d2 / n


def build_M3_np(d1, d2, e, betaA, k, theta, mode="tanh", K=1.0, zero_order=False, omega=0.0):
    """Dimensionless 3x3 symbol for (u1, u2, p = P_tilde/P_bar) with P_bar/(rho*h_bar) = 1."""
    trD = d1 + d2
    dev = d1 - d2
    Del = np.sqrt(trD**2 + dev**2 / e**2)
    if mode == "plastic":
        f0 = 1.0 / (2.0 * Del)
        alpha = 0.0
    elif mode == "tanh":
        x = 1.0 / (2.0 * K * Del)
        if x > 50.0:
            f0 = K
            alpha = 0.0
        else:
            f0 = K * np.tanh(x)
            alpha = f0 - 1.0 / (2.0 * Del * np.cosh(x)**2)
    else:
        raise ValueError(mode)
    xi1, xi2 = np.cos(theta), np.sin(theta)
    s1 = trD + dev / e**2
    s2 = trD - dev / e**2
    v1, v2 = s1 * xi1 / Del, s2 * xi2 / Del
    G11 = f0 * (xi1**2 + 1.0 / e**2 - v1**2) + alpha * v1**2
    G12 = f0 * (xi1 * xi2 - v1 * v2) + alpha * v1 * v2
    G22 = f0 * (xi2**2 + 1.0 / e**2 - v2**2) + alpha * v2**2
    b1 = (f0 * s1 - 0.5) * xi1
    b2 = (f0 * s2 - 0.5) * xi2
    M = np.array([
        [-k**2 * G11, -k**2 * G12, 1j * k * b1],
        [-k**2 * G12, -k**2 * G22, 1j * k * b2],
        [-1j * k * betaA * xi1, -1j * k * betaA * xi2, 0.0],
    ], dtype=complex)
    if zero_order:
        M[0, 0] -= d1
        M[0, 1] += omega
        M[1, 0] -= omega
        M[1, 1] -= d2
        M[2, 2] -= trD
    return M


def build_M4_np(d1, d2, e, P, h, A, C, rho, K, k, theta, mode="plastic", zero_order=False, omega=0.0):
    """Full dimensional 4x4 symbol for (u1, u2, h_tilde, A_tilde)."""
    trD = d1 + d2
    dev = d1 - d2
    Del = np.sqrt(trD**2 + dev**2 / e**2)
    if mode == "plastic":
        f0 = 1.0 / (2.0 * Del)
        alpha = 0.0
    else:
        x = 1.0 / (2.0 * K * Del)
        f0 = K * np.tanh(x) if x < 50.0 else K
        alpha = f0 - (1.0 / (2.0 * Del * np.cosh(x)**2) if x < 50.0 else 0.0)
    xi1, xi2 = np.cos(theta), np.sin(theta)
    s1 = trD + dev / e**2
    s2 = trD - dev / e**2
    v1, v2 = s1 * xi1 / Del, s2 * xi2 / Del
    coef = P / (rho * h)
    G11 = coef * (f0 * (xi1**2 + 1.0 / e**2 - v1**2) + alpha * v1**2)
    G12 = coef * (f0 * (xi1 * xi2 - v1 * v2) + alpha * v1 * v2)
    G22 = coef * (f0 * (xi2**2 + 1.0 / e**2 - v2**2) + alpha * v2**2)
    b1 = (1.0 / (rho * h)) * (f0 * s1 - 0.5) * xi1
    b2 = (1.0 / (rho * h)) * (f0 * s2 - 0.5) * xi2
    M = np.zeros((4, 4), dtype=complex)
    M[0:2, 0:2] = -k**2 * np.array([[G11, G12], [G12, G22]])
    M[0, 2] = 1j * k * b1 * (P / h)
    M[1, 2] = 1j * k * b2 * (P / h)
    M[0, 3] = 1j * k * b1 * (C * P)
    M[1, 3] = 1j * k * b2 * (C * P)
    M[2, 0:2] = -1j * k * h * np.array([xi1, xi2])
    M[3, 0:2] = -1j * k * A * np.array([xi1, xi2])
    if zero_order:
        M[0, 0] -= d1
        M[0, 1] += omega
        M[1, 0] -= omega
        M[1, 1] -= d2
        M[2, 2] -= trD
        M[3, 3] -= trD
    return M


def build_M3_mp(d1, d2, e, betaA, k, theta, mode="tanh", K=1, dps=80, zero_order=False):
    mp.mp.dps = dps
    d1, d2, e, betaA, k, theta, K = [mp.mpf(x) for x in (d1, d2, e, betaA, k, theta, K)]
    trD = d1 + d2
    dev = d1 - d2
    Del = mp.sqrt(trD**2 + dev**2 / e**2)
    if mode == "plastic":
        f0 = mp.mpf(1) / (2 * Del)
        alpha = mp.mpf(0)
    else:
        x = mp.mpf(1) / (2 * K * Del)
        f0 = K * mp.tanh(x)
        alpha = f0 - mp.mpf(1) / (2 * Del * mp.cosh(x)**2)
    xi1, xi2 = mp.cos(theta), mp.sin(theta)
    s1 = trD + dev / e**2
    s2 = trD - dev / e**2
    v1, v2 = s1 * xi1 / Del, s2 * xi2 / Del
    G11 = f0 * (xi1**2 + 1 / e**2 - v1**2) + alpha * v1**2
    G12 = f0 * (xi1 * xi2 - v1 * v2) + alpha * v1 * v2
    G22 = f0 * (xi2**2 + 1 / e**2 - v2**2) + alpha * v2**2
    b1 = (f0 * s1 - mp.mpf("0.5")) * xi1
    b2 = (f0 * s2 - mp.mpf("0.5")) * xi2
    M = mp.matrix(3, 3)
    M[0, 0] = -k**2 * G11
    M[0, 1] = -k**2 * G12
    M[1, 0] = -k**2 * G12
    M[1, 1] = -k**2 * G22
    M[0, 2] = 1j * k * b1
    M[1, 2] = 1j * k * b2
    M[2, 0] = -1j * k * betaA * xi1
    M[2, 1] = -1j * k * betaA * xi2
    if zero_order:
        M[0, 0] -= d1
        M[1, 1] -= d2
        M[2, 2] -= trD
    return M


def max_re_mp(M):
    eigs = mp.eig(M)[0]
    return max(z.real for z in eigs)


def expm_norm2_mp(M, t=1):
    E, V = mp.eig(M)
    Vi = V**-1
    EM = V * mp.diag([mp.exp(mp.mpf(t) * ev) for ev in E]) * Vi
    H = EM.T.conjugate() * EM
    return mp.sqrt(max(z.real for z in mp.eig(H)[0]))


def lam_inf_mp(d1, d2, e, betaA, theta, mode="tanh", K=1, dps=80):
    mp.mp.dps = dps
    d1, d2, e, betaA, theta, K = [mp.mpf(x) for x in (d1, d2, e, betaA, theta, K)]
    trD = d1 + d2
    dev = d1 - d2
    Del = mp.sqrt(trD**2 + dev**2 / e**2)
    if mode == "plastic":
        f0 = mp.mpf(1) / (2 * Del)
        alpha = mp.mpf(0)
    else:
        x = mp.mpf(1) / (2 * K * Del)
        f0 = K * mp.tanh(x)
        alpha = f0 - mp.mpf(1) / (2 * Del * mp.cosh(x)**2)
    xi1, xi2 = mp.cos(theta), mp.sin(theta)
    s1 = trD + dev / e**2
    s2 = trD - dev / e**2
    v1, v2 = s1 * xi1 / Del, s2 * xi2 / Del
    G11 = f0 * (xi1**2 + 1 / e**2 - v1**2) + alpha * v1**2
    G12 = f0 * (xi1 * xi2 - v1 * v2) + alpha * v1 * v2
    G22 = f0 * (xi2**2 + 1 / e**2 - v2**2) + alpha * v2**2
    b1 = (f0 * s1 - mp.mpf("0.5")) * xi1
    b2 = (f0 * s2 - mp.mpf("0.5")) * xi2
    detG = G11 * G22 - G12**2
    num = (G22 * xi1 - G12 * xi2) * b1 + (-G12 * xi1 + G11 * xi2) * b2
    return betaA * num / detG


def check_symbolic_identities():
    """Verify every key closed-form algebraic identity with sympy."""
    d1, d2, xi1, xi2 = sp.symbols("d1 d2 xi1 xi2", real=True)
    e, P, h, rho, B = sp.symbols("e P h rho B", positive=True)
    Del = sp.symbols("Del", positive=True)
    f0, f1, alpha = sp.symbols("f0 f1 alpha", real=True)
    D11, D22, D12 = sp.symbols("D11 D22 D12", real=True)
    tr_g = D11 + D22
    Del_g = sp.sqrt(tr_g**2 + ((D11 - D22)**2 + 4 * D12**2) / e**2)
    f = sp.Function("f")
    zeta = P * f(Del_g)
    eta = zeta / e**2
    sig11 = 2 * eta * D11 + (zeta - eta) * tr_g - P / 2
    sig22 = 2 * eta * D22 + (zeta - eta) * tr_g - P / 2
    sig12 = 2 * eta * D12

    def ds(expr, var):
        d = sp.diff(expr, var)
        d = d.replace(lambda z: isinstance(z, sp.Derivative), lambda z: f1)
        d = d.replace(f(Del_g), f0)
        d = d.subs({D11: d1, D22: d2, D12: 0})
        d = d.subs(sp.sqrt((d1 + d2)**2 + (d1 - d2)**2 / e**2), Del)
        d = d.subs(f1, (alpha - f0) / Del)
        return sp.simplify(d)

    C11 = [ds(sig11, v) for v in (D11, D22, D12)]
    C22 = [ds(sig22, v) for v in (D11, D22, D12)]
    C12 = [ds(sig12, v) for v in (D11, D22, D12)]
    y1, y2 = sp.symbols("y1 y2")
    dD = [xi1 * y1, xi2 * y2, (xi2 * y1 + xi1 * y2) / 2]
    g1 = sp.expand(xi1 * sum(C11[j] * dD[j] for j in range(3)) + xi2 * sum(C12[j] * dD[j] for j in range(3))) / P
    g2 = sp.expand(xi1 * sum(C12[j] * dD[j] for j in range(3)) + xi2 * sum(C22[j] * dD[j] for j in range(3))) / P
    G = sp.Matrix([[sp.simplify(sp.diff(g1, y1)), sp.simplify(sp.diff(g1, y2))],
                   [sp.simplify(sp.diff(g2, y1)), sp.simplify(sp.diff(g2, y2))]])

    s1 = (d1 + d2) + (d1 - d2) / e**2
    s2 = (d1 + d2) - (d1 - d2) / e**2
    v = sp.Matrix([s1 * xi1 / Del, s2 * xi2 / Del])
    Gc = sp.Matrix([[xi1**2 + (xi1**2 + xi2**2) / e**2, xi1 * xi2],
                    [xi1 * xi2, xi2**2 + (xi1**2 + xi2**2) / e**2]])
    G_expected = f0 * (Gc - v * v.T) + alpha * (v * v.T)
    assert sp.simplify(G - G_expected) == sp.zeros(2, 2)

    # det(G0) identity for unit wavevector xi1^2 + xi2^2 = 1
    G0 = (Gc - v * v.T).subs(Del**2, (d1 + d2)**2 + (d1 - d2)**2 / e**2)
    det_diff = sp.simplify(
        (G0.det() - 4 * (d1 * xi2**2 + d2 * xi1**2)**2 / (e**4 * ((d1 + d2)**2 + (d1 - d2)**2 / e**2)))
        .subs(xi2**2, 1 - xi1**2)
    )
    assert det_diff == 0

    # RH2_K and RH3_K quadratic polynomials & plastic discriminant
    psi, c, r, mu, x = sp.symbols("psi c r mu x", real=True)
    s = 1 - c
    u1 = sp.cos(psi) + sp.sin(psi) / e
    u2 = sp.cos(psi) - sp.sin(psi) / e
    b1 = (r * u1 - 1) / 2
    b2 = (r * u2 - 1) / 2
    g11 = c + 1 / e**2 - mu * u1**2 * c
    g22 = s + 1 / e**2 - mu * u2**2 * s
    g12 = 1 - mu * u1 * u2
    rh2_K = sp.expand(-(g22 * b1 * c + g11 * b2 * s - g12 * (b1 + b2) * c * s))
    rh3_K = sp.expand(-(g11 * b1 * c + g22 * b2 * s + g12 * (b1 + b2) * c * s))
    p2 = sp.Poly(rh2_K, c)
    Aq = sp.simplify(p2.coeff_monomial(c**2))
    Bq = sp.simplify(p2.coeff_monomial(c))
    Cq = sp.simplify(p2.coeff_monomial(1))
    assert sp.simplify(Aq - 2 * mu * sp.sin(psi)**2 / e**2) == 0
    assert sp.simplify(Bq + (2 * e * mu * sp.sin(psi) + r) * sp.sin(psi) / e**3) == 0
    assert sp.simplify(Cq - (e * (1 - r * sp.cos(psi)) + r * sp.sin(psi)) / (2 * e**3)) == 0
    disc_K = sp.simplify(sp.expand(Bq**2 - 4 * Aq * Cq).subs(sp.sin(psi)**2, 1 - sp.cos(psi)**2).subs(sp.cos(psi), x))
    disc_K_exp = (1 - x**2) / e**6 * (4 * e**2 * mu**2 * (1 - x**2) + r**2 - 4 * e**2 * mu * (1 - r * x))
    assert sp.simplify(disc_K.subs(sp.sin(psi)**2, 1 - x**2) - disc_K_exp) == 0
    disc_pl = sp.simplify(disc_K_exp.subs({r: 1, mu: 1}))
    assert sp.simplify(disc_pl - (1 - x**2) / e**6 * (1 + 4 * e**2 * x * (1 - x))) == 0

    # RH3_K exact identity: 2 * rh3_K = (1 + e^-2 - mu u_xi^2) - r u_xi (1 + e^-2 - mu w_xi)
    u_xi = u1 * c + u2 * s
    w_xi = u1**2 * c + u2**2 * s
    rh3_exp = (1 + 1 / e**2 - mu * u_xi**2) - r * u_xi * (1 + 1 / e**2 - mu * w_xi)
    assert sp.simplify(2 * rh3_K - rh3_exp) == 0

    # Tanh derivative positivity: g(x) = tanh(x) - x*sech^2(x) = (sinh(2x)-2x)/(2 cosh^2(x))
    assert sp.simplify(sp.tanh(x) - x / sp.cosh(x)**2 - (sp.sinh(2 * x) - 2 * x) / (2 * sp.cosh(x)**2)) == 0

    # Pure shear plastic asymptotic verification (exact expressions)
    d = sp.symbols("d", positive=True)
    eps_a = sp.symbols("eps_a", real=True)
    th_ps = sp.pi / 4 + eps_a
    xc, xs = sp.cos(th_ps), sp.sin(th_ps)
    Del_ps = 2 * d / e
    f0_ps = 1 / (2 * Del_ps)
    s1_ps, s2_ps = 2 * d / e**2, -2 * d / e**2
    v_ps = sp.Matrix([s1_ps * xc / Del_ps, s2_ps * xs / Del_ps])
    G_ps = f0_ps * (sp.Matrix([[xc**2 + 1 / e**2, xc * xs], [xc * xs, xs**2 + 1 / e**2]]) - v_ps * v_ps.T)
    Q = sp.Matrix([[1, 1], [-1, 1]]) / sp.sqrt(2)
    Gaf = sp.simplify(Q.T * (P / (rho * h) * G_ps) * Q)
    g_ff = sp.simplify(Gaf[1, 1].subs(eps_a, 0))
    g_aa2 = sp.simplify(sp.series(Gaf[0, 0], eps_a, 0, 3).removeO() / eps_a**2)
    g_af1 = sp.simplify(sp.series(Gaf[0, 1], eps_a, 0, 2).removeO() / eps_a)
    g_eff = sp.simplify(g_aa2 - g_af1**2 / g_ff)
    kap_eff = sp.simplify(1 + g_af1 / g_ff)
    b_a0 = sp.simplify((Q.T * ((1 / (rho * h)) * sp.Matrix([f0_ps * s1_ps * xc - xc / 2, f0_ps * s2_ps * xs - xs / 2])))[0].subs(eps_a, 0))
    assert sp.simplify(g_eff - P * e / (d * h * rho * (e**2 + 1))) == 0
    assert sp.simplify(kap_eff - 2 / (e**2 + 1)) == 0
    assert sp.simplify(b_a0 - 1 / (2 * e * h * rho)) == 0

    # Verify exact 4x4 decoupling det([[P/h, C*P],[A, -h]]) = -P*(1+C*A) = -B
    A_s, C_s = sp.symbols("A_s C_s", positive=True)
    assert sp.simplify(sp.Matrix([[P / h, C_s * P], [A_s, -h]]).det() + P * (1 + C_s * A_s)) == 0

    return {"all_passed": True, "checks": 9}


def check_plastic_branch():
    """Part 1: Plastic branch zeta = P/(2 Delta) high-precision verification."""
    e, betaA = 2.0, 21.0
    # 1. Pure shear k^(2/3) convergence up to k = 1e12 (mpmath dps=80)
    Lam_pred = float((mp.mpf(2)**(-mp.mpf(2) / 3) / (e * mp.mpf(e**2 + 1)**(mp.mpf(1) / 3))) * mp.mpf(betaA)**(mp.mpf(2) / 3))
    s_pred = float((mp.mpf(2)**(-mp.mpf(1) / 3) / e) * mp.mpf(betaA)**(mp.mpf(1) / 3) * mp.mpf(e**2 + 1)**(mp.mpf(1) / 3))
    ps_conv = []
    for k_exp in [2, 4, 6, 8, 10, 12]:
        k = mp.mpf(10)**k_exp
        th = mp.pi / 4 - mp.mpf(str(s_pred)) * k**(-mp.mpf(2) / 3)
        M = build_M3_mp(1, -1, e, betaA, k, th, mode="plastic", dps=80)
        mr = float(max_re_mp(M))
        ratio = mr / (10.0**(2.0 * k_exp / 3.0))
        ps_conv.append({"k": f"1e{k_exp}", "max_re": mr, "ratio_k23": ratio,
                        "rel_err": abs(ratio - Lam_pred) / Lam_pred})

    # Verify exact ray in pure shear gives Re=0 and ||exp(t M)||_2 / k -> ba * (1 - exp(-gamma_p * t)) / gamma_p
    ps_exact_ray = []
    ba_ps = mp.mpf(1) / (2 * mp.mpf(e))
    bf_ps = mp.mpf(-1) / 2
    gff_ps = mp.mpf(e**2 + 1) / (4 * mp.mpf(e))
    gam_p = mp.mpf(betaA) * (-bf_ps) / gff_ps
    pred_exact_ray = float(ba_ps * (1 - mp.exp(-gam_p)) / gam_p)
    for k_exp in [2, 4, 6]:
        k = mp.mpf(10)**k_exp
        M = build_M3_mp(1, -1, e, betaA, k, mp.pi / 4, mode="plastic", dps=80)
        mr = float(max_re_mp(M))
        nrm = float(expm_norm2_mp(M, t=1))
        ps_exact_ray.append({"k": f"1e{k_exp}", "max_re": mr, "norm_t1": nrm, "norm_over_k": nrm / float(k), "ba_pred": pred_exact_ray})

    # Verify pure shear survives nonzero vorticity (simple shear) and 0th-order terms & 4x4 formulation
    simple_shear_4x4 = []
    for k_exp in [2, 4, 6]:
        k = 10.0**k_exp
        # u_bar = (2 x2, 0) => D = [[0,1],[1,0]] (principal values +1,-1), omega = 1
        th = np.pi / 4 - s_pred * k**(-2.0 / 3.0)
        M4 = build_M4_np(1.0, -1.0, e, 1.0, 1.0, 1.0, 20.0, 1.0, 1.0, k, th, mode="plastic", zero_order=True, omega=1.0)
        mr = float(np.max(np.linalg.eigvals(M4).real))
        ratio = mr / k**(2.0 / 3.0)
        simple_shear_4x4.append({"k": f"1e{k_exp}", "max_re": mr, "ratio_k23": ratio, "rel_err": abs(ratio - Lam_pred) / Lam_pred})

    # Verify pure shear k^(2/3) across e in {0.5, 1/sqrt(3), 1, 2, 4} and C in {0, 20}
    ps_params = []
    for e_v, C_v in [(0.5, 20.0), (1.0 / np.sqrt(3.0), 20.0), (1.0, 20.0), (2.0, 0.0), (4.0, 20.0)]:
        bA = 1.0 + C_v
        Lp = 2.0**(-2.0 / 3.0) * bA**(2.0 / 3.0) / (e_v * (e_v**2 + 1.0)**(1.0 / 3.0))
        sp_v = 2.0**(-1.0 / 3.0) * bA**(1.0 / 3.0) * (e_v**2 + 1.0)**(1.0 / 3.0) / e_v
        k = mp.mpf(10)**9
        th = mp.pi / 4 - mp.mpf(str(sp_v)) * k**(-mp.mpf(2) / 3)
        M = build_M3_mp(1, -1, e_v, bA, k, th, mode="plastic", dps=80)
        ratio = float(max_re_mp(M)) / float(k**(mp.mpf(2) / 3))
        ps_params.append({"e": e_v, "C": C_v, "pred": Lp, "num_k1e9": ratio, "rel_err": abs(ratio - Lp) / Lp})

    # 2. Divergent ray (det <= 0, div > 0): exact c_g * k scaling
    div_cases = []
    for name, d1, d2 in [("uniaxial_div", 1.0, 0.0), ("mixed_div", 1.0, -0.5)]:
        trD = d1 + d2
        Del = np.sqrt(trD**2 + (d1 - d2)**2 / e**2)
        cg_pred = np.sqrt(betaA * trD / (2.0 * e**2 * (Del + trD)))
        ray = 0.0 if d2 == 0.0 else float(mp.atan(mp.sqrt(mp.mpf(str(-d2 / d1)))))
        rows = []
        for k_exp in [2, 4, 6]:
            M = build_M3_mp(d1, d2, e, betaA, 10**k_exp, ray, mode="plastic", dps=80)
            mr = float(max_re_mp(M))
            rows.append({"k": f"1e{k_exp}", "max_re": mr, "ratio_k": mr / (10.0**k_exp), "rel_err": abs(mr / 10.0**k_exp - cg_pred) / cg_pred})
        div_cases.append({"case": name, "cg_pred": cg_pred, "rows": rows})

    # 3. Canonical plastic-branch overview (angle grid convergence check!)
    overview = []
    canon = [
        ("iso_conv", -1.0, -1.0),
        ("aniso_conv", -2.0, -0.5),
        ("uniaxial_conv", -1.0, 0.0),
        ("mixed_conv_60", np.cos(np.radians(-60)), np.sin(np.radians(-60))),
        ("mixed_conv_45p5", np.cos(np.radians(-45.5)), np.sin(np.radians(-45.5))),
        ("pure_shear", 1.0, -1.0),
        ("mixed_div", 1.0, -0.5),
        ("uniaxial_div", 1.0, 0.0),
        ("aniso_div", 2.0, 0.5),
        ("iso_div", 1.0, 1.0),
    ]
    for name, d1, d2 in canon:
        if d1 * d2 > 0 or (d1 + d2) < 0:
            # verify sup Re lambda converges as k -> inf (mpmath for exact rays, dense float64 away)
            ray = None
            if d1 * d2 <= 0:
                ray = np.pi / 2 if d1 == 0 else (0.0 if d2 == 0 else np.arctan(np.sqrt(-d2 / d1)))
            ths = np.linspace(0, np.pi, 721)[:-1]
            if ray is not None:
                ths = np.array([t for t in ths if min(abs(t - ray), abs(t - (np.pi - ray)), np.pi - abs(t - ray)) > 1e-4])
            # high-k finite limit via lam_inf
            lam_vals = []
            for th in ths:
                M = build_M3_np(d1, d2, e, betaA, 1e4, th, mode="plastic")
                # exact lam_inf formula avoids roundoff
                trD, dev = d1 + d2, d1 - d2
                Del = np.sqrt(trD**2 + dev**2 / e**2)
                f0 = 1.0 / (2.0 * Del)
                s1, s2 = trD + dev / e**2, trD - dev / e**2
                xi1, xi2 = np.cos(th), np.sin(th)
                v1, v2 = s1 * xi1 / Del, s2 * xi2 / Del
                G11 = f0 * (xi1**2 + 1 / e**2 - v1**2)
                G12 = f0 * (xi1 * xi2 - v1 * v2)
                G22 = f0 * (xi2**2 + 1 / e**2 - v2**2)
                b1, b2 = (f0 * s1 - 0.5) * xi1, (f0 * s2 - 0.5) * xi2
                detG = G11 * G22 - G12**2
                lam_vals.append(betaA * ((G22 * xi1 - G12 * xi2) * b1 + (-G12 * xi1 + G11 * xi2) * b2) / detG)
            max_linf = float(np.max(lam_vals))
            ray_re = float(max_re_mp(build_M3_mp(d1, d2, e, betaA, 10**6, ray, mode="plastic", dps=80))) if ray is not None else None
            overview.append({"case": name, "div": float(d1 + d2), "det": float(d1 * d2),
                             "max_lam_inf": max_linf, "ray_re_k1e6": ray_re,
                             "well_posed_plastic": True})
        else:
            overview.append({"case": name, "div": float(d1 + d2), "det": float(d1 * d2),
                             "well_posed_plastic": False})

    # 4. Angle-grid convergence for pure_shear tanh at S=100 (and plastic near-shear)
    grid_conv = []
    for Nth in [360, 720, 1440, 2880]:
        d1, d2 = np.cos(np.radians(-45.5)), np.sin(np.radians(-45.5))
        ths = np.linspace(0, np.pi, Nth + 1)[:-1]
        best = -1e9
        for th in ths:
            if abs(d1 * np.sin(th)**2 + d2 * np.cos(th)**2) < 1e-10:
                continue
            val = float(lam_inf_mp(d1, d2, e, betaA, th, mode="plastic", dps=50))
            if val > best:
                best = val
        grid_conv.append({"N_theta": Nth, "max_lam_inf": best})

    return {
        "pure_shear_k23_pred": Lam_pred,
        "pure_shear_s_pred": s_pred,
        "pure_shear_convergence": ps_conv,
        "pure_shear_exact_ray": ps_exact_ray,
        "simple_shear_4x4": simple_shear_4x4,
        "pure_shear_param_sweep": ps_params,
        "divergent_ray_convergence": div_cases,
        "overview": overview,
        "angle_grid_conv_m45p5": grid_conv,
    }


def check_tanh_high_strain():
    """Part 2: Tanh smoother zeta = K P tanh[1/(2 K Delta)] with fixed K=1, S -> inf."""
    e, betaA, K = 2.0, 21.0, 1.0
    # 1. Exact critical chi_c(e) table
    chi_table = []
    for e_v in [0.25, 0.5, 1.0 / np.sqrt(3.0), 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 10.0]:
        xc = chi_c_exact(e_v)
        d1, d2 = chi_to_dh(xc, e_v)
        phi_c = float(np.degrees(np.arctan2(d2, d1)))
        chi_sig = (e_v**2 - 1.0) / (e_v**2 + 1.0)
        d1s, d2s = chi_to_dh(chi_sig, e_v)
        phi_sig = float(np.degrees(np.arctan2(d2s, d1s)))
        chi_table.append({"e": e_v, "chi_c": xc, "phi_c_deg": phi_c, "chi_sig1": chi_sig, "phi_sig1_deg": phi_sig,
                          "det_sign_at_chi_c": "+" if d1 * d2 > 1e-12 else ("0" if abs(d1 * d2) <= 1e-12 else "-")})

    # 2. Pure shear tanh K S^2 convergence (mpmath dps=80) up to S = 1e5
    c_ps_pred = 2.0 * np.sqrt(6.0) * betaA * K / (e**2 * np.sqrt(e**2 + 1.0))
    eps_ps_pred = -np.sqrt(e**2 + 1.0) / (4.0 * np.sqrt(6.0) * K)
    ps_tanh = []
    for S_exp in [1, 2, 3, 4, 5]:
        S = mp.mpf(10)**S_exp
        th = mp.pi / 4 + mp.mpf(str(eps_ps_pred)) / S
        val = float(lam_inf_mp(S, -S, e, betaA, th, mode="tanh", K=K, dps=80))
        ratio = val / float(S**2)
        ps_tanh.append({"S": f"1e{S_exp}", "lam_inf": val, "ratio_S2": ratio,
                        "rel_err": abs(ratio - c_ps_pred) / c_ps_pred})

    # Check angle-grid convergence for pure_shear tanh at S=100
    ps_grid_S100 = []
    for N_ep in [21, 41, 81, 161]:
        eps_grid = np.linspace(3.0 * eps_ps_pred / 100.0, 0.2 * eps_ps_pred / 100.0, N_ep)
        best = max(float(lam_inf_mp(100, -100, e, betaA, mp.pi / 4 + mp.mpf(str(ep)), mode="tanh", K=K, dps=60)) for ep in eps_grid)
        ps_grid_S100.append({"N_eps": N_ep, "opt_ratio_S2": best / 1e4})

    # 3. Divergent ray tanh K^2 S^3 convergence (mpmath dps=80) up to S = 1e4
    div_tanh = []
    for name, dh1, dh2 in [("uniaxial_div", 1.0, 0.0), ("mixed_div", 1.0, -0.5)]:
        trD = dh1 + dh2
        Del_h = np.sqrt(trD**2 + (dh1 - dh2)**2 / e**2)
        c_pred = 6.0 * betaA * K**2 * Del_h * trD * (Del_h - trD)
        ray = mp.mpf(0) if dh2 == 0.0 else mp.atan(mp.sqrt(mp.mpf(str(-dh2 / dh1))))
        rows = []
        for S_exp in [1, 2, 3, 4]:
            S = mp.mpf(10)**S_exp
            val = float(lam_inf_mp(S * dh1, S * dh2, e, betaA, ray, mode="tanh", K=K, dps=80))
            ratio = val / float(S**3)
            rows.append({"S": f"1e{S_exp}", "lam_inf_ray": val, "ratio_S3": ratio,
                         "rel_err": abs(ratio - c_pred) / c_pred})
        div_tanh.append({"case": name, "c_pred": c_pred, "rows": rows})

    # 4. S^1 blowup cases: aniso_div (d=2,0.5) and convergent near-shear (phi=-45.5 deg)
    s1_tanh = []
    for name, dh1, dh2, th_deg in [
        ("aniso_div", 2.0, 0.5, 0.0),
        ("mixed_conv_45p5", np.cos(np.radians(-45.5)), np.sin(np.radians(-45.5)), 139.0),
    ]:
        th = mp.mpf(str(np.radians(th_deg)))
        c_pred = float(lam_inf_mp(dh1, dh2, e, betaA, th, mode="plastic", dps=80))
        rows = []
        for S_exp in [1, 2, 3, 4]:
            S = mp.mpf(10)**S_exp
            val = float(lam_inf_mp(S * dh1, S * dh2, e, betaA, th, mode="tanh", K=K, dps=80))
            ratio = val / float(S)
            rows.append({"S": f"1e{S_exp}", "lam_inf": val, "ratio_S1": ratio, "rel_err": abs(ratio - c_pred) / abs(c_pred)})
        s1_tanh.append({"case": name, "th_deg": th_deg, "c_pred": c_pred, "rows": rows})

    # 5. Non-normal growth (sqrt(S t)) for iso_div (chi_D=1) and e=0.5 chi_c=-0.6 (sigma_1=0)
    zs = np.linspace(0.5, 2.0, 200001)
    vals_z = (1.0 - np.exp(-zs**2)) / zs
    im = int(np.argmax(vals_z))
    c_z, z_star = float(vals_z[im]), float(zs[im])

    iso_div_nn = []
    pred_iso = 2.0 * e * betaA * c_z
    for S in [10, 100, 1000, 10000]:
        Del = 2.0 * S
        x = 1.0 / (2.0 * K * Del)
        f0 = K * np.tanh(x)
        alpha = f0 - 1.0 / (2.0 * Del * np.cosh(x)**2)
        gL = f0 / e**2 + alpha
        k_opt = z_star / np.sqrt(gL)
        M = build_M3_np(S, S, e, betaA, k_opt, 0.0, mode="tanh", K=K)
        nrm = float(np.linalg.norm(expm(M), ord=2))
        max_re = float(np.max(np.linalg.eigvals(M).real))
        iso_div_nn.append({"S": S, "k_opt": k_opt, "max_re": max_re, "norm_t1": nrm,
                           "ratio_sqrtS": nrm / np.sqrt(S), "rel_err": abs(nrm / np.sqrt(S) - pred_iso) / pred_iso})

    e05_sig0_nn = []
    e05 = 0.5
    dh1_05, dh2_05 = chi_to_dh(-0.6, e05)
    Del_h05 = np.sqrt((dh1_05 + dh2_05)**2 + (dh1_05 - dh2_05)**2 / e05**2)
    pred_e05 = e05 * betaA * c_z * np.sqrt(2.0 * Del_h05)
    for S in [10, 100, 1000, 10000]:
        Del = S * Del_h05
        x = 1.0 / (2.0 * K * Del)
        f0 = K * np.tanh(x)
        alpha = f0 - 1.0 / (2.0 * Del * np.cosh(x)**2)
        gL = f0 / e05**2 + alpha
        k_opt = z_star / np.sqrt(gL)
        M = build_M3_np(S * dh1_05, S * dh2_05, e05, betaA, k_opt, 0.0, mode="tanh", K=K)
        nrm = float(np.linalg.norm(expm(M), ord=2))
        e05_sig0_nn.append({"S": S, "k_opt": k_opt, "norm_t1": nrm, "ratio_sqrtS": nrm / np.sqrt(S),
                            "rel_err": abs(nrm / np.sqrt(S) - pred_e05) / pred_e05})

    # 6. Uniform-in-(k, S) bounded cases: sup_{k,theta} ||exp(t M_K)||_2 and Kreiss K(0)
    bounded_nn = []
    xc2 = chi_c_exact(e)
    d1c2, d2c2 = chi_to_dh(xc2, e)
    for name, dh1, dh2 in [
        ("iso_conv", -1.0 / np.sqrt(2), -1.0 / np.sqrt(2)),
        ("uniaxial_conv", 0.0, -1.0),
        ("mixed_conv_60", np.cos(np.radians(-60)), np.sin(np.radians(-60))),
        ("mixed_conv_47", np.cos(np.radians(-47)), np.sin(np.radians(-47))),
        ("exact_chi_c_e2", d1c2, d2c2),
    ]:
        rows = []
        for S in [1, 10, 100, 1000, 10000]:
            ks = np.unique(np.concatenate([np.logspace(-2, 2, 25), np.sqrt(S) * np.logspace(-1, 1, 11), S * np.logspace(-1, 1, 11)]))
            ths = np.linspace(0, np.pi, 37)
            best_n = 0.0
            for th in ths:
                for k in ks:
                    M = build_M3_np(S * dh1, S * dh2, e, betaA, k, th, mode="tanh", K=K)
                    if np.linalg.norm(M) < 1e5:
                        n = float(np.linalg.norm(expm(M), ord=2))
                        if n > best_n:
                            best_n = n
            rows.append({"S": S, "sup_norm_t1": best_n})
        bounded_nn.append({"case": name, "rows": rows})

    # 7. Formulation III (with 0th-order terms -L u_tilde - div(u_bar) p_tilde) for nearly iso div
    form3 = []
    for pd in [42.0, 42.5, 43.0, 44.0, 45.0]:
        dh1, dh2 = np.cos(np.radians(pd)), np.sin(np.radians(pd))
        linf0 = float(lam_inf_mp(dh1, dh2, e, betaA, 0.0, mode="plastic", dps=60))
        net = linf0 - (dh1 + dh2)
        rows = []
        for S in [10, 100, 1000]:
            best_n = 0.0
            for t in [0.1 / S, 1.0 / S, 0.5]:
                for k in np.unique(np.concatenate([np.sqrt(S) * np.logspace(-1, 1, 13), S * np.logspace(-1, 1, 13)])):
                    M = build_M3_np(S * dh1, S * dh2, e, betaA, k, 0.0, mode="tanh", K=K, zero_order=True)
                    evs = np.linalg.eigvals(M)
                    if np.max(evs.real) * t > 100.0:
                        best_n = float("inf")
                    elif np.max(evs.real) * t > 5.0:
                        # lower bound ||exp(t M)||_2 >= exp(t * max Re lambda)
                        best_n = max(best_n, float(np.exp(np.max(evs.real) * t)))
                    elif np.linalg.norm(t * M) < 1e4:
                        n = float(np.linalg.norm(expm(t * M), ord=2))
                        if n > best_n:
                            best_n = n
            rows.append({"S": S, "sup_norm": best_n})
        form3.append({"phi_deg": pd, "lam_inf_minus_div": net, "rows": rows})

    # 8. Exact Kreiss constant convergence at phi = -47 deg and exact phi_c(2) (grid refinement!)
    kreiss_conv = []
    for label, dh1, dh2 in [("mixed_conv_60", np.cos(np.radians(-60)), np.sin(np.radians(-60))),
                            ("mixed_conv_47", np.cos(np.radians(-47)), np.sin(np.radians(-47))),
                            ("exact_chi_c_e2", d1c2, d2c2)]:
        res_grid = []
        for N_th, N_k, N_z in [(37, 21, 13), (73, 31, 19)]:
            ths = np.linspace(0, np.pi, N_th)
            kaps = np.logspace(-2, 3, N_k)
            rezs = np.logspace(-4, 2, N_z)
            best_K = 0.0
            for eps in [0.0, 1e-2]:
                trD, dev = dh1 + dh2, dh1 - dh2
                Del_h = np.sqrt(trD**2 + dev**2 / e**2)
                K_eff = 1.0 / (2.0 * eps * Del_h) if eps > 0 else None
                for th in ths:
                    for kap in kaps:
                        M = build_M3_np(dh1, dh2, e, betaA, kap, th,
                                        mode="plastic" if eps == 0 else "tanh",
                                        K=1.0 if eps == 0 else K_eff)
                        evs = np.linalg.eigvals(M)
                        imzs = np.concatenate([[0.0], evs.imag])
                        for rez in rezs:
                            for imz in imzs:
                                z = rez + 1j * imz
                                try:
                                    sv = np.linalg.svd(z * np.eye(3) - M, compute_uv=False)[-1]
                                    val = rez / sv
                                    if val > best_K:
                                        best_K = float(val)
                                except np.linalg.LinAlgError:
                                    continue
            res_grid.append({"grid": f"{N_th}x{N_k}x{N_z}", "K0": best_K})
        kreiss_conv.append({"case": label, "grids": res_grid})

    # 9. Lyapunov matrix H > 0, H Mhat + Mhat^H H <= 0 verification (Region 3a & 3b)
    lyap_results = []
    # Region 3b (near degenerate rays) in high-precision-safe check
    for label, d1, d2, delta0, kmin in [
        ("uniaxial_conv", 0.0, -1.0, 0.10, 500.0),
        ("mixed_conv_60", np.cos(np.radians(-60)), np.sin(np.radians(-60)), 0.08, 500.0),
        ("mixed_conv_47", np.cos(np.radians(-47)), np.sin(np.radians(-47)), 0.05, 1000.0),
        ("exact_chi_c_e2", d1c2, d2c2, 0.05, 1000.0),
    ]:
        trD, dev = d1 + d2, d1 - d2
        Del = np.sqrt(trD**2 + dev**2 / e**2)
        ray = np.pi / 2 if d1 == 0 else np.arctan(np.sqrt(-d2 / d1))
        s1, s2 = trD + dev / e**2, trD - dev / e**2
        worst_q = -1e9
        for eps in [0.0, 1e-4, 1e-2, 0.05]:
            r = 1.0 if eps == 0 else np.tanh(eps) / eps
            mu = 1.0 if eps == 0 else 2 * eps / np.sinh(2 * eps)
            f0, alpha = r / (2 * Del), r * (1 - mu) / (2 * Del)
            for dth in np.linspace(-delta0, delta0, 41):
                th = ray + dth
                xi = np.array([np.cos(th), np.sin(th)])
                v = np.array([s1 * xi[0] / Del, s2 * xi[1] / Del])
                Gc = np.array([[xi[0]**2 + 1 / e**2, xi[0] * xi[1]], [xi[0] * xi[1], xi[1]**2 + 1 / e**2]])
                G = f0 * (Gc - np.outer(v, v)) + alpha * np.outer(v, v)
                b = np.array([(f0 * s1 - 0.5) * xi[0], (f0 * s2 - 0.5) * xi[1]])
                evals, evecs = np.linalg.eigh(G)
                ga, gf = max(0.0, evals[0]), evals[1]
                ha, hf = evecs[:, 0], evecs[:, 1]
                if b @ ha < 0:
                    ha = -ha
                ba, bf, xia, xif = b @ ha, b @ hf, xi @ ha, xi @ hf
                for kap in [kmin, 5 * kmin, 1e5]:
                    M = np.array([[-kap**2 * ga, 0.0, 1j * kap * ba],
                                  [0.0, -kap**2 * gf, 1j * kap * bf],
                                  [-1j * kap * betaA * xia, -1j * kap * betaA * xif, 0.0]], dtype=complex)
                    T = np.array([[1.0, 0.0, 0.0],
                                  [0.0, -1j * betaA * xif / (kap * gf), 1.0],
                                  [0.0, 1.0, -1j * bf / (kap * gf)]], dtype=complex)
                    Mhat = T @ M @ np.linalg.inv(T)
                    ac = 0.05 * (-bf * xif) / (kap * (1.0 + kap * ga))
                    H = np.array([[1.0 / ba, 1j * ac, 0.0],
                                  [-1j * ac, 1.0 / (-betaA * xia), 0.0],
                                  [0.0, 0.0, 1.0]], dtype=complex)
                    assert np.linalg.eigvalsh(H)[0] > 0
                    Q = H @ Mhat + Mhat.conj().T @ H
                    worst_q = max(worst_q, float(np.max(np.linalg.eigvalsh(Q))))
        lyap_results.append({"region": "3b_near_ray", "case": label, "max_eig_Q": worst_q})

    # Region 3a (slow-fast, with analytically sufficient M0 and kappa_1)
    for label, d1, d2, delta0 in [
        ("iso_conv", -1.0 / np.sqrt(2), -1.0 / np.sqrt(2), 0.0),
        ("aniso_conv", -2.0 / np.sqrt(4.25), -0.5 / np.sqrt(4.25), 0.0),
        ("uniaxial_conv", 0.0, -1.0, 0.10),
        ("mixed_conv_60", np.cos(np.radians(-60)), np.sin(np.radians(-60)), 0.08),
        ("mixed_conv_47", np.cos(np.radians(-47)), np.sin(np.radians(-47)), 0.05),
    ]:
        trD, dev = d1 + d2, d1 - d2
        Del = np.sqrt(trD**2 + dev**2 / e**2)
        s1, s2 = trD + dev / e**2, trD - dev / e**2
        rays = []
        if d1 * d2 <= 0:
            rays = [np.pi / 2] if d1 == 0 else [np.arctan(np.sqrt(-d2 / d1)), np.pi - np.arctan(np.sqrt(-d2 / d1))]
        # First pass: compute exact bounds gmin, c_inf, max_norm_Ginvb, max_b
        gmin, c_inf, max_Ginvb, max_b = 1e9, 1e9, 0.0, 0.0
        for eps in [0.0, 1e-4, 1e-2, 0.05]:
            r = 1.0 if eps == 0 else np.tanh(eps) / eps
            mu = 1.0 if eps == 0 else 2 * eps / np.sinh(2 * eps)
            f0, alpha = r / (2 * Del), r * (1 - mu) / (2 * Del)
            for th in np.linspace(0, np.pi, 361):
                if any(min(abs(th - ry), np.pi - abs(th - ry)) < delta0 for ry in rays):
                    continue
                xi = np.array([np.cos(th), np.sin(th)])
                v = np.array([s1 * xi[0] / Del, s2 * xi[1] / Del])
                Gc = np.array([[xi[0]**2 + 1 / e**2, xi[0] * xi[1]], [xi[0] * xi[1], xi[1]**2 + 1 / e**2]])
                G = f0 * (Gc - np.outer(v, v)) + alpha * np.outer(v, v)
                b = np.array([(f0 * s1 - 0.5) * xi[0], (f0 * s2 - 0.5) * xi[1]])
                gmin = min(gmin, float(np.linalg.eigvalsh(G)[0]))
                Gb = np.linalg.solve(G, b)
                c_inf = min(c_inf, float(-betaA * (xi @ Gb)))
                max_Ginvb = max(max_Ginvb, float(np.linalg.norm(Gb)))
                max_b = max(max_b, float(np.linalg.norm(b)))
        M0 = 2.0 * betaA**2 / (c_inf * gmin)
        C0 = betaA * max_Ginvb
        C1 = betaA * max_Ginvb**2
        # Analytically sufficient kappa_1 from Cauchy-Schwarz on Q = H Mhat + Mhat^H H:
        # (1) fast block: M0*gmin*kap^2 - 2*M0*C0 >= M0*gmin*kap^2 / 2  => kap^2 >= 4*C0/gmin
        # (2) cross term: 2*M0*C1/kap <= 2*sqrt( (M0*gmin*kap^2/2) * (c_inf/2) ) => kap^2 >= 4*M0*C1^2/(c_inf*gmin)
        k1 = max(20.0 * max_Ginvb, np.sqrt(4.0 * C0 / gmin), np.sqrt(4.0 * M0 * C1**2 / (c_inf * gmin)), 10.0)
        worst_q = -1e9
        mp.mp.dps = 80
        for eps in [0.0, 1e-4, 1e-2, 0.05]:
            r = mp.mpf(1) if eps == 0 else mp.tanh(mp.mpf(str(eps))) / mp.mpf(str(eps))
            mu = mp.mpf(1) if eps == 0 else 2 * mp.mpf(str(eps)) / mp.sinh(2 * mp.mpf(str(eps)))
            Del_mp = mp.sqrt(mp.mpf(str(trD))**2 + mp.mpf(str(dev))**2 / mp.mpf(str(e))**2)
            f0_m, alpha_m = r / (2 * Del_mp), r * (1 - mu) / (2 * Del_mp)
            s1_m, s2_m = mp.mpf(str(s1)), mp.mpf(str(s2))
            for th_f in np.linspace(0, np.pi, 37):
                if any(min(abs(th_f - ry), np.pi - abs(th_f - ry)) < delta0 for ry in rays):
                    continue
                th_m = mp.mpf(str(th_f))
                xi_m = mp.matrix([mp.cos(th_m), mp.sin(th_m)])
                v_m = mp.matrix([s1_m * xi_m[0] / Del_mp, s2_m * xi_m[1] / Del_mp])
                e2_m = mp.mpf(str(e))**2
                G_m = mp.matrix([
                    [f0_m * (xi_m[0]**2 + 1 / e2_m - v_m[0]**2) + alpha_m * v_m[0]**2,
                     f0_m * (xi_m[0] * xi_m[1] - v_m[0] * v_m[1]) + alpha_m * v_m[0] * v_m[1]],
                    [f0_m * (xi_m[0] * xi_m[1] - v_m[0] * v_m[1]) + alpha_m * v_m[0] * v_m[1],
                     f0_m * (xi_m[1]**2 + 1 / e2_m - v_m[1]**2) + alpha_m * v_m[1]**2],
                ])
                b_m = mp.matrix([(f0_m * s1_m - mp.mpf("0.5")) * xi_m[0], (f0_m * s2_m - mp.mpf("0.5")) * xi_m[1]])
                Gb_m = mp.lu_solve(G_m, b_m)
                xi_Gb = (xi_m.T * Gb_m)[0]
                bA_m = mp.mpf(str(betaA))
                M0_m = mp.mpf(str(M0))
                for kap_f in [k1, 5.0 * k1]:
                    kap_m = mp.mpf(str(kap_f))
                    Mhat = mp.matrix(3, 3)
                    for ii in range(2):
                        for jj in range(2):
                            Mhat[ii, jj] = -kap_m**2 * G_m[ii, jj] - bA_m * Gb_m[ii] * xi_m[jj]
                        Mhat[ii, 2] = -1j * (bA_m / kap_m) * Gb_m[ii] * xi_Gb
                        Mhat[2, ii] = -1j * kap_m * bA_m * xi_m[ii]
                    Mhat[2, 2] = bA_m * xi_Gb
                    H_m = mp.diag([M0_m, M0_m, mp.mpf(1)])
                    Q_m = H_m * Mhat + Mhat.T.conjugate() * H_m
                    qm = float(max(ev.real for ev in mp.eig(Q_m)[0]))
                    worst_q = max(worst_q, qm)
        lyap_results.append({"region": "3a_slow_fast", "case": label, "M0": M0, "kappa_1": k1, "max_eig_Q": worst_q})

    # 10. Realistic dimensional Hibler sea-ice parameter illustration
    P0, C, rho, h, A, e_r, K_r = 2.75e4, 20.0, 900.0, 1.0, 1.0, 2.0, 2.5e8
    P_r = P0 * h * np.exp(-C * (1.0 - A))
    bA_r = 1.0 + C * A
    dim_examples = []
    for S_r in [1e-6, 1e-5]:
        # Pure shear d1 = S_r/sqrt(2), d2 = -S_r/sqrt(2)
        d_ps = S_r / np.sqrt(2.0)
        lam_ps_max = 2.0 * np.sqrt(6.0) * bA_r * K_r * d_ps**2 / (e_r**2 * np.sqrt(e_r**2 + 1.0))
        # Uniaxial div d1 = S_r, d2 = 0
        Del_u = S_r * np.sqrt(1.0 + 1.0 / e_r**2)
        lam_ud_max = 6.0 * bA_r * K_r**2 * Del_u * S_r * (Del_u - S_r)
        # Wavevector scale k_* for pure shear tanh: balance k^2 f0 ~ k? Actually lambda_inf occurs at k -> inf;
        # half-max occurs where k^2 * alpha ~ lam_max!
        Del_ps = 2.0 * d_ps / e_r
        alpha_ps = 1.0 / (12.0 * K_r**2 * Del_ps**3)
        # k_half^2 * (P_r/(rho*h)) * alpha_ps * (1/e_r^2) ~ lam_ps_max => compute wavelength 2*pi/k_half
        k_half = np.sqrt(lam_ps_max / ((P_r / (rho * h)) * alpha_ps / e_r**2))
        dim_examples.append({
            "S_s_inv": S_r, "K_Delta_ps": K_r * Del_ps,
            "pure_shear_lam_max_s_inv": lam_ps_max, "pure_shear_efold_s": 1.0 / lam_ps_max,
            "pure_shear_char_wavelength_m": 2.0 * np.pi / k_half,
            "uniaxial_div_lam_max_s_inv": lam_ud_max, "uniaxial_div_efold_s": 1.0 / lam_ud_max,
        })

    return {
        "chi_c_table": chi_table,
        "pure_shear_tanh_pred": {"c_KS2": c_ps_pred, "eps_KS": eps_ps_pred},
        "pure_shear_tanh_convergence": ps_tanh,
        "pure_shear_tanh_grid_S100": ps_grid_S100,
        "divergent_ray_tanh_convergence": div_tanh,
        "S1_blowup_convergence": s1_tanh,
        "iso_div_nonnormal": {"c_z": c_z, "z_star": z_star, "pred_sqrtS": pred_iso, "rows": iso_div_nn},
        "e05_sigma1_zero_nonnormal": {"pred_sqrtS": pred_e05, "rows": e05_sig0_nn},
        "bounded_nonnormal_S_sweep": bounded_nn,
        "formulation_III_zero_order": form3,
        "kreiss_convergence": kreiss_conv,
        "lyapunov_verification": lyap_results,
        "dimensional_examples": dim_examples,
    }


def make_phase_diagram(path):
    fig, ax = plt.subplots(figsize=(7.6, 5.2), dpi=180)
    es = np.logspace(np.log10(0.2), np.log10(6.0), 400)
    chi_c_vals = np.array([chi_c_exact(ev) for ev in es])
    chi_sig_vals = (es**2 - 1.0) / (es**2 + 1.0)
    chi_uni_conv = -es / np.sqrt(es**2 + 1.0)
    chi_uni_div = es / np.sqrt(es**2 + 1.0)

    # Fill regions
    ax.fill_between(es, -1.0, chi_c_vals, color="#2b83ba", alpha=0.35, label=r"Retained uniform-in-$(k,S)$ bound ($\chi_D < \chi_c(e)$)")
    ax.fill_between(es, chi_c_vals, 0.0, color="#fdae61", alpha=0.45, label=r"Tanh high-strain $O(S^1)$ blowup ($\chi_c < \chi_D < 0$)")
    ax.fill_between(es, 0.0, chi_uni_div, color="#d7191c", alpha=0.35, label=r"Plastic $O(k)$ / Tanh $O(K^2 S^3)$ ($0 < \chi_D \leq \chi_{\mathrm{uni}+}$)")
    ax.fill_between(es, chi_uni_div, 1.0, color="#abdda4", alpha=0.45, label=r"Aniso. biaxial div.: Plastic well-posed, Tanh $O(S^1)$")

    ax.plot(es, chi_c_vals, "k-", lw=2.2, label=r"$\chi_c(e)$ exact boundary")
    ax.plot(es, np.zeros_like(es), color="#7b3294", lw=2.0, ls="--", label=r"Pure shear ($\chi_D=0$): Plastic $O(k^{2/3})$, Tanh $O(K S^2)$")
    ax.plot(es, chi_sig_vals, color="#555555", lw=1.3, ls=":", label=r"$\sigma_1^{\mathrm{plast}}=0$: $\chi_D=(e^2-1)/(e^2+1)$")
    ax.plot(es, chi_uni_conv, color="#1a5276", lw=1.2, ls="-.", label=r"$\det\bar{D}=0$ (uniaxial conv./div.)")
    ax.plot(es, chi_uni_div, color="#1a5276", lw=1.2, ls="-.")
    ax.plot(es, np.ones_like(es), color="#000000", lw=1.8, ls=(0, (3, 1, 1, 1)), label=r"Iso. div. ($\chi_D=1$): Tanh $O(\sqrt{St})$ non-normal")
    ax.axvline(2.0, color="gray", lw=0.8, ls="--")
    ax.text(2.05, -0.92, "Hibler\n$e=2$", fontsize=8.5, color="#333333")

    ax.set_xscale("log")
    ax.set_xlim(0.2, 6.0)
    ax.set_ylim(-1.02, 1.06)
    ax.set_xticks([0.2, 0.5, 1.0 / np.sqrt(3.0), 1.0, 2.0, 4.0, 6.0])
    ax.set_xticklabels(["0.2", "0.5", r"$1/\sqrt{3}$", "1", "2", "4", "6"])
    ax.set_xlabel(r"Yield ellipse aspect ratio $e$", fontsize=11)
    ax.set_ylabel(r"Divergence ratio $\chi_D = \mathrm{div}\,\bar{u} / \bar{\Delta}$", fontsize=11)
    ax.set_title("2D Hibler Linear Well-Posedness Phase Diagram (Plastic & Fixed-$K$ tanh High-Strain)", fontsize=11)
    ax.legend(loc="lower right", fontsize=7.0, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def format_tables(res):
    lines = []
    lines.append("PC-005189 Verification Summary Tables")
    lines.append("=" * 72)
    lines.append(f"Symbolic identities: ALL PASSED ({res['symbolic']['checks']} checks)")
    lines.append("")
    lines.append("1. Plastic branch pure shear k^(2/3) convergence (e=2, betaA=21, dps=80)")
    lines.append(f"   Predicted Lambda_max = {res['plastic']['pure_shear_k23_pred']:.10f}, s_max = {res['plastic']['pure_shear_s_pred']:.10f}")
    for r in res["plastic"]["pure_shear_convergence"]:
        lines.append(f"   k={r['k']:>4s}: max_re={r['max_re']:.6e}, max_re/k^(2/3)={r['ratio_k23']:.10f}, rel_err={r['rel_err']:.3e}")
    lines.append("")
    lines.append("2. Plastic branch exact ray in pure shear (Re=0, algebraic ||exp(tM)||_2 / k -> ba*(1-exp(-gam_p*t))/gam_p)")
    for r in res["plastic"]["pure_shear_exact_ray"]:
        lines.append(f"   k={r['k']:>4s}: max_re={r['max_re']:.3e}, ||e^M||_2/k={r['norm_over_k']:.8f} (pred {r['ba_pred']:.8f})")
    lines.append("")
    lines.append("3. Full 4x4 simple shear with vorticity omega=1 and O(1) terms (plastic branch)")
    for r in res["plastic"]["simple_shear_4x4"]:
        lines.append(f"   k={r['k']:>4s}: max_re/k^(2/3)={r['ratio_k23']:.10f}, rel_err={r['rel_err']:.3e}")
    lines.append("")
    lines.append("4. Pure shear k^(2/3) parameter sweep (k=1e9, dps=80)")
    for r in res["plastic"]["pure_shear_param_sweep"]:
        lines.append(f"   e={r['e']:.4f}, C={r['C']:4.1f}: num={r['num_k1e9']:.10f}, pred={r['pred']:.10f}, rel_err={r['rel_err']:.3e}")
    lines.append("")
    lines.append("5. Plastic branch divergent rays (k -> inf, dps=80)")
    for c in res["plastic"]["divergent_ray_convergence"]:
        lines.append(f"   {c['case']} (c_g pred = {c['cg_pred']:.10f}):")
        for r in c["rows"]:
            lines.append(f"     k={r['k']:>4s}: max_re/k={r['ratio_k']:.10f}, rel_err={r['rel_err']:.3e}")
    lines.append("")
    lines.append("6. Exact chi_c(e) boundary table")
    for r in res["tanh"]["chi_c_table"]:
        lines.append(f"   e={r['e']:6.3f}: chi_c={r['chi_c']:+.8f} (phi_c={r['phi_c_deg']:+9.4f} deg, det={r['det_sign_at_chi_c']}) | chi_sig1={r['chi_sig1']:+.6f} (phi={r['phi_sig1_deg']:+9.4f} deg)")
    lines.append("")
    lines.append("7. Tanh pure shear K*d^2 convergence (d=d1=-d2=||D||_F/sqrt(2); e=2, betaA=21, K=1, dps=80)")
    lines.append(f"   Predicted c_d = {res['tanh']['pure_shear_tanh_pred']['c_KS2']:.10f} (c_S = c_d/2 = {res['tanh']['pure_shear_tanh_pred']['c_KS2']/2:.10f}), eps_* * d = {res['tanh']['pure_shear_tanh_pred']['eps_KS']:.10f}")
    for r in res["tanh"]["pure_shear_tanh_convergence"]:
        lines.append(f"   d={r['S']:>4s}: lam_inf/d^2={r['ratio_S2']:.10f}, rel_err={r['rel_err']:.3e}")
    lines.append("   Angle-grid convergence at d=100: " + ", ".join(f"N={x['N_eps']}:{x['opt_ratio_S2']:.8f}" for x in res["tanh"]["pure_shear_tanh_grid_S100"]))
    lines.append("")
    lines.append("8. Tanh divergent ray K^2*S^3 convergence (e=2, betaA=21, K=1, dps=80)")
    for c in res["tanh"]["divergent_ray_tanh_convergence"]:
        lines.append(f"   {c['case']} (c pred = {c['c_pred']:.10f}):")
        for r in c["rows"]:
            lines.append(f"     S={r['S']:>4s}: lam_inf/S^3={r['ratio_S3']:.10f}, rel_err={r['rel_err']:.3e}")
    lines.append("")
    lines.append("9. Tanh S^1 blowup convergence (e=2, betaA=21, K=1, dps=80)")
    for c in res["tanh"]["S1_blowup_convergence"]:
        lines.append(f"   {c['case']} (th={c['th_deg']} deg, c pred = {c['c_pred']:.10f}):")
        for r in c["rows"]:
            lines.append(f"     S={r['S']:>4s}: lam_inf/S={r['ratio_S1']:.10f}, rel_err={r['rel_err']:.3e}")
    lines.append("")
    lines.append(f"10. Tanh iso_div non-normal sqrt(d*t) blowup (d=d1=d2=||D||_F/sqrt(2); pred={res['tanh']['iso_div_nonnormal']['pred_sqrtS']:.8f})")
    for r in res["tanh"]["iso_div_nonnormal"]["rows"]:
        lines.append(f"    d={r['S']:5d}: max_re={r['max_re']:+.3e}, ||e^M||_2/sqrt(d)={r['ratio_sqrtS']:.8f}, rel_err={r['rel_err']:.3e}")
    lines.append(f"11. Tanh e=0.5, chi_c=-0.6 (sigma_1=0) non-normal sqrt(S*t) blowup (pred={res['tanh']['e05_sigma1_zero_nonnormal']['pred_sqrtS']:.8f})")
    for r in res["tanh"]["e05_sigma1_zero_nonnormal"]["rows"]:
        lines.append(f"    S={r['S']:5d}: ||e^M||_2/sqrt(S)={r['ratio_sqrtS']:.8f}, rel_err={r['rel_err']:.3e}")
    lines.append("")
    lines.append("12. Tanh uniformly bounded regimes (chi_D <= chi_c(2)): sup_{k,theta} ||e^M||_2")
    for c in res["tanh"]["bounded_nonnormal_S_sweep"]:
        lines.append("    " + f"{c['case']:15s}: " + ", ".join(f"S={r['S']}:{r['sup_norm_t1']:.4f}" for r in c["rows"]))
    lines.append("")
    lines.append("13. Lyapunov matrix verification (H > 0, Q = H Mhat + Mhat^H H <= 0)")
    for r in res["tanh"]["lyapunov_verification"]:
        lines.append(f"    {r['region']:12s} {r['case']:15s}: max_eig(Q) = {r['max_eig_Q']:+.4e}")
    lines.append("")
    lines.append("14. Kreiss constant K(0) grid convergence (eps in {0, 0.01})")
    for c in res["tanh"]["kreiss_convergence"]:
        lines.append("    " + f"{c['case']:15s}: " + ", ".join(f"{g['grid']}:{g['K0']:.4f}" for g in c["grids"]))
    lines.append("")
    lines.append("15. Formulation D (with O(S) lower-order terms) near iso_div (e=2, betaA=21)")
    for c in res["tanh"]["formulation_III_zero_order"]:
        lines.append(f"    phi={c['phi_deg']:4.1f} (lam_inf-div={c['lam_inf_minus_div']:+.4f}): " +
                     ", ".join(f"S={r['S']}:{r['sup_norm']:.3f}" for r in c["rows"]))
    lines.append("")
    lines.append("16. Dimensional Hibler sea-ice examples (P0=2.75e4, C=20, rho=900, h=1, A=1, e=2, K=2.5e8 s)")
    for r in res["tanh"]["dimensional_examples"]:
        lines.append(f"    S={r['S_s_inv']:.0e} s^-1 (K*Del_ps={r['K_Delta_ps']:.0f}): "
                     f"pure_shear lam_max={r['pure_shear_lam_max_s_inv']:.3e} s^-1 (e-fold {r['pure_shear_efold_s']:.3f} s, lambda_half={r['pure_shear_char_wavelength_m']:.1f} m); "
                     f"uniaxial_div lam_max={r['uniaxial_div_lam_max_s_inv']:.3e} s^-1 (e-fold {r['uniaxial_div_efold_s']:.3e} s)")
    return "\n".join(lines) + "\n"


def main():
    t0 = time.time()
    sym = check_symbolic_identities()
    pl = check_plastic_branch()
    th = check_tanh_high_strain()
    res = {
        "runtime_s": round(time.time() - t0, 2),
        "symbolic": sym,
        "plastic": pl,
        "tanh": th,
    }
    with open(os.path.join(OUT_DIR, "results.json"), "w") as f:
        json.dump(res, f, indent=2)
    tables = format_tables(res)
    with open(os.path.join(OUT_DIR, "summary_tables.txt"), "w") as f:
        f.write(tables)
    make_phase_diagram(os.path.join(OUT_DIR, "phase_diagram.png"))
    print(tables)
    print(f"Completed in {res['runtime_s']} s")


if __name__ == "__main__":
    main()
