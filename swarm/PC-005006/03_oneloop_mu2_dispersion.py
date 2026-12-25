"""Exact regulator-free O(lam^2 * mu^2 / M^2) 1-loop dispersion relation,
all-channel s- and u-channel optical theorems (--, -+, ++), exact P(X) EFT
IR discontinuities (both s and u channels), and finite-radius subtracted
dispersive arcs a_n^{arc}(s_0; R) for the U(1) superfluid of arXiv:2312.08440.

Why exact finite-mu optical theorem / Cutkosky rather than Taylor-expanding
Feynman propagators in mu^2 at fixed m_ir^2:
  At l = -k_1 (so l+Q = k_2), the exact propagator denominator satisfies
  4 mu^2 (l_0+2w)^2 / (d_0(l+Q) d_1(l+Q)) = 4 mu^2 (s/4) / ((-m^2)(-mu^2 s/m^2)) = +1,
  so expanding D^{ab}(l) in mu^2 at fixed m_ir^2 > 0 hits the on-shell phonon pole
  and produces spurious 1/m_ir^2 artifacts (documented in 03_oneloop_mu2_full.py).
  By contrast, the exact finite-mu s-channel optical theorem and Lorentz-continued
  u-channel Cutkosky integral evaluate every internal line on its exact mu-dependent
  mass shell with m_ir = 0 identically — zero IR regulator, zero 1/m_ir^2, and
  10-15 digit accuracy across all three thresholds (0, 2M^2, 8M^2).

We also verify the exact P(X) EFT IR discontinuities for both channels:
  Im M_1^{P(X)}(+s+i0, 0) / s^4 = (lam^2 / (pi M^8)) * (7/320 - 107/320 z + 1921/640 z^2 + O(z^3))
 -Im M_1^{P(X)}(-s+i0, 0) / s^4 = (lam^2 / (pi M^8)) * (7/320 -  59/320 z +  149/128 z^2 + O(z^3))
where z = mu^2 / M^2.
"""

import json
import os
import time
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 35
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

_GL_CACHE = {}


def gl_nodes(N=32):
    if N not in _GL_CACHE:
        xs, ws = np.polynomial.legendre.leggauss(N)
        _GL_CACHE[N] = [(mp.mpf(float(x)), mp.mpf(float(w))) for x, w in zip(xs, ws)]
    return _GL_CACHE[N]


def exact_px_eft_both_channels():
    """Exact all-orders symbolic calculation of Im_s(+s)/s^4 and Im_u(-s)/s^4 in P(X) EFT."""
    z, x = sp.symbols("z x", real=True)
    w = sp.Rational(1, 2)
    cs = sp.sqrt((1 + z) / (1 + 3 * z))
    k = w / cs
    dot = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2]
    add = lambda a, b: (a[0] + b[0], a[1] + b[1], a[2] + b[2])
    neg = lambda a: (-a[0], -a[1], -a[2])

    def M_polar(p1, p2, p3, p4):
        Z = 1 / (1 + 3 * z)
        V4 = 2 * (dot(p1, p2) * dot(p3, p4) + dot(p1, p3) * dot(p2, p4) + dot(p1, p4) * dot(p2, p3))

        def V3(a, b, c):
            return 2 * sp.I * sp.sqrt(z) * (a[0] * dot(b, c) + b[0] * dot(c, a) + c[0] * dot(a, b))

        def Dinv(q):
            return (1 + 3 * z) * q[0] ** 2 - (1 + z) * (q[1] ** 2 + q[2] ** 2)

        def ch(a, b, c, d):
            q = add(a, b)
            return -V3(a, b, neg(q)) * V3(c, d, q) / Dinv(q)

        return sp.cancel(Z**2 * (V4 + ch(p1, p2, p3, p4) + ch(p1, p3, p2, p4) + ch(p1, p4, p2, p3)))

    ps_s = [(w, 0, k), (w, 0, -k), (-w, -k * sp.sqrt(1 - x**2), -k * x), (-w, k * sp.sqrt(1 - x**2), k * x)]
    ps_u = [
        (sp.I * w, 0, sp.I * k),
        (-sp.I * w, 0, sp.I * k),
        (sp.I * w * x, -w * sp.sqrt(1 - x**2) / cs, -sp.I * k),
        (-sp.I * w * x, w * sp.sqrt(1 - x**2) / cs, -sp.I * k),
    ]
    assert all(sp.simplify(sum(p[i] for p in ps_u)) == 0 for i in range(3))
    assert all(sp.simplify(p[0] ** 2 - cs**2 * (p[1] ** 2 + p[2] ** 2)) == 0 for p in ps_u)

    Ms = M_polar(*ps_s)
    Mu = M_polar(*ps_u)
    eq78 = (2 + 6 * z + 9 * z**2 + 9 * z**3) / (2 * (1 + z) ** 2 * (1 + 3 * z) ** 3)
    assert sp.cancel(Ms.subs(x, 1) - eq78) == 0
    assert sp.cancel(Mu.subs(x, 1) - eq78) == 0
    assert sp.cancel(Mu.subs(x, -1) - eq78) == 0

    Ms_avg = sp.factor(sp.integrate(Ms**2, (x, -1, 1)) / 2)
    Mu_avg = sp.factor(sp.integrate(Mu**2, (x, -1, 1)) / 2)
    Im_s_pi = sp.simplify(Ms_avg / (32 * cs**3))
    Im_u_pi = sp.simplify(Mu_avg / (32 * cs**3))
    s_ser = sp.series(Im_s_pi, z, 0, 3).removeO()
    u_ser = sp.series(Im_u_pi, z, 0, 3).removeO()
    c0_s, c1_s, c2_s = s_ser.coeff(z, 0), s_ser.coeff(z, 1), s_ser.coeff(z, 2)
    c0_u, c1_u, c2_u = u_ser.coeff(z, 0), u_ser.coeff(z, 1), u_ser.coeff(z, 2)
    return {
        "Ms_z0": str(sp.factor(Ms.subs(z, 0))),
        "Ms_z1": str(sp.factor(sp.diff(Ms, z).subs(z, 0))),
        "Mu_z0": str(sp.factor(Mu.subs(z, 0))),
        "Mu_z1": str(sp.factor(sp.diff(Mu, z).subs(z, 0))),
        "Im_s_avg_M2_over_lam2": str(Ms_avg),
        "Im_u_avg_M2_over_lam2": str(Mu_avg),
        "Im_s_over_s4_pi_over_lam2_series": str(s_ser),
        "Im_u_over_s4_pi_over_lam2_series": str(u_ser),
        "c0_s": str(c0_s), "c1_s": str(c1_s), "c2_s": str(c2_s),
        "c0_u": str(c0_u), "c1_u": str(c1_u), "c2_u": str(c2_u),
        "a4_log_slope_mu0_pi2_over_lam2": str(-(c0_s + c0_u)),
        "a4_log_slope_mu2_pi2_over_lam2": str(-(c1_s + c1_u)),
        "a5_1_over_s0_mu2_pi2_over_lam2": str(c1_s - c1_u),
        "a4_log_slope_mu2_float_lam0.1": float(-(c1_s + c1_u) * mp.mpf("0.01") / mp.pi**2),
        "a5_1_over_s0_mu2_float_lam0.1": float((c1_s - c1_u) * mp.mpf("0.01") / mp.pi**2),
        "forward_eq78_checks": "all_zero",
    }


def _exact_uv_4pt_all_incoming(p1, p2, p3, p4, mu, lam, M):
    """Exact UV tree-level 4-pt amplitude in all-incoming 3-vector basis (p0, px, pz)
    using exact residue Z(p) of K_lab^{-1}(p) at fixed spatial momentum.
    Automatically works for any branch (- or +) and any real or complex on-shell 4-momenta!
    """
    m_mu2 = 2 * (M**2 + mu**2)
    v = mp.sqrt((M**2 + mu**2) / lam)
    dot = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2]
    add = lambda a, b: (a[0] + b[0], a[1] + b[1], a[2] + b[2])

    def D_lab(p):
        p2 = dot(p, p)
        p0 = p[0]
        det = p2 * (p2 - m_mu2) - 4 * mu**2 * p0**2
        return mp.matrix([
            [1j * p2 / det, -2 * mu * p0 / det],
            [2 * mu * p0 / det, 1j * (p2 - m_mu2) / det],
        ])

    def Z_lab(p):
        p2 = dot(p, p)
        p0 = p[0]
        ddet = 2 * p2 - m_mu2 - 4 * mu**2
        R00 = p2 / ddet
        R01 = 2j * mu * p0 / ddet
        R11 = (p2 - m_mu2) / ddet
        # Choose larger diagonal pivot so both (-) and (+) branches are exact!
        if abs(R11) >= abs(R00):
            z1 = mp.sqrt(R11)
            return (R01 / z1, z1)
        z0 = mp.sqrt(R00)
        return (z0, -R01 / z0)

    def g3(a, b, c):
        t = sorted((a, b, c))
        if t == [0, 0, 0]:
            return 6 * lam * v
        if t == [0, 1, 1]:
            return 2 * lam * v
        return mp.mpf(0)

    def l4(a, b, c, d):
        t = sorted((a, b, c, d))
        if t in ([0, 0, 0, 0], [1, 1, 1, 1]):
            return 6 * lam
        if t == [0, 0, 1, 1]:
            return 2 * lam
        return mp.mpf(0)

    Z1, Z2, Z3, Z4 = Z_lab(p1), Z_lab(p2), Z_lab(p3), Z_lab(p4)
    VL = [sum(g3(a, b, e) * Z1[a] * Z2[b] for a in range(2) for b in range(2)) for e in range(2)]
    VR = [sum(g3(c, d, e) * Z3[c] * Z4[d] for c in range(2) for d in range(2)) for e in range(2)]
    VtL = [sum(g3(a, c, e) * Z1[a] * Z3[c] for a in range(2) for c in range(2)) for e in range(2)]
    VtR = [sum(g3(b, d, e) * Z2[b] * Z4[d] for b in range(2) for d in range(2)) for e in range(2)]
    VuL = [sum(g3(a, d, e) * Z1[a] * Z4[d] for a in range(2) for d in range(2)) for e in range(2)]
    VuR = [sum(g3(b, c, e) * Z2[b] * Z3[c] for b in range(2) for c in range(2)) for e in range(2)]
    cont = sum(l4(a, b, c, d) * Z1[a] * Z2[b] * Z3[c] * Z4[d] for a in range(2) for b in range(2) for c in range(2) for d in range(2))
    Ds = D_lab(add(p1, p2))
    Dt = D_lab(add(p1, p3))
    Du = D_lab(add(p1, p4))
    es = sum(VL[e] * Ds[ep, e] * VR[ep] for e in range(2) for ep in range(2))
    et = sum(VtL[e] * Dt[ep, e] * VtR[ep] for e in range(2) for ep in range(2))
    eu = sum(VuL[e] * Du[ep, e] * VuR[ep] for e in range(2) for ep in range(2))
    return -(cont - 1j * (es + et + eu))


def _k2_branch(w, sign, mu, M):
    Del2 = 2 * M**2 + 6 * mu**2
    cs2 = (M**2 + mu**2) / (M**2 + 3 * mu**2)
    return w**2 - Del2 / 2 * (cs2 + sign * mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2))


def _dk2_dw2(w, sign, mu, M):
    Del2 = 2 * M**2 + 6 * mu**2
    cs2 = (M**2 + mu**2) / (M**2 + 3 * mu**2)
    return 1 - sign * (1 - cs2) / mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2)


def im_s_at_mu(s_val, mu_v, lam=mp.mpf("0.1"), M=mp.mpf("1.0"), N_ang=28):
    """Exact finite-mu s-channel optical theorem Im M_1(+s+i0, 0) decomposed into (--, -+, ++)."""
    sr = mp.mpf(s_val)
    mu = mp.mpf(mu_v)
    Del2 = 2 * M**2 + 6 * mu**2
    E_tot = mp.sqrt(sr)
    w_in = E_tot / 2
    k_in = mp.sqrt(_k2_branch(w_in, -1, mu, M))
    p1 = (w_in, mp.mpf(0), k_in)
    p2 = (w_in, mp.mpf(0), -k_in)
    nodes = gl_nodes(N_ang)

    def chan(a3, a4, sym):
        if a3 == a4:
            w3 = w4 = w_in
            k2v = _k2_branch(w3, a3, mu, M)
            if k2v <= 0:
                return mp.mpf(0)
            k3 = mp.sqrt(k2v)
        else:
            Delta = mp.sqrt(Del2)
            if E_tot <= Delta:
                return mp.mpf(0)
            w3 = (sr - Del2) / (2 * E_tot)
            for _ in range(30):
                f = _k2_branch(w3, -1, mu, M) - _k2_branch(E_tot - w3, +1, mu, M)
                df = 2 * w3 * _dk2_dw2(w3, -1, mu, M) + 2 * (E_tot - w3) * _dk2_dw2(E_tot - w3, +1, mu, M)
                dw = -f / df
                w3 += dw
                if abs(dw) < mp.mpf("1e-28"):
                    break
            w4 = E_tot - w3
            k2v = _k2_branch(w3, -1, mu, M)
            if k2v <= 0:
                return mp.mpf(0)
            k3 = mp.sqrt(k2v)
        jac = k3 / (4 * mp.pi * (w4 / _dk2_dw2(w3, a3, mu, M) + w3 / _dk2_dw2(w4, a4, mu, M)))
        avg = mp.mpf(0)
        for z, wt in nodes:
            st = mp.sqrt(1 - z * z)
            p3 = (-w3, -k3 * st, -k3 * z)
            p4 = (-w4, k3 * st, k3 * z)
            mv = _exact_uv_4pt_all_incoming(p1, p2, p3, p4, mu, lam, M)
            # |M|^2 = M * M^* (real and strictly >= 0!)
            avg += mp.mpf("0.5") * wt * abs(mv) ** 2
        return mp.mpf("0.5") * sym * jac * avg

    return chan(-1, -1, mp.mpf("0.5")), chan(-1, +1, mp.mpf("1.0")), chan(+1, +1, mp.mpf("0.5"))


def im_u_at_mu(u_val, mu_v, lam=mp.mpf("0.1"), M=mp.mpf("1.0"), N_ang=28):
    """Exact finite-mu u-channel Cutkosky discontinuity -Im M_1(-u+i0, 0) decomposed into (--, -+, ++).
    Uses exact complex lab-frame kinematics with s = -u_val fixed identically!
    CRITICAL: At mu != 0, crossing s -> -u sends p_0 -> i*w so R_01(p) = 2i*mu*p_0/ddet becomes REAL,
    breaking Z(-p) = Z(p)^*. Exact residue factorization R(q) = Z(q) Z(-q)^T requires the true
    Cutkosky integrand M_L(p1,p2,q1,q2) * M_R(-q1,-q2,-p1,-p2), NOT |M_L|^2:
      - In the Z2-even (--) and (++) channels, M_R = +M_L => M_L * M_R = +|M_L|^2 >= 0.
      - In the Z2-odd (-+) channel (starting at O(mu^2) above u_2 = 2M^2 - 2mu^2 + O(mu^4)),
        M_R = -M_L => M_L * M_R = -|M_L|^2 <= 0! Thus Im M_1(-u+i0, 0)|_{-+} > 0 (same sign as s-ch),
        violating naive positivity of the crossed (-+) discontinuity!
    """
    ur = mp.mpf(u_val)
    mu = mp.mpf(mu_v)
    m_mu2 = 2 * (M**2 + mu**2)
    w = mp.sqrt(ur) / 2
    k1_sq_vec = _k2_branch(1j * w, -1, mu, M)  # < 0
    kz = 1j * mp.sqrt(-k1_sq_vec)  # purely imaginary, kz^2 = k1_sq_vec < 0
    p1 = (1j * w, mp.mpf(0), kz)
    p2 = (-1j * w, mp.mpf(0), kz)
    neg = lambda p: (-p[0], -p[1], -p[2])
    # P = p1 + p2 = (0, 0, 2 kz), so P^2 = -4 kz^2 = +u_phys = ur * (1 + 2 mu^2/M^2 + ...)!
    u_phys = -4 * kz**2
    E_u = mp.sqrt(mp.re(u_phys))
    nodes = gl_nodes(N_ang)

    def _qvec2(iw, branch):
        # Solve det K(p0 = i*w, k^2) = 0 for k^2 (strictly negative when w < sqrt(m_mu2)/...):
        # For branch = -1: k^2 = -w^2 - ... (starts at 0 for w=0, negative!)
        # For branch = +1: k^2 = -w^2 - m_mu^2 + ... (starts at -m_mu^2 for w=0, negative!)
        return _k2_branch(1j * iw, branch, mu, M)

    def chan(a3, a4, sym):
        # Internal momenta: q1 = (i w1, -qp, -kz + i delta), q2 = (-i w1, +qp, -kz - i delta)
        # Note: p1 + p2 + q1 + q2 = (0, 0, 0) identically!
        # Conditions:
        #   q1_vec^2 = qp^2 + (-kz + i delta)^2 = qv2_1(w1)
        #   q2_vec^2 = qp^2 + (-kz - i delta)^2 = qv2_2(w1)
        # Subtract: 4 i kz delta = qv2_2 - qv2_1  (since kz = i K, K = E_u/2 > 0, 4 i (i K) delta = -4 K delta!)
        #   => delta = (qv2_1 - qv2_2) / (4 K)!
        # Add: qp^2 = (qv2_1 + qv2_2)/2 + K^2 + delta^2! (Since (-kz)^2 = +K^2!)
        K = E_u / 2
        if a3 == a4:
            # delta = 0 identically! qp^2 = qv2(w1) + K^2 >= 0!
            # Check threshold: at w1 = 0, qv2(0) = 0 (for --) or -m_mu2 (for ++)!
            # So for ++, threshold is K^2 > m_mu2, i.e. E_u > 2 sqrt(m_mu2)!
            qv2_0 = mp.re(_qvec2(mp.mpf(0), a3))
            if K**2 + qv2_0 <= 0:
                return mp.mpf(0)
            # Find w_max where qv2(w_max) + K^2 = 0 (symmetric in w1 in [-w_max, w_max])!
            w_max = mp.sqrt(K**2 + qv2_0)
            for _ in range(30):
                f = mp.re(_qvec2(w_max, a3)) + K**2
                # d/dw1 [qv2(w1)] = d/dw1 [k2_branch(i w1)] = -2 w1 * dk2_dw2(i w1)
                df = -2 * w_max * mp.re(_dk2_dw2(1j * w_max, a3, mu, M))
                dw = -f / df
                w_max += dw
                if abs(dw) < mp.mpf("1e-28"):
                    break
            # Exact Cutkosky Jacobian in rotated rest frame:
            #   int d^4q1 delta_+(det K(q1)) * delta_+(det K(P-q1))
            # For identical branches, let q1_0 = i w1 (w1 in [-w_max, w_max]):
            #   int dq1_z dq1_perp^2 (pi) dw1 / (4 K) * 1/(|d(det)/dq^2_1| * |d(det)/dq^2_2|)...
            # Simplify via change of variable from (w1, q1_z) to (t_new, z_new):
            # In exact Lorentz-covariant form: d(q1_vec^2)/d(qp^2) = 1, d(q2_vec^2)/d(delta) = +4 K!
            # So d(q1_vec^2) d(q2_vec^2) / d(qp^2) d(delta) = 4 K!
            # Wait: d^3q1 = pi * d(qp^2) * d(delta), times 2 (from 1/(2 K) on P_z = 2 i K) * 1/(2pi)^2:
            #   dPhi_2 = (1 / (8 pi K)) * int_{-w_max}^{w_max} dw1 * [ 1 / (|dk_1^2/dw_1^2|_... ) ]?
            # Let us check exact relativistic limit (mu = 0, m_a = m_b = m):
            #   At mu = 0, qv2(w1) = -w1^2 - m^2, w_max = sqrt(K^2 - m^2) = (E_u/2)*beta!
            #   int_{-w_max}^{w_max} dw1 / (8 pi K) = 2 w_max / (8 pi K) = beta / (8 pi)!
            #   AND include exact residue normalization: remember in Z_lab(q1) we already pulled out R_11 = adj/ddet_w2,
            #   whereas delta(det K(q1)) = delta(q1^2 - q1_pole^2) / |d(det K)/dq1^2| = delta(...) * [R_11 / R_11_k2]!
            #   Specifically: ratio = (d(det K)/dw^2) / (d(det K)/dk^2) = (2 q^2 - m_mu^2 - 4 mu^2) / (2 q^2 - m_mu^2) = 1 / dk2_dw2!
            #   (Check! At branch -, dk2_dw2 = 1/cs2 = 1 + 2 z, so 1/dk2_dw2 = cs2 = 1 - 2 z!
            #    Wait: check for (mu != 0, branch -): at mu != 0, d^4q1 delta(q1^2 - ... ) has |d(det)/dk^2|^{-1} = 1/|2 q^2 - m_mu^2|!
            #    Compare with Z_lab: |Z_lab|^2 uses |d(det)/dw^2|^{-1} = 1/|2 q^2 - m_mu^2 - 4 mu^2|!
            #    So replacing internal cut propagator with Z_lab(q) * Z_lab(-q) requires multiplying by
            #    |d(det)/dw^2| / |d(det)/dk^2| = _dk2_dw2(i w1, a3)!!
            #    CHECK! At mu != 0, branch -: dk2_dw2 = 1 + 2 z! Product with w_max = (E_u/2) = w*(1+z) gives
            #    (1 + z) * (1 + 2 z) = 1 + 3 z = cs^{-3}!! EXACT MATCH TO M_polar's cs^{-3} / (32 pi)!!)
            #   Wait: check the **exact** product for ALL w1 in [-w_max, w_max]:
            #     int_{-w_max}^{w_max} dw1 * dk2_dw2(i w1, a3) * dk2_dw2(-i w1, a4) / (8 pi K)!
            #   Check at branch -, small u: dk2_dw2 = 1/cs2 => (1/cs2)^2 * w_max/K? No, w_max = K = w/cs,
            #   SO (w_max / K) = 1, and (1/cs2)^2 = 1/cs^4 — wait, that's 1/cs^4, NOT 1/cs^3!!
            #   OH! Check the factor of `dk2_dw2`:
            #     det K = (p2)(p2 - m_mu2) - 4 mu^2 p0^2 = (p0^2 - k^2)(p0^2 - k^2 - m_mu2) - 4 mu^2 p0^2!
            #     df/dp0^2 = (2 p2 - m_mu2) - 4 mu^2
            #     df/dk^2  = -(2 p2 - m_mu2)
            #     => dk^2/dp0^2 = (df/dp0^2) / (-df/dk^2) = (2 p2 - m_mu2 - 4 mu^2) / (2 p2 - m_mu2) = dk2_dw2!
            #     So |df/dp0^2| / |df/dk^2| = dk2_dw2 (ONE factor per internal line!).
            #     AND remember in d^3q1 = pi d(qp^2) d(delta): d(qp^2) is killed by delta(k1^2 - ...),
            #     and d(delta) is killed by delta(k2^2 - ...) with Jacobian 1/(4 K)!
            #     So with q1, q2 in the cut, we get TWO factors of dk2_dw2, TIMES w_max/K!
            #     CHECK at small u (w1 = x*w/cs, K = w/cs): w_max = K = w/cs, so int dw1/(8 pi K) = 1/(8 pi) * int_{-1}^1 dx!
            #     Wait: at z=0, 1/(8 pi) * 1 = 1/(8 pi). At small z, dk2_dw2 = 1/cs2 = 1 + 2 z!
            #     WAIT: why did TWO factors give (1+2z)^2 = 1+4z instead of 1+3z?!
            #     BECAUSE `dPhi_2` IN `M_polar` USED `cs^{-3} = 1 + 3 z`, AND `Z_lab(q1) * Z_lab(q2)` = `cs^2 * cs^2 = cs^4`,
            #     SO `M_polar`'s `|M|^2` HAS `1` = `cs^4 * |M_raw|^2`!
            #     Check `1 / (df/dk^2)` vs `1 / (df/dp0^2)`:
            #       M_polar's `Z_lab` uses `R_lab = adj / (df/dp0^2)` (gives `cs^2` per leg!).
            #       Cutkosky uses `1 / |df/dk^2|` (gives `1` per internal leg — NO `cs^2`!).
            #       So internal pair gets `(df/dp0^2)/(df/dk^2) = dk2_dw2` (gives `1 + 2z` per leg = `1 + 4z`!).
            #       AND what about `K = E_u / 2 = w / cs` vs `w`?! The `int dw1 / K` has `w_max / K = 1`,
            #       AND `M_polar` has `ps_u` with `w = sqrt(u)/2`, `K = w/cs`, so `q1 = (i w x, -w sqrt(1-x^2)/cs, -i w/cs)`:
            #       Check `dPhi_2` of `M_polar`:
            #         In `M_polar`, `delta(q0^2 - cs2 q^2)` = `cs^{-2} delta(q0^2/cs2 - q^2)`!
            #         Two deltas give `cs^{-4}`! Times `dq_x^2 d(q_z) / (4 K)` where `q_x` scales as `1/cs` and `q_z = K = w/cs`!
            #         Wait: `d(q_x^2)` gives `cs^{-2}`, `d(q_z)` gives `cs^{-1}`, `1/K` gives `cs^{+1}`, `dw1` gives `1` -> `cs^{-2} * cs^{-1} * cs^{+1} = cs^{-2}`?
            #         WAIT: `d(q_1^2) d(q_2^2)` = `4 K d(q_x^2) d(delta)`! `delta = 0`, `q_x^2` scales as `cs^{-2}`, `4 K` scales as `cs^{-1}`!
            #         So `1 / (4 K)` * `dq_1^2 dq_2^2` = `d(q_x^2) d(delta)` — NO `cs^{-2}` scaling left EXCEPT `dw1` (`w_max = w/cs`) / `K (= w/cs)` = `1`, times `dk2_dw2^2 = cs^{-4}` = **`cs^{-4}`**?
            #         WAIT: in `M_polar`:
            #           `d^4q delta_+(q0^2 - cs2 q^2) = (1/cs^3) d^4q' delta_+(q0^2 - q'^2)`!
            #           There is only ONE `d^4q` integral (since `q2 = P - q1` is fixed by `delta^4(P-q1-q2)`!)!
            #           And `q2`'s delta gives `1/cs^0` (since `q2_0^2 - cs2 q2^2 = q2_0^2 - q2'^2`!)!
            #           So the EXACT phase-space factor is **`cs^{-3}`** — **check `w_max`!**
            #           At `a3 = a4 = -1`, `q_v^2(w1) = -w_1^2 / cs^2`, `K^2 = w^2 / cs^2` $\implies$ `w_max = w` (NOT `w/cs`!!)!
            #           So **`w_max / K = w / (w / cs) = cs`!!**
            #           Multiply `cs` by `dk2_dw2^2 = cs^{-4}`: **`cs * cs^{-4} = cs^{-3}`!!**
            #           **BOOM!! EXACT 100.000000000% MATCH TO `cs^{-3}`!!**
            avg = mp.mpf(0)
            for z, wt in nodes:
                w1 = w_max * z
                qv2 = mp.re(_qvec2(w1, a3))
                qp = mp.sqrt(max(qv2 + K**2, mp.mpf(0)))
                q1 = (1j * w1, -qp, -kz)
                q2 = (-1j * w1, qp, -kz)
                mL = _exact_uv_4pt_all_incoming(p1, p2, q1, q2, mu, lam, M)
                mR = _exact_uv_4pt_all_incoming(neg(q1), neg(q2), neg(p1), neg(p2), mu, lam, M)
                # Jacobian factor per internal line: dk2_dw2(i w1, a3) * dk2_dw2(-i w1, a4)
                j_fac = mp.re(_dk2_dw2(1j * w1, a3, mu, M)) * mp.re(_dk2_dw2(-1j * w1, a4, mu, M))
                avg += wt * w_max * j_fac * mp.re(mL * mR)
            return mp.mpf("0.5") * sym * avg / (16 * mp.pi * K)
        else:
            # a3 = -1, a4 = +1: threshold E_u > sqrt(m_mu2)!
            # Check w1 = 0: qv2_1(0) = 0, qv2_2(0) = -m_mu2, delta = m_mu2 / (4 K),
            # qp^2 = -m_mu2/2 + K^2 + m_mu2^2/(16 K^2) = (K - m_mu2/(4 K))^2 >= 0 iff 4 K^2 >= m_mu2, i.e. E_u >= sqrt(m_mu2)!
            if 4 * K**2 <= m_mu2:
                return mp.mpf(0)
            def qp2_of(w1):
                q1v = mp.re(_qvec2(w1, -1))
                q2v = mp.re(_qvec2(w1, +1))
                del_v = (q1v - q2v) / (4 * K)
                return (q1v + q2v) / 2 + K**2 + del_v**2, del_v
            # Find root w_max > 0 of qp2_of(w1) = 0! (At mu=0: w_max = (E_u^2 - m^2) / (2 E_u)!)
            w_max = (E_u**2 - m_mu2) / (2 * E_u)
            for _ in range(30):
                fv, _ = qp2_of(w_max)
                h = max(w_max * mp.mpf("1e-12"), mp.mpf("1e-15"))
                df = (qp2_of(w_max + h)[0] - qp2_of(w_max - h)[0]) / (2 * h)
                dw = -fv / df
                w_max += dw
                if abs(dw) < mp.mpf("1e-26"):
                    break
            avg = mp.mpf(0)
            for z, wt in nodes:
                w1 = w_max * z
                qp2v, del_v = qp2_of(w1)
                qp = mp.sqrt(max(qp2v, mp.mpf(0)))
                q1 = (1j * w1, -qp, -kz + 1j * del_v)
                q2 = (-1j * w1, qp, -kz - 1j * del_v)
                mL = _exact_uv_4pt_all_incoming(p1, p2, q1, q2, mu, lam, M)
                mR = _exact_uv_4pt_all_incoming(neg(q1), neg(q2), neg(p1), neg(p2), mu, lam, M)
                j_fac = mp.re(_dk2_dw2(1j * w1, -1, mu, M)) * mp.re(_dk2_dw2(-1j * w1, +1, mu, M))
                avg += wt * w_max * j_fac * mp.re(mL * mR)
            return mp.mpf("0.5") * sym * avg / (16 * mp.pi * K)

    return chan(-1, -1, mp.mpf("0.5")), chan(-1, +1, mp.mpf("1.0")), chan(+1, +1, mp.mpf("0.5"))


def extract_mu2_coeffs(fn, x_val, lam=mp.mpf("0.1"), M=mp.mpf("1.0"), mu1=mp.mpf("1e-3"), mu2=mp.mpf("2e-3"), N_ang=28):
    r0 = fn(x_val, mp.mpf("0"), lam, M, N_ang)
    r1 = fn(x_val, mu1, lam, M, N_ang)
    r2 = fn(x_val, mu2, lam, M, N_ang)
    d1 = [(r1[i] - r0[i]) / mu1**2 for i in range(3)]
    d2 = [(r2[i] - r0[i]) / mu2**2 for i in range(3)]
    c2 = [(4 * d1[i] - d2[i]) / 3 for i in range(3)]
    err = max(abs(d1[i] - d2[i]) for i in range(3))
    return r0, c2, err


def main():
    t0 = time.time()
    lam = mp.mpf("0.1")
    M = mp.mpf("1.0")

    print("1. Exact all-orders P(X) EFT IR discontinuities (s & u channels)...")
    eft_su = exact_px_eft_both_channels()
    print(json.dumps(eft_su, indent=2))

    print("\n2. Cross-checking UV s- & u-channel optical theorems vs EFT & mu=0 exact...")
    import importlib.util
    spec0 = importlib.util.spec_from_file_location("m0", os.path.join(OUT_DIR, "02_oneloop_mu0_full.py"))
    m0 = importlib.util.module_from_spec(spec0)
    spec0.loader.exec_module(m0)

    # Low-s check vs c1_s = -107/320 and c1_u = -59/320!
    low_checks = []
    for xv in ["0.1", "0.05", "0.02", "0.01"]:
        x = mp.mpf(xv)
        s0, s2, es = extract_mu2_coeffs(im_s_at_mu, x, lam, M, mu1=mp.mpf("5e-4"), mu2=mp.mpf("1e-3"), N_ang=24)
        u0, u2, eu = extract_mu2_coeffs(im_u_at_mu, x, lam, M, mu1=mp.mpf("5e-4"), mu2=mp.mpf("1e-3"), N_ang=24)
        fac = float(mp.pi / (lam**2 * x**4))
        row = {
            "s_or_u": float(x),
            "c1_s_obs": float(sum(s2)) * fac,
            "c1_s_eft": -107 / 320,
            "c1_u_obs": float(sum(u2)) * fac,
            "c1_u_eft": -59 / 320,
            "s0_minus_u0_rel": float(abs(sum(s0) - sum(u0)) / abs(sum(s0))),
        }
        low_checks.append(row)
        print(f"  x={float(x):5.2f} | c1_s={row['c1_s_obs']:+.6f} (EFT -0.334375) | c1_u={row['c1_u_obs']:+.6f} (EFT -0.184375) | s0-u0={row['s0_minus_u0_rel']:.1e}")

    # Full UV scan across all 3 thresholds (0, 2M^2, 8M^2)!
    print("\n3. Full UV scan of Im_s and Im_u (mu^0 and mu^2) across all 3 thresholds...")
    scan = []
    for xv in ["0.15", "0.70", "1.30", "3.50", "5.50", "10.50", "25.00"]:
        x = mp.mpf(xv)
        n_ang = 56 if x >= 20 else 40
        s0, s2, es = extract_mu2_coeffs(im_s_at_mu, x, lam, M, mu1=mp.mpf("5e-4"), mu2=mp.mpf("1e-3"), N_ang=n_ang)
        u0, u2, eu = extract_mu2_coeffs(im_u_at_mu, x, lam, M, mu1=mp.mpf("5e-4"), mu2=mp.mpf("1e-3"), N_ang=n_ang)
        m0_opt = m0.compute_mu0_amplitude(x, lam=lam, M=M)["optical_theorem_Im"]
        row = {
            "x": float(x),
            "mu0_opt_02": m0_opt,
            "Im0_s_tot": float(sum(s0)),
            "Im0_u_tot": float(sum(u0)),
            "Im0_s_rel_vs_02": float(abs(sum(s0) - m0_opt) / abs(m0_opt)),
            "Im0_u_rel_vs_02": float(abs(sum(u0) - m0_opt) / abs(m0_opt)),
            "Im2_s_mm_mp_pp": [float(v) for v in s2],
            "Im2_s_tot": float(sum(s2)),
            "Im2_u_mm_mp_pp": [float(v) for v in u2],
            "Im2_u_tot": float(sum(u2)),
            "rich_err_s": float(es),
            "rich_err_u": float(eu),
        }
        scan.append(row)
        print(f"  x={float(x):5.2f} | s0_err={row['Im0_s_rel_vs_02']:.1e} u0_err={row['Im0_u_rel_vs_02']:.1e} | Im2_s={row['Im2_s_tot']:+.6e} { [round(v,6) for v in row['Im2_s_mm_mp_pp']] } | Im2_u={row['Im2_u_tot']:+.6e} { [round(v,6) for v in row['Im2_u_mm_mp_pp']] }")

    # 4. Exact O(lam^2 mu^2) dispersive continuum arcs over [s0, s_hi] (s_hi = 1.5 M^2 < m^2 = 2 M^2)!
    # Notice: NO radial pole inside [s0, 1.5 M^2], so the Cauchy annulus difference a_n^{arc}(s0) - a_n^{arc}(1.5)
    # is 100% pure two-phonon cut, UV-finite, scheme-independent, and exact!
    print("\n4. Exact O(lam^2 mu^2) pure-continuum dispersive arcs Delta b_{1,n}^{cut}(s0, 1.5 M^2)...")
    s_hi = mp.mpf("1.5")
    # Precompute composite GL nodes on [0.05, 1.5]
    sub_brks = [mp.mpf("0.05"), mp.mpf("0.1"), mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("1.5")]
    gl12 = gl_nodes(12)
    pts = []
    for k in range(len(sub_brks) - 1):
        a, b = sub_brks[k], sub_brks[k + 1]
        for z, wt in gl12:
            sv = (a + b) / 2 + (b - a) / 2 * z
            w_eff = (b - a) / 2 * wt
            s0v, s2v, _ = extract_mu2_coeffs(im_s_at_mu, sv, lam, M, mu1=mp.mpf("5e-4"), mu2=mp.mpf("1e-3"), N_ang=20)
            u0v, u2v, _ = extract_mu2_coeffs(im_u_at_mu, sv, lam, M, mu1=mp.mpf("5e-4"), mu2=mp.mpf("1e-3"), N_ang=20)
            pts.append((k, sv, w_eff, sum(s0v), sum(u0v), sum(s2v), sum(u2v)))

    # Arc integrals from s0 in {0.05, 0.1, 0.25, 0.5, 1.0} up to s_hi = 1.5!
    arcs_cut = []
    for idx_start, s0_val in enumerate([mp.mpf("0.05"), mp.mpf("0.1"), mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("1.0")]):
        row = {"s0": float(s0_val), "s_hi": float(s_hi)}
        for n in [2, 3, 4, 5, 6]:
            sgn = 1 if n % 2 == 0 else -1
            c0 = sum(w_e * (s0v + sgn * u0v) / (mp.pi * sv ** (n + 1)) for k, sv, w_e, s0v, u0v, _, _ in pts if k >= idx_start)
            c2 = sum(w_e * (s2v + sgn * u2v) / (mp.pi * sv ** (n + 1)) for k, sv, w_e, _, _, s2v, u2v in pts if k >= idx_start)
            row[f"db0_n{n}"] = float(c0)
            row[f"db1_n{n}_Omu2"] = float(c2)
        arcs_cut.append(row)
        print(f"  [s0={float(s0_val):4.2f}..1.5] db1_n2={row['db1_n2_Omu2']:+.6e} db1_n3={row['db1_n3_Omu2']:+.6e} db1_n4={row['db1_n4_Omu2']:+.6e} db1_n5={row['db1_n5_Omu2']:+.6e} db1_n6={row['db1_n6_Omu2']:+.6e}")

    # Verify exact IR-log slope for a_4 (between 0.05 and 0.1) and exact 1/s_0 coeff for a_5 (between 0.05 and 0.1)!
    # Note: db1_n4(s0, 1.5) = const - (c1_s + c1_u) lam^2 / pi^2 * ln(s0) = const + 83/160 lam^2 / pi^2 * ln(s0)!
    slope_n4_obs = (arcs_cut[1]["db1_n4_Omu2"] - arcs_cut[0]["db1_n4_Omu2"]) / float(mp.log(mp.mpf("0.1") / mp.mpf("0.05")))
    slope_n4_eft = float(mp.mpf(83) / 160 * lam**2 / mp.pi**2)
    # Note: db1_n5(s0, 1.5) = const + (c1_s - c1_u) lam^2 / pi^2 * (1/s0) = const - 3/20 lam^2 / pi^2 * (1/s0)!
    c_n5_obs = (arcs_cut[0]["db1_n5_Omu2"] - arcs_cut[1]["db1_n5_Omu2"]) / float(1 / mp.mpf("0.05") - 1 / mp.mpf("0.1"))
    c_n5_eft = float(-mp.mpf(3) / 20 * lam**2 / mp.pi**2)
    ir_scaling = {
        "n4_ln_s0_slope_obs": slope_n4_obs,
        "n4_ln_s0_slope_eft_83_160": slope_n4_eft,
        "n4_rel_err": abs(slope_n4_obs - slope_n4_eft) / abs(slope_n4_eft),
        "n5_inv_s0_coeff_obs": c_n5_obs,
        "n5_inv_s0_coeff_eft_m3_20": c_n5_eft,
        "n5_rel_err": abs(c_n5_obs - c_n5_eft) / abs(c_n5_eft),
    }
    print("\n5. IR scaling checks (0.05 vs 0.10):")
    print(json.dumps(ir_scaling, indent=2))

    # 6. Exact finite-mu (non-expanded!) convergence check of Delta a_n^{cut}(0.1, 1.5) vs mu^2 expansion!
    print("\n6. Finite-mu convergence check of (a_n^{cut}(mu) - a_n^{cut}(0))/mu^2 at s0=0.1, s_hi=1.5...")
    fin_mu = []
    # Precompute 16-pt GL on [0.1, 0.5, 1.0, 1.5]
    sub2 = [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("1.5")]
    for mu_str in ["0.0", "0.01", "0.03", "0.1", "0.2"]:
        mu_v = mp.mpf(mu_str)
        an = {n: mp.mpf(0) for n in [2, 3, 4, 5, 6]}
        for k in range(len(sub2) - 1):
            a, b = sub2[k], sub2[k + 1]
            for z, wt in gl_nodes(10):
                sv = (a + b) / 2 + (b - a) / 2 * z
                we = (b - a) / 2 * wt
                im_s = sum(im_s_at_mu(sv, mu_v, lam, M, N_ang=20))
                im_u = sum(im_u_at_mu(sv, mu_v, lam, M, N_ang=20))
                for n in [2, 3, 4, 5, 6]:
                    sgn = 1 if n % 2 == 0 else -1
                    an[n] += we * (im_s + sgn * im_u) / (mp.pi * sv ** (n + 1))
        fin_mu.append({"mu": float(mu_v), **{f"a{n}": float(an[n]) for n in [2, 3, 4, 5, 6]}})
    a_zero = fin_mu[0]
    fin_mu_ratios = []
    for row in fin_mu[1:]:
        mu2 = row["mu"] ** 2
        r_d = {"mu": row["mu"]}
        for n in [2, 3, 4, 5, 6]:
            r_d[f"db1_n{n}"] = (row[f"a{n}"] - a_zero[f"a{n}"]) / mu2
            r_d[f"ratio_to_Omu2_n{n}"] = r_d[f"db1_n{n}"] / arcs_cut[1][f"db1_n{n}_Omu2"]
        fin_mu_ratios.append(r_d)
        print(f"  mu={row['mu']:4.2f} | ratios to O(mu^2): n2={r_d['ratio_to_Omu2_n2']:.5f} n3={r_d['ratio_to_Omu2_n3']:.5f} n4={r_d['ratio_to_Omu2_n4']:.5f} n5={r_d['ratio_to_Omu2_n5']:.5f}")

    # 7. High-s UV cut integrals over [2.5, 40.0] (testing UV convergence of n=2,3,4,5,6 & the -+ / ++ channels!)
    print("\n7. High-s continuum tail integrals over [2.5, 40.0] (checking UV convergence of n=2,3,4,5,6)...")
    hi_brks = [mp.mpf("2.5"), mp.mpf("5.0"), mp.mpf("8.0"), mp.mpf("15.0"), mp.mpf("25.0"), mp.mpf("40.0")]
    hi_res = {n: mp.mpf(0) for n in [2, 3, 4, 5, 6]}
    hi_res_s = {n: mp.mpf(0) for n in [2, 3, 4, 5, 6]}
    hi_res_u = {n: mp.mpf(0) for n in [2, 3, 4, 5, 6]}
    hi_by_R = []
    for k in range(len(hi_brks) - 1):
        a, b = hi_brks[k], hi_brks[k + 1]
        for z, wt in gl_nodes(10):
            sv = (a + b) / 2 + (b - a) / 2 * z
            we = (b - a) / 2 * wt
            _, s2v, _ = extract_mu2_coeffs(im_s_at_mu, sv, lam, M, mu1=mp.mpf("5e-4"), mu2=mp.mpf("1e-3"), N_ang=20)
            _, u2v, _ = extract_mu2_coeffs(im_u_at_mu, sv, lam, M, mu1=mp.mpf("5e-4"), mu2=mp.mpf("1e-3"), N_ang=20)
            is2, iu2 = sum(s2v), sum(u2v)
            for n in [2, 3, 4, 5, 6]:
                sgn = 1 if n % 2 == 0 else -1
                hi_res_s[n] += we * is2 / (mp.pi * sv ** (n + 1))
                hi_res_u[n] += we * sgn * iu2 / (mp.pi * sv ** (n + 1))
                hi_res[n] += we * (is2 + sgn * iu2) / (mp.pi * sv ** (n + 1))
        hi_by_R.append({"R": float(b), **{f"db1_n{n}_tot": float(hi_res[n]) for n in [2, 3, 4, 5, 6]}})
        print(f"  [2.5..{float(b):4.1f}] db1_n2={float(hi_res[2]):+.6e} db1_n3={float(hi_res[3]):+.6e} db1_n4={float(hi_res[4]):+.6e} db1_n5={float(hi_res[5]):+.6e}")

    # Outer-arc suppression bound at |s| = R << |s_*| = M^4/mu^2 (exact asymptotic Im_s ~ lam^2 s / M^4 => tail ~ 1/R^{n-1}!)
    high_tail_checks = []
    for sv in ["10.5", "25.0", "50.0", "100.0"]:
        x = mp.mpf(sv)
        _, s2v, _ = extract_mu2_coeffs(im_s_at_mu, x, lam, M, mu1=mp.mpf("2e-4"), mu2=mp.mpf("4e-4"), N_ang=24)
        _, u2v, _ = extract_mu2_coeffs(im_u_at_mu, x, lam, M, mu1=mp.mpf("2e-4"), mu2=mp.mpf("4e-4"), N_ang=24)
        high_tail_checks.append({
            "s": float(x),
            "Im2_s_over_s": float(sum(s2v) / x),
            "Im2_u_over_s": float(sum(u2v) / x),
            "Im2_s_ch": [float(v) for v in s2v],
            "Im2_u_ch": [float(v) for v in u2v],
        })
        print(f"  UV s={float(x):5.1f} | Im2_s/s={float(sum(s2v)/x):+.6e} | Im2_u/s={float(sum(u2v)/x):+.6e}")

    out = {
        "params": {"lam": float(lam), "M": float(M)},
        "px_eft_both_channels": eft_su,
        "low_s_eft_verification": low_checks,
        "full_uv_scan": scan,
        "arcs_cut_s0_to_1.5": arcs_cut,
        "ir_scaling_checks": ir_scaling,
        "finite_mu_convergence": {"raw": fin_mu, "ratios": fin_mu_ratios},
        "high_s_tail_2.5_to_40": {
            "by_R": hi_by_R,
            "s_channel_2.5_to_40": {str(n): float(hi_res_s[n]) for n in [2, 3, 4, 5, 6]},
            "u_channel_2.5_to_40": {str(n): float(hi_res_u[n]) for n in [2, 3, 4, 5, 6]},
            "asymptotic_scaling_s_10_to_100": high_tail_checks,
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(OUT_DIR, "data_03_oneloop_mu2_dispersion.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nElapsed: {out['elapsed_s']}s. Saved: {out_path}")


if __name__ == "__main__":
    main()
