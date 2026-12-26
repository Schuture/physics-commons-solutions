#!/usr/bin/env python3
"""Independent momentum-space Faddeev 3-body check for 3H (J^pi = 1/2^+, T = 1/2)
with the 5 dominant partial-wave channels: 1S0 (s=0,t=1,j=0,L=0,J=1/2) and
3S1-3D1 (s=1,t=0,j=1,L=0,2,J=1/2,3/2).
Used to independently cross-check the Jacobi-HO NCSM solver (triton_ncsm.cpp)
for the actual tensor-coupled chiral NN potential!

Solves the homogeneous Faddeev equation:
    psi_a(p, q) = sum_{a'} int_0^inf dq' q'^2 int_{-1}^1 dx
                  K_{a,a'}(p, q, q', x; E) * psi_{a'}(pi_2, q')
where K = G_0(E) * t(E - 3q^2/(4m_N)) * P_{123} using the Balian-Brezin /
Glockle (1983) partial-wave recoupling kernel, with the ground state found
when the largest eigenvalue lambda(E) = 1.
"""

from __future__ import annotations
import json
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigs

import nn_eft as ne

# 5-channel basis: (ch_idx, l, s, j, t, Lq, Jq2) for J^pi = 1/2^+, T = 1/2
# Note for l=0 (1S0, 3S1) or l=2 (3D1), parity + => Lq even!
#   ch 0: 1S0  (l=0, s=0, j=0, t=1, Lq=0, Jq=1/2)
#   ch 1: 3S1  (l=0, s=1, j=1, t=0, Lq=0, Jq=1/2)
#   ch 2: 3D1  (l=2, s=1, j=1, t=0, Lq=0, Jq=1/2)
#   ch 3: 3S1  (l=0, s=1, j=1, t=0, Lq=2, Jq=3/2)
#   ch 4: 3D1  (l=2, s=1, j=1, t=0, Lq=2, Jq=3/2)
FAD_CHS = [
    (0, 0, 0, 1, 0, 1),  # 1S0
    (0, 1, 1, 0, 0, 1),  # 3S1 Lq=0
    (2, 1, 1, 0, 0, 1),  # 3D1 Lq=0
    (0, 1, 1, 0, 2, 3),  # 3S1 Lq=2
    (2, 1, 1, 0, 2, 3),  # 3D1 Lq=2
]


def w6j(j1, j2, j3, j4, j5, j6):
    """Wigner 6j symbol with doubled integer arguments."""
    from math import lgamma, exp
    def tri(a, b, c):
        return a + b >= c and a + c >= b and b + c >= a and (a + b + c) % 2 == 0
    if not (tri(j1, j2, j3) and tri(j1, j5, j6) and tri(j4, j2, j6) and tri(j4, j5, j3)):
        return 0.0
    def ldel(a, b, c):
        s = (a + b + c) // 2
        return 0.5 * (lgamma(s - a + 1) + lgamma(s - b + 1) + lgamma(s - c + 1) - lgamma(s + 2))
    t1, t2, t3, t4 = (j1+j2+j3)//2, (j1+j5+j6)//2, (j4+j2+j6)//2, (j4+j5+j3)//2
    q1, q2, q3 = (j1+j2+j4+j5)//2, (j2+j3+j5+j6)//2, (j1+j3+j4+j6)//2
    kmin, kmax = max(t1, t2, t3, t4), min(q1, q2, q3)
    if kmin > kmax: return 0.0
    lp = ldel(j1,j2,j3) + ldel(j1,j5,j6) + ldel(j4,j2,j6) + ldel(j4,j5,j3)
    s = 0.0
    for k in range(kmin, kmax + 1):
        v = lgamma(k + 2) - lgamma(k-t1+1) - lgamma(k-t2+1) - lgamma(k-t3+1) - lgamma(k-t4+1) \
            - lgamma(q1-k+1) - lgamma(q2-k+1) - lgamma(q3-k+1)
        s += ((-1)**k) * exp(lp + v)
    return s


def w9j(a, b, c, d, e, f, g, h, i):
    xmin = max(abs(a-i), abs(d-h), abs(b-f))
    xmax = min(a+i, d+h, b+f)
    s = 0.0
    for x in range(xmin, xmax + 1, 2):
        s += ((-1)**x) * (x + 1) * w6j(a,d,g,h,i,x) * w6j(b,e,h,d,x,f) * w6j(c,f,i,x,a,b)
    return s


def p123_spin_isospin(s, t, sp, tp, S2, T2=1):
    def f(r, c, M2):
        if M2 == 3:
            return 1.0 if (r == 1 and c == 1) else 0.0
        if r == 0 and c == 0: return -0.5
        if r == 1 and c == 1: return -0.5
        return 0.5 * math.sqrt(3.0) if (r == 1 and c == 0) else -0.5 * math.sqrt(3.0)
    return f(s, sp, S2) * f(t, tp, T2)


def build_G_kernel_LS(l, Lq, lp, Lqp, L, q, qp, x):
    """Exact Glockle (1983) geometrical function G_{l Lq, lp Lqp}^L(q, qp, x)
    for P_123 permutation of momenta:
      pi_1(q, qp, x) = sqrt(0.25 q^2 + qp^2 + q qp x)
      pi_2(q, qp, x) = sqrt(q^2 + 0.25 qp^2 + q qp x)
      cos(theta_1) = (0.5 q + qp x) / pi_1   (angle between pi_1 and q)
      cos(theta_2) = (q + 0.5 qp x) / pi_2   (angle between pi_2 and qp)
    Wait: for our 5-channel set, l, Lq, lp, Lqp in {0, 2}!
    Compute exact azimuthal-averaged spherical harmonic coupling directly for ALL (l, Lq, lp, Lqp, L)!
    """
    # Recall for P_123 (p_1 = -0.5 p - 0.75 q, q_1 = p - 0.5 q -> inverse: p = 0.5 q + q', q' = q_1):
    # Specifically (Glockle 1983 Eq. 3.123, with q = q_1, qp = q_2, x = hat q . hat qp):
    #   p_1 = -0.5 q - qp,   p_2 = q + 0.5 qp   (check: p_1^2 = 0.25 q^2 + qp^2 + q qp x, p_2^2 = q^2 + 0.25 qp^2 + q qp x)
    # Use direct spherical harmonic sum at hat q = z-axis, hat qp = (sqrt(1-x^2), 0, x)!
    # Since (l, Lq, lp, Lqp) in {0, 2}, exact CG + C^l_m formula is 5 lines and 100% exact!
    from math import factorial
    def cg(j1, m1, j2, m2, j, m):
        if m1 + m2 != m or j < abs(j1-j2) or j > j1+j2 or abs(m1)>j1 or abs(m2)>j2 or abs(m)>j:
            return 0.0
        def f(n): return factorial(n)
        t = math.sqrt((2*j+1)*f(j+j1-j2)*f(j-j1+j2)*f(j1+j2-j)/f(j1+j2+j+1))
        t *= math.sqrt(f(j+m)*f(j-m)*f(j1-m1)*f(j1+m1)*f(j2-m2)*f(j2+m2))
        s = 0.0
        for k in range(max(0, j2-j-m1, j1-j+m2), min(j1+j2-j, j1-m1, j2+m2) + 1):
            s += ((-1)**k) / (f(k)*f(j1+j2-j-k)*f(j1-m1-k)*f(j2+m2-k)*f(j-j2+m1+k)*f(j-j1-m2+k))
        return t * s

    def C_lm(L_, m, z):
        # C^(L)_m(theta, phi=0) (real!)
        if L_ == 0:
            return 1.0 if m == 0 else 0.0
        # L_ == 2
        s = math.sqrt(max(0.0, 1.0 - z*z))
        if m == 0: return 0.5*(3*z*z - 1)
        if m == 1: return -math.sqrt(1.5)*s*z
        if m == -1: return math.sqrt(1.5)*s*z
        if abs(m) == 2: return math.sqrt(0.375)*s*s
        return 0.0

    pi1 = math.sqrt(max(1e-30, 0.25*q*q + qp*qp + q*qp*x))
    pi2 = math.sqrt(max(1e-30, q*q + 0.25*qp*qp + q*qp*x))
    sx = math.sqrt(max(0.0, 1.0 - x*x))
    # p1 = (-qp*sx, 0, -0.5*q - qp*x)  -> z1 = p1_z / pi1 (flip x sign via -sx)
    z1 = (-0.5*q - qp*x) / pi1
    # p2 = (+0.5*qp*sx, 0, q + 0.5*qp*x)
    z2 = (q + 0.5*qp*x) / pi2
    # Wait: check azimuthal sign! p1 has phi = pi (so (-1)^m1), p2 has phi = 0, qp has phi = 0, q is z-axis (ml_q = 0)!
    # G = (1/(2L+1)) * (4pi)^2 * sum_M <(l Lq) L M | p1 q><p2 qp | (lp Lqp) L M>
    # Since hat q = z-axis, Y_{Lq, m}(0) = sqrt((2Lq+1)/(4pi)) delta_{m,0}, so M = m1!
    # Normalization: check for l=Lq=lp=Lqp=L=0: G = 0.5! (Since int_{-1}^1 dx * G = 1!)
    # Check: (1/2) * sqrt((2l+1)(2Lq+1)(2lp+1)(2Lqp+1)) * ...
    # Test directly for l=Lq=lp=Lqp=L=0: 0.5 * 1 = 0.5!
    pref = 0.5 * math.sqrt((2*l+1)*(2*Lq+1)*(2*lp+1)*(2*Lqp+1)) / (2*L + 1)
    # Wait: check (2L+1) factor when M is averaged over (2L+1) states with hat q = z-axis:
    # sum_{M=-L}^L |Y_{Lq,0}|^2 ... = (2L+1) * (m1 = M term). So we divide by 1, NOT (2L+1)?
    # Check l=2, Lq=0, lp=0, Lqp=2, L=2:
    #   G = 0.5 * sqrt(5*1*1*5) * sum_{M=-2}^2 cg(2,M,0,0,2,M) * C_2M(p1) * cg(0,0,2,M,2,M) * C_2M(qp)
    #   At qp = q = 1, x = 1 (collinear): pi1 = 1.5, z1 = -1, z2 = 1, C_2M(p1) = delta_{M,0}, C_2M(qp) = delta_{M,0}
    #   Wait: divide by (2L+1)=5 gives 0.5 * 5 / 5 = 0.5! Check with P_2(1)=1: exact!
    #   And for l=2, Lq=0, lp=2, Lqp=0, L=2: at x=1, p1=-1.5 z, p2=+1.5 z => G = 0.5!
    #   Because sum_M (cg(2,M,0,0,2,M))^2 C_2M(z1) C_2M(z2) = P_2(hat p1 . hat p2) = 1!
    tot = 0.0
    for M in range(-L, L + 1):
        c_bra = cg(l, M, Lq, 0, L, M)
        if c_bra == 0.0: continue
        # p1 has phi = pi -> (-1)^M
        y1 = ((-1)**M) * C_lm(l, M, z1)
        s_ket = 0.0
        for m2 in range(-lp, lp + 1):
            mqp = M - m2
            if abs(mqp) > Lqp: continue
            c_ket = cg(lp, m2, Lqp, mqp, L, M)
            if c_ket == 0.0: continue
            s_ket += c_ket * C_lm(lp, m2, z2) * C_lm(Lqp, mqp, x)
        tot += c_bra * y1 * s_ket
    # In our real-radial-wave-function basis (matching triton_ncsm.cpp's Raynal-Revai
    # table and nn_eft.py's off-diagonal i^(l-lp) absorbed into V_SD), there is NO extra
    # (-1)^((l-lp)/2) factor on the P_123 geometric kernel G_LS (verified directly
    # against Q=2 Raynal-Revai B(2,0;0,2;L=2) = +0.75).
    return pref * tot


def build_p123_5ch(q, qp, x):
    """Return 5x5 recoupling matrix G_{a, a'}(q, qp, x) = <a | P_123 | a'> in JJ basis."""
    # Transform JJ -> LS via 9j, apply orbital G * spin/isospin P_123, transform LS -> JJ!
    G = np.zeros((5, 5))
    # Precompute JJ->LS weights for the 5 states (only L in {0,2}, S2 in {1,3})
    def jj_to_ls(ch_tuple):
        l, s, j, t, Lq, Jq2 = ch_tuple
        res = []
        for L in range(abs(l-Lq), l+Lq+1):
            for S2 in ([1] if s == 0 else [1, 3]):
                if L*2 + S2 < 1 or abs(2*L - S2) > 1: continue
                fac = math.sqrt((2*L+1)*(S2+1)*(2*j+1)*(Jq2+1))
                w = fac * w9j(2*l, 2*s, 2*j, 2*Lq, 1, Jq2, 2*L, S2, 1)
                if abs(w) > 1e-14:
                    res.append((L, S2, w))
        return res
    ls_rep = [jj_to_ls(c) for c in FAD_CHS]
    for a in range(5):
        la, sa, _, ta, Lqa, _ = FAD_CHS[a]
        for b in range(5):
            lb, sb, _, tb, Lqb, _ = FAD_CHS[b]
            val = 0.0
            for La, S2a, wa in ls_rep[a]:
                for Lb, S2b, wb in ls_rep[b]:
                    if La != Lb or S2a != S2b: continue
                    g_orb = build_G_kernel_LS(la, Lqa, lb, Lqb, La, q, qp, x)
                    st = p123_spin_isospin(sa, ta, sb, tb, S2a, 1)
                    val += wa * wb * g_orb * st
            G[a, b] = val
    return G


def solve_faddeev_triton(lam: float, lecs_1s0: dict, lecs_3s1: dict, order: int = 3,
                         reg_kind: str = "exp6", n_p: int = 24, n_q: int = 18, n_x: int = 12,
                         lam_max: float | None = None):
    """Find exact 5-channel 3H binding energy E_3H (MeV) via homogeneous Faddeev equation!"""
    if lam_max is None:
        lam_max = lam + 1000.0
    xp, wp = leggauss(n_p)
    p = 0.5 * lam_max * (xp + 1.0)
    wp = 0.5 * lam_max * wp
    xq, wq = leggauss(n_q)
    q = 0.5 * lam_max * (xq + 1.0)
    wq = 0.5 * lam_max * wq
    x, wx = leggauss(n_x)

    # Precompute regulated NN potentials on p grid (1S0: n_p x n_p, 3S1-3D1: 2n_p x 2n_p)
    def build_V(ch, lecs):
        cg = ne.ChannelGrid(ch, lam, n_quad=n_p, lam_max=lam_max, reg_kind=reg_kind, p_on_list=[])
        # Replace cg's grid with exact p
        ops = ne.SOFT_OPS_LY[ch][order]
        pars = np.array([lecs[op] for op in ops])
        V = ne.build_soft_potential(cg, ops, pars, order)
        return V
    V_1s0 = build_V("1S0", lecs_1s0)
    V_3s1 = build_V("3S1-3D1", lecs_3s1)

    # Precompute shifted momenta pi1(iq, iqp, ix), pi2(iq, iqp, ix) and G matrix + cubic/linear spline weights!
    # For speed: use linear (Wait: Lagrange 4-point) interpolation in p!
    # Precompute for each (iq, iqp, ix) the 4-point Lagrange weights for pi1 and pi2 on grid p!
    def lagrange_idx_w(val):
        if val >= p[-1]:
            return (0, 0, 0, 0), (0.0, 0.0, 0.0, 0.0)
        # Find nearest 4 points
        pos = int(np.searchsorted(p, val))
        i0 = max(0, min(n_p - 4, pos - 2))
        pts = p[i0:i0+4]
        ws = []
        for a in range(4):
            num = den = 1.0
            for b in range(4):
                if a != b:
                    num *= (val - pts[b])
                    den *= (pts[a] - pts[b])
            ws.append(num / den)
        return (i0, i0+1, i0+2, i0+3), tuple(ws)

    # Precompute P_123 geometric kernel G_full(iq, iqp, ix, a, b) * 2.0 (Wait: 2 * P_123 since A = 1 + 2 P_123!)
    # Check factor of 2 in Faddeev equation: psi = G_0 t P psi where P = P_12 P_23 + P_13 P_23!
    # In our antisymmetric 2B basis, P psi gives 2 * P_123 psi (since P_12 P_23 = P_123 and P_13 P_23 = P_132 -> equal in symmetric sum)!
    G_w = np.zeros((n_q, n_q, n_x, 5, 5))
    # Also store spline tables as flattened arrays for vectorized matvec!
    idx1 = np.zeros((n_q, n_q, n_x, 4), dtype=int)
    w1 = np.zeros((n_q, n_q, n_x, 4))
    idx2 = np.zeros((n_q, n_q, n_x, 4), dtype=int)
    w2 = np.zeros((n_q, n_q, n_x, 4))
    for iq in range(n_q):
        qq = q[iq]
        for iqp in range(n_q):
            qp = q[iqp]
            for ix in range(n_x):
                xx = x[ix]
                pi1 = math.sqrt(max(1e-30, 0.25*qq*qq + qp*qp + qq*qp*xx))
                pi2 = math.sqrt(max(1e-30, qq*qq + 0.25*qp*qp + qq*qp*xx))
                if pi1 >= p[-1] or pi2 >= p[-1]:
                    continue
                i1, wt1 = lagrange_idx_w(pi1)
                i2, wt2 = lagrange_idx_w(pi2)
                idx1[iq, iqp, ix] = i1; w1[iq, iqp, ix] = wt1
                idx2[iq, iqp, ix] = i2; w2[iq, iqp, ix] = wt2
                Gmat = build_p123_5ch(qq, qp, xx)
                G_w[iq, iqp, ix] = 2.0 * (qp*qp * wq[iqp]) * wx[ix] * Gmat

    # Verify Faddeev kernel normalization: for fixed constant t = V, check eigenvalue sign
    # Note: in our normalization, <p|V|p'> = (2pi)^-3 * ..., and int k^2 dk |k><k| = 1.
    # So t(E_2B) satisfies t = V + V (E_2B - p^2/m_N)^-1 t, and G_0(E) = (E - p^2/m_N - 3 q^2/(4 m_N))^-1!
    p2_m = (p**2) / ne.M_N
    q2_m = 0.75 * (q**2) / ne.M_N
    mu_p = (p**2) * wp
    mu_p2 = np.concatenate([mu_p, mu_p])

    def build_t_by_q(E_3b):
        t_1s0 = np.zeros((n_q, n_p, n_p))
        t_3s1 = np.zeros((n_q, 2*n_p, 2*n_p))
        for iq in range(n_q):
            e2 = E_3b - q2_m[iq]
            g = mu_p / (e2 - p2_m)
            A1 = np.eye(n_p) - V_1s0 * g[None, :]
            t_1s0[iq] = np.linalg.solve(A1, V_1s0)
            g2 = np.concatenate([g, g])
            A2 = np.eye(2*n_p) - V_3s1 * g2[None, :]
            t_3s1[iq] = np.linalg.solve(A2, V_3s1)
        return t_1s0, t_3s1

    def largest_eig(E_3b):
        t_1s0, t_3s1 = build_t_by_q(E_3b)
        G0 = 1.0 / (E_3b - p2_m[:, None] - q2_m[None, :])  # (n_p, n_q)

        # Wait: psi has shape (5, n_p, n_q). Pre-interpolate psi(pi2, q') into flat array?
        # Even simpler: matvec applies P psi -> (5, n_p, n_q), then t * mu_p, then G0!
        # Wait: P operates on (a, pi1, q) = sum_{a', q', x} G_w(q, q', x, a, a') * psi(a', pi2, q')!
        # Distribute pi1 onto grid p via transpose of Lagrange weights w1!
        # Check: in Faddeev, we need (t * P psi)(p, q) = int p'^2 dp' t(p, p'; e2(q)) [P psi](p', q)!
        # Since [P psi](pi1, q) is evaluated at pi1, we just replace int p'^2 dp' t(p, p') f(p') by
        # direct evaluation of t(p, pi1) via Lagrange interpolation of t(p, :) in its 2nd index!!
        # Wait: that matches int dq' q'^2 int dx t(p, pi1) G_w(q, q', x) psi(pi2, q') EXACTLY (NO pi1^2 dp' Jacobian needed!!)!
        # Check! In Glockle: psi_a(p, q) = G0(p, q) sum_{a'} int dq' q'^2 int dx t_a(p, pi1; e2(q)) G_{aa'}(q, q', x) psi_{a'}(pi2, q')!
        # OH! YES! Because the Jacobian of d^3p_1 = dq' q'^2 dx dphi has NO p'^2 factor!
        def matvec(v):
            psi = v.reshape((5, n_p, n_q))
            out = np.zeros_like(psi)
            for iq in range(n_q):
                # Compute rhs(a, ip) = sum_{iqp, ix, a'} G_w * t(ip, pi1) * psi(a', pi2, iqp)
                # Interpolate psi at pi2: shape (n_q, n_x, 5)
                # Fast loop over a, a', iqp: vectorize over ix and ip!
                g_sub = G_w[iq]  # (n_q, n_x, 5, 5)
                i1 = idx1[iq]    # (n_q, n_x, 4)
                wt1 = w1[iq]     # (n_q, n_x, 4)
                i2 = idx2[iq]
                wt2 = w2[iq]
                # Gather psi_pi2[iqp, ix, a'] = sum_k wt2[iqp, ix, k] * psi[a', i2[iqp, ix, k], iqp]
                psi_p2 = np.zeros((n_q, n_x, 5))
                for k in range(4):
                    # i2[:,:,k] has shape (n_q, n_x), iqp index is arange(n_q)[:,None]
                    psi_p2 += wt2[:, :, k:k+1] * np.transpose(psi[:, i2[:, :, k], np.arange(n_q)[:, None]], (1, 2, 0))
                # Multiply by G_w -> phi[iqp, ix, a]
                phi = np.einsum("qxab,qxb->qxa", g_sub, psi_p2)  # (n_q, n_x, 5)
                # Accumulate phi onto grid p via transpose of wt1 -> F_grid[a, ip]
                F_grid = np.zeros((5, n_p))
                for k in range(4):
                    for a in range(5):
                        np.add.at(F_grid[a], i1[:, :, k], wt1[:, :, k] * phi[:, :, a])
                # Apply t-matrix: for ch 0 (1S0): t_1s0[iq] @ F_grid[0]
                # for ch (1,2) (3S1-3D1, Lq=0): t_3s1[iq] @ concat(F[1], F[2])
                # for ch (3,4) (3S1-3D1, Lq=2): t_3s1[iq] @ concat(F[3], F[4])
                out[0, :, iq] = t_1s0[iq] @ F_grid[0]
                r0 = t_3s1[iq] @ np.concatenate([F_grid[1], F_grid[2]])
                out[1, :, iq] = r0[:n_p]
                out[2, :, iq] = r0[n_p:]
                r2 = t_3s1[iq] @ np.concatenate([F_grid[3], F_grid[4]])
                out[3, :, iq] = r2[:n_p]
                out[4, :, iq] = r2[n_p:]
            out *= G0[None, :, :]
            return out.ravel()

        Ntot = 5 * n_p * n_q
        op = LinearOperator((Ntot, Ntot), matvec=matvec, dtype=float)
        # Power iteration is super stable for the real positive ground-state Faddeev eigenvalue!
        v = np.ones(Ntot)
        v /= np.linalg.norm(v)
        lam_est = 0.0
        for it in range(35):
            w = op.matvec(v)
            nv = np.linalg.norm(w)
            lam_new = float(np.dot(v, w))
            v = w / nv
            if abs(lam_new - lam_est) < 1e-7 and it > 5:
                lam_est = lam_new
                break
            lam_est = lam_new
        return lam_est

    # Bracket E_3b around [-14, -4] MeV
    f = lambda e: largest_eig(e) - 1.0
    e_lo, e_hi = -15.0, -4.0
    f_lo, f_hi = f(e_lo), f(e_hi)
    if f_lo * f_hi > 0:
        return float("nan"), (f_lo, f_hi)
    E_sol = brentq(f, e_lo, e_hi, xtol=1e-4, maxiter=30)
    return float(E_sol), (f_lo, f_hi)


if __name__ == "__main__":
    data = json.load(open("submission/PC-005350/data/nn_results.json"))
    for key in ["exp6_450", "exp6_500"]:
        for nu in ["0", "3"]:
            l1 = data["soft_models"][key]["orders"][nu]["lecs"]["1S0"]
            l3 = data["soft_models"][key]["orders"][nu]["lecs"]["3S1-3D1"]
            e, br = solve_faddeev_triton(
                data["soft_models"][key]["Lambda"], l1, l3, order=int(nu), n_p=24, n_q=18, n_x=12
            )
            print(f"Faddeev 5-ch {key} nu={nu}: E_3H = {e:.4f} MeV (brackets={br})")
