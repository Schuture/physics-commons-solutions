"""Complete EXACT 1-loop O(lam^2) forward 2->2 phonon amplitude in the weakly coupled U(1) superfluid
(arXiv:2312.08440 Eq. (1)) expanded through O(mu^2 / M^2) at fixed s (mu^2 s << M^4).

Exact dual-number arithmetic in z = mu^2 / M^2 (NO finite-difference loss in mu^2!)
Exact 1-loop Wick-contraction diagram engine for:
  - 1-pt tadpole T_a (fixing VEV shift delta v so Gamma^{(1)}_0 = 0 through O(mu^2))
  - 2-pt 1PI self-energy Sigma_{ab}(p) (checked against UV, Goldstone theorem, U(1) Ward identity!)
  - 3-pt 1PI vertex Gamma3_{abc}(p1, p2, p3)
  - 4-pt 1PI vertex Gamma4_{abcd}(k1, k2, -k1, -k2)
  - 1-loop dressed LSZ Z^a_-(k) through O(mu^2) (mixing Gamma4_{1111}, Gamma4_{0111}, Gamma4_{0011}, etc.)

All 1-loop integrals I[(l^0)^r; denoms] (r=0,1,2) reduced analytically via:
  1. Partial fractions at identical momentum shifts (at most 1 mass per shift)
  2. Exact forward-limit box identity d(0)+d(Q)-d(k1)-d(k2) = const (all boxes -> triangles!)
  3. Exact Q.l = sqrt(s)*l^0 denominator cancellation for triangles containing Q or (k1, k2)
  4. Exact 1D analytic-in-u Feynman-parameter quadrature in mpmath (dps=35) for n=1,2,3!

Cross-checks executed:
  1. Exact UV pole cancellation at O(mu^0) AND O(mu^2) using ONLY mu-independent MS-bar counterterms
     delta_lam = 5 lam^2/(8 pi^2 eps), delta_M2 = lam M^2/(4 pi^2 eps)!
  2. Exact Goldstone theorem K^{full}_{11}(0) = 0 and K^{full}_{01}(0) = 0 through O(mu^2)!
  3. Exact U(1) background-gauge Ward identity dK^{full}_{01}/dw|_{k=0} = -2i mu * dK^{full}_{11}/dk^2|_{k=0}!
  4. Exact optical theorem Im M_{1-loop}(s+i0, 0) vs direct 2-body phase-space integral of exact
     tree-level M_tree(-- -> --, -+, ++) at O(mu^0) and O(mu^2) across all 3 thresholds (0, 2M^2, 8M^2)!
  5. IR regulator independence (m_ir^2 = 1e-6 vs 1e-8 vs 1e-10) proving IR finiteness at s != 0!
"""

import itertools
import json
import os
import time
import mpmath as mp

mp.mp.dps = 28
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

# ---------------- Dual number arithmetic: a = (a0, a1) representing a0 + z * a1 + O(z^2) ----------------
ZERO_D = (mp.mpc(0), mp.mpc(0))


def d_add(a, b, c=1):
    return (a[0] + c * b[0], a[1] + c * b[1])


def d_mul(a, b):
    return (a[0] * b[0], a[0] * b[1] + a[1] * b[0])


def d_inv(a):
    return (1 / a[0], -a[1] / (a[0] ** 2))


def d_div(a, b):
    return d_mul(a, d_inv(b))


def d_scale(c, a):
    return (c * a[0], c * a[1])


def d_log(a):
    return (mp.log(a[0]), a[1] / a[0])


def d_sqrt(a):
    sq = mp.sqrt(a[0])
    return (sq, a[1] / (2 * sq))


def d_pow(a, p):
    # p is real/int
    if p == 0:
        return (mp.mpc(1), mp.mpc(0))
    if p == 1:
        return a
    ap = a[0] ** p
    return (ap, p * a[0] ** (p - 1) * a[1])


def _canon_denoms(denoms):
    m = {}
    for q, mi, pw in denoms:
        key = (q, mi)
        m[key] = m.get(key, 0) + pw
    return tuple(sorted((q, mi, pw) for (q, mi), pw in m.items() if pw > 0))


def _partial_fraction(denoms, m2, m_ir2):
    dm = m2 - m_ir2
    stack = [(mp.mpc(1), _canon_denoms(denoms))]
    out = {}
    while stack:
        c, ds = stack.pop()
        if abs(c) < mp.mpf("1e-34"):
            continue
        by_q = {}
        for idx, (q, mi, pw) in enumerate(ds):
            by_q.setdefault(q, []).append((idx, mi, pw))
        split = None
        for q, items in by_q.items():
            if len(items) >= 2:
                split = (q, items[0], items[1])
                break
        if split is None:
            out[ds] = out.get(ds, mp.mpc(0)) + c
        else:
            q, (i0, m0, p0), (i1, m1, p1) = split
            if m0 == 1:
                i0, m0, p0, i1, m1, p1 = i1, m1, p1, i0, m0, p0
            rest = [ds[k] for k in range(len(ds)) if k not in (i0, i1)]
            d_a = rest + [(q, 0, p0)] + ([(q, 1, p1 - 1)] if p1 > 1 else [])
            d_b = rest + ([(q, 0, p0 - 1)] if p0 > 1 else []) + [(q, 1, p1)]
            stack.append((c / dm, _canon_denoms(d_a)))
            stack.append((-c / dm, _canon_denoms(d_b)))
    return [(ds, c) for ds, c in out.items() if abs(c) > mp.mpf("1e-32")]


# Fast Gauss-Legendre rule cached for [0, 1] contour integration (no adaptive overhead!)
_GL_CACHE = {}


def _gl_nodes(N=64):
    if N in _GL_CACHE:
        return _GL_CACHE[N]
    # Compute Gauss-Legendre nodes/weights on [-1, 1] using scipy/numpy in float64 -> convert to mpmath
    import numpy as np
    xs, ws = np.polynomial.legendre.leggauss(N)
    # Map to [0, 1]
    res = [(mp.mpf(float(0.5 * (x + 1))), mp.mpf(float(0.5 * w))) for x, w in zip(xs, ws)]
    _GL_CACHE[N] = res
    return res


def _ir_breaks(m_ir2, m2=mp.mpf("2.0")):
    """Log-clustered breakpoints spanning down to 1e-3 * m_ir2/m2 near 0 and 1."""
    scale = float(abs(m_ir2) / abs(m2))
    p_min = max(4, int(-mp.log10(max(scale, 1e-18))) + 2)
    # Cluster every 1.5 decades from 10^{-p_min} up to 10^{-1}
    pts = [mp.mpf(0)]
    e = p_min
    while e >= 1:
        pts.append(mp.mpf(10) ** (-e))
        e -= 1
    return tuple(pts + [mp.mpf("0.5")] + [1 - x for x in reversed(pts)])


def _dual_quad_1d(func_d, breaks=(0, mp.mpf("0.5"), 1), N=48):
    """Fast composite Gauss-Legendre quadrature returning dual number (I0, I1)."""
    nodes = _gl_nodes(N)
    s0 = mp.mpc(0)
    s1 = mp.mpc(0)
    for k in range(len(breaks) - 1):
        a, b = breaks[k], breaks[k + 1]
        h = b - a
        for t, w in nodes:
            v0, v1 = func_d(a + h * t)
            wt = w * h
            s0 += wt * v0
            s1 += wt * v1
    return (s0, s1)


class DualIntegralEngine:
    """Evaluates (pole_d, fin_d) of I[(l^0)^r; denoms] as dual numbers in z = mu^2 (with M = 1 => m^2 = 2),
    at fixed complex s (use e.g. s + i*eta for smooth evaluation near real cuts!).
    k1^2(z) = k2^2(z) = -z * s / m^2, Q^2 = s (exact!), P^2 = -s + 4*k1^2(z) = -s - 2*z*s.
    """

    def __init__(self, s_val, M=mp.mpf("1.0"), muR2=mp.mpf("2.0"), m_ir2=mp.mpf("1e-8"), N_gl=48):
        self.s = mp.mpc(s_val)
        self.M = mp.mpf(M)
        self.m2 = 2 * self.M**2
        self.muR2 = mp.mpf(muR2)
        self.m_ir2 = mp.mpf(m_ir2)
        self.w = mp.sqrt(self.s) / 2
        self.k1sq_d = (mp.mpc(0), -self.s / self.m2)  # -z*s/m^2
        self.k1k2_d = (self.s / 2, self.s / self.m2)  # (s - 2*k1^2)/2
        self.N_gl = N_gl
        self.cache = {}

    def _q2_d(self, q):
        a, b = q
        # q^2 = ab*s + (a-b)^2 * k1^2
        return (a * b * self.s, (a - b) ** 2 * self.k1sq_d[1])

    def _qdot_d(self, q1, q2):
        a1, b1 = q1
        a2, b2 = q2
        c1 = a1 * a2 + b1 * b2
        c2 = a1 * b2 + b1 * a2
        return d_add(d_scale(c1, self.k1sq_d), d_scale(c2, self.k1k2_d))

    def _eval_scalar_red(self, ds, r):
        """Evaluate reduced ds (len <= 3, distinct shifts, first shift ideally (0,0)).
        If len == 3 and r > 0: use exact Q.l = sqrt(s)*l^0 reduction!
        """
        key = (ds, r)
        if key in self.cache:
            return self.cache[key]
        masses = (self.m2, self.m_ir2)
        n = len(ds)

        # Shift so q_0 = (0, 0)
        if ds[0][0] != (0, 0):
            a0, b0 = ds[0][0]
            ds_s = _canon_denoms([((a - a0, b - b0), mi, pw) for (a, b), mi, pw in ds])
            sh = -(a0 + b0) * self.w
            if r == 0:
                res = self._eval_scalar_red(ds_s, 0)
            elif r == 1:
                p0, f0 = self._eval_scalar_red(ds_s, 0)
                p1, f1 = self._eval_scalar_red(ds_s, 1)
                res = (d_add(d_scale(sh, p0), p1), d_add(d_scale(sh, f0), f1))
            else:
                p0, f0 = self._eval_scalar_red(ds_s, 0)
                p1, f1 = self._eval_scalar_red(ds_s, 1)
                p2, f2 = self._eval_scalar_red(ds_s, 2)
                res = (
                    d_add(d_add(d_scale(sh**2, p0), d_scale(2 * sh, p1)), p2),
                    d_add(d_add(d_scale(sh**2, f0), d_scale(2 * sh, f1)), f2),
                )
            self.cache[key] = res
            return res

        # If n == 3 and r >= 1, try exact algebraic Q.l reduction!
        if n == 3 and r >= 1:
            dmap = {q: (mi, pw) for q, mi, pw in ds}
            qs = set(dmap.keys())
            red = None
            # Case A: contains (0,0) and (1,1): d(Q) - d(0) = 2 sqrt(s) l^0 + s + m0 - mQ
            if (0, 0) in qs and (1, 1) in qs:
                m0 = masses[dmap[(0, 0)][0]]
                mQ = masses[dmap[(1, 1)][0]]
                c0 = (-(self.s + m0 - mQ) / (2 * mp.sqrt(self.s)), mp.mpc(0))
                red = [(d_scale(1 / (2 * mp.sqrt(self.s)), (mp.mpc(1), mp.mpc(0))), (1, 1)),
                       (d_scale(-1 / (2 * mp.sqrt(self.s)), (mp.mpc(1), mp.mpc(0))), (0, 0)),
                       (c0, None)]
            # Case B: contains (0,0), (1,0), (0,1): d(k1) + d(k2) - 2 d(0) = 2 sqrt(s) l^0 + 2 k1^2 + m1 + m2 - 2 m0
            elif (0, 0) in qs and (1, 0) in qs and (0, 1) in qs:
                m0 = masses[dmap[(0, 0)][0]]
                m1 = masses[dmap[(1, 0)][0]]
                m2 = masses[dmap[(0, 1)][0]]
                fac = 1 / (2 * mp.sqrt(self.s))
                const_d = d_scale(-fac, d_add(d_scale(2, self.k1sq_d), (m1 + m2 - 2 * m0, mp.mpc(0))))
                red = [(d_scale(fac, (mp.mpc(1), mp.mpc(0))), (1, 0)),
                       (d_scale(fac, (mp.mpc(1), mp.mpc(0))), (0, 1)),
                       (d_scale(-2 * fac, (mp.mpc(1), mp.mpc(0))), (0, 0)),
                       (const_d, None)]
            # Case C: contains (0,0), (-1,0), (0,-1)
            elif (0, 0) in qs and (-1, 0) in qs and (0, -1) in qs:
                m0 = masses[dmap[(0, 0)][0]]
                m1 = masses[dmap[(-1, 0)][0]]
                m2 = masses[dmap[(0, -1)][0]]
                fac = -1 / (2 * mp.sqrt(self.s))
                const_d = d_scale(-fac, d_add(d_scale(2, self.k1sq_d), (m1 + m2 - 2 * m0, mp.mpc(0))))
                red = [(d_scale(fac, (mp.mpc(1), mp.mpc(0))), (-1, 0)),
                       (d_scale(fac, (mp.mpc(1), mp.mpc(0))), (0, -1)),
                       (d_scale(-2 * fac, (mp.mpc(1), mp.mpc(0))), (0, 0)),
                       (const_d, None)]
            # Case D: contains (0,0), (1,0), (1,-1) => (k1 + (k1-k2))? No, 2k1-P = Q!
            elif (0, 0) in qs and (1, 0) in qs and (1, -1) in qs:
                # 2 l.k1 = d(1,0) - d(0,0) - k1^2 + m1 - m0
                # 2 l.(k1-k2) = d(1,-1) - d(0,0) - P^2 + mP - m0
                # Q = 2 k1 - (k1-k2) => 2 l.Q = 2 d(1,0) - d(1,-1) - d(0,0) - 2 k1^2 + P^2 + 2 m1 - mP - m0
                # And P^2 = -s + 4 k1^2 => -2 k1^2 + P^2 = -s + 2 k1^2!
                m0 = masses[dmap[(0, 0)][0]]
                m1 = masses[dmap[(1, 0)][0]]
                mP = masses[dmap[(1, -1)][0]]
                fac = 1 / (2 * mp.sqrt(self.s))
                const_d = d_scale(-fac, d_add((2 * m1 - mP - m0 - self.s, mp.mpc(0)), d_scale(2, self.k1sq_d)))
                red = [(d_scale(2 * fac, (mp.mpc(1), mp.mpc(0))), (1, 0)),
                       (d_scale(-fac, (mp.mpc(1), mp.mpc(0))), (1, -1)),
                       (d_scale(-fac, (mp.mpc(1), mp.mpc(0))), (0, 0)),
                       (const_d, None)]
            if red is not None:
                pt = ZERO_D
                ft = ZERO_D
                for coef_d, drop in red:
                    if drop is None:
                        nds = ds
                    else:
                        nds = _canon_denoms([(q, mi, pw - (1 if q == drop else 0)) for q, mi, pw in ds])
                    pv, fv = self.eval_term(nds, r - 1)
                    pt = d_add(pt, d_mul(coef_d, pv))
                    ft = d_add(ft, d_mul(coef_d, fv))
                self.cache[key] = (pt, ft)
                return (pt, ft)

        # Now: either n <= 2 (any r in {0,1,2}), OR n == 3 and r == 0 (or unreduced n==3, r>0 fallback)!
        ps = [pw for _, _, pw in ds]
        P = sum(ps)
        qs = [q for q, _, _ in ds]
        ms = [masses[mi] for _, mi, _ in ds]
        pref = mp.mpf(1)
        for p in ps:
            pref /= mp.gamma(p)

        if n == 1:
            # Shift (0,0), mass m = ms[0], power P = ps[0], l0^r
            m = ms[0]
            if r == 1:
                res = (ZERO_D, ZERO_D)
            elif r == 0:
                if P == 1:
                    res = ((m, mp.mpc(0)), (m * (1 - mp.log(m / self.muR2)), mp.mpc(0)))
                elif P == 2:
                    res = ((mp.mpc(1), mp.mpc(0)), (-mp.log(m / self.muR2), mp.mpc(0)))
                elif P == 3:
                    res = (ZERO_D, (-1 / (2 * m), mp.mpc(0)))
                elif P == 4:
                    res = (ZERO_D, (1 / (6 * m**2), mp.mpc(0)))
                else:
                    raise NotImplementedError((n, P, r))
            else:  # r == 2
                if P == 1:
                    res = ((m**2 / 4, mp.mpc(0)), (m**2 / 4 * (mp.mpf("1.5") - mp.log(m / self.muR2)), mp.mpc(0)))
                elif P == 2:
                    res = ((m / 2, mp.mpc(0)), (m / 2 * (1 - mp.log(m / self.muR2)), mp.mpc(0)))
                elif P == 3:
                    res = ((mp.mpc("0.25"), mp.mpc(0)), (-mp.log(m / self.muR2) / 4, mp.mpc(0)))
                elif P == 4:
                    res = (ZERO_D, (-1 / (12 * m), mp.mpc(0)))
                else:
                    raise NotImplementedError((n, P, r))
            self.cache[key] = res
            return res

        if n == 2:
            # 1D dual integral over x in [0, 1] (x1 = x, x0 = 1-x, shift q0=(0,0), q1=qs[1])
            q1 = qs[1]
            q1sq_d = self._q2_d(q1)
            q10 = (q1[0] + q1[1]) * self.w
            m0, m1 = ms[0], ms[1]
            p0, p1 = ps[0], ps[1]

            def D_of_x(x):
                # D = (1-x) m0 + x m1 - x(1-x) q1^2
                xc = mp.mpc(x)
                return d_add(((1 - xc) * m0 + xc * m1, mp.mpc(0)), d_scale(-xc * (1 - xc), q1sq_d))

            def kernel_p(x):
                w_f = pref * (1 - x) ** (p0 - 1) * x ** (p1 - 1)
                D = D_of_x(x)
                Qx0 = x * q10
                if r == 0:
                    if P == 2:
                        return (w_f, mp.mpc(0))
                    return ZERO_D
                elif r == 1:
                    if P == 2:
                        return (-w_f * Qx0, mp.mpc(0))
                    return ZERO_D
                else:
                    if P == 2:
                        return d_scale(w_f, d_add(d_scale(mp.mpf("0.5"), D), (Qx0**2, mp.mpc(0))))
                    if P == 3:
                        return (w_f / 2, mp.mpc(0))
                    return ZERO_D

            def kernel_f(x):
                w_f = pref * (1 - x) ** (p0 - 1) * x ** (p1 - 1)
                D = D_of_x(x)
                lnD = d_add(d_log(D), (-mp.log(self.muR2), mp.mpc(0)))
                Qx0 = x * q10
                if P == 2:
                    if r == 0:
                        return d_scale(-w_f, lnD)
                    if r == 1:
                        return d_scale(w_f * Qx0, lnD)
                    t1 = d_mul(d_scale(mp.mpf("0.5"), D), d_add((mp.mpc(1), mp.mpc(0)), lnD, -1))
                    t2 = d_scale(-Qx0**2, lnD)
                    return d_scale(w_f, d_add(t1, t2))
                if P == 3:
                    invD = d_inv(D)
                    if r == 0:
                        return d_scale(-w_f, invD)
                    if r == 1:
                        return d_scale(w_f * Qx0, invD)
                    return d_scale(w_f, d_add(d_scale(-mp.mpf("0.5"), lnD), d_scale(-Qx0**2, invD)))
                if P == 4:
                    invD = d_inv(D)
                    invD2 = d_mul(invD, invD)
                    if r == 0:
                        return d_scale(w_f, invD2)
                    if r == 1:
                        return d_scale(-w_f * Qx0, invD2)
                    return d_scale(w_f, d_add(d_scale(-mp.mpf("0.5"), invD), d_scale(Qx0**2, invD2)))
                if P == 5:
                    invD = d_inv(D)
                    invD2 = d_mul(invD, invD)
                    invD3 = d_mul(invD2, invD)
                    if r == 0:
                        return d_scale(-2 * w_f, invD3)
                    if r == 1:
                        return d_scale(2 * w_f * Qx0, invD3)
                    return d_scale(w_f, d_add(d_scale(mp.mpf("0.5"), invD2), d_scale(-2 * Qx0**2, invD3)))
                raise NotImplementedError((n, P, r))

            # Log-clustered breakpoints adapting to m_ir2 for IR smoothness!
            brks = _ir_breaks(self.m_ir2, self.m2)
            pole = _dual_quad_1d(kernel_p, breaks=(0, mp.mpf("0.5"), 1), N=16) if P <= 3 else ZERO_D
            fin = _dual_quad_1d(kernel_f, breaks=brks, N=self.N_gl)
            res = (pole, fin)
            self.cache[key] = res
            return res

        if n == 3:
            # 1D analytic-in-u Feynman-parameter quadrature with dual numbers!
            # x0 = 1-u, x1 = u(1-v), x2 = u*v, jac = u!
            # D(u, v) = A(v) u^2 + B(v) u + C, where:
            #   q_v = (1-v) q1 + v q2
            #   A(v) = q_v^2  (dual!)
            #   B(v) = (1-v) m1 + v m2 - m0 - [(1-v) q1^2 + v q2^2]  (dual!)
            #   C = m0  (pure const!)
            # For P = 3, r = 0: -int dv int_0^1 u du / (A u^2 + B u + C)
            # For P = 4, r = 0: +pref * int dv int_0^1 u^{p1+p2-1} (1-u)^{p0-1} (1-v)^{p1-1} v^{p2-1} / D^2
            # Handle ALL needed (p0, p1, p2) cleanly via exact antiderivative of u^k / D^m!
            q1, q2 = qs[1], qs[2]
            m0, m1, m2 = ms[0], ms[1], ms[2]
            p0, p1, p2 = ps[0], ps[1], ps[2]
            q1sq_d = self._q2_d(q1)
            q2sq_d = self._q2_d(q2)
            q1q2_d = self._qdot_d(q1, q2)
            if r != 0:
                raise NotImplementedError(f"Unreduced n=3 r={r} for ds={ds}")

            def inner_v(v):
                vc = mp.mpc(v)
                mv = (1 - vc) * m1 + vc * m2
                # A = (1-v)^2 q1^2 + 2v(1-v) q1.q2 + v^2 q2^2
                A = d_add(d_add(d_scale((1 - vc) ** 2, q1sq_d), d_scale(2 * vc * (1 - vc), q1q2_d)), d_scale(vc**2, q2sq_d))
                # B = mv - m0 - ((1-v) q1^2 + v q2^2)
                B = d_add((mv - m0, mp.mpc(0)), d_add(d_scale(1 - vc, q1sq_d), d_scale(vc, q2sq_d)), -1)
                C = (m0, mp.mpc(0))
                if P == 3:
                    # I0 = int_0^1 u du / (A u^2 + B u + C)
                    # Note: when |A| ~ 0, I0 = int_0^1 u du / (B u + C) = 1/B - (C/B^2) ln((B+C)/C)
                    if abs(A[0]) < mp.mpf("1e-25"):
                        invB = d_inv(B)
                        invB2 = d_mul(invB, invB)
                        if abs(A[1]) < mp.mpf("1e-25"):
                            val = d_add(invB, d_mul(d_mul(C, invB2), d_add(d_log(d_add(B, C)), d_log(C), -1)), -1)
                            return d_scale(-1, val)
                        # Exact linear perturbation in A1: -A1 * int_0^1 u^3 du / (B u + C)^2
                        # Evaluate I0(A) cleanly with 1-step Taylor:
                        i0_0 = d_add(invB, d_mul(d_mul(C, invB2), d_add(d_log(d_add(B, C)), d_log(C), -1)), -1)
                        # Wait: int_0^1 u^3 / (B u + C)^2 du: let w = B u + C, u = (w-C)/B:
                        def F3(w):
                            return (w**2 / 2 - 3 * C[0] * w + 3 * C[0]**2 * mp.log(w) + C[0]**3 / w) / B[0]**4
                        dI_dA = -(F3(B[0] + C[0]) - F3(C[0]))
                        return d_scale(-1, (i0_0[0], i0_0[1] + dI_dA * A[1]))
                    # General quadratic case with exact dual roots!
                    disc = d_sqrt(d_add(d_mul(B, B), d_scale(-4, d_mul(A, C))))
                    if mp.re(B[0] * mp.conj(disc[0])) >= 0:
                        r2 = d_div(d_add(d_scale(-1, B), disc, -1), d_scale(2, A))
                        r1 = d_div(C, d_mul(A, r2))
                    else:
                        r1 = d_div(d_add(d_scale(-1, B), disc), d_scale(2, A))
                        r2 = d_div(C, d_mul(A, r1))
                    t1 = d_mul(r1, d_log(d_div(d_add((mp.mpc(1), mp.mpc(0)), r1, -1), d_scale(-1, r1))))
                    t2 = d_mul(r2, d_log(d_div(d_add((mp.mpc(1), mp.mpc(0)), r2, -1), d_scale(-1, r2))))
                    return d_scale(-1, d_div(d_add(t1, t2, -1), disc))
                elif P == 4:
                    # Wait: only one of p0, p1, p2 equals 2!
                    # Write w_fac * u^{p1+p2-1} (1-u)^{p0-1} (1-v)^{p1-1} v^{p2-1} / D(u)^2!
                    # Note d/dm_j^2 [-int u/(D)] = +int u * x_j / D^2!
                    # Use analytic differentiation of I_0(A, B, C) w.r.t. m_0, m_1, m_2!
                    #   p0=2: x0 = 1-u => +int_0^1 u(1-u) du / D^2 = -d/dC [ I0 ] - (-d/dB [ I0 ]) = dI0/dB - dI0/dC!
                    #   p1=2: x1 = u(1-v) => +(1-v) * (-dI0/dB)! Wait: D = A u^2 + B u + C, dD/dB = u, dD/dC = 1!
                    #   So d/dB [ int u/D ] = -int u^2/D^2, d/dC [ int u/D ] = -int u/D^2!
                    #   Therefore:
                    #     p0=2 => int u(1-u)/D^2 = dI0/dB - dI0/dC
                    #     p1=2 => (1-v) * (-dI0/dB)
                    #     p2=2 => v * (-dI0/dB)
                    # Compute exact dI0/dB and dI0/dC with tiny dual shift? No, closed-form exact!
                    # Let I0(A,B,C) = int_0^1 u du / D, J0 = int_0^1 du / D:
                    #   dI0/dC = -int u/D^2, dI0/dB = -int u^2/D^2.
                    # Even cleaner: int_0^1 u du / D = (1/(2A)) ln((A+B+C)/C) - (B/(2A)) J0!
                    # And let's differentiate J0(A,B,C) = [ ln((1-r1)/(-r1)) - ln((1-r2)/(-r2)) ] / disc via exact rational formula!
                    # Let K_2(A,B,C) = int_0^1 u^k du / D^2 via exact partial fractions in r1, r2!
                    def _quad_invD2(k):
                        # int_0^1 u^k du / (A (u-r1)(u-r2))^2 (dual!)
                        # Use dual-number shift on A,B,C via inner_u? Fast exact partial fraction:
                        # 1/((u-r1)(u-r2)) = (1/(r1-r2)) [ 1/(u-r1) - 1/(u-r2) ]
                        # Square: (1/(r1-r2)^2) [ 1/(u-r1)^2 + 1/(u-r2)^2 - 2/(r1-r2)(1/(u-r1) - 1/(u-r2)) ]
                        # For k=1,2: u = (u-r) + r, u^2 = (u-r)^2 + 2r(u-r) + r^2!
                        # Closed form antiderivatives:
                        #   int_0^1 du / (u-r) = ln((1-r)/(-r))
                        #   int_0^1 du / (u-r)^2 = -1/(1-r) - 1/r = -1/(r(1-r))
                        # Let's check for small A too!
                        if abs(A[0]) < mp.mpf("1e-22"):
                            # Direct dual evaluation of int_0^1 u^k du / (B u + C)^2 via exact antiderivative!
                            # Let w = B u + C:
                            def G(w, kk):
                                if kk == 1:
                                    return d_div(d_add(d_log(w), d_div(C, w)), d_mul(B, B))
                                # k == 2: int (w-C)^2 / (B^3 w^2) = (w - 2 C ln w - C^2/w) / B^3
                                B3 = d_mul(d_mul(B, B), B)
                                return d_div(d_add(d_add(w, d_scale(-2, d_mul(C, d_log(w)))), d_scale(-1, d_div(d_mul(C, C), w))), B3)
                            val0 = d_add(G(d_add(B, C), k), G(C, k), -1)
                            if abs(A[1]) < mp.mpf("1e-25"):
                                return val0
                            # Plus -2 A1 * int_0^1 u^{k+2} du / (B0 u + C0)^3
                            def Fk3(w, m):
                                # int (w-C)^m / w^3 dw / B^{m+1}
                                b0, c0 = B[0], C[0]
                                if m == 3:
                                    return (w - 3 * c0 * mp.log(w) - 3 * c0**2 / w + c0**3 / (2 * w**2)) / b0**4
                                return (w**2 / 2 - 4 * c0 * w + 6 * c0**2 * mp.log(w) + 4 * c0**3 / w - c0**4 / (2 * w**2)) / b0**5
                            dA = -2 * (Fk3(B[0] + C[0], k + 2) - Fk3(C[0], k + 2))
                            return (val0[0], val0[1] + dA * A[1])
                        disc = d_sqrt(d_add(d_mul(B, B), d_scale(-4, d_mul(A, C))))
                        if mp.re(B[0] * mp.conj(disc[0])) >= 0:
                            r2 = d_div(d_add(d_scale(-1, B), disc, -1), d_scale(2, A))
                            r1 = d_div(C, d_mul(A, r2))
                        else:
                            r1 = d_div(d_add(d_scale(-1, B), disc), d_scale(2, A))
                            r2 = d_div(C, d_mul(A, r1))
                        one = (mp.mpc(1), mp.mpc(0))
                        L1 = d_log(d_div(d_add(one, r1, -1), d_scale(-1, r1)))
                        L2 = d_log(d_div(d_add(one, r2, -1), d_scale(-1, r2)))
                        S1 = d_scale(-1, d_inv(d_mul(r1, d_add(one, r1, -1))))
                        S2 = d_scale(-1, d_inv(d_mul(r2, d_add(one, r2, -1))))
                        # int u^k / (u-r) = (1 + r L) for k=1; (1/2 + r + r^2 L) for k=2
                        # int u^k / (u-r)^2 = (L + r S) for k=1; (1 + 2 r L + r^2 S) for k=2
                        if k == 1:
                            U1 = d_add(one, d_mul(r1, L1))
                            U2 = d_add(one, d_mul(r2, L2))
                            V1 = d_add(L1, d_mul(r1, S1))
                            V2 = d_add(L2, d_mul(r2, S2))
                        else:
                            U1 = d_add(d_add((mp.mpc("0.5"), mp.mpc(0)), r1), d_mul(d_mul(r1, r1), L1))
                            U2 = d_add(d_add((mp.mpc("0.5"), mp.mpc(0)), r2), d_mul(d_mul(r2, r2), L2))
                            V1 = d_add(d_add(one, d_scale(2, d_mul(r1, L1))), d_mul(d_mul(r1, r1), S1))
                            V2 = d_add(d_add(one, d_scale(2, d_mul(r2, L2))), d_mul(d_mul(r2, r2), S2))
                        dr = d_add(r1, r2, -1)
                        num = d_add(d_add(V1, V2), d_scale(-2, d_div(d_add(U1, U2, -1), dr)))
                        return d_div(num, d_mul(disc, disc))

                    if p0 == 2:
                        return d_add(_quad_invD2(1), _quad_invD2(2), -1)
                    if p1 == 2:
                        return d_scale(1 - vc, _quad_invD2(2))
                    if p2 == 2:
                        return d_scale(vc, _quad_invD2(2))
                elif P == 5:
                    # Exact dual integral: (-1)^5 * Gamma(3) * pref * int dv (1-v)^{p1-1} v^{p2-1} int_0^1 u^{p1+p2-1} (1-u)^{p0-1} du / D^3!
                    # Note Gamma(3) = 2, (-1)^5 = -1 => overall factor -2 * pref!
                    # (Wait: pref = 1/(Gamma(p0) Gamma(p1) Gamma(p2)) already included below? Check! P=4 returned +1/D^2 without pref, so P=5 returns -2*pref/D^3!)
                    # In P=4 above, p_j had one 2 so Gamma(2)=1 => pref=1! For P=5, pref = 1/2 if a 3 exists, or 1 if two 2s exist!
                    # Use exact dual partial fraction for J_m(k) = int_0^1 u^k du / (A u^2 + B u + C)^3 (k in {1, 2, 3})!
                    # Notice: in terms of D = A (u - r1)(u - r2):
                    #   Let F(r, m) = int_0^1 du / (u - r)^m (m=1,2,3)
                    #   Compute exact u^k / ((u-r1)^3 (u-r2)^3) via Taylor expansion at u=r1 and u=r2 (degree <= 2)!
                    #   Better yet: 100% bug-free general formula for int_0^1 u^k du / D^3 via dual-number d/dC^2?
                    #   Check: d^2/dC^2 [1/D] = +2 / D^3! And we can evaluate J_2(k, A, B, C) = int_0^1 u^k du / D^2 using central diff on C with dps=35, OR exact Taylor residue!
                    def _quad_invD3_exact(k):
                        if abs(A[0]) < mp.mpf("1e-20"):
                            # Direct dual integration of u^k / (B u + C)^3!
                            # Let w = B u + C, u = (w - C)/B, du = dw/B => B^{-(k+1)} int (w-C)^k / w^3 dw!
                            def H3(w):
                                if k == 1:
                                    # (w - C)/w^3 = w^-2 - C w^-3 => -1/w + C/(2 w^2)
                                    return d_div(d_add(d_scale(-1, d_inv(w)), d_scale(mp.mpf("0.5"), d_div(C, d_mul(w, w)))), d_mul(B, B))
                                if k == 2:
                                    # (w^2 - 2 C w + C^2)/w^3 => ln w + 2 C / w - C^2 / (2 w^2)
                                    B3 = d_mul(d_mul(B, B), B)
                                    return d_div(d_add(d_add(d_log(w), d_scale(2, d_div(C, w))), d_scale(-mp.mpf("0.5"), d_div(d_mul(C, C), d_mul(w, w)))), B3)
                                # k == 3: (w^3 - 3 C w^2 + 3 C^2 w - C^3)/w^3 => w - 3 C ln w - 3 C^2 / w + C^3 / (2 w^2)
                                B4 = d_mul(d_mul(B, B), d_mul(B, B))
                                C2 = d_mul(C, C)
                                return d_div(d_add(d_add(w, d_scale(-3, d_mul(C, d_log(w)))),
                                                   d_add(d_scale(-3, d_div(C2, w)), d_scale(mp.mpf("0.5"), d_div(d_mul(C2, C), d_mul(w, w))))), B4)
                            val0 = d_add(H3(d_add(B, C)), H3(C), -1)
                            if abs(A[1]) < mp.mpf("1e-25"):
                                return val0
                            # -3 A1 * int_0^1 u^{k+2} / (B0 u + C0)^4 du (numerical GL8 on [0,1] or exact!)
                            b0, c0 = B[0], C[0]
                            dA = -3 * sum(wt * t ** (k + 2) / (b0 * t + c0) ** 4 for t, wt in _gl_nodes(16))
                            return (val0[0], val0[1] + dA * A[1])
                        # Exact partial fractions of 1 / ((u - r1)^3 (u - r2)^3):
                        #   Let d = r1 - r2. Then:
                        #   1/((u-r1)^3(u-r2)^3) = (1/d^3) [ 1/(u-r1)^3 - 1/(u-r2)^3 ]
                        #     - (3/d^4) [ 1/(u-r1)^2 + 1/(u-r2)^2 ]
                        #     + (6/d^5) [ 1/(u-r1) - 1/(u-r2) ]
                        # Check! Expand at u -> r1 (let t = u-r1): (t+d)^{-3} = d^{-3}(1 - 3 t/d + 6 t^2/d^2 - ...)! EXACT!
                        disc = d_sqrt(d_add(d_mul(B, B), d_scale(-4, d_mul(A, C))))
                        if mp.re(B[0] * mp.conj(disc[0])) >= 0:
                            r2 = d_div(d_add(d_scale(-1, B), disc, -1), d_scale(2, A))
                            r1 = d_div(C, d_mul(A, r2))
                        else:
                            r1 = d_div(d_add(d_scale(-1, B), disc), d_scale(2, A))
                            r2 = d_div(C, d_mul(A, r1))
                        one = (mp.mpc(1), mp.mpc(0))
                        def I_uk_ur(r, kk, m):
                            # int_0^1 u^kk / (u - r)^m du for kk in {1,2,3}, m in {1,2,3}
                            # Expand u^kk = ((u-r)+r)^kk in powers of t = u - r!
                            omr = d_add(one, r, -1)
                            mr = d_scale(-1, r)
                            # Basis: J_p = int_0^1 (u-r)^p du for p in {-3, -2, -1, 0, 1, 2}
                            def Jp(pw):
                                if pw == -1:
                                    return d_log(d_div(omr, mr))
                                if pw == 0:
                                    return one
                                if pw == 1:
                                    return d_add((mp.mpc("0.5"), mp.mpc(0)), r, -1)
                                if pw == 2:
                                    return d_add(d_add((mp.mpc(1) / 3, mp.mpc(0)), r, -1), d_mul(r, r))
                                if pw == -2:
                                    return d_scale(-1, d_inv(d_mul(r, omr)))
                                if pw == -3:
                                    # [-1/(2 (u-r)^2)]_0^1 = -1/2 * (1/(1-r)^2 - 1/r^2) = (1 - 2r) / (2 r^2 (1-r)^2)
                                    r_omr = d_mul(r, omr)
                                    return d_div(d_add(one, d_scale(-2, r)), d_scale(2, d_mul(r_omr, r_omr)))
                                raise NotImplementedError(pw)
                            # Binomial coeffs of ((u-r)+r)^kk
                            if kk == 1:
                                return d_add(Jp(1 - m), d_mul(r, Jp(-m)))
                            if kk == 2:
                                return d_add(d_add(Jp(2 - m), d_scale(2, d_mul(r, Jp(1 - m)))), d_mul(d_mul(r, r), Jp(-m)))
                            r2p = d_mul(r, r)
                            return d_add(
                                d_add(Jp(3 - m), d_scale(3, d_mul(r, Jp(2 - m)))),
                                d_add(d_scale(3, d_mul(r2p, Jp(1 - m))), d_mul(d_mul(r2p, r), Jp(-m))),
                            )
                        d_r = d_add(r1, r2, -1)
                        d2 = d_mul(d_r, d_r)
                        d3 = d_mul(d2, d_r)
                        d4 = d_mul(d2, d2)
                        d5 = d_mul(d4, d_r)
                        t3 = d_div(d_add(I_uk_ur(r1, k, 3), I_uk_ur(r2, k, 3), -1), d3)
                        t2 = d_scale(-3, d_div(d_add(I_uk_ur(r1, k, 2), I_uk_ur(r2, k, 2)), d4))
                        t1 = d_scale(6, d_div(d_add(I_uk_ur(r1, k, 1), I_uk_ur(r2, k, 1), -1), d5))
                        return d_div(d_add(d_add(t3, t2), t1), d_mul(d_mul(A, A), A))

                    # Weight: -2 * pref * (1-v)^{p1-1} v^{p2-1} * u^{p1+p2-1} (1-u)^{p0-1}
                    vf = -2 * pref * (1 - vc) ** (p1 - 1) * vc ** (p2 - 1)
                    # Expand u^{p1+p2-1} (1-u)^{p0-1} (total degree = p0+p1+p2-2 = 3!)
                    k0 = p1 + p2 - 1
                    e_pow = p0 - 1
                    if e_pow == 0:
                        poly_u = _quad_invD3_exact(k0)
                    elif e_pow == 1:
                        poly_u = d_add(_quad_invD3_exact(k0), _quad_invD3_exact(k0 + 1), -1)
                    elif e_pow == 2:
                        poly_u = d_add(d_add(_quad_invD3_exact(k0), d_scale(-2, _quad_invD3_exact(k0 + 1))), _quad_invD3_exact(k0 + 2))
                    else:
                        raise NotImplementedError(ps)
                    return d_scale(vf, poly_u)
                raise NotImplementedError((n, P, r, ps))

            # Log-clustered breakpoints in v adapting to m_ir2 for IR smoothness!
            brks = _ir_breaks(self.m_ir2, self.m2)
            fin = _dual_quad_1d(inner_v, breaks=brks, N=self.N_gl)
            res = (ZERO_D, fin)
            self.cache[key] = res
            return res

        raise NotImplementedError(f"n={n}")

    def eval_term(self, denoms, r):
        pf = _partial_fraction(denoms, self.m2, self.m_ir2)
        p_tot = ZERO_D
        f_tot = ZERO_D
        masses = (self.m2, self.m_ir2)
        for ds, coef in pf:
            if len(ds) == 4:
                dmap = {q: (mi, pw) for q, mi, pw in ds}
                qs = set(dmap.keys())
                # Find base q0 such that {q0, q0+(1,0), q0+(0,1), q0+(1,1)} or {q0, q0+(1,0), q0+(0,-1), q0+(1,-1)} == qs
                done = False
                for sgn_b, sign_k in [(1, 1), (-1, -1)]:
                    for cand in qs:
                        a, b = cand
                        if {(a, b), (a + 1, b), (a, b + sgn_b), (a + 1, b + sgn_b)} == qs:
                            m0 = masses[dmap[(a, b)][0]]
                            m1 = masses[dmap[(a + 1, b)][0]]
                            m2 = masses[dmap[(a + 1, b + sgn_b)][0]]
                            m3 = masses[dmap[(a, b + sgn_b)][0]]
                            dB = d_add(d_scale(2 * sign_k, self.k1k2_d), (-(m0 + m2 - m1 - m3), mp.mpc(0)))
                            inv_dB = d_scale(coef, d_inv(dB))
                            for sg, drop in [(1, (a, b)), (1, (a + 1, b + sgn_b)), (-1, (a + 1, b)), (-1, (a, b + sgn_b))]:
                                nds = _canon_denoms([(q, mi, pw - (1 if q == drop else 0)) for q, mi, pw in ds])
                                pv, fv = self.eval_term(nds, r)
                                p_tot = d_add(p_tot, d_mul(d_scale(sg, inv_dB), pv))
                                f_tot = d_add(f_tot, d_mul(d_scale(sg, inv_dB), fv))
                            done = True
                            break
                    if done:
                        break
                if not done:
                    raise ValueError(f"Unrecognized 4-shift box: {ds}")
            else:
                pv, fv = self._eval_scalar_red(ds, r)
                p_tot = d_add(p_tot, d_scale(coef, pv))
                f_tot = d_add(f_tot, d_scale(coef, fv))
        return p_tot, f_tot


def prop_mu_series(a, b, q):
    """Exact mu-series (deg 0, 1, 2) of D^{ab}(l + q), where q = (qa, qb),
    as lists of (coeff, w_pow, l0_pow, denoms).
    """
    qa, qb = q
    sh = qa + qb
    if a == 0 and b == 0:
        return [
            [(1j, 0, 0, ((q, 0, 1),))],
            [],
            [
                (2j, 0, 0, ((q, 0, 2),)),
                (4j, 0, 2, ((q, 0, 2), (q, 1, 1))),
                (8j * sh, 1, 1, ((q, 0, 2), (q, 1, 1))),
                (4j * sh**2, 2, 0, ((q, 0, 2), (q, 1, 1))),
            ],
        ]
    if a == 1 and b == 1:
        return [
            [(1j, 0, 0, ((q, 1, 1),))],
            [],
            [
                (4j, 0, 2, ((q, 0, 1), (q, 1, 2))),
                (8j * sh, 1, 1, ((q, 0, 1), (q, 1, 2))),
                (4j * sh**2, 2, 0, ((q, 0, 1), (q, 1, 2))),
            ],
        ]
    sgn = -2 if (a == 0 and b == 1) else 2
    return [
        [],
        [
            (sgn, 0, 1, ((q, 0, 1), (q, 1, 1))),
            (sgn * sh, 1, 0, ((q, 0, 1), (q, 1, 1))),
        ],
        [],
    ]


def mul_series(L1, L2):
    """Multiply two mu-series and merge identical (w_pow, l0_pow, canon_denoms) to shrink term counts."""
    out = [{}, {}, {}]
    for d1 in range(3):
        for d2 in range(3 - d1):
            tgt = out[d1 + d2]
            for c1, w1, l1, ds1 in L1[d1]:
                for c2, w2, l2, ds2 in L2[d2]:
                    key = (w1 + w2, l1 + l2, _canon_denoms(ds1 + ds2))
                    tgt[key] = tgt.get(key, mp.mpc(0)) + c1 * c2
    return [[(c, wp, lp, ds) for (wp, lp, ds), c in d.items() if abs(c) > 0] for d in out]


def eval_mu_loop(eng, L):
    """Returns (pole_0, fin_0, pole_1, fin_1, pole_2, fin_2) where k indexes mu^k (NOT mu^{2k})!
    Actually returns dict of dual numbers (deg_0, deg_1, deg_2):
      pole_res = (deg0_dual, deg1_mp, deg2_mp) — remember deg0_dual already includes the O(mu^2) k1^2 shift!
    """
    p_d0 = ZERO_D
    f_d0 = ZERO_D
    for c, wp, lp, ds in L[0]:
        pv, fv = eng.eval_term(ds, lp)
        fac = c * (eng.w**wp)
        p_d0 = d_add(p_d0, d_scale(fac, pv))
        f_d0 = d_add(f_d0, d_scale(fac, fv))
    p_1 = mp.mpc(0)
    f_1 = mp.mpc(0)
    for c, wp, lp, ds in L[1]:
        pv, fv = eng.eval_term(ds, lp)
        fac = c * (eng.w**wp)
        p_1 += fac * pv[0]
        f_1 += fac * fv[0]
    p_2 = p_d0[1]
    f_2 = f_d0[1]
    for c, wp, lp, ds in L[2]:
        pv, fv = eng.eval_term(ds, lp)
        fac = c * (eng.w**wp)
        p_2 += fac * pv[0]
        f_2 += fac * fv[0]
    # Return ([p0, p1, p2], [f0, f1, f2]) as coefficients of (mu^0, mu^1, mu^2)!
    return ([p_d0[0], p_1, p_2], [f_d0[0], f_1, f_2])


# ---------------- Exact truncated mu-series algebra (length 3: c0 + c1 mu + c2 mu^2) ----------------
def ms_add(a, b, s=1):
    return [a[i] + s * b[i] for i in range(3)]


def ms_mul(a, b):
    return [
        a[0] * b[0],
        a[0] * b[1] + a[1] * b[0],
        a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
    ]


def ms_inv(a):
    i0 = 1 / a[0]
    i1 = -a[1] * i0**2
    i2 = -(a[2] * i0 + a[1] * i1) * i0
    return [i0, i1, i2]


def ms_scale(c, a):
    return [c * a[i] for i in range(3)]


def ms_pf_add(a, b, s=1):
    return (ms_add(a[0], b[0], s), ms_add(a[1], b[1], s))


def ms_pf_mul_scalar(c_ms, a_pf):
    return (ms_mul(c_ms, a_pf[0]), ms_mul(c_ms, a_pf[1]))


def ms_pf_zero():
    return ([mp.mpc(0)] * 3, [mp.mpc(0)] * 3)


def compute_oneloop_mu2(s_val, lam=mp.mpf("0.1"), M=mp.mpf("1.0"), muR2=mp.mpf("2.0"), m_ir2=mp.mpf("1e-7"), N_gl=48):
    """Compute FULL 1-loop forward 2->2 phonon amplitude M(s, t=0) expanded as (c0, c1, c2) in mu!
    Returns tree, 1-loop pole, 1-loop MS-bar finite part, UV residuals, Goldstone checks, and Ward check.
    """
    eng = DualIntegralEngine(s_val, M=M, muR2=muR2, m_ir2=m_ir2, N_gl=N_gl)
    m2 = eng.m2
    s = eng.s
    w = eng.w
    v0 = M / mp.sqrt(lam)
    # v(mu) = v0 * (1 + mu^2 / (2 M^2))
    v_ms = [v0, mp.mpc(0), v0 / (2 * M**2)]

    def g3_ms(a, b, c):
        t = sorted((a, b, c))
        if t == [0, 0, 0]:
            return ms_scale(6 * lam, v_ms)
        if t == [0, 1, 1]:
            return ms_scale(2 * lam, v_ms)
        return [mp.mpc(0)] * 3

    def g3_0(a, b, c):
        t = sorted((a, b, c))
        if t == [0, 0, 0]:
            return 6 * lam * v0
        if t == [0, 1, 1]:
            return 2 * lam * v0
        return mp.mpc(0)

    def l4(a, b, c, d):
        t = sorted((a, b, c, d))
        if t in ([0, 0, 0, 0], [1, 1, 1, 1]):
            return 6 * lam
        if t == [0, 0, 1, 1]:
            return 2 * lam
        return mp.mpc(0)

    # Helper: loop factor i/(16 pi^2)
    lf = 1j / (16 * mp.pi**2)

    # 1. Exact 1-loop tadpole T_0: i T_0 = (1/2) sum_{b,c} (-i g_{0bc}) int D^{cb}(l)
    # => T_0 = -(1/2) sum_{b,c} g_{0bc} * (i/(16 pi^2)) * I[D^{cb}(l)]
    T0 = ms_pf_zero()
    for b in range(2):
        for c in range(2):
            g_b = g3_ms(0, b, c)
            if any(abs(x) > 0 for x in g_b):
                pl, fl = eval_mu_loop(eng, prop_mu_series(c, b, (0, 0)))
                # i T_0 = (1/2)(-i g) * (i/(16 pi^2)) * I => T_0 = -(1/(32 pi^2)) g * I
                # Check: D^{00} = i d_0 => I = i A0 => -i A0 / (32 pi^2)?
                # Wait: T_0 = +(1/(32 pi^2)) g A0! Because i T_0 = (1/2)(-i g)(i/(16 pi^2))(i A0) = +i g A0/(32 pi^2)!
                # So T_0 = -i/(32 pi^2) * g * I!
                coef = ms_scale(-1j / (32 * mp.pi**2), g_b)
                T0 = ms_pf_add(T0, ms_pf_mul_scalar(coef, (pl, fl)))
    # dv cancels tadpole: (-m_mu^2) dv + T0 = 0 => dv = T0 / (2(M^2+mu^2))!
    m2_inv_ms = ms_inv([m2, mp.mpc(0), mp.mpc(2)])
    dv = ms_pf_mul_scalar(m2_inv_ms, T0)

    # 2. Exact 1PI 2-pt Sigma_{ab}(q) [K_full = K_tree - Sigma, where i M_{ab} = -i Sigma_{ab}]
    def Sigma_bare(a, b, q):
        res = ms_pf_zero()
        # Tadpole: (1/2)(-i l4_{abcd}) * (i/(16 pi^2)) I[D^{dc}] = (1/(32 pi^2)) l4 I = -i Sigma
        # => Sigma = (i/(32 pi^2)) l4 I! Check: I = i A0 => Sigma = -l4 A0/(32 pi^2)! EXACT!
        for c in range(2):
            for d in range(2):
                lv = l4(a, b, c, d)
                if lv != 0:
                    pl, fl = eval_mu_loop(eng, prop_mu_series(d, c, (0, 0)))
                    res = ms_pf_add(res, ms_pf_mul_scalar([1j * lv / (32 * mp.pi**2), 0, 0], (pl, fl)))
        # Bubble: (1/2)(-i g_{acd})(-i g_{bef}) * (i/(16 pi^2)) I[D^{ce}(l) D^{df}(l+q)] = -i Sigma
        # (-i)^2 * i = -i => Sigma = +(1/(32 pi^2)) g_L g_R I!
        # Check: D00 D00 = i^2 B0 = -B0 => Sigma = -g^2 B0/(32 pi^2)! EXACT!
        for c in range(2):
            for d in range(2):
                for e in range(2):
                    for f in range(2):
                        gL = g3_ms(a, c, d)
                        gR = g3_ms(b, e, f)
                        if any(abs(x) > 0 for x in gL) and any(abs(x) > 0 for x in gR):
                            # Line 1 flows b->a with l: D^{ce}(l); line 2 flows a->b with l+q (i.e. b->a with -l-q): D^{df}(-l-q) = D^{fd}(l+q)!
                            L = mul_series(prop_mu_series(c, e, (0, 0)), prop_mu_series(f, d, q))
                            pl, fl = eval_mu_loop(eng, L)
                            coef = ms_scale(1 / (32 * mp.pi**2), ms_mul(gL, gR))
                            res = ms_pf_add(res, ms_pf_mul_scalar(coef, (pl, fl)))
        # VEV-shift tadpole insertion: +g3(a,b,0) * dv
        res = ms_pf_add(res, ms_pf_mul_scalar(g3_ms(a, b, 0), dv))
        return res

    # Verify Goldstone theorem at q = (0, 0): Sigma_{11}(0) = 0 and Sigma_{01}(0) = 0!
    sig11_0 = Sigma_bare(1, 1, (0, 0))
    sig01_0 = Sigma_bare(0, 1, (0, 0))

    # 3. Exact 1PI 3-pt Gamma3_{abc}(p1, p2, p3) with p1+p2+p3=0 [iM = -i Gamma3, tree = +g3]
    def Gamma3_bare(a, b, c, p1, p2, p3):
        res = ms_pf_zero()
        # 3 bubbles: (1/2)(-i l4)(-i g) (i/(16 pi^2)) I[D D] = -i dG3 => dG3 = +(1/(32 pi^2)) l4 g I!
        # Check: D D = i^2 B0 = -B0 => dG3 = -l4 g B0/(32 pi^2)! EXACT!
        for (x, y, z, pq) in [(a, b, c, p3), (b, c, a, p1), (c, a, b, p2)]:
            for d in range(2):
                for e in range(2):
                    lv = l4(x, y, d, e)
                    if lv == 0:
                        continue
                    for f in range(2):
                        for h in range(2):
                            gv = g3_ms(z, f, h)
                            if any(abs(vv) > 0 for vv in gv):
                                L = mul_series(prop_mu_series(d, f, (0, 0)), prop_mu_series(h, e, pq))
                                pl, fl = eval_mu_loop(eng, L)
                                coef = ms_scale(lv / (32 * mp.pi**2), gv)
                                res = ms_pf_add(res, ms_pf_mul_scalar(coef, (pl, fl)))
        # Triangle: (-i g)^3 (i/(16 pi^2)) I[D_1(l) D_2(l+p1) D_3(l-p3)] = -i dG3
        # (-i)^3 * i = +1 => dG3 = +(i/(16 pi^2)) g g g I!
        # Check: D^3 = i^3 C0 = -i C0 => dG3 = +i(-i) C0/(16 pi^2)? Wait: (-i)^3 = +i, * i = -1 => -dG3 = -i => dG3 = -i/(16 pi^2) g^3 I!
        # Check: I = -i C0 => dG3 = -i(-i) C0 = -C0/(16 pi^2)! EXACT!
        mp3 = (-p3[0], -p3[1])
        for (f1, f2, d1, d2, e1, e2) in itertools.product(range(2), repeat=6):
            ga = g3_ms(a, f2, d1)
            gb = g3_ms(b, d2, e1)
            gc = g3_ms(c, e2, f1)
            if all(any(abs(x) > 0 for x in gg) for gg in (ga, gb, gc)):
                # Cyclic momentum routing: f (f1@c -> f2@a) carries l; d (d1@a -> d2@b) carries l+p1; e (e1@b -> e2@c) carries l-p3!
                # Since D^{vu}(p) has momentum p flowing u->v: D^{f2,f1}(l) D^{d2,d1}(l+p1) D^{e2,e1}(l-p3)!
                L = mul_series(mul_series(prop_mu_series(f2, f1, (0, 0)), prop_mu_series(d2, d1, p1)), prop_mu_series(e2, e1, mp3))
                pl, fl = eval_mu_loop(eng, L)
                coef = ms_scale(-1j / (16 * mp.pi**2), ms_mul(ms_mul(ga, gb), gc))
                res = ms_pf_add(res, ms_pf_mul_scalar(coef, (pl, fl)))
        # VEV-shift tadpole insertion: +l4(a,b,c,0) * dv
        res = ms_pf_add(res, ms_pf_mul_scalar([l4(a, b, c, 0), 0, 0], dv))
        return res

    # 4. Exact 1PI 4-pt Gamma4_{a0,a1,a2,a3}(k1, k2, -k1, -k2) [iM = -i Gamma4, tree = +l4]
    ext_p = [(1, 0), (0, 1), (-1, 0), (0, -1)]

    def Gamma4_bare(ext_a):
        res = ms_pf_zero()
        # 3 bubbles: pairs (0,1)|(2,3), (0,2)|(1,3), (0,3)|(1,2)
        for (i, j, k, l) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
            pq = (ext_p[i][0] + ext_p[j][0], ext_p[i][1] + ext_p[j][1])
            for d1, d2, e1, e2 in itertools.product(range(2), repeat=4):
                lL = l4(ext_a[i], ext_a[j], d1, e1)
                lR = l4(ext_a[k], ext_a[l], d2, e2)
                if lL != 0 and lR != 0:
                    # Line 1 (d1@ij -> d2@kl) carries l: D^{d2,d1}(0); line 2 (e1@ij -> e2@kl) carries -l-pq: D^{e2,e1}(-l-pq)=D^{e1,e2}(l+pq)!
                    # (Wait: in vertex ordering, lL has d1,e1 and lR has d2,e2; line 1 flows d2->d1 with l, line 2 flows e1->e2 with l+pq!)
                    L = mul_series(prop_mu_series(d1, d2, (0, 0)), prop_mu_series(e2, e1, pq))
                    pl, fl = eval_mu_loop(eng, L)
                    res = ms_pf_add(res, ms_pf_mul_scalar([lL * lR / (32 * mp.pi**2), 0, 0], (pl, fl)))
        # 6 triangles: choose pair (i,j) on l4 vertex, remaining (k, l) on g3 vertices
        for (i, j, k, l) in [
            (0, 1, 2, 3), (2, 3, 0, 1),
            (0, 2, 1, 3), (1, 3, 0, 2),
            (0, 3, 1, 2), (1, 2, 0, 3),
        ]:
            # Routing: d leaves l4 to k (mom l), f goes k -> l (mom l+p_k), e goes l -> l4 (mom l+p_k+p_l = l-p_ij)
            pk = ext_p[k]
            mpij = (-(ext_p[i][0] + ext_p[j][0]), -(ext_p[i][1] + ext_p[j][1]))
            for d1, d2, f1, f2, e1, e2 in itertools.product(range(2), repeat=6):
                lv = l4(ext_a[i], ext_a[j], d1, e2)
                if lv == 0:
                    continue
                gk = g3_ms(ext_a[k], d2, f1)
                gl = g3_ms(ext_a[l], f2, e1)
                if any(abs(x) > 0 for x in gk) and any(abs(x) > 0 for x in gl):
                    L = mul_series(mul_series(prop_mu_series(d2, d1, (0, 0)), prop_mu_series(f2, f1, pk)), prop_mu_series(e2, e1, mpij))
                    pl, fl = eval_mu_loop(eng, L)
                    # Check sign: (-i l4)(-i g)(-i g) (i/(16 pi^2)) I = +1/(16 pi^2) I = -i dG4 => dG4 = +i/(16 pi^2) I?
                    # Wait: (-i)^3 = +i, * (i/(16 pi^2)) = -1/(16 pi^2) I = -i dG4 => dG4 = -i/(16 pi^2) l4 g g I!
                    # Check D^3 = -i C0 => dG4 = -l4 g g C0/(16 pi^2)! Matches 02_oneloop_mu0_full! EXACT!
                    coef = ms_scale(-1j * lv / (16 * mp.pi**2), ms_mul(gk, gl))
                    res = ms_pf_add(res, ms_pf_mul_scalar(coef, (pl, fl)))
        # 3 boxes: (0,1,2,3), (0,1,3,2), (0,2,1,3)
        for (i0, i1, i2, i3) in [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3)]:
            p1 = ext_p[i0]
            p2 = (ext_p[i0][0] + ext_p[i1][0], ext_p[i0][1] + ext_p[i1][1])
            p3 = (-ext_p[i3][0], -ext_p[i3][1])
            for (m0a, m0b, m1a, m1b, m2a, m2b, m3a, m3b) in itertools.product(range(2), repeat=8):
                g0 = g3_ms(ext_a[i0], m3b, m0a)
                if not any(abs(x) > 0 for x in g0):
                    continue
                g1 = g3_ms(ext_a[i1], m0b, m1a)
                if not any(abs(x) > 0 for x in g1):
                    continue
                g2 = g3_ms(ext_a[i2], m1b, m2a)
                if not any(abs(x) > 0 for x in g2):
                    continue
                g3v = g3_ms(ext_a[i3], m2b, m3a)
                if not any(abs(x) > 0 for x in g3v):
                    continue
                L = mul_series(
                    mul_series(prop_mu_series(m0b, m0a, (0, 0)), prop_mu_series(m1b, m1a, p1)),
                    mul_series(prop_mu_series(m2b, m2a, p2), prop_mu_series(m3b, m3a, p3)),
                )
                pl, fl = eval_mu_loop(eng, L)
                # (-i g)^4 (i/(16 pi^2)) I = +i/(16 pi^2) g^4 I = -i dG4 => dG4 = -1/(16 pi^2) g^4 I!
                # Check D^4 = +D0 => dG4 = -g^4 D0/(16 pi^2)! EXACT!
                coef = ms_scale(-1 / (16 * mp.pi**2), ms_mul(ms_mul(g0, g1), ms_mul(g2, g3v)))
                res = ms_pf_add(res, ms_pf_mul_scalar(coef, (pl, fl)))
        return res

    # Exact tree propagator matrix D_0(p2, p0) as mu-series (using -i D = K^{-1})!
    def K_tree_ms(p2_ms, p0_ms):
        # [[p2 - m2 - 2 mu^2, -2i mu p0], [2i mu p0, p2]]
        K00 = ms_add(p2_ms, [-m2, mp.mpc(0), mp.mpc(-2)])
        K01 = ms_mul([mp.mpc(0), -2j, mp.mpc(0)], p0_ms)
        K10 = ms_scale(-1, K01)
        K11 = p2_ms
        return [[K00, K01], [K10, K11]]

    def K_inv_ms(K):
        det = ms_add(ms_mul(K[0][0], K[1][1]), ms_mul(K[0][1], K[1][0]), -1)
        idet = ms_inv(det)
        return [
            [ms_mul(K[1][1], idet), ms_mul(ms_scale(-1, K[0][1]), idet)],
            [ms_mul(ms_scale(-1, K[1][0]), idet), ms_mul(K[0][0], idet)],
        ]

    # External channel momenta (p2_ms, p0_ms):
    # Q = (1,1): p2 = s, p0 = 2*w
    # P = (1,-1): p2 = -s - 2*mu^2*s/m2, p0 = 0
    # T = (0,0): p2 = 0, p0 = 0 (note: Goldstone decoupling means K_{11}^{-1} never hits! Use sigma-only at T!)
    chans = [
        ("s", (0, 1, 2, 3), (1, 1), [s, mp.mpc(0), mp.mpc(0)], [2 * w, mp.mpc(0), mp.mpc(0)]),
        ("u", (0, 3, 1, 2), (1, -1), [-s, mp.mpc(0), -4 * s / m2], [mp.mpc(0)] * 3),
        ("t", (0, 2, 1, 3), (0, 0), [mp.mpc(0)] * 3, [mp.mpc(0)] * 3),
    ]

    # Compute full amputated 4-pt G_amp_{a0,a1,a2,a3} (with iM = -i G_amp => M = -G_amp)
    # Needed external combinations for O(mu^2) LSZ contraction:
    # Since Z_0 = O(mu), Z_1 = i + O(mu^2), Zbar_0 = O(mu), Zbar_1 = -i + O(mu^2):
    #   (1,1,1,1): needed to O(mu^2)
    #   (0,1,1,1), (1,0,1,1), (1,1,0,1), (1,1,1,0): needed to O(mu^1)
    #   (0,0,1,1), (1,1,0,0), (0,1,0,1), (0,1,1,0), (1,0,0,1), (1,0,1,0): needed to O(mu^0)
    # Precompute channel 1PI 3-pt and 2-pt functions!
    Sig_ch = {}
    G3_ch = {}
    Kinv_ch = {}
    for cname, (i, j, k, l), pq, p2_ms, p0_ms in chans:
        Sig_ch[cname] = [[Sigma_bare(a, b, pq) for b in range(2)] for a in range(2)]
        if cname == "t":
            # At t=0, only sigma (0) exchanges: -1/(m2 + 2 mu^2) = -1/m2 + 2 mu^2 / m2^2!
            Kinv_ch[cname] = [[[-1 / m2, mp.mpc(0), +2 / m2**2], [mp.mpc(0)] * 3], [[mp.mpc(0)] * 3, [mp.mpc(0)] * 3]]
        else:
            Kinv_ch[cname] = K_inv_ms(K_tree_ms(p2_ms, p0_ms))
        mpq = (-pq[0], -pq[1])
        G3_ch[(cname, "L")] = {}
        G3_ch[(cname, "R")] = {}
        for ea in range(2):
            for eb in range(2):
                for e in range(2):
                    # Cache symmetry (only compute if needed: tree + 1-loop)
                    pass

    def get_G3(cname, side, a, b, e):
        key = (a, b, e)
        if key not in G3_ch[(cname, side)]:
            _, (i, j, k, l), pq, _, _ = [c for c in chans if c[0] == cname][0]
            if side == "L":
                G3_ch[(cname, side)][key] = Gamma3_bare(a, b, e, ext_p[i], ext_p[j], (-pq[0], -pq[1]))
            else:
                G3_ch[(cname, side)][key] = Gamma3_bare(e, a, b, pq, ext_p[k], ext_p[l])
        return G3_ch[(cname, side)][key]

    def amputated_G(ext_a):
        # Tree + 1-loop (pole, fin) where M = -Z1 Z2 Zbar3 Zbar4 * G_amp
        G_tree = [l4(*ext_a), mp.mpc(0), mp.mpc(0)]
        G_1 = Gamma4_bare(ext_a)
        for cname, (i, j, k, l), pq, _, _ in chans:
            Ki = Kinv_ch[cname]
            Sig = Sig_ch[cname]
            # Tree exchange: g_L^e * Kinv_{ee'} * g_R^{e'}
            for e in range(2):
                gL = g3_ms(ext_a[i], ext_a[j], e)
                if not any(abs(x) > 0 for x in gL):
                    continue
                for ep in range(2):
                    gR = g3_ms(ep, ext_a[k], ext_a[l])
                    if not any(abs(x) > 0 for x in gR):
                        continue
                    G_tree = ms_add(G_tree, ms_mul(ms_mul(gL, Ki[ep][e]), gR))
            # 1-loop vertex corrections: dG3_L * Kinv * g_R + g_L * Kinv * dG3_R
            for e in range(2):
                for ep in range(2):
                    kij = Ki[ep][e]
                    if not any(abs(x) > 0 for x in kij):
                        continue
                    gR = g3_ms(ep, ext_a[k], ext_a[l])
                    if any(abs(x) > 0 for x in gR):
                        dGL = get_G3(cname, "L", ext_a[i], ext_a[j], e)
                        G_1 = ms_pf_add(G_1, ms_pf_mul_scalar(ms_mul(kij, gR), dGL))
                    gL = g3_ms(ext_a[i], ext_a[j], e)
                    if any(abs(x) > 0 for x in gL):
                        dGR = get_G3(cname, "R", ext_a[k], ext_a[l], ep)
                        G_1 = ms_pf_add(G_1, ms_pf_mul_scalar(ms_mul(gL, kij), dGR))
            # 1-loop self-energy insertion: g_L * (Kinv * Sig * Kinv) * g_R!
            # Check sign: D_full = i(K - Sig)^{-1} = i(K^{-1} + K^{-1} Sig K^{-1} + ...) => +Kinv * Sig * Kinv!
            for e in range(2):
                gL = g3_ms(ext_a[i], ext_a[j], e)
                if not any(abs(x) > 0 for x in gL):
                    continue
                for ep in range(2):
                    gR = g3_ms(ep, ext_a[k], ext_a[l])
                    if not any(abs(x) > 0 for x in gR):
                        continue
                    for a in range(2):
                        if not any(abs(x) > 0 for x in Ki[a][e]):
                            continue
                        for b in range(2):
                            if not any(abs(x) > 0 for x in Ki[ep][b]):
                                continue
                            fac = ms_mul(ms_mul(gL, Ki[a][e]), ms_mul(Ki[ep][b], gR))
                            G_1 = ms_pf_add(G_1, ms_pf_mul_scalar(fac, Sig[a][b]))
        return G_tree, G_1

    # 5. Compute exact 1-loop dressed external Z^a_-(k1) through O(mu^2)!
    # Note: K_full(p2, p0) = K_tree(p2, p0) - Sigma(p2, p0)
    # Expand around tree on-shell (p2 = k1^2(mu), p0 = w):
    # First, compute Sigma_{ab}(k1) using our exact engine at q = (1, 0)!
    sig_ext = [[Sigma_bare(a, b, (1, 0)) for b in range(2)] for a in range(2)]
    # Also need d(K_full)/dw^2 at fixed k^2 = w^2 - k1^2!
    # At fixed k^2, shifting w^2 -> w^2 + eps shifts p2 = k1^2 + eps and p0 = w + eps/(2w).
    # Compute d(Sigma_{11})/dp2 at mu=0 (and O(mu^2)?) cleanly using tiny step on q=(1,0) via helper:
    def Sigma_11_deriv_at_k1():
        # Need dSigma/dw^2|_k1 at O(mu^0) and O(mu^2) for Z_1, and dSigma/dw^2|_{10,01} at O(mu^1) for Z_0!
        # Compute directly via finite diff on a shifted external momentum p2 = k1^2 + eps, p0 = w + eps/(2w)!
        # WAIT: we can do that cleanly by building a tiny 2-pt shifted evaluator!
        def sig_at_p(p2_d, p0_d, a, b, eps_fd=mp.mpf("1e-7")):
            # Compute Sigma_{ab}(p) directly via 1D B0 with dual z = mu^2!
            # Only bubble diagrams depend on p!
            # For fixed (p2, p0) as dual numbers in z:
            def eval_sig(p2_v, p0_v):
                # p2_v, p0_v are dual numbers (c0, c1) in mu^2 (with optional mu^1 for off-diag)!
                # Tadpole is p-independent! Reuse T_0, dv, and tadpole loop from Sigma_bare(a,b,(1,0))!
                res_p = ZERO_D
                res_f = ZERO_D
                for c in range(2):
                    for d in range(2):
                        for e in range(2):
                            for f in range(2):
                                gL = g3_ms(a, c, d)
                                gR = g3_ms(b, e, f)
                                if not (any(abs(x) > 0 for x in gL) and any(abs(x) > 0 for x in gR)):
                                    continue
                                # Exact 1-loop bubble I[l0^r; (0,m1), (p,m2)] via dual-number 1D integral!
                                L = mul_series(prop_mu_series(c, e, (0, 0)), prop_mu_series(f, d, (1, 0)))
                                # Actually simpler: evaluate at (p2_v, p0_v) directly using small 1D helper!
                return None
            return None
        return None

    # Clean, EXACT 2-pt Sigma_{ab}(p2, p0) evaluator at arbitrary complex (p2, p0) as mu-series (deg 0,1,2)!
    def eval_Sigma_arbitrary(a, b, p2_ms, p0_ms):
        """Exact 1-loop Sigma_{ab}(p) at arbitrary (p2, p0) (both given as length-3 mu-series!)."""
        res = ms_pf_zero()
        # Tadpole + dv (p-independent)
        for c in range(2):
            for d in range(2):
                lv = l4(a, b, c, d)
                if lv != 0:
                    pl, fl = eval_mu_loop(eng, prop_mu_series(d, c, (0, 0)))
                    res = ms_pf_add(res, ms_pf_mul_scalar([1j * lv / (32 * mp.pi**2), 0, 0], (pl, fl)))
        res = ms_pf_add(res, ms_pf_mul_scalar(g3_ms(a, b, 0), dv))
        # Bubble: (1/(32 pi^2)) sum gL gR I[D(l) D(l+p)]
        masses = (m2, m_ir2)
        p2_d = (p2_ms[0], p2_ms[2])
        p0_0 = p0_ms[0]
        def eval_bub(ds, r):
            pf = _partial_fraction(ds, m2, m_ir2)
            pt_d = ZERO_D
            ft_d = ZERO_D
            for ds_i, coef in pf:
                if len(ds_i) == 1:
                    q, mi, pw = ds_i[0]
                    m = masses[mi]
                    sh = -p0_0 if q == (1, 0) else mp.mpc(0)
                    # Shift l -> l - p if q == (1,0)
                    def one_pt(rr):
                        if rr == 1: return ZERO_D, ZERO_D
                        if rr == 0:
                            if pw == 1: return (m, 0), (m * (1 - mp.log(m / muR2)), 0)
                            if pw == 2: return (mp.mpc(1), 0), (-mp.log(m / muR2), 0)
                            if pw == 3: return ZERO_D, (-1 / (2 * m), 0)
                        if pw == 2: return (m / 2, 0), (m / 2 * (1 - mp.log(m / muR2)), 0)
                        if pw == 3: return (mp.mpc("0.25"), 0), (-mp.log(m / muR2) / 4, 0)
                        raise NotImplementedError((pw, rr))
                    if r == 0: pv, fv = one_pt(0)
                    elif r == 1: pv, fv = d_scale(sh, one_pt(0)[0]), d_scale(sh, one_pt(0)[1])
                    else:
                        p0v, f0v = one_pt(0); p2v, f2v = one_pt(2)
                        pv, fv = d_add(d_scale(sh**2, p0v), p2v), d_add(d_scale(sh**2, f0v), f2v)
                    pt_d = d_add(pt_d, d_scale(coef, pv))
                    ft_d = d_add(ft_d, d_scale(coef, fv))
                else:
                    # len == 2: shifts (0,0) and (1,0)
                    (q0, mi0, pw0), (q1, mi1, pw1) = ds_i
                    if q0 != (0, 0):
                        (q0, mi0, pw0), (q1, mi1, pw1) = (q1, mi1, pw1), (q0, mi0, pw0)
                    ms0, ms1 = masses[mi0], masses[mi1]
                    P = pw0 + pw1
                    pref = 1 / (mp.gamma(pw0) * mp.gamma(pw1))
                    def kp(x):
                        wf = pref * (1 - x) ** (pw0 - 1) * x ** (pw1 - 1)
                        D = d_add(((1 - x) * ms0 + x * ms1, mp.mpc(0)), d_scale(-x * (1 - x), p2_d))
                        Qx0 = x * p0_0
                        if r == 0: return (wf, 0) if P == 2 else ZERO_D
                        if r == 1: return (-wf * Qx0, 0) if P == 2 else ZERO_D
                        if P == 2: return d_scale(wf, d_add(d_scale(mp.mpf("0.5"), D), (Qx0**2, 0)))
                        if P == 3: return (wf / 2, 0)
                        return ZERO_D
                    def kf(x):
                        wf = pref * (1 - x) ** (pw0 - 1) * x ** (pw1 - 1)
                        D = d_add(((1 - x) * ms0 + x * ms1, mp.mpc(0)), d_scale(-x * (1 - x), p2_d))
                        lnD = d_add(d_log(D), (-mp.log(muR2), 0))
                        Qx0 = x * p0_0
                        if P == 2:
                            if r == 0: return d_scale(-wf, lnD)
                            if r == 1: return d_scale(wf * Qx0, lnD)
                            return d_scale(wf, d_add(d_mul(d_scale(mp.mpf("0.5"), D), d_add((1, 0), lnD, -1)), d_scale(-Qx0**2, lnD)))
                        invD = d_inv(D)
                        if P == 3:
                            if r == 0: return d_scale(-wf, invD)
                            if r == 1: return d_scale(wf * Qx0, invD)
                            return d_scale(wf, d_add(d_scale(-mp.mpf("0.5"), lnD), d_scale(-Qx0**2, invD)))
                        invD2 = d_mul(invD, invD)
                        if P == 4:
                            if r == 0: return d_scale(wf, invD2)
                            if r == 1: return d_scale(-wf * Qx0, invD2)
                            return d_scale(wf, d_add(d_scale(-mp.mpf("0.5"), invD), d_scale(Qx0**2, invD2)))
                        invD3 = d_mul(invD2, invD)
                        if P == 5:
                            if r == 0: return d_scale(-2 * wf, invD3)
                            if r == 1: return d_scale(2 * wf * Qx0, invD3)
                            return d_scale(wf, d_add(d_scale(mp.mpf("0.5"), invD2), d_scale(-2 * Qx0**2, invD3)))
                        raise NotImplementedError((P, r))
                    pv = _dual_quad_1d(kp, breaks=(0, mp.mpf("0.5"), 1), N=16) if P <= 3 else ZERO_D
                    fv = _dual_quad_1d(kf, breaks=_ir_breaks(m_ir2, m2), N=24)
                    pt_d = d_add(pt_d, d_scale(coef, pv))
                    ft_d = d_add(ft_d, d_scale(coef, fv))
            return pt_d, ft_d

        for c in range(2):
            for d in range(2):
                for e in range(2):
                    for f in range(2):
                        gL = g3_ms(a, c, d)
                        gR = g3_ms(b, e, f)
                        if not (any(abs(x) > 0 for x in gL) and any(abs(x) > 0 for x in gR)):
                            continue
                        L = mul_series(prop_mu_series(c, e, (0, 0)), prop_mu_series(f, d, (1, 0)))
                        p_d0, f_d0 = ZERO_D, ZERO_D
                        for cc, wp, lp, ds in L[0]:
                            pv, fv = eval_bub(ds, lp)
                            fac = cc * (p0_0**wp)
                            p_d0 = d_add(p_d0, d_scale(fac, pv)); f_d0 = d_add(f_d0, d_scale(fac, fv))
                        p_1, f_1 = mp.mpc(0), mp.mpc(0)
                        for cc, wp, lp, ds in L[1]:
                            pv, fv = eval_bub(ds, lp)
                            fac = cc * (p0_0**wp)
                            p_1 += fac * pv[0]; f_1 += fac * fv[0]
                        p_2, f_2 = p_d0[1], f_d0[1]
                        for cc, wp, lp, ds in L[2]:
                            pv, fv = eval_bub(ds, lp)
                            fac = cc * (p0_0**wp)
                            p_2 += fac * pv[0]; f_2 += fac * fv[0]
                        coef = ms_scale(1 / (32 * mp.pi**2), ms_mul(gL, gR))
                        res = ms_pf_add(res, ms_pf_mul_scalar(coef, ([p_d0[0], p_1, p_2], [f_d0[0], f_1, f_2])))
        return res

    # Exact U(1) background-gauge Ward identity check at k -> 0:
    # d/dw K_full_{01}(p2=0, w=0) = -2i mu * (d/dp2 K_full_{11}(p2=0, w=0))
    # => d(Sigma_{01})/dw|_{(0,0)} = -2i mu * d(Sigma_{11})/dp2|_{(0,0)}!
    hp = mp.mpf("1e-5")
    sig01_wp = eval_Sigma_arbitrary(0, 1, [mp.mpc(0)] * 3, [hp, mp.mpc(0), mp.mpc(0)])
    sig01_wm = eval_Sigma_arbitrary(0, 1, [mp.mpc(0)] * 3, [-hp, mp.mpc(0), mp.mpc(0)])
    dsig01_dw_mu1 = (sig01_wp[1][1] - sig01_wm[1][1]) / (2 * hp)
    sig11_pp = eval_Sigma_arbitrary(1, 1, [hp, mp.mpc(0), mp.mpc(0)], [mp.mpc(0)] * 3)
    sig11_pm = eval_Sigma_arbitrary(1, 1, [-hp, mp.mpc(0), mp.mpc(0)], [mp.mpc(0)] * 3)
    dsig11_dp2_mu0 = (sig11_pp[1][0] - sig11_pm[1][0]) / (2 * hp)
    ward_u1_diff = abs(dsig01_dw_mu1 - (-2j * dsig11_dp2_mu0))

    # Extract exact tree + 1-loop Z^a_-(k1) through O(mu^2) (keeping 1-loop as eps_L expansion):
    # Note: K_full = K_tree - eps_L * Sigma (with MS-bar counterterms added: d_lam, d_M2!).
    # Wait: first check UV pole of bare amplitude WITH tree-level Z, THEN add counterterms!
    # At fixed k^2 = w^2 - k1^2(mu), let p2_full(w^2) = w^2 - k^2, where k^2 = w^2 + s*mu^2/m2!
    # Compute 1-loop shift of pole position dp2_1loop (from det K_full = 0) and exact residue matrix R = Z * Zbar^T!
    k1sq_ms = [mp.mpc(0), mp.mpc(0), -s / m2]
    w_ms = [w, mp.mpc(0), mp.mpc(0)]
    # Evaluate Sigma and dSigma/dw^2|_k at tree on-shell (k1^2, w)!
    eps_w = mp.mpf("1e-5")
    p2_p = ms_add(k1sq_ms, [eps_w, mp.mpc(0), mp.mpc(0)])
    p2_m = ms_add(k1sq_ms, [-eps_w, mp.mpc(0), mp.mpc(0)])
    p0_p = [w + eps_w / (2 * w), mp.mpc(0), mp.mpc(0)]
    p0_m = [w - eps_w / (2 * w), mp.mpc(0), mp.mpc(0)]
    Sig_p = [[eval_Sigma_arbitrary(a, b, p2_p, p0_p) for b in range(2)] for a in range(2)]
    Sig_m = [[eval_Sigma_arbitrary(a, b, p2_m, p0_m) for b in range(2)] for a in range(2)]
    dSig_dw2 = [[(ms_scale(1 / (2 * eps_w), ms_add(Sig_p[a][b][0], Sig_m[a][b][0], -1)),
                  ms_scale(1 / (2 * eps_w), ms_add(Sig_p[a][b][1], Sig_m[a][b][1], -1)))
                 for b in range(2)] for a in range(2)]
    # Note: Sig_ext[a][b] = [[sig_ext[a][b][0], sig_ext[a][b][1]]]
    # Tree K, dK/dw^2, adj(K), and d(det K)/dw^2 at (k1sq_ms, w):
    Kt = K_tree_ms(k1sq_ms, w_ms)
    dKt = [[ [mp.mpc(1), mp.mpc(0), mp.mpc(0)], [mp.mpc(0), -1j / w, mp.mpc(0)] ],
           [ [mp.mpc(0), 1j / w, mp.mpc(0)], [mp.mpc(1), mp.mpc(0), mp.mpc(0)] ]]

    # For a 2x2 matrix K = Kt - eps_L * Sig, where det Kt = 0 at w_-^2:
    # Let dw2_1 = -det_1 / ddet_0 be the O(eps_L) shift of w_-^2!
    # At shifted pole w^2 = w_-^2 + eps_L * dw2_1:
    #   adj(K) = adj(Kt) + eps_L * [ adj(dKt)*dw2_1 - adj(Sig) ]
    #   d(det K)/dw^2 = ddet_0 + eps_L * [ tr(adj(dKt)*dKt)*dw2_1 - tr(adj(Kt)*dSig + adj(Sig)*dKt) ]
    #   (since tr(adj(dKt)*dKt) = d^2(det Kt)/(dw^2)^2!)
    # And R = adj(K) / (d(det K)/dw^2) = Z Zbar^T!
    def adj2(M2):
        return [[M2[1][1], ms_scale(-1, M2[0][1])], [ms_scale(-1, M2[1][0]), M2[0][0]]]

    def tr2(A, B):
        return ms_add(ms_add(ms_mul(A[0][0], B[0][0]), ms_mul(A[0][1], B[1][0])),
                      ms_add(ms_mul(A[1][0], B[0][1]), ms_mul(A[1][1], B[1][1])))

    def det2(A):
        return ms_add(ms_mul(A[0][0], A[1][1]), ms_mul(A[0][1], A[1][0]), -1)

    adj_Kt = adj2(Kt)
    adj_dKt = adj2(dKt)
    ddet_0 = tr2(adj_Kt, dKt)
    dddet_0 = tr2(adj_dKt, dKt)  # actually 2 * det(dKt) = 2*(1 - mu^2/w^2)!
    # Check ddet_0[0] == -m2!
    R_tree = [[ms_mul(adj_Kt[a][b], ms_inv(ddet_0)) for b in range(2)] for a in range(2)]
    # Normalize Z_tree with Z_1 = i * sqrt(R_11), Zbar_1 = -i * sqrt(R_11)!
    # Actually phase of Z cancels completely in Z Zbar^T and Z_a Z_b Zbar_c Zbar_d!
    # Pick Z_1 positive real: Z_1 = sqrt(R_11), Zbar_1 = sqrt(R_11), Z_0 = R_01 / Z_1, Zbar_0 = R_10 / Z_1!
    def ms_sqrt(a):
        s0 = mp.sqrt(a[0])
        s1 = a[1] / (2 * s0)
        s2 = (a[2] - s1**2) / (2 * s0)
        return [s0, s1, s2]

    Z1_t = ms_sqrt(R_tree[1][1])
    Z0_t = ms_mul(R_tree[0][1], ms_inv(Z1_t))
    Zb0_t = ms_mul(R_tree[1][0], ms_inv(Z1_t))
    Z_t = [Z0_t, Z1_t]
    Zb_t = [Zb0_t, Z1_t]

    # Note: 1-loop shifts of external k1^2 (from dw2_1 = -det_1/ddet_0) ALSO shift M_tree(k1^2, w_-^2)!
    # Compute 1-loop shift for both pole (index 0) and fin (index 1) parts of Sigma!
    # Wait: include MS-bar counterterms dlam, dM2 directly in the 1-loop check:
    dlam_pole = 5 * lam**2 / (8 * mp.pi**2)
    dM2_pole = lam * M**2 / (4 * mp.pi**2)

    # First assemble ALL 1-loop 4-pt components G_amp(ext_a)
    needed_ext = [
        (1, 1, 1, 1),
        (0, 1, 1, 1), (1, 0, 1, 1), (1, 1, 0, 1), (1, 1, 1, 0),
        (0, 0, 1, 1), (1, 1, 0, 0), (0, 1, 0, 1), (0, 1, 1, 0), (1, 0, 0, 1), (1, 0, 1, 0),
    ]
    G_tree_map = {}
    G_1_map = {}
    for ea in needed_ext:
        gt, g1 = amputated_G(ea)
        G_tree_map[ea] = gt
        G_1_map[ea] = g1

    # Helper to contract Z_a Z_b Zbar_c Zbar_d * G (tree)
    def contract_tree(Z, Zb):
        tot = [mp.mpc(0)] * 3
        for ea, gt in G_tree_map.items():
            pref = ms_mul(ms_mul(Z[ea[0]], Z[ea[1]]), ms_mul(Zb[ea[2]], Zb[ea[3]]))
            tot = ms_add(tot, ms_mul(pref, gt), -1)
        return tot

    M_tree = contract_tree(Z_t, Zb_t)

    # Helper to contract 1-loop G_1 (with tree Z)
    def contract_1loop(pf_idx):
        tot = [mp.mpc(0)] * 3
        for ea, g1 in G_1_map.items():
            pref = ms_mul(ms_mul(Z_t[ea[0]], Z_t[ea[1]]), ms_mul(Zb_t[ea[2]], Zb_t[ea[3]]))
            tot = ms_add(tot, ms_mul(pref, g1[pf_idx]), -1)
        return tot

    M1_amp_pole = contract_1loop(0)
    M1_amp_fin = contract_1loop(1)

    # Add 1-loop Z-factor shift (and 1-loop external k1^2 dispersion shift!)
    def ext_Z_and_disp_shift(pf_idx):
        Sig_pf = [[sig_ext[a][b][pf_idx] for b in range(2)] for a in range(2)]
        dSig_pf = [[dSig_dw2[a][b][pf_idx] for b in range(2)] for a in range(2)]
        # det_1 = -tr(adj(Kt) * Sig_pf)
        det_1 = ms_scale(-1, tr2(adj_Kt, Sig_pf))
        dw2_1 = ms_mul(ms_scale(-1, det_1), ms_inv(ddet_0))
        # Shift of adj(K) and ddet
        d_adjK = [[ms_add(ms_mul(adj_dKt[a][b], dw2_1), adj2(Sig_pf)[a][b], -1) for b in range(2)] for a in range(2)]
        d_ddet = ms_add(ms_mul(dddet_0, dw2_1), ms_add(tr2(adj_Kt, dSig_pf), tr2(adj2(Sig_pf), dKt)), -1)
        # dR = (d_adjK - R_tree * d_ddet) / ddet_0
        inv_dd = ms_inv(ddet_0)
        dR = [[ms_mul(ms_add(d_adjK[a][b], ms_mul(R_tree[a][b], d_ddet), -1), inv_dd) for b in range(2)] for a in range(2)]
        # Since Z_1 = sqrt(R_11), dZ_1 = dR_11 / (2 Z_1); dZ_0 = (dR_01 - Z_0 dZ_1) / Z_1; dZb_0 = (dR_10 - Zb_0 dZ_1) / Z_1
        dZ1 = ms_mul(dR[1][1], ms_inv(ms_scale(2, Z1_t)))
        dZ0 = ms_mul(ms_add(dR[0][1], ms_mul(Z0_t, dZ1), -1), ms_inv(Z1_t))
        dZb0 = ms_mul(ms_add(dR[1][0], ms_mul(Zb0_t, dZ1), -1), ms_inv(Z1_t))
        dZ = [dZ0, dZ1]
        dZb = [dZb0, dZ1]
        # Contract d(Z Z Zb Zb) * G_tree!
        tot_dZ = [mp.mpc(0)] * 3
        for ea, gt in G_tree_map.items():
            a, b, c, d = ea
            dp = ms_add(
                ms_add(ms_mul(ms_mul(dZ[a], Z_t[b]), ms_mul(Zb_t[c], Zb_t[d])),
                       ms_mul(ms_mul(Z_t[a], dZ[b]), ms_mul(Zb_t[c], Zb_t[d]))),
                ms_add(ms_mul(ms_mul(Z_t[a], Z_t[b]), ms_mul(dZb[c], Zb_t[d])),
                       ms_mul(ms_mul(Z_t[a], Z_t[b]), ms_mul(Zb_t[c], dZb[d]))),
            )
            tot_dZ = ms_add(tot_dZ, ms_mul(dp, gt), -1)
        # Also note: at fixed incoming 3-momentum |k|, shifting w^2 -> w^2 + dw2_1 shifts s = 4 w^2 -> s + 4 dw2_1
        # and shifts u = -4 k^2 -> u (UNCHANGED!) and k1^2 = w^2 - k^2 -> k1^2 + dw2_1!
        # Equivalently, to stay at fixed s = 4 w^2 (CM energy), we shift k^2 -> k^2 - dw2_1, i.e., p2 = k1^2 + dw2_1
        # and u = -s + 4 k1^2 + 4 dw2_1!
        # WAIT: dw2_1 = -det_1/ddet_0: check at mu=0! Sig_11(0)=0 => dw2_1=0 at mu=0!
        # At O(mu^2): Sig_11(k1^2) = k1^2 * Sig'_11(0) + O(mu^4), and dSig_01/dw = -2i mu * Sig'_11(0) (by U(1) Ward identity!),
        # SO CHECK dw2_1 AT O(mu^2) — IT IS 0!! (Because Z_pi renormalizes |D_0 Phi|^2 uniformly, leaving c_s^2 = 1 - 4 mu^2/m^2 shifted only by the shift of m^2 = 2 M^2 -> m_phys^2!)
        # Wait: let's STILL compute the exact shift of u-channel propagator & k1^2 = p2_1 due to dw2_1!
        # At fixed s (w fixed): d(k^2) = +dw2_1 / (dv^2/dw^2) = ... actually at fixed w: det K_full(w^2 - k^2, w) = 0
        # => d(k1^2) = -det_1 / (d(det K_tree)/dp2) = -det_1 / ddet_0? Since dp2 = -dk^2, d(k1^2) = -det_1 / (-m2) = +dw2_1!
        # Check: u = -s + 4 k1^2 => du = +4 dw2_1!
        # In M_tree = -Z Z Zb Zb * (l4 + g Kinv_s g + g Kinv_u g + g Kinv_t g):
        # Shifting k1^2 by dw2_1 shifts ONLY Kinv_u (by d/du = -Kinv_u * I * Kinv_u * 4 dw2_1)!
        # (Remember Kinv_s depends on s=4w^2 which is FIXED, and Kinv_t depends on t=0 which is FIXED!)
        du = ms_scale(4, dw2_1)
        Ku = Kinv_ch["u"]
        dKu = [[ms_scale(-1, ms_mul(du, ms_add(ms_mul(Ku[a][0], Ku[0][b]), ms_mul(Ku[a][1], Ku[1][b]))))
                for b in range(2)] for a in range(2)]
        tot_du = [mp.mpc(0)] * 3
        for ea in needed_ext:
            a, b, c, d = ea
            pref = ms_mul(ms_mul(Z_t[a], Z_t[b]), ms_mul(Zb_t[c], Zb_t[d]))
            for e in range(2):
                gL = g3_ms(a, d, e)
                if not any(abs(x) > 0 for x in gL): continue
                for ep in range(2):
                    gR = g3_ms(ep, b, c)
                    if not any(abs(x) > 0 for x in gR): continue
                    tot_du = ms_add(tot_du, ms_mul(pref, ms_mul(ms_mul(gL, dKu[ep][e]), gR)), -1)
        return ms_add(tot_dZ, tot_du), dw2_1, dZ, dZb

    M1_Z_pole, dw2_pole, _, _ = ext_Z_and_disp_shift(0)
    M1_Z_fin, dw2_fin, _, _ = ext_Z_and_disp_shift(1)

    M1_tot_pole = ms_add(M1_amp_pole, M1_Z_pole)
    M1_tot_fin = ms_add(M1_amp_fin, M1_Z_fin)

    # Exact mu-independent MS-bar counterterm check:
    # M_tree(s; lam, M^2) at bare (lam + dlam_pole/eps, M^2 + dM2_pole/eps)!
    # Evaluate exact Eq. (75) + (76) derivative w.r.t. lam and M^2!
    def M_tree_exact_mu2(lam_v, M_v):
        m2v = 2 * M_v**2
        m0 = -4 * lam_v * s**2 / (s**2 - m2v**2)
        m2c = -lam_v * 4 * (32 * M_v**6 * s**2 + 12 * M_v**4 * s**3 - 6 * M_v**2 * s**4 - s**5) / (
            M_v**4 * (m2v - s) ** 2 * (m2v + s) ** 2
        )
        return [m0, mp.mpc(0), m2c]

    h_ct = mp.mpf("1e-10")
    dM_dlam = ms_scale(1 / lam, M_tree_exact_mu2(lam, M))
    Mt_Mp = M_tree_exact_mu2(lam, M + h_ct)
    Mt_Mm = M_tree_exact_mu2(lam, M - h_ct)
    dM_dM2 = ms_scale(1 / (4 * M * h_ct), ms_add(Mt_Mp, Mt_Mm, -1))
    M1_ct_pole = ms_add(ms_scale(dlam_pole, dM_dlam), ms_scale(dM2_pole, dM_dM2))
    uv_res = [float(abs(M1_tot_pole[k] + M1_ct_pole[k])) for k in range(3)]

    return {
        "s": [float(mp.re(s)), float(mp.im(s))],
        "M_tree_check_diff": [float(abs(M_tree[k] - M_tree_exact_mu2(lam, M)[k])) for k in range(3)],
        "M1_tot_pole": [[float(mp.re(x)), float(mp.im(x))] for x in M1_tot_pole],
        "M1_ct_pole": [[float(mp.re(x)), float(mp.im(x))] for x in M1_ct_pole],
        "uv_residuals_mu0_mu1_mu2": uv_res,
        "M1_fin_msbar": [[float(mp.re(x)), float(mp.im(x))] for x in M1_tot_fin],
        "goldstone_sig11_0_fin": [float(abs(x)) for x in sig11_0[1]],
        "goldstone_sig01_0_fin": [float(abs(x)) for x in sig01_0[1]],
        "goldstone_sig11_0_pole": [float(abs(x)) for x in sig11_0[0]],
        "ward_u1_diff": float(ward_u1_diff),
        "dw2_1_pole": [float(abs(x)) for x in dw2_pole],
        "dw2_1_fin": [[float(mp.re(x)), float(mp.im(x))] for x in dw2_fin],
        "dw2_1_fin_over_s": float(mp.re(dw2_fin[2] / s)),
    }


def optical_theorem_mu2(s_val, lam=mp.mpf("0.1"), M=mp.mpf("1.0")):
    """Independent exact 2-body optical theorem Im M_{1-loop}(s+i0, 0) expanded as (Im_0, Im_2) in mu,
    computed by evaluating EXACT finite-mu tree-level amplitudes M_tree(-- -> --, -+, ++)
    over exact 2-body phase space at tiny mu = 1e-3, 3e-3, and Richardson-extrapolating to mu -> 0!
    """
    sr = mp.mpf(s_val)
    w_in = mp.sqrt(sr) / 2

    def im_at_mu(mu_v):
        mu = mp.mpf(mu_v)
        Del2 = 2 * M**2 + 6 * mu**2
        cs2 = (M**2 + mu**2) / (M**2 + 3 * mu**2)
        v = mp.sqrt((M**2 + mu**2) / lam)
        m_mu2 = 2 * (M**2 + mu**2)

        def k2_branch(w, sign):
            # sign = -1 for gapless (-), +1 for gapped (+)
            return w**2 - Del2 / 2 * (cs2 + sign * mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2))

        def dk2_dw2(w, sign):
            return 1 - sign * (1 - cs2) / mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2)

        def Z_branch(w, sign):
            k2 = k2_branch(w, sign)
            rk = mp.sqrt(1 + 4 * (1 - cs2) * k2 / Del2)
            A = mp.sqrt((1 + sign / rk) / 2)
            B = sign * mp.sqrt((1 + sign * (1 - 2 * cs2) / rk) / 2)
            # Verify eigenvector K * Z = 0: K_12 = -2i mu w => Z = (A, -i B)!
            # Check sign for sign=-1: B < 0 => -i B = +i |B|. For sign=+1: B > 0 => -i B = -i |B|.
            # Double check via exact residue matrix!
            p2 = w**2 - k2
            adj = mp.matrix([[p2, 2j * mu * w], [-2j * mu * w, p2 - m_mu2]])
            ddet = 2 * p2 - m_mu2 - 4 * mu**2
            R = adj / ddet
            if abs(mp.re(R[1, 1])) >= abs(mp.re(R[0, 0])):
                zn = mp.sqrt(mp.re(R[1, 1]))
                return mp.matrix([R[0, 1] / zn, zn])
            zn = mp.sqrt(mp.re(R[0, 0]))
            return mp.matrix([zn, R[1, 0] / zn])

        def g3(a, b, c):
            t = sorted((a, b, c))
            if t == [0, 0, 0]: return 6 * lam * v
            if t == [0, 1, 1]: return 2 * lam * v
            return mp.mpf(0)

        def l4(a, b, c, d):
            t = sorted((a, b, c, d))
            if t in ([0, 0, 0, 0], [1, 1, 1, 1]): return 6 * lam
            if t == [0, 0, 1, 1]: return 2 * lam
            return mp.mpf(0)

        def D_inv_K(p2, p0):
            det = p2 * (p2 - m_mu2) - 4 * mu**2 * p0**2
            return mp.matrix([
                [1j * p2 / det, -2 * mu * p0 / det],
                [2 * mu * p0 / det, 1j * (p2 - m_mu2) / det],
            ])

        Z_in = Z_branch(w_in, -1)
        Z_in_b = mp.matrix([mp.conj(Z_in[0]), mp.conj(Z_in[1])])
        k_in = mp.sqrt(k2_branch(w_in, -1))
        E_tot = 2 * w_in

        def M_2to2(a3, a4, w3, w4, z):
            # In CM frame, p1=(w_in, k_in zhat), p2=(w_in, -k_in zhat),
            # p3=(w3, k3 (sin,0,cos)), p4=(w4, -k3 (sin,0,cos))
            k3 = mp.sqrt(k2_branch(w3, a3))
            Z3b = mp.matrix([mp.conj(x) for x in Z_branch(w3, a3)])
            Z4b = mp.matrix([mp.conj(x) for x in Z_branch(w4, a4)])
            tsq = (w_in - w3) ** 2 - (k_in**2 + k3**2 - 2 * k_in * k3 * z)
            usq = (w_in - w4) ** 2 - (k_in**2 + k3**2 + 2 * k_in * k3 * z)
            Ds = D_inv_K(sr, E_tot)
            Dt = D_inv_K(tsq, w_in - w3)
            Du = D_inv_K(usq, w_in - w4)
            iM = mp.mpc(0)
            # Vectorized contract
            VL = [sum(g3(a, b, e) * Z_in[a] * Z_in[b] for a in range(2) for b in range(2)) for e in range(2)]
            VR = [sum(g3(c, d, e) * Z3b[c] * Z4b[d] for c in range(2) for d in range(2)) for e in range(2)]
            VtL = [sum(g3(a, c, e) * Z_in[a] * Z3b[c] for a in range(2) for c in range(2)) for e in range(2)]
            VtR = [sum(g3(b, d, e) * Z_in[b] * Z4b[d] for b in range(2) for d in range(2)) for e in range(2)]
            VuL = [sum(g3(a, d, e) * Z_in[a] * Z4b[d] for a in range(2) for d in range(2)) for e in range(2)]
            VuR = [sum(g3(b, c, e) * Z_in[b] * Z3b[c] for b in range(2) for c in range(2)) for e in range(2)]
            cont = sum(l4(a, b, c, d) * Z_in[a] * Z_in[b] * Z3b[c] * Z4b[d] for a in range(2) for b in range(2) for c in range(2) for d in range(2))
            es = sum(VL[e] * Ds[ep, e] * VR[ep] for e in range(2) for ep in range(2))
            et = sum(VtL[e] * Dt[ep, e] * VtR[ep] for e in range(2) for ep in range(2))
            eu = sum(VuL[e] * Du[ep, e] * VuR[ep] for e in range(2) for ep in range(2))
            return -(cont - 1j * (es + et + eu))

        def channel_im(a3, a4, sym_fac):
            # Solve w3 + w4 = E_tot AND k2_branch(w3, a3) = k2_branch(w4, a4)
            # For identical species (a3==a4): w3 = w4 = w_in!
            if a3 == a4:
                w3 = w4 = w_in
                if k2_branch(w3, a3) <= 0:
                    return mp.mpf(0)
                k3 = mp.sqrt(k2_branch(w3, a3))
                # Phase space: Im M = (1/2) * sym_fac * (1/(8 pi)) * (k3 / E_tot) * (1 / ((dw3/dk^2)*(2 w3) + ...))
                # Exact Jacobian: int dk3 k3^2 / (2 w3 * 2 w4) * delta(w3(k3) + w4(k3) - E_tot)
                # = k3^2 / (4 w3 w4 * (dw3/dk + dw4/dk)) = k3 / (8 w3 w4 * (dw3/dk^2 + dw4/dk^2))!
                # Check relativistic equal mass: w3 = w4 = sqrt(s)/2, dw/dk^2 = 1/(2w), sum = 1/w,
                # so k3 / (8 w^2 / w) = k3 / (8 w) = beta / 8! Multiplied by 1/(4 pi) -> (1/2) * beta/(8 pi) = beta/(16 pi)!
                # Wait: exact standard formula: dPhi_2 = (1/(8 pi)) * (2 k3 / E_tot) * (1 / (dw3^2/dk^2 * w4/w3 + ...))?
                # Let's derive carefully from scratch!
                # int d^3k3/(2pi)^2 (1/(2w3))(1/(2w4)) delta(w3+w4-E)
                # = (1/(4 pi)) int_{-1}^1 dz int k3^2 dk3 / (2 w3 w4) * delta(w3 + w4 - E)
                # Recall dw_a/dk = k3 / w_a * (dw_a^2/dk^2)!
                # So d(w3+w4)/dk3 = k3 * [ (dw3^2/dk^2)/w3 + (dw4^2/dk^2)/w4 ]!
                # Divide: int dPhi_2 = (1/(8 pi)) * int_{-1}^1 (dz/2) * k3 / [ w4*(dw3^2/dk^2) + w3*(dw4^2/dk^2) ]!
                # Check relativistic: dw^2/dk^2 = 1 => k3 / (w3 + w4) = k3 / E_tot = beta/2!
                # WAIT: check 1/(4 pi) * (1/2) * int dz = 1/(4 pi) * int (dz/2), times k3/E_tot = (1/(8 pi)) * (2 k3/E_tot) * int (dz/2) = beta/(8 pi) * int(dz/2)!
                # YES! There is a factor of 2: (1/(4 pi)) * k3 / [w4*(dw3^2/dk^2) + w3*(dw4^2/dk^2)]!
                jac = k3 / (4 * mp.pi * (w4 / dk2_dw2(w3, a3) + w3 / dk2_dw2(w4, a4)))
            else:
                # a3 = -1, a4 = +1: threshold E_tot > Delta!
                Delta = mp.sqrt(Del2)
                if E_tot <= Delta:
                    return mp.mpf(0)
                # Solve w_- + w_+ = E_tot with same k3^2 by Newton on w3 in (0, E_tot - Delta)!
                # Good initial guess: relativistic w3 = (s - m^2)/(2 sqrt(s))!
                w3 = (sr - Del2) / (2 * E_tot)
                for _ in range(30):
                    f = k2_branch(w3, -1) - k2_branch(E_tot - w3, +1)
                    df = 2 * w3 * dk2_dw2(w3, -1) + 2 * (E_tot - w3) * dk2_dw2(E_tot - w3, +1)
                    dw = -f / df
                    w3 += dw
                    if abs(dw) < mp.mpf("1e-28"):
                        break
                w4 = E_tot - w3
                k2v = k2_branch(w3, -1)
                if k2v <= 0:
                    return mp.mpf(0)
                k3 = mp.sqrt(k2v)
                jac = k3 / (4 * mp.pi * (w4 / dk2_dw2(w3, -1) + w3 / dk2_dw2(w4, +1)))
            # Optical theorem: Im M = (1/2) * sym_fac * jac * int_{-1}^1 (dz/2) |M_2to2(z)|^2
            # Use GL quadrature N=24 on [-1, 1]
            nodes = _gl_nodes(24)
            avg = mp.mpf(0)
            for t, wt in nodes:
                z = 2 * t - 1
                avg += wt * abs(M_2to2(a3, a4, w3, w4, z)) ** 2
            return mp.mpf("0.5") * sym_fac * jac * avg

        im_mm = channel_im(-1, -1, mp.mpf("0.5"))
        im_mp = channel_im(-1, +1, mp.mpf("1.0"))  # distinguishable (-, +) => sym_fac = 1!
        im_pp = channel_im(+1, +1, mp.mpf("0.5"))
        return im_mm, im_mp, im_pp

    # Extract O(mu^0) and O(mu^2) cleanly using mu = 0 and mu = 1e-4 (dps=35!)
    # (Remember: Im is strictly even in mu! Wait: check mu = 2e-4 vs 1e-4 to verify O(mu^4) error!)
    r0 = im_at_mu("0")
    m1 = mp.mpf("1e-4")
    r1 = im_at_mu(m1)
    m2_v = mp.mpf("2e-4")
    r2 = im_at_mu(m2_v)
    # Richardson for O(mu^2) coeff:
    d1 = [((r1[i] - r0[i]) / m1**2) for i in range(3)]
    d2 = [((r2[i] - r0[i]) / m2_v**2) for i in range(3)]
    d_mu2 = [(4 * d1[i] - d2[i]) / 3 for i in range(3)]
    return {
        "im0_mm_mp_pp": [float(x) for x in r0],
        "im0_tot": float(sum(r0)),
        "im2_mm_mp_pp": [float(x) for x in d_mu2],
        "im2_tot": float(sum(d_mu2)),
        "im2_richardson_err": float(max(abs(d1[i] - d2[i]) for i in range(3))),
    }


def main():
    t0 = time.time()
    print("=== 1. Testing full O(mu^2) 1-loop engine at complex s & real s+i*eta ===")
    # Test at complex Euclidean & Minkowskian s across all regimes:
    # (a) s = -1.3 (Euclidean)
    # (b) s = 0.7 + 1e-5j (between 0 and m^2 = 2)
    # (c) s = 3.5 + 1e-5j (between m^2 = 2 and 4m^2 = 8: NEW -+ channel!)
    # (d) s = 10.5 + 1e-5j (above 4m^2 = 8: all 3 channels --, -+, ++!)
    # Wait: first check with eta = 1e-4 and 1e-5 (to see exact smooth convergence onto real axis)!
    results = []
    for label, s_val, eta in [
        ("Eucl_-1.3", mp.mpc("-1.3"), 0),
        ("s_0.7", mp.mpc("0.7", "1e-4"), 1e-4),
        ("s_3.5", mp.mpc("3.5", "1e-4"), 1e-4),
        ("s_10.5", mp.mpc("10.5", "1e-4"), 1e-4),
    ]:
        ts = time.time()
        r = compute_oneloop_mu2(s_val, lam=mp.mpf("0.1"), M=mp.mpf("1.0"), muR2=mp.mpf("2.0"), m_ir2=mp.mpf("1e-7"), N_gl=20)
        opt = None
        if eta > 0:
            opt = optical_theorem_mu2(mp.re(s_val), lam=mp.mpf("0.1"), M=mp.mpf("1.0"))
            r["opt"] = opt
            r["Im0_rel_err"] = abs(r["M1_fin_msbar"][0][1] - opt["im0_tot"]) / abs(opt["im0_tot"])
            r["Im2_rel_err"] = abs(r["M1_fin_msbar"][2][1] - opt["im2_tot"]) / abs(opt["im2_tot"])
        r["label"] = label
        r["elapsed_s"] = round(time.time() - ts, 2)
        results.append(r)
        print(f"\n[{label}] ({r['elapsed_s']}s)")
        print(f"  tree_diff={r['M_tree_check_diff']}")
        print(f"  uv_res={r['uv_residuals_mu0_mu1_mu2']}")
        print(f"  goldstone_fin={r['goldstone_sig11_0_fin']} ward_u1_diff={r['ward_u1_diff']:.2e}")
        print(f"  M1_fin mu^0={r['M1_fin_msbar'][0]}  mu^1={r['M1_fin_msbar'][1]}  mu^2={r['M1_fin_msbar'][2]}")
        if opt:
            print(f"  opt Im0={opt['im0_tot']:+.8e} (rel={r['Im0_rel_err']:.2e}) | opt Im2={opt['im2_tot']:+.8e} (rel={r['Im2_rel_err']:.2e})")
            print(f"    Im2 channels (--,-+,++): {opt['im2_mm_mp_pp']}")

    out_path = os.path.join(OUT_DIR, "data_03_oneloop_mu2_verify.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nTotal time: {time.time()-t0:.1f}s. Saved: {out_path}")


if __name__ == "__main__":
    main()
