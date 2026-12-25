#!/usr/bin/env python3
"""
Exact all-orders large-N_c solver for Delta rho^{(l, N_c^{l-1})} in the gaugeless SM (m_b = 0, OS scheme).

Computes the leading-N_c coefficient c_{l, l-1}(h) defined by
    Delta rho(0) = N_c X_t + sum_{l>=2} c_{l, l-1}(h) N_c^{l-1} X_t^l + O(N_c^{l-2} X_t^l),
where X_t = G_F M_t^2 / (8 sqrt(2) pi^2) and h = M_H^2 / M_t^2 (0 <= h < 4).

Also extracts the bare-to-pole top-quark mass shift delta m_t^{(n, N_c^{n-1})}(eps; h) / M_t
(needed for exact MSbar conversion and cross-checks against the 1-loop/2-loop pole-mass literature).

Self-contained: derives all d-dimensional one-loop scalar self-energy, triangle, and seagull
kernels from scratch via SymPy from the Higgs-Goldstone + top-Yukawa Lagrangian (m_b = 0),
constructs the exact analytic continuation in complex dim-reg parameter eps for the spectral
representation of G_S^{(n-1)}(-s - i0), and extracts Laurent poles + finite parts via
Cauchy contour quadrature around eps = 0.

Usage:
    python3 large_nc_rho.py --quick   # Benchmarks: l=2,3 at M_H=0 (~45 s)
    python3 large_nc_rho.py --c43     # Benchmarks + l=4 at M_H=0, 125.20 GeV, M_t (~3 min)
    python3 large_nc_rho.py --full    # Adds l=5 at M_H=0, 125.20 GeV, M_t (~8 min)
"""

import argparse
import json
import os
import time
import sympy as sp
import mpmath as mp


# ---------------------------------------------------------------------------
# 1. Exact d-dimensional 1-loop kernels via SymPy (derived from first principles)
# ---------------------------------------------------------------------------

def build_one_loop_kernels():
    d = sp.Symbol('d')
    p, k, a = sp.symbols('p k a')
    p2, pk, k2, pa, ka, a2 = sp.symbols('p2 pk k2 pa ka a2')
    m1s, m2s = sp.symbols('m1s m2s')
    A1, A2, B = sp.symbols('A1 A2 B')
    D1, D2 = sp.symbols('D1 D2')
    eps = sp.Symbol('eps')
    x = sp.Symbol('x', positive=True)
    Btt, Btb, Bbb = sp.symbols('Btt Btb Bbb')

    dot_map = {
        (p, p): p2, (k, k): k2, (a, a): a2,
        (p, k): pk, (k, p): pk,
        (p, a): pa, (a, p): pa,
        (k, a): ka, (a, k): ka,
    }

    def tr_slash(vecs):
        n = len(vecs)
        if n == 0:
            return sp.Integer(1)
        if n % 2 == 1:
            return sp.Integer(0)
        if n == 2:
            return dot_map[(vecs[0], vecs[1])]
        total, sign = sp.Integer(0), 1
        for i in range(1, n):
            total += sign * dot_map[(vecs[0], vecs[i])] * tr_slash(vecs[1:i] + vecs[i + 1:])
            sign = -sign
        return total

    def dirac_mul(A_, B_):
        res = {}
        for (pA, vA), cA in A_.items():
            if cA == 0:
                continue
            for (pB, vB), cB in B_.items():
                if cB == 0:
                    continue
                pAm = pA if len(vB) % 2 == 0 else ('R' if pA == 'L' else 'L')
                if pAm != pB:
                    continue
                key = (pB, vA + vB)
                res[key] = res.get(key, 0) + cA * cB
        return {kk: vv for kk, vv in res.items() if vv != 0}

    def dirac_add(A_, B_):
        res = dict(A_)
        for kk, vv in B_.items():
            res[kk] = res.get(kk, 0) + vv
        return {kk: vv for kk, vv in res.items() if vv != 0}

    def d_1(s=1): return {('L', ()): s, ('R', ()): s}
    def d_g5(s=1): return {('R', ()): s, ('L', ()): -s}
    def d_PL(s=1): return {('L', ()): s}
    def d_PR(s=1): return {('R', ()): s}
    def d_slash(v, s=1): return {('L', (v,)): s, ('R', (v,)): s}

    def d_tr(A_):
        res = sp.Integer(0)
        for (_, vecs), c in A_.items():
            if len(vecs) % 2 == 0:
                res += c * 2 * tr_slash(vecs)
        return sp.expand(res)

    I21, I12 = sp.symbols('I21 I12')
    eq1 = (d - 3) * B - 2 * m1s * I21 - (d / 2 - 1) * A2 / m2s - (m1s + m2s - k2) * I12
    eq2 = (d - 3) * B - 2 * m2s * I12 - (d / 2 - 1) * A1 / m1s - (m1s + m2s - k2) * I21
    sol = sp.solve([eq1, eq2], [I21, I12])
    dB1 = sp.together(sol[I21])
    dB2 = sp.together(sol[I12])

    diffB_cache = {(0, 0): B}
    def diff_B(k1, k2d):
        if (k1, k2d) in diffB_cache:
            return diffB_cache[(k1, k2d)]
        if k1 > 0:
            prev = diff_B(k1 - 1, k2d)
            der = (sp.diff(prev, m1s)
                   + sp.diff(prev, A1) * ((d / 2 - 1) * A1 / m1s)
                   + sp.diff(prev, B) * dB1) / k1
        else:
            prev = diff_B(0, k2d - 1)
            der = (sp.diff(prev, m2s)
                   + sp.diff(prev, A2) * ((d / 2 - 1) * A2 / m2s)
                   + sp.diff(prev, B) * dB2) / k2d
        der = sp.together(der)
        diffB_cache[(k1, k2d)] = der
        return der

    def tad_general(n, ms, As):
        if n <= 0:
            return sp.Integer(0)
        res = As
        for j in range(1, n):
            res = res * (d / 2 - j) / (j * ms)
        return res

    cache_I = {}
    def I_fn(n1, n2, mass_case):
        key = (n1, n2, mass_case)
        if key in cache_I:
            return cache_I[key]
        m2v = sp.Integer(1) if mass_case == 'tt' else sp.Integer(0)
        if n1 <= 0 and n2 <= 0:
            res = sp.Integer(0)
        elif n2 <= 0:
            if n2 == 0:
                res = tad_general(n1, sp.Integer(1), A1)
            else:
                D1_, pk_ = sp.symbols('_D1 _pk')
                ex = sp.expand((D1_ + 2 * pk_ + k2 + 1 - m2v) ** (-n2))
                res = sp.Integer(0)
                for (epk,), c in sp.Poly(ex, pk_).terms():
                    if epk % 2 == 1:
                        continue
                    if epk == 0:
                        fac = 1
                    elif epk == 2:
                        fac = (D1_ + 1) * k2 / d
                    elif epk == 4:
                        fac = 3 * (D1_ + 1) ** 2 * k2 ** 2 / (d * (d + 2))
                    else:
                        raise NotImplementedError(f"epk={epk}")
                    for (ed1,), c2 in sp.Poly(sp.expand(c * fac), D1_).terms():
                        res += c2 * I_fn(n1 - ed1, 0, mass_case)
        elif n1 <= 0:
            res = I_fn(n2, n1, 'tt') if mass_case == 'tt' else sp.Integer(0)
        elif n1 == 1 and n2 == 1:
            res = B
        elif mass_case == 'tb':
            if n1 >= 2:
                a1 = n1 - 1
                res = (a1 * I_fn(n1, n2 - 1, 'tb') - (d - a1 - 2 * n2) * I_fn(a1, n2, 'tb')) / (a1 * (k2 - 1))
            else:
                b1 = n2 - 1
                res = (-I_fn(2, b1 - 1, 'tb') + (1 - b1) * I_fn(1, b1, 'tb')
                       + (k2 + 1) * I_fn(2, b1, 'tb') + b1 * I_fn(0, n2, 'tb')) / (b1 * (k2 - 1))
        else:
            if n1 < n2:
                res = I_fn(n2, n1, 'tt')
            else:
                res = diff_B(n1 - 1, n2 - 1).subs({A2: A1}).subs({m1s: 1, m2s: 1})
        res = sp.cancel(res)
        cache_I[key] = res
        return res

    def reduce_num(num, n1, n2, mass_case):
        m1v = sp.Integer(1)
        m2v = sp.Integer(1) if mass_case == 'tt' else sp.Integer(0)
        num = sp.expand(num)
        if num == 0:
            return sp.Integer(0)
        A_t = (p2 * k2 - pk ** 2) / ((d - 1) * k2)
        B_t = (d * pk ** 2 - p2 * k2) / ((d - 1) * k2 ** 2)
        num = sp.expand(num.subs(pa ** 2, A_t * a2 + B_t * ka ** 2).subs(pa, pk * ka / k2))
        num = sp.expand(num.subs({p2: D1 + m1v, pk: (D2 - D1 - k2 + m2v - m1v) / 2}))
        poly = sp.Poly(num, D1, D2)
        res = sp.Integer(0)
        for (e1, e2), coeff in poly.terms():
            if coeff != 0:
                res += coeff * I_fn(n1 - e1, n2 - e2, mass_case)
        return sp.together(res)

    def reduce_num_bb(num, n1, n2):
        num = sp.expand(num)
        if num == 0:
            return sp.Integer(0)
        A_t = (p2 * k2 - pk ** 2) / ((d - 1) * k2)
        B_t = (d * pk ** 2 - p2 * k2) / ((d - 1) * k2 ** 2)
        num = sp.expand(num.subs(pa ** 2, A_t * a2 + B_t * ka ** 2).subs(pa, pk * ka / k2))
        num = sp.expand(num.subs({p2: D1, pk: (D2 - D1 - k2) / 2}))
        poly = sp.Poly(num, D1, D2)
        res = sp.Integer(0)
        for (e1, e2), coeff in poly.terms():
            if coeff == 0:
                continue
            m1, m2 = n1 - e1, n2 - e2
            if m1 <= 0 or m2 <= 0:
                continue
            ratio = ((-1) ** (m1 + m2) * (-k2) ** (2 - m1 - m2)
                     * sp.gamma(m1 + m2 - d / 2) / sp.gamma(2 - d / 2)
                     * sp.gamma(d / 2 - m1) / sp.gamma(d / 2 - 1)
                     * sp.gamma(d / 2 - m2) / sp.gamma(d / 2 - 1)
                     * sp.gamma(d - 2) / sp.gamma(d - m1 - m2)
                     / (sp.factorial(m1 - 1) * sp.factorial(m2 - 1)))
            res += coeff * sp.simplify(ratio) * Bbb
        return sp.together(res)

    def S0_mat(moms):
        qs = {}
        for v in moms:
            qs = dirac_add(qs, d_slash(v))
        return {(0, 0): dirac_add(qs, d_1(1)), (1, 1): qs}

    V_phi = {
        'H': {(0, 0): d_1(-sp.I)},
        'G0': {(0, 0): d_g5(-1)},
        'phi1': {(1, 0): d_PR(sp.I), (0, 1): d_PL(sp.I)},
        'phi2': {(1, 0): d_PR(1), (0, 1): d_PL(-1)},
    }
    aPL = dirac_mul(d_slash(a, sp.Rational(-1, 2)), d_PL())
    aPL_neg = dirac_mul(d_slash(a, sp.Rational(1, 2)), d_PL())
    negB_Z = {(0, 0): aPL, (1, 1): aPL_neg}
    negB_W1 = {(0, 1): aPL, (1, 0): aPL}

    def pf_tb(nt, nb):
        if nb == 0:
            return {(1, nt): sp.Integer(1)}
        if nt == 0:
            return {(0, nb): sp.Integer(1)}
        r1 = pf_tb(nt, nb - 1)
        r2 = pf_tb(nt - 1, nb)
        res = dict(r1)
        for kk, vv in r2.items():
            res[kk] = res.get(kk, 0) - vv
        return {kk: vv for kk, vv in res.items() if vv != 0}

    def expand_S(moms, negB):
        S0 = S0_mat(moms)
        t0 = {(0, i, i, 1 if i == 0 else 0, 1 if i == 1 else 0): dd for (i, i_), dd in S0.items() if i == i_}
        def step(terms, new_order):
            out = {}
            for (_, i, m, nt, nb), dd in terms.items():
                for (m2, m3), nb_d in negB.items():
                    if m2 != m:
                        continue
                    dt = dirac_mul(dd, nb_d)
                    if not dt:
                        continue
                    for (m4, j), sd in S0.items():
                        if m4 != m3:
                            continue
                        df = dirac_mul(dt, sd)
                        if not df:
                            continue
                        key = (new_order, i, j, nt + (1 if j == 0 else 0), nb + (1 if j == 1 else 0))
                        out[key] = dirac_add(out.get(key, {}), df)
            return {kk: vv for kk, vv in out.items() if vv}
        t1 = step(t0, 1)
        t2 = step(t1, 2)
        return [t0, t1, t2]

    def compute_Pi(bg, i_name, j_name, order):
        negB = negB_Z if bg == 'Z' else negB_W1
        Sp = expand_S([p], negB)
        Spk = expand_S([p, k], negB)
        Vi, Vj = V_phi[i_name], V_phi[j_name]
        buckets = {}
        for o1 in range(order + 1):
            o2 = order - o1
            for (_, a1, b1, nt1, nb1), d1 in Sp[o1].items():
                for (vi1, vi2), dvi in Vi.items():
                    if vi2 != a1:
                        continue
                    for (_, a2, b2, nt2, nb2), d2 in Spk[o2].items():
                        if b2 != vi1:
                            continue
                        for (vj1, vj2), dvj in Vj.items():
                            if vj1 != b1 or vj2 != a2:
                                continue
                            tr = d_tr(dirac_mul(dirac_mul(dvi, d1), dirac_mul(dvj, d2)))
                            if tr != 0:
                                key = (nt1, nb1, nt2, nb2)
                                buckets[key] = buckets.get(key, 0) + tr
        total = sp.Integer(0)
        for (nt1, nb1, nt2, nb2), tr in buckets.items():
            for (mf1, n1), c1 in pf_tb(nt1, nb1).items():
                for (mf2, n2), c2 in pf_tb(nt2, nb2).items():
                    if mf1 == 1 and mf2 == 1:
                        total += c1 * c2 * reduce_num(tr, n1, n2, 'tt').subs(B, Btt)
                    elif mf1 == 1 and mf2 == 0:
                        total += c1 * c2 * reduce_num(tr, n1, n2, 'tb').subs(B, Btb)
                    elif mf1 == 0 and mf2 == 1:
                        tr_sw = tr.subs({pa: -pa - ka, pk: -pk - k2, p2: p2 + 2 * pk + k2}, simultaneous=True)
                        total += c1 * c2 * reduce_num(tr_sw, n2, n1, 'tb').subs(B, Btb)
                    else:
                        total += c1 * c2 * reduce_num_bb(tr, n1, n2)
        return sp.together(-total)

    Pi0 = {nm: sp.simplify(compute_Pi('Z', nm, nm, 0)) for nm in ['H', 'G0', 'phi1', 'phi2']}
    Pi1 = {(bg, i, j): (sgn, sp.simplify(compute_Pi(bg, i, j, 1) / (sp.I * ka)))
           for bg, i, j, sgn in [('Z', 'H', 'G0', -1), ('Z', 'phi1', 'phi2', +1),
                                  ('W1', 'H', 'phi2', +1), ('W1', 'G0', 'phi1', -1)]}
    Pi2 = {(bg, nm): sp.simplify(compute_Pi(bg, nm, nm, 2).subs(ka ** 2, k2 * a2 / d) / a2)
           for bg in ['Z', 'W1'] for nm in ['H', 'G0', 'phi1', 'phi2']}

    ZG1 = -2 * A1 * (2 - 2 * eps) / (2 - eps)
    f_base = {nm: sp.simplify((Pi0[nm] - (4 * A1 + (8 * (d / 2 - 1) * A1 if nm == 'H' else 0)) - k2 * ZG1)
                              .subs({d: 4 - 2 * eps, k2: -x}))
              for nm in ['H', 'G0', 'phi1', 'phi2']}
    k2_x = {(bg, nm): sp.simplify((sp.Rational(1, 4) * ZG1 - Pi2[(bg, nm)]).subs({d: 4 - 2 * eps, k2: -x}))
            for bg in ['Z', 'W1'] for nm in ['H', 'G0', 'phi1', 'phi2']}
    c1_x = {(bg, i, j): (sgn, sp.simplify((sgn * ZG1 + Pi1[(bg, i, j)][1]).subs({d: 4 - 2 * eps, k2: -x})))
            for (bg, i, j), (sgn, _) in Pi1.items()}

    return {
        'f_fn': {nm: sp.lambdify((x, eps, A1, Btt, Btb, Bbb), ex, modules='mpmath') for nm, ex in f_base.items()},
        'k2_fn': {kk: sp.lambdify((x, eps, A1, Btt, Btb, Bbb), ex, modules='mpmath') for kk, ex in k2_x.items()},
        'c1_fn': {kk: (sgn, sp.lambdify((x, eps, A1, Btt, Btb, Bbb), ex, modules='mpmath')) for kk, (sgn, ex) in c1_x.items()},
        'c_B_fn': {nm: sp.lambdify((x, eps), sp.simplify(sp.diff(f_base[nm], sym)), modules='mpmath')
                   for nm, sym in [('H', Btt), ('G0', Btt), ('phi1', Btb), ('phi2', Btb)]},
        'c_A_fn': {nm: sp.lambdify((x, eps), sp.simplify(sp.diff(f_base[nm], A1)), modules='mpmath')
                   for nm in ['H', 'G0', 'phi1', 'phi2']},
    }


# ---------------------------------------------------------------------------
# 2. High-precision Gauss-Legendre quadrature (dps-aware cache!)
# ---------------------------------------------------------------------------

class LargeNcSolver:
    def __init__(self):
        self.K = build_one_loop_kernels()
        self.gl_cache = {}

    def get_gl(self, M=48, dps=None):
        if dps is None:
            dps = max(45, mp.mp.dps)
        # Round dps up to multiples of 30 to maximize cache reuse while NEVER under-resolving!
        dps_key = ((int(dps) + 29) // 30) * 30
        key = (M, dps_key)
        if key not in self.gl_cache:
            with mp.workdps(dps_key + 15):
                nodes, weights = [], []
                for i in range(1, M // 2 + 1):
                    t = mp.cos(mp.pi * (i - mp.mpf('0.25')) / (M + mp.mpf('0.5')))
                    for _ in range(16):
                        p0, p1 = mp.mpf(1), t
                        for kk in range(2, M + 1):
                            p0, p1 = p1, ((2 * kk - 1) * t * p1 - (kk - 1) * p0) / kk
                        dp = M * (t * p1 - p0) / (t * t - 1)
                        dt = -p1 / dp
                        t += dt
                        if abs(dt) < mp.mpf(10) ** (-(dps_key + 8)):
                            break
                    w = 2 / ((1 - t * t) * dp * dp)
                    nodes.append((1 - t) / 2); weights.append(w / 2)
                    nodes.append((1 + t) / 2); weights.append(w / 2)
                if M % 2 == 1:
                    p0, p1 = mp.mpf(1), mp.mpf(0)
                    for kk in range(2, M + 1):
                        p0, p1 = p1, ((2 * kk - 1) * 0 * p1 - (kk - 1) * p0) / kk
                    dp = -M * p0 / (-1)
                    nodes.append(mp.mpf('0.5')); weights.append(1 / (dp * dp))
                pairs = sorted(zip(nodes, weights), key=lambda p: p[0])
                self.gl_cache[key] = ([p[0] for p in pairs], [p[1] for p in pairs])
        return self.gl_cache[key]

    def gl_quad(self, fn, breaks, M=48):
        nodes, weights = self.get_gl(M, mp.mp.dps)
        acc = mp.mpc(0)
        for a_, b_ in zip(breaks[:-1], breaks[1:]):
            h_ = b_ - a_
            for z, w in zip(nodes, weights):
                acc += h_ * w * fn(a_ + h_ * z)
        return acc

    def B_funcs(self, xv, ev):
        eG = mp.exp(mp.euler * ev)
        A1v = -eG * mp.gamma(ev - 1)
        Gev = eG * mp.gamma(ev)
        Bbbv = Gev * mp.gamma(1 - ev) ** 2 / mp.gamma(2 - 2 * ev) * xv ** (-ev)
        Btbv = A1v * mp.hyp2f1(ev, 1, 2 - ev, -xv)
        Bttv = Gev * mp.hyp2f1(ev, 1, mp.mpf(3) / 2, -xv / 4)
        return A1v, Bttv, Btbv, Bbbv

    def B_cut_real_and_im(self, sv, ev):
        eG = mp.exp(mp.euler * ev)
        A1v = -eG * mp.gamma(ev - 1)
        Gev = eG * mp.gamma(ev)
        im_pref = eG * mp.gamma(1 - ev) / mp.gamma(2 - 2 * ev) * sv ** (-ev)
        im_tt = im_pref * (1 - 4 / sv) ** (mp.mpf('0.5') - ev) if sv > 4 else mp.mpc(0)
        im_tb = im_pref * (1 - 1 / sv) ** (1 - 2 * ev) if sv > 1 else mp.mpc(0)
        cur_dps = mp.mp.dps
        with mp.workdps(max(cur_dps, 65)):
            tiny = mp.mpf(10) ** (-(max(cur_dps, 65) - 10))
            sc = mp.mpc(sv, tiny)
            ec = mp.mpc(ev)
            eGc = mp.exp(mp.euler * ec)
            Gec = eGc * mp.gamma(ec)
            A1c = -eGc * mp.gamma(ec - 1)
            if sv > 4:
                u_tt = Gec * mp.hyp2f1(ec, 1, mp.mpf(3) / 2, sc / 4) - 1j * mp.pi * mp.mpc(im_tt)
            else:
                u_tt = Gec * mp.hyp2f1(ec, 1, mp.mpf(3) / 2, mp.mpf(sv) / 4)
            if sv > 1:
                u_tb = A1c * mp.hyp2f1(ec, 1, 2 - ec, sc) - 1j * mp.pi * mp.mpc(im_tb)
            else:
                u_tb = A1c * mp.hyp2f1(ec, 1, 2 - ec, mp.mpf(sv))
        return mp.mpc(u_tt), im_tt, mp.mpc(u_tb), im_tb, A1v

    def f_H_shift(self, h, ev):
        if h == 0:
            return mp.mpc(0)
        u_tt, _, u_tb, _, A1v = self.B_cut_real_and_im(h, ev)
        return -self.K['f_fn']['H'](-h, ev, A1v, u_tt, u_tb, mp.mpc(0))

    def g_n_eval(self, xv, ev, n_max, h=mp.mpf(0), shift_H=None):
        A1v, Bttv, Btbv, Bbbv = self.B_funcs(xv, ev)
        sh = self.f_H_shift(h, ev) if shift_H is None else shift_H
        f_fn = self.K['f_fn']
        fs = {
            'H': f_fn['H'](xv, ev, A1v, Bttv, Btbv, Bbbv) + sh,
            'G0': f_fn['G0'](xv, ev, A1v, Bttv, Btbv, Bbbv),
            'phi1': f_fn['phi1'](xv, ev, A1v, Bttv, Btbv, Bbbv),
            'phi2': f_fn['phi2'](xv, ev, A1v, Bttv, Btbv, Bbbv),
        }
        L = n_max + 1
        def s_add(a, b): return [a[i] + b[i] for i in range(L)]
        def s_sub(a, b): return [a[i] - b[i] for i in range(L)]
        def s_mul(a, b):
            o = [mp.mpc(0)] * L
            for i in range(L):
                ai = a[i]
                if ai == 0:
                    continue
                for j in range(L - i):
                    bj = b[j]
                    if bj != 0:
                        o[i + j] += ai * bj
            return o
        def s_inv_lin(a0, a1):
            o = [1 / a0]
            r = -a1 / a0
            for _ in range(1, L):
                o.append(o[-1] * r)
            return o
        def ser(c0, c1):
            v = [mp.mpc(0)] * L
            v[0] = c0
            v[1] = c1
            return v
        G = {nm: s_inv_lin(xv + (h if nm == 'H' else 0), fs[nm]) for nm in ['H', 'G0', 'phi1', 'phi2']}
        k2_fn, c1_fn = self.K['k2_fn'], self.K['c1_fn']
        def bg(bg_name, pairs):
            tot = [mp.mpc(0)] * L
            for nm in ['H', 'G0', 'phi1', 'phi2']:
                kv = ser(mp.mpf(1) / 4, k2_fn[(bg_name, nm)](xv, ev, A1v, Bttv, Btbv, Bbbv))
                tot = s_sub(tot, s_mul(G[nm], kv))
            fac = xv / (4 - 2 * ev)
            for i, j in pairs:
                sgn, cf = c1_fn[(bg_name, i, j)]
                cv = ser(mp.mpc(sgn), cf(xv, ev, A1v, Bttv, Btbv, Bbbv))
                t = s_mul(s_mul(G[i], G[j]), s_mul(cv, cv))
                tot = s_add(tot, [z * fac for z in t])
            return tot
        iz = bg('Z', [('H', 'G0'), ('phi1', 'phi2')])
        iw = bg('W1', [('H', 'phi2'), ('G0', 'phi1')])
        return [4 * (iz[kk] - iw[kk]) for kk in range(L)]

    def rho_n_exact(self, S, n, sv, ev, h=mp.mpf(0), shift_H=None):
        hS = h if S == 'H' else mp.mpf(0)
        if sv <= (4 if S in ('H', 'G0') else 1):
            return mp.mpc(0)
        u_tt, im_tt, u_tb, im_tb, A1v = self.B_cut_real_and_im(sv, ev)
        c_B, c_A = self.K['c_B_fn'], self.K['c_A_fn']
        if S == 'H':
            sh = self.f_H_shift(h, ev) if shift_H is None else shift_H
            U = c_B['H'](-sv, ev) * u_tt + c_A['H'](-sv, ev) * A1v + sh
            V = c_B['H'](-sv, ev) * im_tt
        elif S == 'G0':
            U = c_B['G0'](-sv, ev) * u_tt + c_A['G0'](-sv, ev) * A1v
            V = c_B['G0'](-sv, ev) * im_tt
        else:
            U = c_B['phi1'](-sv, ev) * u_tb + c_A['phi1'](-sv, ev) * A1v
            V = c_B['phi1'](-sv, ev) * im_tb
        acc = mp.mpc(0)
        pi2 = mp.pi * mp.pi
        for kk in range(0, (n + 1) // 2):
            acc += mp.binomial(n, 2 * kk + 1) * ((-pi2) ** kk) * (U ** (n - 2 * kk - 1)) * (V ** (2 * kk + 1))
        return -acc / (sv - hS) ** (n + 1)

    def b11_fast(self, sv, ev, M=48):
        if sv == 0:
            return (1 - ev) / (1 - 2 * ev) * (-mp.gamma(ev - 1) / mp.gamma(ev))
        dps = max(45, mp.mp.dps)
        if sv < 4:
            nodes, weights = self.get_gl(M, dps)
            return sum(w * (z * sv + (1 - z) ** 2) ** (-ev) for z, w in zip(nodes, weights))
        # Exact split in log-variable t = ln(1 + s z): resolves the z ~ 1/s boundary layer cleanly!
        # For very large s (UV tail matching), use 4 panels and higher M so error stays below 1e-dps!
        L = mp.log(1 + sv)
        n_pan = 4 if sv > 1000 else 2
        M_eff = max(M, 64) if sv > 1000 else M
        nodes, weights = self.get_gl(M_eff, dps)
        acc = mp.mpc(0)
        for p_idx in range(n_pan):
            a_ = L * p_idx / n_pan
            b_ = L * (p_idx + 1) / n_pan
            h_ = b_ - a_
            for z, w in zip(nodes, weights):
                t = a_ + h_ * z
                et = mp.exp(t)
                zz = (et - 1) / sv
                acc += h_ * w * (et / sv) * (et - 1 + (1 - zz) ** 2) ** (-ev)
        return acc

    def sigma_S_fast(self, S, sv, ev, M=48):
        eG = mp.exp(mp.euler * ev)
        Gev = eG * mp.gamma(ev)
        A1v = -eG * mp.gamma(ev - 1)
        As = mp.mpc(0) if sv == 0 else sv ** (1 - ev) * A1v
        if S in ('H', 'G0'):
            b11 = (1 - ev) / (1 - 2 * ev) * A1v if sv == 0 else Gev * self.b11_fast(sv, ev, M)
            return (As - A1v) / 2 + (2 - sv / 2) * b11 if S == 'H' else (As - A1v) / 2 - (sv / 2) * b11
        else:
            if sv == 0:
                return Gev * mp.cos(mp.pi * ev) * mp.gamma(1 - ev) ** 2 / mp.gamma(2 - 2 * ev) / 2
            b10 = A1v * (sv - 1) ** (-ev) * mp.hyp2f1(ev, 1 - ev, 2 - ev, -1 / (sv - 1))
            return As / 2 + (1 - sv) / 2 * b10

    def r0_exact(self, S, ev, h=mp.mpf(0)):
        f_fn = self.K['f_fn']
        if S in ('phi1', 'phi2', 'G0') or h == 0:
            with mp.workdps(max(55, mp.mp.dps + 15)):
                ec = mp.mpc(ev)
                xx = mp.mpf('1e-25')
                return -f_fn[S](xx, ec, *self.B_funcs(xx, ec)) / xx
        with mp.workdps(max(65, mp.mp.dps + 20)):
            ec = mp.mpc(ev)
            hh = mp.mpf('1e-20')
            def fH_at(xv):
                u_tt, _, u_tb, _, A1v = self.B_cut_real_and_im(-xv, ec)
                return f_fn['H'](xv, ec, A1v, u_tt, u_tb, mp.mpc(0))
            return -(fH_at(-h + hh) - fH_at(-h - hh)) / (2 * hh)

    def eval_G_n(self, ev, n, h=mp.mpf(0), X0=mp.mpf(80), k_max=3, body_dps=40, M_gl=48):
        pref = mp.exp(mp.euler * ev) / mp.gamma(2 - ev)
        terms = [(0, j) for j in range(n)] + [(kk, j) for kk in range(1, k_max + 1) for j in range(n + 1)]
        nt = len(terms)
        xs_pow = [mp.mpf(10) ** (4 + 2 * i) for i in range(nt)]
        max_p = 4 + 2 * (nt - 1)
        need_dps = int(60 + max_p * (k_max + 2) + 25 * n)
        with mp.workdps(need_dps):
            eH = mp.mpc(ev)
            shH = self.f_H_shift(h, eH)
            def basis(xv):
                return [xv ** (-kk - j * eH) for (kk, j) in terms]
            pows = [kk + (j + 1) * eH for (kk, j) in terms]
            A = mp.matrix([basis(xv) for xv in xs_pow])
            b = mp.matrix([xv ** 2 * self.g_n_eval(xv, eH, n, h, shH)[n] for xv in xs_pow])
            coeffs = mp.lu_solve(A, b)
            xt = mp.mpf('1000')
            err = abs(sum(coeffs[m] * basis(xt)[m] for m in range(nt)) - xt ** 2 * self.g_n_eval(xt, eH, n, h, shH)[n])
            tail = sum(coeffs[m] * X0 ** (-pows[m]) / pows[m] for m in range(nt))
        with mp.workdps(body_dps):
            sh = self.f_H_shift(h, ev)
            body = self.gl_quad(lambda t: 2 * t ** (3 - 2 * ev) * self.g_n_eval(t * t, ev, n, h, sh)[n],
                                [mp.mpf(0), mp.mpf('0.3'), mp.mpf(1), mp.mpf(3), mp.sqrt(X0)], M_gl)
        return pref * (body + mp.mpc(tail)), float(err)

    def eval_M_n(self, ev, n_M, h=mp.mpf(0), S0=mp.mpf(80), k_max=3, body_dps=40, M_gl=48):
        pref_rho1 = mp.exp(mp.euler * ev) * mp.gamma(1 + ev) * 4 * (1 - ev) / (2 - ev)
        if n_M == 0:
            with mp.workdps(body_dps):
                dmt1 = (self.sigma_S_fast('H', h, ev, M_gl)
                        + self.sigma_S_fast('G0', 0, ev, M_gl)
                        + self.sigma_S_fast('phi1', 0, ev, M_gl))
            return pref_rho1 * dmt1, 0.0

        def m_tot(sv, ee, sh_, Mg):
            return sv * (self.rho_n_exact('H', n_M, sv, ee, h, sh_) * self.sigma_S_fast('H', sv, ee, Mg)
                         + self.rho_n_exact('G0', n_M, sv, ee, h, sh_) * self.sigma_S_fast('G0', sv, ee, Mg)
                         + self.rho_n_exact('phi1', n_M, sv, ee, h, sh_) * self.sigma_S_fast('phi1', sv, ee, Mg))

        terms = [(kk, j) for kk in range(k_max + 1) for j in range(1, n_M + 2)]
        nt = len(terms)
        xs_pow = [mp.mpf(10) ** (3 + mp.mpf(i) * mp.mpf('1.5')) for i in range(nt)]
        max_p = 3 + 1.5 * (nt - 1)
        need_dps = int(65 + max_p * (k_max + 2) + 25 * n_M)
        with mp.workdps(max(90, need_dps)):
            eH = mp.mpc(ev)
            shH = self.f_H_shift(h, eH)
            def basis(sv):
                return [sv ** (-kk - j * eH) for (kk, j) in terms]
            pows = [kk + j * eH for (kk, j) in terms]
            A = mp.matrix([basis(sv) for sv in xs_pow])
            b = mp.matrix([m_tot(sv, eH, shH, M_gl) for sv in xs_pow])
            coeffs = mp.lu_solve(A, b)
            st = mp.mpf('500')
            err = abs(sum(coeffs[m] * basis(st)[m] for m in range(nt)) - m_tot(st, eH, shH, M_gl))
            tail = sum(coeffs[m] * S0 ** (-pows[m]) / pows[m] for m in range(nt))
        with mp.workdps(body_dps):
            sh = self.f_H_shift(h, ev)
            m_P = self.gl_quad(
                lambda t: 2 * t * self.rho_n_exact('phi1', n_M, 1 + t * t, ev, h, sh) * self.sigma_S_fast('phi1', 1 + t * t, ev, 36),
                [mp.mpf(0), mp.mpf('0.3'), mp.mpf(1), mp.mpf('2.5'), mp.sqrt(S0 - 1)], M_gl)
            m_HG = self.gl_quad(
                lambda u: 2 * u * (self.rho_n_exact('H', n_M, 4 + u * u, ev, h, sh) * self.sigma_S_fast('H', 4 + u * u, ev, 36)
                                   + self.rho_n_exact('G0', n_M, 4 + u * u, ev, h, sh) * self.sigma_S_fast('G0', 4 + u * u, ev, 36)),
                [mp.mpf(0), mp.mpf('0.4'), mp.mpf('1.5'), mp.mpf(4), mp.sqrt(S0 - 4)], M_gl)
            m_pole = (self.r0_exact('H', ev, h) ** n_M * self.sigma_S_fast('H', h, ev, 48)
                      + self.r0_exact('G0', ev, 0) ** n_M * self.sigma_S_fast('G0', 0, ev, 48)
                      + self.r0_exact('phi1', ev, 0) ** n_M * self.sigma_S_fast('phi1', 0, ev, 48))
        return pref_rho1 * (m_pole + m_P + m_HG + mp.mpc(tail)), float(err)

    def run_case(self, label, n, h, R, N, X0, S0, k_max, M_gl=48, body_dps=40):
        t0 = time.time()
        mp.mp.dps = 45
        pts = [R * mp.exp(2j * mp.pi * j / N) for j in range(N)]
        gs, ms, dmt_list = [], [], []
        max_g_err, max_m_err = 0.0, 0.0
        for j, ev in enumerate(pts):
            if j > N // 2:
                gs.append(mp.conj(gs[N - j]))
                ms.append(mp.conj(ms[N - j]))
                dmt_list.append(mp.conj(dmt_list[N - j]))
            else:
                gv, ge = self.eval_G_n(ev, n, h, X0, k_max, body_dps=body_dps, M_gl=M_gl)
                mv, me = self.eval_M_n(ev, n - 1, h, S0, k_max, body_dps=body_dps, M_gl=M_gl)
                max_g_err = max(max_g_err, ge)
                max_m_err = max(max_m_err, me)
                gs.append(gv)
                ms.append(mv)
                pref_rho1 = mp.exp(mp.euler * ev) * mp.gamma(1 + ev) * 4 * (1 - ev) / (2 - ev)
                dmt_list.append(mv / pref_rho1)
        out = {
            'label': label, 'loop_order': n + 1, 'n': n, 'h': float(h),
            'R': float(R), 'N': N, 'X0': float(X0), 'k_max': k_max,
            'max_G_fit_err': max_g_err, 'max_M_fit_err': max_m_err,
            'laurent': {}, 'dmt_bare_laurent': {},
        }
        print(f"\n=== {label} (l={n+1}, h={float(h):.6f}, R={float(R)}, N={N}, X0={float(X0)}, k={k_max}, fit_err G={max_g_err:.2e} M={max_m_err:.2e}) ===", flush=True)
        for kk in range(-n, 2):
            lg = sum(gs[j] * pts[j] ** (-kk) for j in range(N)).real / N
            lm = sum(ms[j] * pts[j] ** (-kk) for j in range(N)).real / N
            ld = sum(dmt_list[j] * pts[j] ** (-kk) for j in range(N)).real / N
            out['laurent'][str(kk)] = {'G': float(lg), 'M': float(lm), 'sum': float(lg + lm)}
            out['dmt_bare_laurent'][str(kk)] = float(ld)
            print(f"  eps^{kk:+d}: G={mp.nstr(lg, 14):>18}, M={mp.nstr(lm, 14):>18}, sum={mp.nstr(lg + lm, 15):>19} | dmt={mp.nstr(ld, 12):>16}", flush=True)
        out['elapsed_s'] = round(time.time() - t0, 1)
        print(f"  elapsed {out['elapsed_s']}s", flush=True)
        return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true', help='Run exact benchmarks (l=2, 3 at M_H=0)')
    ap.add_argument('--c43', action='store_true', help='Run l=2,3 benchmarks + l=4 at M_H=0, 125.20, M_t')
    ap.add_argument('--full', action='store_true', help='Run full suite including l=5 at M_H=0, 125.20, M_t')
    ap.add_argument('--out', default=None, help='Output JSON path')
    args = ap.parse_args()
    if not (args.quick or args.c43 or args.full):
        args.quick = True

    mp.mp.dps = 45
    z2 = mp.zeta(2); z3 = mp.zeta(3)
    Cl2 = mp.im(mp.polylog(2, mp.exp(1j * mp.pi / 3)))
    S2 = mp.mpf(4) / (9 * mp.sqrt(3)) * Cl2
    exact_c21_h0 = float(19 - 12 * z2)
    exact_c32_h0 = float(-mp.mpf(6572) / 15 - mp.mpf(4374) / 5 * S2 + mp.mpf(1472) / 15 * z2 + 440 * z3)
    h_phys = (mp.mpf('125.20') / mp.mpf('172.56')) ** 2

    solver = LargeNcSolver()
    res = {
        'benchmarks_exact': {'c2_1_h0': exact_c21_h0, 'c3_2_h0': exact_c32_h0, 'h_phys': float(h_phys),
                             'M_H_GeV': 125.20, 'M_t_GeV': 172.56},
        'cases': {},
    }
    res['cases']['c2_1_h0'] = solver.run_case('2-loop c2_1 (M_H=0)', 1, mp.mpf(0), mp.mpf('0.04'), 10, mp.mpf(50), mp.mpf(50), 3, M_gl=48)
    res['cases']['c3_2_h0'] = solver.run_case('3-loop c3_2 (M_H=0)', 2, mp.mpf(0), mp.mpf('0.04'), 12, mp.mpf(80), mp.mpf(80), 3, M_gl=48)
    print(f"\nBenchmark check:")
    print(f"  c2_1(0) - exact = {res['cases']['c2_1_h0']['laurent']['0']['sum'] - exact_c21_h0:+.3e}  (exact={exact_c21_h0:.15f})")
    print(f"  c3_2(0) - exact = {res['cases']['c3_2_h0']['laurent']['0']['sum'] - exact_c32_h0:+.3e}  (exact={exact_c32_h0:.15f})", flush=True)

    if args.c43 or args.full:
        res['cases']['c2_1_hphys'] = solver.run_case('2-loop c2_1 (M_H=125.20)', 1, h_phys, mp.mpf('0.04'), 10, mp.mpf(50), mp.mpf(50), 3, M_gl=48)
        res['cases']['c2_1_h1'] = solver.run_case('2-loop c2_1 (M_H=M_t)', 1, mp.mpf(1), mp.mpf('0.04'), 10, mp.mpf(50), mp.mpf(50), 3, M_gl=48)
        res['cases']['c3_2_hphys'] = solver.run_case('3-loop c3_2 (M_H=125.20)', 2, h_phys, mp.mpf('0.04'), 12, mp.mpf(80), mp.mpf(80), 3, M_gl=48)
        res['cases']['c3_2_h1'] = solver.run_case('3-loop c3_2 (M_H=M_t)', 2, mp.mpf(1), mp.mpf('0.04'), 12, mp.mpf(80), mp.mpf(80), 3, M_gl=48)
        res['cases']['c4_3_h0'] = solver.run_case('4-loop c4_3 (M_H=0)', 3, mp.mpf(0), mp.mpf('0.04'), 14, mp.mpf(100), mp.mpf(100), 3, M_gl=48)
        res['cases']['c4_3_hphys'] = solver.run_case('4-loop c4_3 (M_H=125.20)', 3, h_phys, mp.mpf('0.04'), 14, mp.mpf(100), mp.mpf(100), 3, M_gl=48)
        res['cases']['c4_3_h1'] = solver.run_case('4-loop c4_3 (M_H=M_t)', 3, mp.mpf(1), mp.mpf('0.04'), 14, mp.mpf(100), mp.mpf(100), 3, M_gl=48)

    if args.full:
        res['cases']['c5_4_h0'] = solver.run_case('5-loop c5_4 (M_H=0)', 4, mp.mpf(0), mp.mpf('0.05'), 16, mp.mpf(80), mp.mpf(80), 2, M_gl=48)
        res['cases']['c5_4_hphys'] = solver.run_case('5-loop c5_4 (M_H=125.20)', 4, h_phys, mp.mpf('0.05'), 16, mp.mpf(80), mp.mpf(80), 2, M_gl=48)
        res['cases']['c5_4_h1'] = solver.run_case('5-loop c5_4 (M_H=M_t)', 4, mp.mpf(1), mp.mpf('0.05'), 16, mp.mpf(80), mp.mpf(80), 2, M_gl=48)

    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, 'w') as f:
            json.dump(res, f, indent=2)
        print(f"\nSaved {args.out}", flush=True)


if __name__ == '__main__':
    main()
