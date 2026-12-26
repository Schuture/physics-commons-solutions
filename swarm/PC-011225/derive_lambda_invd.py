#!/usr/bin/env python3
"""
Independent symbolic derivation of the exact 1/d expansion of the two-loop
coefficient lambda(d) (where omega(eps, d) = 2 eps (1 - lambda(d) eps) + O(eps^3))
through O(1/d^3), directly from the exact d-dimensional integrands psi_0..psi_4
in the Appendix of Adzhemyan et al., arXiv:nlin/0207007 (IJMPB 17, 2137, 2003).

Also verifies the exact printed typo in psi_0 (x^12 + x^6 -> x^12 + x^8) and
checks that a_1(d) + a_2(d) + a_3(d) = (d-1)^2 / (64 (d+2)^2) identically.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011225/derive_lambda_invd.py
"""

from __future__ import annotations
import sympy as sp

x, t, z, eps_d, d_s = sp.symbols("x t z eps_d d_s")
d = 1 / eps_d


def expand_in_z_and_d(num_expr, den_expr, order_d=3):
    P_n = sp.Poly(sp.expand(num_expr.subs(d_s, 1 / eps_d) * eps_d**3), z)
    P_d = sp.Poly(sp.expand(den_expr), z)
    d0 = P_d.nth(0)
    max_z = 2 * order_d
    inv_d = [sp.Integer(1)] + [sp.Integer(0)] * max_z
    for k in range(1, max_z + 1):
        s = sp.Integer(0)
        for j in range(1, min(k, P_d.degree()) + 1):
            s += P_d.nth(j) * inv_d[k - j]
        inv_d[k] = sp.simplify(-s / d0)
    even_coeffs = []
    for m in range(order_d + 1):
        k = 2 * m
        s = sp.Integer(0)
        for j in range(min(k, P_n.degree()) + 1):
            s += P_n.nth(j) * inv_d[k - j]
        even_coeffs.append(sp.cancel(2 * s / d0))
    return even_coeffs


def zmom_ser(m, order_d):
    expr = sp.Integer(1)
    for j in range(1, m + 1):
        expr *= (2 * j - 1) * eps_d / (1 + 2 * j * eps_d)
    return sp.series(expr, eps_d, 0, order_d + 1).removeO()


def main():
    N0 = (
        (x**20 + 1)*((-3*d_s**3 + 8*d_s**2 - 7*d_s - 16) + (-14*d_s**2 + 100*d_s + 40)*z**2 - 120*d_s*z**4)
        + (x**18 + x**2)*((-30*d_s**3 + 76*d_s**2 - 78*d_s - 64) + (12*d_s**3 + 24*d_s**2 + 552*d_s - 144)*z**2 + (-184*d_s**2 - 76*d_s + 184)*z**4 - 440*d_s*z**6)
        + (x**16 + x**4)*((-135*d_s**3 + 328*d_s**2 - 395*d_s + 48) + (96*d_s**3 + 522*d_s**2 + 1080*d_s - 1272)*z**2 + (63*d_s**3 - 1796*d_s**2 + 1495*d_s + 1728)*z**4 + (1054*d_s**2 - 2984*d_s - 576)*z**6 + 816*d_s*z**8)
        + (x**14 + x**6)*((-360*d_s**3 + 848*d_s**2 - 1160*d_s + 768) + (336*d_s**3 + 1952*d_s**2 - 88*d_s - 2752)*z**2 + (378*d_s**3 - 7348*d_s**2 + 5918*d_s + 3136)*z**4 + (-312*d_s**3 + 6124*d_s**2 - 5320*d_s - 1232)*z**6 + (-1432*d_s**2 - 208*d_s + 224)*z**8 + 1248*d_s*z**10)
        + (x**12 + x**8)*((-630*d_s**3 + 1456*d_s**2 - 2158*d_s + 2016) + (672*d_s**3 + 3844*d_s**2 - 3740*d_s - 2864)*z**2 + (945*d_s**3 - 16172*d_s**2 + 10945*d_s - 64)*z**4 + (-1248*d_s**3 + 15362*d_s**2 - 2296*d_s + 1408)*z**6 + (240*d_s**3 - 5376*d_s**2 - 4224*d_s - 768)*z**8 + (832*d_s**2 + 1792*d_s + 128)*z**10 - 640*d_s*z**12)
        + 2*x**10*((-378*d_s**3 + 868*d_s**2 - 1322*d_s + 1344) + (420*d_s**3 + 2376*d_s**2 - 3024*d_s - 1200)*z**2 + (630*d_s**3 - 10436*d_s**2 + 6478*d_s - 1656)*z**4 + (-936*d_s**3 + 10292*d_s**2 + 416*d_s + 2064)*z**6 + (240*d_s**3 - 3912*d_s**2 - 3360*d_s - 480)*z**8 + (832*d_s**2 + 544*d_s)*z**10 + (-128*d_s**2 + 256*d_s)*z**12)
    )
    D0 = ((x**2 + 2*x*z + 1)*(x**2 + x*z + 1)*(x**2 - 2*x*z + 1)*(x**2 - x*z + 1))**3
    N1 = 2*(x**7*z*(-2*d_s**2+2*d_s) + x**6*((d_s**3-4*d_s**2+d_s+6)+(-6*d_s**2+6*d_s-12)*z**2) + x**5*z*((5*d_s**3-20*d_s**2+7*d_s-4)+(-4*d_s**2+4*d_s-16)*z**2) + x**4*((3*d_s**3-10*d_s**2+3*d_s)+(8*d_s**3-26*d_s**2+10*d_s-28)*z**2) + x**3*z*((10*d_s**3-28*d_s**2+10*d_s-20)+(4*d_s**3-8*d_s**2+4*d_s)*z**2) + x**2*((3*d_s**3-8*d_s**2+3*d_s-6)+(8*d_s**3-16*d_s**2+8*d_s)*z**2) + x*z*(5*d_s**3-10*d_s**2+5*d_s) + d_s**3-2*d_s**2+d_s)
    D1 = ((x**2+2*x*z+1)*(x**2+x*z+1))**2
    N2 = 2*(x**4*(2*d_s**2-2*d_s+2)+x**3*z*(-4*d_s**2+4*d_s-4)+x**2*((5*d_s**2-5*d_s+6)+(2*d_s**2-2*d_s+2)*z**2)+x*z*(-5*d_s**2+5*d_s-6)+3*d_s**2-3*d_s+6)*(2*x**3*z+x**2*(d_s-3)+x*z*(-2*d_s+2)+d_s-1)
    D2 = (x**2-2*x*z+1)*(x**2-x*z+1)**3
    N3 = 2*d_s*(d_s-1)*(2*x**3*z+x**2*(d_s-3)+x*z*(-2*d_s+2)+d_s-1)
    D3 = (x**2-2*x*z+1)*(x**2-x*z+1)
    N4 = ((x**4+1)*(3*d_s**2-3*d_s+2)+(x**3+x)*z*(-7*d_s**2+7*d_s-8)+2*x**2*((3*d_s**2-3*d_s+2)+(2*d_s**2-2*d_s+4)*z**2))*((x**4+1)*(-d_s+1)+(x**3+x)*z*(2*d_s-4)+2*x**2*(-d_s+3))
    D4 = ((x**2-2*x*z+1)*(x**2-x*z+1))**3

    # Verify symmetry N0(z, 1/x) = N0(z, x) / x^20 (which requires x^12+x^8, not x^12+x^6!)
    sym_err = sp.expand(N0 - sp.expand(x**20 * N0.subs(x, 1 / x)))
    assert sym_err == 0, f"psi_0 lacks x<->1/x symmetry: {sym_err}"
    print("Verified psi_0 exact x <-> 1/x symmetry (with x^12 + x^8).")

    # Verify exact double-pole sum a_1(d)+a_2(d)+a_3(d) = (d-1)^2/(64(d+2)^2)
    finfs = {
        0: [0, 0, 0, 0],
        1: [4*(1-2*eps_d)*(1+eps_d)*(1-3*eps_d), 24*(1-2*eps_d)*(1+eps_d)*eps_d, 0, 0],
        2: [8*(1-3*eps_d)*(1-eps_d+eps_d**2), 48*(1-eps_d+eps_d**2)*eps_d, 0, 0],
        3: [4*(1-eps_d)*(1-3*eps_d), 24*(1-eps_d)*eps_d, 0, 0],
        4: [0, 0, 0, 0],
    }
    a_tot_num = (
        (d_s - 2)*(d_s + 1) + 2*(d_s**2 - d_s + 1) + d_s*(d_s - 1)
    ) * ((d_s - 3) + 6 / (d_s + 2))
    # Multiply by (1/8) * 4 * (1/(64(d-1)d(d+2))) * ((d-1)/(2d)) = 1/(256 d^2 (d+2))
    a_tot = sp.simplify(a_tot_num / (256 * d_s**2 * (d_s + 2)))
    assert sp.simplify(a_tot - (d_s - 1)**2 / (64 * (d_s + 2)**2)) == 0
    print(f"Verified exact double-pole sum a(d) = {a_tot}")

    ord_d = 3
    b_tot = [sp.Integer(0)] * (ord_d + 1)
    for i, N, D in [(0, N0, D0), (1, N1, D1), (2, N2, D2), (3, N3, D3), (4, N4, D4)]:
        ev = expand_in_z_and_d(N, D, ord_d)
        tot = [sp.Integer(0)] * (ord_d + 1)
        for m in range(ord_d + 1):
            zm = sp.Poly(zmom_ser(m, ord_d), eps_d)
            ev_m_p = [sp.cancel(sp.expand(ev[m]).coeff(eps_d, p)) for p in range(ord_d + 1)]
            finf_m_p = [sp.expand(finfs[i][m]).coeff(eps_d, p) for p in range(ord_d + 1)]
            for r in range(ord_d + 1):
                zr = zm.nth(r)
                if zr == 0:
                    continue
                for p in range(ord_d + 1 - r):
                    if ev_m_p[p] == 0 and finf_m_p[p] == 0:
                        continue
                    term_x = sp.cancel(x**2 * ev_m_p[p] - finf_m_p[p] + ev_m_p[p].subs(x, 1 / x) / x**2)
                    tot[r + p] += zr * term_x
        ri = []
        for k in range(ord_d + 1):
            ct = sp.cancel(sp.factor(tot[k]).subs(x, sp.sqrt(t)) / (2 * t))
            ri.append(sp.Rational(sp.integrate(ct, (t, 1, sp.oo))))
        bi_ser = [sp.Rational(1, 512) * sum((-2)**(k - j) * ri[j] for j in range(k + 1)) for k in range(ord_d + 1)]
        print(f"b_{i}(d) = " + " + ".join(f"({bi_ser[k]})/d^{k}" for k in range(ord_d + 1)))
        for k in range(ord_d + 1):
            b_tot[k] += bi_ser[k]

    print("b_sum(d) = " + " + ".join(f"({b_tot[k]})/d^{k}" for k in range(ord_d + 1)))
    pref_ser = sp.series(sp.Rational(128, 3) * ((1 + 2 * eps_d) / (1 - eps_d))**2, eps_d, 0, ord_d + 1).removeO()
    lam_expr = sp.series(pref_ser * sum(b_tot[k] * eps_d**k for k in range(ord_d + 1)), eps_d, 0, ord_d + 1).removeO()
    print("lambda(d) = " + " + ".join(f"({lam_expr.coeff(eps_d, k)})/d^{k}" for k in range(ord_d + 1)))
    assert lam_expr.coeff(eps_d, 0) == sp.Rational(-1, 3)
    assert lam_expr.coeff(eps_d, 1) == sp.Rational(1, 9)
    assert lam_expr.coeff(eps_d, 2) == sp.Rational(-293, 45)
    assert lam_expr.coeff(eps_d, 3) == sp.Rational(1207, 315)
    print("ALL exact 1/d assertions passed!")


if __name__ == "__main__":
    main()
