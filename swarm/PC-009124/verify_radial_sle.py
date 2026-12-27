#!/usr/bin/env python3
"""Reproduce the algebra and numerical diagnostics in PC-009124.

Run with Python 3, NumPy and SymPy. The assertions check identities and selected
examples. They do not verify the stochastic or geometric arguments.
"""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from collections import defaultdict
from fractions import Fraction as Q
import math

import numpy as np
import sympy as sp


def check_cardy():
    print("Section 3.  Radial BPZ and the two rows")
    a, b, c = z = sp.symbols("x1 x2 x3", real=True)
    # x_j = cot(theta_j/2). The common rotation differentiates all angles.
    def theta(f):
        return -sum((1+x*x)*sp.diff(f, x) for x in z)/2

    def radial(f):
        return -sum(x*(1+x*x)*sp.diff(f, x) for x in z)/2

    # e^(i theta_j) = (x_j + i)/(x_j - i)
    e1, e2, e3 = [(x + sp.I)/(x - sp.I) for x in z]
    cross = (e1-1)*(e2-e3)/((e1-e2)*(1-e3))
    u = (c-b)/(a-b)
    assert sp.cancel(cross-u) == 0
    du = sp.cancel(theta(u))
    assert sp.cancel(du-u*(a-c)/2) == 0
    assert sp.cancel(theta(du)/du + c) == 0
    assert sp.cancel(radial(u)/du-(a+b+c)) == 0
    gpp_gp = -sp.Rational(2, 3)*(1-2*u)/(u*(1-u))
    C_B = sp.cancel((gpp_gp*du+theta(du)/du)/2)
    B3 = sp.cancel(du**3/(u**2*(1-u)**2))
    assert sp.cancel(C_B+(a+b+c)/6) == 0
    assert sp.cancel(B3+(a-b)*(a-c)*(b-c)/8) == 0
    assert sp.cancel(radial(u)+6*C_B*du) == 0
    print("  BPZ residual = 0, C/B =", C_B, "and B^3 =", sp.factor(B3))

    # At the box centers s*x_j tends to 0, -2, -2/c_l respectively.
    vals = []
    for k in (2, 4):
        limiting = {a: 0, b: -2, c: -2*k}
        B = -sp.real_root(-B3.subs(limiting), 3)
        vals.append((B, C_B.subs(limiting)))
    (B1, r1), (B2, r2) = vals
    det = sp.simplify(B1*B2*(r2-r1))
    assert (r1, r2) == (1, sp.Rational(5, 3))
    assert sp.simplify(det-4*sp.root(3, 3)/3) == 0
    assert Q(1, 8)*2/Q(9, 16)**2 == Q(64, 81)
    print(f"  scaled limits of C/B = {r1}, {r2}, determinant = {det} ({float(det):.6f})")

    # Diagnostic grid only. Shared first two perturbations, independent third ones.
    for name, first, lo, hi in [("small", math.pi, 1e-4, math.pi/2),
                                ("large", math.pi/2, math.pi/2, math.pi)]:
        def row(x, y, t):
            return ((x-y)*(x-t)*(y-t))**(1/3)/2, -(x+y+t)/6
        mn, count = math.inf, 0
        for s in np.geomspace(lo, hi, 200):
            for i, j, k, l in np.ndindex(3, 3, 3, 3):
                x = s/math.tan((first+(i-1)*s/16)/2)
                y = -s/math.tan((1-(j-1)/16)*s/2)
                p = -s/math.tan((1/2-(k-1)/16)*s/2)
                t = -s/math.tan((1/4-(l-1)/16)*s/2)
                assert x > y > p > t and p-t >= 64/81
                h1, r1 = row(x, y, p)
                h2, r2 = row(x, y, t)
                mn = min(mn, h1*h2*(r2-r1))
                count += 1
        print(f"  {name} sampled minimum of s^3 |det| = {mn:.6f} ({count} cases)")


def check_mixture(blocks):
    """Enumerate the exit mixture and the conditional resampling of whole blocks.

    Mock records contain a centered increment, a duration and a label. Two or
    more records may have the same increment but must retain their own masses.
    """
    assert sum(blocks.values()) == 1
    p = defaultdict(Q)
    for record, prob in blocks.items():
        p[record[0]] += prob
    m = sum(x*px for x, px in p.items() if x > 0)
    assert m == sum(-x*px for x, px in p.items() if x < 0)
    exit_law = defaultdict(Q)
    total = p.get(0, Q(0))
    exit_law[0] = total
    mean_time = Q(0)
    for x, px in p.items():
        for y, py in p.items():
            if not x < 0 < y:
                continue
            a, b = -x, y
            w = (a+b)*px*py/m
            total += w
            exit_law[x] += w*b/(a+b)
            exit_law[y] += w*a/(a+b)
            mean_time += w*a*b  # E_0 exit time from (-a,b)
    assert total == 1
    assert all(exit_law[x] == px for x, px in p.items())
    assert mean_time == sum(x*x*px for x, px in p.items())
    recovered = {r: exit_law[r[0]]*prob/p[r[0]] for r, prob in blocks.items()}
    assert recovered == blocks
    return mean_time


def check_clock():
    print("Section 5.  Conditional block law, cumulative clock, prefix and modulus")
    # Failure of a cut made at six times elapsed capacity. All time
    # coefficients below are in units of q^2. P(exit > u) >= 1 - u.
    s, t, u = Q(1, 2), Q(3, 2), Q(3, 4)
    assert (s+t)/2 == 1 and max(s, t)/6 <= 2
    bias = -(u-s)*(1-u)/2
    assert bias == -Q(1, 32)
    print(f"  old splice example, mean at time 3q^2/2 at most {bias} times q")
    # A nonsymmetric law with an atom at zero and two distinct records at -1.
    blocks = {(-3, 2, "a"): Q(1, 10), (-1, 3, "b"): Q(1, 10),
              (-1, 1, "c"): Q(1, 10), (0, 1, "d"): Q(3, 10),
              (1, 2, "e"): Q(3, 10), (2, 1, "f"): Q(1, 10)}
    for law in [blocks, {(0, 3, "g"): Q(1)}, {(-2, 2, "h"): Q(1, 3),
                                                 (1, 3, "i"): Q(2, 3)}]:
        print(f"  {len(law)} records recovered exactly, E[L] = E[X^2] = {check_mixture(law)}")
    # Symbolic exit moments: u''/2=-1, v''/2=-2u and zero boundary data.
    z, d = sp.symbols("z d", real=True)
    u = d**2-z**2
    v = (5*d**4-6*d*d*z*z+z**4)/3
    assert sp.diff(u, z, 2)/2 == -1 and sp.simplify(sp.diff(v, z, 2)/2 + 2*u) == 0
    for y in (-d, d):
        assert u.subs(z, y) == v.subs(z, y) == 0
    # Var clock <= 2*(3q)^2 E[L], E[L] <= 7 E[d], sum E[d] <= 2T.
    normal, capacity = 2*3**2*7*2, 6**2*2*2
    assert (normal, capacity, normal+capacity) == (252, 144, 396)
    print(f"  clock variance coefficients {normal} + {capacity} = {normal+capacity}")
    # On a bridge of duration h the increment in Lambda - 6t is zero.
    L, t, h, b1, a1 = sp.symbols("L t h b a")
    assert sp.expand((L+6*h)-6*(t+h)-(L-6*t)) == 0
    assert sp.expand((L-b1)+6*(a1-t)+(b1-6*a1)-(L-6*t)) == 0
    # Brownian modulus tail in deterministic windows of length 2H.
    assert Q(8**2, 16) == 4
    assert Q(1, 16)-2*Q(1, 64) == Q(1, 32)
    c_disc = Q(1, 64**2*6*32)
    assert c_disc == Q(1, 786432)
    print(f"  displacement margin = 1/32, c_disc = {c_disc}, window exponent = 4")


def check_derivative():
    print("Section 6.  Backward radial martingale and derivative bound")
    a, y, k, nu = sp.symbols("a y k nu", real=True)
    D = sp.cosh(a)-sp.cos(y)
    Z = sp.exp(-a+sp.I*y)
    zratio = (Z+1)/(Z-1)
    def realpart(f):
        return (f + f.subs(y, -y))/2
    def imagpart(f):
        return (f - f.subs(y, -y))/(2*sp.I)
    def zero(f):
        assert sp.simplify(f.rewrite(sp.exp)) == 0
    zero(realpart(zratio)+sp.sinh(a)/D)
    zero(imagpart(zratio)+sp.sin(y)/D)
    derivative = -(sp.cosh(a)*sp.cos(y)-1)/D**2
    zero(realpart(-2*Z/(Z-1)**2)-derivative)

    lam, mu, c0 = nu*(2+k/2-k*nu/2), -k*nu**2/2, k*nu**2/2-nu
    f = mu*sp.log(sp.sinh(a))+nu*sp.log(D)
    log_drift = (c0+lam*derivative + sp.diff(f, a)*sp.sinh(a)/D
                 -sp.diff(f, y)*sp.sin(y)/D + k*sp.diff(f, y, 2)/2)
    zero(log_drift+k*sp.diff(f, y)**2/2)
    subs = {k: 6, nu: sp.Rational(5, 9)}
    lv, mv, cv = [x.subs(subs) for x in (lam, mu, c0)]
    r = -(mv+2*subs[nu])/2
    assert (lv, mv, cv, r) == tuple(sp.Rational(x, 27) for x in (50, -25, 10)) + (sp.Rational(-5, 54),)
    print(f"  drift of M = 0, lambda = {lv}, mu = {mv}, c0 = {cv}, r = {r}")

    A, B = sp.symbols("A B", nonnegative=True)
    D = A+B
    P = sp.expand(A*(A+2)+(6*subs[nu]-1+3*(r-1))*B*(2-B)+3*(1-B)*D)
    excess = sp.expand(P-sp.Rational(10, 9)*D+4*D**2)
    assert excess == 5*A**2+5*A*B+35*A/9+35*B**2/18
    c1, c2 = -r*sp.Rational(10, 9), -4*r
    assert c2 == cv and c1/(-r) == sp.Rational(10, 9)
    assert (r-1)/r == sp.Rational(59, 5)
    print("  tilted drift polynomial =", P)
    print(f"  excess = {excess}, ODE rate = {c1/(-r)}")
    # D >= cosh(a)-1 and sinh(a)^2=(cosh(a)-1)(cosh(a)+1).
    assert -subs[nu]-r == mv/2 and lv == -2*mv
    assert 2**(25/54) < 2
    union = lv*sp.Rational(99, 100)-2*r-2
    assert union == sp.Rational(1, 54) > sp.Rational(1, 60)
    assert 48*2**0.01 < 50
    assert 15360//(2*6*16**2) == Q(15360, 2*6*16**2) == 5
    def koebe(t):
        return (1+t)/(1-t)**3
    assert koebe(Q(1, 8)) < 2 and koebe(Q(1, 2)) == 12
    print(f"  moment conversion bound = 2^(25/54) = {2**(25/54):.6f}, grid exponent = {union}")


def check_transfer():
    print("Sections 7-8 and appendix. Exponents")
    one = Q(1, 3) - Q(1, 100)
    three = Q(3, 10)
    assert one-Q(1, 100) >= three
    ell, b = Q(1, 16), Q(1, 32)
    tip_costs = (three*(ell-b), -2+(1-ell)*Q(5, 2), -ell+(1-ell)*three)
    assert tip_costs == (Q(3, 320), Q(11, 32), Q(7, 32))
    tail = Q(1, 128)
    assert min(tip_costs) > tail
    # Comparison and smoothness losses in units of r_0.
    p = Q(1, 4)
    scale = min(p/100, 1-2*p)
    power, der, failure = scale*b, p/60, scale*tail
    assert (power, der, failure) == (Q(1, 12800), Q(1, 240), Q(1, 51200))
    u_disk = min(power, der, failure)/2
    assert u_disk == Q(1, 102400)
    assert Q(1, 48*80*400) < Q(1, 1000)
    radial = Q(1, 8)
    prob = -radial + (1-radial)*three
    assert prob == Q(11, 80) and min(prob, radial) > Q(1, 10)
    print("  tip costs:", ", ".join(map(str, tip_costs)), "vs", tail)
    print(f"  disk error {power}, derivative {der}, tip failure {failure}, u_D {u_disk} times r_0")
    print(f"  circle error {radial}, failure {prob}, stopped power 1/10 times lambda")


def euler_maruyama():
    print("Euler-Maruyama diagnostic only, under Q (seed 42)")
    rng = np.random.default_rng(42)
    dt = 2e-4
    a, y = np.full(1500, 0.05), np.zeros(1500)
    for j in range(1, 5001):
        D = np.cosh(a)-np.cos(y)
        da = dt*np.sinh(a)/D
        dy = dt*(7/3)*np.sin(y)/D-math.sqrt(6*dt)*rng.standard_normal(len(y))
        a += da
        y += dy
        if j in (250, 500, 1250, 2500, 5000):
            t = j*dt
            est = math.exp(-10*t/27)*np.mean((np.cosh(a)-np.cos(y))**(-5/54))
            bound = (0.9/t)**(5/54)
            print(f"  t={t:.2f}  g_est={est:.5f}  bound={bound:.5f}  ratio={est/bound:.3f}")


if __name__ == "__main__":
    check_cardy()
    check_clock()
    check_derivative()
    check_transfer()
    euler_maruyama()
    print("All algebraic and finite-example checks passed.")
