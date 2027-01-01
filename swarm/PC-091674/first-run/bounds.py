#!/usr/bin/env python3
"""Rational finite-order lower and upper bounds. See CERTIFICATES.md."""
import argparse
from fractions import Fraction as F
from math import ceil, factorial, lcm
import json
from camera_factor import camera_entry
from receiver import (ZERO, ONE, chebyshev_power, invert, legendre_row,
                      linear_combination, make_design, upper_sqrt)


def bareiss_solve(a, b):
    """Exact positive definite system, fraction-free Gaussian elimination."""
    n = len(b)
    rows = []
    for x, y in zip(a, b):
        row = x+[y]
        den = lcm(*(t.denominator for t in row))
        rows.append([t.numerator*(den//t.denominator) for t in row])
    divisor = 1
    for k in range(n):
        diagonal = rows[k][k]
        assert diagonal > 0
        for i in range(k+1, n):
            h = rows[i][k]
            for j in range(k+1, n+1):
                rows[i][j], r = divmod(rows[i][j]*diagonal-h*rows[k][j], divisor)
                assert r == 0
        divisor = diagonal
    z = [ZERO]*n
    for k in range(n-1, -1, -1):
        z[k] = F(rows[k][n]-sum(rows[k][i]*z[i] for i in range(k+1, n)), rows[k][k])
    assert all(sum(x*y for x, y in zip(row, z)) == t for row, t in zip(a, b))
    return z


def h(j):
    return ONE if j == 0 else F(1, 2)


def multiplier(i, j, m):
    """Integral of T_i T_j T_m against the arcsine probability law."""
    return (int(i+j == m)+int(abs(i-j) == m))*h(m)/2


def quantum_lower(m, delta, tau, degree=None):
    """Purification derivative at the midpoint, bounded over a full prior."""
    delta, tau = F(delta), F(tau)
    k = (m+1)//2
    L = k+6 if degree is None else degree
    assert m >= 1 and L >= k
    idx = range(L+1)
    # c[i][l] is the coefficient of (-it)^l T_i(u) in the Taylor kernel.
    c = [[delta**l/factorial(l)*chebyshev_power(l, i) for l in idx] for i in idx]
    pupil = [[ZERO if (j-i) % 2 else F((-1)**(abs(j-i)//2), i+j+1)
              for j in idx] for i in idx]
    gram = change_basis(c, pupil)
    r = [[multiplier(i, j, m) for j in idx] for i in idx]
    # D = H/2 + skew. Its bilinear entries in the T basis are F_ij.
    initial = [[t/2 for t in row] for row in r]
    pairs = [(i, j) for i in idx for j in range(i+1, L+1) if (i+j-m) % 2 == 0]

    def gradient(f, i, j):
        return (sum(gram[i][a]*f[a][j] for a in idx)/h(j) -
                sum(gram[j][a]*f[a][i] for a in idx)/h(i))

    def entry(i, j, a, b):
        return ((gram[i][a]*(b == j)-gram[i][b]*(a == j))/h(j)
                -(gram[j][a]*(b == i)-gram[j][b]*(a == i))/h(i))

    system = [[entry(i, j, a, b) for a, b in pairs] for i, j in pairs]
    rhs = [-gradient(initial, i, j) for i, j in pairs]
    solution = bareiss_solve(system, rhs)
    f = [row[:] for row in initial]
    for (i, j), x in zip(pairs, solution):
        f[i][j] += x
        f[j][i] -= x
    assert all(f[i][j]+f[j][i] == r[i][j] for i in idx for j in idx)
    # Set F_ij=0 for i<=L<j by a further finite skew block.
    skew_sq = sum((f[i][j]-initial[i][j])**2/(h(i)*h(j)) for i in idx for j in idx)
    skew_sq += sum(multiplier(i, j, m)**2/(2*h(i)*h(j))
                   for i in idx for j in range(L+1, L+m+1))
    value = sum(f[i][j]*gram[i][a]*f[a][j]/h(j)
                for i in idx for j in idx for a in idx)
    error = delta**(L+1)/factorial(L+1)*(F(1, 2)+upper_sqrt(skew_sq))
    info = 5*(upper_sqrt(value)+error)**2
    beta_sq = (2*m+1)*(legendre_row(m, m+1)[m]/2)**2
    lower = max(0, ceil((beta_sq/tau**2-10)/info))
    return dict(necessary=lower, degree=L, taylor_norm_squared=value,
                error=error, skew_norm_squared=skew_sq, fisher_bound=info,
                target_slope_squared=beta_sq, bilinear=f)


def change_basis(rows, metric):
    """Return rows * metric * rows-transposed."""
    mid = [linear_combination(row, metric) for row in rows]
    return [[sum((x*y for x, y in zip(a, b) if x and y), ZERO) for b in rows] for a in mid]



def frequency_expansion(delta, degree):
    """H_j polynomials without the common i^j for nonzero j.
    Uses E_mu[T_j] as the coordinates on the object."""
    idx = range(degree+1)
    return [[(2*delta)**l/factorial(l)*(-1)**(abs(l-j)//2)*chebyshev_power(l, j)
             for l in idx] for j in idx]


def metric(variables, M0, M1, M2=ZERO):
    """Metric on Taylor polynomials with the common i^j retained implicitly."""
    def cell(i, j):
        if (i-j) % 2:
            return ZERO
        if i*j:
            a, b = camera_entry(i, j)
        else:
            a = 2*F(i == j)
            b = ZERO
        l = i+j
        g = F(4, (l+1)*(l+2)*(l+3))
        return M0*a+M1*b+M2*g

    idx = range(len(variables[0]))
    raw = change_basis(variables, [[cell(i, j) for j in idx] for i in idx])
    return [[ZERO if (i-j) % 2 else x*(-1)**(abs(i-j)//2)
             for j, x in enumerate(row)] for i, row in enumerate(raw)]


def fourier_remainder(delta, degree, c0, c1):
    """Return bounds on weighted derivative and unweighted residual norms."""
    eps = (2*delta)**(degree+1)/factorial(degree+1)
    return ((degree+2)*eps*upper_sqrt(2*c0+4*c1), eps*upper_sqrt(F(2)))


def camera_lower(m, delta, tau, degree=None):
    delta, tau = F(delta), F(tau)
    L = 2*m+8 if degree is None else degree
    assert L >= m >= 1 and 0 < delta <= F(1, 4)
    # Inverse midpoint density. Compare with a width 2*Delta/3.
    z = 2*delta/3
    c0 = (1-z/(1+z**2/2))/2
    c1 = (1+2*z**2)/(4*z*(1+z**2/2-z**4/8))-F(1, 2)
    variables = frequency_expansion(delta, L)[:m+1]
    derivative = metric(variables, c0, c1)
    base = metric(variables, ZERO, ZERO, ONE)
    # Choose h = sum b_j T_j, b_m=1, to reduce camera sensitivity.
    relevant = list(range(1 if m % 2 else 2, m+1, 2))

    def combined(i, j):
        return derivative[i][j]+3*m*base[i][j]

    small = relevant[:-1]
    bsmall = bareiss_solve([[combined(i, j) for j in small] for i in small],
                           [-combined(i, m) for i in small])
    b = [ZERO]*(m+1)
    b[m] = ONE
    for j, x in zip(small, bsmall):
        b[j] = x
    H = sum(abs(x) for x in b)
    # The Fourier function of h*nu has coordinate b_j/2 at degree j.
    coeff = [x/2 for x in b]
    err_d, err_g = fourier_remainder(delta, L, c0, c1)
    dnorm = upper_sqrt(change_basis([coeff], derivative)[0][0])+H*err_d
    gnorm = upper_sqrt(change_basis([coeff], base)[0][0])+H*err_g
    chi = (dnorm+delta/z*gnorm)**2/(1-delta**2)
    fisher_bound = F(5, 4)*chi
    beta_sq = (2*m+1)*sum(a*y for a, y in zip(legendre_row(m, m+1), coeff))**2
    lower = max(0, ceil((beta_sq/tau**2-10*H**2)/fisher_bound))
    return dict(necessary=lower, degree=L, b=b, sup=H, chi_upper=chi,
                fisher_bound=fisher_bound, target_slope_squared=beta_sq)


def camera_upper(m, delta, tau, degree=None):
    delta, tau = F(delta), F(tau)
    L = 2*m+8 if degree is None else degree
    assert L >= m >= 1 and 0 < delta <= F(1, 4)
    t = delta/2
    z = 2*t/(1-t*t)
    radical = (1+t*t)/(1-t*t)
    assert 1+z*z == radical**2
    r = (radical-z)**2
    c0, c1 = (1-r)/(4*z*radical), r/(4*z*radical)
    variables = frequency_expansion(delta, L)
    gram = metric(variables, c0, c1)
    target = [legendre_row(j, m+1) for j in range(1, m+1)]
    K = [row[1:m+1] for row in gram[1:m+1]]
    inv = invert(K)
    assert all(sum(x*y for x, y in zip(K[i], inv[j])) == (i == j)
               for i in range(m) for j in range(m))
    W = [linear_combination(row[1:], inv) for row in target]
    expected = [linear_combination(w, gram[1:m+1]) for w in W]
    assert all(y[1:m+1] == x[1:] for x, y in zip(target, expected))
    const = [x[0]-y[0] for x, y in zip(target, expected)]
    row_sq = [sum(x*y for x, y in zip(w, row[1:])) for w, row in zip(W, target)]
    err, _ = fourier_remainder(delta, L, c0, c1)
    bias = [sum(abs(x) for x in y[m+1:])+upper_sqrt(r2)*err
            for y, r2 in zip(expected, row_sq)]
    bias_sq = sum((2*j+3)*x*x for j, x in enumerate(bias))
    # A uniform upper bound on pi*w_z*p_mu, splitting at |x|=3/2.
    noise = max(F(64, 25), 2/(1-2*delta/3)**2)
    variance = noise*sum((2*j+3)*x for j, x in enumerate(row_sq))
    if bias_sq >= tau**2:
        raise ValueError("camera bias certificate too large, increase Taylor degree")
    n = ceil(variance/(tau**2-bias_sq))
    assert bias_sq+variance/n <= tau**2
    return dict(sufficient=n, degree=L, z=z, bias_squared=bias_sq,
                variance_numerator=variance, P_weights=W, P_const=const,
                filters=variables[1:m+1])



def bounds(m, delta, tau):
    a = quantum_lower(m, delta, tau)
    b = make_design(m, delta, tau)
    c = camera_lower(m, delta, tau)
    d = camera_upper(m, delta, tau)
    assert a["necessary"] <= b["sufficient_n"]
    assert c["necessary"] <= d["sufficient"]
    return dict(quantum_lower=a, quantum_upper=b, camera_lower=c, camera_upper=d)


def summary(m, delta, tau, result):
    al = result["quantum_lower"]["necessary"]
    au = result["quantum_upper"]["sufficient_n"]
    dl = result["camera_lower"]["necessary"]
    du = result["camera_upper"]["sufficient"]
    return (m, delta, tau, al, au, dl, du, dl//au)


HEADER = "m,Delta,tau,Q_lower,Q_upper,D_lower,D_upper,minimum_D_over_Q_rounded_down"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int, nargs="?", default=6)
    parser.add_argument("delta", type=F, nargs="?", default=F(1, 4))
    parser.add_argument("--tau", type=F, default=F(1, 10))
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--full", action="store_true", help="exact JSON for one m")
    group.add_argument("--through", action="store_true", help="all orders from 1 to m")
    args = parser.parse_args()
    if args.m < 1 or not 0 < args.delta <= F(1, 4) or not 0 < args.tau <= F(1, 10):
        parser.error("use m >= 1, 0 < delta <= 1/4, 0 < tau <= 1/10")
    if args.full:
        print(json.dumps(bounds(args.m, args.delta, args.tau), default=str, indent=2))
        return
    print(HEADER)
    for m in range(1 if args.through else args.m, args.m+1):
        print(*summary(m, args.delta, args.tau, bounds(m, args.delta, args.tau)), sep=",")


if __name__ == "__main__":
    main()

