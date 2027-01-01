#!/usr/bin/env python3
"""Verify the three-mode bench specification in BENCH.md."""
from fractions import Fraction as F
from receiver import ceil_scaled
from verify import check_quantum_upper
from bounds import camera_lower
from math import factorial, ceil
from receiver import (ONE, ZERO, truncated_pupil, linear_combination,
                      chebyshev_product, legendre_row, norm_squared, upper_sqrt)


def certificate(alpha=F(129, 128), beta=F(193, 16), p=F(1,100), q=F(33,100), alignment=ZERO):
    """p and q are the fractions of incident photons in the two interferometers."""
    m, delta, tau, L = 4, F(1, 4), F(1, 10), 12
    modes = [[alpha, ZERO, alpha/96], [ZERO, beta, ZERO], [-ONE, ZERO, F(480)]]
    assert sum(a*b/F(2*j+1) for j, (a, b) in enumerate(zip(modes[0], modes[2]))) == 0
    W = [[ZERO, ONE, ZERO, ZERO, ZERO],
         [-F(1, 2), ZERO, F(3, 4), ZERO, ZERO],
         [ZERO, -F(1, 4), ZERO, F(5, 8), ZERO],
         [-F(23, 32), ZERO, F(5, 16), ZERO, F(35, 64)]]
    live = [p, ONE-p-q, q, ONE-q]
    assert all(t > 0 for t in live)
    pupil = [truncated_pupil(j, delta, L) for j in range(3)]
    norm2 = [norm_squared(v) for v in modes]
    assert norm2 == [alpha**2*F(46081, 46080), beta**2/3, F(46081)]
    f = [linear_combination(v, pupil) for v in modes]
    eps = [upper_sqrt(s)*(delta**(L+1)/factorial(L+1)+alignment) for s in norm2]
    sup = [sum(map(abs, a))+e for a, e in zip(f, eps)]
    Z, err, second = [[ONE]+[ZERO]*(2*L)], [ZERO], []
    for a, b, c in [(0, 1, ONE), (1, 1, F(2)), (1, 2, F(2)), (2, 2, F(2))]:
        Z.append([c*x for x in chebyshev_product(f[a], f[b])])
        err.append(c*(sup[a]*eps[b]+sup[b]*eps[a]))
        if a == b:
            second.append(c**2*norm2[a]*sup[a]**2)
        else:
            second.append((c/2)**2*(norm2[a]*sup[b]**2+norm2[b]*sup[a]**2))
    bb, variance = [], ZERO
    for j, row in enumerate(W, 1):
        err_poly = [x-y for x, y in zip(linear_combination(row, Z), legendre_row(j, 2*L+1))]
        bb.append(sum(map(abs, err_poly))+sum(abs(x)*e for x, e in zip(row, err)))
        variance += (2*j+1)*sum(row[l+1]**2*second[l]/live[l] for l in range(4))
    bias_sq = sum((2*j+1)*b*b for j, b in enumerate(bb, 1))
    assert bias_sq < tau**2
    n = ceil(variance/(tau**2-bias_sq))
    return dict(m=m, delta=delta, tau=tau, degree=L, modes=modes, P_weights=W,
                probabilities=live, P_bias=bb, bias_squared=bias_sq,
                variance_numerator=variance, sufficient_n=n)


if __name__ == "__main__":
    for error in (ZERO, F(1,100000)):
        d = certificate(alignment=error)
        check_quantum_upper(4, d["delta"], d["tau"], d, bench=True, alignment=error)
        print("Maximum vector error", error)
        print("Squared bias at most", ceil_scaled(d["bias_squared"], 10))
        print("Variance times n at most", ceil_scaled(d["variance_numerator"], 4))
        print("Sufficient photons", d["sufficient_n"])
        print("Certified integer advantage at least",
              camera_lower(4, d["delta"], d["tau"])["necessary"]//d["sufficient_n"])
