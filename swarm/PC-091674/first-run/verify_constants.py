#!/usr/bin/env python3
"""Rational cross-checks of elementary margins in the analytic bounds."""
from fractions import Fraction as Q
from math import factorial


def exp_upper(x):
    assert 0 <= x <= 1
    # Bound the remainder after six terms beyond the constant by a geometric sum.
    return (sum(x**i/factorial(i) for i in range(7))
            + x**7/factorial(7)/(1-x/8))


def check():
    delta = Q(1,4)
    t = delta/2
    # Invertibility, exponential reweighting in (7), conventional sorter (S2).
    assert exp_upper(Q(1,2)) < 2
    assert exp_upper(delta*Q(3,2)**2) < 2
    assert (exp_upper(8*delta/3)-4*delta/3)*exp_upper(t) < Q('1.84')
    # Sparse mixing, following (M7).
    sqrt_half = Q('0.70711')
    assert sqrt_half**2 > Q(1,2)
    assert exp_upper(delta*sqrt_half) < Q('1.194')
    M = exp_upper(delta)-t
    N = delta*exp_upper(delta)-t
    assert M<Q('1.160') and N<Q('0.197')
    assert max(M*M+M*N, (M*M+M*N/10)*Q('1.194')**2) < Q('1.96')
    # Separate-cutoff response (P3).
    E = exp_upper(t)
    u, v = E-1-t/2, t*E-t/2
    assert E < Q('1.1332')
    assert u<Q('.071') and v<Q('.080')
    assert E-1-t+t*sqrt_half < Q('.097')
    assert Q('1.071')*Q('1.097') < Q('1.18')
    assert Q('1.097')/Q('.82') < Q('1.4')
    x, y = Q('.1'), Q('.112')
    assert Q('1.4')*u < x and Q('1.4')*v < y
    assert delta/8+2*((1+x)**2-1+(1+x)*y) < Q('.71')
    # Common rotated modes, equation (N1).
    assert delta/4*sqrt_half < Q(1,22)
    assert Q('1.26')*Q('.18')/Q('.82')/22 < Q('.013')
    # Sum of (s+1)^2 times z^(s-1) from s=1.
    z = Q(1,16)**2
    sq = ((1+z)/(1-z)**3-1)/z
    assert (Q('1.26')*Q('.013')/Q('.82')/22)**2 * sq < Q('.0021')**2
    assert (1+Q('.18')*Q('.0021'))/Q('.82') < Q('1.221')
    assert 1-Q('.18')*(Q('1.221')+Q('.0021')) > Q('.77')
    assert Q('1.221')*Q('1.097') < Q('1.34')
    assert ((1+t)*E)**2 < Q('1.64')
    assert Q('1.34')*u+Q('1.64')*Q('.0021') < x
    assert Q('1.34')*v+Q('1.64')*Q('.0021') < y
    # Sensor bin calibration (H3), using 2.7 < e < 3.
    assert Q(32*16**4, 1024**3)*Q(3,2)**4 < Q(1,2)
    assert 32*(32*3)**4 < Q('2.7')**25/2
    print("Analytic margins passed for the scaled matrices, sorter, mixing, rotated modes and field of view.")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Use assertions.")
    check()
