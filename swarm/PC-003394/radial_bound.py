"""Exact rational certificate for the conditional bound in radial_bound.md.

No numerical ODE, SciPy or input files needed. This establishes an
inequality for specified reduced couplings, not a bound on the matching.
"""

from fractions import Fraction as Q
from math import isqrt


def certificate(n=1024, digits=10):
    p, k, scale = Q(91, 100), Q(13, 5), Q(43, 20)
    u0 = Q(3, 4)
    delta = (1 - p * p) / 4

    def two_P(u):
        return (u**4 - 2 * u * u + p * p - max(0, p - k * u * u) ** 2) / 2

    # For these p,k the stationary point of P in the first piece is
    # a maximum. The second piece decreases up to u=1.
    assert 0 < (p * k - 1) / (k * k - 1) < p / k < u0 * u0 < 1
    assert two_P(0) == 0 and two_P(u0) > 0
    step = u0 / n

    def lower_sqrt(y):
        return Q(isqrt((y.numerator * 10 ** (2 * digits)) // y.denominator), 10**digits)

    endpoints = [lower_sqrt(two_P(i * step)) for i in range(n + 1)]
    tension = step * sum(min(left, right) for left, right in zip(endpoints, endpoints[1:]))
    # Use the rational lower bound 3.14 < pi.
    action = Q(16, 3) * Q(314, 100) * scale * tension**3 / (delta**2)
    assert tension > Q(1988, 10000) and action > Q(1533, 10)
    return tension, action


if __name__ == "__main__":
    s, b = certificate()
    print("Surface integral lower bound", s, float(s))
    print("Radial action lower bound", b, float(b))
