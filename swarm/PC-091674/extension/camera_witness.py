"""Rational global four-coefficient converse for a perfect continuous camera.

See EXPERIMENT.md. Python >=3.9, standard library only. The approximate
decimal output is for orientation. The reported integer is certified.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt, floor


def sqrt_up(x, den=10**36):
    x = Q(x)
    assert x >= 0
    return Q(1 + isqrt(x.numerator * den**2 // x.denominator), den)


D = Q(1, 4)
s = Q(107, 500)
alpha = Q(5, 8)
b = Q(1, 225)
eps = Q(3, 50)
L = 16


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


# Symmetric distributions stored as masses at absolute u=1, sqrt(1/2), 0
ref = (1-3*alpha/4, alpha/2, alpha/4)
der = ((1+b)/4, -Q(1, 2), (1-b)/4)


def mom(law, j):
    if j % 2:
        return Q(0)
    if not j:
        return sum(law)
    return law[0] + law[1]*Q(1, 2)**(j//2)


def integral(a, b):
    return sum(x*y/(i+j+1) for i, x in enumerate(a) for j, y in enumerate(b))


def reflect(a):
    return [(-1)**i * sum(a[j] * comb(j, i) for j in range(i, len(a)))
            for i in range(len(a))]


def camera_lower(verbose=True):
    assert min(ref) > 0 and sum(ref) == 1 and sum(der) == 0
    B = max(abs(u)/v for u, v in zip(der, ref))
    slope = (35*mom(der, 4) - 30*mom(der, 2))*Q(3, 8)
    # E sin^2(X) in the pointwise denominator
    lo = sum((-1)**(j//2+1)*(2*D)**j*mom(ref, j)/(2*factorial(j))
             for j in range(2, 9, 2))
    hi = lo + (2*D)**10*mom(ref, 10)/(2*factorial(10))
    B0 = 1 - 2*hi
    assert B0 > 0 and lo >= B0*s*s
    # Uniform bound on derivative-to-reference density ratio
    coef = [(-1)**(j//2)*(2*D)**j*mom(der, j)/factorial(j)
            for j in range(L+1)]
    assert not (coef[0] or coef[1])
    g = [x-y for x, y in zip(coef+[Q(0)], [Q(0)]+coef)]
    dg = [j*g[j] for j in range(1, len(g))]
    total = sum(map(abs, der))
    err = total*(2*D)**(L+1)/factorial(L+1)
    # bound for sum of omitted absolute coefficients and first moments
    ratio = 2*D/(L+2)
    e0 = err/(1-ratio)
    e1 = err*((L+1)/(1-ratio) + ratio/(1-ratio)**2)
    sup0 = sum(2*abs(x)/((j+1)*(j+2)) for j, x in enumerate(coef)) + e0
    sup2 = sum((j+Q(1, 2))*abs(x) for j, x in enumerate(coef)) + e1 + e0/2
    ratio_ub = ((1+eps)*sup2+(1+1/eps)*D**2*sup0)/(B0*s**2)
    assert ratio_ub < B
    # Weighted Plancherel including both shifted bands
    root_hi = sqrt_up(1+s*s)
    root_lo = root_hi-Q(1, 10**36)
    C = 1/(s*root_lo)
    r_hi = (root_hi-s)**2
    r_lo = (root_lo-s)**2
    def norm(v, odd, remainder):
        cross = (-1 if odd else 1)*integral(v, reflect(v))
        sq = 2*C*(integral(v, v)+max(r_lo*cross, r_hi*cross))
        return sqrt_up(sq) + sqrt_up(4*C)*remainder
    A = norm(dg, True, e0+e1)**2/4
    G = norm(g, False, e0)**2
    FI0 = ((1+eps)*A + D**2*(1+1/eps)*G)/B0
    # Integrate the first power of v^2 exactly, then bound the denominator.
    y = (ratio_ub/B)**2
    info = FI0*(1+y/(7*(1-y)))
    need = floor((100*slope**2-10*B**2)/info)
    assert 100*slope**2 > 10*B**2+need*info
    assert need > 33_000_000_000
    if verbose:
        print("camera |contrast|/p0 upper (approx)", float(ratio_ub))
        print("camera prior mean FI upper (approx)", float(info))
        print("camera slope", slope, "prior information", 10*B*B)
        print("camera necessary incident photons", need)
    return need


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    camera_lower()
