#!/usr/bin/env python3
"""Certified finite designs for the quantum receiver. Python standard library.

The photon count is an upper bound for all probability measures. All arithmetic
entering the guarantee is rational, including the Taylor remainder and upper
bounds on square roots. See CERTIFICATES.md for the conventions.
"""
import argparse
from fractions import Fraction as F
from math import comb, factorial, isqrt
import json

ZERO, ONE = F(0), F(1)


def upper_sqrt(x, bits=48):
    """Dyadic upper bound with relative gap at most 2**(1-bits) for x>0."""
    if x == 0:
        return ZERO
    s = bits + (x.denominator.bit_length()-x.numerator.bit_length())//2
    scale = F(2)**s
    z = x*scale**2
    y = isqrt(z.numerator//z.denominator)
    if y*y != z:
        y += 1
    bound = F(y)/scale
    assert bound**2 >= x
    return bound


def invert(matrix):
    """Exact pivoted Gauss-Jordan inverse of a small rational matrix."""
    n = len(matrix)
    a = [row[:] + [F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for i in range(n):
        j = next(j for j in range(i, n) if a[j][i])
        a[i], a[j] = a[j], a[i]
        h = a[i][i]
        a[i] = [v/h for v in a[i]]
        for j in range(n):
            if i != j and a[j][i]:
                h = a[j][i]
                a[j] = [x-h*y for x, y in zip(a[j], a[i])]
    return [row[n:] for row in a]


def chebyshev_power(n, j):
    """Coefficient of T_j in x^n."""
    if n < j or (n-j) % 2:
        return ZERO
    return F(comb(n, (n-j)//2)*(1 if j == 0 else 2), 2**n)


def chebyshev_product(a, b):
    """Coefficients of a product from two ordinary Chebyshev series."""
    c = [ZERO]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if y:
                d = x*y/2
                c[i+j] += d
                c[abs(i-j)] += d
    return c


def legendre_row(j, length):
    """Coefficients of P_j, with P_j(1)=1, in the ordinary T basis."""
    row = [ZERO]*length
    for r in range(j+1):
        row[abs(j-2*r)] += F(comb(2*r, r)*comb(2*(j-r), j-r), 4**j)
    return row


def linear_combination(weights, rows):
    return [sum((x*y for x, y in zip(weights, col) if x and y), ZERO)
            for col in zip(*rows)]


def truncated_pupil(p, delta, degree):
    """Chebyshev expansion of <(-i)^p P_p, psi_u> truncated in powers of u."""
    ans = [ZERO]*(degree+1)
    val = delta**p * F(2**p*factorial(p), factorial(2*p+1))
    for h in range((degree-p)//2+1):
        d = p+2*h
        for j in range(d % 2, d+1, 2):
            ans[j] += val*chebyshev_power(d, j)
        val *= -delta**2/F(2*(h+1)*(2*p+3+2*h))
    return ans


def norm_squared(weights):
    return sum(x*x/(2*p+1) for p, x in enumerate(weights))


def make_design(m, delta, tau=F(1, 10), last=None, degree=None, correct=False):
    delta, tau = F(delta), F(tau)
    k = (m+1)//2
    last = k if last is None else last
    degree = 2*last+12 if degree is None else degree
    if m < 1 or last < k or degree < last or not (0 < delta <= F(1, 4)) or tau <= 0:
        raise ValueError("use m>=1, ceil(m/2)<=last<=degree, delta in (0,1/4], tau>0")
    pupil = [truncated_pupil(p, delta, degree) for p in range(last+1)]
    modes = invert([row[:last+1] for row in pupil])[:k+1]
    f = [linear_combination(v, pupil) for v in modes]
    for j, row in enumerate(f):
        assert row[:last+1] == [F(i == j) for i in range(last+1)]
    ns = [norm_squared(v) for v in modes]
    eps = [upper_sqrt(z)*delta**(degree+1)/factorial(degree+1) for z in ns]
    sup = [sum(map(abs, row))+err for row, err in zip(f, eps)]
    responses = [[ONE]+[ZERO]*(2*degree)]
    err_z = [ZERO]
    second = [ZERO]
    for l in range(1, m+1):
        a, b = l//2, (l+1)//2
        gamma = 1 if l == 1 else 2
        responses.append([gamma*x for x in chebyshev_product(f[a], f[b])])
        err_z.append(gamma*(sup[a]*eps[b]+sup[b]*eps[a]))
        if a == b:
            second.append(gamma**2*ns[a]*sup[a]**2)
        else:
            assert sum(x*y for x, y in zip(modes[a], modes[b])) == 0
            second.append(F(gamma**2, 4)*(ns[a]*sup[b]**2+ns[b]*sup[a]**2))
    if correct:
        inverse = invert([row[:m+1] for row in responses])
    else:
        inverse = [[F(i == j) for j in range(m+1)] for i in range(m+1)]
        for l in range(2, m+1):
            inverse[l][l % 2] = -ONE
    weights, biases = [], []
    bias_sq = ZERO
    for j in range(1, m+1):
        target = legendre_row(j, 2*degree+1)
        row = linear_combination(target[:m+1], inverse)
        weights.append(row)
        actual = linear_combination(row, responses)
        bias = (sum(abs(x-y) for x, y in zip(actual, target))
                + sum(abs(w)*e for w, e in zip(row, err_z)))
        biases.append(bias)
        bias_sq += (2*j+1)*bias**2
    scales = [second[l]*sum((2*j+1)*weights[j-1][l]**2 for j in range(1, m+1))
              for l in range(1, m+1)]
    relative = [upper_sqrt(z) for z in scales]
    probs = [v/sum(relative) for v in relative]
    assert all(p > 0 for p in probs) and sum(probs) == 1
    var = sum(z/p for z, p in zip(scales, probs))
    if bias_sq >= tau**2:
        raise ValueError("bias certificate too large. Increase --last or use --correct.")
    n = -(-var // (tau**2-bias_sq))
    assert bias_sq + var/n <= tau**2
    return dict(m=m, delta=delta, tau=tau, last=last, degree=degree, correct=correct,
                modes=modes, P_weights=weights, probabilities=probs, P_bias=biases,
                bias_squared=bias_sq, variance_numerator=var, sufficient_n=n)



def ceil_scaled(x, digits):
    """Ceiling to the requested number of places, for nonnegative x."""
    n = -(-x*10**digits // 1)
    a, b = divmod(n, 10**digits)
    return f"{a}.{b:0{digits}d}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int, nargs="?", default=6)
    parser.add_argument("delta", type=F, nargs="?", default=F(1, 4))
    parser.add_argument("--tau", type=F, default=F(1, 10))
    parser.add_argument("--last", type=int, help="last pupil index (default ceil(m/2))")
    parser.add_argument("--degree", type=int, help="Taylor cutoff (default 2*last+12)")
    parser.add_argument("--correct", action="store_true",
                        help="invert the low Taylor coefficients of the products")
    parser.add_argument("--full", action="store_true", help="print exact receiver JSON")
    args = parser.parse_args()
    out = make_design(args.m, args.delta, args.tau, args.last, args.degree, args.correct)
    if args.full:
        print(json.dumps(out, default=str, indent=2))
    else:
        print("m,Delta,tau,last,degree,bias_squared_at_most,photons_sufficient")
        print(args.m, args.delta, args.tau, out["last"], out["degree"],
              ceil_scaled(out["bias_squared"], 10), out["sufficient_n"], sep=",")


if __name__ == "__main__":
    main()

