#!/usr/bin/env python3
"""Finite exact examples for the informative band obstruction in WORK.

Use m=2^d with d even, k=m/4, nu=1 and epsilon=delta=2^(-d^3).
The CSV logs are rigorous integer floors, computed with integer comparisons.
The test concerns the support of the band rule whenever that rule is used.
It assumes nothing about an actual switch size or accuracy outside the promise.
"""
from fractions import Fraction
from math import comb, isqrt
import csv
import sys


def log_two_bounds(terms):
    """Use the positive arctanh series at 1/3 and a geometric tail."""
    lower = sum(Fraction(2, (2*i+1)*3**(2*i+1)) for i in range(terms))
    upper = lower + Fraction(9, 8)*Fraction(2, (2*terms+1)*3**(2*terms+1))
    return lower, upper


def log2_floor(a, b):
    """Enclose a/b between successive powers of two."""
    assert a > 0 and b > 0
    n = a.bit_length() - b.bit_length()
    aa = a << max(0, -n)
    bb = b << max(0, n)
    e = n if aa >= bb else n-1
    aa = a << max(0, -e)
    bb = b << max(0, e)
    assert bb <= aa < 2*bb
    return e


def band_example(d):
    m = 1 << d
    k = m // 4
    w = isqrt(m)
    assert w*w == m and k % 2 == 0
    lower, upper = log_two_bounds(24)
    # n is the least even integer strictly beyond k+2 sqrt(m) log(m)+10.
    target_lo = k + 2*w*d*lower + 10
    target_hi = k + 2*w*d*upper + 10
    n = 2*(target_lo//2+1)
    assert n-2 <= target_lo < target_hi < n
    # At the exact mean, allow even an extra three units for the band.
    # A displacement of one more unit also fits here.
    assert n > k + w*d*upper + 4
    K, N = k//2, n//2
    # Exact count mass at nu=1 and exact conditional weak-composition count.
    num = comb(K+N-1, N)
    den = 1 << (K+N)
    all_occ = comb(m+n-1, n)
    excluded = comb(m, n) + (n-1)*comb(m, n-1)
    assert excluded*2 < all_occ
    # Event n and |S| <= n-2 excludes the least-even posterior fallback.
    a = num*(all_occ-excluded)
    b = den*all_occ
    target_exp = 2*d**3
    assert (a << target_exp) > b
    event_log = log2_floor(a, b)
    assert event_log + target_exp > 0
    # Check Nmax >= N using u = 3/2 and tau = 2^(-target_exp-8).
    assert 3**(n-2) < 1 << (k+2*(target_exp+8)+n-2)
    return (d, m, k, n, log2_floor(num, den), event_log,
            -target_exp, event_log+target_exp, log2_floor(all_occ, 1))


if __name__ == "__main__":
    assert __debug__
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("d", "m", "k", "n", "floor_log2_count_mass", "floor_log2_event",
                     "log2_target", "floor_log2_event_over_target", "floor_log2_sector_size"))
    for d in range(6, 17, 2):
        writer.writerow(band_example(d))
