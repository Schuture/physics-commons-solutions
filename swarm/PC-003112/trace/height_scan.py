"""Exploratory scan from the revision. Not used for certification.

Vmax is a grid estimate based on bisection of the extreme-pair test.
The actual proof covers all boxes with integer inequalities.
"""
from math import sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lemma4_iv import CERT_SPECS


def scan(p, eta, eps):
    e = float(eta)+float(eps)
    a = (1-e)*float(p)
    c = 1 + a*a - e*e

    def pair(x, y):
        left = sqrt(c-2*a*x)*sqrt(c+2*a*y)-(a-x)*(a+y)-e*e
        return left <= sqrt(1-x*x)*sqrt(1-y*y)

    def variance(x, y):
        return 4*a*a*x*y/(sqrt(c-2*a*x)+sqrt(c+2*a*y))**2

    def last(x):
        if pair(x, 1.):
            return 1.
        lo, hi = 0., 1.
        for _ in range(40):
            mid = (lo+hi)/2
            if pair(x, mid):
                lo = mid
            else:
                hi = mid
        return hi

    grid = [(v/500, last(v/500)) for v in range(501)]
    best = max((variance(x, y), x, y) for x, y in grid)
    print('%s eta %.6f thresh=%.8f Vfree=%.8f Vmax=%.8f at (%.5f,%.5f)' %
          (p, e, 1-1.5*e*e, variance(1, 1), *best))


if __name__ == "__main__":
    for spec in CERT_SPECS:
        scan(*spec)
