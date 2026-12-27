#!/usr/bin/env python3
"""Check shifted-log infima using only Python's standard library.

Use the pure-power parameters as trial values, never as assumed optima.
Rational intervals enclose the objective for a trial curve and a lower
bound valid for every positive shifted log, however large C, c0 or k.
See solution.md for the convexity argument.
"""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SCALE = 10**34


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


class I:
    """Closed rational interval. Round outwards after each operation."""
    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        assert lo <= hi
        self.lo = F(floor(F(lo) * SCALE), SCALE)
        self.hi = F(ceil(F(hi) * SCALE), SCALE)

    def __add__(self, y):
        return I(self.lo + y.lo, self.hi + y.hi)

    def __sub__(self, y):
        return I(self.lo - y.hi, self.hi - y.lo)

    def __mul__(self, y):
        terms = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(terms), max(terms))

    def __truediv__(self, y):
        assert y.lo > 0
        return self * I(1/y.hi, 1/y.lo)

    def square(self):
        endpoints = [self.lo**2, self.hi**2]
        return I(0 if self.lo <= 0 <= self.hi else min(endpoints), max(endpoints))


def log12(x):
    """log x for 1 <= x <= 2. Bound the atanh series tail geometrically."""
    assert 1 <= x <= 2
    z = F(x-1, x+1)
    N = 40
    val = 2 * sum(z**i / i for i in range(1, 2*N, 2))
    rem = 2 * z**(2*N+1) / ((2*N+1) * (1-z*z))
    return I(val, val+rem)


def log_ratio(n, n0):
    x, k = F(n, n0), 0
    while x > 2:
        x /= 2
        k += 1
    return I(k) * log12(F(2)) + log12(x)


def exp_pos(t):
    """Enclose exp(t) using positive terms and a geometric tail."""
    assert 0 <= t.lo <= t.hi <= 2
    val = term = I(1)
    for i in range(1, 41):
        term = term * t / I(i)
        val = val + term
    # First omitted term is term_41. Subsequent ratios are <= t/42.
    tail = (term * t / I(41)) / (I(1) - t / I(42))
    return I(val.lo, val.hi + tail.hi)


def read_header(path, a):
    with path.open() as f:
        line = next(l for l in f if l.startswith("# fracs "))
    cols = next(c for c in line.split()[2:] if c.startswith(a + ":")).split(":")
    return I(F(cols[2])), I(F(cols[3]))


def certify(data_dir, tag, ns, a, trial):
    p, s = zip(*(read_header(data_dir / f"prod_{tag}_n{n}.dat", a) for n in ns))
    A, beta = I(F(trial["A"])), I(F(trial["beta"]))
    assert A.lo > 0 and beta.lo > 0 and ns == sorted(set(ns))
    x = [log_ratio(n, ns[0]) for n in ns]
    f = [A / exp_pos(beta * u) for u in x]
    r = [(fi - pi) / si for fi, pi, si in zip(f, p, s)]
    Q = sum((e.square() for e in r), I(0))
    d = [e*fi/si for e, fi, si in zip(r, f, s)]
    # Correct the two affine moments EXACTLY by changing only endpoints.
    # Intervals enclose the resulting vector for the true logs and trial f.
    end = sum((di*xi for di, xi in zip(d, x)), I(0)) / x[-1]
    start = sum(d, I(0)) - end
    d[0] = d[0] - start
    d[-1] = d[-1] - end
    for j in range(1, len(ns)-1):
        h = sum((d[i]*(x[i] - x[j]) for i in range(j+1, len(ns))), I(0))
        assert h.lo > 0, (tag, a, j, "convexity condition failed")
    # Complete squares to allow for inexact normal equations of the trial.
    gap = (start*s[0]/f[0]).square() + (end*s[-1]/f[-1]).square()
    lo, hi = (Q - gap).lo, Q.hi
    assert hi - lo < F(1, 10**10)
    return lo, hi


def decimal(text_as_int):
    return f"{text_as_int // 10**10}.{text_as_int % 10**10:010d}"


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the checks.")
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "data_summary.json"
    data_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "data"
    data = json.loads(source.read_text(), parse_float=str)
    total, primary = 0, 0
    for tag, row in data["series"].items():
        for a, fits in row["fits"].items():
            if fits["polylog"]["status"] != "power_limit":
                continue
            lo, hi = certify(data_dir, tag, row["ns"], a, fits["power_P"])
            claimed = F(fits["polylog"]["chi2"])
            assert lo - F(1, 10**9) <= claimed <= hi + F(1, 10**9)
            left = decimal(floor(lo * 10**10))
            right = decimal(ceil(hi * 10**10))
            print(f"{tag:7s} a={a}   {left} <= inf chi^2 <= {right}")
            total += 1
            primary += a == "0.25"
    assert primary == 3 and total == 17
    print(f"Verified {total} full-series power limits, including all {primary} quarter-distance fits.")


if __name__ == "__main__":
    main()
