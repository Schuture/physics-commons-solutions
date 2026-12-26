#!/usr/bin/env python3
"""Check one violating singlet wave of each disputed fit and its higher-cutoff refit (standard library).

This check concerns *only the returned coefficients*.  It does not bound the
optimum.  The pole and every pure argument-2 term are constant in angle, hence
have zero projection for the tested nonzero m in both the integral and the
K-point sum. They are added explicitly for m = 0. The regular function is
even, so a cosine projection suffices.

At fixed 4 < s < 5000 put t,u = -(s-4)(1 -/+ cos(theta))/2. On the strip
|Im theta| <= 1/20, |cos(theta)| <= cosh(1/20) < 1.0013 by the power series.
Thus Re t and Re u are < 4996*0.0013/2 < 4. Both square roots are analytic
and have magnitude < 2 sqrt(s), since |4-t| <= 4+(s-4)*2.0013/2 < 4s and
likewise for u. All rho factors have magnitude <= 1 (rho(s+i0) has modulus
one). Each of the fewer than 100 angular terms has coefficient of magnitude
< 1000 and basis factor bounded by 2 sqrt(s). Thus the angular part divided
by 4 sqrt(s) and multiplied by sin(pi lambda)/(pi lambda) is bounded in
modulus by M = 50000 throughout the strip.

Shifting the Fourier contour by +/- i/20 bounds coefficient n by M exp(-|n|/20).
The K-point mean for mode m also contains the modes m+l*K, l nonzero.
Their absolute sum is at most 2 M r^(K-|m|)/(1-r^K), r=20/21 > exp(-1/20).
This bounds the change in |S| too. We enclose the K-point mean below using
integer interval arithmetic, including input rounding, before adding this tail.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import json
from pathlib import Path

SCALE = 10**32
K = 1024


class Interval:
    """Endpoints are integers in units of 1/SCALE, rounded outwards."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, y):
        return Interval(self.lo + y.lo, self.hi + y.hi)

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        p = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return Interval(min(p)//SCALE, -((-max(p))//SCALE))

    def __truediv__(self, y):
        if y.lo <= 0:
            raise ValueError("Denominator must be positive")
        return self * Interval(SCALE**2 // y.hi, -((-SCALE**2) // y.lo))

    def sqrt(self):
        return Interval(isqrt(self.lo*SCALE), isqrt(self.hi*SCALE) + 1)


def enclose(a, b=None):
    """Enclose the rational interval [a,b]."""
    b = a if b is None else b
    return Interval((a*SCALE)//1, -((-b*SCALE)//1))


def saved(x):
    """Include both the printed decimal and its round-trip binary64 value."""
    y = F(float(x))
    return enclose(min(x, y), max(x, y))


ZERO, ONE, TWO, FOUR = map(enclose, (0, 1, 2, 4))


def atan_inverse(n):
    # Alternating series for arctan(1/n), 32 terms and the next partial sum.
    low = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(32))
    return enclose(low, low + F(1, 65*n**65))


PI = enclose(16)*atan_inverse(5) - FOUR*atan_inverse(239)  # Machin's identity


@lru_cache(None)
def cosine(j, k=K):
    """cos(2 pi j/k) for k a power of two, by symmetry and half angles."""
    j %= k
    if j == 0:
        return ONE
    if 2*j > k:
        return cosine(k-j, k)
    if 4*j == k:
        return ZERO
    if 4*j > k:
        return -cosine(k//2-j, k)
    return ((ONE + cosine(j, k//2)) / TWO).sqrt()


def powers(x, n):
    a = [ONE]
    for _ in range(n):
        a.append(a[-1]*x)
    return a


def wave(row):
    m, lam = row["os_worst_m"], row["lam"]
    n1, n2 = row["N1"], row["N2"]
    c = {name: saved(v) for name, v in row["coefficients"].items()}
    s = saved(row["os_worst_s"])
    if not (4*SCALE < s.lo <= s.hi < 5000*SCALE and abs(m) < K//2):
        raise ValueError("Outside the energy or wave range of this check")
    if row["add_odd"] or not row["has_pole"] or row["sB"] != 2 or not 1 <= n2 <= n1:
        raise ValueError("Unexpected basis")
    if (len(c) != 5 + 3*n1 + 3*n2*(n2-1)//2 or len(c) >= 100
            or any(max(abs(a.lo), abs(a.hi)) >= 1000*SCALE for a in c.values())):
        raise ValueError("Coefficient bound or count failed")
    if lam == F(1, 5):
        cos_l = (ONE + enclose(5).sqrt()) / FOUR
        sin_l = (enclose(10) - TWO*enclose(5).sqrt()).sqrt() / FOUR
    elif lam == F(1, 4):
        sin_l = cos_l = TWO.sqrt() / TWO
    else:
        raise ValueError("Unexpected coupling")

    r0 = enclose(F(8, 3)).sqrt()
    b = s - FOUR
    # For argument 2 the upper-lip root is -i sqrt(b).
    den = r0*r0 + b
    a2, b2 = (r0*r0 - b) / den, TWO*r0*b.sqrt() / den
    r2 = [(ONE, ZERO)]
    for _ in range(n1):
        x, y = r2[-1]
        r2.append((x*a2-y*b2, x*b2+y*a2))

    sum_re, sum_im = ZERO, ZERO
    for j in range(K//2 + 1):
        q1 = (FOUR + b*(ONE + cosine(j))/TWO).sqrt()
        q3 = (FOUR + b*(ONE - cosine(j))/TWO).sqrt()
        r1 = powers((r0-q1)/(r0+q1), n1)
        r3 = powers((r0-q3)/(r0+q3), n1)
        re, im = c["sq1"]*q1 + c["sq3"]*q3, ZERO
        for p in range(1, n1+1):
            re += c[f"r1^{p}"]*r1[p] + c[f"r3^{p}"]*r3[p]
            for q in range(1, n2-p+1):
                x = c[f"r1^{p}r2^{q}"]*r1[p]
                y = c[f"r2^{p}r3^{q}"]*r3[q]
                re += x*r2[q][0] + y*r2[p][0] + c[f"r1^{p}r3^{q}"]*r1[p]*r3[q]
                im += x*r2[q][1] + y*r2[p][1]
        weight = cosine(j*m) * (ONE if j in (0, K//2) else TWO)
        sum_re += weight * re
        sum_im += weight * im

    if m == 0:
        # Angle-independent terms have unit projection in the zero mode.
        # The fixed energy is above 4, hence s-2 > 0 and q2 = -i sqrt(s-4).
        real = c["c0"] - c["pole2"] / (s - TWO)
        imag = -c["sq2"] * b.sqrt()
        for p in range(1, n1 + 1):
            real += c[f"r2^{p}"] * r2[p][0]
            imag += c[f"r2^{p}"] * r2[p][1]
        sum_re += enclose(K) * real
        sum_im += enclose(K) * imag

    norm = sin_l / (PI * enclose(lam) * FOUR * s.sqrt() * enclose(K))
    re_s = cos_l - norm * sum_im
    fixed_im = ZERO if m == 0 else (sin_l if m > 0 else -sin_l)
    im_s = fixed_im + norm * sum_re
    excess = (re_s*re_s + im_s*im_s).sqrt() - ONE
    r = F(20, 21)
    tail = 100000*r**(K-abs(m)) / (1-r**K)
    return excess + enclose(-tail, tail)


def main():
    data = json.loads(Path(__file__).with_name("review_results.json").read_text(), parse_float=F)
    rows = [row for row in data["rows"] if row["role"] in ("review", "waves")]
    expected = [(lam, mm) for mm in (12, 20) for lam in (F(1, 5), F(1, 4))]
    if [(row["lam"], row["m_max"]) for row in rows] != expected:
        raise ValueError("Expected the two review fits and the two higher-cutoff refits")
    for row in rows:
        excess = wave(row)
        if excess.lo <= 0:
            raise ValueError("Positive excess was not established")
        # Round the endpoints outwards to 12 places for display.
        unit = SCALE // 10**12
        lo, hi = excess.lo // unit, -((-excess.hi) // unit)
        # Use integer formatting to keep the outward rounding exact.
        bounds = [f"{v // 10**12}.{v % 10**12:012d}" for v in (lo, hi)]
        print(f"lambda={row['lam']}, fitted |m|<={row['m_max']}, m={row['os_worst_m']}, "
              f"s={float(row['os_worst_s'])!r}, |S|-1 in [{bounds[0]},{bounds[1]}]")


if __name__ == "__main__":
    main()
