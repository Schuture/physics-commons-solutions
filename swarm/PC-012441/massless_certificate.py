#!/usr/bin/env python3
"""Check the massless GNP02 bounds and count in CERTIFICATE.md.

Pure Python. All tests, including log, atan and pi enclosures, use integer
arithmetic. The contour is in E = x - i y, x,y positive, in keV. The
real and imaginary parts of each image are enclosed on whole segments.
"""
import json
from functools import lru_cache
from pathlib import Path

BITS = 88
Q = 1 << BITS
N = 30


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


class I:
    """Closed interval [lo/Q,hi/Q] with outward rounding."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        check(type(lo) is int and type(hi) is int and lo <= hi, "bad interval")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        o = interval(other)
        return I(self.lo+o.lo, self.hi+o.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if type(other) is int:
            a, b = self.lo*other, self.hi*other
            return I(min(a,b), max(a,b))
        o = interval(other)
        p = self.lo*o.lo, self.hi*o.hi, self.lo*o.hi, self.hi*o.lo
        return I(min(p)//Q, -((-max(p))//Q))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int and other > 0:
            return I(self.lo//other, -((-self.hi)//other))
        o = interval(other)
        check(o.lo*o.hi > 0, "division by interval containing zero")
        return self * I((Q*Q)//o.hi, -((-Q*Q)//o.lo))

    def distance(self):
        # Lower bound on the distance to 0, scaled by Q.
        return max(self.lo, -self.hi, 0)


def interval(n):
    if isinstance(n, I):
        return n
    check(type(n) is int, "only integers or intervals allowed")
    return I(n*Q, n*Q)


def rat(p, q):
    check(q > 0, "nonpositive rational denominator")
    return I((p*Q)//q, -((-p*Q)//q))


def series(p, q, alternating):
    """atan or atanh of p/q. Omitted tail bounded by twice its first term."""
    check(0 <= 2*p <= q, "series argument out of range")
    z = rat(p, q)
    power, total = z, interval(0)
    step = -(z*z) if alternating else z*z
    for k in range(N):
        total = total + power/(2*k+1)
        power = power * step
    err = 2 * max(abs(power.lo), abs(power.hi))  # even without 1/(2*N+1)
    return total + I(-err, err)


PI = 16*series(1, 5, True) - 4*series(1, 239, True)   # Machin
LOG2 = 2*series(1, 3, False)


@lru_cache(maxsize=4096)
def log_endpoint(n):
    # n/Q = 2^k * (p/q), 1 <= p/q < 2
    check(n > 0, "log of nonpositive endpoint")
    k = n.bit_length()-1-BITS
    p, q = n, 1 << (k+BITS)
    return k*LOG2 + 2*series(p-q, p+q, False)


def log_interval(v):
    return I(log_endpoint(v.lo).lo, log_endpoint(v.hi).hi)


@lru_cache(maxsize=4096)
def atan_endpoint(p, q):
    check(p >= 0 and q > 0, "angle outside specified quadrant")
    if p > q:
        return PI/2 - atan_endpoint(q, p)
    if 2*p > q:
        return PI/4 - series(q-p, q+p, True)
    return series(p, q, True)


class C:
    """Complex rectangle. r and i are real intervals."""

    __slots__ = ("r", "i")

    def __init__(self, r, i):
        self.r, self.i = interval(r), interval(i)

    def __add__(self, o):
        return C(self.r + o.r, self.i + o.i)

    def __mul__(self, o):
        return C(self.r*o.r - self.i*o.i, self.r*o.i + self.i*o.r)

    def scale(self, t):
        return C(self.r*t, self.i*t)

    def quadrant(self):
        check(self.r.distance() and self.i.distance(), "vertex image touches an axis")
        return {(True,True): 0, (False,True): 1, (False,False): 2,
                (True,False): 3}[self.r.lo > 0, self.i.lo > 0]

    def separation(self):
        return max(self.r.distance(), self.i.distance())


# Inputs in keV, independently transcribed from the equations, without
# importing the numerical root finder or any of its output tables.
F, MU = 80000, 770000
L1, L2, L3 = rat(56,100000), rat(121,100000), rat(-279,100000)
P16 = 16*PI*PI
DEN = P16*(F*F)
ALPHA = (rat(3,2), rat(3,4), rat(-1,2))
BL = (rat(7,8), rat(1,16), rat(3,8))
A = (
    rat(51,16) + P16*(rat(104,3)*L1 + 16*L2 + rat(124,9)*L3),
    rat(17,32) + P16*(rat(8,3)*L1 + rat(16,3)*L2 + rat(32,9)*L3),
    rat(119,144) + P16*(rat(8,3)*L1 + rat(16,3)*L2 + rat(4,3)*L3),
)
# O[k,R]^2. A single channel flip is a rank-one update.
WEIGHT = ((rat(3,8), rat(3,5), rat(1,40)),
          (rat(1,2), rat(1,5), rat(3,10)),
          (rat(1,8), rat(1,5), rat(27,40)))
LABELS = ("000", "100", "110", "010", "111", "011", "001", "101")


def singlet_bound_squared(E):
    """Square of the majorant for the massless V singlet at radius E."""
    u = rat(E*E, MU*MU)
    factor = interval(E*E) / (DEN*ALPHA[0])
    real = A[0] - rat(25,8)*log_interval(u)
    phase = rat(43,8)*PI
    return factor*factor*(real*real + phase*phase)


def determinants(x, y, labels):
    """Enclosures for det B at every point of a rectangle in x,y."""
    s = C(x*x - y*y, -2*x*y)
    z = s.scale(interval(1)/DEN)
    log_abs = log_interval((x*x + y*y)/(MU*MU))
    theta = -2*I(atan_endpoint(y.lo, x.hi).lo, atan_endpoint(y.hi, x.lo).hi)
    f, g, q = [], [], []
    for a,b,A_R in zip(ALPHA, BL, A):
        coeff = C(A_R-(a*a+b)*log_abs, -(a*a+b)*theta - a*a*PI)
        unflipped = C(1,0) + (z*coeff).scale(interval(-1)/a)
        shift = z*C(0, -2*PI*a)
        f.append(unflipped)
        g.append(unflipped+shift)
        q.append(shift)
    results = []
    for eps in labels:
        count = eps.count("1")
        base = f if count < 2 else g
        d = base[0]*base[1]*base[2]
        if count in (1,2):
            k = eps.index("1" if count == 1 else "0")
            sign = 1 if count == 1 else -1
            for j in range(3):
                term = q[j]*base[(j+1)%3]*base[(j+2)%3]
                d = d + term.scale(sign*WEIGHT[k][j])
        results.append(d)
    return results


def count_box(xlo, xhi, ylo, yhi, labels):
    """Cover the boundary by segments with images in open half-planes."""
    check(0 < xlo < xhi and 0 < ylo < yhi, "invalid box")
    vertices = [(xlo,yhi), (xhi,yhi), (xhi,ylo), (xlo,ylo), (xlo,yhi)]
    vertices = [(x*Q,y*Q) for x,y in vertices]  # CCW in E=x-i y
    turns = [0]*len(labels)
    separations = []
    depths = []

    @lru_cache(maxsize=None)
    def quadrants(p):
        x,y = p
        return [z.quadrant() for z in determinants(I(x,x), I(y,y), labels)]

    def edge(p, r, depth):
        x, y = I(*sorted((p[0], r[0]))), I(*sorted((p[1], r[1])))
        gap = min(z.separation() for z in determinants(x,y,labels))
        if not gap:
            check(depth < 50, "unresolved contour segment")
            middle = tuple((a+b)//2 for a,b in zip(p,r))
            edge(p, middle, depth+1)
            edge(middle, r, depth+1)
            return
        separations.append(gap)
        depths.append(depth)
        for j,(start,end) in enumerate(zip(quadrants(p), quadrants(r))):
            step = (end-start+2)%4-2
            check(-1 <= step <= 1, "impossible quadrant step")
            turns[j] += step

    for p,r in zip(vertices, vertices[1:]):
        edge(p,r,0)
    check(all(t%4 == 0 for t in turns), "open winding")
    return dict(x_keV=[xlo,xhi], minus_Im_keV=[ylo,yhi],
                winding=dict(zip(labels, (t//4 for t in turns))),
                segments=len(depths), max_depth=max(depths),
                min_separation_times_Q=min(separations))


# Proposed 0.01 MeV roundings of all poles in the large box, as keV
# centers (x,-Im E). Each little box has half-side 5 keV.
CENTERS = {
    "000": [], "100": [(415000,217990)],
    "110": [(343120,143670), (596320,318570)],
    "010": [(473630,91200)],
    "111": [(312020,144720), (421510,324900)],
    "011": [(367890,174530)], "001": [], "101": [(428850,232570)]
}


def main():
    bound = singlet_bound_squared(279400)
    check(A[0].lo > rat(25,8).hi, "monotonicity condition failed")
    check(bound.hi < Q, "singlet radial bound failed")
    check(singlet_bound_squared(279455).hi < Q < singlet_bound_squared(279456).lo,
          "radial crossing bracket failed")
    large = count_box(1000,1200000,1000,700000,LABELS)
    small = count_box(100,200000,100,200000,("111",))
    check(small["winding"]["111"] == 0, "unexpected near-origin count")
    isolated = []
    for eps in LABELS:
        check(large["winding"][eps] == len(CENTERS[eps]), "wrong outer count")
        for index,(x,y) in enumerate(CENTERS[eps]):
            check(1000 < x-5 and x+5 < 1200000 and 1000 < y-5 and y+5 < 700000,
                  "local box outside outer box")
            for xx,yy in CENTERS[eps][:index]:
                check(abs(x-xx)>10 or abs(y-yy)>10, "overlapping local boxes")
            local = count_box(x-5,x+5,y-5,y+5,(eps,))
            check(local["winding"][eps] == 1, "root isolation failed")
            isolated.append(local)
    record = dict(Q=Q, squared_bound_279400_keV_times_Q=[bound.lo,bound.hi],
                  radial_crossing_bracket_keV=[279455,279456], outer=large,
                  near_origin_V=small, isolated=isolated)
    outfile = Path(__file__).with_suffix(".json")
    outfile.write_text(json.dumps(record, indent=2)+"\n")
    print("Massless GNP02, F0=80 MeV. Singlet V majorant < 1 at 279.4 MeV.")
    print("Winding I-VIII:", list(large["winding"].values()),
          "on", large["segments"], "certified segments")
    print("Near-origin V winding 0.", len(isolated), "local boxes each have winding 1.")


if __name__ == "__main__":
    main()
