#!/usr/bin/env python3
"""Check the massless bounds, strips, counts and ten-LEC poles in CERTIFICATE.md.

Pure Python. All tests, including log, atan and pi enclosures, use integer
arithmetic. The contour is in E = x - i y, x,y >= 0, in keV. The real and
imaginary parts of each image are enclosed on whole segments and tiles.
"""
import json
from functools import lru_cache
from math import isqrt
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


def abs_interval(v):
    if v.lo >= 0:
        return v
    if v.hi <= 0:
        return -v
    return I(0, max(-v.lo, v.hi))


def max_interval(vals):
    return I(max(v.lo for v in vals), max(v.hi for v in vals))


def make_A(l1i, l2i, l3i):
    l1, l2, l3 = rat(l1i, 100000), rat(l2i, 100000), rat(l3i, 100000)
    return (
        rat(51, 16) + P16 * (rat(104, 3) * l1 + 16 * l2 + rat(124, 9) * l3),
        rat(17, 32) + P16 * (rat(8, 3) * l1 + rat(16, 3) * l2 + rat(32, 9) * l3),
        rat(119, 144) + P16 * (rat(8, 3) * l1 + rat(16, 3) * l2 + rat(4, 3) * l3),
    )


def all_labels_norm_bound(E, As=A):
    """CERTIFICATE.md Sec. 1 spectral-norm majorant for ||B_eps - I||_2 across all 8 labels."""
    check(0 < E <= MU, "radius outside (0, mu]")
    u = rat(E*E, MU*MU)
    neg_log = -log_interval(u)
    factor = interval(E*E) / DEN
    terms = []
    for a, b, A_R in zip(ALPHA, BL, As):
        terms.append((abs_interval(A_R) + (a*a + abs_interval(b))*(neg_log + PI)) / abs_interval(a))
    cut_term = 2*PI*max_interval([abs_interval(a) for a in ALPHA])
    return factor * (max_interval(terms) + cut_term)


def factors(x, y, As=A):
    """Enclosures for (f_R, g_R, q_R) over a rectangle in x,y >= 0 excluding (0,0)."""
    check(x.lo >= 0 and y.lo >= 0 and (x.lo > 0 or y.lo > 0), "origin or negative coordinate")
    s = C(x*x - y*y, -2*x*y)
    z = s.scale(interval(1)/DEN)
    log_abs = log_interval((x*x + y*y)/(MU*MU))
    lo_at = atan_endpoint(y.lo, x.hi) if x.hi > 0 else PI/2
    hi_at = PI/2 if x.lo == 0 else atan_endpoint(y.hi, x.lo)
    theta = -2*I(lo_at.lo, hi_at.hi)
    f, g, q = [], [], []
    for a, b, A_R in zip(ALPHA, BL, As):
        coeff = C(A_R-(a*a+b)*log_abs, -(a*a+b)*theta - a*a*PI)
        unflipped = C(1,0) + (z*coeff).scale(interval(-1)/a)
        shift = z*C(0, -2*PI*a)
        f.append(unflipped)
        g.append(unflipped+shift)
        q.append(shift)
    return f, g, q


def determinants(x, y, labels, As=A):
    """Enclosures for det B at every point of a rectangle in x,y >= 0 excluding (0,0)."""
    f, g, q = factors(x, y, As)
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


def count_box_fn(xlo, xhi, ylo, yhi, keys, eval_fn):
    """Cover the CCW boundary of [xlo,xhi] x [-yhi,-ylo] (keV) by half-plane segments."""
    check(0 < xlo < xhi and 0 < ylo < yhi, "invalid box")
    vertices = [(xlo,yhi), (xhi,yhi), (xhi,ylo), (xlo,ylo), (xlo,yhi)]
    vertices = [(x*Q,y*Q) for x,y in vertices]  # CCW in E=x-i y
    turns = [0]*len(keys)
    separations = []
    depths = []

    @lru_cache(maxsize=None)
    def quadrants(p):
        x,y = p
        return [z.quadrant() for z in eval_fn(I(x,x), I(y,y))]

    def edge(p, r, depth):
        x, y = I(*sorted((p[0], r[0]))), I(*sorted((p[1], r[1])))
        gap = min(z.separation() for z in eval_fn(x, y))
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
                winding=dict(zip(keys, (t//4 for t in turns))),
                segments=len(depths), max_depth=max(depths),
                min_separation_times_Q=min(separations))


def count_box(xlo, xhi, ylo, yhi, labels, As=A):
    return count_box_fn(xlo, xhi, ylo, yhi, labels, lambda x, y: determinants(x, y, labels, As))


def certify_zero_free_rect(xlo, xhi, ylo, yhi, labels):
    """Subdivide [xlo,xhi] x [ylo,yhi] (keV) until |Re det B| or |Im det B| > 0 on every tile."""
    check(0 <= xlo < xhi and 0 <= ylo < yhi and (xlo > 0 or ylo > 0), "invalid strip")
    tiles = []

    def visit(a, b, c, d, depth):
        gap = min(z.separation() for z in determinants(I(a, b), I(c, d), labels))
        if gap:
            tiles.append((gap, depth))
            return
        check(depth < 30, "unresolved zero-free strip")
        if (b - a) >= (d - c):
            mid = (a + b) // 2
            visit(a, mid, c, d, depth + 1)
            visit(mid, b, c, d, depth + 1)
        else:
            mid = (c + d) // 2
            visit(a, b, c, mid, depth + 1)
            visit(a, b, mid, d, depth + 1)

    visit(xlo*Q, xhi*Q, ylo*Q, yhi*Q, 0)
    return dict(x_keV=[xlo, xhi], minus_Im_keV=[ylo, yhi],
                tiles=len(tiles), max_depth=max(d for _, d in tiles),
                min_separation_times_Q=min(g for g, _ in tiles))


# Proposed 0.01 MeV roundings of all poles in the large box, as keV
# centers (x,-Im E). Each little box has half-side 5 keV.
CENTERS = {
    "000": [], "100": [(415000,217990)],
    "110": [(343120,143670), (596320,318570)],
    "010": [(473630,91200)],
    "111": [(312020,144720), (421510,324900)],
    "011": [(367890,174530)], "001": [], "101": [(428850,232570)]
}


# Ten published LEC sets at mu=770 MeV (10^5 * (L1^r, L2^r, L3)) and the
# printed 0.1 MeV centers (in keV) from solution.md Sec. 4.2 (half-side 50 keV).
LEC_TABLE = {
    "GNP02_fit":  ((56, 121, -279),  (312000, 144700), (421500, 324900), (415000, 218000)),
    "GNP02_ChPT": ((40, 135, -350),  (308700, 177800), (398000, 351000), (388500, 258700)),
    "IAM_III":    ((60, 122, -302),  (312100, 148700), (415000, 333300), (412800, 226000)),
    "NP10_FitI":  ((110, 111, -403), (312000, 144600), (382600, 363600), (422300, 243300)),
    "NP10_FitII": ((74, 104, -312),  (312100, 147300), (404900, 344400), (415800, 231300)),
    "BE14_p4":    ((100, 160, -380), (309700, 126900), (418200, 329300), (433000, 203200)),
    "BE14_p6":    ((53, 81, -307),   (309700, 173300), (386200, 360900), (392100, 261700)),
    "BCT01_p6":   ((53, 71, -272),   (311200, 165100), (394600, 354000), (400000, 251400)),
    "GL85":       ((70, 130, -440),  (306600, 184900), (365700, 374700), (378900, 278900)),
    "BDM04":      ((105, 132, -453), (311900, 157800), (372900, 370300), (407700, 258600)),
}


def certify_ten_lec_sets():
    """Certify the Sec. 1 all-8-label radius and all 30 poles of Sec. 4.2 (+/-0.05 MeV)."""
    out = {}
    for name, (lecs, p1, p8, pii) in LEC_TABLE.items():
        As = make_A(*lecs)
        lo, hi = 200000, 225000
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if all_labels_norm_bound(mid, As).hi < Q:
                lo = mid
            else:
                hi = mid
        check(all_labels_norm_bound(lo, As).hi < Q < all_labels_norm_bound(hi, As).lo,
              f"norm bracket failed for {name}")
        check(lo >= 203100, f"unexpectedly small all-label radius for {name}")
        b1 = count_box_fn(p1[0]-50, p1[0]+50, p1[1]-50, p1[1]+50, ("1_V",),
                          lambda x, y, A_=As: (factors(x, y, A_)[1][0],))
        b8 = count_box_fn(p8[0]-50, p8[0]+50, p8[1]-50, p8[1]+50, ("8s_V",),
                          lambda x, y, A_=As: (factors(x, y, A_)[1][1],))
        bii = count_box(pii[0]-50, pii[0]+50, pii[1]-50, pii[1]+50, ("100",), As)
        check(b1["winding"]["1_V"] == 1 and b8["winding"]["8s_V"] == 1 and bii["winding"]["100"] == 1,
              f"Sec. 4.2 pole isolation failed for {name}")
        out[name] = dict(all_labels_crossing_bracket_keV=[lo, hi],
                         singlet_V_box_keV=[b1["x_keV"], b1["minus_Im_keV"]],
                         octet_V_box_keV=[b8["x_keV"], b8["minus_Im_keV"]],
                         label_II_box_keV=[bii["x_keV"], bii["minus_Im_keV"]])
    return out


def sin_cos_first_quad(x):
    """Enclose (sin x, cos x) on (0, pi/2] by alternating Taylor series (25 terms)."""
    check(0 < x.lo and x.hi <= (PI / 2).lo, "outside (0, pi/2]")

    def eval_pt(v):
        s_acc = interval(0)
        c_acc = interval(1)
        x2 = v * v
        term_c = interval(1)
        term_s = v
        for k in range(25):
            if k % 2 == 0:
                s_acc = s_acc + term_s
                if k > 0:
                    c_acc = c_acc + term_c
            else:
                s_acc = s_acc - term_s
                c_acc = c_acc - term_c
            term_c = term_c * x2 / ((2 * k + 1) * (2 * k + 2))
            term_s = term_s * x2 / ((2 * k + 2) * (2 * k + 3))
        return s_acc + I(-term_s.hi, term_s.hi), c_acc + I(-term_c.hi, term_c.hi)

    s_lo, c_hi = eval_pt(I(x.lo, x.lo))
    s_hi, c_lo = eval_pt(I(x.hi, x.hi))
    return I(s_lo.lo, s_hi.hi), I(c_lo.lo, c_hi.hi)


def sqrt_positive(a):
    check(a.lo > 0, "nonpositive square root argument")
    return I(isqrt(a.lo * Q), isqrt(a.hi * Q) + 1)


def certify_sheet_v_global_maxima():
    """Certify the Global Sheet V Theorem uniqueness ratios and global upper bounds."""
    out = {}
    bounds_check = {"1": (39020, 45283), "8_s": (56835, 66533)}
    for name, alpha, bL in (("1", ALPHA[0], BL[0]),
                            ("8_s", ALPHA[1], BL[1])):
        bR = alpha * alpha
        B = bR + bL
        ratio = B / (PI * bR)
        check(ratio.hi < Q, f"global Sheet V uniqueness ratio failed for {name}")

        def eval_g(t, include_tan_half):
            s, c = sin_cos_first_quad(t)
            C = PI * bR + B * t
            val = c / s - B / C
            if include_tan_half:
                sh, ch = sin_cos_first_quad(t / 2)
                val = val - sh / ch
            return val

        def solve_max(include_tan_half):
            lo, hi, den = 1, 15, 10
            for _ in range(45):
                mid = (lo + hi) // 2
                val = eval_g(rat(mid, den), include_tan_half)
                if val.lo > 0:
                    lo = mid
                elif val.hi < 0:
                    hi = mid
                else:
                    break
                lo *= 2
                hi *= 2
                den *= 2
            check(eval_g(rat(lo, den), include_tan_half).lo > 0 >
                  eval_g(rat(hi, den), include_tan_half).hi,
                  f"global Sheet V extremum not bracketed for {name}")
            t_iv = I(rat(lo, den).lo, rat(hi, den).hi)
            s, _ = sin_cos_first_quad(t_iv)
            C = PI * bR + B * t_iv
            abs_ef = 4 * PI * sqrt_positive(alpha * s / C)
            _, ch = sin_cos_first_quad(t_iv / 2)
            return t_iv, abs_ef * ch, abs_ef

        t_re, re_ef, _ = solve_max(True)
        t_ab, _, abs_ef = solve_max(False)
        re_cap, ab_cap = bounds_check[name]
        check(re_ef.hi < rat(re_cap, 10000).lo and abs_ef.hi < rat(ab_cap, 10000).lo,
              f"global Sheet V upper bound failed for {name}")
        out[name] = dict(uniqueness_ratio_times_Q=[ratio.lo, ratio.hi],
                         theta_max_Re_times_Q=[t_re.lo, t_re.hi],
                         max_Re_E_over_F0_times_Q=[re_ef.lo, re_ef.hi],
                         theta_max_abs_times_Q=[t_ab.lo, t_ab.hi],
                         max_abs_E_over_F0_times_Q=[abs_ef.lo, abs_ef.hi])
    return out


def main():
    norm_all = all_labels_norm_bound(206900)
    check(PI.lo > Q, "monotonicity condition pi > 1 failed")
    check(norm_all.hi < Q, "all-labels spectral norm bound failed")
    check(all_labels_norm_bound(206917).hi < Q < all_labels_norm_bound(206918).lo,
          "all-labels crossing bracket failed")
    global_v = certify_sheet_v_global_maxima()
    bound = singlet_bound_squared(279400)
    check(A[0].lo > rat(25,8).hi, "monotonicity condition failed")
    check(bound.hi < Q, "singlet radial bound failed")
    check(singlet_bound_squared(279455).hi < Q < singlet_bound_squared(279456).lo,
          "radial crossing bracket failed")
    large = count_box(1000,1200000,1000,700000,LABELS)
    small = count_box(100,200000,100,200000,("111",))
    check(small["winding"]["111"] == 0, "unexpected near-origin count")
    # Overlap check: every point of ([0,200]x[-1,0] U [0,1]x[-200,0]) \ {0} lies strictly inside |E| <= 206.9 MeV.
    check(200000**2 + 1000**2 < 206900**2, "strip-disk overlap failed")
    real_strip = certify_zero_free_rect(200000, 1200000, 0, 1000, LABELS)
    imag_strip = certify_zero_free_rect(0, 1000, 200000, 700000, LABELS)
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
    ten_lecs = certify_ten_lec_sets()
    record = dict(Q=Q,
                  all_labels_norm_bound_206900_keV_times_Q=[norm_all.lo, norm_all.hi],
                  all_labels_crossing_bracket_keV=[206917, 206918],
                  sheet_V_global_maxima=global_v,
                  squared_bound_279400_keV_times_Q=[bound.lo,bound.hi],
                  radial_crossing_bracket_keV=[279455,279456], outer=large,
                  real_axis_strip_zero_free=real_strip,
                  imag_axis_strip_zero_free=imag_strip,
                  near_origin_V=small, isolated=isolated,
                  ten_lec_sets_F0_80=ten_lecs)
    outfile = Path(__file__).with_suffix(".json")
    outfile.write_text(json.dumps(record, indent=2)+"\n")
    print("Massless GNP02, F0=80 MeV. All-8-label ||B-I||_2 < 1 at 206.9 MeV; singlet V majorant < 1 at 279.4 MeV.")
    print("Global Sheet V maxima certified in integer intervals: Re E1/F0 < 3.9020, |E1|/F0 < 4.5283, Re E8s/F0 < 5.6835, |E8s|/F0 < 6.6533.")
    print("Winding I-VIII:", list(large["winding"].values()),
          "on", large["segments"], "certified segments")
    print(f"Boundary strips zero-free across all 8 labels: real {real_strip['tiles']} tiles, imag {imag_strip['tiles']} tiles.")
    print("Near-origin V winding 0.", len(isolated), "local boxes each have winding 1.")
    print("Ten LEC sets at F0=80 MeV: all-8-label disk > 203.1 MeV and all 30 Sec. 4.2 poles certified to +/-0.05 MeV.")


if __name__ == "__main__":
    main()
