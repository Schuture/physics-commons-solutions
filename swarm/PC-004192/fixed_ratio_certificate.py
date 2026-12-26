"""Check the order-four SO(32), D=10 example in Section 4.1.

The integer multipliers below are the certificate. The code reconstructs
both sides of the pole-free U and V sum rules, then verifies positivity for
continuous m^2 >= 1 and every allowed spin. Only SymPy and the Python
standard library are needed. No LP solver or spectral grid is used.
"""
from fractions import Fraction
import json
from math import comb
from pathlib import Path

import sympy as sp

# Each entry is (row, k, r, single-trace weight, double-trace weight).
# r labels the coefficient of u^r after the fixed-u s contour.
WEIGHTS = (
    ("U", 2, 0,   605,   8917),
    ("V", 2, 0,   277,   4462),
    ("U", 2, 1,  -460,  -8867),
    ("V", 2, 1,  -107,    900),
    ("U", 3, 0,  2046, -30742),
    ("U", 2, 2,   636,   7345),
    ("V", 2, 2,   -79,   4233),
    ("U", 3, 1, -1897,   6599),
    ("U", 4, 0,  3970,  -1023),
    ("V", 4, 0,   730,  -4113),
)
# First J for which a single polynomial sign test covers the entire tail.
TAIL_START = (4, 2, 2, 2, 3, 5)
Z3, Z5 = sp.symbols("Z3 Z5")
L, v = sp.symbols("L v")  # J(J+7), m^2-1


def require(condition, description):
    if not condition:
        raise ValueError(description)


def inverse_color():
    # Columns (1st, 1su, 1tu, 2st, 2su, 2tu), rows R=1,...,6.
    # SO(32) channel decomposition, Section 2.1. Use rationals throughout.
    h = sp.Rational(1, 2)
    matrix = sp.Matrix([
        [31*h, 31*h, h, 1,  1, 496],
        [15*h, 15*h, h, 1,  1,   0],
        [   0,    0, h, 1,  1,   0],
        [   0,    0,-1, 1,  1,   0],
        [-15*h,15*h, 0, 1, -1,   0],
        [   0,    0, 0, 1, -1,   0],
    ])
    return matrix.inv()


def regular_parts():
    # s*t*u*M_VS = exp(2/3 Z3 sum s^3 + 2/5 Z5 sum s^5 + ...)
    # through degree 6. This suffices after multiplication by -t or -su/(1+t).
    s, u = sp.symbols("s u")
    t = -s - u
    cubic = 2 * Z3 * (s**3 + t**3 + u**3) / 3
    quintic = 2 * Z5 * (s**5 + t**5 + u**5) / 5
    regular_vs = sp.cancel((cubic + quintic + cubic**2 / 2) / (s*t*u))
    p1 = -t * regular_vs  # regular M^(1)/Y
    p2 = (1 - s*u*regular_vs) * sum((-t)**j for j in range(5))  # regular M^(2)/H
    # -1/(tu*s) times su/(1+t) has regular part 1/(1+t).
    out = {}
    for i, p in enumerate((p1, p2)):
        part = sp.Poly(p, s, u)
        low = sum(c*s**k*u**r for (k, r), c in part.terms() if k+r <= 4)
        out["U", i] = sp.Poly(low, s, u)
        out["V", i] = sp.Poly(low.subs(u, t), s, u)
    return out


def ir_coefficients(weights):
    regular = regular_parts()
    return tuple(sp.expand(sum(row[3+i] * regular[row[0], i].coeff_monomial((row[1], row[2]))
                               for row in weights)) for i in (0, 1))


def uv_polynomials(weights):
    """Return (m^2)^4 W_R, using v=m^2-1 and L=J(J+7)."""
    inv = inverse_color()
    polys = [sp.Integer(0) for _ in range(6)]
    p = [sp.Integer(1), L/4, L*(L-8)/40]
    for family, k, r, a, b in weights:
        require(family in ("U", "V") and k >= 2 and r >= 0 and k+r <= 4, "row index")
        # Crossed heavy pole, (-1)^k times the y^r coefficient
        # of P(1+2y)/(1+y)^(k+1), y=u/m^2.
        crossed = sum((-1)**(k+r-i)*comb(k+r-i, k)*p[i] for i in range(r+1))
        for R in range(6):
            eta = 1 if R < 4 else -1
            for i, weight in enumerate((a, b)):
                st, su, tu = inv[3*i:3*i+3, R]
                if family == "U":
                    kernel = su*p[r] + eta*tu*crossed
                else:
                    kernel = st*(p[r] + crossed)
                polys[R] += weight * (1+v)**(4-k-r) * kernel
    return [sp.Poly(expr, v) for expr in polys]


def ascending(poly):
    return list(reversed(sp.Poly(poly, L, domain=sp.QQ).all_coeffs()))


def nonnegative_coeffs(coefficients):
    return all(c >= 0 for c in coefficients)


def check_channel(R, poly, tail):
    """Test A v^2+B v+C for v>=0 at allowed spins, then for the tail."""
    require(poly.degree() == 2, "mass degree")
    A, B, C = poly.all_coeffs()
    require(A.is_Rational and A > 0, f"R={R} leading coefficient")
    delta = sp.expand(4*A*C - B**2)
    first = 0 if R <= 4 else 1
    require(tail >= first and (tail-first) % 2 == 0, "spin parity")
    finite = {}
    for j in range(first, tail, 2):
        ell = j*(j+7)
        b, c, d = [f.subs(L, ell) for f in (B, C, delta)]
        require(c >= 0 and (b >= 0 or d >= 0), f"R={R}, J={j} fails")
        finite[str(j)] = dict(B=str(b), C=str(c), delta=str(d))

    # Set L=L0+lambda. Positive coefficients in lambda imply positivity
    # on the whole real half-line, so no extrapolation in spin is needed.
    L0 = tail*(tail+7)
    use = "B" if R == 6 else "delta"
    signs = {}
    for name, expr in (("C", C), (use, B if use == "B" else delta)):
        coeffs = ascending(expr.subs(L, L0+L))
        require(nonnegative_coeffs(coeffs), f"R={R} {name} tail fails")
        signs[name] = [str(c) for c in coeffs]
    return dict(R=R, A=str(A), B=str(B), C=str(C), low_spins=finite,
                J_tail=tail, L0=L0, shifted_coefficients_ascending=signs)


def zeta_bounds(power, n=10000, scale=10**20):
    # Each term in the partial sum is rounded down in units of 1/scale.
    # Bound the tail by integrating x^(-power) from n+1 or n.
    units = sum(scale // (i**power) for i in range(1, n+1))
    low = Fraction(units, scale) + Fraction(1, (power-1)*(n+1)**(power-1))
    high = Fraction(units+n, scale) + Fraction(1, (power-1)*n**(power-1))
    return sp.Rational(low.numerator, low.denominator), sp.Rational(high.numerator, high.denominator)


def ratio_interval(A, B):
    # For this certificate A increases in both zetas, B decreases.
    # Separate enclosures for A and -B suffice. No floating-point tests.
    require(A == 1092*Z3**2 + 2466*Z5, "single-trace coefficient")
    require(B == 21017 - 9254*Z3 - 19182*Z5, "double-trace coefficient")
    z3, z5 = zeta_bounds(3), zeta_bounds(5)
    boxes = [{Z3: z3[i], Z5: z5[i]} for i in range(2)]
    a0, a1 = [A.subs(box) for box in boxes]
    h0, h1 = [(-B).subs(box) for box in boxes]
    require(0 < a0 < a1 and 0 < h0 < h1, "IR signs")
    low, high = a0/h1, a1/h0
    require(sp.Rational(41361044, 10**8) < low < high < sp.Rational(41361045, 10**8),
            "ratio enclosure")
    require(4*a0 > h1, "heterotic x^2=1/4 should obey the inequality")
    return dict(A=str(A), B=str(B), A_interval=[str(a0), str(a1)],
                minus_B_interval=[str(h0), str(h1)],
                ratio_interval_exact=[str(low), str(high)],
                ratio_interval_outward=["0.41361044", "0.41361045"])


def verify():
    A, B = ir_coefficients(WEIGHTS)
    polynomials = uv_polynomials(WEIGHTS)
    channels = [check_channel(i+1, poly, TAIL_START[i]) for i, poly in enumerate(polynomials)]
    return dict(system="SO(32), D=10, M=1, four-gluon U,V through degree four",
                inputs="heterotic g^(1)/Y and g^(2)/H, Y=g_YM^2, H=8*pi*G",
                conclusion="0 <= A + B*x^2, B < 0. Conditional upper bound A/(-B).",
                multipliers=WEIGHTS, ir=ratio_interval(A, B), channels=channels)


if __name__ == "__main__":
    report = verify()
    path = Path(__file__).resolve().with_suffix(".json")
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("Checked all six channels for m^2 >= 1 and all allowed spins.")
    print("A =", report["ir"]["A"])
    print("B =", report["ir"]["B"])
    print("0.41361044 < A/(-B) < 0.41361045")
