#!/usr/bin/env python3
"""Check the archived finite-band certificate using only the Python standard library.

This is independent of the complex eigenvalue solver and of SymPy's resultant
and root isolation. Polynomial coefficient lists are in ascending order.
See CERTIFICATE.md for the sign argument and the scope of the certificate.
"""

from fractions import Fraction as Q
from math import comb, factorial, isclose, lcm
from pathlib import Path
import json


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def value(coeffs, x):
    ans = 0
    for a in reversed(coeffs):
        ans = ans * x + a
    return ans


def integers(poly):
    """Clear positive common denominators."""
    scale = lcm(*(a.denominator for a in poly))
    return [int(a * scale) for a in poly]


def interpolate(ys):
    """Newton interpolation at 0,1,... by forward differences."""
    p = [Q(0)] * len(ys)
    basis = [1]
    for n in range(len(ys)):
        multiplier = Q(ys[0], factorial(n))
        for i, a in enumerate(basis):
            p[i] += multiplier * a
        basis = [a - n * b for a, b in zip([0] + basis, basis + [0])]
        ys = [b - a for a, b in zip(ys, ys[1:])]
    while len(p) > 1 and not p[-1]:
        p.pop()
    return p


def determinant(rows):
    """Fraction-free elimination on an integer square matrix."""
    A = [list(row) for row in rows]
    sign, last, n = 1, 1, len(A)
    for j in range(n - 1):
        if A[j][j] == 0:
            alternate = next((k for k in range(j + 1, n) if A[k][j]), None)
            if alternate is None:
                return 0
            A[j], A[alternate] = A[alternate], A[j]
            sign = -sign
        pivot = A[j][j]
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                numerator = pivot * A[i][k] - A[i][j] * A[j][k]
                A[i][k], remainder = divmod(numerator, last)
                check(not remainder, "Non-exact division")
        last = pivot
    return sign * A[-1][-1]


def hurwitz_at(p, x, u):
    """Density, doubled phase, reservoir and thermal shift at z=s/kappa."""
    eta, r, d, c, m = (p[key] for key in ("eta", "r", "d", "c", "m"))

    def characteristic(z):
        e = x + eta * z
        rows = [[e, z, 0, 2], [z, -e, -c, 0], [1, 0, r + z, 0], [-m * u, 0, 0, z + u + d * x]]
        scales = [lcm(*(v.denominator for v in row)) for row in rows]
        matrix = [[int(v * scale) for v in row] for row, scale in zip(rows, scales)]
        return Q(-determinant(matrix), scales[0] * scales[1] * scales[2] * scales[3])

    a0, a1, a2, a3, a4 = interpolate([characteristic(z) for z in range(5)])
    check(a4 == 1 + eta**2, "Quartic normalization")
    return a3 * a2 * a1 - a4 * a1**2 - a3**2 * a0


def reconstruct(p):
    # The quartic bounds the degrees of H by 6 in x and 3 in u.
    # Interpolate in u first, then in x, padding reduced-degree specializations.
    points = []
    for x in range(7):
        row = interpolate([hurwitz_at(p, x, u) for u in range(4)])
        points.append(row + [Q(0)] * (4 - len(row)))
    cols = []
    for column in zip(*points):
        col = interpolate(list(column))
        cols.append(col + [Q(0)] * (7 - len(col)))
    flat = integers([v for row in zip(*cols) for v in row])
    return [flat[j : j + 4] for j in range(0, 28, 4)]


def sylvester(H, u):
    # Five shifted rows of H and six of its x derivative.
    a = [value(row, u) for row in H][::-1]
    b = [(6 - i) * v for i, v in enumerate(a[:-1])]
    rows = [[0] * j + coeff + [0] * (n - 1 - j) for coeff, n in [(a, 5), (b, 6)] for j in range(n)]
    return determinant(rows)


def variations(poly, low, high):
    """Descartes changes for x=(low+high*t)/(1+t), with t>0.

    Form (1+t)^n P(x) with a positive integer scaling. Check the two
    endpoints separately so no zero at a shared partition point is lost.
    """
    scale = lcm(low.denominator, high.denominator)
    a, b = int(low * scale), int(high * scale)
    q = [poly[-1]]
    for j, coef in enumerate(poly[-2::-1], start=1):
        c = coef * scale**j
        q = [a * v + b * w + c * comb(j, k) for k, (v, w) in enumerate(zip(q + [0], [0] + q))]
    check(q[0] and q[-1], "Root at a partition point")
    signs = [v > 0 for v in q if v]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def count(poly, low, high, depth=0):
    check(low < high and depth < 128, "Invalid or unresolved interval")
    v = variations(poly, low, high)
    if v <= 1:
        return v
    mid = (low + high) / 2
    return count(poly, low, mid, depth + 1) + count(poly, mid, high, depth + 1)


def positive(poly, low, high):
    poly = integers(poly)
    check(value(poly, low) > 0 and count(poly, low, high) == 0, "Unverified positivity")


def verify(data, key):
    entry = data[key]
    cert = entry["certificate"]
    p = {k: Q(v) for k, v in cert["decimal_parameters"].items()}
    rate = data["kappa_s_inv"]
    h = data["hbar_over_m_m2_s"]
    k0, k1 = data["k_band_m_inv"]
    expected = dict(
        eta=entry["eta_KS"],
        d=2 * data["D_th_m2_s"] / h,
        r=data["gamma_R_s_inv"] / rate,
        c=data["Gamma_c_s_inv"] / rate,
        m=data["mu_T_s_inv"] / rate,
        x_lo=0.5 * h * k0 * k0 / rate,
        x_hi=0.5 * h * k1 * k1 / rate,
    )
    check(p == {k: Q(str(v)) for k, v in expected.items()}, "Normalized inputs")
    H = reconstruct(p)
    xl, xh = p["x_lo"], p["x_hi"]

    def at_x(x):
        return [value(col, x) for col in zip(*H)]

    # Each entry in the 11 by 11 Sylvester matrix is at most cubic in u.
    resultant = integers(interpolate([sylvester(H, u) for u in range(34)]))
    polys = {"k_min": integers(at_x(xl)), "k_max": integers(at_x(xh)), "multiple": resultant}
    check({name: len(P) - 1 for name, P in polys.items()} == cert["degrees"], "Polynomial degrees")

    events = cert["increasing_u_events"]
    samples = cert["increasing_u_samples"]
    check(len(events) + 1 == len(samples), "Slice count")
    cells = [tuple(map(Q, event["u_bracket"])) for event in events]
    kap = Q(str(rate))
    tau_min, tau_max = map(lambda x: Q(str(x)), data["tau_interval_s"])
    lows = [1 / (kap * tau_max)] + [b for _, b in cells]
    highs = [a for a, _ in cells] + [1 / (kap * tau_min)]

    for lo, hi, sample in zip(lows, highs, samples):
        check(all(count(poly, lo, hi) == 0 for poly in polys.values()), "Omitted candidate")
        u = Q(sample["u_rational"])
        check(lo < u < hi, "Sample outside gap")
        slice_poly = [value(row, u) for row in H]
        if sample["status"] == "growth":
            x = Q(sample["x_rational"])
            check(xl <= x <= xh and value(slice_poly, x) < 0, "Growth witness")
        else:
            check(sample["status"] == "damped", "Unknown status")
            positive(slice_poly, xl, xh)

    crossings = []
    for j, ((lo, hi), event) in enumerate(zip(cells, events)):
        check(event["source"] in polys, "Unknown source")
        check(10**13 * (hi - lo) < hi + lo, "Insufficient precision in u bracket")
        for name, poly in polys.items():
            check(count(poly, lo, hi) == int(name == event["source"]), "Incorrect isolation")
        t = float(2 / (kap * (lo + hi)))
        check(isclose(event["tau_s"], t, rel_tol=1e-14), "Candidate time")
        left, right = [s["status"] for s in samples[j : j + 2]]
        if left != right:
            check(event["role"] == "transition", "Unmarked transition")
            crossings.append(t)
        elif left == "damped":
            check(event["role"] == "damped (positive shifted coefficients)", "Incorrect damping label")
            # Positivity of every coefficient of H(xl+y, u) in y.
            for i in range(7):
                positive(
                    [sum(comb(j, i) * col[j] * xl ** (j - i) for j in range(i, 7)) for col in zip(*H)], lo, hi
                )
        else:
            check(event["role"] == "growth (negative at midpoint in x)", "Incorrect growth label")
            positive([-v for v in at_x((xl + xh) / 2)], lo, hi)
    check(samples[0]["status"] == samples[-1]["status"] == "damped", "Exterior sign")
    check(len(crossings) == 2 and sorted(crossings) == cert["unstable_window_s"], "Wrong window")
    print(
        f"{key}: {len(cells)} isolated candidates, {len(crossings)} sign changes, "
        f"growth from {min(crossings) * 1e15:.5f} fs to {max(crossings) * 1e6:.7f} us"
    )


if __name__ == "__main__":
    records = json.loads(Path(__file__).with_name("stability_window.json").read_text())
    for name in ("rounded_eta", "as_in_code"):
        verify(records, name)
