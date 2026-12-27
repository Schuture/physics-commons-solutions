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
            if event["role"] == "growth (negative at midpoint in x)":
                witness = (xl + xh) / 2
            elif event["role"] == "growth (negative at rational witness)":
                witness = Q(event["x_witness_rational"])
                check(xl <= witness <= xh, "Rational growth witness outside band")
            else:
                raise ArithmeticError("Incorrect growth label")
            positive([-v for v in at_x(witness)], lo, hi)
    check(samples[0]["status"] == samples[-1]["status"] == "damped", "Exterior sign")
    check(len(crossings) == 2 and sorted(crossings) == cert["unstable_window_s"], "Wrong window")
    print(
        f"{key}: {len(cells)} isolated candidates, {len(crossings)} sign changes, "
        f"growth from {min(crossings) * 1e15:.5f} fs to {max(crossings) * 1e6:.7f} us"
    )


def verify_asymptotic_bound(refined, eta_tag):
    """Exact rational continuum proof for all tau >= tau_exact_corner and all m > 0.

    Certifies:
      1. H(x, u; m=0) > 0 for all x > 0, u > 0 (all bivariate coefficients nonnegative, nontrivial).
      2. Concavity A(x_hi, u) < 0 for all u <= u_corner (excludes re-entrant stability as m -> inf).
      3. On the entire unstable window of corner_exact (tau in (tau_corner, 0.3535 us)), every
         negative witness lies in A(x, u) < 0 (via a single exact bivariate shifted box on
         [x_lo, 5] x [u_conc(x_lo), u_high]), proving all m >= m_corner are unstable there.
      4. On the overlapping long-time continuum tau in [10 ns, inf) (u in [0, u_10ns], 35x overlap),
         H(x_lo, u; w=4e-3) < 0 and A(x_lo, u) < 0, proving every stable point has w = m*u < 4e-3.
      5. Tight continuous-band Descartes bracket on the exact u -> 0 limit w_inf.
    """
    cert = refined[eta_tag]["hurwitz_certificates"]["corner_exact"]["certificate"]
    env = refined["global_envelope_above_corner"][eta_tag]
    p = {k: Q(v) for k, v in cert["decimal_parameters"].items()}
    eta, r, d, c, xl, xh = (p[k] for k in ("eta", "r", "d", "c", "x_lo", "x_hi"))
    kap = Q(str(refined["kappa_s_inv"]))

    # 1. H(x, u; m=0) > 0 for all x > 0, u > 0.
    H_m0 = reconstruct({**p, "m": Q(0)})
    check(all(v >= 0 for row in H_m0 for v in row) and any(v > 0 for row in H_m0 for v in row), "H(m=0) sign")

    # 2. Strict concavity of H(x_hi, u; m) in m for all u <= u_corner.
    trans = [ev for ev in cert["increasing_u_events"] if ev["role"] == "transition"]
    check(len(trans) == 2, "Expected two transitions in corner_exact")
    u_low_win = Q(trans[0]["u_bracket"][1])
    u_high_win = Q(trans[1]["u_bracket"][0])
    u_corner_hi = Q(trans[1]["u_bracket"][1])
    check((1 + eta**2) * eta * (u_corner_hi + d * xh) - (1 - eta**2) * xh < 0, "Expected m^2 concavity at x_hi")

    # 3. Single-box exact bivariate lower bound: H(x, u; m_corner) > 0 on [xl, 5] x [u_conc(xl), u_high_win].
    u_conc_xl = ((1 - eta**2) / (eta * (1 + eta**2)) - d) * xl
    x_cap = Q(5)
    check((1 + eta**2) * eta * (u_high_win + d * x_cap) - (1 - eta**2) * x_cap < 0, "Expected concavity for x >= 5")
    H_c = reconstruct(p)
    Hx = [[sum(comb(k, i) * H_c[k][j] * xl ** (k - i) for k in range(i, 7)) for j in range(4)] for i in range(7)]
    Hxu = [[sum(comb(q, j) * Hx[i][q] * u_conc_xl ** (q - j) for q in range(j, 4)) for j in range(4)] for i in range(7)]
    dx, du = x_cap - xl, u_high_win - u_conc_xl
    lb = Hxu[0][0] + sum(
        Hxu[i][j] * (dx**i) * (du**j) for i in range(7) for j in range(4) if (i or j) and Hxu[i][j] < 0
    )
    check(lb > 0, "Bivariate lower bound failed on [xl, 5] x [u_conc, u_high]")

    # 4. Overlapping long-time continuum tau in [10 ns, inf): certify H(xl, u; w=4e-3) < 0 on [0, u_10ns].
    u_10ns = 1 / (kap * Q(1, 10**8))
    check(u_10ns > u_low_win, "Expected overlap between corner_exact window and [10 ns, inf)")
    check((1 + eta**2) * eta * (u_10ns + d * xl) - (1 - eta**2) * xl < 0, "Expected concavity at xl on [0, u_10ns]")

    def hurwitz_w(x, u_val, w):
        def characteristic(z):
            e = x + eta * z
            rows = [[e, z, 0, 2], [z, -e, -c, 0], [1, 0, r + z, 0], [-w, 0, 0, z + u_val + d * x]]
            scales = [lcm(*(v.denominator for v in row)) for row in rows]
            matrix = [[int(v * scale) for v in row] for row, scale in zip(rows, scales)]
            return Q(-determinant(matrix), scales[0] * scales[1] * scales[2] * scales[3])

        a0, a1, a2, a3, a4 = interpolate([characteristic(z) for z in range(5)])
        check(a4 == 1 + eta**2, "Quartic normalization")
        return a3 * a2 * a1 - a4 * a1**2 - a3**2 * a0

    W_cap = Q(4, 1000)
    neg_poly_W = integers([-v for v in interpolate([hurwitz_w(xl, u_i, W_cap) for u_i in range(4)])])
    check(value(neg_poly_W, Q(0)) > 0 and value(neg_poly_W, u_10ns) > 0, "Endpoint sign at W=4e-3")
    check(count(neg_poly_W, Q(0), u_10ns) == 0, "Unexpected root of H(xl, u; W=4e-3) on [0, u_10ns]")
    # Exact modulus bound on P(z)/[(z+r)(z+g)] = 0: for all x in [xl, xh], u in [0, u_10ns], w < 4e-3,
    # no root can satisfy |Im z| >= rho * x (checked at rho = 1.004 << 1.25).
    check(eta * (u_10ns + d * xl) < xl and eta * d < 1, "Expected 0 < x - eta*(u+d*x) < x")
    rho = Q(1004, 1000)
    lhs = ((1 + eta**2) * rho**2 - Q(1, 1) / (1 + eta**2)) * xl**2
    rhs = c * (1 + r / (rho * xl)) + 2 * W_cap * (eta + Q(1, 1) / rho)
    check(lhs > rhs, "Expected Re(omega)/eps < 1.004 on tau in [10 ns, inf)")

    # 4b. Extend exact Re(omega)/eps < 1.25 exclusion for all Q > 0.5 modes down to tau = 100 fs:
    # For |sigma| < Omega (Q > 0.5), u/|z+u+dx| < sqrt(2) universally; at m <= 0.60 and rho >= 1.25,
    # LHS/x^2 - RHS/x^2 > 0 for all x >= xl and rho >= 1.25. Four witness momenta certify m < 0.60
    # across [130 fs, 10 ns]. For [100 fs, 130 fs], m < m_corner excludes x >= 25 and rho >= 5, while
    # on x <= 25, rho <= 5 (Omega <= 125) u/|z+u+dx| < u_130fs/(u_130fs - 125), so x = 150 certifying
    # m < 0.78 extends the exact rational Q > 0.5 exclusion all the way down to tau = 100 fs (0.1 ps).
    m_cap = Q(60, 100)
    sq2_hi = Q(1414214, 1000000)
    check(sq2_hi**2 > 2, "Upper bound on sqrt(2)")
    rho_ac = Q(5, 4)
    lhs_ac = (1 + eta**2) * rho_ac**2 - Q(1, 1) / (1 + eta**2)
    rhs_ac = c * (1 + r / (rho_ac * xl)) / (xl**2) + 2 * m_cap * (sq2_hi + 2 * eta * rho_ac) / xl
    check(lhs_ac > rhs_ac and 2 * (1 + eta**2) * rho_ac > 4 * m_cap * eta / xl, "Expected Q>0.5 bound at m<=0.60")
    u_130fs = 1 / (kap * Q(13, 10**14))
    for xw, ua, ub in ((xl, u_10ns, Q(10)), (Q(10), Q(10), Q(150)), (Q(40), Q(150), Q(800)), (Q(120), Q(800), u_130fs)):
        check((1 + eta**2) * eta * (ub + d * xw) - (1 - eta**2) * xw < 0, "Expected concavity on [130 fs, 10 ns]")
        neg_p = integers([-v for v in interpolate([hurwitz_w(xw, u_i, m_cap * u_i) for u_i in range(4)])])
        check(value(neg_p, ua) > 0 and value(neg_p, ub) > 0, "Endpoint sign at m=0.60")
        check(count(neg_p, ua, ub) == 0, "Unexpected root of H(xw, u; m=0.60)")
    m_c = p["m"]
    x_mid, rho_hi = Q(25), Q(5)
    check(
        lhs_ac > c * (1 + r / (rho_ac * x_mid)) / (x_mid**2) + 2 * m_c * (sq2_hi + 2 * eta * rho_ac) / x_mid,
        "Expected x >= 25 exclusion for m <= m_corner",
    )
    lhs_hi = (1 + eta**2) * rho_hi**2 - Q(1, 1) / (1 + eta**2)
    rhs_hi = c * (1 + r / (rho_hi * xl)) / (xl**2) + 2 * m_c * (sq2_hi + 2 * eta * rho_hi) / xl
    check(lhs_hi > rhs_hi, "Expected rho >= 5 exclusion for m <= m_corner")
    F_hi = u_130fs / (u_130fs - x_mid * rho_hi)
    m_cap2 = Q(78, 100)
    rhs_100 = c * (1 + r / (rho_ac * xl)) / (xl**2) + 2 * m_cap2 * F_hi * (1 + eta * sq2_hi * rho_ac) / xl
    check(
        lhs_ac > rhs_100 and 2 * (1 + eta**2) * rho_ac > 2 * m_cap2 * F_hi * eta * sq2_hi / xl,
        "Expected Q>0.5 bound on [100 fs, 130 fs] at m <= 0.78",
    )
    u_100fs = 1 / (kap * Q(10, 10**14))
    xw_100 = Q(150)
    check((1 + eta**2) * eta * (u_100fs + d * xw_100) - (1 - eta**2) * xw_100 < 0, "Expected concavity at x=150")
    neg_100 = integers([-v for v in interpolate([hurwitz_w(xw_100, u_i, m_cap2 * u_i) for u_i in range(4)])])
    check(value(neg_100, u_130fs) > 0 and value(neg_100, u_100fs) > 0, "Endpoint sign at m=0.78")
    check(count(neg_100, u_130fs, u_100fs) == 0, "Unexpected root of H(150, u; m=0.78)")

    # 4c. Close the final strip tau in (tau_exact_corner, 100 fs] (u in [u_100fs, u_high_win]) for the
    # [k, 1.03k] acoustic diagnostic: P(-0.99*u) < 0 implies a real thermal root z_T < -0.99*u, so Vieta
    # forces |sigma| < 0.01*u for all complex roots; splitting x in [xl, 4] and [4, 25] certifies
    # Omega(1.03k)^2 / Omega(k)^2 > 1.076696 > 1.03^2.5 (slope > 1.25) for all m in [0, m_corner].
    a4 = 1 + eta**2
    lam = Q(99, 100)
    x_max_loc = Q(27)
    q_min = a4 * lam**2 - 2 * eta * lam * x_max_loc / u_100fs
    check(q_min > 0, "Quadratic positivity at z = -0.99*u")
    check(
        -q_min * (lam - r / u_100fs) * (1 - lam) + 2 * m_c * eta * (lam**2) / u_100fs < 0,
        "Expected real thermal root z_T < -0.99*u",
    )
    sig_frac = (1 - lam) / 2 + (r + d * x_max_loc + 2 * eta * x_max_loc / a4) / (2 * u_100fs)
    check(sig_frac < Q(1, 100), "Expected Vieta bound |sigma| < 0.01*u")
    s_step = Q(10609, 10000)  # 1.03^2
    R_req = Q(1076696, 1000000)  # strictly above 1.03^2.5
    check(R_req**2 > Q(103, 100) ** 5, "Rational upper bound on 1.03^2.5")
    for x_lo_c, x_hi_c in ((xl, Q(4)), (Q(4), x_mid)):
        x_hi_p = s_step * x_hi_c
        g_rat = (1 + d * x_hi_p / u_100fs) / ((1 - sig_frac) ** 2)
        sig_m = (2 * eta * x_hi_p + c * r / (x_lo_c**2) + 2 * m_c * eta * g_rat) / (2 * a4)
        check(sig_m < r and sig_m < Q(1, 10), "Expected tight |sigma| bound")
        coeff_om2_lo = a4 - 2 * m_c * eta * u_100fs / ((u_100fs - sig_m) ** 2)
        check(coeff_om2_lo > 0, "Expected positive Omega^2 coefficient")
        om2_max = (
            x_hi_p**2 + 2 * m_c * x_hi_p + c + a4 * sig_m**2 + 2 * m_c * x_hi_p * sig_m / (u_100fs - sig_m)
        ) / coeff_om2_lo
        re_hi = x_hi_p * sig_m / (u_100fs - sig_m) + om2_max * eta * u_100fs / ((u_100fs - sig_m) ** 2)
        re_lo = (
            -(u_100fs * eta * sig_m + d * x_hi_p**2) / (u_100fs - sig_m)
            - x_hi_p * om2_max / ((u_100fs - sig_m) ** 2)
        )
        D_hi = a4 * sig_m**2 + 2 * m_c * re_hi
        D_lo = -2 * eta * x_hi_p * sig_m - c * r**2 / (x_lo_c**2) + 2 * m_c * re_lo
        check(-s_step * (s_step - 1) * x_lo_c**2 + (s_step - 1) * c + s_step * D_hi - D_lo < 0, "m-monotonicity")
        Q2 = s_step**2 - R_req
        Q1 = 2 * m_c * (s_step - R_req)
        Q0 = (c + D_lo) - R_req * (c + D_hi)
        check(Q2 > 0 and 2 * Q2 * x_lo_c + Q1 > 0 and Q2 * x_lo_c**2 + Q1 * x_lo_c + Q0 > 0, "Slope > 1.25 check")

    # 4d. Exact local logarithmic derivative d ln(Omega)/d ln(k) > 1.25 via implicit differentiation of P(z)=0:
    # Certify m < 4.60 (g_tilde*n0 < 1.1419e-3, within 0.17% of corner_exact) on [16.80 fs, 100 fs] via two
    # witness momenta (x=300, 900), and prove d ln(Omega)/d ln(k) > 1.25 for all m <= 4.60 and all u >= u_100fs
    # (tau in (0, 100 fs]), yielding a full L-shaped exact rational exclusion for the exact local slope as well.
    m_loc = Q(460, 100)
    u_16p8fs = 1 / (kap * Q(168, 10**16))
    for xw, ua, ub in ((Q(300), u_100fs, Q(8000)), (Q(900), Q(8000), u_16p8fs)):
        check((1 + eta**2) * eta * (ub + d * xw) - (1 - eta**2) * xw < 0, "Expected concavity on [16.8 fs, 100 fs]")
        neg_p = integers([-v for v in interpolate([hurwitz_w(xw, u_i, m_loc * u_i) for u_i in range(4)])])
        check(value(neg_p, ua) > 0 and value(neg_p, ub) > 0, "Endpoint sign at m=4.60")
        check(count(neg_p, ua, ub) == 0, "Unexpected root of H(xw, u; m=4.60)")
    for x_lo_c, x_hi_c in ((xl, Q(4)), (Q(4), x_mid)):
        g_rat = (1 + d * x_hi_c / u_100fs) / ((1 - sig_frac) ** 2)
        sig_m = (2 * eta * x_hi_c + c * r / (x_lo_c**2) + 2 * m_loc * eta * g_rat) / (2 * a4)
        check(sig_m < r, "Expected sig_m < r for local slope")
        coeff_om2_lo = a4 - 2 * m_loc * eta * u_100fs / ((u_100fs - sig_m) ** 2)
        om2_max = (
            x_hi_c**2 + 2 * m_loc * x_hi_c + c + a4 * sig_m**2 + 2 * m_loc * x_hi_c * sig_m / (u_100fs - sig_m)
        ) / coeff_om2_lo
        om_hi = Q(int(float(om2_max) ** 0.5) + 1)
        check(om_hi**2 > om2_max, "Exact upper bound on Omega")
        u_m = u_100fs - sig_m
        D_hi = a4 * sig_m**2 + 2 * m_loc * (x_hi_c * sig_m / u_m + om2_max * eta * u_100fs / (u_m**2))
        check(x_lo_c**2 > c + D_hi, "Expected lead decreasing in m")
        z_hi = sig_m + om_hi
        ReEx_hi = (
            2 * eta * sig_m
            + 2 * m_loc * ((sig_m + d * x_hi_c) / u_m + om2_max / (u_m**2))
            + 2 * m_loc * u_100fs * d * (x_hi_c + eta * z_hi) / (u_m**2)
        )
        ImEx_hi = (
            2 * eta * om_hi
            + 2 * m_loc * om_hi * u_100fs / (u_m**2)
            + 2 * m_loc * u_100fs * d * (x_hi_c + eta * z_hi) / (u_m**2)
        )
        ImEz_hi = c * r * (2 * r) / (x_lo_c**3) + 2 * m_loc * u_100fs * (eta * (u_100fs + d * x_hi_c) + x_hi_c) * 2 * om_hi / (u_m**3)
        ReEz_hi = 2 * a4 * sig_m + 2 * eta * x_hi_c + c * r / (x_lo_c**2) + 2 * m_loc * u_100fs * (eta * (u_100fs + d * x_hi_c) + x_hi_c) / (u_m**2)
        aR, aI = ReEx_hi / (2 * x_lo_c), ImEx_hi / (2 * x_lo_c)
        bR, bI = ImEz_hi / (2 * a4 * x_lo_c), ReEz_hi / (2 * a4 * x_lo_c)
        check(aR < 1 and bR < 1, "Expected small implicit-diff errors")
        fac_lo = ((1 - aR) * (1 - bR) - aI * bI) / ((1 + bR) ** 2 + bI**2)
        lead_lo = 2 * x_lo_c * (x_lo_c + m_loc) / (x_lo_c**2 + 2 * m_loc * x_lo_c + c + D_hi)
        check(lead_lo * fac_lo > Q(5, 4), "Exact local slope > 1.25 check")

    # 5. Tight continuous-band Descartes bracket on the exact u -> 0 limit w_inf.
    points = []
    for x in range(7):
        row = interpolate([hurwitz_w(x, Q(0), w) for w in range(3)])
        points.append(row + [Q(0)] * (3 - len(row)))
    cols = []
    for column in zip(*points):
        col = interpolate(list(column))
        cols.append(col + [Q(0)] * (7 - len(col)))
    flat = integers([v for row in zip(*cols) for v in row])
    H0 = [flat[j : j + 3] for j in range(0, 21, 3)]

    w_est = Q(str(env["exact_u0_limit_w_inf"]))
    w_lo = w_est * Q(99999999, 100000000)
    w_hi = w_est * Q(100000001, 100000000)
    check(value([row[2] for row in H0], xl) < 0, "Expected concave quadratic in w at x_lo")
    check(value([row[0] for row in H0], xl) > 0, "Expected damped g=0 state at x_lo")
    positive([value(row, w_lo) for row in H0], xl, xh)
    check(value([value(row, w_hi) for row in H0], xl) < 0, "Expected growth at w_hi")
    print(
        f"{eta_tag}/continuum: L-shaped exclusion certified for [k,1.03k] (tau>corner or m<=m_corner) "
        f"& exact dln(w)/dln(k) (tau>=16.8fs or m<=4.60); u->0 w_inf in [{float(w_lo):.9e}, {float(w_hi):.9e}]"
    )


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    records = json.loads((here / "stability_window.json").read_text())
    for name in ("rounded_eta", "as_in_code"):
        verify(records, name)
    phase_path = here / "phase_diagram_results.json"
    if phase_path.is_file():
        refined = json.loads(phase_path.read_text()).get("refined_sound_limits", {})
        for eta_tag in ("rounded_eta", "as_in_code"):
            certs = refined.get(eta_tag, {}).get("hurwitz_certificates", {})
            for label, entry in certs.items():
                wrapper = {
                    **{k: refined[k] for k in ("kappa_s_inv", "Gamma_c_s_inv", "gamma_R_s_inv", "D_th_m2_s", "hbar_over_m_m2_s", "k_band_m_inv", "tau_interval_s")},
                    "mu_T_s_inv": entry["mu_T_s_inv"],
                    f"{eta_tag}/{label}": entry,
                }
                verify(wrapper, f"{eta_tag}/{label}")
            if "global_envelope_above_corner" in refined:
                verify_asymptotic_bound(refined, eta_tag)
