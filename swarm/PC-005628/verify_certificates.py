#!/usr/bin/env python3
"""
Standalone zero-dependency (Python standard library only: json, fractions, math, os)
checker for data/lp_dual_certificates.json.

Reconstructs every dual slack polynomial from the exact rational multipliers stored in
data/lp_dual_certificates.json and verifies via exact rational Sturm's theorem that:
  - all 8 A1g minimax in-band dispersion bounds (degree-9 rational polynomials), and
  - all 4 c66 conditional two-frequency lower bounds (degree-3/degree-5 rational
    polynomials using conservative pi_hi = 3141592654/10^9 > pi)
hold continuously across all relaxation times tau in [0, infinity] with zero
discretization error and zero floating-point ambiguity.

Run with:
    python3 verify_certificates.py
"""
from fractions import Fraction
import json
import math
import os


def _trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def _add(a, b):
    r = [Fraction(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return _trim(r)


def _mul(a, b):
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return _trim(r)


def _scale(a, s):
    return _trim([x * s for x in a])


def _deriv(a):
    return [Fraction(0)] if len(a) <= 1 else _trim([a[i] * i for i in range(1, len(a))])


def _rem(a, b):
    a, b = _trim(a), _trim(b)
    db, lb = len(b) - 1, b[-1]
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        sh = (len(a) - 1) - db
        c = a[-1] / lb
        for i in range(db + 1):
            a[sh + i] -= c * b[i]
        a = _trim(a)
    return a


def _gcd(a, b):
    a, b = _trim(a), _trim(b)
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, _rem(a, b)
    return _scale(a, Fraction(1) / a[-1]) if a[-1] != 0 else a


def _div_exact(a, b):
    a, b = _trim(a), _trim(b)
    db, lb = len(b) - 1, b[-1]
    q = [Fraction(0)] * max(1, len(a) - db)
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        sh = (len(a) - 1) - db
        c = a[-1] / lb
        q[sh] = c
        for i in range(db + 1):
            a[sh + i] -= c * b[i]
        a = _trim(a)
    return _trim(q)


def sturm_positive_root_count(p):
    p = _trim(p)
    while len(p) > 1 and p[0] == 0:
        p = p[1:]
    if len(p) <= 1:
        return 0
    g = _gcd(p, _deriv(p))
    if len(g) > 1:
        p = _div_exact(p, g)

    def norm(q):
        return q if (len(q) == 1 and q[0] == 0) else [c / abs(q[-1]) for c in q]

    chain = [norm(p), norm(_deriv(p))]
    while len(chain[-1]) > 1:
        r = _rem(chain[-2], chain[-1])
        if len(r) == 1 and r[0] == 0:
            break
        chain.append(norm([-c for c in r]))

    def sign_changes(vals):
        nz = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)

    return sign_changes([q[0] for q in chain]) - sign_changes([q[-1] for q in chain])


def main():
    cert_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "lp_dual_certificates.json")
    with open(cert_path, "r") as f:
        bundle = json.load(f)

    n_ok = 0
    for k, c in bundle["a1g_minimax_certificates"].items():
        Mc = Fraction(c["M_cert_frac"])
        wt = Fraction(c["wtau_frac"])
        rl1, rh1, rl2, rh2 = [Fraction(s) for s in c["band_ratios_frac"]]
        y1, y2, u1, u2 = [Fraction(s) for s in c["dual_y1_y2_u1_u2_frac"]]
        D1, D2 = [Fraction(1), Fraction(0), rl1 * rl1], [Fraction(1), Fraction(0), rh1 * rh1]
        D3, D4 = [Fraction(1), Fraction(0), rl2 * rl2], [Fraction(1), Fraction(0), rh2 * rh2]
        Dre, Det = _mul(D1, D2), _mul(D3, D4)
        Dall = _mul(Dre, Det)
        P = _mul([y1, y2], Dall)
        P = _add(P, _scale(_mul(_mul([Fraction(1), Fraction(0), Fraction(1)], _add(D2, _scale(D1, -Mc))), Det), u1))
        P = _add(P, _scale(_mul(_mul([Fraction(0), Fraction(1), Fraction(0), Fraction(1)], _add(D4, _scale(D3, -Mc))), Dre), u2))
        obj = y1 + wt * y2
        inf_v = y2 + u2 * (Fraction(1) / (rl2 * rl2) - Mc / (rh2 * rh2))
        roots = sturm_positive_root_count(P)
        assert obj < 0 and u1 >= 0 and u2 >= 0 and inf_v >= 0 and P[0] > 0 and P[-1] > 0 and roots == 0, f"FAIL {k}"
        n_ok += 1
        print(f"[PASS] {k:28s} : M >= {float(Mc):.5f} (deg={len(P)-1}, pos_roots=0)")

    r2, r3 = Fraction(1690, 25), Fraction(1034, 25)
    DC1, DC2 = Fraction(114625, 100000), Fraction(2572, 100000)
    D1 = [Fraction(1), Fraction(0), Fraction(1)]
    D2 = [Fraction(1), Fraction(0), r2 * r2]
    D3 = [Fraction(1), Fraction(0), r3 * r3]
    X = [Fraction(0), Fraction(1)]
    for k, c in bundle["c66_conditional_bound_certificates"].items():
        pi_hi = Fraction(c["pi_upper_bound_frac"])
        assert float(pi_hi) > math.pi, "pi_hi must strictly exceed pi"
        S_lo = Fraction(2000, 1) / pi_hi
        W1_hi = Fraction(5000000, 1) * pi_hi
        nu1, nu2, lam = [Fraction(s) for s in c["dual_nu1_nu2_lam_frac"]]
        if c["objective_kind"] == "eta2_169":
            P = _add(_add(_add(_scale(_mul(X, D1), S_lo), _scale(D2, -nu1)), _scale(D1, -nu2)), _scale(_mul(X, D2), lam))
        else:
            D2D3, D1D3 = _mul(D2, D3), _mul(D1, D3)
            P = _add(_add(_add(_scale(_mul(_mul(X, D1), _add(D2, _scale(D3, -1))), S_lo), _scale(D2D3, -nu1)), _scale(D1D3, -nu2)), _scale(_mul(X, D2D3), lam))
        roots = sturm_positive_root_count(P)
        eta1_lim = c["eta1_max_Pa_s"]
        if eta1_lim is None:
            assert lam == 0
            B = nu1 * DC1 + nu2 * DC2
        else:
            B = nu1 * DC1 + nu2 * DC2 - lam * (W1_hi * Fraction(str(eta1_lim)) / Fraction(10**6))
        assert (nu1 + nu2 <= 0) and (lam >= 0) and (P[0] > 0) and (P[-1] > 0) and (roots == 0), f"FAIL {k}"
        assert abs(float(B) - c["B_cert_mP"]) < 1e-5, f"Bound mismatch {k}"
        n_ok += 1
        print(f"[PASS] {k:28s} : bound >= {float(B):.5f} mP (deg={len(P)-1}, pos_roots=0)")

    print(f"VERIFIED ALL {n_ok}/12 EXACT RATIONAL STURM DUAL PROOF CERTIFICATES.")


if __name__ == "__main__":
    main()
