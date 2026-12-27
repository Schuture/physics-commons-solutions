#!/usr/bin/env python3
"""Reproducibility checks for PC-007460. Run with Python 3, NumPy and SymPy.

  1. (h, hbar, QL, QR) character coefficients at three cutoffs.
  2. Circle currents, sector moding and the N=3 twisted-state example.
  3. Mirror phase groups, their generators and minimal-monomial GSO parities.
  4. Numerical comparisons of critical values for seven specified potentials.
     B2 uses both exponentiated GLSM equations. B1 uses the reduced sigma_2
     equation. kP denotes the fixed dual parameter Y_P in these routines.
  5. Mirror-map series and the cubic change of coordinates.
  6. Spectral thresholds, conditional central charges and allowed polynomials.
  7. RK4 comparison with the solution of the one-loop beta functions.
  8. Exact Jacobian classes and finite representatives, via verify_family_b.

The scripts test the displayed models. These computations do not fix a
contact-term prescription for the underlying worldsheet perturbation.

From this directory:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
    python3 -B verify_pc007460.py
"""
import cmath
from collections import Counter
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

import verify_family_b as fb


def add_series(a, b, coeff=1):
    res = Counter(a)
    for k, v in b.items():
        res[k] += coeff * v
    return {k: v for k, v in res.items() if v != 0}


def mul_1d_q(i_ch, k_ch, max_h):
    res = Counter()
    for hi, ci in i_ch.items():
        for (hk, qk), ck in k_ch.items():
            h = round(hi + hk, 8)
            if h <= max_h + 1e-9:
                res[(h, qk)] += ci * ck
    return dict(res)


def mul_2d_q(a, b, max_h):
    res = Counter()
    for (hla, hra), ca in a.items():
        for (hlb, hrb, ql, qr), cb in b.items():
            hl, hr = round(hla + hlb, 8), round(hra + hrb, 8)
            if hl <= max_h + 1e-9 and hr <= max_h + 1e-9:
                res[(hl, hr, ql, qr)] += ca * cb
    return dict(res)


def outer_h(left, right):
    return {(hl, hr): cl * cr for hl, cl in left.items() for hr, cr in right.items()}


def outer_hq(left, right):
    return {(hl, hr, ql, qr): cl * cr
            for (hl, ql), cl in left.items() for (hr, qr), cr in right.items()}


def inv_eta_no_q(max_n):
    coeffs = [0] * (max_n + 1)
    coeffs[0] = 1
    for n in range(1, max_n + 1):
        for k in range(n, max_n + 1):
            coeffs[k] += coeffs[k - n]
    return coeffs


def K_char_Q(m, max_h, p_coeffs, j_bound=4):
    # Keys: (h, Q = (m + 8j)/4), where J_3^3 = (i/sqrt(2)) dphi_L
    res = Counter()
    for j in range(-j_bound, j_bound + 1):
        qval = m + 8 * j
        h0 = qval * qval / 16.0
        if h0 > max_h + 1e-9:
            continue
        for n, cn in enumerate(p_coeffs):
            h = round(h0 + n, 8)
            if h <= max_h + 1e-9:
                res[(h, round(qval / 4.0, 8))] += cn
    return dict(res)


def ising_chars(max_h):
    N = int(2 * max_h) + 2
    plus = [0] * N
    minus = [0] * N
    plus[0] = minus[0] = 1
    for k in range(N):
        step = 2 * k + 1
        if step >= N:
            break
        for j in range(N - 1, step - 1, -1):
            plus[j] += plus[j - step]
            minus[j] -= minus[j - step]
    I0 = {round(j / 2.0, 8): (plus[j] + minus[j]) // 2 for j in range(N)
          if j / 2.0 <= max_h + 1e-9 and (plus[j] + minus[j]) != 0}
    Ie = {round(j / 2.0, 8): (plus[j] - minus[j]) // 2 for j in range(N)
          if j / 2.0 <= max_h + 1e-9 and (plus[j] - minus[j]) != 0}
    sig = [0] * (int(max_h) + 2)
    sig[0] = 1
    for n in range(1, len(sig)):
        for j in range(len(sig) - 1, n - 1, -1):
            sig[j] += sig[j - n]
    Is = {round(1 / 16.0 + n, 8): sig[n] for n in range(len(sig))
          if 1 / 16.0 + n <= max_h + 1e-9}
    return I0, Ie, Is


def check_a2_equivalence():
    print("=== [1] A_2 (k=2) N=2 minimal model vs S^1(R=sqrt(alpha')) x Ising with (h, hbar, Q_L, Q_R) ===")
    rows = []
    for max_h in [2.0, 3.0, 4.0]:
        p = inv_eta_no_q(int(max_h) + 2)
        I0, Ie, Is = ising_chars(max_h)
        K = {m: K_char_Q(m, max_h, p) for m in range(8)}
        c00 = add_series(mul_1d_q(I0, K[0], max_h), mul_1d_q(Ie, K[4], max_h))
        c04 = add_series(mul_1d_q(Ie, K[0], max_h), mul_1d_q(I0, K[4], max_h))
        c02 = add_series(mul_1d_q(I0, K[2], max_h), mul_1d_q(Ie, K[6], max_h))
        c06 = add_series(mul_1d_q(Ie, K[2], max_h), mul_1d_q(I0, K[6], max_h))
        c11 = add_series(mul_1d_q(Is, K[1], max_h), mul_1d_q(Is, K[5], max_h))
        c17 = add_series(mul_1d_q(Is, K[7], max_h), mul_1d_q(Is, K[3], max_h))

        # Diagonal A_2 NS-NS (even l)
        a2_diag = {}
        for ch in [c00, c04, c02, c06]:
            a2_diag = add_series(a2_diag, outer_hq(ch, ch))
        a2_diag = {k: v for k, v in a2_diag.items() if k[0] <= max_h + 1e-9 and k[1] <= max_h + 1e-9}

        # Charge-conjugate A_2 NS-NS (even l): c_{0,2} c_{0,6}^* + c_{0,6} c_{0,2}^*
        a2_cc = add_series(add_series(outer_hq(c00, c00), outer_hq(c04, c04)),
                           add_series(outer_hq(c02, c06), outer_hq(c06, c02)))
        a2_cc = {k: v for k, v in a2_cc.items() if k[0] <= max_h + 1e-9 and k[1] <= max_h + 1e-9}

        # A_2 NS-NS (odd l=1)
        a2_oddl = add_series(outer_hq(c11, c11), outer_hq(c17, c17))
        a2_oddl = {k: v for k, v in a2_oddl.items() if k[0] <= max_h + 1e-9 and k[1] <= max_h + 1e-9}

        # Direct S^1(R=sqrt(alpha')) lattice with (h, hbar, Q_L=(k3+w3)/2, Q_R=(k3-w3)/2)
        p_2d = outer_h({n: cn for n, cn in enumerate(p)}, {n: cn for n, cn in enumerate(p)})

        def bos_sum(lat):
            res = Counter()
            for (hl, hr, ql, qr), c in lat.items():
                for (nl, nr), cn in p_2d.items():
                    if hl + nl <= max_h + 1e-9 and hr + nr <= max_h + 1e-9:
                        res[(round(hl + nl, 8), round(hr + nr, 8), ql, qr)] += c * cn
            return dict(res)

        lat_we, lat_wo, lat_ke, lat_ko = Counter(), Counter(), Counter(), Counter()
        for k3 in range(-12, 13):
            for w3 in range(-12, 13):
                ql, qr = (k3 + w3) / 2.0, (k3 - w3) / 2.0
                hl, hr = ql * ql, qr * qr
                if hl <= max_h + 1e-9 and hr <= max_h + 1e-9:
                    key = (round(hl, 8), round(hr, 8), round(ql, 8), round(qr, 8))
                    (lat_we if w3 % 2 == 0 else lat_wo)[key] += 1
                    (lat_ke if k3 % 2 == 0 else lat_ko)[key] += 1

        I_same = add_series(outer_h(I0, I0), outer_h(Ie, Ie))
        I_diff = add_series(outer_h(I0, Ie), outer_h(Ie, I0))
        s1_wtwist = add_series(mul_2d_q(I_same, bos_sum(lat_we), max_h),
                               mul_2d_q(I_diff, bos_sum(lat_wo), max_h))
        s1_ktwist = add_series(mul_2d_q(I_same, bos_sum(lat_ke), max_h),
                               mul_2d_q(I_diff, bos_sum(lat_ko), max_h))
        s1_wtwist = {k: v for k, v in s1_wtwist.items() if k[0] <= max_h + 1e-9 and k[1] <= max_h + 1e-9}
        s1_ktwist = {k: v for k, v in s1_ktwist.items() if k[0] <= max_h + 1e-9 and k[1] <= max_h + 1e-9}

        # Odd l=1 matches k_3 in Z+1/2 with I_sigma I_sigma_bar
        lat_half = Counter()
        for k2 in range(-25, 26, 2):  # k3 = k2/2
            k3 = k2 / 2.0
            for w3 in range(-12, 13):
                ql, qr = (k3 + w3) / 2.0, (k3 - w3) / 2.0
                hl, hr = ql * ql, qr * qr
                if hl <= max_h + 1e-9 and hr <= max_h + 1e-9:
                    lat_half[(round(hl, 8), round(hr, 8), round(ql, 8), round(qr, 8))] += 1
        s1_half = mul_2d_q(outer_h(Is, Is), bos_sum(lat_half), max_h)
        s1_half = {k: v for k, v in s1_half.items() if k[0] <= max_h + 1e-9 and k[1] <= max_h + 1e-9}

        ok_diag = (a2_diag == s1_wtwist)
        ok_cc = (a2_cc == s1_ktwist)
        ok_odd = (a2_oddl == s1_half)
        assert ok_diag and ok_cc and ok_odd

        # Confirm momentum vs winding placement at (1/4, 1/4)
        diag_14 = sorted((ql, qr) for (hl, hr, ql, qr) in a2_diag if hl == 0.25 and hr == 0.25)
        cc_14 = sorted((ql, qr) for (hl, hr, ql, qr) in a2_cc if hl == 0.25 and hr == 0.25)
        assert diag_14 == [(-0.5, -0.5), (0.5, 0.5)]   # k_3 = +-1, w_3 = 0
        assert cc_14 == [(-0.5, 0.5), (0.5, -0.5)]     # k_3 = 0, w_3 = +-1 (V_{0,+-1})

        # Confirm G^+-_S1 at (3/2, 0) has Q_L = +-1, Q_R = 0
        g_32 = sorted((ql, qr) for (hl, hr, ql, qr) in a2_cc if hl == 1.5 and hr == 0.0)
        assert g_32 == [(-1.0, 0.0), (1.0, 0.0)]

        rows.append({
            "max_h": max_h,
            "n_terms_diag_hq": len(a2_diag),
            "n_terms_cc_hq": len(a2_cc),
            "n_terms_oddl_hq": len(a2_oddl),
            "exact_match_diag_hq": ok_diag,
            "exact_match_cc_hq": ok_cc,
            "exact_match_oddl_hq": ok_odd,
        })
        print(f"  max_h={max_h:.1f}: diag={len(a2_diag):3d}, cc={len(a2_cc):3d}, odd_l={len(a2_oddl):3d} "
              f"(h,hbar,Q_L,Q_R) exact match=(diag:{ok_diag}, cc:{ok_cc}, l=1:{ok_odd})")
    print("  Confirmed (1/4,1/4) (Q_L,Q_R): diag=[(-1/2,-1/2),(+1/2,+1/2)] (k3=+-1); "
          "cc=[(-1/2,+1/2),(+1/2,-1/2)] (w3=+-1, V_{0,+-1}).")
    return rows


def check_enhanced_currents():
    print("\n=== [2] Circle currents, quotient moding and a twisted-state check ===")
    # k3*w3=1 implies that each integer factor is a unit.
    sols = [(k, w) for k, w in product((-1, 1), repeat=2) if k*w == 1]
    assert all(Fraction(k, w) == 1 for k, w in sols)
    zn_inv = {}
    for n in (2, 3, 4, 6):
        ops = [f"{name} * exp(i*{k}*sqrt(2)*phi_L)"
               for k, _ in sols
               for name, charge in (("psi^3", 0), ("Psi_L", 1), ("Psi_L_dagger", -1))
               if (k + charge) % n == 0]
        assert len(ops) == (4 if n == 2 else 2)
        assert all(not op.startswith("psi^3") for op in ops)
        assert all(r*(n-r) > 0 for r in range(1, n))
        zn_inv[n] = ops
        print(f"  Z_{n} invariant currents at R/sqrt(alpha')=1: {ops}")

    # Labels pL4, pR4 are those of Acharya et al., eqs. (2.37)-(2.40).
    # With Psi_R ~ exp(+i H_R), the right exponential of the state has
    # momentum -(pR4+r/N). A loop winds z and zbar in opposite directions.
    moding = {}
    for s3 in (0, 1):
        moding[s3] = {}
        for left, right in product(("NS", "R"), repeat=2):
            pL4 = Fraction(int(left == "R"), 2)
            pR4 = Fraction(int(right == "R"), 2)
            shift = Fraction(s3 * int(left != right), 2)
            target = (left, right) if s3 == 0 else (right, left)
            for n in (2, 3, 4, 6):
                for r in range(n):
                    twist = Fraction(r, n)
                    # Integer parts k3,w3 do not affect the moding.
                    exL = (pL4 + twist) - (shift + twist)
                    exR = -(-pR4 - twist) + (shift - twist)
                    assert (exL, exR) == (pL4-shift, pR4+shift)
                    modes = tuple("NS" if e.denominator == 1 else "R" for e in (exL, exR))
                    assert modes == target
            moding[s3][f"({left},{right})"] = target

    # Scalar at N=3, r=1, k3=0, w3=-1. Q variables here use sqrt(2)*q.
    twist = Fraction(1, 3)
    pHL, pHR = twist, -twist
    qL_scaled, qR_scaled = -1 + twist, 1 - twist
    qu = ((pHL-qL_scaled)/3, (-pHR+qR_scaled)/3)
    hu = tuple(3*x*x/2 for x in qu)
    hv = ((2*pHL + qL_scaled)**2/12, (2*pHR + qR_scaled)**2/12)
    E0 = twist*(1-twist)/2
    assert qu == (Fraction(1, 3),)*2 and hu == (Fraction(1, 6),)*2 and hv == (0, 0)
    assert E0 == Fraction(1, 9)
    assert hu[0]+hv[0]+E0 == twist/2 + qL_scaled**2/4 == Fraction(5, 18)
    state = {"Q_u": list(map(str, qu)), "h_u": list(map(str, hu)),
             "h_v": list(map(str, hv)), "h_boson_twist_per_side": str(E0)}
    print(f"  Moding (left, right): {moding}")
    print(f"  N=3, r=1, w3=-1: {state}")
    return {"zn_inv": zn_inv, "moding": moding, "N3_r1_wminus1": state}


def phase_group(n, ds, j, m):
    """Elements (k1,k2,k3,shift) acting on the N-fold dual-angle cover."""
    return {k + (m*k[j] % n,)
            for k in product(*(range(d) for d in ds))
            if sum(Fraction(ki, d) for ki, d in zip(k, ds)).denominator == 1}


def check_gso_involution():
    print("\n=== [3] Phase groups and candidate chiral GSO grading ===")
    count = 0
    group_info = {}
    # N, label, degrees, twisted index, generators of G1 and the other factor.
    models = [
        (2, "G2", (4, 4, 2), 2, (1, 3, 0), (0, 2, 1)),
        (3, "G3", (3, 3, 3), 2, (1, 2, 0), (1, 1, 1)),
        (4, "G4", (4, 4, 2), 1, (2, 0, 1), (1, 1, 1)),
        (6, "G5", (6, 3, 2), 0, (0, 0, 0), (1, 1, 1)),
    ]
    for n, label, ds, j, h1, h2 in models:
        for sg in (0, 1):
            s3 = (1+n*sg) % 2
            eta = 1 if sg else -1
            m = eta % n
            name = f"{label}_sg{sg}"
            assert ds[j] == n and sum(Fraction(1, d) for d in ds) == 1
            assert (n*sg - s3) % 2 == 1
            H = phase_group(n, ds, j, m)
            G1 = [h for h in H if h[3] == 0]
            g1, g2 = h1 + (0,), h2 + (m,)
            generated = {tuple((i*b + j2*c) % d for b, c, d in zip(g1, g2, ds + (n,)))
                         for i in range(len(G1)) for j2 in range(n)}
            assert generated == H and len(H) == n*len(G1)
            # Keep n*sg in the numerators: d1=d2=4 need not divide n for G2.
            sq = tuple((n*sg - s3) % d for d in ds) + ((-eta*s3) % n,)
            assert sq in H
            # Phases measured in units of pi. Check the leading y_Phi first.
            assert Fraction(eta*s3 + m*(n*sg - s3), n) % 2 == 1
            for r, w3 in product(range(n), range(-3, 4)):
                power = eta * (n*w3 + r)
                assert all((r*h[j] - power*h[3]) % n == 0 for h in H)
                exponent = Fraction(power*eta*s3 + r*(n*sg - s3), n)
                assert exponent == s3*w3 + sg*r
                count += 1
            group_info[name] = {"|H|": len(H), "|G1|": len(G1), "FL_squared": sq}
            print(f"  {name}: {group_info[name]}")
    assert count == 210
    print(f"  Checked {count} minimal-monomial chiral phases.")
    return {"cases_verified": count, "orbifold_groups": group_info}


def newton_system(f, x0, tol=1e-14, max_iter=80):
    x = np.array(x0, dtype=np.complex128)
    n = len(x)
    eps = 1e-7
    for _ in range(max_iter):
        fx = np.array(f(x), dtype=np.complex128)
        if np.max(np.abs(fx)) < tol:
            return x
        J = np.zeros((n, n), dtype=np.complex128)
        for j in range(n):
            dx = np.zeros(n, dtype=np.complex128)
            h = eps * max(1.0, abs(x[j]))
            dx[j] = h
            J[:, j] = (np.array(f(x + dx), dtype=np.complex128) - np.array(f(x - dx), dtype=np.complex128)) / (2 * h)
        step = np.linalg.solve(J, -fx)
        x = x + step
    fx = np.array(f(x), dtype=np.complex128)
    assert np.max(np.abs(fx)) < 1e-11, f"Newton failed to converge: {fx}"
    return x


def solve_glsm_b2(Q1, Q2, t1, kP, s0):
    # W_eff^GLSM = -sum_i (Q_i . s)[ln(Q_i . s) - 1] - t_1 s_1 + kP s_2
    # dW/ds_1 = 0 => prod_i (Q_i . s)^{Q_{1,i}} = e^{-t_1}
    # dW/ds_2 = 0 => prod_i (Q_i . s)^{Q_{2,i}} = e^{+kP}
    e1_rhs = np.exp(-t1)
    e2_rhs = np.exp(kP)

    def f(s):
        s1, s2 = s
        z = [q1 * s1 + q2 * s2 for q1, q2 in zip(Q1, Q2)]
        p1 = 1 + 0j
        p2 = 1 + 0j
        for q1, q2, zi in zip(Q1, Q2, z):
            if q1 != 0:
                p1 *= zi ** q1
            if q2 != 0:
                p2 *= zi ** q2
        return [p1 / e1_rhs - 1.0, p2 / e2_rhs - 1.0]

    s = newton_system(f, s0)
    z = [q1 * s[0] + q2 * s[1] for q1, q2 in zip(Q1, Q2)]
    # Verify exact logarithmic W_eff^GLSM formula matches Euler value -m_sum * s_2
    r1 = sum(q1 * np.log(zi) for q1, zi in zip(Q1, z)) + t1
    r2 = sum(q2 * np.log(zi) for q2, zi in zip(Q2, z)) - kP
    n1 = round(r1.imag / (2 * math.pi))
    n2 = round(r2.imag / (2 * math.pi))
    Wg_direct = (-sum(zi * (np.log(zi) - 1) for zi in z)
                 - (t1 - 2j * math.pi * n1) * s[0] + (kP + 2j * math.pi * n2) * s[1])
    msum = -sum(Q2)
    Wg_euler = -msum * s[1]
    assert abs(Wg_direct - Wg_euler) < 1e-11 * (1 + abs(Wg_euler))
    return s, Wg_direct


def solve_glsm_b1(Q1, Q2, kP, s2_0):
    # On B1, s_1 -> 0; solve eq2 directly for s_2
    e2_rhs = np.exp(kP)

    def f(x):
        s2 = x[0]
        p2 = 1 + 0j
        for q2 in Q2:
            if q2 != 0:
                p2 *= (q2 * s2) ** q2
        return [p2 / e2_rhs - 1.0]

    s2 = newton_system(f, [s2_0])[0]
    msum = -sum(Q2)
    z = [q2 * s2 for q2 in Q2 if q2 != 0]
    r2 = sum(q2 * np.log(q2 * s2) for q2 in Q2 if q2 != 0) - kP
    n2 = round(r2.imag / (2 * math.pi))
    Wg_direct = -sum(zi * (np.log(zi) - 1) for zi in z) + (kP + 2j * math.pi * n2) * s2
    Wg_euler = -msum * s2
    assert abs(Wg_direct - Wg_euler) < 1e-11 * (1 + abs(Wg_euler))
    return s2, Wg_direct


def mirror_from_charges(Q1, Q2, a, mu):
    """Build W and its three derivatives in section 4.1 from the charge rows."""
    degree, n = -Q1[3], -Q2[4]
    assert Q1[4] == Q2[3] == 0 and sum(Q1) == 0
    assert all(degree % weight == 0 for weight in Q1[:3])
    ds = tuple(degree // weight for weight in Q1[:3])
    j, = [i for i, charge in enumerate(Q2[:3]) if charge != 0]
    m = Q2[j]
    assert ds[j] == n and m in (1, n-1)

    def potential(u):
        x, y, z = u
        return x**ds[0] + y**ds[1] + z**ds[2] + a*x*y*z + mu*u[j]**m

    def gradient(u):
        x, y, z = u
        g = [ds[0]*x**(ds[0]-1) + a*y*z,
             ds[1]*y**(ds[1]-1) + a*x*z,
             ds[2]*z**(ds[2]-1) + a*x*y]
        g[j] += m*mu*u[j]**(m-1)
        return g

    return potential, gradient


def check_glsm_mirror_all():
    print("\n=== [4] Numerical saddle-value comparisons on B1 (reduced) and B2 ===")
    results, comparisons = {}, {}

    def verify_pair(label, Wg, Wm, msum, grads, B=1):
        assert max(abs(g) for g in grads) < 1e-11, (label, grads)
        n = -Q2[-1]
        m = n-msum
        assert msum == -sum(Q2) and sum(Q1) == 0
        ratio = Wg/Wm
        # Independent logarithmic and mirror roots may be on different sheets.
        errors = [abs(Wg/(Wm*cmath.exp(2j*math.pi*j/msum)) - 1) for j in range(msum)]
        shift = min(range(msum), key=errors.__getitem__)
        matched = errors[shift]
        powered = abs(ratio**msum - 1)
        # Separately check the closed expression from section 4.2.
        prediction = (msum/n)**msum * (-m/(n*B))**m * np.exp(-kP)
        formula = abs(Wm**msum/prediction - 1)
        assert max(matched, powered, formula) < 1e-12, (label, ratio, formula)
        comparisons[label] = {
            "root_index": shift, "root_order": msum,
            "matched_ratio_error": float(matched),
            "ratio_power_error": float(powered),
            "mirror_power_formula_relative_error": float(formula),
        }
        print(f"  {label:16s}: msum={msum}, raw_Wg/Wm={ratio.real:+.6f}{ratio.imag:+.6f}j, "
              f"matched_|Wg/Wm-1|={matched:.2e}, |(Wg/Wm)^msum-1|={powered:.2e}")
        return float(max(matched, powered))

    # G2 (N=2): Q1=(1,1,2,-4,0), Q2=(0,0,1,0,-2), d=4 so a = exp(t1/4), mu = exp(-kP/2)
    Q1, Q2, msum = (1, 1, 2, -4, 0), (0, 0, 1, 0, -2), 1
    t1, kP = 1.5 + 0.2j, -np.log(100.0) + 0.1j
    a, mu = np.exp(t1 / 4), np.exp(-kP / 2)
    Wmir, gmir = mirror_from_charges(Q1, Q2, a, mu)
    _, Wg = solve_glsm_b1(Q1, Q2, kP, 0.002 + 0j)
    u = newton_system(gmir, [0, 0, -mu/2 + 0.1])
    e = [verify_pair("G2 B1", Wg, Wmir(u), msum, gmir(u))]
    for eps, im in [(+1, 1), (-1, 1j)]:
        r0 = 16 * eps / a**2 - 2
        s1_0 = (2 + r0) / (4 * r0**2) * np.exp(-kP)
        _, Wg = solve_glsm_b2(Q1, Q2, t1, kP, (s1_0 * (1 + 0.05j), r0 * s1_0 * (1 - 0.05j)))
        u1_0 = np.sqrt(-a * im * mu / (a**2 * eps - 8)) * (1 + 0.05j)
        u = newton_system(gmir, [u1_0, im * u1_0 * (1 - 0.04j), -4 / (a * im) * u1_0**2])
        e.append(verify_pair(f"G2 B2 eps={eps:+d}", Wg, Wmir(u), msum, gmir(u), B=1-eps*a**2/8))
    results["G2"] = max(e)

    # G3 sg=1 (N=3, s3=0): Q1=(1,1,1,-3,0), Q2=(0,0,1,0,-3), d=3, a=exp(t1/3), mu=exp(-kP/3)
    Q1, Q2, msum = (1, 1, 1, -3, 0), (0, 0, 1, 0, -3), 2
    t1, kP = 1.2 + 0.3j, -np.log(100.0) + 0.15j
    a, mu = np.exp(t1 / 3), np.exp(-kP / 3)
    Wmir, gmir = mirror_from_charges(Q1, Q2, a, mu)
    _, Wg = solve_glsm_b1(Q1, Q2, kP, 1.8j)
    u = newton_system(gmir, [0, 0, (-mu/3)**0.5 * (1 + 0.05j)])
    e = [verify_pair("G3 sg1 B1", Wg, Wmir(u), msum, gmir(u))]
    r0 = -(1 + 27 * np.exp(-t1))
    s2_0 = (np.exp(-t1 - kP) / r0)**0.5
    _, Wg = solve_glsm_b2(Q1, Q2, t1, kP, ((s2_0 / r0) * (1 + 0.05j), s2_0 * (1 - 0.04j)))
    u1_0 = (-a**2 * mu / (27 + a**3))**0.5
    u = newton_system(gmir, [u1_0 * (1 + 0.04j), u1_0 * (1 - 0.03j), -3 / a * u1_0])
    e.append(verify_pair("G3 sg1 B2", Wg, Wmir(u), msum, gmir(u), B=1+a**3/27))
    results["G3_sg1"] = max(e)

    # G3 sg=0 (N=3, s3=1): Q1=(1,1,1,-3,0), Q2=(0,0,2,0,-3), msum=1
    Q1, Q2, msum = (1, 1, 1, -3, 0), (0, 0, 2, 0, -3), 1
    t1, kP = 1.2 + 0.3j, -np.log(1000.0) + 0.1j
    a, mu = np.exp(t1 / 3), np.exp(-kP / 3)
    Wmir, gmir = mirror_from_charges(Q1, Q2, a, mu)
    _, Wg = solve_glsm_b1(Q1, Q2, kP, -150.0)
    u = newton_system(gmir, [0, 0, -2*mu/3 + 0.1])
    e = [verify_pair("G3 sg0 B1", Wg, Wmir(u), msum, gmir(u))]
    r0 = -0.5 * (1 + 27 * np.exp(-t1))
    s2_0 = -((27 * np.exp(-t1))**2 / (27 * r0**2)) * np.exp(-kP)
    _, Wg = solve_glsm_b2(Q1, Q2, t1, kP, ((s2_0 / r0) * (1 + 0.05j), s2_0 * (1 - 0.04j)))
    u1_0 = 6 * a * mu / (27 + a**3)
    u = newton_system(gmir, [u1_0 * (1 + 0.04j), u1_0 * (1 - 0.03j), -3 / a * u1_0])
    e.append(verify_pair("G3 sg0 B2", Wg, Wmir(u), msum, gmir(u), B=1+a**3/27))
    results["G3_sg0"] = max(e)

    # G4 sg=1 (N=4, s3=1): Q1=(1,1,2,-4,0), Q2=(0,1,0,0,-4), d=4, a=exp(t1/4), mu=exp(-kP/4)
    Q1, Q2, msum = (1, 1, 2, -4, 0), (0, 1, 0, 0, -4), 3
    t1, kP = 1.5 + 0.2j, -np.log(1000.0) + 0.2j
    a, mu = np.exp(t1 / 4), np.exp(-kP / 4)
    Wmir, gmir = mirror_from_charges(Q1, Q2, a, mu)
    _, Wg = solve_glsm_b1(Q1, Q2, kP, 1.5 + 0.1j)
    u = newton_system(gmir, [0, (-mu/4)**(1/3) * (1 + 0.05j), 0])
    e = [verify_pair("G4 sg1 B1", Wg, Wmir(u), msum, gmir(u))]
    r0 = 64 * np.exp(-t1) - 1
    s2_0 = (64 * np.exp(-t1 - kP) / (256 * r0))**(1/3)
    _, Wg = solve_glsm_b2(Q1, Q2, t1, kP, ((s2_0 / r0) * (1 + 0.05j), s2_0 * (1 - 0.04j)))
    u2_0 = (-16 * mu / (64 - a**4))**(1/3)
    u1_0 = a / (2 * math.sqrt(2)) * u2_0
    u = newton_system(gmir, [u1_0 * (1 + 0.04j), u2_0 * (1 - 0.03j), -a / 2 * u1_0 * u2_0])
    e.append(verify_pair("G4 sg1 B2", Wg, Wmir(u), msum, gmir(u), B=1-a**4/64))
    results["G4_sg1"] = max(e)

    # G4 sg=0 (N=4, s3=1): Q1=(1,1,2,-4,0), Q2=(0,3,0,0,-4), msum=1
    Q1, Q2, msum = (1, 1, 2, -4, 0), (0, 3, 0, 0, -4), 1
    Wmir, gmir = mirror_from_charges(Q1, Q2, a, mu)
    _, Wg = solve_glsm_b1(Q1, Q2, kP, 100.0)
    u = newton_system(gmir, [0, -3*mu/4 + 0.1, 0])
    e = [verify_pair("G4 sg0 B1", Wg, Wmir(u), msum, gmir(u))]
    r0 = (64 * np.exp(-t1) - 1) / 3
    s2_0 = ((64 * np.exp(-t1) / r0)**3 / 256) * np.exp(-kP)
    _, Wg = solve_glsm_b2(Q1, Q2, t1, kP, ((s2_0 / r0) * (1 + 0.05j), s2_0 * (1 - 0.04j)))
    u2_0 = -48 * mu / (64 - a**4)
    u1_0 = a / (2 * math.sqrt(2)) * u2_0
    u = newton_system(gmir, [u1_0 * (1 + 0.04j), u2_0 * (1 - 0.03j), -a / 2 * u1_0 * u2_0])
    e.append(verify_pair("G4 sg0 B2", Wg, Wmir(u), msum, gmir(u), B=1-a**4/64))
    results["G4_sg0"] = max(e)

    # G5 sg=1 (N=6, s3=1): Q1=(1,2,3,-6,0), Q2=(1,0,0,0,-6), d=6, a=exp(t1/6), mu=exp(-kP/6)
    Q1, Q2, msum = (1, 2, 3, -6, 0), (1, 0, 0, 0, -6), 5
    t1, kP = 1.8 + 0.4j, -np.log(10000.0) + 0.2j
    a, mu = np.exp(t1 / 6), np.exp(-kP / 6)
    Wmir, gmir = mirror_from_charges(Q1, Q2, a, mu)
    _, Wg = solve_glsm_b1(Q1, Q2, kP, 0.7 + 0.1j)
    u = newton_system(gmir, [(-mu/6)**(1/5) * (1 + 0.05j), 0, 0])
    e = [verify_pair("G5 sg1 B1", Wg, Wmir(u), msum, gmir(u))]
    r0 = 432 * np.exp(-t1) - 1
    s2_0 = (432 * np.exp(-t1 - kP) / (6**6 * r0))**(1/5)
    _, Wg = solve_glsm_b2(Q1, Q2, t1, kP, ((s2_0 / r0) * (1 + 0.05j), s2_0 * (1 - 0.04j)))
    u1_0 = (-72 * mu / (432 - a**6))**(1/5)
    u2_0 = a**2 / 6 * u1_0**2
    u = newton_system(gmir, [u1_0 * (1 + 0.04j), u2_0 * (1 - 0.03j), -a**3 / 12 * u1_0**3])
    e.append(verify_pair("G5 sg1 B2", Wg, Wmir(u), msum, gmir(u), B=1-a**6/432))
    results["G5_sg1"] = max(e)

    # G5 sg=0 (N=6, s3=1): Q1=(1,2,3,-6,0), Q2=(5,0,0,0,-6), msum=1
    Q1, Q2, msum = (1, 2, 3, -6, 0), (5, 0, 0, 0, -6), 1
    Wmir, gmir = mirror_from_charges(Q1, Q2, a, mu)
    _, Wg = solve_glsm_b1(Q1, Q2, kP, 600.0)
    u = newton_system(gmir, [-5*mu/6 + 0.1, 0, 0])
    e = [verify_pair("G5 sg0 B1", Wg, Wmir(u), msum, gmir(u))]
    r0 = (432 * np.exp(-t1) - 1) / 5
    s2_0 = ((432 * np.exp(-t1) / r0)**5 / 6**6) * np.exp(-kP)
    _, Wg = solve_glsm_b2(Q1, Q2, t1, kP, ((s2_0 / r0) * (1 + 0.05j), s2_0 * (1 - 0.04j)))
    u1_0 = -360 * mu / (432 - a**6)
    u2_0 = a**2 / 6 * u1_0**2
    u = newton_system(gmir, [u1_0 * (1 + 0.04j), u2_0 * (1 - 0.03j), -a**3 / 12 * u1_0**3])
    e.append(verify_pair("G5 sg0 B2", Wg, Wmir(u), msum, gmir(u), B=1-a**6/432))
    results["G5_sg0"] = max(e)
    assert len(comparisons) == 15
    return results, comparisons


def check_linear_models():
    """Exact checks of the generic linear examples and the special a=0 limit."""
    records = {}
    for n, ds, j in ((2, (4, 4, 2), 2), (3, (3, 3, 3), 2),
                     (4, (4, 4, 2), 1), (6, (6, 3, 2), 0)):
        u = fb.U
        t = u[j]
        # At a=mu=1, count distinct nondegenerate points directly.
        fermat = sum(x**d for x, d in zip(u, ds))
        W = fermat + math.prod(u) + t
        grad = fb.gradients(W)
        size = fb.length(fb.basis(grad))
        assert size == math.prod(d-1 for d in ds)
        assert fb.basis(grad + [sp.hessian(W, u).det()]).contains(sp.Integer(1))
        # The a=0 polynomial splits into powers and a deformed single variable.
        assert all(sp.diff(fermat + t, x, t) == 0 for x in u if x != t)
        powers = [d for i, d in enumerate(ds) if i != j]
        c = 3*sum(1-Fraction(2, d) for d in powers)
        if n == 2:
            translated = (fermat + fb.mu*t).subs(t, t-fb.mu/2)
            assert sp.expand(translated - fermat + fb.mu**2/4) == 0
            assert fb.basis(fb.gradients(fermat)).contains(t)
        records[f"N{n}"] = {"simple_points_at_a_mu_1": size,
                            "a_zero_untouched_powers": powers, "a_zero_untouched_c": str(c)}
    return records


def check_cubic_identities():
    """Check the Fourier change of variables modulo omega**2+omega+1."""
    u, v, t = fb.U
    omega, a2, mu2 = sp.symbols("omega a2 mu2")
    x, y, z = t+u+v, t+omega*u+omega**2*v, t+omega**2*u+omega*v
    lhs = x**3 + y**3 + z**3 + a2*x*y*z + mu2*(x+y+z)
    rhs = (3+a2)*(u**3+v**3+t**3) + (18-3*a2)*u*v*t + 3*mu2*t
    for identity in (lhs-rhs, (x+y+z)**2-9*t**2, x**2+y**2+z**2-x*y-y*z-z*x-9*u*v):
        assert sp.rem(sp.expand(identity), omega**2+omega+1, omega) == 0
    return True


def check_mirror_map_convergence():
    print("\n=== [5] Mirror-map j(rho) convergence and Z_3 DFT ===")
    rho_test = 0.25 + 0.55j
    q = np.exp(2j * np.pi * rho_test)

    def j_exact(rho, M):
        qq = np.exp(2j * np.pi * rho)
        e4 = 1 + 240 * sum(n ** 3 * qq ** n / (1 - qq ** n) for n in range(1, M + 1))
        e6 = 1 - 504 * sum(n ** 5 * qq ** n / (1 - qq ** n) for n in range(1, M + 1))
        eta24 = qq * np.prod([(1 - qq ** n) ** 24 for n in range(1, M + 1)])
        return e4 ** 3 / eta24, e4, e6

    j_ref, _, _ = j_exact(rho_test, 50)
    table = []
    for M in [1, 2, 3, 6, 10, 15, 25]:
        je, e4, e6 = j_exact(rho_test, M)
        a_sum = c_sum = 0j
        for m in range(-M, M + 1):
            for n in range(-M, M + 1):
                a_sum += q ** (m * m + m * n + n * n)
                c_sum += q ** ((m + 1 / 3) ** 2 + (m + 1 / 3) * (n + 1 / 3) + (n + 1 / 3) ** 2)
        a2_3 = -3 * a_sum / c_sum
        j3 = -(a2_3 * (a2_3 ** 3 - 216) / (a2_3 ** 3 + 27)) ** 3
        qh = np.exp(1j * np.pi * rho_test)
        t3 = 1 + 2 * sum(qh ** (n * n) for n in range(1, M + 1))
        t4 = 1 + 2 * sum(((-1) ** n) * qh ** (n * n) for n in range(1, M + 1))
        t2 = 2 * sum(qh ** ((n + 0.5) ** 2) for n in range(M))
        mu4 = 2 * (t3 ** 4 + t4 ** 4) / t2 ** 4
        j4 = 16 * (mu4 ** 2 + 12) ** 3 / (mu4 ** 2 - 4) ** 2
        u6 = 2 * (e4 ** 1.5) / (e4 ** 1.5 + e6)
        a2_6_pow = 432 * u6
        j6 = a2_6_pow ** 2 / (a2_6_pow - 432)
        row = {
            "M": M,
            "err_Z3": float(abs(j3 - j_ref)),
            "err_Z4": float(abs(j4 - j_ref)),
            "err_Z6": float(abs(j6 - j_ref)),
            "rel_Z3": float(abs(j3 - j_ref) / abs(j_ref)),
            "rel_Z4": float(abs(j4 - j_ref) / abs(j_ref)),
            "rel_Z6": float(abs(j6 - j_ref) / abs(j_ref)),
        }
        table.append(row)
        print(f"  M={M:2d}: |j_Z3-j|={row['err_Z3']:.2e} (rel {row['rel_Z3']:.2e}), "
              f"|j_Z4-j|={row['err_Z4']:.2e} (rel {row['rel_Z4']:.2e}), "
              f"|j_Z6-j|={row['err_Z6']:.2e} (rel {row['rel_Z6']:.2e})")
    assert table[-1]["rel_Z3"] < 1e-13 and table[-1]["rel_Z4"] < 1e-13 and table[-1]["rel_Z6"] < 1e-13

    # Exact Z_3 DFT identity & a_1 at a_2 = 6 omega^m
    rng = np.random.default_rng(0)
    for a2 in [0.0, 6.0, -3.75, 2.4 + 1.1j]:
        a1 = (18 - 3 * a2) / (3 + a2)
        mu2 = 1.3 - 0.4j
        mu1 = 3 * mu2 / (3 + a2)
        w = np.exp(2j * np.pi / 3)
        for _ in range(5):
            u1, u2, u3 = rng.normal(size=3) + 1j * rng.normal(size=3)
            x = u3 + u1 + u2
            y = u3 + w * u1 + w ** 2 * u2
            z = u3 + w ** 2 * u1 + w * u2
            W2 = x ** 3 + y ** 3 + z ** 3 + a2 * x * y * z + mu2 * (x + y + z)
            W1 = (3 + a2) * (u1 ** 3 + u2 ** 3 + u3 ** 3 + a1 * u1 * u2 * u3 + mu1 * u3)
            assert abs(W2 - W1) < 1e-11 * (1 + abs(W2))
    w = cmath.exp(2j * math.pi / 3)
    a1_vals = [(18 - 3 * (6 * w ** m)) / (3 + 6 * w ** m) for m in range(3)]
    assert abs(a1_vals[0]) < 1e-12
    assert abs(a1_vals[1] - 6 * w ** 2) < 1e-12
    assert abs(a1_vals[2] - 6 * w) < 1e-12
    print("  Verified Z_3 DFT (<1e-11) and a_1(a_2=6*omega^m) = [0, 6*omega^2, 6*omega] (only m=0 gives a_1=0).")
    return table, {"rho": [float(rho_test.real), float(rho_test.imag)], "M_reference": 50,
                   "abs_j_reference": float(abs(j_ref)), "DFT_symbolic": check_cubic_identities()}


def winding_bound(n, r, winding, scalar):
    """At h=1/2, solve for k=R**2/alpha' on the NS-NS ground state."""
    h0 = Fraction(r if scalar else n-r, 2*n)
    w_eff = winding + Fraction(r, n)
    return 4*(Fraction(1, 2)-h0) / w_eff**2


def staircase_ops(n, ds, j, r):
    """Enumerate polynomial representatives before reduction by dW_0."""
    ir_powers = list(ds)
    ir_powers[j] = r
    H = phase_group(n, ds, j, n-1)
    # The weight-one cutoff bounds exponent i by ir_powers[i].
    ops = []
    for e in product(*(range(power+1) for power in ir_powers)):
        ir_weight = sum(Fraction(i, p) for i, p in zip(e, ir_powers))
        if not 0 < ir_weight <= 1:
            continue
        uv_weight = sum(Fraction(i, d) for i, d in zip(e, ds))
        # The dressing mu**(n-r) has UV weight (n-r)/n in the parity rule.
        if (uv_weight + Fraction(n-r, n)) % 2 != 1:
            continue
        if not all((sum(Fraction(i*k, d) for i, k, d in zip(e, g, ds))
                    - Fraction((n-r)*g[3], n)).denominator == 1 for g in H):
            continue
        ops.append((e, ir_weight))
    return ops


def check_table2_staircase_and_classII():
    print("\n=== [6] Winding thresholds, conditional staircase and Class II ===")
    # (N, s_g) -> squared leading twisted-sector radius in Table 2.
    tab2 = {(2, 0): 4, (2, 1): 4, (3, 0): 6, (3, 1): 12,
            (4, 0): 8, (4, 1): 24, (6, 0): 12, (6, 1): 60}
    bounds = {}
    for (n, sg), expected in tab2.items():
        s3 = (1+n*sg) % 2
        m = 1 if sg == 1 else n-1
        msum = n-m
        # For each parity, the nearest effective winding lies in this range.
        thresholds = [winding_bound(n, r, w, (w*s3+r*sg) % 2 == 1)
                      for r in range(1, n) for w in range(-2, 2)]
        k = max(thresholds)
        assert k == expected == 2*n*msum
        assert winding_bound(n, m, 0 if sg else -1, True) == k
        assert Fraction(m, 2*n) + k/(4*n*n) == Fraction(1, 2)
        bounds[f"N{n}_sg{sg}"] = int(k)
    assert winding_bound(3, 0, 1, True) == 2
    print(f"  Class I leading twisted k_crit: {bounds}")

    class_ii = {}
    for n in (2, 4):
        for d in (-1, 1):
            sc_w = -1 if d == 1 else 0
            vv_w = 0 if d == 1 else -1
            sc = winding_bound(n, 1, sc_w, True)
            vv = winding_bound(n, 1, vv_w, False)
            assert d*(-1)**sc_w == -1 and d*(-1)**vv_w == 1
            assert max(sc, vv) == (4 if n == 2 else 8 if d == 1 else 24)
            class_ii[f"N{n}_r1_grade{d:+d}"] = {
                "scalar_w": sc_w, "vector_w": vv_w,
                "scalar_k_crit": str(sc), "vector_k_crit": str(vv),
            }
    assert winding_bound(4, 2, -1, True) == winding_bound(4, 2, 0, False) == 4
    class_ii["N4_r2_k_crit"] = 4
    print(f"  Class II k_crit: {class_ii}")

    extra, staircase = {}, {}
    for label, n, ds, j in (("G3_sg0", 3, (3, 3, 3), 2),
                            ("G4_sg0", 4, (4, 4, 2), 1),
                            ("G5_sg0", 6, (6, 3, 2), 0)):
        extra[label], staircase[label] = {}, {}
        for r in range(n-1, 0, -1):
            k_max = winding_bound(n, r, -1, True)
            k_min = winding_bound(n, r-1, -1, True) if r > 1 else 0
            assert k_max == Fraction(2*n, n-r)
            if r == n-1:
                assert (k_min, k_max) == (n, 2*n)
            assert all(n*(1-Fraction(s, r)) < 0 for s in range(r+1, n))
            powers = list(ds)
            powers[j] = r
            c_hat = sum(1-Fraction(2, p) for p in powers) if r > 1 else 0
            if r == n-1:
                assert c_hat == 1-Fraction(2, n*(n-1))
            ops = staircase_ops(n, ds, j, r)
            assert any(e[j] == r and sum(e) == r for e, _ in ops)
            extra[label][str(r)] = [
                f"u1^{x}u2^{y}u3^{z}({float(weight):.3f})" for (x, y, z), weight in ops]
            staircase[label][str(r)] = {
                "open_k_window": [str(k_min), str(k_max)], "c_hat": str(c_hat),
                "weights_in_enumeration_order": [str(weight) for _, weight in ops],
            }
        print(f"  {label} allowed representatives of weight <= 1: {extra[label]}")
    return extra, {"leading_k_crit": bounds, "class_II": class_ii, "staircase": staircase}


def check_bkt_rk_sanity():
    print("\n=== [7] BKT / anisotropic O(3) GN RG equations at R=sqrt(2 alpha') (beta=1) ===")
    def rhs(x, lam):
        return 2 * math.pi * lam ** 2, 2 * math.pi * x * lam

    def rk4_step(x, lam, dt):
        k1 = rhs(x, lam)
        k2 = rhs(x + 0.5 * dt * k1[0], lam + 0.5 * dt * k1[1])
        k3 = rhs(x + 0.5 * dt * k2[0], lam + 0.5 * dt * k2[1])
        k4 = rhs(x + dt * k3[0], lam + dt * k3[1])
        return (x + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]),
                lam + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]))

    samples = []
    t = 2.0
    for l0 in (0.05, -0.05):
        x_exact = l0*math.tan(2*math.pi*l0*t)
        l_exact = l0/math.cos(2*math.pi*l0*t)
        for n_steps in (100, 200, 400, 800):
            x, lam = 0.0, l0
            dt = t/n_steps
            for _ in range(n_steps):
                x, lam = rk4_step(x, lam, dt)
            invariant_error = abs((x**2-lam**2)+l0**2)
            solution_error = max(abs(x-x_exact), abs(lam-l_exact))
            assert x > 0 and lam/l0 > 1
            assert invariant_error < 1e-10 and solution_error < 1e-10
            samples.append({"lambda0": l0, "t": t, "n_steps": n_steps,
                            "x": x, "lambda": lam, "invariant_error": invariant_error,
                            "max_solution_error": solution_error})
            print(f"  steps={n_steps:3d}, x(2)={x:.8f}, lam(2)={lam:.8f}, "
                  f"|I-I0|={invariant_error:.2e}, max error={solution_error:.2e}")
    return samples


def main():
    r1 = check_a2_equivalence()
    r2 = check_enhanced_currents()
    r3 = check_gso_involution()
    r4, comparisons = check_glsm_mirror_all()
    linear = check_linear_models()
    r5, reference = check_mirror_map_convergence()
    r6, thresholds = check_table2_staircase_and_classII()
    r7 = check_bkt_rk_sanity()
    print("\n=== [8] Exact Family B critical-point and field-translation checks ===")
    rb = fb.verify()
    for n in (3, 4, 6):
        for value, pair in rb[f"N{n}"]["by_a"].items():
            counts = [(pair[path]["origin_multiplicity"], pair[path]["simple_points_away_from_origin"])
                      for path in ("tuned", "alternative")]
            print(f"  N={n}, a={value}: (origin length, other simple points) "
                  f"tuned={counts[0]}, alternative={counts[1]}")
    out = {
        "a2_qexp_checks": r1,
        "enhanced_currents_and_moding": r2,
        "gso_involution": r3,
        "glsm_mirror_exact_complex_errors": r4,
        "glsm_mirror_comparisons": comparisons,
        "linear_mirrors": linear,
        "mirror_map_j_convergence": r5,
        "mirror_map_reference": reference,
        "one_loop_RK4": r7,
        "family_b_extra_ops": r6,
        "thresholds_and_staircase": thresholds,
        "family_b_representatives": rb,
    }
    result_path = Path(__file__).resolve().with_name("verify_results.json")
    result_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("\nALL CHECKS PASSED. Summary saved to verify_results.json")


if __name__ == "__main__":
    main()
