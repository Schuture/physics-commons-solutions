#!/usr/bin/env python3
"""Reproducibility checks for PC-007460. Run with Python 3, NumPy and SymPy.

  1. (h, hbar, QL, QR) character coefficients at three cutoffs.
  2. Circle currents, sector moding and the N=3 twisted-state example.
  3. Mirror phase groups, their generators, minimal-monomial GSO parities,
     G_1-orbifold Witten indices across all deformations (including a=0),
     and GLSM superpotential monomial uniqueness.
  4. Numerical comparisons of critical values for seven specified potentials
     (including full enumeration of all 45 non-origin saddles and their
     Hessian determinants), plus exact symbolic generic-a nondegeneracy,
     UV-discriminant drop, and a=0 degeneracy checks for all four linear
     models (including N=2). B2 uses both exponentiated GLSM equations. B1
     uses the reduced sigma_2 equation. kP denotes the fixed dual parameter
     Y_P in these routines.
  5. Mirror-map series, exact Picard-Fuchs period/j(Q) rational checks for
     all three elliptic families (N=3; N=2,4; N=6), and cubic DFT identities.
  6. Spectral thresholds, conditional central charges, allowed polynomials,
     and 1-loop modular T/S invariance of the Type II partition functions for
     all 16 Class I spin-structure pairs and Class II G2, G4 models.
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


def check_orbifold_index_and_glsm_monomials():
    """Verify G_1-orbifold Witten index invariance and GLSM monomial uniqueness."""
    print("\n=== [3b] G_1-orbifold Witten indices and GLSM superpotential monomials ===")
    u = fb.U
    orb_specs = [
        ("G2", 2, (4, 4, 2), 2, (1, 3, 0), 4),
        ("G3", 3, (3, 3, 3), 2, (1, 2, 0), 3),
        ("G4", 4, (4, 4, 2), 1, (1, 0, 1), 2),
        ("G5", 6, (6, 3, 2), 0, (0, 0, 0), 1),
    ]
    indices = {}
    for label, n, ds, j, g1_ph, ord_g1 in orb_specs:
        t = u[j]
        v, w = [x for x in u if x != t]
        for r in range(1, ord_g1):
            for idx in range(3):
                assert ((r * g1_ph[idx]) % ord_g1 == 0) == (idx == j)
        fermat = sum(x**d for x, d in zip(u, ds))
        W0 = fermat + math.prod(u)
        cases = [("W0_a1", W0), ("W0_a0", fermat), ("Wlin_a1", W0 + t), ("Wlin_a0", fermat + t)]
        if n > 2:
            cases += [("Wtun_a1", W0 + t**(n-1)),
                      ("Walt_a1", W0 + t**(n-1)/2 - v*w/(2*n))]
        rec = {}
        totals = []
        for cname, W in cases:
            G = fb.basis(fb.gradients(W))
            lead = [p.LM(order=G.order).exponents for p in G.polys]
            lim = [min(e[k] for e in lead if e[k] and e[k] == sum(e)) for k in range(3)]
            mons = [e for e in product(*(range(b) for b in lim))
                    if not any(all(i >= k for i, k in zip(e, m)) for m in lead)]
            untw = sum(1 for e in mons if sum(e[i]*g1_ph[i] for i in range(3)) % ord_g1 == 0)
            fix_deg = sp.Poly(sp.diff(sp.expand(W.subs({v: 0, w: 0})), t), t).degree()
            tw = (ord_g1 - 1) * fix_deg
            tot = untw + tw
            totals.append(tot)
            rec[cname] = {"cover": len(mons), "untwisted_G1_inv": untw,
                          "twisted": tw, "total": tot}
        assert len(set(totals)) == 1
        indices[label] = {"|G1|": ord_g1, "invariant_index": totals[0], "cases": rec}
        print(f"  {label} (|G1|={ord_g1}): G1-orbifold Witten index = {totals[0]} across all {len(cases)} cases")

    glsm_specs = [
        ("G2",     (1, 1, 2, -4, 0), (0, 0, 1, 0, -2), (0, 0, 2, 1)),
        ("G3_sg1", (1, 1, 1, -3, 0), (0, 0, 1, 0, -3), (0, 0, 3, 1)),
        ("G3_sg0", (1, 1, 1, -3, 0), (0, 0, 2, 0, -3), (0, 0, 3, 2)),
        ("G4_sg1", (1, 1, 2, -4, 0), (0, 1, 0, 0, -4), (0, 4, 0, 1)),
        ("G4_sg0", (1, 1, 2, -4, 0), (0, 3, 0, 0, -4), (0, 4, 0, 3)),
        ("G5_sg1", (1, 2, 3, -6, 0), (1, 0, 0, 0, -6), (6, 0, 0, 1)),
        ("G5_sg0", (1, 2, 3, -6, 0), (5, 0, 0, 0, -6), (6, 0, 0, 5)),
    ]
    unique_monomials = {}
    for name, Q1, Q2, expected in glsm_specs:
        d = -Q1[3]
        sols = [
            (a1, a2, a3, r)
            for a1, a2, a3 in product(range(d + 1), repeat=3)
            if a1*Q1[0] + a2*Q1[1] + a3*Q1[2] + Q1[3] == 0
            for r in range(1, d + 1)
            if a1*Q2[0] + a2*Q2[1] + a3*Q2[2] + r*Q2[4] == 0
        ]
        assert sols == [expected]
        unique_monomials[name] = list(expected)
    print("  Verified uniqueness of P_0*Phi_{-N}^m*X_tw^N across all 7 GLSM charge tables.")
    return {"G1_orbifold_indices": indices, "unique_glsm_phi_monomials": unique_monomials}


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


def check_all_saddle_branches():
    """Verify all 45 non-origin saddles (section 4.2) and their Hessian formulas."""
    print("\n=== [4a] Full enumeration of all 45 non-origin saddles and Hessian determinants ===")
    specs = [
        ("G2",     2, (1, 1, 2, -4, 0), (0, 0, 1, 0, -2), (4, 4, 2), 2, 1, 9),
        ("G3_sg1", 3, (1, 1, 1, -3, 0), (0, 0, 1, 0, -3), (3, 3, 3), 2, 1, 8),
        ("G3_sg0", 3, (1, 1, 1, -3, 0), (0, 0, 2, 0, -3), (3, 3, 3), 2, 2, 4),
        ("G4_sg1", 4, (1, 1, 2, -4, 0), (0, 1, 0, 0, -4), (4, 4, 2), 1, 1, 9),
        ("G4_sg0", 4, (1, 1, 2, -4, 0), (0, 3, 0, 0, -4), (4, 4, 2), 1, 3, 3),
        ("G5_sg1", 6, (1, 2, 3, -6, 0), (1, 0, 0, 0, -6), (6, 3, 2), 0, 1, 10),
        ("G5_sg0", 6, (1, 2, 3, -6, 0), (5, 0, 0, 0, -6), (6, 3, 2), 0, 5, 2),
    ]
    t1, YP = 1.35 + 0.27j, -3.4 + 0.19j
    summary = {}
    total_pts = 0
    for name, n, Q1, Q2, ds, j, m, expected in specs:
        d, msum = -Q1[3], n - m
        a_val, mu_val = cmath.exp(t1 / d), cmath.exp(-YP / n)
        other = [k for k in range(3) if k != j]
        p, q = ds[other[0]], ds[other[1]]
        pts = []
        t0 = (-m * mu_val / n) ** (1.0 / msum)
        for r in range(msum):
            u = [0j, 0j, 0j]
            u[j] = t0 * cmath.exp(2j * math.pi * r / msum)
            pts.append((u, 1.0, "B1"))
        if n == 2:
            for kr in range(4):
                rho = 1j ** kr
                B = 1 - (rho**2) * a_val**2 / 8
                tv = -m * mu_val / (n * B)
                vr = cmath.sqrt(-a_val * rho * tv / 4)
                for sgn in (1, -1):
                    u = [0j, 0j, 0j]
                    u[j], u[other[0]], u[other[1]] = tv, sgn * vr, rho * sgn * vr
                    pts.append((u, B, "B2"))
        elif n == 3:
            B = 1 + a_val**3 / 27
            t0 = (-m * mu_val / (n * B)) ** (1.0 / msum)
            for r in range(msum):
                tv = t0 * cmath.exp(2j * math.pi * r / msum)
                for kr in range(3):
                    rho = cmath.exp(2j * math.pi * kr / 3)
                    vv = -a_val * rho * tv / 3
                    u = [0j, 0j, 0j]
                    u[j], u[other[0]], u[other[1]] = tv, vv, rho * vv
                    pts.append((u, B, "B2"))
        elif n == 4:
            B = 1 - a_val**4 / 64
            t0 = (-m * mu_val / (n * B)) ** (1.0 / msum)
            for r in range(msum):
                tv = t0 * cmath.exp(2j * math.pi * r / msum)
                for sgn in (1, -1):
                    vv = sgn * a_val * tv / math.sqrt(8)
                    u = [0j, 0j, 0j]
                    u[j], u[other[0]], u[other[1]] = tv, vv, -a_val * tv * vv / 2
                    pts.append((u, B, "B2"))
        elif n == 6:
            B = 1 - a_val**6 / 432
            t0 = (-m * mu_val / (n * B)) ** (1.0 / msum)
            for r in range(msum):
                tv = t0 * cmath.exp(2j * math.pi * r / msum)
                vv = a_val**2 * tv**2 / 6
                u = [0j, 0j, 0j]
                u[j], u[other[0]], u[other[1]] = tv, vv, -a_val * tv * vv / 2
                pts.append((u, B, "B2"))
        unique = []
        for item in pts:
            if not any(max(abs(item[0][k] - prev[0][k]) for k in range(3)) < 1e-8 for prev in unique):
                unique.append(item)
        assert len(unique) == expected
        total_pts += len(unique)
        Wmir, gmir = mirror_from_charges(Q1, Q2, a_val, mu_val)
        max_grad = max_hess = max_coulomb = 0.0
        for u, B, br in unique:
            W_val = Wmir(u)
            max_grad = max(max_grad, max(abs(g) for g in gmir(u)) / (1 + abs(W_val)))
            H = np.array([
                [ds[0]*(ds[0]-1)*u[0]**(ds[0]-2), a_val*u[2], a_val*u[1]],
                [a_val*u[2], ds[1]*(ds[1]-1)*u[1]**(ds[1]-2), a_val*u[0]],
                [a_val*u[1], a_val*u[0], ds[2]*(ds[2]-1)*u[2]**(ds[2]-2)],
            ], dtype=np.complex128)
            if m >= 2:
                H[j, j] += m*(m-1)*mu_val*u[j]**(m-2)
            det_vw = (-a_val**2 * u[j]**2) if br == "B1" else (((p-1)*(q-1)-1) * a_val**2 * u[j]**2)
            pred_det = det_vw * (n * msum * B * u[j]**(n-2))
            max_hess = max(max_hess, abs(np.linalg.det(H) / pred_det - 1))
            if br == "B2":
                y0, yPhi = a_val * u[0] * u[1] * u[2], mu_val * u[j]**m
                ys = [u[0]**ds[0], u[1]**ds[1], u[2]**ds[2], y0, yPhi]
                s1, s2 = -y0 / d, -yPhi / n
                zs = [Q1[i]*s1 + Q2[i]*s2 for i in range(5)]
                max_coulomb = max(max_coulomb, max(abs(yi - zi) / (1 + abs(yi)) for yi, zi in zip(ys, zs)))
                assert abs((-msum * s2) / W_val - 1) < 1e-12
        assert max(max_grad, max_hess, max_coulomb) < 1e-12
        summary[name] = {
            "distinct_non_origin_points": expected,
            "max_relative_gradient": float(max_grad),
            "max_hessian_formula_error": float(max_hess),
            "max_b2_coulomb_map_error": float(max_coulomb),
        }
        print(f"  {name:6s}: {expected:2d} pts | grad={max_grad:.2e}, Hess={max_hess:.2e}, B2 z_i=y_i={max_coulomb:.2e}")
    assert total_pts == 45
    return summary


def check_linear_models():
    """Exact checks of the generic linear models over QQ(a) and the a=0 limit."""
    print("\n=== [4b] Linear mirror models: generic a!=0 nondegeneracy and a=0 limit ===")
    uv_disc_expected = {
        2: (fb.a**4 - 64, fb.a**2 - 8, 2, 5),
        3: (fb.a**3 + 27, fb.a + 3, 1, 2),
        4: (fb.a**4 - 64, fb.a**2 - 8, 2, 3),
        6: (fb.a**6 - 432, fb.a**6 - 432, 6, 5),
    }
    records = {}
    for n, ds, j in ((2, (4, 4, 2), 2), (3, (3, 3, 3), 2),
                     (4, (4, 4, 2), 1), (6, (6, 3, 2), 0)):
        u = fb.U
        t = u[j]
        others = [x for x in u if x != t]
        fermat = sum(x**d for x, d in zip(u, ds))
        W0 = fermat + fb.a*math.prod(u)
        # Weighted rescaling sets any nonzero mu to 1 via mu = sigma**(d*(N-1)/N).
        deg = math.lcm(*ds)
        scale = {x: x*fb.mu**(deg//d) for x, d in zip(u, ds)}
        W_gen = W0 + t
        assert sp.expand((W0 + fb.mu**(deg*(n-1)//n)*t).subs(scale) - fb.mu**deg*W_gen) == 0
        # Over QQ(a), grad(W) and det(Hess W) generate the unit ideal.
        grad_gen = fb.gradients(W_gen)
        Hdet_gen = sp.expand(sp.hessian(W_gen, u).det())
        assert sp.groebner(grad_gen + [Hdet_gen], *u, order="grevlex",
                           domain=sp.QQ.frac_field(fb.a)).contains(sp.Integer(1))
        # Eliminating u1,u2,u3 over QQ[u1,u2,u3,a] proves a=0 is the unique finite degeneracy locus.
        G_elim = sp.groebner(grad_gen + [Hdet_gen], *u, fb.a, order="lex", domain=sp.QQ)
        a_polys = [p.as_expr() for p in G_elim.polys if set(p.as_expr().free_symbols) <= {fb.a}]
        assert len(a_polys) == 1 and sp.Poly(a_polys[0], fb.a).monoms() == [(4,)]
        # Verify the UV discriminant locus of W0 (where B2 solutions escape to infinity).
        uv_poly_exp, disc_factor, deg_a, finite_at_disc = uv_disc_expected[n]
        eqs_proj = [sp.diff(W0, x).subs(t, 1) for x in u]
        G_uv = sp.groebner(eqs_proj, *others, fb.a, order="lex", domain=sp.QQ)
        uv_polys = [p.as_expr() for p in G_uv.polys if set(p.as_expr().free_symbols) == {fb.a}]
        assert len(uv_polys) == 1 and sp.simplify(uv_polys[0] / uv_poly_exp).is_number
        # At the UV discriminant, finite critical points drop below prod(d_j-1).
        G_disc = sp.groebner(grad_gen + [disc_factor], *u, fb.a, order="grevlex", domain=sp.QQ)
        assert G_disc.is_zero_dimensional
        lead_d = [p.LM(order=G_disc.order).exponents for p in G_disc.polys]
        lim_d = [min(e[k] for e in lead_d if e[k] and e[k] == sum(e)) for k in range(4)]
        dim_d = sum(not any(all(i >= k for i, k in zip(e, m)) for m in lead_d)
                    for e in product(*(range(b) for b in lim_d)))
        assert dim_d == deg_a * finite_at_disc
        assert sp.groebner(grad_gen + [disc_factor, Hdet_gen], *u, fb.a,
                           order="grevlex", domain=sp.QQ).contains(sp.Integer(1))
        # At a=mu=1, count distinct nondegenerate points directly.
        W = fermat + math.prod(u) + t
        grad = fb.gradients(W)
        size = fb.length(fb.basis(grad))
        assert size == math.prod(d-1 for d in ds)
        assert fb.basis(grad + [sp.hessian(W, u).det()]).contains(sp.Integer(1))
        # The a=0 polynomial splits into untouched powers and a deformed single variable.
        W_a0 = fermat + t
        assert all(sp.diff(W_a0, x, t) == 0 for x in others)
        grad_a0 = fb.gradients(W_a0)
        H_a0 = sp.hessian(W_a0, u)
        G_a0 = fb.basis(grad_a0)
        assert fb.length(G_a0) == size
        assert not fb.basis(grad_a0 + [sp.expand(H_a0.det())]).contains(sp.Integer(1))
        powers = [d for i, d in enumerate(ds) if i != j]
        per_point_mult = math.prod(p-1 for p in powers)
        assert size == (n-1) * per_point_mult
        c = 3*sum(1-Fraction(2, d) for d in powers)
        # Enumerate all H-invariant, GSO-odd monomials with 0 < UV weight <= 1 at m=1.
        H_lin = phase_group(n, ds, j, 1)
        sg_list = (0, 1) if n == 2 else (1,)
        allowed_mons = None
        for sg in sg_list:
            s3 = (1 + n*sg) % 2
            eta = 1 if sg else -1
            mons_sg = []
            for e in product(*(range(d + 1) for d in ds)):
                uv_w = sum(Fraction(ei, d) for ei, d in zip(e, ds))
                if not (0 < uv_w <= 1):
                    continue
                if not all((sum(Fraction(ei*ki, d) for ei, ki, d in zip(e, h, ds))
                            - Fraction(h[3], n)).denominator == 1 for h in H_lin):
                    continue
                gso_ph = uv_w*(n*sg - s3) + Fraction(eta*s3, n)
                if gso_ph.denominator != 1 or int(gso_ph) % 2 != 1:
                    continue
                mons_sg.append(str(math.prod(x**ei for x, ei in zip(u, e))))
            assert allowed_mons is None or allowed_mons == mons_sg
            allowed_mons = mons_sg
        expected_mons = ["u1*u2", "u3"] if n == 2 else [str(t)]
        assert sorted(allowed_mons) == expected_mons
        t_in_fermat_jac = fb.basis(fb.gradients(fermat)).contains(t)
        assert t_in_fermat_jac == (n == 2)
        rec = {
            "simple_points_at_a_mu_1": size,
            "generic_a_all_simple_over_QQ_a": True,
            "finite_degeneracy_a_elimination": str(a_polys[0]),
            "uv_discriminant": str(sp.expand(uv_poly_exp)),
            "finite_points_at_uv_discriminant": finite_at_disc,
            "allowed_H_inv_GSO_odd_monomials_uv_le_1": sorted(allowed_mons),
            "u_tw_vanishes_in_a_zero_jacobian": t_in_fermat_jac,
            "a_zero_critical_point_count": n - 1,
            "a_zero_multiplicity_per_point": per_point_mult,
            "a_zero_total_multiplicity": size,
            "a_zero_degenerate": True,
            "a_zero_untouched_powers": powers,
            "a_zero_untouched_c": str(c),
        }
        if n == 2:
            translated = (fermat + fb.mu*t).subs(t, t-fb.mu/2)
            assert sp.expand(translated - fermat + fb.mu**2/4) == 0
            # Check exact shift equivalence for all normalized N=2 representatives at a!=0.
            c_par = sp.Symbol("c")
            W2_c = W0 + fb.mu*((1 - c_par)*t - fb.a*c_par*others[0]*others[1]/2)
            shift_diff = sp.factor(sp.expand((W0 + fb.mu*t).subs(t, t - fb.mu*c_par/2) - W2_c))
            assert shift_diff == c_par*fb.mu**2*(c_par - 2)/4
            # At a=0, u1*u2 stays nonzero in Jac(W0|_{a=0}) and W0|_{a=0}+u1*u2 has 9 simple pts.
            u1u2 = others[0]*others[1]
            assert not fb.basis(fb.gradients(fermat)).contains(u1u2)
            W_a0_u1u2 = fermat + u1u2
            g_a0_u1u2 = fb.gradients(W_a0_u1u2)
            assert fb.length(fb.basis(g_a0_u1u2)) == size
            assert fb.basis(g_a0_u1u2 + [sp.expand(sp.hessian(W_a0_u1u2, u).det())]).contains(sp.Integer(1))
            pt = {others[0]: 0, others[1]: 0, t: -sp.Rational(1, 2)}
            assert all(g.subs(pt) == 0 for g in grad_a0)
            assert H_a0.subs(pt).det() == 0 and H_a0.subs(pt).rank() == 1
            # Certify (0,0,-1/2) is the unique critical point at a=0, mu=1.
            assert all(G_a0.contains((x - pt[x])**size) for x in u)
            rec["a_zero_unique_point_at_mu_1"] = [str(pt[x]) for x in u]
            rec["a_zero_hessian_rank"] = 1
            rec["N2_representative_shift_constant"] = str(shift_diff)
            rec["N2_a_zero_u1u2_simple_points"] = size
        records[f"N{n}"] = rec
        print(f"  N={n}: generic_a_elim={a_polys[0]}, uv_disc={uv_poly_exp} (finite pts drop {size}->{finite_at_disc}), "
              f"a=0: {n-1} degenerate pt(s) of mult {per_point_mult} (c={c})")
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

    # Exact rational Picard-Fuchs mirror-map check for all three elliptic families
    # (Cubic N=3, Quartic N=2,4, Sextic N=6): L = theta^2 - D*z*(theta+a1)*(theta+a2).
    z_sym, Q_sym = sp.symbols("z Q")
    order_pf = 6
    j_expected = [1, 744, 196884, 21493760, 864299970, 20245856256]
    pf_specs = [
        ("N3_cubic", 3, (1, 1, 1), 27, sp.Rational(1, 3), sp.Rational(2, 3),
         lambda zz: (1 + 216*zz)**3 / (zz * (1 - 27*zz)**3), 0),
        ("N2_N4_quartic", 4, (1, 1, 2), 64, sp.Rational(1, 4), sp.Rational(3, 4),
         lambda zz: (1 + 192*zz)**3 / (zz * (1 - 64*zz)**2), 1728),
        ("N6_sextic", 6, (1, 2, 3), 432, sp.Rational(1, 6), sp.Rational(5, 6),
         lambda zz: 1 / (zz * (1 - 432*zz)), 0),
    ]
    def h_sum(m):
        return sum(sp.Rational(1, j_i) for j_i in range(1, m + 1))

    pf_records = {}
    for label, d_deg, ws, disc_D, al1, al2, j_fn, j_at_a0 in pf_specs:
        cs = [sp.Integer(1)]
        ds_log = [sp.Integer(0)]
        for k_idx in range(1, order_pf + 1):
            cn = sp.factorial(d_deg * k_idx) // (
                sp.factorial(ws[0]*k_idx) * sp.factorial(ws[1]*k_idx) * sp.factorial(ws[2]*k_idx))
            assert k_idx**2 * cn == disc_D * (k_idx - 1 + al1) * (k_idx - 1 + al2) * cs[-1]
            cs.append(cn)
            ds_log.append(cn * (d_deg * h_sum(d_deg * k_idx) - sum(w_i * h_sum(w_i * k_idx) for w_i in ws)))
        w0_pf = sum(cs[k_idx] * z_sym**k_idx for k_idx in range(order_pf + 1))
        w1_reg = sum(ds_log[k_idx] * z_sym**k_idx for k_idx in range(1, order_pf + 1))
        def apply_pf(expr, D=disc_D, a1=al1, a2=al2):
            th1 = z_sym * sp.diff(expr, z_sym)
            th2 = z_sym * sp.diff(th1, z_sym)
            return sp.expand(th2 - D * z_sym * (th2 + (a1 + a2)*th1 + a1*a2*expr))
        assert sp.series(apply_pf(w0_pf), z_sym, 0, order_pf).removeO() == 0
        assert sp.series(apply_pf(w0_pf * sp.log(z_sym) + w1_reg), z_sym, 0, order_pf).removeO() == 0
        q_of_z = sp.series(z_sym * sp.exp(sp.series(w1_reg / w0_pf, z_sym, 0, order_pf).removeO()),
                           z_sym, 0, order_pf + 1).removeO()
        z_of_q = Q_sym
        for k_idx in range(2, order_pf + 1):
            ck = sp.Symbol(f"ck_{k_idx}")
            res = sp.series(q_of_z.subs(z_sym, z_of_q + ck * Q_sym**k_idx) - Q_sym,
                            Q_sym, 0, k_idx + 1).removeO()
            sol = sp.solve(sp.Poly(res, Q_sym).coeff_monomial(Q_sym**k_idx), ck)[0]
            z_of_q = z_of_q + sol * Q_sym**k_idx
        j_q = sp.series(j_fn(z_of_q), Q_sym, 0, order_pf - 1).removeO()
        j_coeffs = [int(sp.expand(j_q).coeff(Q_sym, p)) for p in range(-1, order_pf - 1)]
        assert j_coeffs == j_expected
        # Also verify j at a=0 (z -> oo):
        assert sp.limit(j_fn(z_sym), z_sym, sp.oo) == j_at_a0
        pf_records[label] = {
            "singularity_D": disc_D,
            "z_of_Q": str(z_of_q),
            "j_Q_coeffs_matched": j_coeffs,
            "j_at_a_zero": j_at_a0,
        }
    print("  Verified exact rational Picard-Fuchs mirror maps against j(Q) through Q^4 for all 3 elliptic families.")
    return table, {"rho": [float(rho_test.real), float(rho_test.imag)], "M_reference": 50,
                   "abs_j_reference": float(abs(j_ref)), "DFT_symbolic": check_cubic_identities(),
                   "picard_fuchs_exact": pf_records}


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
        # For Family B (sg=0, N=3,4,6), certify that NO other k3=0 or k3!=0 mode
        # (including oscillator-matched states) enters the leading window (N, 2N).
        if sg == 0 and n > 2:
            all_k0 = set()
            for r in range(n):
                for w3 in range(-4, 5):
                    if r == 0 and w3 == 0:
                        continue
                    weff = w3 + Fraction(r, n)
                    if (s3*w3 + sg*r) % 2 == 1 and Fraction(r, 2*n) < Fraction(1, 2):
                        all_k0.add(winding_bound(n, r, w3, True))
                    if r > 0 and (s3*w3 + sg*r) % 2 == 0 and Fraction(n-r, 2*n) < Fraction(1, 2):
                        all_k0.add(winding_bound(n, r, w3, False))
                    # Level matching + AM-GM gives h+hbar >= 2*h0 + 2*|k3*weff| for k3!=0.
                    for k3 in range(1, 6):
                        if (s3*w3 + sg*r) % 2 == 1:
                            assert 2*Fraction(r, 2*n) + 2*abs(k3*weff) >= 1
                        if r > 0 and (s3*w3 + sg*r) % 2 == 0:
                            assert 2*Fraction(n-r, 2*n) + 2*abs(k3*weff) >= 1
            ordered = sorted(all_k0, reverse=True)
            assert ordered[0] == 2*n and ordered[1] == n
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


def check_modular_partition_functions():
    """Verify 1-loop T and S modular invariance for Class I (all 16 pairs) and Class II."""
    print("\n=== [6b] One-loop Type II modular invariance (Class I & Class II) ===")

    def th(a, b, tau, M=22):
        ns = np.arange(-M, M + 1, dtype=np.float64) + a
        return complex(np.sum(np.exp(1j * math.pi * tau * ns**2 + 2j * math.pi * ns * b)))

    def eta_val(tau, M=50):
        q = cmath.exp(2j * math.pi * tau)
        p = 1.0 + 0j
        for n in range(1, M + 1):
            p *= 1.0 - q**n
        return cmath.exp(1j * math.pi * tau / 12.0) * p

    def chi(a, b, u, v, tau, et):
        sL = (-1.0) ** (2*a + 2*b + 4*a*b)
        return sL * cmath.exp(-2j*math.pi*b*u) * (th(a, b, tau)**3) * th(a + u, b + v, tau) / (et**4)

    def g_act(n, r, x1, x2):
        r %= n
        if n == 2:
            return (x1, x2) if r == 0 else (-x1, -x2)
        for _ in range(r):
            x1, x2 = -x2, x1
        return (x1, x2)

    def fp_sum(n, h, g, s1, s2, delta, pb):
        pts = [(Fraction(0), Fraction(0)), (Fraction(1, 2), Fraction(0)),
               (Fraction(0), Fraction(1, 2)), (Fraction(1, 2), Fraction(1, 2))]
        tot = 0
        for x1, x2 in pts:
            hx1, hx2 = g_act(n, h, x1, x2)
            gx1, gx2 = g_act(n, g, x1, x2)
            n1, n2, m1, m2 = x1 - hx1, x2 - hx2, x1 - gx1, x2 - gx2
            if n1.denominator == n2.denominator == m1.denominator == m2.denominator == 1:
                tot += ((-1)**(int(m1)*s1 + int(m2)*s2))**delta * ((-1)**(int(n1)*s1 + int(n2)*s2))**pb
        return tot

    rg5 = np.arange(-5, 6, dtype=np.float64)
    k1g, k2g, w1g, w2g = np.meshgrid(rg5, rg5, rg5, rg5, indexing="ij")
    ks_base = np.arange(-12, 13, dtype=np.float64)

    def z_t2_untw(tau, n, s1=0, s2=0, T_mod=1.2j):
        U_mod = cmath.exp(2j*math.pi/3) if n in (3, 6) else 1j
        im_T, im_U = T_mod.imag, U_mod.imag
        et = eta_val(tau)
        par = (s1 * w1g.astype(int) + s2 * w2g.astype(int)) % 2
        res = {}
        for delta in (0, 1):
            A = (k2g + 0.5*s2*delta) - U_mod * (k1g + 0.5*s1*delta)
            B = w1g + U_mod * w2g
            pL2 = np.abs(A + T_mod * B)**2 / (2.0 * im_T * im_U)
            pR2 = np.abs(A + T_mod.conjugate() * B)**2 / (2.0 * im_T * im_U)
            terms = np.exp(1j * math.pi * tau * pL2 - 1j * math.pi * tau.conjugate() * pR2)
            res[delta] = (complex(np.sum(terms[par == 0])) / abs(et)**4,
                          complex(np.sum(terms[par == 1])) / abs(et)**4)
        return res

    def z_model(tau, R, n, sg, s3, s1=0, s2=0):
        et = eta_val(tau)
        t2_00 = z_t2_untw(tau, n, s1, s2)
        total = 0.0 + 0j
        for h in range(n):
            for g in range(n):
                u, v = h / n, g / n
                if h == 0 and g == 0:
                    zb_osc = 1.0
                else:
                    d = math.gcd(math.gcd(h, g), n)
                    zb_osc = abs(et / th(0.5 + u, 0.5 + v, tau))**2
                    chi_fp = 4.0 * math.sin(math.pi * d / n)**2
                cL = {(a, b): chi(a, b, u, v, tau, et) for a in (0.0, 0.5) for b in (0.0, 0.5)}
                sec = 0.0 + 0j
                for a in (0.0, 0.5):
                    for ab in (0.0, 0.5):
                        delta = 1 if a != ab else 0
                        s1_e = s1_o = 0.0 + 0j
                        ks = ks_base + 0.5 * s3 * delta
                        for w3 in range(-10, 11):
                            weff = w3 + u
                            qL = ks / (math.sqrt(2.0) * R) + (R / math.sqrt(2.0)) * weff
                            qR = ks / (math.sqrt(2.0) * R) - (R / math.sqrt(2.0)) * weff
                            val = complex(np.sum(np.exp(
                                1j * math.pi * tau * (qL**2)
                                - 1j * math.pi * tau.conjugate() * (qR**2)
                                + 2j * math.pi * ks * v)))
                            if w3 % 2 == 0:
                                s1_e += val
                            else:
                                s1_o += val
                        s1_e /= abs(et)**2
                        s1_o /= abs(et)**2
                        spin_lift = (-1.0) ** (sg * delta * g)
                        for b in (0.0, 0.5):
                            fL = cL[(a, b)]
                            for bb in (0.0, 0.5):
                                fR = cL[(ab, bb)].conjugate()
                                pb = int(round(2*b + 2*bb))
                                if h == 0 and g == 0:
                                    t2_e, t2_o = t2_00[delta]
                                    sgn_o = (-1.0) ** (pb * s3)
                                    lat = (t2_e * s1_e + (-1.0)**pb * t2_o * s1_e
                                           + sgn_o * t2_e * s1_o + (-1.0)**pb * sgn_o * t2_o * s1_o)
                                    sec += 0.25 * fL * fR * lat
                                else:
                                    fp = chi_fp if (s1 == 0 and s2 == 0) else fp_sum(n, h, g, s1, s2, delta, pb)
                                    sgn_e = (-1.0) ** (pb * (sg * h))
                                    sgn_o = (-1.0) ** (pb * (s3 + sg * h))
                                    sec += 0.25 * spin_lift * fp * fL * fR * (sgn_e * s1_e + sgn_o * s1_o)
                total += zb_osc * sec
        return total / (n * (tau.imag**2.5) * (abs(et)**10))

    tau = 0.23 + 1.17j
    R = 1.35
    class_i_rec = {}
    max_allowed_err = 0.0
    min_forbidden_err = 1e9
    for n in (2, 3, 4, 6):
        for sg in (0, 1):
            for s3 in (0, 1):
                allowed = ((n*sg + s3) % 2 == 1)
                z0 = z_model(tau, R, n, sg, s3)
                errT = float(abs(z_model(tau + 1.0, R, n, sg, s3) - z0) / abs(z0))
                errS = float(abs(z_model(-1.0 / tau, R, n, sg, s3) - z0) / abs(z0))
                if allowed:
                    assert max(errT, errS) < 1e-13 and abs(z0.imag) / abs(z0) < 1e-13
                    max_allowed_err = max(max_allowed_err, errT, errS)
                else:
                    assert max(errT, errS) > 1e-2
                    min_forbidden_err = min(min_forbidden_err, max(errT, errS))
                class_i_rec[f"N{n}_sg{sg}_s3{s3}"] = {
                    "allowed": allowed, "errT": errT, "errS": errS,
                }
    class_ii_rec = {}
    class_ii_max_err = 0.0
    for label, n, sg, s1, s2, allowed in (
        ("G2_s10_sg0", 2, 0, 1, 0, True), ("G2_s10_sg1", 2, 1, 1, 0, True),
        ("G2_s01_sg0", 2, 0, 0, 1, True), ("G2_s01_sg1", 2, 1, 0, 1, True),
        ("G2_s11_sg0", 2, 0, 1, 1, True), ("G2_s11_sg1", 2, 1, 1, 1, True),
        ("G4_s11_sg0", 4, 0, 1, 1, True), ("G4_s11_sg1", 4, 1, 1, 1, True),
        ("G4_s10_sg0_forbidden", 4, 0, 1, 0, False),
    ):
        z0 = z_model(tau, R, n, sg, 1, s1, s2)
        errT = float(abs(z_model(tau + 1.0, R, n, sg, 1, s1, s2) - z0) / abs(z0))
        errS = float(abs(z_model(-1.0 / tau, R, n, sg, 1, s1, s2) - z0) / abs(z0))
        if allowed:
            assert max(errT, errS) < 1e-13 and abs(z0.imag) / abs(z0) < 1e-13
            class_ii_max_err = max(class_ii_max_err, errT, errS)
        else:
            assert max(errT, errS) > 1e-1
        class_ii_rec[label] = {"allowed": allowed, "errT": errT, "errS": errS}
    print(f"  Class I: 8 allowed max(errT,errS)={max_allowed_err:.2e}; 8 forbidden min max-err={min_forbidden_err:.2e}")
    print(f"  Class II: 8 allowed (G2/G4, sg=0,1) max(errT,errS)={class_ii_max_err:.2e}; "
          f"G4(1,0) forbidden errT={class_ii_rec['G4_s10_sg0_forbidden']['errT']:.2e}")
    return {"class_I": class_i_rec, "class_II": class_ii_rec,
            "max_allowed_error": max(max_allowed_err, class_ii_max_err),
            "min_forbidden_error": min_forbidden_err}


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
    r3b = check_orbifold_index_and_glsm_monomials()
    r4, comparisons = check_glsm_mirror_all()
    all_saddles = check_all_saddle_branches()
    linear = check_linear_models()
    r5, reference = check_mirror_map_convergence()
    r6, thresholds = check_table2_staircase_and_classII()
    r6b = check_modular_partition_functions()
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
        "orbifold_indices_and_glsm_monomials": r3b,
        "glsm_mirror_exact_complex_errors": r4,
        "glsm_mirror_comparisons": comparisons,
        "all_non_origin_saddles": all_saddles,
        "linear_mirrors": linear,
        "mirror_map_j_convergence": r5,
        "mirror_map_reference": reference,
        "one_loop_RK4": r7,
        "family_b_extra_ops": r6,
        "thresholds_and_staircase": thresholds,
        "modular_partition_functions": r6b,
        "family_b_representatives": rb,
    }
    result_path = Path(__file__).resolve().with_name("verify_results.json")
    result_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("\nALL CHECKS PASSED. Summary saved to verify_results.json")


if __name__ == "__main__":
    main()
