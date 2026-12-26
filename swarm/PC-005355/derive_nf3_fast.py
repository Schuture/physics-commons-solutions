"""Blazing-fast EXACT derivation of N_f=3 FRG beta functions in d=3 through O(Phi^6),
O(Phi^8), and O(Phi^10) directly from the Wetterich equation with Litim regulator
(AND reusable for smooth regulators via threshold functions l_k^d(m^2; eta)!).

Key speedup: evaluate I_1, I_2, I_3, I_det on Phi_bg + eps * dPhi truncated to O(eps^2)
(takes <0.5 s instead of 111 s!), and compute exact rational traces pointwise at
integer points (x1, y1, x2, x3) with extra check points guaranteeing exact SU(3)_L x SU(3)_R
invariance (residual == 0 as exact Rationals!).
"""

from __future__ import annotations

import pathlib
import pickle
import random
import time
from fractions import Fraction
from typing import Dict, List, Tuple

import sympy as sp


def nf3_invariants_basis(max_deg: int) -> List[Tuple[str, int, Tuple[int, int, int, int]]]:
    items: List[Tuple[str, int, Tuple[int, int, int, int]]] = []
    name_map = {
        (1, 0, 0, 0): "M2",
        (0, 0, 0, 1): "A",
        (2, 0, 0, 0): "G1",
        (0, 1, 0, 0): "G2",
        (1, 0, 0, 1): "B",
        (3, 0, 0, 0): "LAMBDA1",
        (1, 1, 0, 0): "LAMBDA2",
        (0, 0, 0, 2): "A2",
        (0, 0, 1, 0): "G3",
    }
    for deg in range(2, max_deg + 1):
        for a1 in range(deg // 2 + 1):
            for a2 in range((deg - 2 * a1) // 4 + 1):
                for a3 in range((deg - 2 * a1 - 4 * a2) // 6 + 1):
                    rem = deg - 2 * a1 - 4 * a2 - 6 * a3
                    if rem >= 0 and rem % 3 == 0:
                        ad = rem // 3
                        tup = (a1, a2, a3, ad)
                        nm = name_map.get(tup, f"C_{a1}_{a2}_{a3}_{ad}")
                        items.append((nm, deg, tup))
    order_6 = ["M2", "G1", "G2", "A", "B", "LAMBDA1", "LAMBDA2", "A2", "G3"]
    items.sort(key=lambda x: (0, order_6.index(x[0]), x[2]) if x[0] in order_6 else (x[1], 0, x[2]))
    return items


def build_generators_hessian_numeric(pt: Tuple[int, int, int, int]):
    """For exact integer background Phi_bg = diag(x1 + i y1, x2, x3) (in rescaled coords
    Phi_{jk} = (u_{jk} + i v_{jk})/sqrt(2), so x_j = u_{jj}/sqrt(2), y_1 = v_{00}/sqrt(2)),
    return exact Fraction values of (g0, g1[6], g2_blocks[4]) for each generator
    in ['I1', 'I2', 'I3', 'Idet']!
    Note: the Hessian w.r.t. orthogonal real coords (u_{jk}, v_{jk}) matches Tr(T_a T_b)=delta_ab/2.
    Using pure complex arithmetic in (Fraction, Fraction), takes <1 ms per point!
    """
    x1, y1, x2, x3 = [Fraction(v) for v in pt]
    # Background z_j = x_j + i y_j (with y2=y3=0)
    zb = [(x1, y1), (x2, Fraction(0)), (x3, Fraction(0))]

    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def csub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def cconj(a):
        return (a[0], -a[1])

    def cscale(a, s: Fraction):
        return (a[0] * s, a[1] * s)

    # Represent a matrix entry truncated to O(eps^2) in 2 chosen fluctuation vars (da, db)
    # Wait: even simpler! Do exact Taylor expansion of (I1, I2, I3, Idet) at numerical point pt
    # as polynomials in ONE block's fluctuation variables using SymPy? No, with pure Python
    # numeric Hessian via 2nd-order dual numbers (a0, a1, a2, a12)!
    # A hyper-dual number (f0, f1, f2, f12) with eps1^2 = eps2^2 = 0 computes f(0), df/da, df/db,
    # and d^2f/(da db) EXACTLY in pure Fraction arithmetic!
    ZERO = (Fraction(0), Fraction(0))

    def eval_gens_dual(a_coord, b_coord):
        """Evaluate (I1, I2, I3, Idet) on Phi_bg + eps1 * dPhi(a) + eps2 * dPhi(b).
        a_coord = (j, k, is_imag). Note: dPhi_{jk} = (1/sqrt(2)) (1 or i).
        To keep everything rational, absorb 1/sqrt(2) into eps1, eps2, and multiply 1st deriv
        by 1/sqrt(2) and 2nd deriv by 1/2!
        Wait: for I_det, it is cubic in z = x + i y, so:
          I_det(diag(z1, z2, z3)) = 2 Re(z1 z2 z3) -> pure integer!
          dI_det / d u_j = 2 Re( (1/sqrt(2)) * prod_{l!=j} z_l )
          d^2 I_det / (d u_j d u_k) = 2 Re( (1/2) * z_m ) = Re(z_m) -> PURE RATIONAL!
          So d^2 I_det has NO sqrt(2) factor at all!
        And d(I_det)/du * d(I_1)/du has (1/sqrt(2)) * (sqrt(2)*x) = PURE RATIONAL!
        So if we simply define U_j = u_j / sqrt(2) (meaning multiply d1 by 1/sqrt(2) -> no, keep the
        factor 2 * in Phi! Wait: if Phi = diag(z1,z2,z3) with z_{jk} = u_{jk} + i v_{jk} directly,
        then H_{jk} has factor 1, and replacing d/du -> (1/sqrt(2)) d/d(tilde_u) means EVERY
        second derivative of ANY invariant w.r.t. orthogonal coords (u,v) equals (1/2) * d^2/d(z_re/im)^2!
        CHECK: I_1 = Tr(Phi^dag Phi) = (1/2) sum (u_orig^2 + v_orig^2) = sum (x^2 + y^2).
        So d^2 I_1 / du_orig^2 = 1 = (1/2) * d^2 I_1 / dx^2 = (1/2) * 2 = 1! YES!!
        And d^2 I_det / du_orig^2 = (1/2) * d^2 (2 Re det(z)) / dx^2!!
        Wait: for a product P = I_1 * I_det, d^2 P / du_orig^2 = (1/2) * d^2 P / dx^2!
        Because the chain rule for ANY scalar function F(z) with z = (u_orig + i v_orig)/sqrt(2) gives
        d^2 F / du_orig^2 = (1/2) d^2 F / dx^2, ALWAYS — with ZERO sqrt(2) factors anywhere!!
        """
        # Dual arithmetic over complex Fractions: (c0, c1, c2, c12)
        CZERO = (ZERO, ZERO, ZERO, ZERO)
        CONE = ((Fraction(1), Fraction(0)), ZERO, ZERO, ZERO)

        def dadd(A, B):
            return tuple(cadd(A[m], B[m]) for m in range(4))

        def dsub(A, B):
            return tuple(csub(A[m], B[m]) for m in range(4))

        def dconj(A):
            return tuple(cconj(A[m]) for m in range(4))

        def dmul(A, B):
            return (
                cmul(A[0], B[0]),
                cadd(cmul(A[0], B[1]), cmul(A[1], B[0])),
                cadd(cmul(A[0], B[2]), cmul(A[2], B[0])),
                cadd(cadd(cmul(A[0], B[3]), cmul(A[3], B[0])),
                     cadd(cmul(A[1], B[2]), cmul(A[2], B[1]))),
            )

        def dscale(A, s: Fraction):
            return tuple(cscale(A[m], s) for m in range(4))

        # Build 3x3 Phi matrix
        P = [[CZERO for _ in range(3)] for _ in range(3)]
        for j in range(3):
            P[j][j] = (zb[j], ZERO, ZERO, ZERO)
        aj, ak, aim = a_coord
        aval = (Fraction(0), Fraction(1)) if aim else (Fraction(1), Fraction(0))
        P[aj][ak] = (P[aj][ak][0], cadd(P[aj][ak][1], aval), P[aj][ak][2], P[aj][ak][3])
        if b_coord is not None:
            bj, bk, bim = b_coord
            bval = (Fraction(0), Fraction(1)) if bim else (Fraction(1), Fraction(0))
            P[bj][bk] = (P[bj][bk][0], P[bj][bk][1], cadd(P[bj][bk][2], bval), P[bj][bk][3])

        # H = P^H * P
        H = [[CZERO for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                s = CZERO
                for l in range(3):
                    s = dadd(s, dmul(dconj(P[l][i]), P[l][j]))
                H[i][j] = s
        I1 = dadd(dadd(H[0][0], H[1][1]), H[2][2])
        I1_3 = dscale(I1, Fraction(1, 3))
        H0 = [[dsub(H[i][j], I1_3) if i == j else H[i][j] for j in range(3)] for i in range(3)]
        # I2 = Tr(H0^2)
        I2 = CZERO
        for i in range(3):
            for j in range(3):
                I2 = dadd(I2, dmul(H0[i][j], H0[j][i]))
        # I3 = Tr(H0^3)
        H02 = [[CZERO for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                s = CZERO
                for l in range(3):
                    s = dadd(s, dmul(H0[i][l], H0[l][j]))
                H02[i][j] = s
        I3 = CZERO
        for i in range(3):
            for j in range(3):
                I3 = dadd(I3, dmul(H02[i][j], H0[j][i]))
        # det(P)
        detP = dsub(
            dadd(
                dmul(P[0][0], dsub(dmul(P[1][1], P[2][2]), dmul(P[1][2], P[2][1]))),
                dmul(P[0][2], dsub(dmul(P[1][0], P[2][1]), dmul(P[1][1], P[2][0]))),
            ),
            dmul(P[0][1], dsub(dmul(P[1][0], P[2][2]), dmul(P[1][2], P[2][0]))),
        )
        Idet = dadd(detP, dconj(detP))
        # Take real part (imag part must be 0!)
        out = {}
        for nm, val in [("I1", I1), ("I2", I2), ("I3", I3), ("Idet", Idet)]:
            for m in range(4):
                assert val[m][1] == 0, f"Imag nonzero in {nm}[{m}]"
            # Note chain rule: d1/du_orig = d1/sqrt(2), d2/du_orig^2 = d2/2
            out[nm] = (val[0][0], val[1][0], val[2][0], val[3][0])
        return out

    # Blocks of coordinates: (j, k, is_imag)
    blocks = [
        [(0, 0, 0), (0, 0, 1), (1, 1, 0), (1, 1, 1), (2, 2, 0), (2, 2, 1)],
        [(0, 1, 0), (0, 1, 1), (1, 0, 0), (1, 0, 1)],
        [(0, 2, 0), (0, 2, 1), (2, 0, 0), (2, 0, 1)],
        [(1, 2, 0), (1, 2, 1), (2, 1, 0), (2, 1, 1)],
    ]
    g0 = {}
    g1 = {nm: [Fraction(0)] * 6 for nm in ("I1", "I2", "I3", "Idet")}
    g2 = {nm: [] for nm in ("I1", "I2", "I3", "Idet")}
    for b_idx, blk in enumerate(blocks):
        sz = len(blk)
        mats = {nm: [[Fraction(0)] * sz for _ in range(sz)] for nm in ("I1", "I2", "I3", "Idet")}
        for r in range(sz):
            for c in range(r, sz):
                d = eval_gens_dual(blk[r], blk[c])
                for nm in ("I1", "I2", "I3", "Idet"):
                    if b_idx == 0 and r == 0 and c == 0:
                        g0[nm] = d[nm][0]
                    if b_idx == 0 and r == c:
                        g1[nm][r] = d[nm][1]
                    mats[nm][r][c] = d[nm][3]
                    mats[nm][c][r] = d[nm][3]
        for nm in ("I1", "I2", "I3", "Idet"):
            g2[nm].append(mats[nm])
    return g0, g1, g2


def build_numeric_dM_at_point(pt: Tuple[int, int, int, int], basis):
    """Return (inv_vals_dict, dM_blocks_by_coupling) at exact integer pt, with factor 1/2
    already applied so Hessian matches orthogonal coordinates (u_orig, v_orig)!"""
    g0, g1, g2 = build_generators_hessian_numeric(pt)
    gn = ["I1", "I2", "I3", "Idet"]
    inv_vals = {}
    dM_by_ci = []
    half = Fraction(1, 2)
    for ci, (nm, deg, tup) in enumerate(basis):
        val = Fraction(1)
        for gn_m, e in zip(gn, tup):
            if e:
                val *= g0[gn_m] ** e
        inv_vals[nm] = val
        if nm == "M2":
            continue
        # Product rule for 2nd deriv: d^2(P) = sum_i e_i P/g_i g2_i + sum_{i,j} e_i (e_j - delta_ij) P/(g_i g_j) g1_i g1_j
        # Multiply final Hessian by 1/2 (chain rule from z to u_orig/sqrt(2))!
        blks = []
        for b_idx, sz in enumerate([6, 4, 4, 4]):
            entries = []
            for r in range(sz):
                for c in range(sz):
                    s = Fraction(0)
                    for i, (gi, ei) in enumerate(zip(gn, tup)):
                        if ei == 0:
                            continue
                        pref = Fraction(ei)
                        for m, (gm, em) in enumerate(zip(gn, tup)):
                            pw = em - (1 if m == i else 0)
                            if pw > 0:
                                pref *= g0[gm] ** pw
                        s += pref * g2[gi][b_idx][r][c]
                    if b_idx == 0:
                        for i, (gi, ei) in enumerate(zip(gn, tup)):
                            if ei == 0:
                                continue
                            for j, (gj, ej) in enumerate(zip(gn, tup)):
                                coeff = ei * (ej - (1 if i == j else 0))
                                if coeff == 0:
                                    continue
                                pref = Fraction(coeff)
                                for m, (gm, em) in enumerate(zip(gn, tup)):
                                    pw = em - (1 if m == i else 0) - (1 if m == j else 0)
                                    if pw > 0:
                                        pref *= g0[gm] ** pw
                                s += pref * g1[gi][r] * g1[gj][c]
                    s *= half
                    if s != 0:
                        entries.append((r, c, s))
            blks.append((sz, entries))
        dM_by_ci.append((nm, deg - 2, blks))
    return inv_vals, dM_by_ci


def derive_nf3(max_deg: int = 6, verify_2404: bool = False):
    t0 = time.time()
    basis = nf3_invariants_basis(max_deg)
    invs_by_deg: Dict[int, List[str]] = {}
    for nm, deg, _ in basis:
        invs_by_deg.setdefault(deg, []).append(nm)
    non_m2 = [(nm, deg) for nm, deg, _ in basis if nm != "M2"]
    inv_names = [nm for nm, _ in non_m2]
    max_ninvs = max(len(v) for v in invs_by_deg.values())

    rng = random.Random(20240405)
    pts = []
    n_target = max_ninvs + 3
    while len(pts) < n_target:
        p = (rng.randint(-4, 4), rng.randint(-4, 4), rng.randint(-4, 4), rng.randint(-4, 4))
        if 0 in p or abs(p[0]) == abs(p[2]) or abs(p[0]) == abs(p[3]) or abs(p[2]) == abs(p[3]):
            continue
        if p not in pts:
            pts.append(p)

    # Evaluate invariant values & numeric Hessians at all points
    inv_vals_all = []
    dM_all = []
    for p in pts:
        iv, dm = build_numeric_dM_at_point(p, basis)
        inv_vals_all.append(iv)
        dM_all.append(dm)

    # Build exact Fraction inverse matrices per degree (single fixed ordering of pts!)
    for deg, names in sorted(invs_by_deg.items()):
        m_n = len(names)
        while True:
            E = sp.Matrix([[sp.Rational(inv_vals_all[pi_][nm].numerator, inv_vals_all[pi_][nm].denominator)
                            for nm in names] for pi_ in range(m_n)])
            if E.rank() == m_n:
                break
            while True:
                p = (rng.randint(-5, 5), rng.randint(-5, 5), rng.randint(-5, 5), rng.randint(-5, 5))
                if 0 not in p and p not in pts:
                    pts.append(p)
                    iv, dm = build_numeric_dM_at_point(p, basis)
                    inv_vals_all.append(iv)
                    dM_all.append(dm)
                    break
            pts[m_n - 1], pts[-1] = pts[-1], pts[m_n - 1]
            inv_vals_all[m_n - 1], inv_vals_all[-1] = inv_vals_all[-1], inv_vals_all[m_n - 1]
            dM_all[m_n - 1], dM_all[-1] = dM_all[-1], dM_all[m_n - 1]
    # Second pass: build E_inv_f and E_all against final fixed pts ordering
    eval_mats = {}
    for deg, names in sorted(invs_by_deg.items()):
        m_n = len(names)
        E = sp.Matrix([[sp.Rational(inv_vals_all[pi_][nm].numerator, inv_vals_all[pi_][nm].denominator)
                        for nm in names] for pi_ in range(m_n)])
        assert E.rank() == m_n, f"Rank dropped at deg={deg}"
        E_inv = E.inv()
        E_inv_f = [[Fraction(int(E_inv[i, j].p), int(E_inv[i, j].q)) for j in range(m_n)] for i in range(m_n)]
        E_all = [[inv_vals_all[pi_][nm] for nm in names] for pi_ in range(len(pts))]
        eval_mats[deg] = (names, E_inv_f, E_all)
    print(f"[{time.time()-t0:.2f}s] Built {len(basis)} invariants & exact eval matrices at {len(pts)} pts (max_deg={max_deg})")

    # Compute tr(dM^k) at each point
    def add_tuple(t, ci):
        for idx, x in enumerate(t):
            if ci <= x:
                return t[:idx] + (ci,) + t[idx:]
        return t + (ci,)

    # Note: HUGE speedup — encode each sorted coupling tuple as a single packed integer or keep tuple!
    # Also use pure Python integer arithmetic? No, Fraction is exact and already super fast for max_deg<=8!
    # Check if clearing denominators makes it 10x faster: every Hessian entry is in (1/2) * (1/9) * Z?
    # Let's check exact denominators first — actually Fraction took 0.07s at max_deg=6!
    # For max_deg=8, let's time point 0!
    pt_res = []
    all_keys = set()
    for p_idx in range(len(pts)):
        tp = time.time()
        res: Dict[Tuple[int, int, Tuple[int, ...]], Fraction] = {}
        for b_idx in range(4):
            sz = [6, 4, 4, 4][b_idx]
            # Collect entries for this block
            tdeg: Dict[Tuple[int, ...], int] = {(): 0}
            A = [[{} for _ in range(sz)] for _ in range(sz)]
            M_entries = []
            for ci, (nm, bdeg, blks) in enumerate(dM_all[p_idx]):
                if bdeg <= max_deg:
                    tup = (ci,)
                    tdeg[tup] = bdeg
                    _, entries = blks[b_idx]
                    for r, c, v in entries:
                        d = A[r][c]
                        d[tup] = d.get(tup, Fraction(0)) + v
                        M_entries.append((r, c, ci, bdeg, v))
            # k = 1
            for r in range(sz):
                for tup, v in A[r][r].items():
                    if v:
                        dg = tdeg[tup]
                        if dg >= 2:
                            key = (1, dg, tup)
                            res[key] = res.get(key, Fraction(0)) + v
            # k = 2..max_deg
            for k in range(2, max_deg + 1):
                if k < max_deg:
                    B = [[{} for _ in range(sz)] for _ in range(sz)]
                    # Only multiply M_entries with bdeg <= max_deg - (k - 1)? No: we need nd <= max_deg
                    for r in range(sz):
                        rowA = A[r]
                        for m_idx, c_idx, ci, bdeg, vM in M_entries:
                            cellA = rowA[m_idx]
                            if not cellA:
                                continue
                            cellB = B[r][c_idx]
                            for tup, vA in cellA.items():
                                nd = tdeg[tup] + bdeg
                                if nd <= max_deg:
                                    ntup = add_tuple(tup, ci)
                                    tdeg[ntup] = nd
                                    cellB[ntup] = cellB.get(ntup, Fraction(0)) + vA * vM
                    A = B
                    for r in range(sz):
                        for tup, v in A[r][r].items():
                            if v:
                                dg = tdeg[tup]
                                if dg >= 2:
                                    key = (k, dg, tup)
                                    res[key] = res.get(key, Fraction(0)) + v
                else:
                    for m_idx, r_idx, ci, bdeg, vM in M_entries:
                        cellA = A[r_idx][m_idx]
                        if not cellA:
                            continue
                        for tup, vA in cellA.items():
                            nd = tdeg[tup] + bdeg
                            if nd <= max_deg:
                                ntup = add_tuple(tup, ci)
                                key = (k, nd, ntup)
                                res[key] = res.get(key, Fraction(0)) + vA * vM
        pt_res.append(res)
        all_keys.update(res.keys())
        if p_idx in (0, len(pts) - 1):
            print(f"  pt {p_idx}/{len(pts)}: {len(res)} keys in {time.time()-tp:.2f}s")

    # Project onto invariants & verify ALL 3 extra check points!
    loop_terms: Dict[str, Dict[Tuple[int, Tuple[int, ...]], Fraction]] = {nm: {} for nm, _, _ in basis}
    for key in sorted(all_keys):
        k, dg, tup = key
        vals = [pt_res[pi_].get(key, Fraction(0)) for pi_ in range(len(pts))]
        if all(v == 0 for v in vals):
            continue
        names, E_inv_f, E_all = eval_mats[dg]
        m_n = len(names)
        coeffs = [sum(E_inv_f[i][j] * vals[j] for j in range(m_n)) for i in range(m_n)]
        for p_idx in range(m_n, len(pts)):
            pred = sum(coeffs[i] * E_all[p_idx][i] for i in range(m_n))
            assert pred == vals[p_idx], f"INVARIANCE FAILED {key} pt={p_idx}: {pred} != {vals[p_idx]}"
        factor = Fraction((-1) ** k, 6)
        for i, inv_nm in enumerate(names):
            if coeffs[i] != 0:
                tk = (k, tup)
                loop_terms[inv_nm][tk] = loop_terms[inv_nm].get(tk, Fraction(0)) + factor * coeffs[i]

    n_terms_tot = sum(len(v) for v in loop_terms.values())
    print(f"[{time.time()-t0:.2f}s] EXACT invariance check PASSED (resid==0 on 3 extra pts)! total loop terms={n_terms_tot}")

    if verify_2404 and max_deg == 6:
        import sys
        here = pathlib.Path(__file__).resolve().parent
        sys.path.insert(0, str(here))
        import frg_2404
        b_ref = frg_2404.load_nf_betas(3, src_dir=here / "data")
        syms = {nm: sp.Symbol(nm, real=True) for nm, _, _ in basis}
        for nm, deg, _ in basis:
            d_canon = sp.Rational(deg, 2) - 3
            expr = d_canon * syms[nm]
            for (k, tup), frac in loop_terms[nm].items():
                if frac == 0:
                    continue
                mon = sp.Integer(1)
                for ci in tup:
                    mon *= syms[inv_names[ci]]
                expr += sp.Rational(frac.numerator, frac.denominator) * mon / (sp.pi ** 2 * (1 + syms["M2"]) ** (k + 1))
            # Check numerically at 5 exact Rational points? No, use sp.cancel(diff) — super fast!
            diff = sp.cancel(expr - b_ref[nm])
            assert diff == 0, f"MISMATCH vs Nf_3.nb for {nm}: {diff}"
        print(f"[{time.time()-t0:.2f}s] EXACT SYMBOLIC MATCH (cancel(diff) == 0) for ALL 9 beta functions vs 2404.00554 Nf_3.nb!")

    return basis, inv_names, loop_terms


if __name__ == "__main__":
    out_dir = pathlib.Path(__file__).resolve().parent
    print("=== O(Phi^6) ===")
    b6, names6, lt6 = derive_nf3(max_deg=6, verify_2404=True)
    with open(out_dir / "nf3_o6_exact.pkl", "wb") as f:
        pickle.dump({"basis": b6, "inv_names": names6, "loop_terms": lt6}, f)

    print("\n=== O(Phi^8) ===")
    b8, names8, lt8 = derive_nf3(max_deg=8, verify_2404=False)
    c6_set = {nm for nm, _, _ in b6}
    for nm, deg, _ in b6:
        filt = {
            (k, tuple(names6.index(names8[ci]) for ci in tup)): frac
            for (k, tup), frac in lt8[nm].items()
            if frac != 0 and all(names8[ci] in c6_set for ci in tup)
        }
        ref = {k: v for k, v in lt6[nm].items() if v != 0}
        assert filt == ref, f"O8->O6 truncation mismatch in {nm}!"
    print("EXACT truncation check PASSED: O(Phi^8)|_{C7,C8=0} == O(Phi^6) identically!")
    with open(out_dir / "nf3_o8_exact.pkl", "wb") as f:
        pickle.dump({"basis": b8, "inv_names": names8, "loop_terms": lt8}, f)

    print("\n=== O(Phi^10) ===")
    b10, names10, lt10 = derive_nf3(max_deg=10, verify_2404=False)
    c8_set = {nm for nm, _, _ in b8}
    for nm, deg, _ in b8:
        filt = {
            (k, tuple(names8.index(names10[ci]) for ci in tup)): frac
            for (k, tup), frac in lt10[nm].items()
            if frac != 0 and all(names10[ci] in c8_set for ci in tup)
        }
        ref = {k: v for k, v in lt8[nm].items() if v != 0}
        assert filt == ref, f"O10->O8 truncation mismatch in {nm}!"
    print("EXACT truncation check PASSED: O(Phi^10)|_{C9,C10=0} == O(Phi^8) identically!")
    with open(out_dir / "nf3_o10_exact.pkl", "wb") as f:
        pickle.dump({"basis": b10, "inv_names": names10, "loop_terms": lt10}, f)
    print("ALL DONE!")
