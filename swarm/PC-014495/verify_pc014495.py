#!/usr/bin/env python3
"""
Reproducible symbolic + numerical verification script for PC-014495:
  Axion-charged cosmic superstrings from D-brane inflation (analytic partial).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-014495 python3 submission/PC-014495/verify_pc014495.py

Outputs:
  submission/PC-014495/results.json
  submission/PC-014495/classification_table.csv
  submission/PC-014495/stability_wall_benchmarks.csv
"""

import csv
import json
import math
import os
import sys
import numpy as np
import sympy as sp

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def part1_orientifold_classification():
    """Verify exact O3/O7 vs O5/O9 form parities, WZ consistency, Hodge duality,
    and tachyon-vortex 2-form couplings for D(3+2k)-anti-D(3+2k) annihilation."""

    # Intrinsic parities from Grimm & Louis (hep-th/0403067), Secs. 3 and 4:
    #   Omega_p: g, phi, C2, C6, C10 even (+1); B2, B6, C0, C4, C8 odd (-1)
    #   (-1)^{F_L}: NS-NS (g, phi, B2, B6) even (+1); RR (C_{2m}) odd (-1)
    omega_p = {
        "g": 1, "phi": 1, "B2": -1, "B6": -1,
        "C0": -1, "C2": 1, "C4": -1, "C6": 1, "C8": -1, "C10": 1,
        "F_wv": -1,  # open-string worldvolume gauge field strength is odd under Omega_p
    }
    minus_FL = {
        "g": 1, "phi": 1, "B2": 1, "B6": 1,
        "C0": -1, "C2": -1, "C4": -1, "C6": -1, "C8": -1, "C10": -1,
        "F_wv": 1,
    }
    O1 = {k: omega_p[k] * minus_FL[k] for k in omega_p}  # O3/O7: (-1)^{F_L} Omega_p sigma^*
    O2 = {k: omega_p[k] for k in omega_p}                 # O5/O9: Omega_p sigma^*

    # Consistency check 1: WZ chain C_{p+1} ~ C_{p-1} ^ (B2 + 2pi alpha' F_wv)
    for name, O in [("O3/O7", O1), ("O5/O9", O2)]:
        assert O["B2"] == O["F_wv"], f"{name}: B2 and F_wv parity mismatch"
        for p_low, p_high in [(0, 2), (2, 4), (4, 6), (6, 8), (8, 10)]:
            assert O[f"C{p_high}"] == O[f"C{p_low}"] * O["B2"], (
                f"{name}: WZ parity fail C{p_high} vs C{p_low}^B2"
            )
        # Consistency check 2: 10D Hodge duality dC_{8-p} = *_10 dC_p and dB6 = *_10 dB2
        for p in (0, 2, 4, 6, 8):
            assert O[f"C{p}"] == O[f"C{8-p}"], f"{name}: Hodge dual fail C{p} vs C{8-p}"
        assert O["B2"] == O["B6"], f"{name}: Hodge dual fail B2 vs B6"

    # Consistency check 3: BPS O-plane charges (sigma^*|_{M4} = +1)
    assert O1["C4"] == 1 and O1["C8"] == 1   # O3, O7 invariant under O1
    assert O2["C6"] == 1 and O2["C10"] == 1  # O5, O9 invariant under O2
    # Also O1: C2, B2 odd -> 4D 2-forms B2(x), C2(x) projected out since H^0_-(X) = 0
    assert O1["B2"] == -1 and O1["C2"] == -1
    # Also O2: C2 even -> 4D 2-form C2(x) survives (universal linear multiplet (phi, C2))
    assert O2["C2"] == 1 and O2["B2"] == -1

    # Consistency check 4: O5/O9 GKP flux obstruction
    # Under O2, sigma^* F3 = O2[C2] * F3 = +F3, sigma^* H3 = O2[B2] * H3 = -H3.
    # Since sigma is holomorphic, it preserves vol_6 orientation, so
    #   int_X F3 ^ H3 = int_X sigma^*(F3 ^ H3) = (O2[C2] * O2[B2]) int_X F3 ^ H3 = - int_X F3 ^ H3 => 0.
    o5_F3_wedge_H3_sign = O2["C2"] * O2["B2"]
    assert o5_F3_wedge_H3_sign == -1
    o3_F3_wedge_H3_sign = O1["C2"] * O1["B2"]
    assert o3_F3_wedge_H3_sign == 1

    # Build classification rows for D(3+2k)-anti-D(3+2k) annihilation products D(1+2k)|_{Sigma_{2k}}
    # Suppose brane-antibrane wraps Sigma_{2k} (internal 2k-cycle).
    # Orientation image under O: D(3+2k)(Sigma) -> (O[C_{4+2k}]) D(3+2k)(sigma(Sigma)),
    # where sign -1 means anti-brane. Vortex carries Delta F = F^+ - F^-, which picks up O[F_wv] = -1
    # and swaps brane/antibrane if O[C_{4+2k}] = -1, giving net vortex homology sign = O[C_{4+2k}] * O[F_wv] = O[C_{2+2k}]!
    rows = []
    specs = [
        ("O3/O7", O1, 0, "D3-anti-D3 (smooth bulk)", "D1 (+ S-dual F1, (p,q))", "pt", "C2, B2", "H^0_-(X) = 0", "no_4d_2form"),
        ("O3/O7", O1, 1, "D5-anti-D5 on Sigma_2 (+ image)", "D3|_{Sigma_2 + sigma(Sigma_2)}", "Sigma_2", "C4", "H^{1,1}_+(X) (D_2^alpha <-> rho_alpha)", "survives_if_even_class_nonzero"),
        ("O3/O7", O1, 2, "D7-anti-D7 on D (+ image)", "D5|_{D - sigma(D)}", "D (4-cycle)", "C6", "H^{2,2}_-(X) (tilde c_2^a <-> c^a)", "survives_if_odd_class_nonzero"),
        ("O3/O7", O1, 0, "Fractional D3-anti-D3 (image orbifold throats)", "Frac D1/D3/D5 on tw. cycles", "Sigma_2^tw, Sigma_4^tw", "C4, C6 (twisted)", "tw. H_2^+ / H_4^- across image throats", "survives_if_unHiggsed_no_throat_SM"),
        ("O5/O9", O2, 0, "D3-anti-D3 (non-BPS with O5/O9)", "D1", "pt", "C2", "H^0_+(X) = 1 (C_2(x) <-> C6|_X)", "2form_survives_but_D3_unstable_no_GKP"),
        ("O5/O9", O2, 1, "D5-anti-D5 on Sigma_2 (+ image)", "D3|_{Sigma_2 - sigma(Sigma_2)}", "Sigma_2", "C4", "H^{1,1}_-(X) (D_2^a <-> rho_a)", "2form_survives_no_GKP_F3H3"),
        ("O5/O9", O2, 2, "D7-anti-D7 on D (+ image)", "D5|_{D + sigma(D)}", "D (4-cycle)", "C6", "H^{2,2}_+(X) (tilde c_2^alpha <-> c^alpha)", "2form_survives_no_GKP_F3H3"),
    ]
    for proj, O, k, parent, vortex, cycle, rr_form, dual_cohom, status in specs:
        p_parent_rr = f"C{4 + 2*k}"
        p_vortex_rr = f"C{2 + 2*k}"
        parent_img_sign = O[p_parent_rr]
        vortex_img_sign = O[p_vortex_rr]
        assert vortex_img_sign == parent_img_sign * O["F_wv"]
        # For a generic cycle + image, net vortex class is [Sigma] + (vortex_img_sign)*[sigma(Sigma)],
        # which lies in H^{vortex_img_sign}_{2k}(X), matching the required sigma^* eigenvalue of rr_form!
        required_sigma_eig = O[p_vortex_rr]
        assert vortex_img_sign == required_sigma_eig
        req_cycle_par = "+/- (twisted)" if "Fractional" in parent else ("+" if vortex_img_sign == 1 else "-")
        img_comb = "[Sigma_2]+sigma([Sigma_2]) / [Sigma_4]-sigma([Sigma_4])" if "Fractional" in parent else ("[Sigma] + [sigma(Sigma)]" if vortex_img_sign == 1 else "[Sigma] - [sigma(Sigma)]")
        rows.append({
            "projection": proj,
            "parent_pair": parent,
            "k": k,
            "vortex_string": vortex,
            "wrapped_cycle": cycle,
            "rr_2form_parent": rr_form,
            "O_parity_parent_RR": int(parent_img_sign),
            "O_parity_vortex_RR": int(vortex_img_sign),
            "image_class_combination": img_comb,
            "required_cycle_parity": req_cycle_par,
            "surviving_dual_cohomology": dual_cohom,
            "status": status,
        })

    # Verify O3/O7 D3-anti-D3 F1 charge: B2 is odd under O1, so B2(x) requires sigma^*=-1 on H^0(X)=C (dim 0 odd!)
    # Verify O3/O7 D9-anti-D9: C10 is odd under O1 (no O9 planes, D9 cannot cancel tadpole; vortex D7 couples to C8 even).
    assert O1["C10"] == -1 and O1["C8"] == 1

    csv_path = os.path.join(OUT_DIR, "classification_table.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    return {
        "parities_O1_O3O7": O1,
        "parities_O2_O5O9": O2,
        "O3O7_F3_wedge_H3_sigma_sign": o3_F3_wedge_H3_sign,
        "O5O9_F3_wedge_H3_sigma_sign": o5_F3_wedge_H3_sign,
        "wz_hodge_consistency": "PASS",
        "rows": rows,
    }


def expand_trunc(expr, vars_, maxdeg=3):
    t = sp.Symbol("_t_trunc")
    sub = {v: t * v for v in vars_}
    s = sp.series(expr.subs(sub), t, 0, maxdeg + 1).removeO()
    return sp.expand(s.subs(t, 1))


def inv_series(poly_1_plus, vars_, maxdeg=3):
    u = sp.expand(poly_1_plus - 1)
    t = sp.Symbol("_t_inv")
    ut = u.subs({v: t * v for v in vars_})
    res = sum((-ut) ** m for m in range(maxdeg + 1))
    return sp.expand(sp.series(res, t, 0, maxdeg + 1).removeO().subs(t, 1))


def check_glsm_involution(Q_rows, degs, perm_1idx):
    Q = sp.Matrix(Q_rows)
    r, n = Q.shape
    col_sums = [sum(Q[i, j] for j in range(n)) for i in range(r)]
    assert col_sums == degs, f"CY condition failed: {col_sums} != {degs}"
    perm = [p - 1 for p in perm_1idx]
    P = sp.zeros(n, n)
    for i, pi in enumerate(perm):
        P[pi, i] = 1
    assert P * P == sp.eye(n)
    QP = Q * P
    M_T, params = Q.T.gauss_jordan_solve(QP.T)
    assert params.shape[0] == 0
    M = M_T.T
    assert M * Q == QP
    assert all(x.is_integer for x in M)
    assert M * M == sp.eye(r)
    assert M * sp.Matrix(degs) == sp.Matrix(degs)
    det_P = int(P.det())
    det_M = int(M.det())
    # For O3/O7 (sigma^* Omega = -Omega), need sigma(P) = -det(P)*det(M) * P
    req_poly_sign_O3O7 = -det_P * det_M
    return {
        "M": [[int(M[i, j]) for j in range(r)] for i in range(r)],
        "det_P": det_P,
        "det_M": det_M,
        "required_poly_sign_O3O7": req_poly_sign_O3O7,
    }


def part2_explicit_cy_orientifolds():
    """Verify explicit Calabi-Yau threefold orientifolds from Gao & Shukla (1307.1139):
    Primary model: GS 4.3b (double cover of P1 x P1 x P1 branched over symmetric (4,4,4)).
    Comparison models: GS 4.3a (SD2 x 2 + dP6) and GS 4.1 (dP8 x 2)."""

    # --- A. GS 4.3b: primary explicit model ---
    inv_43b = check_glsm_involution(
        [[2, 0, 0, 0, 0, 1, 1], [2, 1, 0, 0, 1, 0, 0], [2, 0, 1, 1, 0, 0, 0]],
        [4, 4, 4],
        [1, 2, 6, 7, 5, 3, 4],
    )
    assert inv_43b["required_poly_sign_O3O7"] == 1

    H2, H3, H6 = sp.symbols("H2 H3 H6")
    t_s = sp.Symbol("_ts")

    def red_sq(e):
        p = sp.Poly(sp.expand(e), H2, H3, H6)
        return sum(c * H2**a * H3**b * H6**c_ for (a, b, c_), c in p.terms() if a <= 1 and b <= 1 and c_ <= 1)

    def int_43b(e):
        return int(sp.expand(red_sq(e)).coeff(H2 * H3 * H6) * 2)

    num_43b = (1 + 2 * H2 + 2 * H3 + 2 * H6) * (1 + H2)**2 * (1 + H3)**2 * (1 + H6)**2
    cTX_43b = expand_trunc(num_43b * inv_series(1 + 4 * H2 + 4 * H3 + 4 * H6, (H2, H3, H6), 3), (H2, H3, H6), 3)
    ct = sp.expand(cTX_43b.subs({H2: t_s * H2, H3: t_s * H3, H6: t_s * H6}))
    c1_43b = sp.expand(ct.coeff(t_s, 1))
    c2_43b = red_sq(ct.coeff(t_s, 2))
    c3_43b = red_sq(ct.coeff(t_s, 3))
    assert c1_43b == 0
    chi_43b = int_43b(c3_43b)
    assert chi_43b == -224

    def div_invs_43b(D):
        chi_D = int_43b((c2_43b + D**2) * D)
        chiO_D = sp.Rational(1, 12) * int_43b((c2_43b + 2 * D**2) * D)
        D3 = int_43b(D**3)
        return {"chi": int(chi_D), "chi_O": int(chiO_D), "D3": int(D3)}

    d2_inv = div_invs_43b(H2)
    d3_inv = div_invs_43b(H3)
    d6_inv = div_invs_43b(H6)
    o7_inv = div_invs_43b(H3 + H6)
    assert d2_inv == {"chi": 24, "chi_O": 2, "D3": 0}
    assert d3_inv == {"chi": 24, "chi_O": 2, "D3": 0}
    assert o7_inv == {"chi": 48, "chi_O": 4, "D3": 0}

    # Independent O7 Euler characteristic check: double cover of P1_2 x P1_Delta branched over smooth (4,8) curve
    g_branch_O7 = (4 - 1) * (8 - 1)
    chi_O7_indep = 2 * 4 - (2 - 2 * g_branch_O7)
    assert chi_O7_indep == o7_inv["chi"] == 48

    # Lefschetz fixed-point theorem check (N_O3 = 0 since x2=x5=0 => x1=0 hits SR {x1 x2 x5})
    h11p, h11m = 2, 1
    N_O3 = 0
    L_sigma = o7_inv["chi"] + N_O3
    # L(sigma) = 4 + 2*(h11+ - h11-) - 2*(h21+ - h21-)
    diff_h21 = (4 + 2 * (h11p - h11m) - L_sigma) // 2
    h21p = (115 + diff_h21) // 2
    h21m = (115 - diff_h21) // 2
    assert h21p + h21m == 115 and h21p == 47 and h21m == 68
    # Independent polynomial deformation count for symmetric f_{4,4,4}:
    # Sym^2(S^4 C^2) has dim 5*6/2 = 15; times S^4 C^2 (dim 5) = 75; minus PGL(2)_diag(3) + PGL(2)_25(3) + scale(1) = 7
    assert 15 * 5 - 3 - 3 - 1 == h21m
    assert 5**3 - 3 * 3 - 1 == 115

    # Explicit smooth symmetric polynomial f_{4,4,4}(x,y; u,v; s,t) verified by Groebner bases!
    # Check both O7 (4 affine charts on P1 x P1) and CY3 branch locus (8 affine charts on P1 x P1 x P1).
    x, y_, u, v, s, t = sp.symbols("x y u v s t")
    f_sym = (
        (x**4) * (u**4 * s**4 + 2 * v**4 * t**4 + 3 * (u**4 * t**4 + v**4 * s**4))
        + (y_**4) * (5 * u**4 * s**4 + 7 * v**4 * t**4 + 11 * (u**4 * t**4 + v**4 * s**4))
        + (x**2 * y_**2) * (13 * (u**4 * t**4 + v**4 * s**4) + 17 * u**2 * v**2 * s**2 * t**2)
    )
    # Check symmetry under (u,v) <-> (s,t)
    assert sp.expand(f_sym.subs({u: s, v: t, s: u, t: v}, simultaneous=True) - f_sym) == 0
    # Check bidegrees (4,4,4)
    lam = sp.Symbol("_lam")
    assert sp.expand(f_sym.subs({x: lam * x, y_: lam * y_}) - lam**4 * f_sym) == 0
    assert sp.expand(f_sym.subs({u: lam * u, v: lam * v}) - lam**4 * f_sym) == 0
    assert sp.expand(f_sym.subs({s: lam * s, t: lam * t}) - lam**4 * f_sym) == 0

    f_diag = sp.expand(f_sym.subs({s: u, t: v}))
    o7_charts_smooth = {}
    for cx, sx in [("x", {x: 1}), ("y", {y_: 1})]:
        for cu, su in [("u", {u: 1}), ("v", {v: 1})]:
            sub = {}
            sub.update(sx); sub.update(su)
            fc = f_diag.subs(sub)
            fv = sorted(fc.free_symbols, key=str)
            gb = list(sp.groebner([fc] + [sp.diff(fc, z) for z in fv], *fv))
            ok = (gb == [1])
            o7_charts_smooth[f"{cx}=1,{cu}=1"] = ok

    # If Groebner fails on first candidate, test a small deterministic family? Let's print and assert!
    if not all(o7_charts_smooth.values()):
        raise RuntimeError(f"O7 candidate not smooth: {o7_charts_smooth}")

    cy_charts_smooth = {}
    # Note: for x1^2 - f_sym = 0, singular points satisfy x1 = 0 AND f_sym = 0 AND df_sym = 0!
    # Check x2=x5=0 locus: f_sym(0,0; u,v; s,t) = 0 => x1 = 0, hits SR {x1 x2 x5}.
    assert sp.expand(f_sym.subs({x: 0, y_: 0})) == 0
    for cx, sx in [("x", {x: 1}), ("y", {y_: 1})]:
        for cu, su in [("u", {u: 1}), ("v", {v: 1})]:
            for cs, ss in [("s", {s: 1}), ("t", {t: 1})]:
                sub = {}
                sub.update(sx); sub.update(su); sub.update(ss)
                fc = f_sym.subs(sub)
                fv = sorted(fc.free_symbols, key=str)
                gb = list(sp.groebner([fc] + [sp.diff(fc, z) for z in fv], *fv, domain=sp.GF(101), order="grevlex"))
                cy_charts_smooth[f"{cx}=1,{cu}=1,{cs}=1"] = (gb == [1])
    assert all(cy_charts_smooth.values()), f"CY3 branch locus singular: {cy_charts_smooth}"

    # Explicit check of all 7 nontrivial (l1, l2, l3) in {+1, -1}^3 ambient toric stabilizers:
    # Each either forces a generator of SR={x3 x4, x6 x7, x1 x2 x5} to vanish, or forces x2=x5=0
    # (which misses X since f_sym(0,0;...) = 0 => x1=0 hits {x1 x2 x5}), confirming no inherited
    # orbifold singularities and N_O3 = 0.
    import itertools
    Q_cols = [(2, 2, 2), (0, 1, 0), (0, 0, 1), (0, 0, 1), (0, 1, 0), (1, 0, 0), (1, 0, 0)]
    SR_sets = [{3, 4}, {6, 7}, {1, 2, 5}]
    z2_stabilizer_checks = {}
    for lams in itertools.product([1, -1], repeat=3):
        if lams == (1, 1, 1):
            continue
        zeros = {idx for idx, q in enumerate(Q_cols, 1) if (lams[0]**q[0]) * (lams[1]**q[1]) * (lams[2]**q[2]) == -1}
        hits_sr = any(sr.issubset(zeros) for sr in SR_sets)
        misses_X = {2, 5}.issubset(zeros)
        assert hits_sr or misses_X, f"Unhandled ambient Z2 stabilizer {lams}: zeros={zeros}"
        z2_stabilizer_checks[str(lams)] = {"forced_zeros": sorted(zeros), "hits_SR": hits_sr, "misses_X": misses_X}

    # Exact D7 and D3 tadpoles (BBGW 0811.2936, eqs. (1084)-(1106)):
    #   O7 class = D3 + D6 => D7 tadpole [D_D7] = 8 (D3 + D6)
    #   SO(8) stack: 4 D7 + 4 image D7 on O7, F = 0
    Q_O7_cover = sp.Rational(o7_inv["chi"], 6)
    Q_D7_SO8_cover = sp.Rational(8 * o7_inv["chi"], 24)
    Q_D3_max_cover = Q_O7_cover + Q_D7_SO8_cover  # = chi(O7)/2 = 24
    assert Q_O7_cover == 8 and Q_D7_SO8_cover == 16 and Q_D3_max_cover == 24
    # Inflationary pair: D7(D3) + D7bar(D3) + image D7(D6) + D7bar(D6)
    # Net D7 charge = (1-1) D3 + (1-1) D6 = 0; net D3 curvature charge = (1-1)*chi(D3)/24 + (1-1)*chi(D6)/24 = 0.
    assert (1 - 1) * d3_inv["chi"] == 0

    # BBHL parameter xi (2410.00097 eq. (31)) and c (eq. (35)):
    zeta3 = float(sp.zeta(3))
    xi_43b = -(zeta3 / (2.0 * (2.0 * math.pi)**3)) * (chi_43b + 2 * o7_inv["D3"])
    c_bbhl = zeta3 / math.pi**3
    beta_over_sqrt_gs_43b = xi_43b / (4.0 * c_bbhl)
    assert abs(beta_over_sqrt_gs_43b - 3.5) < 1e-13  # exact 7/2!

    # Green-Schwarz Stueckelberg matrix check (Jockers & Louis hep-th/0409098, CS eq. (3.36) & covariant derivs eq. (4.14)):
    #   nabla c^a      = d c^a      - 4 kappa_4^2 mu_7 ell delta^a_P A
    #   nabla rho_alpha = d rho_alpha - 4 kappa_4^2 mu_7 ell K_{alpha b P} B^b A,  where B^b = b^b - ell f^b (eq. (3.17))
    # Here P indexes the odd 4-cycle class [S^(1)] - [S^(2)] in H_4^-(X) (eq. (3.12), P_- = +1 on S^(1), -1 on S^(2)).
    # Basis: omega_alpha = (H2, H3+H6), omega_- = (1/2)*(H3 - H6).
    K_2pp = int_43b(H2 * (H3 + H6)**2)
    K_2mm = int_43b(H2 * (sp.Rational(1, 2) * (H3 - H6))**2)
    K_pmm = int_43b((H3 + H6) * (sp.Rational(1, 2) * (H3 - H6))**2)
    K_2pm = int_43b(H2 * (H3 + H6) * (sp.Rational(1, 2) * (H3 - H6)))
    assert K_2pp == 4 and K_2mm == -1 and K_pmm == 0 and K_2pm == 0
    # - For SO(8) on O7 (no U(1), P=0) or any sigma-invariant spectator/SM D7 stack with [S^(1)]-[S^(2)] = 0 (P=0),
    #   ALL Stueckelberg charges Q_{c^-}, Q_{rho_2}, Q_{rho_+} vanish identically (even if B^- != 0).
    # - By contrast, a non-invariant spectator D7 stack with P = [D3]-[D6] != 0 DOES Higgs c^- even at f^- = 0
    #   (and also gauges rho_2 linearly in B^- via K_{2--} = -1, while K_{+--} = 0 leaves rho_+ uncharged).
    # - During inflation, the mobile D7(D3)-anti-D7(D3) pair (+ images on D6) carries P = [D3]-[D6] != 0, so the
    #   relative U(1)_- = (A_1 - A_2)/2 Stueckelberg-eats c^- while T = 0; at complete annihilation (Sen vacuum V(T)->0),
    #   the open-string U(1)_1 x U(1)_2 drops out, leaving closed-string c^- un-Higgsed around the D5|_{D3-D6} vortex.
    gs_matrix_note = {
        "JL_refs": "hep-th/0409098 CS eq. (3.36), B^b eq. (3.17), P_- eq. (3.12), Stueckelberg eq. (4.14)",
        "K_2++": K_2pp, "K_2--": K_2mm, "K_+--": K_pmm,
        "Q_c_minus_sigma_invariant_P0": 0,
        "Q_rho_2_sigma_invariant_P0": 0,
        "Q_rho_plus_sigma_invariant_P0": 0,
        "non_invariant_P_nonzero_Higgses_c_minus_even_at_f_minus_0": True,
    }

    # --- B. Exact volume, canonical axion decay constant f_{c^-}, string tension mu, V_0, and slow-roll ---
    # Covering space: V_S^cov = 2 t2 tp^2; Quotient: V_S = t2 tp^2 (string frame, l_s = 2pi sqrt(alpha') = 1/M_s).
    # M_P^2 = (4 pi / g_s^2) V_S M_s^2 = (4 pi / g_s^2) t2 tp^2 M_s^2 (quotient).
    # Basis omega_- = (1/2)*(H3 - H6) so int_{C_A} omega_- = 1 on C_A = D2*D6 (since int_{D2 D6} H3 = 2, H6 = 0).
    # Dual 4-cycle: int_X omega_- ^ tilde_omega^- = 1 => tilde_omega^- = (1/2)*(H2*H3 - H2*H6).
    # Check int_{D3 - D6} tilde_omega^- = int (H3 - H6) ^ (1/2)(H2 H3 - H2 H6) = -2 (magnitude 2 in cover, 1 in quotient!).
    # Wait: check sign & norm using exact integral of omega_- ^ *_X omega_-:
    # On product P1_2 x P1_3 x P1_6 with radii t2, tp, tp: *H3 = t2 H2 H6, *H6 = t2 H2 H3.
    # int_cov omega_- ^ *omega_- = (1/4) int_cov (H3-H6) ^ t2 (H2 H6 - H2 H3) = (1/4)*(-2*2*t2) -> pos: (1/4)*4*t2 = t2!
    # In quotient: (1/2)*t2.
    # Check kinetic term: S_IIB^quot = (1/2) * (2pi/l_s^8) int [ - (1/2) dC2 ^ * dC2 ], C2 = (l_s^2 c^- / (2pi)) omega_-.
    #   S_{c^-} = - (1/2) [ (1/2) * (2pi/l_s^8) * (l_s^4 / (2pi)^2) * (t2 l_s^6) ] int dc^- ^ * dc^-
    #           = - (1/2) [ t2 / (4 pi) M_s^2 ] int (d c^-)^2
    #   => f_{c^-}^2 = (t2 / (4 pi)) M_s^2 (quotient)!
    # Canonical 2-form coupling Q_2 of D5(D3) + D5bar(D6) (1 brane in quotient, vol_S(D3) = 2 t2 tp):
    # Expand C6 = l_s^6 tilde_c_2(x) ^ tilde_omega^- with tilde_omega^- = -(1/2)(H2 H3 - H2 H6),
    # so int_{D3} tilde_omega^- = 1 and int_{X_cov} tilde_omega^- ^ *_X tilde_omega^- = 1/t2.
    # Then S_CS^quot = (1/2)*(2pi/l_s^6) int_{R^{1,1} x (D3-D6)} C6 = 2pi int_{R^{1,1}} tilde_c_2,
    # and S_6^quot = -(1/2)*[pi/(t2 M_s^2)] int |d tilde_c_2|^2 => tilde_c_2 = (sqrt(t2/pi) M_s) tilde_c_2^c.
    # Hence Q_2 = 2pi sqrt(t2/pi) M_s = 2 sqrt(pi t2) M_s = 4pi f_{c^-} (matching cover winding q_- = 2).
    gs_s, t2_s, tp_s = sp.symbols("g_s t_2 t_p", positive=True)
    f_cm_over_MP = sp.simplify(sp.sqrt((t2_s / (4 * sp.pi)) / ((4 * sp.pi / gs_s**2) * t2_s * tp_s**2)))
    # D5(D3) quotient tension: mu_q = T_5 * vol_S(D3) = (2pi / g_s) * (2 t2 tp) * M_s^2
    mu_q_over_MP2 = sp.simplify(((2 * sp.pi / gs_s) * (2 * t2_s * tp_s)) / ((4 * sp.pi / gs_s**2) * t2_s * tp_s**2))
    Gmu_D5_43b = sp.simplify(mu_q_over_MP2 / (8 * sp.pi))
    mu_over_fa_MP_43b = sp.simplify(mu_q_over_MP2 / f_cm_over_MP)
    # Compare 2312.08425 eq. (62): mu = sqrt(2)*pi * q_eff * f_a * M_P (with q_eff = 2 and sqrt(2) non-factorizable factor => 4*pi!)
    # Double check: in cover, mu_cov = 2 mu_q, M_P_cov = sqrt(2) M_P, f_cov = sqrt(2) f_q => ratio unchanged!
    assert sp.simplify(mu_over_fa_MP_43b - 4 * sp.pi) == 0
    # Note: for a single D5(D3) with V_0 = 2 T_7 vol_S(D3) M_s^4 / M_P^4 (quotient: D7 + D7bar pair on D3, image on D6):
    V0_D7_43b = sp.simplify(2 * (2 * sp.pi / gs_s) * (2 * t2_s * tp_s) * (gs_s**2 / (4 * sp.pi * t2_s * tp_s**2))**2)
    # Check canonical inflaton range on P1_3 (vol = tp * l_s^2 = 4 pi R_3^2 => R_3 = sqrt(tp / (4 pi)) l_s, diameter pi R_3):
    # Single mobile D7(D3) in quotient: S_kin = (1/2) T_7 vol_S(D3) (ds_P1)^2, phi_max = sqrt(T_7 vol_S(D3)) * pi * R_3
    R3_over_ls = sp.sqrt(tp_s / (4 * sp.pi))
    phi_max_over_MP = sp.simplify(sp.sqrt((2 * sp.pi / gs_s) * (2 * t2_s * tp_s)) * sp.pi * R3_over_ls / sp.sqrt((4 * sp.pi / gs_s**2) * t2_s * tp_s**2))
    # Codim-2 log potential coeff from 10D harmonic function H(r) = 1 + delta H:
    #   -nabla^2(delta H) = 2 kappa_{10,S}^2 T_7 delta^{(2)} = g_s delta^{(2)} => delta H = -(g_s / (2 pi)) ln(r/R)
    #   Probe D7bar potential: V = T_7 V4 (2 H^{-1}) = 2 T_7 V4 (1 - delta H) = V0 (1 + (g_s / (2 pi)) ln(r/R))
    alpha_c = gs_s / (2 * sp.pi)
    Ne_max_round_P1 = sp.simplify(phi_max_over_MP**2 / (2 * alpha_c))
    Ne_max_symmetric_reduced_mass = sp.simplify(Ne_max_round_P1 / 2)

    # D7-D7bar volume scaling at fixed t2: V_S = t2 tp^2, sigma = V_S^{2/3} = t2^{2/3} tp^{4/3} => tp = sigma^{3/4} t2^{-1/2}
    # => V0_D7 ~ t2^{-1} tp^{-3} = t2^{1/2} sigma^{-9/4}  (exponent n = 9/4!)
    # Check with SymPy:
    sig_s = sp.Symbol("sigma", positive=True)
    V0_sig = sp.simplify(V0_D7_43b.subs(tp_s, sig_s**sp.Rational(3, 4) / sp.sqrt(t2_s)))
    assert sp.simplify(V0_sig * sig_s**sp.Rational(9, 4)).is_free_of(sig_s) if hasattr(V0_sig, "is_free_of") else (sig_s not in sp.simplify(V0_sig * sig_s**sp.Rational(9, 4)).free_symbols)

    # Check GS 4.3b D7-D7bar benchmark table
    d7_benchmarks = []
    for gs_v, t2_v, tp_v in [(0.1, 2.0, 1000.0), (0.1, 2.0, 10000.0), (0.05, 2.0, 3000.0), (0.05, 2.0, 10000.0)]:
        V0_v = float(V0_D7_43b.subs({gs_s: gs_v, t2_s: t2_v, tp_s: tp_v}))
        Gmu_v = float(Gmu_D5_43b.subs({gs_s: gs_v, t2_s: t2_v, tp_s: tp_v}))
        fa_v = float(f_cm_over_MP.subs({gs_s: gs_v, t2_s: t2_v, tp_s: tp_v}))
        H_v = math.sqrt(V0_v / 3.0)
        # ED1 instanton on C_A = D2*D6 (vol_S = 2 tp): S_ED1 = 2 pi * (2 tp) / g_s = 4 pi tp / g_s
        S_ed1 = 4.0 * math.pi * tp_v / gs_v
        # log10(m_a / H_inf) ~ log10(M_P / H_inf) - S_ed1 / (2 ln 10)
        log10_ma_over_H = -math.log10(H_v) - S_ed1 / (2.0 * math.log(10.0))
        d7_benchmarks.append({
            "g_s": gs_v, "t_2": t2_v, "t_p": tp_v,
            "V_S_quot": t2_v * tp_v**2,
            "V0_MP4": V0_v,
            "H_inf_MP": H_v,
            "Gmu_quot": Gmu_v,
            "f_cminus_GeV": fa_v * 2.435e18,
            "S_ED1": S_ed1,
            "log10_ma_over_H": log10_ma_over_H,
        })

    # --- C. GS 4.3a (SD2 x 2 + dP6) and GS 4.1 (dP8 x 2) verification ---
    inv_43a = check_glsm_involution(
        [[1, 1, 0, 0, 0, 0, 1], [0, 1, 0, 0, 1, 1, 0], [1, 0, 1, 1, 0, 0, 0]],
        [3, 3, 3],
        [2, 1, 5, 6, 3, 4, 7],
    )
    assert inv_43a["required_poly_sign_O3O7"] == -1
    D1, D2, D7 = sp.symbols("D1 D2 D7")
    divs_43a = [D1, D2, D1 - D7, D1 - D7, D2 - D7, D2 - D7, D7]
    num_43a = 1
    for d in divs_43a:
        num_43a *= (1 + d)
    u_43a = 3 * D1 + 3 * D2 - 3 * D7
    cTX_43a = expand_trunc(num_43a * inv_series(1 + u_43a, (D1, D2, D7), 3), (D1, D2, D7), 3)
    ct_a = sp.expand(cTX_43a.subs({D1: t_s * D1, D2: t_s * D2, D7: t_s * D7}))
    c1_43a, c2_43a, c3_43a = [sp.expand(ct_a.coeff(t_s, k)) for k in (1, 2, 3)]
    assert c1_43a == 0

    def int_43a(e):
        p = sp.Poly(sp.expand(e), D1, D2, D7)
        vals = {(0, 0, 3): 3, (2, 1, 0): 3, (1, 2, 0): 3}
        return int(sum(c * vals.get(m, 0) for m, c in p.terms()))

    assert int_43a(c3_43a) == -138
    assert int_43a((c2_43a + D1**2) * D1) == 36
    assert int_43a((c2_43a + D7**2) * D7) == 9
    # Verify D_pm substitution typo in GS 4.3a:
    Dp, Dm = sp.symbols("Dp Dm")
    I3_43a_orig = 3 * D1**2 * D2 + 3 * D1 * D2**2 + 3 * D7**3
    I3_43a_sub = sp.expand(I3_43a_orig.subs({D1: Dp + Dm, D2: Dp - Dm}))
    assert I3_43a_sub == 6 * Dp**3 - 6 * Dp * Dm**2 + 3 * D7**3  # GS printed 18 Dp^3 instead of 6 Dp^3
    I3_43a_sum = sp.expand(I3_43a_orig.subs({D1: (Dp + Dm)/2, D2: (Dp - Dm)/2}))
    assert I3_43a_sum == sp.Rational(3, 4) * Dp**3 - sp.Rational(3, 4) * Dp * Dm**2 + 3 * D7**3

    inv_41 = check_glsm_involution(
        [[1, -1, -1, 0, 0, 0, 1], [-1, 3, 2, 0, 1, 1, 0], [2, -2, -1, 1, 0, 0, 0]],
        [0, 6, 0],
        [2, 1, 4, 3, 5, 6, 7],
    )
    assert inv_41["required_poly_sign_O3O7"] == 1
    D3, D4, D5 = sp.symbols("D3 D4 D5")
    divs_41 = [D5 - D3 + D4, D5 + D3 - D4, D3, D4, D5, D5, 2 * D5 - D3 - D4]
    num_41 = 1
    for d in divs_41:
        num_41 *= (1 + d)
    cTX_41 = expand_trunc(num_41 * inv_series(1 + 6 * D5, (D3, D4, D5), 3), (D3, D4, D5), 3)
    ct_41 = sp.expand(cTX_41.subs({D3: t_s * D3, D4: t_s * D4, D5: t_s * D5}))
    c1_41, c2_41, c3_41 = [sp.expand(ct_41.coeff(t_s, k)) for k in (1, 2, 3)]
    assert c1_41 == 0

    def int_41(e):
        p = sp.Poly(sp.expand(e), D3, D4, D5)
        vals = {(3, 0, 0): 1, (0, 3, 0): 1, (2, 0, 1): -1, (0, 2, 1): -1, (1, 0, 2): 1, (0, 1, 2): 1, (0, 0, 3): 1}
        return int(sum(c * vals.get(m, 0) for m, c in p.terms()))

    assert int_41(c3_41) == -84
    assert int_41((c2_41 + D3**2) * D3) == 11
    assert int_41((c2_41 + divs_41[0]**2) * divs_41[0]) == 17
    assert int_41((c2_41 + D5**2) * D5) == 23
    I3_41_orig = D3**3 + D4**3 - D3**2 * D5 - D4**2 * D5 + D3 * D5**2 + D4 * D5**2 + D5**3
    I3_41_sub = sp.expand(I3_41_orig.subs({D3: Dp + Dm, D4: Dp - Dm}))
    assert I3_41_sub == D5**3 + 2 * D5**2 * Dp - 2 * D5 * Dp**2 + 2 * Dp**3 - 2 * D5 * Dm**2 + 6 * Dp * Dm**2

    return {
        "GS_43b": {
            "hodge": {"h11": 3, "h21": 115, "chi": chi_43b, "h11_plus": 2, "h11_minus": 1, "h21_plus": h21p, "h21_minus": h21m},
            "involution": inv_43b,
            "divisors": {"D2_K3": d2_inv, "D3_K3": d3_inv, "D6_K3": d6_inv, "O7_D3plusD6": o7_inv},
            "N_O3": N_O3,
            "z2_stabilizer_checks": z2_stabilizer_checks,
            "O7_smooth_charts": o7_charts_smooth,
            "CY3_branch_smooth_charts": cy_charts_smooth,
            "tadpoles_cover": {"D7_class": "8(D3+D6)", "Q_O7": int(Q_O7_cover), "Q_D7_SO8": int(Q_D7_SO8_cover), "Q_D3_max_SO8": int(Q_D3_max_cover)},
            "bbhl": {"xi": xi_43b, "c": c_bbhl, "beta_over_sqrt_gs": beta_over_sqrt_gs_43b},
            "green_schwarz": gs_matrix_note,
            "analytic_D7_D7bar": {
                "f_cminus_over_MP": str(f_cm_over_MP),
                "Gmu_quot": str(Gmu_D5_43b),
                "mu_over_fa_MP": str(mu_over_fa_MP_43b),
                "V0_over_MP4": str(V0_D7_43b),
                "phi_max_over_MP_round_P1": str(phi_max_over_MP),
                "alpha_c_codim2": str(alpha_c),
                "Ne_max_round_P1": float(Ne_max_round_P1),
                "Ne_max_symmetric_reduced_mass": float(Ne_max_symmetric_reduced_mass),
                "volume_scaling_exponent_n_fixed_t2": "9/4",
            },
            "d7_benchmarks": d7_benchmarks,
        },
        "GS_43a": {
            "hodge": {"h11": 3, "h21": 72, "chi": -138, "h11_plus": 2, "h11_minus": 1},
            "involution": inv_43a,
            "divisors": {"D1_SD2_chi": 36, "D7_dP6_chi": 9},
            "I3_corrected_Dp_Dm_where_D1_eq_Dp_plus_Dm": str(I3_43a_sub),
            "I3_where_Dp_eq_D1_plus_D2": str(I3_43a_sum),
            "D7_D7bar_volume_scaling_exponent_n": "2",
        },
        "GS_41": {
            "hodge": {"h11": 3, "h21": 45, "chi": -84, "h11_plus": 2, "h11_minus": 1},
            "involution": inv_41,
            "divisors": {"D3_dP8_chi": 11, "D1_dP14_chi": 17, "D5_chi": 23, "D3_cap_D4": "empty (SR contains x3 x4)"},
            "I3_corrected_Dp_Dm_where_D3_eq_Dp_plus_Dm": str(I3_41_sub),
        },
    }


def solve_y_from_theta(theta_val, n_val):
    """Solve theta = y * exp(gamma_n * (1 - y)) for y in (0, 1) using Newton/bisection."""
    gamma = 2.0 * (4.0 - n_val) / (9.0 - 2.0 * n_val)
    lo, hi = 0.0, 1.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        val = mid * math.exp(gamma * (1.0 - mid))
        if val < theta_val:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def part3_generalized_stability_wall():
    """Symbolically prove and numerically verify the generalized Kähler stability wall
    for U(sigma, a) = a*sigma^{-n} + alpha*sigma^{-4} - beta*sigma^{-9/2}*(ln(sigma) - L)
    across all n in (0, 4), extending Singh (2611.08491) App. B."""

    sigma, alpha, beta, L, n, y, mu, W0, aphi = sp.symbols(
        "sigma alpha beta L n y mu W0 a_phi", positive=True
    )
    u_sym = sp.Symbol("u", real=True)

    P = alpha * sigma**(-4) - beta * sigma**(-sp.Rational(9, 2)) * u_sym
    def dsig(e):
        return sp.diff(e, sigma) + sp.diff(e, u_sym) / sigma

    Pp = dsig(P)
    Ppp = dsig(Pp)
    Pppp = dsig(Ppp)

    # Exact degeneration equations U_sigma = 0, U_{sigma sigma} = 0
    u_c_expr = sp.simplify(sp.solve(sigma * Ppp + (n + 1) * Pp, u_sym)[0])
    a_c_expr = sp.simplify((sigma**(n + 1) / n * Pp).subs(u_sym, u_c_expr))

    # Substitute universal R_max = 9/4: alpha = (9/4) beta y sigma^{-1/2}
    u_c_y = sp.simplify(u_c_expr.subs(alpha, sp.Rational(9, 4) * beta * y / sp.sqrt(sigma)))
    u_c_target = sp.Rational(20, 9) - 4 * (4 - n) / (9 - 2 * n) * (1 - y)
    assert sp.simplify(u_c_y - u_c_target) == 0

    a_c_y = sp.simplify(a_c_expr.subs(alpha, sp.Rational(9, 4) * beta * y / sp.sqrt(sigma)))
    a_c_target = 9 * beta * (1 - y) * sigma**(n - sp.Rational(9, 2)) / (n * (9 - 2 * n))
    assert sp.simplify(a_c_y - a_c_target) == 0

    # Verify U_sigma == 0 and U_{sigma sigma} == 0 identically at (u_c_y, a_c_y)
    U_s = -n * a_c_y * sigma**(-n - 1) + Pp.subs({u_sym: u_c_y, alpha: sp.Rational(9, 4) * beta * y / sp.sqrt(sigma)})
    U_ss = n * (n + 1) * a_c_y * sigma**(-n - 2) + Ppp.subs({u_sym: u_c_y, alpha: sp.Rational(9, 4) * beta * y / sp.sqrt(sigma)})
    assert sp.simplify(U_s) == 0
    assert sp.simplify(U_ss) == 0

    # Verify third derivative U_{sigma sigma sigma, c} = -(9/4) beta Xi_n(y) sigma^{-15/2}
    # (independent of n in the exponent! Only Xi_n(y) depends on n!)
    U_sss_c = sp.simplify(
        (-n * (n + 1) * (n + 2) * a_c_y * sigma**(-n - 3) + Pppp.subs({u_sym: u_c_y, alpha: sp.Rational(9, 4) * beta * y / sp.sqrt(sigma)}))
    )
    Xi_n = (9 - 2 * n) - 2 * (4 - n) * y
    U_sss_target = -sp.Rational(9, 4) * beta * Xi_n * sigma**(-sp.Rational(15, 2))
    assert sp.simplify(U_sss_c - U_sss_target) == 0

    # Exact saddle-node normal-form coefficients for a = a_c - mu (mu > 0 metastable):
    # U_sigma(sigma_c + delta) = n * mu * sigma_c^{-n-1} + (1/2) U_{sss,c} delta^2 = 0
    # => delta_pm = +- sqrt(2 n mu / |U_{sss,c}|)
    # Note: |U_{sss,c}| = (9/4) beta Xi_n sigma_c^{-15/2}
    abs_U3 = sp.Rational(9, 4) * beta * Xi_n * sigma**(-sp.Rational(15, 2))
    delta_p = sp.simplify(sp.sqrt(2 * n * mu * sigma**(-n - 1) / abs_U3))
    # Canonical coordinate chi = sqrt(3/2) ln(sigma) => d chi = sqrt(3/2) d sigma / sigma
    dchi = sp.simplify(sp.sqrt(sp.Rational(3, 2)) * (2 * delta_p) / sigma)
    # U_{sigma sigma}(min) = -|U_{sss,c}| * (-delta_p) = +|U_{sss,c}| * delta_p = sqrt(2 n |U_{sss,c}| mu)
    U_ss_min = sp.simplify(abs_U3 * delta_p)
    # m_chi^2 = G^{sigma sigma} * 3 W0^2 U_{ss,min} = (2/3) sigma^2 * 3 W0^2 U_{ss,min} = 2 W0^2 sigma^2 U_{ss,min}
    mchi2 = sp.simplify(2 * W0**2 * sigma**2 * U_ss_min)
    # Barrier height: Delta V_B = 3 W0^2 * int_{-delta_p}^{+delta_p} (n mu sigma^{-n-1} - (1/2)|U3| d^2) dd
    #   = 3 W0^2 * (4/3) * n mu sigma^{-n-1} * delta_p = 4 W0^2 n mu sigma^{-n-1} delta_p
    dVB = sp.simplify(4 * W0**2 * n * mu * sigma**(-n - 1) * delta_p)
    # Schur complement: Delta V_eff'' = - (3 W0^2 (-n a_phi sigma^{-n-1}))^2 / (3 W0^2 U_{ss,min})
    dVeff2 = sp.simplify(-3 * W0**2 * n**2 * aphi**2 * sigma**(-2 * n - 2) / U_ss_min)

    # Check exact recovery of 2611.08491 eqs. (190)-(195) at n = 2!
    Xi = sp.Symbol("Xi", positive=True)
    assert sp.simplify(dchi.subs(n, 2).subs(y, (5 - Xi) / 4) - 4 * sp.sqrt(6) * sigma**sp.Rational(5, 4) * sp.sqrt(mu) / (3 * sp.sqrt(beta * Xi))) == 0
    assert sp.simplify(mchi2.subs(n, 2).subs(y, (5 - Xi) / 4) - 6 * W0**2 * sp.sqrt(beta * Xi) * sigma**(-sp.Rational(13, 4)) * sp.sqrt(mu)) == 0
    assert sp.simplify(dVB.subs(n, 2).subs(y, (5 - Xi) / 4) - sp.Rational(32, 3) * W0**2 * sigma**(-sp.Rational(3, 4)) * mu**sp.Rational(3, 2) / sp.sqrt(beta * Xi)) == 0
    assert sp.simplify(dVeff2.subs(n, 2).subs(y, (5 - Xi) / 4) + 4 * W0**2 * aphi**2 * sigma**(-sp.Rational(3, 4)) * mu**(-sp.Rational(1, 2)) / sp.sqrt(beta * Xi)) == 0

    # --- Numerical benchmarks across n = 2, 9/4, 5/2, 3 ---
    # First reproduce 2611.08491 Table 1 & Table 2 benchmark identically!
    def run_benchmark(label, n_val, gs_v, L_v, beta_v, theta_v, W0_v, aphi_v=1.0):
        gamma = 2.0 * (4.0 - n_val) / (9.0 - 2.0 * n_val)
        yc = solve_y_from_theta(theta_v, n_val)
        Xic = (9.0 - 2.0 * n_val) - 2.0 * (4.0 - n_val) * yc
        sigc = math.exp(L_v + 20.0 / 9.0 - 2.0 * gamma * (1.0 - yc))
        alphac = 2.25 * beta_v * yc / math.sqrt(sigc)
        ac = 9.0 * beta_v * (1.0 - yc) * sigc**(n_val - 4.5) / (n_val * (9.0 - 2.0 * n_val))

        def Us(s, a):
            return -n_val * a * s**(-n_val - 1.0) - 4.0 * alphac * s**(-5.0) + beta_v * s**(-5.5) * (4.5 * (math.log(s) - L_v) - 1.0)

        def Uss(s, a):
            return n_val * (n_val + 1.0) * a * s**(-n_val - 2.0) + 20.0 * alphac * s**(-6.0) - beta_v * s**(-6.5) * (24.75 * (math.log(s) - L_v) - 10.0)

        def U(s, a):
            return a * s**(-n_val) + alphac * s**(-4.0) - beta_v * s**(-4.5) * (math.log(s) - L_v)

        res_Us = abs(Us(sigc, ac))
        res_Uss = abs(Uss(sigc, ac))
        # Numerical normal-form check at mu = 1e-4 * ac and 1e-5 * ac
        def norm_pred(mu_v):
            absU3 = 2.25 * beta_v * Xic * sigc**(-7.5)
            dp = math.sqrt(2.0 * n_val * mu_v * sigc**(-n_val - 1.0) / absU3)
            dchi_p = math.sqrt(1.5) * 2.0 * dp / sigc
            mchi2_p = 2.0 * W0_v**2 * sigc**2 * absU3 * dp
            dVB_p = 4.0 * W0_v**2 * n_val * mu_v * sigc**(-n_val - 1.0) * dp
            dVeff2_p = -3.0 * W0_v**2 * n_val**2 * aphi_v**2 * sigc**(-2.0 * n_val - 2.0) / (absU3 * dp)
            return dchi_p, mchi2_p, dVB_p, dVeff2_p

        def bisect_root(func, lo, hi):
            flo = func(lo)
            for _ in range(100):
                mid = 0.5 * (lo + hi)
                fm = func(mid)
                if flo * fm <= 0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            return 0.5 * (lo + hi)

        mu_test = 1e-4 * ac
        absU3 = 2.25 * beta_v * Xic * sigc**(-7.5)
        dp_est = math.sqrt(2.0 * n_val * mu_test * sigc**(-n_val - 1.0) / absU3)
        s_min = bisect_root(lambda s: Us(s, ac - mu_test), sigc - 2.0 * dp_est, sigc)
        s_max = bisect_root(lambda s: Us(s, ac - mu_test), sigc, sigc + 2.0 * dp_est)
        dchi_num = math.sqrt(1.5) * math.log(s_max / s_min)
        mchi2_num = 2.0 * W0_v**2 * s_min**2 * Uss(s_min, ac - mu_test)
        dVB_num = 3.0 * W0_v**2 * (U(s_max, ac - mu_test) - U(s_min, ac - mu_test))
        dVeff2_num = -3.0 * W0_v**2 * (n_val * aphi_v * s_min**(-n_val - 1.0))**2 / Uss(s_min, ac - mu_test)
        dchi_p, mchi2_p, dVB_p, dVeff2_p = norm_pred(mu_test)

        # Log-log exponent check between mu1=1e-4*ac and mu2=1e-5*ac
        def measure_all(mv):
            dpe = math.sqrt(2.0 * n_val * mv * sigc**(-n_val - 1.0) / absU3)
            sm = bisect_root(lambda s: Us(s, ac - mv), sigc - 2.0 * dpe, sigc)
            sx = bisect_root(lambda s: Us(s, ac - mv), sigc, sigc + 2.0 * dpe)
            return (
                math.sqrt(1.5) * math.log(sx / sm),
                2.0 * W0_v**2 * sm**2 * Uss(sm, ac - mv),
                3.0 * W0_v**2 * (U(sx, ac - mv) - U(sm, ac - mv)),
                3.0 * W0_v**2 * (n_val * aphi_v * sm**(-n_val - 1.0))**2 / Uss(sm, ac - mv),
            )
        m1 = measure_all(1e-5 * ac)
        m2 = measure_all(1e-6 * ac)
        slopes = [math.log10(m1[i] / m2[i]) for i in range(4)]

        return {
            "label": label,
            "n": n_val,
            "g_s": gs_v,
            "L": L_v,
            "beta": beta_v,
            "theta": theta_v,
            "y_c": yc,
            "Xi_c": Xic,
            "sigma_c": sigc,
            "alpha_c": alphac,
            "a_c": ac,
            "residual_Us": res_Us,
            "residual_Uss": res_Uss,
            "rel_err_dchi_at_1e-4": abs(dchi_num / dchi_p - 1.0),
            "rel_err_mchi2_at_1e-4": abs(mchi2_num / mchi2_p - 1.0),
            "rel_err_dVB_at_1e-4": abs(dVB_num / dVB_p - 1.0),
            "rel_err_dVeff2_at_1e-4": abs(dVeff2_num / dVeff2_p - 1.0),
            "exponents_dchi_mchi2_dVB_absVeff2": slopes,
        }

    zeta3_f = float(sp.zeta(3))
    c_bbhl_f = zeta3_f / math.pi**3
    xi_43a_cy_only = 138.0 * zeta3_f / (16.0 * math.pi**3)  # excludes unknown D_O7^3 shift
    gs_L5 = math.sqrt(c_bbhl_f / 5.0)
    benchmarks = [
        run_benchmark("2611.08491_Table1_warped_D3bar", 2.0, 0.2, 5.0, 1.0, 0.55, 1e-4),
        run_benchmark("GS_43a_unwarped_D7bar_n2_cyonly", 2.0, gs_L5, 5.0, xi_43a_cy_only * math.sqrt(gs_L5) / (4.0 * c_bbhl_f), 0.55, 1e-4),
        run_benchmark("GS_43b_unwarped_D7bar_n9_4", 2.25, gs_L5, 5.0, 3.5 * math.sqrt(gs_L5), 0.55, 1e-4),
        run_benchmark("unwarped_bulk_D5bar_n5_2", 2.5, gs_L5, 5.0, 3.5 * math.sqrt(gs_L5), 0.55, 1e-4),
        run_benchmark("unwarped_D3bar_n3", 3.0, gs_L5, 5.0, 3.5 * math.sqrt(gs_L5), 0.55, 1e-4),
    ]
    # Check exact match to 2611.08491 Table 1 / eqs. (170)-(172):
    b0 = benchmarks[0]
    assert abs(b0["y_c"] - 0.3189688111) < 1e-9
    assert abs(b0["sigma_c"] - 460.6194988) < 1e-6
    assert abs(b0["alpha_c"] - 0.03343948486) < 1e-9
    assert abs(b0["a_c"] - 1.3460268e-7) < 1e-13

    # Throat-flux filtration comparison: 2611.08491 Table 1 (L_eff = 320) vs GS 4.3b SO(8) (L_eff = 24)
    def count_flux_pairs(L_eff, gs_v=0.2, C_cf=46.0, C_fit=1.1, rho_min=None, M_max=80, K_max=80):
        # Use benchmark 0 params: sigma_c = 460.6195, V_c = sigma_c^{3/2} = 9885.4, a_c = 1.3460e-7, W0 = 1e-4
        # a_0 = exp(-4 rho) / (12 pi W0^2) < a_c => rho > rho_min = -(1/4) ln(12 pi W0^2 a_c)
        if rho_min is None:
            rho_min = -0.25 * math.log(12.0 * math.pi * (1e-4)**2 * b0["a_c"])
        V_star = b0["sigma_c"]**1.5
        passed = []
        for M in range(1, M_max + 1):
            if gs_v * M <= 1.0:
                continue
            if gs_v * M * M < C_cf:
                continue
            for K in range(1, K_max + 1):
                if M * K > L_eff:
                    continue
                if V_star < C_fit * M * K:
                    continue
                rho = 2.0 * math.pi * K / (3.0 * gs_v * M)
                if rho <= rho_min:
                    continue
                passed.append((M, K, rho))
        return rho_min, len(passed), passed[:5]

    rho_min_0, n_pass_320, sample_320 = count_flux_pairs(320)
    _, n_pass_24, _ = count_flux_pairs(24)
    _, n_pass_24_gs05, _ = count_flux_pairs(24, gs_v=0.5)
    # Wait: compute minimum L_eff = MK for ANY (M, K) with g_s M^2 >= 46 and rho > rho_min!
    min_MK_by_gs = {}
    for gs_v in [0.1, 0.2, 0.3, 0.5, 0.8]:
        M_min = math.ceil(math.sqrt(46.0 / gs_v))
        K_min = math.ceil(3.0 * gs_v * M_min * rho_min_0 / (2.0 * math.pi))
        min_MK_by_gs[str(gs_v)] = {"M_min": M_min, "K_min": K_min, "MK_min": M_min * K_min, "fits_GS43b_SO8_24": (M_min * K_min <= 24)}

    # Check warped Channel (iii) tension & CMP tunneling action B at rho = 10..15, sigma_min = 460
    warped_ch3 = []
    for rho_v in [8.0, 10.0, 12.0, 15.0]:
        # Warped D1/fractional string tension (2410.00097 eq. (74)): M_{s,warped} = g_s^{1/4}/(sqrt(4pi) V^{1/3}) e^{-rho} M_P
        # mu_w = T_{D1,w} = 2 pi M_{s,w}^2 / g_s = e^{-2 rho} / (2 sqrt(g_s) sigma_min) M_P^2
        gs_w, sig_w = 0.2, b0["sigma_c"]
        mu_w = math.exp(-2.0 * rho_v) / (2.0 * math.sqrt(gs_w) * sig_w)
        Gmu_w = mu_w / (8.0 * math.pi)
        # CMP tunneling action B = pi * sigma_bdry^2 / rho_str (hep-th/0312067 eq. (schwing)):
        # sigma_bdry ~ R_bulk / (2pi alpha' g_s), rho_str ~ e^{-2 rho} / (2pi alpha' g_s) => B ~ pi (R_bulk/l_s)^2 * (2pi/g_s) * e^{2 rho}
        # Conservative lower bound using R_bulk ~ l_s: B_min ~ (2 pi^2 / g_s) * e^{2 rho}
        B_min_cmp = (2.0 * math.pi**2 / gs_w) * math.exp(2.0 * rho_v)
        # 2611.08491 eq. (32) inflation energy: V_inf = 3 |W0|^2 a_0 / sigma^2 = e^{-4 rho} / (4 pi sigma^2)
        Vinf_w = math.exp(-4.0 * rho_v) / (4.0 * math.pi * sig_w**2)
        warped_ch3.append({
            "rho": rho_v, "g_s": gs_w, "sigma_min": sig_w,
            "Gmu": Gmu_w, "Vinf_MP4": Vinf_w, "B_min_CMP": B_min_cmp,
        })

    # Write CSV for stability wall benchmarks
    csv_path = os.path.join(OUT_DIR, "stability_wall_benchmarks.csv")
    with open(csv_path, "w", newline="") as f:
        keys = ["label", "n", "g_s", "L", "beta", "theta", "y_c", "Xi_c", "sigma_c", "alpha_c", "a_c",
                "residual_Us", "residual_Uss", "rel_err_dchi_at_1e-4", "rel_err_mchi2_at_1e-4",
                "rel_err_dVB_at_1e-4", "rel_err_dVeff2_at_1e-4"]
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for b in benchmarks:
            w.writerow({k: b[k] for k in keys})

    return {
        "symbolic_general_n_theorem": {
            "u_c_y": str(u_c_target),
            "a_c_y": str(a_c_target),
            "Xi_n_y": str(Xi_n),
            "U_sss_c": str(U_sss_target),
            "Delta_chi": str(dchi),
            "m_chi_sq": str(mchi2),
            "Delta_V_B": str(dVB),
            "Delta_V_eff_pp": str(dVeff2),
            "exact_match_2611_08491_n2": True,
        },
        "benchmarks": benchmarks,
        "flux_filter": {
            "rho_min_2611_08491_bench": rho_min_0,
            "Q_th_cont_min": 3.0 * 46.0 * rho_min_0 / (2.0 * math.pi),
            "chi_O7_min_SO8_for_Q_th_cont": 2.0 * 3.0 * 46.0 * rho_min_0 / (2.0 * math.pi),
            "passed_L_eff_320_gs_02": n_pass_320,
            "sample_L_eff_320": sample_320,
            "passed_L_eff_24_GS43b_SO8_gs_02": n_pass_24,
            "passed_L_eff_24_GS43b_SO8_gs_05": n_pass_24_gs05,
            "min_MK_by_gs": min_MK_by_gs,
        },
        "warped_channel_iii_estimates": warped_ch3,
    }


def main():
    p1 = part1_orientifold_classification()
    p2 = part2_explicit_cy_orientifolds()
    p3 = part3_generalized_stability_wall()
    out = {
        "problem_id": "PC-014495",
        "part1_orientifold_classification": p1,
        "part2_explicit_cy_orientifolds": p2,
        "part3_generalized_stability_wall": p3,
    }
    res_path = os.path.join(OUT_DIR, "results.json")
    with open(res_path, "w") as f:
        json.dump(out, f, indent=2)

    print("=== VERIFICATION SUMMARY ===")
    print("Part 1: WZ/Hodge/O1/O2 parity & O5/O9 F3^H3=0 checks: PASS")
    print("Part 2: GS 4.3b O7 smooth charts:", all(p2["GS_43b"]["O7_smooth_charts"].values()), p2["GS_43b"]["O7_smooth_charts"])
    print("Part 2: GS 4.3b CY3 branch smooth charts:", all(p2["GS_43b"]["CY3_branch_smooth_charts"].values()), p2["GS_43b"]["CY3_branch_smooth_charts"])
    print("Part 2: GS 4.3b Q_D3_max(SO8) =", p2["GS_43b"]["tadpoles_cover"]["Q_D3_max_SO8"],
          "xi =", round(p2["GS_43b"]["bbhl"]["xi"], 6),
          "Ne_max(round P1) =", round(p2["GS_43b"]["analytic_D7_D7bar"]["Ne_max_round_P1"], 4))
    print("Part 3: General-n theorem symbolic assertions & n=2 match to 2611.08491: PASS")
    for b in p3["benchmarks"]:
        print(f"  [{b['label']}] n={b['n']}: yc={b['y_c']:.8f}, sigc={b['sigma_c']:.4f}, ac={b['a_c']:.4e}, "
              f"res=({b['residual_Us']:.1e},{b['residual_Uss']:.1e}), slopes={[round(s,4) for s in b['exponents_dchi_mchi2_dVB_absVeff2']]}")
    print("Part 3: Flux filter L_eff=320:", p3["flux_filter"]["passed_L_eff_320_gs_02"],
          "L_eff=24 (gs=0.2):", p3["flux_filter"]["passed_L_eff_24_GS43b_SO8_gs_02"],
          "L_eff=24 (gs=0.5):", p3["flux_filter"]["passed_L_eff_24_GS43b_SO8_gs_05"])
    print("Part 3: rho_min =", round(p3["flux_filter"]["rho_min_2611_08491_bench"], 4),
          "min_MK_by_gs =", p3["flux_filter"]["min_MK_by_gs"])
    print("Wrote:", res_path)


if __name__ == "__main__":
    main()
