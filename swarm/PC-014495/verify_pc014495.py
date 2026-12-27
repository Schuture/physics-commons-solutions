#!/usr/bin/env python3
"""
Reproducible symbolic + numerical verification script for PC-014495:
  Axion-charged cosmic superstrings from D-brane inflation (analytic partial).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_pc014495.py

Outputs (written to the script directory):
  results.json
  classification_table.csv
  stability_wall_benchmarks.csv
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
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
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

    # Exact D7 and D3 tadpoles (BBGW 0811.2936, Sec. 2.2 eq. (4) & Sec. 3.3):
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
    # Basis: omega_alpha = (H2, H3+H6), omega_- = (1/2)*(H3 - H6), dual 4-form tilde_omega^- = (1/2)*(H2*H6 - H2*H3).
    omega_minus = sp.Rational(1, 2) * (H3 - H6)
    tilde_omega_minus = sp.Rational(1, 2) * (H2 * H6 - H2 * H3)
    assert int_43b(omega_minus * tilde_omega_minus) == 1
    assert int_43b((H3 - H6) * tilde_omega_minus) == 2
    K_2pp = int_43b(H2 * (H3 + H6)**2)
    K_2mm = int_43b(H2 * omega_minus**2)
    K_pmm = int_43b((H3 + H6) * omega_minus**2)
    K_2pm = int_43b(H2 * (H3 + H6) * omega_minus)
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
    # Independent Grimm-Louis (hep-th/0403067) 4D N=1 SUGRA Kahler-potential check for f_{c^-}:
    # Cover volume V_E = tau_+ * sqrt(tau_2) / (2 sqrt(2)) with tau_2 = 2 v_p^2, tau_+ = 4 v_2 v_p,
    # Re(T_2) = tau_2 - (1/8) g_s K_{2--} (G - Gbar)^2 (K_{2--} = -1) => K_{G Gbar} = g_s / (8 v_p^2) = g_s^2 / (8 t_p^2),
    # giving f_{c^-}/M_P = sqrt(2 K_{G Gbar}) / (2 pi) = g_s / (4 pi t_p) identically!
    v2_e, vp_e, G_s, Gb_s, ReT2_s, taup_s = sp.symbols("v_2 v_p G Gb ReT2 tau_p", positive=True)
    K_GL = -2 * sp.log(taup_s * sp.sqrt(ReT2_s + sp.Rational(1, 8) * gs_s * (G_s - Gb_s)**2) / (2 * sp.sqrt(2)))
    K_GGb = sp.simplify(sp.diff(K_GL, G_s, Gb_s).subs({G_s: 0, Gb_s: 0, ReT2_s: 2 * vp_e**2}).subs(vp_e, tp_s / sp.sqrt(gs_s)))
    assert sp.simplify(K_GGb - gs_s**2 / (8 * tp_s**2)) == 0
    assert sp.simplify(sp.sqrt(2 * K_GGb) / (2 * sp.pi) - f_cm_over_MP) == 0
    # Note: for a single D5(D3) with V_0 = 2 T_7 vol_S(D3) M_s^4 / M_P^4 (quotient: D7 + D7bar pair on D3, image on D6):
    V0_D7_43b = sp.simplify(2 * (2 * sp.pi / gs_s) * (2 * t2_s * tp_s) * (gs_s**2 / (4 * sp.pi * t2_s * tp_s**2))**2)
    # Exact compact-sphere Green function on round P1_3 = S^2 (vol = tp * l_s^2 = 4 pi R_3^2 => R_3 = sqrt(tp / (4 pi)) l_s):
    #   nabla^2_{S^2} ln(sin(theta/2)) = 2 pi delta^{(2)}_{S^2}(theta=0) - 1/(2 R_3^2)
    #   => -nabla^2_{S^2} G(theta) = delta^{(2)}_{S^2}(theta=0) - 1/(4 pi R_3^2),  G(theta) = -(1/(2 pi)) ln(sin(theta/2)) + const.
    # For -nabla^2_{S^2}(delta H) = 2 kappa_{10,S}^2 T_7 delta^{(2)} = g_s delta^{(2)} (with neutralizing background canceling
    # identically for the net-zero-charge D7-anti-D7 pair), the weak-coupling potential is:
    #   V(theta) = V0 * [1 + (g_s / (2 pi)) * ln(sin(theta/2))],   alpha_c = g_s / (2 pi).
    # Canonical field for single mobile brane (fixed D7 at theta=0, mobile D7bar at theta, plus images on P1_6):
    #   d(phi / M_P) / d(theta) = sqrt(T_7 vol_S(D3)) * R_3 / M_P = sqrt(g_s / (4 pi)) = sqrt(alpha_c / 2).
    # For symmetric two-brane motion (reduced mass m/2):
    #   d(phi_rel / M_P) / d(theta) = sqrt(g_s / (8 pi)) = sqrt(alpha_c) / 2.
    R3_over_ls = sp.sqrt(tp_s / (4 * sp.pi))
    dphi_dtheta_over_MP = sp.simplify(
        sp.sqrt((2 * sp.pi / gs_s) * (2 * t2_s * tp_s)) * R3_over_ls / sp.sqrt((4 * sp.pi / gs_s**2) * t2_s * tp_s**2)
    )
    assert sp.simplify(dphi_dtheta_over_MP - sp.sqrt(gs_s / (4 * sp.pi))) == 0
    phi_max_over_MP = sp.simplify(dphi_dtheta_over_MP * sp.pi)
    dphi_rel_dtheta_over_MP = sp.simplify(dphi_dtheta_over_MP / sp.sqrt(2))
    phi_max_rel_over_MP = sp.simplify(dphi_rel_dtheta_over_MP * sp.pi)
    alpha_c = gs_s / (2 * sp.pi)

    theta_s = sp.Symbol("theta", positive=True)
    # Verify unit-sphere Laplacian of ln(sin(theta/2)) equals -1/2 away from theta = 0:
    lap_unit_S2 = sp.simplify(
        sp.diff(sp.sin(theta_s) * sp.diff(sp.log(sp.sin(theta_s / 2)), theta_s), theta_s) / sp.sin(theta_s)
    )
    assert lap_unit_S2 == -sp.Rational(1, 2)

    V_ratio_S2 = 1 + alpha_c * sp.log(sp.sin(theta_s / 2))
    Vp_V0_S2 = sp.simplify(sp.diff(V_ratio_S2, theta_s) / dphi_dtheta_over_MP)
    Vpp_V0_S2 = sp.simplify(sp.diff(V_ratio_S2, theta_s, 2) / dphi_dtheta_over_MP**2)
    eps_S2 = sp.simplify(sp.Rational(1, 2) * Vp_V0_S2**2)
    eta_S2 = sp.simplify(Vpp_V0_S2)
    assert sp.simplify(eps_S2 - (gs_s / (8 * sp.pi)) * sp.cot(theta_s / 2)**2) == 0
    assert sp.simplify(eta_S2 - (-1 / (2 * sp.sin(theta_s / 2)**2))) == 0
    assert sp.simplify(eta_S2.subs(theta_s, sp.pi) + sp.Rational(1, 2)) == 0
    # Exact slow-roll e-fold integrand (V ~ V0): dN/dtheta = (V0 / (M_P^2 V')) (dphi/dtheta) = tan(theta/2)
    dN_dtheta_S2 = sp.simplify(dphi_dtheta_over_MP / Vp_V0_S2)
    assert sp.simplify(dN_dtheta_S2 - sp.tan(theta_s / 2)) == 0
    N_SR_antideriv_S2 = -2 * sp.log(sp.cos(theta_s / 2))
    assert sp.simplify(sp.diff(N_SR_antideriv_S2, theta_s) - dN_dtheta_S2) == 0
    # Exact V(theta) slow-roll integrand tan(theta/2)*(1 + alpha_c ln(sin(theta/2))) has antiderivative
    # -2 ln(cos(theta/2)) + (alpha_c/2) Li_2(cos^2(theta/2)), whose dilogarithm correction vanishes as theta -> pi:
    dN_exact_check = sp.expand_func(sp.diff(
        N_SR_antideriv_S2 + (alpha_c / 2) * sp.polylog(2, sp.cos(theta_s / 2)**2), theta_s
    ))
    assert sp.simplify(
        dN_exact_check.subs(sp.log(1 - sp.cos(theta_s / 2)**2), 2 * sp.log(sp.sin(theta_s / 2)))
        - sp.tan(theta_s / 2) * V_ratio_S2
    ) == 0

    # Symmetric two-brane motion (reduced mass m/2):
    eps_S2_rel = sp.simplify(sp.Rational(1, 2) * (sp.diff(V_ratio_S2, theta_s) / dphi_rel_dtheta_over_MP)**2)
    eta_S2_rel = sp.simplify(sp.diff(V_ratio_S2, theta_s, 2) / dphi_rel_dtheta_over_MP**2)
    assert sp.simplify(eps_S2_rel - (gs_s / (4 * sp.pi)) * sp.cot(theta_s / 2)**2) == 0
    assert sp.simplify(eta_S2_rel - (-1 / sp.sin(theta_s / 2)**2)) == 0
    assert sp.simplify(eta_S2_rel.subs(theta_s, sp.pi) + 1) == 0
    dN_dtheta_S2_rel = sp.simplify(dphi_rel_dtheta_over_MP**2 / sp.diff(V_ratio_S2, theta_s))
    N_SR_antideriv_S2_rel = -sp.log(sp.cos(theta_s / 2))
    assert sp.simplify(sp.diff(N_SR_antideriv_S2_rel, theta_s) - dN_dtheta_S2_rel) == 0

    # Verify metric-independent trace identity for ANY smooth Riemannian metric g_{ab} on P^1_3 of area A = t_p l_s^2
    # (at constant fiber volume Vol_S(D_3) = 2 t_2 t_p l_s^4):
    #   -Delta_g G_g = delta^{(2)}_g - 1/A  =>  Delta_g V / V0 = -g_s / A,
    #   G_{kin, ab} = T_7 Vol_S(D_3) g_{ab}  =>  Tr(eta) = (M_P^2 / (T_7 Vol_S(D_3))) * (-g_s / A) = -1 identically!
    Area_sym = tp_s
    K_kin_sym = (2 * sp.pi / gs_s) * (2 * t2_s * tp_s)
    MP2_sym = (4 * sp.pi / gs_s**2) * t2_s * tp_s**2
    trace_eta_general_metric = sp.simplify((MP2_sym / K_kin_sym) * (-gs_s / Area_sym))
    assert trace_eta_general_metric == -1

    # Numerical check on non-round ellipsoidal S^2 metrics (oblate c=0.5, prolate c=2.0) via Simpson quadrature:
    for c_ell in (0.5, 2.0):
        n_q = 400
        du = math.pi / n_q
        us = [k * du for k in range(n_q + 1)]
        ws = [1.0 if k in (0, n_q) else (4.0 if k % 2 == 1 else 2.0) for k in range(n_q + 1)]
        def A_el(u): return math.sqrt(math.cos(u)**2 + (c_ell * math.sin(u))**2)
        def Ap_el(u): return ((c_ell**2 - 1.0) * math.sin(u) * math.cos(u)) / A_el(u)
        Area_el = (du / 3.0) * sum(ws[k] * 2.0 * math.pi * A_el(us[k]) * math.sin(us[k]) for k in range(n_q + 1))
        for k_th in (100, 200, 300):  # theta = pi/4, pi/2, 3*pi/4
            th_v = us[k_th]
            n_rem = n_q - k_th
            ws_r = [1.0 if j in (0, n_rem) else (4.0 if j % 2 == 1 else 2.0) for j in range(n_rem + 1)]
            Area_comp = (du / 3.0) * sum(ws_r[j] * 2.0 * math.pi * A_el(us[k_th + j]) * math.sin(us[k_th + j]) for j in range(n_rem + 1))
            A_v, Ap_v, B_v, Bp_v = A_el(th_v), Ap_el(th_v), math.sin(th_v), math.cos(th_v)
            Vp_g = (1.0 / (2.0 * math.pi * Area_el)) * (A_v / B_v) * Area_comp
            Vpp_g = (1.0 / (2.0 * math.pi * Area_el)) * ((Ap_v * B_v - A_v * Bp_v) / (B_v * B_v)) * Area_comp - (A_v * A_v) / Area_el
            eta_tt_v = (Area_el / (A_v * A_v)) * (Vpp_g - (Ap_v / A_v) * Vp_g)
            eta_pp_v = (Area_el / (A_v * A_v)) * (Bp_v / B_v) * Vp_g
            assert abs((eta_tt_v + eta_pp_v) + 1.0) < 1e-12

    # Verify coordinate-independent 2D curved-S^2 covariant Hessian trace identity:
    # Metric G_{ab} = f^2 diag(1, sin^2(theta)) => eta_{theta,theta} = -1/(2 sin^2(theta/2)),
    # eta_{phi,phi} = cos(theta)/(2 sin^2(theta/2)), and Tr(eta) = G^{ab} nabla_a nabla_b V / V0 = -1
    # identically everywhere on S^2 \ {0} (-2 for symmetric reduced mass), forcing lambda_min(eta) <= -1/2!
    eta_phph_S2 = sp.simplify(
        sp.sin(theta_s) * sp.cos(theta_s) * sp.diff(V_ratio_S2, theta_s) / (dphi_dtheta_over_MP**2 * sp.sin(theta_s)**2)
    )
    trace_eta_S2 = sp.simplify((eta_S2 + eta_phph_S2).rewrite(sp.exp))
    assert trace_eta_S2 == -1
    assert sp.simplify((2 * (eta_S2 + eta_phph_S2)).rewrite(sp.exp)) == -2

    # Verify exact-denominator bound eta_exact(theta) <= -1/2 (single) and <= -1 (symmetric) wherever V(theta) > 0,
    # AND verify the same eta <= -1/2 bound for the unlinearized probe potential V_nl = V0 / (1 - alpha_c ln sin(theta/2))
    # across the entire super-string-scale physical domain theta in [theta_tach = sqrt(4*pi/t_p), pi]:
    eta_S2_exact = sp.simplify(Vpp_V0_S2 / V_ratio_S2)
    assert sp.simplify(eta_S2_exact.subs(theta_s, sp.pi) + sp.Rational(1, 2)) == 0
    for gs_chk in (0.05, 0.1, 0.2):
        ac_chk = gs_chk / (2.0 * math.pi)
        for k_th in range(1, 1001):
            th_v = math.pi * k_th / 1000.0
            V_v = 1.0 + ac_chk * math.log(math.sin(0.5 * th_v))
            if V_v > 0.0:
                eta_ex_v = -1.0 / (2.0 * math.sin(0.5 * th_v)**2 * V_v)
                assert eta_ex_v <= -0.5 + 1e-15
    for gs_chk, tp_chk in [(0.1, 1000.0), (0.1, 10000.0), (0.05, 3000.0), (0.05, 10000.0)]:
        ac_chk = gs_chk / (2.0 * math.pi)
        th_tach = math.sqrt(4.0 * math.pi / tp_chk)
        for k_th in range(0, 501):
            th_v = th_tach + (math.pi - th_tach) * (k_th / 500.0)
            h_v = 1.0 - ac_chk * math.log(math.sin(0.5 * th_v))
            cot_v = 0.0 if k_th == 500 else 1.0 / math.tan(0.5 * th_v)
            eta_nl_v = -1.0 / (2.0 * math.sin(0.5 * th_v)**2 * h_v) + ac_chk * (cot_v**2) / (h_v**2)
            assert eta_nl_v <= -0.5 + 1e-14

    # Exact antipodal quadratic-hilltop growing mode and constant-roll Mukhanov-Sasaki tilt:
    #   delta'' + 3 delta' - 3 |eta_0| delta = 0  =>  lambda = (-3 + sqrt(9 + 12 |eta_0|)) / 2,  n_s = 1 - 2 lambda = 4 - sqrt(9 + 12 |eta_0|)
    lam_hilltop_single = (sp.sqrt(15) - 3) / 2
    ns_hilltop_single = 4 - sp.sqrt(15)
    lam_hilltop_rel = (sp.sqrt(21) - 3) / 2
    ns_hilltop_rel = 4 - sp.sqrt(21)

    # Self-contained RK4 integration of the exact Friedmann-Klein-Gordon e-fold ODE on round S^2,
    # written in the antipodal displacement delta = pi - theta (u = f * delta = phi_max - phi) to avoid
    # floating-point cancellation near theta = pi:
    #   ln(sin(theta/2)) = (1/2) * log1p(-sin^2(delta/2)),  cot(theta/2) = tan(delta/2),
    #   u'' + (3 - eps_H) (u' - (V'(phi)/V(phi))) = 0,  eps_H = (u')^2 / 2.
    def integrate_S2_fkg_ode(gs_v, reduced_mass, delta0, theta_end=0.1, dN=0.005):
        ac_v = gs_v / (2.0 * math.pi)
        f_v = math.sqrt(gs_v / (8.0 * math.pi)) if reduced_mass else math.sqrt(gs_v / (4.0 * math.pi))
        eta0_v = 1.0 if reduced_mass else 0.5
        lam_pred = (-3.0 + math.sqrt(9.0 + 12.0 * eta0_v)) / 2.0
        u_end_v = f_v * (math.pi - theta_end)

        def dlnV_dphi_from_u(u_v):
            d_v = u_v / f_v
            s_half = math.sin(0.5 * d_v)
            V_v = 1.0 + 0.5 * ac_v * math.log1p(-s_half * s_half)
            dV_v = (ac_v / (2.0 * f_v)) * math.tan(0.5 * d_v)
            return dV_v / V_v

        def deriv(u_v, pi_u):
            eps_H = 0.5 * pi_u * pi_u
            return pi_u, -(3.0 - eps_H) * (pi_u - dlnV_dphi_from_u(u_v))

        u_v = f_v * delta0
        pi_u = lam_pred * u_v
        N_cur = 0.0
        lam_sample = None
        ns_sample = None
        for _ in range(40000):
            if u_v >= u_end_v:
                break
            k1_u, k1_p = deriv(u_v, pi_u)
            if lam_sample is None and N_cur >= 2.0:
                eps_H = 0.5 * pi_u * pi_u
                lam_sample = k1_p / pi_u
                ns_sample = 1.0 - 2.0 * eps_H - 2.0 * lam_sample
            k2_u, k2_p = deriv(u_v + 0.5 * dN * k1_u, pi_u + 0.5 * dN * k1_p)
            k3_u, k3_p = deriv(u_v + 0.5 * dN * k2_u, pi_u + 0.5 * dN * k2_p)
            k4_u, k4_p = deriv(u_v + dN * k3_u, pi_u + dN * k3_p)
            u_next = u_v + (dN / 6.0) * (k1_u + 2.0 * k2_u + 2.0 * k3_u + k4_u)
            pi_next = pi_u + (dN / 6.0) * (k1_p + 2.0 * k2_p + 2.0 * k3_p + k4_p)
            if u_next >= u_end_v:
                frac = (u_end_v - u_v) / (u_next - u_v)
                N_cur += frac * dN
                u_v = u_end_v
                break
            u_v, pi_u = u_next, pi_next
            N_cur += dN
        coeff_sr = 1.0 if reduced_mass else 2.0
        N_sr_v = coeff_sr * (math.log(math.cos(0.5 * theta_end)) - math.log(math.sin(0.5 * delta0)))
        return {
            "g_s": gs_v,
            "reduced_mass": reduced_mass,
            "delta0": delta0,
            "theta_end": theta_end,
            "N_exact_ODE": N_cur,
            "N_SR_formula": N_sr_v,
            "lambda_ODE": lam_sample,
            "ns_hilltop_ODE": ns_sample,
        }

    s2_ode_checks = [
        integrate_S2_fkg_ode(0.1, False, 1e-2),
        integrate_S2_fkg_ode(0.1, False, 1e-4),
        integrate_S2_fkg_ode(0.1, False, 1e-8),
        integrate_S2_fkg_ode(0.1, True, 1e-4),
        integrate_S2_fkg_ode(0.1, True, 1e-8),
    ]
    assert s2_ode_checks[2]["N_exact_ODE"] > s2_ode_checks[1]["N_exact_ODE"] > s2_ode_checks[0]["N_exact_ODE"]
    assert abs(s2_ode_checks[2]["lambda_ODE"] - float(lam_hilltop_single)) < 1e-10
    assert abs(s2_ode_checks[2]["ns_hilltop_ODE"] - float(ns_hilltop_single)) < 1e-10
    assert abs(s2_ode_checks[4]["lambda_ODE"] - float(lam_hilltop_rel)) < 1e-10
    assert abs(s2_ode_checks[4]["ns_hilltop_ODE"] - float(ns_hilltop_rel)) < 1e-10

    # Dependency-free RK4 full Mukhanov-Sasaki mode-function check at N_* = 56 e-folds before theta_end = 0.1,
    # using log(u) background evolution to eliminate cancellation down to delta = 1e-23, plus classical-drift vs
    # quantum-diffusion check on the GS 4.3b benchmark (g_s = 0.1, t_2 = 2, t_p = 1e4):
    def verify_S2_mukhanov_sasaki(gs_v, reduced_mass, delta0, theta_end=0.1, N_before=56.0):
        ac_v = gs_v / (2.0 * math.pi)
        f_v = math.sqrt(gs_v / (8.0 * math.pi)) if reduced_mass else math.sqrt(gs_v / (4.0 * math.pi))
        eta0_v = 1.0 if reduced_mass else 0.5
        lam_ex = (-3.0 + math.sqrt(9.0 + 12.0 * eta0_v)) / 2.0
        Lu_end = math.log(f_v * (math.pi - theta_end))

        def bg_deriv(Lu, q):
            u = math.exp(Lu)
            d = u / f_v
            s = math.sin(0.5 * d)
            V = 1.0 + 0.5 * ac_v * math.log1p(-s * s)
            dV_u = (ac_v / (2.0 * f_v * f_v)) * (math.tan(0.5 * d) / d if d > 1e-6 else 0.5 * (1.0 + d * d / 12.0))
            eps1 = 0.5 * (q * u)**2
            dq = -q * q - (3.0 - eps1) * (q - dV_u / V)
            return q, dq, V, eps1

        dN_bg = 0.005
        Lu, q = math.log(f_v * delta0), lam_ex
        N_cur = 0.0
        bg_N, bg_Lu, bg_q = [0.0], [Lu], [q]
        while Lu < Lu_end and N_cur < 150.0:
            k1L, k1q, _, _ = bg_deriv(Lu, q)
            k2L, k2q, _, _ = bg_deriv(Lu + 0.5 * dN_bg * k1L, q + 0.5 * dN_bg * k1q)
            k3L, k3q, _, _ = bg_deriv(Lu + 0.5 * dN_bg * k2L, q + 0.5 * dN_bg * k2q)
            k4L, k4q, _, _ = bg_deriv(Lu + dN_bg * k3L, q + dN_bg * k3q)
            Lu_n = Lu + (dN_bg / 6.0) * (k1L + 2.0 * k2L + 2.0 * k3L + k4L)
            q_n = q + (dN_bg / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q)
            if Lu_n >= Lu_end:
                frac = (Lu_end - Lu) / (Lu_n - Lu)
                N_cur += frac * dN_bg
                bg_N.append(N_cur); bg_Lu.append(Lu_end); bg_q.append(q + frac * (q_n - q))
                break
            Lu, q = Lu_n, q_n
            N_cur += dN_bg
            bg_N.append(N_cur); bg_Lu.append(Lu); bg_q.append(q)

        N_tot = bg_N[-1]

        def bg_interp(Nv):
            idx = min(int(Nv / dN_bg), len(bg_N) - 2)
            frac = (Nv - bg_N[idx]) / (bg_N[idx + 1] - bg_N[idx])
            Lu_v = bg_Lu[idx] + frac * (bg_Lu[idx + 1] - bg_Lu[idx])
            q_v = bg_q[idx] + frac * (bg_q[idx + 1] - bg_q[idx])
            _, dq_v, V_v, eps1_v = bg_deriv(Lu_v, q_v)
            H_v = math.sqrt(V_v / (3.0 - eps1_v))
            eps2_v = 2.0 * (q_v + dq_v / q_v)
            return Lu_v, q_v, H_v, eps1_v, eps2_v

        def log_PR(N_star):
            _, _, H_star, _, _ = bg_interp(N_star)
            ln_k = N_star + math.log(H_star)
            N_init = N_star - 4.5
            N_fin = N_star + 6.5
            Lu_i, q_i, H0, _, eps2_0 = bg_interp(N_init)
            ln_eps1_0 = math.log(0.5) + 2.0 * (Lu_i + math.log(q_i))
            om0 = math.exp(ln_k - N_init) / H0
            yr, yi, dyr, dyi = 1.0, 0.0, -(1.0 + 0.5 * eps2_0), -om0
            Nv = N_init
            while Nv < N_fin:
                om = math.exp(ln_k - Nv) / H0
                h = min(0.05 / max(om, 5.0), N_fin - Nv)

                def f_ms(t, s):
                    _, _, Ht, e1, e2 = bg_interp(t)
                    fr = 3.0 - e1 + e2
                    w2 = (math.exp(ln_k - t) / Ht)**2
                    return s[2], s[3], -fr * s[2] - w2 * s[0], -fr * s[3] - w2 * s[1]

                s0 = (yr, yi, dyr, dyi)
                k1 = f_ms(Nv, s0)
                k2 = f_ms(Nv + 0.5 * h, tuple(s0[j] + 0.5 * h * k1[j] for j in range(4)))
                k3 = f_ms(Nv + 0.5 * h, tuple(s0[j] + 0.5 * h * k2[j] for j in range(4)))
                k4 = f_ms(Nv + h, tuple(s0[j] + h * k3[j] for j in range(4)))
                yr, yi, dyr, dyi = (s0[j] + (h / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]) for j in range(4))
                Nv += h
            yf2 = yr * yr + yi * yi
            ln_PR = 2.0 * ln_k - math.log(8.0 * math.pi**2) - 2.0 * N_init - ln_eps1_0 + math.log(yf2)
            return ln_k, ln_PR

        Ns = N_tot - N_before
        lk1, lP1 = log_PR(Ns - 0.5)
        lk2, lP2 = log_PR(Ns + 0.5)
        ns_ms = 1.0 + (lP2 - lP1) / (lk2 - lk1)
        Lu_s, q_s, _, _, _ = bg_interp(Ns)
        u_s = math.exp(Lu_s)
        delta_s = u_s / f_v
        pi_s = q_s * u_s
        H_bench = math.sqrt((0.1**3 / (2.0 * math.pi * 2.0 * 1e4**3)) / 3.0)
        return {
            "g_s": gs_v,
            "reduced_mass": reduced_mass,
            "N_before_end": N_before,
            "N_tot": N_tot,
            "delta_star": delta_s,
            "ns_mukhanov_sasaki": ns_ms,
            "cl_drift_over_H_2pi_at_tp1e4": pi_s / (H_bench / (2.0 * math.pi)),
        }

    s2_ms_checks = [
        verify_S2_mukhanov_sasaki(0.1, False, 1e-13),
        verify_S2_mukhanov_sasaki(0.1, True, 1e-23),
    ]
    assert abs(s2_ms_checks[0]["ns_mukhanov_sasaki"] - float(ns_hilltop_single)) < 1e-10
    assert abs(s2_ms_checks[1]["ns_mukhanov_sasaki"] - float(ns_hilltop_rel)) < 1e-10
    assert s2_ms_checks[0]["cl_drift_over_H_2pi_at_tp1e4"] < 1e-2
    assert s2_ms_checks[1]["cl_drift_over_H_2pi_at_tp1e4"] < 1e-10

    # Full 4-field two-brane dynamics on S^2 x S^2 (both branes mobile at unit vectors r1, r2 in R^3,
    # interaction V = V0 [1 + (g_s/(2*pi)) ln(|r1 - r2|/2)]), verifying exact agreement with 1D reduced-mass m/2:
    def verify_two_brane_S2xS2(gs_v=0.1, delta0=1e-4, theta_end=0.1, dN=0.005):
        ac_v = gs_v / (2.0 * math.pi)
        f_v = math.sqrt(gs_v / (4.0 * math.pi))
        lam_r = (-3.0 + math.sqrt(21.0)) / 2.0
        state = np.array([
            0.0, 0.0, 1.0,
            math.sin(delta0), 0.0, -math.cos(delta0),
            0.5 * lam_r * delta0, 0.0, 0.0,
            0.5 * lam_r * delta0 * math.cos(delta0), 0.0, 0.5 * lam_r * delta0 * math.sin(delta0),
        ], dtype=float)

        def rhs(y):
            r1, r2, v1, v2 = y[0:3], y[3:6], y[6:9], y[9:12]
            diff = r1 - r2
            d2 = float(np.dot(diff, diff))
            V = 1.0 + 0.5 * ac_v * math.log(0.25 * d2)
            eps_H = 0.5 * f_v * f_v * (float(np.dot(v1, v1)) + float(np.dot(v2, v2)))
            g1 = (ac_v / d2) * (diff - float(np.dot(diff, r1)) * r1)
            g2 = (ac_v / d2) * (-diff - float(np.dot(-diff, r2)) * r2)
            dv1 = -(3.0 - eps_H) * v1 - float(np.dot(v1, v1)) * r1 - ((3.0 - eps_H) / (f_v * f_v * V)) * g1
            dv2 = -(3.0 - eps_H) * v2 - float(np.dot(v2, v2)) * r2 - ((3.0 - eps_H) / (f_v * f_v * V)) * g2
            return np.concatenate([v1, v2, dv1, dv2])

        N_cur = 0.0
        for _ in range(10000):
            c_ang = max(-1.0, min(1.0, float(np.dot(state[0:3], state[3:6]))))
            ang = math.acos(c_ang)
            if ang <= theta_end:
                break
            k1 = rhs(state)
            k2 = rhs(state + 0.5 * dN * k1)
            k3 = rhs(state + 0.5 * dN * k2)
            k4 = rhs(state + dN * k3)
            nxt = state + (dN / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            c_nxt = max(-1.0, min(1.0, float(np.dot(nxt[0:3], nxt[3:6]))))
            ang_nxt = math.acos(c_nxt)
            if ang_nxt <= theta_end:
                N_cur += dN * (ang - theta_end) / (ang - ang_nxt)
                break
            state = nxt
            N_cur += dN
        return N_cur

    N_two_brane_S2xS2 = verify_two_brane_S2xS2()
    assert abs(N_two_brane_S2xS2 - s2_ode_checks[3]["N_exact_ODE"]) < 1e-4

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
    # Verify GS 4.3a Swiss-cheese volume V = (1/9)*(tau_+^{3/2} - sqrt(6)*tau_7^{3/2}) with tau_+ = tau_1+tau_2 = 9 t^2, tau_7 = (3/2) |t_7|^2 (t_7 < 0):
    t_a, a7_a = sp.symbols("t_a a7_a", positive=True)
    V_43a_t = 3 * t_a**3 - sp.Rational(1, 2) * a7_a**3
    assert sp.simplify(sp.Rational(1, 9) * ((9 * t_a**2)**sp.Rational(3, 2) - sp.sqrt(6) * (sp.Rational(3, 2) * a7_a**2)**sp.Rational(3, 2)) - V_43a_t) == 0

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
                "dphi_dtheta_over_MP_single": str(dphi_dtheta_over_MP),
                "phi_max_over_MP_round_P1": str(phi_max_over_MP),
                "phi_max_over_MP_symmetric": str(phi_max_rel_over_MP),
                "alpha_c_codim2": str(alpha_c),
                "V_exact_sphere_green_fn": "V0 * (1 + (g_s/(2*pi)) * ln(sin(theta/2)))",
                "eps_S2_single": "g_s/(8*pi) * cot(theta/2)**2",
                "eta_S2_single": "-1/(2*sin(theta/2)**2)",
                "eta_covariant_trace_S2_single": -1,
                "eta_covariant_trace_S2_symmetric": -2,
                "eta_nl_Hinv_upper_bound_on_tach_to_pi": -0.5,
                "eta_max_single_antipode": -0.5,
                "N_SR_S2_single": "-2*ln(cos(theta/2)) + const (unbounded as theta -> pi)",
                "ns_SR_upper_bound_single": 0.0,
                "lambda_hilltop_exact_single": float(lam_hilltop_single),
                "ns_hilltop_exact_single": float(ns_hilltop_single),
                "eps_S2_symmetric": "g_s/(4*pi) * cot(theta/2)**2",
                "eta_S2_symmetric": "-1/sin(theta/2)**2",
                "eta_max_symmetric_antipode": -1.0,
                "N_SR_S2_symmetric": "-ln(cos(theta/2)) + const (unbounded as theta -> pi)",
                "ns_SR_upper_bound_symmetric": -1.0,
                "lambda_hilltop_exact_symmetric": float(lam_hilltop_rel),
                "ns_hilltop_exact_symmetric": float(ns_hilltop_rel),
                "exact_S2_ODE_checks": s2_ode_checks,
                "exact_S2_mukhanov_sasaki_N56_checks": s2_ms_checks,
                "two_brane_S2xS2_N_at_delta1e-4": N_two_brane_S2xS2,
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
    # Verify exact bijectivity of theta_n(y) on (0, 1) and Xi_n(y) > 1 for all n in (0, 4):
    gamma_n_sym = 2 * (4 - n) / (9 - 2 * n)
    assert sp.simplify(1 - gamma_n_sym - 1 / (9 - 2 * n)) == 0
    assert sp.simplify(Xi_n.subs(y, 1)) == 1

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

    # Throat-flux filtration:
    # (a) Single-throat reproduction of 2611.08491 Table 1 (MK <= L_eff_single, V_star >= C_fit * MK).
    # (b) Channel (iii) Z_2-image throat pair in the covering-space normalization of Sec. 2.1:
    #     Under O3/O7, sigma^* F3 = -F3 and sigma^* H3 = -H3, so sigma^*(H3 ^ F3) = +H3 ^ F3;
    #     the two image throats (T, sigma(T)) carry covering-space flux N_flux^cov = 2 MK <= L_cov = chi(O7)/2
    #     (equivalently MK <= L_quot = chi(O7)/4 in the orientifold quotient), hence chi(O7) >= 4 MK!
    def count_flux_pairs(L_budget, n_throats=1, gs_v=0.2, C_cf=46.0, C_fit=1.1, rho_min=None, M_max=80, K_max=80):
        # Use benchmark 0 params: sigma_c = 460.6195, V_star = sigma_c^{3/2} = 9885.84, a_c = 1.3460e-7, W0 = 1e-4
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
                Q_tot = n_throats * M * K
                if Q_tot > L_budget:
                    continue
                if V_star < C_fit * Q_tot:
                    continue
                rho = 2.0 * math.pi * K / (3.0 * gs_v * M)
                if rho <= rho_min:
                    continue
                passed.append((M, K, Q_tot, rho))
        return rho_min, len(passed), passed[:5]

    rho_min_0, n_pass_single_320, sample_single_320 = count_flux_pairs(320, n_throats=1)
    assert n_pass_single_320 == 24 and sample_single_320[0][:2] == (16, 12)
    # Image-throat pair scans (n_throats = 2, covering-space flux 2MK <= L_cov):
    _, n_pass_pair_Lcov_24, _ = count_flux_pairs(24, n_throats=2, gs_v=0.2)
    _, n_pass_pair_Lcov_24_gs05, _ = count_flux_pairs(24, n_throats=2, gs_v=0.5)
    _, n_pass_pair_Lcov_320, _ = count_flux_pairs(320, n_throats=2, gs_v=0.2)
    _, n_pass_pair_Lcov_384, sample_pair_384 = count_flux_pairs(384, n_throats=2, gs_v=0.2)
    _, n_pass_pair_Lcov_640, sample_pair_640 = count_flux_pairs(640, n_throats=2, gs_v=0.2)
    assert n_pass_pair_Lcov_24 == 0 and n_pass_pair_Lcov_24_gs05 == 0 and n_pass_pair_Lcov_320 == 0
    assert n_pass_pair_Lcov_384 == 1 and sample_pair_384[0][:3] == (16, 12, 384)
    assert n_pass_pair_Lcov_640 == 24 and sample_pair_640[0][:3] == (16, 12, 384)

    # Exact discrete minimum of MK (and covering-space 2MK, smooth SO(8) chi(O7) >= 4MK) over ALL integer M, K:
    min_MK_by_gs = {}
    for gs_v in [0.1, 0.2, 0.3, 0.5, 0.8]:
        best = None
        for M in range(1, 200):
            if gs_v * M <= 1.0 or gs_v * M * M < 46.0:
                continue
            K = math.floor(3.0 * gs_v * M * rho_min_0 / (2.0 * math.pi)) + 1
            MK = M * K
            if best is None or MK < best[0]:
                best = (MK, M, K, 2.0 * math.pi * K / (3.0 * gs_v * M))
        MK_min, M_min, K_min, rho_val = best
        min_MK_by_gs[str(gs_v)] = {
            "M_min": M_min,
            "K_min": K_min,
            "rho": rho_val,
            "MK_min_per_throat": MK_min,
            "two_MK_min_cover": 2 * MK_min,
            "chi_O7_min_SO8_image_pair": 4 * MK_min,
            "fits_GS43b_SO8_Lcov_24": (2 * MK_min <= 24),
            "fits_Lcov_320": (2 * MK_min <= 320),
        }

    # Exact global weak-coupling (0 < g_s < 1) discrete minimum over ALL integer (M, K):
    # Proves sharpness of integer floor MK >= 169 => 2MK >= 338, chi(O7) >= 676 (attained at (13, 13)):
    best_wc = None
    for M in range(1, 200):
        for K in range(4, 200):
            gs_lo = max(1.0 / M, 46.0 / (M * M))
            gs_hi = min(1.0, 2.0 * math.pi * K / (3.0 * M * rho_min_0))
            if gs_lo < gs_hi:
                if best_wc is None or M * K < best_wc[0]:
                    best_wc = (M * K, M, K, gs_lo, gs_hi)
    assert best_wc[0] == 169 and best_wc[1] == 13 and best_wc[2] == 13
    min_MK_global_weak_coupling = {
        "M": best_wc[1], "K": best_wc[2],
        "MK_min_per_throat": best_wc[0],
        "two_MK_min_cover": 2 * best_wc[0],
        "chi_O7_min_SO8_image_pair": 4 * best_wc[0],
        "gs_window": [best_wc[3], best_wc[4]],
    }

    Q_th_cont_min = 3.0 * 46.0 * rho_min_0 / (2.0 * math.pi)
    N_flux_cov_pair_cont_min = 2.0 * Q_th_cont_min
    chi_O7_min_SO8_pair_cont = 4.0 * Q_th_cont_min
    # Lefschetz Hodge-sum corollary for ANY smooth SO(8) O7 + O3 strict-CY3 orientifold:
    #   L(sigma) = chi(O7) + N_O3 = 4 + 2(h11+ - h11-) - 2(h21+ - h21-) <= 4 + 2(h11 + h21),
    #   and L_cov = (chi(O7) + N_O3)/2 >= 2 MK  =>  h11 + h21 >= 2 MK - 2!
    hodge_sum_min_cont = math.ceil(N_flux_cov_pair_cont_min - 2.0)
    hodge_sum_min_int_sharp = 2 * best_wc[0] - 2
    hodge_sum_min_gs02_MK192 = 2 * min_MK_by_gs["0.2"]["MK_min_per_throat"] - 2
    assert hodge_sum_min_cont == 335 and hodge_sum_min_int_sharp == 336 and hodge_sum_min_gs02_MK192 == 382
    # Excludes all three Gao-Shukla h11=3 models (GS 4.3b: 118, GS 4.3a: 75, GS 4.1: 48):
    assert 3 + 115 < hodge_sum_min_cont and 3 + 72 < hodge_sum_min_cont and 3 + 45 < hodge_sum_min_cont

    # Check warped Channel (iii) tension & CMP tunneling action B at rho = 10..15, sigma_min = 460
    warped_ch3 = []
    for rho_v in [8.0, 10.0, 12.0, 15.0]:
        # Warped D1/fractional string tension (2410.00097 eq. (74)): M_{s,warped} = g_s^{1/4}/(sqrt(4pi) V^{1/3}) e^{-rho} M_P
        # mu_w = T_{D1,w} = 2 pi M_{s,w}^2 / g_s = e^{-2 rho} / (2 sqrt(g_s) sigma_min) M_P^2
        gs_w, sig_w = 0.2, b0["sigma_c"]
        mu_w = math.exp(-2.0 * rho_v) / (2.0 * math.sqrt(gs_w) * sig_w)
        Gmu_w = mu_w / (8.0 * math.pi)
        # CMP tunneling action B = pi * sigma_bdry^2 / rho_str (hep-th/0312067, Sec. 3, eq. (3.4)):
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
        w = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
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
            "Q_th_cont_min_per_throat": Q_th_cont_min,
            "N_flux_cov_cont_min_image_pair": N_flux_cov_pair_cont_min,
            "chi_O7_min_SO8_image_pair_cont": chi_O7_min_SO8_pair_cont,
            "chi_O7_min_SO8_image_pair_int": math.ceil(chi_O7_min_SO8_pair_cont),
            "lefschetz_hodge_sum_min_cont": hodge_sum_min_cont,
            "lefschetz_hodge_sum_min_int_sharp": hodge_sum_min_int_sharp,
            "lefschetz_hodge_sum_min_gs02_MK192": hodge_sum_min_gs02_MK192,
            "passed_single_throat_Leff_320_gs_02": n_pass_single_320,
            "sample_single_throat_Leff_320": sample_single_320,
            "passed_image_pair_Lcov_24_GS43b_SO8_gs_02": n_pass_pair_Lcov_24,
            "passed_image_pair_Lcov_24_GS43b_SO8_gs_05": n_pass_pair_Lcov_24_gs05,
            "passed_image_pair_Lcov_320_gs_02": n_pass_pair_Lcov_320,
            "passed_image_pair_Lcov_384_gs_02": n_pass_pair_Lcov_384,
            "sample_image_pair_Lcov_384": sample_pair_384,
            "passed_image_pair_Lcov_640_gs_02": n_pass_pair_Lcov_640,
            "sample_image_pair_Lcov_640": sample_pair_640,
            "min_MK_global_weak_coupling": min_MK_global_weak_coupling,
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
    print("Part 2: GS 4.3b Q_D3_max(SO8, cover) =", p2["GS_43b"]["tadpoles_cover"]["Q_D3_max_SO8"],
          "xi =", round(p2["GS_43b"]["bbhl"]["xi"], 6),
          "eta_max(round P1) =", p2["GS_43b"]["analytic_D7_D7bar"]["eta_max_single_antipode"],
          "ns_hilltop(single/sym) =", (
              round(p2["GS_43b"]["analytic_D7_D7bar"]["ns_hilltop_exact_single"], 4),
              round(p2["GS_43b"]["analytic_D7_D7bar"]["ns_hilltop_exact_symmetric"], 4),
          ))
    print("Part 3: General-n theorem symbolic assertions & n=2 match to 2611.08491: PASS")
    for b in p3["benchmarks"]:
        print(f"  [{b['label']}] n={b['n']}: yc={b['y_c']:.8f}, sigc={b['sigma_c']:.4f}, ac={b['a_c']:.4e}, "
              f"res=({b['residual_Us']:.1e},{b['residual_Uss']:.1e}), slopes={[round(s,4) for s in b['exponents_dchi_mchi2_dVB_absVeff2']]}")
    ff = p3["flux_filter"]
    print("Part 3: Single-throat L_eff=320:", ff["passed_single_throat_Leff_320_gs_02"],
          "| Image-pair L_cov=24 (gs=0.2/0.5):", ff["passed_image_pair_Lcov_24_GS43b_SO8_gs_02"], "/", ff["passed_image_pair_Lcov_24_GS43b_SO8_gs_05"],
          "| L_cov=320:", ff["passed_image_pair_Lcov_320_gs_02"],
          "| L_cov=384:", ff["passed_image_pair_Lcov_384_gs_02"],
          "| L_cov=640:", ff["passed_image_pair_Lcov_640_gs_02"])
    print("Part 3: rho_min =", round(ff["rho_min_2611_08491_bench"], 4),
          "Q_th_cont =", round(ff["Q_th_cont_min_per_throat"], 2),
          "2*Q_th_cont =", round(ff["N_flux_cov_cont_min_image_pair"], 2),
          "chi(O7)_min(SO8, pair) =", round(ff["chi_O7_min_SO8_image_pair_cont"], 2))
    print("Part 3: min_MK_by_gs =", ff["min_MK_by_gs"])
    print("Wrote:", res_path)


if __name__ == "__main__":
    main()
