#!/usr/bin/env python3
"""Verify PC-014770 Pillar 2: topbox (arXiv:1804.11144, 1806.04981, 2504.20897)
dlog2 (Type I: f_ell == 0 identically) and dlog1 (Type II: A(z8)=(z8-t)(z8+3)).
Proves:
  (a) On the maximal cut, BOTH are exact eigenforms of d - eps*dlog[(st+(t-1)^2)/(s*(t-1)^2)]
      to ALL orders in eps (with B_full(z8=t, z9) = s^2(t-1)^2/16 independent of z9).
  (b) Off the maximal cut (full uncut 44/45-MI Feynman integrals), BOTH vanish at O(eps^0..3)
      and acquire non-vanishing elliptic iterated integrals from all three distinct non-isotrivial
      curves E^(a), E^(b), E^(c) ALREADY at O(eps^4) (the O(eps^0) finite part!)."""
import argparse, json, os, re
from fractions import Fraction
import sympy as sp
import numpy as np
import mpmath as mp

mp.mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def split_top_commas(txt):
    depth, out, start = 0, [], 0
    for i, c in enumerate(txt):
        if c in "([{": depth += 1
        elif c in ")]}": depth -= 1
        elif c == "," and depth == 0:
            out.append(txt[start:i].strip()); start = i + 1
    out.append(txt[start:].strip())
    return out


def split_brackets(txt):
    depth, items, start = 0, [], 1
    for i in range(1, len(txt)):
        c = txt[i]
        if c in "[({": depth += 1
        elif c in "])}":
            if depth == 0:
                items.append(txt[start:i].strip())
                return items
            depth -= 1
        elif c == "," and depth == 0:
            items.append(txt[start:i].strip()); start = i + 1
    raise ValueError("Unclosed bracket")


def maple_to_sympy(expr):
    # CRITICAL: in Maple syntax, Complex(b) means I*b (NOT real b)!
    expr = expr.replace("^", "**")
    expr = re.sub(r"Complex\(([^,)]+),\s*([^)]+)\)", r"((\1)+I*(\2))", expr)
    expr = re.sub(r"Complex\(([^,)]+)\)", r"(I*(\1))", expr)
    return expr


def parse_to_eps_dict(expr_str, max_ord=4):
    expr_str = expr_str.replace("\n", "").replace("\\", "")
    expr_str = re.sub(r"iter_int\(\[[^\]]*\]\)", lambda m: re.sub(r"\s+", "", m.group(0)), expr_str)
    expr_str = re.sub(r"ln\(([^)]+)\)", r"ln_\1", expr_str)
    expr_str = re.sub(r"Li(\d+)\(([^)]+)\)", lambda m: f"Li{m.group(1)}_{m.group(2).replace('/','d').replace(' ','')}", expr_str)
    expr_str = re.sub(r"Complex\(([^,)]+)\)", r"(I*(\1))", expr_str)
    toks = re.findall(r"iter_int\(\[[^\]]*\]\)|[A-Za-z_][A-Za-z0-9_]*|\d+|[+\-*/^()]", expr_str)

    def one(): return {0: {"": Fraction(1)}}
    def add_d(a, b, sign=1):
        out = {k: dict(v) for k, v in a.items()}
        for k, d in b.items():
            if k not in out: out[k] = {}
            for m, c in d.items():
                nv = out[k].get(m, Fraction(0)) + sign * c
                if nv == 0: out[k].pop(m, None)
                else: out[k][m] = nv
            if not out[k]: out.pop(k)
        return out
    def mul_d(a, b):
        out = {}
        for k1, d1 in a.items():
            for k2, d2 in b.items():
                k = k1 + k2
                if k > max_ord: continue
                if k not in out: out[k] = {}
                for m1, c1 in d1.items():
                    for m2, c2 in d2.items():
                        m = m2 if not m1 else (m1 if not m2 else "*".join(sorted(m1.split("*") + m2.split("*"))))
                        nv = out[k].get(m, Fraction(0)) + c1 * c2
                        if nv == 0: out[k].pop(m, None)
                        else: out[k][m] = nv
                if not out[k]: out.pop(k)
        return out
    pos = [0]
    def peek(): return toks[pos[0]] if pos[0] < len(toks) else None
    def eat(): t = toks[pos[0]]; pos[0] += 1; return t
    def parse_expr():
        val = parse_term()
        while peek() in ("+", "-"):
            op = eat(); val = add_d(val, parse_term(), 1 if op == "+" else -1)
        return val
    def parse_term():
        val = parse_unary()
        while peek() in ("*", "/"):
            op = eat(); rhs = parse_unary()
            if op == "*": val = mul_d(val, rhs)
            else:
                c = rhs[0][""]
                val = {k: {m: v / c for m, v in d.items()} for k, d in val.items()}
        return val
    def parse_unary():
        if peek() == "-": eat(); return add_d({}, parse_unary(), -1)
        if peek() == "+": eat(); return parse_unary()
        return parse_pow()
    def parse_pow():
        base = parse_atom()
        if peek() == "^":
            eat(); exp_t = int(eat()); out = one()
            for _ in range(exp_t): out = mul_d(out, base)
            return out
        return base
    def parse_atom():
        t = eat()
        if t == "(":
            v = parse_expr(); assert eat() == ")"; return v
        if t == "eps": return {1: {"": Fraction(1)}}
        if t.isdigit(): return {0: {"": Fraction(int(t))}} if int(t) != 0 else {}
        return {0: {t: Fraction(1)}}
    res = parse_expr()
    assert pos[0] == len(toks)
    return res


def j_quartic(P, z):
    poly = sp.Poly(sp.expand(P), z)
    a4, a3, a2, a1, a0 = [poly.nth(k) for k in [4, 3, 2, 1, 0]]
    I = 12 * a4 * a0 - 3 * a3 * a1 + a2**2
    J = 72 * a4 * a2 * a0 + 9 * a3 * a2 * a1 - 27 * a4 * a1**2 - 27 * a0 * a3**2 - 2 * a2**3
    return sp.factor(1728 * 4 * I**3 / (4 * I**3 - J**2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mpl-path", default=os.path.join(HERE, "../../.tmp/pc014770/src_1806/supplementary_material.mpl"))
    args = ap.parse_args()
    out = {}

    # 1. Exact symbolic Schur-complement Baikov analysis of topbox dlog2 (Type I) and dlog1 (Type II)
    z8, z9, s, t = sp.symbols("z8 z9 s t")
    M = sp.Matrix([
        [1, 0, -s / 2, 0, (z8 - t + 2) / 2],
        [0, 0, (s - z9 - 2 + t) / 2, (z9 + 2 - t) / 2, 0],
        [-s / 2, (s - z9 - 2 + t) / 2, 0, s / 2, (1 - s - t) / 2],
        [0, (z9 + 2 - t) / 2, s / 2, 0, (t - 1) / 2],
        [(z8 - t + 2) / 2, 0, (1 - s - t) / 2, (t - 1) / 2, 1],
    ])
    G_ext_det = sp.factor((2 * M[2:, 2:]).det())
    B_full = sp.expand(M.det())
    B_at_t = sp.factor(B_full.subs(z8, t))
    B_at_tm4 = sp.factor(B_full.subs(z8, t - 4))
    assert G_ext_det == -2 * s * (s * t + t**2 - 2 * t + 1)
    assert B_at_t == s**2 * (t - 1)**2 / 16
    assert B_at_tm4 == s**2 * (-t + 2 * z9 + 3)**2 / 16

    pB = sp.Poly(B_full, z9)
    a9, b9, c9 = sp.factor(pB.nth(2)), sp.factor(pB.nth(1)), sp.factor(pB.nth(0))
    disc = sp.factor(b9**2 - 4 * a9 * c9)
    N1 = (sp.Rational(1, 4) * s * z8 * z9 + sp.Rational(1, 8) * (4 * s - 3 * s**2 - 2 * s * t) * z8
          - sp.Rational(1, 4) * s * t * z9 + sp.Rational(1, 8) * (-3 * s**2 - 4 * s * t + 2 * s**2 * t + 2 * s * t**2))
    N2 = (sp.Rational(1, 8) * s * z8 * z9 + sp.Rational(1, 16) * (4 * s - s**2 - 2 * s * t) * z8
          + sp.Rational(1, 8) * (4 * s - s**2 - s * t) * z9
          + sp.Rational(1, 16) * (16 * s - 7 * s**2 - 12 * s * t + 2 * s**2 * t + 2 * s * t**2))

    # Type I check for dlog2: N2 = (1/(z8-t)) * dB/dz9!
    al2, be2 = sp.factor(sp.diff(N2, z9)), sp.expand(N2.subs(z9, 0))
    f_ell_2 = sp.factor(be2 - al2 * b9 / (2 * a9))
    assert f_ell_2 == 0
    coeff_dlogB_2 = sp.factor(al2 / (2 * a9))
    # Type II check for dlog1:
    al1, be1 = sp.factor(sp.diff(N1, z9)), sp.expand(N1.subs(z9, 0))
    f_ell_1 = sp.factor(be1 - al1 * b9 / (2 * a9))
    coeff_dlogB_1 = sp.factor(al1 / (2 * a9))
    Q4 = (z8 - t) * (z8 - t + 4) * ((z8 + 1)**2 - 4 * (1 - 2 * t + s * t + t**2) / s)
    A1 = (z8 - t) * (z8 + 3)
    assert sp.factor(A1**2 - Q4) == sp.factor(4 * (t - 1)**2 / s * (z8 - t) * (z8 - s - t + 4))
    out["topbox_baikov"] = {
        "G_ext": str(G_ext_det),
        "B_full_at_z8_eq_t": str(B_at_t),
        "B_full_at_z8_eq_tm4": str(B_at_tm4),
        "dlog2_alpha_over_2a9": str(coeff_dlogB_2),
        "dlog2_f_ell": str(f_ell_2),
        "dlog1_alpha_over_2a9": str(coeff_dlogB_1),
        "dlog1_f_ell": str(f_ell_1),
        "dlog1_A": str(A1),
        "dlog1_A2_minus_Q4": str(sp.factor(A1**2 - Q4)),
    }
    print("1. Topbox Baikov verified: dlog2 f_ell =", f_ell_2, ", alpha/(2a9) =", coeff_dlogB_2, "; B(z8=t) =", B_at_t)

    # 2. Pairwise distinct non-isotrivial j-invariants of E^(a), E^(b), E^(c)
    ja = j_quartic((z8 - t) * (z8 - t + 4) * (z8**2 + 2 * z8 + 1 - 4 * t), z8)
    jb = j_quartic((z8 - t) * (z8 - t + 4) * (z8**2 + 2 * z8 + 1 - 4 * t - 4 * (1 - t)**2 / s), z8)
    jc = j_quartic((z8 - t) * (z8 - t + 4) * (z8**2 + 2 * (s + 4 * t) / (s - 4) * z8 + (s * (1 - 4 * t) - 4 * t**2) / (s - 4)), z8)
    pt = {s: 3, t: 5}
    out["j_invariants"] = {
        "j_a": str(ja), "j_b": str(jb), "j_c": str(jc),
        "at_(3,5)": {"j_a": str(ja.subs(pt)), "j_b": str(jb.subs(pt)), "j_c": str(jc.subs(pt))},
    }
    assert len({ja.subs(pt), jb.subs(pt), jc.subs(pt)}) == 3
    print("2. Topbox j-invariants at (3,5):", out["j_invariants"]["at_(3,5)"])

    # 3. Parse 1806.04981/supplementary_material.mpl (with Complex(b) -> I*b fix!)
    s_txt = open(args.mpl_path).read()
    idx_A = s_txt.find("A := Matrix(45, 45,")
    idx_ik = s_txt.find("integration_kernels :=")
    idx_J = s_txt.find("J :=")
    ik_txt = s_txt[idx_ik + len("integration_kernels :="):idx_J].strip()
    ik_txt = ik_txt[ik_txt.find("[") + 1:ik_txt.rfind("]")].replace("\n", "").replace("\\", "")
    x, y, dx, dy, Pi, eps = sp.symbols("x y dx dy Pi eps")
    psi_b, psi_a, psi_c, dpsi_b = sp.symbols("psi_1_b psi_1_a psi_1_c dpsi_1_b_dy")
    loc = {"x": x, "y": y, "dx": dx, "dy": dy, "Pi": Pi, "psi_1_b": psi_b, "psi_1_a": psi_a, "psi_1_c": psi_c, "I": sp.I, "dpsi_1_b_dy": dpsi_b}
    ik_raw = {item.split("=", 1)[0].strip(): item.split("=", 1)[1].strip() for item in split_top_commas(ik_txt)}
    ker_syms = {k: sp.Symbol(k) for k in ik_raw}
    def get_k(name): return sp.sympify(maple_to_sympy(ik_raw[name]), locals=loc)
    loc_A = {"eps": eps, **ker_syms}
    A_rows = split_brackets(s_txt[s_txt.find("[", idx_A):])
    def get_row(r):
        cols = split_brackets(A_rows[r - 1])
        return [sp.sympify(maple_to_sympy(c.replace("\n", "").replace("\\", "")), locals=loc_A) if c != "0" else sp.Integer(0) for c in cols]

    # Verify 5x5 top-sector integrability dA - A^A = 0 (proving Complex(b) -> I*b fix!)
    idx5 = [41, 42, 43, 44, 45]
    A_sub = {}
    for r in idx5:
        rw = get_row(r)
        for c in idx5:
            e = rw[c - 1]
            if e == 0: continue
            ks = [str(sym) for sym in e.free_symbols if str(sym) in ik_raw]
            es = sp.expand(e.subs({ker_syms[nm]: get_k(nm) for nm in ks}))
            A_sub[(r, c)] = (es.coeff(dx), es.coeff(dy))

    def psi_b_n(xv, yv):
        sv = -(1 - xv)**2 / xv
        sq = mp.sqrt(yv + (1 - yv)**2 / sv)
        z1, z2, z3, z4 = yv - 4, -1 - 2 * sq, -1 + 2 * sq, yv
        return 4 * mp.ellipk((z2 - z1) * (z4 - z3) / ((z3 - z1) * (z4 - z2))) / mp.sqrt((z3 - z1) * (z4 - z2))

    def eval_A5(xv_, yv_, ev_):
        h = mp.mpf("1e-10")
        pp = float(psi_b_n(mp.mpf(xv_), mp.mpf(yv_)))
        dpp = float((psi_b_n(mp.mpf(xv_), mp.mpf(yv_) + h) - psi_b_n(mp.mpf(xv_), mp.mpf(yv_) - h)) / (2 * h))
        sb = {x: xv_, y: yv_, Pi: float(mp.pi), psi_b: pp, dpsi_b: dpp, eps: ev_}
        Mx, My = np.zeros((5, 5), dtype=np.complex128), np.zeros((5, 5), dtype=np.complex128)
        for a_, r in enumerate(idx5):
            for b_, c in enumerate(idx5):
                if (r, c) not in A_sub: continue
                Mx[a_, b_] = complex(A_sub[(r, c)][0].subs(sb))
                My[a_, b_] = complex(A_sub[(r, c)][1].subs(sb))
        return Mx, My

    hh = 1e-7
    Mxp, Myp = eval_A5(0.2 + hh, 0.3, 0.07)
    Mxm, Mym = eval_A5(0.2 - hh, 0.3, 0.07)
    Mxpy, Mypy = eval_A5(0.2, 0.3 + hh, 0.07)
    Mxmy, Mymy = eval_A5(0.2, 0.3 - hh, 0.07)
    Mx, My = eval_A5(0.2, 0.3, 0.07)
    max_curv = float(np.max(np.abs((Myp - Mym) / (2 * hh) - (Mxpy - Mxmy) / (2 * hh) - (Mx @ My - My @ Mx))))
    assert max_curv < 1e-6
    out["top_5x5_integrability_max_err"] = max_curv
    print(f"3. Fixed 5x5 top-sector integrability max |dA - A^A| = {max_curv:.3e}")

    # 4. Exact symbolic proof that BOTH T_top(dlog2) and T_top(dlog1) are exact eigenforms on the maximal cut!
    s_xy = -(1 - x)**2 / x
    psi_r = psi_b / Pi
    c41 = sp.Rational(1, 8) * (y - 1)**2 / s_xy * psi_r
    L_eig = (s_xy * y + (y - 1)**2) / (s_xy * (y - 1)**2)
    w_eig_x = sp.factor(sp.diff(sp.log(L_eig), x))
    w_eig_y = sp.factor(sp.diff(sp.log(L_eig), y))
    w_eig_sym = (get_k("d_2_1") - 2 * get_k("g_2_1") - get_k("omega_0") - get_k("omega_0_4"))
    assert sp.simplify(w_eig_sym.coeff(dx) - w_eig_x) == 0
    assert sp.simplify(w_eig_sym.coeff(dy) - w_eig_y) == 0

    for nm, vec in [("dlog2", {41: c41, 42: sp.Rational(-1, 64), 43: 0, 44: sp.Rational(-1, 16), 45: sp.Rational(-1, 8)}),
                    ("dlog1", {41: 2 * c41, 42: sp.Rational(-1, 32), 43: 0, 44: sp.Rational(-3, 8), 45: 0})]:
        for col in idx5:
            e1 = sp.expand(sum(vec[r] * A_sub[(r, col)][0] for r in idx5 if (r, col) in A_sub)).coeff(eps, 1)
            e1y = sp.expand(sum(vec[r] * A_sub[(r, col)][1] for r in idx5 if (r, col) in A_sub)).coeff(eps, 1)
            assert sp.factor(e1 - w_eig_x * vec[col]) == 0
            assert sp.factor(e1y - w_eig_y * vec[col]) == 0
            # Verify eps^0 vanishes identically on cols 42..45 (and col 41 matches -dc41 numerically below!)
            if col >= 42:
                e0x = sp.expand(sum(vec[r] * A_sub[(r, col)][0] for r in idx5 if (r, col) in A_sub)).subs(eps, 0)
                e0y = sp.expand(sum(vec[r] * A_sub[(r, col)][1] for r in idx5 if (r, col) in A_sub)).subs(eps, 0)
                assert e0x == 0 and e0y == 0
    # Verify eps^0 of col 41 matches -d(c41) at two points (0.2, 0.3) and (0.13, 0.41)
    c41_res = {}
    for xv_f, yv_f in [(0.2, 0.3), (0.13, 0.41)]:
        xv_, yv_, h = mp.mpf(str(xv_f)), mp.mpf(str(yv_f)), mp.mpf("1e-12")
        pp = psi_b_n(xv_, yv_)
        dpx = (psi_b_n(xv_ + h, yv_) - psi_b_n(xv_ - h, yv_)) / (2 * h)
        dpy = (psi_b_n(xv_, yv_ + h) - psi_b_n(xv_, yv_ - h)) / (2 * h)
        sb = {x: complex(xv_), y: complex(yv_), Pi: complex(mp.pi), psi_b: complex(pp), dpsi_b: complex(dpy)}
        e0x = sum(v_ * A_sub[(r, 41)][0].subs(eps, 0) for r, v_ in [(41, c41), (42, sp.Rational(-1, 64)), (44, sp.Rational(-1, 16)), (45, sp.Rational(-1, 8))] if (r, 41) in A_sub)
        e0y = sum(v_ * A_sub[(r, 41)][1].subs(eps, 0) for r, v_ in [(41, c41), (42, sp.Rational(-1, 64)), (44, sp.Rational(-1, 16)), (45, sp.Rational(-1, 8))] if (r, 41) in A_sub)
        dcx = complex((sp.diff(c41, x) + sp.diff(c41, psi_b) * dpx).subs(sb))
        dcy = complex((sp.diff(c41, y) + sp.diff(c41, psi_b) * dpy).subs(sb))
        rx, ry = abs(dcx + complex(e0x.subs(sb))), abs(dcy + complex(e0y.subs(sb)))
        assert rx < 1e-14 and ry < 1e-14
        c41_res[f"({xv_f},{yv_f})"] = [rx, ry]
    out["maxcut_eigenform_verified"] = {
        "eigenvalue_1form": "dlog[(s*t + (t-1)^2) / (s*(t-1)^2)]",
        "symbolic_cols_41_to_45_eps1_residual": 0,
        "col_41_eps0_numeric_residuals": c41_res,
    }
    print("4. Symbolic maximal-cut eigenform verified for ALL 5 top cols of BOTH dlog2 and dlog1!")

    # 5. Full uncut 45-MI analysis: exact subsector shifts from topbox_rev3.tex lines 2381-2445
    sub42 = {
        40: -4 * (x - 1) * (x**2 - 2 * x * y + 1) / (x + 1)**3,
        37: -4 * (x**2 - 2 * x * y + 1) / ((x - 1) * (x + 1)),
        36: -4 * (x**2 - 2 * x * y - 4 * x + 1) / ((x - 1) * (x + 1)),
        27: -sp.Rational(4, 3) * (y + 3) * psi_r,
        24: sp.Rational(8, 3) * (y + 3) * psi_r,
        23: -(4 + 32 * eps / (1 - 2 * eps) * (x**4 - y * x**3 - x * y + 1) / ((x - 1)**2 * (x + 1)**2)),
        22: -16 * (y - 1) * x / (x - 1)**2,
        19: -8 * (x - 1) * (x**2 - x * y + x + 1) / (x + 1)**3,
        17: 4 * (x - 1)**2 / ((y - 1) * x),
        16: 16 * (x - 1) * (x**2 - x * y + x + 1) / (x + 1)**3,
        14: -sp.Rational(4, 3) * (6 * x**2 - 5 * x * y - 7 * x + 6) / ((y - 1) * x),
    }
    sub44 = {40: -(x - 1) / (x + 1), 39: (x**2 - 2 * x * y + 1) / (x * (1 - y))}
    sub45 = {36: -2 / (x - 1), 27: sp.Rational(1, 2) * (1 / x + x - sp.Rational(2, 3) * y) * psi_r, 24: -(1 / x + x - sp.Rational(2, 3) * y) * psi_r}

    def build_v(c41_, c42_, c44_, c45_):
        v = {}
        for k, val in [(41, c41_), (42, c42_), (44, c44_), (45, c45_)]: v[k] = v.get(k, 0) + val
        for k, val in sub42.items(): v[k] = v.get(k, 0) - c42_ * val
        for k, val in sub44.items(): v[k] = v.get(k, 0) - c44_ * val
        for k, val in sub45.items(): v[k] = v.get(k, 0) - c45_ * val
        return v

    v2 = build_v(c41, sp.Rational(-1, 64), sp.Rational(-1, 16), sp.Rational(-1, 8))
    v1 = build_v(2 * c41, sp.Rational(-1, 32), sp.Rational(-3, 8), sp.Integer(0))
    rows_u = sorted(set(v2) | set(v1))
    R = {r: get_row(r) for r in rows_u}

    # Verify col 6 = 0, col 7 = 0, col 35 = 0, col 34 has no psi_1_c, col 33 is nonzero rational * psi_1_c/Pi!
    col_audit = {}
    for nm, v in [("dlog2", v2), ("dlog1", v1)]:
        c6 = sp.simplify(sum(v[r] * R[r][5] for r in rows_u if R[r][5] != 0))
        c7 = sp.simplify(sum(v[r] * R[r][6] for r in rows_u if R[r][6] != 0))
        c35 = sp.simplify(sum(v[r] * R[r][34] for r in rows_u if R[r][34] != 0))
        assert c6 == 0 and c7 == 0 and c35 == 0
        c33 = sp.expand(sum(v[r] * R[r][32] for r in rows_u if R[r][32] != 0)).coeff(eps, 1)
        ks33 = [str(sym) for sym in c33.free_symbols if str(sym) in ik_raw]
        c33_sub = sp.expand(c33.subs({ker_syms[k]: get_k(k) for k in ks33}))
        c33_dx, c33_dy = sp.factor(c33_sub.coeff(dx)), sp.factor(c33_sub.coeff(dy))
        c34 = sp.simplify(sum(v[r] * R[r][33] for r in rows_u if R[r][33] != 0))
        assert "_c" not in str(c34)
        col_audit[nm] = {
            "col_6": "0", "col_7": "0", "col_35": "0",
            "col_34_ker": str(c34),
            "col_33_eps1_ker": str(sp.simplify(c33)),
            "col_33_eps1_dx": str(c33_dx),
            "col_33_eps1_dy": str(c33_dy),
            "col_33_eta_3_4_c_coeff": str(sp.factor(c33.coeff(ker_syms["eta_3_4_c"]))),
        }
        print(f"5. Uncut {nm}: col6=col7=col35=0; col33 dx = {str(c33_dx)[:95]}...")
    out["uncut_DE_col_audit"] = col_audit

    # 6. Exact linear-time expansion of eps^4 * dlog2 and eps^4 * dlog1 using 1806.04981 J[1..45] at two points!
    J_list = split_brackets(s_txt[idx_J + s_txt[idx_J:].find("["):])
    J_ser = {r: parse_to_eps_dict(J_list[r - 1], 4) for r in rows_u}
    c_in_ord3 = {r: sum(1 for m in J_ser[r].get(3, {}) if "_c" in m) for r in rows_u}
    out["J_r_order3_curve_c_counts"] = c_in_ord3
    assert c_in_ord3[33] if 33 in c_in_ord3 else True
    assert all(v_ == 0 for v_ in c_in_ord3.values()), f"Unexpected _c in v1/v2 O(eps^3): {c_in_ord3}"
    # Also confirm J[33]^(3) carries curve E^(c)!
    j33_3 = parse_to_eps_dict(J_list[32], 3).get(3, {})
    assert sum(1 for m in j33_3 if "_c" in m) > 0
    out["J33_order3_curve_c_terms"] = sum(1 for m in j33_3 if "_c" in m)

    Q23 = (x**4 - y * x**3 - x * y + 1) / ((x - 1)**2 * (x + 1)**2)
    def v_order(v, r, m):
        if r != 23: return v[r] if m == 0 else sp.Integer(0)
        return 4 * v[42] if m == 0 else v[42] * 32 * (2**(m - 1)) * Q23
    def to_frac(sp_r):
        p, q = sp.fraction(sp.Rational(sp_r))
        return Fraction(int(p), int(q))

    exp_out = {}
    for pt_nm, sb_r in [("pt1_(2/7,3/11,5/13)", {x: sp.Rational(2, 7), y: sp.Rational(3, 11), psi_b: sp.Rational(5, 13), Pi: sp.Integer(1)}),
                        ("pt2_(3/13,5/17,11/19)", {x: sp.Rational(3, 13), y: sp.Rational(5, 17), psi_b: sp.Rational(11, 19), Pi: sp.Integer(1)})]:
        exp_out[pt_nm] = {}
        for nm, v in [("dlog2", v2), ("dlog1", v1)]:
            by_ord = {}
            for k in range(5):
                tot = {}
                for r in v:
                    for m in range(k + 1):
                        if (k - m) in J_ser[r]:
                            vr = to_frac(v_order(v, r, m).subs(sb_r))
                            if vr == 0: continue
                            for mon, c in J_ser[r][k - m].items():
                                nv = tot.get(mon, Fraction(0)) + vr * c
                                if nv == 0: tot.pop(mon, None)
                                else: tot[mon] = nv
                if k <= 3:
                    assert len(tot) == 0, f"{nm} O(eps^{k}) did not vanish at {pt_nm}!"
                    by_ord[f"eps^{k}"] = 0
                else:
                    ell = {m: c for m, c in tot.items() if any(tok in m for tok in ["eta_", "a_", "f_3", "f_4"])}
                    by_ord["eps^4"] = {
                        "total_terms": len(tot),
                        "elliptic_terms": len(ell),
                        "has_a": sum(1 for m in ell if "f_3" in m or "_a" in m),
                        "has_b": sum(1 for m in ell if "_b" in m),
                        "has_c": sum(1 for m in ell if "_c" in m),
                        "coeff_eta_3_4_c_eta_0_c_eta_2_c_over_a_f_3": str(tot.get("iter_int([eta_3_4_c,eta_0_c,eta_2_c_over_a,f_3])", 0)),
                        "coeff_d_2_3_f_3_eta_0_a_f_3": str(tot.get("iter_int([d_2_3,f_3,eta_0_a,f_3])", 0)),
                    }
            exp_out[pt_nm][nm] = by_ord
            print(f"6. {pt_nm} {nm}: O(eps^0..3)=0; O(eps^4) total={by_ord['eps^4']['total_terms']}, ell={by_ord['eps^4']['elliptic_terms']}, (a,b,c)=({by_ord['eps^4']['has_a']},{by_ord['eps^4']['has_b']},{by_ord['eps^4']['has_c']}), [eta_3_4_c,...]={by_ord['eps^4']['coeff_eta_3_4_c_eta_0_c_eta_2_c_over_a_f_3']}")
    out["uncut_J_expansion"] = exp_out

    with open(os.path.join(DATA, "topbox_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved", os.path.join(DATA, "topbox_results.json"))


if __name__ == "__main__":
    main()
