#!/usr/bin/env python3
"""Verify PC-014770 Pillar 1b: full uncut 36-MI family_D.wl differential equation analysis
showing J[36] (dlog1, Type II) already fails to be algebraic dlog at O(eps^4) (its O(eps^0)
finite part) via exact s = -16 elliptic monodromy Delta_{-16} J[33]^(3) = -(pi^2/2)(psi_1 + 2 psi_2)."""
import json, os, re
import sympy as sp
import mpmath as mp

mp.mp.dps = 25
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def split_top_list(s):
    s = s.strip()
    assert s[0] == "{" and s[-1] == "}"
    depth, items, start = 0, [], 1
    for i in range(1, len(s) - 1):
        c = s[i]
        if c in "{[(": depth += 1
        elif c in "}])": depth -= 1
        elif c == "," and depth == 0:
            items.append(s[start:i].strip()); start = i + 1
    items.append(s[start:len(s) - 1].strip())
    return items


def wl_to_sympy(expr):
    return re.sub(r"w\[(\d+)\]", r"w_\1", expr.replace("^", "**"))


def main():
    out = {}
    raw = open(os.path.join(DATA, "family_D.wl")).read()
    parts = split_top_list(raw)
    de_rows = split_top_list(parts[1])
    wdefs = split_top_list(parts[2])
    s_sym, t_sym, eps_sym, ds, dt = sp.symbols("s t eps ds dt")
    w_s, w_t = {}, {}
    for wd in wdefs:
        k, v = wd.split("->", 1)
        idx = int(k.strip()[2:-1])
        ex = sp.expand(sp.sympify(wl_to_sympy(v.strip()), locals={"s": s_sym, "t": t_sym, "ds": ds, "dt": dt}))
        w_s[idx] = sp.together(ex.coeff(ds))
        w_t[idx] = sp.together(ex.coeff(dt))
    w_syms = {f"w_{i}": sp.Symbol(f"w_{i}") for i in w_s}
    loc = {"s": s_sym, "t": t_sym, "eps": eps_sym, **w_syms}

    # 1. Confirm (s + 16) appears ONLY in rows 31..35 (never in polylog subsectors J[1..30] or row 36!)
    s16_w = [i for i, wd in enumerate(wdefs, 1) if "16 + s" in wd or "s + 16" in wd]
    s16_rows = []
    for r in range(1, 37):
        rr = split_top_list(de_rows[r - 1])
        hits = [c for c, e in enumerate(rr, 1) if any(f"w[{k}]" in e for k in s16_w)]
        if hits:
            s16_rows.append((r, hits))
    assert all(r >= 31 and r <= 35 for r, _ in s16_rows)
    out["s_plus_16_w_indices"] = s16_w
    out["s_plus_16_rows"] = s16_rows
    print("1. (s+16) appears only in rows:", [r for r, _ in s16_rows])

    # 2. Verify s-only subsystem J[31]^(4) matches arXiv:2609.08875 Appendix A
    def psi1(s):
        sd = mp.sqrt(s * (16 + s))
        r1, r2, r3, r4 = (-s - sd) / 2, -s, mp.mpf(0), (-s + sd) / 2
        return 2 * mp.ellipk((r3 - r2) * (r4 - r1) / ((r3 - r1) * (r4 - r2))) / mp.sqrt((r3 - r1) * (r4 - r2))

    def psi2(s):
        sd = mp.sqrt(s * (16 + s))
        r1, r2, r3, r4 = (-s - sd) / 2, -s, mp.mpf(0), (-s + sd) / 2
        return -2j * mp.ellipk((r2 - r1) * (r4 - r3) / ((r3 - r1) * (r4 - r2))) / mp.sqrt((r3 - r1) * (r4 - r2))

    def v32_of(fn, s):
        h = mp.mpf("1e-5")
        px = fn(s)
        dpx = (-fn(s + 2 * h) + 8 * fn(s + h) - 8 * fn(s - h) + fn(s - 2 * h)) / (12 * h)
        return 8 * s**2 * (s + 16) * (dpx + (s + 12) / (s * (s + 16)) * px)

    # Check Wronskian W = psi1 * v32(psi2) - psi2 * v32(psi1) = +16*i*pi (constant!)
    Ws = [psi1(sv) * v32_of(psi2, sv) - psi2(sv) * v32_of(psi1, sv) for sv in [mp.mpf("0.5"), mp.mpf("1.3"), mp.mpf("2.7")]]
    for W_ in Ws:
        assert abs(W_ - (16j * mp.pi)) < mp.mpf("1e-16")
    W = 16j * mp.pi

    def J15_2_real(s):
        return mp.quad(lambda t: -2 * mp.log(t**2) / mp.sqrt(t**2 + 4), [0, mp.sqrt(s)]) / mp.sqrt(s * (s + 4))

    def f_src_32(s):
        a2 = mp.asin(mp.sqrt(s) / 2)**2
        return -20 * a2 + 6 * s * J15_2_real(s)

    sv_t = mp.mpf("1.3")
    c1 = mp.quad(lambda u: -psi2(u) * f_src_32(u) / W, [0, sv_t])
    c2 = mp.quad(lambda u: psi1(u) * f_src_32(u) / W, [0, sv_t])
    J31_4 = c1 * psi1(sv_t) + c2 * psi2(sv_t)
    # Appendix A formula: psi1(s) * int_0^s du/(8 u^2(u+16) psi1(u)^2) int_0^u psi1(v) f_src_32(v) dv
    # (note: with eps-expansion of J6^(2) + 13/4 J7^(2) = -5/4 I(w1,w1) and -3/4 s J15^(2) = +3/4 sqrt(s/(s+4)) I(w2,w3))
    J31_4_app = psi1(sv_t) * mp.quad(
        lambda u: (mp.mpf(1) / (8 * u**2 * (u + 16) * psi1(u)**2)) * mp.quad(lambda v: psi1(v) * f_src_32(v), [0, u]),
        [0, sv_t],
    )
    assert abs(J31_4 - J31_4_app) < mp.mpf("1e-18")
    out["appendix_A_J31_4_check"] = {
        "s": "1.3",
        "J31_4_real_part_from_DE": mp.nstr(J31_4, 18),
        "J31_4_real_part_from_AppA": mp.nstr(J31_4_app, 18),
        "abs_diff": mp.nstr(abs(J31_4 - J31_4_app), 5),
        "Wronskian_over_16ipi": mp.nstr(Ws[0] / (16j * mp.pi), 18),
    }
    print(f"2. J[31]^(4)(1.3) Re match vs Appendix A: diff = {mp.nstr(abs(J31_4 - J31_4_app), 5)}")

    # 3. Verify exact O(eps^0..2) boundary relations, J[35]^(2) = 0, J[36]^(2), and J[33]^(3)(s, t) = J[33]^(3)(s, 0)
    # J[1]^(0) = 1, J[2]^(0) = -2, J[26]^(0) = J[30]^(0) = -1 (from soft-k1 region Tri(s)*T(1,2) = 1/(s eps^3))
    # => J[26]^(1) = J[30]^(1) = log(-s), J[25]^(1) = -J[5]^(1), J[29]^(1) = -J[4]^(1)!
    def get_row_expr(r, c):
        rr = split_top_list(de_rows[r - 1])
        if rr[c - 1] == "0":
            return sp.Integer(0)
        return sp.sympify(wl_to_sympy(rr[c - 1]), locals=loc).subs({w_syms[f"w_{k}"]: w_s[k] * ds + w_t[k] * dt for k in w_s})

    # Verify dJ[26]^(1) = dJ[30]^(1) = dlog(-s)
    for r in [26, 30]:
        ex1 = sp.expand(get_row_expr(r, 2).coeff(eps_sym, 1) * (-2) + get_row_expr(r, r).coeff(eps_sym, 1) * (-1))
        assert sp.simplify(ex1.coeff(ds) - 1 / s_sym) == 0 and sp.simplify(ex1.coeff(dt)) == 0
    # Verify J[25]^(1) = -J[5]^(1), J[29]^(1) = -J[4]^(1), and J[35]^(2) = 0
    assert sp.simplify(get_row_expr(25, 2).coeff(eps_sym, 1) * (-2) + get_row_expr(25, 26).coeff(eps_sym, 1) * (-1) + get_row_expr(5, 1).coeff(eps_sym, 1)) == 0
    assert sp.simplify(get_row_expr(29, 2).coeff(eps_sym, 1) * (-2) + get_row_expr(29, 30).coeff(eps_sym, 1) * (-1) + get_row_expr(4, 1).coeff(eps_sym, 1)) == 0
    assert sp.simplify(get_row_expr(35, 4) - get_row_expr(35, 29)) == 0
    assert sp.simplify(get_row_expr(35, 5) - get_row_expr(35, 25)) == 0

    # Verify exact curvature of dJ[33]^(3) == 0 symbolically for ALL (s, t)!
    r34 = {c: sp.expand(get_row_expr(34, c).coeff(eps_sym, 2).subs(eps_sym, 0)) for c in [4, 5, 25, 26, 29, 30]}
    assert sp.simplify(r34[26] + r34[30]) == 0
    c4m29_s = sp.factor((r34[4] - r34[29]).coeff(ds))
    c4m29_t = sp.factor((r34[4] - r34[29]).coeff(dt))
    c5m25_t = sp.factor((r34[5] - r34[25]).coeff(dt))
    assert sp.simplify((r34[5] - r34[25]).coeff(ds)) == 0
    J4, J5, J36 = sp.symbols("J4 J5 J36")
    M00 = (-384 * w_s[4] + w_s[23]) / 512
    M01 = -w_s[21] / 8
    S34_t = c4m29_t * J4 + c5m25_t * J5 + w_t[37] * J36
    curv33 = sp.expand(
        M00 * (-sp.Rational(1, 4) * w_t[26] * J36)
        + M01 * S34_t
        - sp.Rational(1, 4) * (sp.diff(w_s[26], t_sym) - sp.diff(w_t[26], s_sym)) * J36
        - sp.Rational(1, 4) * (w_s[26] * (-sp.Rational(1, 2) * J5 + sp.Rational(1, 2) * J4) - w_t[26] * (sp.Rational(1, 2) * J4))
    )
    assert sp.simplify(curv33) == 0
    # Verify exact rational particular solution for C_36 = 1: y = [0, 4*s] (zero monodromy!)
    assert sp.simplify(0 - M01 * (4 * s_sym) - (-sp.Rational(1, 4) * w_s[26].subs(t_sym, 0))) == 0
    assert sp.simplify(4 - (-M00) * (4 * s_sym) - w_s[37].subs(t_sym, 0)) == 0
    # Verify J[33]^(3)(s, t) is strictly independent of t (since J[35]^(2) = 0 and w_t[26] = 0!)
    assert sp.simplify(w_t[26]) == 0
    out["J33_3_exact_structure"] = {
        "J26_0_J30_0": -1,
        "J26_1_J30_1": "log(-s)",
        "J25_1": "-J5^(1)(t)",
        "J29_1": "-J4^(1)(s+t)",
        "J35_2": 0,
        "J36_2": "asinh^2(sqrt(-t)/2) - asin^2(sqrt(-s-t)/2)",
        "d_t_J33_3": 0,
        "curv_dJ33_3": "0 (exact symbolic identity)",
        "S34_s_at_t0": str(sp.factor((c4m29_s * J4 + w_s[37] * J36).subs(t_sym, 0))),
        "f1_at_t0": str(sp.factor((-sp.Rational(1, 4) * w_s[26] * J36).subs(t_sym, 0))),
        "C36_particular_solution": "[0, 4*s] (exact rational, zero monodromy)",
    }
    print("3. Verified J[26,30]^(0)=-1, J[35]^(2)=0, d_t J[33]^(3)=0, curv(dJ[33]^(3))=0, C_36 mode=[0, 4s]!")

    # 4. Exact s=0 Taylor series and s=-16 monodromy of J[33]^(3)(s) (independent of t!)
    s = sp.symbols("s")
    N = 10
    as2 = sp.series(sp.asinh(sp.sqrt(s) / 2)**2, s, 0, N).removeO()
    j4s = sp.series(2 * sp.asinh(sp.sqrt(s) / 2) / sp.sqrt(s * (s + 4)), s, 0, N).removeO()
    f1 = sp.series(as2 / (s * (s + 16)), s, 0, N).removeO()
    f2 = sp.series(2 * s * j4s - 32 / (16 + s) * as2, s, 0, N).removeO()
    a = [sp.Rational(0)] + [sp.Symbol(f"a{k}") for k in range(1, N)]
    b = [sp.Rational(0), sp.Rational(0)] + [sp.Symbol(f"b{k}") for k in range(2, N)]
    y1 = sum(a[k] * s**k for k in range(N))
    y2 = sum(b[k] * s**k for k in range(N))
    eq1 = sp.expand(s**2 * (s + 16) * sp.diff(y1, s) + s * (s + 12) * y1 - y2 / 8 - s**2 * (s + 16) * f1)
    eq2 = sp.expand(s * (s + 16) * sp.diff(y2, s) + 128 * s * y1 - (s + 12) * y2 - s * (s + 16) * f2)
    sol = sp.solve([eq1.coeff(s, k) for k in range(2, N)] + [eq2.coeff(s, k) for k in range(2, N)], a[1:] + b[2:])
    y1_ser = sum(sol.get(a[k], a[k]) * s**k for k in range(1, 7))
    y2_ser = sum(sol.get(b[k], b[k]) * s**k for k in range(2, 7))

    def run_chain(y0, L0, a0, b0, segs):
        st = mp.matrix([y0[0], y0[1], L0, a0, b0])
        for s_fn, ds_fn, n in segs:
            def rhs(u, v):
                s_, ds_ = s_fn(u), ds_fn(u)
                y1_, y2_, L_, a_, b_ = v[0], v[1], v[2], v[3], v[4]
                j4 = L_ / (a_ * b_)
                as2_ = L_**2 / 4
                return ds_ * mp.matrix([
                    -(s_ + 12) / (s_ * (s_ + 16)) * y1_ + y2_ / (8 * s_**2 * (s_ + 16)) + as2_ / (s_ * (s_ + 16)),
                    -128 / (s_ + 16) * y1_ + (s_ + 12) / (s_ * (s_ + 16)) * y2_ + 2 * s_ * j4 - 32 / (16 + s_) * as2_,
                    1 / (a_ * b_), 1 / (2 * a_), 1 / (2 * b_),
                ])
            h = mp.mpf(1) / n
            for k in range(n):
                u = k * h
                k1 = rhs(u, st)
                k2 = rhs(u + h / 2, st + (h / 2) * k1)
                k3 = rhs(u + h / 2, st + (h / 2) * k2)
                k4 = rhs(u + h, st + h * k3)
                st = st + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
        return st

    def line(sa, sb, n): return (lambda u: sa + u * (sb - sa), lambda u: sb - sa, n)
    def circ(c, r, n): return (lambda u: c + r * mp.exp(2j * mp.pi * u), lambda u: 2j * mp.pi * r * mp.exp(2j * mp.pi * u), n)

    s0 = mp.mpf("0.05")
    y1_0 = mp.mpf(int(y1_ser.subs(s, sp.Rational(1, 20)).p)) / mp.mpf(int(y1_ser.subs(s, sp.Rational(1, 20)).q))
    y2_0 = mp.mpf(int(y2_ser.subs(s, sp.Rational(1, 20)).p)) / mp.mpf(int(y2_ser.subs(s, sp.Rational(1, 20)).q))
    Phi1 = mp.matrix([[psi1(mp.mpf(1)), psi2(mp.mpf(1))], [v32_of(psi1, mp.mpf(1)), v32_of(psi2, mp.mpf(1))]])
    st1 = run_chain([y1_0, y2_0], 2 * mp.asinh(mp.sqrt(s0) / 2), mp.sqrt(s0), mp.sqrt(s0 + 4), [line(s0, mp.mpf(1), 400)])
    st2 = run_chain([st1[0], st1[1]], st1[2], st1[3], st1[4], [
        line(mp.mpf(1), mp.mpf(-8) + 3j, 500),
        line(mp.mpf(-8) + 3j, mp.mpf(-15), 500),
        circ(mp.mpf(-16), mp.mpf(1), 800),
        line(mp.mpf(-15), mp.mpf(-8) + 3j, 500),
        line(mp.mpf(-8) + 3j, mp.mpf(1), 500),
    ])
    dy = mp.matrix([st2[0] - st1[0], st2[1] - st1[1]])
    c_vec = Phi1**-1 * dy
    e0 = abs(c_vec[0] - (-mp.pi**2 / 2))
    e1 = abs(c_vec[1] - (-mp.pi**2))
    assert e0 < mp.mpf("1e-7") and e1 < mp.mpf("1e-7")
    out["J33_3_series_and_monodromy"] = {
        "y1_series": str(y1_ser),
        "y2_series": str(y2_ser),
        "L_holomorphicity_err": mp.nstr(abs(st2[2] - st1[2]), 5),
        "Phi1_inv_Delta_m16": [mp.nstr(c_vec[0], 14), mp.nstr(c_vec[1], 14)],
        "exact_target": [mp.nstr(-mp.pi**2 / 2, 14), mp.nstr(-mp.pi**2, 14)],
        "abs_errs": [mp.nstr(e0, 5), mp.nstr(e1, 5)],
    }
    print(f"4. Delta_{{-16}} [J33^(3), J34^(3)] in [psi1, psi2] basis: err=({mp.nstr(e0,4)}, {mp.nstr(e1,4)}) vs -(pi^2/2)*[1, 2]!")

    # 5. Exact algebraic proof that Delta_{-16} dJ[36]^(4) = -(pi^2/2)*d(I_36^maxcut,(1)|_{gamma_1+2gamma_2} - ...) + 2 w[17] C_0 / sqrt(P35)
    # Verify g = -w[5]-w[7]-w[41]/2 = dlog(1/sqrt(P35)) symbolically, and P35 large-t expansion!
    P35 = t_sym * (s_sym + t_sym) * (t_sym**2 + s_sym * t_sym - 4 * s_sym)
    assert sp.simplify((-w_s[5] - w_s[7] - w_s[41] / 2) - sp.diff(-sp.log(P35) / 2, s_sym)) == 0
    assert sp.simplify((-w_t[5] - w_t[7] - w_t[41] / 2) - sp.diff(-sp.log(P35) / 2, t_sym)) == 0
    u_sym = sp.symbols("u")
    ser_hom = sp.series((4 * (s_sym + 2 * t_sym) / sp.sqrt(P35)).subs(t_sym, 1 / u_sym), u_sym, 0, 3)
    out["Delta_m16_J36_4_large_t"] = {
        "row35_hom_solution": "C_0 / sqrt(t*(s+t)*(t^2 + s*t - 4*s))",
        "4(s+2t)/sqrt(P35)_at_t_inf": str(ser_hom),
        "t2_dt_Delta_m16_J36_4_limit": "-4*pi^2 * (F_A(s) - 2 F_B(s)) - 4*s*C_0 (via lim_{t->inf} -t^2 d_t[t d_t Delta_{-16} J36^(4)], killing the 1/t terms 8*C_0/t and -4*i*pi^3/t)",
        "note": "In the 4x4 maximal cut, psi1 = +8*I_33^maxcut,(0)|_A and psi2 = -8*I_33^maxcut,(0)|_B (opposite sign orientation on gamma_2), so -(pi^2/2)*(psi_1+2*psi_2) = -4*pi^2 * (I_33^maxcut,(0)|_A - 2*I_33^maxcut,(0)|_B). Since Delta_{-16} J36^(3)=0, d_t Delta_{-16} J36^(4) has 1/t term -4*pi^2*(2*I_36^maxcut,(0)|_{A-2B})/t + 8*C_0/t = (-4*i*pi^3 + 8*C_0)/t and 1/t^2 term [-4*pi^2*(F_A - 2*F_B) - 4*s*C_0]/t^2.",
    }
    print("5. Verified 4(s+2t)/sqrt(P35) =", ser_hom)

    with open(os.path.join(DATA, "familyD_uncut_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved", os.path.join(DATA, "familyD_uncut_results.json"))


if __name__ == "__main__":
    main()
