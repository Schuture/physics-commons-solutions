#!/usr/bin/env python3
"""
06_1m_dbox_56_57_58.py
Exact D = 4 - 2*eps prescriptive basis, dual twisted-cohomology cocycles,
and canonical 3x3 eps-form DE verification (vs Gehrmann-Henn-Lo Presti
arXiv:1807.09812, Atilde_W.txt rows 56-58) for the 5-point 1-mass planar
two-loop double-box sector (1,1,1,0,1,1,1,1) (7 propagators, 4 ISPs: z4, z9, z10, z11).

After exact Schur-complement integration of the quadratic 2D inner fiber (z10, z11),
the entire sector reduces (all orders in eps, zero approximation!) to a 2D twisted
cohomology on a 4-LINE HYPERPLANE ARRANGEMENT in (z4, z9) with twist:
  u_eff(z4, z9) = [L0 * L1 * L2]^(-1 - eps) * L3^(+eps)
(100% Q-rational, NO square roots, NO curved divisors, dim H^2 = 1 - 4 + 6 = 3
for generic kinematics; note Seed 1 is non-generic since L1 = 7*z9 - 3 || L0 = z9).

Including the exact Baikov prefactor K_true = 1 / (|det G_p| * sqrt(|c_A * c_Delta|)),
where det_A = c_A * L0*L1*L2*L3 and Delta_in = c_Delta * L0*L1*L2/L3 (invariant under
arbitrary rescalings L_i -> lam_i * L_i), eliminates the leaked rational factor from
clearing denominators in L1, L2 and yields (via exact Matsumoto 1998 4-line formula,
cross-checked 9/9 against recursive fibration in baikov_intersection.py!):
  - Genuinely kinematic-independent block-diagonal intersection matrix:
      C_true = (64/eps)^2 * [[3, -1, 0], [-1, 0, 0], [0, 0, -1/16]]
             = [[12288/eps^2, -4096/eps^2, 0], [-4096/eps^2, 0, 0], [0, 0, -256/eps^2]]
  - Universal +-64 (= 64 * +-1) dlog 2-form decompositions for I_56, I_57 (while I_58
    coeffs depend on kinematics) and exact dual cocycles (Omega_56 = -+(eps^2/64) dlog L1 ^ dlog L2, ...)
  - Exact 5/5 (45/45 entries) DE verification against Atilde_W.txt rows 56-58 at TWO
    independent generic rational points (Seed 3 and Seed 4) to 50-digit precision via
    Mizera's 3-critical-point localization formula!
"""
import json
import re
import mpmath as mp
import sympy as sp
from baikov_intersection import intersection_matrix_multivar

mp.mp.dps = 50


def make_seed3():
    def sh_mom(lam, til):
        return sp.Matrix([[lam[0] * til[0], lam[0] * til[1]], [lam[1] * til[0], lam[1] * til[1]]])

    def sh_dot(A, B):
        return sp.Rational(1, 2) * (A[0, 0] * B[1, 1] + A[1, 1] * B[0, 0] - A[0, 1] * B[1, 0] - A[1, 0] * B[0, 1])

    lams = [(1, 0), (0, 1), (1, 3), (3, 2), (2, 5)]
    tils_123 = [(1, 2), (3, -1), (2, 1)]
    t4x, t4y, t5x, t5y = sp.symbols("t4x t4y t5x t5y")
    tils = list(tils_123) + [(t4x, t4y), (t5x, t5y)]
    Psum = sum((sh_mom(lams[i], tils[i]) for i in range(5)), sp.zeros(2, 2))
    sol = sp.solve([Psum[0, 0], Psum[0, 1], Psum[1, 0], Psum[1, 1]], [t4x, t4y, t5x, t5y])
    tils = list(tils_123) + [(sol[t4x], sol[t4y]), (sol[t5x], sol[t5y])]
    Ms = [sh_mom(lams[i], tils[i]) for i in range(5)]
    vs = [sp.Rational(2) * sh_dot(Ms[i], Ms[(i + 1) % 5]) for i in range(5)]
    ang = lambda i, j: lams[i][0] * lams[j][1] - lams[i][1] * lams[j][0]
    sqb = lambda i, j: tils[i][1] * tils[j][0] - tils[i][0] * tils[j][1]
    tr5 = sqb(0, 1) * ang(1, 2) * sqb(2, 3) * ang(3, 0) - ang(0, 1) * sqb(1, 2) * ang(2, 3) * sqb(3, 0)
    return vs, abs(tr5)


def matsumoto_4line(a_vec, cL, cR):
    """Exact Matsumoto intersection pairing for 4 lines in general position in CP^2."""
    a = list(a_vec) + [-sum(a_vec)]

    def rmap(cd):
        r = {}
        for (i, j), v in cd.items():
            if v == 0:
                continue
            r[(i, j)] = r.get((i, j), 0) + v
            r[(i, 4)] = r.get((i, 4), 0) + v
            r[(j, 4)] = r.get((j, 4), 0) - v
        return r

    rL, rR = rmap(cL), rmap(cR)
    return sp.cancel(sum(vL * rR[(p, q)] / (a[p] * a[q]) for (p, q), vL in rL.items() if (p, q) in rR))


def parse_ghlp_56_58(vs_vals, tr5_pos):
    s = open("submission/PC-007747/ref_data/Atilde_W.txt").read().strip()
    body = s[1:-1]
    rows, buf, depth = [], [], 0
    for ch in body:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0:
            rows.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    if buf:
        rows.append("".join(buf).strip())

    v1, v2, v3, v4, v5 = sp.symbols("v1 v2 v3 v4 v5")
    vs_sym = [v1, v2, v3, v4, v5]
    Delta_sym = (
        v1**2 * (v2 - v5)**2 + (v2 * v3 + v4 * (-v3 + v5))**2
        + 2 * v1 * (-(v2**2 * v3) + v4 * (v3 - v5) * v5 + v2 * (v4 * v5 + v3 * (v4 + v5)))
    )
    sq_sym = sp.sqrt(Delta_sym)
    cyc = lambda e, k: e.subs({vs_sym[i]: vs_sym[(i + k) % 5] for i in range(5)}, simultaneous=True)
    W = {}
    for k in range(5):
        W[1 + k] = cyc(v1, k)
        W[16 + k] = cyc(v4 - v1 - v2, k)
        num = cyc(v1 * v2 - v2 * v3 + v3 * v4 - v1 * v5 - v4 * v5, k) - sq_sym
        den = cyc(v1 * v2 - v2 * v3 + v3 * v4 - v1 * v5 - v4 * v5, k) + sq_sym
        W[26 + k] = num / den
    W[31] = sq_sym
    sub_v = dict(zip(vs_sym, vs_vals))
    dD = [sp.diff(Delta_sym, vs_sym[m]).subs(sub_v) for m in range(5)]
    dLogW = {}
    for idx, wexpr in W.items():
        dLogW[idx] = []
        for m in range(5):
            if idx == 31:
                dLogW[idx].append(sp.cancel(dD[m] / (2 * tr5_pos**2)))
            else:
                sd = sp.Symbol("SQ_D")
                wd = wexpr.subs(sq_sym, sd)
                wv = wd.subs(sub_v).subs(sd, tr5_pos)
                dw = sp.diff(wd, vs_sym[m]) + sp.diff(wd, sd) * dD[m] / (2 * sd)
                dLogW[idx].append(sp.cancel(dw.subs(sub_v).subs(sd, tr5_pos) / wv))
    dA = [sp.zeros(3, 3) for _ in range(5)]
    for i, r1 in enumerate([56, 57, 58]):
        cols = [c.strip() for c in rows[r1 - 1][1:-1].split(",")]
        for j, c1 in enumerate([56, 57, 58]):
            es = re.sub(r"Log\[W\[(\d+)\]\]", r"LW\1", " ".join(cols[c1 - 1].split()))
            sm = {f"LW{w}": sp.Symbol(f"LW{w}") for w in W}
            lin = eval(es, {"__builtins__": {}}, sm)
            for w in W:
                cw = sp.expand(lin).coeff(sm[f"LW{w}"])
                if cw != 0:
                    for m in range(5):
                        dA[m][i, j] += cw * dLogW[w][m]
    return [M.applyfunc(sp.cancel) for M in dA]


def make_seed4():
    # Fresh generic rational 4D 5-pt seed (independent of Seed 3; from verify-011333)
    vs = [sp.Integer(1), sp.Integer(7), sp.Integer(17), sp.Integer(2), sp.Rational(12, 5)]
    v1, v2, v3, v4, v5 = vs
    Delta = (
        v1**2 * (v2 - v5)**2 + (v2 * v3 + v4 * (-v3 + v5))**2
        + 2 * v1 * (-(v2**2 * v3) + v4 * (v3 - v5) * v5 + v2 * (v4 * v5 + v3 * (v4 + v5)))
    )
    tr5_pos = sp.sqrt(Delta)
    assert tr5_pos == sp.Rational(438, 5)
    return vs, tr5_pos


def extract_4_lines(Del_in, det_A, z4, z9):
    """Extract (L0, L1, L2, L3) and (c_Delta, c_A) from Del_in = c_Delta*L0*L1*L2/L3, det_A = c_A*L0*L1*L2*L3."""
    num_d, den_d = sp.fraction(sp.cancel(Del_in))
    c_num, f_num = sp.factor_list(num_d)
    c_den, f_den = sp.factor_list(den_d)
    assert len(f_num) == 3 and all(e == 1 for _, e in f_num), f"Unexpected numerator factors: {f_num}"
    assert len(f_den) == 1 and f_den[0][1] == 1, f"Unexpected denominator factors: {f_den}"
    # Put L0 proportional to z9 first, then sort (L1, L2) deterministically by |coeff(z4)|
    lin_num = [f for f, _ in f_num]
    l0_list = [f for f in lin_num if sp.diff(f, z4) == 0]
    assert len(l0_list) == 1, f"No unique L0=z9 line in {lin_num}"
    L0 = l0_list[0]
    others = sorted([f for f in lin_num if f != L0], key=lambda f: (abs(sp.Poly(f, z4).coeff_monomial(z4)), str(f)))
    L1, L2 = others[0], others[1]
    L3 = f_den[0][0]
    c_Delta = sp.Rational(c_num, c_den) if (isinstance(c_num, sp.Integer) and isinstance(c_den, sp.Integer)) else sp.cancel(c_num / c_den)
    c_A = sp.cancel(det_A / (L0 * L1 * L2 * L3))
    assert z4 not in c_A.free_symbols and z9 not in c_A.free_symbols
    assert sp.simplify(Del_in / (L0 * L1 * L2 / L3) - c_Delta) == 0
    # Verify all 4 lines are in general position (no two parallel, no triple intersection)
    Ls = [L0, L1, L2, L3]
    for i in range(4):
        for j in range(i + 1, 4):
            det_ij = sp.diff(Ls[i], z4) * sp.diff(Ls[j], z9) - sp.diff(Ls[i], z9) * sp.diff(Ls[j], z4)
            assert det_ij != 0, f"Parallel lines L{i}={Ls[i]} and L{j}={Ls[j]}"
    pts = []
    for i in range(4):
        for j in range(i + 1, 4):
            sol = sp.solve([Ls[i], Ls[j]], [z4, z9])
            pts.append((sp.cancel(sol[z4]), sp.cancel(sol[z9])))
    assert len(set(pts)) == 6, f"Non-generic triple intersection: {pts}"
    return Ls, sp.cancel(c_Delta), sp.cancel(c_A)


def analyze_seed(label, vs, tr5_pos):
    v1, v2, v3, v4, v5 = vs
    eps, z4, z9, z10, z11 = sp.symbols("eps z4 z9 z10 z11")
    s12, s23, s34, s45, s51 = v1, v2, v3, v4, v5
    s13 = v4 - v1 - v2; s24 = v5 - v2 - v3; s14 = v2 - v4 - v5; s123 = v4

    Gp = sp.Matrix([
        [0, s12 / 2, s13 / 2, s14 / 2],
        [s12 / 2, 0, s23 / 2, s24 / 2],
        [s13 / 2, s23 / 2, 0, s34 / 2],
        [s14 / 2, s24 / 2, s34 / 2, 0],
    ])
    Gp_inv = Gp.inv()
    u1 = sp.Matrix([sp.Integer(0), -s12 / 2, (-z4 + s12 - s123) / 2, (-z9 + z4 + s123) / 2])
    u2 = sp.Matrix([-z10 / 2, (-z11 + z10 - s12) / 2, (z11 + s12 - s123) / 2, s123 / 2])
    mu11 = sp.expand((u1.T * Gp_inv * u1)[0, 0])
    mu22 = sp.expand((u2.T * Gp_inv * u2)[0, 0])
    mu12 = sp.expand((u1.T * Gp_inv * u2)[0, 0])
    det_mu = sp.expand(mu11 * mu22 - mu12**2)

    p_in = sp.Poly(det_mu, z10, z11)
    A_in = sp.Matrix([[p_in.coeff_monomial(z10**2), p_in.coeff_monomial(z10 * z11) / 2],
                      [p_in.coeff_monomial(z10 * z11) / 2, p_in.coeff_monomial(z11**2)]])
    g_in = sp.Matrix([p_in.coeff_monomial(z10) / 2, p_in.coeff_monomial(z11) / 2])
    c_in = p_in.coeff_monomial(1)
    A_inv = A_in.inv().applyfunc(sp.cancel)
    xs = (-A_inv * g_in).applyfunc(sp.cancel)
    Del_in = sp.factor(c_in + (g_in.T * xs)[0, 0])
    det_A = sp.factor(A_in.det())

    Ls, c_Delta, c_A = extract_4_lines(Del_in, det_A, z4, z9)
    L0, L1, L2, L3 = Ls
    c_prod = sp.cancel(c_A * c_Delta)
    assert c_prod > 0
    K_true = sp.simplify(sp.Integer(1) / (abs(Gp.det()) * sp.sqrt(c_prod)))
    assert K_true.is_rational, f"K_true not rational: {K_true}"
    # Verify exact rescaling invariance: 64 / K_true is the exact factor leaked if K_true is omitted!
    raw_leak = sp.cancel(sp.Integer(64) / K_true)
    print(f"\n=== [{label}] v={[str(x) for x in vs]}, |tr5|={tr5_pos} ===")
    print(f"  Lines: L0={L0}, L1={L1}, L2={L2}, L3={L3}")
    print(f"  K_true = 1/(|det G_p|*sqrt(c_A*c_Delta)) = {K_true}  (64/K_true = {raw_leak})")

    def wedge(f, g):
        return sp.cancel((sp.diff(f, z4) * sp.diff(g, z9) - sp.diff(f, z9) * sp.diff(g, z4)) / (f * g))

    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    w_map = {(i, j): wedge(Ls[i], Ls[j]) for i, j in pairs}
    wforms = [w_map[p] for p in pairs]

    if label == "seed_3":
        # Cross-check Matsumoto formula 9/9 against recursive fibration at generic rational exponents!
        a_test = [sp.Rational(-1, 5), sp.Rational(-1, 7), sp.Rational(-1, 11), sp.Rational(1, 13)]
        w4_t = sp.cancel(sum(av * sp.diff(f, z4) / f for av, f in zip(a_test, Ls)))
        w9_t = sp.cancel(sum(av * sp.diff(f, z9) / f for av, f in zip(a_test, Ls)))
        e1_t = [1 / (L1 * L2), 1 / (L1 * L3)]
        bas_p = [(0, 1), (0, 2), (1, 2)]
        C_fib = intersection_matrix_multivar([w4_t, w9_t], [z4, z9], [e1_t], [e1_t], [w_map[p] for p in bas_p], [w_map[p] for p in bas_p])
        C_mat_t = sp.Matrix([[matsumoto_4line(a_test, {p1: 1}, {p2: 1}) for p2 in bas_p] for p1 in bas_p])
        assert C_fib == C_mat_t
        print("  Cross-check: Matsumoto 4-line formula == recursive fibration 9/9 EXACTLY!")

    # Express GHLP [I_56, I_57, I_58] (WITH exact Baikov prefactor K_true!) as exact dlog(L_i) ^ dlog(L_j) 2-forms!
    sub_data = json.load(open("submission/PC-007747/ref_data/ghlp_subsectors_top.json"))["1m_dbox_11101111"]
    v1s, v2s, v3s, v4s, v5s, SQ = sp.symbols("v1 v2 v3 v4 v5 SQ")
    sv0 = {v1s: v1, v2s: v2, v3s: v3, v4s: v4, v5s: v5, SQ: tr5_pos}
    tc_p = {
        nm: {gk: sp.sympify(cs, locals={"v1": v1s, "v2": v2s, "v3": v3s, "v4": v4s, "v5": v5s, "eps": eps, "SQ": SQ}) / eps**4
             for gk, cs in sub_data[nm].items()}
        for nm in ("I_56", "I_57", "I_58")
    }
    cs_list = []
    psis = []
    syms_c = sp.symbols("c0:6")
    for nm in ("I_56", "I_57", "I_58"):
        N0 = sum(sp.cancel(ce.subs(sv0)) * (z9 * xs[0] if gk.endswith("_m1_m1_0") else (z9 if gk.endswith("_m1_0_0") else 1))
                 for gk, ce in tc_p[nm].items())
        f = sp.cancel(K_true * N0 / (L0 * L1 * L2))
        psis.append(f)
        pdiff = sp.Poly(sp.expand(sp.numer(sp.cancel(f - sum(c * wf for c, wf in zip(syms_c, wforms))))), z4, z9)
        sol = sp.solve(pdiff.coeffs(), syms_c)
        assert len(sol) == 6
        cd = {pairs[k]: sol[syms_c[k]] for k in range(6) if sol[syms_c[k]] != 0}
        cs_list.append(cd)
    print("  Exact dlog decompositions (with K_true) of [I_56, I_57, I_58]:", cs_list)
    assert all(abs(v) == 64 for v in cs_list[0].values()) and len(cs_list[0]) == 3
    assert all(abs(v) == 64 for v in cs_list[1].values()) and len(cs_list[1]) == 1

    a_eps = [-eps, -eps, -eps, eps]
    C_true = sp.Matrix([[matsumoto_4line(a_eps, cl, cr) for cr in cs_list] for cl in cs_list])
    C_target = (sp.Integer(64) / eps)**2 * sp.Matrix([[3, -1, 0], [-1, 0, 0], [0, 0, sp.Rational(-1, 16)]])
    assert (C_true - C_target).applyfunc(sp.cancel) == sp.zeros(3, 3), f"Unexpected C_true: {C_true}"
    C_inv = C_true.inv().applyfunc(sp.cancel)
    Om_dlog = []
    for j in range(3):
        d = {}
        for l in range(3):
            for k, val in cs_list[l].items():
                d[k] = sp.cancel(d.get(k, 0) + C_inv[l, j] * val)
        Om_dlog.append({k: sp.factor(v) for k, v in d.items() if v != 0})
    assert sp.Matrix([[matsumoto_4line(a_eps, cs_list[k], Om_dlog[j]) for j in range(3)] for k in range(3)]) == sp.eye(3)
    print("  C_true * (eps/64)^2 =", (C_true * eps**2 / 64**2).tolist(), "  [EXACT: (64/eps)^2 * diag([[3,-1],[-1,0]], -1/16)]")
    print("  Omega_56 =", Om_dlog[0])
    print("  Verified <I_K | Omega_J> == I_3 EXACTLY in eps!")

    # Compute the 3 interior critical points of log(L0*L1*L2/L3) to 50 digits!
    logU_g = [-sp.diff(sp.log(L0 * L1 * L2 / L3), z4), -sp.diff(sp.log(L0 * L1 * L2 / L3), z9)]
    eq_n1 = sp.numer(sp.cancel(logU_g[0]))
    eq_n2 = sp.numer(sp.cancel(logU_g[1]))
    res_z9 = sp.factor(sp.resultant(eq_n1, eq_n2, z4))
    cub = [f for f, _ in sp.factor_list(res_z9)[1] if sp.Poly(f, z9).degree() == 3][0]
    z9_roots = mp.polyroots([mp.mpf(str(c)) for c in sp.Poly(cub, z9).all_coeffs()], maxsteps=200, extraprec=40)
    crit_50 = []
    for rz9 in z9_roots:
        p4 = sp.Poly(eq_n1, z4)
        p4_fn = [sp.lambdify(z9, c, "mpmath") for c in p4.all_coeffs()]
        p4_c = [fn(rz9) for fn in p4_fn]
        eq2_fn = sp.lambdify((z4, z9), eq_n2, "mpmath")
        for rz4 in mp.polyroots(p4_c, maxsteps=200, extraprec=40):
            if abs(eq2_fn(rz4, rz9)) < mp.mpf("1e-25"):
                crit_50.append((rz4, rz9))
    assert len(crit_50) == 3

    H0_sp = sp.Matrix([[sp.diff(logU_g[0], z4), sp.diff(logU_g[0], z9)],
                       [sp.diff(logU_g[1], z4), sp.diff(logU_g[1], z9)]])
    Om0_exprs = [sum(sp.cancel(v / eps**2) * w_map[k] for k, v in od.items()) for od in Om_dlog]

    detH_expr = H0_sp[0, 0] * H0_sp[1, 1] - H0_sp[0, 1] * H0_sp[1, 0]
    detH_fn = sp.lambdify((z4, z9), detH_expr, "mpmath")
    psi_fns = [sp.lambdify((z4, z9), p, "mpmath") for p in psis]
    Om0_fns = [sp.lambdify((z4, z9), o, "mpmath") for o in Om0_exprs]

    # Cross-check C_true * eps^2 == 50-digit localization!
    C_loc = [[mp.mpc(0) for _ in range(3)] for _ in range(3)]
    for pt in crit_50:
        dH = detH_fn(pt[0], pt[1])
        pv = [fn(pt[0], pt[1]) for fn in psi_fns]
        for i in range(3):
            for j in range(3):
                C_loc[i][j] += (-1)**2 * pv[i] * pv[j] / dH
    max_c_err = max(abs(C_loc[i][j] - mp.mpf(str((C_true[i, j] * eps**2).evalf(50)))) for i in range(3) for j in range(3))
    print(f"  Cross-check: max |C_loc - C_Matsumoto| (50-digit) = {mp.nstr(max_c_err, 5)}")
    assert max_c_err < mp.mpf("1e-35")

    # Verify 5/5 DE match against Atilde_W.txt rows 56-58 (45/45 entries to <1e-35)!
    h = sp.Symbol("h_d")
    trunc1 = lambda e: sp.expand(e).subs(h, 0) + h * sp.expand(e).coeff(h, 1)
    dA_ghlp = parse_ghlp_56_58(vs, tr5_pos)
    de_errs = []
    for m in range(5):
        vsh = [vs[i] + (h if i == m else 0) for i in range(5)]
        vv1, vv2, vv3, vv4, vv5 = vsh
        ss12, ss23, ss34, ss45, ss51 = vv1, vv2, vv3, vv4, vv5
        ss13 = vv4 - vv1 - vv2; ss24 = vv5 - vv2 - vv3; ss14 = vv2 - vv4 - vv5; ss123 = vv4
        Gph = sp.Matrix([[0, ss12 / 2, ss13 / 2, ss14 / 2], [ss12 / 2, 0, ss23 / 2, ss24 / 2],
                         [ss13 / 2, ss23 / 2, 0, ss34 / 2], [ss14 / 2, ss24 / 2, ss34 / 2, 0]])
        G0 = Gph.subs(h, 0); G1 = Gph.diff(h); G0i = G0.inv(); Gpi_h = G0i - h * G0i * G1 * G0i
        u1h = sp.Matrix([sp.Integer(0), -ss12 / 2, (-z4 + ss12 - ss123) / 2, (-z9 + z4 + ss123) / 2])
        u2h = sp.Matrix([-z10 / 2, (-z11 + z10 - ss12) / 2, (z11 + ss12 - ss123) / 2, ss123 / 2])
        dm_h = trunc1(trunc1((u1h.T * Gpi_h * u1h)[0, 0]) * trunc1((u2h.T * Gpi_h * u2h)[0, 0]) - trunc1((u1h.T * Gpi_h * u2h)[0, 0])**2)
        pi_h = sp.Poly(dm_h, z10, z11)
        Ah = sp.Matrix([[trunc1(pi_h.coeff_monomial(z10**2)), trunc1(pi_h.coeff_monomial(z10 * z11) / 2)],
                        [trunc1(pi_h.coeff_monomial(z10 * z11) / 2), trunc1(pi_h.coeff_monomial(z11**2))]])
        A0 = Ah.subs(h, 0); A1 = Ah.diff(h); A0i = A0.inv()
        gh = sp.Matrix([trunc1(pi_h.coeff_monomial(z10) / 2), trunc1(pi_h.coeff_monomial(z11) / 2)])
        g0v = gh.subs(h, 0); g1v = gh.diff(h); ch = trunc1(pi_h.coeff_monomial(1))
        xs0 = -A0i * g0v; xs1 = -A0i * g1v + A0i * A1 * A0i * g0v
        Del0 = ch.subs(h, 0) + (g0v.T * xs0)[0, 0]
        Del1 = ch.diff(h) + (g1v.T * xs0 + g0v.T * xs1)[0, 0]
        dl_fn = sp.lambdify((z4, z9), -Del1 / Del0, "mpmath")
        M_num = [[mp.mpc(0) for _ in range(3)] for _ in range(3)]
        for pt in crit_50:
            dH = detH_fn(pt[0], pt[1])
            dlv = dl_fn(pt[0], pt[1])
            pv = [fn(pt[0], pt[1]) for fn in psi_fns]
            ov = [fn(pt[0], pt[1]) for fn in Om0_fns]
            for i in range(3):
                for j in range(3):
                    M_num[i][j] += (-1)**2 * (dlv * pv[i]) * ov[j] / dH
        err = max(abs(M_num[i][j] - mp.mpf(str(dA_ghlp[m][i, j].evalf(50)))) for i in range(3) for j in range(3))
        print(f"  [56,57,58] v_{m+1}: max |Baikov_loc - GHLP| = {mp.nstr(err, 5)}")
        de_errs.append(float(err))
        assert err < mp.mpf("1e-35"), f"DE mismatch at v_{m+1}: {err}"

    return {
        "v": [str(x) for x in vs],
        "tr5_pos": str(tr5_pos),
        "lines": {"L0": str(L0), "L1": str(L1), "L2": str(L2), "L3": str(L3)},
        "K_true": str(K_true),
        "leaked_factor_without_K_true": str(raw_leak),
        "dlog_decomps": [{str(k): str(v) for k, v in d.items()} for d in cs_list],
        "C_true_exact": [[str(x) for x in r] for r in C_true.tolist()],
        "C_true_times_eps2_over_64sq": [[str(x) for x in r] for r in (C_true * eps**2 / 64**2).tolist()],
        "Omega_dlog": [{str(k): str(v) for k, v in d.items()} for d in Om_dlog],
        "matsumoto_vs_loc_max_err": float(max_c_err),
        "de_max_errs_v1_to_v5": de_errs,
    }


def main():
    r3 = analyze_seed("seed_3", *make_seed3())
    r4 = analyze_seed("seed_4", *make_seed4())
    # Verify exact kinematic-independence of C_true across Seed 3 and Seed 4!
    assert r3["C_true_exact"] == r4["C_true_exact"]
    out = {
        "status": "ALL_PASS",
        "kinematic_independent_C_true": r3["C_true_exact"],
        "note_non_generic": "Generic kinematics required (4 lines in general position); Seed 1 makes L1 = 7*z9 - 3 parallel to L0 = z9.",
        "seed_3": r3,
        "seed_4": r4,
    }
    json.dump(out, open("submission/PC-007747/out_06_1m_dbox_56_58.json", "w"), indent=2)
    print("\nSaved submission/PC-007747/out_06_1m_dbox_56_58.json (Seed 3 & Seed 4 EXACT match!)")


if __name__ == "__main__":
    main()
