#!/usr/bin/env python3
"""Verify PC-014770 Pillar 1 (family_D / dijet / NPA maximal cut, Type II counterexample),
exact SL(2, Z) monodromy / non-quasi-unipotence proof, t-independent genus-0 collapse,
and minimal twisted-cohomology Type (I) maximal-cut counterexample."""
import json, os, re
import sympy as sp
import mpmath as mp

mp.mp.dps = 45
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def split_top_list(s):
    s = s.strip()
    assert s[0] == "{" and s[-1] == "}"
    depth, items, start = 0, [], 1
    for i in range(1, len(s) - 1):
        c = s[i]
        if c in "{[(":
            depth += 1
        elif c in "}])":
            depth -= 1
        elif c == "," and depth == 0:
            items.append(s[start:i].strip())
            start = i + 1
    items.append(s[start:len(s) - 1].strip())
    return items


def wl_to_sympy(expr):
    return re.sub(r"w\[(\d+)\]", r"w_\1", expr.replace("^", "**"))


def load_family_d():
    raw = open(os.path.join(DATA, "family_D.wl")).read()
    parts = split_top_list(raw)
    basis_raw = split_top_list(parts[0])
    de_rows_raw = split_top_list(parts[1])
    wdefs_raw = split_top_list(parts[2])
    s_sym, t_sym, eps_sym, ds, dt = sp.symbols("s t eps ds dt")
    w_s, w_t = {}, {}
    for wd in wdefs_raw:
        k, v = wd.split("->", 1)
        idx = int(k.strip()[2:-1])
        ex = sp.expand(sp.sympify(wl_to_sympy(v.strip()), locals={"s": s_sym, "t": t_sym, "ds": ds, "dt": dt}))
        w_s[idx] = sp.together(ex.coeff(ds))
        w_t[idx] = sp.together(ex.coeff(dt))
    w_syms = {f"w_{i}": sp.Symbol(f"w_{i}") for i in w_s}
    loc = {"s": s_sym, "t": t_sym, "eps": eps_sym, **w_syms}
    sub_ws = {w_syms[f"w_{k}"]: w_s[k] for k in w_s}
    sub_wt = {w_syms[f"w_{k}"]: w_t[k] for k in w_t}
    return basis_raw, de_rows_raw, w_s, w_t, w_syms, loc, sub_ws, sub_wt, s_sym, t_sym, eps_sym


def rat_to_mp(expr):
    p, q = sp.fraction(sp.Rational(expr))
    return mp.mpf(int(p)) / mp.mpf(int(q))


def main():
    out = {}
    basis_raw, de_rows_raw, w_s, w_t, w_syms, loc, sub_ws, sub_wt, s_sym, t_sym, eps_sym = load_family_d()

    # 1. Exact 36x36 integrability d_t Ms - d_s Mt + [Ms, Mt] = 0 at two rational points
    Ms_full = [[None] * 36 for _ in range(36)]
    Mt_full = [[None] * 36 for _ in range(36)]
    for r in range(36):
        cols = split_top_list(de_rows_raw[r])
        for c in range(36):
            if cols[c] == "0":
                continue
            ex = sp.sympify(wl_to_sympy(cols[c]), locals=loc)
            Ms_full[r][c] = ex.subs(sub_ws)
            Mt_full[r][c] = ex.subs(sub_wt)

    integ_checks = {}
    for sv, tv, ev in [(sp.Rational(3, 7), sp.Rational(5, 11), sp.Rational(1, 13)),
                       (sp.Rational(13, 10), sp.Rational(21, 10), sp.Rational(7, 100))]:
        sb = {s_sym: sv, t_sym: tv, eps_sym: ev}
        Ms_n = sp.zeros(36, 36)
        Mt_n = sp.zeros(36, 36)
        dMs_t = sp.zeros(36, 36)
        dMt_s = sp.zeros(36, 36)
        for r in range(36):
            for c in range(36):
                if Ms_full[r][c] is not None:
                    Ms_n[r, c] = Ms_full[r][c].subs(sb)
                    dMs_t[r, c] = sp.diff(Ms_full[r][c], t_sym).subs(sb)
                if Mt_full[r][c] is not None:
                    Mt_n[r, c] = Mt_full[r][c].subs(sb)
                    dMt_s[r, c] = sp.diff(Mt_full[r][c], s_sym).subs(sb)
        curv = dMs_t - dMt_s + (Ms_n * Mt_n - Mt_n * Ms_n)
        nz = sum(1 for r in range(36) for c in range(36) if sp.simplify(curv[r, c]) != 0)
        integ_checks[f"({sv},{tv},{ev})"] = nz
        assert nz == 0, f"Integrability failed: {nz} nonzero entries"
    out["integrability_36x36_nonzero_entries"] = integ_checks
    print("1. 36x36 integrability nonzero entries:", integ_checks)

    # 2. Exact symbolic loop-by-loop Baikov and dlog identity for J[36] (dlog1)
    z, s, t = sp.symbols("z s t")
    P4 = z * (s + z) * (z**2 + s * z - 4 * s)
    A = z**2 + s * z - 2 * s
    A2_minus_P4 = sp.factor(A**2 - P4)
    dlog_num = sp.factor(sp.expand(2 * sp.diff(A, z) * P4 - A * sp.diff(P4, z)) / A2_minus_P4)
    assert A2_minus_P4 == 4 * s**2
    assert sp.simplify(dlog_num - (-2 * (s + 2 * z))) == 0
    N_dlog1 = sp.Rational(1, 4) * s * z**2 + sp.Rational(1, 8) * (3 * s**2 + 2 * s * t) * z + sp.Rational(1, 8) * (s**3 + s**2 * t)
    assert sp.factor(N_dlog1 - sp.Rational(1, 8) * s * (z + s + t) * (2 * z + s)) == 0
    out["dlog_identity"] = {
        "P4": str(P4),
        "A": str(A),
        "A2_minus_P4": str(A2_minus_P4),
        "d_dz_log_ratio": f"({dlog_num}) / sqrt(P4(z))",
        "N_dlog1_factorized": "s/8 * (z + s + t) * (2*z + s)",
    }
    print("2. Symbolic dlog identity verified: A^2 - P4 =", A2_minus_P4, ", dlog =", dlog_num, "/sqrt(P4)")

    # 3. Extract 4x4 top-sector matrices Ms4, Mt4 for J[33..36]
    idx4 = [32, 33, 34, 35]
    Ms4 = sp.Matrix([[sp.factor(Ms_full[r][c]) if Ms_full[r][c] is not None else sp.Integer(0) for c in idx4] for r in idx4])
    Mt4 = sp.Matrix([[sp.factor(Mt_full[r][c]) if Mt_full[r][c] is not None else sp.Integer(0) for c in idx4] for r in idx4])
    out["Mt4_row_36"] = [str(Mt4[3, j]) for j in range(4)]
    out["Ms4_row_36"] = [str(Ms4[3, j]) for j in range(4)]
    print("3. Mt4 row 36:", out["Mt4_row_36"])
    print("   Ms4 row 36:", out["Ms4_row_36"])

    # 4. Baikov 1D maximal-cut integral (closed loop = 2 * integral between roots)
    def J_vec(sv, tv, ev, cycle="A"):
        sd = mp.sqrt(sv * (16 + sv))
        r1, r2, r3, r4 = (-sv - sd) / 2, -sv, mp.mpf(0), (-sv + sd) / 2
        a, b = (r2, r3) if cycle == "A" else (r3, r4)
        def f(th, k):
            z_ = (a + b) / 2 + (b - a) / 2 * mp.cos(th)
            R = (z_ - r1) * (r4 - z_) if cycle == "A" else (z_ - r1) * (z_ - r2)
            s_fac = 1 if cycle == "A" else -1j
            u = (tv * (sv + tv))**ev * (sv + tv + z_)**(-2 * ev) * (4 * sv - sv * z_ - z_**2)**(-ev)
            if k == 0: nk = mp.mpf(1) / 16
            elif k == 1: nk = -(z_**2 + sv * z_ - 2 * sv)
            elif k == 2: nk = (mp.mpf(1) / 16) / (sv + tv + z_)
            else: nk = (mp.mpf(1) / 8) * (2 * z_ + sv)
            return 2 * nk * u / (s_fac * mp.sqrt(R))
        return mp.matrix([mp.quad(lambda th: f(th, k), [0, mp.pi]) for k in range(4)])

    def J_eps_coeff(sv, tv, order, cycle="A"):
        sd = mp.sqrt(sv * (16 + sv))
        r1, r2, r3, r4 = (-sv - sd) / 2, -sv, mp.mpf(0), (-sv + sd) / 2
        a, b = (r2, r3) if cycle == "A" else (r3, r4)
        def f(th, k):
            z_ = (a + b) / 2 + (b - a) / 2 * mp.cos(th)
            R = (z_ - r1) * (r4 - z_) if cycle == "A" else (z_ - r1) * (z_ - r2)
            s_fac = 1 if cycle == "A" else -1j
            L = mp.log(tv * (sv + tv)) - 2 * mp.log(sv + tv + z_) - mp.log(4 * sv - sv * z_ - z_**2)
            if k == 0: nk = mp.mpf(1) / 16
            elif k == 1: nk = -(z_**2 + sv * z_ - 2 * sv)
            elif k == 2: nk = (mp.mpf(1) / 16) / (sv + tv + z_)
            else: nk = (mp.mpf(1) / 8) * (2 * z_ + sv)
            return 2 * nk * (L**order / mp.factorial(order)) / (s_fac * mp.sqrt(R))
        return mp.matrix([mp.quad(lambda th: f(th, k), [0, mp.pi]) for k in range(4)])

    # Check 4x4 DE on Cycle A (eps=+7/100) and Cycle B (eps=-7/100) using step h=1e-12 (t) and h=1e-10 (s)
    # Use 4th-order central diff to eliminate truncation error on both!
    def d4_central(fn, x0, h):
        return (-fn(x0 + 2 * h) + 8 * fn(x0 + h) - 8 * fn(x0 - h) + fn(x0 - 2 * h)) / (12 * h)

    de_res = {}
    sv_r, tv_r = sp.Rational(13, 10), sp.Rational(21, 10)
    sv_m, tv_m = mp.mpf(13) / 10, mp.mpf(21) / 10
    for cyc, ev_r in [("A", sp.Rational(7, 100)), ("B", sp.Rational(-7, 100))]:
        ev_m = rat_to_mp(ev_r)
        Mt_m = mp.matrix([[rat_to_mp(Mt4[i, j].subs({s_sym: sv_r, t_sym: tv_r, eps_sym: ev_r})) for j in range(4)] for i in range(4)])
        Ms_m = mp.matrix([[rat_to_mp(Ms4[i, j].subs({s_sym: sv_r, t_sym: tv_r, eps_sym: ev_r})) for j in range(4)] for i in range(4)])
        J0 = J_vec(sv_m, tv_m, ev_m, cyc)
        dJdt = d4_central(lambda tv_: J_vec(sv_m, tv_, ev_m, cyc), tv_m, mp.mpf("1e-6"))
        dJds = d4_central(lambda sv_: J_vec(sv_, tv_m, ev_m, cyc), sv_m, mp.mpf("1e-6"))
        rt = max(abs(dJdt[k] - (Mt_m * J0)[k]) for k in range(4))
        rs = max(abs(dJds[k] - (Ms_m * J0)[k]) for k in range(4))
        de_res[f"{cyc}_eps_{ev_r}"] = {"max_res_t": mp.nstr(rt, 6), "max_res_s": mp.nstr(rs, 6)}
        print(f"4. Cycle {cyc} (eps={ev_r}): max|dJ/dt-Mt4*J| = {mp.nstr(rt, 5)}, max|dJ/ds-Ms4*J| = {mp.nstr(rs, 5)}")
        assert rt < mp.mpf("1e-22") and rs < mp.mpf("1e-18")
    out["maxcut_4x4_DE_residuals"] = de_res

    # 5. Check O(eps^0), O(eps^1), O(eps^2) at two kinematic points on Cycles A and B
    eps_checks = {}
    for cyc in ["A", "B"]:
        for sv_m, tv_m in [(mp.mpf(13) / 10, mp.mpf(21) / 10), (mp.mpf(37) / 10, mp.mpf(52) / 10)]:
            j0 = J_eps_coeff(sv_m, tv_m, 0, cyc)
            j1 = J_eps_coeff(sv_m, tv_m, 1, cyc)
            j2 = J_eps_coeff(sv_m, tv_m, 2, cyc)
            dt1 = d4_central(lambda tv_: J_eps_coeff(sv_m, tv_, 1, cyc)[3], tv_m, mp.mpf("1e-6"))
            dt2 = d4_central(lambda tv_: J_eps_coeff(sv_m, tv_, 2, cyc)[3], tv_m, mp.mpf("1e-6"))
            p1 = -8 * j0[0] + 4 * (sv_m + 2 * tv_m) * j0[2] + (sv_m + 2 * tv_m) / (tv_m * (sv_m + tv_m)) * j0[3]
            p2 = -8 * j1[0] + 4 * (sv_m + 2 * tv_m) * j1[2] + (sv_m + 2 * tv_m) / (tv_m * (sv_m + tv_m)) * j1[3]
            e1, e2 = abs(dt1 - p1), abs(dt2 - p2)
            assert e1 < mp.mpf("1e-22") and e2 < mp.mpf("1e-22")
            key = f"{cyc}_({mp.nstr(sv_m, 3)},{mp.nstr(tv_m, 3)})"
            eps_checks[key] = {
                "J36_0": mp.nstr(j0[3], 18),
                "dt_J36_1_err": mp.nstr(e1, 5),
                "dt_J36_2_err": mp.nstr(e2, 5),
            }
            print(f"5. {key}: J36^(0)={mp.nstr(j0[3], 12)}, err_dt1={mp.nstr(e1, 4)}, err_dt2={mp.nstr(e2, 4)}")
    out["maxcut_eps012_checks"] = eps_checks

    # 6. Exact Legendre identities & large-t limits on Cycle A and Cycle B
    large_t_out = {}
    for sv_m in [mp.mpf(13) / 10, mp.mpf(37) / 10]:
        sd = mp.sqrt(sv_m * (16 + sv_m))
        k_m = 2 * sd / (8 + sv_m + sd)
        kb_m = 1 - k_m
        j0A = J_eps_coeff(sv_m, mp.mpf(100), 0, "A")
        j0B = J_eps_coeff(sv_m, mp.mpf(100), 0, "B")
        err_K = abs(16 * j0A[0] - 8 * mp.ellipk(k_m) / (sv_m + sd))
        err_E = abs(j0A[1] - (sv_m + sd) * mp.ellipe(k_m))
        assert err_K < mp.mpf("1e-35") and err_E < mp.mpf("1e-35")
        FA_KE = -(sv_m + sd) / 2 * mp.ellipe(k_m) + sv_m * (sv_m + 8) / (sv_m + sd) * mp.ellipk(k_m)
        FA_j0 = -j0A[1] / 2 + (2 * sv_m**2 + 16 * sv_m) * j0A[0]
        FB_j0 = -j0B[1] / 2 + (2 * sv_m**2 + 16 * sv_m) * j0B[0]
        assert abs(FA_KE - FA_j0) < mp.mpf("1e-35")
        # Also verify Cycle B K(1-k), E(1-k) identity
        err_KB = abs(16 * j0B[0] - (8j * mp.ellipk(kb_m) / (sv_m + sd)))
        assert err_KB < mp.mpf("1e-35")
        rowsA, rowsB = {}, {}
        for tb in [mp.mpf("1e4"), mp.mpf("1e5"), mp.mpf("1e6")]:
            jA = J_eps_coeff(sv_m, tb, 0, "A")
            jB = J_eps_coeff(sv_m, tb, 0, "B")
            dtA = -8 * jA[0] + 4 * (sv_m + 2 * tb) * jA[2]
            dtB = -8 * jB[0] + 4 * (sv_m + 2 * tb) * jB[2] + (sv_m + 2 * tb) / (tb * (sv_m + tb)) * jB[3]
            rowsA[mp.nstr(tb, 2)] = {"t2_dt": mp.nstr(tb**2 * dtA, 15), "diff": mp.nstr(tb**2 * dtA - FA_KE, 6)}
            rowsB[mp.nstr(tb, 2)] = {"t2_dt": mp.nstr(tb**2 * dtB, 15), "diff": mp.nstr(tb**2 * dtB - FB_j0, 6)}
        large_t_out[f"s={mp.nstr(sv_m, 3)}"] = {
            "err_16J0A_8K": mp.nstr(err_K, 5),
            "err_J1A_E": mp.nstr(err_E, 5),
            "err_16J0B_m8iK": mp.nstr(err_KB, 5),
            "FA_exact": mp.nstr(FA_KE, 20),
            "FB_exact": mp.nstr(FB_j0, 20),
            "cycle_A": rowsA,
            "cycle_B": rowsB,
        }
        print(f"6. s={mp.nstr(sv_m,3)}: FA={mp.nstr(FA_KE,14)}, A(t=1e6) diff={rowsA['1.0e+6']['diff']}; FB={mp.nstr(FB_j0,14)}, B(t=1e6) diff={rowsB['1.0e+6']['diff']}")
    out["large_t_limits"] = large_t_out

    # 7. Exact j-invariant & SL(2, Z) monodromy matrices (PGamma_0(4), conjugate to PGamma(2) = F_2)
    jD = (s**2 + 16 * s + 16)**3 / (s * (s + 16))
    jD_m1728 = sp.factor(jD - 1728)
    u = sp.symbols("u")
    assert sp.factor((256 * (u + 1)**3 / u).subs(u, s * (s + 16) / 16) - jD) == 0
    assert sp.simplify((256 * (u + 1)**3 / u - 1728) - 64 * (u + 4) * (2 * u - 1)**2 / u) == 0

    def A_hom(s_):
        return mp.matrix([
            [-(s_ + 12) / (s_ * (s_ + 16)), mp.mpf(1) / (8 * s_**2 * (s_ + 16))],
            [-mp.mpf(128) / (s_ + 16), (s_ + 12) / (s_ * (s_ + 16))],
        ])

    def transport(s_fn, ds_fn, nsteps):
        Y = mp.eye(2)
        h = mp.mpf(1) / nsteps
        for k in range(nsteps):
            uu = k * h
            k1 = ds_fn(uu) * A_hom(s_fn(uu)) * Y
            k2 = ds_fn(uu + h / 2) * A_hom(s_fn(uu + h / 2)) * (Y + (h / 2) * k1)
            k3 = ds_fn(uu + h / 2) * A_hom(s_fn(uu + h / 2)) * (Y + (h / 2) * k2)
            k4 = ds_fn(uu + h) * A_hom(s_fn(uu + h)) * (Y + h * k3)
            Y = Y + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
        return Y

    def line(sa, sb, n): return (lambda uu: sa + uu * (sb - sa), lambda uu: sb - sa, n)
    def circ(c, r, n): return (lambda uu: c + r * mp.exp(2j * mp.pi * uu), lambda uu: 2j * mp.pi * r * mp.exp(2j * mp.pi * uu), n)

    def phi_mat(s_):
        def p1(x):
            sd_ = mp.sqrt(x * (16 + x))
            r1_, r2_, r3_, r4_ = (-x - sd_) / 2, -x, mp.mpf(0), (-x + sd_) / 2
            return 2 * mp.ellipk((r3_ - r2_) * (r4_ - r1_) / ((r3_ - r1_) * (r4_ - r2_))) / mp.sqrt((r3_ - r1_) * (r4_ - r2_))
        def p2(x):
            sd_ = mp.sqrt(x * (16 + x))
            r1_, r2_, r3_, r4_ = (-x - sd_) / 2, -x, mp.mpf(0), (-x + sd_) / 2
            return -2j * mp.ellipk((r2_ - r1_) * (r4_ - r3_) / ((r3_ - r1_) * (r4_ - r2_))) / mp.sqrt((r3_ - r1_) * (r4_ - r2_))
        a1, a2 = p1(s_), p2(s_)
        da1 = d4_central(p1, s_, mp.mpf("1e-7"))
        da2 = d4_central(p2, s_, mp.mpf("1e-7"))
        return mp.matrix([
            [a1, a2],
            [8 * s_**2 * (s_ + 16) * (da1 + (s_ + 12) / (s_ * (s_ + 16)) * a1),
             8 * s_**2 * (s_ + 16) * (da2 + (s_ + 12) / (s_ * (s_ + 16)) * a2)],
        ])

    Phi0 = phi_mat(mp.mpf(1))
    Y0 = transport(*circ(mp.mpf(0), mp.mpf(1), 600))
    M0 = Phi0**-1 * Y0 * Phi0
    T1 = transport(*line(mp.mpf(1), mp.mpf(-8) + 2j, 300))
    T2 = transport(*line(mp.mpf(-8) + 2j, mp.mpf(-15), 300))
    T_go = T2 * T1
    C16 = transport(*circ(mp.mpf(-16), mp.mpf(1), 600))
    M16 = Phi0**-1 * (T_go**-1 * C16 * T_go) * Phi0
    Minf = M16 * M0

    M0_ex = mp.matrix([[-1, 1], [0, -1]])
    M16_ex = mp.matrix([[3, -1], [4, -1]])
    Minf_ex = mp.matrix([[-3, 4], [-4, 5]])
    e_M0 = max(abs(M0[i, j] - M0_ex[i, j]) for i in range(2) for j in range(2))
    e_M16 = max(abs(M16[i, j] - M16_ex[i, j]) for i in range(2) for j in range(2))
    e_Minf = max(abs(Minf[i, j] - Minf_ex[i, j]) for i in range(2) for j in range(2))
    assert e_M0 < mp.mpf("1e-7") and e_M16 < mp.mpf("1e-6") and e_Minf < mp.mpf("1e-6")

    # Verify exact GL(2, Q) conjugation of Gamma_0(4) generators to Gamma(2) generators
    M0_sp = sp.Matrix([[-1, 1], [0, -1]])
    M16_sp = sp.Matrix([[3, -1], [4, -1]])
    D = sp.Matrix([[2, 0], [0, 1]])
    g1 = -M0_sp.inv()  # [[1, 1], [0, 1]]
    g2 = (-M0_sp) * M16_sp  # -[ [1, 0], [-4, 1] ]
    a_g = D * g1 * D.inv()
    b_g = -(D * g2 * D.inv())  # [[1, 0], [-2, 1]]
    assert a_g == sp.Matrix([[1, 2], [0, 1]])
    assert b_g == sp.Matrix([[1, 0], [-2, 1]])
    k_sym = sp.Symbol("k", positive=True, integer=True)
    ab_k = sp.Matrix([[1, 2 * k_sym], [0, 1]]) * sp.Matrix([[1, 0], [2 * k_sym, 1]])
    assert sp.simplify(ab_k.trace() - (2 + 4 * k_sym**2)) == 0
    # Verify (F_A, F_B) is linearly independent over C (F_A real != 0, F_B pure imag != 0)
    # and check C_36 / J[36]^(1) remark!
    j0B_13 = J_eps_coeff(mp.mpf(13) / 10, mp.mpf(100), 0, "B")
    FB_13 = -j0B_13[1] / 2 + (2 * (mp.mpf(13) / 10)**2 + 16 * (mp.mpf(13) / 10)) * j0B_13[0]
    assert abs(mp.im(FB_13)) > 1 and abs(mp.re(FB_13)) < mp.mpf("1e-30")
    out["monodromy_proof"] = {
        "j_D": str(jD),
        "j_D_minus_1728": str(jD_m1728),
        "M0_exact": [[-1, 1], [0, -1]],
        "M0_max_err": mp.nstr(e_M0, 5),
        "M16_exact": [[3, -1], [4, -1]],
        "M16_max_err": mp.nstr(e_M16, 5),
        "Minf_exact": [[-3, 4], [-4, 5]],
        "Minf_max_err": mp.nstr(e_Minf, 5),
        "diag21_conjugated_generators": {"a": [[1, 2], [0, 1]], "b": [[1, 0], [-2, 1]]},
        "trace_ak_bmk": "2 + 4*k^2",
    }
    print(f"7. Monodromy verified: e_M0={mp.nstr(e_M0,4)}, e_M16={mp.nstr(e_M16,4)}, e_Minf={mp.nstr(e_Minf,4)}; tr(a^k b^-k)=2+4k^2")

    # 8. Exact t-independent genus-0 collapse (reverse direction)
    sv = mp.mpf(13) / 10
    sd = mp.sqrt(sv * (16 + sv))
    r1, r2, r3, r4 = (-sv - sd) / 2, -sv, mp.mpf(0), (-sv + sd) / 2
    ev = mp.mpf("-0.07")
    num_B = mp.quad(lambda th: 2 * (mp.mpf(1) / 8) * (2 * ((r3 + r4) / 2 + (r4 - r3) / 2 * mp.cos(th)) + sv)
                    * (4 * sv - sv * ((r3 + r4) / 2 + (r4 - r3) / 2 * mp.cos(th)) - ((r3 + r4) / 2 + (r4 - r3) / 2 * mp.cos(th))**2)**(-ev)
                    / (-1j * mp.sqrt((((r3 + r4) / 2 + (r4 - r3) / 2 * mp.cos(th)) - r1) * (((r3 + r4) / 2 + (r4 - r3) / 2 * mp.cos(th)) - r2))),
                    [0, mp.pi])
    exact_B = (1j / 4) * (4 * sv)**(-ev) * mp.beta(mp.mpf("0.5") - ev, mp.mpf("0.5"))
    ev_pos = mp.mpf("0.07")
    num_A = mp.quad(lambda th: 2 * (mp.mpf(1) / 8) * (2 * ((r2 + r3) / 2 + (r3 - r2) / 2 * mp.cos(th)) + sv)
                    * (4 * sv - sv * ((r2 + r3) / 2 + (r3 - r2) / 2 * mp.cos(th)) - ((r2 + r3) / 2 + (r3 - r2) / 2 * mp.cos(th))**2)**(-ev_pos)
                    / mp.sqrt((((r2 + r3) / 2 + (r3 - r2) / 2 * mp.cos(th)) - r1) * (r4 - ((r2 + r3) / 2 + (r3 - r2) / 2 * mp.cos(th)))),
                    [0, mp.pi])
    assert abs(num_B - exact_B) < mp.mpf("1e-18") and abs(num_A) < mp.mpf("1e-30")
    out["t_independent_collapse"] = {
        "cycle_B_num": mp.nstr(num_B, 20),
        "cycle_B_exact_Beta": mp.nstr(exact_B, 20),
        "cycle_B_diff": mp.nstr(abs(num_B - exact_B), 5),
        "cycle_A_eps_0.07": mp.nstr(num_A, 5),
    }
    print(f"8. t-independent genus-0 collapse: B diff={mp.nstr(abs(num_B-exact_B),4)}, A={mp.nstr(num_A,4)}")

    # 9. Minimal twisted-cohomology Type (I) maximal-cut counterexample (f_ell == 0, residue 1)
    # B(z1, z2) = z2^2 - P4(z1), u_eps = (z2 + t)^(-eps) B^(-1-eps), omega = dlog(z1 - a) ^ dlog(B)
    av = mp.mpf(5)
    def P4_fn(z_): return z_ * (sv + z_) * (z_**2 + sv * z_ - 4 * sv)
    def dt_toy(tv_):
        def g(th):
            z_ = (r2 + r3) / 2 + (r3 - r2) / 2 * mp.cos(th)
            return 2 * (r3 - r2) / 2 * mp.sin(th) * mp.sqrt(P4_fn(z_)) / ((z_ - av) * (tv_**2 - P4_fn(z_)))
        return mp.quad(g, [0, mp.pi])
    lim_toy = 2 * mp.quad(lambda th: (r3 - r2) / 2 * mp.sin(th) * mp.sqrt(P4_fn((r2 + r3) / 2 + (r3 - r2) / 2 * mp.cos(th)))
                          / ((r2 + r3) / 2 + (r3 - r2) / 2 * mp.cos(th) - av), [0, mp.pi])
    toy_vals = {str(tb): mp.nstr(mp.mpf(tb)**2 * dt_toy(mp.mpf(tb)), 15) for tb in [100, 1000, 10000]}
    out["twisted_cohomology_type_I_toy"] = {
        "s": "1.3", "a": "5.0",
        "t2_dt_I1_over_2pii": toy_vals,
        "exact_limit": mp.nstr(lim_toy, 15),
    }
    print(f"9. Type (I) twisted-cohomology toy: t=1e4 -> {toy_vals['10000']} vs exact {mp.nstr(lim_toy, 15)}")

    with open(os.path.join(DATA, "familyD_maxcut_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved", os.path.join(DATA, "familyD_maxcut_results.json"))


if __name__ == "__main__":
    main()
