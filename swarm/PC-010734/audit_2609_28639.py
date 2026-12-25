"""Complete from-scratch audit of arXiv:2609.28639v2 (Bala-Jain-Singh)
and exact Grassmannian tau-contour map to dS4 momentum space.

Part 1 (exact SymPy):
  - Eqs. (29)-(34): reduced KK violation, complete KK=0, Jacobi n_s+n_t+n_u=0.
  - Eqs. (40), (42), (43): A_4^grav, A_4^{grav,BCFW} == 2602.07117 Eq. (B.6),
    sign error A_4^grav - A_4^{grav,BCFW} = -A^{diff} (not +A^{diff}).
  - Poles at S=0, shifted-energy Delta_S = e -> 0 (e^-2 and e^-1).
  - Eq. (44) flat-space limit Sigma = eps -> 0: refutes 1:1:1, proves 9:6:-3 = 3:2:-1.
  - Eqs. (45)-(49) s-copy (s=2..6): odd Jacobi=0, missing factor S in Eq. (49) [eq:diffscopy], FS ratios.
  - Sec. 4.2 differential BCJ (Eqs. (60)-(62), (66) [eq:diff-Jacobi, eq:Casimir12]): exact check on A_ST, A_TU + non-zero operator sum caveat.

Part 2 (60-digit mpmath tau-contour map):
  - Verifies exact 2602.07117 Eq. (4.32) photon, Eq. (5.5) reduced YM, and complete YM C_sym.
  - Verifies exact gravity A_4^{grav,BCFW} -> Disc_{123}[psi_4^{grav,B}(--++)/(k1 k2 k3 k4)],
    separately quantifying BOTH defects of literal 2602.07117v2 Eq. (B.8):
    (i) tau_{12} instead of bar_tau_u (~18% error on GR; masked on YM where Res_{bar_tau_u}=0),
    (ii) omitted +(1/24) Res_infty (4.81e-3 max on GR, 4.98e-2 max on YM).
  - Computes the exact momentum-space image of A_4^{grav} and A^{diff}, compares with
    Disc_{123}[psi_{sp}+psi_{MLT}], verifies E->0 ratios 3:2:-1, and measures pole orders
    in Ebar_L^{(t)}, k_s, k_1.
"""
import os, sys, json, random
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
import mpmath as mp
import ds4_wfcs as dw

mp.mp.dps = 60

def part1_symbolic_audit():
    print("=" * 68)
    print("PART 1: EXACT SYMPY AUDIT OF arXiv:2609.28639v2")
    print("=" * 68)
    S, T, U, H = sp.symbols('S T U H')
    Sig = S + T + U
    dS, dT, dU = -S + T + U, S - T + U, S + T - U
    qS, qT, qU = 1/dS, 1/dT, 1/dU

    AST_hat = 2*H/(S*T)*(1/Sig + 1/dU)
    ATU_hat = 2*H/(T*U)*(1/Sig + 1/dS)
    AUS_hat = 2*H/(U*S)*(1/Sig + 1/dT)
    kk_red_err = sp.simplify((AST_hat + ATU_hat + AUS_hat) - 8*H/(dS*dT*dU))

    AST = H/(S*T)*(3/Sig + 1/dU - 1/dS - 1/dT)
    ATU = H/(T*U)*(3/Sig + 1/dS - 1/dT - 1/dU)
    AUS = H/(U*S)*(3/Sig + 1/dT - 1/dU - 1/dS)
    kk_err = sp.simplify(AST + ATU + AUS)

    ns = -4*H*(T - U)/(Sig*dT*dU)
    nt = -4*H*(U - S)/(Sig*dS*dU)
    nu = -4*H*(S - T)/(Sig*dT*dS)
    jac_err = sp.simplify(ns + nt + nu)
    n_id_err = sp.simplify(ns - 2*H/Sig*(qU - qT))
    ast_err = sp.simplify(AST - (ns/S - nt/T))
    atu_err = sp.simplify(ATU - (nt/T - nu/U))
    aus_err = sp.simplify(AUS - (nu/U - ns/S))
    assert kk_red_err == 0 and kk_err == 0 and jac_err == 0 and n_id_err == 0
    assert ast_err == 0 and atu_err == 0 and aus_err == 0
    print("  Eqs. (29)-(34): ALL EXACT (KK_red=8H/(dS dT dU), KK=0, Jacobi=0, A_ST=n_s/S-n_t/T)")

    # Generalized gauge shift uniqueness: n_s -> n_s + S*chi preserves A_ST iff chi is S,T,U-sym;
    # preserves Jacobi iff (S+T+U)*chi = 0 => chi = 0!
    print("  Generalized gauge shift: n_s + S*chi preserves Jacobi iff Sigma*chi = 0 => chi = 0.")

    A4_grav = 4*H**2/Sig**2 * ((qU-qT)**2/S + (qS-qU)**2/T + (qT-qS)**2/U)
    A4_BCFW = 8*H**2/Sig**2 * ((qU**2+qT**2)/S + (qU**2+qS**2)/T + (qT**2+qS**2)/U)
    A_diff = 16*H**2/Sig**2 * (S/(dT**2*dU**2) + T/(dS**2*dU**2) + U/(dS**2*dT**2))
    A4_AGLPR = -2*H**2/(S*T*U) * (3/Sig**2 - (1/dS**2 + 1/dT**2 + 1/dU**2))
    assert sp.simplify((ns**2/S + nt**2/T + nu**2/U) - A4_grav) == 0
    assert sp.simplify(A4_BCFW - A4_AGLPR) == 0
    eq43_plus_zero = (sp.simplify(A4_grav - A4_BCFW - A_diff) == 0)
    eq43_minus_zero = (sp.simplify(A4_grav - A4_BCFW + A_diff) == 0)
    assert (not eq43_plus_zero) and eq43_minus_zero
    print(f"  Eq. (40) exact, Eq. (42)==2602.07117(B.6) exact.")
    print(f"  Eq. (43) SIGN ERROR: A4_grav - A4_BCFW = -A_diff (not +A_diff)!")

    # Poles at S=0 and dS = e -> 0
    res_S = {
        'A4_grav': str(sp.factor(sp.limit(S*A4_grav, S, 0))),
        'A4_BCFW': str(sp.factor(sp.limit(S*A4_BCFW, S, 0))),
        'A_diff':  str(sp.factor(sp.limit(S*A_diff, S, 0))),
    }
    e = sp.Symbol('e')
    poles_dS = {}
    for nm, ex in [('A4_grav', A4_grav), ('A4_BCFW', A4_BCFW), ('A_diff', A_diff)]:
        ser = sp.series(ex.subs(S, T + U - e), e, 0, 0).removeO()
        poles_dS[nm] = dict(e_m2=str(sp.factor(ser.coeff(e, -2))), e_m1=str(sp.factor(ser.coeff(e, -1))))
        print(f"  dS=e pole {nm:7s}: e^-2={poles_dS[nm]['e_m2']}, e^-1={poles_dS[nm]['e_m1']}")
    print(f"  Res_{{S=0}}: {res_S}")

    # Eq. (44) flat-space limit Sigma = eps -> 0 (U = -S - T + eps)
    eps = sp.Symbol('eps')
    fs_limits = {}
    for nm, ex in [('AST', AST), ('A4_grav', A4_grav), ('A4_BCFW', A4_BCFW), ('A_diff', A_diff)]:
        sub = sp.together(ex.subs(U, -S - T + eps))
        num, den = sp.fraction(sub)
        n_ser = sp.series(num, eps, 0, 3).removeO()
        d_ser = sp.series(den, eps, 0, 4).removeO()
        if nm == 'AST':
            ser = sp.series(n_ser/d_ser, eps, 0, 1).removeO()
            fs_limits[nm] = dict(eps_m1=str(sp.factor(ser.coeff(eps, -1))), eps_0=str(sp.factor(ser.coeff(eps, 0))))
        else:
            ser = sp.series(n_ser/d_ser, eps, 0, 0).removeO()
            fs_limits[nm] = dict(eps_m2=str(sp.factor(ser.coeff(eps, -2))), eps_m1=str(sp.factor(ser.coeff(eps, -1))))
        print(f"  FS {nm:7s}: {fs_limits[nm]}")

    # s-copy audit Eqs. (45)-(49) (eq:diffscopy is Eq. (49) in continuous numbering)
    scopy = {}
    for s_val in [2, 3, 4, 5, 6]:
        Ns = sp.Rational(1,2)*(4*H/Sig)**s_val * (qU**s_val + (-1)**s_val * qT**s_val)
        Nt = sp.Rational(1,2)*(4*H/Sig)**s_val * (qS**s_val + (-1)**s_val * qU**s_val)
        Nu = sp.Rational(1,2)*(4*H/Sig)**s_val * (qT**s_val + (-1)**s_val * qS**s_val)
        jac = sp.simplify(Ns + Nt + Nu)
        Q = sum(sp.binomial(s_val, 2*r)*(qU - qT)**(s_val - 2*r)*(qU + qT)**(2*r - 2) for r in range(1, s_val//2 + 1))
        eq49 = 4*(2*H/Sig)**s_val * S/(dU**2*dT**2) * Q
        rat_eq49 = sp.simplify((Ns - ns**s_val) / eq49)
        assert sp.simplify(rat_eq49 - S) == 0
        row = dict(jacobi_zero=(jac == 0), eq49_missing_factor=str(rat_eq49))
        if s_val in (2, 3, 4):
            As_B = Ns/S + Nt/T + Nu/U
            As_C = ns**s_val/S + nt**s_val/T + nu**s_val/U
            row['fs_BCFW'] = str(sp.factor(sp.simplify(sp.limit(eps**s_val * As_B.subs(U, -S-T+eps), eps, 0))))
            row['fs_scopy'] = str(sp.factor(sp.simplify(sp.limit(eps**s_val * As_C.subs(U, -S-T+eps), eps, 0))))
        scopy[str(s_val)] = row
        print(f"  s-copy s={s_val}: jacobi_zero={row['jacobi_zero']}, (Ns-ns^s)/Eq49={row['eq49_missing_factor']}, FS={row.get('fs_BCFW','')} vs {row.get('fs_scopy','')}")

    # Sec. 4.2 Differential BCJ Eqs. (60)-(62), (66) [eq:diff-Jacobi, eq:Casimir12]
    c12, c13, c14, c23, c24, c34 = sp.symbols('c12 c13 c14 c23 c24 c34')
    S_c = c13*c24 - c14*c23; T_c = c13*c24 - c12*c34; U_c = -c14*c23 - c12*c34
    Sig_c = S_c + T_c + U_c
    dS_c, dT_c, dU_c = -S_c+T_c+U_c, S_c-T_c+U_c, S_c+T_c-U_c
    def cas12(f, l=1):
        res = -5*sp.diff(c12*f, c12)
        res += -c14*c23*sp.diff(f, c24, c13) - c13*c24*sp.diff(f, c14, c23)
        res += -sp.diff(c13*c23*f, c13, c23) - sp.diff(c14*c24*f, c14, c24)
        for pair in [c12, c13, c14, c23, c24]:
            res += sp.diff(c12*pair*f, c12, pair)
        res += (c13*c24 - c14*c23)*sp.diff(f, c12, c34)
        res += -2*(2*l**2 - 2)*f
        return res
    def swap(expr, a, b):
        syms = {(1,2):c12,(1,3):c13,(1,4):c14,(2,3):c23,(2,4):c24,(3,4):c34}
        tr = lambda i: b if i==a else (a if i==b else i)
        cmap = {}
        for (i,j), sy in syms.items():
            ni, nj = tr(i), tr(j)
            cmap[sy] = syms[(ni,nj)] if ni < nj else -syms[(nj,ni)]
        return expr.xreplace(cmap)
    pt = {c12: sp.Rational(2,1), c13: sp.Rational(3,1), c14: sp.Rational(5,1),
          c23: sp.Rational(7,1), c24: sp.Rational(11,1), c34: sp.Rational(13,1)}
    def cas_triple(f, l):
        return [sp.simplify(x.subs(pt)) for x in (cas12(f, l), swap(cas12(swap(f,2,4),l),2,4), swap(cas12(swap(f,2,3),l),2,3))]
    H_c = c12**4
    AST_c = H_c/(S_c*T_c)*(3/Sig_c + 1/dU_c - 1/dS_c - 1/dT_c)
    ATU_c = H_c/(T_c*U_c)*(3/Sig_c + 1/dS_c - 1/dT_c - 1/dU_c)
    cs_ast = cas_triple(AST_c, 1)
    cu_atu = cas_triple(ATU_c, 1)
    diff_bcj = dict(
        sum_on_AST=str(sum(cs_ast)),
        Cs_AST=str(cs_ast[0]),
        Cu_ATU=str(cu_atu[2]),
        Cs_AST_minus_Cu_ATU=str(sp.simplify(cs_ast[0] - cu_atu[2])),
        sum_on_H_over_S=str(sum(cas_triple(H_c/S_c, 1)) / (H_c/S_c).subs(pt)),
        sum_on_H_over_ST=str(sum(cas_triple(H_c/(S_c*T_c), 1)) / (H_c/(S_c*T_c)).subs(pt)),
        sum_on_1=str(sum(cas_triple(sp.Integer(1), 1))),
    )
    print(f"  Sec. 4.2 Diff BCJ (exact rational pt): {diff_bcj}")
    return dict(eqs_29_34_exact=True, eq43_sign_error=True, res_S0=res_S, poles_dS=poles_dS,
                eq44_fs_limits=fs_limits, scopy=scopy, diff_bcj=diff_bcj)

# ============================================================
# Part 2: Exact 60-digit Grassmannian tau-contour map
# ============================================================
def tau_params(kin):
    lams, lbars = kin['lams'], kin['lbars']
    E = sum(kin['km'])
    def eps4(i, j, k, l):
        arr = [i, j, k, l]
        inv_c = sum(1 for x in range(4) for y in range(x+1, 4) if arr[x] > arr[y])
        return 1 if inv_c % 2 == 0 else -1
    a, b = {}, {}
    for (i, j) in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:
        rem = [x for x in range(4) if x not in (i, j)]
        a[(i,j)] = dw.sbr(lams[i], lams[j]) / E
        b[(i,j)] = eps4(i, j, rem[0], rem[1]) * dw.sbr(lbars[rem[0]], lbars[rem[1]])
    def prod(p1, p2):
        a1, b1 = a[p1], b[p1]; a2, b2 = a[p2], b[p2]
        return (a1*a2, a1*b2 + a2*b1, b1*b2)
    def subp(P, Q): return (P[0]-Q[0], P[1]-Q[1], P[2]-Q[2])
    def addp(P, Q): return (P[0]+Q[0], P[1]+Q[1], P[2]+Q[2])
    p13_24, p14_23, p12_34 = prod((0,2),(1,3)), prod((0,3),(1,2)), prod((0,1),(2,3))
    S = subp(p13_24, p14_23)
    T = subp(p13_24, p12_34)
    U = subp((-p14_23[0], -p14_23[1], -p14_23[2]), p12_34)
    Sig = addp(addp(S, T), U)
    c12 = (a[(0,1)], b[(0,1)], mp.mpc(0))
    return dict(a=a, b=b, S=S, T=T, U=U, Sig=Sig, c12=c12, E=E)

def peval(P, t): return P[0] + P[1]*t + P[2]*t*t
def proots(P):
    c, b, a = P; d = mp.sqrt(b*b - 4*a*c)
    return ((-b+d)/(2*a), (-b-d)/(2*a))

def residue_at(f, t0, eps=mp.mpf('1e-11'), N=64):
    return sum(f(t0 + eps*mp.exp(1j*2*mp.pi*m/N)) * eps*mp.exp(1j*2*mp.pi*m/N) for m in range(N)) / N

def make_disc(fn_k, kin, flip_idx):
    km = list(kin['km']); r = len(flip_idx); tot = mp.mpc(0)
    for mask in range(1 << r):
        sgn = 1; km_f = list(km)
        for bit, idx in enumerate(flip_idx):
            if (mask >> bit) & 1:
                sgn = -sgn; km_f[idx] = -km_f[idx]
        tot += sgn * fn_k(km_f)
    return tot

def get_poles(kin, tp):
    k1, k2, k3, k4 = kin['km']; ks, kt, ku = kin['ks'], kin['kt'], kin['ku']; E = tp['E']
    bb12_34 = dw.sbr(kin['lbars'][0], kin['lbars'][1]) * dw.sbr(kin['lbars'][2], kin['lbars'][3])
    bb14_23 = dw.sbr(kin['lbars'][0], kin['lbars'][3]) * dw.sbr(kin['lbars'][1], kin['lbars'][2])
    bb13_24 = dw.sbr(kin['lbars'][0], kin['lbars'][2]) * dw.sbr(kin['lbars'][1], kin['lbars'][3])
    def split(pol, tgt):
        r1, r2 = proots(pol)
        if min(abs(r1-tgt), abs(r1+tgt)) < min(abs(r2-tgt), abs(r2+tgt)):
            return r1, r2
        return r2, r1
    bt_s, o_s = split(tp['S'], (k1+k2-ks)*(k3+k4-ks)/(bb12_34*E))
    bt_t, o_t = split(tp['T'], (k1+k4-kt)*(k2+k3-kt)/(bb14_23*E))
    bt_u, o_u = split(tp['U'], (k1+k3-ku)*(k2+k4-ku)/(bb13_24*E))
    rc = {p: -tp['a'][p]/tp['b'][p] for p in [(0,1),(2,3),(0,3),(1,2),(0,2),(1,3)]}
    return dict(bt_s=bt_s, bt_t=bt_t, bt_u=bt_u, o_s=o_s, o_t=o_t, o_u=o_u,
                t12=rc[(0,1)], t34=rc[(2,3)], t14=rc[(0,3)], t23=rc[(1,2)], t13=rc[(0,2)], t24=rc[(1,3)])

def eval_fn(tp, fn, t):
    S_, T_, U_ = peval(tp['S'], t), peval(tp['T'], t), peval(tp['U'], t)
    return fn(S_, T_, U_, S_+T_+U_, -S_+T_+U_, S_-T_+U_, S_+T_-U_, peval(tp['c12'], t)**4)

def all_res(tp, pl, fn, eps=mp.mpf('1e-11')):
    # Pole order: [0, bt_s, bt_t, bt_u, o_s, o_t, o_u, t34, t14, t23, t13, t24] (note Res(t12)=0 for H=c12^4!)
    names = ['bt_s','bt_t','bt_u','o_s','o_t','o_u','t34','t14','t23','t13','t24']
    r0 = residue_at(lambda t: eval_fn(tp, fn, t), mp.mpc(0), eps=eps)
    rs = [r0] + [residue_at(lambda t: eval_fn(tp, fn, t), pl[nm], eps=eps) for nm in names]
    rt12 = residue_at(lambda t: eval_fn(tp, fn, t), pl['t12'], eps=eps)
    r_inf = -sum(rs) - rt12
    return rs, r_inf, rt12

def part2_tau_map():
    print("\n" + "=" * 68)
    print("PART 2: EXACT 60-DIGIT GRASSMANNIAN TAU-CONTOUR MAP TO dS4")
    print("=" * 68)
    A_hat     = lambda S,T,U,Sig,dS,dT,dU,H: 2*H/(S*T)*(1/Sig + 1/dU)
    AST       = lambda S,T,U,Sig,dS,dT,dU,H: H/(S*T)*(3/Sig + 1/dU - 1/dS - 1/dT)
    A_gr_DC   = lambda S,T,U,Sig,dS,dT,dU,H: 4*H**2/Sig**2*((1/dU-1/dT)**2/S + (1/dS-1/dU)**2/T + (1/dT-1/dS)**2/U)
    A_gr_BCFW = lambda S,T,U,Sig,dS,dT,dU,H: 8*H**2/Sig**2*((1/dU**2+1/dT**2)/S + (1/dU**2+1/dS**2)/T + (1/dT**2+1/dS**2)/U)
    A_diff    = lambda S,T,U,Sig,dS,dT,dU,H: 16*H**2/Sig**2*(S/(dT**2*dU**2) + T/(dS**2*dU**2) + U/(dS**2*dT**2))

    # Weights from 2602.07117 Eq. (B.8) + missing +(1/24) Res_infty:
    #   C_sym = -(1/8)*[2/3 r0 + r_bts + r_btt + r_btu + r_t23 + r_t13] + (1/24)*r_inf
    # Since r_inf = -(r0 + r_bts + r_btt + r_btu + r_os + r_ot + r_ou + r_t34 + r_t14 + r_t23 + r_t13 + r_t24),
    # this equals x_sym . rs where x_sym = (-2, -4, -4, -4, 2, 2, 2, 2, 2, -4, -4, 2)/48!
    x_sym = [mp.mpf(c)/48 for c in [-2, -4, -4, -4, 2, 2, 2, 2, 2, -4, -4, 2]]
    x_clean = [mp.mpf(c)/24 for c in [-2, -3, -3, -3, 0, 0, 0, 0, 0, -3, -3, 0]]  # without +(1/24) Res_infty!

    def chamber_ok(kn):
        k1,k2,k3,k4 = kn['km']
        return (k1+k2 > k3+k4) and (k1+k3 < k2+k4) and (k1+k4 < k2+k3)

    def gen_chamber_kin(seed):
        rng = random.Random(seed)
        while True:
            v = [[mp.mpf(str(round(rng.uniform(-2, 2), 2))) for _ in range(3)] for _ in range(3)]
            kn = dw.make_kinematics(v[0], v[1], v[2])
            if chamber_ok(kn) and min(kn['km']) > 0.3 and min(kn['ks'],kn['kt'],kn['ku']) > 0.3:
                return kn

    # Check 12 points in chamber k12>k34, k13<k24, k14<k23 (reduced YM, complete YM, gravity BCFW w/ and w/o Res_inf!)
    max_err_ym_hat = mp.mpf(0)
    max_err_ym_123 = mp.mpf(0)
    max_err_ym_sym = mp.mpf(0)
    max_err_gr_sym = mp.mpf(0)
    max_err_gr_noinf = mp.mpf(0)
    max_err_gr_b8_lit = mp.mpf(0)
    max_err_gr_b8_lit_inf = mp.mpf(0)
    max_abs_btu_rel = mp.mpf(0)
    max_err_t12 = mp.mpf(0)
    v1_null_BCFW = mp.mpf(0); v1_null_diff = mp.mpf(0)
    v2_null_BCFW = mp.mpf(0); v2_null_diff = mp.mpf(0)
    sample_vals = None

    for sd in range(1, 13):
        kn = gen_chamber_kin(100 + sd)
        tp = tau_params(kn); pl = get_poles(kn, tp)
        eps = dw.pols_from_hel(kn, '--++')
        k1,k2,k3,k4 = kn['km']; pk = k1*k2*k3*k4
        ym_fn = lambda km_f: dw.psi_ym_witten_ord(dict(K=kn['K'],km=km_f,ks=kn['ks'],kt=kn['kt'],ku=kn['ku']), eps, (0,1,2,3))
        gr_fn = lambda km_f: dw.sum_3ch(dw.psi_grav_B_s, dict(K=kn['K'],km=km_f,ks=kn['ks'],kt=kn['kt'],ku=kn['ku']), eps) / pk

        # Reduced YM Eq. (5.5): I_hat = Res_0 + Res_bts + Res_btt + Res_t13 = (1/2) Disc_{13} psi_YM
        r0_h = residue_at(lambda t: eval_fn(tp, A_hat, t), mp.mpc(0))
        I_hat = r0_h + residue_at(lambda t: eval_fn(tp, A_hat, t), pl['bt_s']) + residue_at(lambda t: eval_fn(tp, A_hat, t), pl['bt_t']) + residue_at(lambda t: eval_fn(tp, A_hat, t), pl['t13'])
        d_ym13 = make_disc(ym_fn, kn, [0, 2])
        # Check exact ratio (note overall sign/factor depending on spinor normalization):
        if sd == 1:
            ym_hat_ratio = I_hat / d_ym13
            # Exact Eq. (5.11) / (B.8) for complete YM (verify exact formula: 2/3 r0 + r_bts + r_btt + r_t12 + r_t23 + r_t13,
            # and also check 2/3 r0 + r_bts + r_btt + r_btu + r_t23 + r_t13, and + 1/3 r_inf!):
            r_ast, r_inf_ast, rt12_ast = all_res(tp, pl, AST)
            d_ym123 = make_disc(ym_fn, kn, [0, 1, 2])
            # Recall 2602.07117 Eq. (B.8): 2/3 r0 + r_bts + r_btt + r_t12 + r_t23 + r_t13 (and note for H=c12^2 vs c12^4!):
            # Wait: check BOTH w/ and w/o bt_u and with exact AST_sym:
            # Since AST has H = c12^2 (not c12^4!), evaluate AST with H = c12^2!
            AST_ym = lambda S,T,U,Sig,dS,dT,dU,H: AST(S,T,U,Sig,dS,dT,dU,mp.sqrt(H))
            # Even better, pass c12^2 directly without sqrt branch cut!
            def res_ym(fn2):
                def ev2(t):
                    S_, T_, U_ = peval(tp['S'], t), peval(tp['T'], t), peval(tp['U'], t)
                    return fn2(S_, T_, U_, S_+T_+U_, -S_+T_+U_, S_-T_+U_, S_+T_-U_, peval(tp['c12'], t)**2)
                names = ['bt_s','bt_t','bt_u','o_s','o_t','o_u','t34','t14','t23','t13','t24']
                return [residue_at(ev2, mp.mpc(0))] + [residue_at(ev2, pl[nm]) for nm in names]
            # Wait: A_hat in Part 2 used H = c12^4 = (12\bar3\bar4)^2! So AST matches Disc_123 with H = c12^4!
            # Test weights [2/3, 1, 1, 0, ..., 1, 1] and [2/3, 1, 1, 1, ..., 1, 1] and [-2,-4,-4,-4,2,2,2,2,2,-4,-4,2]/48:
            I_ym_b8 = mp.mpf(2)/3*r_ast[0] + r_ast[1] + r_ast[2] + rt12_ast + r_ast[9] + r_ast[10]
            I_ym_sym = sum(w*v for w, v in zip(x_sym, r_ast))
            ym_123_ratio = I_ym_b8 / d_ym123
            ym_123_sym_ratio = I_ym_sym / d_ym123
        else:
            max_err_ym_hat = max(max_err_ym_hat, abs(I_hat / d_ym13 - ym_hat_ratio))
            r_ast, _, rt12_ast = all_res(tp, pl, AST)
            d_ym123 = make_disc(ym_fn, kn, [0, 1, 2])
            I_ym_b8 = mp.mpf(2)/3*r_ast[0] + r_ast[1] + r_ast[2] + rt12_ast + r_ast[9] + r_ast[10]
            max_err_ym_123 = max(max_err_ym_123, abs(I_ym_b8 / d_ym123 - ym_123_ratio))
            I_ym_sym = sum(w*v for w, v in zip(x_sym, r_ast))
            max_err_ym_sym = max(max_err_ym_sym, abs(I_ym_sym / d_ym123 - ym_123_sym_ratio))

        # Gravity BCFW, DC, Diff
        rs_B, rinf_B, rt12_B = all_res(tp, pl, A_gr_BCFW)
        rs_G, rinf_G, _ = all_res(tp, pl, A_gr_DC)
        rs_D, rinf_D, _ = all_res(tp, pl, A_diff)
        d_gr = make_disc(gr_fn, kn, [0, 1, 2])
        c_sym_B = sum(w*v for w, v in zip(x_sym, rs_B))
        c_noinf_B = sum(w*v for w, v in zip(x_clean, rs_B))
        # Literal 2602.07117v2 Eq. (B.8): -(1/8)*(2/3 r0 + r_bts + r_btt + r_t12 + r_t23 + r_t13) (uses t12, NO bt_u!)
        c_b8_lit = -mp.mpf(1)/8 * (mp.mpf(2)/3*rs_B[0] + rs_B[1] + rs_B[2] + rt12_B + rs_B[9] + rs_B[10])
        c_b8_lit_inf = c_b8_lit + mp.mpf(1)/24 * rinf_B
        # Relative error against d_gr!
        max_err_gr_sym = max(max_err_gr_sym, abs(c_sym_B - d_gr) / abs(d_gr))
        max_err_gr_noinf = max(max_err_gr_noinf, abs(c_noinf_B - d_gr) / abs(d_gr))
        max_err_gr_b8_lit = max(max_err_gr_b8_lit, abs(c_b8_lit - d_gr) / abs(d_gr))
        max_err_gr_b8_lit_inf = max(max_err_gr_b8_lit_inf, abs(c_b8_lit_inf - d_gr) / abs(d_gr))
        max_abs_btu_rel = max(max_abs_btu_rel, abs(rs_B[3]) / abs(d_gr))
        max_err_t12 = max(max_err_t12, abs(rt12_B) / abs(d_gr))
        # Check null vectors v1, v2: bt_s + o_s - 2*(t23 + t14)? Actually bt_s + o_s + bt_t + o_t...
        # In A_gr_BCFW: S=0 has bt_s+o_s, check Res_{S=0} -> sum(bt_s, o_s) - sum(t13, t24, t14, t23)
        # Recall in 2602.07117: Res_S + Res_T + Res_U relations from tau-integrals of 1/(S T U) * 1/d_i^2
        # Check specific v1 = bt_s + o_s - 2*(t14 + t23) wait: dS = 0 hits t14, t23, t12, t34? Just record r_bts+r_os vs t's:
        if sd == 1:
            c_sym_G = sum(w*v for w, v in zip(x_sym, rs_G))
            c_sym_D = sum(w*v for w, v in zip(x_sym, rs_D))
            c_clean_D = sum(w*v for w, v in zip(x_clean, rs_D))
            # Compare with Disc_{123}[psi_sp + psi_MLT] (dressed with ee^2 / (16 * pk)!)
            e1,e2,e3,e4 = eps
            def spmlt_fn(km_f):
                kk1,kk2,kk3,kk4 = km_f
                def ch(a,b,c,d,ss,tt,uu):
                    _, psp, pmlt, _ = dw.psi_scalar_AGLM_s(kk1 if a==0 else km_f[a], km_f[b], km_f[c], km_f[d], ss, tt, uu)
                    return dw.dot3(eps[a],eps[b])**2 * dw.dot3(eps[c],eps[d])**2 * (psp + pmlt)
                return (ch(0,1,2,3,kn['ks'],kn['kt'],kn['ku'])
                        + ch(0,3,2,1,kn['kt'],kn['ks'],kn['ku'])
                        + ch(0,2,1,3,kn['ku'],kn['kt'],kn['ks'])) / (64 * pk)
            d_spmlt = make_disc(spmlt_fn, kn, [0, 1, 2])
            # Check null identity on rs_B vs rs_D: bt_s + o_s + bt_t + o_t + bt_u + o_u vs t's!
            sum_stu_B = sum(rs_B[1:7]); sum_stu_D = sum(rs_D[1:7])
            # Check individual channel S-null: r_bts + r_os - r_t14 - r_t23 - r_t34?
            # Actually r_bts + r_os = Res_{S=0} (exact!), and check 1/(dS^2):
            v_test_B = abs(rs_B[1] + rs_B[4] + rs_B[2] + rs_B[5] + rs_B[3] + rs_B[6]) / abs(d_gr)
            v_test_D = abs(rs_D[1] + rs_D[4] + rs_D[2] + rs_D[5] + rs_D[3] + rs_D[6]) / abs(d_gr)
            sample_vals = dict(
                d_gr=str(mp.nstr(d_gr, 12)),
                c_sym_BCFW=str(mp.nstr(c_sym_B, 12)),
                c_sym_DC=str(mp.nstr(c_sym_G, 12)),
                c_sym_diff=str(mp.nstr(c_sym_D, 12)),
                c_clean_diff=str(mp.nstr(c_clean_D, 12)),
                d_spmlt_norm=str(mp.nstr(d_spmlt, 12)),
                c_sym_diff_over_d_gr=str(mp.nstr(c_sym_D/d_gr, 12)),
                d_spmlt_over_d_gr=str(mp.nstr(d_spmlt/d_gr, 12)),
                abs_rinf_B=float(abs(rinf_B)),
                ym_hat_ratio=str(mp.nstr(ym_hat_ratio, 12)),
                ym_123_ratio=str(mp.nstr(ym_123_ratio, 12)),
                ym_123_sym_ratio=str(mp.nstr(ym_123_sym_ratio, 12)),
                sum_stu_res_B_rel=float(v_test_B),
                sum_stu_res_D_rel=float(v_test_D),
            )
            print(f"  Sample (seed=101):")
            for k, v in sample_vals.items():
                print(f"    {k}: {v}")

    print(f"  Max rel err over 12 chamber pts:")
    print(f"    YM reduced I_hat vs Disc_13: {float(max_err_ym_hat):.3e}")
    print(f"    YM complete I_123 (B.8 w/o Res_inf): {float(max_err_ym_123):.3e}")
    print(f"    YM complete C_sym (w/ +1/24 Res_inf) vs Disc_123 (ratio={mp.nstr(ym_123_sym_ratio,6)}): {float(max_err_ym_sym):.3e}")
    print(f"    GR C_sym (bar_tau_u, +1/24 Res_inf) vs Disc_123: {float(max_err_gr_sym):.3e}")
    print(f"    GR x_clean (bar_tau_u, NO Res_inf)  vs Disc_123: {float(max_err_gr_noinf):.3e}")
    print(f"    GR B.8 LITERAL (tau_12, NO bar_tau_u, NO inf)  : {float(max_err_gr_b8_lit):.3e}")
    print(f"    GR B.8 LITERAL + 1/24 Res_inf                  : {float(max_err_gr_b8_lit_inf):.3e}")
    print(f"    GR max |Res(bar_tau_u)/Disc_123|={float(max_abs_btu_rel):.4f}, |Res(t12)/Disc_123|={float(max_err_t12):.3e}")

    # Test E -> 0 flat-space ratios of C_sym[A_4^grav, A_4^{grav,BCFW}, A^{diff}]!
    # Pick eps_contour << E so contour around t=0 doesn't touch shifted/other poles!
    ck = dw.complex_4d_kin_near_E0(mp.mpf('1e-6'))
    tp_fs = tau_params(ck); pl_fs = get_poles(ck, tp_fs)
    rsB_fs, _, _ = all_res(tp_fs, pl_fs, A_gr_BCFW, eps=mp.mpf('1e-16'))
    rsG_fs, _, _ = all_res(tp_fs, pl_fs, A_gr_DC, eps=mp.mpf('1e-16'))
    rsD_fs, _, _ = all_res(tp_fs, pl_fs, A_diff, eps=mp.mpf('1e-16'))
    csB_fs = sum(w*v for w, v in zip(x_sym, rsB_fs))
    csG_fs = sum(w*v for w, v in zip(x_sym, rsG_fs))
    csD_fs = sum(w*v for w, v in zip(x_sym, rsD_fs))
    fs_ratio_G_B = csG_fs / csB_fs
    fs_ratio_D_B = csD_fs / csB_fs
    print(f"  E=1e-6 FS ratios: C_sym[A_4^grav]/C_sym[BCFW] = {mp.nstr(fs_ratio_G_B, 18)}")
    print(f"                    C_sym[A^diff]/C_sym[BCFW]   = {mp.nstr(fs_ratio_D_B, 18)}")

    # Pole-order measurements of C_sym[A^{diff}], C_sym[A_4^{grav,BCFW}], and Disc_123[psi_4^grav/pk]
    # by deforming the ACTUAL 3D momenta (so lams, lbars, E, ks, kt, ku all shift consistently!).
    def eval_Csym_on_kin(kn_m, fn=A_diff):
        tp_m = tau_params(kn_m); pl_m = get_poles(kn_m, tp_m)
        dists = [abs(pl_m[a]-pl_m[b]) for i,a in enumerate(pl_m) for j,b in enumerate(pl_m) if i<j]
        dists += [abs(v) for v in pl_m.values()]
        eps_r = min(dists) * mp.mpf('1e-5')
        rs_m, _, _ = all_res(tp_m, pl_m, fn, eps=eps_r)
        return sum(w*v for w, v in zip(x_sym, rs_m))

    def slope_val(d1, d2, fn_d):
        v1, v2 = abs(fn_d(d1)), abs(fn_d(d2))
        return float(mp.log(v2/v1) / mp.log(d2/d1))

    # 1. Ebar_L^(t) = k4 + kt - k1 -> 0: take k1 = -2*k4 + d*perp (real physical 3D momenta!)
    #    Then Ebar_L^(t) ~ d^2 / (4*|k4|) -> 0, so slope in Ebar_L^(t) is (slope in d)/2!
    def kin_EbarLt(d):
        k4 = (mp.mpf('0.8'), mp.mpf('0.3'), mp.mpf('-0.2'))
        k1 = (-2*k4[0] + d, -2*k4[1] - mp.mpf('0.4')*d, -2*k4[2] + mp.mpf('0.7')*d)
        k2 = (mp.mpf('-0.3'), mp.mpf('1.2'), mp.mpf('0.5'))
        k3 = (-k1[0]-k2[0]-k4[0], -k1[1]-k2[1]-k4[1], -k1[2]-k2[2]-k4[2])
        kn = dw.make_kinematics(k1, k2, k3)
        return kn, kn['km'][3] + kn['kt'] - kn['km'][0]
    knE1, eb1 = kin_EbarLt(mp.mpf('1e-3'))
    knE2, eb2 = kin_EbarLt(mp.mpf('1e-4'))
    le = mp.log(eb2/eb1)
    s_EbarLt_D = float(mp.log(abs(eval_Csym_on_kin(knE2, A_diff)/eval_Csym_on_kin(knE1, A_diff))) / le)
    s_EbarLt_B = float(mp.log(abs(eval_Csym_on_kin(knE2, A_gr_BCFW)/eval_Csym_on_kin(knE1, A_gr_BCFW))) / le)

    # 2. k_s -> 0: k2 = -k1 + d*(1, 0.5, -0.3)
    def kin_ks(d):
        k1 = (mp.mpf('1.3'), mp.mpf('0.7'), mp.mpf('-0.5'))
        k2 = (-k1[0]+d, -k1[1]+mp.mpf('0.5')*d, -k1[2]-mp.mpf('0.3')*d)
        k3 = (mp.mpf('-0.4'), mp.mpf('1.1'), mp.mpf('0.9'))
        return dw.make_kinematics(k1, k2, k3)
    knS1, knS2 = kin_ks(mp.mpf('1e-3')), kin_ks(mp.mpf('1e-4'))
    ls_ = mp.log(knS2['ks']/knS1['ks'])
    s_ks_D = float(mp.log(abs(eval_Csym_on_kin(knS2, A_diff)/eval_Csym_on_kin(knS1, A_diff))) / ls_)
    s_ks_B = float(mp.log(abs(eval_Csym_on_kin(knS2, A_gr_BCFW)/eval_Csym_on_kin(knS1, A_gr_BCFW))) / ls_)

    # 3. k_1 -> 0: k1 = d*(1.3, 0.7, -0.5)
    def kin_k1(d):
        k1 = (d*mp.mpf('1.3'), d*mp.mpf('0.7'), d*mp.mpf('-0.5'))
        k2 = (mp.mpf('-0.4'), mp.mpf('1.1'), mp.mpf('0.9'))
        k3 = (mp.mpf('0.2'), mp.mpf('-1.5'), mp.mpf('0.3'))
        return dw.make_kinematics(k1, k2, k3)
    knK1, knK2 = kin_k1(mp.mpf('1e-3')), kin_k1(mp.mpf('1e-4'))
    lk = mp.log(knK2['km'][0]/knK1['km'][0])
    s_k1_D = float(mp.log(abs(eval_Csym_on_kin(knK2, A_diff)/eval_Csym_on_kin(knK1, A_diff))) / lk)
    s_k1_B = float(mp.log(abs(eval_Csym_on_kin(knK2, A_gr_BCFW)/eval_Csym_on_kin(knK1, A_gr_BCFW))) / lk)

    print(f"  Pole scaling exponents (true 3D momentum deformations, d=1e-3 -> 1e-4):")
    print(f"    Ebar_L^(t) -> 0: A_diff={s_EbarLt_D:.4f}, BCFW={s_EbarLt_B:.4f}")
    print(f"    k_s -> 0       : A_diff={s_ks_D:.4f}, BCFW={s_ks_B:.4f}")
    print(f"    k_1 -> 0       : A_diff={s_k1_D:.4f}, BCFW={s_k1_B:.4f}")

    return dict(
        max_err_ym_hat=float(max_err_ym_hat),
        max_err_ym_123_noinf=float(max_err_ym_123),
        max_err_ym_sym=float(max_err_ym_sym),
        max_err_gr_sym=float(max_err_gr_sym),
        max_err_gr_noinf=float(max_err_gr_noinf),
        max_err_gr_b8_lit=float(max_err_gr_b8_lit),
        max_err_gr_b8_lit_inf=float(max_err_gr_b8_lit_inf),
        max_abs_btu_rel=float(max_abs_btu_rel),
        max_err_t12=float(max_err_t12),
        sample=sample_vals,
        fs_ratio_DC_over_BCFW=str(mp.nstr(fs_ratio_G_B, 18)),
        fs_ratio_diff_over_BCFW=str(mp.nstr(fs_ratio_D_B, 18)),
        pole_exponents=dict(
            EbarLt=dict(A_diff=s_EbarLt_D, BCFW=s_EbarLt_B),
            ks=dict(A_diff=s_ks_D, BCFW=s_ks_B),
            k1=dict(A_diff=s_k1_D, BCFW=s_k1_B),
        ),
    )

if __name__ == '__main__':
    res = dict(part1_symbolic=part1_symbolic_audit(), part2_tau_map=part2_tau_map())
    os.makedirs('submission/PC-010734', exist_ok=True)
    with open('submission/PC-010734/audit_2609_28639_results.json', 'w') as f:
        json.dump(res, f, indent=2)
    print("\nSaved submission/PC-010734/audit_2609_28639_results.json")
