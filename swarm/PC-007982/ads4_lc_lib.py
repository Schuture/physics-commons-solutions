import sympy as sp

z, S = sp.symbols('z S')
b_i = sp.symbols('b0 b1 b2')
k_i = sp.symbols('k0 k1 k2')
P1s = sp.Symbol('P1s')
bch_i = [b_i[1]-b_i[2], b_i[2]-b_i[0], b_i[0]-b_i[1]]
Db_i = sum(b**2 for b in b_i)

def Nb_i(e):
    return sp.expand(sp.Rational(1,3)*sum(bch_i[a]*b_i[a]*sp.diff(e, b_i[a]) for a in range(3)))

_cache = {}
def get_3pt_closed(ls_tup):
    """Exact Metsaev AdS4 light-cone cubic vertex V_s and dynamical Lorentz generator J_s = K^{1\\dagger} V_s,
    stripped of (b0^l0 b1^l1 b2^l2)^{-1}. Uses the exact closed-form theorem
      G_{l}(x, b) = prod_a (1 - bch_a x / 6)^{Lam - 2 l_a}.
    k_a = d_{z_a} acting on delta_z (so k_a = -d_{z_a} acting on Phi_a^dagger).
    """
    if ls_tup in _cache: return _cache[ls_tup]
    Lam = sum(ls_tup)
    if Lam <= 0: return None
    cs = [sp.Integer(0)]
    qs = [sp.Integer(1)]
    for n in range(1, Lam):
        cn = sp.expand(-sp.factorial(n-1)*sum((Lam - 2*ls_tup[a])*(bch_i[a]/6)**n for a in range(3)))
        cs.append(cn)
        qn = sp.expand(sum(sp.binomial(n-1, j)*qs[j]*cs[n-j] for j in range(0, n)))
        qs.append(qn)
    Qs = [sp.expand(qs[n]*sp.sqrt(2)**n*sp.factorial(Lam-1)/(sp.factorial(n)*sp.factorial(Lam-1-n))) for n in range(Lam)]
    Pz_i = sp.Rational(1,3)*sum(bch_i[a]*k_i[a] for a in range(3))
    Ps = (P1s + Pz_i)/sp.sqrt(2)
    V_s = sp.expand(sum(Qs[n]*(z*Ps)**(Lam-n)/z for n in range(Lam)))
    Mo = sp.Rational(1,3)*sum(bch_i[a]*ls_tup[a] for a in range(3))
    def za(e, a): return sp.expand(z*e - sp.diff(e, k_i[a]))
    dP = sp.diff(V_s, P1s)
    J_s = sp.expand(
        Nb_i(dP) - Mo*dP
        - sp.Rational(1,3)*sum(bch_i[a]*za(k_i[a]*dP, a) for a in range(3))
        - (P1s/(6*b_i[0]*b_i[1]*b_i[2]))*sum(b_i[a]*bch_i[a]*za(za(V_s, a), a) for a in range(3))
        + sum(za(V_s, a)*ls_tup[a] for a in range(3))
    )
    _cache[ls_tup] = (V_s, J_s)
    return V_s, J_s

def eval_JH_channel(perm, h_ext, w, cLR, ns, w_sign=True, include_X=True):
    """Exact rational evaluation of one exchange channel (perm[0], perm[1], w) x (perm[2], perm[3], -w)
    in [J_3 + X{H_3}, H_3] at finite AdS4 radius (ALL orders in z and external z-derivatives c1, c2, c3!).
    """
    if cLR == 0:
        return sp.Integer(0)
    i1,i2,i3,i4 = perm
    l1,l2,l3,l4 = h_ext[i1], h_ext[i2], h_ext[i3], h_ext[i4]
    rL = get_3pt_closed((l1,l2,w)); rR = get_3pt_closed((l3,l4,-w))
    if rL is None or rR is None:
        return sp.Integer(0)
    VL_s, JL_s = rL; VR_s, JR_s = rR
    b1,b2,b3,b4 = [ns['b'][k] for k in perm]
    p1,p2,p3,p4 = [ns['p'][k] for k in perm]
    c1,c2,c3,c4 = sp.symbols('c1 c2 c3 c4')
    cc = [c1,c2,c3,c4]
    lc1,lc2,lc3,lc4 = [cc[k] for k in perm]
    bw = -b1-b2; bm = -b3-b4
    pw, pm, cw, cm = sp.symbols('pw pm cw cm')
    def sub_v(expr, bl, pl, kl, ll):
        P1_def = sp.Rational(1,3)*((bl[1]-bl[2])*pl[0]+(bl[2]-bl[0])*pl[1]+(bl[0]-bl[1])*pl[2])
        sub = {b_i[0]:bl[0], b_i[1]:bl[1], b_i[2]:bl[2], k_i[0]:kl[0], k_i[1]:kl[1], k_i[2]:kl[2], P1s:P1_def}
        bfac = bl[0]**ll[0]*bl[1]**ll[1]*bl[2]**ll[2]
        return sp.expand(expr.subs(sub))/bfac
    VL = sub_v(VL_s, [b1,b2,bw], [p1,p2,pw], [-lc1,-lc2,-cw], [l1,l2,w])
    JL = sub_v(JL_s, [b1,b2,bw], [p1,p2,pw], [-lc1,-lc2,-cw], [l1,l2,w])
    VR = sub_v(VR_s, [b3,b4,bm], [p3,p4,pm], [-lc3,-lc4,-cm], [l3,l4,-w])
    JR = sub_v(JR_s, [b3,b4,bm], [p3,p4,pm], [-lc3,-lc4,-cm], [l3,l4,-w])
    sub_p = {pw:-p1-p2, pm:-p3-p4}
    def cz(FL, FR):
        FL = sp.expand(FL.subs(sub_p)); FR = sp.expand(FR.subs(sub_p))
        if FL==0 or FR==0: return sp.Integer(0)
        pL = sp.Poly(FL, cw); pR = sp.Poly(FR, cm)
        def aD(e, sh, o):
            for _ in range(o): e = sp.expand(sp.diff(e, z) + sh*e)
            return e
        res = sp.Integer(0)
        for (m,), cLm in pL.terms():
            dL = aD(cLm, lc1+lc2, m)
            for (n,), cRn in pR.terms():
                res += (sp.Integer(-1)**(m+n))*dL*aD(cRn, lc3+lc4, n)
        return sp.expand(res)
    tJ = cz(JL, VR) - cz(VL, JR)
    if include_X:
        dVL = sp.diff(VL, pw); dVR = sp.diff(VR, pm)
        tX = -cz(dVL, VR) + cz(VL, dVR)
    else:
        tX = sp.Integer(0)
    tot = sp.expand(cLR*(tJ + tX)/(2*bw))
    if w_sign:
        tot = tot * (sp.Integer(-1)**w)
    sub_c = sp.expand(tot.subs(c4, S-c1-c2-c3))
    if sub_c==0: return sp.Integer(0)
    poly = sp.Poly(sub_c, S, z)
    return sp.expand(sum(c*((sp.Integer(-1)**spw)*sp.diff(z**zp, z, spw) if spw>0 else z**zp) for (spw,zp),c in poly.terms()))
