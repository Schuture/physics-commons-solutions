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
    if ls_tup in _cache: return _cache[ls_tup]
    Lam = sum(ls_tup)
    if Lam <= 0: return None
    cs = [sp.Integer(0)]
    qs = [sp.Integer(1)]
    for n in range(1, Lam):
        cn = sp.expand(-sp.factorial(n-1)*sum((Lam - 2*ls_tup[a])*(bch_i[a]/6)**n for a in range(3)))
        cs.append(cn)
        # g' = g * (ln g)' -> q_n = sum_{j=0}^{n-1} C(n-1, j) q_j c_{n-j}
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

ns = {'b': [sp.Rational(2), sp.Rational(3), sp.Rational(5), sp.Rational(-10)],
      'p': [sp.Rational(7), sp.Rational(-11), sp.Rational(13), sp.Rational(-9)]}

def eval_ch(perm, l_ext, w, C_func, kind='JH', w_sign=False, use_ns=ns):
    i1,i2,i3,i4 = perm
    l1,l2,l3,l4 = l_ext[i1], l_ext[i2], l_ext[i3], l_ext[i4]
    cL = C_func(l1,l2,w); cR = C_func(l3,l4,-w)
    if cL==0 or cR==0: return sp.Integer(0)
    rL = get_3pt_closed((l1,l2,w)); rR = get_3pt_closed((l3,l4,-w))
    if rL is None or rR is None: return sp.Integer(0)
    VL_s, JL_s = rL; VR_s, JR_s = rR
    b1,b2,b3,b4 = [use_ns['b'][k] for k in perm]
    p1,p2,p3,p4 = [use_ns['p'][k] for k in perm]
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
    VR = sub_v(VR_s, [b3,b4,bm], [p3,p4,pm], [-lc3,-lc4,-cm], [l3,l4,-w])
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
    if kind == 'HH':
        tot = sp.expand(cL*cR*cz(VL, VR)/(2*bw))
    else:
        JL = sub_v(JL_s, [b1,b2,bw], [p1,p2,pw], [-lc1,-lc2,-cw], [l1,l2,w])
        JR = sub_v(JR_s, [b3,b4,bm], [p3,p4,pm], [-lc3,-lc4,-cm], [l3,l4,-w])
        dVL = sp.diff(VL, pw); dVR = sp.diff(VR, pm)
        tot = sp.expand(cL*cR*(cz(JL, VR) - cz(VL, JR) - cz(dVL, VR) + cz(VL, dVR))/(2*bw))
    if w_sign:
        tot = tot * (sp.Integer(-1)**w)
    sub_c = sp.expand(tot.subs(c4, S-c1-c2-c3))
    if sub_c==0: return sp.Integer(0)
    poly = sp.Poly(sub_c, S, z)
    return sp.expand(sum(c*((sp.Integer(-1)**spw)*sp.diff(z**zp, z, spw) if spw>0 else z**zp) for (spw,zp),c in poly.terms()))

def C_sdym(a,b,c): return sp.Integer(1) if a+b+c==1 and all(abs(x)==1 for x in (a,b,c)) else sp.Integer(0)
def C_sdgr(a,b,c): return sp.Integer(1) if a+b+c==2 and all(abs(x)==2 for x in (a,b,c)) else sp.Integer(0)
def C_pchs(a,b,c): return sp.Integer(1) if a+b+c==2 else sp.Integer(0)
def C_hssdym(a,b,c): return sp.Integer(1) if a+b+c==1 else sp.Integer(0)
def C_chs_sym(a,b,c):
    s=a+b+c; return sp.Rational(1, sp.factorial(s-1)) if s>=2 and s%2==0 else sp.Integer(0)
def C_chs_ord(a,b,c):
    s=a+b+c; return sp.Rational(1, sp.factorial(s-1)) if s>=1 else sp.Integer(0)

SYM = [(0,1,2,3),(0,2,3,1),(0,3,1,2)]
ORD = [(0,1,2,3),(1,2,3,0)]

print("=== EXACT RATIONAL CHECK: [J_3+X{H_3}, H_3] AND [H_3, H_3] AT ALL ORDERS IN (c1,c2,c3,z)! ===")
for name, ext, Cf, ch, wr in [
    ("SDYM (1,1,1,-1)", (1,1,1,-1), C_sdym, ORD, [-1,1]),
    ("SDGR (2,2,2,-2)", (2,2,2,-2), C_sdgr, SYM, [-2,2]),
    ("HS-SDYM (2,1,1,-1)", (2,1,1,-1), C_hssdym, ORD, range(-5,6)),
    ("HS-SDYM (3,2,0,-1)", (3,2,0,-1), C_hssdym, ORD, range(-6,7)),
    ("PCHS (3,2,1,-2)", (3,2,1,-2), C_pchs, SYM, range(-6,7)),
    ("PCHS (4,1,1,-2)", (4,1,1,-2), C_pchs, SYM, range(-6,7)),
    ("CHS_sym (2,2,1,-1)", (2,2,1,-1), C_chs_sym, SYM, range(-6,7)),
    ("CHS_sym (3,2,1,-2)", (3,2,1,-2), C_chs_sym, SYM, range(-6,7)),
    ("CHS_sym (4,2,2,-2)", (4,2,2,-2), C_chs_sym, SYM, range(-7,8)),
    ("CHS_ord (2,1,1,-1)", (2,1,1,-1), C_chs_ord, ORD, range(-5,6)),
    ("CHS_ord (2,2,1,-1)", (2,2,1,-1), C_chs_ord, ORD, range(-6,7)),
    ("CHS_ord (2,2,2,-2)", (2,2,2,-2), C_chs_ord, ORD, range(-6,7)),
    ("CHS_ord (3,1,1,-1)", (3,1,1,-1), C_chs_ord, ORD, range(-6,7)),
    ("CHS_ord (2,1,0,0)", (2,1,0,0), C_chs_ord, ORD, range(-5,6)),
    ("CHS_ord (3,2,1,-2)", (3,2,1,-2), C_chs_ord, ORD, range(-7,8)),
]:
    r_JH = sp.simplify(sum(eval_ch(p, ext, w, Cf, 'JH', True) for p in ch for w in wr))
    r_HH = sp.simplify(sum(eval_ch(p, ext, w, Cf, 'HH', True) for p in ch for w in wr))
    print(f"  {name:20s}: [J3+XH3,H3] = {str(r_JH):5s} | [H3,H3] = {'0' if r_HH==0 else 'NONZERO!'}")
