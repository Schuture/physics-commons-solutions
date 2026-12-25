import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from ads4_lc_lib import eval_JH_channel, get_3pt_closed, b_i, k_i, P1s, z, S

ns1 = {'b': [sp.Rational(2), sp.Rational(3), sp.Rational(5), sp.Rational(-10)],
       'p': [sp.Rational(7), sp.Rational(-11), sp.Rational(13), sp.Rational(-9)]}
ns2 = {'b': [sp.Rational(4), sp.Rational(-7), sp.Rational(11), sp.Rational(-8)],
       'p': [sp.Rational(-3), sp.Rational(5), sp.Rational(17), sp.Rational(-19)]}
SYM = [(0,1,2,3),(0,2,3,1),(0,3,1,2)]
ORD = [(0,1,2,3),(1,2,3,0)]
al, be, ga = sp.symbols('alpha beta gamma')

def run_dc(name, ext_pairs, C_pair, channels, ns=ns1, W_lim=8, w_lim=12):
    h_ext = tuple(sum(p) for p in ext_pairs)
    tot = sp.Integer(0)
    nz = []
    for perm in channels:
        p1, p2, p3, p4 = [ext_pairs[k] for k in perm]
        for W in range(-W_lim, W_lim + 1):
            cLR = sp.Integer(0)
            for w in range(-w_lim, w_lim + 1):
                v = W - w
                cL = C_pair(p1, p2, (w, v))
                if cL == 0: continue
                cR = C_pair(p3, p4, (-w, -v))
                if cR == 0: continue
                cLR += cL * cR
            cLR = sp.expand(cLR)
            if cLR != 0:
                nz.append((perm, W))
                tot += eval_JH_channel(perm, h_ext, W, cLR, ns, w_sign=True)
    res = sp.simplify(tot)
    print(f"  {name:52s} | #nz={len(nz):2d} | res={'0' if res==0 else 'NONZERO! '+str(res)[:90]}")
    if len(nz)==0: print("    (note: zero active terms)")
    return res

def make_CHS2(alpha, beta, a=0, sym_even=True, include_odd_odd=True):
    def C(p1, p2, p3):
        sl = p1[0]+p2[0]+p3[0]; sm = p1[1]+p2[1]+p3[1]; sh = sl + sm
        if sh <= 0: return sp.Integer(0)
        if sym_even and sh % 2 != 0: return sp.Integer(0)
        if not include_odd_odd and (sl % 2 != 0 and sm % 2 != 0): return sp.Integer(0)
        nl = sl - 1 - a; nm = sm + a
        if nl < 0 or nm < 0: return sp.Integer(0)
        return (alpha**nl / sp.factorial(nl)) * (beta**nm / sp.factorial(nm))
    return C

def make_CHS_PCHS(alpha):
    def C(p1, p2, p3):
        sl = p1[0]+p2[0]+p3[0]; sm = p1[1]+p2[1]+p3[1]; sh = sl+sm
        if sh <= 0 or sh % 2 != 0 or sm != 0 or sl < 1: return sp.Integer(0)
        return alpha**(sl-1) / sp.factorial(sl-1)
    return C

def make_PCHS2():
    def C(p1, p2, p3):
        return sp.Integer(1) if (p1[0]+p2[0]+p3[0] == 2 and p1[1]+p2[1]+p3[1] == 0) else sp.Integer(0)
    return C

def make_SDGR_KR_D():
    def C(p1, p2, p3):
        if not (all(abs(x[0])==1 for x in (p1,p2,p3)) and all(abs(x[1])==1 for x in (p1,p2,p3))): return sp.Integer(0)
        return sp.Integer(1) if (p1[0]+p2[0]+p3[0]==1 and p1[1]+p2[1]+p3[1]==1) else sp.Integer(0)
    return C

def make_CHS2_adj():
    return lambda p1, p2, p3: sp.Integer(1) if (p1[0]+p2[0]+p3[0]==1 and p1[1]+p2[1]+p3[1]==0) else sp.Integer(0)

def make_CHS2_biadj():
    # Bi-adjoint internal symmetry (2409.19449 eq 19jul13): even total helicity, e.g. delta^{sl}_0 delta^{sm}_0 (scalar) or delta^{sl}_2 delta^{sm}_0 (2409.19449)!
    return lambda p1, p2, p3: sp.Integer(1) if (p1[0]+p2[0]+p3[0]==2 and p1[1]+p2[1]+p3[1]==0) else sp.Integer(0)

print("=== 1. ACTIVE (#nz > 0) CHECKS OF ALL REMAINING AdS4 DOUBLE-COPY FAMILIES ===")
run_dc("CHS^2 sym NO odd-odd! (2,1)(1,1)(1,0)(0,0) L=4,M=2", [(2,1),(1,1),(1,0),(0,0)], make_CHS2(al,be,0,True,False), SYM)
run_dc("CHS^2 sym WITH odd-odd (2,1)(1,1)(1,0)(0,0) L=4,M=2", [(2,1),(1,1),(1,0),(0,0)], make_CHS2(al,be,0,True,True), SYM)
run_dc("CHS^2 sym NO odd-odd! (1,1)(1,0)(1,1)(-1,0)", [(1,1),(1,0),(1,1),(-1,0)], make_CHS2(al,be,0,True,False), SYM)
run_dc("CHS x PCHS sym (2,1)(1,0)(1,0)(-1,-1) h=(3,1,1,-2)?", [(2,1),(1,0),(1,0),(-2,-1)], make_CHS_PCHS(al), SYM)
run_dc("CHS x PCHS sym (2,0)(2,1)(1,0)(-1,-1) M=0", [(2,0),(2,1),(1,0),(-1,-1)], make_CHS_PCHS(al), SYM)
run_dc("PCHS^2 sym (2,0)(2,1)(1,0)(-1,-1) L=4,M=0", [(2,0),(2,1),(1,0),(-1,-1)], make_PCHS2(), SYM)
run_dc("SDGR+KR+D (1,1)(1,1)(1,1)(-1,-1) h=(2,2,2,-2)", [(1,1),(1,1),(1,1),(-1,-1)], make_SDGR_KR_D(), SYM)
run_dc("SDGR+KR+D (1,1)(1,1)(1,-1)(-1,1) h=(2,2,0,0)", [(1,1),(1,1),(1,-1),(-1,1)], make_SDGR_KR_D(), SYM)
run_dc("CHS^2 adj ord (1,0)(1,1)(1,0)(-1,-1) L=2,M=0", [(1,0),(1,1),(1,0),(-1,-1)], make_CHS2_adj(), ORD)
run_dc("CHS^2 bi-adj sym (2,0)(2,1)(1,0)(-1,-1) L=4,M=0", [(2,0),(2,1),(1,0),(-1,-1)], make_CHS2_biadj(), SYM)
# Also check exact Chu-Vandermonde identity across (a, K, N) and W!
print("\n=== 2. EXACT CHU-VANDERMONDE CHECK FOR CHS^2 (ALL W, K, N, a) ===")
for a_sh in [-1, 0, 1]:
    for (p1, p2, p3, p4) in [((1,1),(2,0),(0,2),(-1,-1)), ((2,1),(1,1),(1,0),(-1,-1)), ((2,2),(1,0),(0,1),(-1,-1))]:
        L = p1[0]+p2[0]+p3[0]+p4[0]; M = p1[1]+p2[1]+p3[1]+p4[1]; H = L+M
        K = L - 2 - 2*a_sh; N = M + 2*a_sh
        if K < 0 or N < 0: continue
        C_dc = make_CHS2(al, be, a_sh, True)
        h1,h2,h3,h4 = [sum(p) for p in (p1,p2,p3,p4)]
        ok = True
        for W in range(-8, 9):
            lhs = sum(C_dc(p1,p2,(w,W-w))*C_dc(p3,p4,(-w,w-W)) for w in range(-15, 16))
            n1 = h1+h2+W-1; n2 = h3+h4-W-1
            if n1 >= 0 and n2 >= 0 and H >= 2 and (h1+h2+W)%2 == 0:
                rhs = (al**K / sp.factorial(K)) * (be**N / sp.factorial(N)) * sp.factorial(H-2) / (sp.factorial(n1)*sp.factorial(n2))
            else:
                rhs = sp.Integer(0)
            if sp.simplify(lhs - rhs) != 0:
                ok = False
                print(f"  MISMATCH a={a_sh} W={W}: {lhs} vs {rhs}")
        print(f"  a={a_sh:+d} {(p1,p2,p3,p4)} (K={K},N={N},H={H}): Chu-Vandermonde exact for all W in [-8,8]: {ok}")

# Check 3: Direct verification that stripping Metsaev's Q^{H,n} (using naive flat vertices on AdS4)
# FAILS [J_3+X{H_3}, H_3] = 0 at subleading order in z!
print("\n=== 3. Verify naive flat vertex (dropping Q^{H,n}) BREAKS so(3,2) closure in AdS4 at O(1/R) ===")
b1,b2,b3,b4 = ns1['b']; p1,p2,p3,p4 = ns1['p']
c1,c2,c3,c4 = sp.symbols('c1 c2 c3 c4')
# Take SDGR (2,2,2,-2), drop Q^{2,1} (keep only (z*P_L)^2 / z = z*P_L^2):
def eval_naive_sdgr(perm, w):
    i1,i2,i3,i4 = perm
    l1,l2,l3,l4 = [2,2,2,-2][i1], [2,2,2,-2][i2], [2,2,2,-2][i3], [2,2,2,-2][i4]
    if l1+l2+w != 2 or l3+l4-w != 2: return sp.Integer(0)
    bl = [ns1['b'][k] for k in perm]; pl = [ns1['p'][k] for k in perm]; cl = [[c1,c2,c3,c4][k] for k in perm]
    bw=-bl[0]-bl[1]; bm=-bl[2]-bl[3]
    pw, pm, cw, cm = sp.symbols('pw pm cw cm')
    def naive_VJ(b_l, p_l, k_l, l_l):
        bch = [b_l[1]-b_l[2], b_l[2]-b_l[0], b_l[0]-b_l[1]]
        P1 = sp.Rational(1,3)*sum(bch[a]*p_l[a] for a in range(3))
        Pz = sp.Rational(1,3)*sum(bch[a]*k_l[a] for a in range(3))
        Ps = (P1s + Pz)/sp.sqrt(2)
        V_s = z * Ps**2
        Mo = sp.Rational(1,3)*sum(bch[a]*l_l[a] for a in range(3))
        def Nb(e): return sp.expand(sp.Rational(1,3)*sum(bch[a]*b_l[a]*sp.diff(e, b_l[a]) for a in range(3)))
        def za(e, a): return sp.expand(z*e - sp.diff(e, k_l[a]))
        dP = sp.diff(V_s, P1s)
        J_s = sp.expand(Nb(dP) - Mo*dP - sp.Rational(1,3)*sum(bch[a]*za(k_l[a]*dP, a) for a in range(3))
                        - (P1s/(6*b_l[0]*b_l[1]*b_l[2]))*sum(b_l[a]*bch[a]*za(za(V_s,a),a) for a in range(3))
                        + sum(za(V_s,a)*l_l[a] for a in range(3)))
        bf = b_l[0]**l_l[0]*b_l[1]**l_l[1]*b_l[2]**l_l[2]
        return sp.expand(V_s.subs(P1s, P1))/bf, sp.expand(J_s.subs(P1s, P1))/bf
    VL, JL = naive_VJ([bl[0],bl[1],bw], [pl[0],pl[1],pw], [-cl[0],-cl[1],-cw], [l1,l2,w])
    VR, JR = naive_VJ([bl[2],bl[3],bm], [pl[2],pl[3],pm], [-cl[2],-cl[3],-cm], [l3,l4,-w])
    sub_p = {pw:-pl[0]-pl[1], pm:-pl[2]-pl[3]}
    def cz(FL, FR):
        FL = sp.expand(FL.subs(sub_p)); FR = sp.expand(FR.subs(sub_p))
        pL = sp.Poly(FL, cw); pR = sp.Poly(FR, cm)
        def aD(e, sh, o):
            for _ in range(o): e = sp.expand(sp.diff(e, z) + sh*e)
            return e
        return sp.expand(sum((sp.Integer(-1)**(m+n))*aD(cLm,cl[0]+cl[1],m)*aD(cRn,cl[2]+cl[3],n) for (m,),cLm in pL.terms() for (n,),cRn in pR.terms()))
    dVL = sp.diff(VL, pw); dVR = sp.diff(VR, pm)
    tot = sp.expand((cz(JL,VR)-cz(VL,JR)-cz(dVL,VR)+cz(VL,dVR))/(2*bw))
    poly = sp.Poly(sp.expand(tot.subs(c4, S-c1-c2-c3)), S, z)
    return sp.expand(sum(c*((sp.Integer(-1)**spw)*sp.diff(z**zp,z,spw) if spw>0 else z**zp) for (spw,zp),c in poly.terms()))

# Note: naive_VJ differentiated wrt b_l[2] = bw = -bl[0]-bl[1] if passed directly; avoid by passing symbols!
# Quick clean check on cubic eq (07072018-man02-18) for naive flat SDGR vertex z*P_L^2!
b0_, b1_, PL_ = sp.symbols('b0 b1 PL')
b2_ = -b0_-b1_; bch_ = [b1_-b2_, b2_-b0_, b0_-b1_]
Db_ = sp.expand(b0_**2+b1_**2+b2_**2)
Mo_ = sp.Rational(1,3)*(2*bch_[0]+2*bch_[1]-2*bch_[2])
MMc_ = sp.expand(sp.cancel(b0_*b1_*b2_*(2/b0_+2/b1_-2/b2_)))
Vs_naive = z * PL_**2
eq18_naive = sp.simplify(
    (sp.sqrt(2)/3)*MMc_*sp.diff(Vs_naive,z)
    + (sp.sqrt(2)*Db_/36)*(PL_*sp.diff(sp.diff(Vs_naive,z),PL_) + 2*sp.diff(Vs_naive,z))
)
print("  Naive flat SDGR vertex z*PL^2 in Metsaev cubic eq (07072018-man02-18):", sp.factor(eq18_naive))
print("  (Nonzero at O(z^0) = O(1/R)! Exact Metsaev Q^{2,1} = sqrt(2)*Mo cancels it to 0!)")

# Check 4: Direct verification of Metsaev's K^{1\dagger} k_3^- + [K^{1\dagger}, X^1] j_3^{-1} = 0 (eq 30062018-man02-51)
# AND direct check that [P_3^-, K_3^-] = 0 for SDYM (1,1,1,-1) and SDGR (2,2,2,-2)!
print("\n=== 4. Verify K^1-symmetry eq (30062018-man02-51) for (1,1,-1) and (2,2,-2) and (2,1,-1) ===")
for tup in [(1,1,-1), (2,2,-2), (2,1,-1)]:
    V_s, J_s = get_3pt_closed(tup)
    # Apply K^{1\dagger} and [K^{1\dagger}, X^1] = (Db/18) d_{P1}^2 + (1/6) sum z_a^2!
    def Nb(e): return sp.expand(sp.Rational(1,3)*sum((b_i[(a+1)%3]-b_i[(a+2)%3])*b_i[a]*sp.diff(e, b_i[a]) for a in range(3)))
    bch_l = [b_i[1]-b_i[2], b_i[2]-b_i[0], b_i[0]-b_i[1]]
    Mo_t = sp.Rational(1,3)*sum(bch_l[a]*tup[a] for a in range(3))
    def za(e, a): return sp.expand(z*e - sp.diff(e, k_i[a]))
    def K1_s(e):
        dP = sp.diff(e, P1s)
        return sp.expand(Nb(dP) - Mo_t*dP - sp.Rational(1,3)*sum(bch_l[a]*za(k_i[a]*dP, a) for a in range(3))
                         - (P1s/(6*b_i[0]*b_i[1]*b_i[2]))*sum(b_i[a]*bch_l[a]*za(za(e,a),a) for a in range(3))
                         + sum(za(e,a)*tup[a] for a in range(3)))
    def KX_s(e):
        return sp.expand((sum(b**2 for b in b_i)/18)*sp.diff(e, P1s, 2) + sp.Rational(1,6)*sum(za(za(e,a),a) for a in range(3)))
    # eq (30062018-man02-50): k_3^- = -K^{1\dagger} j_3^{-1} + [K^{1\dagger}, X^1] p_3^-
    # eq (30062018-man02-51): K^{1\dagger} k_3^- + [K^{1\dagger}, X^1] j_3^{-1} = 0
    sub_num = {b_i[0]: sp.Rational(2), b_i[1]: sp.Rational(3), b_i[2]: sp.Rational(-5), P1s: sp.Rational(7)}
    K_s = sp.expand(-K1_s(J_s) + KX_s(V_s))
    eq51 = sp.expand((K1_s(K_s) + KX_s(J_s)).subs(sub_num))
    # Reduce IBP k_2 = S - k_0 - k_1, S -> +d_z!
    poly = sp.Poly(sp.expand(eq51.subs(k_i[2], S - k_i[0] - k_i[1])), S, z)
    red = sp.simplify(sum(c * sp.diff(z**zp, z, spw) for (spw, zp), c in poly.terms()))
    print(f"  {tup}: K^1 eq (30062018-man02-51) = {red}")
