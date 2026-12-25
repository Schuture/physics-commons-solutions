import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from ads4_lc_lib import eval_JH_channel, get_3pt_closed, b_i, k_i, P1s, z

# Two completely independent generic momentum configs (sum b = 0, sum p = 0)!
ns1 = {'b': [sp.Rational(2), sp.Rational(3), sp.Rational(5), sp.Rational(-10)],
       'p': [sp.Rational(7), sp.Rational(-11), sp.Rational(13), sp.Rational(-9)]}
ns2 = {'b': [sp.Rational(4), sp.Rational(-7), sp.Rational(11), sp.Rational(-8)],
       'p': [sp.Rational(-3), sp.Rational(5), sp.Rational(17), sp.Rational(-19)]}

SYM = [(0,1,2,3),(0,2,3,1),(0,3,1,2)]
ORD = [(0,1,2,3),(1,2,3,0)]

def verify_dc(name, ext_pairs, C_pair, channels, ns=ns1, W_lim=7, w_lim=12):
    """Test [J_3 + X{H_3}, H_3] == 0 at ALL orders in (c1, c2, c3, z) for a double-copy theory!"""
    # Use the factorized unit-modulus phase i^{|l1|+|l2|+|l3|} * i^{|m1|+|m2|+|m3|} (which gives (-1)^W)!
    h_ext = tuple(sum(p) for p in ext_pairs)
    tot = sp.Integer(0)
    nz_W = []
    for perm in channels:
        p1, p2, p3, p4 = [ext_pairs[k] for k in perm]
        # Sum over all internal multi-indices (w, v, ...) with sum = W!
        dim = len(p1)
        for W in range(-W_lim, W_lim + 1):
            cLR = sp.Integer(0)
            if dim == 2:
                for w in range(-w_lim, w_lim + 1):
                    v = W - w
                    cL = C_pair(p1, p2, (w, v))
                    if cL == 0: continue
                    cR = C_pair(p3, p4, (-w, -v))
                    if cR == 0: continue
                    cLR += cL * cR
            elif dim == 3:
                for w in range(-6, 7):
                    for v in range(-6, 7):
                        u = W - w - v
                        cL = C_pair(p1, p2, (w, v, u))
                        if cL == 0: continue
                        cR = C_pair(p3, p4, (-w, -v, -u))
                        if cR == 0: continue
                        cLR += cL * cR
            cLR = sp.expand(cLR)
            if cLR != 0:
                nz_W.append((perm, W))
                tot += eval_JH_channel(perm, h_ext, W, cLR, ns, w_sign=True)
    res = sp.simplify(tot)
    print(f"  {name:52s} | #terms={len(nz_W):2d} | [J3+XH3,H3] = {'0' if res==0 else 'NONZERO: '+str(res)[:100]}")
    return res

al, be, ga = sp.symbols('alpha beta gamma')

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

def make_CHS_PCHS(alpha, sym_even=True):
    def C(p1, p2, p3):
        sl = p1[0]+p2[0]+p3[0]; sm = p1[1]+p2[1]+p3[1]; sh = sl + sm
        if sh <= 0 or sm != 0: return sp.Integer(0)
        if sym_even and sh % 2 != 0: return sp.Integer(0)
        if sl - 1 < 0: return sp.Integer(0)
        return alpha**(sl - 1) / sp.factorial(sl - 1)
    return C

def make_PCHS2(sym_even=True):
    def C(p1, p2, p3):
        sl = p1[0]+p2[0]+p3[0]; sm = p1[1]+p2[1]+p3[1]
        if sl != 2 or sm != 0: return sp.Integer(0)
        return sp.Integer(1)
    return C

def make_CHS_YM(alpha, sym_even=True):
    def C(p1, p2, p3):
        if not all(abs(x[1]) == 1 for x in (p1, p2, p3)): return sp.Integer(0)
        sm = p1[1]+p2[1]+p3[1]; sl = p1[0]+p2[0]+p3[0]
        if sm != 1 or sl < 0: return sp.Integer(0)
        if sym_even and (sl + sm) % 2 != 0: return sp.Integer(0)
        return alpha**sl / sp.factorial(sl)
    return C

def make_SDGR_KR_D():
    def C(p1, p2, p3):
        if not (all(abs(x[0]) == 1 for x in (p1, p2, p3)) and all(abs(x[1]) == 1 for x in (p1, p2, p3))):
            return sp.Integer(0)
        if p1[0]+p2[0]+p3[0] == 1 and p1[1]+p2[1]+p3[1] == 1:
            return sp.Integer(1)
        return sp.Integer(0)
    return C

def make_CHS3(alpha, beta, gamma, sym_even=True):
    def C(p1, p2, p3):
        sl = p1[0]+p2[0]+p3[0]; sm = p1[1]+p2[1]+p3[1]; sr = p1[2]+p2[2]+p3[2]
        sh = sl + sm + sr
        if sh <= 0 or (sym_even and sh % 2 != 0): return sp.Integer(0)
        if sl - 1 < 0 or sm < 0 or sr < 0: return sp.Integer(0)
        return (alpha**(sl-1)/sp.factorial(sl-1)) * (beta**sm/sp.factorial(sm)) * (gamma**sr/sp.factorial(sr))
    return C

def make_CHS2_adj():
    # Adjoint internal symmetry (2409.19449 eq 19jul10): C = delta^{sum l}_1 * delta^{sum m}_0!
    def C(p1, p2, p3):
        return sp.Integer(1) if (p1[0]+p2[0]+p3[0] == 1 and p1[1]+p2[1]+p3[1] == 0) else sp.Integer(0)
    return C

print("=== EXACT FINITE-RADIUS AdS4 [J_3+X{H_3}, H_3] VERIFICATION OF DOUBLE-COPY FAMILIES ===")
# 1. CHS^2 (colorless, sym, generic alpha, beta, ALL orders in c1,c2,c3,z!)
verify_dc("CHS^2 sym a=0 (1,1)(1,0)(1,1)(-1,0) h=(2,1,2,-1)", [(1,1),(1,0),(1,1),(-1,0)], make_CHS2(al,be,0,True), SYM)
verify_dc("CHS^2 sym a=0 (1,1)(2,0)(0,2)(-1,-1) h=(2,2,2,-2)", [(1,1),(2,0),(0,2),(-1,-1)], make_CHS2(al,be,0,True), SYM)
verify_dc("CHS^2 sym a=0 (2,1)(1,0)(0,1)(-1,0) h=(3,1,1,-1)", [(2,1),(1,0),(0,1),(-1,0)], make_CHS2(al,be,0,True), SYM)
verify_dc("CHS^2 sym a=1 (1,1)(2,0)(0,2)(-1,-1) h=(2,2,2,-2)", [(1,1),(2,0),(0,2),(-1,-1)], make_CHS2(al,be,1,True), SYM)
verify_dc("CHS^2 sym a=-1 (2,0)(1,1)(1,1)(-1,-1) h=(2,2,2,-2)", [(2,0),(1,1),(1,1),(-1,-1)], make_CHS2(al,be,-1,True), SYM)
verify_dc("CHS^2 sym a=0 (2,1)(1,1)(1,0)(-1,-1) h=(3,2,1,-2)", [(2,1),(1,1),(1,0),(-1,-1)], make_CHS2(al,be,0,True), SYM)
# Crucial check: what happens if we DROP the (sum l odd, sum m odd) vertices?! (Ponomarev 2409.19449 subtlety!)
verify_dc("CHS^2 sym NO odd-odd! (1,1)(2,0)(0,2)(-1,-1)", [(1,1),(2,0),(0,2),(-1,-1)], make_CHS2(al,be,0,True,False), SYM)
verify_dc("CHS^2 sym NO odd-odd! (2,1)(1,1)(1,0)(-1,-1)", [(2,1),(1,1),(1,0),(-1,-1)], make_CHS2(al,be,0,True,False), SYM)
# 2. CHS^2 (color-ordered / matrix-valued!)
verify_dc("CHS^2 ord a=0 (1,1)(1,0)(1,0)(-1,0) h=(2,1,1,-1)", [(1,1),(1,0),(1,0),(-1,0)], make_CHS2(al,be,0,False), ORD)
verify_dc("CHS^2 ord a=0 (1,1)(1,1)(1,0)(-1,0) h=(2,2,1,-1)", [(1,1),(1,1),(1,0),(-1,0)], make_CHS2(al,be,0,False), ORD)
# 3. CHS^2 with independent momentum config ns2!
verify_dc("CHS^2 sym a=0 ns2 (2,1)(1,1)(1,0)(-1,-1)", [(2,1),(1,1),(1,0),(-1,-1)], make_CHS2(al,be,0,True), SYM, ns=ns2)
# 4. CHS x PCHS, PCHS^2, CHS x YM, SDGR+KR+D, CHS^2 (adjoint), CHS^3!
verify_dc("CHS x PCHS sym (2,1)(1,-1)(1,0)(-1,0)", [(2,1),(1,-1),(1,0),(-1,0)], make_CHS_PCHS(al,True), SYM)
verify_dc("CHS x PCHS sym (2,1)(1,0)(1,0)(-1,-1) M=0", [(2,1),(1,0),(1,0),(-1,-1)], make_CHS_PCHS(al,True), SYM)
verify_dc("PCHS^2 sym (2,1)(1,-1)(1,0)(-1,0)", [(2,1),(1,-1),(1,0),(-1,0)], make_PCHS2(True), SYM)
verify_dc("CHS x YM sym (1,1)(1,1)(1,-1)(0,-1) [not ev]", [(1,1),(1,1),(1,-1),(0,-1)], make_CHS_YM(al,True), SYM)
verify_dc("CHS x YM sym (2,1)(1,1)(0,1)(-1,-1) h=(3,2,1,-2)", [(2,1),(1,1),(0,1),(-1,-1)], make_CHS_YM(al,True), SYM)
verify_dc("SDGR+KR+D (1,1)(1,1)(1,-1)(-1,-1) h=(2,2,0,-2)", [(1,1),(1,1),(1,-1),(-1,-1)], make_SDGR_KR_D(), SYM)
verify_dc("SDGR+KR+D (1,1)(1,1)(-1,1)(-1,-1) h=(2,2,0,-2)", [(1,1),(1,1),(-1,1),(-1,-1)], make_SDGR_KR_D(), SYM)
verify_dc("CHS^2 adj ord (2,1)(1,-1)(1,0)(-1,0)", [(2,1),(1,-1),(1,0),(-1,0)], make_CHS2_adj(), ORD)
verify_dc("CHS^3 sym (1,1,0)(1,0,1)(1,0,0)(-1,0,0)", [(1,1,0),(1,0,1),(1,0,0),(-1,0,0)], make_CHS3(al,be,ga,True), SYM, W_lim=5)
