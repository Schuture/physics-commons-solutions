import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

# Verify:
# 1) Exact inverse dressing operator U_AdS(l)^{-1} V^{AdS}(l) = z^{Lam-1} P_L^Lam / b^l!
# 2) Exact curvature-dependent double-copy rule:
#      V^{AdS}(l, m) = C^{l,m} * U_AdS(l+m)[ z * (U_AdS(l)^{-1} V^{AdS}_0(l)) * (U_AdS(m)^{-1} V^{AdS}_0(m)) ]
#                    = C^{l,m} * (Vhat_l * Vhat_m)[ z^{Lam + M - 1} ] !
# 3) Exact flat-space limit R -> infinity with z = R + y, alpha = l_len/R, beta = m_len/R!

b1, b2, z, PL, R, y, l_len, m_len = sp.symbols('b1 b2 z PL R y l_len m_len')
b3 = -b1 - b2
bs = [b1, b2, b3]
bch = [b2 - b3, b3 - b1, b1 - b2]

def apply_U_op(expr, ls_tup, power_sign=+1):
    """Apply U_AdS(ls_tup)^{power_sign} = prod_{a=1}^3 (1 - bch_a/(3*sqrt(2)*PL) * d_z)^{power_sign*(Lam - 2*l_a)}
    to a polynomial expr in z (using exact truncated Taylor expansion in d_z)."""
    Lam = sum(ls_tup)
    expr = sp.expand(expr)
    deg_z = sp.Poly(expr, z).degree() if expr != 0 else 0
    # Compute Taylor coeffs of prod_a (1 - bch_a t / (3*sqrt(2)*PL))^{power_sign*(Lam - 2*l_a)} up to t^{deg_z}!
    cs = [sp.Integer(0)]
    qs = [sp.Integer(1)]
    for n in range(1, deg_z + 1):
        cn = sp.expand(-sp.factorial(n-1) * power_sign * sum((Lam - 2*ls_tup[a])*(bch[a]/(3*sp.sqrt(2)*PL))**n for a in range(3)))
        cs.append(cn)
        qn = sp.expand(sum(sp.binomial(n-1, j)*qs[j]*cs[n-j] for j in range(0, n)))
        qs.append(qn)
    res = sp.Integer(0)
    for n in range(deg_z + 1):
        res += (qs[n] / sp.factorial(n)) * sp.diff(expr, z, n)
    return sp.expand(res)

def V_ads_norm(ls_tup):
    Lam = sum(ls_tup)
    if Lam <= 0: return sp.Integer(0)
    bf = bs[0]**ls_tup[0]*bs[1]**ls_tup[1]*bs[2]**ls_tup[2]
    return sp.expand(apply_U_op(z**(Lam-1) * PL**Lam, ls_tup, +1)) / bf

print("=== 1. Verify exact invertibility U(l)^{-1} V_AdS(l) = z^{Lam-1} PL^Lam / b^l ===")
for tup in [(1,1,-1), (2,2,-2), (2,1,-1), (3,1,-1), (2,2,0), (3,2,-1), (2,2,2), (4,1,-1)]:
    Lam = sum(tup)
    bf = bs[0]**tup[0]*bs[1]**tup[1]*bs[2]**tup[2]
    V = V_ads_norm(tup)
    V_strip = sp.expand(apply_U_op(V * bf, tup, -1))
    diff = sp.simplify(V_strip - z**(Lam-1)*PL**Lam)
    print(f"  {str(tup):12s} (Lam={Lam}): U^{{-1}} V_AdS - z^{{Lam-1}} PL^Lam / b^l = {diff}")

print("\n=== 2. Verify exact curvature-dependent copy rule V_AdS(l+m) = (Vhat_l * Vhat_m)[z^{Lam+M-1}] ===")
for (lt, mt) in [
    ((1,1,-1), (1,1,-1)),  # SDYM x SDYM -> SDGR!
    ((1,1,-1), (2,1,-1)),  # Lam=1, M=2 -> Lam+M=3!
    ((2,1,-1), (1,0,1)),   # Lam=2, M=2 -> Lam+M=4!
    ((2,1,-1), (1,0,-1)),  # Lam=2, M=0! (analytic extension at M=0, a=0!)
    ((3,0,-1), (0,2,-1)),  # Lam=2, M=1 -> Lam+M=3!
    ((2,2,-1), (-1,1,1)),  # Lam=3, M=1 -> Lam+M=4!
    ((2,1,0),  (1,0,-1)),  # Lam=3, M=0 -> Lam+M=3!
    ((3,2,-1), (-1,0,2)),  # Lam=4, M=1 -> Lam+M=5!
]:
    ht = tuple(lt[a]+mt[a] for a in range(3))
    Lam, M = sum(lt), sum(mt); H = Lam + M
    # Direct V_AdS(h):
    V_direct = V_ads_norm(ht)
    # Via sequential action of Vhat_l then Vhat_m on z^{H-1}:
    bf_l = bs[0]**lt[0]*bs[1]**lt[1]*bs[2]**lt[2]
    bf_m = bs[0]**mt[0]*bs[1]**mt[1]*bs[2]**mt[2]
    step1 = apply_U_op(z**(H-1) * PL**M, mt, +1) / bf_m
    step2 = apply_U_op(step1 * PL**Lam, lt, +1) / bf_l
    diff1 = sp.simplify(step2 - V_direct)
    # Also verify strip-multiply-redress rule (when M >= 1):
    if M >= 1:
        Vl = V_ads_norm(lt); Vm = V_ads_norm(mt)
        p1 = apply_U_op(Vl * bf_l, lt, -1) / bf_l
        p2 = apply_U_op(Vm * bf_m, mt, -1) / bf_m
        redressed = apply_U_op(z * p1 * p2 * (bf_l * bf_m), ht, +1) / (bf_l * bf_m)
        diff2 = sp.simplify(redressed - V_direct)
    else:
        diff2 = "N/A (M=0, parent vanishes; use Vhat_m extension)"
    print(f"  {str(lt):10s} x {str(mt):10s} -> {str(ht):10s} (H={H}): diff(Vhat_l Vhat_m)={diff1}, diff(strip-mult-redress)={diff2}")

print("\n=== 3. Verify exact R -> infinity flat-space limit (z = R + y, alpha = l_len/R, beta = m_len/R) ===")
for (lt, mt, a_sh) in [
    ((1,1,-1), (1,1,-1), 0),
    ((2,1,-1), (1,0,1),  0),
    ((2,1,-1), (1,0,-1), 0),
    ((2,2,-1), (-1,1,1), 0),
    ((2,1,-1), (1,1,-1), 1),
]:
    ht = tuple(lt[a]+mt[a] for a in range(3))
    Lam, M = sum(lt), sum(mt); H = Lam + M
    nl, nm = Lam - 1 - a_sh, M + a_sh
    C_ads = ((l_len/R)**nl / sp.factorial(nl)) * ((m_len/R)**nm / sp.factorial(nm))
    V_ads_R = C_ads * V_ads_norm(ht).subs(z, R + y)
    # Take exact limit R -> oo (holding y, PL, b1, b2, l_len, m_len fixed)!
    V_lim = sp.simplify(sp.limit(V_ads_R, R, sp.oo))
    bf_h = bs[0]**ht[0]*bs[1]**ht[1]*bs[2]**ht[2]
    V_pon = (l_len**nl / sp.factorial(nl)) * (m_len**nm / sp.factorial(nm)) * PL**H / bf_h
    print(f"  {str(lt):10s} x {str(mt):10s} a={a_sh}: lim(R->oo) V_AdS - V_Ponomarev = {sp.simplify(V_lim - V_pon)}")
    # Also show O(1/R) curvature correction!
    sub_n = {b1: sp.Rational(2), b2: sp.Rational(3), PL: sp.Rational(5), y: 0, l_len: 1, m_len: 1}
    eps = sp.Symbol('eps') # eps = 1/R
    ser = sp.series(V_ads_R.subs(sub_n).subs(R, 1/eps), eps, 0, 3).removeO()
    print(f"    at b=(2,3,-5),PL=5,y=0,l=m=1: V_AdS(1/R) = {ser}")
