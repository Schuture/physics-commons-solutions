import sympy as sp

lam, t1, t2 = sp.symbols('lam t1 t2', real=True)
p01, p02, p13, p23, p12 = sp.symbols('p01 p02 p13 p23 p12')
s_tmp = sp.Symbol('eps')

print("=== 1. Exact Taylor expansion of m_3(a,b,c) at finite lam and lam=0 ===")
integrand = sp.exp((1-t1)*p01 + (1-t2)*p02 + t1*p13 + t2*p23 + lam*(1+t1-t2)*p12)
e_sub = integrand.subs({p01: s_tmp*p01, p02: s_tmp*p02, p13: s_tmp*p13, p23: s_tmp*p23, p12: s_tmp*p12})
for order in range(3):
    c_ord = sp.expand(sp.diff(e_sub, s_tmp, order).subs(s_tmp, 0) / sp.factorial(order))
    ic = sp.expand(sp.integrate(sp.integrate(c_ord, (t1, 0, t2)), (t2, 0, 1)))
    print(f"  m_3(a,b,c) coeff of p12 * [order {order}]: {ic}")
    print(f"    at lam=0: {sp.expand(ic.subs(lam, 0))}")

print("\n=== 2. Exact Taylor expansion of m_3(a,c,b) at finite lam and lam=0 ===")
# Term 1: -p13 int_{Delta_2} exp((1-t2)p01 + (1-t1)p03 + t2 p12 - t1 p23 + lam(1-t1-t2)p13)
# Term 2: swap t1 <-> t2
int_v2 = (sp.exp((1-t2)*p01 + (1-t1)*p02 + t2*p13 - t1*p23 + lam*(1-t1-t2)*p12)
        + sp.exp((1-t1)*p01 + (1-t2)*p02 + t1*p13 - t2*p23 + lam*(1-t1-t2)*p12))
e2_sub = int_v2.subs({p01: s_tmp*p01, p02: s_tmp*p02, p13: s_tmp*p13, p23: s_tmp*p23, p12: s_tmp*p12})
for order in range(2):
    c_ord = sp.expand(sp.diff(e2_sub, s_tmp, order).subs(s_tmp, 0) / sp.factorial(order))
    ic = sp.expand(-sp.integrate(sp.integrate(c_ord, (t1, 0, t2)), (t2, 0, 1)))
    print(f"  m_3(a,c,b) coeff of p13 * [order {order}]: {ic}")

print("\n=== 3. Check failure of naive (m_3 x m_3) to satisfy A_infty Stasheff relation ===")
# For an A_infinity algebra (A, m_2, m_3, ...), Stasheff at n=4 requires:
#   b_2 (m_3 \otimes m_2) ... wait: b_4(m) = m_2(m_3, 1) + m_2(1, m_3) + m_3(m_2, 1, 1) + m_3(1, m_2, 1) + m_3(1, 1, m_2) = 0
# If we replace m_3 -> m_3 \otimes m_3 and m_2 -> m_2 \otimes m_2 (ignoring degree shift, or using bar degree):
#   First, |m_3 \otimes m_3| = -2 != -1 (in bar grading, |m_n| = -1 for all n)!
#   Second, even on the homogeneous space where degree is ignored (e.g. testing on scalar-valued elements or y-functions):
#   For two strictly associative copies m_2^{(1)}, m_2^{(2)}, let x_i, y_i be arbitrary elements of A_lam1, A_lam2:
#   (m_2\otimes m_2)((m_3\otimes m_3)(1,2,3), 4) = m_2(m_3(x1,x2,x3), x4) \otimes m_2(m_3(y1,y2,y3), y4)
#   Notice this is QUADRATIC in m_3 (order g^2 = lambda_1 * lambda_2 or 1 * 1), NOT linear!
#   Wait: in the Stasheff relation, for A_lam1 \otimes A_lam2 with coupling eps_1 in A_lam1 and eps_2 in A_lam2:
#   If we put m_2 = m_2^{(1)}\otimes m_2^{(2)} and \tilde{m}_3 = m_3^{(1)}\otimes m_3^{(2)}, then
#   b_4(\tilde{m}_3, m_2) has a term [m_2(m_3(x), x4) \otimes m_2(m_3(y), y4) + m_3(m_2(x1,x2),x3,x4)? No, m_3(m_2(x1,x2),x3) \otimes m_3(m_2(y1,y2),y3)]
#   Take y_1, y_2, y_3, y_4 such that b_4(y) = 0 via a CANCELLATION between 5 terms sum_k A_k = 0,
#   and x_1, x_2, x_3, x_4 such that sum_k B_k = 0.
#   Then sum_k A_k B_k != 0 in general! Verify numerically right now!
import numpy as np
rng = np.random.default_rng(7)
def br(a,b): return a[1]*b[0]-a[0]*b[1]
def vadd(a,b): return (a[0]+b[0], a[1]+b[1])
def vsc(s,a): return (s*a[0], s*a[1])
def id2(A, B):
    if abs(A)<1e-8 or abs(B)<1e-8 or abs(A+B)<1e-8:
        return 0.5
    return (np.exp(A+B)-1)/(A*(A+B)) - (np.exp(B)-1)/(A*B)
def V1(q0,q1,q2,q3,lv):
    C = br(q0,q1)+br(q0,q2)+lv*br(q1,q2)
    A = -br(q0,q1)+br(q1,q3)+lv*br(q1,q2)
    B = -br(q0,q2)+br(q2,q3)-lv*br(q1,q2)
    return br(q1,q2)*np.exp(C)*id2(A,B)
def terms_aaac(Q0,Q1,Q2,Q3,Q4,lv):
    return np.array([
        +V1(Q0, vadd(Q1,Q2), Q3, Q4, lv)*np.exp(lv*br(Q1,Q2)),
        -V1(vadd(Q0, vsc(lv,Q1)), Q2, Q3, Q4, lv)*np.exp(br(Q0,Q1)),
        +V1(Q0, Q1, Q2, vadd(vsc(lv,Q3), Q4), lv)*np.exp(br(Q3,Q4)),
        -V1(Q0, Q1, vadd(Q2,Q3), Q4, lv)*np.exp(lv*br(Q2,Q3)),
    ])
P = [rng.normal(size=2)*0.4 for _ in range(5)]
Q = [rng.normal(size=2)*0.4 for _ in range(5)]
tA = terms_aaac(*P, 0.7)
tB = terms_aaac(*Q, 0.3)
print("  sum(tA) =", np.sum(tA), " sum(tB) =", np.sum(tB))
print("  sum(tA * tB) [naive m_3 x m_3 Stasheff residual!] =", np.sum(tA * tB))
print("  (relative to max|tA*tB| =", np.max(np.abs(tA*tB)), ")")
