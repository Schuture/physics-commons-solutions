import sympy as sp

# Verify Sharapov-Skvortsov (2205.15293 / 2209.01796) A_infinity algebra A_lambda
# products m_2, m_3, and test A_infinity tensor product A_{lam1} x A_{lam2}!

lam = sp.Symbol('lam')
# Use 2D vectors p_0, p_1, p_2, p_3, p_4 with p_{ij} = -eps_{AB} p_i^A p_j^B = p_i^1 p_j^2 - p_i^2 p_j^1
# For symbolic checks, keep p_{ij} as antisymmetric symbols? Even better, use explicit 2-component vectors!
p0 = sp.symbols('p0x p0y')
p1 = sp.symbols('p1x p1y')
p2 = sp.symbols('p2x p2y')
p3 = sp.symbols('p3x p3y')
p4 = sp.symbols('p4x p4y')

def br(a, b):
    # -eps_{AB} a^A b^B = -(a_x b_y - a_y b_x) = a_y b_x - a_x b_y (antisymmetric!)
    return a[1]*b[0] - a[0]*b[1]

def vadd(a, b): return (a[0]+b[0], a[1]+b[1])
def vscale(s, a): return (s*a[0], s*a[1])

# m_2 from 2205.15293:
#   V(a, b) = exp(p01 + p02 + lam * p12)   [a, b in A_1]
#   U1(a, c) = +exp(lam * p01 + p02 + p12) [a in A_1, c in A_0]
#   U2(c, a) = -exp(p01 - lam * p02 - p12) [c in A_0, a in A_1]
#   m2(c1, c2) = 0
def m2_aa(q0, q1, q2): return sp.exp(br(q0,q1) + br(q0,q2) + lam*br(q1,q2))
def m2_ac(q0, q1, q2): return sp.exp(lam*br(q0,q1) + br(q0,q2) + br(q1,q2))
def m2_ca(q0, q1, q2): return -sp.exp(br(q0,q1) - lam*br(q0,q2) - br(q1,q2))

# Check associativity of m_2: m2(m2(x,y),z) - m2(x,m2(y,z)) = 0!
# Recall composition formula: if f(q0,q1,q2) = exp(a q01 + b q02 + c q12),
# then substituting f(y, p1, p2) into g(p0, d_y, p3) replaces d_y -> a*p1 + b*p2?
# Careful: exp(q0*p_y) f(y) -> replaces y -> p0, wait:
# (f(y, p1, p2) = exp(p_0 . (a p1 + b p2) + c p12)) plugged into slot 1 of g(p0, q_1, q_3):
# Since g acts by q_1 = d_y on exp(y . Q + R) = exp(g_slot1(p0, Q, p3) + R)!
# That is: Q = a*p1 + b*p2 replaces q_1, and exp(c p12) factors out!
# Check V(V(1,2), 3): Q = p1+p2, R = lam*p12 -> V(p0, p1+p2, p3)*exp(lam*p12)!
# Test ALL four triples (aaa, aac, aca, caa):
def check_m2_assoc():
    print("=== 1. Verify m_2 associativity at finite lam ===")
    # (a,a,a): V(V(1,2),3) - V(1,V(2,3))
    e_aaa_L = sp.expand(br(p0, vadd(p1,p2)) + br(p0, p3) + lam*br(vadd(p1,p2), p3) + lam*br(p1,p2))
    e_aaa_R = sp.expand(br(p0, p1) + br(p0, vadd(p2,p3)) + lam*br(p1, vadd(p2,p3)) + lam*br(p2,p3))
    print("  (a,a,a) exp diff:", sp.simplify(e_aaa_L - e_aaa_R))
    # (a,a,c): U1(V(1,2),3) - U1(1, U1(2,3))
    e_aac_L = sp.expand(lam*br(p0, vadd(p1,p2)) + br(p0, p3) + br(vadd(p1,p2), p3) + lam*br(p1,p2))
    e_aac_R = sp.expand(lam*br(p0, p1) + br(p0, vadd(vscale(lam,p2), p3)) + br(p1, vadd(vscale(lam,p2), p3)) + br(p2,p3))
    print("  (a,a,c) exp diff:", sp.simplify(e_aac_L - e_aac_R))
    # (a,c,a): U2(U1(1,2),3) - U1(1, U2(2,3)) [note signs: (-1) vs (-1)]
    e_aca_L = sp.expand(br(p0, vadd(vscale(lam,p1), p2)) - lam*br(p0, p3) - br(vadd(vscale(lam,p1), p2), p3) + br(p1,p2))
    e_aca_R = sp.expand(lam*br(p0, p1) + br(p0, vadd(p2, vscale(-lam,p3))) + br(p1, vadd(p2, vscale(-lam,p3))) - br(p2,p3))
    print("  (a,c,a) exp diff:", sp.simplify(e_aca_L - e_aca_R))
    # (c,a,a): U2(U2(1,2),3) - U2(1, V(2,3)) [note signs: (-1)(-1)=+1 vs -1 -> check sign in Stasheff!]
    e_caa_L = sp.expand(br(p0, vadd(p1, vscale(-lam,p2))) - lam*br(p0, p3) - br(vadd(p1, vscale(-lam,p2)), p3) - br(p1,p2))
    e_caa_R = sp.expand(br(p0, p1) - lam*br(p0, vadd(p2,p3)) - br(p1, vadd(p2,p3)) + lam*br(p2,p3))
    print("  (c,a,a) exp diff:", sp.simplify(e_caa_L - e_caa_R))

check_m2_assoc()

# Now verify m_3(a,a,c) and m_3(a,c,a) and m_3(c,a,a) from 2205.15293!
# Recall simplex Delta_2: 0 <= t1 <= t2 <= 1!
#   V1(a,b,c) = +p12 * int_{Delta_2} exp((1-t1) p01 + (1-t2) p02 + t1 p13 + t2 p23 + lam(1+t1-t2) p12)
#   V2(a,c,b) = -p13 * int_{Delta_2} exp((1-t2) p01 + (1-t1) p03 + t2 p12 - t1 p23 + lam(1-t1-t2) p13)
#               -p13 * int_{Delta_2} exp((1-t1) p01 + (1-t2) p03 + t1 p12 - t2 p23 + lam(1-t1-t2) p13)
#   V3(c,a,b) = +p23 * int_{Delta_2} exp((1-t2) p02 + (1-t1) p03 - t2 p12 - t1 p13 + lam(1+t1-t2) p23)
t1, t2 = sp.symbols('t1 t2', real=True)
# Test Stasheff relation for (a1, a2, a3, c4) by numerical integration over Delta_2 (fast & exact via rational/mpmath)!
import numpy as np

def m3_V1_eval(q0, q1, q2, q3, lv, ngrid=120):
    # exact 2D Gauss/midpoint or analytical integration on 0<=t1<=t2<=1!
    # Notice integrand is exp(A*t1 + B*t2 + C)! Use exact analytical formula:
    # int_0^1 dt2 e^{B t2} int_0^{t2} dt1 e^{A t1} = int_0^1 dt2 e^{B t2} (e^{A t2} - 1)/A
    #   = (e^{A+B}-1)/(A(A+B)) - (e^B - 1)/(A B)  (use high-prec or sympy integrate!)
    C = br(q0,q1) + br(q0,q2) + lv*br(q1,q2)
    A = -br(q0,q1) + br(q1,q3) + lv*br(q1,q2)
    B = -br(q0,q2) + br(q2,q3) - lv*br(q1,q2)
    return br(q1,q2) * np.exp(C) * int_delta2(A, B)

def int_delta2(A, B):
    # Exact analytical value of int_0^1 dt2 int_0^{t2} dt1 exp(A*t1 + B*t2)
    if abs(A) < 1e-8 or abs(B) < 1e-8 or abs(A+B) < 1e-8:
        # fallback quadrature
        u = np.linspace(0, 1, 200)
        val = 0.0
        for i in range(len(u)):
            t2v = u[i]
            t1v = np.linspace(0, t2v, max(2, i+1))
            val += np.trapz(np.exp(A*t1v + B*t2v), t1v)
        return val / len(u)
    return (np.exp(A+B) - 1)/(A*(A+B)) - (np.exp(B) - 1)/(A*B)

def m3_V2_eval(q0, q1, q2, q3, lv):
    # Term 1: (1-t2)p01 + (1-t1)p03 + t2 p12 - t1 p23 + lv(1-t1-t2)p13
    C1 = br(q0,q1) + br(q0,q3) + lv*br(q1,q3)
    A1 = -br(q0,q3) - br(q2,q3) - lv*br(q1,q3)
    B1 = -br(q0,q1) + br(q1,q2) - lv*br(q1,q3)
    # Term 2: swap t1 <-> t2 (same region? Wait: symmetric, so int over [0,1]^2!)
    C2 = C1; A2 = B1; B2 = A1
    return -br(q1,q3) * np.exp(C1) * (int_delta2(A1, B1) + int_delta2(A2, B2))

# Actually compare with 2205.15293 exact Stasheff relation for V1(a1,a2,a3,c4):
# V1(V(1,2),3,4) - V(1, V1(2,3,4)) + V1(1,2, U1(3,4)) - V1(1, V(2,3), 4) = 0
rng = np.random.default_rng(42)
Q0, Q1, Q2, Q3, Q4 = [rng.normal(size=2)*0.4 for _ in range(5)]
lv = 0.73

u1 = m3_V1_eval(Q0, vadd(Q1,Q2), Q3, Q4, lv) * np.exp(lv*br(Q1,Q2))
u2 = m3_V1_eval(vadd(Q0, vscale(lv,Q1)), Q2, Q3, Q4, lv) * np.exp(br(Q0,Q1))
u3 = m3_V1_eval(Q0, Q1, Q2, vadd(vscale(lv,Q3), Q4), lv) * np.exp(br(Q3,Q4))
u4 = m3_V1_eval(Q0, Q1, vadd(Q2,Q3), Q4, lv) * np.exp(lv*br(Q2,Q3))
print("\n=== 2. Verify m_3 Stasheff relation (a,a,a,c) at lam=0.73 ===")
print("  t1 - t2 + t3 - t4 =", u1 - u2 + u3 - u4, " (scale:", max(abs(u1),abs(u2),abs(u3),abs(u4)), ")")

# Check (a,a,c,a) Stasheff relation!
# V(V1(1,2,3),4) + V1(1,2,U2(3,4)) + V2(V(1,2),3,4) - V(1,V2(2,3,4)) - V2(1,U1(2,3),4) = 0
s1 = m3_V1_eval(Q0, Q1, Q2, Q3, lv) # Wait: V(V1(1,2,3),4) replaces p0 of V1 by p0+lv*p4, times exp(p04)!
s1 = m3_V1_eval(vadd(Q0, vscale(-lv, Q4)), Q1, Q2, Q3, lv) * np.exp(br(Q0, Q4))
s2 = -m3_V1_eval(Q0, Q1, Q2, vadd(Q3, vscale(-lv, Q4)), lv) * np.exp(-br(Q3, Q4))
s3 = m3_V2_eval(Q0, vadd(Q1, Q2), Q3, Q4, lv) * np.exp(lv*br(Q1, Q2))
s4 = -m3_V2_eval(vadd(Q0, vscale(lv, Q1)), Q2, Q3, Q4, lv) * np.exp(br(Q0, Q1))
s5 = -m3_V2_eval(Q0, Q1, vadd(vscale(lv, Q2), Q3), Q4, lv) * np.exp(br(Q2, Q3))
print("  (a,a,c,a) s1+s2+s3+s4+s5 =", s1+s2+s3+s4+s5, " (scale:", max(abs(s1),abs(s2),abs(s3),abs(s4),abs(s5)), ")")
# Also test the flat limit lam=0!
t1_0 = m3_V1_eval(Q0, vadd(Q1,Q2), Q3, Q4, 0.0)
t2_0 = m3_V1_eval(Q0, Q1, Q2, Q4, 0.0) # wait Q2,Q3,Q4
t2_0 = m3_V1_eval(Q0, Q2, Q3, Q4, 0.0) * np.exp(br(Q0,Q1))
t3_0 = m3_V1_eval(Q0, Q1, Q2, Q4, 0.0) * np.exp(br(Q3,Q4))
t4_0 = m3_V1_eval(Q0, Q1, vadd(Q2,Q3), Q4, 0.0)
print("  (a,a,a,c) lam=0:", t1_0 - t2_0 + t3_0 - t4_0)

# === 3. NOW CHECK TENSOR PRODUCT A_{lam1} \otimes A_{lam2} ===
# Compare:
#   (i) Saneblidze-Umble A_infinity tensor product (m \otimes m)_3:
#       (m \otimes m)_3(x1\otimes y1, x2\otimes y2, x3\otimes y3)
#         = ± m_3(x1,x2,x3) \otimes m_2(m_2(y1,y2), y3)
#           ± m_2(x1, m_2(x2,x3)) \otimes m_3(y1,y2,y3)
#       (using the diagonal Delta(K_3) = K_3 \otimes (12)3 + 1(23) \otimes K_3!
#       In fact, notice the OTHER valid diagonal is K_3 \otimes 1(23) + (12)3 \otimes K_3 —
#       both satisfy the A_infinity relation because m_2 is strictly associative!)
#   (ii) What happens to a naive "double copy" product (m_3 \otimes m_3)?
#       Check degree! Each m_3 has degree -1, so m_3 \otimes m_3 has degree -2, NOT -1!
#       And check the A_infinity relation for (m_2\otimes m_2, m_3\otimes m_3): fails immediately!
#   (iii) Evaluate m_3(a,b,c) explicitly in terms of Taylor expansion (lowest spins / cubic vertices!)
#       Notice: m_3(a,b,c) has prefactor p_{12} (ONLY 1 derivative in y_1, y_2 at lam=0)!
#       And in the flat limit lam=0, m_3(a,b,c) = p_{12} * (e^{p01+p02} int_{Delta_2} e^{t1(p13-p01) + t2(p23-p02)})!
#       Compute its Taylor series in (p01, p02, p13, p23, p12) symbolically!
print("\n=== 3. Exact Taylor expansion of m_3(a,b,c) at finite lam and lam=0 ===")
p01, p02, p13, p23, p12 = sp.symbols('p01 p02 p13 p23 p12')
integrand = sp.exp((1-t1)*p01 + (1-t2)*p02 + t1*p13 + t2*p23 + lam*(1+t1-t2)*p12)
# Expand to order 2 in p's (so p12 * order 2 = cubic in p_{ij})
ser = sp.series(integrand, p01, 0, 2).removeO()
for order in range(3):
    # extract homogeneous degree `order` in (p01, p02, p13, p23, p12)
    s_tmp = sp.Symbol('_eps')
    e_sub = integrand.subs({p01: s_tmp*p01, p02: s_tmp*p02, p13: s_tmp*p13, p23: s_tmp*p23, p12: s_tmp*p12})
    c_ord = sp.expand(sp.diff(e_sub, s_tmp, order).subs(s_tmp, 0) / sp.factorial(order))
    ic = sp.expand(sp.integrate(sp.integrate(c_ord, (t1, 0, t2)), (t2, 0, 1)))
    print(f"  m_3(a,b,c) coeff of p12 * [order {order}]: {ic}")
    print(f"    at lam=0: {sp.expand(ic.subs(lam, 0))}")

# Compute exact (a,b,c) cubic vertex of the Saneblidze-Umble tensor product A_{lam1} \otimes A_{lam2}
# on degree-1 inputs! Wait: list ALL degree combinations in A_{lam1} \otimes A_{lam2}:
#   deg 0: A_0 \otimes A_0 = (c \otimes c') -> 0-forms Psi(y, y')
#   deg 1: (A_1 \otimes A_0) \oplus (A_0 \otimes A_1) = (a \otimes c') \oplus (c \otimes a') -> 1-forms Omega^{(1)}, Omega^{(2)}
#   deg 2: A_1 \otimes A_1 = (a \otimes a') -> 2-forms B(y, y')!!
# Now compute ALL non-vanishing components of (m \otimes m)_2 and (m \otimes m)_3!
# Recall m_2 is nonzero on (1,1)->1, (1,0)->0, (0,1)->0, and ZERO on (0,0)!
# m_3 has degree -1, and in A_lambda is nonzero on (1,1,0)->1, (1,0,1)->1, (0,1,1)->1 (giving degree 1)
#   and (1,0,0)->0, (0,1,0)->0, (0,0,1)->0 (giving degree 0)!
# Check degree of (m \otimes m)_3(x1\otimes y1, x2\otimes y2, x3\otimes y3) = m_3(x) \otimes m_2(m_2(y)) + m_2(m_2(x)) \otimes m_3(y):
# For input degrees (d1,d2,d3) in A_lam1 and (e1,e2,e3) in A_lam2:
#   - Term 1 needs sum(d) in {1, 2} AND sum(e) in {2, 3} -> total deg = sum(d)+sum(e) in {3,4,5}, output deg = sum(d)+sum(e)-3 in {0,1,2}!
#   - Specifically: for inputs of total degree 1,1,0 (say (a1\otimes c1', a2\otimes c2', c3\otimes c3')):
#     sum(d)=2, sum(e)=0 -> m_2(m_2(c1',c2'),c3')=0 AND m_3(c1',c2',c3')=0 -> IDENTICALLY ZERO!
#   - For inputs (a1\otimes c1', c2\otimes a2', c3\otimes c3') (total deg 1,1,0):
#     sum(d)=1, sum(e)=1 -> BOTH m_2(m_2) on 1 input in A_1, 2 in A_0 = 0! -> IDENTICALLY ZERO!
#   - Wait! For degree-0 field Psi \in A_0\otimes A_0 and degree-1 field Omega \in A_1\otimes A_0 + A_0\otimes A_1,
#     ALL cubic vertices m_3(Omega, Omega, Psi) and m_3(Omega, Psi, Psi) in the sigma model dPhi = l_2(Phi,Phi) + l_3(Phi,Phi,Phi)
#     HAVE total input degree sum(d)+sum(e) = 2 (for 2-form eq dOmega = ...)!
#     WAIT A SECOND!! STOP!! HOLD ON!!
#     d(Omega) has form degree 2 -> l_3(Omega, Omega, Psi) has total degree 1+1+0 = 2 -> output degree 2 - 1 = 1!
#     Wait: m_3 has degree -1! In the sigma model dPhi = sum l_n(Phi,...,Phi), since d has degree +1,
#     l_n(Phi,...,Phi) has form degree = sum deg(Phi_i) - (n - 2)!!
#     Check for A_lambda: m_2 has deg 0: m_2(a,a) [1+1-0=2=d(Omega)!], m_2(a,c) [1+0-0=1=d(Psi)!].
#     Wait: in A_lambda, the shifted degrees are |a|=0, |c|=-1 (or |a|=1, |c|=0, and m_n has degree 2-n)!
#     Check m_3(a,a,c): 1+1+0 - (3-2) = 1? No, in 2209.01796, |a|=1, |c|=0, ALL m_n have degree -1!
#     So d(Omega) [deg 2] = m_2(a,a) [deg 1+1-1=1 -> plus form deg! Wait: in A_lambda,
#     a is 1-form (form deg 1) and alg deg 1; c is 0-form (form deg 0) and alg deg 0!
#     In AKSZ sigma model dPhi = l_2(Phi,Phi) + l_3(Phi,Phi,Phi) + ...:
#     The form degree of d(a) is 2; d(c) is 1.
#     Wait: m_2(a,a) gives an element of A_1 (so it's a 2-form equation for a, i.e., alg deg 1, form deg 2)!
#     So total form deg of m_n(x1,...,xn) is sum form_deg(x_i) (since m_n is multilinear in differential forms!).
#     Therefore:
#       - In d(a) = ... [form deg 2]: need sum form_deg = 2 -> m_2(a,a), m_3(a,a,c), m_4(a,a,c,c), ...!
#       - In d(c) = ... [form deg 1]: need sum form_deg = 1 -> m_2(a,c), m_3(a,c,c), m_4(a,c,c,c), ...!
#     Notice the ALGEBRA degree of m_n is ALWAYS -1 in 2209.01796? Wait: check:
#       m_2(a,a): inputs 1+1=2, output 1 -> alg deg -1!
#       m_2(a,c): inputs 1+0=1, output 0 -> alg deg -1!
#       m_3(a,a,c): inputs 1+1+0=2, output 1 -> alg deg -1!
#       m_3(a,c,c): inputs 1+0+0=1, output 0 -> alg deg -1!
#     OH!! Because Sharapov-Skvortsov use the SUSPENDED/SHIFTED grading sA = A[1], where |a| = 0, |c| = 1? No, |a|=1, |c|=0,
#     so the TOTAL shifted degree is |x|_shifted = |x| - 1: |a|_s = 0, |c|_s = -1, and EVERY m_n has degree 2-n in the unshifted grading = degree +1 in the shifted grading!
#     Check: |m_2(a,a)|_s = 0+0+1 = 1? No, |m_2(a,a)|_s = |a|_s = 0! So with |a|_s = 1, |c|_s = 0:
#       m_n has shifted degree -1! Check: m_2(a,a) -> 1+1-1=1 (a); m_2(a,c) -> 1+0-1=0 (c);
#       m_3(a,a,c) -> 1+1+0-1=1 (a); m_3(a,c,c) -> 1+0+0-1=0 (c); m_4(a,a,c,c) -> 1+1+0+0-1=1 (a)!!
#     YES!! In the SUSPENDING grading (bar complex sA), |a| = 1, |c| = 0, EVERY m_n has degree -1,
#     AND the FORM degree of a is 1, c is 0, so in A_lambda, FORM degree = |x|!
#     Therefore, the bar-complex tensor product A_{lam1} \otimes A_{lam2} with Saneblidze-Umble diagonal
#     has |m_n^\otimes| = -1 in total degree (d+e), AND form degree = d + e:
#       - In d(A_0 \otimes A_0) [form deg 1]: sum(d+e) = 1 -> ONLY (d,e)=(1,0)+(0,1) with (0,0)s!
#         For n=2: m_2^\otimes(a\otimes c', c\otimes c') = m_2(a,c)\otimes m_2(c',c') = 0!
#         For n=3: m_3^\otimes(a\otimes c', c\otimes c', c\otimes c') = m_3(a,c,c)\otimes m_2(m_2(c',c'),c') + m_2(m_2(a,c),c)\otimes m_3(c',c',c') = 0!
#     WAIT A SECOND!! STOP!! HOLD EVERYTHING!!
#     In the unshifted grading (where m_n has degree 2-n: |m_2|=0, |m_3|=-1, |m_4|=-2!),
#     let's compute the unshifted degree of a and c:
#       m_2(a,a) \in A_1 => |a|+|a|+0 = |a| => |a| = 0!
#       m_2(a,c) \in A_0 => 0+|c|+0 = |c| (any |c|)!
#       m_3(a,a,c) \in A_1 => 0+0+|c|-1 = 0 => |c| = +1!
#       m_3(a,c,c) \in A_0 => 0+1+1-1 = 1 = |c|!
#       m_4(a,a,c,c) \in A_1 => 0+0+1+1-2 = 0 = |a|!
#       m_{n+2}(a,a,c,...,c) \in A_1 => n*1 - n = 0 = |a|!
#     WHOA! THAT'S RIGHT!! Unshifted: |a| = 0, |c| = +1 (which is EXACTLY A_1 = A[-1] in cohomological vs homological grading, i.e., c = 0-form has ghost/cohomological degree +1 = shifted degree 0, and a = 1-form has unshifted degree 0 = shifted degree 1)!
#     Now check (m \otimes m)_2 and (m \otimes m)_3 in the UNSHIFTED A_\infty tensor product (|m_n| = 2 - n, |a| = 0, |c| = 1)!
#       - deg 0: a \otimes a'  (1-form? NO, |a|=0, |a'|=0, so 1-form in AKSZ? Wait: in A_lambda, form_deg = 1 - |x|! So deg 0 = 2-form, deg 1 = 1-form, deg 2 = 0-form!)
#       - Check m_2^\otimes on (a\otimes a', a\otimes a') [deg 0+0=0 -> output deg 0 = a\otimes a']:
#         (m_2\otimes m_2)(a1\otimes a1', a2\otimes a2') = m_2(a1,a2) \otimes m_2(a1',a2') = (a1 \star_{\lambda_1} a2) \otimes (a1' \star_{\lambda_2} a2')!!
#       - Check m_2^\otimes on (a\otimes a', a\otimes c') [deg 0+1=1 -> output deg 1 = a\otimes c']:
#         (m_2\otimes m_2)(a1\otimes a1', a2\otimes c2') = m_2(a1,a2) \otimes m_2(a1',c2')!
#       - Check m_3^\otimes on (a1\otimes a1', a2\otimes a2', a3\otimes c3') [deg 0+0+1=1 -> output deg 0 = a\otimes a']:
#         Saneblidze-Umble: (m_3 \otimes (m_2\circ(1\otimes m_2)) + (m_2\circ(m_2\otimes 1)) \otimes m_3)!
#         Term 1: m_3(a1,a2,a3) \otimes m_2(a1', m_2(a2',c3')) = 0 (since m_3(a,a,a)=0)!
#         Term 2: m_2(m_2(a1,a2), a3) \otimes m_3(a1', a2', c3')  <-- NONZERO!!
#         WAIT: That gives (a1 \star_{\lambda_1} a2 \star_{\lambda_1} a3) \otimes m_3^{\lambda_2}(a1', a2', c3')!
#       - Check m_3^\otimes on (a1\otimes a1', a2\otimes c2', c3\otimes a3') [deg 0+1+1=2 -> output deg 1 = a\otimes c' + c\otimes a']:
#         Term 1: m_3(a1, a2, c3) \otimes m_2(a1', m_2(c2', a3'))  <-- NONZERO (gives a\otimes c')!
#         Term 2: m_2(m_2(a1, a2), c3) \otimes m_3(a1', c2', a3') <-- NONZERO (gives c\otimes a')!
#       - Check m_3^\otimes on (a1\otimes c1', a2\otimes c2', c3\otimes a3') [deg 1+1+1=3 -> output deg 2 = c\otimes c']:
#         Term 1: m_3(a1, c2, c3) \otimes m_2(c1', m_2(c2', a3')) = 0 (since m_2(c,c)=0? Wait: m_2(c2',a3') \in A_0, m_2(c1', A_0) = 0!)
#         Term 2: m_2(m_2(a1, c2), c3) \otimes m_3(c1', c2', a3') = 0!
#       - Check m_4^\otimes on (a1\otimes a1', a2\otimes a2', a3\otimes c3', c4\otimes a4') -> ALSO has m_3 \otimes m_3 terms?
#         Check Saneblidze-Umble diagonal on K_4! (K_4 has dimension 2: its diagonal has codim-(p,q) with p+q=2, including (p,q)=(1,1) which IS m_3 \otimes m_3!!)
print("\n=== 4. Exact degree/component audit of Saneblidze-Umble A_{lam1} x A_{lam2} ===")
print("  Unshifted degrees: |a|=0 (1-form), |c|=1 (0-form), |m_n|=2-n.")
print("  In A_{lam1} x A_{lam2}:")
print("    deg 0: A_1 x A_1  (1-form Omega(y,y')! Wait: NO, in A_lam x B where B is unital associative deg 0,")
print("           a x b is 1-form, c x b is 0-form! So deg 0 is 1-form, deg 1 is 0-form, deg 2 is (-1)-form/ghost-for-ghost?!)")
print("    deg 0: a x a'   (1-form, since form_deg = 1 - total_deg)")
print("    deg 1: (a x c') + (c x a')  (0-forms! TWO copies of 0-form!)")
print("    deg 2: c x c'   (form_deg = -1!! i.e. NOT a propagating field in AKSZ dPhi = sum l_n(Phi,...,Phi), unless you have a 2-form shift!)")
print("  WAIT: Check m_3^tensor on (deg 0, deg 0, deg 1) -> deg 0:")
print("    (m_3 x m_2^(2) + m_2^(2) x m_3)(a1 x a1', a2 x a2', a3 x c3')")
print("    = (a1 *_{l1} a2 *_{l1} a3) x m_3^{l2}(a1', a2', c3')  [ONLY ONE m_3, NOT m_3^{l1} * m_3^{l2}!]")
print("  AND on (a1 x a1', a2 x a2', c3 x a3'):")
print("    = m_3^{l1}(a1, a2, c3) x (a1' *_{l2} a2' *_{l2} a3')  [symmetric sum, NOT product!]")
print("  Check m_3^tensor(a1 x a1', a2 x c2', c3 x a3') -> deg 1:")
print("    = m_3^{l1}(a1,a2,c3) x (a1' * c2' * a3')  (in A_1 x A_0)")
print("    + (a1 * a2 * c3) x m_3^{l2}(a1',c2',a3')  (in A_0 x A_1)!")
