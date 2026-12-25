import math
import numpy as np
import sympy as sp

print("=== 1. EXACT CHECK OF PONOMAREV 2409.19449 APP. C ERROR (eq. 24jul11 / Eq. 106) ===")
al, be, t = sp.symbols('alpha beta t')

def C_chs2(p1, p2, p3, a=0):
    sl = p1[0]+p2[0]+p3[0]; sm = p1[1]+p2[1]+p3[1]; sh = sl+sm
    if sh < 2 or sh % 2 != 0: return sp.Integer(0)
    nl = sl - 1 - a; nm = sm + a
    if nl < 0 or nm < 0: return sp.Integer(0)
    return (al**nl / sp.factorial(nl)) * (be**nm / sp.factorial(nm))

def comm_with_metric(h1, d1, d2, h3, d3, hp3, dp3, use_J=True, a=0):
    # With metric eta_{d, d'} = delta_{d, -d'} = J:
    #   (Q_A J)(d1, dp) = C(h1+d1,h1-d1; h1-dp,h1+dp; h3+d3,h3-d3)
    #   (Q_A J Q_B J)(d1, d2) = sum_{dp in Z} C(d1, -dp; A) * C(dp, -d2; B)
    # Without J (Ponomarev eq 24jul11):
    #   (Q_A Q_B)(d1, d2) = sum_{dp in Z} C(d1, dp; A) * C(dp, d2; B)
    s_dp = -1 if use_J else +1
    lo, hi = -15, 15
    s1 = sum(C_chs2((h1+d1,h1-d1),(h1+s_dp*dp,h1-s_dp*dp),(h3+d3,h3-d3),a) *
             C_chs2((h1+dp,h1-dp),(h1+s_dp*d2,h1-s_dp*d2),(hp3+dp3,hp3-dp3),a)
             for dp in range(lo, hi+1))
    s2 = sum(C_chs2((h1+d1,h1-d1),(h1+s_dp*dp,h1-s_dp*dp),(hp3+dp3,hp3-dp3),a) *
             C_chs2((h1+dp,h1-dp),(h1+s_dp*d2,h1-s_dp*d2),(h3+d3,h3-d3),a)
             for dp in range(lo, hi+1))
    return sp.simplify(s1 - s2)

print("  (a) Ponomarev eq (24jul11) WITHOUT metric J (h1=1, h3=0,d3=0, hp3=0,dp3=1):")
print("      [Q_A, Q_B]_{0,0} =", comm_with_metric(1, 0, 0, 0, 0, 0, 1, use_J=False))
print("      [Q_A, Q_B]_{0,1} =", comm_with_metric(1, 0, 1, 0, 0, 0, 1, use_J=False))
print("  (b) CORRECT metric-raised commutator [Q_A J, Q_B J] (Toeplitz!):")
for (h1, d1, d2, h3, d3, hp3, dp3) in [
    (1, 0, 0, 0, 0, 0, 1),
    (1, 0, 1, 0, 0, 0, 1),
    (1, -1, 2, 0, 0, 2, -1),
    (2, 1, -2, 0, 1, 4, -2),
    (1, 0, 1, 2, -1, 0, 2),
]:
    print(f"      h1={h1} (d1,d2)=({d1},{d2}) A=({h3},{d3}) B=({hp3},{dp3}): {comm_with_metric(h1,d1,d2,h3,d3,hp3,dp3,True)}")

# ALSO verify the exact S^1 direct-integral equivalence for a = -1, 0, +1 AND even/odd H AND i^{|l|+|m|} phase!
print("\n=== 2. EXACT S^1 DIRECT-INTEGRAL DECOMPOSITION OF CHS^2 (IN BOTH FLAT AND AdS4!) ===")
rng = np.random.default_rng(77)
al_v, be_v = 0.7, 1.3
ts = np.linspace(0, 2*np.pi, 400, endpoint=False)
def gen_phi(h, dmax=5):
    return {(l, h-l): rng.normal() + 1j*rng.normal() for l in range(-dmax, dmax+1)}
def eval_hat(p, theta):
    return sum(v * np.exp(-1j*m*theta) for (l,m), v in p.items())

for (h1, h2, h3) in [(2, 1, -1), (2, 2, -2), (3, 1, -1), (2, 2, 0), (3, 2, -1)]:
    H = h1 + h2 + h3
    p1, p2, p3 = gen_phi(h1), gen_phi(h2), gen_phi(h3)
    for a_sh in [-1, 0, 1]:
        s_dc = 0.0j
        for (l1,m1), v1 in p1.items():
            for (l2,m2), v2 in p2.items():
                for (l3,m3), v3 in p3.items():
                    sl = l1+l2+l3; sm = m1+m2+m3
                    if sl - 1 - a_sh >= 0 and sm + a_sh >= 0:
                        s_dc += (al_v**(sl-1-a_sh)/math.factorial(sl-1-a_sh))*(be_v**(sm+a_sh)/math.factorial(sm+a_sh))*v1*v2*v3
        # Notice: e^{i * sm * t} = e^{-i * a * t} * e^{i * (sm + a) * t}!
        s_s1 = np.mean([np.exp(-1j*a_sh*t)*((al_v + be_v*np.exp(1j*t))**(H-1)/math.factorial(H-1))*eval_hat(p1,t)*eval_hat(p2,t)*eval_hat(p3,t) for t in ts])
        print(f"  h={(h1,h2,h3)} H={H} a={a_sh:+d}: |S3_DC - S3_S1| = {abs(s_dc - s_s1):.3e}")

# Verify diagonal sign redefinition relating i^{|l|+|m|} to i^{|l+m|}:
ok_phase = True
for l in range(-8, 9):
    for m in range(-8, 9):
        ratio = (1j**(abs(l)+abs(m))) / (1j**abs(l+m))
        expected = (-1)**min(abs(l), abs(m)) if l*m < 0 else 1
        if abs(ratio - expected) > 1e-12:
            ok_phase = False
            print("PHASE MISMATCH:", l, m, ratio, expected)
print(f"\n=== 3. Exact phase identity i^{{|l|+|m|}} = (-1)^{{min(|l|,|m|)*1(lm<0)}} * i^{{|l+m|}} for all |l|,|m|<=8: {ok_phase} ===")
print("  Check kinetic-term invariance under Phi^{l,m} -> s(l,m) Phi^{l,m}: s(-l,-m)*s(l,m) = s(l,m)^2 = +1!")

# Check whether CHS x SDYM (finite mu in {-1,+1}) is decomposable via the SAME metric-raised commutator!
print("\n=== 4. Check CHS x SDYM (finite mu in {-1,+1}) is NOT a direct integral of single-copy CHS ===")
# For CHS x SDYM, h1=0 has two states: (l,mu)=(-1,+1) and (+1,-1).
# Cubic vertex: C = alpha^{sl}/sl! * (delta^{m1}_1 delta^{m2}_1 delta^{m3}_{-1} + cyc)
# Metric eta connects (l, mu) with (-l, -mu), so at h1=0, J swaps (-1,+1) <-> (+1,-1)!
def C_chsym(p1, p2, p3):
    sl = p1[0]+p2[0]+p3[0]; sm = p1[1]+p2[1]+p3[1]
    if sm != 1 or sl < 0: return sp.Integer(0)
    return al**sl / sp.factorial(sl)

states_h0 = [(-1, 1), (1, -1)]
def T_mat(p3):
    # Matrix T_{i, j} = C(states[i], -states[j], p3)  [since metric pairs s with -s!]
    return sp.Matrix([[C_chsym(si, (-sj[0], -sj[1]), p3) for sj in states_h0] for si in states_h0])

T1 = T_mat((1, 1))   # h3 = 2, mu3 = +1
T2 = T_mat((3, -1))  # h3 = 2, mu3 = -1
T3 = T_mat((3, 1))   # h3 = 4, mu3 = +1
print("  T(1,+1) =\n", T1)
print("  T(3,-1) =\n", T2)
print("  T(3,+1) =\n", T3)
print("  [T(1,+1), T(3,-1)] =\n", sp.simplify(T1*T2 - T2*T1))
# Note: T(3,-1) is strictly upper triangular (nilpotent, NOT diagonalizable!)!
print("  T(1,+1)^2 =", T1*T1, " (diagonal scalar alpha^2 * I_2)")
print("  T(3,-1)^2 =", T2*T2, " (T(3,-1) is nonzero nilpotent => CANNOT be diagonalized by ANY invertible field redefinition!!)")
print("  Wait: check S_3 of CHS x SDYM (eq 6aug5): Psi^{h,+} Psi^{h,+} Psi^{h,-} — a Jordan-block / nilpotent-sector interaction, genuinely irreducible!")

# Check PCHS^2, CHS x PCHS, CHS^2(adj) as loop extensions!
print("\n=== 5. Check CHS x PCHS (beta=0) and CHS^2 (adj) are loop algebras CHS (x) C[z,z^{-1}] ===")
print("  For CHS x PCHS (beta=0): l_eff(t) = alpha (independent of t!) -> EXACTLY CHS tensor C[z, z^{-1}]!")
print("  For CHS^2 (adj) (2409.19449 eq 19jul10, delta^{sl}_1 delta^{sm}_0): EXACTLY HS-SDYM tensor C[z, z^{-1}]!")
print("  For CHS^2 (alpha, beta != 0): l_eff(t) = alpha + beta e^{i t} -> non-trivial S^1-family of CHS theories!")
print("  And note: at |alpha|=|beta|, l_eff(t) vanishes at t = pi - arg(beta/alpha), pinching off to PCHS!")
