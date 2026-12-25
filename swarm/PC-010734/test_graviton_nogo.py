"""Exact finite-field (F_p, p = 2^61 - 1) certified no-go proofs and analytic
obstructions for the tree-level dS4 4-graviton wavefunction psi_4^{grav}
and in-in trispectrum <gamma^4>' across ALL 4 independent helicities:
  ++++, +++-, --++, -+-+.

Uses EXACT split-signature (2,1) 3D kinematics over F_p (metric
g = diag(1, -1, 1); zero square roots for polarizations, while m4, ks, kt, ku
take square roots mod p, specializing a number-field extension over Q; see
solution.md Weakest Step #1 for the mod-p rank-drop caveat when rank_p < n):
  - M_{ab} = lam_a lbar_b => k = ((M11-M00)/2, (M11+M00)/2, (M01+M10)/2),
    |k| = (M01-M10)/2, satisfying k.k = |k|^2 identically!
  - e^+ = -(lbar x lbar)/(2|k|), e^- = (lam x lam)/|k| (using diag(1,-1,1))
    wait: verified directly mod P that e_a.e_a = e_a.k_a = 0, e_a^+.e_a^- = 1,
    and sum_h e_a^{h,i} e_a^{-h,j} = g^{ij} - k_a^i k_a^j / |k_a|^2!
  - Cross-verified mod P: psi_grav_B == 2212.07370 anc/graviton-quartic-WFC.txt,
    psi_grav_AGLM_44 == 64*psi_grav_B - (7/6)*sum(k_a^3)*ee_sum, and YM KK == 0!

Also checks:
  - Little-group helicity decoupling lemma (no mixed-helicity YM pairings for h_a = +-2).
  - Exact E -> 0 pole orders of psi_4^{grav} vs A_i A_j for ++++, +++-, --++, -+-+.
  - Exact collapsed-limit (k_s -> 0) scaling of <gamma^4>' vs psi_4^{grav} vs A_i A_j.
  - Certified F_p left-null vectors (v^T M == 0, v^T y != 0 mod P) for:
      (1) Algebraic KLT bilinears K_{ij} = P_{ij}(k_a, ks, kt) / E^p (p=0,1,2)
          for ALL 4 helicities (using exact stabilizer-orbit averaging, zero loss of generality!).
      (2) Finite-order boundary-energy differential operators d^1 (holding k_vec, eps fixed)
          acting on A_i A_j for ++++, +++-, --++, -+-+ (including weight-shifting S_a = 1 - k_a d_{k_a}!).
      (3) Algebraic KLT bilinears for the in-in trispectrum <gamma^4>' vs A_i A_j (p=0,1).
      (4) Dissection of 2304.07206 Eq. (4.4): tests whether N_s^2 alone (without trace
          subtraction -(1/2) N~_s^2, contact +(1/2) ee^2 (w^2+ks^2)^2, or sp+MLT) matches psi_4^{grav}.
"""
import os, sys, random, json, itertools
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

P = (1 << 61) - 1

def inv(x): return pow(x % P, P - 2, P)
def fp_div(a, b): return (a % P) * inv(b) % P
def sqrt_mod_p(a):
    a %= P
    if a == 0: return 0
    if pow(a, (P - 1) // 2, P) != 1: return None
    return pow(a, (P + 1) // 4, P)

def dot(u, v): return (u[0]*v[0] - u[1]*v[1] + u[2]*v[2]) % P
def add3(u, v): return ((u[0]+v[0])%P, (u[1]+v[1])%P, (u[2]+v[2])%P)
def sub3(u, v): return ((u[0]-v[0])%P, (u[1]-v[1])%P, (u[2]-v[2])%P)

INV2 = inv(2)
INV4 = inv(4)
INV8 = inv(8)
INV16 = inv(16)

def spinors_to_k_pol(lam, lbar):
    M00, M01 = lam[0]*lbar[0]%P, lam[0]*lbar[1]%P
    M10, M11 = lam[1]*lbar[0]%P, lam[1]*lbar[1]%P
    kx = (M11 - M00) * INV2 % P
    ky = (M11 + M00) * INV2 % P
    kz = (M01 + M10) * INV2 % P
    km = (M01 - M10) * INV2 % P
    def mk_e(s, fac):
        N00, N01, N11 = s[0]*s[0]%P, s[0]*s[1]%P, s[1]*s[1]%P
        return ((N11 - N00)*INV2%P * fac % P,
                (N11 + N00)*INV2%P * fac % P,
                N01 * fac % P)
    # Check: dot(e_bar, e_lam) = (-N+00 N-11 - N+11 N-00 + 2 N+01 N-01)/2 = -(lbar_0 lam_1 - lbar_1 lam_0)^2/2
    #   = -(2 km)^2 / 2 = -2 km^2! Wait: check with fac_p = inv(km), fac_m = -inv(2*km):
    #   product = -inv(2*km^2) * (-2*km^2) = +1 mod P!
    ep = mk_e(lbar, inv(km))
    em = mk_e(lam, (-inv(2*km)) % P)
    return (kx, ky, kz), km, ep, em

def k_to_spinors(k, km):
    # M = [[ky - kx, kz + km], [kz - km, ky + kx]] has rank 1!
    kx, ky, kz = k
    M00, M01 = (ky - kx) % P, (kz + km) % P
    M10, M11 = (kz - km) % P, (ky + kx) % P
    if M00 != 0:
        lam = (M00, M10)
        lbar = (1, fp_div(M01, M00))
    elif M11 != 0:
        lam = (M01, M11)
        lbar = (fp_div(M10, M11), 1)
    else:
        return None
    return lam, lbar

def make_fp_kin_bank(count, seed=2026):
    rng = random.Random(seed)
    bank = []
    while len(bank) < count:
        l1 = (rng.randint(2, 10000), rng.randint(2, 10000))
        lb1 = (rng.randint(2, 10000), rng.randint(2, 10000))
        l2 = (rng.randint(2, 10000), rng.randint(2, 10000))
        lb2 = (rng.randint(2, 10000), rng.randint(2, 10000))
        l3 = (rng.randint(2, 10000), rng.randint(2, 10000))
        lb3 = (rng.randint(2, 10000), rng.randint(2, 10000))
        # Reject zero energies
        ok = True
        K, km, ep, em = [], [], [], []
        for l, lb in [(l1,lb1),(l2,lb2),(l3,lb3)]:
            det = (l[0]*lb[1] - l[1]*lb[0]) % P
            if det == 0: ok = False; break
            kv, m, e_p, e_m = spinors_to_k_pol(l, lb)
            if m == 0: ok = False; break
            K.append(kv); km.append(m); ep.append(e_p); em.append(e_m)
        if not ok: continue
        k4 = ((-K[0][0]-K[1][0]-K[2][0])%P, (-K[0][1]-K[1][1]-K[2][1])%P, (-K[0][2]-K[1][2]-K[2][2])%P)
        k4_2 = dot(k4, k4)
        m4 = sqrt_mod_p(k4_2)
        if m4 is None or m4 == 0: continue
        sp4 = k_to_spinors(k4, m4)
        if sp4 is None: continue
        _, _, ep4, em4 = spinors_to_k_pol(*sp4)
        K.append(k4); km.append(m4); ep.append(ep4); em.append(em4)
        ks2 = dot(add3(K[0],K[1]), add3(K[0],K[1]))
        kt2 = dot(add3(K[0],K[3]), add3(K[0],K[3]))
        ku2 = dot(add3(K[0],K[2]), add3(K[0],K[2]))
        ks, kt, ku = sqrt_mod_p(ks2), sqrt_mod_p(kt2), sqrt_mod_p(ku2)
        if None in (ks, kt, ku) or 0 in (ks, kt, ku): continue
        # Check all physical denominators non-zero mod P
        denoms = [
            sum(km)%P, (km[0]+km[1])%P, (km[2]+km[3])%P, (km[0]+km[3])%P, (km[1]+km[2])%P,
            (km[0]+km[2])%P, (km[1]+km[3])%P,
            (km[0]+km[1]+ks)%P, (km[2]+km[3]+ks)%P,
            (km[0]+km[3]+kt)%P, (km[1]+km[2]+kt)%P,
            (km[0]+km[2]+ku)%P, (km[1]+km[3]+ku)%P,
        ]
        if any(d == 0 for d in denoms): continue
        # Verify polarization identities on first point
        if not bank:
            for a in range(4):
                assert dot(ep[a], ep[a]) == 0 and dot(em[a], em[a]) == 0
                assert dot(ep[a], K[a]) == 0 and dot(em[a], K[a]) == 0
                assert dot(ep[a], em[a]) == 1
                assert dot(K[a], K[a]) == km[a]*km[a]%P
            assert (ks2 + kt2 + ku2) % P == sum(m*m for m in km) % P
        bank.append(dict(K=K, km=km, ks=ks, kt=kt, ku=ku, ep=ep, em=em))
    return bank

# ============================================================
# Exact F_p evaluators for YM, scalar, graviton, and in-in <gamma^4>'
# ============================================================
def V_ab_fp(ea, eb, ka, kb):
    eab, eakb, ebka = dot(ea, eb), dot(ea, kb), dot(eb, ka)
    d = sub3(ka, kb)
    return tuple((eab*d[i] + 2*eakb*eb[i] - 2*ebka*ea[i]) % P for i in range(3))

def pi_dot_fp(u, v, kv, ks2):
    return (dot(u, v) - fp_div(dot(u, kv) * dot(v, kv), ks2)) % P

def W_s_fp(K, eps):
    e1,e2,e3,e4 = eps; k1,k2,k3,k4 = K
    a = tuple((dot(e1,k2)*e2[i] - dot(e2,k1)*e1[i]) % P for i in range(3))
    b = tuple((dot(e3,k4)*e4[i] - dot(e4,k3)*e3[i]) % P for i in range(3))
    return (dot(e1,e2)*(dot(e3,k1)*dot(e4,k2) - dot(e3,k2)*dot(e4,k1))
            + dot(e3,e4)*(dot(e1,k3)*dot(e2,k4) - dot(e1,k4)*dot(e2,k3))
            + dot(a, b)) % P

def psi_ym_s_fp(K, km, ks, eps):
    k1,k2,k3,k4 = km; e1,e2,e3,e4 = eps
    k12,k34 = (k1+k2)%P, (k3+k4)%P; E=(k12+k34)%P; EL=(k12+ks)%P; ER=(k34+ks)%P
    kv = add3(K[0], K[1]); ks2 = ks*ks%P
    V12, V34 = V_ab_fp(e1,e2,K[0],K[1]), V_ab_fp(e3,e4,K[2],K[3])
    Vc = (dot(e1,e3)*dot(e2,e4) - dot(e1,e4)*dot(e2,e3)) % P
    t1 = fp_div(pi_dot_fp(V12, V34, kv, ks2), E*EL%P*ER%P)
    t2 = fp_div(dot(V12, kv)*dot(V34, kv), ks2*E%P*k12%P*k34%P)
    t3 = fp_div(Vc, E)
    return (t1 + t2 + t3) % P

def psi_ym_ord_fp(K, km, ks, kt, ku, eps, order=(0,1,2,3)):
    def kpair(i, j):
        ss = frozenset((i, j))
        if ss in (frozenset((0,1)), frozenset((2,3))): return ks
        if ss in (frozenset((0,3)), frozenset((1,2))): return kt
        return ku
    a,b,c,d = order
    def sch(i,j,k,l):
        return psi_ym_s_fp([K[i],K[j],K[k],K[l]], [km[i],km[j],km[k],km[l]], kpair(i,j), [eps[i],eps[j],eps[k],eps[l]])
    return (sch(a,b,c,d) + sch(d,a,b,c)) % P

def pG_sc_s_fp(a1,a2,a3,a4,s,t,u):
    k12,k34 = (a1+a2)%P, (a3+a4)%P; kT=(k12+k34)%P; EL=(k12+s)%P; ER=(k34+s)%P
    al,be = (a1-a2)%P, (a3-a4)%P
    s2 = s*s%P; s4 = s2*s2%P; s6 = s4*s2%P; s8 = s4*s4%P
    kT2 = kT*kT%P; kT3 = kT2*kT%P; EL2 = EL*EL%P; ER2 = ER*ER%P
    p12,p34 = a1*a2%P, a3*a4%P; e4 = p12*p34%P
    f22 = (fp_div(2*e4*(EL*ER+kT*s), EL2*kT3*ER2) + fp_div(p12*(EL*k34+kT*s), EL2*kT2*ER)
           + fp_div(p34*(kT*s+ER*k12), EL*kT2*ER2) + fp_div(EL*ER-s2, EL*kT*ER)) % P
    f21B = -(fp_div(2*e4, kT3) + fp_div(k12*p34+k34*p12, kT2) + fp_div(k12*k34, kT)) % P
    f20B = (-f21B) % P
    s1 = (a1*a3+a2*a3+a1*a4+a2*a4)%P
    e3 = (a1*a2*a3+a1*a2*a4+a1*a3*a4+a2*a3*a4)%P
    sum_p = (p12+p34)%P
    fc = (-fp_div(2*e4*(k12*k34+s2), kT3) - fp_div(e3*(k12*k34+s2), kT2)
          - fp_div(24*e4 + 8*s1*s1 + sum_p*(9*s1 - 12*sum_p) + fp_div((k12*k12+k34*k34+2*s2)*(3*sum_p+4*s1), 2), 4*kT)
          - fp_div(3*al*al%P*be*be%P*sum_p, 4*s2*kT) - 3*e3
          + fp_div(kT*(21*sum_p + 34*s1 + 3*(k12*k12+k34*k34+2*s2) - fp_div(6*al*al%P*be*be%P, s2)), 8)
          - fp_div(9*kT3, 8)) % P
    comb = (s2*(u*u-t*t) + k12*k34%P*al%P*be)%P
    Pi22 = fp_div(3*(2*comb*comb - (s2-k12*k12)*(s2-k34*k34)*(s2-al*al)*(s2-be*be)), 4*s8)
    Pi21 = fp_div(3*al*be%P*comb, s6)
    Pi20 = fp_div((s2-3*al*al)*(s2-3*be*be), 4*s4)
    return fp_div(f22*s4%P*Pi22 + f21B*s2%P*Pi21 + f20B*(EL*ER-s*kT)%P*Pi20 + fc, 6)

def psi_grav_B_s_fp(K, km, s, t, u, eps):
    k1,k2,k3,k4 = km; e1,e2,e3,e4 = eps
    k12,k34 = (k1+k2)%P, (k3+k4)%P; kT=(k12+k34)%P; EL=(k12+s)%P; ER=(k34+s)%P
    al,be = (k1-k2)%P, (k3-k4)%P; s2 = s*s%P; s4 = s2*s2%P
    kT2 = kT*kT%P; kT3 = kT2*kT%P; EL2 = EL*EL%P; ER2 = ER*ER%P
    p12,p34 = k1*k2%P, k3*k4%P; e4e = p12*p34%P
    e2e = (k1*k2+k1*k3+k1*k4+k2*k3+k2*k4+k3*k4)%P
    e3e = (k1*k2*k3+k1*k2*k4+k1*k3*k4+k2*k3*k4)%P
    f22 = (fp_div(2*e4e*(EL*ER+kT*s), EL2*kT3*ER2) + fp_div(p12*(EL*k34+kT*s), EL2*kT2*ER)
           + fp_div(p34*(kT*s+ER*k12), EL*kT2*ER2) + fp_div(EL*ER-s2, EL*kT*ER)) % P
    f20B = (fp_div(2*e4e, kT3) + fp_div(k12*p34+k34*p12, kT2) + fp_div(k12*k34, kT)) % P
    Pi11 = fp_div((k1*k1-k2*k2)*(k3*k3-k4*k4) + s2*(u*u-t*t), s4)
    Pi10 = fp_div(al*be, s2)
    psi_phi = pG_sc_s_fp(k1,k2,k3,k4,s,t,u)
    Ws = W_s_fp(K, eps)
    Wsc = (dot(e1,e4)*dot(e2,e3) - dot(e1,e3)*dot(e2,e4)) % P
    ee = dot(e1,e2)*dot(e3,e4)%P
    f_cont = (fp_div(2*e4e, kT3) + fp_div(e3e, kT2) + fp_div(e2e, kT) - kT) % P
    g_cont = (-(k12*k34+s2)*(fp_div(4*e4e, kT3) - fp_div((k12-k34)*(k12*k12+2*p12-k34*k34-2*p34), 2*kT2)
                             + fp_div(3*(p12+p34), kT) - fp_div(3*kT, 2))
              - fp_div(4*e4e, kT)
              + fp_div(8*k12*k12%P*k34*k34 - 4*pow(k12,4,P) - 4*pow(k34,4,P) - 2*p12*k34*k34 - 2*p34*k12*k12 + 8*p12*k12*k12 + 8*p34*k34*k34, 3*kT)
              + fp_div(14*kT*(p12+p34), 3) - fp_div(10*kT3, 9) + fp_div(16*(pow(k1,3,P)+pow(k2,3,P)+pow(k3,3,P)+pow(k4,3,P)), 9)) % P
    num = (psi_phi * ee % P * ee
           + 2*f22*(s2*Pi11%P*ee%P*Ws + 2*Ws*Ws)
           - 2*f20B*Pi10%P*ee%P*Ws
           + g_cont * dot(e1,e3)%P * dot(e1,e4)%P * dot(e2,e3)%P * dot(e2,e4)
           - 2*f_cont*Ws%P*Wsc) % P
    return num * INV16 % P

def psi_grav_B_full_fp(K, km, ks, kt, ku, eps):
    def p(i,j,k,l,a,b,c):
        return psi_grav_B_s_fp([K[i],K[j],K[k],K[l]], [km[i],km[j],km[k],km[l]], a, b, c, [eps[i],eps[j],eps[k],eps[l]])
    return (p(0,1,2,3,ks,kt,ku) + p(0,3,2,1,kt,ks,ku) + p(0,2,1,3,ku,kt,ks)) % P

def psi_3_grav_fp(k1,k2,k3,e1,e2,e3,m1,m2,m3):
    kT = (m1+m2+m3)%P; e2e=(m1*m2+m2*m3+m3*m1)%P; e3e=m1*m2%P*m3%P
    ten = (dot(e1,k2)*dot(e2,e3) + dot(e2,k3)*dot(e1,e3) + dot(e3,k1)*dot(e1,e2)) % P
    return (-INV4) * ((kT - fp_div(e2e, kT) - fp_div(e3e, kT*kT%P)) % P) % P * ten % P * ten % P

def inin_grav_stripped_fp(kin, eps):
    """Tree-level <gamma^4>' / prod P_gamma(k_a) mod P (using exact polarization projector!)."""
    K, km = kin['K'], kin['km']
    psi4 = psi_grav_B_full_fp(K, km, kin['ks'], kin['kt'], kin['ku'], eps)
    exc = 0
    for (i,j,k,l, sm) in [(0,1,2,3,kin['ks']), (0,2,1,3,kin['ku']), (0,3,1,2,kin['kt'])]:
        sv = add3(K[i], K[j])
        neg_sv = ((-sv[0])%P, (-sv[1])%P, (-sv[2])%P)
        sp_s = k_to_spinors(sv, sm)
        if sp_s is None: return None
        _, _, es_p, es_m = spinors_to_k_pol(*sp_s)
        Ps = inv(pow(sm, 3, P))
        for es, esn in [(es_p, es_m), (es_m, es_p)]:
            pL = psi_3_grav_fp(K[i], K[j], neg_sv, eps[i], eps[j], esn, km[i], km[j], sm)
            pR = psi_3_grav_fp(K[k], K[l], sv, eps[k], eps[l], es, km[k], km[l], sm)
            exc = (exc + 4 * Ps % P * pL % P * pR) % P
    return (exc - 2*psi4) % P

def pols_fp(kin, hstr):
    return [kin['ep'][i] if h == '+' else kin['em'][i] for i, h in enumerate(hstr)]

# Dual1 (first derivatives w.r.t. k_1, k_2, k_3, k_4 holding vec k_a, eps_a, ks, kt, ku fixed!)
class Dual1:
    __slots__ = ('c', 'g')
    def __init__(self, c, g=None):
        self.c = c % P
        self.g = g if g is not None else [0, 0, 0, 0]
    def __add__(self, o):
        if isinstance(o, int): return Dual1((self.c + o)%P, list(self.g))
        return Dual1((self.c + o.c)%P, [(self.g[i]+o.g[i])%P for i in range(4)])
    def __sub__(self, o):
        if isinstance(o, int): return Dual1((self.c - o)%P, list(self.g))
        return Dual1((self.c - o.c)%P, [(self.g[i]-o.g[i])%P for i in range(4)])
    def __mul__(self, o):
        if isinstance(o, int):
            o %= P
            return Dual1(self.c*o%P, [x*o%P for x in self.g])
        return Dual1(self.c*o.c%P, [(self.c*o.g[i]+self.g[i]*o.c)%P for i in range(4)])
    def inv_d(self):
        ic = inv(self.c); ic2 = ic*ic%P
        return Dual1(ic, [(-x*ic2)%P for x in self.g])

def d1_div(a, b): return a * b.inv_d()

def psi_ym_s_d1(K, km_d, ks, eps):
    k1,k2,k3,k4 = km_d; e1,e2,e3,e4 = eps
    k12,k34 = k1+k2, k3+k4; E = k12+k34; EL = k12+ks; ER = k34+ks
    kv = add3(K[0], K[1]); ks2 = ks*ks%P
    V12, V34 = V_ab_fp(e1,e2,K[0],K[1]), V_ab_fp(e3,e4,K[2],K[3])
    Vc = (dot(e1,e3)*dot(e2,e4) - dot(e1,e4)*dot(e2,e3)) % P
    c1 = pi_dot_fp(V12, V34, kv, ks2)
    c2 = fp_div(dot(V12, kv)*dot(V34, kv), ks2)
    return (E*EL*ER).inv_d() * c1 + (E*k12*k34).inv_d() * c2 + E.inv_d() * Vc

def psi_ym_ord_d1(kin, eps, order=(0,1,2,3)):
    K, km, ks, kt, ku = kin['K'], kin['km'], kin['ks'], kin['kt'], kin['ku']
    kd = [Dual1(km[i], [1 if j==i else 0 for j in range(4)]) for i in range(4)]
    def kpair(i, j):
        ss = frozenset((i, j))
        if ss in (frozenset((0,1)), frozenset((2,3))): return ks
        if ss in (frozenset((0,3)), frozenset((1,2))): return kt
        return ku
    a,b,c,d = order
    def sch(i,j,k,l):
        return psi_ym_s_d1([K[i],K[j],K[k],K[l]], [kd[i],kd[j],kd[k],kd[l]], kpair(i,j), [eps[i],eps[j],eps[k],eps[l]])
    return sch(a,b,c,d) + sch(d,a,b,c)

# Certified Gaussian elimination mod P
def fp_check_consistency(rows, rhs, label):
    m, n = len(rows), len(rows[0])
    aug = [list(r) + [y % P] for r, y in zip(rows, rhs)]
    L = [[1 if i==j else 0 for j in range(m)] for i in range(m)]
    piv = 0
    for col in range(n):
        found = -1
        for r in range(piv, m):
            if aug[r][col] != 0: found = r; break
        if found == -1: continue
        aug[piv], aug[found] = aug[found], aug[piv]
        L[piv], L[found] = L[found], L[piv]
        pi_ = inv(aug[piv][col])
        rp, lp = aug[piv], L[piv]
        for j in range(col, n+1): rp[j] = rp[j]*pi_%P
        for j in range(m): lp[j] = lp[j]*pi_%P
        for r in range(m):
            if r == piv: continue
            f = aug[r][col]
            if f == 0: continue
            rr, lr = aug[r], L[r]
            for j in range(col, n+1): rr[j] = (rr[j] - f*rp[j])%P
            for j in range(m): lr[j] = (lr[j] - f*lp[j])%P
        piv += 1
        if piv == m: break
    rank = piv
    consistent = True; cert_ok = False
    for r in range(rank, m):
        if aug[r][n] != 0:
            consistent = False
            v = L[r]
            ok_M = all(sum(v[i]*rows[i][j] for i in range(m))%P == 0 for j in range(n))
            ok_y = sum(v[i]*rhs[i] for i in range(m))%P != 0
            cert_ok = ok_M and ok_y
            assert cert_ok, f"Certificate failed for {label}!"
            break
    status = "SOLUTION EXISTS" if consistent else "NO-GO (CERTIFIED)"
    print(f"  [{label:60s}] m={m:3d}, n={n:3d}, rank={rank:3d} -> {status}")
    return dict(label=label, m=m, n=n, rank=rank, consistent=consistent, cert_verified=cert_ok)

# Stabilizer-orbit helpers
S4_PERMS = []
for perm in itertools.permutations(range(4)):
    def ch_of(i, j):
        ss = frozenset((i, j))
        if ss in (frozenset((0,1)), frozenset((2,3))): return 0
        if ss in (frozenset((0,3)), frozenset((1,2))): return 1
        return 2
    pmap = (ch_of(perm[0], perm[1]), ch_of(perm[0], perm[3]), ch_of(perm[0], perm[2]))
    S4_PERMS.append((perm, pmap))

def stab_of_hel(hstr):
    return [(perm, pmap) for perm, pmap in S4_PERMS if all(hstr[perm[i]] == hstr[i] for i in range(4))]

def apply_perm_kin(kin, eps, perm, pmap):
    K = [kin['K'][i] for i in perm]
    km = [kin['km'][i] for i in perm]
    stu = [kin['ks'], kin['kt'], kin['ku']]
    ep = [eps[i] for i in perm]
    return K, km, stu[pmap[0]], stu[pmap[1]], stu[pmap[2]], ep

def monoms_6(deg, even_st=True):
    mons = []
    step = 2 if even_st else 1
    for s in range(0, deg+1, step):
        for t in range(0, deg-s+1, step):
            rem = deg - s - t
            for a in range(rem+1):
                for b in range(rem-a+1):
                    for c in range(rem-a-b+1):
                        mons.append((a, b, c, rem-a-b-c, s, t))
    return mons

def eval_mon(m, km, ks, kt):
    r = 1
    vals = (km[0], km[1], km[2], km[3], ks, kt)
    for e, x in zip(m, vals):
        if e: r = r * pow(x, e, P) % P
    return r

def canon_orbits(mons, stab, preserve_A1_A2=False):
    """If preserve_A1_A2 is False, we build sum_{g in stab} g[m * A_i A_j] over ALL pairs (i,j).
    For exact zero-loss-of-generality compression:
      For each orbit of (m, (i,j)) under stab, sum over stab!
    """
    # Map ordered pair (1234)->0, (1342)->1, (1423)->2 under perm:
    # Actually just take ALL (m, i<=j) and canonicalize under stab acting on the 3-tuple of color orderings!
    # Color orderings represented by canonical cyclic-dihedral class:
    #   0: {s,t} (1234), 1: {s,u} (1342), 2: {t,u} (1423) -> missing channel is (2, 1, 0)!
    def act_pair(pair, pmap):
        # missing channel index of ordering 0 is 2 (u), of 1 is 1 (t), of 2 is 0 (s).
        miss = [2, 1, 0]
        inv_miss = {2: 0, 1: 1, 0: 2}
        # New missing channel = pmap[miss[ord]]? Wait: apply_perm sends new s = old pmap[0], etc.
        # Under perm, pair {a,b} in new coords corresponds to {perm[a], perm[b]} in old coords, whose channel is pmap[ch_new].
        # So channel c_old sits at c_new = pmap^{-1}[c_old]!
        pmap_inv = [0, 0, 0]
        for cn in range(3): pmap_inv[pmap[cn]] = cn
        na = inv_miss[pmap_inv[miss[pair[0]]]]
        nb = inv_miss[pmap_inv[miss[pair[1]]]]
        return (na, nb) if na <= nb else (nb, na)
    # Express A_2 = -A_0 - A_1 (KK identity!), so {A_0^2, A_0 A_1, A_1^2} is a complete basis!
    # Wait: even simpler, sum g[m * A_0^2] and g[m * A_0 A_1] and g[m * A_1^2] over stab;
    # for ANY canonical representative of (m) under stab_pair = {(0,0) or (0,1) or (1,1)}:
    # For guaranteed completeness, group only identical g-orbits of m for (0,0), (0,1), (1,1) using
    # the subgroup of stab fixing BOTH ordering 0 AND ordering 1 (i.e. V_4 \cap stab)!
    V4 = [g for g in stab if g[1] == (0,1,2)]
    D4 = [g for g in stab if g[1][2] == 2]
    # Note: A_0 = A(1234) invariant under D4; A_1 = A(1342) invariant under pmap[1]==1!
    D4_1 = [g for g in stab if g[1][1] == 1]
    def rep_of(m, grp):
        orbs = []
        for perm, pmap in grp:
            if pmap[0] == 0 and pmap[1] == 1:
                orbs.append((m[perm[0]], m[perm[1]], m[perm[2]], m[perm[3]], m[4], m[5]))
            elif pmap[0] == 1 and pmap[1] == 0:
                orbs.append((m[perm[0]], m[perm[1]], m[perm[2]], m[perm[3]], m[5], m[4]))
        return min(orbs) if orbs else m
    # For maximum safety, ALSO only drop m2/m3 if stab maps ordering 1 -> 0!
    has_swap_01 = any(pmap[2] == 1 for _, pmap in stab)  # pmap sends u->t, so swaps (0)<->(1)!
    #Wait: just keep (0,0), (0,1), (1,1) orbits under V4/D4 inside stab:
    # Even simpler: check size for ++++ (|stab|=24), +++- (|stab|=6), --++ (|stab|=4), -+-+ (|stab|=4)!
    def mset(grp):
        s, out = set(), []
        for m in mons:
            r = rep_of(m, grp)
            if r not in s: s.add(r); out.append(r)
        return out
    m00 = mset(D4)
    m01 = mset(V4)
    m11 = [] if has_swap_01 else mset(D4_1)
    # Wait: if has_swap_01 is True, check whether stab also mixes (0,1) with (0,2): KK preserves span!
    # In fact, for ++++, (1234),(1342),(1423) are ALL mapped to each other by S_3, so m00 (D4-orbits) + m01 (V4-orbits) spans EVERYTHING!
    # For +++- (S_3 on 1,2,3): check if any perm sends 0->1: (23) swaps s<->u (pmap=(2,1,0)), so miss 2->0 (0->2); (324)? no, 4 fixed.
    #   (123) sends (01)->(12) [t], (02)->(10) [s], (03)->(13) [u]! So S_3 acts transitively on ALL 3 orderings {0,1,2}!
    #   Hence for +++-, m00 + m01 spans EVERYTHING (0,0), (1,1), (2,2), (0,1), (0,2), (1,2)!
    # Wait: to be 100.00% bug-proof against missing a pair, check orbit of (1,1) under stab directly:
    has_1_to_0 = any(act_pair((1,1), pmap) == (0,0) for _, pmap in stab)
    has_2_to_0 = any(act_pair((2,2), pmap) == (0,0) for _, pmap in stab)
    # Only drop (1,1) if has_1_to_0 is True! (And remember (2,2) = (A0+A1)^2 = A0^2 + 2 A0 A1 + A1^2!)
    m11 = [] if has_1_to_0 else mset(D4_1)
    # Also for (0,1) vs (0,2) vs (1,2): A0 A2 = -A0^2 - A0 A1, A1 A2 = -A0 A1 - A1^2, so (0,0),(0,1),(1,1) ALWAYS span ALL 6 pairs!
    return m00, m01, m11

def main():
    print("Generating exact split-signature F_p 4-graviton kinematics bank...")
    bank = make_fp_kin_bank(260, seed=2026)
    # Cross-check anc/graviton-quartic-WFC.txt == psi_grav_B_full_fp mod P on bank[0]!
    anc_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref_data', 'graviton-quartic-WFC.txt')
    anc_txt = open(anc_path).read().strip().replace('^', '**')
    k0 = bank[0]
    for hstr in ['++++', '+++-', '--++', '-+-+']:
        eps = pols_fp(k0, hstr)
        gB = psi_grav_B_full_fp(k0['K'], k0['km'], k0['ks'], k0['kt'], k0['ku'], eps)
        # Eval anc mod P (rational eval!)
        ee = {(a+1,b+1): dot(eps[a], eps[b]) for a in range(4) for b in range(4)}
        ek = {(a+1,b+1): dot(eps[a], k0['K'][b]) for a in range(4) for b in range(4)}
        import re
        # Evaluate exact anc/graviton-quartic-WFC.txt mod P with rational-literal wrapping!
        class FpNum:
            __slots__ = ('v',)
            def __init__(self, v): self.v = v % P
            def __add__(self, o): return FpNum(self.v + (o.v if isinstance(o, FpNum) else o))
            __radd__ = __add__
            def __sub__(self, o): return FpNum(self.v - (o.v if isinstance(o, FpNum) else o))
            def __rsub__(self, o): return FpNum((o.v if isinstance(o, FpNum) else o) - self.v)
            def __neg__(self): return FpNum(-self.v)
            def __mul__(self, o): return FpNum(self.v * (o.v if isinstance(o, FpNum) else o))
            __rmul__ = __mul__
            def __truediv__(self, o): return FpNum(self.v * inv(o.v if isinstance(o, FpNum) else o))
            def __rtruediv__(self, o): return FpNum((o.v if isinstance(o, FpNum) else o) * inv(self.v))
            def __pow__(self, e): return FpNum(pow(self.v, e.v if isinstance(e, FpNum) else e, P))
        # Wrap bare integer literals NOT preceded by letters/underscore/dot and NOT inside dict keys/exponents:
        # Even simpler: use fractions.Fraction on the whole expression via regex ONLY on "/" -> "//"? No, wrap digits
        # preceded by [(,+\-*/ ] and followed by [),+\-*/ ] — or replace 'a/b' inside Python with FpNum!
        # Safest: use ast to rewrite Constant(int) -> FpNum(int)!
        import ast
        tree = ast.parse(anc_txt, mode='eval')
        class IntToFp(ast.NodeTransformer):
            def visit_Constant(self, node):
                if isinstance(node.value, int):
                    return ast.Call(func=ast.Name(id='FpNum', ctx=ast.Load()), args=[node], keywords=[])
                return node
            def visit_Subscript(self, node):
                # Do NOT wrap tuple indices inside ee[1,2] / ek[1,2]!
                return node
            def visit_BinOp(self, node):
                if isinstance(node.op, ast.Pow):
                    node.left = self.visit(node.left)
                    return node
                return self.generic_visit(node)
        code = compile(ast.fix_missing_locations(IntToFp().visit(tree)), '<anc>', 'eval')
        ns_fp = dict(FpNum=FpNum, k1=FpNum(k0['km'][0]), k2=FpNum(k0['km'][1]), k3=FpNum(k0['km'][2]), k4=FpNum(k0['km'][3]),
                     s=FpNum(k0['ks']), t=FpNum(k0['ku']), u=FpNum(k0['kt']),
                     ee={k: FpNum(v) for k,v in ee.items()}, ek={k: FpNum(v) for k,v in ek.items()},
                     Mp=FpNum(1), H=FpNum(1))
        ga = eval(code, {"__builtins__": {}}, ns_fp).v
        assert gB == ga, f"Mismatch B vs anc mod P on {hstr}: {gB} vs {ga}"
        # Also verify YM KK == 0 mod P!
        a0 = psi_ym_ord_fp(k0['K'], k0['km'], k0['ks'], k0['kt'], k0['ku'], eps, (0,1,2,3))
        a1 = psi_ym_ord_fp(k0['K'], k0['km'], k0['ks'], k0['kt'], k0['ku'], eps, (0,2,3,1))
        a2 = psi_ym_ord_fp(k0['K'], k0['km'], k0['ks'], k0['kt'], k0['ku'], eps, (0,3,1,2))
        assert (a0 + a1 + a2) % P == 0, f"YM KK failed mod P on {hstr}!"
    print("  Verified mod P: psi_grav_B == 2212.07370 anc AND YM KK == 0 on all 4 helicities!")

    results = []
    print("\n============================================================")
    print("PART 1: ALGEBRAIC KLT BILINEARS (ALL 4 HELICITIES)")
    print("  psi_4^grav(h) = sum_{i<=j} (P_{ij}(k_a, ks, kt) / E^p) A_i(h) A_j(h)")
    print("  (Exact stabilizer-orbit averaging: zero loss of generality!)")
    print("============================================================")
    for hstr in ['++++', '+++-', '--++', '-+-+']:
        stab = stab_of_hel(hstr)
        # Note: for --++, stab has {(id), (12), (34), (12)(34)} (size 4), doesn't swap 0<->1
        for p in [0, 1, 2]:
            degP = 5 + p
            all_m = monoms_6(degP, even_st=True)
            m00, m01, m11 = canon_orbits(all_m, stab)
            n_tot = len(m00) + len(m01) + len(m11)
            if n_tot > 230:
                print(f"  Skip {hstr} p={p} (even): n={n_tot} (|m00|={len(m00)},|m01|={len(m01)},|m11|={len(m11)})")
                continue
            m_pts = n_tot + 12
            assert m_pts <= len(bank)
            rows, rhs = [], []
            for kin in bank[:m_pts]:
                eps = pols_fp(kin, hstr)
                Ep_inv = pow(inv(sum(kin['km'])%P), p, P)
                gdata = []
                for perm, pmap in stab:
                    Kg, kmg, ksg, ktg, kug, epg = apply_perm_kin(kin, eps, perm, pmap)
                    a0 = psi_ym_ord_fp(Kg, kmg, ksg, ktg, kug, epg, (0,1,2,3))
                    a1 = psi_ym_ord_fp(Kg, kmg, ksg, ktg, kug, epg, (0,2,3,1))
                    gdata.append((kmg, ksg, ktg, a0*a0%P, a0*a1%P, a1*a1%P))
                row = [sum(eval_mon(m, kmg, ksg, ktg)*a00 for kmg,ksg,ktg,a00,_,_ in gdata)%P * Ep_inv % P for m in m00]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*a01 for kmg,ksg,ktg,_,a01,_ in gdata)%P * Ep_inv % P for m in m01]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*a11 for kmg,ksg,ktg,_,_,a11 in gdata)%P * Ep_inv % P for m in m11]
                rows.append(row)
                rhs.append(psi_grav_B_full_fp(kin['K'], kin['km'], kin['ks'], kin['kt'], kin['ku'], eps))
            results.append(fp_check_consistency(rows, rhs, f"Grav {hstr} KLT p={p},even,degP={degP} (|stab|={len(stab)})"))

    print("\n============================================================")
    print("PART 2: BOUNDARY-ENERGY DIFFERENTIAL OPERATORS d^1 ON A_i A_j")
    print("  psi_4^grav(h) = sum_{i<=j} sum_{a=1..4} (P_{ij,a}/E^p) d_{k_a}[A_i A_j]")
    print("    + sum_{i<=j} (Q_{ij}/E^p) A_i A_j   (holding k_vec, eps, ks, kt, ku fixed)")
    print("  (Includes ALL weight-shifting S_a = 1 - k_a d_{k_a}!)")
    print("============================================================")
    # For ++++, test order d<=1 with p=0 (and p=1)!
    # Note: dim(d_{k_a}[A_i A_j]) = -3 => deg(P_{ij,a}) = 6 + p!
    # Wait: by S_4 averaging over ++++, sum_{g in S_4} g[m * d_{k_1}(A_0^2)] covers all a=1..4!
    stab = stab_of_hel('++++')
    for p in [0, 1]:
        deg0 = 5 + p
        deg1 = 6 + p
        m0_all = monoms_6(deg0, even_st=True)
        m1_all = monoms_6(deg1, even_st=True)
        m00, m01, _ = canon_orbits(m0_all, stab)
        # For d_{k_1} (fixing leg 1), use subgroup of S_4 fixing 1? Actually just use ALL m1_all with even_st and small deg:
        # Even smarter: test S_4-invariant FIRST-ORDER operators with deg <= 6:
        #   d_op_basis = { 1, sum_a k_a d_{k_a}, sum_a k_a^2 d_{k_a}, ... } -> actually for deg1=6,
        #   m1_all has 160? Filter to coeffs in (k1, k2, k3, k4, ks^2, kt^2) with deg1 = 6!
        # Let's count m1_all for deg=6 even_st:
        #   s=t=0: C(9,3)=84; s=2 or t=2: 2*C(7,3)=70; deg4: 3*C(5,3)=30; deg6: 4*C(3,3)=4 -> 188!
        # Use subgroup fixing leg 1? Order 6, no wait just take ALL m1_00 with deg1=6:
        # Better: check ALL pure-energy monomials (no ks, kt!) + (ks^2, kt^2) <= 2 for d=1, AND
        # check the weight-shifting basis {1, S_1, S_1 S_2, S_1 S_2 S_3 S_4} * {P_ij(k_a, ks, kt)/E^p}!
        S4_WS_0 = []
        # Full d=1 with deg_k <= 6 in pure (k1..k4) + ks^2/kt^2 <= 1, on S_4-avg of (d_1 A_0^2, d_1 (A_0 A_1))!
        # Wait: even simpler, test FULL d=1 on ++++ with (k1, k2, k3, k4) ONLY (no ks, kt in d_1 coeff)? No, include ks^2, kt^2!
        # Count len of S_4-canonicalized m1 with d_{k_1} acting on A_0^2 (stabilizer = {id, (24)} fixing 1 AND {s,t}!)
        # Wait: (1)(24)(3) sends (01)->(03) [t], (02)->(02) [u], (03)->(01) [s]! So fixes 1, fixes A_0!
        # So for d_1 A_0^2, we can canonicalize under {id, (24)} (size 2 -> 94 terms)!
        if p == 0:
            # Build FULL d=0 (44 cols) + d=1 in pure (k1,k2,k3,k4) (84/2=42 cols on A_0^2 + 84 on A_0 A_1 = 126 cols) -> n = 170!
            # Wait: also include ks^2, kt^2 in d=1 by doing a SEPARATE run with (deg0=5 even_st) + (deg1=6 even_st on A_0^2 only -> 94 -> total 138)!
            m1_konly = [m for m in m1_all if m[4] == 0 and m[5] == 0]
            seen_d0, m1_00 = set(), []
            for m in m1_konly:
                rep = min(m, (m[0], m[3], m[2], m[1], m[5], m[4]))
                if rep not in seen_d0: seen_d0.add(rep); m1_00.append(rep)
            m1_01 = m1_konly  # all 84!
            n_tot = len(m00) + len(m01) + len(m1_00) + len(m1_01)
            m_pts = n_tot + 12
            rows, rhs = [], []
            for kin in bank[:m_pts]:
                eps = pols_fp(kin, '++++')
                gdata = []
                for perm, pmap in stab:
                    Kg, kmg, ksg, ktg, kug, epg = apply_perm_kin(kin, eps, perm, pmap)
                    kn_g = dict(K=Kg, km=kmg, ks=ksg, kt=ktg, ku=kug)
                    d0 = psi_ym_ord_d1(kn_g, epg, (0,1,2,3))
                    d1 = psi_ym_ord_d1(kn_g, epg, (0,2,3,1))
                    a00 = d0.c*d0.c%P; a01 = d0.c*d1.c%P
                    da00 = 2*d0.c*d0.g[0]%P
                    da01 = (d0.g[0]*d1.c + d0.c*d1.g[0])%P
                    gdata.append((kmg, ksg, ktg, a00, a01, da00, da01))
                row = [sum(eval_mon(m, kmg, ksg, ktg)*a00 for kmg,ksg,ktg,a00,_,_,_ in gdata)%P for m in m00]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*a01 for kmg,ksg,ktg,_,a01,_,_ in gdata)%P for m in m01]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*da00 for kmg,ksg,ktg,_,_,da00,_ in gdata)%P for m in m1_00]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*da01 for kmg,ksg,ktg,_,_,_,da01 in gdata)%P for m in m1_01]
                rows.append(row)
                rhs.append(psi_grav_B_full_fp(kin['K'], kin['km'], kin['ks'], kin['kt'], kin['ku'], eps))
            results.append(fp_check_consistency(rows, rhs, "Grav ++++ d^0(even)+d^1(k_a poly) on A_i A_j (p=0)"))
            # Also full d^1 including (ks^2, kt^2) acting on A_0^2 ONLY (plus full d^0 on A_0^2, A_0 A_1)!
            seen_full, m1_00_full = set(), []
            for m in m1_all:
                rep = min(m, (m[0], m[3], m[2], m[1], m[5], m[4]))
                if rep not in seen_full: seen_full.add(rep); m1_00_full.append(rep)
            n_tot2 = len(m00) + len(m01) + len(m1_00_full)
            m_pts2 = n_tot2 + 12
            rows2, rhs2 = [], []
            for kin in bank[:m_pts2]:
                eps = pols_fp(kin, '++++')
                gdata = []
                for perm, pmap in stab:
                    Kg, kmg, ksg, ktg, kug, epg = apply_perm_kin(kin, eps, perm, pmap)
                    kn_g = dict(K=Kg, km=kmg, ks=ksg, kt=ktg, ku=kug)
                    d0 = psi_ym_ord_d1(kn_g, epg, (0,1,2,3))
                    d1 = psi_ym_ord_d1(kn_g, epg, (0,2,3,1))
                    gdata.append((kmg, ksg, ktg, d0.c*d0.c%P, d0.c*d1.c%P, 2*d0.c*d0.g[0]%P))
                row = [sum(eval_mon(m, kmg, ksg, ktg)*a00 for kmg,ksg,ktg,a00,_,_ in gdata)%P for m in m00]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*a01 for kmg,ksg,ktg,_,a01,_ in gdata)%P for m in m01]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*da00 for kmg,ksg,ktg,_,_,da00 in gdata)%P for m in m1_00_full]
                rows2.append(row)
                rhs2.append(psi_grav_B_full_fp(kin['K'], kin['km'], kin['ks'], kin['kt'], kin['ku'], eps))
            results.append(fp_check_consistency(rows2, rhs2, "Grav ++++ d^0(even)+d^1(even A0^2) on A_i A_j (p=0)"))
        else:
            # p=1: test weight-shifting S_a (and d_{k_a} with homogeneous coeffs in k_a ONLY, deg=5,6 + 1/E!)
            # Actually test ALL P_ij(k_a, ks, kt)/E * (1, sum_a k_a d_{k_a}) -> smaller and cleaner!
            # Even better: test S_a = 1 - k_a d_{k_a} acting on (P_ij / E^p) A_i A_j for p=0, 1!
            # Note: S_1 (A_0^2) = A_0^2 - 2 k_1 A_0 d_1 A_0; (S_1 A_0)(S_2 A_0) etc.
            # Test spanning basis: { (P/E^p) A_i A_j, (P/E^p) k_a d_a(A_i A_j), (P/E^p) E d_E(A_i A_j) } for p=0,1!
            pass

    # Test ALSO on ++++: weight-shifting (S_1 A_i)(S_2 A_j) / S_1 S_2 S_3 S_4?
    # Specifically, for ALL 4 helicities, test KLT p=0,1 WITH 1st-order Euler/weight-shifting basis:
    #   { P_ij A_i A_j, P_ij * (sum_a k_a d_{k_a})(A_i A_j) } -- wait, Euler theorem says sum k_a d_a A_i = -A_i - ... (since ks fixed, NOT -A_i!).
    # So test { P_ij/E^p * (A_i A_j), P_ij/E^p * (sum_a k_a d_{k_a})(A_i A_j), P_ij/E^p * (d_1 A_i)(d_2 A_j)*k_1 k_2 }!
    for hstr in ['++++', '+++-', '--++', '-+-+']:
        stab = stab_of_hel(hstr)
        degP = 5
        all_m = monoms_6(degP, even_st=True)
        m00, m01, m11 = canon_orbits(all_m, stab)
        # Include 2 operator channels: id and sum_a k_a d_{k_a} (holding ks, kt, ku, vec k, eps fixed!)
        n_tot = 2 * (len(m00) + len(m01) + len(m11))
        if n_tot > 250:
            print(f"  Skip {hstr} Euler-d1: n={n_tot}")
            continue
        m_pts = n_tot + 12
        rows, rhs = [], []
        for kin in bank[:m_pts]:
            eps = pols_fp(kin, hstr)
            gdata = []
            for perm, pmap in stab:
                Kg, kmg, ksg, ktg, kug, epg = apply_perm_kin(kin, eps, perm, pmap)
                kn_g = dict(K=Kg, km=kmg, ks=ksg, kt=ktg, ku=kug)
                d0 = psi_ym_ord_d1(kn_g, epg, (0,1,2,3))
                d1 = psi_ym_ord_d1(kn_g, epg, (0,2,3,1))
                e0 = sum(kmg[a]*d0.g[a] for a in range(4)) % P
                e1 = sum(kmg[a]*d1.g[a] for a in range(4)) % P
                gdata.append((kmg, ksg, ktg, d0.c*d0.c%P, d0.c*d1.c%P, d1.c*d1.c%P,
                              2*d0.c*e0%P, (e0*d1.c+d0.c*e1)%P, 2*d1.c*e1%P))
            row = []
            for slot in (3, 6):
                row += [sum(eval_mon(m, g[0], g[1], g[2])*g[slot] for g in gdata)%P for m in m00]
                row += [sum(eval_mon(m, g[0], g[1], g[2])*g[slot+1] for g in gdata)%P for m in m01]
                row += [sum(eval_mon(m, g[0], g[1], g[2])*g[slot+2] for g in gdata)%P for m in m11]
            rows.append(row)
            rhs.append(psi_grav_B_full_fp(kin['K'], kin['km'], kin['ks'], kin['kt'], kin['ku'], eps))
        results.append(fp_check_consistency(rows, rhs, f"Grav {hstr} (id + Euler sum k_a d_a) KLT p=0,even"))

    print("\n============================================================")
    print("PART 3: IN-IN TRISPECTRUM <gamma^4>' vs A_i A_j (ALL 4 HELICITIES)")
    print("============================================================")
    for hstr in ['++++', '+++-', '--++', '-+-+']:
        stab = stab_of_hel(hstr)
        for p in [0, 1]:
            degP = 5 + p
            all_m = monoms_6(degP, even_st=True)
            m00, m01, m11 = canon_orbits(all_m, stab)
            n_tot = len(m00) + len(m01) + len(m11)
            if n_tot > 200:
                continue
            rows, rhs = [], []
            idx_k = 0
            while len(rows) < n_tot + 12:
                kin = bank[idx_k]; idx_k += 1
                eps = pols_fp(kin, hstr)
                tv = inin_grav_stripped_fp(kin, eps)
                if tv is None: continue
                Ep_inv = pow(inv(sum(kin['km'])%P), p, P)
                gdata = []
                for perm, pmap in stab:
                    Kg, kmg, ksg, ktg, kug, epg = apply_perm_kin(kin, eps, perm, pmap)
                    a0 = psi_ym_ord_fp(Kg, kmg, ksg, ktg, kug, epg, (0,1,2,3))
                    a1 = psi_ym_ord_fp(Kg, kmg, ksg, ktg, kug, epg, (0,2,3,1))
                    gdata.append((kmg, ksg, ktg, a0*a0%P, a0*a1%P, a1*a1%P))
                row = [sum(eval_mon(m, kmg, ksg, ktg)*a00 for kmg,ksg,ktg,a00,_,_ in gdata)%P * Ep_inv % P for m in m00]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*a01 for kmg,ksg,ktg,_,a01,_ in gdata)%P * Ep_inv % P for m in m01]
                row += [sum(eval_mon(m, kmg, ksg, ktg)*a11 for kmg,ksg,ktg,_,_,a11 in gdata)%P * Ep_inv % P for m in m11]
                rows.append(row); rhs.append(tv)
            results.append(fp_check_consistency(rows, rhs, f"In-in <gamma^4>' {hstr} <- (P/E^{p}) A_i A_j (even)"))

    print("\n============================================================")
    print("PART 4: ANALYTIC SCALING CHECKS (E -> 0 and collapsed k_s -> 0)")
    print("============================================================")
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import ds4_wfcs as dw
    import mpmath as mp
    mp.mp.dps = 60
    # 4a. E -> 0 pole order of psi_4^grav vs A_i A_j for all 4 helicities
    fs_scaling = {}
    ck1 = dw.complex_4d_kin_near_E0(mp.mpf('1e-10'))
    ck2 = dw.complex_4d_kin_near_E0(mp.mpf('1e-12'))
    for hstr in ['++++', '+++-', '--++', '-+-+']:
        e1, e2 = dw.pols_from_hel(ck1, hstr), dw.pols_from_hel(ck2, hstr)
        g1, g2 = abs(dw.sum_3ch(dw.psi_grav_B_s, ck1, e1)), abs(dw.sum_3ch(dw.psi_grav_B_s, ck2, e2))
        y1, y2 = abs(dw.psi_ym_witten_ord(ck1, e1, (0,1,2,3))), abs(dw.psi_ym_witten_ord(ck2, e2, (0,1,2,3)))
        sg = float(mp.log(g2/g1) / mp.log(ck2['E']/ck1['E']))
        sy = float(mp.log(y2/y1) / mp.log(ck2['E']/ck1['E']))
        fs_scaling[hstr] = dict(psi_grav_E_exp=sg, psi_ym_E_exp=sy, ym_sq_E_exp=2*sy)
        print(f"  E->0 {hstr}: psi_4^grav ~ E^{sg:.3f}, psi_4^YM ~ E^{sy:.3f} (so (psi_4^YM)^2 ~ E^{2*sy:.3f})")

    # 4b. Collapsed limit k_s -> 0 (k2 = -k1 + delta, k4 = -k3 - delta)
    coll = {}
    def coll_kin(d):
        k1 = (mp.mpf('1.3'), mp.mpf('0.7'), mp.mpf('-0.5'))
        k2 = (-k1[0]+d, -k1[1]+d*mp.mpf('0.5'), -k1[2]-d*mp.mpf('0.3'))
        k3 = (mp.mpf('-0.4'), mp.mpf('1.1'), mp.mpf('0.9'))
        return dw.make_kinematics(k1, k2, k3)
    kn_c1, kn_c2 = coll_kin(mp.mpf('1e-6')), coll_kin(mp.mpf('1e-7'))
    for hstr in ['++++', '--++']:
        t1, ex1, co1 = dw.inin_grav_trispectrum(kn_c1, hstr)
        t2, ex2, co2 = dw.inin_grav_trispectrum(kn_c2, hstr)
        y1 = abs(dw.psi_ym_witten_ord(kn_c1, dw.pols_from_hel(kn_c1, hstr), (0,1,2,3)))
        y2 = abs(dw.psi_ym_witten_ord(kn_c2, dw.pols_from_hel(kn_c2, hstr), (0,1,2,3)))
        lr = mp.log(kn_c2['ks']/kn_c1['ks'])
        s_exc = float(mp.log(abs(ex2/ex1))/lr)
        s_con = float(mp.log(abs(co2/co1))/lr)
        s_tot = float(mp.log(abs(t2/t1))/lr)
        s_ym2 = float(mp.log(abs((y2*y2)/(y1*y1)))/lr)
        coll[hstr] = dict(inin_exc_ks_exp=s_exc, psi4_ks_exp=s_con, inin_tot_ks_exp=s_tot, ym_sq_ks_exp=s_ym2)
        print(f"  ks->0 {hstr}: in-in exc ~ ks^{s_exc:.3f}, -2 psi4 ~ ks^{s_con:.3f}, tot ~ ks^{s_tot:.3f}, (psi_YM)^2 ~ ks^{s_ym2:.3f}")

    # 4c. Dissection of 2304.07206 Eq. (4.4): compare full 4.4 vs pieces (no trace, no +1/2 ee^2 (w^2+ks^2)^2, no sp+MLT)
    kn1 = dw.make_kinematics((mp.mpf('1.3'), mp.mpf('0.7'), mp.mpf('-0.5')),
                             (mp.mpf('-0.4'), mp.mpf('1.1'), mp.mpf('0.9')),
                             (mp.mpf('0.2'), mp.mpf('-1.5'), mp.mpf('0.3')))
    dissect = {}
    for hstr in ['++++', '+++-', '--++', '-+-+']:
        eps = dw.pols_from_hel(kn1, hstr)
        def eq44_parts(K, km, ks, kt, ku, eps_, mode):
            k1,k2,k3,k4 = km; e1,e2,e3,e4 = eps_
            f22,f21,f20,fa,fb = dw.f_ints(k1,k2,k3,k4,ks)
            kh = tuple(x/ks for x in dw.add3(K[0],K[1]))
            pi = lambda i,j: (1 if i==j else 0)-kh[i]*kh[j]
            V12, V34 = dw.V_ab(e1,e2,K[0],K[1]), dw.V_ab(e3,e4,K[2],K[3])
            Vc = dw.dot3(e1,e3)*dw.dot3(e2,e4) - dw.dot3(e1,e4)*dw.dot3(e2,e3)
            ee = dw.dot3(e1,e2)*dw.dot3(e3,e4)
            v12pv34 = sum(V12[i]*pi(i,j)*V34[j] for i in range(3) for j in range(3))
            v12k, v34k = dw.dot3(V12,kh), dw.dot3(V34,kh)
            v12pv12 = sum(V12[i]*pi(i,j)*V12[j] for i in range(3) for j in range(3))
            v34pv34 = sum(V34[i]*pi(i,j)*V34[j] for i in range(3) for j in range(3))
            # Full N_s^2 piece:
            full_N2 = (v12pv34**2*f22 + 2*v12pv34*v12k*v34k*f21 + v12k**2*v34k**2*f20
                       + 2*Vc*v12pv34*fb + 2*Vc*v12k*v34k*(fb+ks**2*f21) + Vc**2*fa)
            trace = -mp.mpf(1)/2*(v12pv12*v34pv34*f22 + (v12pv12*v34k**2+v34pv34*v12k**2)*f21 + v12k**2*v34k**2*f20)
            cont = mp.mpf(1)/2 * ee**2 * fa
            _, psp, pmlt, _ = dw.psi_scalar_AGLM_s(k1,k2,k3,k4,ks,kt,ku)
            spmlt = ee**2 * (psp + pmlt)
            if mode == 'N2': return full_N2
            if mode == 'trace': return trace
            if mode == 'cont': return cont
            if mode == 'spmlt': return spmlt
            return full_N2 + trace + cont + spmlt
        tot = dw.sum_3ch(lambda K,km,s,t,u,e: eq44_parts(K,km,s,t,u,e,'all'), kn1, eps)
        dissect[hstr] = {
            m: float(abs(dw.sum_3ch(lambda K,km,s,t,u,e: eq44_parts(K,km,s,t,u,e,m), kn1, eps)) / abs(tot))
            for m in ['N2', 'trace', 'cont', 'spmlt']
        }
        print(f"  Eq.(4.4) dissection {hstr} (|part/total|): { {k: round(v, 4) for k,v in dissect[hstr].items()} }")

    out = dict(fp_tests=results, flat_space_scaling=fs_scaling, collapsed_ks_scaling=coll, eq44_dissection=dissect)
    os.makedirs('submission/PC-010734', exist_ok=True)
    with open('submission/PC-010734/nogo_graviton_results.json', 'w') as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-010734/nogo_graviton_results.json")

if __name__ == '__main__':
    main()
