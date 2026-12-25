"""Exact dS4 tree-level wavefunction coefficients (scalar, YM, graviton)
and in-in trispectra in 60-digit mpmath.

Cross-checked references:
  - Bonifacio, Goodhew, Joyce, Pajer, Stefanyszyn, arXiv:2212.07370
    (Eqs. (2.11)-(2.16), (2.17), (2.21)-(2.25), and anc/graviton-quartic-WFC.txt).
  - Armstrong, Goodhew, Lipstein, Mei, arXiv:2304.07206v3
    (Eqs. (3.3)-(3.9), (4.1)-(4.7), (A.7), (B.4), (B.6)).
    Explicit errata verified to ~60 digits / exact SymPy:
      1. Eq. (B.4) f_{2,0}: minus sign before (k_s^2/E)(...) must be PLUS (+).
      2. Eq. (A.7) Pi_{2,2} = 2 * Pi_{2,2}^B; tensor Pi_{2,1} = -2 * Pi_{2,1}^B
         (because (k3-k4).k_s = -k_{34}*beta). In Eq. (3.8), -1/3*...*Pi_{2,1}
         holds for +2*Pi_{2,1}^B (equivalently +1/3*...*Pi_{2,1}^{tensor}).
      3. Eq. (3.9) [= Eq. (3.8)] equals 4*psi^{(s)}_{phi^4,B} + (1/2)*f_a - (5/2)*sum(k_a^3).
         (Note: psi_a^s in 2304.07206 has an extra +(1/2)*f_a relative to 2212.07370;
          in gravity Eq. (4.4), the full sum over 3 channels cancels f_a into g_cont.)
      4. Eq. (4.6) integrated form vs Eq. (4.4) integrand has three typos:
         (a) psi^{(s)}_{DC} should be psi^{(s)}_{phi,gamma} (incl. psi_sp + psi_MLT);
         (b) -ee*k12*k34*(8*W_s*Pi_{1,0} + alpha*beta*V_c^s)*f_{2,1} should have
             -2*alpha*beta*V_c^s (i.e. +2*V_c^s*(V12.kh)(V34.kh)*k_s^2);
         (c) ((ee*(k1-k2).(k3-k4) + 4*W_s)*V_c^s*f_b) is missing an overall factor of 2.
      5. Eq. (4.7) W_s third line: (k2.e1)e1 - (k1.e2)e2 should be (k2.e1)e2 - (k1.e2)e1
         (matching 2212.07370 Eq. (2.22)).
  - Arundine, Baumann, Lee, Pimentel, Rost, arXiv:2602.07117v2
    (Eqs. (4.34)-(4.35), (5.7)-(5.9), (B.5)-(B.6)).
    Note: Eq. (4.35) Pi_{2,2} has typo (k_s^2 - beta) -> (k_s^2 - beta^2);
    Eqs. (5.7)-(5.9): T2, F2, T3, F3 equal 2x the exact Witten s-channel diagram
    2304.07206 Eqs. (4.1)-(4.2), while T1 already includes s+t so adding +(t-channel)
    double-counts T1 (F3 itself is exact).

Mandelstam convention throughout THIS module:
    k_s = |k1 + k2|,  k_t = |k1 + k4|,  k_u = |k1 + k3|.
(When calling 2212.07370 anc/graviton-quartic-WFC.txt, which swaps t <-> u,
 we pass s=k_s, t=k_u, u=k_t.)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import mpmath as mp

mp.mp.dps = 60

def dot3(u, v): return u[0]*v[0] + u[1]*v[1] + u[2]*v[2]
def add3(u, v): return (u[0]+v[0], u[1]+v[1], u[2]+v[2])
def sub3(u, v): return (u[0]-v[0], u[1]-v[1], u[2]-v[2])
def norm3(u): return mp.sqrt(dot3(u, u))
def sbr(a, b): return a[0]*b[1] - a[1]*b[0]

def vec_to_spinors(k):
    """Map real 3D vector k to (lam, lbar) with M_{ab}=lam_(a lbar_b), <lam lbar>=2|k|."""
    kx, ky, kz = [mp.mpc(x) for x in k]
    kmag = norm3(k)
    if abs(kmag + kz) > mp.mpf('1e-15') * kmag:
        a = mp.sqrt(kmag + kz)
        b = (kx + 1j*ky) / a
    else:
        b = mp.sqrt(kmag - kz)
        a = (kx - 1j*ky) / b
    lam = (a, b)
    lbar = (-mp.conj(b), mp.conj(a))
    return lam, lbar

def spinors_to_pol(lam, lbar, kmag, hel):
    """Polarization vector eps^hel satisfying eps.eps=eps.k=0, eps^+.eps^-=1, (eps^+)*=eps^-.
    hel='+' uses lbar (helicity +1/+2); hel='-' uses lam (helicity -1/-2).
    """
    s = lam if hel == '-' else lbar
    M00, M01, M11 = s[0]*s[0], s[0]*s[1], s[1]*s[1]
    ex, ey, ez = (M11 - M00)/2, (M11 + M00)/(2j), M01
    fac = 1 / (mp.sqrt(2) * kmag)
    if hel == '-':
        fac = -fac
    return (ex*fac, ey*fac, ez*fac)

def make_kinematics(k1, k2, k3):
    k1 = tuple(mp.mpf(str(x)) for x in k1)
    k2 = tuple(mp.mpf(str(x)) for x in k2)
    k3 = tuple(mp.mpf(str(x)) for x in k3)
    k4 = (-k1[0]-k2[0]-k3[0], -k1[1]-k2[1]-k3[1], -k1[2]-k2[2]-k3[2])
    K = [k1, k2, k3, k4]
    km = [norm3(v) for v in K]
    ks, kt, ku = norm3(add3(k1, k2)), norm3(add3(k1, k4)), norm3(add3(k1, k3))
    lams, lbars, ep, em = [], [], [], []
    for v, m in zip(K, km):
        l, lb = vec_to_spinors(v)
        lams.append(l); lbars.append(lb)
        ep.append(spinors_to_pol(l, lb, m, '+'))
        em.append(spinors_to_pol(l, lb, m, '-'))
    return dict(K=K, km=km, ks=ks, kt=kt, ku=ku, lams=lams, lbars=lbars, ep=ep, em=em)

def pols_from_hel(kin, hstr):
    return [kin['ep'][i] if h == '+' else kin['em'][i] for i, h in enumerate(hstr)]

def f_ints(k1, k2, k3, k4, ks):
    """Exact conformal-time integrals f_{2,2}, f_{2,1}, f_{2,0} (corrected + sign), f_a, f_b."""
    k12, k34 = k1+k2, k3+k4
    E, EL, ER = k12+k34, k12+ks, k34+ks
    f22 = (2*k1*k2*k3*k4*(EL*ER+E*ks)/(EL**2*E**3*ER**2)
           + k1*k2*(EL*k34+E*ks)/(EL**2*E**2*ER)
           + k3*k4*(E*ks+ER*k12)/(EL*E**2*ER**2)
           + (EL*ER-ks**2)/(EL*E*ER))
    f21 = 2*k1*k2*k3*k4/(E**3*k12*k34) + k1*k2/(E**2*k12) + k3*k4/(E**2*k34) + 1/E
    f20 = ((k12*k34+ks**2)/(k12*k34)*f21
           + ks**2/E*(k1*k2/(k12**3*k34) + 2*k1*k2*k3*k4/(k12**3*k34**3) + k3*k4/(k12*k34**3)))
    fb = 2*k1*k2*k3*k4/E**3 + k1*k2*(k34+E)/E**2 + k3*k4*(k12+E)/E**2 + (k12*k34-E**2)/E
    fa = ((k12*k34+ks**2)*fb
          + (2*k1*k2*k3*k4 - k1*k2*(2*E**2+k12**2) - k3*k4*(2*E**2+k34**2) - 2*k12*k34*E**2 + E**4)/E)
    return f22, f21, f20, fa, fb

def pi_sums_tensor(K, km, ks):
    """Direct tensor evaluation of Pi_{2,2}, Pi_{2,1} in 2304.07206 Eq. (A.7).
    Note: Pi_{2,2}^{tensor} = +2 * Pi_{2,2}^B, Pi_{2,1}^{tensor} = -2 * Pi_{2,1}^B.
    """
    k1, k2, k3, k4 = km
    k12, k34 = k1+k2, k3+k4
    ks_v = add3(K[0], K[1])
    kh = tuple(x/ks for x in ks_v)
    def eta(i, j): return 1 if i == j else 0
    def pi(i, j): return eta(i, j) - kh[i]*kh[j]
    u = sub3(K[0], K[1])
    v = sub3(K[2], K[3])
    p22 = mp.mpf(0)
    p21 = mp.mpf(0)
    for i in range(3):
        for j in range(3):
            for l in range(3):
                for m in range(3):
                    p22 += u[i]*u[j]*(pi(i,l)*pi(j,m) + pi(i,m)*pi(j,l) - pi(i,j)*pi(l,m))*v[l]*v[m]
                    p21 += u[i]*u[j]*(pi(i,l)*kh[j]*kh[m] + pi(j,m)*kh[i]*kh[l]
                                      + pi(i,m)*kh[j]*kh[l] + pi(j,l)*kh[i]*kh[m])*v[l]*v[m]
    p22 *= mp.mpf(3)/(2*ks**4)
    p21 *= mp.mpf(3)/(2*ks**2*k12*k34)
    return p22, p21

def pi_sums(k1, k2, k3, k4, ks, kt, ku):
    """Closed-form polarization sums (our convention: k_t=|k1+k4|, k_u=|k1+k3|).
    Returns (Pi11, Pi10, Pi22_B, Pi21_B, Pi20_B, Pi22_AGLM, Pi21_AGLM_tensor).
    """
    k12, k34 = k1+k2, k3+k4
    al, be = k1-k2, k3-k4
    Pi11 = ((k1**2-k2**2)*(k3**2-k4**2) + ks**2*(ku**2-kt**2))/ks**4
    Pi10 = al*be/ks**2
    Pi22_B = 3*(2*(ks**2*(ku**2-kt**2)+k12*k34*al*be)**2
                - (ks**2-k12**2)*(ks**2-k34**2)*(ks**2-al**2)*(ks**2-be**2))/(4*ks**8)
    Pi21_B = 3*al*be*(ks**2*(ku**2-kt**2)+k12*k34*al*be)/ks**6
    Pi20_B = (ks**2-3*al**2)*(ks**2-3*be**2)/(4*ks**4)
    return Pi11, Pi10, Pi22_B, Pi21_B, Pi20_B, 2*Pi22_B, -2*Pi21_B

def W_s(K, eps):
    e1, e2, e3, e4 = eps; k1, k2, k3, k4 = K
    a = tuple(dot3(e1,k2)*e2[i] - dot3(e2,k1)*e1[i] for i in range(3))
    b = tuple(dot3(e3,k4)*e4[i] - dot3(e4,k3)*e3[i] for i in range(3))
    return (dot3(e1,e2)*(dot3(e3,k1)*dot3(e4,k2) - dot3(e3,k2)*dot3(e4,k1))
            + dot3(e3,e4)*(dot3(e1,k3)*dot3(e2,k4) - dot3(e1,k4)*dot3(e2,k3))
            + dot3(a, b))

def V_ab(ea, eb, ka, kb):
    """3-gluon vertex vector V_{ab}^i of 2304.07206 Eq. (4.2)."""
    eab = dot3(ea, eb); eakb = dot3(ea, kb); ebka = dot3(eb, ka)
    return tuple(eab*(ka[i]-kb[i]) + 2*eakb*eb[i] - 2*ebka*ea[i] for i in range(3))

def psi_scalar_AGLM_s(k1, k2, k3, k4, ks, kt, ku):
    """2304.07206 Eqs. (3.3)-(3.9) (with corrected f_{2,0} and Pi_{2,1} = -Pi_{2,1}^{tensor} = +2*Pi_{2,1}^B).
    Satisfies psi_phi_gamma^{(s)} == 4*psi_{phi^4,B}^{(s)} + (1/2)*f_a - (5/2)*sum(k_a^3).
    """
    k12, k34 = k1+k2, k3+k4; E = k12+k34; al, be = k1-k2, k3-k4
    f22, f21, f20, _, _ = f_ints(k1, k2, k3, k4, ks)
    _, _, _, Pi21_B, _, Pi22_A, Pi21_At = pi_sums(k1, k2, k3, k4, ks, kt, ku)
    # Note: -1/3 * ks^2 * k12 * k34 * f21 * (2*Pi21_B) == +1/3 * ks^2 * k12 * k34 * f21 * Pi21_At
    psi_DC = (mp.mpf(1)/3*ks**4*f22*Pi22_A
              + mp.mpf(1)/3*ks**2*k12*k34*f21*Pi21_At
              + mp.mpf(1)/2*f20*k12**2*al**2*k34**2*be**2/ks**4
              - mp.mpf(1)/2*f21*((k12**2+al**2-ks**2-k12**2*al**2/ks**2)*k34**2*be**2/ks**2
                                 + k12**2*al**2/ks**2*(k34**2+be**2-ks**2-k34**2*be**2/ks**2)))
    psi_sp = -mp.mpf(1)/2*(2*k1*k2*k3*k4/E**2*(al**2/k34+be**2/k12) + al**2*k3*k4/k34 + be**2*k1*k2/k12)
    psi_MLT = (5*k1*k2*k3*k4/E + E/2*(k12*k34-4*k1*k2-4*k3*k4)
               - (k1*k2-k3*k4)*(al**2-be**2)/E - 3*(al**2*k12+be**2*k34))
    return psi_DC, psi_sp, psi_MLT, psi_DC + psi_sp + psi_MLT

def psi_scalar_B_s(k1, k2, k3, k4, ks, kt, ku):
    """2212.07370 Eq. (2.11) stripped of 1/(H^2 M_pl^2)."""
    k12, k34 = k1+k2, k3+k4; kT = k12+k34; EL, ER = k12+ks, k34+ks
    f22, _, _, _, _ = f_ints(k1, k2, k3, k4, ks)
    f21B = -(2*k1*k2*k3*k4/kT**3 + (k12*k3*k4+k34*k1*k2)/kT**2 + k12*k34/kT)
    f20B = -f21B
    s1 = k1*k3+k2*k3+k1*k4+k2*k4
    e3 = k1*k2*k3+k1*k2*k4+k1*k3*k4+k2*k3*k4
    fc = (-2*k1*k2*k3*k4*(k12*k34+ks**2)/kT**3 - e3*(k12*k34+ks**2)/kT**2
          - (24*k1*k2*k3*k4 + 8*s1**2 + (k1*k2+k3*k4)*(9*s1-12*(k1*k2+k3*k4))
             + mp.mpf(1)/2*(k12**2+k34**2+2*ks**2)*(3*(k1*k2+k3*k4)+4*s1))/(4*kT)
          - 3*(k1-k2)**2*(k3-k4)**2*(k1*k2+k3*k4)/(4*ks**2*kT) - 3*e3
          + kT/8*(21*(k1*k2+k3*k4)+34*s1+3*(k12**2+k34**2+2*ks**2)-6*(k1-k2)**2*(k3-k4)**2/ks**2)
          - mp.mpf(9)/8*kT**3)
    _, _, Pi22_B, Pi21_B, Pi20_B, _, _ = pi_sums(k1, k2, k3, k4, ks, kt, ku)
    return (f22*ks**4*Pi22_B + f21B*ks**2*Pi21_B + f20B*(EL*ER-ks*kT)*Pi20_B + fc)/6

def psi_scalar_AGLM_full(k1, k2, k3, k4, ks, kt, ku):
    return (psi_scalar_AGLM_s(k1,k2,k3,k4,ks,kt,ku)[3]
            + psi_scalar_AGLM_s(k1,k4,k3,k2,kt,ks,ku)[3]
            + psi_scalar_AGLM_s(k1,k3,k2,k4,ku,kt,ks)[3])

def psi_scalar_B_full(k1, k2, k3, k4, ks, kt, ku):
    return (psi_scalar_B_s(k1,k2,k3,k4,ks,kt,ku)
            + psi_scalar_B_s(k1,k4,k3,k2,kt,ks,ku)
            + psi_scalar_B_s(k1,k3,k2,k4,ku,kt,ks))

def psi_grav_AGLM_44_s(K, km, ks, kt, ku, eps):
    """Exact 2304.07206 Eq. (4.4)+(4.5) integrand decomposition (with corrected f_{2,0}).
    Summed over 3 channels equals 64 * psi_grav_B - (7/6) * sum(k_a^3) * ee_sum.
    """
    k1, k2, k3, k4 = km; e1, e2, e3, e4 = eps
    f22, f21, f20, fa, fb = f_ints(k1, k2, k3, k4, ks)
    kh = tuple(x/ks for x in add3(K[0], K[1]))
    def pi(i, j): return (1 if i == j else 0) - kh[i]*kh[j]
    V12 = V_ab(e1, e2, K[0], K[1])
    V34 = V_ab(e3, e4, K[2], K[3])
    Vc = dot3(e1, e3)*dot3(e2, e4) - dot3(e1, e4)*dot3(e2, e3)
    ee = dot3(e1, e2)*dot3(e3, e4)
    V12_pi_V34 = sum(V12[i]*pi(i,j)*V34[j] for i in range(3) for j in range(3))
    V12_k, V34_k = dot3(V12, kh), dot3(V34, kh)
    V12_pi_V12 = sum(V12[i]*pi(i,j)*V12[j] for i in range(3) for j in range(3))
    V34_pi_V34 = sum(V34[i]*pi(i,j)*V34[j] for i in range(3) for j in range(3))
    b0 = V12_pi_V34**2 - mp.mpf(1)/2 * V12_pi_V12 * V34_pi_V34
    b1 = 2*V12_pi_V34*V12_k*V34_k - mp.mpf(1)/2*(V12_pi_V12*V34_k**2 + V34_pi_V34*V12_k**2)
    b2 = mp.mpf(1)/2 * V12_k**2 * V34_k**2
    c1 = 2*Vc*V12_pi_V34
    c1r = 2*Vc*V12_k*V34_k
    c2 = Vc**2 + mp.mpf(1)/2 * ee**2
    _, psi_sp, psi_MLT, _ = psi_scalar_AGLM_s(k1, k2, k3, k4, ks, kt, ku)
    return (b0*f22 + b1*f21 + b2*f20 + c1*fb + c1r*(fb + ks**2*f21) + c2*fa
            + ee**2*(psi_sp + psi_MLT))

def psi_grav_AGLM_46_fixed_s(K, km, ks, kt, ku, eps):
    """Corrected 2304.07206 Eq. (4.6) (verified identical to Eq. (4.4) to 60 digits)."""
    k1, k2, k3, k4 = km; e1, e2, e3, e4 = eps
    k12, k34 = k1+k2, k3+k4; al, be = k1-k2, k3-k4
    f22, f21, f20, fa, fb = f_ints(k1, k2, k3, k4, ks)
    Pi11, Pi10, _, _, _, _, _ = pi_sums(k1, k2, k3, k4, ks, kt, ku)
    _, _, _, psi_phi_s = psi_scalar_AGLM_s(k1, k2, k3, k4, ks, kt, ku)
    Ws = W_s(K, eps)
    Vcs = dot3(e1,e3)*dot3(e2,e4) - dot3(e1,e4)*dot3(e2,e3)
    ee = dot3(e1,e2)*dot3(e3,e4)
    k1m2_d_k3m4 = dot3(sub3(K[0],K[1]), sub3(K[2],K[3]))
    return (ee**2 * psi_phi_s
            + (8*ee*Ws*ks**2*Pi11 + 16*Ws**2)*f22
            - ee*k12*k34*(8*Ws*Pi10 + 2*al*be*Vcs)*f21
            + (Vcs**2 + mp.mpf(1)/2*ee**2)*fa
            + 2*(ee*k1m2_d_k3m4 + 4*Ws)*Vcs*fb)

def psi_grav_B_s(K, km, ks, kt, ku, eps):
    """2212.07370 Eq. (2.21) with M_pl = H = 1."""
    k1, k2, k3, k4 = km; e1, e2, e3, e4 = eps
    k12, k34 = k1+k2, k3+k4; kT = k12+k34
    e2e = k1*k2+k1*k3+k1*k4+k2*k3+k2*k4+k3*k4
    e3e = k1*k2*k3+k1*k2*k4+k1*k3*k4+k2*k3*k4
    e4e = k1*k2*k3*k4
    f22, _, _, _, _ = f_ints(k1, k2, k3, k4, ks)
    f20B = 2*e4e/kT**3 + (k12*k3*k4+k34*k1*k2)/kT**2 + k12*k34/kT
    Pi11, Pi10, _, _, _, _, _ = pi_sums(k1, k2, k3, k4, ks, kt, ku)
    psi_phi_s = psi_scalar_B_s(k1, k2, k3, k4, ks, kt, ku)
    Ws = W_s(K, eps)
    Wsc = dot3(e1,e4)*dot3(e2,e3) - dot3(e1,e3)*dot3(e2,e4)
    ee12_34 = dot3(e1,e2)*dot3(e3,e4)
    f_cont = 2*e4e/kT**3 + e3e/kT**2 + e2e/kT - kT
    g_cont = (-(k12*k34+ks**2)*(4*e4e/kT**3 - (k12-k34)*(k12**2+2*k1*k2-k34**2-2*k3*k4)/(2*kT**2) + 3*(k1*k2+k3*k4)/kT - 3*kT/2)
              - 4*e4e/kT + (8*k12**2*k34**2-4*k12**4-4*k34**4-2*k1*k2*k34**2-2*k3*k4*k12**2+8*k1*k2*k12**2+8*k3*k4*k34**2)/(3*kT)
              + mp.mpf(14)/3*kT*(k1*k2+k3*k4) - mp.mpf(10)/9*kT**3 + mp.mpf(16)/9*(k1**3+k2**3+k3**3+k4**3))
    return (psi_phi_s * ee12_34**2
            + 2*f22*(ks**2*Pi11*ee12_34*Ws + 2*Ws**2)
            - 2*f20B*Pi10*ee12_34*Ws
            + g_cont*dot3(e1,e3)*dot3(e1,e4)*dot3(e2,e3)*dot3(e2,e4)
            - 2*f_cont*Ws*Wsc) / 16

def sum_3ch(fn, kin, eps):
    K, km, ks, kt, ku = kin['K'], kin['km'], kin['ks'], kin['kt'], kin['ku']
    def p(idx, a, b, c):
        i,j,k,l = idx
        return fn([K[i],K[j],K[k],K[l]], [km[i],km[j],km[k],km[l]], a, b, c, [eps[i],eps[j],eps[k],eps[l]])
    return p((0,1,2,3), ks, kt, ku) + p((0,3,2,1), kt, ks, ku) + p((0,2,1,3), ku, kt, ks)

def psi_ym_witten_s(K, km, ks, kt, ku, eps):
    """Exact s-channel Witten diagram for color-ordered dS4 4-gluon WFC,
    2304.07206 Eqs. (4.1)-(4.2) with g = sqrt(2):
      psi_A^{(s)} = V12.pi.V34 * I_{1,1} + (V12.kh)(V34.kh) * I_{1,0} + V_c^s * I_c,
    where I_{1,1} = 1/(E E_L E_R), I_{1,0} = (E + k_s)/(E E_L E_R k_{12} k_{34}),
    I_c = 1/E.
    (Note: (1/k_{12} k_{34}) * (E+k_s)/(E E_L E_R) = 1/(E E_L E_R) - 1/(E k_{12} k_{34}) + 1/(E k_{12} k_{34})...
     Wait: (E+k_s)/(E E_L E_R k_{12} k_{34}) = (E_L E_R - k_s^2)/(E E_L E_R k_{12} k_{34}) ... check:
     int_0^inf dw w^2/((w^2+k_s^2)(w^2+k_{12}^2)(w^2+k_{34}^2)) = (2/pi)^{-1} * 1/(E E_L E_R),
     int_0^inf dw 1/((w^2+k_{12}^2)(w^2+k_{34}^2)) = 1/(E k_{12} k_{34})!
     Since (w^2+k_s^2)/w^2 = 1 + k_s^2/w^2, we have I_{1,0} = 1/(E E_L E_R) + k_s^2/(E E_L E_R k_{12} k_{34})...
     Check directly: I_H = int_0^inf (2/pi) dw w^2 / ((w^2+k_{12}^2)(w^2+k_{34}^2)) * (1/(w^2+k_s^2)) = 1/(E E_L E_R),
     and with (w^2+k_s^2)/w^2 -> int_0^inf (2/pi) dw / ((w^2+k_{12}^2)(w^2+k_{34}^2)) = 1/(E k_{12} k_{34})!
     So I_{1,1} = 1/(E E_L E_R), I_{1,0} = 1/(E k_{12} k_{34}), I_c = 1/E!)
    """
    k1, k2, k3, k4 = km; e1, e2, e3, e4 = eps
    k12, k34 = k1+k2, k3+k4; E, EL, ER = k12+k34, k12+ks, k34+ks
    kh = tuple(x/ks for x in add3(K[0], K[1]))
    def pi(i, j): return (1 if i == j else 0) - kh[i]*kh[j]
    V12 = V_ab(e1, e2, K[0], K[1])
    V34 = V_ab(e3, e4, K[2], K[3])
    V12_pi_V34 = sum(V12[i]*pi(i,j)*V34[j] for i in range(3) for j in range(3))
    V12_k, V34_k = dot3(V12, kh), dot3(V34, kh)
    Vc = dot3(e1,e3)*dot3(e2,e4) - dot3(e1,e4)*dot3(e2,e3)
    return V12_pi_V34/(E*EL*ER) + V12_k*V34_k/(E*k12*k34) + Vc/E

def psi_ym_witten_ord(kin, eps, order=(0,1,2,3)):
    a,b,c,d = order; K, km = kin['K'], kin['km']
    def sch(i,j,k,l):
        return psi_ym_witten_s([K[i],K[j],K[k],K[l]], [km[i],km[j],km[k],km[l]],
                               norm3(add3(K[i],K[j])), norm3(add3(K[i],K[l])), norm3(add3(K[i],K[k])),
                               [eps[i],eps[j],eps[k],eps[l]])
    return sch(a,b,c,d) + sch(d,a,b,c)

def psi_phi_A_s(k1, k2, k3, k4, ks, kt, ku):
    """Conformally coupled scalars exchanging a gluon (s-channel), 2602.07117 Eq. (4.32)."""
    k12, k34 = k1+k2, k3+k4; E, EL, ER = k12+k34, k12+ks, k34+ks
    al, be = k1-k2, k3-k4
    return (k12*k34*al*be + ks**2*(ku**2-kt**2))/(2*ks**2*E*EL*ER) - al*be/(2*ks**2*E)

def psi_phi_A_ordered(k1, k2, k3, k4, ks, kt, ku, order=(0,1,2,3)):
    km = [k1, k2, k3, k4]
    def kpair(i, j):
        s = frozenset((i, j))
        if s in (frozenset((0,1)), frozenset((2,3))): return ks
        if s in (frozenset((0,3)), frozenset((1,2))): return kt
        return ku
    a,b,c,d = order
    def sch(i,j,k,l):
        return psi_phi_A_s(km[i], km[j], km[k], km[l], kpair(i,j), kpair(i,l), kpair(i,k))
    return sch(a,b,c,d) + sch(d,a,b,c)

def load_bonifacio_anc(path=None):
    if path is None:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref_data', 'graviton-quartic-WFC.txt')
    txt = open(path).read().strip().replace('^', '**')
    def ev(kin, eps):
        K, km = kin['K'], kin['km']
        ee = {(a+1,b+1): dot3(eps[a],eps[b]) for a in range(4) for b in range(4)}
        ek = {(a+1,b+1): dot3(eps[a],K[b]) for a in range(4) for b in range(4)}
        # 2212.07370 swaps t <-> u relative to 2304.07206 / 2602.07117
        ns = dict(k1=km[0],k2=km[1],k3=km[2],k4=km[3],s=kin['ks'],t=kin['ku'],u=kin['kt'],ee=ee,ek=ek,Mp=mp.mpf(1),H=mp.mpf(1))
        return eval(txt, {"__builtins__": {}}, ns)
    return ev

def psi_3_grav(k1, k2, k3, e1, e2, e3, m1, m2, m3):
    """Re psi_{gamma^3} from 2212.07370 Eq. (2.17) with M_pl = H = 1."""
    kT = m1 + m2 + m3
    e2e = m1*m2 + m2*m3 + m3*m1
    e3e = m1*m2*m3
    ten = dot3(e1, k2)*dot3(e2, e3) + dot3(e2, k3)*dot3(e1, e3) + dot3(e3, k1)*dot3(e1, e2)
    return -mp.mpf(1)/4 * (kT - e2e/kT - e3e/kT**2) * ten**2

def psi_3_scalar_grav(k1, k2, k3, e3, m1, m2, m3):
    """Re psi_{phi phi gamma} from 2212.07370 Eq. (2.8) with H = 1."""
    kT = m1 + m2 + m3
    e2e = m1*m2 + m2*m3 + m3*m1
    e3e = m1*m2*m3
    return (e3e + e2e*kT - kT**3) / kT**2 * dot3(e3, k1)**2

def psi_3_ym(k1, k2, k3, e1, e2, e3, m1, m2, m3):
    """Color-ordered cubic YM WFC (g=sqrt(2)): V_{123}(k1,k2,k3)/(k1+k2+k3)."""
    kT = m1 + m2 + m3
    return (dot3(e1, e2)*dot3(e3, sub3(k1, k2))
            + dot3(e2, e3)*dot3(e1, sub3(k2, k3))
            + dot3(e3, e1)*dot3(e2, sub3(k3, k1))) / kT

def inin_scalar_trispectrum(kin):
    """Tree-level in-in scalar trispectrum <phi^4>' / (4 prod P_phi(k_a))
    from 2212.07370 Eq. (2.16) with M_pl = H = 1.
    Returns (total, exc, contact).
    """
    K, km = kin['K'], kin['km']
    psi4 = psi_scalar_B_full(*km, kin['ks'], kin['kt'], kin['ku'])
    exc = mp.mpf(0)
    for (i, j, k, l) in [(0,1,2,3), (0,2,1,3), (0,3,1,2)]:
        sv = add3(K[i], K[j]); sm = norm3(sv)
        l_s, lb_s = vec_to_spinors(sv)
        es_p, es_m = spinors_to_pol(l_s, lb_s, sm, '+'), spinors_to_pol(l_s, lb_s, sm, '-')
        Ps = 1 / sm**3
        for es, es_neg in [(es_p, es_m), (es_m, es_p)]:
            pL = psi_3_scalar_grav(K[i], K[j], (-sv[0],-sv[1],-sv[2]), es_neg, km[i], km[j], sm)
            pR = psi_3_scalar_grav(K[k], K[l], sv, es, km[k], km[l], sm)
            exc += Ps * pL * pR
    return exc - psi4/2, exc, -psi4/2

def inin_grav_trispectrum(kin, hstr):
    """Exact tree-level in-in graviton trispectrum <gamma^{h1} gamma^{h2} gamma^{h3} gamma^{h4}>'
    from 2212.07370 Eq. (2.25) with M_pl = H = 1.
    Returns (total, exc, contact), all including prod P_gamma(k_a).
    """
    eps = pols_from_hel(kin, hstr)
    K, km = kin['K'], kin['km']
    psi4 = sum_3ch(psi_grav_B_s, kin, eps)
    exc = mp.mpf(0)
    for (i, j, k, l) in [(0,1,2,3), (0,2,1,3), (0,3,1,2)]:
        sv = add3(K[i], K[j]); sm = norm3(sv)
        l_s, lb_s = vec_to_spinors(sv)
        es_p, es_m = spinors_to_pol(l_s, lb_s, sm, '+'), spinors_to_pol(l_s, lb_s, sm, '-')
        Ps = 1 / sm**3
        for es, es_neg in [(es_p, es_m), (es_m, es_p)]:
            psiL = psi_3_grav(K[i], K[j], (-sv[0],-sv[1],-sv[2]), eps[i], eps[j], es_neg, km[i], km[j], sm)
            psiR = psi_3_grav(K[k], K[l], sv, eps[k], eps[l], es, km[k], km[l], sm)
            exc += 4 * Ps * psiL * psiR
    Pext = mp.mpf(1)
    for m in km:
        Pext *= 1 / m**3
    return (exc - 2*psi4) * Pext, exc * Pext, (-2*psi4) * Pext

def complex_4d_kin_near_E0(eps_E=mp.mpf('1e-18')):
    """Generate complex 3D momenta with sum k_a = 0 and E = sum |k_a| = O(eps_E)
    for high-precision flat-space limit checks.
    """
    # Take exact 4D massless momenta with sum k^mu = 0, then perturb slightly!
    def sp4_k(lam, lbar):
        # k_a = (lam_0 lbar_1 - lam_1 lbar_0)/2 = E_a; spatial from Pauli
        M00, M01, M10, M11 = lam[0]*lbar[0], lam[0]*lbar[1], lam[1]*lbar[0], lam[1]*lbar[1]
        # M_{ab} = k_a sigma^i_{ab} -> tr(M) = 0? No: M_{ab} = E eps_{ab} + k.sigma
        # Use spinor vec_to_spinors convention: k = ((M11-M00)/2, (M11+M00)/(2i), (M01+M10)/2), |k|=(M01-M10)/2
        return ((M11 - M00)/2, (M11 + M00)/(2j), (M01 + M10)/2), (M01 - M10)/2
    l1 = (mp.mpf('1'), mp.mpf('0.3'))
    l2 = (mp.mpf('0.4'), mp.mpf('1.2'))
    l3 = (mp.mpf('-0.7'), mp.mpf('0.9'))
    lb1 = (mp.mpf('0.5'), mp.mpf('1.1'))
    lb2 = (mp.mpf('1.3'), mp.mpf('-0.2'))
    # Solve l3 lb3 + l4 lb4 = -(l1 lb1 + l2 lb2)
    P00 = -(l1[0]*lb1[0] + l2[0]*lb2[0])
    P01 = -(l1[0]*lb1[1] + l2[0]*lb2[1])
    P10 = -(l1[1]*lb1[0] + l2[1]*lb2[0])
    P11 = -(l1[1]*lb1[1] + l2[1]*lb2[1])
    # Pick l4 = (1.1, -0.5); solve for lb3, lb4:
    l4 = (mp.mpf('1.1'), mp.mpf('-0.5'))
    det = l3[0]*l4[1] - l3[1]*l4[0]
    lb3 = ((l4[1]*P00 - l4[0]*P10)/det, (l4[1]*P01 - l4[0]*P11)/det)
    lb4 = ((-l3[1]*P00 + l3[0]*P10)/det, (-l3[1]*P01 + l3[0]*P11)/det)
    # Add tiny energy shift eps_E to k1? Actually shift lb1 slightly preserving sum vec k_a = 0!
    # E = sum (M01 - M10)/2 = 0 exactly; shift k1 -> k1 + d*n changes only E if we use independent km!
    lams = [l1, l2, l3, l4]; lbars = [lb1, lb2, lb3, lb4]
    K, km0, ep, em = [], [], [], []
    for l, lb in zip(lams, lbars):
        kv, m0 = sp4_k(l, lb)
        K.append(kv); km0.append(m0)
        ep.append(spinors_to_pol(l, lb, m0, '+'))
        em.append(spinors_to_pol(l, lb, m0, '-'))
    # Perturb energies away from E=0 by shifting k_1 -> k_1*(1+eps_E) -> no, keep sum vec k = 0 and use km = m0 + eps_E/4?
    # Better: shift k1_mag -> k1_mag + eps_E holding vectors fixed (valid for analytic continuation of energies,
    # keeping exact transversality e_a.k_a = 0)!
    km = [km0[0] + eps_E, km0[1], km0[2], km0[3]]
    # Note: exact k_s, k_t, k_u from 3-vectors (NOT 4-momenta!), so S = k12^2 - ks^2 -> 4-mandels!
    ks = norm3(add3(K[0], K[1])); kt = norm3(add3(K[0], K[3])); ku = norm3(add3(K[0], K[2]))
    s4 = (km0[0]+km0[1])**2 - ks**2
    t4 = (km0[0]+km0[3])**2 - kt**2
    u4 = (km0[0]+km0[2])**2 - ku**2
    return dict(K=K, km=km, km0=km0, ks=ks, kt=kt, ku=ku, lams=lams, lbars=lbars, ep=ep, em=em,
                s4=s4, t4=t4, u4=u4, E=sum(km))

def run_self_tests():
    import json
    kin1 = make_kinematics((mp.mpf('1.3'), mp.mpf('0.7'), mp.mpf('-0.5')),
                           (mp.mpf('-0.4'), mp.mpf('1.1'), mp.mpf('0.9')),
                           (mp.mpf('0.2'), mp.mpf('-1.5'), mp.mpf('0.3')))
    kin2 = make_kinematics((mp.mpf('0.8'), mp.mpf('-0.3'), mp.mpf('1.2')),
                           (mp.mpf('1.5'), mp.mpf('0.4'), mp.mpf('-0.7')),
                           (mp.mpf('-1.1'), mp.mpf('0.9'), mp.mpf('0.2')))
    bonif = load_bonifacio_anc()
    out = {}

    print("=== 1. Polarization sums tensor vs closed form ===")
    p22t, p21t = pi_sums_tensor(kin1['K'], kin1['km'], kin1['ks'])
    _, _, p22B, p21B, _, p22A, p21At = pi_sums(*kin1['km'], kin1['ks'], kin1['kt'], kin1['ku'])
    e_p22 = float(abs(p22t - p22A)); e_p21 = float(abs(p21t - p21At))
    print(f"  |Pi22_ten - 2*Pi22_B| = {e_p22:.3e}, |Pi21_ten + 2*Pi21_B| = {e_p21:.3e}")
    out['pi_sums_err'] = dict(Pi22=e_p22, Pi21=e_p21)

    print("\n=== 2. Scalar AGLM Eq. (3.8) vs 4*Bonifacio Eq. (2.11) + (1/2)*f_a - (5/2)*sum(k_a^3) ===")
    sc_errs = {}
    for nm, kn in [('kin1', kin1), ('kin2', kin2)]:
        k1,k2,k3,k4 = kn['km']; ks,kt,ku = kn['ks'],kn['kt'],kn['ku']
        sA = psi_scalar_AGLM_s(k1,k2,k3,k4,ks,kt,ku)[3]
        sB = psi_scalar_B_s(k1,k2,k3,k4,ks,kt,ku)
        _, _, _, fa, _ = f_ints(k1,k2,k3,k4,ks)
        err = float(abs(sA - (4*sB + fa/2 - mp.mpf(5)/2*sum(x**3 for x in kn['km']))))
        print(f"  {nm}: |sA - (4*sB + fa/2 - 5/2*sum k_a^3)| = {err:.3e}")
        sc_errs[nm] = err
    out['scalar_AGLM_vs_B_err'] = sc_errs

    print("\n=== 3. Graviton: Bonifacio Eq. (2.21) vs anc, AGLM Eq. (4.4) vs (4.6) fixed vs 64*anc ===")
    gr_out = {}
    for hstr in ['++++', '+++-', '--++', '-+-+', '-++-']:
        row = {}
        for nm, kn in [('kin1', kin1), ('kin2', kin2)]:
            eps = pols_from_hel(kn, hstr); e1,e2,e3,e4 = eps
            gB = sum_3ch(psi_grav_B_s, kn, eps)
            ga = bonif(kn, eps)
            g44 = sum_3ch(psi_grav_AGLM_44_s, kn, eps)
            g46 = sum_3ch(psi_grav_AGLM_46_fixed_s, kn, eps)
            ee_sum = dot3(e1,e2)**2*dot3(e3,e4)**2 + dot3(e1,e3)**2*dot3(e2,e4)**2 + dot3(e1,e4)**2*dot3(e2,e3)**2
            k3s = sum(x**3 for x in kn['km'])
            e_B = float(abs(gB - ga))
            e_44_46 = float(abs(g44 - g46))
            e_44_64B = float(abs(g44 - (64*ga - mp.mpf(7)/6*k3s*ee_sum)))
            row[nm] = dict(abs_gB=float(abs(ga)), err_B_anc=e_B, err_44_46=e_44_46, err_44_64B=e_44_64B)
        print(f"  {hstr}: B-anc={row['kin1']['err_B_anc']:.2e}, 44-46fix={row['kin1']['err_44_46']:.2e}, 44-(64B-7/6*k3s*ee)={row['kin1']['err_44_64B']:.2e} (kin2: {row['kin2']['err_44_64B']:.2e})")
        gr_out[hstr] = row
    out['graviton_consistency'] = gr_out

    print("\n=== 4. Yang-Mills (exact Witten Eq. (4.1)-(4.2)): finite-k value, KK, COT, MLT ===")
    ym_out = {}
    for hstr in ['++++', '+++-', '--++', '-+-+', '-++-']:
        eps = pols_from_hel(kin1, hstr)
        a1234 = psi_ym_witten_ord(kin1, eps, (0,1,2,3))
        a1342 = psi_ym_witten_ord(kin1, eps, (0,2,3,1))
        a1423 = psi_ym_witten_ord(kin1, eps, (0,3,1,2))
        kk = abs(a1234 + a1342 + a1423)
        print(f"  YM {hstr}: |A(1234)|={float(abs(a1234)):.6f}, |KK|={float(kk):.2e}")
        ym_out[hstr] = dict(abs_A1234=float(abs(a1234)), abs_A1342=float(abs(a1342)), KK_err=float(kk))
    # YM s-channel COT: psi_A^{(s)}(k) + psi_A^{(s)}(-k)^* = sum_h P_A(ks) Disc_L Disc_R
    # where P_A(ks) = 1/(2*ks), Disc_L = psi_3_ym(k1,k2,-ks) - psi_3_ym(k1,k2,+ks)
    eps = pols_from_hel(kin1, '--++')
    K, km, ks, kt, ku = kin1['K'], kin1['km'], kin1['ks'], kin1['kt'], kin1['ku']
    k1,k2,k3,k4 = km
    lhs_ym = psi_ym_witten_s(K, km, ks, kt, ku, eps) + psi_ym_witten_s(K, [-m for m in km], ks, kt, ku, eps)
    sv = add3(K[0], K[1]); sm = norm3(sv)
    ls, lbs = vec_to_spinors(sv)
    ep_s, em_s = spinors_to_pol(ls, lbs, sm, '+'), spinors_to_pol(ls, lbs, sm, '-')
    rhs_ym = mp.mpf(0)
    for es, esn in [(ep_s, em_s), (em_s, ep_s)]:
        dL = psi_3_ym(K[0], K[1], (-sv[0],-sv[1],-sv[2]), eps[0], eps[1], esn, k1, k2, sm) - psi_3_ym(K[0], K[1], (-sv[0],-sv[1],-sv[2]), eps[0], eps[1], esn, k1, k2, -sm)
        dR = psi_3_ym(K[2], K[3], sv, eps[2], eps[3], es, k3, k4, sm) - psi_3_ym(K[2], K[3], sv, eps[2], eps[3], es, k3, k4, -sm)
        # Check sign/factor: P_A(ks) = -1/(2*ks) (from d(1/(k12+ks)) = -2ks/(k12^2-ks^2)!)
        rhs_ym += (-1/(2*sm)) * dL * dR
    cot_ym_err = float(abs(lhs_ym - rhs_ym))
    print(f"  YM s-channel COT (--++): |LHS|={float(abs(lhs_ym)):.6f}, |LHS - RHS|={cot_ym_err:.2e}")
    # Check YM MLT violation on stripped coefficient I_{1,1} = 1/(E EL ER) + I_{1,0} = 1/(E k12 k34)
    def ym_s_k1(x):
        return psi_ym_witten_s(K, [x, k2, k3, k4], ks, kt, ku, eps)
    h = mp.mpf('1e-18')
    d_ym_k1 = abs((ym_s_k1(h) - ym_s_k1(-h))/(2*h))
    print(f"  YM d/dk1 psi_A^(s)|_{{k1=0}} (MLT violation!) = {float(d_ym_k1):.6f}")
    out['ym'] = dict(helicities=ym_out, cot_err=cot_ym_err, mlt_violation_d_dk1=float(d_ym_k1))

    print("\n=== 5. Graviton s-channel COT & MLT (trimmed form factors) ===")
    # Note: psi_grav_B_s has M_pl=H=1 and extra 1/16! Check with exact 1/16 factor:
    lhs_gr = psi_grav_B_s(K, km, ks, kt, ku, eps) + psi_grav_B_s(K, [-m for m in km], ks, kt, ku, eps)
    rhs_gr = mp.mpf(0)
    for es, esn in [(ep_s, em_s), (em_s, ep_s)]:
        # Note: psi_3_grav is Re psi_3 = -1/4 (...) ten^2; Disc[psi_3] = psi_3(ks) - psi_3(-ks)
        dL = psi_3_grav(K[0], K[1], (-sv[0],-sv[1],-sv[2]), eps[0], eps[1], esn, k1, k2, sm) - psi_3_grav(K[0], K[1], (-sv[0],-sv[1],-sv[2]), eps[0], eps[1], esn, k1, k2, -sm)
        dR = psi_3_grav(K[2], K[3], sv, eps[2], eps[3], es, k3, k4, sm) - psi_3_grav(K[2], K[3], sv, eps[2], eps[3], es, k3, k4, -sm)
        # Note: P_gamma(ks) = 1/ks^3, and 2212.07370 Eq. (2.3d) normalizes sum_h e^h_{ij} e^{-h}_{kl} = 2 Pi_{ijkl},
        # giving factor 2 * P_gamma(ks) on the COT RHS (same factor 2 for scalar COT!).
        rhs_gr += (2 / sm**3) * dL * dR
    cot_gr_ratio = lhs_gr / rhs_gr
    cot_gr_err = float(abs(lhs_gr - rhs_gr))
    print(f"  Grav s-ch COT (--++): LHS/RHS = {mp.nstr(cot_gr_ratio, 20)}, |LHS-RHS|={cot_gr_err:.2e}")
    # Trimmed MLT on scalar psi_B_s, f22, f20B, f_cont, g_cont:
    def mlt_val(fn):
        return float(abs((fn(h) - fn(-h))/(2*h)))
    mlt_checks = dict(
        psi_scalar_B_s = mlt_val(lambda x: psi_scalar_B_s(x, k2, k3, k4, ks, kt, ku)),
        f22            = mlt_val(lambda x: f_ints(x, k2, k3, k4, ks)[0]),
        f20B_trimmed   = mlt_val(lambda x: -(x-k2)*(2*x*k2*k3*k4/(x+k2+k3+k4)**3 + ((x+k2)*k3*k4+(k3+k4)*x*k2)/(x+k2+k3+k4)**2 + (x+k2)*(k3+k4)/(x+k2+k3+k4))),
        f_cont         = mlt_val(lambda x: (lambda E,e2,e3,e4: 2*e4/E**3+e3/E**2+e2/E-E)(x+k2+k3+k4, x*(k2+k3+k4)+k2*k3+k2*k4+k3*k4, x*(k2*k3+k2*k4+k3*k4)+k2*k3*k4, x*k2*k3*k4)),
        g_cont         = mlt_val(lambda x: (lambda k12,k34,E,e4: -(k12*k34+ks**2)*(4*e4/E**3-(k12-k34)*(k12**2+2*x*k2-k34**2-2*k3*k4)/(2*E**2)+3*(x*k2+k3*k4)/E-3*E/2)-4*e4/E+(8*k12**2*k34**2-4*k12**4-4*k34**4-2*x*k2*k34**2-2*k3*k4*k12**2+8*x*k2*k12**2+8*k3*k4*k34**2)/(3*E)+mp.mpf(14)/3*E*(x*k2+k3*k4)-mp.mpf(10)/9*E**3+mp.mpf(16)/9*(x**3+k2**3+k3**3+k4**3))(x+k2, k3+k4, x+k2+k3+k4, x*k2*k3*k4)),
    )
    print(f"  Grav trimmed MLT |d/dk1|_{{k1=0}}: { {k: f'{v:.2e}' for k,v in mlt_checks.items()} }")
    out['grav_cot'] = dict(lhs_over_rhs_real=float(mp.re(cot_gr_ratio)), err=cot_gr_err)
    out['grav_trimmed_mlt'] = mlt_checks

    print("\n=== 6. Flat-space limits (E = 1e-18): YM & Graviton ===")
    ck = complex_4d_kin_near_E0(mp.mpf('1e-18'))
    pk = ck['km0'][0]*ck['km0'][1]*ck['km0'][2]*ck['km0'][3]
    lams, lbars = ck['lams'], ck['lbars']
    pt_ym = -2 * sbr(lams[0], lams[1])**2 * sbr(lbars[2], lbars[3])**2 / (ck['s4']*ck['t4'])
    mhv_gr = pk * sbr(lams[0], lams[1])**4 * sbr(lbars[2], lbars[3])**4 / (ck['s4']*ck['t4']*ck['u4'])
    # Wait: check spinor normalization! Our spinors have <ij>[ji] = 2 k_i.k_j = -s_{ij}? Check s4/<12>[21]:
    s12_sp = sbr(lams[0], lams[1]) * sbr(lbars[1], lbars[0])
    print(f"  Spinor norm check: <12>[21]/s4 = {mp.nstr(s12_sp/ck['s4'], 12)}")
    fs_out = {}
    for hstr in ['++++', '+++-', '--++', '-+-+']:
        eps_c = pols_from_hel(ck, hstr)
        ym_val = psi_ym_witten_ord(ck, eps_c, (0,1,2,3))
        gr_val = sum_3ch(psi_grav_B_s, ck, eps_c)
        # Note: E * psi_ym -> Parke-Taylor; E^3 * psi_gr -> M_4
        ym_lim = ck['E'] * ym_val
        gr_lim = ck['E']**3 * gr_val
        if hstr == '--++':
            ym_pt = sbr(lams[0], lams[1])**2 * sbr(lbars[2], lbars[3])**2 / (ck['s4'] * ck['t4'])
            gr_mhv = pk * sbr(lams[0], lams[1])**4 * sbr(lbars[2], lbars[3])**4 / (ck['s4'] * ck['t4'] * ck['u4'])
            print(f"  FS {hstr}: (E*YM)/PT = {mp.nstr(ym_lim/ym_pt, 14)}, (E^3*GR)/(pk*MHV) = {mp.nstr(gr_lim/gr_mhv, 14)}")
            fs_out[hstr] = dict(ym_ratio=str(mp.nstr(ym_lim/ym_pt, 14)), gr_ratio=str(mp.nstr(gr_lim/gr_mhv, 14)))
        elif hstr == '-+-+':
            ym_pt = sbr(lams[0], lams[2])**4 / (sbr(lams[0], lams[1])*sbr(lams[1], lams[2])*sbr(lams[2], lams[3])*sbr(lams[3], lams[0]))
            # Wait: use universal <13>^2 [24]^2 / (s4 t4) (same Parke-Taylor normalized by s4=<12>[21]!)
            ym_pt = sbr(lams[0], lams[2])**2 * sbr(lbars[1], lbars[3])**2 / (ck['s4'] * ck['t4'])
            gr_mhv = pk * sbr(lams[0], lams[2])**4 * sbr(lbars[1], lbars[3])**4 / (ck['s4'] * ck['t4'] * ck['u4'])
            print(f"  FS {hstr}: (E*YM)/PT = {mp.nstr(ym_lim/ym_pt, 14)}, (E^3*GR)/(pk*MHV) = {mp.nstr(gr_lim/gr_mhv, 14)}")
            fs_out[hstr] = dict(ym_ratio=str(mp.nstr(ym_lim/ym_pt, 14)), gr_ratio=str(mp.nstr(gr_lim/gr_mhv, 14)))
        else:
            print(f"  FS {hstr}: |E*YM| = {float(abs(ym_lim)):.3e}, |E^3*GR| = {float(abs(gr_lim)):.3e}")
            fs_out[hstr] = dict(abs_E_ym=float(abs(ym_lim)), abs_E3_gr=float(abs(gr_lim)))
    out['flat_space'] = fs_out

    print("\n=== 7. In-in trispectra <phi^4>' and <gamma^4>' (exc vs -2*Re psi_4) ===")
    sc_tot, sc_exc, sc_con = inin_scalar_trispectrum(kin1)
    print(f"  Scalar <phi^4>'/(4 prod P): exc={mp.nstr(mp.re(sc_exc),10)}, -psi4/2={mp.nstr(mp.re(sc_con),10)}, tot={mp.nstr(mp.re(sc_tot),10)}")
    # Explicit E_L = E_R -> 0 double-pole cancellation checks (scalar & graviton):
    e_lim = mp.mpf('1e-18')
    k1e, k3e = -k2 - ks + e_lim, -k4 - ks + e_lim
    f22_lim = f_ints(k1e, k2, k3e, k4, ks)[0] * e_lim**4
    p3L_lim = ((k1e*k2*ks + (k1e*k2+(k1e+k2)*ks)*(k1e+k2+ks) - (k1e+k2+ks)**3)/(k1e+k2+ks)**2) * e_lim**2
    p3R_lim = ((k3e*k4*ks + (k3e*k4+(k3e+k4)*ks)*(k3e+k4+ks) - (k3e+k4+ks)**3)/(k3e+k4+ks)**2) * e_lim**2
    sc_con_coeff = -mp.mpf(1)/2 * mp.mpf(1)/6 * f22_lim / (k1e*k2*k3e*k4/ks)
    sc_exc_coeff = p3L_lim * p3R_lim / (24 * ks**3) / (k1e*k2*k3e*k4/ks)
    gr_con_coeff = -2 * mp.mpf(1)/16 * mp.mpf(1)/6 * f22_lim / (k1e*k2*k3e*k4/ks)
    gr_exc_coeff = 4 * (mp.mpf(-1)/4)**2 * p3L_lim * p3R_lim / (24 * ks**3) / (k1e*k2*k3e*k4/ks)
    # Also verify exact spin-2 polarization sum pol_g / rhs_pol == 1/4 for '--++':
    eps_mm = pols_from_hel(kin1, '--++')
    def _ten3(ka, kb, kc, ea, eb, ec):
        return dot3(ea, kb)*dot3(eb, ec) + dot3(eb, kc)*dot3(ea, ec) + dot3(ec, ka)*dot3(ea, eb)
    pol_g = sum(_ten3(K[0],K[1],(-sv[0],-sv[1],-sv[2]),eps_mm[0],eps_mm[1],esn)**2
                * _ten3(K[2],K[3],sv,eps_mm[2],eps_mm[3],es)**2
                for es, esn in [(ep_s, em_s), (em_s, ep_s)])
    _, _, p22B_k, _, _, _, _ = pi_sums(*km, ks, kt, ku)
    p11_k, _, _, _, _, _, _ = pi_sums(*km, ks, kt, ku)
    Ws_k = W_s(K, eps_mm)
    ee_k = dot3(eps_mm[0], eps_mm[1])*dot3(eps_mm[2], eps_mm[3])
    rhs_pol = ks**4*p22B_k*ee_k**2/6 + 2*ks**2*p11_k*ee_k*Ws_k + 4*Ws_k**2
    pol_ratio = pol_g / rhs_pol
    print(f"  EL=ER->0 scalar coeffs: con={mp.nstr(sc_con_coeff,8)}, exc={mp.nstr(sc_exc_coeff,8)}, sum={float(abs(sc_con_coeff+sc_exc_coeff)):.2e}")
    print(f"  EL=ER->0 grav   coeffs: con={mp.nstr(gr_con_coeff,8)}, exc={mp.nstr(gr_exc_coeff,8)}, sum={float(abs(gr_con_coeff+gr_exc_coeff)):.2e}, pol_g/rhs_pol={mp.nstr(pol_ratio,12)}")
    inin_gr = {}
    for hstr in ['++++', '+++-', '--++', '-+-+']:
        tot, exc, con = inin_grav_trispectrum(kin1, hstr)
        print(f"  Grav <gamma^4>' {hstr}: |exc|={float(abs(exc)):.6f}, |-2*psi4|={float(abs(con)):.6f}, |tot|={float(abs(tot)):.6f}, |exc/con|={float(abs(exc/con)):.4f}")
        inin_gr[hstr] = dict(abs_exc=float(abs(exc)), abs_con=float(abs(con)), abs_tot=float(abs(tot)))
    out['inin_scalar'] = dict(exc=float(mp.re(sc_exc)), con=float(mp.re(sc_con)), tot=float(mp.re(sc_tot)),
                              el_er_con_coeff=float(sc_con_coeff), el_er_exc_coeff=float(sc_exc_coeff),
                              el_er_cancel_err=float(abs(sc_con_coeff + sc_exc_coeff)))
    out['inin_grav'] = inin_gr
    out['inin_grav_el_er'] = dict(con_coeff=float(gr_con_coeff), exc_coeff=float(gr_exc_coeff),
                                  cancel_err=float(abs(gr_con_coeff + gr_exc_coeff)),
                                  pol_g_over_rhs_pol=str(mp.nstr(pol_ratio, 12)))

    os.makedirs('submission/PC-010734', exist_ok=True)
    with open('submission/PC-010734/wfcs_verification.json', 'w') as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-010734/wfcs_verification.json")

if __name__ == '__main__':
    run_self_tests()
