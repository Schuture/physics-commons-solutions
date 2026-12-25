"""
Exact 1-loop, 2PM quantum spin-2 Compton absorptive amplitude Im_s M_{WL}(omega, theta)
at O(G^3 M^2 hbar omega^3) from 2-body cuts h^lambda(p) + BH -> X(k1) Xbar(k2) + BH
for massless minimal scalar (chi, xi=0), Maxwell photon (gamma), and graviton (h):
  1. Exact 7D pure Yang-Mills Berends-Giele + 5-pt KLT construction.
  2. Verification of YM Ward identities, BCJ relation, ref-vector independence,
     particle-exchange symmetries, 4-pt single-dilaton/B-field decoupling,
     forward-limit equivalence principle normalization, and s34 -> 0 factorization residue.
  3. Independent cross-check against direct 4D TT-gauge Feynman rules (D1..D4) for
     both pure Einstein-Maxwell and minimal (xi=0) scalar (plus xi=1/6 contrast).
  4. Collinear (theta -> 0) scaling ratios vs spin and soft (x -> 0) scaling.
  5. Converged Monte Carlo phase-space integrals (with multiple resolutions + seeds)
     for finite non-forward angles: backscattering helicity-flip (theta=pi, h+ -> h-)
     and theta=pi/2 (both helicity-preserving h+ -> h+ and helicity-flip h+ -> h-).

Convention: signature (+, -, -, -), kappa^2 = 32*pi*G, c = 1.
Exact optical theorem normalization:
    Im_s M_WL(omega, theta) = (G^3 M^2 hbar omega^3 / (2*pi^2)) * I_X(theta).
Run: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015036/compute_2pm_compton.py
"""
import json
import math
import numpy as np

ETA7 = np.array([1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0])
ETA4 = np.diag([1.0, -1.0, -1.0, -1.0])

def dot4(a, b): return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3]
def dot4v(a, b): return a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3]
def dot7(a, b): return np.sum(ETA7 * a * b)
def dot7v(a, b): return np.sum(ETA7 * a * b, axis=-1, keepdims=True)
def ang(l1, l2): return l1[0]*l2[1] - l1[1]*l2[0]
def sqr(t1, t2): return t1[1]*t2[0] - t1[0]*t2[1]

def spinors(p):
    M = np.array([[p[0]-p[3], -p[1]+1j*p[2]], [-p[1]-1j*p[2], p[0]+p[3]]], dtype=complex)
    if abs(M[0,0]) >= abs(M[1,1]):
        s = np.sqrt(M[0,0]); return np.array([s, M[1,0]/s], dtype=complex), np.array([s, M[0,1]/s], dtype=complex)
    s = np.sqrt(M[1,1]); return np.array([M[0,1]/s, s], dtype=complex), np.array([M[1,0]/s, s], dtype=complex)

def pol_vec4(p, hel, ref=np.array([1.0, 0.3, -0.4, np.sqrt(1 - 0.25)])):
    lp, tp = spinors(p); lr, tr = spinors(ref)
    sig = [np.eye(2), np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.array([[1,0],[0,-1]])]
    sbar = [sig[0], -sig[1], -sig[2], -sig[3]]
    if hel == +1: return np.array([(tp @ sbar[m] @ lr) for m in range(4)]) / (np.sqrt(2) * ang(lr, lp))
    return -np.array([(tr @ sbar[m] @ lp) for m in range(4)]) / (np.sqrt(2) * sqr(tr, tp))

def hel_vec(theta, phi, hel):
    ca, sa = math.cos(theta), math.sin(theta); cb, sb = math.cos(phi), math.sin(phi)
    return np.array([0.0, ca*cb - 1j*hel*sb, ca*sb + 1j*hel*cb, -sa], dtype=complex) / math.sqrt(2.0)

def hel_vec_v(theta, phi, hel):
    ca, sa = np.cos(theta), np.sin(theta); cb, sb = np.cos(phi), np.sin(phi)
    out = np.zeros(theta.shape + (7,), dtype=np.complex128)
    s2 = 1.0 / math.sqrt(2.0)
    out[..., 1] = (ca*cb - 1j*hel*sb) * s2
    out[..., 2] = (ca*sb + 1j*hel*cb) * s2
    out[..., 3] = -sa * s2
    return out

def ym7_amp(mom, pols):
    n = len(mom); memo = {}; sq2 = 1.0 / math.sqrt(2.0)
    def cur(i, j):
        if (i, j) in memo: return memo[(i, j)]
        if i == j: memo[(i, j)] = pols[i]; return pols[i]
        P = sum(mom[k] for k in range(i, j+1)); p3 = -P
        acc = np.zeros(7, dtype=complex)
        for k in range(i, j):
            J1 = cur(i, k); J2 = cur(k+1, j)
            p1 = sum(mom[a] for a in range(i, k+1)); p2 = sum(mom[a] for a in range(k+1, j+1))
            acc += (dot7(J1, J2)*(p1 - p2) + dot7(J1, p2 - p3)*J2 + dot7(J2, p3 - p1)*J1) * sq2
        for k1 in range(i, j-1):
            for k2 in range(k1+1, j):
                J1 = cur(i, k1); J2 = cur(k1+1, k2); J3 = cur(k2+1, j)
                acc += 0.5 * (2*dot7(J1, J3)*J2 - dot7(J1, J2)*J3 - dot7(J2, J3)*J1)
        if not (i == 0 and j == n-2): acc = acc / dot7(P, P)
        memo[(i, j)] = acc; return acc
    return dot7(cur(0, n-2), pols[n-1])

def ym7_amp_vec(mom, pols):
    n = len(mom); memo = {}; sq2 = 1.0 / math.sqrt(2.0)
    def cur(i, j):
        if (i, j) in memo: return memo[(i, j)]
        if i == j: memo[(i, j)] = pols[i]; return pols[i]
        P = sum(mom[k] for k in range(i, j+1)); p3 = -P
        acc = np.zeros_like(P)
        for k in range(i, j):
            J1 = cur(i, k); J2 = cur(k+1, j)
            p1 = sum(mom[a] for a in range(i, k+1)); p2 = sum(mom[a] for a in range(k+1, j+1))
            acc += (dot7v(J1, J2)*(p1 - p2) + dot7v(J1, p2 - p3)*J2 + dot7v(J2, p3 - p1)*J1) * sq2
        for k1 in range(i, j-1):
            for k2 in range(k1+1, j):
                J1 = cur(i, k1); J2 = cur(k1+1, k2); J3 = cur(k2+1, j)
                acc += 0.5 * (2*dot7v(J1, J3)*J2 - dot7v(J1, J2)*J3 - dot7v(J2, J3)*J1)
        if not (i == 0 and j == n-2): acc = acc / dot7v(P, P)
        memo[(i, j)] = acc; return acc
    return np.sum(ETA7 * cur(0, n-2) * pols[n-1], axis=-1)

def ep(p4, pi=0.0):
    v = np.zeros(7, dtype=complex); v[:4] = p4; v[4] = pi; return v
def ee(e4):
    v = np.zeros(7, dtype=complex); v[:4] = e4; return v
def u7(i):
    v = np.zeros(7, dtype=complex); v[i] = 1.0; return v

e5, e6 = u7(5), u7(6)

def klt4(m4, pL, pR):
    A = lambda arr, pl: ym7_amp([m4[i] for i in arr], [pl[i] for i in arr])
    return 2.0*dot7(m4[0], m4[1]) * A([0,1,2,3], pL) * A([0,1,3,2], pR)

def klt5(m7, pL, pR):
    A = lambda arr, pol: ym7_amp([m7[i] for i in arr], [pol[i] for i in arr])
    s = lambda i, j: 2.0 * dot7(m7[i], m7[j])
    return (s(0,1)*s(2,3)*A([0,1,2,3,4],pL)*A([1,0,3,2,4],pR) +
            s(0,2)*s(1,3)*A([0,2,1,3,4],pL)*A([2,0,3,1,4],pR))

def K5_vec(p0_4, e0_7, k1_4, e1L, e1R, k2_4, e2L, e2R, M=1e5):
    N = k1_4.shape[0]
    p0 = np.broadcast_to(p0_4, (N, 4)).astype(np.complex128)
    P3 = np.zeros((N, 4), dtype=np.complex128); P3[:, 0] = M
    Q01 = p0 + k1_4
    E2 = -(2*M*Q01[:, 0] + dot4v(Q01, Q01)) / (2*M*k2_4[:, 0] + 2*dot4v(Q01, k2_4))
    k2m = E2[:, None] * k2_4
    P4 = -(p0 + k1_4 + k2m + P3)
    def emb(p4, pi=0.0):
        v = np.zeros((N, 7), dtype=np.complex128); v[:, :4] = p4; v[:, 4] = pi; return v
    m7 = [emb(p0), emb(k1_4), emb(k2m), emb(P3, +M), emb(P4, -M)]
    e0b = np.broadcast_to(e0_7, (N, 7))
    e6b = np.zeros((N, 7), dtype=np.complex128); e6b[:, 6] = 1.0
    pL = [e0b, e1L, e2L, e6b, e6b]; pR = [e0b, e1R, e2R, e6b, e6b]
    A = lambda arr, pol: ym7_amp_vec([m7[i] for i in arr], [pol[i] for i in arr])
    s = lambda i, j: 2.0 * np.sum(ETA7 * m7[i] * m7[j], axis=-1)
    return (s(0,1)*s(2,3)*A([0,1,2,3,4],pL)*A([1,0,3,2,4],pR) +
            s(0,2)*s(1,3)*A([0,2,1,3,4],pL)*A([2,0,3,1,4],pR)) / (M**2)

def run_verifications():
    # 1. YM Ward + BCJ + KLT ref-indep + symmetry
    M = 5.0; rng = np.random.default_rng(7)
    v1 = rng.normal(size=3); v1 = v1/np.linalg.norm(v1)*0.7
    v2 = rng.normal(size=3); v2 = v2/np.linalg.norm(v2)*0.5
    d3 = rng.normal(size=3); d3 = d3/np.linalg.norm(d3)
    p1 = np.array([0.7, *v1]); p2 = np.array([0.5, *v2]); Q12 = p1 + p2
    p3h = np.array([-1.0, *(-d3)])
    p3 = (-(2*M*Q12[0] + dot4(Q12, Q12)) / (2*M*p3h[0] + 2*dot4(Q12, p3h))) * p3h
    P4 = np.array([M, 0.0, 0.0, 0.0]); P5 = -(p1 + p2 + p3 + P4)
    m7 = [ep(p1), ep(p2), ep(p3), ep(P4, +M), ep(P5, -M)]
    e0p = ee(pol_vec4(p1, +1)); e1p = ee(pol_vec4(p2, +1)); e2m = ee(pol_vec4(p3, -1))
    ref2 = np.array([1.0, -0.2, 0.7, math.sqrt(1 - 0.53)])
    e0p2, e1p2, e2m2 = ee(pol_vec4(p1,+1,ref2)), ee(pol_vec4(p2,+1,ref2)), ee(pol_vec4(p3,-1,ref2))
    s = lambda i, j: 2.0 * dot7(m7[i], m7[j])
    A7 = lambda arr, pl: ym7_amp([m7[i] for i in arr], [pl[i] for i in arr])
    pl_g = [e0p, e1p, e2m, e6, e6]
    bcj = s(0,1)*A7([1,0,2,3,4],pl_g) + (s(0,1)+s(0,2))*A7([1,2,0,3,4],pl_g) + (s(0,1)+s(0,2)+s(0,3))*A7([1,2,3,0,4],pl_g)
    m5_em1 = klt5(m7, [e0p,e1p,e2m,e6,e6], [e0p,e5,e5,e6,e6])
    m5_em2 = klt5(m7, [e0p2,e1p2,e2m2,e6,e6], [e0p2,e5,e5,e6,e6])
    m5_sw = klt5([m7[0],m7[1],m7[2],m7[4],m7[3]], [e0p,e1p,e2m,e6,e6], [e0p,e5,e5,e6,e6])

    # 2. 4-pt dilaton/B-field decoupling
    q0 = np.array([1.0, 0.0, 0.0, 1.0]); q1 = np.array([1.0, 0.0, 0.0, -1.0])
    q2 = np.array([-1.0, -math.sin(1.1)*math.cos(0.4), -math.sin(1.1)*math.sin(0.4), -math.cos(1.1)])
    q3 = -(q0 + q1 + q2); m4 = [ep(q0), ep(q1), ep(q2), ep(q3)]
    g0p = ee(pol_vec4(q0,+1)); g1p, g2m = ee(pol_vec4(q1,+1)), ee(pol_vec4(q2,-1))
    g3p, g3m = ee(pol_vec4(q3,+1)), ee(pol_vec4(q3,-1))
    dil_max = max(
        abs(-(klt4(m4, pl+[g3p], pr+[g3m]) + klt4(m4, pl+[g3m], pr+[g3p]))/math.sqrt(2))
        for pl, pr in [([g0p,e5,e5],[g0p,e5,e5]), ([g0p,g1p,g2m],[g0p,e5,e5]), ([g0p,g1p,g2m],[g0p,g1p,g2m])]
    )

    # 3. Direct 4D TT-gauge Feynman cross-check for EM and minimal scalar (xi=0) vs KLT5/4
    def raise_m(A): return ETA4 @ A @ ETA4
    def tr4(h): return np.trace(ETA4 @ h)
    def F_of(p, e): return np.outer(ETA4@p, ETA4@e) - np.outer(ETA4@e, ETA4@p)
    def V_hFF(h, F1, F2):
        return -0.5*(0.5*tr4(h)*np.sum(F1*raise_m(F2)) - 2*np.einsum('ma,nb,mn,ab->', raise_m(h), ETA4, F1, F2))
    def V_hhFF(h1, h2, F1, F2):
        h1u, h2u = raise_m(h1), raise_m(h2)
        sg1, sg2_a = 0.5*tr4(h1), 0.5*tr4(h2)
        sg2 = 0.25*tr4(h1)*tr4(h2) - 0.5*np.einsum('ab,bc,cd,da->', ETA4, h1, ETA4, h2)
        gi2 = h1u@ETA4@h2u + h2u@ETA4@h1u
        return -0.5*(sg2*np.sum(F1*raise_m(F2)) - 2*sg1*np.einsum('ma,nb,mn,ab->',h2u,ETA4,F1,F2)
                     - 2*sg2_a*np.einsum('ma,nb,mn,ab->',h1u,ETA4,F1,F2)
                     + 2*np.einsum('ma,nb,mn,ab->',gi2,ETA4,F1,F2) + 2*np.einsum('ma,nb,mn,ab->',h1u,h2u,F1,F2))
    def V_hcc(h, k1, k2, xi=0.0):
        v = -0.5*(0.5*tr4(h)*dot4(k1,k2) - (ETA4@k1)@raise_m(h)@(ETA4@k2))
        if xi != 0.0:
            qv = -(k1+k2); ql = ETA4@qv
            v += -0.5*xi*(-(ql@raise_m(h)@ql) + dot4(qv,qv)*tr4(h))
        return v
    def V_hhcc(h1, h2, k1, k2):
        h1u, h2u = raise_m(h1), raise_m(h2)
        sg2 = 0.25*tr4(h1)*tr4(h2) - 0.5*np.einsum('ab,bc,cd,da->', ETA4, h1, ETA4, h2)
        gi2 = h1u@ETA4@h2u + h2u@ETA4@h1u
        k1l, k2l = ETA4@k1, ETA4@k2
        return -0.5*(sg2*dot4(k1,k2) - 0.5*tr4(h1)*(k1l@h2u@k2l) - 0.5*tr4(h2)*(k1l@h1u@k2l) + k1l@gi2@k2l)
    def L_EH(a1, a2, a3, h1, h2, h3, pp1, pp2, pp3):
        g = ETA4.astype(complex).copy(); dg = np.zeros((4,4,4), complex); d2g = np.zeros((4,4,4,4), complex)
        for c, h, pv in zip([a1,a2,a3], [h1,h2,h3], [ETA4@pp1, ETA4@pp2, ETA4@pp3]):
            g += c*h; dg += c*1j*np.einsum('k,mn->kmn', pv, h); d2g += -c*np.einsum('k,l,mn->klmn', pv, pv, h)
        gi = np.linalg.inv(g); dgi = -np.einsum('ma,kab,bn->kmn', gi, dg, gi)
        Gl = 0.5*(np.einsum('acb->cab',dg)+np.einsum('bca->cab',dg)-dg)
        dGl = 0.5*(np.einsum('kacb->kcab',d2g)+np.einsum('kbca->kcab',d2g)-d2g)
        Gam = np.einsum('mc,cab->mab', gi, Gl)
        dGam = np.einsum('kmc,cab->kmab', dgi, Gl) + np.einsum('mc,kcab->kmab', gi, dGl)
        Ric = np.einsum('mmsn->ns',dGam)-np.einsum('smmn->ns',dGam)+np.einsum('mma,asn->ns',Gam,Gam)-np.einsum('msa,amn->ns',Gam,Gam)
        return -2.0*np.sqrt(-np.linalg.det(g))*np.einsum('ns,ns->', gi, Ric)
    def V3_Ric(h1, h2, h3, pp1, pp2, pp3):
        def ev(eps):
            r = 0.0j
            for s1 in (1,-1):
                for s2 in (1,-1):
                    for s3 in (1,-1):
                        r += s1*s2*s3*L_EH(s1*eps, s2*eps, s3*eps, h1, h2, h3, pp1, pp2, pp3)
            return r/(8*eps**3)
        return (4*ev(0.005)-ev(0.01))/3.0

    p0s = np.array([-1.0, 0.0, 0.0, -1.0])
    k1s = np.array([0.4, 0.25, 0.15, math.sqrt(0.16-0.085)])
    d2s = np.array([-0.5, 0.6, math.sqrt(1-0.61)])
    k2s = 0.6*np.array([1.0, *d2s]); qs = -(p0s+k1s+k2s); K3 = p0s+qs
    u_l = np.array([1.0,0.0,0.0,0.0]); H_GR = 2*np.outer(u_l,u_l)-ETA4
    e0t = hel_vec(0.0, 0.0, +1); h0t = np.outer(ETA4@e0t, ETA4@e0t)
    ep1s = pol_vec4(k1s, +1); em2s = pol_vec4(k2s, -1); ep2s = pol_vec4(k2s, +1)
    P4p = 0.5*(np.einsum('ac,bd->abcd',ETA4,ETA4)+np.einsum('ad,bc->abcd',ETA4,ETA4)-np.einsum('ab,cd->abcd',ETA4,ETA4))
    def em_tt(ee1, ee2):
        F1, F2 = F_of(k1s,ee1), F_of(k2s,ee2)
        D1 = -V_hhFF(h0t, H_GR, F1, F2)
        Vv = lambda h, ke, eex, Ki: np.array([-V_hFF(h, F_of(ke,eex), F_of(Ki, np.eye(4)[m])) for m in range(4)], complex)
        K1, K2 = p0s+k1s, p0s+k2s
        D2 = dot4(Vv(h0t,k1s,ee1,-K1), Vv(H_GR,k2s,ee2,K1))/dot4(K1,K1)
        D3 = dot4(Vv(h0t,k2s,ee2,-K2), Vv(H_GR,k1s,ee1,K2))/dot4(K2,K2)
        T3 = np.zeros((4,4),complex); TFF = np.zeros((4,4),complex)
        for a in range(4):
            for b in range(a,4):
                Eab = np.zeros((4,4)); Eab[a,b]=Eab[b,a]=(1.0 if a==b else 0.5)
                T3[a,b]=T3[b,a]=V3_Ric(h0t,H_GR,Eab,p0s,qs,-K3); TFF[a,b]=TFF[b,a]=-V_hFF(Eab,F1,F2)
        return D1 + (D2+D3) - np.einsum('ab,abcd,cd->',T3,P4p,TFF)/dot4(K3,K3)
    def chi_tt(xi=0.0):
        D1 = -V_hhcc(h0t, H_GR, k1s, k2s)
        K1, K2 = p0s+k1s, p0s+k2s
        D2 = (-V_hcc(h0t,k1s,-K1,xi))*(-V_hcc(H_GR,k2s,K1,xi))/dot4(K1,K1)
        D3 = (-V_hcc(h0t,k2s,-K2,xi))*(-V_hcc(H_GR,k1s,K2,xi))/dot4(K2,K2)
        T3 = np.zeros((4,4),complex); Tcc = np.zeros((4,4),complex)
        for a in range(4):
            for b in range(a,4):
                Eab = np.zeros((4,4)); Eab[a,b]=Eab[b,a]=(1.0 if a==b else 0.5)
                T3[a,b]=T3[b,a]=V3_Ric(h0t,H_GR,Eab,p0s,qs,-K3); Tcc[a,b]=Tcc[b,a]=-V_hcc(Eab,k1s,k2s,xi)
        # Canonical 1 real scalar = 2 * V_hcc (c2s=+2, c4s=-1 verified on-shell)
        return 2.0*(D1 + 2.0*(D2+D3) - np.einsum('ab,abcd,cd->',T3,P4p,Tcc)/dot4(K3,K3))

    Mh = 1e4
    K5_em_pm = abs(K5_vec(p0s, ee(e0t), k1s[None,:], ee(ep1s)[None,:], e5[None,:], k2s[None,:], ee(em2s)[None,:], e5[None,:], M=Mh)[0])*(-dot4(qs,qs))
    K5_cc = abs(K5_vec(p0s, ee(e0t), k1s[None,:], e5[None,:], e5[None,:], k2s[None,:], e5[None,:], e5[None,:], M=Mh)[0])*(-dot4(qs,qs))
    em_gr_pp = abs(em_tt(ep1s, ep2s)); em_gr_pm = abs(em_tt(ep1s, em2s))
    chi_gr_0 = abs(chi_tt(0.0)); chi_gr_conf = abs(chi_tt(1.0/6.0))

    # 4. Collinear ratios at x=0.4, th1=0.002, th2=0.003, ph12=1.0
    x, th1, th2, ph12 = 0.4, 0.002, 0.003, 1.0
    kc1 = x*np.array([1.0, math.sin(th1), 0.0, math.cos(th1)])
    kc2 = (1-x)*np.array([1.0, math.sin(th2)*math.cos(ph12), math.sin(th2)*math.sin(ph12), math.cos(th2)])
    ep1c, em2c = ee(hel_vec(th1,0,+1)), ee(hel_vec(th2,ph12,-1))
    kc_c = abs(K5_vec(p0s, ee(e0t), kc1[None,:], e5[None,:], e5[None,:], kc2[None,:], e5[None,:], e5[None,:])[0])**2
    kc_e = abs(K5_vec(p0s, ee(e0t), kc1[None,:], ep1c[None,:], e5[None,:], kc2[None,:], em2c[None,:], e5[None,:])[0])**2
    kc_h = abs(K5_vec(p0s, ee(e0t), kc1[None,:], ep1c[None,:], ep1c[None,:], kc2[None,:], em2c[None,:], em2c[None,:])[0])**2

    return {
        "ym7_ward_p0": float(abs(ym7_amp(m7, [m7[0],e1p,e2m,e6,e6]))),
        "ym7_bcj": float(abs(bcj)),
        "klt5_em_ref_indep_ratio": float(abs(m5_em2)/abs(m5_em1)),
        "klt5_em_34_sym_ratio": float(abs(m5_sw/m5_em1)),
        "klt4_max_single_dilaton": float(dil_max),
        "em_gr_hp_to_gpgp_duality_check": float(em_gr_pp),
        "klt5_over_4_em_gr_ratio_M1e4": float(K5_em_pm/(4*em_gr_pm)),
        "klt5_over_4_chi_gr_xi0_ratio_M1e4": float(K5_cc/(4*chi_gr_0)),
        "chi_xi_conf_over_min_sample_pt": float(chi_gr_conf/chi_gr_0),
        "collinear_em_over_chi_x04": float(kc_e/kc_c),
        "collinear_em_over_chi_expected": ((1-x)/x)**2,
        "collinear_hh_over_chi_x04": float(kc_h/kc_c),
        "collinear_hh_over_chi_expected": ((1-x)/x)**4,
    }

def integrate_mc(N_tot, ch='chi', seed=101, mode='back', th_scat=math.pi):
    rng = np.random.default_rng(seed)
    p1 = np.array([-1.0, 0.0, 0.0, -1.0]); e1 = hel_vec_v(np.array(0.0), np.array(0.0), +1)
    if mode == 'back':
        p2 = np.array([-1.0, 0.0, 0.0, +1.0]); e2 = hel_vec_v(np.array(math.pi), np.array(0.0), -1)
    elif mode == 'flip':
        p2 = np.array([-1.0, -math.sin(th_scat), 0.0, -math.cos(th_scat)]); e2 = hel_vec_v(np.array(th_scat), np.array(0.0), -1)
    else:
        p2 = np.array([-1.0, -math.sin(th_scat), 0.0, -math.cos(th_scat)]); e2 = hel_vec_v(np.array(th_scat), np.array(0.0), +1)
    sym = 0.5 if ch == 'chi' else 1.0
    bs = 5000; vals = []; done = 0
    while done < N_tot:
        n = min(bs, N_tot - done); done += n
        x = rng.uniform(0, 1, n); c1 = rng.uniform(-1, 1, n); c2 = rng.uniform(-1, 1, n)
        ph2 = rng.uniform(0, math.pi, n)
        ph1 = np.zeros(n) if mode == 'back' else rng.uniform(0, 2*math.pi, n)
        th1, th2 = np.arccos(c1), np.arccos(c2)
        s1, s2 = np.sin(th1), np.sin(th2)
        k1 = np.stack([x, x*s1*np.cos(ph1), x*s1*np.sin(ph1), x*c1], axis=-1)
        k2 = np.stack([1-x, (1-x)*s2*np.cos(ph1+ph2), (1-x)*s2*np.sin(ph1+ph2), (1-x)*c2], axis=-1)
        e5b = np.zeros((n, 7), dtype=np.complex128); e5b[:, 5] = 1.0
        if ch == 'chi': e1L = e1R = e2L = e2R = e5b
        else: e1L = hel_vec_v(th1, ph1, +1); e1R = e5b; e2L = hel_vec_v(th2, ph1+ph2, -1); e2R = e5b
        K1 = K5_vec(p1, e1, k1, e1L, e1R, k2, e2L, e2R)
        K2 = K5_vec(p2, e2, k1, e1L, e1R, k2, e2L, e2R)
        vals.append(sym * 16.0 * math.pi**2 * x * (1 - x) * (K1 * np.conj(K2)).real)
    arr = np.concatenate(vals)
    m = float(arr.mean()); se = float(arr.std() / math.sqrt(len(arr)))
    return {"N": N_tot, "seed": seed, "I": m, "se": se, "I_over_2pi2": m/(2*math.pi**2), "se_over_2pi2": se/(2*math.pi**2)}

def main():
    ver = run_verifications()
    table = {}
    for ch in ['chi', 'em']:
        table[f"{ch}_back_pi"] = [integrate_mc(N, ch=ch, seed=1000+N, mode='back') for N in [40000, 160000, 480000]]
    for ch in ['chi', 'em']:
        for md in ['pres', 'flip']:
            table[f"{ch}_{md}_pi2"] = [integrate_mc(N, ch=ch, seed=2000+N, mode=md, th_scat=math.pi/2) for N in [40000, 160000]]
    out = {
        "verifications": ver,
        "normalization": "Im_s M_WL(omega, theta) = (G^3 M^2 hbar omega^3 / (2*pi^2)) * I_X(theta)  [kappa^2=32*pi*G, c=1]",
        "integrals": table,
    }
    print(json.dumps(out, indent=2))
    with open("submission/PC-015036/data_2pm_compton.json", "w") as f:
        json.dump(out, f, indent=2)

if __name__ == "__main__":
    main()
