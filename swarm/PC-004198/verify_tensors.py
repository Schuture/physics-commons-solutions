#!/usr/bin/env python3
"""
Verify exact QED Ward-Takahashi identities, Bose symmetry, C-parity,
Landau-Yang theorem, Low's soft-photon limit, and ChPT polarizability matching
for all 7 gauge-invariant building blocks of the 2pi 3gamma(*) amplitude:
  gamma*(q1, mu1) + gamma*(q2, mu2) + gamma*(q3, mu3) -> pi+(p+) + pi-(p-)
All photon momenta q1,q2,q3 incoming; pion momenta p+,p- outgoing.
Metric: g = diag(+1, -1, -1, -1), eps^{0123} = +1.
"""
import itertools
import numpy as np

# Metric and Levi-Civita (upper indices eps^{0123} = +1)
G = np.diag([1.0, -1.0, -1.0, -1.0])
G_LO = G.copy()

EPS = np.zeros((4, 4, 4, 4), dtype=float)
for p in itertools.permutations(range(4)):
    inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
    EPS[p] = 1.0 if inv % 2 == 0 else -1.0

def dot(a, b):
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3]

def lower(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=a.dtype)

def eps_ab(a, b):
    """eps^{mu nu alpha beta} a_alpha b_beta, shape (4,4)."""
    al, bl = lower(a), lower(b)
    return np.einsum("mnab,a,b->mn", EPS, al, bl)

def eps_one(b):
    """eps^{mu nu rho beta} b_beta, shape (4,4,4)."""
    return np.einsum("mnrb,b->mnr", EPS, lower(b))

def rand_kinematics(seed=42, m_pi=0.13957039, q3_onshell=False, soft_scale=None):
    """Generate exact momentum-conserving kinematics with p+^2 = p-^2 = m_pi^2."""
    rng = np.random.default_rng(seed)
    # Random spatial momenta for p+, p-
    pv1 = rng.uniform(-0.4, 0.4, 3)
    pv2 = rng.uniform(-0.4, 0.4, 3)
    pp = np.array([np.sqrt(m_pi**2 + np.dot(pv1, pv1)), *pv1])
    pm = np.array([np.sqrt(m_pi**2 + np.dot(pv2, pv2)), *pv2])
    P = pp + pm
    if q3_onshell:
        d3 = rng.normal(size=3)
        d3 /= np.linalg.norm(d3)
        E3 = float(soft_scale if soft_scale is not None else rng.uniform(0.05, 0.35))
        q3 = np.array([E3, *(E3 * d3)])
    else:
        q3 = rng.uniform(-0.4, 0.4, 4)
        q3[0] = rng.uniform(0.2, 0.8)
    q1 = rng.uniform(-0.4, 0.4, 4)
    q1[0] = rng.uniform(0.3, 0.9)
    q2 = P - q1 - q3
    return q1, q2, q3, pp, pm

def vmd_rho(q2, M=0.77511, Gam=0.1491):
    return M**2 / (M**2 - q2 - 1j * M * Gam)

def vmd_omega(q2, M=0.78266, Gam=0.00868):
    return M**2 / (M**2 - q2 - 1j * M * Gam)

def rho_prop_current(pp, pm, M=0.77511, Gam0=0.1491, m_pi=0.13957039, g_rpp=5.98):
    """-i g_rpp (p+ - p-)^tau / (s - M^2 + i M Gam(s)) (transverse since P.(p+-p-)=0)."""
    P = pp + pm
    s = dot(P, P)
    if s > 4 * m_pi**2:
        Gam = Gam0 * (M**2 / s) * ((s - 4*m_pi**2) / (M**2 - 4*m_pi**2))**1.5
    else:
        Gam = 0.0
    return -1j * g_rpp * (pp - pm) / (s - M**2 + 1j * M * Gam)

# ==============================================================================
# 1. FsQED (charged-pion pole + seagull dressed with F_pi^V(q1^2)F_pi^V(q2^2)F_pi^V(q3^2))
# ==============================================================================
def H_fsqed(q1, q2, q3, pp, pm, m_pi=0.13957039, dress=True):
    qs = [q1, q2, q3]
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    # 6 two-propagator permutations: incoming pi+ (-pm) absorbs qa, qb, qc -> pp
    for a, b, c in itertools.permutations(range(3)):
        qa, qb, qc = qs[a], qs[b], qs[c]
        k1 = qa - pm
        k2 = pp - qc
        den1 = dot(k1, k1) - m_pi**2
        den2 = dot(k2, k2) - m_pi**2
        v1 = -2*pm + qa
        v2 = pp - pm + qa - qc  # = k1 + k2
        v3 = 2*pp - qc
        contrib = np.einsum("i,j,k->ijk", v1, v2, v3) / (den1 * den2)
        T += contrib.transpose(np.argsort([a, b, c]))
    # 6 seagull diagrams: 3 pairs {a,b} x 2 orderings
    for a, b, c in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qc = qs[c]
        k_post = pp - qc
        k_pre = qc - pm
        den_post = dot(k_post, k_post) - m_pi**2
        den_pre = dot(k_pre, k_pre) - m_pi**2
        v_post = 2*pp - qc
        v_pre = -2*pm + qc
        # Relative sign: (-ie)^3 i^2 = +i e^3 vs (+2i e^2)(-ie)(i) = -2i e^3 => -2.0!
        sg = -2.0 * np.einsum("ij,k->ijk", G, v_post/den_post + v_pre/den_pre)
        T += sg.transpose(np.argsort([a, b, c]))
    # Overall factor +i e^3 (returned stripped of e^3)
    H = 1j * T
    if dress:
        H *= vmd_rho(dot(q1, q1)) * vmd_rho(dot(q2, q2)) * vmd_rho(dot(q3, q3))
    return H

# ==============================================================================
# 2. Neutral Pseudoscalar Pole P = pi0, eta, eta'
# ==============================================================================
def H_pseudoscalar(q1, q2, q3, pp, pm, M_P=0.1349768, Gam_P=7.81e-9,
                   F_Pgg=0.2744, is_pi0=True, g_rg=4.96, g_rpp=5.98, c_rr=1.0):
    qs = [q1, q2, q3]
    P = pp + pm
    Jrho = rho_prop_current(pp, pm, g_rpp=g_rpp)
    Jrho_lo = lower(Jrho)
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qi, qj, qk = qs[i], qs[j], qs[k]
        K = qi + qj
        qi2, qj2, qk2 = dot(qi, qi), dot(qj, qj), dot(qk, qk)
        if is_pi0:
            F_ij = 0.5 * F_Pgg * (vmd_rho(qi2)*vmd_omega(qj2) + vmd_omega(qi2)*vmd_rho(qj2))
            F_k = 0.5 * F_Pgg * g_rg * vmd_omega(qk2)
        else:
            F_ij = c_rr * F_Pgg * vmd_rho(qi2) * vmd_rho(qj2)
            F_k = c_rr * F_Pgg * g_rg * vmd_rho(qk2)
        V1 = -1j * F_ij * eps_ab(qi, qj)                  # (mu_i, mu_j)
        prop_P = 1j / (dot(K, K) - M_P**2 + 1j * M_P * Gam_P)
        V2 = +1j * F_k * np.einsum("ks,s->k", eps_ab(qk, P), Jrho_lo)  # (mu_k), note eps(qk, -P) = -eps(qk, P)
        # (-i e)( -eps(qk, P) ) = +i eps(qk, P)
        contrib = prop_P * np.einsum("ij,k->ijk", V1, V2)
        T += contrib.transpose(np.argsort([i, j, k]))
    return T

# ==============================================================================
# 3a. Neutral Scalar Pole S = f0(500)/sigma, f0(980) -> gamma rho0 -> gamma pi+pi-
# ==============================================================================
def T_S1(qa, qb):
    return dot(qa, qb) * G - np.einsum("m,n->mn", qb, qa)

def T_S2(qa, qb):
    qa2, qb2, qab = dot(qa, qa), dot(qb, qb), dot(qa, qb)
    return (qa2*qb2 * G + qab * np.einsum("m,n->mn", qa, qb)
            - qa2 * np.einsum("m,n->mn", qb, qb) - qb2 * np.einsum("m,n->mn", qa, qa))

def H_scalar_rho(q1, q2, q3, pp, pm, M_S=0.99, Gam_S=0.05, F1_0=1.0,
                 M_v=0.77511, Gam_v=0.1491, g_rg=4.96, g_rpp=5.98, include_F2=True, g_Srg=None):
    """Uses quark-model TFFs of Schuler-Berends-van Gulik (Danilkin-Hoferichter-Stoffer 2105.01666 Eq. 2.17).
    If g_Srg [GeV^-1] is provided, uses it directly as the S-rho-gamma coupling instead of naive VMD (F1_0/M_S)*g_rg."""
    qs = [q1, q2, q3]
    P = pp + pm
    P2 = dot(P, P)
    Jrho = rho_prop_current(pp, pm, g_rpp=g_rpp)
    Jrho_lo = lower(Jrho)
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qi, qj, qk = qs[i], qs[j], qs[k]
        K = qi + qj
        qi2, qj2, qk2 = dot(qi, qi), dot(qj, qj), dot(qk, qk)
        mv2 = M_v**2 - 1j * M_v * Gam_v
        den_s = mv2 - qi2 - qj2
        F1_ij = F1_0 * mv2 * (3*mv2 - qi2 - qj2) / (3 * den_s**2)
        F2_ij = (-F1_0 * 2 * mv2**2 / (3 * den_s**2)) if include_F2 else 0.0
        V1 = 1j * ((F1_ij / M_S) * T_S1(qi, qj) + (F2_ij / M_S**3) * T_S2(qi, qj))
        prop_S = 1j / (dot(K, K) - M_S**2 + 1j * M_S * Gam_S)
        # S -> rho gamma* coupling: independent g_Srg when given (e.g., SND-constrained f0(500)), else VMD
        g_k = (g_Srg if g_Srg is not None else (F1_0 * g_rg / M_S)) * vmd_rho(qk2)
        V2_mat = g_k * T_S1(qk, -P)
        V2 = 1j * np.einsum("ks,s->k", V2_mat, Jrho_lo)
        contrib = prop_S * np.einsum("ij,k->ijk", V1, V2)
        T += contrib.transpose(np.argsort([i, j, k]))
    return T

# ==============================================================================
# 3b. Neutral Scalar S -> pi+pi- + pion-pole radiation of qk (matches Low's theorem!)
# ==============================================================================
def H_scalar_brem(q1, q2, q3, pp, pm, M_S=0.50, Gam_S=0.50, F1_0=1.0,
                  g_Spp=2.5, M_v=0.77511, Gam_v=0.1491, m_pi=0.13957039):
    qs = [q1, q2, q3]
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qi, qj, qk = qs[i], qs[j], qs[k]
        K = qi + qj  # = pp + pm - qk
        qi2, qj2, qk2 = dot(qi, qi), dot(qj, qj), dot(qk, qk)
        mv2 = M_v**2 - 1j * M_v * Gam_v
        den_s = mv2 - qi2 - qj2
        F1_ij = F1_0 * mv2 * (3*mv2 - qi2 - qj2) / (3 * den_s**2)
        F2_ij = -F1_0 * 2 * mv2**2 / (3 * den_s**2)
        V1 = 1j * ((F1_ij / M_S) * T_S1(qi, qj) + (F2_ij / M_S**3) * T_S2(qi, qj))
        prop_S = 1j / (dot(K, K) - M_S**2 + 1j * M_S * Gam_S)
        den_p = dot(pp - qk, pp - qk) - m_pi**2
        den_m = dot(qk - pm, qk - pm) - m_pi**2
        brem = g_Spp * vmd_rho(qk2) * ((2*pp - qk)/den_p + (-2*pm + qk)/den_m)
        contrib = prop_S * np.einsum("ij,k->ijk", V1, brem)
        T += contrib.transpose(np.argsort([i, j, k]))
    return T

# ==============================================================================
# 4. Neutral Axial-Vector Pole A = f1(1285), f1'(1420), a1^0(1260) (HKZ 2307.14413!)
# ==============================================================================
def T_A_structures(q1, q2):
    """Exact BTT structures from Hoferichter, Kubis, Zanke arXiv:2307.14413 Eq. (2.3)."""
    q1l, q2l = lower(q1), lower(q2)
    q12 = dot(q1, q1)
    q22 = dot(q2, q2)
    eab = eps_ab(q1, q2)  # eps^{mu nu b g} q1_b q2_g
    # T_a1^{mu nu alpha}
    Ta1 = np.einsum("mn,a->mna", eab, q1 - q2)
    # eps^{alpha nu b g} q1_b q2_g = eab[alpha, nu]; eps^{alpha mu b g} q1_b q2_g = eab[alpha, mu]
    term1_p = np.einsum("an,m->mna", eab, q1) + np.einsum("am,n->mna", eab, q2)
    term1_m = np.einsum("an,m->mna", eab, q1) - np.einsum("am,n->mna", eab, q2)
    # eps^{alpha mu nu b} q_b = eps_one(q)[alpha, mu, nu]
    e1_q2 = eps_one(q2).transpose(1, 2, 0)  # (mu, nu, alpha)
    e1_q1 = eps_one(q1).transpose(1, 2, 0)
    Ta2 = 0.5 * term1_p + 0.5 * (e1_q2 * q12 + e1_q1 * q22)
    Ts  = 0.5 * term1_m + 0.5 * (e1_q2 * q12 - e1_q1 * q22)
    return Ta1, Ta2, Ts

def F_A_VMD_isovector(q12, q22, C_a1, C_a2, C_s,
                      Mr=0.77511, Gr=0.1491, Mr1=1.465, Gr1=0.400, Mr2=1.720, Gr2=0.250):
    mr2  = Mr**2  - 1j * Mr  * Gr
    mr12 = Mr1**2 - 1j * Mr1 * Gr1
    mr22 = Mr2**2 - 1j * Mr2 * Gr2
    zeta = (mr22 - mr12)*(mr22 - mr2)*(mr12 - mr2) / (mr22*mr12*mr2*(mr22 - mr12 + mr2))
    denom_a = (q12 - mr2)*(q22 - mr2)*(q12 - mr12)*(q22 - mr12)*(q12 - mr22)*(q22 - mr22)
    denom_s = (q12 - mr2)*(q22 - mr2)*(q12 - mr12)*(q22 - mr12)
    Fa1 = C_a1 * zeta * mr2**2 * mr12**2 * mr22**2 * (q12 - q22) / denom_a
    Fa2 = C_a2 * zeta * mr2**2 * mr12**2 * mr22**2 * (q12 - q22) / denom_a
    Fs  = C_s  * mr2**2 * mr12**2 / denom_s
    return Fa1, Fa2, Fs

def F_A_rho_gamma(qk2, C_a1, C_a2, C_s, g_rg=4.96,
                  Mr=0.77511, Gr=0.1491, Mr1=1.465, Gr1=0.400, Mr2=1.720, Gr2=0.250):
    """Exact residue at q1^2 -> Mr^2 - i Mr Gr (amputating rho leg!)."""
    mr2  = Mr**2  - 1j * Mr  * Gr
    mr12 = Mr1**2 - 1j * Mr1 * Gr1
    mr22 = Mr2**2 - 1j * Mr2 * Gr2
    zeta = (mr22 - mr12)*(mr22 - mr2)*(mr12 - mr2) / (mr22*mr12*mr2*(mr22 - mr12 + mr2))
    # lim_{r2->mr2} (r2 - mr2) * (g_rg / Mr^2) * F(r2, qk2) (note M_rho^2 vs complex mr2!)
    fac = g_rg / mr2
    denom_a_res = (qk2 - mr2)*(mr2 - mr12)*(qk2 - mr12)*(mr2 - mr22)*(qk2 - mr22)
    denom_s_res = (qk2 - mr2)*(mr2 - mr12)*(qk2 - mr12)
    Fa1_r = fac * C_a1 * zeta * mr2**2 * mr12**2 * mr22**2 * (mr2 - qk2) / denom_a_res
    Fa2_r = fac * C_a2 * zeta * mr2**2 * mr12**2 * mr22**2 * (mr2 - qk2) / denom_a_res
    Fs_r  = fac * C_s  * mr2**2 * mr12**2 / denom_s_res
    return Fa1_r, Fa2_r, Fs_r

def H_axial(q1, q2, q3, pp, pm, M_A=1.2819, Gam_A=0.0227,
            C_a1=-0.16, C_a2=0.47, C_s=0.95, flavor_fac=1.0, g_rg=4.96, g_rpp=5.98):
    qs = [q1, q2, q3]
    P = pp + pm
    Jrho = rho_prop_current(pp, pm, g_rpp=g_rpp)
    Jrho_lo = lower(Jrho)
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qi, qj, qk = qs[i], qs[j], qs[k]
        K = qi + qj
        qi2, qj2, qk2 = dot(qi, qi), dot(qj, qj), dot(qk, qk)
        Ta1, Ta2, Ts = T_A_structures(qi, qj)
        Fa1, Fa2, Fs = F_A_VMD_isovector(qi2, qj2, C_a1, C_a2, C_s)
        V1 = (1j / M_A**2) * flavor_fac * (Fa1*Ta1 + Fa2*Ta2 + Fs*Ts)  # (mu_i, mu_j, alpha)
        # Spin-1 propagator: -i (g_{alpha alpha'} - K_alpha K_{alpha'}/M_A^2) / (K^2 - M_A^2 + i M_A Gam_A)
        Kl = lower(K)
        proj = (G_LO - np.einsum("a,b->ab", Kl, Kl) / M_A**2)
        prop_A = (-1j / (dot(K, K) - M_A**2 + 1j * M_A * Gam_A)) * proj
        # Vertex 2: A(K) -> rho0(P) + gamma*(-qk), i.e. incoming (-P, qk) into A
        Ta1_2, Ta2_2, Ts_2 = T_A_structures(-P, qk)
        Fa1_r, Fa2_r, Fs_r = F_A_rho_gamma(qk2, C_a1, C_a2, C_s, g_rg=g_rg)
        V2_t = (1j / M_A**2) * flavor_fac * (Fa1_r*Ta1_2 + Fa2_r*Ta2_2 + Fs_r*Ts_2)  # (sigma, mu_k, alpha')
        V2 = np.einsum("skb,s->kb", V2_t, Jrho_lo)  # (mu_k, alpha')
        contrib = np.einsum("ija,ab,kb->ijk", V1, prop_A, V2)
        T += contrib.transpose(np.argsort([i, j, k]))
    return T

# ==============================================================================
# 5. Neutral Tensor Pole T = f2(1270) (helicity-2 coupling, exact gauge invariance)
# ==============================================================================
def T_tensor_hel2(q1, q2):
    """Exact gauge-invariant helicity-2 tensor T^{mu nu; alpha beta}(q1, q2)."""
    q12 = dot(q1, q2)
    t = (q12 * (np.einsum("ma,nb->mnab", G, G) + np.einsum("mb,na->mnab", G, G))
         - np.einsum("m,a,nb->mnab", q2, q1, G) - np.einsum("m,b,na->mnab", q2, q1, G)
         - np.einsum("n,a,mb->mnab", q1, q2, G) - np.einsum("n,b,ma->mnab", q1, q2, G)
         + np.einsum("mn,a,b->mnab", G, q1, q2) + np.einsum("mn,b,a->mnab", G, q1, q2))
    return t

def spin2_proj(K, M_T):
    """Fierz-Pauli spin-2 projector P_{a b; c d} with lowered indices."""
    Kl = lower(K)
    gt = -G_LO + np.einsum("a,b->ab", Kl, Kl) / M_T**2
    return (0.5 * (np.einsum("ac,bd->abcd", gt, gt) + np.einsum("ad,bc->abcd", gt, gt))
            - (1.0/3.0) * np.einsum("ab,cd->abcd", gt, gt))

def H_tensor_rho(q1, q2, q3, pp, pm, M_T=1.2754, Gam_T=0.1866, g_Tgg=1.0, g_rg=4.96, g_rpp=5.98):
    qs = [q1, q2, q3]
    P = pp + pm
    Jrho = rho_prop_current(pp, pm, g_rpp=g_rpp)
    Jrho_lo = lower(Jrho)
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qi, qj, qk = qs[i], qs[j], qs[k]
        K = qi + qj
        qi2, qj2, qk2 = dot(qi, qi), dot(qj, qj), dot(qk, qk)
        F_ij = g_Tgg * vmd_rho(qi2) * vmd_rho(qj2)
        F_k  = g_Tgg * g_rg * vmd_rho(qk2)
        V1 = (1j / M_T) * F_ij * T_tensor_hel2(qi, qj)
        prop_T = (1j / (dot(K, K) - M_T**2 + 1j * M_T * Gam_T)) * spin2_proj(K, M_T)
        V2_t = (1j / M_T) * F_k * T_tensor_hel2(-P, qk)  # (s, k, c, d)
        V2 = np.einsum("skcd,s->kcd", V2_t, Jrho_lo)
        contrib = np.einsum("ijab,abcd,kcd->ijk", V1, prop_T, V2)
        T += contrib.transpose(np.argsort([i, j, k]))
    return T

def H_tensor_brem(q1, q2, q3, pp, pm, M_T=1.2754, Gam_T=0.1866, g_Tgg=1.0, g_Tpp=1.0, m_pi=0.13957039):
    qs = [q1, q2, q3]
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qi, qj, qk = qs[i], qs[j], qs[k]
        K = qi + qj
        qi2, qj2, qk2 = dot(qi, qi), dot(qj, qj), dot(qk, qk)
        F_ij = g_Tgg * vmd_rho(qi2) * vmd_rho(qj2)
        V1 = (1j / M_T) * F_ij * T_tensor_hel2(qi, qj)
        prop_T = (1j / (dot(K, K) - M_T**2 + 1j * M_T * Gam_T)) * spin2_proj(K, M_T)
        rl = lower(pp - pm)
        # Note: for qk != 0, (pp-pm) is NOT exact K -> need conserved (pp-qk-pm) for each leg!
        # Wait: spin-2 projector automatically projects out K_c, so any symmetric p_c p_d couples cleanly!
        # Check C-parity: (pp-pm)_c (pp-pm)_d is C-EVEN, times brem (C-ODD) = C-ODD!
        # And check Ward on qk:
        #   if we use (pp - qk - pm) on leg p+ and (pp - (pm - qk)) on leg p- -> wait!
        #   At the T-pi-pi vertex: r_+ = (pp - qk) - pm = pp - pm - qk, r_- = pp - (pm - qk) = pp - pm + qk!
        #   Using r_+, r_- makes the brem term NOT pull out T-prop identically unless we also add the T-pi-pi-gamma contact term!
        #   With the exact gauge-invariant derivative vertex (D_c pi+)(D_d pi-):
        #     T-pi-pi vertex = g_Tpp/M_T * p1_c p2_d (sym)
        #     T-pi-pi-gamma contact = +/- g_Tpp/M_T * (g_{c,k} p2_d + p1_c g_{d,k}) (sym)!
        #   Verify Ward on leg k!
        p1, p2 = pp, -pm  # incoming -pm, outgoing pp
        # leg 1 (qk radiated from pp): r1 = pp - qk, den1 = (pp-qk)^2 - m^2, v1 = 2pp - qk
        r1 = pp - qk
        r2 = pm - qk
        den1 = dot(r1, r1) - m_pi**2
        den2 = dot(r2, r2) - m_pi**2
        v_p = (2*pp - qk) / den1
        v_m = (-2*pm + qk) / den2
        # T-pi-pi vertex with momenta (k+, k-) outgoing: -(k+ - k-)_c (k+ - k-)_d
        S_p = np.einsum("c,d->cd", r1 - pm, r1 - pm)
        S_m = np.einsum("c,d->cd", pp - r2, pp - r2)
        # Contact from D_c pi+ D_d pi-: qk_k * contact = +(S_p - S_m)!
        # Check: S_p = (r - qk)(r - qk) = r^2 - (r qk + qk r) + qk qk
        #        S_m = (r + qk)(r + qk) = r^2 + (r qk + qk r) + qk qk
        #        S_p - S_m = -2 (r qk + qk r)!!
        # With qk . v_p = -1 and qk . v_m = +1:
        #   qk . (v_p S_p + v_m S_m) = -S_p + S_m = +2 (r qk + qk r)!
        # So contact = -2 (r_c g_{d k} + g_{c k} r_d) makes qk . (brem + contact) == 0 IDENTICALLY!!
        r = pp - pm
        rl = lower(r)
        S_pl = np.einsum("c,d->cd", lower(r1 - pm), lower(r1 - pm))
        S_ml = np.einsum("c,d->cd", lower(pp - r2), lower(pp - r2))
        # Note: index k is upper, indices c,d are lower -> delta^k_d = np.eye(4)[k, d]!
        EYE = np.eye(4)
        contact = -2.0 * (np.einsum("c,kd->kcd", rl, EYE) + np.einsum("d,kc->kcd", rl, EYE))
        V2_t = (g_Tpp / M_T) * vmd_rho(qk2) * (
            np.einsum("k,cd->kcd", v_p, S_pl) + np.einsum("k,cd->kcd", v_m, S_ml) + contact
        )
        contrib = np.einsum("ijab,abcd,kcd->ijk", V1, prop_T, V2_t)
        T += contrib.transpose(np.argsort([i, j, k]))
    return T

# ==============================================================================
# 6a. ChPT O(p^4) polarizability (L9+L10) + exact gauge-invariant a1^+- exchange!
# ==============================================================================
def H_chpt_pol(q1, q2, q3, pp, pm, c_pol=0.030204, m_pi=0.13957039, dress=True):
    """L_pol = -(c_pol/2) F_{mu nu} F^{mu nu} pi+ pi- (with c_pol = 2 e^2(L9+L10)/F_pi^2 = pi m_pi (alpha_pi - beta_pi))."""
    # Vertex pi+ pi- gamma_i(qi) gamma_j(qj): +2 i c_pol [(qi.qj) g^{ij} - qj^i qi^j] = +2 i c_pol T_S1(qi, qj)
    # Attach 3rd photon qk to pi+ or pi- via sQED! (Exact Ward on all 3 legs!)
    qs = [q1, q2, q3]
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qi, qj, qk = qs[i], qs[j], qs[k]
        den_p = dot(pp - qk, pp - qk) - m_pi**2
        den_m = dot(qk - pm, qk - pm) - m_pi**2
        brem = (2*pp - qk)/den_p + (-2*pm + qk)/den_m
        contrib = 1j * (2.0 * c_pol) * np.einsum("ij,k->ijk", T_S1(qi, qj), brem)
        T += contrib.transpose(np.argsort([i, j, k]))
    if dress:
        T *= vmd_rho(dot(q1, q1)) * vmd_rho(dot(q2, q2)) * vmd_rho(dot(q3, q3))
    return T

def H_a1_charged(q1, q2, q3, pp, pm, M_A=1.230, Gam_A=0.420, g_A=0.15, m_pi=0.13957039, dress=True):
    """
    Exact U(1)_em gauge-invariant charged a1^+- exchange derived from:
      L = -1/2 (a_{mu nu}^+)^* a^{mu nu +} + M_A^2 a_mu^- a^{mu +}
          + 2 g_A F_{mu nu} (D^mu a^{nu-} pi+ + D^mu a^{nu+} pi-)
    with a_{mu nu}^+- = D_mu a_nu^+- - D_nu a_mu^+-.
    In the limit M_A -> inf, matches H_chpt_pol with c_pol = 4 g_A^2 / M_A^2!
    """
    mA2 = M_A**2 - 1j * M_A * Gam_A

    def V1(q, k):
        return -2j * g_A * T_S1(q, k)

    def Vc_p(qi, qj):
        # qj_n * Vc_p^{m n a}(qi, qj) = -2j * g_A * T_S1^{m a}(qi, qj) = V1(qi, qj)
        t1 = np.einsum("n,ma->mna", qi, G) - np.einsum("a,mn->mna", qi, G)
        t2 = np.einsum("m,na->mna", qj, G) - np.einsum("a,mn->mna", qj, G)
        return -2j * g_A * (t1 + t2)

    def V_aag(k_in, k_out):
        return -1j * (
            np.einsum("ab,r->rab", G, k_in + k_out)
            - np.einsum("b,ar->rab", k_in, G)
            - np.einsum("a,br->rab", k_out, G)
        )

    def a1_prop(k):
        Kl = lower(k)
        return (-1j / (dot(k, k) - mA2)) * (G_LO - np.einsum("a,b->ab", Kl, Kl) / mA2)

    qs = [q1, q2, q3]
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for a, b, c in itertools.permutations(range(3)):
        qa, qb, qc = qs[a], qs[b], qs[c]
        # A1 post: pi+(-pm) ->[qa]-> a1+(ka) ->[qb]-> pi+(pp-qc) ->[qc]-> pp
        ka = qa - pm
        pm1 = pp - qc
        c1 = (np.einsum("ia,ab,jb,k->ijk", V1(qa, -ka), a1_prop(ka), V1(qb, ka), -1j * (2*pp - qc))
              * (1j / (dot(pm1, pm1) - m_pi**2)))
        T += c1.transpose(np.argsort([a, b, c]))
        # A1 pre: pi+(-pm) ->[qc]-> pi+(qc-pm) ->[qa]-> a1+(ka2) ->[qb]-> pp
        pm2 = qc - pm
        ka2 = pp - qb
        c2 = (np.einsum("k,ia,ab,jb->kij", -1j * (-2*pm + qc), V1(qa, -ka2), a1_prop(ka2), V1(qb, ka2))
              * (1j / (dot(pm2, pm2) - m_pi**2)))
        T += c2.transpose(np.argsort([c, a, b]))
        # A2: photon qb on a1+ line (sign -1 gives q2.(A2) = tk1 - tk2, cancels A1+A3!)
        k1 = qa - pm
        k2 = pp - qc
        c3 = -np.einsum("ia,ac,jcd,db,kb->ijk", V1(qa, -k1), a1_prop(k1), V_aag(k1, k2), a1_prop(k2), V1(qc, k2))
        T += c3.transpose(np.argsort([a, b, c]))
    for a, b, c in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qa, qb, qc = qs[a], qs[b], qs[c]
        # A3 pre: (-pm) ->[Vc(qa, qb)]-> a1+(k1) ->[qc]-> pp  (sign +1 cancels A1 pre!)
        k1 = pp - qc
        c4 = +np.einsum("ija,ab,kb->ijk", Vc_p(qa, qb), a1_prop(k1), V1(qc, k1))
        T += c4.transpose(np.argsort([a, b, c]))
        # A3 post: (-pm) ->[qc]-> a1+(k2) ->[Vc(qa, qb)]-> pp  (sign -1 cancels A1 post!)
        k2 = qc - pm
        c5 = -np.einsum("ka,ab,ijb->kij", V1(qc, -k2), a1_prop(k2), Vc_p(qa, qb))
        T += c5.transpose(np.argsort([c, a, b]))
    # Overall sign: match H_chpt_pol for M_A -> inf! (Factor 1j*c_pol vs -(-2j g_A)^2 (-1j / (-M_A^2)) = +4i g_A^2 / M_A^2 -> verify!)
    if dress:
        T *= vmd_rho(dot(q1, q1)) * vmd_rho(dot(q2, q2)) * vmd_rho(dot(q3, q3))
    return T

# ==============================================================================
# 6c. Charged rho^+- anomalous exchange (gamma pi^+- -> rho^+- -> gamma pi^+-)
# ==============================================================================
def H_rho_charged(q1, q2, q3, pp, pm, M_V=0.77511, Gam_V=0.1491, g_rpg=0.72, m_pi=0.13957039, dress=True):
    """
    Exact U(1)_em gauge-invariant charged rho^+- exchange derived from:
      L = -1/2 (rho_{mu nu}^+)^* rho^{mu nu +} + M_V^2 rho_mu^- rho^{mu +}
          + (g_rpg/2) eps^{mu nu alpha beta} F_{mu nu} (rho_{alpha beta}^- pi+ + rho_{alpha beta}^+ pi-)
    with rho_{alpha beta}^+- = D_alpha rho_beta^+- - D_beta rho_alpha^+-.
    Isospin forces omega(782) dominance on each photon leg!
    """
    mV2 = M_V**2 - 1j * M_V * Gam_V

    def V1(q, k):
        # eps^{r a b g} q_b k_g (automatically transverse in BOTH q and k!)
        return -1j * g_rpg * eps_ab(q, k)

    def Vc_p(qi, qj):
        # qj_n * Vc_p^{m n a}(qi, qj) = -1j * g_rpg * eps^{m a b g} qi_b qj_g = V1(qi, qj)^{m a}!
        # eps^{m a b n} qi_b => eps_one(qi) has (m, a, n) -> transpose (0, 2, 1) gives (m, n, a)!
        t1 = eps_one(qi).transpose(0, 2, 1)  # (mu_i, mu_j, alpha) -> check sign!
        # Check qj_n * eps^{m a n b} qi_b = -eps^{m a b n} qi_b qj_n = -eps_ab(qi, qj)^{m a}
        # In eps_one(qi)[m, a, n] = eps^{m a n b} qi_b, so -eps_one(qi).transpose(0,2,1) gives +eps_ab(qi, qj)!
        t1 = -eps_one(qi).transpose(0, 2, 1)
        t2 = -eps_one(qj).transpose(1, 2, 0)  # wait: swap (i<->j): eps^{n a m b} qj_b = eps_one(qj)[n, a, m] -> transpose (2, 0, 1) gives (m, n, a)!
        t2 = -eps_one(qj).transpose(2, 0, 1)
        return -1j * g_rpg * (t1 + t2)

    def V_vvg(k_in, k_out):
        return -1j * (
            np.einsum("ab,r->rab", G, k_in + k_out)
            - np.einsum("b,ar->rab", k_in, G)
            - np.einsum("a,br->rab", k_out, G)
        )

    def v_prop(k):
        Kl = lower(k)
        return (-1j / (dot(k, k) - mV2)) * (G_LO - np.einsum("a,b->ab", Kl, Kl) / mV2)

    qs = [q1, q2, q3]
    T = np.zeros((4, 4, 4), dtype=np.complex128)
    for a, b, c in itertools.permutations(range(3)):
        qa, qb, qc = qs[a], qs[b], qs[c]
        ka = qa - pm
        pm1 = pp - qc
        c1 = (np.einsum("ia,ab,jb,k->ijk", V1(qa, -ka), v_prop(ka), V1(qb, ka), -1j * (2*pp - qc))
              * (1j / (dot(pm1, pm1) - m_pi**2)))
        T += c1.transpose(np.argsort([a, b, c]))
        pm2 = qc - pm
        ka2 = pp - qb
        c2 = (np.einsum("k,ia,ab,jb->kij", -1j * (-2*pm + qc), V1(qa, -ka2), v_prop(ka2), V1(qb, ka2))
              * (1j / (dot(pm2, pm2) - m_pi**2)))
        T += c2.transpose(np.argsort([c, a, b]))
        k1 = qa - pm
        k2 = pp - qc
        c3 = -np.einsum("ia,ac,jcd,db,kb->ijk", V1(qa, -k1), v_prop(k1), V_vvg(k1, k2), v_prop(k2), V1(qc, k2))
        T += c3.transpose(np.argsort([a, b, c]))
    for a, b, c in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        qa, qb, qc = qs[a], qs[b], qs[c]
        k1 = pp - qc
        c4 = +np.einsum("ija,ab,kb->ijk", Vc_p(qa, qb), v_prop(k1), V1(qc, k1))
        T += c4.transpose(np.argsort([a, b, c]))
        k2 = qc - pm
        c5 = -np.einsum("ka,ab,ijb->kij", V1(qc, -k2), v_prop(k2), Vc_p(qa, qb))
        T += c5.transpose(np.argsort([c, a, b]))
    if dress:
        T *= vmd_omega(dot(q1, q1)) * vmd_omega(dot(q2, q2)) * vmd_omega(dot(q3, q3))
    return T

# ==============================================================================
# 7. Direct P-wave pi-loop (Euler-Heisenberg low-energy limit) -> rho0 -> pi+pi-
# ==============================================================================
def H_pibox_eh_rho(q1, q2, q3, pp, pm, m_pi=0.13957039, g_rg=4.96, g_rpp=5.98, dress=True):
    """
    Low-energy Euler-Heisenberg scalar-QED charged-pion loop:
      L_EH = (alpha^2 / (1440 m_pi^4)) [ 7 (F_{ab} F^{ab})^2 + (F_{ab} F~^{ab})^2 ]
    with one photon replaced by rho0 via VMD (1/e -> g_rg -> rho -> pi+pi-).
    Returns coefficient stripped of e^3.
    """
    alpha_em = 1.0 / 137.03599908
    # Since e^3 is stripped and alpha^2 = e^4 / (16 pi^2), factor = e / (16 pi^2) * ... times g_rg/e = g_rg / (16 pi^2)!
    # F_a(mu, alpha) = -i (q_a,mu g_a,alpha - q_a,alpha g_a,mu)
    # Build the 4-leg tensor from all 3 pairings of (q1, q2, q3, q4=-P):
    P = pp + pm
    q4 = -P
    qs = [q1, q2, q3, q4]
    # Note: for two legs (a, b):
    #   S_{ab}^{mu_a mu_b} = F_a^{alpha beta} F_{b, alpha beta} = -2 T_{S1}^{mu_a mu_b}(qa, qb)  (check sign!)
    #   P_{ab}^{mu_a mu_b} = F_a^{alpha beta} F~_{b, alpha beta} = -2 eps^{mu_a mu_b alpha beta} qa_alpha qb_beta
    # Sum over the 3 partitions (ab)(cd) with symmetry factor 8 for (F^2)^2 and (F F~)^2:
    #   d^4/dA1 dA2 dA3 dA4 [ (F^2)^2 ] = 8 * [ S12 S34 + S13 S24 + S14 S23 ]
    #   (where S_ab = 2 * [(qa.qb) g^{ab} - qb^a qa^b] with (-i)^2 = -1, squared = +1!)
    #   So 8 * (-2)*(-2) = 32 * [ T_S1(1,2) T_S1(3,4) + perm ]!
    #   And for (F F~)^2: F~^{ab} = (1/2) eps^{abgd} F_{gd}, so F1.F~2 = -2 eps^{1 2 a b} q1_a q2_b,
    #   squared = 8 * 4 = 32 * [ eps(1,2) eps(3,4) + perm ]!
    #   Check: c_EH = (g_rg / (16 pi^2 * 1440 * m_pi^4)) * 32 = g_rg / (720 pi^2 m_pi^4)
    c_eh = g_rg / (720.0 * np.pi**2 * m_pi**4)
    T4 = np.zeros((4, 4, 4, 4), dtype=np.complex128)
    for (i, j, k, l) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        Sij = T_S1(qs[i], qs[j])
        Skl = T_S1(qs[k], qs[l])
        Pij = eps_ab(qs[i], qs[j])
        Pkl = eps_ab(qs[k], qs[l])
        perm = np.argsort([i, j, k, l])
        term = 7.0 * np.einsum("ij,kl->ijkl", Sij, Skl) + 1.0 * np.einsum("ij,kl->ijkl", Pij, Pkl)
        T4 += term.transpose(perm)
    Jrho = rho_prop_current(pp, pm, g_rpp=g_rpp)
    H = 1j * c_eh * np.einsum("ijks,s->ijk", T4, lower(Jrho))
    if dress:
        H *= vmd_rho(dot(q1, q1)) * vmd_rho(dot(q2, q2)) * vmd_rho(dot(q3, q3))
    return H

def check_amplitude(name, fn, q1, q2, q3, pp, pm):
    H = fn(q1, q2, q3, pp, pm)
    norm = np.max(np.abs(H))
    w1 = np.max(np.abs(np.einsum("i,ijk->jk", lower(q1), H))) / norm
    w2 = np.max(np.abs(np.einsum("j,ijk->ik", lower(q2), H))) / norm
    w3 = np.max(np.abs(np.einsum("k,ijk->ij", lower(q3), H))) / norm
    # Bose symmetry: swap (q1, mu1) <-> (q2, mu2) and (q2, mu2) <-> (q3, mu3)
    H12 = fn(q2, q1, q3, pp, pm).transpose(1, 0, 2)
    H23 = fn(q1, q3, q2, pp, pm).transpose(0, 2, 1)
    b12 = np.max(np.abs(H - H12)) / norm
    b23 = np.max(np.abs(H - H23)) / norm
    # C-parity: swap p+ <-> p- should give -H
    Hc = fn(q1, q2, q3, pm, pp)
    cp = np.max(np.abs(H + Hc)) / norm
    print(f"{name:18s} | norm={norm:.3e} | W1={w1:.1e} W2={w2:.1e} W3={w3:.1e} | B12={b12:.1e} B23={b23:.1e} | C(-1)={cp:.1e}")

q1, q2, q3, pp, pm = rand_kinematics(seed=7, q3_onshell=False)
print("=== Off-shell test (q1^2, q2^2, q3^2 all != 0) ===")
check_amplitude("1. FsQED",        H_fsqed,        q1, q2, q3, pp, pm)
check_amplitude("2. P (pi0)",      H_pseudoscalar, q1, q2, q3, pp, pm)
check_amplitude("3a. S->rho g",    H_scalar_rho,   q1, q2, q3, pp, pm)
check_amplitude("3a'. f0(500) SND", lambda a,b,c,d,e: H_scalar_rho(a,b,c,d,e, M_S=0.45, Gam_S=0.50, F1_0=0.3005, g_Srg=0.78671), q1, q2, q3, pp, pm)
check_amplitude("3b. S brem",      H_scalar_brem,  q1, q2, q3, pp, pm)
check_amplitude("4. A (f1)",       H_axial,        q1, q2, q3, pp, pm)
check_amplitude("5a. T->rho g",    H_tensor_rho,   q1, q2, q3, pp, pm)
check_amplitude("5b. T brem",      H_tensor_brem,  q1, q2, q3, pp, pm)
check_amplitude("6a. ChPT pol",    H_chpt_pol,     q1, q2, q3, pp, pm)
check_amplitude("6b. a1+- RChT",   H_a1_charged,   q1, q2, q3, pp, pm)
check_amplitude("6c. rho+- RChT",  H_rho_charged,  q1, q2, q3, pp, pm)
check_amplitude("7. pi-box->rho",  H_pibox_eh_rho, q1, q2, q3, pp, pm)

print("\n=== UV decoupling check: a1+- RChT (M_A -> inf) vs ChPT pol ===")
for MA in [10.0, 100.0, 1000.0]:
    gA = 0.5 * MA * np.sqrt(0.030204)  # c_pol = 4 g_A^2 / M_A^2
    Ha = H_a1_charged(q1, q2, q3, pp, pm, M_A=MA, Gam_A=0.0, g_A=gA, dress=False)
    Hc = H_chpt_pol(q1, q2, q3, pp, pm, c_pol=0.030204, dress=False)
    ratio = Ha[0, 1, 2] / Hc[0, 1, 2]
    diff = np.max(np.abs(Ha - ratio * Hc)) / np.max(np.abs(Hc))
    print(f"  M_A={MA:6.0f} GeV: Ha/Hc={ratio.real:+.6f}{ratio.imag:+.2e}j, shape_rel_diff={diff:.2e}")

print("\n=== Landau-Yang check for A (f1) when q1^2=q2^2=0 ===")
q10 = np.array([0.4, 0.0, 0.0, 0.4])
q20 = np.array([0.4, 0.0, 0.0, -0.4])
e1 = np.array([0.0, 1.0, 1j, 0.0]) / np.sqrt(2)
e2 = np.array([0.0, 1.0, -1j, 0.0]) / np.sqrt(2)
Ta1, Ta2, Ts = T_A_structures(q10, q20)
Fa1, Fa2, Fs = F_A_VMD_isovector(0.0, 0.0, -0.16, 0.47, 0.95)
amp_ly = np.einsum("mna,m,n->a", Fa1*Ta1 + Fa2*Ta2 + Fs*Ts, lower(e1), lower(e2))
print("  |A -> gamma(0) gamma(0)| =", np.linalg.norm(amp_ly), "(exact 0 expected!)")

print("\n=== Low's soft-photon scaling q3 -> 0 (q3^2 = 0) ===")
for eps in [1e-1, 1e-2, 1e-3, 1e-4]:
    qs1, qs2, qs3, psp, psm = rand_kinematics(seed=11, q3_onshell=True, soft_scale=eps)
    vals = {
        "FsQED": np.max(np.abs(H_fsqed(qs1, qs2, qs3, psp, psm))),
        "pi0": np.max(np.abs(H_pseudoscalar(qs1, qs2, qs3, psp, psm))),
        "S_rho": np.max(np.abs(H_scalar_rho(qs1, qs2, qs3, psp, psm))),
        "S_brem": np.max(np.abs(H_scalar_brem(qs1, qs2, qs3, psp, psm))),
        "A_f1": np.max(np.abs(H_axial(qs1, qs2, qs3, psp, psm))),
        "T_rho": np.max(np.abs(H_tensor_rho(qs1, qs2, qs3, psp, psm))),
        "ChPT": np.max(np.abs(H_chpt_pol(qs1, qs2, qs3, psp, psm))),
        "a1+-": np.max(np.abs(H_a1_charged(qs1, qs2, qs3, psp, psm))),
    }
    print(f"  E3={eps:.0e}: " + " ".join(f"{k}={v:.2e}" for k, v in vals.items()))
