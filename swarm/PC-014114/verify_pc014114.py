#!/usr/bin/env python3
"""High-precision verification suite for PC-014114:
Compares the coupled-DSSYK OTOC crossing kernel (Narovlansky-Verlinde 2310.16994,
Narovlansky 2506.02109, Berkooz et al. 1811.02584) against the SL(2,C) 6j de Sitter
crossing kernel (Kim-Marini-Tietto-Verlinde-Xu 2612.04480).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014114/verify_pc014114.py
"""
import json
import math
import os
import mpmath as mp
import numpy as np
from scipy import special

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
results = {}

# ---------------------------------------------------------------------------
# Common special functions
# ---------------------------------------------------------------------------
def sl2c_vp(s1, s2, s3, s4, s, sp):
    v = [1j*(s1+s2+s), 1j*(s2+s3+sp), 1j*(s3+s4+s), 1j*(s1+s4+sp)]
    p = [1j*(s1+s2+s3+s4), 1j*(s1+s3+s+sp), 1j*(s2+s4+s+sp), mp.mpc(0)]
    return v, p

def sl2c_V_corrected(a, b, c):
    # Continuous (branch-cut-free!) phase factor matching 2612.04480 Eq. (91) (\label{my vertex q def}):
    # for real s, (i*sigma*s)^* = -i*sigma*s, so denominator is 1/2 - x = 1/2 - i*sigma*s^* (correct as printed in 2612.04480).
    lg = mp.mpc(0)
    for sa in (1, -1):
        for sb in (1, -1):
            for sc in (1, -1):
                if sa*sb*sc == -1:
                    x = 1j*(sa*a + sb*b + sc*c)
                    lg += mp.mpf('0.5') * (mp.loggamma(mp.mpf('0.5') + x) - mp.loggamma(mp.mpf('0.5') - x))
    return mp.exp(lg)

def sl2c_S_residues(p, v):
    tot = mp.mpc(0)
    for r in range(4):
        vr = v[r]
        Rr = mp.mpc(1)
        for j in range(4):
            if j != r:
                Rr *= mp.gamma(v[j] - vr) / mp.gamma(1 - v[j] + vr)
            Rr *= mp.gamma(mp.mpf('0.5') - p[j] + vr) / mp.gamma(mp.mpf('0.5') + p[j] - vr)
        a_params = [mp.mpf('0.5') - p[j] + vr for j in range(4)]
        b_params = [1 - v[j] + vr for j in range(4) if j != r]
        F = mp.hyper(a_params, b_params, 1, maxterms=4000)
        tot += Rr * F * F
    return mp.pi**3 * tot

def sl2c_6j(s1, s2, s3, s4, s, sp):
    v, p = sl2c_vp(s1, s2, s3, s4, s, sp)
    V = (sl2c_V_corrected(s1, s2, s) * sl2c_V_corrected(s2, s3, sp)
         * sl2c_V_corrected(s3, s4, s) * sl2c_V_corrected(s4, s1, sp))
    return V * sl2c_S_residues(p, v)

def sl2r_6j_unitary(s1, s2, s3, s4, s, sp):
    # Exact SL(2,R) 6j (q -> 1 limit of Berkooz et al. 1811.02584 / Narovlansky 2506.02109 App. D)
    # normalized so |6j_R|^2 is the coupled-DSSYK crossing kernel for vertices (s1,s2,s),(s2,s3,sp),(s3,s4,s),(s4,s1,sp)
    # with D1 = 1/2 + i*sp, D2 = 1/2 + i*s.
    D1 = mp.mpf('0.5') + 1j*sp
    D2 = mp.mpf('0.5') + 1j*s
    g = mp.gamma
    pref = -(g(D1+1j*(-s2+s3))*g(D1+1j*(-s2-s3))*g(D1+1j*(s2-s3))/g(D1+1j*(s3-s2)))
    pref *= g(D1+1j*(s1+s4))*g(D1+1j*(s1-s4))
    pref *= g(D2+1j*(-s1+s2))*g(D2+1j*(-s1-s2))
    pref *= g(D2+1j*(s3+s4))*g(D2+1j*(s3-s4))
    pref /= (g(2*D1)*g(2*D2))
    def integ(t):
        u = mp.mpf('0.25') + 1j*t
        num = (g(-u+D2+1j*(s4-s3))*g(-u+D1+1j*(s4-s1))
               *g(u+1j*(s1+s3-s2-s4))*g(u)*g(u-2j*s4)*g(u+1j*(s1+s2+s3-s4)))
        den = g(u+D1+1j*(s1-s4))*g(u+D2+1j*(s3-s4))
        return num / den
    val = mp.quad(integ, [-mp.inf, -12, -3, 0, 3, 12, mp.inf]) / (2*mp.pi)
    def g4v(a, b, D):
        return g(D+1j*(a+b))*g(D+1j*(a-b))*g(D+1j*(-a+b))*g(D+1j*(-a-b))
    norm_1 = mp.sqrt(g4v(s1, s2, D2)*g4v(s2, s3, D1)*g4v(s3, s4, D2)*g4v(s4, s1, D1))
    return pref * val / norm_1

def psi_s_mp(Q, s):
    g = mp.gamma
    return g(1 - 1j*Q)**2 * g(1 - 1j*Q + 2j*s) * g(1 - 1j*Q - 2j*s) / g(2 - 2j*Q)

def rho_mp(s):
    return 1 / (mp.gamma(1 + 2j*s) * mp.gamma(1 - 2j*s))

# ---------------------------------------------------------------------------
# TABLE 1: Exact SL(2,C) 6j symmetry checks (40 dps)
# ---------------------------------------------------------------------------
print("=== TABLE 1: Exact SL(2,C) 6j symmetries (40 dps) ===")
mp.mp.dps = 40
args0 = [mp.mpf(x) for x in ('0.4', '0.7', '1.1', '0.9', '0.6', '0.3')]
c_base = sl2c_6j(*args0)
c_sh1 = sl2c_6j(-args0[0], *args0[1:])
c_sh14 = sl2c_6j(-args0[0], args0[1], args0[2], -args0[3], args0[4], args0[5])
c_tet = sl2c_6j(args0[1], args0[2], args0[3], args0[0], args0[5], args0[4])
ssum = sum(args0[:4]) / 2
c_reg = sl2c_6j(ssum-args0[0], ssum-args0[1], ssum-args0[2], ssum-args0[3], args0[4], args0[5])
w_base = sl2r_6j_unitary(*args0)
w_tet = sl2r_6j_unitary(args0[1], args0[2], args0[3], args0[0], args0[5], args0[4])
w_conj = sl2r_6j_unitary(args0[0], args0[1], args0[2], args0[3], -args0[4], -args0[5])

t1 = {
    "sl2c_base_re": mp.nstr(c_base.real, 25),
    "sl2c_base_im": mp.nstr(c_base.imag, 6),
    "sl2c_shadow1_diff": mp.nstr(abs(c_base - c_sh1), 6),
    "sl2c_shadow14_diff": mp.nstr(abs(c_base - c_sh14), 6),
    "sl2c_tetra_diff": mp.nstr(abs(c_base - c_tet), 6),
    "sl2c_regge_diff": mp.nstr(abs(c_base - c_reg), 6),
    "sl2r_tet_diff": mp.nstr(abs(w_base - w_tet), 6),
    "sl2r_conj_diff": mp.nstr(abs(w_conj - mp.conj(w_base)), 6),
}
for k, v in t1.items():
    print(f"  {k}: {v}")
results["table1_symmetries"] = t1

# Also check SL(2,C) 6j heavy-observer limit vs Eq. (106) of 2612.04480 (note overall sign!)
mp.mp.dps = 30
def sl2c_heavy_check(M, e1, e2, e3, e4, s, sp):
    s1, s2, s3, s4 = -(M+e1), M+e2, M+e3, -(M+e4)
    v, p = sl2c_vp(s1, s2, s3, s4, s, sp)
    def g8(a, b, c):
        pr = mp.mpc(1)
        for sa in (1,-1):
            for sb in (1,-1):
                for sc in (1,-1):
                    pr *= mp.gamma(mp.mpf('0.5') + 1j*(sa*a + sb*b + sc*c))
        return pr
    pref = mp.sqrt(g8(s1,s2,s)*g8(s2,s3,sp)*g8(s3,s4,s)*g8(s4,s1,sp))
    for x in (s1,s2,s3,s4,s,sp):
        pref *= rho_mp(x)
    # Leading r=0,2 terms (4F3 -> 1)
    S_r02 = mp.mpc(0)
    for r in (0, 2):
        vr = v[r]
        Rr = mp.mpc(1)
        for j in range(4):
            if j != r:
                Rr *= mp.gamma(v[j]-vr)/mp.gamma(1-v[j]+vr)
            Rr *= mp.gamma(mp.mpf('0.5')-p[j]+vr)/mp.gamma(mp.mpf('0.5')+p[j]-vr)
        S_r02 += Rr
    S_r02 *= mp.pi**3
    V = (sl2c_V_corrected(s1,s2,s)*sl2c_V_corrected(s2,s3,sp)
         *sl2c_V_corrected(s3,s4,s)*sl2c_V_corrected(s4,s1,sp))
    Q = e1 - e2 + e3 - e4
    def g4(a, b): return mp.gamma(a+1j*b)*mp.gamma(a-1j*b)
    Psi_s = g4(mp.mpf('0.5')+1j*(e2-e1), s) * g4(mp.mpf('0.5')+1j*(e4-e3), s)
    Psi_t = g4(mp.mpf('0.5')+1j*(e1-e4), sp) * g4(mp.mpf('0.5')+1j*(e3-e2), sp)
    S_pos = (2*M)**(2j*Q) * mp.gamma(1j*Q) / mp.gamma(1-1j*Q)
    S_neg = (2*M)**(-2j*Q) * mp.gamma(-1j*Q) / mp.gamma(1+1j*Q)
    N = mp.pi**3 * rho_mp(s) * rho_mp(sp) / (64 * M**6)
    A_hv = N * (S_pos * Psi_s * mp.conj(Psi_t) + S_neg * mp.conj(Psi_s) * Psi_t)
    A_r02 = pref * V * S_r02
    return A_hv.real, (A_r02 / A_hv)

print("\n  Heavy-observer r=0,2 vs 2612.04480 Eq. (106) (with Psi_s * Psi_t^*):")
t1_hv = []
for M in [10, 20, 30, 40, 80]:
    a_hv, rat = sl2c_heavy_check(mp.mpf(M), mp.mpf('0.3'), mp.mpf('-0.1'), mp.mpf('0.2'), mp.mpf('-0.4'), mp.mpf('0.8'), mp.mpf('0.5'))
    t1_hv.append({"M": M, "A_hv": mp.nstr(a_hv, 10), "ratio_re": mp.nstr(rat.real, 10), "ratio_im": mp.nstr(rat.imag, 6)})
    print(f"    M={M:2d}: A_hv={mp.nstr(a_hv, 8):>14}, A_r02/A_hv=({mp.nstr(rat.real, 10)}, {mp.nstr(rat.imag, 6)}j)")
results["table1_heavy_limit_check"] = t1_hv

# ---------------------------------------------------------------------------
# TABLE 2: Exact finite-s_i comparison: |6j_SL(2,R)|^2 vs 6j_SL(2,C) (25 dps)
# ---------------------------------------------------------------------------
print("\n=== TABLE 2: Exact finite-s_i comparison: |6j_SL(2,R)|^2 vs 6j_SL(2,C) ===")
mp.mp.dps = 25
cases = [
    ('0.4', '0.7', '1.1', '0.9', '0.6', '0.3'),
    ('0.4', '0.7', '1.1', '0.9', '0.6', '0.75'),
    ('0.4', '0.7', '1.1', '0.9', '0.6', '2.1'),
    ('0.4', '0.7', '1.1', '0.9', '0.6', '2.4'),
    ('0.4', '0.7', '1.1', '0.9', '0.6', '3.0'),
    ('0.2', '0.5', '0.8', '1.3', '0.4', '0.95'),
    ('1.0', '1.2', '0.7', '0.5', '0.3', '0.75'),
    ('0.3', '0.8', '1.5', '0.6', '1.1', '0.45'),
    ('0.5', '0.9', '1.3', '0.7', '0.2', '0.85'),
]
t2 = []
for c in cases:
    args = [mp.mpf(x) for x in c]
    wR = sl2r_6j_unitary(*args)
    vC = sl2c_6j(*args).real
    r2 = abs(wR)**2
    row = {
        "params": list(c),
        "K_cDSSYK_JT": mp.nstr(r2, 14),
        "sixj_SL2C": mp.nstr(vC, 14),
        "ratio": mp.nstr(r2 / vC, 12),
    }
    t2.append(row)
    print(f"  {c}: |6j_R|^2={mp.nstr(r2,12):>15}, 6j_C={mp.nstr(vC,12):>15}, ratio={mp.nstr(r2/vC,10):>13}")
results["table2_exact_6j_comparison"] = t2

# Check also exact sign reversal of A_OTOC^{SL(2,C)} in heavy-observer limit vs strictly positive |A_1copy|^2!
t2_sign = []
e1,e2,e3,e4,sh,sph = [mp.mpf(x) for x in ('0.3','-0.1','0.2','-0.4','0.8','0.5')]
Qh = e1 - e2 + e3 - e4
def g4mp(a, b): return mp.gamma(a+1j*b)*mp.gamma(a-1j*b)
Psi_s_h = g4mp(mp.mpf('0.5')+1j*(e2-e1), sh) * g4mp(mp.mpf('0.5')+1j*(e4-e3), sh)
Psi_t_h = g4mp(mp.mpf('0.5')+1j*(e1-e4), sph) * g4mp(mp.mpf('0.5')+1j*(e3-e2), sph)
for M in [10, 20, 30, 50, 100]:
    Mm = mp.mpf(M)
    Sp_c = (2*Mm)**(2j*Qh) * mp.gamma(1j*Qh) / mp.gamma(1-1j*Qh)
    Sn_c = (2*Mm)**(-2j*Qh) * mp.gamma(-1j*Qh) / mp.gamma(1+1j*Qh)
    N_h = mp.pi**3 * rho_mp(sh) * rho_mp(sph) / (64 * Mm**6)
    a_c = (N_h * (Sp_c * Psi_s_h * mp.conj(Psi_t_h) + Sn_c * mp.conj(Psi_s_h) * Psi_t_h)).real
    # Coupled DSSYK heavy-observer limit (same normalization scale M^{-6}): |S_1 * Psi_1 + S_1^* * Psi_1^*|^2
    # Wait: S_1 = (2M)^{iQ} Gamma(iQ)
    z1 = (2*Mm)**(1j*Qh) * mp.gamma(1j*Qh) * (mp.gamma(mp.mpf('0.5')+1j*sh+1j*(e2-e1))*mp.gamma(mp.mpf('0.5')+1j*sh+1j*(e4-e3))*mp.gamma(mp.mpf('0.5')+1j*sph+1j*(e1-e4))*mp.gamma(mp.mpf('0.5')+1j*sph+1j*(e3-e2)))
    z2 = (2*Mm)**(-1j*Qh) * mp.gamma(-1j*Qh) * (mp.gamma(mp.mpf('0.5')+1j*sh-1j*(e2-e1))*mp.gamma(mp.mpf('0.5')+1j*sh-1j*(e4-e3))*mp.gamma(mp.mpf('0.5')+1j*sph-1j*(e1-e4))*mp.gamma(mp.mpf('0.5')+1j*sph-1j*(e3-e2)))
    # Check signs: z1_star = (2M)^{-iQ} Gamma(-iQ) * (1/2 - is - i(e2-e1))... which is z2(1-D)! So A_cdssyk = |z1 + z2|^2 >= 0!
    a_dss = abs(z1 + z2)**2
    t2_sign.append({"M": M, "A_SL2C_heavy": mp.nstr(a_c, 10), "K_cDSSYK_heavy_unnorm": mp.nstr(a_dss, 10)})
    print(f"  heavy sign check M={M:3d}: A_SL2C={mp.nstr(a_c, 8):>14}, |z1+z2|^2={mp.nstr(a_dss, 10):>14}")
results["table2_heavy_sign_check"] = t2_sign

# ---------------------------------------------------------------------------
# TABLE 3: Non-unitarity of K_cDSSYK_JT = |6j_SL(2,R)|^2 with convergence check
# ---------------------------------------------------------------------------
print("\n=== TABLE 3: Non-unitarity of K_cDSSYK_JT = |6j_R|^2 (off-diagonal overlap, s4 != s4') ===")
def sl2r_6j_np(s1, s2, s3, s4, s, sp):
    D1 = 0.5 + 1j*sp
    D2 = 0.5 + 1j*s
    g = special.gamma
    pref = -(g(D1+1j*(-s2+s3))*g(D1+1j*(-s2-s3))*g(D1+1j*(s2-s3))/g(D1+1j*(s3-s2)))
    pref *= g(D1+1j*(s1+s4))*g(D1+1j*(s1-s4))
    pref *= g(D2+1j*(-s1+s2))*g(D2+1j*(-s1-s2))
    pref *= g(D2+1j*(s3+s4))*g(D2+1j*(s3-s4))
    pref /= (g(2*D1)*g(2*D2))
    ts = np.linspace(-10, 10, 401)
    u = 0.25 + 1j*ts
    num = (g(-u+D2+1j*(s4-s3))*g(-u+D1+1j*(s4-s1))
           *g(u+1j*(s1+s3-s2-s4))*g(u)*g(u-2j*s4)*g(u+1j*(s1+s2+s3-s4)))
    den = g(u+D1+1j*(s1-s4))*g(u+D2+1j*(s3-s4))
    val = np.trapezoid(num / den, ts) / (2*np.pi)
    def g4v(a, b, D):
        return g(D+1j*(a+b))*g(D+1j*(a-b))*g(D+1j*(-a+b))*g(D+1j*(-a-b))
    norm_1 = np.sqrt(g4v(s1, s2, D2)*g4v(s2, s3, D1)*g4v(s3, s4, D2)*g4v(s4, s1, D1))
    return pref * val / norm_1

s1, s3, sm, spm, s4a, s4b = 0.4, 1.1, 0.6, 0.3, 0.9, 1.4
t3 = []
for (s2_max, N) in [(3.0, 80), (4.0, 120), (5.0, 160), (6.0, 200)]:
    grid = np.linspace(0.02, s2_max, N)
    mu_R = 2*grid*np.sinh(2*np.pi*grid)/np.pi
    mu_C = 4*grid**2
    ka = np.array([abs(sl2r_6j_np(s1, x, s3, s4a, sm, spm))**2 for x in grid])
    kb = np.array([abs(sl2r_6j_np(s1, x, s3, s4b, sm, spm))**2 for x in grid])
    ov_R = float(np.trapezoid(mu_R * ka * kb, grid))
    ov_C = float(np.trapezoid(mu_C * ka * kb, grid))
    tail_R = float((mu_R * ka * kb)[-1])
    row = {"s2_max": s2_max, "N": N, "overlap_muR": f"{ov_R:.10f}", "overlap_muC": f"{ov_C:.10f}", "integrand_tail_muR": f"{tail_R:.3e}"}
    t3.append(row)
    print(f"  s2_max={s2_max:.1f}, N={N:3d}: ov(mu_R)={ov_R:.10f}, ov(mu_C)={ov_C:.10f}, tail={tail_R:.2e}")
results["table3_non_unitarity"] = t3

# ---------------------------------------------------------------------------
# TABLE 4: Exact finite-q infinite-T limit (2310.16994, theta_j = pi/2 - lam*w_j/2)
# ---------------------------------------------------------------------------
print("\n=== TABLE 4: Exact finite-q infinite-T limit (2310.16994) as lam -> 0 ===")
def log_qpoch_vec(a, lam):
    q = np.exp(-lam)
    K = int(np.ceil(np.log(5.0) / lam)) + 1
    ks = np.arange(K, dtype=np.float64)[:, None]
    a_arr = np.atleast_1d(np.asarray(a, dtype=np.complex128))[None, :]
    s1 = np.sum(np.log(1.0 - a_arr * np.exp(-lam * ks)), axis=0)
    at = a_arr[0] * np.exp(-lam * K)
    while np.max(np.abs(at)) > 0.5:
        s1 += np.log(1.0 - at)
        at *= q
    ms = np.arange(1, 28, dtype=np.float64)[:, None]
    s2 = -np.sum((at[None, :]**ms) / (ms * (1.0 - np.exp(-lam * ms))), axis=0)
    return s1 + s2

def log_qgamma(x, lam):
    q = np.exp(-lam)
    lp_q = log_qpoch_vec(q, lam)[0]
    return (1.0 - x) * np.log(1.0 - q) + lp_q - log_qpoch_vec(np.exp(-lam * x), lam)

def R_full_infT(w1, w2, w3, w4, s, sp, lam, N=400, T=9.0):
    l1, l2 = 0.5 + 1j*s, 0.5 + 1j*sp
    y1, y2, y3, y4 = [np.pi/(2*lam) + w/2 for w in (w1, w2, w3, w4)]
    ts = np.linspace(-T, T, N)
    u = 0.25 + 1j*ts
    lg = lambda x: log_qgamma(x, lam)
    lg_ref = lg(1j*np.pi/lam)[0] + lg(-1j*np.pi/lam)[0]
    lp = (lg(u) + lg(u - 2j*y4) + lg(u + 1j*(y1+y3-y4+y2)) + lg(u + 1j*(y1+y3-y4-y2))
        - lg(u + 1 - l2 + 1j*(y3-y4)) - lg(u + 1 - l1 + 1j*(y1-y4))
        - lg(u + l1 + 1j*(y1-y4)) - lg(u + l2 + 1j*(y3-y4)) - lg_ref)
    gp = (special.gamma(u + 1 - l2 + 1j*(y3-y4)) * special.gamma(u + 1 - l1 + 1j*(y1-y4))
        * special.gamma(-u + l2 - 1j*(y3-y4)) * special.gamma(-u + l1 + 1j*(y4-y1)))
    I_raw = np.trapezoid(np.exp(-lam*(u - l2 + 1j*(y3-y4)) + lp) * gp, ts) / (2*np.pi)
    lgs = lambda x: log_qgamma(x, lam)[0]
    p0 = -np.exp(lgs(1+l2-l1+1j*(y1-y3)) + lgs(l1-l2+1j*(y3-y1))) / (special.gamma(1+l2-l1+1j*(y1-y3))*special.gamma(l1-l2+1j*(y3-y1)))
    log_v_pref = (lgs(l1-1j*y3+1j*y2) + lgs(l1-1j*y3-1j*y2) + lgs(l1+1j*y1+1j*y4) + lgs(l1+1j*y1-1j*y4)
                + lgs(l2-1j*y1+1j*y2) + lgs(l2-1j*y1-1j*y2) + lgs(l2+1j*y3+1j*y4) + lgs(l2+1j*y3-1j*y4))
    v_pref = np.exp(log_v_pref - 2*lg_ref)
    const_l = np.exp(-2*(l1+l2)*np.log(2/lam))
    return p0 * v_pref * I_raw * const_l

def A_1copy_infT_pred(w1, w2, w3, w4, s, sp, lam):
    l1, l2 = 0.5 + 1j*s, 0.5 + 1j*sp
    W = (w1 + w3 - w2 - w4) / 2
    g = special.gamma
    t1 = -(2/lam)**(1j*W) * g(1j*W) * g(l1+1j*(w2-w3)/2) * g(l1+1j*(w4-w1)/2) * g(l2+1j*(w2-w1)/2) * g(l2+1j*(w4-w3)/2)
    t2 = -(2/lam)**(-1j*W) * g(-1j*W) * g(l1+1j*(w3-w2)/2) * g(l1+1j*(w1-w4)/2) * g(l2+1j*(w1-w2)/2) * g(l2+1j*(w3-w4)/2)
    return t1 + t2

w1, w2, w3, w4, s_inf, sp_inf = 0.4, -0.2, 0.7, -0.5, 0.6, 0.3
t4 = []
for lam in [0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.0025]:
    ex = R_full_infT(w1, w2, w3, w4, s_inf, sp_inf, lam, N=400, T=9.0)
    pr = A_1copy_infT_pred(w1, w2, w3, w4, s_inf, sp_inf, lam)
    rat = ex / pr
    err = abs(rat - 1)
    row = {"lam": lam, "ratio_re": f"{rat.real:.8f}", "ratio_im": f"{rat.imag:.8f}", "rel_err": f"{err:.4e}"}
    t4.append(row)
    print(f"  lam={lam:6.4f}: ratio=({rat.real:+.7f}{rat.imag:+.7f}j), |ratio-1|={err:.4e}")
# Quadrature convergence check at lam=0.01
qchk = []
for (N, T) in [(200, 7.0), (400, 9.0), (800, 12.0)]:
    ex = R_full_infT(w1, w2, w3, w4, s_inf, sp_inf, 0.01, N=N, T=T)
    qchk.append({"N": N, "T": T, "ex_re": f"{ex.real:.10f}", "ex_im": f"{ex.imag:.10f}"})
    print(f"  quad check lam=0.01 (N={N}, T={T}): ({ex.real:.10f}, {ex.imag:.10f}j)")
results["table4_infT_limit"] = {"rows": t4, "quad_check": qchk}

# ---------------------------------------------------------------------------
# TABLE 5: Exact shockwave kernel identity I_++(u) = -pi tilde{B} - i pi B = <2 K_0(i z pq)>
#          + exact difference equation + exact G5/G3 check of Narovlansky g_D, g'_D
# ---------------------------------------------------------------------------
print("\n=== TABLE 5: Exact K_0 shockwave kernel identity & difference equation ===")
mp.mp.dps = 30
s_m, sp_m = mp.mpf('0.8'), mp.mpf('0.5')

def B_MB_mp(u, s, sp, c=-0.3):
    def integ(r):
        w = c + 1j*r
        return mp.exp(2*u*w) * mp.gamma(-w) / mp.gamma(1+w) * psi_s_mp(1j*w, s) * psi_s_mp(1j*w, sp)
    return rho_mp(s)*rho_mp(sp) * mp.quad(integ, [-mp.inf, -10, 0, 10, mp.inf]) / (2*mp.pi)

def I_pp_MB_mp(u, s, sp, c=-0.3):
    def integ(r):
        w = c + 1j*r
        return mp.exp((2*u + 1j*mp.pi)*w) * mp.gamma(-w)**2 * psi_s_mp(1j*w, s) * psi_s_mp(1j*w, sp)
    return rho_mp(s)*rho_mp(sp) * mp.quad(integ, [-mp.inf, -10, 0, 10, mp.inf]) / (2*mp.pi)

def I_pp_K0_grid(u, s, sp, shift=0.0, N=1200, pmin=1e-6, pmax=25.0):
    z = np.exp(u) / 2.0
    sf, spf = float(s), float(sp)
    mp_old = mp.mp.dps
    mp.mp.dps = 18
    rs, rsp = float(rho_mp(s).real), float(rho_mp(sp).real)
    xs = np.linspace(np.log(pmin), np.log(pmax), N)
    dx = xs[1] - xs[0]
    ps = np.exp(xs)
    kp = np.array([float(mp.besselk(2j*sf, float(p)).real) for p in ps])
    kq = np.array([float(mp.besselk(2j*spf, float(p)).real) for p in ps])
    mp.mp.dps = mp_old
    wp = ps**2 * kp**2 * dx; wp[0] *= 0.5; wp[-1] *= 0.5
    wq = ps**2 * kq**2 * dx; wq[0] *= 0.5; wq[-1] *= 0.5
    PQ = z * np.outer(ps, ps)
    if shift == 0.0:
        ker = -np.pi * special.y0(PQ) - 1j * np.pi * special.j0(PQ)
    else:
        ker = 2.0 * special.k0(PQ)
    return 4 * rs * rsp * (wp @ ker @ wq)

t5 = []
for u_f in [-4.0, -2.0, -1.0, 0.0, 1.0, 2.0]:
    u = mp.mpf(str(u_f))
    bm = B_MB_mp(u, s_m, sp_m)
    ip = I_pp_MB_mp(u, s_m, sp_m)
    ip_m = I_pp_MB_mp(u - 1j*mp.pi, s_m, sp_m)
    diffeq_err = abs((ip - ip_m) + 2*mp.pi*1j*bm)
    ik0 = I_pp_K0_grid(u_f, s_m, sp_m, shift=0.0, N=1200)
    k0_err = abs(complex(ip) - ik0)
    ip_s = I_pp_MB_mp(u - 1j*mp.pi/2, s_m, sp_m)
    ik0_s = I_pp_K0_grid(u_f, s_m, sp_m, shift=-np.pi/2, N=1200)
    k0s_err = abs(complex(ip_s) - ik0_s)
    row = {
        "u": u_f,
        "B_u": mp.nstr(bm.real, 12),
        "I_pp_re": mp.nstr(ip.real, 12),
        "I_pp_im": mp.nstr(ip.imag, 12),
        "diffeq_err": mp.nstr(diffeq_err, 4),
        "K0_grid_err": f"{k0_err:.2e}",
        "I_pp_shift": mp.nstr(ip_s.real, 12),
        "K0_shift_err": f"{k0s_err:.2e}",
    }
    t5.append(row)
    print(f"  u={u_f:4.1f}: B={mp.nstr(bm.real,10)}, I_pp=({mp.nstr(ip.real,9)},{mp.nstr(ip.imag,9)}j), diffeq_err={mp.nstr(diffeq_err,3)}, K0_err={k0_err:.2e}, K0s_err={k0s_err:.2e}")

# Grid convergence check at u=0.0:
k0_conv = []
ref_ip0 = complex(I_pp_MB_mp(mp.mpf('0.0'), s_m, sp_m))
for N in [400, 800, 1200, 2000]:
    val = I_pp_K0_grid(0.0, s_m, sp_m, shift=0.0, N=N)
    err = abs(ref_ip0 - val)
    k0_conv.append({"N": N, "val_re": f"{val.real:.12f}", "val_im": f"{val.imag:.12f}", "err": f"{err:.2e}"})
    print(f"  K0 grid conv u=0 (N={N:4d}): err={err:.2e}")

# Exact Narovlansky g_D, g'_D vs G_{5,2s}/G_{3,2s} check + n=0..3 coefficient ratio
def G_dS(d, mud, t):
    P = mp.cosh(t)
    two_dp = (mp.mpf(d) - 1)/2 + 1j*mud
    two_dm = (mp.mpf(d) - 1)/2 - 1j*mud
    return mp.gamma(two_dp)*mp.gamma(two_dm)/((4*mp.pi)**(mp.mpf(d)/2)*mp.gamma(mp.mpf(d)/2)) * mp.hyp2f1(two_dp, two_dm, mp.mpf(d)/2, (1+P)/2)

def g_nar(t, D):
    mu = 1 - 2*D
    return mp.mpf('0.5')*(mp.coth(t)+1)*(mp.coth(t)+(2*D-1)*mp.coth(mu*(t+1j*mp.pi)))

def gp_nar(t, D):
    mu = 1 - 2*D
    return mp.mpf('0.5')*(mp.coth(t)-1)*(mp.coth(t)+(2*D-1)*mp.coth(mu*(t+1j*mp.pi)))

D_chk = mp.mpf('0.5') + 1j*s_m
t_chk = mp.mpf('0.5') - 1j*mp.pi/2
rat_53 = G_dS(5, 2*s_m, t_chk) / G_dS(3, 2*s_m, t_chk)
chk_g = (-mp.exp(-t_chk) * g_nar(t_chk, D_chk)) / (mp.pi * rat_53)
chk_gp = (-mp.exp(t_chk) * gp_nar(t_chk, D_chk)) / (mp.pi * rat_53)
print(f"  G5/G3 check: chk_g_err={mp.nstr(abs(chk_g-1),3)}, chk_gp_err={mp.nstr(abs(chk_gp-1),3)}")

# n=0..3 series coefficient ratio (with s_0 = M, 2^{-2n} factor)
n_ratios = []
for n in range(4):
    c_sl2c = (4 * rho_mp(s_m) * rho_mp(sp_m) * (mp.mpf(1)/2)**(2*n)
              * (mp.mpf(2)**(2*n-1) * psi_s_mp(1j*n, s_m))
              * (mp.mpf(2)**(2*n-1) * psi_s_mp(1j*n, sp_m)))
    T = 1/(2*mp.pi)
    d = 3
    Gs = (mp.gamma(n+1+2j*s_m)*mp.gamma(n+1-2j*s_m)/((4*mp.pi)**((d+2*n)/2)*mp.gamma(mp.mpf(d)/2+n))) / (mp.gamma(1+2j*s_m)*mp.gamma(1-2j*s_m)/((4*mp.pi)**(mp.mpf(d)/2)*mp.gamma(mp.mpf(d)/2)))
    Gsp = (mp.gamma(n+1+2j*sp_m)*mp.gamma(n+1-2j*sp_m)/((4*mp.pi)**((d+2*n)/2)*mp.gamma(mp.mpf(d)/2+n))) / (mp.gamma(1+2j*sp_m)*mp.gamma(1-2j*sp_m)/((4*mp.pi)**(mp.mpf(d)/2)*mp.gamma(mp.mpf(d)/2)))
    c_2506 = (mp.gamma(mp.mpf(d+2*n-1)/2)**4 * mp.gamma(mp.mpf(d)/2+n)**2 / (mp.pi**(2*n)*T**(4*n)*mp.gamma(d+2*n-1)**2)) * (mp.gamma(d-1)**2 / (mp.gamma(mp.mpf(d-1)/2)**4 * mp.gamma(mp.mpf(d)/2)**2)) * Gs * Gsp
    n_ratios.append({"n": n, "c_sl2c": mp.nstr(c_sl2c.real, 12), "c_2506": mp.nstr(c_2506.real, 12), "ratio_4n": mp.nstr((c_2506/c_sl2c * 4**n).real, 12)})
    print(f"  n={n}: 4^n * c_2506 / c_sl2c = {mp.nstr((c_2506/c_sl2c * 4**n).real, 12)}")

results["table5_K0_and_series"] = {"rows": t5, "K0_conv": k0_conv, "chk_g_err": mp.nstr(abs(chk_g-1), 4), "chk_gp_err": mp.nstr(abs(chk_gp-1), 4), "n_ratios": n_ratios}

# ---------------------------------------------------------------------------
# TABLE 6: Full 4-term coupled-DSSYK time-domain OTOC vs 2612.04480 (M = 100)
#          at tau = 0 (screen), tau = -pi/2 (displaced screen), AND s=s'=0 (D=1/2)
# ---------------------------------------------------------------------------
print("\n=== TABLE 6: Full 4-term coupled-DSSYK OTOC vs SL(2,C) OTOC (M=M_eff=100, L=log(200)) ===")
def tpsi_s_mp(Q, s):
    return mp.gamma(1 - 1j*Q + 2j*s) * mp.gamma(1 + 1j*Q - 2j*s)

def F_cDSSYK_4term_np(t, tau, s, sp, M=100.0, Qmax=24.0, N=16001):
    # Integrate the smooth, pole-free sum f1 + f4 + f23 along the real axis using exact Q=0 limit!
    L = np.log(2*M)
    g = special.gamma
    rs = float(np.real(1/(g(1+2j*s)*g(1-2j*s))))
    rsp = float(np.real(1/(g(1+2j*sp)*g(1-2j*sp))))
    ts = t - 1j*tau
    def eval_sum(Q):
        p1 = g(1-1j*Q)**2 * g(1-1j*Q+2j*s)*g(1-1j*Q-2j*s)/g(2-2j*Q)
        p2 = g(1-1j*Q)**2 * g(1-1j*Q+2j*sp)*g(1-1j*Q-2j*sp)/g(2-2j*Q)
        pm1 = g(1+1j*Q)**2 * g(1+1j*Q+2j*s)*g(1+1j*Q-2j*s)/g(2+2j*Q)
        pm2 = g(1+1j*Q)**2 * g(1+1j*Q+2j*sp)*g(1+1j*Q-2j*sp)/g(2+2j*Q)
        tp = (g(1-1j*Q+2j*s)*g(1+1j*Q-2j*s)*g(1-1j*Q+2j*sp)*g(1+1j*Q-2j*sp)
            + g(1-1j*Q-2j*s)*g(1+1j*Q+2j*s)*g(1-1j*Q-2j*sp)*g(1+1j*Q+2j*sp))
        f1 = rs*rsp * np.exp(-2j*Q*(ts - L)) * g(1j*Q)**2 * p1 * p2
        f4 = rs*rsp * np.exp(-2j*Q*(ts + L)) * g(-1j*Q)**2 * pm1 * pm2
        f23 = rs*rsp * np.exp(-2j*Q*ts) * g(1j*Q)*g(-1j*Q) * tp
        return f1 + f4 + f23
    # Use shifted midpoint rule on [-Qmax, Qmax] avoiding Q=0 cleanly!
    Q = np.linspace(-Qmax, Qmax, N)
    dQ = Q[1] - Q[0]
    Q = Q[:-1] + 0.5*dQ  # midpoint rule -> never hits Q=0 AND exponentially accurate for analytic integrands!
    vals = eval_sum(Q)
    return np.sum(vals) * dQ / (2*np.pi)

def F_cDSSYK_4term_mp(t, tau, s, sp, M=100.0):
    # Independent mpmath contour evaluation (average of R + 0.2i and R - 0.2i)!
    mp.mp.dps = 25
    L = mp.log(mp.mpf(str(M)) * 2)
    ts = mp.mpf(str(t)) - 1j*mp.mpf(str(tau))
    rs, rsp = rho_mp(mp.mpf(str(s))), rho_mp(mp.mpf(str(sp)))
    sm, spm = mp.mpf(str(s)), mp.mpf(str(sp))
    def fsum(Q):
        f1 = rs*rsp * mp.exp(-2j*Q*(ts - L)) * mp.gamma(1j*Q)**2 * psi_s_mp(Q,sm)*psi_s_mp(Q,spm)
        f4 = rs*rsp * mp.exp(-2j*Q*(ts + L)) * mp.gamma(-1j*Q)**2 * psi_s_mp(-Q,sm)*psi_s_mp(-Q,spm)
        f23 = rs*rsp * mp.exp(-2j*Q*ts) * mp.gamma(1j*Q)*mp.gamma(-1j*Q) * (tpsi_s_mp(Q,sm)*tpsi_s_mp(Q,spm) + tpsi_s_mp(Q,-sm)*tpsi_s_mp(Q,-spm))
        return f1 + f4 + f23
    # Notice fsum is ANALYTIC at Q=0, so integrating along Im(Q) = +0.2 gives EXACTLY the same value as real axis!
    val = mp.quad(lambda r: fsum(r + mp.mpf('0.2')*1j), [-mp.inf, -10, -3, 0, 3, 10, mp.inf]) / (2*mp.pi)
    return val

def F_sl2c_MB_mp(t, tau, s, sp, M=100.0):
    mp.mp.dps = 25
    L = mp.log(mp.mpf(str(M)) * 2)
    ts = mp.mpf(str(t)) - 1j*mp.mpf(str(tau))
    rs, rsp = rho_mp(mp.mpf(str(s))), rho_mp(mp.mpf(str(sp)))
    sm, spm = mp.mpf(str(s)), mp.mpf(str(sp))
    def integ(r, sgn):
        w = mp.mpf('-0.3') + 1j*r
        return mp.exp(2*(sgn*ts - L)*w) * mp.gamma(-w)/mp.gamma(1+w) * psi_s_mp(1j*w,sm)*psi_s_mp(1j*w,spm)
    b1 = rs*rsp * mp.quad(lambda r: integ(r, +1), [-mp.inf, -10, 0, 10, mp.inf]) / (2*mp.pi)
    b2 = rs*rsp * mp.quad(lambda r: integ(r, -1), [-mp.inf, -10, 0, 10, mp.inf]) / (2*mp.pi)
    return b1 + b2 - 1

# Note: verify mpmath contour == numpy midpoint rule at t=0, tau=0 and t=0, tau=-pi/2!
# (At tau=-pi/2, Im(Q)=+0.2 stays strictly away from poles at Q=+-i, +-2i!)
f0_np = F_cDSSYK_4term_np(0.0, 0.0, 0.8, 0.5)
f0_mp = F_cDSSYK_4term_mp(0.0, 0.0, 0.8, 0.5)
f_sh0_np = F_cDSSYK_4term_np(0.0, -np.pi/2, 0.8, 0.5)
f_sh0_mp = F_cDSSYK_4term_mp(0.0, -np.pi/2, 0.8, 0.5)
print(f"  Cross-check mpmath vs midpoint (0,0):       np={f0_np.real:.10f}, mp={mp.nstr(f0_mp.real,12)}, diff={abs(f0_np-complex(f0_mp)):.2e}")
print(f"  Cross-check mpmath vs midpoint (0,-pi/2):   np={f_sh0_np.real:.10f}, mp={mp.nstr(f_sh0_mp.real,12)}, diff={abs(f_sh0_np-complex(f_sh0_mp)):.2e}")

t6_tau0 = []
print("\n  --- tau = 0 (holographic screen, s=0.8, s'=0.5, M=100) ---")
for t_f in [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0]:
    fn = F_cDSSYK_4term_np(t_f, 0.0, 0.8, 0.5)
    fs = complex(F_sl2c_MB_mp(t_f, 0.0, 0.8, 0.5))
    row = {"t": t_f, "F_cDSSYK": f"{fn.real:.8f}", "F_cDSSYK_norm": f"{(fn/f0_np).real:.8f}", "F_SL2C": f"{fs.real:.8f}"}
    t6_tau0.append(row)
    print(f"  t={t_f:4.1f}: F_cDSSYK={fn.real:12.7f} (norm={fn.real/f0_np.real:9.6f}), F_SL2C={fs.real:10.7f}")

t6_sh = []
print("\n  --- tau = -pi/2 (displaced screen t -> t + i*pi/2, s=0.8, s'=0.5, M=100) ---")
for t_f in [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]:
    fn = F_cDSSYK_4term_np(t_f, -np.pi/2, 0.8, 0.5)
    fs = complex(F_sl2c_MB_mp(t_f, -np.pi/2, 0.8, 0.5))
    row = {"t": t_f, "F_cDSSYK_re": f"{fn.real:.8f}", "F_cDSSYK_im": f"{fn.imag:.8f}", "F_SL2C_re": f"{fs.real:.8f}", "F_SL2C_im": f"{fs.imag:.8f}"}
    t6_sh.append(row)
    print(f"  t={t_f:4.1f}: F_cDSSYK=({fn.real:+10.6f},{fn.imag:+10.6f}j), F_SL2C=({fs.real:+10.6f},{fs.imag:+10.6f}j)")

# Complementary/boundary overlap s = s' = 0 (Delta_1 = Delta_2 = 1/2)!
print("\n  --- Boundary point s = s' = 0 (Delta_1 = Delta_2 = 1/2, M=100) ---")
f0_half = F_cDSSYK_4term_np(0.0, 0.0, 0.0, 0.0)
t6_half = []
for t_f in [0.0, 1.0, 2.0, 4.0, 5.0, 6.0]:
    fn = F_cDSSYK_4term_np(t_f, 0.0, 0.0, 0.0)
    fs = complex(F_sl2c_MB_mp(t_f, 0.0, 0.0, 0.0))
    t6_half.append({"t": t_f, "F_cDSSYK": f"{fn.real:.8f}", "F_cDSSYK_norm": f"{(fn/f0_half).real:.8f}", "F_SL2C": f"{fs.real:.8f}"})
    print(f"  t={t_f:4.1f}: F_cDSSYK={fn.real:12.7f} (norm={fn.real/f0_half.real:9.6f}), F_SL2C={fs.real:10.7f}")

# Convergence check for F_cDSSYK_4term_np at (t=2.0, tau=-pi/2)
t6_conv = []
for (Qm, N) in [(12.0, 4001), (18.0, 8001), (24.0, 16001), (30.0, 24001)]:
    val = F_cDSSYK_4term_np(2.0, -np.pi/2, 0.8, 0.5, Qmax=Qm, N=N)
    t6_conv.append({"Qmax": Qm, "N": N, "re": f"{val.real:.12f}", "im": f"{val.imag:.12f}"})
    print(f"  midpoint conv (2, -pi/2) Qmax={Qm:4.1f}, N={N:5d}: ({val.real:.12f}, {val.imag:.12f}j)")

results["table6_time_domain"] = {
    "xcheck_00_diff": f"{abs(f0_np - complex(f0_mp)):.2e}",
    "xcheck_sh0_diff": f"{abs(f_sh0_np - complex(f_sh0_mp)):.2e}",
    "tau0": t6_tau0,
    "tau_minus_pi_over_2": t6_sh,
    "s_sp_zero": t6_half,
    "conv": t6_conv,
}

with open(os.path.join(OUT_DIR, "verification_data.json"), "w") as f:
    json.dump(results, f, indent=2)

print("\nALL DONE! Saved verification_data.json.")
