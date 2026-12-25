#!/usr/bin/env python3
"""
Independent 4D Dirac + Cutkosky-rule verification of Meissner-Metz-Pitonyak (1002.4393)
in L_I = -i g psibar gamma_5 psi pi:
  1. Verifies Im tilde_Sigma(k^2), Im tilde_Gamma_pi(k^2) == Im tilde_Gamma_q(k^2),
     and the exact MMP vertex/self-energy ratio to machine precision.
  2. Verifies exact integrand-level cancellation of 2m ST_{q/q} + m_pi ST_{pi/q} = 0
     under z' = 1 - z, k_T' = -(z / (1 - z)) k_T (correcting the minor typo (1-z)/z in
     MMP 1002.4393 text below Eq. (27)).
  3. Verifies D_{1T}^{perp q/q} = -H_1^{perp q/q} for both self-energy and vertex diagrams.
"""
import numpy as np

I = 1j
s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -I], [I, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
G0 = np.block([[s0, Z2], [Z2, -s0]])
G1 = np.block([[Z2, s1], [-s1, Z2]])
G2 = np.block([[Z2, s2], [-s2, Z2]])
G3 = np.block([[Z2, s3], [-s3, Z2]])
G5 = I * G0 @ G1 @ G2 @ G3
Gm = (G0 - G3) / np.sqrt(2.0)
is1m_g5 = I * (I / 2.0) * (G1 @ Gm - Gm @ G1) @ G5

def sl(v):
    return v[0] * G0 - v[1] * G1 - v[2] * G2 - v[3] * G3

def lc(vp, vm, v1, v2):
    return np.array([(vp + vm) / np.sqrt(2.0), v1, v2, (vp - vm) / np.sqrt(2.0)])

def proj(M, kv, Pv):
    a0 = np.trace(M) / 4.0
    k2_ = kv[0]**2 - kv[1:] @ kv[1:]
    P2_ = Pv[0]**2 - Pv[1:] @ Pv[1:]
    kP_ = kv[0] * Pv[0] - kv[1:] @ Pv[1:]
    a1, a2 = np.linalg.solve([[k2_, kP_], [kP_, P2_]],
                             [np.trace(M @ sl(kv)) / 4.0, np.trace(M @ sl(Pv)) / 4.0])
    C = (sl(kv) @ sl(Pv) - sl(Pv) @ sl(kv)) / 2.0
    a3 = np.trace(M @ C) / np.trace(C @ C)
    assert np.max(np.abs(M - (a0 * np.eye(4) + a1 * sl(kv) + a2 * sl(Pv) + a3 * C))) < 1e-11
    return a0, a1, a2, a3

def verify_point(m=1.0, mpi=0.35, zf=0.4, kTf=0.9):
    kmf = 2.0
    Ph_pi = lc(mpi**2 / (2.0 * zf * kmf), zf * kmf, 0.0, 0.0)
    l_pi = lc((m**2 + kTf**2) / (2.0 * (1.0 - zf) * kmf), (1.0 - zf) * kmf, 0.0, kTf)
    k_pi = Ph_pi + l_pi
    k2 = k_pi[0]**2 - k_pi[1:] @ k_pi[1:]
    k = np.sqrt(k2)

    # Exact dual kinematics keeping P_{h,perp}' = -P_{h,perp} and k^2 invariant:
    zp = 1.0 - zf
    kTp = (zf / zp) * kTf
    Pq_f = lc(m**2 / (2.0 * zp * kmf), zp * kmf, 0.0, 0.0)
    lp_f = lc((mpi**2 + kTp**2) / (2.0 * (1.0 - zp) * kmf), (1.0 - zp) * kmf, 0.0, kTp)
    kq_f = Pq_f + lp_f
    assert abs((kq_f[0]**2 - kq_f[1:] @ kq_f[1:]) - k2) < 1e-11

    lam = (k2 - (m + mpi)**2) * (k2 - (m - mpi)**2)
    E_pi = (k2 + mpi**2 - m**2) / (2.0 * k)
    pmag = np.sqrt(lam) / (2.0 * k)
    kv0 = np.array([k, 0.0, 0.0, 0.0])
    Ph0 = np.array([E_pi, 0.0, 0.0, pmag])
    Pq0 = kv0 - Ph0

    xs, ws = np.polynomial.legendre.leggauss(80)
    wt = np.pi * pmag / (2.0 * k)
    V_pi = np.zeros((4, 4), dtype=complex)
    V_q = np.zeros((4, 4), dtype=complex)
    Sig0 = np.zeros((4, 4), dtype=complex)
    for ct, w in zip(xs, ws):
        st = np.sqrt(max(0.0, 1.0 - ct * ct))
        d_pi = mpi**2 - 2.0 * ((k - E_pi) * E_pi + pmag**2 * ct)
        for phi in (0.0, 0.5 * np.pi, np.pi, 1.5 * np.pi):
            lv = np.array([E_pi, pmag * st * np.cos(phi), pmag * st * np.sin(phi), pmag * ct])
            V_pi += (wt * w / (32.0 * np.pi**2)) * (G5 @ (sl(kv0 - lv) + m * np.eye(4)) @ G5 @ (sl(kv0 - Ph0 - lv) + m * np.eye(4)) @ G5) / d_pi
            V_q += (wt * w / (32.0 * np.pi**2)) * (G5 @ (sl(kv0 - lv) + m * np.eye(4)) @ G5 @ (sl(Pq0 - lv) + m * np.eye(4)) @ G5) / d_pi
            Sig0 += (wt * w / (32.0 * np.pi**2)) * (G5 @ (sl(kv0 - lv) + m * np.eye(4)) @ G5)

    a0, a1, a2, a3 = proj(G5 @ V_pi, kv0, Ph0)
    V_pi_f = G5 @ (a0 * np.eye(4) + a1 * sl(k_pi) + a2 * sl(Ph_pi) + a3 * (sl(k_pi) @ sl(Ph_pi) - sl(Ph_pi) @ sl(k_pi)) / 2.0)
    b0, b1, b2, b3 = proj(G5 @ V_q, kv0, Pq0)
    V_q_f = G5 @ (b0 * np.eye(4) + b1 * sl(kq_f) + b2 * sl(Pq_f) + b3 * (sl(kq_f) @ sl(Pq_f) - sl(Pq_f) @ sl(kq_f)) / 2.0)
    s0_, s1_, _, _ = proj(Sig0, kv0, Ph0)
    Sig_pi = s0_ * np.eye(4) + s1_ * sl(k_pi)
    Sig_q = s0_ * np.eye(4) + s1_ * sl(kq_f)

    I1 = np.pi / (2.0 * k2) * np.sqrt(lam)
    I2 = -np.pi / (2.0 * np.sqrt(lam)) * np.log1p(lam / (k2 * m**2 - (m**2 - mpi**2)**2))
    ImSig = (1.0 / (16.0 * np.pi**2)) * (1.0 - (m**2 - mpi**2) / k2) * I1
    ImGam = -(1.0 / (8.0 * np.pi**2)) * m * (k2 - m**2 + mpi**2) / lam * (I1 + (k2 - m**2 - 2.0 * mpi**2) * I2)
    assert abs((s0_ / m + s1_).real - ImSig) / ImSig < 1e-12

    tr_pi_sig = np.trace((sl(k_pi) + m * np.eye(4)) @ Sig_pi @ (sl(k_pi) + m * np.eye(4)) @ G5 @ (sl(l_pi) + m * np.eye(4)) @ G5 @ (sl(k_pi) + m * np.eye(4)) @ is1m_g5).imag
    tr_pi_vtx = np.trace((sl(k_pi) + m * np.eye(4)) @ V_pi_f @ (sl(l_pi) + m * np.eye(4)) @ G5 @ (sl(k_pi) + m * np.eye(4)) @ is1m_g5).imag * (k2 - m**2)
    tr_q_sig = np.trace((sl(kq_f) + m * np.eye(4)) @ Sig_q @ (sl(kq_f) + m * np.eye(4)) @ G5 @ (sl(Pq_f) + m * np.eye(4)) @ G5 @ (sl(kq_f) + m * np.eye(4)) @ is1m_g5).imag
    tr_q_vtx = np.trace((sl(kq_f) + m * np.eye(4)) @ V_q_f @ (sl(Pq_f) + m * np.eye(4)) @ G5 @ (sl(kq_f) + m * np.eye(4)) @ is1m_g5).imag * (k2 - m**2)

    mmp_rat = ImGam * (k2 - m**2) / (m * ImSig)
    assert abs((tr_pi_vtx / tr_pi_sig) / mmp_rat - 1.0) < 1e-11
    assert abs((tr_q_vtx / tr_q_sig) / mmp_rat - 1.0) < 1e-11

    st_q = (tr_q_sig + tr_q_vtx) / (4.0 * zp * (1.0 - zp) * kmf * kTp) * kTp**2 * zp**3 * (zf / zp)**2
    st_pi = (tr_pi_sig + tr_pi_vtx) / (4.0 * zf * (1.0 - zf) * kmf * kTf) * kTf**2 * zf**3
    assert abs(st_q / st_pi + 1.0) < 1e-11

    ST2_vec = lc(0.0, 0.0, 0.0, 1.0)
    Pq_pol = (sl(Pq_f) + m * np.eye(4)) @ (np.eye(4) + G5 @ sl(ST2_vec)) / 2.0
    lp_x = lc((mpi**2 + kTp**2) / (2.0 * (1.0 - zp) * kmf), (1.0 - zp) * kmf, kTp, 0.0)
    kq_x = Pq_f + lp_x
    Sig_x = s0_ * np.eye(4) + s1_ * sl(kq_x)
    V_q_x = G5 @ (b0 * np.eye(4) + b1 * sl(kq_x) + b2 * sl(Pq_f) + b3 * (sl(kq_x) @ sl(Pq_f) - sl(Pq_f) @ sl(kq_x)) / 2.0)
    d1t_s = np.trace((sl(kq_x) + m * np.eye(4)) @ Sig_x @ (sl(kq_x) + m * np.eye(4)) @ G5 @ Pq_pol @ G5 @ (sl(kq_x) + m * np.eye(4)) @ Gm).imag
    d1t_v = np.trace((sl(kq_x) + m * np.eye(4)) @ V_q_x @ Pq_pol @ G5 @ (sl(kq_x) + m * np.eye(4)) @ Gm).imag * (k2 - m**2)
    assert abs(2.0 * d1t_s / tr_q_sig - 1.0) < 1e-11
    assert abs(2.0 * d1t_v / tr_q_vtx - 1.0) < 1e-11
    print(f"PASS k2={k2:8.3f} (r={mpi/m:.2f}, z={zf:.2f}): vtx/sig={tr_pi_vtx/tr_pi_sig:+.8f} (MMP={mmp_rat:+.8f}), ST_q/ST_pi={st_q/st_pi:+.12f}, D1T/(-H1p)={2*d1t_v/tr_q_vtx:+.12f}")

if __name__ == "__main__":
    for args in [(1.0, 0.35, 0.4, 0.9), (1.0, 0.35, 0.4, 5.0), (1.0, 1.0, 0.3, 10.0), (1.0, 1.7, 0.73, 2.5)]:
        verify_point(*args)
    print("All independent Cutkosky checks PASSED to < 1e-11.")
