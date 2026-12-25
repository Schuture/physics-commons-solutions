#!/usr/bin/env python3
"""Self-contained numerical & symbolic verification for PC-001618
(Open-neighborhood stability of finite-time blow-up in source-free MBI).

Reproduce:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-001618 python3 submission/PC-001618/verify_mbi.py

Outputs:
  submission/PC-001618/verification_data.json
  submission/PC-001618/verification_output.txt
"""
import json
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import jv, gamma

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def mbi_fields(B, D):
    P = np.cross(D, B, axis=0)
    w = np.sqrt(1.0 + np.sum(B**2, axis=0) + np.sum(D**2, axis=0) + np.sum(P**2, axis=0))
    E = (D + np.cross(B, P, axis=0)) / w
    H = (B + np.cross(P, D, axis=0)) / w
    return P, w, E, H


def S_matrices(U):
    tau = U[0]; b = U[4:7]; d = U[7:10]
    eps = np.zeros((3, 3, 3))
    eps[0,1,2] = eps[1,2,0] = eps[2,0,1] = 1.0
    eps[0,2,1] = eps[2,1,0] = eps[1,0,2] = -1.0
    S = np.zeros((3, 10, 10))
    for j in range(3):
        S[j, 0, 1+j] = S[j, 1+j, 0] = -tau
        for i in range(3):
            S[j, 1+i, 4+i] = S[j, 4+i, 1+i] = -b[j]
            S[j, 1+i, 7+i] = S[j, 7+i, 1+i] = -d[j]
            for l in range(3):
                if eps[i, j, l] != 0.0:
                    S[j, 4+i, 7+l] =  tau * eps[i, j, l]
                    S[j, 7+i, 4+l] = -tau * eps[i, j, l]
    return S


def A_matrices(U, Xm, Xy, Xz, rho, beta1, del1):
    bv, dv = U[4:7], U[7:10]
    C = np.array([[1.0, -Xy, -Xz], [0.0, Xm, 0.0], [0.0, 0.0, Xm]])
    beta = np.array([beta1, rho*bv[1], rho*bv[2]])
    delt = np.array([del1,  rho*dv[1], rho*dv[2]])
    eps = np.zeros((3, 3, 3))
    eps[0,1,2] = eps[1,2,0] = eps[2,0,1] = 1.0
    eps[0,2,1] = eps[2,1,0] = eps[1,0,2] = -1.0
    A = np.zeros((3, 10, 10))
    for a in range(3):
        for j in range(3):
            A[a, 0, 1+j] = A[a, 1+j, 0] = -C[a, j]
        for i in range(3):
            A[a, 1+i, 4+i] = A[a, 4+i, 1+i] = -beta[a]
            A[a, 1+i, 7+i] = A[a, 7+i, 1+i] = -delt[a]
            for j in range(3):
                for l in range(3):
                    if eps[i, j, l] != 0.0 and C[a, j] != 0.0:
                        A[a, 4+i, 7+l] +=  C[a, j] * eps[i, j, l]
                        A[a, 7+i, 4+l] += -C[a, j] * eps[i, j, l]
    return A


def apply_A_vec(C0, C1, C2, bet, del_, V):
    dt = np.result_type(C0, C1, C2, bet, del_, V)
    out = np.zeros(V.shape, dtype=dt)
    out[0] = -(C0*V[1] + C1*V[2] + C2*V[3])
    out[1] = -C0*V[0] - bet*V[4] - del_*V[7]
    out[2] = -C1*V[0] - bet*V[5] - del_*V[8]
    out[3] = -C2*V[0] - bet*V[6] - del_*V[9]
    out[4] = -bet*V[1] + (C1*V[9] - C2*V[8])
    out[5] = -bet*V[2] + (C2*V[7] - C0*V[9])
    out[6] = -bet*V[3] + (C0*V[8] - C1*V[7])
    out[7] = -del_*V[1] - (C1*V[6] - C2*V[5])
    out[8] = -del_*V[2] - (C2*V[4] - C0*V[6])
    out[9] = -del_*V[3] - (C0*V[5] - C1*V[4])
    return out


def bump(s, A, r0=1.5):
    r = s / r0
    out = np.zeros_like(s)
    mk = np.abs(r) < 1.0
    out[mk] = A * (1.0 - r[mk]**2)**5
    return out


def pol_bg(m, t, A1, A2, shift=1.8):
    tp = bump(m + t - shift, A1)
    tm = bump(m - t + shift, A2)
    Ph = 0.5 * (tp + tm)
    Ps = 0.5 * (tp - tm)
    U0 = np.zeros((10, len(m)))
    U0[0] = np.cos(Ph) * np.cos(Ps)
    U0[1] = -np.sin(Ph) * np.sin(Ps)
    U0[5] = np.sin(Ph) * np.cos(Ps)
    U0[9] = np.cos(Ph) * np.sin(Ps)
    return U0, Ph, Ps


def unpol_bg(m, t, A1, A2, phi_rot=0.8, shift=1.8):
    """Exact 1+1D unpolarized colliding wave on two S^2(1/2) curves:
    gamma_+(s) = 0.5*(cos tp, sin tp, 0)
    gamma_-(s) = 0.5*(cos tm, sin tm * cos phi_rot, sin tm * sin phi_rot).
    """
    tp = bump(m + t - shift, A1)
    tm = bump(m - t + shift, A2)
    fp = 0.5 * np.cos(tp); up = 0.5 * np.sin(tp); vp = np.zeros_like(tp)
    fm = 0.5 * np.cos(tm); um = 0.5 * np.sin(tm) * np.cos(phi_rot); vm = 0.5 * np.sin(tm) * np.sin(phi_rot)
    U0 = np.zeros((10, len(m)))
    U0[0] = fp + fm
    U0[1] = fp - fm
    U0[5] = up + um          # b2
    U0[6] = vp + vm          # b3
    U0[8] = -vp + vm         # d2
    U0[9] = up - um          # d3
    return U0


def find_tstar_pol(A1, A2, L=8.0, N=1024, shift=1.8):
    m = np.linspace(-L/2, L/2, N, endpoint=False)
    ts = np.linspace(0.0, 2.5, 5001)
    for t in ts:
        _, Ph, _ = pol_bg(m, t, A1, A2, shift)
        if np.max(Ph) >= 0.5 * np.pi:
            return float(t)
    raise RuntimeError("No blow-up found")


def find_tstar_unpol(A1, A2, phi_rot=0.8, L=8.0, N=1024, shift=1.8):
    m = np.linspace(-L/2, L/2, N, endpoint=False)
    ts = np.linspace(0.0, 2.5, 5001)
    for t in ts:
        U0 = unpol_bg(m, t, A1, A2, phi_rot, shift)
        if np.min(U0[0]) <= 0.0:
            return float(t)
    raise RuntimeError("No blow-up found")


def check_algebra():
    rng = np.random.default_rng(20261225)
    k = rng.integers(-2, 3, size=(6, 3)).astype(float)
    amp = rng.normal(0, 0.4, size=(6, 3))
    ph = rng.uniform(0, 2*np.pi, size=(6, 3))

    def AB_AD(x):
        AB = np.zeros(3); AD = np.zeros(3)
        for idx in range(3):
            for c in range(3):
                AB[c] += amp[idx, c] * np.sin(np.dot(k[idx], x) + ph[idx, c])
                AD[c] += amp[idx+3, c] * np.sin(np.dot(k[idx+3], x) + ph[idx+3, c])
        return AB, AD

    def fd_curl(fn, x, h=1e-4):
        J = np.zeros((3, 3))
        for j in range(3):
            e = np.zeros(3); e[j] = h
            J[:, j] = (fn(x+e) - fn(x-e)) / (2*h)
        return np.array([J[2,1]-J[1,2], J[0,2]-J[2,0], J[1,0]-J[0,1]])

    def BD(x):
        return fd_curl(lambda y: AB_AD(y)[0], x), fd_curl(lambda y: AB_AD(y)[1], x)

    def U_at(x):
        B, D = BD(x)
        P, w, _, _ = mbi_fields(B, D)
        return np.concatenate(([1.0/w], P/w, B/w, D/w))

    x0 = np.array([0.3, -0.2, 0.5])
    h = 1e-4
    B0, D0 = BD(x0)
    P0, w0, E0, H0 = mbi_fields(B0, D0)
    U0 = np.concatenate(([1.0/w0], P0/w0, B0/w0, D0/w0))
    dtB = -fd_curl(lambda y: mbi_fields(*BD(y))[2], x0, h)
    dtD =  fd_curl(lambda y: mbi_fields(*BD(y))[3], x0, h)
    dtw = np.dot(E0, dtD) + np.dot(H0, dtB)
    dtP = np.cross(dtD, B0) + np.cross(D0, dtB)
    dtU = np.concatenate(([-dtw/w0**2], (dtP*w0 - P0*dtw)/w0**2,
                          (dtB*w0 - B0*dtw)/w0**2, (dtD*w0 - D0*dtw)/w0**2))

    def P_at(y): return mbi_fields(*BD(y))[0]
    def T_at(y):
        By, Dy = BD(y); Py, wy, _, _ = mbi_fields(By, Dy)
        return (np.outer(Py, Py) - np.outer(By, By) - np.outer(Dy, Dy) - np.eye(3)) / wy

    divP = sum((P_at(x0+np.eye(3)[j]*h)[j] - P_at(x0-np.eye(3)[j]*h)[j])/(2*h) for j in range(3))
    divT = sum((T_at(x0+np.eye(3)[j]*h)[:, j] - T_at(x0-np.eye(3)[j]*h)[:, j])/(2*h) for j in range(3))
    dU = np.array([(U_at(x0+np.eye(3)[j]*h) - U_at(x0-np.eye(3)[j]*h))/(2*h) for j in range(3)])
    S = S_matrices(U0)
    res10 = float(np.max(np.abs(dtU + sum(U0[1+j]*dU[j] + S[j] @ dU[j] for j in range(3)))))
    symS = float(max(np.max(np.abs(S[j] - S[j].T)) for j in range(3)))

    # Characteristic crossing identity + universal constant C0 = 2
    tau, b, d = U0[0], U0[4:7], U0[7:10]
    sig = np.sqrt(tau**2 + b[0]**2 + d[0]**2)
    lp_errs = []
    for sgn in (+1, -1):
        gW = np.zeros(10)
        gW[1] = 1.0
        gW[0] = -sgn * tau / sig
        gW[4] = -sgn * b[0] / sig
        gW[7] = -sgn * d[0] / sig
        LHS = gW @ (dtU + U0[2]*dU[1] + U0[3]*dU[2] + (U0[1] + sgn*sig)*dU[0])
        RHS = (b[1]*dU[1,4] + b[2]*dU[2,4] + d[1]*dU[1,7] + d[2]*dU[2,7]
               - sgn*(b[0]/sig)*(b[1]*dU[1,1] + b[2]*dU[2,1])
               - sgn*(d[0]/sig)*(d[1]*dU[1,1] + d[2]*dU[2,1])
               - sgn*(tau/sig)*(tau*(dU[1,2] + dU[2,3])
                                + d[0]*(dU[1,6] - dU[2,5])
                                - b[0]*(dU[1,9] - dU[2,8])))
        lp_errs.append(float(abs(LHS - RHS)))

    # Test sharp constant C0 = 2 and optical speed bound <= 1 on 10,000 random states
    max_speed = 0.0
    max_ratio_C0 = 0.0
    for _ in range(10000):
        scale = 10.0 ** rng.uniform(-1.0, 5.0)
        B = rng.normal(0, scale, 3)
        D = rng.normal(0, scale, 3)
        P, w, _, _ = mbi_fields(B, D)
        xi = rng.normal(0, 1, 3); xi /= np.linalg.norm(xi)
        tv = 1.0/w; vv = P/w; bv = B/w; dv = D/w
        sg = np.sqrt(tv**2 + np.dot(bv, xi)**2 + np.dot(dv, xi)**2)
        sp = abs(np.dot(vv, xi)) + sg
        if sp > max_speed:
            max_speed = float(sp)
        # Random perpendicular gradient dU_perp (2 x 10)
        dUp = rng.normal(0, 1, (2, 10))
        norm_dUp = np.linalg.norm(dUp)
        sg1 = np.sqrt(tv**2 + bv[0]**2 + dv[0]**2)
        for sgn in (+1, -1):
            rhs = (bv[1]*dUp[0,4] + bv[2]*dUp[1,4] + dv[1]*dUp[0,7] + dv[2]*dUp[1,7]
                   - sgn*(bv[0]/sg1)*(bv[1]*dUp[0,1] + bv[2]*dUp[1,1])
                   - sgn*(dv[0]/sg1)*(dv[1]*dUp[0,1] + dv[2]*dUp[1,1])
                   - sgn*(tv/sg1)*(tv*(dUp[0,2] + dUp[1,3])
                                   + dv[0]*(dUp[0,6] - dUp[1,5])
                                   - bv[0]*(dUp[0,9] - dUp[1,8])))
            ratio = abs(rhs) / norm_dUp
            if ratio > max_ratio_C0:
                max_ratio_C0 = float(ratio)

    # Also test eigenvalue bound on v.xi I + sum xi_j S_j(U) explicitly on 1000 random states
    max_eig = 0.0
    for _ in range(1000):
        scale = 10.0 ** rng.uniform(-1.0, 4.0)
        B = rng.normal(0, scale, 3); D = rng.normal(0, scale, 3)
        P, w, _, _ = mbi_fields(B, D)
        U = np.concatenate(([1.0/w], P/w, B/w, D/w))
        xi = rng.normal(0, 1, 3); xi /= np.linalg.norm(xi)
        Sm = S_matrices(U)
        Mat = np.dot(U[1:4], xi) * np.eye(10) + sum(xi[j]*Sm[j] for j in range(3))
        ev = float(np.max(np.abs(np.linalg.eigvalsh(Mat))))
        if ev > max_eig:
            max_eig = ev

    # 14-variable partial-Lagrangian checks
    def X_fn(t, m, y, z):
        return 0.7*m - 0.3*y + 0.4*z + 0.1*np.sin(m + 0.5*y - 0.7*z + 0.3*t) + 0.08*np.cos(0.4*m - 0.9*y + 0.3*z)

    def dbar(fn, q, idx, step=1e-4):
        qp = list(q); qm = list(q); qp[idx] += step; qm[idx] -= step
        return (fn(*qp) - fn(*qm)) / (2*step)

    def state_q(t, m, y, z):
        q = (t, m, y, z)
        x = np.array([X_fn(*q), y, z])
        Xm_ = dbar(X_fn, q, 1, 1e-5); Xy_ = dbar(X_fn, q, 2, 1e-5); Xz_ = dbar(X_fn, q, 3, 1e-5)
        Bq, Dq = BD(x)
        Pq, wq, _, _ = mbi_fields(Bq, Dq)
        Uq = np.concatenate(([1.0/wq], Pq/wq, Bq/wq, Dq/wq))
        rhoq = wq * Xm_
        beta1q = Bq[0] - Bq[1]*Xy_ - Bq[2]*Xz_
        del1q = Dq[0] - Dq[1]*Xy_ - Dq[2]*Xz_
        return Uq, Xm_, Xy_, Xz_, rhoq, beta1q, del1q, Bq, Dq, wq

    q0 = (0.0, 0.2, -0.1, 0.3)
    st0 = state_q(*q0)
    U_q, Xm_q, Xy_q, Xz_q, rho_q, b1_q, d1_q, B_q, D_q, w_q = st0
    x_q = np.array([X_fn(*q0), q0[2], q0[3]])
    Sq = S_matrices(U_q)
    Aq = A_matrices(*st0[:7])
    err_Am = float(np.max(np.abs(Aq[0] - (rho_q/Xm_q)*(Sq[0] - Xy_q*Sq[1] - Xz_q*Sq[2]))))
    err_Ay = float(np.max(np.abs(Aq[1] - rho_q*Sq[1])))
    err_Az = float(np.max(np.abs(Aq[2] - rho_q*Sq[2])))
    err_Asym = float(max(np.max(np.abs(Aq[a] - Aq[a].T)) for a in range(3)))
    divA = sum(dbar(lambda *q, a=a: A_matrices(*state_q(*q)[:7])[a], q0, 1+a, 1e-4) for a in range(3))
    err_divA = float(np.max(np.abs(divA)))

    # Transport eqs for rho, beta1, delta1 and 2nd-order X wave eq
    dtBq = -fd_curl(lambda p: mbi_fields(*BD(p))[2], x_q, 1e-4)
    dtDq =  fd_curl(lambda p: mbi_fields(*BD(p))[3], x_q, 1e-4)
    dtwq = -sum((mbi_fields(*BD(x_q+np.eye(3)[j]*1e-4))[0][j] - mbi_fields(*BD(x_q-np.eye(3)[j]*1e-4))[0][j])/2e-4 for j in range(3))
    Xt_q = U_q[1] - U_q[2]*Xy_q - U_q[3]*Xz_q
    e1 = np.array([1e-4, 0.0, 0.0])
    Bp, Dp = BD(x_q+e1); Bm, Dm = BD(x_q-e1)
    d1B = (Bp - Bm)/2e-4; d1D = (Dp - Dm)/2e-4
    d1w = (mbi_fields(Bp, Dp)[1] - mbi_fields(Bm, Dm)[1])/2e-4

    def Xt_fn(t, m, y, z):
        qq = (t, m, y, z)
        xx = np.array([X_fn(*qq), y, z])
        Xyy = dbar(X_fn, qq, 2, 1e-5); Xzz = dbar(X_fn, qq, 3, 1e-5)
        By, Dy = BD(xx); Py, wy, _, _ = mbi_fields(By, Dy); vy = Py/wy
        return vy[0] - vy[1]*Xyy - vy[2]*Xzz

    dt_Xm = dbar(Xt_fn, q0, 1, 1e-4)
    dt_Xy = dbar(Xt_fn, q0, 2, 1e-4)
    dt_Xz = dbar(Xt_fn, q0, 3, 1e-4)
    dt_Bbar = dtBq + Xt_q*d1B; dt_Dbar = dtDq + Xt_q*d1D; dt_wbar = dtwq + Xt_q*d1w
    dt_rho = dt_wbar*Xm_q + w_q*dt_Xm
    dt_b1 = dt_Bbar[0] - dt_Bbar[1]*Xy_q - B_q[1]*dt_Xy - dt_Bbar[2]*Xz_q - B_q[2]*dt_Xz
    dt_d1 = dt_Dbar[0] - dt_Dbar[1]*Xy_q - D_q[1]*dt_Xy - dt_Dbar[2]*Xz_q - D_q[2]*dt_Xz
    err_rho = float(abs(dt_rho + dbar(lambda *q: state_q(*q)[4]*state_q(*q)[0][2], q0, 2, 1e-4)
                               + dbar(lambda *q: state_q(*q)[4]*state_q(*q)[0][3], q0, 3, 1e-4)))
    lhs_b1 = dt_b1 + dbar(lambda *q: state_q(*q)[5]*state_q(*q)[0][2], q0, 2, 1e-4) + dbar(lambda *q: state_q(*q)[5]*state_q(*q)[0][3], q0, 3, 1e-4)
    rhs_b1 = (dbar(lambda *q: state_q(*q)[0][8] + state_q(*q)[0][7]*state_q(*q)[2], q0, 3, 1e-4)
              - dbar(lambda *q: state_q(*q)[0][9] + state_q(*q)[0][7]*state_q(*q)[3], q0, 2, 1e-4))
    lhs_d1 = dt_d1 + dbar(lambda *q: state_q(*q)[6]*state_q(*q)[0][2], q0, 2, 1e-4) + dbar(lambda *q: state_q(*q)[6]*state_q(*q)[0][3], q0, 3, 1e-4)
    rhs_d1 = (dbar(lambda *q: state_q(*q)[0][6] + state_q(*q)[0][4]*state_q(*q)[3], q0, 2, 1e-4)
              - dbar(lambda *q: state_q(*q)[0][5] + state_q(*q)[0][4]*state_q(*q)[2], q0, 3, 1e-4))

    def M_dX(t, m, y, z):
        st = state_q(t, m, y, z)
        Uq_, Xm_, Xy_, Xz_, rq_, b1_, d1_ = st[:7]
        bet = np.array([b1_, rq_*Uq_[5], rq_*Uq_[6]])
        delt = np.array([d1_, rq_*Uq_[8], rq_*Uq_[9]])
        ev1 = np.array([1.0, 0.0, 0.0])
        M = (np.outer(ev1, ev1) + np.outer(bet, bet) + np.outer(delt, delt)) / rq_
        return M @ np.array([Xm_, Xy_, Xz_])

    dU_bar = np.array([dbar(lambda *q: state_q(*q)[0], q0, 1+a, 1e-4) for a in range(3)])
    rho_Dt_v1 = -sum((Aq[a] @ dU_bar[a])[1] for a in range(3))
    divMdX = sum(dbar(lambda *q, a=a: M_dX(*q)[a], q0, 1+a, 1e-4) for a in range(3))
    err_Xwave = float(abs(rho_Dt_v1 - divMdX))

    # 2+1D minimal surface & co-moving gauge equivalence (where cos Phi > 0!)
    thp = lambda s: 0.35*np.pi*np.exp(-s**2)
    thm = lambda s: 0.30*np.pi*np.exp(-(s-0.2)**2)
    t_, m_ = 0.3, -0.1
    def bg2(tt, mm):
        tp_ = thp(mm+tt); tm_ = thm(mm-tt)
        Ph = 0.5*(tp_+tm_); Ps = 0.5*(tp_-tm_)
        return (np.cos(Ph)*np.cos(Ps), -np.sin(Ph)*np.sin(Ps),
                -np.cos(Ph)*np.sin(Ps), -np.sin(Ph)*np.cos(Ps), np.tan(Ph), np.tan(Ps))
    Xm2, Xt2, pm2, pt2, B22, D32 = bg2(t_, m_)
    psi_x = pm2 / Xm2; psi_t = pt2 - Xt2 * psi_x
    g2 = 1.0 - psi_t**2 + psi_x**2
    w2 = np.sqrt((1+B22**2)*(1+D32**2))
    err_2d = float(max(abs(Xt2*Xm2 + pt2*pm2),
                       abs(Xt2**2 + pt2**2 + Xm2**2 + pm2**2 - 1.0),
                       abs((-psi_t/np.sqrt(g2)) - B22),
                       abs((-psi_x) - D32),
                       abs(w2 - 1.0/Xm2),
                       abs((-D32*B22/w2) - Xt2)))

    return {
        "sym_S": symS, "res_10comp": res10, "err_w": float(abs(dtw + divP)),
        "err_P": float(np.max(np.abs(dtP + divT))),
        "err_constraints": float(max(abs(np.sum(U0**2)-1.0),
                                     np.max(np.abs(U0[0]*U0[1:4] - np.cross(U0[7:10], U0[4:7]))))),
        "err_Lpm_Wmp": lp_errs,
        "max_speed_10k": max_speed, "max_eig_1k": max_eig,
        "max_C0_ratio_10k": max_ratio_C0,
        "err_Am": err_Am, "err_Ay": err_Ay, "err_Az": err_Az, "err_Asym": err_Asym,
        "err_divA": err_divA, "err_rho": err_rho,
        "err_beta1": float(abs(lhs_b1 - rhs_b1)), "err_del1": float(abs(lhs_d1 - rhs_d1)),
        "err_Xwave": err_Xwave, "err_2d_comoving": err_2d,
    }


def check_bessel_and_ode():
    # 1. Exact Bessel J_{-1/4}(K s^2/2) even entire solution for u'' + K^2 s^2 u = 0
    # Choose K_n = 2*(2*pi*n + pi/8) so cos(K_n/2 - pi/8) = 1
    exact_ratio = float(np.sqrt(np.pi) / (np.sqrt(2.0) * gamma(0.75)))
    bessel_rows = []
    for n in [2, 8, 32, 128, 512]:
        K = 2.0 * (2.0*np.pi*n + np.pi/8.0)
        u0 = float((K/4.0)**(-0.25) / gamma(0.75))
        u1 = float(jv(-0.25, 0.5*K))
        # Numerical derivative at s=1
        h = 1e-6
        up1 = float((np.sqrt(1+h)*jv(-0.25, 0.5*K*(1+h)**2) - np.sqrt(1-h)*jv(-0.25, 0.5*K*(1-h)**2))/(2*h))
        ratio = u0 / (abs(u1) + abs(up1)/K)
        bessel_rows.append({"n": n, "K": round(K, 4), "ratio_over_K14": round(ratio / K**0.25, 6),
                            "asymp": round(exact_ratio, 6)})

    # 2. Propagator sup_{0 < s <= s' <= 1} sqrt(s s') |K S(s,s')[0,1]| and recovery |u(-1)|
    prop_rows = []
    for km in (0.0, 5.0):
        for K in (10.0, 40.0, 160.0, 640.0):
            mx_ss = 0.0
            for sp in [1.0, 0.5, 0.25, 0.1, 0.03]:
                s_eval = np.geomspace(1e-4 if sp > 1e-4 else sp, sp, 120)[::-1]
                sol = solve_ivp(lambda s, y: [y[1], -(km*km + K*K*s*s)*y[0]],
                                [sp, float(s_eval[-1])], [0.0, 1.0], t_eval=s_eval,
                                rtol=1e-9, atol=1e-11, method="DOP853")
                vals = np.sqrt(sol.t * sp) * np.abs(K * sol.y[0])
                mx_ss = max(mx_ss, float(np.max(vals)))
            # Recovery from s=1 to s=-1
            om1 = np.sqrt(km*km + K*K)
            s_ic1 = solve_ivp(lambda s, y: [y[1], -(km*km + K*K*s*s)*y[0]],
                              [1.0, -1.0], [1.0/om1, 0.0], rtol=1e-9, atol=1e-11, method="DOP853")
            s_ic2 = solve_ivp(lambda s, y: [y[1], -(km*km + K*K*s*s)*y[0]],
                              [1.0, -1.0], [0.0, 1.0], rtol=1e-9, atol=1e-11, method="DOP853")
            e_m1_1 = np.sqrt(s_ic1.y[1,-1]**2 + om1**2 * s_ic1.y[0,-1]**2)
            e_m1_2 = np.sqrt(s_ic2.y[1,-1]**2 + om1**2 * s_ic2.y[0,-1]**2)
            # Peak at s=0 for E(1)=1
            s0_1 = solve_ivp(lambda s, y: [y[1], -(km*km + K*K*s*s)*y[0]],
                             [1.0, 0.0], [1.0/om1, 0.0], rtol=1e-9, atol=1e-11, method="DOP853")
            s0_2 = solve_ivp(lambda s, y: [y[1], -(km*km + K*K*s*s)*y[0]],
                             [1.0, 0.0], [0.0, 1.0], rtol=1e-9, atol=1e-11, method="DOP853")
            ku0 = max(K*abs(s0_1.y[0,-1]), K*abs(s0_2.y[0,-1]))
            prop_rows.append({"km": km, "K": int(K), "sup_sqrt_ss_KS": round(mx_ss, 5),
                              "Ku0_over_K14": round(float(ku0 / K**0.25), 5),
                              "E_m1_over_E1": round(float(max(e_m1_1, e_m1_2)), 5)})
    return {"exact_bessel_const": exact_ratio, "bessel_rows": bessel_rows, "prop_rows": prop_rows}


def run_beta1_wave(K, N, A1, A2, T=2.40, L=8.0, ic="beta"):
    m = np.linspace(-L/2, L/2, N, endpoint=False)
    dm = L / N
    km = 2.0*np.pi*np.fft.fftfreq(N, d=dm)
    filt = np.abs(km) < (2.0/3.0)*(np.pi/dm)
    dmm = lambda f: np.fft.ifft(-(km**2) * np.fft.fft(f)).real
    tstar = find_tstar_pol(A1, A2, L=L, N=1024)

    def c2_fn(t):
        tp = bump(m + t - 1.8, A1)
        tm = bump(m - t + 1.8, A2)
        return np.cos(0.5*(tp + tm))**2

    g = np.exp(-(m/0.12)**2)
    y = np.zeros((2, N))
    if ic == "beta":
        y[0] = g
        n0 = float(np.sqrt(dm * np.sum(y[0]**2)))
    else:
        y[1] = g
        n0 = float(np.sqrt(dm * np.sum(y[1]**2)))

    def rhs(t, y_):
        u, ut = y_
        utt = dmm(u) - K*K*c2_fn(t)*u
        return np.fft.ifft(filt * np.fft.fft(np.vstack([ut, utt]), axis=-1), axis=-1).real

    dt = min(0.3*dm, 0.2/K)
    nsteps = int(np.ceil(T/dt))
    dt = T / nsteps
    targets = [tstar, 1.80, 2.40]
    out = {}
    for s in range(nsteps):
        t = s*dt
        k1 = rhs(t, y); k2 = rhs(t+0.5*dt, y+0.5*dt*k1)
        k3 = rhs(t+0.5*dt, y+0.5*dt*k2); k4 = rhs(t+dt, y+dt*k3)
        y = y + (dt/6.0)*(k1 + 2*k2 + 2*k3 + k4)
        tn = t + dt
        for tgt in targets:
            key = "tstar" if tgt == tstar else f"{tgt:.2f}"
            if key not in out and tn >= tgt - 0.5*dt:
                val = float(np.sqrt(dm * np.sum(y[0]**2)) / n0)
                if ic == "ut":
                    val *= K
                out[key] = round(val, 5)
    return {"K": K, "N": N, "tstar": round(tstar, 4), "L2": out}


def run_pl_14var(K, ky, N, A1, A2, mode="full3d", T=2.40, L=8.0, unpol=False, phi_rot=0.8):
    m = np.linspace(-L/2, L/2, N, endpoint=False)
    dm = L / N
    km = 2.0*np.pi*np.fft.fftfreq(N, d=dm)
    filt = np.abs(km) < (2.0/3.0)*(np.pi/dm)
    spec_dm = lambda f: np.fft.ifft(1j * km * np.fft.fft(f, axis=-1), axis=-1)

    if not unpol:
        bg_fn = lambda t: pol_bg(m, t, A1, A2)[0]
        tstar = find_tstar_pol(A1, A2, L=L, N=1024)
    else:
        bg_fn = lambda t: unpol_bg(m, t, A1, A2, phi_rot)
        tstar = find_tstar_unpol(A1, A2, phi_rot, L=L, N=1024)

    def bg_dt(t):
        h = 1e-6
        return (bg_fn(t+h) - bg_fn(t-h)) / (2*h)

    # Exact constraint-satisfying IC supported in |m|<0.25 where U0=(1,0,...,0)
    g = np.exp(-(m/0.12)**2)
    y = np.zeros((14, N), dtype=complex)
    if mode == "full3d":
        h = g / max(K, 1)
        dh = spec_dm(h)
        y[4] = -1j*K*h; y[6] = dh      # dB = curl(0, h, 0)
        y[7] = 1j*ky*h; y[8] = -dh     # dD = curl(0, 0, h)
        y[12] = y[4].copy(); y[13] = y[7].copy()
    elif mode == "dd1":
        y[7] = -1j*g; y[9] = spec_dm(g) / K
        y[13] = y[7].copy()
    elif mode == "db1":
        h = g / max(K, 1); dh = spec_dm(h)
        y[4] = -1j*K*h; y[6] = dh; y[8] = -dh
        y[12] = y[4].copy()

    def rhs(t, y_):
        U0 = bg_fn(t); dtU0 = bg_dt(t)
        dU = y_[:10]; dX = y_[10]; drho = y_[11]; db1 = y_[12]; dd1 = y_[13]
        dXy = 1j*ky*dX; dXz = 1j*K*dX
        dUm = spec_dm(U0); dU_m = spec_dm(dU)
        tau, v1 = U0[0], U0[1]
        b2, b3, d2, d3 = U0[5], U0[6], U0[8], U0[9]
        # Note: background has v2=v3=b1=d1=0, Xy=Xz=beta1=del1=0, rho=1
        res = apply_A_vec(1.0, 0.0, 0.0, 0.0, 0.0, dU_m)
        res += apply_A_vec(0.0, -dXy, -dXz, db1, dd1, dUm)
        res += apply_A_vec(0.0, tau, 0.0, b2, d2, 1j*ky*dU)
        res += apply_A_vec(0.0, 0.0, tau, b3, d3, 1j*K*dU)
        dt_dU = -res - drho[None]*dtU0
        dt_dX = dU[1]
        dt_drho = -(1j*ky*dU[2] + 1j*K*dU[3])
        dt_db1 = 1j*K*dU[8] - 1j*ky*dU[9]
        dt_dd1 = 1j*ky*dU[6] - 1j*K*dU[5]
        out = np.vstack([dt_dU, dt_dX[None], dt_drho[None], dt_db1[None], dt_dd1[None]])
        return np.fft.ifft(filt * np.fft.fft(out, axis=-1), axis=-1)

    y0_n = float(np.sqrt(dm * np.sum(np.abs(y[:10])**2)))
    dt = min(0.3*dm, 0.2/max(K, ky, 1))
    nsteps = int(np.ceil(T/dt))
    dt = T / nsteps
    targets = [tstar, 1.80, 2.40]
    out = {}
    max_c = 0.0
    for s in range(nsteps):
        t = s*dt
        k1 = rhs(t, y); k2 = rhs(t+0.5*dt, y+0.5*dt*k1)
        k3 = rhs(t+0.5*dt, y+0.5*dt*k2); k4 = rhs(t+dt, y+dt*k3)
        y = y + (dt/6.0)*(k1 + 2*k2 + 2*k3 + k4)
        tn = t + dt
        for tgt in targets:
            key = "tstar" if tgt == tstar else f"{tgt:.2f}"
            if key not in out and tn >= tgt - 0.5*dt:
                U0 = bg_fn(tn); tau = U0[0]
                b2, b3, d2, d3 = U0[5], U0[6], U0[8], U0[9]
                dU = y[:10]; dX = y[10]; drho = y[11]; db1 = y[12]; dd1 = y[13]
                dXm = spec_dm(dX)
                c_b1 = float(np.max(np.abs(dU[4] - (tau*db1 + (b2*1j*ky + b3*1j*K)*dX)))/y0_n)
                c_d1 = float(np.max(np.abs(dU[7] - (tau*dd1 + (d2*1j*ky + d3*1j*K)*dX)))/y0_n)
                c_Xm = float(np.max(np.abs(dXm - (drho*tau + dU[0])))/y0_n)
                c_U = float(np.max(np.abs(np.sum(U0*dU, axis=0)))/y0_n)
                ce = max(c_b1, c_d1, c_Xm, c_U)
                max_c = max(max_c, ce)
                out[key] = {
                    "dU": round(float(np.sqrt(dm*np.sum(np.abs(dU)**2))/y0_n), 4),
                    "db1": round(float(np.sqrt(dm*np.sum(np.abs(db1)**2))/y0_n), 4),
                    "dd1": round(float(np.sqrt(dm*np.sum(np.abs(dd1)**2))/y0_n), 4),
                    "dXz": round(float(np.sqrt(dm*np.sum(np.abs(1j*K*dX)**2))/y0_n), 4),
                    "drho": round(float(np.sqrt(dm*np.sum(np.abs(drho)**2))/y0_n), 4),
                    "c_err": float(f"{ce:.2e}"),
                }
    return {"mode": mode, "unpol": unpol, "A": [round(A1/np.pi, 2), round(A2/np.pi, 2)],
            "K": K, "ky": ky, "N": N, "tstar": round(tstar, 4), "max_c": float(f"{max_c:.2e}"), "snaps": out}


def verify_decoupling():
    """Verify exact equivalence of 14-var PL linearized system (ky=0, pol bg) with:
    (a) Exact Polarization II wave eq: d_t^2(db1) - d_m^2(db1) + K^2 cos^2(Phi) db1 = 0
    (b) Exact Polarization I 3-scalar system for (dX, dpsi, drho).
    """
    L = 8.0; N = 512; K = 20.0
    m = np.linspace(-L/2, L/2, N, endpoint=False)
    dm = L / N; km = 2.0*np.pi*np.fft.fftfreq(N, d=dm)
    filt = np.abs(km) < (2.0/3.0)*(np.pi/dm)
    spec_dm = lambda f: np.fft.ifft(1j * km * np.fft.fft(f, axis=-1), axis=-1)
    dmm = lambda f: np.fft.ifft(-(km**2) * np.fft.fft(f)).real
    A1, A2 = 0.5*np.pi, 0.8*np.pi
    tstar = find_tstar_pol(A1, A2, L=L, N=1024)
    T = tstar  # compare right at t*!
    g = np.exp(-(m/0.12)**2)

    def bg_fn(t): return pol_bg(m, t, A1, A2)[0]
    def bg_dt(t): return (bg_fn(t+1e-6) - bg_fn(t-1e-6))/2e-6
    def bg_dm_fn(t): return spec_dm(bg_fn(t)).real
    # (a) Polarization II: div dB = 0 via h = g/K => dB1=-iKh, dB3=dm h, dbeta1=dB1
    y_pl = np.zeros((14, N), dtype=complex)
    h = g / K
    y_pl[4] = -1j*K*h; y_pl[6] = spec_dm(h); y_pl[12] = y_pl[4].copy()
    y_b1 = np.zeros((2, N), dtype=complex); y_b1[0] = y_pl[12].copy()
    def rhs_pl(t, y_):
        U0 = bg_fn(t); dtU0 = bg_dt(t); dUm = spec_dm(U0)
        dU = y_[:10]; dX = y_[10]; drho = y_[11]; db1 = y_[12]; dd1 = y_[13]
        res = apply_A_vec(1.0, 0.0, 0.0, 0.0, 0.0, spec_dm(dU))
        res += apply_A_vec(0.0, 0.0, -1j*K*dX, db1, dd1, dUm)
        res += apply_A_vec(0.0, 0.0, U0[0], 0.0, U0[9], 1j*K*dU)
        out = np.vstack([-res - drho[None]*dtU0, dU[1][None], (-1j*K*dU[3])[None],
                         (1j*K*dU[8])[None], (-1j*K*dU[5])[None]])
        return np.fft.ifft(filt * np.fft.fft(out, axis=-1), axis=-1)
    def rhs_b1(t, y_):
        _, Ph, _ = pol_bg(m, t, A1, A2)
        u, ut = y_
        utt = np.fft.ifft(-(km**2)*np.fft.fft(u)) - K*K*(np.cos(Ph)**2)*u
        return np.fft.ifft(filt * np.fft.fft(np.vstack([ut, utt]), axis=-1), axis=-1)
    dt = min(0.3*dm, 0.2/K); nsteps = int(np.ceil(T/dt)); dt = T/nsteps
    for s in range(nsteps):
        t = s*dt
        k1=rhs_pl(t,y_pl); k2=rhs_pl(t+0.5*dt,y_pl+0.5*dt*k1); k3=rhs_pl(t+0.5*dt,y_pl+0.5*dt*k2); k4=rhs_pl(t+dt,y_pl+dt*k3)
        y_pl = y_pl + (dt/6)*(k1+2*k2+2*k3+k4)
        j1=rhs_b1(t,y_b1); j2=rhs_b1(t+0.5*dt,y_b1+0.5*dt*j1); j3=rhs_b1(t+0.5*dt,y_b1+0.5*dt*j2); j4=rhs_b1(t+dt,y_b1+dt*j3)
        y_b1 = y_b1 + (dt/6)*(j1+2*j2+2*j3+j4)
    err_pol2 = float(np.sqrt(dm * np.sum(np.abs(y_pl[12] - y_b1[0])**2)))

    # (b) Polarization I: dd1(0) = -i g, dd3(0) = dm g / K <=> p(0) = -g / K, pt(0)=X=Xt=r=rt=0
    y_pl = np.zeros((14, N), dtype=complex)
    y_pl[7] = -1j*g; y_pl[9] = spec_dm(g)/K; y_pl[13] = -1j*g
    y_3s = np.zeros((6, N), dtype=float); y_3s[2] = -g/K
    def rhs_3s(t, y_):
        U0 = bg_fn(t); tau, d3 = U0[0], U0[9]
        dUm = bg_dm_fn(t); taum, d3m = dUm[0], dUm[9]
        X, Xt, p, pt, r, rt = y_
        rm = spec_dm(r).real; Xm = spec_dm(X).real; pm = spec_dm(p).real
        Xtt = dmm(X) - K*K*d3*(tau*p + d3*X) - tau*rm - 2*taum*r
        ptt = dmm(p) - K*K*tau*(tau*p + d3*X) + d3*rm + 2*d3m*r
        rtt = K*K*(tau*Xm - taum*X - d3*pm + d3m*p - (tau*tau + d3*d3)*r)
        return np.fft.ifft(filt * np.fft.fft(np.vstack([Xt, Xtt, pt, ptt, rt, rtt]), axis=-1), axis=-1).real
    for s in range(nsteps):
        t = s*dt
        k1=rhs_pl(t,y_pl); k2=rhs_pl(t+0.5*dt,y_pl+0.5*dt*k1); k3=rhs_pl(t+0.5*dt,y_pl+0.5*dt*k2); k4=rhs_pl(t+dt,y_pl+dt*k3)
        y_pl = y_pl + (dt/6)*(k1+2*k2+2*k3+k4)
        j1=rhs_3s(t,y_3s); j2=rhs_3s(t+0.5*dt,y_3s+0.5*dt*j1); j3=rhs_3s(t+0.5*dt,y_3s+0.5*dt*j2); j4=rhs_3s(t+dt,y_3s+dt*j3)
        y_3s = y_3s + (dt/6)*(j1+2*j2+2*j3+j4)
    # Match: dd1 = iK p, dX = X, drho = r
    err_pol1_d1 = float(np.sqrt(dm * np.sum(np.abs(y_pl[13] - 1j*K*y_3s[2])**2)))
    err_pol1_r  = float(np.sqrt(dm * np.sum(np.abs(y_pl[11] - y_3s[4])**2)))
    err_pol1_X  = float(np.sqrt(dm * np.sum(np.abs(y_pl[10] - y_3s[0])**2)))
    return {"err_pol2_beta1": err_pol2, "err_pol1_del1": err_pol1_d1,
            "err_pol1_rho": err_pol1_r, "err_pol1_X": err_pol1_X}


def main():
    t0 = time.time()
    lines = []
    def log(s):
        print(s, flush=True)
        lines.append(s)

    log("=== PC-001618 Verification Suite ===")
    alg = check_algebra()
    log("\n[1] Exact Algebraic Identities & Universal Bounds")
    for k, v in alg.items():
        log(f"  {k}: {v}")

    dec = verify_decoupling()
    log("\n[2] Exact Polarization I / II Decoupling (asym_pol A=(0.50,0.80)pi, K=20, N=512, at t*)")
    for k, v in dec.items():
        log(f"  {k}: {v:.3e}")

    ode = check_bessel_and_ode()
    log("\n[3] Exact Bessel Lower Bound & Adiabatic Propagator (u'' + (km^2 + K^2 s^2) u = 0)")
    log(f"  exact asymptotic constant sqrt(pi)/(sqrt(2)*Gamma(3/4)) = {ode['exact_bessel_const']:.6f}")
    for r in ode["bessel_rows"]:
        log(f"  n={r['n']:3d} K={r['K']:10.4f} ratio/K^(1/4)={r['ratio_over_K14']:.6f} (asymp {r['asymp']:.6f})")
    for r in ode["prop_rows"]:
        log(f"  km={r['km']:.1f} K={r['K']:3d} sup_sqrt(ss')|KS|={r['sup_sqrt_ss_KS']:.5f} "
            f"Ku(0)/K^(1/4)={r['Ku0_over_K14']:.5f} E(-1)/E(1)={r['E_m1_over_E1']:.5f}")

    log("\n[4] Exact Polarization II (beta1) Wave Equation — Convergence & K-scaling")
    beta_rows = []
    for label, A1, A2 in [("sym_pol", 0.6*np.pi, 0.6*np.pi), ("asym_pol", 0.5*np.pi, 0.8*np.pi)]:
        log(f"  --- {label} A=({A1/np.pi:.2f},{A2/np.pi:.2f})pi ---")
        for K, N in [(10, 512), (20, 512), (40, 512), (40, 1024), (80, 1024), (160, 1024), (160, 2048)]:
            r = run_beta1_wave(K, N, A1, A2, ic="beta")
            r["label"] = label
            beta_rows.append(r)
            s_ = r["L2"]
            log(f"  K={K:3d} N={N:4d} t*={r['tstar']:.4f}: L2(t*)={s_['tstar']:.5f} "
                f"(/{K**0.25:.3f}={s_['tstar']/K**0.25:.4f}) L2(1.80)={s_['1.80']:.5f} L2(2.40)={s_['2.40']:.5f}")

    log("\n[5] Exact 14-Variable Partial-Lagrangian Linearized System — Convergence & K-scaling")
    pl_rows = []
    configs = [
        ("full3d", False, 0.6*np.pi, 0.6*np.pi, [(10,5,512),(20,10,512),(40,20,512),(40,20,1024),(80,40,1024)]),
        ("dd1",    False, 0.6*np.pi, 0.6*np.pi, [(10,0,512),(20,0,512),(40,0,512),(40,0,1024),(80,0,1024),(80,0,2048)]),
        ("full3d", True,  0.6*np.pi, 0.6*np.pi, [(10,5,512),(20,10,512),(40,20,512),(40,20,1024)]),
        ("db1",    False, 0.5*np.pi, 0.8*np.pi, [(20,0,512),(40,0,512),(40,0,1024),(80,0,1024)]),
    ]
    for mode, unpol, A1, A2, grid in configs:
        log(f"  --- mode={mode} unpol={unpol} A=({A1/np.pi:.2f},{A2/np.pi:.2f})pi ---")
        for K, ky, N in grid:
            r = run_pl_14var(K, ky, N, A1, A2, mode=mode, unpol=unpol)
            pl_rows.append(r)
            st = r["snaps"]["tstar"]; s2 = r["snaps"]["2.40"]
            log(f"  K={K:3d} ky={ky:2d} N={N:4d} t*={r['tstar']:.4f}: "
                f"t*=(|dU|={st['dU']:.4f},|b1|={st['db1']:.4f},|d1|={st['dd1']:.4f},|Xz|={st['dXz']:.2f},|r|={st['drho']:.2f}) "
                f"2.4=(|dU|={s2['dU']:.3f},|d1|={s2['dd1']:.2f},|Xz|={s2['dXz']:.2f},|r|={s2['drho']:.2f}) c={r['max_c']:.1e}")

    elapsed = round(time.time() - t0, 2)
    log(f"\nTotal runtime: {elapsed}s")

    data = {"algebra": alg, "decoupling": dec, "ode_bessel": ode,
            "beta1_wave": beta_rows, "pl_14var": pl_rows, "runtime_sec": elapsed}
    with open(os.path.join(OUT_DIR, "verification_data.json"), "w") as f:
        json.dump(data, f, indent=2)
    with open(os.path.join(OUT_DIR, "verification_output.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
