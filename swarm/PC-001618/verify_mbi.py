#!/usr/bin/env python3
"""Numerical checks for PC-001618. Requires Python 3, NumPy and SciPy.

Run from this folder:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
  python3 -B verify_mbi.py

Default outputs beside this file: verification_data.json, verification_output.txt.
Use --review-only for contact/sign checks and the comparisons in Section 8.4.
Use --refine-ratio for the fixed-grid, half-time-step endpoint comparison.
Both options require the saved solution data and write only to stdout.
"""
import argparse
from functools import lru_cache
import json
import os

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import jv, jvp, gamma

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
PROFILES = {"sym_pol": (0.6*np.pi, 0.6*np.pi),
            "asym_pol": (0.5*np.pi, 0.8*np.pi)}
RADIUS, SHIFT, LENGTH = 1.5, 1.8, 8.0
DD1_GRIDS = [(10, 512), (20, 512), (40, 1024), (80, 2048)]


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


def bump(s, A, r0=RADIUS):
    """C^4 cut-off polynomial used in the numerical examples."""
    r = np.asarray(s) / r0
    return A * np.maximum(1.0 - r**2, 0.0)**5


def bump_prime(s, A, r0=RADIUS):
    r = np.asarray(s) / r0
    return (-10.0*A/r0)*r*np.maximum(1.0-r**2, 0.0)**4


def angles(m, t, A1, A2):
    return bump(m+t-SHIFT, A1), bump(m-t+SHIFT, A2)


def phi_psi(m, t, A1, A2):
    p, q = angles(m, t, A1, A2)
    return 0.5*(p+q), 0.5*(p-q)


@lru_cache(maxsize=None)
def first_contact(A1, A2):
    """First Phi=pi/2 on the two profiles used here. Rotation leaves X_m unchanged.

    With d=SHIFT-t, Phi is maximal in [-d,d] by radial monotonicity
    of the bumps. Phi(lambda*d,SHIFT-d) is nonincreasing as a function
    of d for fixed lambda in [-1,1]. On 0 <= d <= 0.5 both bumps are
    polynomial throughout that interval, so all stationary points can
    be checked instead of tracking a single local maximum.
    """
    def peak(d):
        x = Polynomial([0., 1.])
        poly = (A1*(1-((x-d)/RADIUS)**2)**5
                + A2*(1-((x+d)/RADIUS)**2)**5)/2
        points = [-d, d]
        points += [z.real for z in poly.deriv().roots()
                   if abs(z.imag) < 1e-9 and -d < z.real < d]
        m = max(points, key=poly)
        return float(poly(m)), float(m)

    d = brentq(lambda d: peak(d)[0]-np.pi/2, 0., 0.5,
               xtol=1e-14, rtol=1e-14)
    t, m = SHIFT-d, peak(d)[1]
    phi, psi = phi_psi(m, t, A1, A2)
    dp, dm = bump_prime(m-d, A1), bump_prime(m+d, A2)
    a = (dp-dm)/2
    if abs(phi-np.pi/2) > 1e-12 or abs(dp+dm) > 1e-11 or a <= 0.:
        raise ArithmeticError("first-contact residual")
    return dict(t=float(t), m=float(m), psi=float(psi), a=float(a),
                v1=float(-np.sin(psi)), A=float(a*np.cos(psi)),
                phi_residual=float(phi-np.pi/2), phi_m=float((dp+dm)/2))


def sign_check(A1, A2, M=10):
    """Cross-check (6.5) and the endpoint expansions (6.6)."""
    contact = first_contact(A1, A2)
    t, m, v, A = (contact[k] for k in ('t','m','v1','A'))
    samples = []
    x, w = np.polynomial.legendre.leggauss(16)
    for s in (1e-3, 5e-4, 2.5e-4, 1.25e-4):
        ml, mr = m-M*s, m+M*s
        phi, psi = phi_psi(np.array([ml,mr]), t-s, A1, A2)
        tau = np.cos(phi)*np.cos(psi)
        velocity = -np.sin(phi)*np.sin(psi)
        left, right = velocity[0]-tau[0], velocity[1]+tau[1]
        assert abs(left+np.cos(angles(ml,t-s,A1,A2)[1])) < 1e-13
        assert abs(right-np.cos(angles(mr,t-s,A1,A2)[0])) < 1e-13
        theta, eta = phi_psi(m+M*s*x, t-s, A1, A2)
        dx = M*s*np.dot(w,np.cos(theta)*np.cos(eta))
        margin = A*(M-2)*s
        assert left-v > margin and right-v < -margin
        samples.append(dict(s=s, Wminus_left=float(left), Wplus_right=float(right),
                            relative_left=float((left-v)/(A*s)),
                            relative_right=float((right-v)/(A*s)),
                            dx_over_2AMs2=float(dx/(2*A*M*s*s)),
                            Tc_over_s=float(dx/(margin*s))))
    return dict(contact=contact, M=M, samples=samples)


def posted_tstar(A1, A2):
    """Original threshold and grid, for the old dd1 comparison only."""
    m = np.linspace(-LENGTH/2, LENGTH/2, 1024, endpoint=False)
    for t in np.linspace(0., 2.5, 5001):
        phi, _ = phi_psi(m, t, A1, A2)
        if np.max(phi) >= np.pi/2:
            return float(t)
    raise ArithmeticError("threshold not reached")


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

    # Characteristic crossing identity + universal constant C0 = sqrt(2)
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

    # Sample the bound with C0 = sqrt(2) and optical speed bound <= 1 on 10,000 random states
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
    # 1. Even entire extension of sqrt(s)*J_{-1/4}(K*s**2/2) from s > 0.
    # Choose K_n = 2*(2*pi*n + pi/8) so cos(K_n/2 - pi/8) = 1
    exact_ratio = float(np.sqrt(np.pi) / (np.sqrt(2.0) * gamma(0.75)))
    bessel_rows = []
    for n in [2, 8, 32, 128, 512]:
        K = 2.0 * (2.0*np.pi*n + np.pi/8.0)
        u0 = float((K/4.0)**(-0.25) / gamma(0.75))
        u1 = float(jv(-0.25, 0.5*K))
        # Chain rule for sqrt(s)*J_{-1/4}(K*s**2/2) at s=1.
        up1 = float(0.5*u1+K*jvp(-0.25,0.5*K))
        ratio = u0 / (abs(u1) + abs(up1)/K)
        bessel_rows.append({"n": n, "K": round(K, 4), "ratio_over_K14": round(ratio / K**0.25, 6),
                            "asymp": round(exact_ratio, 6)})

    # 2. Sample the weighted propagator and the model endpoint energies.
    prop_rows = []
    for km in (0.0, 5.0):
        for K in (10.0, 40.0, 160.0, 640.0):
            mx_ss = 0.0
            for sp in [1.0, 0.5, 0.25, 0.1, 0.03]:
                s_eval = np.geomspace(1e-4 if sp > 1e-4 else sp, sp, 120)[::-1]
                sol = solve_ivp(lambda s, y: [y[1], -(km*km + K*K*s*s)*y[0]],
                                [sp, float(s_eval[-1])], [0.0, 1.0], t_eval=s_eval,
                                rtol=1e-9, atol=1e-11, method="DOP853")
                assert sol.success
                vals = np.sqrt(sol.t * sp) * np.abs(K * sol.y[0])
                mx_ss = max(mx_ss, float(np.max(vals)))
            # Compare sqrt(E(-1)/E(1)) for the two normalized initial vectors.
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
            assert all(s.success for s in [s_ic1,s_ic2,s0_1,s0_2])
            ku0 = max(K*abs(s0_1.y[0,-1]), K*abs(s0_2.y[0,-1]))
            prop_rows.append({"km": km, "K": int(K), "sample_max_sqrt_ss_KS": round(mx_ss, 5),
                              "Ku0_over_K14": round(float(ku0 / K**0.25), 5),
                              "sqrt_E_m1_over_E1": round(float(max(e_m1_1, e_m1_2)), 5)})
    return {"exact_bessel_const": exact_ratio, "bessel_rows": bessel_rows, "prop_rows": prop_rows}


def plane(m, t, A1, A2, rotation=0.):
    """U_0, U_{0,m} and U_{0,t} from (3.8)-(3.10).

    The unpolarized test rotates the second sphere curve by rotation
    in the (u_-,v_-) plane. In particular its tau is unchanged.
    """
    p, q = angles(m, t, A1, A2)
    pp = bump_prime(m+t-SHIFT, A1)
    qp = bump_prime(m-t+SHIFT, A2)
    cp, sp = 0.5*np.cos(p), 0.5*np.sin(p)
    cq, sq = 0.5*np.cos(q), 0.5*np.sin(q)
    cr, sr = np.cos(rotation), np.sin(rotation)

    def assemble(fp, up, fm, um):
        u = np.zeros((10, len(m)))
        u[0] = fp+fm
        u[1] = fp-fm
        u[5] = up+cr*um
        u[6] = sr*um
        u[8] = sr*um
        u[9] = up-cr*um
        return u

    U = assemble(cp, sp, cq, sq)
    Um = assemble(-sp*pp, cp*pp, -sq*qp, cq*qp)
    Ut = assemble(-sp*pp, cp*pp, sq*qp, -cq*qp)
    return U, Um, Ut


class Grid:
    def __init__(self, N):
        self.N, self.dm = N, LENGTH/N
        self.m = np.linspace(-LENGTH/2, LENGTH/2, N, endpoint=False)
        self.k = 2*np.pi*np.fft.fftfreq(N, d=self.dm)
        self.keep = np.abs(self.k) < (2./3.)*(np.pi/self.dm)

    def dm1(self, x):
        return np.fft.ifft(1j*self.k*np.fft.fft(x))

    def dm2(self, x):
        return np.fft.ifft(-self.k**2*np.fft.fft(x))

    def filter(self, x):
        return np.fft.ifft(self.keep*np.fft.fft(x))

    def norm(self, x):
        return float(np.sqrt(self.dm*np.sum(np.abs(x)**2)))

    def timestep(self, K, ky=0):
        dt = min(0.3*self.dm, 0.2/max(abs(K), abs(ky), 1))
        return 2.4/int(np.ceil(2.4/dt))


def rk4_step(rhs, t, state, dt):
    k1 = rhs(t, state)
    k2 = rhs(t+dt/2, state+dt/2*k1)
    k3 = rhs(t+dt/2, state+dt/2*k2)
    k4 = rhs(t+dt, state+dt*k3)
    return state + (dt/6)*(k1+2*k2+2*k3+k4)


def snapshots(rhs, state, dt, targets):
    """An independent fractional last step to each off-grid target.

    Every regular step starts at j*dt. The diagnostic steps do not
    alter the main trajectory or the time steps used in comparisons.
    """
    j = 0
    for key, target in sorted(targets.items(), key=lambda pair: pair[1]):
        n = int(np.floor(target/dt+1.e-11))
        while j < n:
            state = rk4_step(rhs, j*dt, state, dt)
            j += 1
        h = target-j*dt
        yield key, target, (state if h < 1.e-14 else rk4_step(rhs, j*dt, state, h))


def scalar_rhs(grid, K, A1, A2):
    def rhs(t, y):
        phi, _ = phi_psi(grid.m, t, A1, A2)
        u, ut = y
        utt = grid.dm2(u)-K**2*np.cos(phi)**2*u
        return grid.filter(np.stack((ut, utt)))
    return rhs


def run_beta1_wave(K, N, label, dt_factor=1., dt_fixed=None):
    A1, A2 = PROFILES[label]
    grid = Grid(N)
    g = np.exp(-(grid.m/0.12)**2)
    y = np.stack((g, np.zeros_like(g))).astype(complex)
    dt = grid.timestep(K)*dt_factor if dt_fixed is None else dt_fixed
    tstar = first_contact(A1, A2)['t']
    targets = {"tstar": tstar, "1.80": 1.80, "2.40": 2.40}
    out = {k: grid.norm(state[0])/grid.norm(g)
           for k, _, state in snapshots(scalar_rhs(grid,K,A1,A2), y, dt, targets)}
    return dict(K=K, N=N, label=label, tstar=tstar, dt=dt, L2=out)


def initial_state(grid, K, ky, mode, U, posted=False):
    """Prescribe divergence-free linearized fluxes, with delta X(0)=0.

    'posted' is solely for replay of the original nearest-step dd1 data.
    That initialization used the vacuum relation throughout the grid.
    """
    g = np.exp(-(grid.m/0.12)**2)
    h, dh = g/K, grid.dm1(g/K)
    b = np.zeros((3,grid.N), dtype=complex)
    d = np.zeros_like(b)
    if mode in ('full3d','db1','pol2_zero_velocity'):
        b[0], b[2] = -1j*K*h, dh
        if mode != 'pol2_zero_velocity':
            d[0], d[1] = 1j*ky*h, -dh
    elif mode == 'dd1' and ky == 0:
        d[0], d[2] = -1j*g, grid.dm1(g)/K
    else:
        raise ValueError((mode,ky))
    y = np.zeros((14,grid.N), dtype=complex)
    y[12], y[13] = b[0], d[0]
    if posted:
        assert mode == 'dd1'
        y[4:7], y[7:10] = b, d
        return y

    tau = U[0]
    B, D = U[4:7]/tau, U[7:10]/tau
    # b,d are variations of (B_1, X_m B_perp),(D_1, X_m D_perp).
    dB, dD = b.copy(), d.copy()
    dB[1:] /= tau
    dD[1:] /= tau
    _, _, E, H = mbi_fields(B, D)
    dP = np.cross(dD,B,axis=0)+np.cross(D,dB,axis=0)
    dw = np.sum(E*dD+H*dB, axis=0)
    y[11] = tau*dw
    y[1:4], y[4:7], y[7:10] = tau*dP, tau*dB, tau*dD
    y[:10] -= U*y[11]
    return y


def residuals(grid, K, ky, U, y, norm0):
    """Max pointwise residuals normalized by ||delta U(0)||_2."""
    tau, v, b, d = U[0], U[1:4], U[4:7], U[7:10]
    du, X, r, db1, dd1 = y[:10], y[10], y[11], y[12], y[13]
    db, dd = du[4:7], du[7:10]
    terms = {
        "unit": np.sum(U*du, axis=0),
        "momentum": tau*du[1:4]+v*du[0]-np.cross(dd,b,axis=0)-np.cross(d,db,axis=0),
        "Xm": grid.dm1(X)-r*tau-du[0],
        "beta1": db[0]-tau*db1-1j*(ky*b[1]+K*b[2])*X,
        "delta1": dd[0]-tau*dd1-1j*(ky*d[1]+K*d[2])*X,
        "div_beta": grid.dm1(db1)+1j*ky*(db[1]+r*b[1])+1j*K*(db[2]+r*b[2]),
        "div_delta": grid.dm1(dd1)+1j*ky*(dd[1]+r*d[1])+1j*K*(dd[2]+r*d[2]),
    }
    return {k: float(np.max(np.abs(entry))/norm0) for k,entry in terms.items()}


def linear_rhs(grid, K, ky, A1, A2, rotation=0., posted=False):
    @lru_cache(maxsize=2)
    def background(t):
        if not posted:
            return plane(grid.m,t,A1,A2,rotation)

        # Replay the original polarized formulas and derivative choices.
        def old_u(time):
            phi, psi = phi_psi(grid.m, time, A1, A2)
            u = np.zeros((10, grid.N))
            u[0] = np.cos(phi)*np.cos(psi)
            u[1] = -np.sin(phi)*np.sin(psi)
            u[5] = np.sin(phi)*np.cos(psi)
            u[9] = np.cos(phi)*np.sin(psi)
            return u
        u = old_u(t)
        return u, grid.dm1(u), (old_u(t+1.e-6)-old_u(t-1.e-6))/2.e-6

    def rhs(t, y):
        U, Um, Ut = background(t)
        du, X, r, db1, dd1 = y[:10], y[10], y[11], y[12], y[13]
        res = apply_A_vec(1.,0.,0.,0.,0.,grid.dm1(du))
        res += apply_A_vec(0.,-1j*ky*X,-1j*K*X,db1,dd1,Um)
        if ky:
            res += apply_A_vec(0.,U[0],0.,U[5],U[8],1j*ky*du)
        res += apply_A_vec(0.,0.,U[0],U[6],U[9],1j*K*du)
        out = np.empty_like(y)
        out[:10] = -res-r[None]*Ut
        out[10] = du[1]
        out[11] = -1j*(ky*du[2]+K*du[3])
        out[12] = 1j*(K*du[8]-ky*du[9])
        out[13] = 1j*(ky*du[6]-K*du[5])
        return grid.filter(out)
    return rhs


def run_pl_14var(K, ky, N, mode, label, unpol=False, posted=False,
                 dt_fixed=None, contact_only=False):
    A1, A2 = PROFILES[label]
    rotation = 0.8 if unpol else 0.
    grid = Grid(N)
    U = plane(grid.m, 0., A1, A2, rotation)[0]
    y = initial_state(grid, K, ky, mode, U, posted)
    norm0 = grid.norm(y[:10])
    dt = grid.timestep(K,ky) if dt_fixed is None else dt_fixed
    tstar = first_contact(A1,A2)["t"]
    targets = {"tstar":tstar}
    if posted:
        # The old code evaluated the first t_n >= grid_threshold - dt/2.
        old = posted_tstar(A1,A2)
        targets["posted"] = float(np.ceil(old/dt-0.5)*dt)
    elif not contact_only:
        targets.update({"1.80":1.8, "2.40":2.4})
    rhs = linear_rhs(grid,K,ky,A1,A2,rotation,posted)
    initial_err = residuals(grid,K,ky,U,y,norm0)
    out = {}
    for key, t, y in snapshots(rhs, y, dt, targets):
        U = plane(grid.m,t,A1,A2,rotation)[0]
        err = residuals(grid,K,ky,U,y,norm0)
        out[key] = {
            "t": t, "dU": grid.norm(y[:10])/norm0, "db1": grid.norm(y[12])/norm0,
            "dd1": grid.norm(y[13])/norm0, "dXz": grid.norm(1j*K*y[10])/norm0,
            "drho": grid.norm(y[11])/norm0, "c_err": max(err.values()), "residuals":err,
        }
    return dict(mode=mode, label=label, unpol=unpol, rotation=rotation,
                A=[float(A1/np.pi), float(A2/np.pi)], K=K, ky=ky, N=N,
                tstar=tstar, dt=dt, norm0=norm0, initial_err=initial_err,
                max_c=max(sn["c_err"] for sn in out.values()), snaps=out)


def three_scalar_rhs(grid, K, A1, A2):
    @lru_cache(maxsize=2)
    def background(t):
        return plane(grid.m,t,A1,A2)[:2]

    def rhs(t, y):
        u, um = background(t)
        tau, d3, taum, d3m = u[0], u[9], um[0], um[9]
        X, Xt, p, pt, r, rt = y
        Xm, pm, rm = grid.dm1(y[[0,2,4]])
        Xmm, pmm = grid.dm2(y[[0,2]])
        Xtt = Xmm-K*K*d3*(tau*p+d3*X)-tau*rm-2*taum*r
        ptt = pmm-K*K*tau*(tau*p+d3*X)+d3*rm+2*d3m*r
        rtt = K*K*(tau*Xm-taum*X-d3*pm+d3m*p-(tau*tau+d3*d3)*r)
        return grid.filter(np.stack((Xt,Xtt,pt,ptt,rt,rtt)))
    return rhs


def verify_decoupling():
    """Integrate the linearized equations and the reductions independently."""
    N, K = 512, 20
    grid = Grid(N)
    A1, A2 = PROFILES['asym_pol']
    U = plane(grid.m, 0., A1, A2)[0]
    tstar = first_contact(A1,A2)["t"]
    dt = grid.timestep(K)

    def end(rhs, y):
        return next(snapshots(rhs,y,dt,{"tstar":tstar}))[2]

    y = initial_state(grid,K,0,'pol2_zero_velocity',U)
    y2 = np.stack((y[12],1j*K*y[8]))
    full = end(linear_rhs(grid,K,0,A1,A2),y)
    pol2 = end(scalar_rhs(grid,K,A1,A2),y2)
    err_beta = grid.norm(full[12]-pol2[0])

    y = initial_state(grid,K,0,'dd1',U)
    y3 = np.stack((y[10],y[1],y[13]/(1j*K),-y[5],y[11],-1j*K*y[3]))
    full = end(linear_rhs(grid,K,0,A1,A2),y)
    pol1 = end(three_scalar_rhs(grid,K,A1,A2),y3)
    return {"err_pol2_beta1": err_beta, "err_pol1_del1":grid.norm(full[13]-1j*K*pol1[2]),
            "err_pol1_rho":grid.norm(full[11]-pol1[4]), "err_pol1_X":grid.norm(full[10]-pol1[0])}


def compare(data):
    """Derive all reported endpoint factors from explicitly chosen rows."""
    def row(rows, K, N):
        chosen = [r for r in rows if r['mode']=='dd1' and r['K']==K and r['N']==N]
        assert len(chosen) == 1
        return chosen[0]
    records = []
    for K,N in DD1_GRIDS:
        old = row(data["posted_dd1"], K,N)
        new = row(data["pl_14var"], K,N)
        p, a = old["snaps"]["posted"], old["snaps"]["tstar"]
        b = new["snaps"]["tstar"]
        records.append(dict(K=K, N=N, t_posted=p["t"], t_contact=b["t"],
                            drho_posted=p["drho"], drho_aligned=a["drho"], drho_new=b["drho"],
                            snapshot_change=a["drho"]-p["drho"],
                            other_change=b["drho"]-a["drho"]))
    def factor(field, digits=None):
        v0, v1 = records[0][field], records[-1][field]
        if digits is not None:
            v0, v1 = round(v0,digits), round(v1,digits)
        return v1/v0
    return {
        "dd1":records, "factor_printed":factor("drho_posted", 2),
        "factor_posted_json":factor("drho_posted", 4),
        "factor_replayed_raw":factor("drho_posted"),
        "factor_new":factor("drho_new"),
        "quarter_power":(records[-1]["K"]/records[0]["K"])**0.25,
        "new_last_doubling":records[-1]["drho_new"]/records[-2]["drho_new"],
        "max_dU_at_contact":max(r["snaps"]["tstar"]["dU"] for r in data["pl_14var"]),
        "max_initial_residual":max(max(r["initial_err"].values()) for r in data["pl_14var"]),
    }


def review_only():
    """Cheap consistency checks with saved data. Use the default run to re-solve."""
    with open(os.path.join(OUT_DIR,"verification_data.json")) as f:
        data = json.load(f)
    signs = {label:sign_check(*params) for label,params in PROFILES.items()}
    for label, s in signs.items():
        saved = data['sign_checks'][label]
        if saved['M'] != s['M'] or len(saved['samples']) != len(s['samples']):
            raise ValueError(f"Sign check configuration differs for {label}")
        for key in ('t', 'm', 'a', 'A', 'psi', 'v1'):
            if abs(saved['contact'][key] - s['contact'][key]) >= 1.e-10:
                raise ArithmeticError(f"Contact mismatch for {label}, {key}")
        for actual, expected in zip(s['samples'], saved['samples']):
            for key in ('s', 'Wminus_left', 'Wplus_right'):
                if abs(actual[key] - expected[key]) >= 1.e-10:
                    raise ArithmeticError(f"Speed sample mismatch for {label}, {key}")
    review = compare(data)
    assert review == data['review']
    assert [round(r['drho_posted'],4) for r in review['dd1']] == [0.7089,1.2237,1.8700,1.9349]
    assert abs(review['factor_posted_json']-2.72944) < 0.00001
    assert abs(review['quarter_power']-1.68179) < 0.00001
    assert review["max_initial_residual"] < 1.e-10
    print(json.dumps({"sign_checks":signs,"review":review},indent=2))


def refine_ratio():
    """Halve the step in every main dd1 run at fixed N and contact time.

    Reuse the last, already computed K=80 half-step row of Section 8.4.
    This optional check reads the ordinary full-run JSON and writes stdout.
    """
    with open(os.path.join(OUT_DIR, "verification_data.json")) as f:
        data = json.load(f)
    rows = []
    for K, N in DD1_GRIDS:
        main = next(r for r in data['pl_14var']
                    if r['mode'] == 'dd1' and (r['K'], r['N']) == (K, N))
        tstar = main['snaps']['tstar']['t']
        base = main['snaps']['tstar']['drho']
        dt = main['dt']/2
        existing = next((r for r in data['refinement']
                         if (r['K'], r['N'], r['dt']) == (K, N, dt)), None)
        if existing is not None:
            if existing['t'] != tstar:
                raise ValueError('The times in the saved data differ')
            half = existing['drho']
        else:
            test = run_pl_14var(K, 0, N, 'dd1', 'sym_pol', dt_fixed=dt,
                                contact_only=True)
            if abs(test['tstar']-tstar) > 1e-12:
                raise ValueError('The recomputed contact time differs')
            half = test['snaps']['tstar']['drho']
        rows.append(dict(K=K, N=N, t_contact=tstar, main_dt=main['dt'],
                         main=base, half_dt=dt, half=half, difference=half-base))
    result = dict(rows=rows, main_factor=rows[-1]['main']/rows[0]['main'],
                  half_factor=rows[-1]['half']/rows[0]['half'],
                  half_last_doubling=rows[-1]['half']/rows[-2]['half'])
    print(json.dumps(result, indent=2, allow_nan=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--review-only", action="store_true",
                         help="recompute the sign checks and audit saved endpoint values")
    options.add_argument("--refine-ratio", action="store_true",
                         help="compute the four half-time-step dd1 amplitudes on the main grids")
    args = parser.parse_args()
    if args.refine_ratio:
        refine_ratio()
        return
    if args.review_only:
        review_only()
        return
    lines = []

    def log(s):
        print(s,flush=True)
        lines.append(s)

    data = {}
    log("PC-001618 numerical checks")
    signs = {label:sign_check(*params) for label,params in PROFILES.items()}
    data["sign_checks"] = signs
    log("\n[1] First contact and the sign check in (6.5)-(6.6), M=10")
    for label,r in signs.items():
        c = r["contact"]
        log(f"  {label} t*={c['t']:.10f} m*={c['m']:.10f} Psi*={c['psi']:.8f} "
            f"v1*={c['v1']:.8f} a={c['a']:.8f} A={c['A']:.8f}")
        for p in r['samples']:
            log(f"  s={p['s']:.6f} W-(L)={p['Wminus_left']:.8f} W+(R)={p['Wplus_right']:.8f} "
                f"relative/(As)=({p['relative_left']:.5f},{p['relative_right']:.5f}) "
                f"dx/(2AMs^2)={p['dx_over_2AMs2']:.6f} Tc/s={p['Tc_over_s']:.6f}")

    log("\n[2] Replay of the four posted dd1 endpoints and fractional step to refined t*")
    data["posted_dd1"] = []
    for K, N in DD1_GRIDS:
        r = run_pl_14var(K,0,N,"dd1","sym_pol",posted=True)
        data["posted_dd1"].append(r)
        a, b = r["snaps"]["posted"], r["snaps"]["tstar"]
        log(f"  K={K:3d} N={N:4d} t_snap={a['t']:.9f} drho_snap={a['drho']:.9f} "
            f"drho_aligned={b['drho']:.9f}")
    log("\n[3] Algebraic and finite-difference checks and sampled bounds")
    data["algebra"] = check_algebra()
    for k,v in data["algebra"].items():
        log(f"  {k}: {v}")

    log("\n[4] Comparing the linearized equations with (7.1) and (7.2), asym_pol K=20 N=512")
    data["decoupling"] = verify_decoupling()
    for k,v in data["decoupling"].items():
        log(f"  {k}: {v:.5e}")

    log("\n[5] Bessel solution and sampled propagator for u''+(km^2+K^2 s^2)u=0")
    ode = check_bessel_and_ode()
    data["ode_bessel"] = ode
    log(f"  limiting coefficient sqrt(pi)/(sqrt(2)*Gamma(3/4))={ode['exact_bessel_const']:.6f}")
    for r in ode["bessel_rows"]:
        log(f"  n={r['n']:3d} K={r['K']:10.4f} ratio/K^(1/4)={r['ratio_over_K14']:.6f}")
    for r in ode["prop_rows"]:
        log(f"  km={r['km']:.1f} K={r['K']:3d} sample max sqrt(ss')|KS|={r['sample_max_sqrt_ss_KS']:.5f} "
            f"Ku(0)/K^(1/4)={r['Ku0_over_K14']:.5f} sqrt(E(-1)/E(1))={r['sqrt_E_m1_over_E1']:.5f}")

    log("\n[6] Equation (7.1), normalized L2 norms at indicated times")
    data["beta1_wave"] = []
    for label in PROFILES:
        for K,N in ((10,512), (20,512), (40,512), (40,1024), (80,1024), (160,1024), (160,2048)):
            r = run_beta1_wave(K,N,label)
            data["beta1_wave"].append(r)
            a = r["L2"]
            log(f"  {label:8s} K={K:3d} N={N:4d} t*={r['tstar']:.8f} amp(t*)={a['tstar']:.6f} "
                f"amp(t*)/K^(1/4)={a['tstar']/K**0.25:.5f} amp(1.80)={a['1.80']:.6f} amp(2.40)={a['2.40']:.6f}")

    log("\n[7] 14 components, normalized L2 norms. c = largest constraint residual at the three snapshots")
    data["pl_14var"] = []
    configs = [
        ("dd1", False, "sym_pol", [(10,0,512),(20,0,512),(40,0,512),(40,0,1024),(80,0,1024),(80,0,2048)]),
        ("db1", False, "asym_pol", [(20,0,512),(40,0,512),(40,0,1024),(80,0,1024)]),
        ("full3d", False, "sym_pol", [(10,5,512),(20,10,512),(40,20,512),(40,20,1024),(80,40,1024)]),
        ("full3d", True, "sym_pol", [(10,5,512),(20,10,512),(40,20,512),(40,20,1024)]),
    ]
    for mode,unpol,label,pairs in configs:
        log(f"  {mode} with {label} angles, rotation={'0.8' if unpol else '0'}")
        for K,ky,N in pairs:
            r = run_pl_14var(K,ky,N,mode,label,unpol)
            data["pl_14var"].append(r)
            a, b = r["snaps"]["tstar"], r["snaps"]["2.40"]
            log(f"  K={K:3d} ky={ky:2d} N={N:4d} t*=(dU {a['dU']:.5f}, b1 {a['db1']:.5f}, "
                f"d1 {a['dd1']:.5f}, Xz {a['dXz']:.5f}, r {a['drho']:.7f}) "
                f"2.4=(dU {b['dU']:.5f}, d1 {b['dd1']:.5f}, Xz {b['dXz']:.5f}, r {b['drho']:.5f}) "
                f"c={r['max_c']:.3e}")

    log("\n[8] Fixed time step and fixed N comparisons at t* for dd1, K=80")
    dt = Grid(2048).timestep(80)
    data["refinement"] = []
    for N,h in [(1024,dt), (2048,dt), (2048,dt/2)]:
        if N == 2048 and h == dt:
            r = next(r for r in data["pl_14var"] if r["mode"] == "dd1" and r["N"] == 2048)
        else:
            r = run_pl_14var(80,0,N,"dd1","sym_pol",dt_fixed=h,contact_only=True)
        s = r["snaps"]["tstar"]
        data["refinement"].append({"K":80,"N":N,"dt":h,"t":s["t"],"drho":s["drho"],"residuals":s["residuals"]})
        log(f"  N={N:4d} dt={h:.11f} normalized drho={s['drho']:.10f} c(t*)={s['c_err']:.3e}")

    log("\n[9] Review comparisons, all ratios from data above")
    data["review"] = compare(data)
    log(json.dumps(data['review'],indent=2,allow_nan=False))
    with open(os.path.join(OUT_DIR,"verification_data.json"),"w") as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write("\n")
    with open(os.path.join(OUT_DIR,"verification_output.txt"),"w") as f:
        f.write("\n".join(lines)+"\n")


if __name__ == "__main__":
    main()
