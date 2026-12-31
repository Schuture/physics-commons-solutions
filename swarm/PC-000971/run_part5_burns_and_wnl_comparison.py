"""
Part 5 of PC-000971 (Revision Analysis):
  1. Direct quantitative benchmark against Burns et al. (Dec 2026, arXiv:2612.05864):
     sPTT pipe (beta=0.50, eps=1e-3, Wi=180, Re=0 vs Re=0.01) comparing frozen kappa=0
     base vs self-consistent diffusive laminar base flow, Neumann vs nabla^2 c(r=1)=0
     wall BCs, unstable kx band & neutral phase speeds at kappa=3e-6, and bounded Wi window.
  2. Self-consistent diffusive-base vs frozen-base linear extinction cutoffs kappa_ext
     in circular pipe vs planar channel (2D and 3D) at both beta=0.65 and beta=0.50,
     with radial convergence checks (N = 64, 80, 96).
  3. Extended third-order Stuart-Landau weakly nonlinear bifurcation sweep across
     beta in [0.30, 0.85] for sPTT and Giesekus in pipe and 2D channel, including
     radial convergence (Nr = 48..120) at Burns et al.'s beta=0.50 sPTT pipe state
     and at the supercritical Giesekus pipe regime (beta <= 0.50).

Outputs: part5_revision_results.json (in the same directory as this script).
"""
import os, sys, json, time
import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq, minimize_scalar

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)

from visco_core import pipe_grid, channel_half_grid, laminar_base, pipe_axi_linear, PipeAxiTWSolver
from run_part2_wnl import pipe_axi_quad_N_model, stuart_landau_channel, chan_2d_linear_model


# ==============================================================================
# 1. SELF-CONSISTENT DIFFUSIVE LAMINAR BASE FLOWS (sPTT, PIPE & CHANNEL)
# ==============================================================================
def diffusive_pipe_laminar_sPTT(pg, Wi, beta, eps, kappa, bc='lap0'):
    """Exact steady axisymmetric diffusive sPTT laminar profile in circular pipe.
    Note: Crr = Ctt = 1 solves the (rr, tt) equations identically for both lap0 and neumann BCs.
    """
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    N = pg['Nr']
    base0 = laminar_base(r, Wi, beta, model='sPTT', eps=eps)
    if kappa == 0.0:
        return base0
    inv_r = np.diag(1.0 / r)
    inv_r2 = np.diag(1.0 / r**2)
    Lap0 = D2e + inv_r @ D1e
    Lap1 = D2o + inv_r @ D1o - inv_r2
    Div1 = D1o + inv_r

    U = base0['U'].copy()
    Cxx = base0['Cxx'].copy()
    Cxr = base0['Cxy'].copy()

    for _ in range(30):
        Up = D1e @ U
        f = 1.0 + eps * (Cxx - 1.0)
        R_u = beta * (Lap0 @ U) + ((1.0 - beta) / Wi) * (Div1 @ Cxr) + 4.0
        R_u[0] = U[0]
        R_xx = kappa * (Lap0 @ Cxx) + 2.0 * Up * Cxr - (f / Wi) * (Cxx - 1.0)
        R_xr = kappa * (Lap1 @ Cxr) + Up - (f / Wi) * Cxr
        if bc == 'lap0':
            R_xx[0] = kappa * (Lap0 @ Cxx)[0]
            R_xr[0] = kappa * (Lap1 @ Cxr)[0]
        else:
            R_xx[0] = (D1e @ Cxx)[0]
            R_xr[0] = (D1o @ Cxr)[0]
        R = np.concatenate([R_u, R_xx, R_xr])
        if np.linalg.norm(R) < 1e-9:
            break
        J = np.zeros((3 * N, 3 * N))
        J[0:N, 0:N] = beta * Lap0
        J[0:N, 2*N:3*N] = ((1.0 - beta) / Wi) * Div1
        J[0, :] = 0.0; J[0, 0] = 1.0
        J[N:2*N, 0:N] = 2.0 * Cxr[:, None] * D1e
        J[N:2*N, N:2*N] = kappa * Lap0 - np.diag((f + eps * (Cxx - 1.0)) / Wi)
        J[N:2*N, 2*N:3*N] = np.diag(2.0 * Up)
        J[N, :] = 0.0
        J[N, N:2*N] = (kappa * Lap0[0, :]) if bc == 'lap0' else D1e[0, :]
        J[2*N:3*N, 0:N] = D1e
        J[2*N:3*N, N:2*N] = np.diag(-(eps / Wi) * Cxr)
        J[2*N:3*N, 2*N:3*N] = kappa * Lap1 - np.diag(f / Wi)
        J[2*N, :] = 0.0
        J[2*N, 2*N:3*N] = (kappa * Lap1[0, :]) if bc == 'lap0' else D1o[0, :]
        dx = la.solve(J, -R)
        U += dx[0:N]; Cxx += dx[N:2*N]; Cxr += dx[2*N:3*N]
    assert np.linalg.norm(R) < 1e-7, f"Pipe diffusive base Newton failed: {np.linalg.norm(R)}"
    return dict(U=U, Up=D1e @ U, Cxx=Cxx, Cxy=Cxr, Cyy=np.ones(N), Czz=np.ones(N),
                f0=1.0 + eps * (Cxx - 1.0), base_res=float(np.linalg.norm(R)))


def diffusive_chan_laminar_sPTT(cg, Wi, beta, eps, kappa, bc='lap0'):
    """Exact steady diffusive sPTT laminar profile in half-channel y in [0, 1]."""
    y, D1, D2, M = cg['y'], cg['D1'], cg['D2'], cg['M']
    base0 = laminar_base(y, Wi, beta, model='sPTT', eps=eps)
    if kappa == 0.0:
        return base0
    U, Cxx, Cxy = base0['U'].copy(), base0['Cxx'].copy(), base0['Cxy'].copy()
    for _ in range(30):
        Up = D1 @ U
        f = 1.0 + eps * (Cxx - 1.0)
        R_u = beta * (D2 @ U) + ((1.0 - beta) / Wi) * (D1 @ Cxy) + 2.0
        R_u[0] = U[0]
        R_u[-1] = (D1 @ U)[-1]
        R_xx = kappa * (D2 @ Cxx) + 2.0 * Up * Cxy - (f / Wi) * (Cxx - 1.0)
        R_xy = kappa * (D2 @ Cxy) + Up - (f / Wi) * Cxy
        if bc == 'lap0':
            R_xx[0] = kappa * (D2 @ Cxx)[0]
            R_xy[0] = kappa * (D2 @ Cxy)[0]
        else:
            R_xx[0] = (D1 @ Cxx)[0]
            R_xy[0] = (D1 @ Cxy)[0]
        R_xx[-1] = (D1 @ Cxx)[-1]
        R_xy[-1] = Cxy[-1]
        R = np.concatenate([R_u, R_xx, R_xy])
        if np.linalg.norm(R) < 1e-9:
            break
        J = np.zeros((3 * M, 3 * M))
        J[0:M, 0:M] = beta * D2; J[0:M, 2*M:3*M] = ((1.0 - beta) / Wi) * D1
        J[0, :] = 0.0; J[0, 0] = 1.0
        J[M-1, :] = 0.0; J[M-1, 0:M] = D1[-1, :]
        J[M:2*M, 0:M] = 2.0 * Cxy[:, None] * D1
        J[M:2*M, M:2*M] = kappa * D2 - np.diag((f + eps * (Cxx - 1.0)) / Wi)
        J[M:2*M, 2*M:3*M] = np.diag(2.0 * Up)
        J[M, :] = 0.0; J[M, M:2*M] = (kappa * D2[0, :]) if bc == 'lap0' else D1[0, :]
        J[2*M-1, :] = 0.0; J[2*M-1, M:2*M] = D1[-1, :]
        J[2*M:3*M, 0:M] = D1
        J[2*M:3*M, M:2*M] = np.diag(-(eps / Wi) * Cxy)
        J[2*M:3*M, 2*M:3*M] = kappa * D2 - np.diag(f / Wi)
        J[2*M, :] = 0.0; J[2*M, 2*M:3*M] = (kappa * D2[0, :]) if bc == 'lap0' else D1[0, :]
        J[3*M-1, :] = 0.0; J[3*M-1, 3*M-1] = 1.0
        dx = la.solve(J, -R)
        U += dx[0:M]; Cxx += dx[M:2*M]; Cxy += dx[2*M:3*M]
    assert np.linalg.norm(R) < 1e-7, f"Channel diffusive base Newton failed: {np.linalg.norm(R)}"
    return dict(U=U, Up=D1 @ U, Cxx=Cxx, Cxy=Cxy, Cyy=np.ones(M), Czz=np.ones(M),
                f0=1.0 + eps * (Cxx - 1.0), base_res=float(np.linalg.norm(R)))


# ==============================================================================
# 2. LINEAR STABILITY OPERATORS (PIPE Re >= 0 & CHANNEL Re = 0, DIFFUSIVE/FROZEN BASE)
# ==============================================================================
def pipe_axi_linear_sPTT_eig(Nr, kx, Wi, beta, eps, kappa, Re=0.0, bc='lap0', diff_base=True, gamma=1.5):
    """Leading axisymmetric centre-mode eigenvalue for sPTT pipe (supports Re>=0, diff/frozen base, lap0/neumann BC)."""
    pg = pipe_grid(Nr, gamma=gamma)
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    N = Nr
    inv_r = np.diag(1.0 / r)
    inv_r2 = np.diag(1.0 / r**2)
    I = np.eye(N, dtype=complex)
    ikx = 1j * kx * I
    base = diffusive_pipe_laminar_sPTT(pg, Wi, beta, eps, kappa, bc=bc) if (diff_base and kappa > 0.0) else laminar_base(r, Wi, beta, model='sPTT', eps=eps)

    if Re == 0.0:
        A, _, _ = pipe_axi_linear(pg, kx, Wi, beta, model='sPTT', eps=eps, base=base, kappa=kappa)
        if kappa == 0.0:
            ev = la.eigvals(A)
        else:
            B = np.eye(4 * N, dtype=complex)
            Lap0 = D2e + inv_r @ D1e - (kx**2) * I
            Lap1 = D2o + inv_r @ D1o - inv_r2 - (kx**2) * I
            D1s = [D1e, D1o, D1e, D1e]
            for j in range(4):
                rw = j * N
                A[rw, :] = 0.0; B[rw, :] = 0.0
                if bc == 'neumann':
                    A[rw, j*N:(j+1)*N] = D1s[j][0, :]
                elif bc == 'lap0':
                    if j == 0:
                        A[rw, 0:N] = Lap0[0, :]
                    elif j == 1:
                        A[rw, N:2*N] = Lap1[0, :]
                    elif j == 2:
                        A[rw, 2*N:3*N] = (Lap0 - 2.0 * inv_r2)[0, :]
                        A[rw, 3*N:4*N] = (2.0 * inv_r2)[0, :]
                    else:
                        A[rw, 2*N:3*N] = (2.0 * inv_r2)[0, :]
                        A[rw, 3*N:4*N] = (Lap0 - 2.0 * inv_r2)[0, :]
            ev = la.eigvals(A, B)
    else:
        U, Up = base['U'], base['Up']
        Cxx, Cxr, Crr, Ctt, f0 = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz'], base['f0']
        dCxx, dCxr, dCrr, dCtt = D1e @ Cxx, D1o @ Cxr, D1e @ Crr, D1e @ Ctt
        Lap0 = D2e + inv_r @ D1e - (kx**2) * I
        Lap1 = D2o + inv_r @ D1o - inv_r2 - (kx**2) * I
        A = np.zeros((7 * N, 7 * N), dtype=complex)
        B = np.zeros((7 * N, 7 * N), dtype=complex)
        fac = (1.0 - beta) / Wi
        B[0:N, 0:N] = Re * I
        A[0:N, 0:N] = beta * Lap1 - np.diag(Re * 1j * kx * U)
        A[0:N, 2*N:3*N] = -D1e
        A[0:N, 4*N:5*N] = fac * ikx
        A[0:N, 5*N:6*N] = fac * (D1e + inv_r)
        A[0:N, 6*N:7*N] = -fac * inv_r
        B[N:2*N, N:2*N] = Re * I
        A[N:2*N, 0:N] = -np.diag(Re * Up)
        A[N:2*N, N:2*N] = beta * Lap0 - np.diag(Re * 1j * kx * U)
        A[N:2*N, 2*N:3*N] = -ikx
        A[N:2*N, 3*N:4*N] = fac * ikx
        A[N:2*N, 4*N:5*N] = fac * (D1o + inv_r)
        A[2*N:3*N, 0:N] = D1o + inv_r
        A[2*N:3*N, N:2*N] = ikx
        A[0, :] = 0.0; B[0, :] = 0.0; A[0, 0] = 1.0
        A[N, :] = 0.0; B[N, :] = 0.0; A[N, N] = 1.0
        for j in range(4):
            idx = (3 + j) * N
            B[idx:idx+N, idx:idx+N] = I
            A[idx:idx+N, idx:idx+N] = np.diag(-1j * kx * U - f0 / Wi)
        if kappa > 0.0:
            A[3*N:4*N, 3*N:4*N] += kappa * Lap0
            A[4*N:5*N, 4*N:5*N] += kappa * Lap1
            A[5*N:6*N, 5*N:6*N] += kappa * (Lap0 - 2.0 * inv_r2)
            A[5*N:6*N, 6*N:7*N] += kappa * (2.0 * inv_r2)
            A[6*N:7*N, 5*N:6*N] += kappa * (2.0 * inv_r2)
            A[6*N:7*N, 6*N:7*N] += kappa * (Lap0 - 2.0 * inv_r2)
        A[3*N:4*N, 4*N:5*N] += np.diag(2.0 * Up)
        A[4*N:5*N, 5*N:6*N] += np.diag(Up)
        CmI = [Cxx - 1.0, Cxr, Crr - 1.0, Ctt - 1.0]
        for j in range(4):
            for ti in (0, 2, 3):
                if np.any(CmI[j] != 0.0):
                    A[(3+j)*N:(4+j)*N, (3+ti)*N:(4+ti)*N] -= np.diag((eps / Wi) * CmI[j])
        A[3*N:4*N, 0:N] += -np.diag(dCxx)
        A[3*N:4*N, N:2*N] += 2.0 * (np.diag(Cxx) @ ikx + np.diag(Cxr) @ D1e)
        A[4*N:5*N, 0:N] += -np.diag(dCxr) + np.diag(Cxx) @ ikx + np.diag(Cxr) @ D1o
        A[4*N:5*N, N:2*N] += np.diag(Cxr) @ ikx + np.diag(Crr) @ D1e
        A[5*N:6*N, 0:N] += -np.diag(dCrr) + 2.0 * (np.diag(Cxr) @ ikx + np.diag(Crr) @ D1o)
        A[6*N:7*N, 0:N] += -np.diag(dCtt) + 2.0 * (np.diag(Ctt) @ inv_r)
        if kappa > 0.0:
            D1s = [D1e, D1o, D1e, D1e]
            for j in range(4):
                rw = (3 + j) * N
                A[rw, :] = 0.0; B[rw, :] = 0.0
                if bc == 'neumann':
                    A[rw, rw:rw+N] = D1s[j][0, :]
                elif bc == 'lap0':
                    if j == 0:
                        A[rw, 3*N:4*N] = Lap0[0, :]
                    elif j == 1:
                        A[rw, 4*N:5*N] = Lap1[0, :]
                    elif j == 2:
                        A[rw, 5*N:6*N] = (Lap0 - 2.0 * inv_r2)[0, :]
                        A[rw, 6*N:7*N] = (2.0 * inv_r2)[0, :]
                    else:
                        A[rw, 5*N:6*N] = (2.0 * inv_r2)[0, :]
                        A[rw, 6*N:7*N] = (Lap0 - 2.0 * inv_r2)[0, :]
        ev = la.eigvals(A, B)

    ev = ev[np.isfinite(ev)]
    cs = [e for e in ev if abs(e.imag + kx * base['U'][-1]) < 0.15]
    top = max(cs, key=lambda e: e.real) if cs else max(ev, key=lambda e: e.real)
    return top, base


def chan_3d_linear_sPTT_eig(N, kx, kz, Wi, beta, eps, kappa, bc='lap0', diff_base=True):
    """Leading varicose 3D centre-mode eigenvalue for Re=0 sPTT half-channel."""
    cg = channel_half_grid(N)
    y, D1, D2, M = cg['y'], cg['D1'], cg['D2'], cg['M']
    base = diffusive_chan_laminar_sPTT(cg, Wi, beta, eps, kappa, bc=bc) if (diff_base and kappa > 0.0) else laminar_base(y, Wi, beta, model='sPTT', eps=eps)
    U, Up = base['U'], base['Up']
    Cxx, Cxy, Cyy, Czz, f0 = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz'], base['f0']
    dCxx, dCxy, dCyy, dCzz = D1 @ Cxx, D1 @ Cxy, D1 @ Cyy, D1 @ Czz
    k2 = kx**2 + kz**2
    I = np.eye(M, dtype=complex); Lap = D2 - k2 * I; ikx = 1j * kx * I; ikz = 1j * kz * I

    S = np.zeros((4 * M, 4 * M), dtype=complex)
    S[0:M, 0:M] = beta * Lap; S[0:M, 3*M:4*M] = -ikx
    S[M:2*M, M:2*M] = beta * Lap; S[M:2*M, 3*M:4*M] = -D1
    S[2*M:3*M, 2*M:3*M] = beta * Lap; S[2*M:3*M, 3*M:4*M] = -ikz
    S[3*M:4*M, 0:M] = ikx; S[3*M:4*M, M:2*M] = D1; S[3*M:4*M, 2*M:3*M] = ikz
    for comp in range(3):
        S[comp*M, :] = 0.0; S[comp*M, comp*M] = 1.0
    S[M-1, :] = 0.0; S[M-1, 0:M] = D1[-1, :]
    S[2*M-1, :] = 0.0; S[2*M-1, 2*M-1] = 1.0
    S[3*M-1, :] = 0.0; S[3*M-1, 2*M:3*M] = D1[-1, :]

    fac = -(1.0 - beta) / Wi
    Div = np.zeros((4 * M, 6 * M), dtype=complex)
    Div[0:M, 0:M] = fac * ikx; Div[0:M, M:2*M] = fac * D1; Div[0:M, 2*M:3*M] = fac * ikz
    Div[M:2*M, M:2*M] = fac * ikx; Div[M:2*M, 3*M:4*M] = fac * D1; Div[M:2*M, 4*M:5*M] = fac * ikz
    Div[2*M:3*M, 2*M:3*M] = fac * ikx; Div[2*M:3*M, 4*M:5*M] = fac * D1; Div[2*M:3*M, 5*M:6*M] = fac * ikz
    for comp in range(3):
        Div[comp*M, :] = 0.0; Div[comp*M + M - 1, :] = 0.0
    smap = la.solve(S, Div)
    Ux, Uy, Uz = smap[0:M], smap[M:2*M], smap[2*M:3*M]

    A = np.zeros((6 * M, 6 * M), dtype=complex)
    for j in range(6):
        A[j*M:(j+1)*M, j*M:(j+1)*M] = np.diag(-1j * kx * U - f0 / Wi) + kappa * Lap
    A[0:M, M:2*M] += np.diag(2.0 * Up)
    A[M:2*M, 3*M:4*M] += np.diag(Up)
    A[2*M:3*M, 4*M:5*M] += np.diag(Up)
    CmI = [Cxx - 1.0, Cxy, np.zeros(M), Cyy - 1.0, np.zeros(M), Czz - 1.0]
    for j in range(6):
        for ti in (0, 3, 5):
            if np.any(CmI[j] != 0.0):
                A[j*M:(j+1)*M, ti*M:(ti+1)*M] -= np.diag((eps / Wi) * CmI[j])

    Gxx, Gxy, Gxz = ikx @ Ux, ikx @ Uy, ikx @ Uz
    Gyx, Gyy, Gyz = D1 @ Ux, D1 @ Uy, D1 @ Uz
    Gzx, Gzy, Gzz = ikz @ Ux, ikz @ Uy, ikz @ Uz
    A[0:M] += -dCxx[:, None] * Uy + 2.0 * (Cxx[:, None] * Gxx + Cxy[:, None] * Gyx)
    A[M:2*M] += -dCxy[:, None] * Uy + Cxx[:, None] * Gxy + Cxy[:, None] * (Gxx + Gyy) + Cyy[:, None] * Gyx
    A[2*M:3*M] += Cxx[:, None] * Gxz + Cxy[:, None] * Gyz + Czz[:, None] * Gzx
    A[3*M:4*M] += -dCyy[:, None] * Uy + 2.0 * (Cxy[:, None] * Gxy + Cyy[:, None] * Gyy)
    A[4*M:5*M] += Cxy[:, None] * Gxz + Cyy[:, None] * Gyz + Czz[:, None] * Gzy
    A[5*M:6*M] += -dCzz[:, None] * Uy + 2.0 * Czz[:, None] * Gzz

    if kappa == 0.0:
        ev = la.eigvals(A)
    else:
        B = np.eye(6 * M, dtype=complex)
        even_flags = [True, False, True, True, False, True]
        for j in range(6):
            rw = j * M; A[rw, :] = 0.0; B[rw, :] = 0.0
            A[rw, j*M:(j+1)*M] = Lap[0, :] if bc == 'lap0' else D1[0, :]
            rc = j * M + M - 1; A[rc, :] = 0.0; B[rc, :] = 0.0
            if even_flags[j]:
                A[rc, j*M:(j+1)*M] = D1[-1, :]
            else:
                A[rc, rc] = 1.0
        ev = la.eigvals(A, B)
        ev = ev[np.isfinite(ev)]
    cs = [e for e in ev if abs(e.imag + kx * U[-1]) < 0.15]
    top = max(cs, key=lambda e: e.real) if cs else max(ev, key=lambda e: e.real)
    return top, base


# ==============================================================================
# 3. DENSE-EIG STUART-LANDAU PIPE WNL SOLVER
# ==============================================================================
def pipe_lead_dense(A, kx, U0, tol=0.15):
    ev = la.eigvals(A)
    cm = [e for e in ev if abs(e.imag + kx * U0) < tol]
    return max(cm, key=lambda e: e.real) if cm else max(ev, key=lambda e: e.real)


def stuart_landau_pipe_dense(Nr, kx, beta, model='sPTT', eps=1e-3, alpha_G=0.0, Wi_bracket=(40.0, 220.0), gamma=2.2):
    pg = pipe_grid(Nr, gamma=gamma)
    def growth(Wi):
        A, _, b = pipe_axi_linear(pg, kx, Wi, beta, model=model, eps=eps, alpha_G=alpha_G)
        return float(pipe_lead_dense(A, kx, b['U'][-1]).real)
    Wi_c = brentq(growth, Wi_bracket[0], Wi_bracket[1], xtol=1e-9)
    A1, (Ur1_m, Ux1_m), b = pipe_axi_linear(pg, kx, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G)
    ev, vec = la.eig(A1)
    cm_idx = [i for i, e in enumerate(ev) if abs(e.imag + kx * b['U'][-1]) < 0.15]
    idx = max(cm_idx, key=lambda i: ev[i].real)
    lam1 = ev[idx]; q1 = vec[:, idx]
    ux1_raw = Ux1_m @ q1
    q1 = q1 / ux1_raw[np.argmax(np.abs(ux1_raw))]
    ur1, ux1 = Ur1_m @ q1, Ux1_m @ q1
    ev_l, vec_l = la.eig(A1.conj().T)
    q1_dag = vec_l[:, np.argmin(np.abs(ev_l - np.conj(lam1)))]
    q1_dag = q1_dag / np.conj(np.vdot(q1_dag, q1))

    dW = 1e-4 * Wi_c
    Ap, *_ = pipe_axi_linear(pg, kx, Wi_c + dW, beta, model=model, eps=eps, alpha_G=alpha_G)
    Am, *_ = pipe_axi_linear(pg, kx, Wi_c - dW, beta, model=model, eps=eps, alpha_G=alpha_G)
    sigma_1 = np.vdot(q1_dag, ((Ap - Am) / (2.0 * dW)) @ q1)

    A0, (Ur0_m, Ux0_m), _ = pipe_axi_linear(pg, 0.0, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G, base=b)
    rhs20 = (pipe_axi_quad_N_model(q1, kx, np.conj(q1), -kx, ur1, ux1, pg, Wi_c, model, eps, alpha_G)
             + pipe_axi_quad_N_model(np.conj(q1), -kx, q1, kx, np.conj(ur1), np.conj(ux1), pg, Wi_c, model, eps, alpha_G))
    q20 = la.solve(-A0, rhs20).real.astype(complex)
    ur20, ux20 = Ur0_m @ q20, Ux0_m @ q20

    A2, (Ur2_m, Ux2_m), _ = pipe_axi_linear(pg, 2.0 * kx, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G, base=b)
    rhs22 = pipe_axi_quad_N_model(q1, kx, q1, kx, ur1, ux1, pg, Wi_c, model, eps, alpha_G)
    q22 = la.solve(2.0 * lam1 * np.eye(4 * Nr) - A2, rhs22)
    ur22, ux22 = Ur2_m @ q22, Ux2_m @ q22

    F20 = (pipe_axi_quad_N_model(q1, kx, q20, 0.0, ur1, ux1, pg, Wi_c, model, eps, alpha_G)
           + pipe_axi_quad_N_model(q20, 0.0, q1, kx, ur20, ux20, pg, Wi_c, model, eps, alpha_G))
    F22 = (pipe_axi_quad_N_model(np.conj(q1), -kx, q22, 2.0 * kx, np.conj(ur1), np.conj(ux1), pg, Wi_c, model, eps, alpha_G)
           + pipe_axi_quad_N_model(q22, 2.0 * kx, np.conj(q1), -kx, ur22, ux22, pg, Wi_c, model, eps, alpha_G))
    c3m = np.vdot(q1_dag, F20); c3h = np.vdot(q1_dag, F22); c3 = c3m + c3h
    return dict(
        Nr=Nr, kx=kx, beta=beta, model=model, eps=eps, alpha_G=alpha_G,
        Wi_c=float(Wi_c), c0=float(-lam1.imag / kx), U0=float(b['U'][-1]),
        sigma_1=[float(sigma_1.real), float(sigma_1.imag)],
        c3=[float(c3.real), float(c3.imag)],
        c3_mean=[float(c3m.real), float(c3m.imag)],
        c3_harm=[float(c3h.real), float(c3h.imag)],
        bifurcation='SUBCRITICAL' if c3.real > 0 else 'SUPERCRITICAL'
    )


def eval_pipe_even_at_r0(pg, f):
    """Exact even-Chebyshev evaluation at r = 0 (s = 0) from values on r_j (j=0..Nr-1)."""
    Nr, gamma = pg['Nr'], pg['gamma']
    s = np.arcsinh(pg['r'] * np.sinh(gamma)) / gamma if gamma > 0 else pg['r']
    th = np.arccos(np.clip(s, -1.0, 1.0))
    k = np.arange(Nr)
    T = np.cos(2 * k[None, :] * th[:, None])
    coeffs = la.solve(T, f)
    # T_{2k}(0) = (-1)^k
    return float(np.sum(coeffs * ((-1.0) ** k)))


def find_kap_ext(fn, hi0=5e-6):
    lo, hi = 0.0, hi0
    if fn(lo) <= 0.0:
        return 0.0
    while fn(hi) > 0.0 and hi < 0.05:
        lo = hi; hi *= 2.0
    return float(brentq(fn, lo, hi, xtol=1e-9))


def diffusive_chan_laminar_FENEP(cg, Wi, beta, L2, kappa, bc='lap0'):
    """Exact steady diffusive FENE-P laminar profile in half-channel y in [0, 1]."""
    y, D1, D2, M = cg['y'], cg['D1'], cg['D2'], cg['M']
    base0 = laminar_base(y, Wi, beta, model='FENE-P', L2=L2)
    if kappa == 0.0:
        return base0
    U, Cxx, Cxy, Cyy = base0['U'].copy(), base0['Cxx'].copy(), base0['Cxy'].copy(), base0['Cyy'].copy()
    for _ in range(30):
        Up = D1 @ U
        trC = Cxx + 2.0 * Cyy
        fP = (L2 - 3.0) / (L2 - trC)
        df = fP**2 / (L2 - 3.0)
        R_u = beta * (D2 @ U) + ((1.0 - beta) / Wi) * (D1 @ (fP * Cxy)) + 2.0
        R_u[0] = U[0]; R_u[-1] = (D1 @ U)[-1]
        R_xx = kappa * (D2 @ Cxx) + 2.0 * Up * Cxy - (fP * Cxx - 1.0) / Wi
        R_xy = kappa * (D2 @ Cxy) + Up * Cyy - (fP * Cxy) / Wi
        R_yy = kappa * (D2 @ Cyy) - (fP * Cyy - 1.0) / Wi
        for R_c, arr in [(R_xx, Cxx), (R_xy, Cxy), (R_yy, Cyy)]:
            R_c[0] = kappa * (D2 @ arr)[0] if bc == 'lap0' else (D1 @ arr)[0]
        R_xx[-1] = (D1 @ Cxx)[-1]; R_xy[-1] = Cxy[-1]; R_yy[-1] = (D1 @ Cyy)[-1]
        R = np.concatenate([R_u, R_xx, R_xy, R_yy])
        if np.linalg.norm(R) < 1e-9:
            break
        J = np.zeros((4 * M, 4 * M))
        fac_u = (1.0 - beta) / Wi
        J[0:M, 0:M] = beta * D2
        J[0:M, M:2*M] = fac_u * (D1 @ np.diag(df * Cxy))
        J[0:M, 2*M:3*M] = fac_u * (D1 @ np.diag(fP))
        J[0:M, 3*M:4*M] = fac_u * (D1 @ np.diag(2.0 * df * Cxy))
        J[0, :] = 0.0; J[0, 0] = 1.0; J[M-1, :] = 0.0; J[M-1, 0:M] = D1[-1, :]
        J[M:2*M, 0:M] = 2.0 * Cxy[:, None] * D1
        J[M:2*M, M:2*M] = kappa * D2 - np.diag((fP + df * Cxx) / Wi)
        J[M:2*M, 2*M:3*M] = np.diag(2.0 * Up)
        J[M:2*M, 3*M:4*M] = np.diag(-2.0 * df * Cxx / Wi)
        J[2*M:3*M, 0:M] = Cyy[:, None] * D1
        J[2*M:3*M, M:2*M] = np.diag(-df * Cxy / Wi)
        J[2*M:3*M, 2*M:3*M] = kappa * D2 - np.diag(fP / Wi)
        J[2*M:3*M, 3*M:4*M] = np.diag(Up - 2.0 * df * Cxy / Wi)
        J[3*M:4*M, M:2*M] = np.diag(-df * Cyy / Wi)
        J[3*M:4*M, 3*M:4*M] = kappa * D2 - np.diag((fP + 2.0 * df * Cyy) / Wi)
        for idx_b, even in [(1, True), (2, False), (3, True)]:
            r0 = idx_b * M; rc = r0 + M - 1
            J[r0, :] = 0.0; J[r0, r0:r0+M] = (kappa * D2[0, :]) if bc == 'lap0' else D1[0, :]
            J[rc, :] = 0.0
            if even:
                J[rc, r0:r0+M] = D1[-1, :]
            else:
                J[rc, rc] = 1.0
        dx = la.solve(J, -R)
        U += dx[0:M]; Cxx += dx[M:2*M]; Cxy += dx[2*M:3*M]; Cyy += dx[3*M:4*M]
    assert np.linalg.norm(R) < 1e-7, f"FENE-P diff base failed: {np.linalg.norm(R)}"
    trC = Cxx + 2.0 * Cyy
    f0 = (L2 - 3.0) / (L2 - trC)
    return dict(U=U, Up=D1 @ U, Cxx=Cxx, Cxy=Cxy, Cyy=Cyy, Czz=Cyy.copy(), f0=f0, L2=L2)


def chan_3d_linear_FENEP_eig(N, kx, kz, Wi, beta, L2, kappa, diff_base=True, bc='lap0'):
    """Leading varicose 3D centre-mode eigenvalue for Re=0 FENE-P half-channel with kappa>=0."""
    cg = channel_half_grid(N)
    y, D1, D2, M = cg['y'], cg['D1'], cg['D2'], cg['M']
    base = diffusive_chan_laminar_FENEP(cg, Wi, beta, L2, kappa, bc=bc) if (diff_base and kappa > 0.0) else laminar_base(y, Wi, beta, 'FENE-P', L2=L2)
    U, Up = base['U'], base['Up']
    Cxx, Cxy, Cyy, Czz, f0 = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz'], base['f0']
    dCxx, dCxy, dCyy, dCzz = D1 @ Cxx, D1 @ Cxy, D1 @ Cyy, D1 @ Czz
    k2 = kx**2 + kz**2; I = np.eye(M, dtype=complex); Lap = D2 - k2 * I; ikx = 1j * kx * I; ikz = 1j * kz * I
    S = np.zeros((4 * M, 4 * M), dtype=complex)
    S[0:M, 0:M] = beta * Lap; S[0:M, 3*M:4*M] = -ikx
    S[M:2*M, M:2*M] = beta * Lap; S[M:2*M, 3*M:4*M] = -D1
    S[2*M:3*M, 2*M:3*M] = beta * Lap; S[2*M:3*M, 3*M:4*M] = -ikz
    S[3*M:4*M, 0:M] = ikx; S[3*M:4*M, M:2*M] = D1; S[3*M:4*M, 2*M:3*M] = ikz
    for comp in range(3):
        S[comp*M, :] = 0.0; S[comp*M, comp*M] = 1.0
    S[M-1, :] = 0.0; S[M-1, 0:M] = D1[-1, :]
    S[2*M-1, :] = 0.0; S[2*M-1, 2*M-1] = 1.0
    S[3*M-1, :] = 0.0; S[3*M-1, 2*M:3*M] = D1[-1, :]
    df = f0**2 / (L2 - 3.0)
    Tmat = np.zeros((6 * M, 6 * M), dtype=complex)
    for j in range(6):
        Tmat[j*M:(j+1)*M, j*M:(j+1)*M] = np.diag(f0)
    Cbl = [Cxx, Cxy, np.zeros(M), Cyy, np.zeros(M), Czz]
    for j in range(6):
        for ti in (0, 3, 5):
            Tmat[j*M:(j+1)*M, ti*M:(ti+1)*M] += np.diag(df * Cbl[j])
    fac = -(1.0 - beta) / Wi
    Div = np.zeros((4 * M, 6 * M), dtype=complex)
    Div[0:M, 0:M] = fac * ikx; Div[0:M, M:2*M] = fac * D1; Div[0:M, 2*M:3*M] = fac * ikz
    Div[M:2*M, M:2*M] = fac * ikx; Div[M:2*M, 3*M:4*M] = fac * D1; Div[M:2*M, 4*M:5*M] = fac * ikz
    Div[2*M:3*M, 2*M:3*M] = fac * ikx; Div[2*M:3*M, 4*M:5*M] = fac * D1; Div[2*M:3*M, 5*M:6*M] = fac * ikz
    RHS = Div @ Tmat
    for comp in range(3):
        RHS[comp*M, :] = 0.0; RHS[comp*M + M - 1, :] = 0.0
    smap = la.solve(S, RHS)
    Ux, Uy, Uz = smap[0:M], smap[M:2*M], smap[2*M:3*M]
    A = -(1.0 / Wi) * Tmat
    for j in range(6):
        A[j*M:(j+1)*M, j*M:(j+1)*M] += np.diag(-1j * kx * U) + kappa * Lap
    A[0:M, M:2*M] += np.diag(2.0 * Up); A[M:2*M, 3*M:4*M] += np.diag(Up); A[2*M:3*M, 4*M:5*M] += np.diag(Up)
    Gxx, Gxy, Gxz = ikx @ Ux, ikx @ Uy, ikx @ Uz
    Gyx, Gyy, Gyz = D1 @ Ux, D1 @ Uy, D1 @ Uz
    Gzx, Gzy, Gzz = ikz @ Ux, ikz @ Uy, ikz @ Uz
    A[0:M] += -dCxx[:, None] * Uy + 2.0 * (Cxx[:, None] * Gxx + Cxy[:, None] * Gyx)
    A[M:2*M] += -dCxy[:, None] * Uy + Cxx[:, None] * Gxy + Cxy[:, None] * (Gxx + Gyy) + Cyy[:, None] * Gyx
    A[2*M:3*M] += Cxx[:, None] * Gxz + Cxy[:, None] * Gyz + Czz[:, None] * Gzx
    A[3*M:4*M] += -dCyy[:, None] * Uy + 2.0 * (Cxy[:, None] * Gxy + Cyy[:, None] * Gyy)
    A[4*M:5*M] += Cxy[:, None] * Gxz + Cyy[:, None] * Gyz + Czz[:, None] * Gzy
    A[5*M:6*M] += -dCzz[:, None] * Uy + 2.0 * Czz[:, None] * Gzz
    if kappa == 0.0:
        ev = la.eigvals(A)
    else:
        B = np.eye(6 * M, dtype=complex)
        even_flags = [True, False, True, True, False, True]
        for j in range(6):
            rw = j * M; A[rw, :] = 0.0; B[rw, :] = 0.0; A[rw, j*M:(j+1)*M] = Lap[0, :] if bc == 'lap0' else D1[0, :]
            rc = j * M + M - 1; A[rc, :] = 0.0; B[rc, :] = 0.0
            if even_flags[j]:
                A[rc, j*M:(j+1)*M] = D1[-1, :]
            else:
                A[rc, rc] = 1.0
        ev = la.eigvals(A, B); ev = ev[np.isfinite(ev)]
    cs = [e for e in ev if abs(e.imag + kx * U[-1]) < 0.15]
    return max(cs, key=lambda e: e.real), base


def stuart_landau_pipe_diffusive(Nr, kx, beta, eps, kappa, Wi_bracket, gamma=1.5):
    """Exact 3rd-order Stuart-Landau WNL around the self-consistent diffusive sPTT pipe base flow."""
    pg = pipe_grid(Nr, gamma=gamma)
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    inv_r = np.diag(1.0 / r); inv_r2 = np.diag(1.0 / r**2); I = np.eye(Nr, dtype=complex)

    def build_reduced_L(kx_n, Wi, base):
        A, umap, _ = pipe_axi_linear(pg, kx_n, Wi, beta, 'sPTT', eps=eps, base=base, kappa=kappa)
        Lap0 = D2e + inv_r @ D1e - (kx_n**2) * I
        Lap1 = D2o + inv_r @ D1o - inv_r2 - (kx_n**2) * I
        B_mat = np.zeros((4, 4), dtype=complex)
        Ni = Nr - 1
        R_mat = np.zeros((4, 4 * Ni), dtype=complex)
        B_mat[0, 0] = Lap0[0, 0]; R_mat[0, 0:Ni] = -Lap0[0, 1:]
        B_mat[1, 1] = Lap1[0, 0]; R_mat[1, Ni:2*Ni] = -Lap1[0, 1:]
        B_mat[2, 2] = (Lap0 - 2.0 * inv_r2)[0, 0]; B_mat[2, 3] = (2.0 * inv_r2)[0, 0]
        R_mat[2, 2*Ni:3*Ni] = -(Lap0 - 2.0 * inv_r2)[0, 1:]; R_mat[2, 3*Ni:4*Ni] = -(2.0 * inv_r2)[0, 1:]
        B_mat[3, 2] = (2.0 * inv_r2)[0, 0]; B_mat[3, 3] = (Lap0 - 2.0 * inv_r2)[0, 0]
        R_mat[3, 2*Ni:3*Ni] = -(2.0 * inv_r2)[0, 1:]; R_mat[3, 3*Ni:4*Ni] = -(Lap0 - 2.0 * inv_r2)[0, 1:]
        sol_b = la.solve(B_mat, R_mat)
        P = np.zeros((4 * Nr, 4 * Ni), dtype=complex)
        R = np.zeros((4 * Ni, 4 * Nr), dtype=complex)
        for j in range(4):
            P[j*Nr, :] = sol_b[j, :]
            P[j*Nr+1:(j+1)*Nr, j*Ni:(j+1)*Ni] = np.eye(Ni)
            R[j*Ni:(j+1)*Ni, j*Nr+1:(j+1)*Nr] = np.eye(Ni)
        return R @ A @ P, P, R, umap

    def growth(Wi):
        b = diffusive_pipe_laminar_sPTT(pg, Wi, beta, eps, kappa, bc='lap0')
        Ar, _, _, _ = build_reduced_L(kx, Wi, b)
        return float(pipe_lead_dense(Ar, kx, b['U'][-1]).real)

    Wi_c = float(brentq(growth, Wi_bracket[0], Wi_bracket[1], xtol=1e-7))
    b = diffusive_pipe_laminar_sPTT(pg, Wi_c, beta, eps, kappa, bc='lap0')
    A1r, P1, R1, (Ur1_m, Ux1_m) = build_reduced_L(kx, Wi_c, b)
    ev, vec = la.eig(A1r)
    cm_idx = [i for i, e in enumerate(ev) if abs(e.imag + kx * b['U'][-1]) < 0.15]
    idx = max(cm_idx, key=lambda i: ev[i].real)
    lam1 = ev[idx]; v1 = vec[:, idx]
    q1 = P1 @ v1; ux1_raw = Ux1_m @ q1
    sc = ux1_raw[np.argmax(np.abs(ux1_raw))]
    v1 = v1 / sc; q1 = q1 / sc
    ur1, ux1 = Ur1_m @ q1, Ux1_m @ q1
    ev_l, vec_l = la.eig(A1r.conj().T)
    v1_dag = vec_l[:, np.argmin(np.abs(ev_l - np.conj(lam1)))]
    v1_dag = v1_dag / np.conj(np.vdot(v1_dag, v1))

    A0r, P0, R0, (Ur0_m, Ux0_m) = build_reduced_L(0.0, Wi_c, b)
    rhs20 = (pipe_axi_quad_N_model(q1, kx, np.conj(q1), -kx, ur1, ux1, pg, Wi_c, 'sPTT', eps)
             + pipe_axi_quad_N_model(np.conj(q1), -kx, q1, kx, np.conj(ur1), np.conj(ux1), pg, Wi_c, 'sPTT', eps))
    v20 = la.solve(-A0r, R0 @ rhs20).real.astype(complex)
    q20 = P0 @ v20; ur20, ux20 = Ur0_m @ q20, Ux0_m @ q20

    A2r, P2, R2, (Ur2_m, Ux2_m) = build_reduced_L(2.0 * kx, Wi_c, b)
    rhs22 = pipe_axi_quad_N_model(q1, kx, q1, kx, ur1, ux1, pg, Wi_c, 'sPTT', eps)
    v22 = la.solve(2.0 * lam1 * np.eye(4 * (Nr - 1)) - A2r, R2 @ rhs22)
    q22 = P2 @ v22; ur22, ux22 = Ur2_m @ q22, Ux2_m @ q22

    F20 = (pipe_axi_quad_N_model(q1, kx, q20, 0.0, ur1, ux1, pg, Wi_c, 'sPTT', eps)
           + pipe_axi_quad_N_model(q20, 0.0, q1, kx, ur20, ux20, pg, Wi_c, 'sPTT', eps))
    F22 = (pipe_axi_quad_N_model(np.conj(q1), -kx, q22, 2.0 * kx, np.conj(ur1), np.conj(ux1), pg, Wi_c, 'sPTT', eps)
           + pipe_axi_quad_N_model(q22, 2.0 * kx, np.conj(q1), -kx, ur22, ux22, pg, Wi_c, 'sPTT', eps))
    c3m = np.vdot(v1_dag, R1 @ F20); c3h = np.vdot(v1_dag, R1 @ F22); c3 = c3m + c3h
    return dict(Nr=Nr, kx=kx, beta=beta, eps=eps, kappa=kappa, Wi_c=Wi_c,
                c3=[float(c3.real), float(c3.imag)],
                c3_mean=[float(c3m.real), float(c3m.imag)],
                c3_harm=[float(c3h.real), float(c3h.imag)],
                bifurcation='SUBCRITICAL' if c3.real > 0 else 'SUPERCRITICAL')


def verify_giesekus_pipe_tw_nonlinear(Nr, Mx, kx, beta, alpha_G, dWi, gamma=2.2):
    """Independent full nonlinear harmonic-balance TW Newton solve for axisymmetric Giesekus pipe flow."""
    pg = pipe_grid(Nr, gamma=gamma)
    N4 = 4 * Nr
    rg = stuart_landau_pipe_dense(Nr, kx, beta, 'Giesekus', alpha_G=alpha_G, Wi_bracket=(35.0, 80.0), gamma=gamma)
    Wi_c = rg['Wi_c']
    s1 = rg['sigma_1'][0] + 1j * rg['sigma_1'][1]
    c3 = rg['c3'][0] + 1j * rg['c3'][1]
    A_pred = float(np.sqrt(-s1.real * dWi / c3.real))

    A1, (Ur1_m, Ux1_m), b = pipe_axi_linear(pg, kx, Wi_c, beta, 'Giesekus', alpha_G=alpha_G)
    ev, vec = la.eig(A1)
    cm_idx = [i for i, e in enumerate(ev) if abs(e.imag + kx * b['U'][-1]) < 0.15]
    idx = max(cm_idx, key=lambda i: ev[i].real)
    lam1 = ev[idx]; q1 = vec[:, idx]
    ux1_raw = Ux1_m @ q1; q1 = q1 / ux1_raw[np.argmax(np.abs(ux1_raw))]
    ur1, ux1 = Ur1_m @ q1, Ux1_m @ q1
    A0, _, _ = pipe_axi_linear(pg, 0.0, Wi_c, beta, 'Giesekus', alpha_G=alpha_G, base=b)
    rhs20 = (pipe_axi_quad_N_model(q1, kx, np.conj(q1), -kx, ur1, ux1, pg, Wi_c, 'Giesekus', alpha_G=alpha_G)
             + pipe_axi_quad_N_model(np.conj(q1), -kx, q1, kx, np.conj(ur1), np.conj(ux1), pg, Wi_c, 'Giesekus', alpha_G=alpha_G))
    q20 = la.solve(-A0, rhs20).real.astype(complex)
    A2, _, _ = pipe_axi_linear(pg, 2.0 * kx, Wi_c, beta, 'Giesekus', alpha_G=alpha_G, base=b)
    rhs22 = pipe_axi_quad_N_model(q1, kx, q1, kx, ur1, ux1, pg, Wi_c, 'Giesekus', alpha_G=alpha_G)
    q22 = la.solve(2.0 * lam1 * np.eye(N4) - A2, rhs22)

    Wi_t = Wi_c + dWi
    c_pred = float(-(lam1.imag + s1.imag * dWi + c3.imag * (A_pred**2)) / kx)
    base_t = laminar_base(pg['r'], Wi_t, beta, 'Giesekus', alpha_G=alpha_G, D1_for_U=pg['D1e'])
    L = {}; Umap = {}
    for n in range(0, Mx + 1):
        Ln, um, _ = pipe_axi_linear(pg, n * kx, Wi_t, beta, 'Giesekus', alpha_G=alpha_G, base=base_t)
        L[n] = Ln; Umap[n] = um
    pin = q1 / np.linalg.norm(q1)
    D = N4 + 2 * Mx * N4 + 1

    def unpack(X):
        Q = {0: X[0:N4].astype(complex)}
        off = N4
        for n in range(1, Mx + 1):
            qn = X[off:off+N4] + 1j * X[off+N4:off+2*N4]
            Q[n] = qn; Q[-n] = np.conj(qn)
            off += 2 * N4
        return Q, float(X[-1])

    def pack(Q, c):
        parts = [Q[0].real]
        for n in range(1, Mx + 1):
            parts.extend([Q[n].real, Q[n].imag])
        parts.append(np.array([c]))
        return np.concatenate(parts)

    def residual(X):
        Q, c = unpack(X)
        Ur = {}; Ux = {}
        for n in range(0, Mx + 1):
            Ur[n] = Umap[n][0] @ Q[n]; Ux[n] = Umap[n][1] @ Q[n]
            if n > 0:
                Ur[-n] = np.conj(Ur[n]); Ux[-n] = np.conj(Ux[n])
        res = []
        for n in range(0, Mx + 1):
            rn = (1j * n * kx * c) * Q[n] + L[n] @ Q[n]
            for a in range(-Mx, Mx + 1):
                bb = n - a
                if -Mx <= bb <= Mx:
                    rn = rn + pipe_axi_quad_N_model(Q[a], a * kx, Q[bb], bb * kx, Ur[a], Ux[a], pg, Wi_t, 'Giesekus', alpha_G=alpha_G)
            if n == 0:
                res.append(rn.real)
            else:
                res.extend([rn.real, rn.imag])
        res.append(np.array([float(np.imag(np.vdot(pin, Q[1])))]))
        return np.concatenate(res)

    Qinit = {n: np.zeros(N4, dtype=complex) for n in range(-Mx, Mx + 1)}
    Qinit[0] = (A_pred**2) * q20
    Qinit[1] = A_pred * q1; Qinit[-1] = np.conj(Qinit[1])
    Qinit[2] = (A_pred**2) * q22; Qinit[-2] = np.conj(Qinit[2])
    X = pack(Qinit, c_pred)
    eps_fd = 1e-8
    rn = 1.0
    for _ in range(10):
        R = residual(X)
        rn = float(np.linalg.norm(R))
        if rn < 1e-12:
            break
        J = np.zeros((D, D))
        for j in range(D):
            Xp = X.copy(); Xp[j] += eps_fd
            J[:, j] = (residual(Xp) - R) / eps_fd
        X += la.solve(J, -R)
    Qsol, csol = unpack(X)
    amp_ux1 = float(2.0 * np.max(np.abs(Umap[1][1] @ Qsol[1])))
    return dict(Nr=Nr, Mx=Mx, beta=beta, kx=kx, Wi_c=Wi_c, Wi=Wi_t, dWi=dWi,
                residual=rn, amp_ux1=amp_ux1, amp_wnl=2.0 * A_pred,
                ratio=amp_ux1 / (2.0 * A_pred), c=csol, c_wnl=c_pred,
                bifurcation=rg['bifurcation'])


def main():
    t0 = time.time()
    out = {}

    # ==========================================================================
    # SECTION 1: DIRECT BENCHMARK VS BURNS ET AL. (Dec 2026, arXiv:2612.05864)
    # ==========================================================================
    print("=== SECTION 1: BURNS ET AL. (arXiv:2612.05864) BENCHMARK (beta=0.50, eps=1e-3, Wi=180) ===", flush=True)
    burns = {'point_checks': [], 'kappa3e6_band': {}, 'kappa3e6_Wi_window': {}, 'radial_conv': []}

    for kap in [0.0, 3e-6, 5e-5]:
        pg80 = pipe_grid(80, gamma=1.5)
        for label, Re, bc, db in [
            ('Re0_k0base_neumann', 0.0, 'neumann', False),
            ('Re0_diffbase_neumann', 0.0, 'neumann', True),
            ('Re0_diffbase_lap0', 0.0, 'lap0', True),
            ('Re0.01_diffbase_lap0', 0.01, 'lap0', True),
        ]:
            e, b = pipe_axi_linear_sPTT_eig(80, 1.0, 180.0, 0.50, 1e-3, kap, Re=Re, bc=bc, diff_base=db, gamma=1.5)
            U0_exact = eval_pipe_even_at_r0(pg80, b['U'])
            Cxx0_exact = eval_pipe_even_at_r0(pg80, b['Cxx'])
            rec = dict(kappa=kap, case=label, Re=Re, bc=bc, diff_base=db,
                       sigma_r=float(e.real), sigma_i=float(e.imag),
                       c_over_U0=float((-e.imag / 1.0) / U0_exact),
                       Cxx_r0=Cxx0_exact, U_r0=U0_exact)
            burns['point_checks'].append(rec)
            print(f"  kap={kap:.0e} {label:22s}: sigma={e.real:+.7f}{e.imag:+.7f}i  c/U0={rec['c_over_U0']:.6f} Cxx(r=0)={Cxx0_exact:.2f}", flush=True)

    # Radial convergence at Wi=180, beta=0.50, kx=1.0, kappa=3e-6 (Re=0 and Re=0.01, diff-base lap0)
    for Nr in [64, 80, 96]:
        e0, _ = pipe_axi_linear_sPTT_eig(Nr, 1.0, 180.0, 0.50, 1e-3, 3e-6, Re=0.0, bc='lap0', diff_base=True, gamma=1.5)
        e1, _ = pipe_axi_linear_sPTT_eig(Nr, 1.0, 180.0, 0.50, 1e-3, 3e-6, Re=0.01, bc='lap0', diff_base=True, gamma=1.5)
        burns['radial_conv'].append(dict(Nr=Nr, Re0_sigma_r=float(e0.real), Re0_sigma_i=float(e0.imag),
                                         Re001_sigma_r=float(e1.real), Re001_sigma_i=float(e1.imag)))
        print(f"  Radial conv Nr={Nr}: Re=0 sigma_r={e0.real:+.8f}, Re=0.01 sigma_r={e1.real:+.8f}", flush=True)

    # Exact unstable kx band & neutral phase speeds at Wi=180, beta=0.50, kappa=3e-6 (Re=0 and Re=0.01)
    pg80 = pipe_grid(80, gamma=1.5)
    for Re_val, tag in [(0.0, 'Re0'), (0.01, 'Re0.01')]:
        def gr_k(kx):
            return float(pipe_axi_linear_sPTT_eig(80, kx, 180.0, 0.50, 1e-3, 3e-6, Re=Re_val, bc='lap0', diff_base=True, gamma=1.5)[0].real)
        k_lo = float(brentq(gr_k, 0.85, 0.99, xtol=1e-5))
        k_hi = float(brentq(gr_k, 1.00, 1.15, xtol=1e-5))
        res_pk = minimize_scalar(lambda k: -gr_k(k), bounds=(0.95, 1.03), method='bounded', options={'xatol': 1e-4})
        e_lo, b_lo = pipe_axi_linear_sPTT_eig(80, k_lo, 180.0, 0.50, 1e-3, 3e-6, Re=Re_val, bc='lap0', diff_base=True, gamma=1.5)
        e_hi, b_hi = pipe_axi_linear_sPTT_eig(80, k_hi, 180.0, 0.50, 1e-3, 3e-6, Re=Re_val, bc='lap0', diff_base=True, gamma=1.5)
        U0_lo = eval_pipe_even_at_r0(pg80, b_lo['U'])
        U0_hi = eval_pipe_even_at_r0(pg80, b_hi['U'])
        burns['kappa3e6_band'][tag] = dict(
            kx_min=k_lo, kx_max=k_hi, kx_peak=float(res_pk.x), sigma_r_peak=float(-res_pk.fun),
            c_over_U0_kmin=float((-e_lo.imag / k_lo) / U0_lo),
            c_over_U0_kmax=float((-e_hi.imag / k_hi) / U0_hi)
        )
        print(f"  Burns band ({tag}): {k_lo:.4f} < kx < {k_hi:.4f}, peak sigma_r={-res_pk.fun:+.7f} at kx={res_pk.x:.4f}, "
              f"c/U0=[{burns['kappa3e6_band'][tag]['c_over_U0_kmin']:.5f}, {burns['kappa3e6_band'][tag]['c_over_U0_kmax']:.5f}]", flush=True)

    # Bounded Wi window at beta=0.50, kx=1.0, kappa=3e-6 (Re=0, diff-base lap0) -> explains Burns Fig 1e & 1g!
    def gr_W(Wi):
        return float(pipe_axi_linear_sPTT_eig(80, 1.0, Wi, 0.50, 1e-3, 3e-6, Re=0.0, bc='lap0', diff_base=True, gamma=1.5)[0].real)
    Wi_low = float(brentq(gr_W, 130.0, 180.0, xtol=1e-4))
    w_prev, g_prev = 180.0, gr_W(180.0)
    Wi_high = None
    for w_next in [250.0, 400.0, 700.0, 1200.0, 1800.0, 2500.0]:
        g_next = gr_W(w_next)
        if g_prev > 0 and g_next < 0:
            Wi_high = float(brentq(gr_W, w_prev, w_next, xtol=1e-3))
            break
        w_prev, g_prev = w_next, g_next
    burns['kappa3e6_Wi_window'] = dict(kx=1.0, Re=0.0, Wi_low=Wi_low, Wi_high=Wi_high,
                                       g_165=gr_W(165.0), g_180=gr_W(180.0), g_400=gr_W(400.0),
                                       g_1000=gr_W(1000.0), g_2000=gr_W(2000.0))
    print(f"  Bounded Wi window (Re=0, kx=1.0, kap=3e-6): Wi in [{Wi_low:.2f}, {Wi_high:.2f}]", flush=True)
    out['section1_burns_benchmark'] = burns

    # ==========================================================================
    # SECTION 2: DIFFUSIVE-BASE VS FROZEN-BASE kappa_ext (beta=0.65 & beta=0.50)
    # ==========================================================================
    print("\n=== SECTION 2: SELF-CONSISTENT DIFFUSIVE-BASE vs FROZEN-BASE kappa_ext ===", flush=True)
    kap_comp = []
    cases_k = [
        # beta = 0.65 (original Section 2.5 benchmarks)
        dict(label='pipe_m0_b065_Wi138.4', geom='pipe', beta=0.65, Wi=138.4, kx=1.470, kz=0.0),
        dict(label='pipe_m0_b065_Wi200', geom='pipe', beta=0.65, Wi=200.0, kx=1.470, kz=0.0),
        dict(label='chan_2d_b065_Wi92.53', geom='chan', beta=0.65, Wi=92.53, kx=0.856, kz=0.0),
        dict(label='chan_3d_b065_Wi72.6', geom='chan', beta=0.65, Wi=72.6, kx=0.856, kz=0.948),
        dict(label='chan_3d_b065_Wi150', geom='chan', beta=0.65, Wi=150.0, kx=0.856, kz=0.948),
        # beta = 0.50 (Burns et al. benchmark)
        dict(label='pipe_m0_b050_Wi123.9', geom='pipe', beta=0.50, Wi=123.9, kx=1.0286, kz=0.0),
        dict(label='pipe_m0_b050_Wi180', geom='pipe', beta=0.50, Wi=180.0, kx=1.000, kz=0.0),
        dict(label='chan_2d_b050_Wi180', geom='chan', beta=0.50, Wi=180.0, kx=0.650, kz=0.0),
        dict(label='chan_3d_b050_Wi180', geom='chan', beta=0.50, Wi=180.0, kx=0.650, kz=0.800),
        dict(label='chan_3d_b080_Wi150', geom='chan', beta=0.80, Wi=150.0, kx=1.200, kz=1.200),
    ]
    for c in cases_k:
        if c['geom'] == 'pipe':
            ke_k0 = find_kap_ext(lambda k: pipe_axi_linear_sPTT_eig(80, c['kx'], c['Wi'], c['beta'], 1e-3, k, 0.0, 'neumann', False, 1.5)[0].real)
            ke_db = find_kap_ext(lambda k: pipe_axi_linear_sPTT_eig(80, c['kx'], c['Wi'], c['beta'], 1e-3, k, 0.0, 'lap0', True, 1.5)[0].real)
            sr_5e5_db = float(pipe_axi_linear_sPTT_eig(80, c['kx'], c['Wi'], c['beta'], 1e-3, 5e-5, 0.0, 'lap0', True, 1.5)[0].real)
            sr_0 = float(pipe_axi_linear_sPTT_eig(80, c['kx'], c['Wi'], c['beta'], 1e-3, 0.0, 0.0, 'lap0', False, 1.5)[0].real)
        else:
            ke_k0 = find_kap_ext(lambda k: chan_3d_linear_sPTT_eig(80, c['kx'], c['kz'], c['Wi'], c['beta'], 1e-3, k, 'neumann', False)[0].real)
            ke_db = find_kap_ext(lambda k: chan_3d_linear_sPTT_eig(80, c['kx'], c['kz'], c['Wi'], c['beta'], 1e-3, k, 'lap0', True)[0].real)
            sr_5e5_db = float(chan_3d_linear_sPTT_eig(80, c['kx'], c['kz'], c['Wi'], c['beta'], 1e-3, 5e-5, 'lap0', True)[0].real)
            sr_0 = float(chan_3d_linear_sPTT_eig(80, c['kx'], c['kz'], c['Wi'], c['beta'], 1e-3, 0.0, 'lap0', False)[0].real)
        rec = dict(**c, sigma_r_k0=sr_0, kappa_ext_frozen_base=ke_k0, kappa_ext_diff_base=ke_db,
                   ratio_frozen_to_diff=ke_k0 / ke_db, sigma_r_5e5_diff_base=sr_5e5_db)
        kap_comp.append(rec)
        print(f"  {c['label']:24s}: k0_base={ke_k0:.4e} | diff_base={ke_db:.4e} ({ke_k0/ke_db:.2f}x) | sig(5e-5,db)={sr_5e5_db:+.6f}", flush=True)

    # Radial convergence of diff-base kappa_ext at N=64, 80, 96 for pipe & chan 3D (beta=0.65)
    kap_conv = []
    for Nt in [64, 80, 96]:
        kp = find_kap_ext(lambda k: pipe_axi_linear_sPTT_eig(Nt, 1.470, 138.4, 0.65, 1e-3, k, 0.0, 'lap0', True, 1.5)[0].real)
        kc = find_kap_ext(lambda k: chan_3d_linear_sPTT_eig(Nt, 0.856, 0.948, 72.6, 0.65, 1e-3, k, 'lap0', True)[0].real)
        kap_conv.append(dict(N=Nt, pipe_kap_ext_db=kp, chan3d_kap_ext_db=kc, ratio=kc / kp))
        print(f"  diff-base kap_ext conv N={Nt}: pipe={kp:.5e}, chan3d={kc:.5e} (ratio={kc/kp:.2f}x)", flush=True)
    out['section2_diffusive_base_kappa'] = dict(cases=kap_comp, radial_conv=kap_conv)

    # ==========================================================================
    # SECTION 3: EXTENDED WNL SWEEP & SUPERCRITICAL PIPE GIESEKUS CONVERGENCE
    # ==========================================================================
    print("\n=== SECTION 3: EXTENDED WNL SWEEP (BURNS beta=0.50 & PIPE SIGN REVERSAL) ===", flush=True)
    wnl = {'convergence': {}, 'pipe_sPTT_beta_sweep': [], 'pipe_Giesekus_beta_sweep': [],
           'chan_sPTT_beta_sweep': [], 'chan_Giesekus_beta_sweep': []}

    # Radial convergence tables (Nr = 48, 64, 80, 96, 120)
    wnl['convergence']['pipe_sPTT_b050_kx1.0'] = [
        stuart_landau_pipe_dense(Nr, 1.0, 0.50, 'sPTT', eps=1e-3, Wi_bracket=(80.0, 120.0)) for Nr in [48, 64, 80, 96, 120]
    ]
    wnl['convergence']['pipe_sPTT_b050_kxopt'] = [
        stuart_landau_pipe_dense(Nr, 1.0286, 0.50, 'sPTT', eps=1e-3, Wi_bracket=(80.0, 120.0)) for Nr in [48, 64, 80, 96, 120]
    ]
    wnl['convergence']['pipe_Giesekus_b040_kxopt'] = [
        stuart_landau_pipe_dense(Nr, 0.8318, 0.40, 'Giesekus', alpha_G=1e-3, Wi_bracket=(35.0, 75.0)) for Nr in [48, 64, 80, 96, 120]
    ]
    wnl['convergence']['pipe_Giesekus_b050_kxopt'] = [
        stuart_landau_pipe_dense(Nr, 1.0484, 0.50, 'Giesekus', alpha_G=1e-3, Wi_bracket=(35.0, 75.0)) for Nr in [48, 64, 80, 96, 120]
    ]
    wnl['convergence']['pipe_Giesekus_b055_kxopt'] = [
        stuart_landau_pipe_dense(Nr, 1.1803, 0.55, 'Giesekus', alpha_G=1e-3, Wi_bracket=(35.0, 75.0)) for Nr in [48, 64, 80, 96, 120]
    ]
    wnl['convergence']['pipe_sPTT_b065_eps1e4_kx045'] = [
        stuart_landau_pipe_dense(Nr, 0.45, 0.65, 'sPTT', eps=1e-4, Wi_bracket=(140.0, 220.0)) for Nr in [64, 80, 96, 120]
    ]
    for name, rows in wnl['convergence'].items():
        r0, r1 = rows[0], rows[-1]
        print(f"  CONV {name}: N={r0['Nr']}->{r1['Nr']}: Wi_c={r1['Wi_c']:.7f}, c3={r1['c3'][0]:+.5f} "
              f"(mean={r1['c3_mean'][0]:+.4f}, harm={r1['c3_harm'][0]:+.4f}) [{r1['bifurcation']}]", flush=True)

    # Broad sweeps at Nr = N = 80
    for beta, kx, br in [
        (0.30, 0.75, (80.0, 150.0)), (0.40, 0.90, (80.0, 140.0)), (0.50, 1.00, (80.0, 130.0)),
        (0.50, 1.0286, (80.0, 130.0)), (0.55, 1.20, (80.0, 130.0)), (0.60, 1.35, (80.0, 135.0)),
        (0.65, 1.47, (90.0, 130.0)), (0.70, 1.65, (110.0, 170.0)), (0.75, 2.00, (160.0, 260.0)),
    ]:
        r = stuart_landau_pipe_dense(80, kx, beta, 'sPTT', eps=1e-3, Wi_bracket=br)
        wnl['pipe_sPTT_beta_sweep'].append(r)
        print(f"  PIPE sPTT b={beta:.2f} kx={kx:.4f}: Wi_c={r['Wi_c']:7.3f} c3={r['c3'][0]:+9.3f} (m={r['c3_mean'][0]:+8.3f}, h={r['c3_harm'][0]:+8.3f}) {r['bifurcation']}", flush=True)

    for beta, kx, br in [
        (0.30, 0.65, (35.0, 80.0)), (0.40, 0.8318, (35.0, 75.0)), (0.40, 1.00, (35.0, 75.0)),
        (0.45, 0.94, (35.0, 75.0)), (0.50, 1.0484, (35.0, 75.0)), (0.50, 1.20, (35.0, 75.0)),
        (0.55, 1.1803, (35.0, 75.0)), (0.60, 1.35, (40.0, 80.0)), (0.65, 1.40, (45.0, 80.0)),
        (0.70, 1.40, (70.0, 130.0)),
    ]:
        r = stuart_landau_pipe_dense(80, kx, beta, 'Giesekus', alpha_G=1e-3, Wi_bracket=br)
        wnl['pipe_Giesekus_beta_sweep'].append(r)
        print(f"  PIPE Gies b={beta:.2f} kx={kx:.4f}: Wi_c={r['Wi_c']:7.3f} c3={r['c3'][0]:+9.3f} (m={r['c3_mean'][0]:+8.3f}, h={r['c3_harm'][0]:+8.3f}) {r['bifurcation']}", flush=True)

    for beta, kx, br in [
        (0.40, 0.55, (120.0, 210.0)), (0.50, 0.65, (80.0, 150.0)), (0.55, 0.72, (70.0, 130.0)),
        (0.60, 0.80, (60.0, 110.0)), (0.65, 0.856, (60.0, 95.0)), (0.70, 1.00, (50.0, 90.0)),
        (0.75, 1.20, (45.0, 80.0)), (0.80, 1.50, (40.0, 75.0)), (0.85, 2.00, (40.0, 75.0)),
    ]:
        r = stuart_landau_channel(80, kx, beta, 'sPTT', eps=1e-3, Wi_bracket=br)
        wnl['chan_sPTT_beta_sweep'].append(r)
        print(f"  CHAN sPTT b={beta:.2f} kx={kx:.3f}: Wi_c={r['Wi_c']:7.3f} c3={r['c3'][0]:+9.3f} (m={r['c3_mean'][0]:+8.3f}, h={r['c3_harm'][0]:+8.3f}) {r['bifurcation']}", flush=True)

    for beta, kx, br in [
        (0.40, 0.60, (30.0, 120.0)), (0.50, 0.75, (25.0, 90.0)), (0.60, 0.90, (25.0, 80.0)),
        (0.65, 1.00, (25.0, 75.0)), (0.70, 1.00, (30.0, 80.0)),
    ]:
        r = stuart_landau_channel(80, kx, beta, 'Giesekus', alpha_G=1e-3, Wi_bracket=br)
        wnl['chan_Giesekus_beta_sweep'].append(r)
        print(f"  CHAN Gies b={beta:.2f} kx={kx:.3f}: Wi_c={r['Wi_c']:7.3f} c3={r['c3'][0]:+9.3f} (m={r['c3_mean'][0]:+8.3f}, h={r['c3_harm'][0]:+8.3f}) {r['bifurcation']}", flush=True)

    out['section3_extended_wnl'] = wnl

    # ==========================================================================
    # SECTION 4: DIFFUSIVE-BASE WNL AT BURNS kappa=3e-6, NONLINEAR TW VERIFICATION
    #            & 3D FENE-P CHANNEL DIFFUSIVE-BASE kappa_ext
    # ==========================================================================
    print("\n=== SECTION 4: DIFFUSIVE-BASE WNL (BURNS), NONLINEAR TW & FENE-P kappa_ext ===", flush=True)
    sec4 = {'burns_diff_wnl': [], 'nonlinear_tw_checks': [], 'fenep_3d_kappa': []}

    for Nr in [64, 80, 96]:
        rd = stuart_landau_pipe_diffusive(Nr, 1.0, 0.50, 1e-3, 3e-6, (140.0, 180.0))
        sec4['burns_diff_wnl'].append(rd)
        print(f"  Burns diff-base WNL (kap=3e-6, b=0.50, kx=1.0) Nr={Nr}: Wi_c={rd['Wi_c']:.5f}, "
              f"c3={rd['c3'][0]:+.4f}{rd['c3'][1]:+.3f}i (m={rd['c3_mean'][0]:+.3f}, h={rd['c3_harm'][0]:+.3f}) {rd['bifurcation']}", flush=True)
    rd_hi = stuart_landau_pipe_diffusive(80, 1.0, 0.50, 1e-3, 3e-6, (1200.0, 1800.0))
    sec4['burns_diff_wnl_upper'] = rd_hi
    print(f"  Burns upper branch  (kap=3e-6, b=0.50, kx=1.0) Nr=80: Wi_c={rd_hi['Wi_c']:.2f}, c3={rd_hi['c3'][0]:+.4f} {rd_hi['bifurcation']}", flush=True)

    # Full nonlinear sPTT TW check at Burns beta=0.50, kx=1.0 (subcritical Wi < Wi_c)
    r_b50 = stuart_landau_pipe_dense(64, 1.0, 0.50, 'sPTT', eps=1e-3, Wi_bracket=(80.0, 120.0))
    Wi_c50, s1_50, c3_50 = r_b50['Wi_c'], r_b50['sigma_1'][0], r_b50['c3'][0]
    dWi50 = -0.30
    A_p50 = float(np.sqrt(-s1_50 * dWi50 / c3_50))
    tw50 = PipeAxiTWSolver(48, 6, kx=1.0, beta=0.50, eps=1e-3, gamma=2.2, kappa=0.0)
    tw50._ensure_linear_cache(Wi_c50 + dWi50)
    A1_50, (_, Ux1_50), b50 = pipe_axi_linear(tw50.pg, 1.0, Wi_c50, 0.50, 'sPTT', eps=1e-3)
    ev50, vec50 = la.eig(A1_50)
    cm50 = [i for i, e in enumerate(ev50) if abs(e.imag + 1.0 * b50['U'][-1]) < 0.15]
    idx50 = max(cm50, key=lambda i: ev50[i].real)
    q1_50 = vec50[:, idx50]; ux50 = Ux1_50 @ q1_50; q1_50 = q1_50 / ux50[np.argmax(np.abs(ux50))]
    pin50 = q1_50 / np.linalg.norm(q1_50)
    Qi50 = {n: np.zeros(tw50.N4, dtype=complex) for n in range(-tw50.Mx, tw50.Mx + 1)}
    Qi50[1] = A_p50 * q1_50; Qi50[-1] = np.conj(Qi50[1])
    X50 = tw50.pack(Qi50, float(-ev50[idx50].imag))
    rn50 = 1.0
    for _ in range(12):
        R50, J50 = tw50.residual_and_jacobian(X50, Wi_c50 + dWi50, pin50, True)
        rn50 = float(np.linalg.norm(R50))
        if rn50 < 1e-12:
            break
        X50 += la.solve(J50, -R50)
    obs50 = tw50.wave_observables(X50, Wi_c50 + dWi50)
    rec_s50 = dict(model='sPTT', Nr=48, Mx=6, beta=0.50, kx=1.0, Wi_c=Wi_c50, Wi=Wi_c50 + dWi50, dWi=dWi50,
                   residual=rn50, amp_ux1=obs50['amp_ux1'], amp_wnl=2.0 * A_p50,
                   ratio=obs50['amp_ux1'] / (2.0 * A_p50), c=obs50['c'], bifurcation='SUBCRITICAL')
    sec4['nonlinear_tw_checks'].append(rec_s50)
    print(f"  NL TW sPTT b=0.50 (subcrit): Wi={rec_s50['Wi']:.4f} < {Wi_c50:.4f}, ||R||={rn50:.2e}, ratio={rec_s50['ratio']:.5f}", flush=True)

    # Full nonlinear Giesekus TW checks: supercritical (beta=0.45, 0.40) and subcritical (beta=0.65)
    for bg, kg, dwg in [(0.45, 0.94, +0.001), (0.45, 0.94, +0.005), (0.40, 0.8318, +0.002), (0.65, 1.40, -0.05)]:
        rg_nl = verify_giesekus_pipe_tw_nonlinear(48, 3, kg, bg, 1e-3, dwg, gamma=2.2)
        rg_nl['model'] = 'Giesekus'
        sec4['nonlinear_tw_checks'].append(rg_nl)
        print(f"  NL TW Gies b={bg:.2f} ({rg_nl['bifurcation']}): Wi={rg_nl['Wi']:.5f} (Wi_c={rg_nl['Wi_c']:.5f}), "
              f"||R||={rg_nl['residual']:.2e}, ratio={rg_nl['ratio']:.5f}", flush=True)

    # 3D FENE-P channel diffusive-base kappa_ext
    for kz_f in [0.948, 1.30]:
        e0, _ = chan_3d_linear_FENEP_eig(80, 0.856, kz_f, 150.0, 0.65, 1000.0, 0.0, False)
        e5, _ = chan_3d_linear_FENEP_eig(80, 0.856, kz_f, 150.0, 0.65, 1000.0, 5e-5, True)
        ke_f = find_kap_ext(lambda k: chan_3d_linear_FENEP_eig(80, 0.856, kz_f, 150.0, 0.65, 1000.0, k, True)[0].real, hi0=1e-5)
        rec_f = dict(beta=0.65, L2=1000.0, Wi=150.0, kx=0.856, kz=kz_f,
                     sigma_r_k0=float(e0.real), sigma_r_5e5_diff_base=float(e5.real), kappa_ext_diff_base=ke_f)
        sec4['fenep_3d_kappa'].append(rec_f)
        print(f"  FENE-P 3D Chan (Wi=150, kz={kz_f}): sig(0)={e0.real:+.6f}, sig(5e-5,db)={e5.real:+.6f}, kap_ext(db)={ke_f:.4e}", flush=True)

    out['section4_extra_verification'] = sec4
    out['runtime_s'] = time.time() - t0
    out_path = os.path.join(THIS_DIR, 'part5_revision_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_s']:.1f}s.", flush=True)


if __name__ == '__main__':
    main()
