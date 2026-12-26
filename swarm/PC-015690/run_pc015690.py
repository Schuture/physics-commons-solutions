#!/usr/bin/env python3
"""
Reproducible linear stability & asymptotic analysis suite for PC-015690:
"Is the polymer diffusive instability a physical instability of dilute polymer shear flows?"

Three independent discretizations / formulations are included:
  (1) 4x4 Stokes-eliminated Chebyshev collocation (coupled 2nd-order biharmonic solve, O(N^4) cond.)
  (2) 7x7 primitive-variable (u, v, p, cxx, cxy, cyy, n) Chebyshev collocation
  (3) 4th-order finite-difference (5-point stencil on stretched wall-clustered grid)
Plus:
  - Exact eps -> 0 Regime I semi-infinite Chebyshev wall-layer solver
  - Exact SymPy bulk diffusion symbol factorization (Models B, C1, C1+alpha_ev, C2)
  - FENE-P 5x5 Stokes-eliminated two-fluid solver
  - Exact eps > 0 coupled PPF base-state solver
  - Equilibrium wall-depletion-layer two-fluid PCF solver

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015690/run_pc015690.py
Outputs:
  submission/PC-015690/data/results.json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import time
from pathlib import Path
import numpy as np
from scipy import linalg
import sympy as sp


OUT_DIR = Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Differentiation matrices
# ---------------------------------------------------------------------------
def cheb(N):
    """Chebyshev-Gauss-Lobatto nodes on [-1, 1] (y[0]=+1, y[N]=-1) and exact D matrix."""
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** np.arange(N + 1))
    dX = x[:, None] - x[None, :]
    D = (c[:, None] / c[None, :]) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return x, D


def cheb_semi_inf(N, Lmax=40.0):
    """Linear Chebyshev-Gauss-Lobatto grid on [0, Lmax] (Y[0]=Lmax, Y[N]=0)."""
    x, Dx = cheb(N)
    Y = 0.5 * Lmax * (1.0 + x)
    D = (2.0 / Lmax) * Dx
    return Y, D, D @ D


def fd4_matrices(M, stretch=0.0):
    """
    Independent 4th-order finite-difference differentiation matrices D, D2 on [-1, 1]
    using M points (uniform computational xi in [-1, 1] mapped via y = tanh(s*xi)/tanh(s)).
    One-sided 5-point stencils at boundaries (exact for degree-4 polynomials).
    """
    xi = np.linspace(1.0, -1.0, M)
    h = xi[1] - xi[0]  # negative
    Dx = np.zeros((M, M))
    Dx2 = np.zeros((M, M))

    def fd_weights(x0, pts, order):
        # Fornberg algorithm for arbitrary stencil
        n = len(pts)
        c = np.zeros((order + 1, n))
        c1 = 1.0
        c4 = pts[0] - x0
        c[0, 0] = 1.0
        for i in range(1, n):
            mn = min(i, order)
            c2 = 1.0
            c5 = c4
            c4 = pts[i] - x0
            for j in range(i):
                c3 = pts[i] - pts[j]
                c2 *= c3
                if j == i - 1:
                    for k in range(mn, 0, -1):
                        c[k, i] = c1 * (k * c[k - 1, i - 1] - c5 * c[k, i - 1]) / c2
                    c[0, i] = -c1 * c5 * c[0, i - 1] / c2
                for k in range(mn, 0, -1):
                    c[k, j] = (c4 * c[k, j] - k * c[k - 1, j]) / c3
                c[0, j] = c4 * c[0, j] / c3
            c1 = c2
        return c[order, :]

    for i in range(M):
        if i < 2:
            idx = np.arange(0, 6)
        elif i >= M - 2:
            idx = np.arange(M - 6, M)
        else:
            idx = np.arange(i - 2, i + 3)
        Dx[i, idx] = fd_weights(xi[i], xi[idx], 1)
        Dx2[i, idx] = fd_weights(xi[i], xi[idx], 2)

    if stretch <= 0.0:
        return xi, Dx, Dx2
    ts = np.tanh(stretch)
    y = np.tanh(stretch * xi) / ts
    sech2 = 1.0 / np.cosh(stretch * xi) ** 2
    dydx = stretch * sech2 / ts
    d2ydx2 = -2.0 * stretch**2 * np.tanh(stretch * xi) * sech2 / ts
    dxdy = 1.0 / dydx
    d2xdy2 = -d2ydx2 / dydx**3
    D = dxdy[:, None] * Dx
    D2 = (dxdy**2)[:, None] * Dx2 + d2xdy2[:, None] * Dx
    return y, D, D2


# ---------------------------------------------------------------------------
# Exact Stokes elimination (coupled 2nd-order biharmonic, O(N^4) cond.)
# ---------------------------------------------------------------------------
def stokes_psi_coupled(D, D2, k, beta, Wi, n_cols=4, T_list=None, slip_len=0.0):
    M = D.shape[0]
    I = np.eye(M)
    Z = np.zeros((M, M), dtype=complex)
    Lap = D2 - k**2 * I
    ik = 1j * k

    L_blk = np.block([[Lap, -I], [Z, beta * Lap]])
    rhs_blk = np.zeros((2 * M, n_cols * M), dtype=complex)
    if T_list is None:
        ob = (1.0 - beta) / Wi
        rhs_blk[M:, 0*M:1*M] = ob * (ik * D)
        rhs_blk[M:, 1*M:2*M] = ob * (D2 + k**2 * I)
        rhs_blk[M:, 2*M:3*M] = ob * (-ik * D)
    else:
        Txx, Txy, Tyy = T_list
        for j in range(n_cols):
            rhs_blk[M:, j*M:(j+1)*M] = (1.0 - beta) * (
                ik * D @ Txx[j] + (D2 + k**2 * I) @ Txy[j] - ik * D @ Tyy[j]
            )

    L_blk[0, :] = 0.0;       L_blk[0, 0:M] = I[0, :];       rhs_blk[0, :] = 0.0
    L_blk[M - 1, :] = 0.0;   L_blk[M - 1, 0:M] = I[M - 1, :]; rhs_blk[M - 1, :] = 0.0
    L_blk[M, :] = 0.0;       L_blk[M, 0:M] = D[0, :] + slip_len * D2[0, :];       rhs_blk[M, :] = 0.0
    L_blk[2*M - 1, :] = 0.0; L_blk[2*M - 1, 0:M] = D[M - 1, :] - slip_len * D2[M - 1, :]; rhs_blk[2*M - 1, :] = 0.0

    Psi = linalg.solve(L_blk, rhs_blk)[0:M, :]
    return [Psi[:, j*M:(j+1)*M] for j in range(n_cols)]


# ---------------------------------------------------------------------------
# Solver 1: 4x4 Stokes-eliminated Oldroyd-B two-fluid (PCF & exact-base PPF)
# ---------------------------------------------------------------------------
def build_oldroydB_twofluid(N, Wi, beta, eps, k, gamma=1.0, model="B", bc="BC3",
                            flow="PCF", Dn_ratio=1.0, alpha_ev=0.0,
                            stress_in_n=True, conc_in_n=True, grad_up_in_C=True,
                            slip_len=0.0, exact_ppf_base=True, grid=None):
    """
    Build A x = c B x for 2D inertialess Oldroyd-B two-fluid model.
    Models:
      'A': BPK (2023) SM verbatim, w = gamma * eps * Wi * F (so gamma_tf = gamma * Wi).
      'B': dimensionally consistent, w = gamma * eps * F (physical value gamma = 1).
      'C1': 'B' + div(w C) with eps Lap C.
      'C2': 'B' + div(w C) with eps Lap(C - C_b n).
      'SF': pure decoupled 3x3 single-fluid Oldroyd-B (no n equation).
    """
    if grid is None:
        y, D = cheb(N)
        D2 = D @ D
    else:
        y, D, D2 = grid
        N = len(y) - 1
    M = N + 1
    I = np.eye(M)
    Lap = D2 - k**2 * I
    diag = np.diag
    ik = 1j * k

    if flow == "PCF":
        U = y.copy()
        Up = np.ones(M)
        Txy = np.ones(M)
        Txx = 2.0 * Wi * np.ones(M)
    elif flow == "PPF":
        if eps == 0.0 or not exact_ppf_base:
            U = 1.0 - y**2
            Up = -2.0 * y
            Txy = -2.0 * y
            Txx = 8.0 * Wi * y**2
        else:
            # Exact coupled steady PPF base flow for dP/dx = -2
            Lb = np.block([[beta * D2, (1.0 - beta) * D], [-D, I - eps * Wi * D2]])
            rb = np.concatenate([-2.0 * np.ones(M), np.zeros(M)])
            Lb[0, :] = 0.0; Lb[0, 0] = 1.0; rb[0] = 0.0
            Lb[M - 1, :] = 0.0; Lb[M - 1, M - 1] = 1.0; rb[M - 1] = 0.0
            if bc in ("BC3", "BC3_tau", "BC3_conf", "BC_DW"):
                Lb[M, :] = 0.0; Lb[M, M:2*M] = D[0, :]; rb[M] = 0.0
                Lb[2*M - 1, :] = 0.0; Lb[2*M - 1, M:2*M] = D[M - 1, :]; rb[2*M - 1] = 0.0
            else:
                Lb[M, :] = 0.0; Lb[M, 0:M] = -D[0, :]; Lb[M, M] = 1.0; rb[M] = 0.0
                Lb[2*M - 1, :] = 0.0; Lb[2*M - 1, 0:M] = -D[M - 1, :]; Lb[2*M - 1, 2*M - 1] = 1.0; rb[2*M - 1] = 0.0
            sb = linalg.solve(Lb, rb)
            U = sb[:M]; Txy = sb[M:]; Up = D @ U
            Lx = I - eps * Wi * D2
            rx = 2.0 * Wi * Txy * Up
            if bc in ("BC3", "BC3_tau", "BC3_conf", "BC_DW"):
                Lx[0, :] = D[0, :]; rx[0] = 0.0
                Lx[-1, :] = D[-1, :]; rx[-1] = 0.0
            else:
                Lx[0, :] = 0.0; Lx[0, 0] = 1.0; rx[0] = 2.0 * Wi * Txy[0] * Up[0]
                Lx[-1, :] = 0.0; Lx[-1, -1] = 1.0; rx[-1] = 2.0 * Wi * Txy[-1] * Up[-1]
            Txx = linalg.solve(Lx, rx)
    else:
        raise ValueError(flow)

    Cxx = 1.0 + Wi * Txx
    Cxy = Wi * Txy
    Cyy = np.ones(M)
    Cxx_p = D @ Cxx
    Cxy_p = D @ Cxy

    # Pure decoupled 3x3 single-fluid Oldroyd-B
    if model == "SF":
        Psi = stokes_psi_coupled(D, D2, k, beta, Wi, n_cols=3, slip_len=slip_len)
        Ux = [-D @ Psi[j] for j in range(3)]
        Uy = [ik * Psi[j] for j in range(3)]
        A = np.zeros((3 * M, 3 * M), complex)
        B = np.zeros((3 * M, 3 * M), complex)
        def blk(r, c_i): return slice(r * M, (r + 1) * M), slice(c_i * M, (c_i + 1) * M)
        for r in range(3):
            A[blk(r, r)] = ik * diag(U) + (1.0 / Wi) * I - eps * Lap
            B[blk(r, r)] = ik * I
        A[blk(0, 1)] -= 2.0 * diag(Up)
        A[blk(1, 2)] -= diag(Up)
        for j in range(3):
            dUx_x = ik * Ux[j]; dUx_y = D @ Ux[j]
            dUy_x = ik * Uy[j]; dUy_y = D @ Uy[j]
            A[blk(0, j)] += diag(Cxx_p) @ Uy[j] - 2.0 * (diag(Cxx) @ dUx_x + diag(Cxy) @ dUx_y)
            A[blk(1, j)] += diag(Cxy_p) @ Uy[j] - (diag(Cxx) @ dUy_x + diag(Cxy) @ (dUy_y + dUx_x) + diag(Cyy) @ dUx_y)
            A[blk(2, j)] += -2.0 * (diag(Cxy) @ dUy_x + diag(Cyy) @ dUy_y)
        if eps > 0:
            for idx in [0, N]:
                if bc == "BC1":
                    for rc in [0, 1, 2]:
                        A[rc * M + idx, rc * M:(rc + 1) * M] += eps * Lap[idx, :]
                elif bc == "BC2":
                    for rc in [0, 1, 2]:
                        A[rc * M + idx, rc * M:(rc + 1) * M] += eps * D2[idx, :]
                elif bc == "BC3":
                    for rc in [0, 1, 2]:
                        rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
                        A[rr, rc * M:(rc + 1) * M] = D[idx, :]
                elif bc == "BC_DW":
                    rr = idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, 0:M] = D[idx, :]
                    for rc in [1, 2]:
                        rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
                elif bc == "Dir":
                    for rc in [0, 1, 2]:
                        rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
        return y, A, B

    convect_by_up = model in ("C1", "C2")
    diff_conf_only = (model == "C2")
    Psi = stokes_psi_coupled(D, D2, k, beta, Wi, n_cols=4, slip_len=slip_len)
    Ux = [-D @ Psi[j] for j in range(4)]
    Uy = [ik * Psi[j] for j in range(4)]

    coeff = gamma * eps * (Wi if model == "A" else 1.0)
    if not grad_up_in_C:
        coeff = 0.0
    s_n = 1.0 if stress_in_n else 0.0
    c_n = (1.0 + alpha_ev) if conc_in_n else 0.0

    wbx = coeff * s_n * Wi * (D @ Txy) if (flow == "PPF" and grad_up_in_C) else np.zeros(M)
    wbx_p = coeff * s_n * Wi * (D2 @ Txy) if (flow == "PPF" and grad_up_in_C) else np.zeros(M)
    # Linearizing F = (1/n)[-(1+alpha_ev)grad n + Wi div tau] around n_b=1, F_b = s_n Wi Txy' x_hat:
    # Wx[3] acquires -n' w_bx, while inside n continuity div(n_b w' + n' w_b) the -n' w_b and +n' w_b
    # cancel identically (since n*w = eps*n*F has no 1/n factor!).
    Fx_n = [s_n * ik * I, s_n * D, np.zeros((M, M), complex), -(c_n + s_n) * ik * I]
    Fx = [Fx_n[0], Fx_n[1], Fx_n[2],
          Fx_n[3] - (s_n * Wi * diag(D @ Txy) if (flow == "PPF" and model in ("B", "C1", "C2")) else np.zeros((M, M), complex))]
    Fy = [np.zeros((M, M), complex), s_n * ik * I, s_n * D, -(c_n + s_n) * D]
    Wx = [coeff * Fx[j] for j in range(4)]
    Wy = [coeff * Fy[j] for j in range(4)]
    divW = [ik * Wx[j] + D @ Wy[j] for j in range(4)]
    divF_n = [ik * Fx_n[j] + D @ Fy[j] for j in range(4)]
    Vx = [Ux[j] + Wx[j] for j in range(4)]
    Vy = [Uy[j] + Wy[j] for j in range(4)]

    A = np.zeros((4 * M, 4 * M), complex)
    B = np.zeros((4 * M, 4 * M), complex)
    def blk(r, c_i): return slice(r * M, (r + 1) * M), slice(c_i * M, (c_i + 1) * M)

    U_c = U + (wbx if convect_by_up else 0.0)
    Up_c = Up + (wbx_p if grad_up_in_C else 0.0)
    for r in range(3):
        A[blk(r, r)] = ik * diag(U_c) + (1.0 / Wi) * I - eps * Lap
        B[blk(r, r)] = ik * I
    A[blk(0, 1)] -= 2.0 * diag(Up_c)
    A[blk(0, 3)] -= (1.0 / Wi) * I
    A[blk(1, 2)] -= diag(Up_c)
    A[blk(2, 3)] -= (1.0 / Wi) * I

    for j in range(4):
        dVx_x = ik * Vx[j]; dVx_y = D @ Vx[j]
        dVy_x = ik * Vy[j]; dVy_y = D @ Vy[j]
        A[blk(0, j)] += diag(Cxx_p) @ Uy[j] - 2.0 * (diag(Cxx) @ dVx_x + diag(Cxy) @ dVx_y)
        A[blk(1, j)] += diag(Cxy_p) @ Uy[j] - (diag(Cxx) @ dVy_x + diag(Cxy) @ (dVy_y + dVx_x) + diag(Cyy) @ dVx_y)
        A[blk(2, j)] += -2.0 * (diag(Cxy) @ dVy_x + diag(Cyy) @ dVy_y)
        if convect_by_up:
            A[blk(0, j)] += diag(Cxx) @ divW[j] + diag(Cxx_p) @ Wy[j]
            A[blk(1, j)] += diag(Cxy) @ divW[j] + diag(Cxy_p) @ Wy[j]
            A[blk(2, j)] += diag(Cyy) @ divW[j]

    if diff_conf_only:
        for r, Cb in [(0, Cxx), (1, Cxy), (2, Cyy)]:
            A[blk(r, 3)] += eps * (Lap @ diag(Cb))

    en = eps * Dn_ratio
    for j in range(4):
        A[blk(3, j)] = en * divF_n[j]
    A[blk(3, 3)] += ik * diag(U)
    B[blk(3, 3)] = ik * I

    for idx in [0, N]:
        r = 3 * M + idx; A[r, :] = 0.0; B[r, :] = 0.0
        for j in range(4):
            A[r, j * M:(j + 1) * M] = Fy[j][idx, :]
        if eps > 0:
            if bc == "BC1":
                for rc, Cb in [(0, Cxx), (1, Cxy), (2, Cyy)]:
                    rr = rc * M + idx
                    A[rr, rc * M:(rc + 1) * M] += eps * Lap[idx, :]
                    if diff_conf_only:
                        A[rr, 3 * M:4 * M] -= eps * (Lap @ diag(Cb))[idx, :]
            elif bc == "BC1_now":
                for rc in [0, 1, 2]:
                    rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
                    A[rr, rc * M + idx] = ik * U[idx] + 1.0 / Wi
                    B[rr, rc * M + idx] = ik
                A[0 * M + idx, 1 * M + idx] = -2.0 * Up[idx]
                A[0 * M + idx, 3 * M + idx] = -1.0 / Wi
                A[1 * M + idx, 2 * M + idx] = -Up[idx]
                A[2 * M + idx, 3 * M + idx] = -1.0 / Wi
                for j in range(4):
                    du_y = (D @ Ux[j])[idx, :]
                    A[0 * M + idx, j * M:(j + 1) * M] -= 2.0 * Cxy[idx] * du_y
                    A[1 * M + idx, j * M:(j + 1) * M] -= Cyy[idx] * du_y
            elif bc == "BC2":
                for rc, Cb in [(0, Cxx), (1, Cxy), (2, Cyy)]:
                    rr = rc * M + idx
                    A[rr, rc * M:(rc + 1) * M] += eps * D2[idx, :]
                    if diff_conf_only:
                        A[rr, 3 * M:4 * M] -= eps * (D2 @ diag(Cb))[idx, :]
            elif bc == "BC3":
                for rc in [0, 1, 2]:
                    rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
                    A[rr, rc * M:(rc + 1) * M] = D[idx, :]
            elif bc == "BC3_tau":
                for rc, sub_n in [(0, True), (1, False), (2, True)]:
                    rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
                    A[rr, rc * M:(rc + 1) * M] = D[idx, :]
                    if sub_n:
                        A[rr, 3 * M:4 * M] = -D[idx, :]
            elif bc == "BC3_conf":
                for rc, Cb in [(0, Cxx), (1, Cxy), (2, Cyy)]:
                    rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
                    A[rr, rc * M:(rc + 1) * M] = D[idx, :]
                    A[rr, 3 * M:4 * M] = -(D @ diag(Cb))[idx, :]
            elif bc == "BC_DW":
                rr = idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, 0:M] = D[idx, :]
                for rc in [1, 2]:
                    rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
            elif bc == "Dir":
                for rc in [0, 1, 2]:
                    rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
            elif bc == "Dir_conf":
                for rc, Cb in [(0, Cxx), (1, Cxy), (2, Cyy)]:
                    rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
                    A[rr, rc * M + idx] = 1.0; A[rr, 3 * M + idx] = -Cb[idx]
            else:
                raise ValueError(bc)
    return y, A, B


# ---------------------------------------------------------------------------
# Solver 2: Independent 7x7 primitive-variable (u, v, p, cxx, cxy, cyy, n)
# ---------------------------------------------------------------------------
def build_primitive_twofluid(N, Wi, beta, eps, k, gamma=1.0, model="B", bc="BC3"):
    y, D = cheb(N)
    M = N + 1
    D2 = D @ D
    I = np.eye(M)
    Lap = D2 - k**2 * I
    diag = np.diag
    ik = 1j * k
    ob = (1.0 - beta) / Wi
    U = y; Up = np.ones(M)
    Cxx = 1.0 + 2.0 * Wi**2; Cxy = Wi; Cyy = 1.0
    coeff = gamma * eps * (Wi if model == "A" else 1.0)
    conv = (model == "C1")

    Fx = [ik * I, D, np.zeros((M, M), complex), -2.0 * ik * I]
    Fy = [np.zeros((M, M), complex), ik * I, D, -2.0 * D]
    Wx = [coeff * f for f in Fx]; Wy = [coeff * f for f in Fy]
    divW = [ik * Wx[j] + D @ Wy[j] for j in range(4)]
    divF = [ik * Fx[j] + D @ Fy[j] for j in range(4)]

    A = np.zeros((7 * M, 7 * M), complex)
    B = np.zeros((7 * M, 7 * M), complex)
    def blk(r, c_i): return slice(r * M, (r + 1) * M), slice(c_i * M, (c_i + 1) * M)

    A[blk(0, 0)] = -beta * Lap; A[blk(0, 2)] = ik * I
    A[blk(0, 3)] = -ob * ik * I; A[blk(0, 4)] = -ob * D; A[blk(0, 6)] = ob * ik * I
    A[blk(1, 1)] = -beta * Lap; A[blk(1, 2)] = D
    A[blk(1, 4)] = -ob * ik * I; A[blk(1, 5)] = -ob * D; A[blk(1, 6)] = ob * D
    A[blk(2, 0)] = ik * I; A[blk(2, 1)] = D

    A[blk(3, 0)] = -2.0 * (Cxx * ik * I + Cxy * D)
    A[blk(3, 3)] = ik * diag(U) + (1.0 / Wi) * I - eps * Lap
    A[blk(3, 4)] = -2.0 * I; A[blk(3, 6)] = -(1.0 / Wi) * I
    B[blk(3, 3)] = ik * I

    A[blk(4, 0)] = -Cyy * D; A[blk(4, 1)] = -Cxx * ik * I
    A[blk(4, 4)] = ik * diag(U) + (1.0 / Wi) * I - eps * Lap
    A[blk(4, 5)] = -I; B[blk(4, 4)] = ik * I

    A[blk(5, 1)] = -2.0 * (Cxy * ik * I + Cyy * D)
    A[blk(5, 5)] = ik * diag(U) + (1.0 / Wi) * I - eps * Lap
    A[blk(5, 6)] = -(1.0 / Wi) * I; B[blk(5, 5)] = ik * I

    for j, col in enumerate([3, 4, 5, 6]):
        A[blk(3, col)] -= 2.0 * (Cxx * ik * Wx[j] + Cxy * (D @ Wx[j]))
        A[blk(4, col)] -= (Cxx * ik * Wy[j] + Cxy * (D @ Wy[j] + ik * Wx[j]) + Cyy * (D @ Wx[j]))
        A[blk(5, col)] -= 2.0 * (Cxy * ik * Wy[j] + Cyy * (D @ Wy[j]))
        if conv:
            A[blk(3, col)] += Cxx * divW[j]
            A[blk(4, col)] += Cxy * divW[j]
            A[blk(5, col)] += Cyy * divW[j]
        A[blk(6, col)] = eps * divF[j]
    A[blk(6, 6)] += ik * diag(U); B[blk(6, 6)] = ik * I

    for idx in [0, N]:
        for rc in [0, 1]:
            rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
        r = 6 * M + idx; A[r, :] = 0.0; B[r, :] = 0.0
        for j, col in enumerate([3, 4, 5, 6]):
            A[r, col * M:(col + 1) * M] = Fy[j][idx, :]
        if bc == "BC3":
            for rc in [3, 4, 5]:
                rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M:(rc + 1) * M] = D[idx, :]
        elif bc == "BC3_conf":
            for rc, Cb in [(3, Cxx), (4, Cxy), (5, Cyy)]:
                rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
                A[rr, rc * M:(rc + 1) * M] = D[idx, :]; A[rr, 6 * M:7 * M] = -Cb * D[idx, :]
        elif bc == "BC1":
            for rc in [3, 4, 5]:
                rr = rc * M + idx; A[rr, rc * M:(rc + 1) * M] += eps * Lap[idx, :]
        elif bc == "BC_DW":
            rr = 3 * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, 3 * M:4 * M] = D[idx, :]
            for rc in [4, 5]:
                rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
        elif bc == "Dir":
            for rc in [3, 4, 5]:
                rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
    return y, A, B


# ---------------------------------------------------------------------------
# Solver 3: Exact eps -> 0 Regime I semi-infinite Chebyshev solver
# ---------------------------------------------------------------------------
def build_regime1(N, Wi, beta, kbar, gamma_tf=1.0, model="B", bc="BC3", lam=1.0, Lmax=40.0):
    M = N + 1
    Y, D, D2 = cheb_semi_inf(N, Lmax=Lmax)
    I = np.eye(M); Lap = D2 - kbar**2 * I; ik = 1j * kbar; diag = np.diag
    sigma = (1.0 - beta) / beta if beta > 0 else 1e12
    Cxx = 1.0 + 2.0 * (Wi * lam) ** 2; Cxy = Wi * lam; Cyy = 1.0

    if sigma == 0.0:
        Ux = [np.zeros((M, M), complex) for _ in range(4)]
        Uy = [np.zeros((M, M), complex) for _ in range(4)]
    else:
        Z = np.zeros((M, M), complex)
        L_blk = np.block([[Lap, -I], [Z, Lap]])
        rhs_blk = np.zeros((2 * M, 4 * M), complex)
        rhs_blk[M:, 0*M:1*M] = sigma * Wi * (ik * D)
        rhs_blk[M:, 1*M:2*M] = sigma * Wi * (D2 + kbar**2 * I)
        rhs_blk[M:, 2*M:3*M] = sigma * Wi * (-ik * D)
        L_blk[0, :] = 0.0; L_blk[0, 0:M] = I[0, :]; rhs_blk[0, :] = 0.0
        L_blk[M - 1, :] = 0.0; L_blk[M - 1, 0:M] = I[M - 1, :]; rhs_blk[M - 1, :] = 0.0
        L_blk[M, :] = 0.0; L_blk[M, 0:M] = D[0, :]; rhs_blk[M, :] = 0.0
        L_blk[2*M - 1, :] = 0.0; L_blk[2*M - 1, 0:M] = D[M - 1, :]; rhs_blk[2*M - 1, :] = 0.0
        Psi = linalg.solve(L_blk, rhs_blk)[0:M, :]
        Ux = [-D @ Psi[:, j*M:(j+1)*M] / (Wi**2) for j in range(4)]
        Uy = [ik * Psi[:, j*M:(j+1)*M] / (Wi**2) for j in range(4)]

    Fx = [ik * I, D, np.zeros((M, M), complex), -2.0 * ik * I]
    Fy = [np.zeros((M, M), complex), ik * I, D, -2.0 * D]
    Wx = [gamma_tf * f for f in Fx]; Wy = [gamma_tf * f for f in Fy]
    divW = [ik * Wx[j] + D @ Wy[j] for j in range(4)]
    divF = [ik * Fx[j] + D @ Fy[j] for j in range(4)]
    Vx = [Ux[j] + Wx[j] for j in range(4)]; Vy = [Uy[j] + Wy[j] for j in range(4)]

    A = np.zeros((4 * M, 4 * M), complex); B = np.zeros((4 * M, 4 * M), complex)
    def blk(r, c_i): return slice(r * M, (r + 1) * M), slice(c_i * M, (c_i + 1) * M)
    for r in range(3):
        A[blk(r, r)] = ik * lam * diag(Y) + (1.0 / Wi) * I - Lap
        B[blk(r, r)] = ik * I
    A[blk(0, 1)] -= 2.0 * lam * I; A[blk(0, 3)] -= (1.0 / Wi) * I
    A[blk(1, 2)] -= lam * I; A[blk(2, 3)] -= (1.0 / Wi) * I
    for j in range(4):
        dVx_x = ik * Vx[j]; dVx_y = D @ Vx[j]; dVy_x = ik * Vy[j]; dVy_y = D @ Vy[j]
        A[blk(0, j)] -= 2.0 * (Cxx * dVx_x + Cxy * dVx_y)
        A[blk(1, j)] -= (Cxx * dVy_x + Cxy * (dVy_y + dVx_x) + Cyy * dVx_y)
        A[blk(2, j)] -= 2.0 * (Cxy * dVy_x + Cyy * dVy_y)
        if model == "C1":
            A[blk(0, j)] += Cxx * divW[j]; A[blk(1, j)] += Cxy * divW[j]; A[blk(2, j)] += Cyy * divW[j]
        A[blk(3, j)] = divF[j]
    A[blk(3, 3)] += ik * lam * diag(Y); B[blk(3, 3)] = ik * I

    for rc in [0, 1, 2, 3]:
        A[rc * M, :] = 0.0; B[rc * M, :] = 0.0; A[rc * M, rc * M] = 1.0
    idx = N
    r = 3 * M + idx; A[r, :] = 0.0; B[r, :] = 0.0
    for j in range(4): A[r, j * M:(j + 1) * M] = Fy[j][idx, :]
    if bc == "BC1":
        for rc in [0, 1, 2]: A[rc * M + idx, rc * M:(rc + 1) * M] += Lap[idx, :]
    elif bc == "BC2":
        for rc in [0, 1, 2]: A[rc * M + idx, rc * M:(rc + 1) * M] += D2[idx, :]
    elif bc == "BC3":
        for rc in [0, 1, 2]:
            rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M:(rc + 1) * M] = D[idx, :]
    elif bc == "BC3_tau":
        for rc, sub_n in [(0, True), (1, False), (2, True)]:
            rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
            A[rr, rc * M:(rc + 1) * M] = D[idx, :]
            if sub_n: A[rr, 3 * M:4 * M] = -D[idx, :]
    elif bc == "BC3_conf":
        for rc, Cb in [(0, Cxx), (1, Cxy), (2, Cyy)]:
            rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
            A[rr, rc * M:(rc + 1) * M] = D[idx, :]; A[rr, 3 * M:4 * M] = -Cb * D[idx, :]
    elif bc == "BC_DW":
        rr = idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, 0:M] = D[idx, :]
        for rc in [1, 2]: rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
    elif bc == "Dir":
        for rc in [0, 1, 2]: rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
    elif bc == "Dir_conf":
        for rc, Cb in [(0, Cxx), (1, Cxy), (2, Cyy)]:
            rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
            A[rr, rc * M + idx] = 1.0; A[rr, 3 * M + idx] = -Cb
    return Y, A, B


# ---------------------------------------------------------------------------
# Solver 4: FENE-P 5x5 Stokes-eliminated two-fluid PCF
# ---------------------------------------------------------------------------
def build_fenep_twofluid(N, Wi, beta, eps, k, Lmax, gamma=1.0, model="B", bc="BC3", alpha_ev=0.0):
    y, D = cheb(N); M = N + 1; D2 = D @ D; I = np.eye(M); Lap = D2 - k**2 * I; ik = 1j * k
    a = Lmax**2 + 3.0
    f_b = 0.5 * (1.0 + np.sqrt(1.0 + 8.0 * Wi**2 / a))
    fp_b = f_b**2 / Lmax**2
    Cyy = 1.0 / f_b; Czz = 1.0 / f_b; Cxy = Wi / f_b**2; Cxx = 1.0 / f_b + 2.0 * Wi**2 / f_b**3
    trC = Cxx + Cyy + Czz

    def tmat(Cb, is_diag, idx_diag):
        T = [np.zeros((M, M), complex) for _ in range(5)]
        for j in (0, 2, 3): T[j] = (fp_b * Cb / Wi) * I
        if is_diag: T[idx_diag] += (f_b / Wi) * I
        else: T[1] += (f_b / Wi) * I
        T[4] = -((fp_b * Cb * trC + (1.0 if is_diag else 0.0)) / Wi) * I
        return T

    Txx = tmat(Cxx, True, 0); Txy = tmat(Cxy, False, -1); Tyy = tmat(Cyy, True, 2); Tzz = tmat(Czz, True, 3)
    Psi = stokes_psi_coupled(D, D2, k, beta, Wi, n_cols=5, T_list=(Txx, Txy, Tyy))
    Ux = [-D @ Psi[j] for j in range(5)]; Uy = [ik * Psi[j] for j in range(5)]
    Fx = [Wi * (ik * Txx[j] + D @ Txy[j]) for j in range(5)]
    Fy = [Wi * (ik * Txy[j] + D @ Tyy[j]) for j in range(5)]
    Fx[4] -= (1.0 + alpha_ev) * ik * I; Fy[4] -= (1.0 + alpha_ev) * D
    coeff = gamma * eps * (Wi if model == "A" else 1.0)
    Wx = [coeff * f for f in Fx]; Wy = [coeff * f for f in Fy]
    divW = [ik * Wx[j] + D @ Wy[j] for j in range(5)]
    divF = [ik * Fx[j] + D @ Fy[j] for j in range(5)]
    Vx = [Ux[j] + Wx[j] for j in range(5)]; Vy = [Uy[j] + Wy[j] for j in range(5)]

    A = np.zeros((5 * M, 5 * M), complex); B = np.zeros((5 * M, 5 * M), complex)
    def blk(r, c_i): return slice(r * M, (r + 1) * M), slice(c_i * M, (c_i + 1) * M)
    for r, Tc in [(0, Txx), (1, Txy), (2, Tyy), (3, Tzz)]:
        A[blk(r, r)] = ik * np.diag(y) - eps * Lap; B[blk(r, r)] = ik * I
        for j in range(5): A[blk(r, j)] += Tc[j]
    A[blk(0, 1)] -= 2.0 * I; A[blk(1, 2)] -= I
    for j in range(5):
        dVx_x = ik * Vx[j]; dVx_y = D @ Vx[j]; dVy_x = ik * Vy[j]; dVy_y = D @ Vy[j]
        A[blk(0, j)] -= 2.0 * (Cxx * dVx_x + Cxy * dVx_y)
        A[blk(1, j)] -= (Cxx * dVy_x + Cxy * (dVy_y + dVx_x) + Cyy * dVx_y)
        A[blk(2, j)] -= 2.0 * (Cxy * dVy_x + Cyy * dVy_y)
        if model == "C1":
            for r, Cb in [(0, Cxx), (1, Cxy), (2, Cyy), (3, Czz)]:
                A[blk(r, j)] += Cb * divW[j]
        A[blk(4, j)] = eps * divF[j]
    A[blk(4, 4)] += ik * np.diag(y); B[blk(4, 4)] = ik * I

    for idx in [0, N]:
        r = 4 * M + idx; A[r, :] = 0.0; B[r, :] = 0.0
        for j in range(5): A[r, j * M:(j + 1) * M] = Fy[j][idx, :]
        if bc == "BC3":
            for rc in [0, 1, 2, 3]:
                rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M:(rc + 1) * M] = D[idx, :]
        elif bc == "BC3_conf":
            for rc, Cb in [(0, Cxx), (1, Cxy), (2, Cyy), (3, Czz)]:
                rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0
                A[rr, rc * M:(rc + 1) * M] = D[idx, :]; A[rr, 4 * M:5 * M] = -Cb * D[idx, :]
        elif bc == "BC1":
            for rc in [0, 1, 2, 3]: A[rc * M + idx, rc * M:(rc + 1) * M] += eps * Lap[idx, :]
        elif bc == "BC_DW":
            rr = idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, 0:M] = D[idx, :]
            for rc in [1, 2, 3]: rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
    return y, A, B


# ---------------------------------------------------------------------------
# Solver 5: Equilibrium wall-depletion-layer PCF two-fluid solver
# ---------------------------------------------------------------------------
def build_depletion_twofluid(N, Wi, beta, eps, k, nw=0.1, delta_d=0.05, gamma=1.0, bc="BC3"):
    y, D = cheb(N); M = N + 1; D2 = D @ D; I = np.eye(M); Lap = D2 - k**2 * I; diag = np.diag; ik = 1j * k
    nb = 1.0 - (1.0 - nw) * (np.exp(-(1.0 - y) / delta_d) + np.exp(-(1.0 + y) / delta_d))
    nbp = D @ nb
    eta = beta + (1.0 - beta) * nb
    Lu = D @ (diag(eta) @ D); ru = np.zeros(M)
    Lu[0, :] = 0.0; Lu[0, 0] = 1.0; ru[0] = 1.0
    Lu[-1, :] = 0.0; Lu[-1, -1] = 1.0; ru[-1] = -1.0
    U = linalg.solve(Lu, ru); Up = D @ U
    Cxx = nb * (1.0 + 2.0 * Wi**2 * Up**2); Cxy = nb * Wi * Up; Cyy = nb.copy()
    Cxx_p = D @ Cxx; Cxy_p = D @ Cxy; Cyy_p = D @ Cyy
    Psi = stokes_psi_coupled(D, D2, k, beta, Wi, n_cols=4)
    Ux = [-D @ Psi[j] for j in range(4)]; Uy = [ik * Psi[j] for j in range(4)]
    Fx = [ik * I, D, np.zeros((M, M), complex), -2.0 * ik * I]
    Fy = [np.zeros((M, M), complex), ik * I, D, -2.0 * D + diag(nbp / nb)]
    Wx = [gamma * eps * diag(1.0 / nb) @ f for f in Fx]
    Wy = [gamma * eps * diag(1.0 / nb) @ f for f in Fy]
    divF = [ik * Fx[j] + D @ Fy[j] for j in range(4)]
    Vx = [Ux[j] + Wx[j] for j in range(4)]; Vy = [Uy[j] + Wy[j] for j in range(4)]
    A = np.zeros((4 * M, 4 * M), complex); B = np.zeros((4 * M, 4 * M), complex)
    def blk(r, c_i): return slice(r * M, (r + 1) * M), slice(c_i * M, (c_i + 1) * M)
    for r in range(3):
        A[blk(r, r)] = ik * diag(U) + (1.0 / Wi) * I - eps * Lap; B[blk(r, r)] = ik * I
    A[blk(0, 1)] -= 2.0 * diag(Up); A[blk(0, 3)] -= (1.0 / Wi) * I
    A[blk(1, 2)] -= diag(Up); A[blk(2, 3)] -= (1.0 / Wi) * I
    for j in range(4):
        dVx_x = ik * Vx[j]; dVx_y = D @ Vx[j]; dVy_x = ik * Vy[j]; dVy_y = D @ Vy[j]
        A[blk(0, j)] += diag(Cxx_p) @ Uy[j] - 2.0 * (diag(Cxx) @ dVx_x + diag(Cxy) @ dVx_y)
        A[blk(1, j)] += diag(Cxy_p) @ Uy[j] - (diag(Cxx) @ dVy_x + diag(Cxy) @ (dVy_y + dVx_x) + diag(Cyy) @ dVx_y)
        A[blk(2, j)] += diag(Cyy_p) @ Uy[j] - 2.0 * (diag(Cxy) @ dVy_x + diag(Cyy) @ dVy_y)
        A[blk(3, j)] = eps * divF[j]
    A[blk(3, 3)] += ik * diag(U); B[blk(3, 3)] = ik * I
    for idx in [0, N]:
        r = 3 * M + idx; A[r, :] = 0.0; B[r, :] = 0.0
        for j in range(4): A[r, j * M:(j + 1) * M] = Fy[j][idx, :]
        if bc == "BC3":
            for rc in [0, 1, 2]: rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M:(rc + 1) * M] = D[idx, :]
        elif bc == "BC1":
            for rc in [0, 1, 2]: A[rc * M + idx, rc * M:(rc + 1) * M] += eps * Lap[idx, :]
        elif bc == "BC_DW":
            rr = idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, 0:M] = D[idx, :]
            for rc in [1, 2]: rr = rc * M + idx; A[rr, :] = 0.0; B[rr, :] = 0.0; A[rr, rc * M + idx] = 1.0
    return y, A, B


# ---------------------------------------------------------------------------
# Eigenvalue utilities
# ---------------------------------------------------------------------------
def top_eig(A, B, max_abs=50.0, max_real=None, max_imag=None):
    ev = linalg.eigvals(A, B)
    mask = np.isfinite(ev) & (np.abs(ev) < max_abs)
    if max_real is not None:
        mask &= (ev.real < max_real)
    if max_imag is not None:
        mask &= (ev.imag < max_imag)
    ev = ev[mask]
    if len(ev) == 0:
        return complex(np.nan, np.nan)
    return complex(ev[np.argmax(ev.imag)])


def residual_check(A, B, c_est):
    rng = np.random.default_rng(42)
    v = rng.standard_normal(A.shape[0]) + 1j * rng.standard_normal(A.shape[0])
    v /= np.linalg.norm(v)
    lu, piv = linalg.lu_factor(A - c_est * B)
    for _ in range(3):
        v = linalg.lu_solve((lu, piv), B @ v)
        v /= np.linalg.norm(v)
    c_ref = np.vdot(v, A @ v) / np.vdot(v, B @ v)
    res = np.linalg.norm(A @ v - c_ref * (B @ v)) / (
        np.linalg.norm(A, ord=np.inf) + abs(c_ref) * np.linalg.norm(B, ord=np.inf)
    )
    return complex(c_ref), float(res)


def bisect_root(fn, lo, hi, tol=1e-4, maxit=30):
    flo = fn(lo); fhi = fn(hi)
    if flo * fhi > 0:
        return None
    for _ in range(maxit):
        mid = 0.5 * (lo + hi)
        fmid = fn(mid)
        if abs(hi - lo) < tol or abs(fmid) < 1e-12:
            return float(mid)
        if flo * fmid <= 0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return float(0.5 * (lo + hi))


def c_pair(z):
    return [float(abs(z.real)), float(z.imag)]


def c_signed(z):
    return [float(z.real), float(z.imag)]


# ---------------------------------------------------------------------------
# SymPy exact symbol theorem verification
# ---------------------------------------------------------------------------
def verify_bulk_symbols():
    kx, ky, Wi, g, q, a, lam = sp.symbols("kx ky Wi g q a lam", real=True, positive=True)
    I = sp.I
    k2 = kx**2 + ky**2
    Cxx = 1 + 2 * Wi**2; Cxy = Wi; Cyy = 1
    Q = Cxx * kx**2 + 2 * Cxy * kx * ky + Cyy * ky**2
    Fx = [I * kx, I * ky, sp.Integer(0), -(2 + a) * I * kx]
    Fy = [sp.Integer(0), I * kx, I * ky, -(2 + a) * I * ky]
    Wx = [g * f for f in Fx]; Wy = [g * f for f in Fy]
    divW = [I * kx * Wx[j] + I * ky * Wy[j] for j in range(4)]
    divF = [I * kx * Fx[j] + I * ky * Fy[j] for j in range(4)]

    def build_M(conv, diff_conf_only, alpha_zero):
        M = sp.zeros(4, 4)
        for j in range(3): M[j, j] = k2
        for j in range(4):
            fx = Fx[j].subs(a, 0) if alpha_zero else Fx[j]
            fy = Fy[j].subs(a, 0) if alpha_zero else Fy[j]
            wx = Wx[j].subs(a, 0) if alpha_zero else Wx[j]
            wy = Wy[j].subs(a, 0) if alpha_zero else Wy[j]
            dw = divW[j].subs(a, 0) if alpha_zero else divW[j]
            df = divF[j].subs(a, 0) if alpha_zero else divF[j]
            M[0, j] -= 2 * (Cxx * I * kx * wx + Cxy * I * ky * wx)
            M[1, j] -= (Cxx * I * kx * wy + Cxy * (I * ky * wy + I * kx * wx) + Cyy * I * ky * wx)
            M[2, j] -= 2 * (Cxy * I * kx * wy + Cyy * I * ky * wy)
            if conv:
                M[0, j] += Cxx * dw; M[1, j] += Cxy * dw; M[2, j] += Cyy * dw
            M[3, j] = df
        if diff_conf_only:
            M[0, 3] -= k2 * Cxx; M[1, 3] -= k2 * Cxy; M[2, 3] -= k2 * Cyy
        return M

    MB = build_M(False, False, True)
    pB_exp = (lam - k2) * (lam - (q + k2)) * (lam**2 - (2 * q + 3 * k2) * lam + 2 * k2**2)
    diff_B = sp.expand(MB.charpoly(lam).as_expr().subs(g, q / Q) - pB_exp)

    MC1 = build_M(True, False, True)
    pC1_exp = (lam - k2) * (lam - (q + k2)) * (lam**2 - (q + 3 * k2) * lam + 2 * k2**2)
    diff_C1 = sp.expand(MC1.charpoly(lam).as_expr().subs(g, q / Q) - pC1_exp)

    MC1a = build_M(True, False, False)
    pC1a_exp = (lam - k2) * (lam - (q + k2)) * (lam**2 - (q + (3 + a) * k2) * lam + (2 + a) * k2**2)
    diff_C1a = sp.expand(MC1a.charpoly(lam).as_expr().subs(g, q / Q) - pC1a_exp)

    # Model C2: div(w_sigma C) + eps Lap C == div(w C) + eps Lap(C - C_b n) at g = 1
    Fxs = [I * kx, I * ky, 0, -I * kx]; Fys = [0, I * kx, I * ky, -I * ky]
    divWs = [g * (I * kx * Fxs[j] + I * ky * Fys[j]) for j in range(4)]
    MC2 = sp.zeros(4, 4)
    for j in range(3): MC2[j, j] = k2
    for j in range(4):
        wx = Wx[j].subs(a, 0); wy = Wy[j].subs(a, 0); df = divF[j].subs(a, 0)
        MC2[0, j] -= 2 * (Cxx * I * kx * wx + Cxy * I * ky * wx) - Cxx * divWs[j]
        MC2[1, j] -= (Cxx * I * kx * wy + Cxy * (I * ky * wy + I * kx * wx) + Cyy * I * ky * wx) - Cxy * divWs[j]
        MC2[2, j] -= 2 * (Cxy * I * kx * wy + Cyy * I * ky * wy) - Cyy * divWs[j]
        MC2[3, j] = df
    pC2_exp = (lam - k2) * (lam - (q + k2)) * (lam**2 - (q + 3 * k2) * lam + (2 * k2 - q) * k2)
    diff_C2 = sp.expand(MC2.charpoly(lam).as_expr().subs(g, q / Q) - pC2_exp)
    det_C2 = str(sp.factor(MC2.det().subs(g, q / Q)))

    return {
        "model_B_charpoly_diff": str(diff_B),
        "model_C1_charpoly_diff": str(diff_C1),
        "model_C1_alpha_ev_charpoly_diff": str(diff_C1a),
        "model_C2_charpoly_diff": str(diff_C2),
        "model_C2_det": det_C2,
        "model_B_det": str(sp.factor(MB.det().subs(g, q / Q))),
        "model_C1_det": str(sp.factor(MC1.det().subs(g, q / Q))),
    }


def main():
    t0 = time.time()
    results = {}

    # 1. Exact SymPy bulk diffusion symbol proofs
    print("[1/8] Verifying exact SymPy 4x4 bulk diffusion symbols...")
    results["sympy_bulk_symbols"] = verify_bulk_symbols()
    print("  ", results["sympy_bulk_symbols"])

    # 2. Benchmarks & 3-solver cross-check + N-convergence table
    print("[2/8] Running benchmarks, 3-solver cross-check, and convergence tables...")
    bpk_bench = []
    for N in [60, 80, 120, 160]:
        _, A, B = build_oldroydB_twofluid(N, 100.0, 0.95, 1e-3, 3.0, model="SF", bc="BC1")
        e = top_eig(A, B)
        c_ref, res = residual_check(A, B, e)
        bpk_bench.append({"N": N, "c": c_pair(c_ref), "res": res})

    # Dong & Wan (2025) Table 1 PCF benchmark (BC1, eps=1e-3 -> k = kbar / sqrt(eps))
    dw_bench = []
    for beta, Wi_c, kb_c in [(0.90, 47.8, 0.123), (0.95, 95.6, 0.116)]:
        k = kb_c / 1e-3**0.5
        def dw_ci(Wi):
            _, Ad, Bd = build_oldroydB_twofluid(80, Wi, beta, 1e-3, k, model="SF", bc="BC1")
            return top_eig(Ad, Bd).imag
        wi_num = bisect_root(dw_ci, Wi_c - 6.0, Wi_c + 6.0, tol=1e-2)
        dw_bench.append({"beta": beta, "kbar_c": kb_c, "Wi_c_DW2025": Wi_c, "Wi_c_eps1e3": wi_num})
        print(f"  [DW25] beta={beta} kbar={kb_c}: Wi_c(eps=1e-3)={wi_num:.3f} vs DW25(eps->0)={Wi_c}")

    # Also primitive 7x7 check on B BC3, B BC1 (beta=1.0 & 0.9), B BC3_conf melt, B Dir
    conv_cases = [
        ("B_BC3_dilute",     100.0, 0.90,  1e-3, 1.0,            1.0, "B",  "BC3"),
        ("B_BC_DW_dilute",   100.0, 0.90,  1e-3, 1.0,            1.0, "B",  "BC_DW"),
        ("B_BC1_b09",        100.0, 0.90,  1e-3, 0.03/1e-3**0.5, 1.0, "B",  "BC1"),
        ("B_BC1_b10",        100.0, 1.00,  1e-3, 0.03/1e-3**0.5, 1.0, "B",  "BC1"),
        ("B_Dir_b09",        100.0, 0.90,  1e-3, 1.0,            1.0, "B",  "Dir"),
        ("B_DirConf_b09",    100.0, 0.90,  1e-3, 1.0,            1.0, "B",  "Dir_conf"),
        ("B_BC3conf_melt",     8.0, 0.001, 1e-3, 0.05/1e-3**0.5, 1.0, "B",  "BC3_conf"),
        ("C1_BC3conf_melt",    8.0, 0.001, 1e-3, 0.05/1e-3**0.5, 1.0, "C1", "BC3_conf"),
        ("B_BC3_Wi1000_k8", 1000.0, 0.90,  1e-3, 8.0,            1.0, "B",  "BC3"),
        ("C1_BC3_Wi1000_k8",1000.0, 0.90,  1e-3, 8.0,            1.0, "C1", "BC3"),
    ]
    conv_table = {}
    for name, Wi, beta, eps, k, g, mod, bc in conv_cases:
        Ns = [60, 100, 150, 200, 240] if "Wi1000" in name else [60, 80, 120, 160, 200]
        rows = []
        for N in Ns:
            _, A, B = build_oldroydB_twofluid(N, Wi, beta, eps, k, gamma=g, model=mod, bc=bc)
            e = top_eig(A, B)
            c_ref, res = residual_check(A, B, e)
            rows.append({"N": N, "c": c_pair(c_ref), "omega_i": float(k * c_ref.imag), "res": res})
        conv_table[name] = rows
        print(f"  {name:18s}: N={rows[0]['N']} ci={rows[0]['c'][1]:+.6e} -> N={rows[-1]['N']} ci={rows[-1]['c'][1]:+.8e} (res={rows[-1]['res']:.1e})")

    # Independent 7x7 primitive cross-check (N=80)
    prim_check = {}
    for name, Wi, beta, eps, k, g, mod, bc in [
        ("B_BC3_dilute",   100.0, 0.90,  1e-3, 1.0,            1.0, "B",  "BC3"),
        ("B_BC_DW_dilute", 100.0, 0.90,  1e-3, 1.0,            1.0, "B",  "BC_DW"),
        ("B_BC1_b09",      100.0, 0.90,  1e-3, 0.03/1e-3**0.5, 1.0, "B",  "BC1"),
        ("B_Dir_b09",      100.0, 0.90,  1e-3, 1.0,            1.0, "B",  "Dir"),
        ("B_BC3conf_melt",   8.0, 0.001, 1e-3, 0.05/1e-3**0.5, 1.0, "B",  "BC3_conf"),
    ]:
        _, A7, B7 = build_primitive_twofluid(80, Wi, beta, eps, k, gamma=g, model=mod, bc=bc)
        e7 = top_eig(A7, B7)
        c7, res7 = residual_check(A7, B7, e7)
        prim_check[name] = {"N": 80, "c": c_pair(c7), "omega_i": float(k * c7.imag), "res": res7}
        print(f"  [7x7] {name:16s}: c={c7.real:+.10f} {c7.imag:+.10e}i (res={res7:.1e})")

    # Independent 4th-order FD cross-check (stretched grid, M=161, 241)
    fd4_check = {}
    for name, Wi, beta, eps, k, g, mod, bc, s in [
        ("B_BC3_dilute",   100.0, 0.90,  1e-3, 1.0,            1.0, "B", "BC3",      2.0),
        ("B_BC1_b10",      100.0, 1.00,  1e-3, 0.03/1e-3**0.5, 1.0, "B", "BC1",      2.0),
        ("B_BC3conf_melt",   8.0, 0.001, 1e-3, 0.05/1e-3**0.5, 1.0, "B", "BC3_conf", 2.0),
    ]:
        rows = []
        for M in [161, 241]:
            gr = fd4_matrices(M, stretch=s)
            _, Af, Bf = build_oldroydB_twofluid(M - 1, Wi, beta, eps, k, gamma=g, model=mod, bc=bc, grid=gr)
            ef = top_eig(Af, Bf)
            rows.append({"M": M, "stretch": s, "c": c_pair(ef), "omega_i": float(k * ef.imag)})
        fd4_check[name] = rows
        print(f"  [FD4] {name:16s}: M=161 ci={rows[0]['c'][1]:+.8e}, M=241 ci={rows[1]['c'][1]:+.8e}")

    # Single-fluid eps=0 linear stability check (Wi=100, beta=0.95, k=3.0)
    eps0_check = []
    for N in [80, 120]:
        _, A0, B0 = build_oldroydB_twofluid(N, 100.0, 0.95, 0.0, 3.0, model="SF", bc="BC3")
        e0 = top_eig(A0, B0)
        eps0_check.append({"N": N, "c": c_pair(e0)})
    print(f"  [eps=0 SF] Wi=100 b=0.95 k=3: N=80 ci={eps0_check[0]['c'][1]:+.3e}, N=120 ci={eps0_check[1]['c'][1]:+.3e}")

    results["benchmarks"] = {
        "bpk2023_fig1_target": [1.0052607137, 4.513293285e-5],
        "bpk2023_fig1_cheb": bpk_bench,
        "dw2025_table1_check": dw_bench,
        "eps0_sf_check": eps0_check,
        "convergence_4x4": conv_table,
        "primitive_7x7_check": prim_check,
        "fd4_check": fd4_check,
    }

    # 3. Complete BC classification at Wi=100, beta=0.9 (and 1.0), eps=1e-3, k=1.0
    print("[3/8] Building complete 9-BC classification table...")
    bcs = ["BC3", "BC3_tau", "BC_DW", "BC3_conf", "BC1", "BC2", "BC1_now", "Dir", "Dir_conf"]
    bc_table = {}
    for bc in bcs:
        row = {}
        for key, mod, beta, g in [
            ("SF",       "SF", 0.9, 0.0),
            ("ModelA",   "A",  0.9, 1.0),
            ("ModelB",   "B",  0.9, 1.0),
            ("ModelC1",  "C1", 0.9, 1.0),
            ("ModelC2",  "C2", 0.9, 1.0),
            ("ModelB_b1","B",  1.0, 1.0),
            ("ModelC1_b1","C1",1.0, 1.0),
        ]:
            if mod == "SF" and bc in ("BC3_tau", "BC3_conf", "BC1_now", "Dir_conf"):
                continue
            _, A, B = build_oldroydB_twofluid(100, 100.0, beta, 1e-3, 1.0, gamma=g, model=mod, bc=bc)
            e = top_eig(A, B)
            row[key] = c_pair(e)
        bc_table[bc] = row
        print(f"  {bc:8s}: B={row['ModelB'][1]:+.3e} | C1={row['ModelC1'][1]:+.3e} | B(b=1)={row['ModelB_b1'][1]:+.3e} | A={row['ModelA'][1]:+.3e} | C2={row['ModelC2'][1]:+.3e}")
    results["bc_classification_Wi100_k1_eps1e3"] = bc_table

    # 4. Surgical ablation & exact gamma_c bisection (Model B vs Model A = gamma_tf/Wi)
    print("[4/8] Running surgical ablation and gamma_c bisection...")
    ablation = {}
    for label, Wi, beta, eps, k, bc in [
        ("BPK_Fig1_BC1", 100.0, 0.95, 1e-3, 3.0, "BC1"),
        ("Dilute_BC3",   100.0, 0.90, 1e-3, 0.8, "BC3"),
        ("Melt_BC3conf",   8.0, 0.001,1e-3, 0.05/1e-3**0.5, "BC3_conf"),
    ]:
        cases = [
            ("SF_decoupled",      "SF", True,  True,  False, 0.0),
            ("Fickian_n_only",    "B",  False, True,  False, 0.0),
            ("Stress_in_n_g0",    "B",  True,  True,  False, 0.0),
            ("B_g1e-4",           "B",  True,  True,  True,  1e-4),
            ("B_g1e-2",           "B",  True,  True,  True,  1e-2),
            ("B_g1",              "B",  True,  True,  True,  1.0),
            ("B_no_stress_n_g1",  "B",  False, True,  True,  1.0),
            ("B_no_conc_n_g1",    "B",  True,  False, True,  1.0),
            ("C1_g1",             "C1", True,  True,  True,  1.0),
        ]
        rows = {}
        for cname, mod, sn, cn, gw, g in cases:
            if mod == "SF" and bc == "BC3_conf":
                continue
            _, A, B = build_oldroydB_twofluid(100, Wi, beta, eps, k, gamma=g, model=mod, bc=bc,
                                              stress_in_n=sn, conc_in_n=cn, grad_up_in_C=gw)
            e = top_eig(A, B)
            rows[cname] = c_pair(e)
        ablation[label] = rows

    # Bisect gamma_tf,c for BC3 (beta=0.95, Wi=200, k=0.6) and B BC3_conf melt (beta=0.001, Wi=8, kb=0.05)
    def ci_fn_bc3(logg):
        _, A, B = build_oldroydB_twofluid(80, 200.0, 0.95, 1e-3, 0.6, gamma=10**logg, model="B", bc="BC3")
        return top_eig(A, B).imag

    def ci_fn_bc3_2(logg):
        _, A, B = build_oldroydB_twofluid(80, 300.0, 0.95, 1e-3, 0.45, gamma=10**logg, model="B", bc="BC3")
        return top_eig(A, B).imag

    def ci_fn_melt(g):
        _, A, B = build_oldroydB_twofluid(80, 8.0, 0.001, 1e-3, 0.05/1e-3**0.5, gamma=g, model="B", bc="BC3_conf")
        return top_eig(A, B).imag

    lg_bc3_200 = bisect_root(ci_fn_bc3, -5.0, -3.0, tol=1e-3)
    lg_bc3_300 = bisect_root(ci_fn_bc3_2, -5.0, -2.0, tol=1e-3)
    g_melt = bisect_root(ci_fn_melt, 0.5, 2.0, tol=1e-3)
    gamma_crit = {
        "BC3_b095_Wi200_k06": {"gamma_tf_c": 10**lg_bc3_200 if lg_bc3_200 else None,
                               "gamma_BPK_c": (10**lg_bc3_200 / 200.0) if lg_bc3_200 else None},
        "BC3_b095_Wi300_k045": {"gamma_tf_c": 10**lg_bc3_300 if lg_bc3_300 else None,
                                "gamma_BPK_c": (10**lg_bc3_300 / 300.0) if lg_bc3_300 else None},
        "BC3conf_melt_b0001_Wi8_kb005": {"gamma_tf_c": g_melt,
                                         "gamma_BPK_c": (g_melt / 8.0) if g_melt else None},
    }
    print("  gamma_crit:", gamma_crit)
    results["ablation"] = ablation
    results["gamma_crit"] = gamma_crit

    # 5. Exact eps -> 0 Regime I global sweep at gamma_tf = 1.0 (BC3, BC3_tau, BC_DW, BC3_conf)
    print("[5/8] Running Regime I (eps->0) global sweep at gamma_tf=1.0...")
    betas = [0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.9998]
    Wis = [4.0, 8.0, 20.0, 50.0, 100.0, 300.0, 1000.0, 1400.0]
    kbs = [0.01, 0.05, 0.15, 0.5]
    reg1_sweep = {}
    for mod in ["B", "C1"]:
        for bc in ["BC3", "BC3_tau", "BC_DW", "BC3_conf"]:
            hits = []
            max_om = -1e9
            best_pt = None
            for beta in betas:
                for Wi in Wis:
                    for kb in kbs:
                        Lm = max(10.0, min(50.0, 2.5 / kb))
                        _, A, B = build_regime1(60, Wi, beta, kb, gamma_tf=1.0, model=mod, bc=bc, Lmax=Lm)
                        e = top_eig(A, B, max_abs=1e4, max_real=0.7 * Lm, max_imag=50.0)
                        om = kb * e.imag
                        if np.isfinite(om) and om > max_om:
                            max_om = float(om)
                            best_pt = {"beta": beta, "Wi": Wi, "kb": kb, "c1": c_signed(e), "omega_i": float(om)}
                        if np.isfinite(om) and om > 1e-6:
                            # Cross-check with N=100, 1.3*Lm
                            _, Av, Bv = build_regime1(100, Wi, beta, kb, gamma_tf=1.0, model=mod, bc=bc, Lmax=1.3 * Lm)
                            ev = top_eig(Av, Bv, max_abs=1e4, max_real=0.7 * 1.3 * Lm, max_imag=50.0)
                            if np.isfinite(ev.imag) and kb * ev.imag > 1e-6:
                                hits.append({"beta": beta, "Wi": Wi, "kb": kb,
                                             "omega_i_N60": float(om), "omega_i_N100": float(kb * ev.imag)})
            key = f"{mod}_{bc}"
            reg1_sweep[key] = {"n_points": len(betas) * len(Wis) * len(kbs), "max_omega_i": max_om,
                               "best_point": best_pt, "verified_hits": hits}
            print(f"  {key:12s}: max_om={max_om:+.4e}, hits={len(hits)}")
    results["regime1_global_sweep_g1"] = reg1_sweep

    # Also check Regime II wavenumbers kbar = kt * Wi^{-3/2} for dilute beta=0.9, 0.99, 0.9998 at gamma_tf=1.0
    reg2_wavenum = {}
    for mod in ["B", "C1"]:
        for bc in ["BC3", "BC_DW"]:
            mx = -1e9; bp = None
            for beta, kt_list in [(0.9, [5.0, 20.0, 60.0]), (0.99, [20.0, 100.0, 400.0]), (0.9998, [200.0, 1000.0, 5000.0])]:
                for Wi in [100.0, 500.0, 1400.0]:
                    for kt in kt_list:
                        kb = kt * Wi**(-1.5)
                        Lm = max(0.5, min(60.0, 2.5 / kb))
                        _, A, B = build_regime1(70, Wi, beta, kb, gamma_tf=1.0, model=mod, bc=bc, Lmax=Lm)
                        e = top_eig(A, B, max_abs=1e4, max_real=0.7 * Lm, max_imag=50.0)
                        om = kb * e.imag
                        if np.isfinite(om) and om > mx:
                            mx = float(om); bp = {"beta": beta, "Wi": Wi, "kt": kt, "kb": float(kb), "omega_i": float(om)}
            reg2_wavenum[f"{mod}_{bc}"] = {"max_omega_i": mx, "best_point": bp}
            print(f"  [RegII-kb] {mod}_{bc:5s}: max_om={mx:+.4e} at {bp}")
    results["regime2_wavenum_check_g1"] = reg2_wavenum

    # 6. Deep characterization of Class 2 (B BC3_conf melt) and Class 3 (beta=1.0 BC1/Dir/Dir_conf)
    print("[6/8] Characterizing B BC3_conf melt remnant & beta=1.0 BC1/Dir/Dir_conf instabilities...")
    melt_eps = []
    for eps in [1e-2, 1e-3, 1e-4]:
        k = 0.05 / eps**0.5
        _, A, B = build_oldroydB_twofluid(120, 8.0, 0.001, eps, k, gamma=1.0, model="B", bc="BC3_conf")
        e = top_eig(A, B)
        c_ref, res = residual_check(A, B, e)
        melt_eps.append({"eps": eps, "k": float(k), "c": c_pair(c_ref), "omega_i": float(k * c_ref.imag), "res": res})
    _, A_r, B_r = build_regime1(100, 8.0, 0.001, 0.05, gamma_tf=1.0, model="B", bc="BC3_conf", Lmax=60.0)
    e_r = top_eig(A_r, B_r, max_abs=1e4, max_real=42.0, max_imag=50.0)
    melt_eps.append({"eps": 0.0, "kbar": 0.05, "c1": c_signed(e_r), "omega_i": float(0.05 * e_r.imag)})

    melt_beta = []
    for beta in [0.0005, 0.001, 0.002, 0.004, 0.005, 0.006, 0.01, 0.05, 0.1, 0.5, 0.9, 1.0]:
        _, A, B = build_oldroydB_twofluid(90, 8.0, beta, 1e-3, 0.05 / 1e-3**0.5, gamma=1.0, model="B", bc="BC3_conf")
        e = top_eig(A, B)
        melt_beta.append({"beta": beta, "omega_i": float((0.05 / 1e-3**0.5) * e.imag)})

    melt_Wi = []
    for Wi in [4.0, 5.0, 6.0, 6.5, 7.0, 8.0, 9.0, 10.0, 12.0, 15.0, 20.0]:
        _, A, B = build_oldroydB_twofluid(90, Wi, 0.001, 1e-3, 0.05 / 1e-3**0.5, gamma=1.0, model="B", bc="BC3_conf")
        e = top_eig(A, B)
        melt_Wi.append({"Wi": Wi, "omega_i": float((0.05 / 1e-3**0.5) * e.imag)})

    melt_gamma = []
    for g in [0.0, 1e-3, 1e-2, 0.1, 0.3, 0.6, 1.0, 1.5, 3.0, 8.0]:
        _, A, B = build_oldroydB_twofluid(90, 8.0, 0.001, 1e-3, 0.05 / 1e-3**0.5, gamma=g, model="B", bc="BC3_conf")
        e = top_eig(A, B)
        melt_gamma.append({"gamma_tf": g, "omega_i": float((0.05 / 1e-3**0.5) * e.imag)})

    melt_aev = []
    for aev in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0]:
        _, A, B = build_oldroydB_twofluid(90, 8.0, 0.001, 1e-3, 0.05 / 1e-3**0.5, gamma=1.0, model="B", bc="BC3_conf", alpha_ev=aev)
        e = top_eig(A, B)
        melt_aev.append({"alpha_ev": aev, "omega_i": float((0.05 / 1e-3**0.5) * e.imag)})

    melt_fenep = []
    for Lm in [40.0, 60.0, 100.0, 200.0, 600.0]:
        _, A, B = build_fenep_twofluid(80, 8.0, 0.001, 1e-3, 0.05 / 1e-3**0.5, Lm, gamma=1.0, model="B", bc="BC3_conf")
        e = top_eig(A, B)
        melt_fenep.append({"Lmax": Lm, "omega_i": float((0.05 / 1e-3**0.5) * e.imag)})

    melt_hit2_Wi20 = []
    for eps in [1e-3, 1e-4]:
        k = 0.01 / eps**0.5
        for N in [80, 120]:
            _, A, B = build_oldroydB_twofluid(N, 20.0, 0.001, eps, k, gamma=1.0, model="B", bc="BC3_conf")
            e = top_eig(A, B)
            melt_hit2_Wi20.append({"eps": eps, "k": float(k), "N": N, "c": c_pair(e), "omega_i": float(k * e.imag)})

    # Beta = 1.0 BC1 & C1 BC1 vs Wi and kb, plus Dir vs kb^2
    bc1_b1_Wi = {"B": [], "C1": []}
    for mod in ["B", "C1"]:
        for Wi in [2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 7.0, 10.0, 20.0, 50.0, 100.0, 300.0, 1000.0]:
            _, A, B = build_regime1(90, Wi, 1.0, 0.1, gamma_tf=1.0, model=mod, bc="BC1", Lmax=25.0)
            e = top_eig(A, B, max_abs=1e4, max_real=17.5, max_imag=50.0)
            bc1_b1_Wi[mod].append({"Wi": Wi, "c1": c_signed(e), "omega_i": float(0.1 * e.imag)})

    def bc1_wic_fn(mod):
        def f(Wi):
            _, A, B = build_regime1(90, Wi, 1.0, 0.1, gamma_tf=1.0, model=mod, bc="BC1", Lmax=25.0)
            return top_eig(A, B, max_abs=1e4, max_real=17.5, max_imag=50.0).imag
        return f

    wic_B_bc1 = bisect_root(bc1_wic_fn("B"), 2.0, 4.0, tol=1e-3)
    wic_C1_bc1 = bisect_root(bc1_wic_fn("C1"), 2.0, 4.0, tol=1e-3)

    bc1_b1_kb = []
    for kb in [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]:
        Lm = min(80.0, 4.0 / kb) if kb >= 0.1 else 80.0
        _, A, B = build_regime1(100, 100.0, 1.0, kb, gamma_tf=1.0, model="B", bc="BC1", Lmax=Lm)
        e = top_eig(A, B, max_abs=1e4, max_real=0.7 * Lm, max_imag=50.0)
        bc1_b1_kb.append({"kbar": kb, "Lmax": float(Lm), "c1": c_signed(e), "omega_i": float(kb * e.imag)})

    bc1_eps_collapse = []
    for eps in [1e-2, 1e-3, 1e-4]:
        k = 0.03 / eps**0.5
        _, A, B = build_oldroydB_twofluid(140, 100.0, 0.90, eps, k, gamma=1.0, model="B", bc="BC1")
        e = top_eig(A, B)
        bc1_eps_collapse.append({"eps": eps, "k": float(k), "c": c_pair(e), "omega_i": float(k * e.imag)})

    dir_b1_kb = []
    for kb in [0.01, 0.03, 0.1, 0.3, 1.0]:
        Lm = min(50.0, 2.5 / kb)
        _, A, B = build_regime1(90, 100.0, 1.0, kb, gamma_tf=1.0, model="B", bc="Dir", Lmax=Lm)
        e = top_eig(A, B, max_abs=1e4, max_real=0.7 * Lm, max_imag=50.0)
        dir_b1_kb.append({"kbar": kb, "omega_i": float(kb * e.imag), "omega_i_over_kb2": float(e.imag / kb)})

    results["melt_BC3conf"] = {
        "eps_invariance": melt_eps, "beta_sweep": melt_beta, "Wi_sweep": melt_Wi,
        "gamma_sweep": melt_gamma, "alpha_ev_sweep": melt_aev, "fenep_sweep": melt_fenep,
        "second_hit_Wi20_kb001": melt_hit2_Wi20,
    }
    results["bc1_dir_beta1"] = {
        "Wi_c_kb01_B": wic_B_bc1, "Wi_c_kb01_C1": wic_C1_bc1,
        "Wi_sweep_kb01": bc1_b1_Wi, "kbar_sweep_Wi100_B": bc1_b1_kb,
        "eps_collapse_b09_kb003": bc1_eps_collapse, "dir_kbar_sweep_Wi100_B": dir_b1_kb,
    }
    print(f"  Wi_c(BC1, beta=1, kbar=0.1): B={wic_B_bc1:.4f}, C1={wic_C1_bc1:.4f}")

    # 7. Exact-base PPF, FENE-P dilute, alpha_ev, Dn_ratio, Navier slip, and wall depletion layer
    print("[7/8] Running PPF (exact eps>0 base), FENE-P, alpha_ev, Dn_ratio, Navier slip, and depletion tests...")
    ppf_exact = []
    for Wi, eps, k in [(50.0, 1e-3, 1.0), (50.0, 1e-3, 2.0), (100.0, 1e-3, 1.0), (200.0, 1e-4, 2.0), (1000.0, 1e-4, 1.0)]:
        row = {"Wi": Wi, "eps": eps, "k": k}
        for key, mod, bc, exact_b in [
            ("SF_BC3",       "SF", "BC3", True),
            ("SF_BC1",       "SF", "BC1", True),
            ("B_BC3_exact",  "B",  "BC3", True),
            ("C1_BC3_exact", "C1", "BC3", True),
            ("B_BC1_exact",  "B",  "BC1", True),
            ("B_BC3_eps0b",  "B",  "BC3", False),
        ]:
            _, A, B = build_oldroydB_twofluid(100, Wi, 0.90, eps, k, gamma=1.0, model=mod, bc=bc,
                                              flow="PPF", exact_ppf_base=exact_b)
            e = top_eig(A, B)
            row[key] = c_signed(e)
        ppf_exact.append(row)
        print(f"  PPF Wi={Wi:6.0f} eps={eps:.0e} k={k}: B_BC3_exact={row['B_BC3_exact'][1]:+.3e}, C1_BC3_exact={row['C1_BC3_exact'][1]:+.3e}, B_BC1={row['B_BC1_exact'][1]:+.3e}, B_BC3_eps0b={row['B_BC3_eps0b'][1]:+.3e}")

    fenep_dilute = []
    for Lm in [60.0, 100.0, 200.0, 600.0]:
        row = {"Lmax": Lm}
        for bc in ["BC3", "BC_DW", "BC1"]:
            _, A, B = build_fenep_twofluid(90, 100.0, 0.90, 1e-3, 1.5, Lm, gamma=1.0, model="B", bc=bc)
            row[bc] = c_pair(top_eig(A, B))
        fenep_dilute.append(row)

    alpha_ev_tbl = {}
    for label, Wi, beta, k, bc in [
        ("B_BC3_dilute",  100.0, 0.90, 0.8,  "BC3"),
        ("B_BC1_dilute",  100.0, 0.90, 0.948683298, "BC1"),
        ("B_Dir_dilute",  100.0, 0.90, 1.0,  "Dir"),
    ]:
        rows = []
        for aev in [0.0, 1.0, 10.0, 100.0, 1000.0]:
            _, A, B = build_oldroydB_twofluid(100, Wi, beta, 1e-3, k, gamma=1.0, model="B", bc=bc, alpha_ev=aev)
            rows.append({"alpha_ev": aev, "c": c_pair(top_eig(A, B))})
        alpha_ev_tbl[label] = rows

    dn_ratio_tbl = {}
    for bc, k in [("BC3", 0.8), ("BC_DW", 0.8), ("BC3_conf", 0.8), ("BC1", 1.5)]:
        rows = []
        for dr in [0.001, 0.01, 0.1, 1.0, 10.0]:
            _, A, B = build_oldroydB_twofluid(100, 100.0, 0.90, 1e-3, k, gamma=1.0, model="B", bc=bc, Dn_ratio=dr)
            rows.append({"Dn_ratio": dr, "c": c_pair(top_eig(A, B))})
        dn_ratio_tbl[bc] = rows

    slip_tbl = []
    for sl in [0.0, 0.001, 0.01, 0.05]:
        row = {"slip_len": sl}
        for key, mod, bc, g in [
            ("SF_BC3", "SF", "BC3", 0.0), ("SF_BC1", "SF", "BC1", 0.0),
            ("B_BC3",  "B",  "BC3", 1.0), ("B_BC_DW","B",  "BC_DW",1.0),
            ("C1_BC3", "C1", "BC3", 1.0), ("B_BC1",  "B",  "BC1", 1.0),
        ]:
            _, A, B = build_oldroydB_twofluid(90, 100.0, 0.90, 1e-3, 1.0, gamma=g, model=mod, bc=bc, slip_len=sl)
            row[key] = c_pair(top_eig(A, B))
        slip_tbl.append(row)

    depl_tbl = []
    for nw, dd in [(1.0, 0.05), (0.5, 0.05), (0.1, 0.05), (0.1, 0.10), (0.05, 0.05)]:
        row = {"n_wall": nw, "delta_d": dd}
        for bc, g, k in [("BC3", 0.0, 0.8), ("BC3", 1.0, 1.0), ("BC_DW", 1.0, 1.0), ("BC1", 1.0, 1.0)]:
            _, A, B = build_depletion_twofluid(100, 100.0, 0.90, 1e-3, k, nw=nw, delta_d=dd, gamma=g, bc=bc)
            row[f"{bc}_g{int(g)}"] = c_pair(top_eig(A, B))
        depl_tbl.append(row)

    results["extended_physics"] = {
        "ppf_exact_base": ppf_exact,
        "fenep_dilute": fenep_dilute,
        "alpha_ev": alpha_ev_tbl,
        "dn_ratio": dn_ratio_tbl,
        "navier_slip": slip_tbl,
        "wall_depletion": depl_tbl,
    }

    # 8. Save JSON summary
    elapsed = time.time() - t0
    results["elapsed_seconds"] = round(elapsed, 2)
    out_path = OUT_DIR / "results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"[8/8] Saved {out_path} in {elapsed:.1f}s.")


if __name__ == "__main__":
    main()
