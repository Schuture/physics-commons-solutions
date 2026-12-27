"""
Part 1 of PC-000971: Exact Re=0 linear stability comparison of straight planar channel
and circular pipe across constitutive models (Oldroyd-B, sPTT, FENE-P, Giesekus) and
polymer stress diffusion (PDI, kappa > 0).

Outputs: submission/PC-000971/part1_linear_results.json
"""
import os, sys, json, time
import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as spla
from scipy.optimize import brentq, minimize_scalar

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from visco_core import (
    cheb_diff, pipe_grid, channel_half_grid, laminar_base,
    pipe_axi_linear, pipe_3d_stokes_and_grads, M_S2P, M_P2S
)


def channel_half_linear(N, kx, kz, Wi, beta, model='sPTT', eps=0.0, alpha_G=0.0, L2=None,
                        sym='varicose', kappa=0.0, kappa_bc='neumann'):
    """
    Exact Re=0 half-channel (y in [0, 1]) 3D linear stability operator A (6*(N+1) x 6*(N+1)).
    If kappa > 0, returns (A, B, cg, base) for generalized EVP B*sigma*v = A*v with wall BC on c.
    If kappa == 0, returns (A, smap, cg, base) for standard EVP A*v = sigma*v.
    """
    cg = channel_half_grid(N)
    y, D1, D2, M = cg['y'], cg['D1'], cg['D2'], cg['M']
    base = laminar_base(y, Wi, beta, model=model, eps=eps, alpha_G=alpha_G, L2=L2, D1_for_U=D1)
    U, Up = base['U'], base['Up']
    Cxx, Cxy, Cyy, Czz = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz']
    dCxx, dCxy, dCyy, dCzz = D1 @ Cxx, D1 @ Cxy, D1 @ Cyy, D1 @ Czz

    k2 = kx**2 + kz**2
    I = np.eye(M, dtype=complex)
    Lap = D2 - k2 * I
    ikx = 1j * kx * I
    ikz = 1j * kz * I

    S = np.zeros((4 * M, 4 * M), dtype=complex)
    S[0:M, 0:M] = beta * Lap; S[0:M, 3*M:4*M] = -ikx
    S[M:2*M, M:2*M] = beta * Lap; S[M:2*M, 3*M:4*M] = -D1
    S[2*M:3*M, 2*M:3*M] = beta * Lap; S[2*M:3*M, 3*M:4*M] = -ikz
    S[3*M:4*M, 0:M] = ikx; S[3*M:4*M, M:2*M] = D1; S[3*M:4*M, 2*M:3*M] = ikz
    for comp in range(3):
        S[comp * M, :] = 0.0; S[comp * M, comp * M] = 1.0
    if sym == 'varicose':
        S[M - 1, :] = 0.0; S[M - 1, 0:M] = D1[-1, :]
        S[2 * M - 1, :] = 0.0; S[2 * M - 1, 2 * M - 1] = 1.0
        S[3 * M - 1, :] = 0.0; S[3 * M - 1, 2 * M:3 * M] = D1[-1, :]
    else:
        S[M - 1, :] = 0.0; S[M - 1, M - 1] = 1.0
        S[2 * M - 1, :] = 0.0; S[2 * M - 1, M:2 * M] = D1[-1, :]
        S[3 * M - 1, :] = 0.0; S[3 * M - 1, 3 * M - 1] = 1.0
        S[4 * M - 1, :] = 0.0; S[4 * M - 1, 4 * M - 1] = 1.0

    Tmat = np.eye(6 * M, dtype=complex)
    if model == 'FENE-P':
        f0, L2v = base['f0'], base['L2']
        df = f0**2 / (L2v - 3.0)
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
        RHS[comp * M, :] = 0.0; RHS[comp * M + M - 1, :] = 0.0
    if sym == 'sinuous':
        RHS[4 * M - 1, :] = 0.0
    smap = la.solve(S, RHS)
    Ux, Uy, Uz = smap[0:M], smap[M:2*M], smap[2*M:3*M]

    A = np.zeros((6 * M, 6 * M), dtype=complex)
    for j in range(6):
        A[j*M:(j+1)*M, j*M:(j+1)*M] = np.diag(-1j * kx * U) + kappa * Lap
    A[0:M, M:2*M] += np.diag(2.0 * Up)
    A[M:2*M, 3*M:4*M] += np.diag(Up)
    A[2*M:3*M, 4*M:5*M] += np.diag(Up)

    if model == 'Oldroyd-B' or (model == 'sPTT' and eps == 0.0) or (model == 'Giesekus' and alpha_G == 0.0):
        for j in range(6):
            A[j*M:(j+1)*M, j*M:(j+1)*M] -= (1.0 / Wi) * I
    elif model == 'sPTT':
        for j in range(6):
            A[j*M:(j+1)*M, j*M:(j+1)*M] -= np.diag(base['f0'] / Wi)
        CmI = [Cxx - 1.0, Cxy, np.zeros(M), Cyy - 1.0, np.zeros(M), Czz - 1.0]
        for j in range(6):
            for ti in (0, 3, 5):
                if np.any(CmI[j] != 0.0):
                    A[j*M:(j+1)*M, ti*M:(ti+1)*M] -= np.diag((eps / Wi) * CmI[j])
    elif model == 'FENE-P':
        A -= (1.0 / Wi) * Tmat
    elif model == 'Giesekus':
        Bxx, Bxy, Byy, Bzz = Cxx - 1.0, Cxy, Cyy - 1.0, Czz - 1.0
        for j in range(6):
            A[j*M:(j+1)*M, j*M:(j+1)*M] -= (1.0 / Wi) * I
        cg_f = -alpha_G / Wi
        A[0:M, 0:M] += np.diag(cg_f * 2 * Bxx); A[0:M, M:2*M] += np.diag(cg_f * 2 * Bxy)
        A[M:2*M, 0:M] += np.diag(cg_f * Bxy); A[M:2*M, M:2*M] += np.diag(cg_f * (Bxx + Byy)); A[M:2*M, 3*M:4*M] += np.diag(cg_f * Bxy)
        A[2*M:3*M, 2*M:3*M] += np.diag(cg_f * (Bxx + Bzz)); A[2*M:3*M, 4*M:5*M] += np.diag(cg_f * Bxy)
        A[3*M:4*M, M:2*M] += np.diag(cg_f * 2 * Bxy); A[3*M:4*M, 3*M:4*M] += np.diag(cg_f * 2 * Byy)
        A[4*M:5*M, 2*M:3*M] += np.diag(cg_f * Bxy); A[4*M:5*M, 4*M:5*M] += np.diag(cg_f * (Byy + Bzz))
        A[5*M:6*M, 5*M:6*M] += np.diag(cg_f * 2 * Bzz)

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
        return A, smap, cg, base

    # With kappa > 0, enforce wall & centreline BCs on c
    B = np.eye(6 * M, dtype=complex)
    # Parities of [cxx, cxy, cxz, cyy, cyz, czz] for varicose: [E, O, E, E, O, E]; sinuous: [O, E, O, O, E, O]
    even_flags = [True, False, True, True, False, True] if sym == 'varicose' else [False, True, False, False, True, False]
    for j in range(6):
        # Wall y=1 (row j*M): Neumann dc/dy=0 or Dirichlet dc=0
        rw = j * M
        A[rw, :] = 0.0; B[rw, :] = 0.0
        if kappa_bc == 'neumann':
            A[rw, j*M:(j+1)*M] = D1[0, :]
        else:
            A[rw, rw] = 1.0
        # Centreline y=0 (row j*M + M - 1)
        rc = j * M + M - 1
        A[rc, :] = 0.0; B[rc, :] = 0.0
        if even_flags[j]:
            A[rc, j*M:(j+1)*M] = D1[-1, :]
        else:
            A[rc, rc] = 1.0
    return A, B, cg, base


def pipe_3d_linear(Nr, kx, m, Wi, beta, model='sPTT', eps=0.0, alpha_G=0.0, L2=None,
                   kappa=0.0, kappa_bc='neumann', gamma=2.2):
    """Exact Re=0 circular pipe 3D linear stability operator in spin-weighted basis."""
    pg = pipe_grid(Nr, gamma=gamma)
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    N = Nr
    base = laminar_base(r, Wi, beta, model=model, eps=eps, alpha_G=alpha_G, L2=L2, D1_for_U=D1e)
    U, Up = base['U'], base['Up']
    Cxx, Cxr, Crr, Ctt = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz']
    dCxx, dCxr, dCrr, dCtt = D1e @ Cxx, D1o @ Cxr, D1e @ Crr, D1e @ Ctt

    I = np.eye(N, dtype=complex)
    P_s2p = np.kron(M_S2P, I)
    P_p2s = np.kron(M_P2S, I)
    inv_r = np.diag(1.0 / r)
    inv_r2 = np.diag(1.0 / r**2)

    def D1_s(s): return D1e if ((m + s) % 2 == 0) else D1o
    def D2_s(s): return D2e if ((m + s) % 2 == 0) else D2o
    def Lap_s(s): return D2_s(s) + inv_r @ D1_s(s) - ((m + s)**2) * inv_r2 - (kx**2) * I

    # FENE-P stress multiplier Tmat_spin if needed
    Tmat_spin = np.eye(6 * N, dtype=complex)
    if model == 'FENE-P':
        f0, L2v = base['f0'], base['L2']
        df = f0**2 / (L2v - 3.0)
        Cspin = [Cxx, 0.5*(Crr+Ctt), Cxr, Cxr, 0.5*(Crr-Ctt), 0.5*(Crr-Ctt)]
        Tmat_spin = np.zeros((6 * N, 6 * N), dtype=complex)
        for j in range(6):
            Tmat_spin[j*N:(j+1)*N, j*N:(j+1)*N] = np.diag(f0)
            if np.any(Cspin[j] != 0.0):
                Tmat_spin[j*N:(j+1)*N, 0:N] += np.diag(df * Cspin[j])
                Tmat_spin[j*N:(j+1)*N, N:2*N] += np.diag(2.0 * df * Cspin[j])

    grads = pipe_3d_stokes_and_grads(pg, kx, m, Wi, beta)
    # Apply Tmat_spin to all velocity/grad maps (identity except FENE-P)
    if model == 'FENE-P':
        grads = {k: v @ Tmat_spin for k, v in grads.items()}

    B_pp = np.zeros((6 * N, 6 * N), dtype=complex)
    for j in range(6):
        B_pp[j*N:(j+1)*N, j*N:(j+1)*N] = np.diag(-1j * kx * U)
    B_pp[0:N, N:2*N] += np.diag(2.0 * Up)
    B_pp[N:2*N, 3*N:4*N] += np.diag(Up)
    B_pp[2*N:3*N, 4*N:5*N] += np.diag(Up)

    if model == 'Oldroyd-B' or (model == 'sPTT' and eps == 0.0) or (model == 'Giesekus' and alpha_G == 0.0):
        for j in range(6): B_pp[j*N:(j+1)*N, j*N:(j+1)*N] -= (1.0 / Wi) * I
    elif model == 'sPTT':
        for j in range(6): B_pp[j*N:(j+1)*N, j*N:(j+1)*N] -= np.diag(base['f0'] / Wi)
        CmI = [Cxx - 1.0, Cxr, np.zeros(N), Crr - 1.0, np.zeros(N), Ctt - 1.0]
        for j in range(6):
            for ti in (0, 3, 5):
                if np.any(CmI[j] != 0.0):
                    B_pp[j*N:(j+1)*N, ti*N:(ti+1)*N] -= np.diag((eps / Wi) * CmI[j])
    elif model == 'FENE-P':
        f0, L2v = base['f0'], base['L2']; df = f0**2 / (L2v - 3.0)
        for j in range(6): B_pp[j*N:(j+1)*N, j*N:(j+1)*N] -= np.diag(f0 / Wi)
        Cbl = [Cxx, Cxr, np.zeros(N), Crr, np.zeros(N), Ctt]
        for j in range(6):
            for ti in (0, 3, 5):
                if np.any(Cbl[j] != 0.0):
                    B_pp[j*N:(j+1)*N, ti*N:(ti+1)*N] -= np.diag((df / Wi) * Cbl[j])
    elif model == 'Giesekus':
        Bxx, Bxr, Brr, Btt = Cxx - 1.0, Cxr, Crr - 1.0, Ctt - 1.0
        for j in range(6): B_pp[j*N:(j+1)*N, j*N:(j+1)*N] -= (1.0 / Wi) * I
        cg_f = -alpha_G / Wi
        B_pp[0:N, 0:N] += np.diag(cg_f * 2 * Bxx); B_pp[0:N, N:2*N] += np.diag(cg_f * 2 * Bxr)
        B_pp[N:2*N, 0:N] += np.diag(cg_f * Bxr); B_pp[N:2*N, N:2*N] += np.diag(cg_f * (Bxx + Brr)); B_pp[N:2*N, 3*N:4*N] += np.diag(cg_f * Bxr)
        B_pp[2*N:3*N, 2*N:3*N] += np.diag(cg_f * (Bxx + Btt)); B_pp[2*N:3*N, 4*N:5*N] += np.diag(cg_f * Bxr)
        B_pp[3*N:4*N, N:2*N] += np.diag(cg_f * 2 * Bxr); B_pp[3*N:4*N, 3*N:4*N] += np.diag(cg_f * 2 * Brr)
        B_pp[4*N:5*N, 2*N:3*N] += np.diag(cg_f * Bxr); B_pp[4*N:5*N, 4*N:5*N] += np.diag(cg_f * (Brr + Btt))
        B_pp[5*N:6*N, 5*N:6*N] += np.diag(cg_f * 2 * Btt)

    A_phys = B_pp @ P_s2p
    Ur, Ut, Ux = grads['Ur'], grads['Ut'], grads['Ux']
    Grr, Grt, Grx = grads['Grr'], grads['Grt'], grads['Grx']
    Gtr, Gtt, Gtx = grads['Gtr'], grads['Gtt'], grads['Gtx']
    Gxr, Gxt, Gxx = grads['Gxr'], grads['Gxt'], grads['Gxx']

    A_phys[0:N] += -dCxx[:, None] * Ur + 2.0 * (Cxx[:, None] * Gxx + Cxr[:, None] * Grx)
    A_phys[N:2*N] += -dCxr[:, None] * Ur + Cxx[:, None] * Gxr + Cxr[:, None] * (Gxx + Grr) + Crr[:, None] * Grx
    A_phys[2*N:3*N] += -((Cxr / r)[:, None] * Ut) + Cxx[:, None] * Gxt + Cxr[:, None] * Grt + Ctt[:, None] * Gtx
    A_phys[3*N:4*N] += -dCrr[:, None] * Ur + 2.0 * (Cxr[:, None] * Gxr + Crr[:, None] * Grr)
    A_phys[4*N:5*N] += -(((Crr - Ctt) / r)[:, None] * Ut) + Cxr[:, None] * Gxt + Crr[:, None] * Grt + Ctt[:, None] * Gtr
    A_phys[5*N:6*N] += -dCtt[:, None] * Ur + 2.0 * Ctt[:, None] * Gtt

    A_spin = P_p2s @ A_phys
    if kappa == 0.0:
        return A_spin, grads, pg, base

    spins = [0, 0, +1, -1, +2, -2]
    for j, s in enumerate(spins):
        A_spin[j*N:(j+1)*N, j*N:(j+1)*N] += kappa * Lap_s(s)
    B = np.eye(6 * N, dtype=complex)
    for j, s in enumerate(spins):
        rw = j * N
        A_spin[rw, :] = 0.0; B[rw, :] = 0.0
        if kappa_bc == 'neumann':
            A_spin[rw, j*N:(j+1)*N] = D1_s(s)[0, :]
        else:
            A_spin[rw, rw] = 1.0
    return A_spin, B, pg, base


def leading_centre_eig(A, target_imag, with_vec=False, tol_imag=0.12):
    """Exact dense eigensolver for moderate 1D spectral operators (immune to ARPACK continuous-spectrum stalls)."""
    if with_vec:
        ev, vec = la.eig(A)
    else:
        ev = la.eigvals(A)
        vec = None
    # Filter to modes near the centreline frequency target_imag (or fallback to overall max real)
    cands = [i for i, e in enumerate(ev) if np.isfinite(e) and abs(e.imag - target_imag) < tol_imag]
    if not cands:
        cands = [i for i, e in enumerate(ev) if np.isfinite(e)]
    idx = max(cands, key=lambda i: ev[i].real)
    return (ev[idx], vec[:, idx]) if with_vec else ev[idx]


def main():
    t0 = time.time()
    out = {}

    # 1. Exact convergence benchmarks against Skene et al. (Nov 2026) & Newtonian limit
    print("=== 1. BENCHMARKS & CONVERGENCE ===", flush=True)
    bench = {'skene_pipe': [], 'skene_chan_3d': [], 'newtonian_limit': {}}
    for Nr in [48, 64, 80, 96, 120]:
        A, grads, pg, b = pipe_3d_linear(Nr, kx=1.470, m=0, Wi=138.4, beta=0.65, model='sPTT', eps=1e-3, gamma=2.2)
        e0, v = leading_centre_eig(A, -1.470 * b['U'][-1], with_vec=True)
        # Verify exact divergence-free condition
        up, um, ux = grads['Up'] @ v, grads['Um'] @ v, grads['Ux'] @ v
        r, D1o = pg['r'], pg['D1o']
        divu = 0.5 * (D1o @ up + up / r) + 0.5 * (D1o @ um + um / r) + 1j * 1.470 * ux
        rec = dict(Nr=Nr, sigma_r=float(e0.real), sigma_i=float(e0.imag),
                   c=float(-e0.imag / 1.470), Umax=float(b['U'][-1]), max_divu=float(np.max(np.abs(divu))))
        bench['skene_pipe'].append(rec)
        print(f"  Skene pipe Nr={Nr:3d}: sigma={rec['sigma_r']:+.9f}{rec['sigma_i']:+.9f}i, max|div u|={rec['max_divu']:.2e}", flush=True)

    for N in [48, 64, 80, 96, 128]:
        A, smap, cg, b = channel_half_linear(N, kx=0.856, kz=0.948, Wi=72.6, beta=0.65, model='sPTT', eps=1e-3, sym='varicose')
        e0, v = leading_centre_eig(A, -0.856 * b['U'][-1], with_vec=True)
        u = smap @ v; M = cg['M']
        divu = 1j * 0.856 * u[:M] + cg['D1'] @ u[M:2*M] + 1j * 0.948 * u[2*M:3*M]
        rec = dict(N=N, sigma_r=float(e0.real), sigma_i=float(e0.imag),
                   c=float(-e0.imag / 0.856), Umax=float(b['U'][-1]), max_divu=float(np.max(np.abs(divu))))
        bench['skene_chan_3d'].append(rec)
        print(f"  Skene chan N={N:3d}: sigma={rec['sigma_r']:+.9f}{rec['sigma_i']:+.9f}i, max|div u|={rec['max_divu']:.2e}", flush=True)

    # Newtonian limit beta -> 1
    A_newt, *_ = pipe_3d_linear(64, kx=1.470, m=0, Wi=138.4, beta=1.0, model='sPTT', eps=1e-3)
    ev_n = la.eigvals(A_newt)
    bench['newtonian_limit'] = dict(pipe_beta1_max_sigma_r=float(np.max(ev_n.real)),
                                    expected_cont_spec=-1.0 / 138.4)
    print(f"  Newtonian limit (beta=1, Wi=138.4): max sigma_r={bench['newtonian_limit']['pipe_beta1_max_sigma_r']:.8f} (exact -1/Wi={-1/138.4:.8f})", flush=True)
    out['benchmarks'] = bench

    # 2. Cross-model comparison at matched steady shear rheology (beta=0.65, eps=1/L^2=1e-3, alpha_G=1e-3)
    print("\n=== 2. CONSTITUTIVE MODEL COMPARISON (sPTT vs Giesekus vs FENE-P, Re=0, beta=0.65) ===", flush=True)
    model_comp = {}
    # 2a. FENE-P 3D channel discovery (Squire breakdown!) vs FENE-P 2D & pipe stability
    fenep = {'chan_3d_conv': [], 'chan_3d_Wi_scan': [], 'pipe_scan': []}
    for N in [48, 64, 80, 96, 128]:
        A, _, cg, b = channel_half_linear(N, kx=0.856, kz=0.948, Wi=150.0, beta=0.65, model='FENE-P', L2=1000.0, sym='varicose')
        top = leading_centre_eig(A, -0.856 * b['U'][-1])
        fenep['chan_3d_conv'].append(dict(N=N, sigma_r=float(top.real), sigma_i=float(top.imag), c=float(-top.imag/0.856), U0=float(b['U'][-1])))
        print(f"  FENE-P CH 3D (Wi=150, kx=0.856, kz=0.948) N={N:3d}: {top.real:+.9f}{top.imag:+.9f}i", flush=True)

    # Find exact critical Wi_c(kz) for FENE-P channel at beta=0.65, L2=1000, kx=0.856!
    for kz in [0.0, 0.3, 0.5, 0.7, 0.948, 1.3, 1.8]:
        def gr_fp(Wi):
            A, _, cg, b = channel_half_linear(64, kx=0.856, kz=kz, Wi=Wi, beta=0.65, model='FENE-P', L2=1000.0, sym='varicose')
            return float(leading_centre_eig(A, -0.856 * b['U'][-1]).real)
        g80 = gr_fp(80.0); g150 = gr_fp(150.0); g300 = gr_fp(300.0)
        Wi_c = None
        if g80 < 0 and g150 > 0: Wi_c = float(brentq(gr_fp, 80.0, 150.0, xtol=1e-5))
        elif g150 < 0 and g300 > 0: Wi_c = float(brentq(gr_fp, 150.0, 300.0, xtol=1e-5))
        fenep['chan_3d_Wi_scan'].append(dict(kz=kz, g_Wi80=g80, g_Wi150=g150, g_Wi300=g300, Wi_c=Wi_c))
        print(f"  FENE-P CH kz={kz:.3f}: g(80)={g80:+.5f}, g(150)={g150:+.5f}, g(300)={g300:+.5f}, Wi_c={Wi_c}", flush=True)

    # FENE-P CH 3D beta sweep at kz=1.30, kx=0.856, L2=1000
    fenep['chan_3d_beta_sweep'] = []
    for beta_v in [0.50, 0.60, 0.65, 0.70, 0.80, 0.90]:
        def gr_fpb(Wi):
            A, _, cg, b = channel_half_linear(64, kx=0.856, kz=1.30, Wi=Wi, beta=beta_v, model='FENE-P', L2=1000.0, sym='varicose')
            return float(leading_centre_eig(A, -0.856 * b['U'][-1]).real)
        g40, g80, g150, g300 = gr_fpb(40.0), gr_fpb(80.0), gr_fpb(150.0), gr_fpb(300.0)
        Wi_cb = None
        for wa, wb, fa, fb in [(40.0, 80.0, g40, g80), (80.0, 150.0, g80, g150), (150.0, 300.0, g150, g300)]:
            if fa < 0 and fb > 0:
                Wi_cb = float(brentq(gr_fpb, wa, wb, xtol=1e-5))
                break
        fenep['chan_3d_beta_sweep'].append(dict(beta=beta_v, kx=0.856, kz=1.30, L2=1000.0, Wi_c=Wi_cb, g80=g80, g150=g150))
        print(f"  FENE-P CH 3D beta={beta_v:.2f} (kz=1.30): Wi_c={Wi_cb}, g(150)={g150:+.5f}", flush=True)

    # FENE-P Pipe scan across m=0, 1, 2 and Wi=100..600, kx=0.5..2.0
    for m in [0, 1, 2]:
        max_sr = -1e9
        best_pt = None
        for Wi in [100.0, 200.0, 400.0, 600.0]:
            for kx in [0.5, 1.0, 1.5, 2.0]:
                A, _, pg, b = pipe_3d_linear(64, kx=kx, m=m, Wi=Wi, beta=0.65, model='FENE-P', L2=1000.0)
                top = leading_centre_eig(A, -kx * b['U'][-1])
                sr = float(top.real)
                if sr > max_sr:
                    max_sr = sr; best_pt = (Wi, kx, float(top.imag))
        fenep['pipe_scan'].append(dict(m=m, max_sigma_r=max_sr, at_Wi=best_pt[0], at_kx=best_pt[1]))
        print(f"  FENE-P PIPE m={m} (Wi=100..600, kx=0.5..2.0): max sigma_r={max_sr:+.6f} at Wi={best_pt[0]}, kx={best_pt[1]}", flush=True)
    model_comp['FENE-P'] = fenep

    # 2b. Giesekus Re=0 purely elastic centre-mode discovery in BOTH channel (2D/3D) and circular pipe (m=0 only!)
    giesekus = {'pipe_beta_curve': [], 'chan_beta_curve': [], 'pipe_m_check': []}
    for beta in [0.50, 0.60, 0.65, 0.70, 0.75, 0.80]:
        def gr_gp(Wi, kx=1.40):
            A, _, pg, b = pipe_3d_linear(64, kx=kx, m=0, Wi=Wi, beta=beta, model='Giesekus', alpha_G=1e-3)
            return float(leading_centre_eig(A, -kx * b['U'][-1]).real)
        Wgrid = [30.0, 50.0, 80.0, 120.0, 180.0, 260.0]
        vals = [gr_gp(W) for W in Wgrid]
        Wi_c = None
        for i in range(len(Wgrid) - 1):
            if vals[i] < 0 and vals[i+1] > 0:
                Wi_c = float(brentq(gr_gp, Wgrid[i], Wgrid[i+1], xtol=1e-5))
                break
        giesekus['pipe_beta_curve'].append(dict(beta=beta, kx=1.40, Wi_c=Wi_c, max_g_scan=float(max(vals))))
        print(f"  Giesekus PIPE m=0 (aG=1e-3, kx=1.40) beta={beta:.2f}: Wi_c={Wi_c}, max_g={max(vals):+.5f}", flush=True)

    # Check Giesekus pipe m=0,1,2,3 at beta=0.65, Wi=100, kx=1.40 with convergence Nr=64, 80, 96
    for m in [0, 1, 2, 3]:
        row = dict(m=m, conv=[])
        for Nr in [64, 80, 96]:
            A, _, pg, b = pipe_3d_linear(Nr, kx=1.40, m=m, Wi=100.0, beta=0.65, model='Giesekus', alpha_G=1e-3)
            ev = la.eigvals(A)
            ev = ev[np.isfinite(ev)]
            top = ev[np.argmax(ev.real)]
            row['conv'].append(dict(Nr=Nr, sigma_r=float(top.real), sigma_i=float(top.imag)))
        giesekus['pipe_m_check'].append(row)
        print(f"  Giesekus PIPE (beta=0.65, Wi=100, kx=1.40) m={m}: Nr=64:{row['conv'][0]['sigma_r']:+.6f} | Nr=80:{row['conv'][1]['sigma_r']:+.6f} | Nr=96:{row['conv'][2]['sigma_r']:+.6f}", flush=True)

    # Giesekus channel 2D vs 3D at beta=0.65, aG=1e-3
    for kz in [0.0, 0.5, 1.0, 1.5]:
        def gr_gc(Wi):
            A, _, cg, b = channel_half_linear(64, kx=1.0, kz=kz, Wi=Wi, beta=0.65, model='Giesekus', alpha_G=1e-3, sym='varicose')
            return float(leading_centre_eig(A, -1.0 * b['U'][-1]).real)
        Wi_c = float(brentq(gr_gc, 20.0, 90.0, xtol=1e-5))
        giesekus['chan_beta_curve'].append(dict(beta=0.65, kx=1.0, kz=kz, Wi_c=Wi_c, g_Wi100=gr_gc(100.0)))
        print(f"  Giesekus CHAN (beta=0.65, aG=1e-3, kx=1.0) kz={kz:.1f}: Wi_c={Wi_c:.4f}, g(100)={gr_gc(100.0):+.6f}", flush=True)
    model_comp['Giesekus'] = giesekus

    # 3. Circular Pipe Polymer Diffusive Instability (PDI, kappa > 0) for m=0, 1, 2, 3 at Re=0!
    # Converged wall-mode check at kappa=5e-5, Oldroyd-B, beta=0.9, Wi=40, kx=8.0 across Nr=48..120, Neumann vs Dirichlet, & sPTT comparison
    print("\n=== 3. CIRCULAR PIPE PDI (kappa=5e-5, wall mode) m=0, 1, 2, 3 AT Re=0 ===", flush=True)
    pdi_res = {'ob_neumann_conv': [], 'bc_and_model_comp': []}
    for Nr in [48, 64, 96, 120]:
        row = dict(Nr=Nr, kappa=5e-5, bc='neumann', Wi=40.0, kx=8.0, beta=0.9, eigs={})
        for m in [0, 1, 2, 3]:
            A, B, pg, b = pipe_3d_linear(Nr, kx=8.0, m=m, Wi=40.0, beta=0.9, model='Oldroyd-B', kappa=5e-5, kappa_bc='neumann', gamma=0.0)
            ev = la.eigvals(A, B); ev = ev[np.isfinite(ev)]
            wall = [e for e in ev if abs(e.imag) < 1.0]
            top = max(wall, key=lambda z: z.real)
            row['eigs'][f'm={m}'] = [float(top.real), float(top.imag)]
        pdi_res['ob_neumann_conv'].append(row)
        print(f"  PIPE PDI OB Neumann Nr={Nr:3d}: " + ' | '.join(f"{k}:{v[0]:+.7f}{v[1]:+.5f}i" for k, v in row['eigs'].items()), flush=True)

    for label, kw in [
        ('OB_dirichlet_Wi40', dict(Nr=96, Wi=40.0, beta=0.9, model='Oldroyd-B', eps=0.0, kappa_bc='dirichlet')),
        ('sPTT_neumann_Wi50', dict(Nr=80, Wi=50.0, beta=0.65, model='sPTT', eps=1e-3, kappa_bc='neumann')),
        ('sPTT_neumann_Wi100', dict(Nr=80, Wi=100.0, beta=0.65, model='sPTT', eps=1e-3, kappa_bc='neumann')),
    ]:
        row = dict(case=label, kappa=5e-5, kx=8.0, eigs={})
        for m in [0, 1, 2]:
            A, B, pg, b = pipe_3d_linear(kx=8.0, m=m, kappa=5e-5, gamma=0.0, **kw)
            ev = la.eigvals(A, B); ev = ev[np.isfinite(ev)]
            wall = [e for e in ev if abs(e.imag) < 2.0]
            top = max(wall, key=lambda z: z.real)
            row['eigs'][f'm={m}'] = [float(top.real), float(top.imag)]
        pdi_res['bc_and_model_comp'].append(row)
        print(f"  PIPE PDI {label:18s}: " + ' | '.join(f"{k}:{v[0]:+.6f}{v[1]:+.4f}i" for k, v in row['eigs'].items()), flush=True)
    out['model_comparison'] = model_comp
    out['pipe_pdi'] = pdi_res
    out['runtime_s'] = time.time() - t0

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'part1_linear_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_s']:.1f}s.", flush=True)


if __name__ == '__main__':
    main()
