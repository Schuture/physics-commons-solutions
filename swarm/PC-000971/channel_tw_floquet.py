"""
Exact harmonic-balance Newton-Raphson + pseudo-arclength continuation for 2D planar channel
centre-mode travelling waves (varicose symmetry on half-channel y in [0, 1]) in Re=0 sPTT,
PLUS exact 3D spanwise (kz > 0) Floquet secondary stability in BOTH varicose (ux(0)!=0)
and sinuous (ux(0)=0, uy(0)!=0) symmetry subspaces!
"""
import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as spla
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from visco_core import channel_half_grid, laminar_base


def chan_2d_stokes(cg, kx_n, Wi, beta):
    """Half-channel varicose 2D Stokes: [cxx, cxy, cyy, czz] (4M) -> (Uy_map, Ux_map)."""
    D1, D2, M = cg['D1'], cg['D2'], cg['M']
    I = np.eye(M, dtype=complex)
    fac = -(1.0 - beta) / Wi
    if abs(kx_n) < 1e-14:
        S_x = beta * D2
        S_x[0, :] = 0.0; S_x[0, 0] = 1.0
        S_x[M-1, :] = D1[-1, :]
        RHS_x = np.zeros((M, 4 * M), dtype=complex)
        RHS_x[:, M:2*M] = fac * D1
        RHS_x[0, :] = 0.0; RHS_x[M-1, :] = 0.0
        return np.zeros((M, 4 * M), dtype=complex), la.solve(S_x, RHS_x)

    ikx = 1j * kx_n * I
    Lap = D2 - (kx_n**2) * I
    S = np.zeros((3 * M, 3 * M), dtype=complex)
    S[0:M, 0:M] = beta * Lap; S[0:M, 2*M:3*M] = -D1
    S[M:2*M, M:2*M] = beta * Lap; S[M:2*M, 2*M:3*M] = -ikx
    S[2*M:3*M, 0:M] = D1; S[2*M:3*M, M:2*M] = ikx
    S[0, :] = 0.0; S[0, 0] = 1.0
    S[M, :] = 0.0; S[M, M] = 1.0
    S[M-1, :] = 0.0; S[M-1, M-1] = 1.0
    S[2*M-1, :] = 0.0; S[2*M-1, M:2*M] = D1[-1, :]
    Div = np.zeros((3 * M, 4 * M), dtype=complex)
    Div[0:M, M:2*M] = fac * ikx; Div[0:M, 2*M:3*M] = fac * D1
    Div[M:2*M, 0:M] = fac * ikx; Div[M:2*M, M:2*M] = fac * D1
    for row in (0, M-1, M, 2*M-1):
        Div[row, :] = 0.0
    sol = la.solve(S, Div)
    return sol[0:M, :], sol[M:2*M, :]


def chan_2d_linear(cg, kx_n, Wi, beta, eps=1e-3, base=None):
    D1, M, y = cg['D1'], cg['M'], cg['y']
    if base is None:
        base = laminar_base(y, Wi, beta, model='sPTT', eps=eps)
    Uy_map, Ux_map = chan_2d_stokes(cg, kx_n, Wi, beta)
    I = np.eye(M, dtype=complex)
    ikx = 1j * kx_n * I
    U, Up = base['U'], base['Up']
    Cxx, Cxy, Cyy, Czz = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz']
    dCxx, dCxy, dCyy, dCzz = D1 @ Cxx, D1 @ Cxy, D1 @ Cyy, D1 @ Czz
    f0 = base['f0']

    A = np.zeros((4 * M, 4 * M), dtype=complex)
    for j in range(4):
        A[j*M:(j+1)*M, j*M:(j+1)*M] = np.diag(-1j * kx_n * U - f0 / Wi)
    A[0:M, M:2*M] += np.diag(2.0 * Up)
    A[M:2*M, 2*M:3*M] += np.diag(Up)
    CmI = [Cxx - 1.0, Cxy, Cyy - 1.0, Czz - 1.0]
    for j in range(4):
        for ti in (0, 2, 3):
            if np.any(CmI[j] != 0.0):
                A[j*M:(j+1)*M, ti*M:(ti+1)*M] -= np.diag((eps / Wi) * CmI[j])

    Gyy = D1 @ Uy_map; Gyx = D1 @ Ux_map; Gxy = ikx @ Uy_map; Gxx = ikx @ Ux_map
    A[0:M, :] += -dCxx[:, None] * Uy_map + 2.0 * (Cxx[:, None] * Gxx + Cxy[:, None] * Gyx)
    A[M:2*M, :] += -dCxy[:, None] * Uy_map + Cxx[:, None] * Gxy + Cxy[:, None] * (Gxx + Gyy) + Cyy[:, None] * Gyx
    A[2*M:3*M, :] += -dCyy[:, None] * Uy_map + 2.0 * (Cxy[:, None] * Gxy + Cyy[:, None] * Gyy)
    A[3*M:4*M, :] += -dCzz[:, None] * Uy_map
    return A, (Uy_map, Ux_map), base


def chan_2d_quad_N(qa, kxa, qb, kxb, uy_a, ux_a, cg, Wi, eps):
    D1, M = cg['D1'], cg['M']
    qxx_a, qxy_a, qyy_a, qzz_a = qa[0:M], qa[M:2*M], qa[2*M:3*M], qa[3*M:4*M]
    qxx_b, qxy_b, qyy_b, qzz_b = qb[0:M], qb[M:2*M], qb[2*M:3*M], qb[3*M:4*M]
    Gyy = D1 @ uy_a; Gyx = D1 @ ux_a; Gxy = 1j * kxa * uy_a; Gxx = 1j * kxa * ux_a
    tr_fac = -(eps / Wi) * (qxx_a + qyy_a + qzz_a)
    out_xx = -(uy_a * (D1 @ qxx_b) + 1j * kxb * ux_a * qxx_b) + 2.0 * (qxx_b * Gxx + qxy_b * Gyx) + tr_fac * qxx_b
    out_xy = -(uy_a * (D1 @ qxy_b) + 1j * kxb * ux_a * qxy_b) + qxx_b * Gxy + qxy_b * (Gxx + Gyy) + qyy_b * Gyx + tr_fac * qxy_b
    out_yy = -(uy_a * (D1 @ qyy_b) + 1j * kxb * ux_a * qyy_b) + 2.0 * (qxy_b * Gxy + qyy_b * Gyy) + tr_fac * qyy_b
    out_zz = -(uy_a * (D1 @ qzz_b) + 1j * kxb * ux_a * qzz_b) + tr_fac * qzz_b
    return np.concatenate([out_xx, out_xy, out_yy, out_zz])


def chan_2d_dN_block(Qd, kxd, Ud_y, Ud_x, k_pert, Uy_k_map, Ux_k_map, cg, Wi, eps):
    D1, M = cg['D1'], cg['M']
    Qxx, Qxy, Qyy, Qzz = Qd[0:M], Qd[M:2*M], Qd[2*M:3*M], Qd[3*M:4*M]
    dQxx, dQxy, dQyy, dQzz = D1 @ Qxx, D1 @ Qxy, D1 @ Qyy, D1 @ Qzz
    Gyy_d = D1 @ Ud_y; Gyx_d = D1 @ Ud_x; Gxy_d = 1j * kxd * Ud_y; Gxx_d = 1j * kxd * Ud_x
    trQd = Qxx + Qyy + Qzz
    adv = -(Ud_y[:, None] * D1) - np.diag(1j * k_pert * Ud_x)

    Mat = np.zeros((4 * M, 4 * M), dtype=complex)
    Mat[0:M, 0:M] += adv + np.diag(2.0 * Gxx_d - (eps / Wi) * trQd)
    Mat[0:M, M:2*M] += np.diag(2.0 * Gyx_d)
    Mat[M:2*M, 0:M] += np.diag(Gxy_d)
    Mat[M:2*M, M:2*M] += adv + np.diag(Gxx_d + Gyy_d - (eps / Wi) * trQd)
    Mat[M:2*M, 2*M:3*M] += np.diag(Gyx_d)
    Mat[2*M:3*M, M:2*M] += np.diag(2.0 * Gxy_d)
    Mat[2*M:3*M, 2*M:3*M] += adv + np.diag(2.0 * Gyy_d - (eps / Wi) * trQd)
    Mat[3*M:4*M, 3*M:4*M] += adv - np.diag((eps / Wi) * trQd)

    Gyy_k = D1 @ Uy_k_map; Gyx_k = D1 @ Ux_k_map
    Gxy_k = 1j * k_pert * Uy_k_map; Gxx_k = 1j * k_pert * Ux_k_map
    Mat[0:M, :] += -(dQxx[:, None] * Uy_k_map + (1j * kxd * Qxx)[:, None] * Ux_k_map) + 2.0 * (Qxx[:, None] * Gxx_k + Qxy[:, None] * Gyx_k)
    Mat[M:2*M, :] += -(dQxy[:, None] * Uy_k_map + (1j * kxd * Qxy)[:, None] * Ux_k_map) + Qxx[:, None] * Gxy_k + Qxy[:, None] * (Gxx_k + Gyy_k) + Qyy[:, None] * Gyx_k
    Mat[2*M:3*M, :] += -(dQyy[:, None] * Uy_k_map + (1j * kxd * Qyy)[:, None] * Ux_k_map) + 2.0 * (Qxy[:, None] * Gxy_k + Qyy[:, None] * Gyy_k)
    Mat[3*M:4*M, :] += -(dQzz[:, None] * Uy_k_map + (1j * kxd * Qzz)[:, None] * Ux_k_map)

    Qlist = [Qxx, Qxy, Qyy, Qzz]
    for j in range(4):
        for ti in (0, 2, 3):
            Mat[j*M:(j+1)*M, ti*M:(ti+1)*M] -= np.diag((eps / Wi) * Qlist[j])
    return Mat


class Channel2DTWSolver:
    """Exact harmonic-balance Newton-Raphson solver for 2D varicose sPTT channel travelling waves."""
    def __init__(self, N, Mx, kx, beta, eps=1e-3):
        self.cg = channel_half_grid(N)
        self.N = N
        self.M = self.cg['M']
        self.Mx = Mx
        self.kx = kx
        self.beta = beta
        self.eps = eps
        self.N4 = 4 * self.M
        self.D_field = self.N4 * (2 * Mx + 1)
        self.D = self.D_field + 1
        self._cache_Wi = None

    def _ensure_linear_cache(self, Wi):
        if self._cache_Wi is not None and abs(Wi - self._cache_Wi) < 1e-15:
            return
        self._cache_Wi = Wi
        self.L_ops = {}
        self.U_maps = {}
        self.base = laminar_base(self.cg['y'], Wi, self.beta, model='sPTT', eps=self.eps)
        for n in range(0, self.Mx + 1):
            Ln, umap_n, _ = chan_2d_linear(self.cg, n * self.kx, Wi, self.beta, eps=self.eps, base=self.base)
            self.L_ops[n] = Ln
            self.U_maps[n] = umap_n
            if n > 0:
                self.U_maps[-n] = (np.conj(umap_n[0]), np.conj(umap_n[1]))

    def unpack(self, X):
        N4 = self.N4
        Qhat = {0: X[0:N4].astype(complex)}
        for n in range(1, self.Mx + 1):
            i0 = N4 * (2 * n - 1)
            qn = X[i0:i0 + N4] + 1j * X[i0 + N4:i0 + 2 * N4]
            Qhat[n] = qn; Qhat[-n] = np.conj(qn)
        return Qhat, X[-1]

    def pack(self, Qhat, c):
        X = np.zeros(self.D, dtype=float)
        N4 = self.N4
        X[0:N4] = Qhat[0].real
        for n in range(1, self.Mx + 1):
            i0 = N4 * (2 * n - 1)
            X[i0:i0 + N4] = Qhat[n].real; X[i0 + N4:i0 + 2 * N4] = Qhat[n].imag
        X[-1] = c
        return X

    def residual_and_jacobian(self, X, Wi, pin_vec, compute_jac=True):
        self._ensure_linear_cache(Wi)
        Qhat, c = self.unpack(X)
        N4, Mx, kx = self.N4, self.Mx, self.kx
        Uhat = {}
        for n in range(0, Mx + 1):
            uy_n = self.U_maps[n][0] @ Qhat[n]
            ux_n = self.U_maps[n][1] @ Qhat[n]
            Uhat[n] = (uy_n, ux_n)
            if n > 0: Uhat[-n] = (np.conj(uy_n), np.conj(ux_n))
        Rhat = {}
        for n in range(0, Mx + 1):
            Rn = (self.L_ops[n] + 1j * n * kx * c * np.eye(N4)) @ Qhat[n]
            for p in range(-Mx, Mx + 1):
                q = n - p
                if -Mx <= q <= Mx:
                    Rn += chan_2d_quad_N(Qhat[p], p * kx, Qhat[q], q * kx, Uhat[p][0], Uhat[p][1], self.cg, Wi, self.eps)
            Rhat[n] = Rn
        R = np.zeros(self.D, dtype=float)
        R[0:N4] = Rhat[0].real
        for n in range(1, Mx + 1):
            i0 = N4 * (2 * n - 1)
            R[i0:i0 + N4] = Rhat[n].real; R[i0 + N4:i0 + 2 * N4] = Rhat[n].imag
        R[-1] = np.vdot(pin_vec, Qhat[1]).imag
        if not compute_jac:
            return R

        J = np.zeros((self.D, self.D), dtype=float)
        for n in range(0, Mx + 1):
            for k in range(0, Mx + 1):
                d1 = n - k
                Jp = np.zeros((N4, N4), dtype=complex)
                if n == k:
                    Jp += self.L_ops[n] + 1j * n * kx * c * np.eye(N4)
                if -Mx <= d1 <= Mx:
                    Jp += chan_2d_dN_block(Qhat[d1], d1 * kx, Uhat[d1][0], Uhat[d1][1],
                                           k * kx, self.U_maps[k][0], self.U_maps[k][1], self.cg, Wi, self.eps)
                if k == 0:
                    if n == 0:
                        J[0:N4, 0:N4] = Jp.real
                    else:
                        rn = N4 * (2 * n - 1)
                        J[rn:rn + N4, 0:N4] = Jp.real; J[rn + N4:rn + 2 * N4, 0:N4] = Jp.imag
                else:
                    d2 = n + k
                    Jm = np.zeros((N4, N4), dtype=complex)
                    if -Mx <= d2 <= Mx:
                        Jm += chan_2d_dN_block(Qhat[d2], d2 * kx, Uhat[d2][0], Uhat[d2][1],
                                               -k * kx, self.U_maps[-k][0], self.U_maps[-k][1], self.cg, Wi, self.eps)
                    Ja = Jp + Jm; Jb = 1j * (Jp - Jm)
                    ck = N4 * (2 * k - 1)
                    if n == 0:
                        J[0:N4, ck:ck + N4] = Ja.real; J[0:N4, ck + N4:ck + 2 * N4] = Jb.real
                    else:
                        rn = N4 * (2 * n - 1)
                        J[rn:rn + N4, ck:ck + N4] = Ja.real; J[rn:rn + N4, ck + N4:ck + 2 * N4] = Jb.real
                        J[rn + N4:rn + 2 * N4, ck:ck + N4] = Ja.imag; J[rn + N4:rn + 2 * N4, ck + N4:ck + 2 * N4] = Jb.imag
            if n > 0:
                rn = N4 * (2 * n - 1)
                dRc = 1j * n * kx * Qhat[n]
                J[rn:rn + N4, -1] = dRc.real; J[rn + N4:rn + 2 * N4, -1] = dRc.imag
        c1 = N4
        J[-1, c1:c1 + N4] = -pin_vec.imag
        J[-1, c1 + N4:c1 + 2 * N4] = pin_vec.real
        return R, J

    def dR_dWi(self, X, Wi, pin_vec, dW=1e-4):
        return (self.residual_and_jacobian(X, Wi + dW, pin_vec, False)
                - self.residual_and_jacobian(X, Wi - dW, pin_vec, False)) / (2.0 * dW)

    def wave_observables(self, X, Wi):
        self._ensure_linear_cache(Wi)
        Qhat, c = self.unpack(X)
        M = self.M; w = self.cg['w_y']
        ux1 = self.U_maps[1][1] @ Qhat[1]
        uy1 = self.U_maps[1][0] @ Qhat[1]
        Eu = 0.0; Ec = 0.0
        for n in range(0, self.Mx + 1):
            wt = 1.0 if n == 0 else 2.0
            uy_n = self.U_maps[n][0] @ Qhat[n]; ux_n = self.U_maps[n][1] @ Qhat[n]
            Eu += wt * float(np.sum(w * (np.abs(uy_n)**2 + np.abs(ux_n)**2)))
            q = Qhat[n]
            Ec += wt * float(np.sum(w * (np.abs(q[0:M])**2 + 2.0*np.abs(q[M:2*M])**2 + np.abs(q[2*M:3*M])**2 + np.abs(q[3*M:4*M])**2)))
        q_last = Qhat[self.Mx]
        E_last = 2.0 * float(np.sum(w * (np.abs(q_last[0:M])**2 + 2.0*np.abs(q_last[M:2*M])**2 + np.abs(q_last[2*M:3*M])**2 + np.abs(q_last[3*M:4*M])**2)))
        return dict(
            Wi=float(Wi), c=float(c), Umax_lam=float(self.base['U'][-1]),
            amp_ux1=float(2.0 * np.max(np.abs(ux1))), amp_uy1=float(2.0 * np.max(np.abs(uy1))),
            Eu_rms=float(np.sqrt(Eu)), Ec_rms=float(np.sqrt(Ec)),
            tail_ratio=float(np.sqrt(E_last / max(Ec, 1e-30)))
        )


def chan_3d_stokes_and_grads(cg, kx_val, kz, Wi, beta, sym='varicose'):
    """Half-channel 3D Stokes map [cxx, cxy, cxz, cyy, cyz, czz] -> velocity & gradients."""
    D1, D2, M = cg['D1'], cg['D2'], cg['M']
    I = np.eye(M, dtype=complex)
    k2 = kx_val**2 + kz**2
    ikx = 1j * kx_val * I; ikz = 1j * kz * I
    fac = -(1.0 - beta) / Wi
    if k2 < 1e-14:
        # Mean (kx=kz=0): uy=0, ux & uz satisfy beta*D2*u = fac*D1*c_{xy/yz}
        S_u = beta * D2
        S_u[0, :] = 0.0; S_u[0, 0] = 1.0
        if sym == 'varicose':
            S_u[M-1, :] = D1[-1, :]
        else:
            S_u[M-1, :] = 0.0; S_u[M-1, M-1] = 1.0
        Rx = np.zeros((M, 6 * M), dtype=complex); Rx[:, M:2*M] = fac * D1; Rx[0, :] = 0.0; Rx[M-1, :] = 0.0
        Rz = np.zeros((M, 6 * M), dtype=complex); Rz[:, 4*M:5*M] = fac * D1; Rz[0, :] = 0.0; Rz[M-1, :] = 0.0
        Ux = la.solve(S_u, Rx); Uz = la.solve(S_u, Rz); Uy = np.zeros((M, 6 * M), dtype=complex)
    else:
        Lap = D2 - k2 * I
        S = np.zeros((4 * M, 4 * M), dtype=complex)
        S[0:M, 0:M] = beta * Lap; S[0:M, 3*M:4*M] = -ikx
        S[M:2*M, M:2*M] = beta * Lap; S[M:2*M, 3*M:4*M] = -D1
        S[2*M:3*M, 2*M:3*M] = beta * Lap; S[2*M:3*M, 3*M:4*M] = -ikz
        S[3*M:4*M, 0:M] = ikx; S[3*M:4*M, M:2*M] = D1; S[3*M:4*M, 2*M:3*M] = ikz
        for c in range(3): S[c*M, :] = 0.0; S[c*M, c*M] = 1.0
        if sym == 'varicose':
            S[M-1, :] = 0.0; S[M-1, 0:M] = D1[-1, :]
            S[2*M-1, :] = 0.0; S[2*M-1, 2*M-1] = 1.0
            S[3*M-1, :] = 0.0; S[3*M-1, 2*M:3*M] = D1[-1, :]
        else:
            S[M-1, :] = 0.0; S[M-1, M-1] = 1.0
            S[2*M-1, :] = 0.0; S[2*M-1, M:2*M] = D1[-1, :]
            S[3*M-1, :] = 0.0; S[3*M-1, 3*M-1] = 1.0
            S[4*M-1, :] = 0.0; S[4*M-1, 4*M-1] = 1.0
        Div = np.zeros((4 * M, 6 * M), dtype=complex)
        Div[0:M, 0:M] = fac * ikx; Div[0:M, M:2*M] = fac * D1; Div[0:M, 2*M:3*M] = fac * ikz
        Div[M:2*M, M:2*M] = fac * ikx; Div[M:2*M, 3*M:4*M] = fac * D1; Div[M:2*M, 4*M:5*M] = fac * ikz
        Div[2*M:3*M, 2*M:3*M] = fac * ikx; Div[2*M:3*M, 4*M:5*M] = fac * D1; Div[2*M:3*M, 5*M:6*M] = fac * ikz
        for c in range(3): Div[c*M, :] = 0.0; Div[c*M + M - 1, :] = 0.0
        if sym == 'sinuous': Div[4*M-1, :] = 0.0
        sol = la.solve(S, Div)
        Ux, Uy, Uz = sol[0:M], sol[M:2*M], sol[2*M:3*M]
    return dict(
        Ux=Ux, Uy=Uy, Uz=Uz,
        Gxx=ikx @ Ux, Gxy=ikx @ Uy, Gxz=ikx @ Uz,
        Gyx=D1 @ Ux,  Gyy=D1 @ Uy,  Gyz=D1 @ Uz,
        Gzx=ikz @ Ux, Gzy=ikz @ Uy, Gzz=ikz @ Uz,
    )


def build_channel_floquet_matrix(tw_solver, X, Wi, kz, sym='varicose', gamma_fl=0.0, M_F=None):
    """Exact 3D spanwise Floquet stability matrix around 2D varicose channel travelling wave."""
    tw_solver._ensure_linear_cache(Wi)
    Qhat, c_wave = tw_solver.unpack(X)
    cg = tw_solver.cg; D1 = cg['D1']; M = cg['M']; M6 = 6 * M
    Mx = tw_solver.Mx; kx = tw_solver.kx
    if M_F is None: M_F = Mx

    base = tw_solver.base
    Q0_tot = np.concatenate([base['Cxx'], base['Cxy'], base['Cyy'], base['Czz']]).astype(complex) + Qhat[0]
    U0_y = tw_solver.U_maps[0][0] @ Qhat[0]
    U0_x = base['U'].astype(complex) + (tw_solver.U_maps[0][1] @ Qhat[0])
    Uhat = {0: (U0_y, U0_x)}; Q_eff = {0: Q0_tot}
    for d in range(1, Mx + 1):
        uy_d = tw_solver.U_maps[d][0] @ Qhat[d]; ux_d = tw_solver.U_maps[d][1] @ Qhat[d]
        Uhat[d] = (uy_d, ux_d); Uhat[-d] = (np.conj(uy_d), np.conj(ux_d))
        Q_eff[d] = Qhat[d]; Q_eff[-d] = Qhat[-d]

    modes = list(range(-M_F, M_F + 1))
    n_modes = len(modes)
    grads_list = {k: chan_3d_stokes_and_grads(cg, (k + gamma_fl) * kx, kz, Wi, tw_solver.beta, sym=sym) for k in modes}
    A_F = np.zeros((n_modes * M6, n_modes * M6), dtype=complex)
    eps = tw_solver.eps

    for i_n, n in enumerate(modes):
        for i_k, k in enumerate(modes):
            d = n - k
            if not (-Mx <= d <= Mx): continue
            kx_k = (k + gamma_fl) * kx
            kxd = d * kx
            Qd = Q_eff[d]; Ud_y, Ud_x = Uhat[d]
            Qxx, Qxy, Qyy, Qzz = Qd[0:M], Qd[M:2*M], Qd[2*M:3*M], Qd[3*M:4*M]
            dQxx, dQxy, dQyy, dQzz = D1 @ Qxx, D1 @ Qxy, D1 @ Qyy, D1 @ Qzz
            Gyy_d = D1 @ Ud_y; Gyx_d = D1 @ Ud_x; Gxy_d = 1j * kxd * Ud_y; Gxx_d = 1j * kxd * Ud_x

            blk = np.zeros((M6, M6), dtype=complex)
            u_shift = (Ud_x - c_wave) if (d == 0) else Ud_x
            adv = -(Ud_y[:, None] * D1) - np.diag(1j * kx_k * u_shift)
            for j in range(6): blk[j*M:(j+1)*M, j*M:(j+1)*M] += adv
            # Wave shear stretching (G_d^T dc + dc G_d):
            blk[0:M, 0:M] += np.diag(2.0 * Gxx_d); blk[0:M, M:2*M] += np.diag(2.0 * Gyx_d)
            blk[M:2*M, 0:M] += np.diag(Gxy_d); blk[M:2*M, M:2*M] += np.diag(Gxx_d + Gyy_d); blk[M:2*M, 3*M:4*M] += np.diag(Gyx_d)
            blk[2*M:3*M, 2*M:3*M] += np.diag(Gxx_d); blk[2*M:3*M, 4*M:5*M] += np.diag(Gyx_d)
            blk[3*M:4*M, M:2*M] += np.diag(2.0 * Gxy_d); blk[3*M:4*M, 3*M:4*M] += np.diag(2.0 * Gyy_d)
            blk[4*M:5*M, 2*M:3*M] += np.diag(Gxy_d); blk[4*M:5*M, 4*M:5*M] += np.diag(Gyy_d)
            # sPTT relaxation
            if d == 0:
                Q_mI = [Qxx - 1.0, Qxy, np.zeros(M), Qyy - 1.0, np.zeros(M), Qzz - 1.0]
                f_diag = (1.0 + eps * (Qxx + Qyy + Qzz - 3.0)) / Wi
            else:
                Q_mI = [Qxx, Qxy, np.zeros(M), Qyy, np.zeros(M), Qzz]
                f_diag = (eps * (Qxx + Qyy + Qzz)) / Wi
            for j in range(6):
                blk[j*M:(j+1)*M, j*M:(j+1)*M] -= np.diag(f_diag)
                if np.any(Q_mI[j] != 0.0):
                    for ti in (0, 3, 5): blk[j*M:(j+1)*M, ti*M:(ti+1)*M] -= np.diag((eps / Wi) * Q_mI[j])

            # Perturbation velocity terms
            g = grads_list[k]
            Ux, Uy, Uz = g['Ux'], g['Uy'], g['Uz']
            Gxx, Gxy, Gxz = g['Gxx'], g['Gxy'], g['Gxz']
            Gyx, Gyy, Gyz = g['Gyx'], g['Gyy'], g['Gyz']
            Gzx, Gzy, Gzz = g['Gzx'], g['Gzy'], g['Gzz']
            blk[0:M, :] += -(dQxx[:, None]*Uy + (1j*kxd*Qxx)[:, None]*Ux) + 2.0*(Qxx[:, None]*Gxx + Qxy[:, None]*Gyx)
            blk[M:2*M, :] += -(dQxy[:, None]*Uy + (1j*kxd*Qxy)[:, None]*Ux) + Qxx[:, None]*Gxy + Qxy[:, None]*(Gxx+Gyy) + Qyy[:, None]*Gyx
            blk[2*M:3*M, :] += Qxx[:, None]*Gxz + Qxy[:, None]*Gyz + Qzz[:, None]*Gzx
            blk[3*M:4*M, :] += -(dQyy[:, None]*Uy + (1j*kxd*Qyy)[:, None]*Ux) + 2.0*(Qxy[:, None]*Gxy + Qyy[:, None]*Gyy)
            blk[4*M:5*M, :] += Qxy[:, None]*Gxz + Qyy[:, None]*Gyz + Qzz[:, None]*Gzy
            blk[5*M:6*M, :] += -(dQzz[:, None]*Uy + (1j*kxd*Qzz)[:, None]*Ux) + 2.0*Qzz[:, None]*Gzz
            A_F[i_n * M6:(i_n + 1) * M6, i_k * M6:(i_k + 1) * M6] = blk

    return A_F, modes, grads_list, Q_eff, Uhat, c_wave
