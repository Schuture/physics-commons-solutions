#!/usr/bin/env python3
"""
Full 5-component Landau-de Gennes (Q_ij, P, phi) verification of the bulk
macroscopic-pitch transverse polar-twisted nematic (N_PT) phase — relaxing
the hard |n|=1 constraint and explicitly allowing full biaxiality B_Q and
order-parameter variation S(r) — with unconditionally coercive gradient energy:

  f_QP = A/2 Tr(Q^2) + B/3 Tr(Q^3) + C/4 (Tr Q^2)^2
         + L1/2 |grad Q|^2 + L2/2 |div Q|^2
         + mu/2 |P|^2 + g1/2 P^T Q P + nu/4 |P|^4 + kap/2 |grad P|^2
         - gamma P . (div Q) + 1/(2 eps) rho psi

where rho = -div P and (-grad^2 + Lambda_D^{-2}) psi = rho on periodic domain.

Also includes a brief companion verification of Construction 2 (longitudinal
N_F with K22_eff < 0 stabilized by +1/2 C2 |grad^2 n|^2).
"""

import json
import os
import time
import numpy as np
from scipy.optimize import minimize

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

# Orthonormal basis for 3x3 symmetric traceless tensors Q (5 components q_0..q_4)
# so that Tr(Q_a Q_b) = delta_{ab} => Tr(Q^2) = sum_a q_a^2!
E_BASIS = np.array([
    [[1/np.sqrt(2), 0, 0], [0, -1/np.sqrt(2), 0], [0, 0, 0]],
    [[1/np.sqrt(6), 0, 0], [0, 1/np.sqrt(6), 0], [0, 0, -2/np.sqrt(6)]],
    [[0, 1/np.sqrt(2), 0], [1/np.sqrt(2), 0, 0], [0, 0, 0]],
    [[0, 0, 1/np.sqrt(2)], [0, 0, 0], [1/np.sqrt(2), 0, 0]],
    [[0, 0, 0], [0, 0, 1/np.sqrt(2)], [0, 1/np.sqrt(2), 0]],
], dtype=float)  # (5, 3, 3)

# Verify orthonormality
assert np.allclose(np.einsum('aij,bij->ab', E_BASIS, E_BASIS), np.eye(5), atol=1e-15)
assert np.allclose(np.einsum('aii->a', E_BASIS), 0.0, atol=1e-15)


def qvec_to_Q(qv):
    """qv shape (..., 5) -> Q shape (..., 3, 3)."""
    return np.einsum('...a,aij->...ij', qv, E_BASIS)


def Q_to_qvec(Q):
    """Q shape (..., 3, 3) -> qv shape (..., 5)."""
    return np.einsum('...ij,aij->...a', Q, E_BASIS)


def eval_QP_periodic(qv, P, L, axis_id, params):
    """
    Evaluate average free energy density and exact analytic gradients w.r.t.
    (qv, P, L) for a 1D periodic field along axis_id in {0, 2}.
    """
    N = qv.shape[0]
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=L / N)

    def d1(arr):
        ah = np.fft.fft(arr, axis=0)
        kd = k.reshape((N,) + (1,) * (arr.ndim - 1))
        return np.fft.ifft(1j * kd * ah, axis=0).real

    Q = qvec_to_Q(qv)                      # (N, 3, 3)
    dQ_da = d1(Q)                          # derivative along axis_id
    dP_da = d1(P)                          # derivative along axis_id

    divQ = dQ_da[..., axis_id, :]          # (N, 3): (div Q)_i = d_j Q_{ij}
    divP = dP_da[..., axis_id]             # (N,)

    Q2 = np.einsum('nij,njk->nik', Q, Q)
    trQ2 = np.einsum('nii->n', Q2)
    trQ3 = np.einsum('nij,nji->n', Q2, Q)
    P2 = np.sum(P * P, axis=-1)
    PQ = np.einsum('ni,nij->nj', P, Q)
    PQP = np.sum(P * PQ, axis=-1)

    A, B, C = params['A'], params['B'], params['C']
    L1, L2 = params['L1'], params['L2']
    mu, g1, nu, kap, gam = params['mu'], params['g1'], params['nu'], params['kap'], params['gamma']
    eps = params.get('eps', None)
    invL2 = params.get('inv_lamD2', 0.0)

    f_loc = (0.5 * A * trQ2 + (B / 3.0) * trQ3 + 0.25 * C * trQ2**2
             + 0.5 * L1 * np.sum(dQ_da * dQ_da, axis=(-2, -1))
             + 0.5 * L2 * np.sum(divQ * divQ, axis=-1)
             + 0.5 * mu * P2 + 0.5 * g1 * PQP + 0.25 * nu * P2**2
             + 0.5 * kap * np.sum(dP_da * dP_da, axis=-1)
             - gam * np.sum(P * divQ, axis=-1))
    f_avg = float(np.mean(f_loc))

    # Gradients w.r.t. Q (symmetric traceless projection done via E_BASIS contraction!)
    g_Q_loc = (A * Q + B * Q2 + C * trQ2[:, None, None] * Q
               + 0.5 * g1 * np.einsum('ni,nj->nij', P, P))
    # Adjoint of L1/2 |dQ|^2: -L1 d^2 Q
    d2Q = d1(dQ_da)
    g_Q = g_Q_loc - L1 * d2Q
    # Adjoint of L2/2 |divQ|^2 - gam P.divQ:
    # g_divQ_i = L2 divQ_i - gam P_i; contributes -d_j g_divQ_i symmetrized (with j = axis_id)
    g_divQ = L2 * divQ - gam * P
    dg_divQ = d1(g_divQ)                   # (N, 3)
    # In symmetric Q contraction: Q_{ij} * (-d_a g_divQ_i) for j=a
    g_Q_div = np.zeros_like(Q)
    g_Q_div[..., axis_id, :] -= 0.5 * dg_divQ
    g_Q_div[..., :, axis_id] -= 0.5 * dg_divQ
    g_Q += g_Q_div
    g_qv = Q_to_qvec(g_Q) / N

    # Gradient w.r.t. P
    d2P = d1(dP_da)
    g_P = mu * P + g1 * PQ + nu * P2[:, None] * P - kap * d2P - gam * divQ

    # Electrostatics
    grad_L_elec = 0.0
    if eps is not None and not np.isinf(eps):
        rho = -divP
        rho_h = np.fft.fft(rho)
        denom = k * k + invL2
        denom_s = np.where(denom == 0.0, 1.0, denom)
        psi_h = np.where(denom == 0.0, 0.0, rho_h / denom_s)
        psi = np.fft.ifft(psi_h).real
        f_avg += 0.5 / eps * float(np.mean(rho * psi))
        g_P[..., axis_id] += (1.0 / eps) * d1(psi)
        Ph_ax = np.fft.fft(P[..., axis_id])
        drho_dL = (1j * k / L) * Ph_ax
        ddenom_dL = -2.0 * k * k / L
        num_t = 2.0 * np.real(np.conj(rho_h) * drho_dL) * np.where(denom == 0.0, 0.0, 1.0 / denom_s)
        den_t = -(np.abs(psi_h)**2) * ddenom_dL
        grad_L_elec = 0.5 / eps * float(np.sum(num_t + den_t)) / (N * N)

    g_P = g_P / N
    # Exact d f / d L (holding qv, P fixed as functions of u in [0,1))
    # All gradient terms are quadratic in d/dL except -gam P.divQ which is linear in d/dL!
    g_L = grad_L_elec + float(np.mean(
        -L1 * np.sum(dQ_da * dQ_da, axis=(-2, -1)) / L
        - L2 * np.sum(divQ * divQ, axis=-1) / L
        - kap * np.sum(dP_da * dP_da, axis=-1) / L
        + gam * np.sum(P * divQ, axis=-1) / L
    ))
    return f_avg, g_qv, g_P, g_L


def helicoidal_QP_ansatz(params):
    """Exact 5-parameter helicoidal biaxial polar-twisted ansatz (constant S, B_Q, P0, theta, q)."""
    def make_fields(vars_, Nz=4):
        S, BQ, th, P0, q = vars_
        # Use z in [0, p) with 4 points (exact since all products are constant in z!)
        # Actually compute directly at z = 0 using screw symmetry!
        p = 2.0 * np.pi / max(abs(q), 1e-8)
        z = np.linspace(0, p, Nz, endpoint=False)
        s, c = np.sin(th), np.cos(th)
        cq, sq = np.cos(q * z), np.sin(q * z)
        n = np.stack([s * cq, s * sq, np.full(Nz, c)], axis=-1)
        b = np.stack([sq, -cq, np.zeros(Nz)], axis=-1)
        cv = np.stack([c * cq, c * sq, np.full(Nz, -s)], axis=-1)
        Q = (S * (n[..., :, None] * n[..., None, :] - np.eye(3) / 3.0)
             + BQ * (b[..., :, None] * b[..., None, :] - cv[..., :, None] * cv[..., None, :]))
        P = P0 * b
        return Q_to_qvec(Q), P, p

    # Note: Nz=8 gives exact spectral derivative for e^{±iqz} and e^{±2iqz}!
    def f_ans(vars_):
        S, BQ, th, P0, q = vars_
        qv, P, p = make_fields(vars_, Nz=8)
        f, _, _, _ = eval_QP_periodic(qv, P, p, 2, params)
        return f

    # Multi-start optimize (allow both signs of q!)
    best = None
    for q0 in [-0.2, -0.05, 0.05, 0.2]:
        for th0 in [0.4, 0.7]:
            res = minimize(f_ans, [0.8, -0.15, th0, 1.0, q0],
                           bounds=[(0.05, 3.0), (-1.5, 1.5), (0.01, np.pi/2 - 0.01), (0.05, 5.0), (-10.0, 10.0)],
                           method='L-BFGS-B', options={'ftol': 1e-15, 'gtol': 1e-12})
            if best is None or res.fun < best.fun:
                best = res
    best = minimize(f_ans, best.x, method='Nelder-Mead', options={'xatol': 1e-14, 'fatol': 1e-16, 'maxiter': 4000})
    S, BQ, th, P0, q = best.x
    return {'S': float(S), 'BQ': float(BQ), 'theta': float(th), 'theta_deg': float(np.degrees(th)),
            'P0': float(P0), 'q': float(q), 'pitch': float(2 * np.pi / abs(q)), 'f': float(best.fun)}


def uniform_QP_states(params):
    """Exact uniform N, N_bF (P perp n), and N_F (P || n) states allowing biaxiality."""
    def f_unif(v, mode):
        S, BQ, P0 = v
        # n = z_hat, b = x_hat, c = y_hat
        Q = np.diag([-S/3 + BQ, -S/3 - BQ, 2*S/3])
        P = np.array([P0, 0.0, 0.0]) if mode == 'NbF' else (np.array([0.0, 0.0, P0]) if mode == 'NF' else np.zeros(3))
        Q2 = Q @ Q
        A, B, C = params['A'], params['B'], params['C']
        mu, g1, nu = params['mu'], params['g1'], params['nu']
        return float(0.5 * A * np.trace(Q2) + (B / 3.0) * np.trace(Q2 @ Q) + 0.25 * C * np.trace(Q2)**2
                     + 0.5 * mu * np.dot(P, P) + 0.5 * g1 * (P @ Q @ P) + 0.25 * nu * np.dot(P, P)**2)

    out = {}
    for mode in ['N', 'NbF', 'NF']:
        bnds = [(0.0, 3.0), (-1.5, 1.5), (0.0, 0.0 if mode == 'N' else 5.0)]
        res = minimize(lambda v: f_unif(v, mode), [0.8, 0.0, 0.0 if mode == 'N' else 1.0],
                       bounds=bnds, method='L-BFGS-B', options={'ftol': 1e-15, 'gtol': 1e-13})
        out[mode] = {'f': float(res.fun), 'S': float(res.x[0]), 'BQ': float(res.x[1]), 'P0': float(res.x[2])}
    return out


def optimize_1d_QP(params, qv_init, P_init, L_init, axis_id, maxiter=1200, L_bounds=None):
    N = qv_init.shape[0]
    x0 = np.concatenate([qv_init.ravel(), P_init.ravel(), [np.log(L_init)]])
    bnds = [(None, None)] * (8 * N) + [(np.log(L_bounds[0]), np.log(L_bounds[1]))] if L_bounds else None

    def obj(x):
        qv = x[:5 * N].reshape(N, 5)
        P = x[5 * N:8 * N].reshape(N, 3)
        L = float(np.exp(x[-1]))
        f, gq, gP, gL = eval_QP_periodic(qv, P, L, axis_id, params)
        return f, np.concatenate([gq.ravel(), gP.ravel(), [gL * L]])

    res = minimize(obj, x0, jac=True, method='L-BFGS-B', bounds=bnds,
                   options={'maxiter': maxiter, 'ftol': 1e-15, 'gtol': 1e-10})
    qv = res.x[:5 * N].reshape(N, 5)
    P = res.x[5 * N:8 * N].reshape(N, 3)
    L = float(np.exp(res.x[-1]))
    f, gq, gP, gL = eval_QP_periodic(qv, P, L, axis_id, params)
    grad_inf = float(max(np.max(np.abs(gq)) * N, np.max(np.abs(gP)) * N))
    return {'f': float(f), 'L': L, 'qv': qv, 'P': P, 'grad_inf': grad_inf, 'nit': int(res.nit)}


def build_bloch_hessian_QP(params, ans, kx, kz, M):
    """
    Exact 8-component (5 Q + 3 P) 3D Bloch-Floquet Hessian around the helicoidal
    biaxial N_PT state (constant S, B_Q, theta, P0, q) with exact electrostatic
    Schur complement!
    """
    A, B, C = params['A'], params['B'], params['C']
    L1, L2 = params['L1'], params['L2']
    mu, g1, nu, kap, gam = params['mu'], params['g1'], params['nu'], params['kap'], params['gamma']
    eps = params.get('eps', None)
    invL2 = params.get('inv_lamD2', 0.0)

    S, BQ, th, P0, q = ans['S'], ans['BQ'], ans['theta'], ans['P0'], ans['q']
    s, c = np.sin(th), np.cos(th)

    nm = 2 * M + 1
    dim = 8 * nm
    M_ext = M + 4
    n_ext = 2 * M_ext + 1
    m_ext = np.arange(-M_ext, M_ext + 1)
    offset = M_ext - M

    def smat(sh):
        Sm = np.zeros((n_ext, n_ext), dtype=np.complex128)
        for i in range(n_ext):
            j = i + sh
            if 0 <= j < n_ext:
                Sm[j, i] = 1.0
        return Sm

    Sp, Sm = smat(1), smat(-1)
    Cop = 0.5 * (Sp + Sm)
    Sop = -0.5j * (Sp - Sm)
    Iop = np.eye(n_ext, dtype=np.complex128)
    Zop = np.zeros((n_ext, n_ext), dtype=np.complex128)

    # Base Q0_ij(z) and P0_i(z) multiplication operators on n_ext
    n0 = [s * Cop, s * Sop, c * Iop]
    b0 = [Sop, -Cop, Zop]
    c0 = [c * Cop, c * Sop, -s * Iop]
    P0_op = [P0 * b0[i] for i in range(3)]
    Q0_op = [[Zop.copy() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            Q0_op[i][j] = (S * (n0[i] @ n0[j] - (Iop if i == j else Zop) / 3.0)
                           + BQ * (b0[i] @ b0[j] - c0[i] @ c0[j]))
    trQ0_2_val = (2.0 / 3.0) * S * S + 2.0 * BQ * BQ

    # Use collocation? Even simpler: lab-frame 5-component dQ and 3-component dP directly in Fourier!
    # Wait: because Q0(z) has harmonics 0, ±1, ±2, products Q0 * dQ live in [-M-2, M+2] subset [-M_ext, M_ext]!
    # So lab-frame basis (constant E_BASIS) makes derivative operators purely DIAGONAL!
    E = np.zeros((n_ext, nm), dtype=np.complex128)
    for idx in range(nm):
        E[idx + offset, idx] = 1.0

    # dQ_{ij} as 9*n_ext x dim linear operator, dP_i as 3*n_ext x dim
    dQ_blk = [[np.zeros((n_ext, dim), dtype=np.complex128) for _ in range(3)] for _ in range(3)]
    for a in range(5):
        for i in range(3):
            for j in range(3):
                if E_BASIS[a, i, j] != 0.0:
                    dQ_blk[i][j][:, a * nm:(a + 1) * nm] += E_BASIS[a, i, j] * E
    dP_blk = [np.zeros((n_ext, dim), dtype=np.complex128) for _ in range(3)]
    for i in range(3):
        dP_blk[i][:, (5 + i) * nm:(6 + i) * nm] = E

    Dx = 1j * kx * Iop
    Dy = Zop
    Dz = np.diag(1j * (kz + m_ext * q))
    Dops = [Dx, Dy, Dz]

    H = np.zeros((dim, dim), dtype=np.complex128)

    # 1. Local Q^2, Q^3, (Q^2)^2 terms:
    #    1/2 A Tr(dQ^2) + B Tr(Q0 dQ^2) + 1/2 C trQ0_2 Tr(dQ^2) + C (Tr(Q0 dQ))^2
    tr_dQ2 = np.zeros((dim, dim), dtype=np.complex128)
    tr_Q0_dQ = np.zeros((n_ext, dim), dtype=np.complex128)
    for i in range(3):
        for j in range(3):
            tr_dQ2 += dQ_blk[i][j].conj().T @ dQ_blk[i][j]
            tr_Q0_dQ += Q0_op[i][j] @ dQ_blk[i][j]
    H += 0.5 * (A + C * trQ0_2_val) * tr_dQ2
    H += C * (tr_Q0_dQ.conj().T @ tr_Q0_dQ)
    # B Tr(Q0 dQ dQ):
    for i in range(3):
        for j in range(3):
            for k in range(3):
                H += B * (dQ_blk[i][j].conj().T @ (Q0_op[j][k] @ dQ_blk[k][i]))

    # 2. Gradient Q terms: 1/2 L1 |grad dQ|^2 + 1/2 L2 |div dQ|^2
    div_dQ = [np.zeros((n_ext, dim), dtype=np.complex128) for _ in range(3)]
    for i in range(3):
        for j in range(3):
            div_dQ[i] += Dops[j] @ dQ_blk[i][j]
            for k in range(3):
                dd = Dops[k] @ dQ_blk[i][j]
                H += 0.5 * L1 * (dd.conj().T @ dd)
    for i in range(3):
        H += 0.5 * L2 * (div_dQ[i].conj().T @ div_dQ[i])

    # 3. Local P & Q-P terms:
    #    1/2 mu |dP|^2 + 1/4 nu (2 P0^2 |dP|^2 + 4 (P0.dP)^2) + 1/2 g1 (dP^T Q0 dP + 2 P0^T dQ dP)
    dP2 = sum(dP_blk[i].conj().T @ dP_blk[i] for i in range(3))
    P0_dP = sum(P0_op[i] @ dP_blk[i] for i in range(3))
    H += 0.5 * (mu + nu * P0 * P0) * dP2
    H += nu * (P0_dP.conj().T @ P0_dP)
    for i in range(3):
        for j in range(3):
            H += 0.5 * g1 * (dP_blk[i].conj().T @ (Q0_op[i][j] @ dP_blk[j]))
            P0dQ_j = P0_op[i] @ dQ_blk[i][j]
            H += 0.5 * g1 * (P0dQ_j.conj().T @ dP_blk[j] + dP_blk[j].conj().T @ P0dQ_j)

    # 4. Polarization gradient: 1/2 kap |grad dP|^2
    for i in range(3):
        for k in range(3):
            dd = Dops[k] @ dP_blk[i]
            H += 0.5 * kap * (dd.conj().T @ dd)

    # 5. Flexoelectric: -gamma dP . (div dQ)
    for i in range(3):
        H += -0.5 * gam * (dP_blk[i].conj().T @ div_dQ[i] + div_dQ[i].conj().T @ dP_blk[i])

    # 6. Exact isotropic screened electrostatics: 1/(2 eps) |div dP|^2 / (k^2 + invL2)
    if eps is not None and not np.isinf(eps):
        rho = -sum(Dops[i] @ dP_blk[i] for i in range(3))
        k2 = kx * kx + (kz + m_ext * q)**2
        denom = k2 + invL2
        inv_d = np.where(denom == 0.0, 0.0, 1.0 / np.where(denom == 0.0, 1.0, denom))
        H += (0.5 / eps) * (rho.conj().T @ (inv_d[:, None] * rho))

    return 0.5 * (H + H.conj().T)


def fd_check_QP(params, ans):
    rng = np.random.default_rng(99)
    q = ans['q']
    kx, kz = 0.5 * q, (1.0 / 3.0) * q
    Lx, Lz = 4.0 * np.pi / q, 6.0 * np.pi / q
    Nx, Nz = 16, 48
    x = np.linspace(0, Lx, Nx, endpoint=False)
    z = np.linspace(0, Lz, Nz, endpoint=False)
    X, Z = np.meshgrid(x, z, indexing='ij')
    kx_f = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)[:, None]
    kz_f = 2.0 * np.pi * np.fft.fftfreq(Nz, d=Lz / Nz)[None, :]

    def dx(f):
        kd = kx_f.reshape((Nx, 1) + (1,) * (f.ndim - 2))
        return np.fft.ifftn(1j * kd * np.fft.fftn(f, axes=(0, 1)), axes=(0, 1)).real
    def dz(f):
        kd = kz_f.reshape((1, Nz) + (1,) * (f.ndim - 2))
        return np.fft.ifftn(1j * kd * np.fft.fftn(f, axes=(0, 1)), axes=(0, 1)).real

    def F2D(qv, P):
        Q = qvec_to_Q(qv)
        dQx, dQz = dx(Q), dz(Q)
        dPx, dPz = dx(P), dz(P)
        divQ = dQx[..., 0, :] + dQz[..., 2, :]
        divP = dPx[..., 0] + dPz[..., 2]
        Q2 = np.einsum('...ij,...jk->...ik', Q, Q)
        trQ2 = np.einsum('...ii->...', Q2)
        trQ3 = np.einsum('...ij,...ji->...', Q2, Q)
        P2 = np.sum(P * P, axis=-1)
        PQP = np.einsum('...i,...ij,...j->...', P, Q, P)
        f = (0.5 * params['A'] * trQ2 + (params['B'] / 3.0) * trQ3 + 0.25 * params['C'] * trQ2**2
             + 0.5 * params['L1'] * (np.sum(dQx * dQx, axis=(-2, -1)) + np.sum(dQz * dQz, axis=(-2, -1)))
             + 0.5 * params['L2'] * np.sum(divQ * divQ, axis=-1)
             + 0.5 * params['mu'] * P2 + 0.5 * params['g1'] * PQP + 0.25 * params['nu'] * P2**2
             + 0.5 * params['kap'] * (np.sum(dPx * dPx, axis=-1) + np.sum(dPz * dPz, axis=-1))
             - params['gamma'] * np.sum(P * divQ, axis=-1))
        favg = float(np.mean(f))
        if params.get('eps', None) is not None and not np.isinf(params['eps']):
            rho = -divP
            denom = kx_f**2 + kz_f**2 + params.get('inv_lamD2', 0.0)
            ds = np.where(denom == 0, 1.0, denom)
            psi_h = np.where(denom == 0, 0.0, np.fft.fftn(rho) / ds)
            favg += 0.5 / params['eps'] * float(np.mean(rho * np.fft.ifftn(psi_h).real))
        return favg

    S, BQ, th, P0 = ans['S'], ans['BQ'], ans['theta'], ans['P0']
    s, c = np.sin(th), np.cos(th)
    cq, sq = np.cos(q * Z), np.sin(q * Z)
    n0 = np.stack([s * cq, s * sq, np.full_like(Z, c)], axis=-1)
    b0 = np.stack([sq, -cq, np.zeros_like(Z)], axis=-1)
    c0 = np.stack([c * cq, c * sq, np.full_like(Z, -s)], axis=-1)
    Q0 = S * (n0[..., :, None] * n0[..., None, :] - np.eye(3) / 3.0) + BQ * (b0[..., :, None] * b0[..., None, :] - c0[..., :, None] * c0[..., None, :])
    qv0 = Q_to_qvec(Q0)
    P0v = P0 * b0

    M = 6
    nm = 2 * M + 1
    u = np.zeros(8 * nm, dtype=np.complex128)
    for j in range(8):
        for m in [-1, 0, 1]:
            u[j * nm + (m + M)] = rng.normal() + 1j * rng.normal()
    dqv = np.zeros((Nx, Nz, 5))
    dP = np.zeros((Nx, Nz, 3))
    for j in range(8):
        val = np.zeros((Nx, Nz), dtype=np.complex128)
        for m in range(-M, M + 1):
            val += u[j * nm + (m + M)] * np.exp(1j * (kx * X + (kz + m * q) * Z))
        if j < 5:
            dqv[..., j] = 2.0 * val.real
        else:
            dP[..., j - 5] = 2.0 * val.real

    f0 = F2D(qv0, P0v)
    ep = 1e-4
    fp1, fm1 = F2D(qv0 + ep * dqv, P0v + ep * dP), F2D(qv0 - ep * dqv, P0v - ep * dP)
    fp2, fm2 = F2D(qv0 + 2 * ep * dqv, P0v + 2 * ep * dP), F2D(qv0 - 2 * ep * dqv, P0v - 2 * ep * dP)
    d1 = (fp1 - fm1) / (2 * ep)
    d2_fd = 0.5 * (-fp2 + 16 * fp1 - 30 * f0 + 16 * fm1 - fm2) / (12 * ep * ep)
    H = build_bloch_hessian_QP(params, ans, kx, kz, M)
    d2_bl = 2.0 * float(np.real(u.conj() @ H @ u))
    rel = abs(d2_fd - d2_bl) / max(1.0, abs(d2_bl))
    assert abs(d1) < 1e-8 and rel < 1e-6, f"QP FD mismatch: d1={d1}, fd={d2_fd}, bl={d2_bl}, rel={rel}"
    print(f"  QP FD vs Bloch check: |d1|={abs(d1):.2e}, d2_fd={d2_fd:.10f}, d2_bl={d2_bl:.10f}, rel_err={rel:.2e}")
    return float(rel)


def check_construction2():
    """Brief exact + 3D stability check for Construction 2: K22_eff < 0 + C2 |grad^2 n|^2."""
    print("\n=== Construction 2: Longitudinal N_F with K22_eff < 0 + C2 |grad^2 n|^2 ===")
    # Parameters: K1=1, K2_eff=-0.04, K3=1, C2=1 => q* = sqrt(0.04/2) = sqrt(0.02) = 0.141421, p* = 44.43
    K1, K2e, K3, C2 = 1.0, -0.04, 1.0, 1.0
    q = np.sqrt(-K2e / (2.0 * C2))
    f_star = -K2e**2 / (8.0 * C2)
    # 3D harmonic stability around n0(z) = (cos qz, sin qz, 0) in co-rotating frame:
    # n = cos(alpha) (cos(qz+beta), sin(qz+beta), 0) + sin(alpha) z_hat
    # Let alpha(r) = out-of-plane tilt, beta(r) = in-plane phase twist!
    # Check 2nd variation for mode e^{i(kp x + kz z)} (with Fourier harmonics m in [-M, M]):
    M = 12
    nm = 2 * M + 1
    m = np.arange(-M, M + 1)
    M_ext = M + 3
    n_ext = 2 * M_ext + 1
    m_ext = np.arange(-M_ext, M_ext + 1)
    off = M_ext - M

    def eig_min(kp, kz):
        Sm_p = np.eye(n_ext, k=-1, dtype=np.complex128)
        Sm_m = np.eye(n_ext, k=1, dtype=np.complex128)
        Cop = 0.5 * (Sm_p + Sm_m)
        Sop = -0.5j * (Sm_p - Sm_m)
        Iop = np.eye(n_ext, dtype=np.complex128)
        E = np.zeros((n_ext, nm), dtype=np.complex128)
        for idx in range(nm):
            E[idx + off, idx] = 1.0
        dim = 2 * nm
        # dn = beta * b0 + alpha * z_hat, where b0 = (-sin qz, cos qz, 0), n0 = (cos qz, sin qz, 0)
        n0 = [Cop, Sop, np.zeros_like(Iop)]
        b0 = [-Sop, Cop, np.zeros_like(Iop)]
        z0 = [np.zeros_like(Iop), np.zeros_like(Iop), Iop]
        dn = [np.zeros((n_ext, dim), dtype=np.complex128) for _ in range(3)]
        for i in range(3):
            dn[i][:, :nm] = b0[i] @ E
            dn[i][:, nm:] = z0[i] @ E
        Dx = 1j * kp * Iop
        Dz = np.diag(1j * (kz + m_ext * q))
        div_dn = Dx @ dn[0] + Dz @ dn[2]
        curl_dn = [-Dz @ dn[1], Dz @ dn[0] - Dx @ dn[2], Dx @ dn[1]]
        cn0 = [-q * Cop, -q * Sop, np.zeros_like(Iop)]
        T1 = sum(n0[i] @ curl_dn[i] + cn0[i] @ dn[i] for i in range(3))
        B1 = [n0[1] @ curl_dn[2] - n0[2] @ curl_dn[1] + cn0[2] @ dn[1] - cn0[1] @ dn[2],
              n0[2] @ curl_dn[0] - n0[0] @ curl_dn[2] + cn0[0] @ dn[2] - cn0[2] @ dn[0],
              n0[0] @ curl_dn[1] - n0[1] @ curl_dn[0] + cn0[1] @ dn[0] - cn0[0] @ dn[1]]
        # Wait: B0 = 0! T0 = -q!
        # n2 = -1/2 (beta^2 + alpha^2) n0
        dn_H_dn = sum(dn[i].conj().T @ dn[i] for i in range(3))
        dn_curl = sum(dn[i].conj().T @ curl_dn[i] for i in range(3))
        H = (0.5 * K1 * (div_dn.conj().T @ div_dn)
             + 0.5 * K2e * (T1.conj().T @ T1)
             + K2e * (-q) * (0.5 * (dn_curl + dn_curl.conj().T) - (-q) * dn_H_dn)
             + 0.5 * K3 * sum(B1[i].conj().T @ B1[i] for i in range(3)))
        # +1/2 C2 |laplacian n|^2: lap_n0 = -q^2 n0, lap_n2 = -1/2 lap(|dn|^2) n0 - 1/2 |dn|^2 lap(n0)
        # => lap_n0 . lap_n2 = -q^2 * n0 . lap_n2 -> integrate by parts:
        # int |lap n|^2 = int [ |lap n0|^2 + 2 lap n0 . lap n1 + |lap n1|^2 + 2 lap n0 . lap n2 ]
        # int lap n0 . lap n2 = int (lap^2 n0) . n2 = q^4 int n0 . (-1/2 |dn|^2 n0) = -1/2 q^4 int |dn|^2!
        lap = Dx @ Dx + Dz @ Dz
        lap_dn = [lap @ dn[i] for i in range(3)]
        H += 0.5 * C2 * (sum(lap_dn[i].conj().T @ lap_dn[i] for i in range(3)) - (q**4) * dn_H_dn)
        H = 0.5 * (H + H.conj().T)
        return float(np.linalg.eigvalsh(H)[0])

    ev0 = eig_min(0.0, 0.0)
    kps = np.concatenate([[0.0], np.logspace(-2, 1.0, 12) * q])
    kzs = np.concatenate([[0.0], np.logspace(-2, 1.0, 12) * q])
    mv = min(eig_min(kp, kz) for kp in kps for kz in kzs if not (kp == 0.0 and kz == 0.0))
    ev_kz = eig_min(0.0, 1e-2 * q)
    print(f"  q*={q:.6f}, p*={2*np.pi/q:.3f}, f*={f_star:.6f}, Goldstone(0,0)={ev0:.2e}, "
          f"min_nonzero={mv:.3e}, eval(0,0.01q)={ev_kz:.3e}")
    return {'K1': K1, 'K2_eff': K2e, 'K3': K3, 'C2': C2, 'q_star': float(q),
            'pitch': float(2*np.pi/q), 'f_star': float(f_star),
            'goldstone_eval0': ev0, 'min_nonzero_eval': mv, 'eval_at_0p01q': ev_kz}


def main():
    t0 = time.time()
    # Globally coercive isotropic gradient energy L2 = L31 = 0!
    # Pure-Q minimum: A=-1, B=-1, C=1 => S0 ~ 1.43 (let's check exact!)
    # g1 = +0.8 > 0 favors P perp n (mu_perp = mu - g1*S/3 < 0, mu_par = mu + 2*g1*S/3 > 0!)
    # Weak gamma = -0.08 gives positive q* and macroscopic pitch!
    params = dict(A=-1.0, B=-1.0, C=1.0, L1=1.0, L2=0.0,
                  mu=-0.6, g1=1.0, nu=1.0, kap=1.0, gamma=-0.08,
                  eps=1.0, inv_lamD2=0.0)

    print("=== [1] Uniform states vs Helicoidal Biaxial (Q, P, phi) N_PT ===")
    unif = uniform_QP_states(params)
    for k, v in unif.items():
        print(f"  Uniform {k:4s}: f={v['f']:.10f}, S={v['S']:.5f}, BQ={v['BQ']:.5f}, P0={v['P0']:.5f}")
    ans = helicoidal_QP_ansatz(params)
    print(f"  Helicoidal N_PT: f={ans['f']:.10f}, dF(vs NbF)={ans['f']-unif['NbF']['f']:+.3e}, "
          f"S={ans['S']:.5f}, BQ={ans['BQ']:.5f}, theta={ans['theta_deg']:.3f} deg, "
          f"P0={ans['P0']:.5f}, q={ans['q']:.6f}, pitch={ans['pitch']:.2f}")

    print("\n=== [2] Full 8-component (Q, P, phi) Lab-Frame FD vs Bloch Check ===")
    fd_err = fd_check_QP(params, ans)

    print("\n=== [3] Full 8-component 3D Bloch-Floquet Stability Sweep ===")
    q = ans['q']
    H0 = build_bloch_hessian_QP(params, ans, 0.0, 0.0, 12)
    ev0 = np.linalg.eigvalsh(H0)[:4]
    print(f"  k=(0,0) lowest 4 evals: {ev0}")
    kps = np.unique(np.concatenate([[0.0], np.logspace(-2, 1.3, 12) * q, np.array([0.1, 0.3, 0.7, 1.0, 2.0]) * q]))
    kzs = np.unique(np.concatenate([[0.0], np.logspace(-2, 1.3, 12) * q, np.linspace(0, 1, 9) * q]))
    mv = np.inf
    mloc = (0.0, 0.0)
    for kp in kps:
        for kz in kzs:
            if kp == 0.0 and kz == 0.0:
                continue
            ev = float(np.linalg.eigvalsh(build_bloch_hessian_QP(params, ans, kp, kz, 10))[0])
            if ev < mv:
                mv = ev
                mloc = (float(kp / q), float(kz / q))
    ev_50 = float(np.linalg.eigvalsh(build_bloch_hessian_QP(params, ans, 50 * q, 0.0, 12))[0])
    ev_kz = float(np.linalg.eigvalsh(build_bloch_hessian_QP(params, ans, 0.0, 1e-2 * q, 4))[0])
    print(f"  min nonzero eval = {mv:.6e} at (kp/q, kz/q) = {mloc}, eval(0,0.01q)={ev_kz:.3e}, eval_folded(50q,0)={ev_50:.3e}")

    # M convergence table for 8-comp Bloch
    m_conv = []
    for M in [4, 8, 12, 16, 20]:
        ev_pt = float(np.linalg.eigvalsh(build_bloch_hessian_QP(params, ans, mloc[0] * q, mloc[1] * q, M))[0])
        ev_1 = float(np.linalg.eigvalsh(build_bloch_hessian_QP(params, ans, 1.0 * q, 0.5 * q, M))[0])
        m_conv.append({'M': M, 'eval_minloc': ev_pt, 'eval_1_0p5': ev_1})
        print(f"    M={M:2d}: minloc={ev_pt:.10e}, (1.0,0.5)={ev_1:.10e}")

    print("\n=== [4] Unrestricted 8-component 1D Periodic Minimization & Grid Convergence ===")
    conv_1d = []
    comp_1d = {}
    for Nz in [16, 32, 64, 128]:
        ang = 2.0 * np.pi * np.linspace(0, 1.0, Nz, endpoint=False)
        s, c = np.sin(ans['theta']), np.cos(ans['theta'])
        n = np.stack([s * np.cos(ang), s * np.sin(ang), np.full(Nz, c)], axis=-1)
        b = np.stack([np.sin(ang), -np.cos(ang), np.zeros(Nz)], axis=-1)
        cv = np.stack([c * np.cos(ang), c * np.sin(ang), np.full(Nz, -s)], axis=-1)
        Q = (ans['S'] * (n[..., :, None] * n[..., None, :] - np.eye(3) / 3.0)
             + ans['BQ'] * (b[..., :, None] * b[..., None, :] - cv[..., :, None] * cv[..., None, :]))
        r_pt = optimize_1d_QP(params, Q_to_qvec(Q), ans['P0'] * b, ans['pitch'], axis_id=2,
                              L_bounds=(0.2 * ans['pitch'], 5.0 * ans['pitch']))
        row = {
            'Nz': Nz, 'f_NPT': r_pt['f'], 'dF_vs_ans': r_pt['f'] - ans['f'],
            'L': r_pt['L'], 'grad_inf': r_pt['grad_inf'],
            'max_Pz': float(np.max(np.abs(r_pt['P'][..., 2]))),
        }
        conv_1d.append(row)
        print(f"  Nz={Nz:3d}: f={r_pt['f']:.10f}, |f-f_ans|={abs(row['dF_vs_ans']):.2e}, L={r_pt['L']:.3f}, max|Pz|={row['max_Pz']:.2e}")

    # Unrestricted 1D N_SB (along z) and N_S (along x) at Nz = 64
    Nz = 64
    ang = 2.0 * np.pi * np.linspace(0, 1.0, Nz, endpoint=False)
    for cname, ax_id in [('NSB_1D_z', 2), ('NS_1D_x', 0)]:
        best_c = {'f': 1e9}
        for L_fac in [0.2, 0.5, 1.0, 2.0]:
            th_a = 0.5 * np.sin(ang)
            n = np.stack([np.sin(th_a), np.zeros(Nz), np.cos(th_a)], axis=-1)
            Q = ans['S'] * (n[..., :, None] * n[..., None, :] - np.eye(3) / 3.0)
            P = np.stack([np.tanh(3.0 * np.cos(ang)) * ans['P0'], np.zeros(Nz), np.zeros(Nz)], axis=-1) if ax_id == 2 \
                else np.stack([np.zeros(Nz), np.zeros(Nz), np.tanh(3.0 * np.cos(ang)) * ans['P0']], axis=-1)
            r = optimize_1d_QP(params, Q_to_qvec(Q), P, L_fac * ans['pitch'], axis_id=ax_id,
                               maxiter=800, L_bounds=(2.0, 8.0 * ans['pitch']))
            if r['f'] < best_c['f']:
                best_c = {'f': r['f'], 'L': r['L'], 'grad_inf': r['grad_inf'], 'dF_vs_NPT': r['f'] - ans['f']}
        comp_1d[cname] = best_c
        print(f"  {cname:10s}: f={best_c['f']:.10f}, dF(vs N_PT)={best_c['dF_vs_NPT']:+.3e}, L={best_c['L']:.3f}")

    # Test pitch scaling with gamma (macroscopic!)
    gamma_scan = []
    for gv in [-0.16, -0.08, -0.04, -0.02]:
        pg = dict(params, gamma=gv)
        ag = helicoidal_QP_ansatz(pg)
        gamma_scan.append({'gamma': gv, 'pitch': ag['pitch'], 'theta_deg': ag['theta_deg'], 'S': ag['S'], 'BQ': ag['BQ'], 'P0': ag['P0'], 'f': ag['f']})
        print(f"  gamma={gv:.2f}: pitch={ag['pitch']:7.2f}, theta={ag['theta_deg']:.2f} deg, S={ag['S']:.4f}, BQ={ag['BQ']:.4f}, P0={ag['P0']:.4f}")

    c2 = check_construction2()

    out = {
        'params': params,
        'uniform': unif,
        'helicoidal_NPT': ans,
        'fd_rel_err': fd_err,
        'goldstone_evals0': [float(v) for v in ev0],
        'min_nonzero_eval': float(mv),
        'min_loc_over_q': list(mloc),
        'eval_at_0p01q': ev_kz,
        'eval_at_50q': ev_50,
        'M_conv': m_conv,
        'conv_1d': conv_1d,
        'comp_1d': comp_1d,
        'gamma_scan': gamma_scan,
        'construction2': c2,
        'elapsed_s': float(time.time() - t0),
    }
    out_path = os.path.join(OUT_DIR, "qtensor_check_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
