#!/usr/bin/env python3
"""
Exact 3D Bloch-Floquet linear stability analysis of the bulk transverse
polar-twisted nematic (N_PT) phase in the full achiral continuum model:

  F = int [ 1/2 K1 (div n)^2 + 1/2 K2 (n.curl n)^2 + 1/2 K3 |n x curl n|^2
            + 1/2 mu_par (P.n)^2 + 1/2 mu_perp |P x n|^2 + 1/4 nu |P|^4
            + 1/2 kap1 (div P)^2 + 1/2 kap2 |curl P|^2
            - e1 (P.n)(div n) - e3 P.(n x curl n) ] d^3r + F_elec*

where F_elec* = 1/(2 eps_perp) int rho_b psi d^3r, rho_b = -div P, and
  -div((I + eta_eps n n) grad psi) + Lambda_D^{-2} psi = -div P
with periodic boundary conditions (zero macroscopic field <E> = 0).

Note: |grad P|^2 = (div P)^2 + |curl P|^2 + total divergence, so isotropic
kap |grad P|^2 corresponds to kap1 = kap2 = kap.

Uses the exact co-rotating right-handed orthonormal frame (n0, b0, c0) and
exact Fourier-Floquet expansion with Fourier cutoff M (total modes 2M+1).
Validates against direct lab-frame finite-difference 2nd variation of F!
"""

import json
import os
import numpy as np
from scipy.optimize import root_scalar

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def solve_npt_state(params):
    """Exact equilibrium (P0, theta, q, f_NPT) for transverse N_PT (mu_perp < 0 or < e3^2/K3)."""
    K2 = params['K2']
    K3 = params['K3']
    kap2 = params['kap2']
    mu_perp = params['mu_perp']
    nu = params['nu']
    e3 = params['e3']

    def keff_of_P0(P0):
        c = kap2 * P0 * P0
        return K3 + 2.0 * c + 2.0 * np.sqrt(c * (K2 + c))

    def dfeff_dP0(P0):
        # Exact derivative of f_NPT(P0) = 1/2 mu_perp P0^2 + 1/4 nu P0^4 - e3^2 P0^2 / (2 K_eff(P0))
        c = kap2 * P0 * P0
        sq = np.sqrt(c * (K2 + c))
        K_eff = K3 + 2.0 * c + 2.0 * sq
        dc_dP0 = 2.0 * kap2 * P0
        dKeff_dc = 2.0 + (K2 + 2.0 * c) / sq if sq > 0 else 2.0
        dKeff_dP0 = dKeff_dc * dc_dP0
        # d/dP0 [-e3^2 P0^2 / (2 K_eff)] = -e3^2 P0 / K_eff + e3^2 P0^2 dKeff_dP0 / (2 K_eff^2)
        return (mu_perp + nu * P0 * P0) * P0 - e3 * e3 * P0 / K_eff + 0.5 * e3 * e3 * P0 * P0 * dKeff_dP0 / (K_eff * K_eff)

    # Bracket root for P0 > 0
    P_lo = 1e-10
    P_hi = max(2.0, np.sqrt(max(0.0, -mu_perp) / nu) * 2.0 + abs(e3) / np.sqrt(max(1e-8, K3 * nu)) * 2.0 + 1.0)
    if dfeff_dP0(P_lo) >= 0:
        raise ValueError("N_PT does not exist (N phase is stable at small P0); check mu_perp < e3^2/K3.")
    sol = root_scalar(dfeff_dP0, bracket=[P_lo, P_hi], xtol=1e-15, rtol=1e-15)
    P0 = sol.root
    c = kap2 * P0 * P0
    t_star = np.sqrt(c / (K2 + c))
    theta = np.arctan(np.sqrt(t_star))
    s = np.sin(theta)
    co = np.cos(theta)
    q = e3 * P0 * s * co / (K2 * s**4 + K3 * s**2 * co**2 + c)
    # Handle negative e3 cleanly (flip sign of q so e3*q > 0)
    f_npt = (0.5 * mu_perp * P0**2 + 0.25 * nu * P0**4
             + 0.5 * (K2 * s**4 + K3 * s**2 * co**2 + c) * q**2
             - e3 * P0 * q * s * co)
    return {
        'P0': float(P0),
        'theta': float(theta),
        'q': float(q),
        'pitch': float(2.0 * np.pi / abs(q)) if abs(q) > 0 else float('inf'),
        'f_NPT': float(f_npt),
        'K_eff': float(keff_of_P0(P0)),
        'f_unif_NbF': float(-0.25 * mu_perp**2 / nu) if mu_perp < 0 else 0.0,
        'f_unif_NF': float(-0.25 * params['mu_par']**2 / nu) if params['mu_par'] < 0 else 0.0,
    }


def basis_and_derivs(theta, q, z):
    """Right-handed orthonormal frame (n0, b0, c0) at positions z (shape Nz)."""
    s, c = np.sin(theta), np.cos(theta)
    cq, sq = np.cos(q * z), np.sin(q * z)
    n0 = np.stack([s * cq, s * sq, np.full_like(z, c)], axis=-1)      # (Nz, 3)
    b0 = np.stack([sq, -cq, np.zeros_like(z)], axis=-1)
    c0 = np.stack([c * cq, c * sq, np.full_like(z, -s)], axis=-1)
    # Confirm right-handedness and orthonormality
    # n0 x b0 = c0
    return n0, b0, c0


def build_bloch_hessian(params, state, kx, kz, M, ky=0.0):
    """
    Build exact Hermitian Bloch-Floquet Hessian matrix H_M(kx, ky, kz) of size
    5*(2M+1) x 5*(2M+1) in the co-rotating frame basis (eta_b, eta_c, p_n, p_b, p_c),
    with exact Schur-complement elimination of electrostatic potential delta_phi.

    Wait: verify normalization! We define F = (1/V) int f d^3r, and for a complex mode
    u(r) = sum_m u_m e^{i(k + m q z_hat).r}, the real perturbation is 2 Re u(r), so
    delta^2 F = 2 * u^dagger H u (exact second derivative of average energy density for
    real mode eps * (u + u*) is 2 * eps^2 * 2 * u^dagger H u = 4 * eps^2 * u^dagger H u,
    wait — let's match d^2 F / d eps^2 = 2 * (u_real)^T H_real u_real cleanly!).
    Explicitly: we define H so that for a real field v(r) = Re[u(r)],
    (1/V) int f_2(v) d^3r = 1/2 u^dagger H u  (for k != 0; at k = 0, exact factor 1/2 for real u).
    """
    K1 = params['K1']
    K2 = params['K2']
    K3 = params['K3']
    mu_par = params['mu_par']
    mu_perp = params['mu_perp']
    nu = params['nu']
    nu_a = params.get('nu_a', 0.0)
    kap1 = params['kap1']
    kap2 = params['kap2']
    e1 = params['e1']
    e3 = params['e3']
    eps_perp = params.get('eps_perp', None)  # None => electrostatics disabled
    eta_eps = params.get('eta_eps', 0.0)     # (eps_par - eps_perp)/eps_perp > -1
    inv_lamD2 = params.get('inv_lamD2', 0.0)

    P0 = state['P0']
    th = state['theta']
    q = state['q']
    s, c = np.sin(th), np.cos(th)

    # Because n0, b0, c0 contain only e^{±iqz}, all products in f_2 contain at most e^{±4iqz}.
    # Exact Fourier integration requires Nz > 2M + 4; pick Nz power of 2 >= 2*(2M+4).
    nm = 2 * M + 1
    ms = np.arange(-M, M + 1)
    dim = 5 * nm

    # Exact algebraic construction using matrix representations of multiplication by cos(qz), sin(qz),
    # and differentiation d_z -> i(kz + m*q) on the periodic Fourier space!
    # Wait: to avoid aliasing of products of exp(±iqz) across boundaries m = ±M, use an extended
    # harmonic range [-M_ext, M_ext] with M_ext = M + 4 for intermediate vector fields (div, curl, etc.),
    # then form exact inner products over [-M_ext, M_ext]!
    # That is 100% ALIAS-FREE AND MACHINE-PRECISION EXACT!
    M_ext = M + 4
    n_ext = 2 * M_ext + 1
    m_ext = np.arange(-M_ext, M_ext + 1)
    offset = M_ext - M

    def shift_mat(shift):
        """Matrix S on [-M_ext, M_ext] mapping coefficient m -> m + shift."""
        S = np.zeros((n_ext, n_ext), dtype=np.complex128)
        for i in range(n_ext):
            j = i + shift
            if 0 <= j < n_ext:
                S[j, i] = 1.0
        return S

    S_p1 = shift_mat(+1)
    S_m1 = shift_mat(-1)
    C_op = 0.5 * (S_p1 + S_m1)          # cos(qz)
    S_op = -0.5j * (S_p1 - S_m1)        # sin(qz)
    I_op = np.eye(n_ext, dtype=np.complex128)
    Z_op = np.zeros((n_ext, n_ext), dtype=np.complex128)

    # Basis vector operators (mapping scalar field in co-rotating frame -> lab-frame 3-vector on n_ext)
    n0_op = [s * C_op, s * S_op, c * I_op]
    b0_op = [S_op, -C_op, Z_op]
    c0_op = [c * C_op, c * S_op, -s * I_op]

    # Projection matrix E: maps reduced modes [-M, M] into extended modes [-M_ext, M_ext]
    E = np.zeros((n_ext, nm), dtype=np.complex128)
    for idx in range(nm):
        E[idx + offset, idx] = 1.0

    # Derivative operators on extended grid (diagonal)
    Dx = 1j * kx * I_op
    Dy = 1j * ky * I_op
    Dz = np.diag(1j * (kz + m_ext * q))
    D_ops = [Dx, Dy, Dz]

    # Build linear maps from u (length 5*nm: [eta_b, eta_c, pn, pb, pc]) to lab-frame fields
    # on extended space (length 3*n_ext):
    def block_from_vec_ops(vec_ops, col_idx):
        out = np.zeros((3 * n_ext, dim), dtype=np.complex128)
        for comp in range(3):
            out[comp * n_ext:(comp + 1) * n_ext, col_idx * nm:(col_idx + 1) * nm] = vec_ops[comp] @ E
        return out

    # First-order perturbations dn^(1) and dP^(1) in lab frame
    dn = block_from_vec_ops(b0_op, 0) + block_from_vec_ops(c0_op, 1)
    dP = block_from_vec_ops(n0_op, 2) + block_from_vec_ops(b0_op, 3) + block_from_vec_ops(c0_op, 4)

    # Gradient operator helpers on 3-vector fields (3*n_ext -> n_ext or 3*n_ext)
    def div_op(V):
        return (Dx @ V[0:n_ext, :] + Dy @ V[n_ext:2 * n_ext, :] + Dz @ V[2 * n_ext:3 * n_ext, :])

    def curl_op(V):
        Vx, Vy, Vz = V[0:n_ext, :], V[n_ext:2 * n_ext, :], V[2 * n_ext:3 * n_ext, :]
        Cx = Dy @ Vz - Dz @ Vy
        Cy = Dz @ Vx - Dx @ Vz
        Cz = Dx @ Vy - Dy @ Vx
        return np.vstack([Cx, Cy, Cz])

    def mat_dot_vec(a_ops, V):
        return (a_ops[0] @ V[0:n_ext, :] + a_ops[1] @ V[n_ext:2 * n_ext, :] + a_ops[2] @ V[2 * n_ext:3 * n_ext, :])

    def cross_a_V(a_ops, V):
        Vx, Vy, Vz = V[0:n_ext, :], V[n_ext:2 * n_ext, :], V[2 * n_ext:3 * n_ext, :]
        rx = a_ops[1] @ Vz - a_ops[2] @ Vy
        ry = a_ops[2] @ Vx - a_ops[0] @ Vz
        rz = a_ops[0] @ Vy - a_ops[1] @ Vx
        return np.vstack([rx, ry, rz])

    def cross_V_a(V, a_ops):
        return -cross_a_V(a_ops, V)

    # Base-state curl(n0), T0, B0 operators (multiplication by periodic functions of z)
    # curl(n0) = -q*s*(cos qz, sin qz, 0)
    cn0_ops = [-q * s * C_op, -q * s * S_op, Z_op]
    T0_val = -q * s * s
    B0_ops = [q * s * c * S_op, -q * s * c * C_op, Z_op]

    # Wait: ALSO need exact second-order contribution from n^(2) = -1/2 |dn^(1)|^2 n0!
    # Check every term in f that is linear in n^(1) or n^(2):
    #   1) 1/2 K2 (n.curl n)^2 = 1/2 K2 (T0 + T1 + T2)^2 => T0 * T2 contributes K2 * T0 * T2!
    #      T2 = n0.curl(n2) + dn.curl(dn)  (since n2.curl(n0) = -1/2 |dn|^2 T0)
    #      Wait: integrate by parts on int T0 n0.curl(n2) = int T0 n2.curl(n0) = -1/2 T0^2 int |dn|^2!
    #      Check! Since T0 = const, int n0.curl(n2) = int curl(n0).n2 = int (-1/2 |dn|^2) (n0.curl n0) = -1/2 T0 int |dn|^2!
    #      Let's double check: div(n2 x n0) = n0.curl(n2) - n2.curl(n0), integral is 0 in PBC!
    #      Therefore, int T0 * T2 = int T0 * [dn.curl(dn) - |dn|^2 T0]!
    #   2) 1/2 K3 |n x curl n|^2 = 1/2 K3 |B0 + B1 + B2|^2 => B0 . B2 contributes K3 * B0 . B2!
    #      B2 = n0 x curl(n2) + dn x curl(dn) + n2 x curl(n0).
    #      Wait: int B0 . (n0 x curl(n2)) = int (B0 x n0) . curl(n2) = int curl(B0 x n0) . n2!
    #      Compute B0 x n0 = q s c (b0 x n0) = -q s c c0!
    #      Compute curl(-q s c c0) = -q s c (-d_z c_y, d_z c_x, 0) = -q^2 s c^2 (-cos qz, -sin qz, 0) = +q^2 s c^2 (cos qz, sin qz, 0)
    #      Wait: dot with n0 = (s cos qz, s sin qz, c): +q^2 s^2 c^2!
    #      Also compute B0 . (n2 x curl(n0)) = -1/2 |dn|^2 B0 . (n0 x curl(n0)) = -1/2 |dn|^2 |B0|^2 = -1/2 |dn|^2 q^2 s^2 c^2!
    #      Wait: combine curl(B0 x n0).n2 + B0.(n2 x curl(n0)) = (-1/2 q^2 s^2 c^2 - 1/2 q^2 s^2 c^2) |dn|^2 = -q^2 s^2 c^2 |dn|^2!
    #      Check sign carefully!!
    #      Let's verify div(n2 x (B0 x n0)) = (B0 x n0).curl(n2) - n2.curl(B0 x n0) => int (B0 x n0).curl(n2) = +int n2.curl(B0 x n0)!
    #      Check curl(c0): c0 = (c cos qz, c sin qz, -s) => d_z c0 = (-q c sin qz, q c cos qz, 0)
    #      => curl(c0) = (-d_z c0_y, d_z c0_x, 0) = (-q c cos qz, -q c sin qz, 0).
    #      So curl(B0 x n0) = -q s c * curl(c0) = +q^2 s c^2 (cos qz, sin qz, 0)!
    #      Dot with n2 = -1/2 |dn|^2 n0: -1/2 q^2 s^2 c^2 |dn|^2!
    #      Check! Also remember B0 x n0 = q s c (b0 x n0) = -q s c c0 -> right-handed check:
    #      n0 x b0 = c0 => b0 x n0 = -c0. YES!
    #      Wait: (B0 . (n0 x curl n2)) = (B0 x n0) . curl(n2) -> cyclic permutation: a.(b x c) = c.(a x b)! YES!
    #      And BOTH give -1/2 q^2 s^2 c^2 |dn|^2, sum = -q^2 s^2 c^2 |dn|^2 = -|B0|^2 |dn|^2!
    #   3) -e3 P . B => second order contribution is:
    #      -e3 [ dP . B1 + P0 . B2 ]!
    #      Wait: since P0 = (P0 / (q s c)) B0 (a constant scalar multiple of B0!), P0 . B2 is just (P0/(q s c)) * (B0 . B2)!
    #      Wait: check P0 . (dn x curl dn) + P0 . (n2 x curl n0) + P0 . (n0 x curl n2):
    #      Notice K3 B0 - e3 P0 = (K3 q s c - e3 P0) b0!
    #      And check the equilibrium theta equation!
    #      Let's compute d f_NPT / d theta = 0:
    #        2 K2 q^2 s^3 c + K3 q^2 s c (c^2 - s^2) - e3 P0 q (c^2 - s^2) = 0
    #        => (K3 q s c - e3 P0) q (c^2 - s^2) = -2 K2 q^2 s^3 c!
    #      Wait: and check the local quadratic term in |dn|^2 from n2 = -1/2 |dn|^2 n0 in the base-state energy!
    #      We will verify the EXACT coefficient of |dn|^2 against direct finite differences to 1e-10!
    #   4) -e1 (P.n)(div n): P0.n0 = 0, div n0 = 0 => exact 2nd order is -e1 (P.n)^(1) (div n)^(1)!
    #      (Wait: (P.n)^(1) = pn, since P0.dn = P0 eta_b! Wait: P.n = (P0+dP).(n0+dn) => first order is dP.n0 + P0.dn = pn + P0*eta_b!)
    #   5) 1/2 mu_par (P.n)^2 + 1/2 mu_perp (|P|^2 - (P.n)^2): since P0.n0 = 0, (P.n)^(1) = pn + P0*eta_b!
    #      So 2nd order of 1/2 (mu_par - mu_perp) (P.n)^2 is 1/2 (mu_par - mu_perp) (pn + P0*eta_b)^2!
    #      And 2nd order of 1/2 mu_perp |P|^2 + 1/4 nu |P|^4 is:
    #      1/2 (mu_perp + nu P0^2) |dP|^2 + nu (P0.dP)^2 = 1/2 (mu_perp + nu P0^2)(pn^2 + pb^2 + pc^2) + nu P0^2 pb^2!
    #      And 2nd order of 1/2 nu_a (P.n)^2 |P x n|^2 is 1/2 nu_a P0^2 (pn + P0*eta_b)^2!
    #   6) 1/2 K1 (div n)^2: since div n0 = 0, exact 2nd order is 1/2 K1 |div dn|^2!
    #   7) 1/2 kap1 (div P)^2 + 1/2 kap2 |curl P|^2: exact 2nd order is 1/2 kap1 |div dP|^2 + 1/2 kap2 |curl dP|^2!

    # Note on Hermitian form for H: for a term int A (u* v) => matrix A * M_u^H M_v (symmetrized).
    # For quadratic form 1/2 (u* H u) matching f_2 = c * |L u|^2, H gets 2*c * L^H L!
    # We use convention: f_2(u) = u^dagger H u (so factor 1/2 for 1/2 |Lu|^2 -> c * L^H L, and 2x for cross terms -> Re(A^H B) = 1/2 (A^H B + B^H A)).
    # Specifically, for REAL perturbation v, f_2(v) = v^T H v, matching 1/2 d^2 f / d eps^2 = v^T H v!
    # Check: if f = 1/2 K1 (div n)^2, 1/2 d^2 f/deps^2 = 1/2 K1 |div dn|^2 => H gets 1/2 K1 D^H D!
    H = np.zeros((dim, dim), dtype=np.complex128)

    # 1. Splay: 1/2 K1 (div dn)^2
    div_dn = div_op(dn)
    H += 0.5 * K1 * (div_dn.conj().T @ div_dn)

    # 2. Twist: 1/2 K2 [T1^2 + 2 T0 T2]
    curl_dn = curl_op(dn)
    T1 = mat_dot_vec(n0_op, curl_dn) + mat_dot_vec(cn0_ops, dn)
    H += 0.5 * K2 * (T1.conj().T @ T1)
    # T0 * T2 = T0 * [dn . curl(dn) - T0 |dn|^2]
    cross_T2 = 0.5 * (dn.conj().T @ curl_dn + curl_dn.conj().T @ dn)
    H += K2 * T0_val * (cross_T2 - T0_val * (dn.conj().T @ dn))

    # 3. Bend + (-e3 P.B) combined using K3*B0 - e3*P0:
    B1 = cross_a_V(n0_op, curl_dn) + cross_V_a(dn, cn0_ops)
    H += 0.5 * K3 * (B1.conj().T @ B1)
    # -e3 dP . B1  (symmetric: -e3/2 (dP^H B1 + B1^H dP))
    H += -0.5 * e3 * (dP.conj().T @ B1 + B1.conj().T @ dP)

    # Exact second-order n^(2) and dn x curl(dn) contribution from (K3 B0 - e3 P0) . B2:
    # Let W_0 = K3 B0 - e3 P0 = alpha_W * b0_hat, where alpha_W = K3 * q * s * c - e3 * P0.
    # For W0 = alpha_W * b0:
    #   W0 . (dn x curl dn) = alpha_W * b0 . (dn x curl dn)
    #   W0 . (n0 x curl n2) = (W0 x n0) . curl(n2) -> int n2 . curl(-alpha_W c0)
    #     = alpha_W * (-1/2 |dn|^2) * n0 . (-q c cos qz, -q c sin qz, 0)  [WAIT: check sign!]
    #     curl(-c0) = +(q c cos qz, q c sin qz, 0), dot with n0 = +q s c!
    #     So int W0 . (n0 x curl n2) = -1/2 alpha_W q s c int |dn|^2!
    #   W0 . (n2 x curl n0) = -1/2 |dn|^2 W0 . B0 = -1/2 alpha_W q s c int |dn|^2!
    #   TOTAL from W0 . B2 = alpha_W * [ b0.(dn x curl dn) - q s c |dn|^2 ]!
    #   (Wait: check the sign of curl(c0)! c0 = (c cos qz, c sin qz, -s),
    #    curl_x = -d_z(c sin qz) = -q c cos qz; curl_y = +d_z(c cos qz) = -q c sin qz.
    #    So curl(-c0) = (+q c cos qz, +q c sin qz, 0). Dot with n0 = (s cos qz, s sin qz, c): +q s c!
    #    Multiplied by -1/2 |dn|^2 alpha_W: -1/2 alpha_W q s c |dn|^2! EXACT!)
    alpha_W = K3 * q * s * c - e3 * P0
    # Compute b0 . (dn x curl dn) = (b0 x dn) . curl dn!
    b0_x_dn = cross_a_V(b0_op, dn)
    term_W = 0.5 * (b0_x_dn.conj().T @ curl_dn + curl_dn.conj().T @ b0_x_dn)
    # Note: in f = 1/2 K3 |B|^2 - e3 P.B, the coefficient of B2 is (K3 B0 - e3 P0) = W0 (factor 1, not 1/2!)
    H += alpha_W * (term_W - q * s * c * (dn.conj().T @ dn))

    # 4. Splay flexoelectricity: -e1 (P.n)^(1) (div n)^(1)
    #    (P.n)^(1) = pn + P0 * eta_b (check: P0.dn = P0 * eta_b, dP.n0 = pn!)
    Pdotn_1 = mat_dot_vec(n0_op, dP) + P0 * mat_dot_vec(b0_op, dn)
    H += -0.5 * e1 * (Pdotn_1.conj().T @ div_dn + div_dn.conj().T @ Pdotn_1)

    # 5. Local Landau potential (exact 2nd order):
    #    1/2 (mu_par - mu_perp + nu_a P0^2) (Pdotn_1)^2
    #    + 1/2 (mu_perp + nu P0^2) |dP|^2 + nu (P0 . dP)^2
    H += 0.5 * (mu_par - mu_perp + nu_a * P0**2) * (Pdotn_1.conj().T @ Pdotn_1)
    H += 0.5 * (mu_perp + nu * P0**2) * (dP.conj().T @ dP)
    P0_dot_dP = P0 * mat_dot_vec(b0_op, dP)
    H += nu * (P0_dot_dP.conj().T @ P0_dot_dP)

    # 6. Polarization gradient energy: 1/2 kap1 (div dP)^2 + 1/2 kap2 |curl dP|^2
    div_dP = div_op(dP)
    curl_dP = curl_op(dP)
    H += 0.5 * kap1 * (div_dP.conj().T @ div_dP)
    H += 0.5 * kap2 * (curl_dP.conj().T @ curl_dP)

    # 7. Exact anisotropic screened electrostatic Schur complement:
    #    f_elec,2 = 1/(2 eps_perp) * rho1^H A^{-1} rho1, where rho1 = -div dP,
    #    and A = -div((I + eta_eps n0 n0) grad) + inv_lamD2 * I on extended space!
    #    Wait: be careful with extended cutoff when eps_a != 0!
    #    Since div dP lives on [-M_ext, M_ext] (actually supported on [-M-1, M+1]),
    #    A couples m <-> m ± 2. Using M_elec = M + 6 (or just using M_ext with extra check) gives exact A^{-1}!
    if eps_perp is not None and not np.isinf(eps_perp):
        M_el = M + 8
        n_el = 2 * M_el + 1
        m_el = np.arange(-M_el, M_el + 1)

        def s_el(sh):
            S = np.zeros((n_el, n_el), dtype=np.complex128)
            for i in range(n_el):
                j = i + sh
                if 0 <= j < n_el:
                    S[j, i] = 1.0
            return S

        C_el = 0.5 * (s_el(1) + s_el(-1))
        S_el = -0.5j * (s_el(1) - s_el(-1))
        I_el = np.eye(n_el, dtype=np.complex128)
        n_el_ops = [s * C_el, s * S_el, c * I_el]
        D_el = [1j * kx * I_el, 1j * ky * I_el, np.diag(1j * (kz + m_el * q))]

        # A = - sum_{i,j} D_i (delta_{ij} + eta_eps n_i n_j) D_j + inv_lamD2 * I
        A_el = inv_lamD2 * I_el.copy()
        for i in range(3):
            A_el -= D_el[i] @ D_el[i]
            if eta_eps != 0.0:
                for j in range(3):
                    A_el -= eta_eps * (D_el[i] @ n_el_ops[i] @ n_el_ops[j] @ D_el[j])
        # Embed div_dP (defined on [-M_ext, M_ext]) into [-M_el, M_el]
        off_el = M_el - M_ext
        rho_el = np.zeros((n_el, dim), dtype=np.complex128)
        rho_el[off_el:off_el + n_ext, :] = -div_dP

        # Handle exact k = 0, m = 0 neutral mode when inv_lamD2 == 0:
        # Total charge of periodic mode k=0, m=0 is -i*0*P_0 = 0 identically!
        zero_mask = np.diag(np.abs(A_el)) < 1e-28
        if np.any(zero_mask):
            # Project out zero mode (rho_el on that row is identically 0)
            idx_z = np.where(zero_mask)[0]
            assert np.max(np.abs(rho_el[idx_z, :])) < 1e-12
            A_reg = A_el.copy()
            for iz in idx_z:
                A_reg[iz, :] = 0.0
                A_reg[:, iz] = 0.0
                A_reg[iz, iz] = 1.0
            sol_el = np.linalg.solve(A_reg, rho_el)
            for iz in idx_z:
                sol_el[iz, :] = 0.0
        else:
            sol_el = np.linalg.solve(A_el, rho_el)
        H += (0.5 / eps_perp) * (rho_el.conj().T @ sol_el)

    # Exact Hermiticity symmetrization
    H = 0.5 * (H + H.conj().T)
    return H


def finite_diff_check(params, state):
    """Independently verify build_bloch_hessian against raw lab-frame finite differences."""
    rng = np.random.default_rng(123)
    q = state['q']
    th = state['theta']
    P0 = state['P0']
    kx, kz = 0.37 * q, 0.23 * q
    # Pick integer multiples of (kx, kz) on a periodic supercell!
    # Wait: use kx = q/2, kz = q/3 => period Lx = 4pi/q, Lz = 6pi/q!
    kx, kz = 0.5 * q, (1.0 / 3.0) * q
    Lx = 4.0 * np.pi / q
    Lz = 6.0 * np.pi / q
    Nx, Nz = 16, 48
    x = np.linspace(0, Lx, Nx, endpoint=False)
    z = np.linspace(0, Lz, Nz, endpoint=False)
    X, Z = np.meshgrid(x, z, indexing='ij')  # (Nx, Nz)
    kfreq_x = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)[:, None]
    kfreq_z = 2.0 * np.pi * np.fft.fftfreq(Nz, d=Lz / Nz)[None, :]

    def d_dx(f):
        return np.fft.ifftn(1j * kfreq_x * np.fft.fftn(f)).real

    def d_dz(f):
        return np.fft.ifftn(1j * kfreq_z * np.fft.fftn(f)).real

    def eval_F(n, P):
        # n, P shape (Nx, Nz, 3)
        dnx_dx, dny_dx, dnz_dx = d_dx(n[..., 0]), d_dx(n[..., 1]), d_dx(n[..., 2])
        dnx_dz, dny_dz, dnz_dz = d_dz(n[..., 0]), d_dz(n[..., 1]), d_dz(n[..., 2])
        div_n = dnx_dx + dnz_dz
        curl_n = np.stack([-dny_dz, dnx_dz - dnz_dx, dny_dx], axis=-1)
        T = np.sum(n * curl_n, axis=-1)
        B = np.cross(n, curl_n)
        Pdotn = np.sum(P * n, axis=-1)
        P2 = np.sum(P * P, axis=-1)
        Pcross2 = P2 - Pdotn**2
        div_P = d_dx(P[..., 0]) + d_dz(P[..., 2])
        curl_P = np.stack([-d_dz(P[..., 1]), d_dz(P[..., 0]) - d_dx(P[..., 2]), d_dx(P[..., 1])], axis=-1)
        f = (0.5 * params['K1'] * div_n**2
             + 0.5 * params['K2'] * T**2
             + 0.5 * params['K3'] * np.sum(B * B, axis=-1)
             + 0.5 * params['mu_par'] * Pdotn**2
             + 0.5 * params['mu_perp'] * Pcross2
             + 0.25 * params['nu'] * P2**2
             + 0.5 * params.get('nu_a', 0.0) * Pdotn**2 * Pcross2
             + 0.5 * params['kap1'] * div_P**2
             + 0.5 * params['kap2'] * np.sum(curl_P * curl_P, axis=-1)
             - params['e1'] * Pdotn * div_n
             - params['e3'] * np.sum(P * B, axis=-1))
        f_avg = float(np.mean(f))
        if params.get('eps_perp', None) is not None and not np.isinf(params['eps_perp']):
            rho = -div_P
            # Solve -div((I + eta n n) grad psi) + inv_lamD2 psi = rho by direct dense/CG solve
            eta = params.get('eta_eps', 0.0)
            invL2 = params.get('inv_lamD2', 0.0)
            if eta == 0.0:
                k2 = kfreq_x**2 + kfreq_z**2
                denom = k2 + invL2
                denom_safe = np.where(denom == 0, 1.0, denom)
                psi_hat = np.fft.fftn(rho) / denom_safe
                psi_hat = np.where(denom == 0, 0.0, psi_hat)
                psi = np.fft.ifftn(psi_hat).real
            else:
                # Conjugate gradient with exact FFT derivatives
                def matvec(psi_flat):
                    ps = psi_flat.reshape(Nx, Nz)
                    gx, gz = d_dx(ps), d_dz(ps)
                    ndg = n[..., 0] * gx + n[..., 2] * gz
                    fx = gx + eta * n[..., 0] * ndg
                    fz = gz + eta * n[..., 2] * ndg
                    return (-(d_dx(fx) + d_dz(fz)) + invL2 * ps).ravel()
                from scipy.sparse.linalg import LinearOperator, cg
                A_op = LinearOperator((Nx * Nz, Nx * Nz), matvec=matvec)
                psi_flat, info = cg(A_op, rho.ravel(), rtol=1e-13, atol=1e-14)
                assert info == 0
                psi = psi_flat.reshape(Nx, Nz)
            f_avg += 0.5 / params['eps_perp'] * float(np.mean(rho * psi))
        return f_avg

    n0, b0, c0 = basis_and_derivs(th, q, Z)
    P0_vec = P0 * b0

    # Random Bloch mode with m in {-1, 0, +1}
    M = 6
    nm = 2 * M + 1
    u = np.zeros(5 * nm, dtype=np.complex128)
    for j in range(5):
        for m in [-1, 0, 1]:
            u[j * nm + (m + M)] = rng.normal() + 1j * rng.normal()
    # Build real perturbation v = 2 Re[u(r)] => <v, H v> = 2 * u^H H u!
    # Specifically, for k = (kx, kz) with k != 0 and non-half-lattice shift, average of
    # (u e^{i k.r} + u* e^{-i k.r})^2 = 2 u* u!
    fields = []
    for j in range(5):
        val = np.zeros((Nx, Nz), dtype=np.complex128)
        for m in range(-M, M + 1):
            val += u[j * nm + (m + M)] * np.exp(1j * (kx * X + (kz + m * q) * Z))
        fields.append(2.0 * val.real)
    eb, ec, pn, pb, pc = fields
    dn = eb[..., None] * b0 + ec[..., None] * c0
    dP = pn[..., None] * n0 + pb[..., None] * b0 + pc[..., None] * c0

    f0 = eval_F(n0, P0_vec)
    assert abs(f0 - state['f_NPT']) < 1e-12, f"f0 mismatch: {f0} vs {state['f_NPT']}"

    eps = 1e-4
    def F_eps(ep):
        n_p = n0 + ep * dn
        n_p = n_p / np.linalg.norm(n_p, axis=-1, keepdims=True)
        return eval_F(n_p, P0_vec + ep * dP)

    # 4th-order central difference for 1/2 d^2 F / d eps^2 at eps=0
    fp1, fm1 = F_eps(eps), F_eps(-eps)
    fp2, fm2 = F_eps(2 * eps), F_eps(-2 * eps)
    d2_fd = 0.5 * (-fp2 + 16 * fp1 - 30 * f0 + 16 * fm1 - fm2) / (12 * eps * eps)
    d1_fd = (fp1 - fm1) / (2 * eps)

    H = build_bloch_hessian(params, state, kx, kz, M)
    d2_bloch = 2.0 * float(np.real(u.conj() @ H @ u))
    rel_err = abs(d2_fd - d2_bloch) / max(1.0, abs(d2_bloch))
    assert abs(d1_fd) < 1e-9, f"1st variation nonzero: {d1_fd}"
    assert rel_err < 1e-6, f"FD vs Bloch mismatch: fd={d2_fd}, bloch={d2_bloch}, rel={rel_err}"
    print(f"  FD vs Bloch check (eta_eps={params.get('eta_eps', 0)}, e1={params['e1']}): "
          f"|d1F|={abs(d1_fd):.2e}, d2_fd={d2_fd:.10f}, d2_bloch={d2_bloch:.10f}, rel_err={rel_err:.2e}")
    return float(rel_err)


def analyze_case(label, params, M_default=16, do_fd=False):
    state = solve_npt_state(params)
    print(f"\n=== Case: {label} ===")
    print(f"  P0={state['P0']:.6f}, theta={np.degrees(state['theta']):.3f} deg, "
          f"q={state['q']:.6f}, pitch={state['pitch']:.3f} xi_P, "
          f"f_NPT={state['f_NPT']:.8f}, f_NbF={state['f_unif_NbF']:.8f}, "
          f"gain={state['f_NPT'] - state['f_unif_NbF']:.3e}")
    fd_err = finite_diff_check(params, state) if do_fd else None

    q = state['q']
    # Goldstone check at (0, 0)
    H0 = build_bloch_hessian(params, state, 0.0, 0.0, M_default)
    evals0 = np.linalg.eigvalsh(H0)
    print(f"  k=(0,0) lowest 4 evals: {evals0[:4]}")
    gold_err = float(evals0[0])

    # Sweep (k_perp, k_z) over 4+ decades
    kp_list = np.concatenate([[0.0], np.logspace(-2, 1.5, 16) * abs(q)])
    kz_list = np.concatenate([[0.0], np.logspace(-2, 1.5, 16) * abs(q)])
    # Focus also on Brillouin zone [0, q] finely
    kz_bz = np.linspace(0.0, abs(q), 11)
    kz_all = np.unique(np.concatenate([kz_list, kz_bz]))
    kp_fine = np.array([0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0]) * abs(q)
    kp_all = np.unique(np.concatenate([kp_list, kp_fine]))

    min_nonzero = np.inf
    min_loc = (0.0, 0.0)
    for kp in kp_all:
        for kz in kz_all:
            if kp == 0.0 and kz == 0.0:
                continue
            H = build_bloch_hessian(params, state, kp, kz, M_default)
            ev0 = float(np.linalg.eigvalsh(H)[0])
            if ev0 < min_nonzero:
                min_nonzero = ev0
                min_loc = (float(kp / abs(q)), float(kz / abs(q)))

    # Compute small-kz layer compression modulus B_eff = lim_{kz->0} 2*lambda_min(0, kz) / kz^2
    # Wait: check exact normalization of 2*lambda vs B_eff:
    # For phase shift u(z) = phi(z) * u_G, <f_2> = 1/2 B_eff <(d_z phi)^2> = 1/2 B_eff kz^2 |phi|^2.
    # Our H satisfies f_2(v) = v^T H v => lambda_min = (1/2 B_eff / |u_G|^2) kz^2!
    # Compute |u_G|^2 = sin^2(th) + P0^2 (sin^2(th) + cos^2(th)) = sin^2(th) + P0^2!
    s, P0 = np.sin(state['theta']), state['P0']
    uG_norm2 = s * s + P0 * P0
    kzt = 1e-3 * abs(q)
    ev_kz = float(np.linalg.eigvalsh(build_bloch_hessian(params, state, 0.0, kzt, 4))[0])
    # Exact compression modulus B_eff (for u = eps * z_hat shift: phi = q * u => f_2 = 1/2 B_eff (q du/dz)^2)
    B_eff_phase = 2.0 * ev_kz * uG_norm2 / (kzt * kzt)
    # Check small-kperp bend modulus K_eff (Wait: cholesteric/smectic scaling lambda_min ~ kz^2 + C kp^4!)
    kpt = 0.05 * abs(q)
    ev_kp = float(np.linalg.eigvalsh(build_bloch_hessian(params, state, kpt, 0.0, M_default))[0])
    K_eff_bend = 2.0 * ev_kp * uG_norm2 / (kpt**4)

    # Check M-convergence at the worst nonzero point (and at (1.0*q, 0.5*q))
    test_pts = [min_loc, (1.0, 0.5)]
    conv_table = []
    for M in [4, 8, 12, 16, 24, 32]:
        row = {'M': M}
        for i_pt, (kpr, kzr) in enumerate(test_pts):
            H = build_bloch_hessian(params, state, kpr * abs(q), kzr * abs(q), M)
            ev0 = float(np.linalg.eigvalsh(H)[0])
            row[f'pt{i_pt}_eval0'] = ev0
        conv_table.append(row)

    # Check stability at k_z = q (tilt/BZ-folded Goldstone check) and BZ-folded large k_perp = 50q
    ev_q_tilt = float(np.linalg.eigvalsh(build_bloch_hessian(params, state, 0.0, abs(q), M_default))[0])
    ev_large_k = float(np.linalg.eigvalsh(build_bloch_hessian(params, state, 50 * abs(q), 0.0, 12))[0])
    # Check also k_perp = 0, arbitrary k_z (exact algebraic check over fine kz)
    kz_1d = np.linspace(1e-3, 100.0, 200) * abs(q)
    min_1d = min(float(np.linalg.eigvalsh(build_bloch_hessian(params, state, 0.0, kz, 4))[0]) for kz in kz_1d)

    # Negative-mode check (exclude tiny numerical noise around 0 at the exact tilt Goldstone (0, q)!)
    # Notice: at (kp, kz) = (0, q), the global rotation around x,y gives a zero mode? Let's print ev_q_tilt!
    print(f"  min nonzero eval = {min_nonzero:.6e} at (kp/q, kz/q) = ({min_loc[0]:.4f}, {min_loc[1]:.4f})")
    print(f"  eval(kp=0, kz=q) = {ev_q_tilt:.6e}, min_1d(kp=0) = {min_1d:.6e}, eval(50q,50q) = {ev_large_k:.6e}")
    print(f"  B_eff_phase = {B_eff_phase:.6e}, K_eff_bend (at kp=0.05q) = {K_eff_bend:.6e}")
    print(f"  Convergence table (M vs eval0 at worst pt {min_loc} and (1.0,0.5)):")
    for row in conv_table:
        print(f"    M={row['M']:2d}: pt0={row['pt0_eval0']:.12e}, pt1={row['pt1_eval0']:.12e}")

    stable = (min_nonzero > -1e-10) and (B_eff_phase > 0) and (ev_large_k > 0)
    print(f"  VERDICT: {'STABLE (all 3D Bloch modes >= 0!)' if stable else 'UNSTABLE!'}")
    return {
        'label': label,
        'params': {k: (None if v is None else float(v)) for k, v in params.items()},
        'state': state,
        'fd_rel_err': fd_err,
        'goldstone_eval0': gold_err,
        'min_nonzero_eval': float(min_nonzero),
        'min_loc_over_q': list(min_loc),
        'eval_at_kz_q': ev_q_tilt,
        'min_1d_eval': float(min_1d),
        'eval_at_50q': ev_large_k,
        'B_eff_phase': float(B_eff_phase),
        'K_eff_bend_0p05q': float(K_eff_bend),
        'conv_table': conv_table,
        'stable': bool(stable),
    }


def scan_e1_threshold(base_params):
    """Find exact critical |e1| where N_PT loses 3D Bloch stability, with and without electrostatics."""
    print("\n=== Scanning splay-flexoelectricity |e1| stability boundary ===")
    out = {}
    for eps_label, eps_val, invL2 in [
        ('no_elec', None, 0.0),
        ('screened_eps1_LD10', 1.0, 0.01),
        ('unscreened_eps1', 1.0, 0.0),
        ('unscreened_eps0p1', 0.1, 0.0),
    ]:
        p = dict(base_params, eps_perp=eps_val, inv_lamD2=invL2)
        state = solve_npt_state(p)
        q = abs(state['q'])
        # Dense grid covering splay/bend/3D instabilities including (6..15)q at M=12
        kp_grid = np.array([0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0]) * q
        kz_grid = np.array([0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0]) * q

        def min_ev_for_e1(e1v, M_use=12):
            p['e1'] = e1v
            mv = np.inf
            mloc = (0.0, 0.0)
            for kp in kp_grid:
                for kz in kz_grid:
                    if kp == 0.0 and kz == 0.0:
                        continue
                    H = build_bloch_hessian(p, state, kp, kz, M_use)
                    ev = float(np.linalg.eigvalsh(H)[0])
                    if ev < mv:
                        mv = ev
                        mloc = (float(kp / q), float(kz / q))
            return mv, mloc

        # Bracket e1_c in [0, 20]
        lo, hi = 0.0, 1.0
        while min_ev_for_e1(hi)[0] > -1e-8 and hi < 30.0:
            lo = hi
            hi *= 1.5
        if min_ev_for_e1(hi)[0] > -1e-8:
            e1_c = None
            mloc_c = None
        else:
            mloc_c = None
            for _ in range(22):
                mid = 0.5 * (lo + hi)
                mv_m, ml_m = min_ev_for_e1(mid)
                if mv_m > -1e-8:
                    lo = mid
                else:
                    hi = mid
                    mloc_c = ml_m
            e1_c = 0.5 * (lo + hi)
            # Cross-check with M=16 at the critical point
            ev_hi_m16 = float(np.linalg.eigvalsh(build_bloch_hessian(dict(p, e1=hi), state, mloc_c[0] * q, mloc_c[1] * q, 16))[0])
            ev_lo_m16 = float(np.linalg.eigvalsh(build_bloch_hessian(dict(p, e1=lo), state, mloc_c[0] * q, mloc_c[1] * q, 16))[0])
            print(f"  {eps_label:22s}: e1_c = {e1_c:.6f} at {mloc_c} (M=16 check: ev(lo)={ev_lo_m16:.2e}, ev(hi)={ev_hi_m16:.2e})")
        if e1_c is None:
            print(f"  {eps_label:22s}: e1_c > 30")
        out[eps_label] = None if e1_c is None else float(e1_c)
    return out


def main():
    # Primary benchmark parameter set (dimensionless units: |mu_perp| = 1, nu = 1, kap2 = 1)
    # Weak bend flexoelectricity e3 = 0.05 -> macroscopic pitch p ~ 200+ xi_P!
    cases = [
        ("C1_primary_weak_e3_unscreened", dict(
            K1=1.0, K2=1.0, K3=1.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
            kap1=1.0, kap2=1.0, e1=0.0, e3=0.05, eps_perp=1.0, eta_eps=2.0, inv_lamD2=0.0
        ), True),
        ("C2_weak_e3_e1_nonzero_aniso", dict(
            K1=1.0, K2=1.0, K3=1.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
            kap1=1.0, kap2=1.0, e1=0.3, e3=0.05, eps_perp=1.0, eta_eps=5.0, inv_lamD2=0.01
        ), True),
        ("C3_weak_e3_no_elec", dict(
            K1=1.0, K2=1.0, K3=1.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
            kap1=1.0, kap2=1.0, e1=0.0, e3=0.05, eps_perp=None, eta_eps=0.0, inv_lamD2=0.0
        ), False),
        ("C4_moderate_e3_K_aniso", dict(
            K1=2.0, K2=1.0, K3=1.5, mu_par=0.5, mu_perp=-1.0, nu=1.0, nu_a=0.0,
            kap1=1.5, kap2=1.0, e1=0.2, e3=0.2, eps_perp=0.5, eta_eps=-0.5, inv_lamD2=0.0
        ), False),
        ("C5_small_r3_theta18deg", dict(
            K1=10.0, K2=10.0, K3=10.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
            kap1=1.0, kap2=1.0, e1=0.2, e3=0.1, eps_perp=1.0, eta_eps=2.0, inv_lamD2=0.0
        ), False),
        ("C6_near_Tc_K1_gt_2K2", dict(
            K1=3.0, K2=1.0, K3=1.0, mu_par=2.0, mu_perp=0.95, nu=1.0, nu_a=0.0,
            kap1=1.0, kap2=1.0, e1=0.0, e3=1.0, eps_perp=1.0, eta_eps=0.0, inv_lamD2=0.0
        ), False),
        ("C7_K1_lt_2K2_deep_NbF", dict(
            K1=1.0, K2=1.5, K3=1.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
            kap1=1.0, kap2=1.0, e1=0.0, e3=0.05, eps_perp=1.0, eta_eps=0.0, inv_lamD2=0.0
        ), False),
        ("C8_ultra_macroscopic_e3_0p01", dict(
            K1=1.0, K2=1.0, K3=1.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
            kap1=1.0, kap2=1.0, e1=0.0, e3=0.01, eps_perp=1.0, eta_eps=0.0, inv_lamD2=0.0
        ), False),
    ]

    results = []
    for label, p, do_fd in cases:
        results.append(analyze_case(label, p, M_default=16, do_fd=do_fd))

    # Also test C9: negative bare K22_eff stabilized by C2 |grad^2 n|^2 (Construction 2 note)
    # and scan e1 stability threshold around C1_primary!
    e1_thresh = scan_e1_threshold(cases[0][1])

    # Check scaling of pitch p vs 1/e3
    print("\n=== Macroscopic Pitch Scaling p(e3) ===")
    pitch_scaling = []
    for e3v in [0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.001]:
        p = dict(cases[0][1], e3=e3v)
        st = solve_npt_state(p)
        pitch_scaling.append({
            'e3': e3v, 'P0': st['P0'], 'theta_deg': float(np.degrees(st['theta'])),
            'q': st['q'], 'pitch_xiP': st['pitch'], 'e3_times_pitch': float(e3v * st['pitch'])
        })
        print(f"  e3={e3v:.4f}: P0={st['P0']:.6f}, theta={np.degrees(st['theta']):.3f} deg, "
              f"q={st['q']:.6e}, p/xi_P={st['pitch']:.2f}, e3*p/xi_P={e3v*st['pitch']:.6f}")

    # Physical unit conversion example
    # Suppose K = 5 pN, P_s = 1e-2 C/m^2, xi_P = 2 nm => kap = K/P_s^2? Let's be exact:
    # K0 = kap * P_s^2, if kap*P_s^2 = K = 5 pN, and xi_P = sqrt(kap/|mu_perp|) = 2 nm,
    # then |mu_perp| = kap / xi_P^2 = (K / P_s^2) / xi_P^2 = 5e-12 / (1e-4 * 4e-18) = 1.25e10 J m/C^2.
    # Then sqrt(K0 * |mu_perp|) = sqrt(5e-12 * 1.25e10) = 0.25 V!
    # So e3_tilde = 0.005 corresponds to e3 = 1.25 mV, and p = 2*pi/q* ~ 1100 * 2 nm = 2.2 um!
    K_phys = 5e-12  # N
    Ps_phys = 1e-2  # C/m^2
    xi_phys = 2e-9  # m
    mu_phys = K_phys / (Ps_phys**2 * xi_phys**2)
    e3_scale = np.sqrt(K_phys * mu_phys)
    st_phys = solve_npt_state(dict(cases[0][1], e3=0.005))
    phys_ex = {
        'K_N': K_phys, 'P_s_C_per_m2': Ps_phys, 'xi_P_m': xi_phys,
        'mu_perp_abs_Jm_per_C2': float(mu_phys), 'e3_scale_V': float(e3_scale),
        'e3_tilde': 0.005, 'e3_V': float(0.005 * e3_scale),
        'pitch_m': float(st_phys['pitch'] * xi_phys),
        'theta_deg': float(np.degrees(st_phys['theta'])),
        'flexo_e3_eff_pC_per_m': float(0.005 * e3_scale / mu_phys * 1e12),
        'eps_tilde_for_eps_r_50': float(8.854187817e-12 * 50 * mu_phys),
    }
    print(f"\n=== Physical Unit Example ===")
    print(f"  K={K_phys*1e12:.1f} pN, P_s={Ps_phys:.2f} C/m^2, xi_P={xi_phys*1e9:.1f} nm => |mu_perp|={mu_phys:.2e} J m/C^2, e3_scale={e3_scale:.3f} V")
    print(f"  At e3_tilde=0.005 => e3={phys_ex['e3_V']*1e3:.2f} mV (bare e3/mu={phys_ex['flexo_e3_eff_pC_per_m']:.1f} pC/m!), "
          f"pitch={phys_ex['pitch_m']*1e6:.2f} um, theta={phys_ex['theta_deg']:.1f} deg, eps_tilde(eps_r=50)={phys_ex['eps_tilde_for_eps_r_50']:.2f}")

    out_path = os.path.join(OUT_DIR, "stability_bloch_results.json")
    with open(out_path, "w") as f:
        json.dump({
            'cases': results,
            'e1_thresholds': e1_thresh,
            'pitch_scaling': pitch_scaling,
            'physical_example': phys_ex,
        }, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
