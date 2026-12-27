#!/usr/bin/env python3
"""
Module 2 for PC-015152:
Anisotropic two-component Ginzburg-Landau (GL) theory of spontaneous domain-wall
magnetic fields and screening supercurrents:
  1. Benchmark reproduction of Speight, Winyard & Babaev (arXiv:2106.00475,
     PRB 104, 174515, 2021): linearized 12x12 Gamma matrix (Eqs. 14-42),
     5 normal-mode masses & mixing angles, H_c2 anisotropy, and full nonlinear
     1D domain walls (clockwise & anticlockwise, zero-twist & twisting in s+id).
  2. Physical-unit calibration to orthorhombic C_{2v} LaNiC2 (Sundar et al.,
     arXiv:2011.02503: lam_bc = 154.8 nm, xi_bc = 46.4 nm, kappa_bc = 3.34,
     H_c2^{||a} = 1530 Oe, Delta_1/Delta_2 = 1.82/0.77), sweeping the unmeasured
     off-diagonal stiffness Q^{12}, phase-locking eta, and normal orientation n_hat.
  3. Exact screening reduction factor B_max^scr / B_max^unscr (comparing the full
     self-consistent screened field against the Biot-Savart field of the same
     matter-driven current source), plus the exact analytical current-sheet model
     as a function of kappa = lam/xi (contrasting type-I Re, kappa~0.35, with
     type-II LaNiC2, kappa=3.34, and type-II Re powder, kappa~20).
  4. Full mesh (N) and domain-size (L) convergence tables + one refinement beyond.
"""
import json
import os
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
from scipy.integrate import quad

PHI0 = 2.067833848e-15  # T m^2


def rotate_Q(Q_list, n_hat):
    """Build SO(3) rotation R whose first column is n_hat, return R^T Q^{ab} R."""
    n = np.asarray(n_hat, dtype=float)
    n = n / np.linalg.norm(n)
    # Construct canonical orthonormal basis (n, e2, e3)
    if abs(n[2]) < 0.99:
        e2 = np.cross(np.array([0.0, 0.0, 1.0]), n)
        e2 /= np.linalg.norm(e2)
        e3 = np.cross(n, e2)
    else:
        e2 = np.array([0.0, 1.0, 0.0])
        e3 = np.cross(n, e2)
    R = np.column_stack([n, e2, e3])
    return R, [R.T @ Q @ R for Q in Q_list]


def ground_state(alpha, beta, gamma, eta):
    """Minimize F_p(u1, u2, phi_12 = +/- pi/2) for eta > 0."""
    # dF/d(u1^2) = alpha1 + beta1 u1^2 + (gamma - eta/8) u2^2 = 0
    # dF/d(u2^2) = alpha2 + (gamma - eta/8) u1^2 + beta2 u2^2 = 0
    g_eff = gamma - eta / 8.0
    M = np.array([[beta[0], g_eff], [g_eff, beta[1]]], dtype=float)
    rhs = -np.array(alpha, dtype=float)
    u2 = np.linalg.solve(M, rhs)
    assert np.all(u2 > 0), f"Not both condensates nonzero: u2={u2}"
    u = np.sqrt(u2)
    # Hessian of F_p w.r.t. (rho1, rho2, phi_R) where phi_R = phi_12 / 2, phi_0 = pi/4
    # F_p = a1 r1^2 + a2 r2^2 + (b1/2) r1^4 + (b2/2) r2^4 + g r1^2 r2^2 + (eta/8) r1^2 r2^2 cos(4 phi_R)
    H = np.zeros((3, 3))
    H[0, 0] = 2 * alpha[0] + 6 * beta[0] * u[0]**2 + 2 * g_eff * u[1]**2
    H[1, 1] = 2 * alpha[1] + 6 * beta[1] * u[1]**2 + 2 * g_eff * u[0]**2
    H[0, 1] = H[1, 0] = 4 * g_eff * u[0] * u[1]
    H[2, 2] = 2 * eta * u[0]**2 * u[1]**2  # d^2/d(phi_R)^2 [(eta/8) u1^2 u2^2 cos(4 phi_R)] at 4 phi_R = pi -> +2 eta u1^2 u2^2
    return u, H


def linearized_modes(Q_cryst, alpha, beta, gamma, eta, n_hat, phi0=np.pi / 4.0):
    """
    Exact linearized 6-field ODE system of arXiv:2106.00475 Eqs. (14)-(43):
      A y'' + B y' + C y = 0,  y = (xi1, xi2, chi, p1, p2, p3).
    Note: Q_cryst = [Q11, Q22, Q12] (real symmetric matrices; Q21 = Q12^T = Q12).
    """
    u, H = ground_state(alpha, beta, gamma, eta)
    R_rot, Qr = rotate_Q(Q_cryst, n_hat)
    # Twist Q^{ab} -> mathbb{Q}^{ab} = Q^{ab} * exp(i (d_b - d_a) phi0), d1=+1, d2=-1
    # For phi0 = +pi/4: exp(-2i phi0) = -i, exp(+2i phi0) = +i
    c_tw = np.cos(2.0 * phi0)
    s_tw = np.sin(2.0 * phi0)
    Rmat = [[Qr[0], c_tw * Qr[2]], [c_tw * Qr[2].T, Qr[1]]]
    Imat = [[np.zeros((3, 3)), -s_tw * Qr[2]], [s_tw * Qr[2].T, np.zeros((3, 3))]]
    d = [1.0, -1.0]

    # Build A, B, C (6x6) from Eqs. (20)-(39) of 2106.00475
    A = np.zeros((6, 6))
    for a in range(2):
        for b in range(2):
            A[a, b] = -Rmat[a][b][0, 0]
            A[a, 2] += Imat[a][b][0, 0] * u[b] * d[b]
            A[2, a] += Imat[a][b][0, 0] * u[b] * d[b]
            A[2, 2] += -Rmat[a][b][0, 0] * u[a] * u[b] * d[a] * d[b]
    A[4, 4] = -1.0
    A[5, 5] = -1.0

    # Off-diagonal block b (3x3) of B = [[0, b], [-b^T, 0]]
    bm = np.zeros((3, 3))
    for a in range(2):
        for b in range(2):
            for j in range(3):
                bm[a, j] += -Imat[a][b][0, j] * u[b]
                bm[2, j] += Rmat[a][b][0, j] * u[a] * u[b] * d[a]
    B = np.zeros((6, 6))
    B[:3, 3:] = bm
    B[3:, :3] = -bm.T

    # Matrix <R>_ij = sum_{a,b} u_a R^{ab}_ij u_b
    Ravg = np.zeros((3, 3))
    for a in range(2):
        for b in range(2):
            Ravg += u[a] * u[b] * Rmat[a][b]
    C = np.zeros((6, 6))
    C[:3, :3] = H
    C[3:, 3:] = Ravg

    # Verify symmetries
    assert np.allclose(A, A.T, atol=1e-12)
    assert np.allclose(C, C.T, atol=1e-12)
    assert np.allclose(B, -B.T, atol=1e-12)

    # Solve generalized eigenvalue problem for lambda = 1/mu via Gamma = [[C^-1 B, C^-1 A], [-I, 0]]
    Cinv = np.linalg.inv(C)
    Gamma = np.block([[Cinv @ B, Cinv @ A], [-np.eye(6), np.zeros((6, 6))]])
    evals, evecs = np.linalg.eig(Gamma)
    # Discard the two zero eigenvalues; keep 5 with Re(eval) > 0
    pos = [i for i, ev in enumerate(evals) if ev.real > 1e-8]
    pos.sort(key=lambda i: -evals[i].real)
    modes = []
    for i in pos:
        lam_i = evals[i]
        mu_i = 1.0 / lam_i
        v = evecs[:6, i]
        # Normalize in 5D (components 0,1,2,4,5)
        n5 = np.sqrt(np.sum(np.abs(v[[0, 1, 2, 4, 5]])**2))
        v = v / n5
        mag_frac = np.sqrt(np.abs(v[4])**2 + np.abs(v[5])**2)
        mix_deg = float(np.degrees(np.arcsin(np.clip(mag_frac, 0.0, 1.0))))
        # Magnetic field direction in crystal frame: B_loc = (0, -p3', p2') ~ mu_i * (0, v[5], -v[4])
        B_rot = np.array([0.0, (mu_i * v[5]).real, -(mu_i * v[4]).real])
        B_cryst = R_rot @ B_rot
        if np.linalg.norm(B_cryst) > 1e-10:
            B_cryst = B_cryst / np.linalg.norm(B_cryst)
        modes.append({
            "mu_re": float(mu_i.real),
            "mu_im": float(mu_i.imag),
            "length_re": float(lam_i.real),
            "mix_angle_deg": mix_deg,
            "v_norm": [complex(x).__repr__() for x in v],
            "B_dir_cryst": B_cryst.tolist(),
        })
    return R_rot, modes


def compute_hc2(Q_cryst, alpha, n_field, n_ho=40):
    """
    Compute anisotropic upper critical field H_c2 along unit vector n_field
    from the linearized 2-component GL equations about psi=0:
      -Q^{ab}_{ij} D_i D_j psi_b + 2 alpha_a psi_a = 0
    in Landau gauge A = (0, H x1, 0) in rotated frame where e3 = n_field.
    Uses harmonic oscillator basis |n> for (x1, -i d/dx1).
    """
    nf = np.asarray(n_field, dtype=float)
    nf = nf / np.linalg.norm(nf)
    if abs(nf[2]) < 0.99:
        e1 = np.cross(np.array([0.0, 0.0, 1.0]), nf); e1 /= np.linalg.norm(e1)
        e2 = np.cross(nf, e1)
    else:
        e1 = np.array([1.0, 0.0, 0.0]); e2 = np.array([0.0, 1.0, 0.0])
    R = np.column_stack([e1, e2, nf])
    Qr = [R.T @ Q @ R for Q in Q_cryst]
    Qmat = [[Qr[0][:2, :2], Qr[2][:2, :2]], [Qr[2][:2, :2].T, Qr[1][:2, :2]]]
    # For a single Landau level with Q_{11} D1^2 + Q_{22} D2^2 + Q_{12}(D1 D2 + D2 D1)
    # Write in dimensionless ladder operators a, a^dag with [a, a^dag] = 1:
    #   D1 = i sqrt(H/2) (a - a^dag), D2 = -sqrt(H/2) (a + a^dag)
    # Check [D1, D2] = -i (H/2) [a - a^dag, a + a^dag] = -i (H/2)(2) = -i H = -i d1 A2! EXACT!
    # Therefore -D_i Q_ij D_j = H * [ Q11*(a^dag a + 1/2 - 1/2(a^2 + a^dag2))
    #                                + Q22*(a^dag a + 1/2 + 1/2(a^2 + a^dag2))
    #                                + i Q12*(a^dag2 - a^2) ]
    # Notice the lowest eigenvalue of the kinetic operator divided by H equals lambda_min(K_mat)!
    # Build 2*n_ho x 2*n_ho matrix for K_op = -Q^{ab}_{ij} D_i D_j / H, and solve generalized
    # eigenvalue problem K_op v = lambda * (-2 diag(alpha)) v  =>  H_c2 = 1 / max_eval?
    # Check: (H K_op + 2 diag(alpha)) v = 0 -> K_op v = (1/H) * (-2 diag(alpha)) v.
    # Smallest positive eigenvalue of (-2 alpha)^(-1/2) K_op (-2 alpha)^(-1/2) gives 1/H_c2 -> max H_c2!
    a_op = np.diag(np.sqrt(np.arange(1, n_ho, dtype=float)), 1)
    ad = a_op.T
    Nop = ad @ a_op + 0.5 * np.eye(n_ho)
    a2 = a_op @ a_op
    ad2 = ad @ ad
    K11 = Nop - 0.5 * (a2 + ad2)
    K22 = Nop + 0.5 * (a2 + ad2)
    K12 = 1j * (ad2 - a2)
    Kfull = np.zeros((2 * n_ho, 2 * n_ho), dtype=complex)
    for a in range(2):
        for b in range(2):
            q = Qmat[a][b]
            block = q[0, 0] * K11 + q[1, 1] * K22 + q[0, 1] * K12
            # Scale by 1/sqrt(-2 alpha_a * -2 alpha_b)
            s = np.sqrt((-2.0 * alpha[a]) * (-2.0 * alpha[b]))
            Kfull[a * n_ho:(a + 1) * n_ho, b * n_ho:(b + 1) * n_ho] = block / s
    # Symmetrize numerically
    Kfull = 0.5 * (Kfull + Kfull.conj().T)
    ev = eigh(Kfull, eigvals_only=True)
    return float(1.0 / ev[0])


def solve_domain_wall_1d(Q_cryst, alpha, beta, gamma, eta, n_hat, winding=+1,
                         N=401, L=30.0, gtol=1e-9, maxiter=2000):
    """
    Solve the full 1D nonlinear two-component anisotropic GL domain wall by
    minimizing the exact discretized Helmholtz free energy F_dis(x) using
    L-BFGS-B with analytic gradient!

    Variables at interior nodes i = 1..N-2 plus FREE global right-boundary U(1)
    phase delta_R (total 6*(N-2) + 1 real DOFs):
      psi1 = u1 + i v1,  psi2 = u2 + i v2,  A2, A3  (gauge A1 = 0).
    Boundary conditions at x = -L and x = +L:
      At x=-L: (psi1, psi2) = (u1_0, -i u2_0), A2=A3=0
      At x=+L: (psi1, psi2) = exp(i delta_R) * (u1_0, +i u2_0), A2=A3=0
    Floating delta_R eliminates the spurious O(1/L) longitudinal supercurrent
    J_1 != 0 that arises when phi_S(+L) - phi_S(-L) is artificially pinned!
    Discretization: midpoint finite differences on cell centers i+1/2 (exact
    gauge-invariant structure, 2nd-order accurate in h = 2L/(N-1), strictly
    positive-definite quadratic form!).
    """
    u0, _ = ground_state(alpha, beta, gamma, eta)
    R_rot, Qr = rotate_Q(Q_cryst, n_hat)
    Q11, Q22, Q12 = Qr[0], Qr[1], Qr[2]
    Q_t = [[Q11, Q12], [Q12.T, Q22]]

    x = np.linspace(-L, L, N)
    h = x[1] - x[0]

    # Left boundary fixed (global gauge fixing); right boundary phase delta_R floats freely!
    bc_L = np.array([u0[0], 0.0, 0.0, -u0[1], 0.0, 0.0])

    # Initial guess: smooth interpolation of phi_12 from -pi/2 to +pi/2
    w_init = 2.5
    if winding == +1:
        # through 0: phi_12 = (pi/2) * tanh(x / w_init)
        phi12 = 0.5 * np.pi * np.tanh(x / w_init)
    else:
        # through -pi: -pi/2 -> -pi -> -3pi/2 = +pi/2
        phi12 = -0.5 * np.pi - 0.5 * np.pi * (1.0 + np.tanh(x / w_init))
    psi1_0 = u0[0] * np.ones(N, dtype=complex)
    psi2_0 = u0[1] * np.exp(1j * phi12)
    z_int = np.zeros((N - 2, 6))
    z_int[:, 0] = psi1_0[1:-1].real
    z_int[:, 1] = psi1_0[1:-1].imag
    z_int[:, 2] = psi2_0[1:-1].real
    z_int[:, 3] = psi2_0[1:-1].imag
    z0 = np.concatenate([z_int.ravel(), np.array([0.0])])  # last entry is delta_R

    # Pre-unpack matrix entries for fast vectorized energy + exact gradient
    q11 = np.array([[Q_t[a][b][0, 0] for b in range(2)] for a in range(2)])
    q12 = np.array([[Q_t[a][b][0, 1] for b in range(2)] for a in range(2)])
    q13 = np.array([[Q_t[a][b][0, 2] for b in range(2)] for a in range(2)])
    q22 = np.array([[Q_t[a][b][1, 1] for b in range(2)] for a in range(2)])
    q23 = np.array([[Q_t[a][b][1, 2] for b in range(2)] for a in range(2)])
    q33 = np.array([[Q_t[a][b][2, 2] for b in range(2)] for a in range(2)])

    a1, a2 = alpha
    b1, b2 = beta
    # Bulk energy density F0 for subtracting normalized wall tension
    F0 = (a1 * u0[0]**2 + a2 * u0[1]**2 + 0.5 * b1 * u0[0]**4 + 0.5 * b2 * u0[1]**4
          + (gamma - eta / 8.0) * u0[0]**2 * u0[1]**2)

    # Precondition global phase dR = dR_scale * z[-1] to match O(1/h) vs O(1/L) Hessian scaling
    dR_scale = np.sqrt(2.0 * L / h)
    def make_bc_R(dR):
        cR, sR = np.cos(dR), np.sin(dR)
        # exp(i dR) * (u0[0], i u0[1]) = (u0[0](cR + i sR), u0[1](-sR + i cR))
        return np.array([u0[0] * cR, u0[0] * sR, -u0[1] * sR, u0[1] * cR, 0.0, 0.0])

    def energy_and_grad(z):
        dR = dR_scale * z[-1]
        F_full = np.empty((N, 6))
        F_full[0] = bc_L
        F_full[-1] = make_bc_R(dR)
        F_full[1:-1] = z[:-1].reshape(N - 2, 6)
        psi = np.stack([F_full[:, 0] + 1j * F_full[:, 1],
                        F_full[:, 2] + 1j * F_full[:, 3]], axis=1)  # (N, 2)
        A2 = F_full[:, 4]
        A3 = F_full[:, 5]

        # Midpoint values & derivatives (N-1 intervals)
        dpsi_1 = (psi[1:] - psi[:-1]) / h        # (N-1, 2)
        psi_m = 0.5 * (psi[1:] + psi[:-1])       # (N-1, 2)
        A2_m = 0.5 * (A2[1:] + A2[:-1])
        A3_m = 0.5 * (A3[1:] + A3[:-1])
        dA2 = (A2[1:] - A2[:-1]) / h
        dA3 = (A3[1:] - A3[:-1]) / h

        # Covariant derivatives D_i psi_a at midpoints: (N-1, 2, 3)
        D = np.empty((N - 1, 2, 3), dtype=complex)
        D[:, :, 0] = dpsi_1
        D[:, :, 1] = -1j * A2_m[:, None] * psi_m
        D[:, :, 2] = -1j * A3_m[:, None] * psi_m

        # Gradient energy density: 0.5 * Re sum_{a,b,i,j} Q^{ab}_{ij} (D_i psi_a)^* (D_j psi_b)
        # Compute W_{a,i} = sum_{b,j} Q^{ab}_{ij} D_{b,j}
        W = np.zeros_like(D)
        for a in range(2):
            for b in range(2):
                Qab = Q_t[a][b]
                W[:, a, :] += D[:, b, :] @ Qab.T
        E_grad = 0.5 * h * np.sum((D.conj() * W).real)

        # Magnetic energy: 0.5 * (dA2^2 + dA3^2)
        E_mag = 0.5 * h * np.sum(dA2**2 + dA3**2)

        # Potential energy at interior nodes (plus half endpoints -> constant)
        p1 = psi[1:-1, 0]; p2 = psi[1:-1, 1]
        r1sq = p1.real**2 + p1.imag**2
        r2sq = p2.real**2 + p2.imag**2
        # (eta/8) |psi1|^2 |psi2|^2 cos(2(phi1-phi2)) = (eta/8) Re[(psi1^* psi2)^2]
        ov = np.conj(p1) * p2
        ov2 = ov * ov
        E_pot = h * np.sum(
            a1 * r1sq + a2 * r2sq + 0.5 * b1 * r1sq**2 + 0.5 * b2 * r2sq**2
            + gamma * r1sq * r2sq + (eta / 8.0) * ov2.real - F0
        )
        E_tot = E_grad + E_mag + E_pot

        # Exact analytic gradient w.r.t. D_{a,i} (dE_grad/d(D_{a,i}^*) = h * W_{a,i} -> real/imag grad = h * W)
        # Because Q is Hermitian: d(0.5 * D^H Q D)/d(Re D) = Re(Q D), d/d(Im D) = Im(Q D)!
        g_psi = np.zeros((N, 2), dtype=complex)
        g_A2 = np.zeros(N)
        g_A3 = np.zeros(N)

        # From D_1 = (psi[1:] - psi[:-1])/h
        g_psi[1:] += W[:, :, 0]
        g_psi[:-1] -= W[:, :, 0]
        # From D_2 = -i A2_m psi_m: d(Re(W^* D2)) = Re(W^* (-i A2_m dpsi_m - i psi_m dA2_m))
        #   -> d/d(psi_m) = +i A2_m W[:, :, 1],  d/d(A2_m) = Im(sum_a W^* psi_m) = Re(sum_a W^* (-i psi_m))
        g_dpsi2 = h * (0.5 * 1j * A2_m[:, None] * W[:, :, 1])
        g_dpsi3 = h * (0.5 * 1j * A3_m[:, None] * W[:, :, 2])
        g_psi[1:] += g_dpsi2 + g_dpsi3
        g_psi[:-1] += g_dpsi2 + g_dpsi3

        g_dA2m = 0.5 * h * np.sum((W[:, :, 1].conj() * (-1j * psi_m)).real, axis=1)
        g_dA3m = 0.5 * h * np.sum((W[:, :, 2].conj() * (-1j * psi_m)).real, axis=1)
        g_A2[1:] += g_dA2m; g_A2[:-1] += g_dA2m
        g_A3[1:] += g_dA3m; g_A3[:-1] += g_dA3m

        # Magnetic energy gradient
        g_A2[1:] += dA2; g_A2[:-1] -= dA2
        g_A3[1:] += dA3; g_A3[:-1] -= dA3

        # Potential gradient at interior nodes (dF_p / d(Re psi) + i dF_p / d(Im psi) = 2 dF_p / d(psi^*))
        # Check: d/dp1^* Re((p1^* p2)^2) = d/dp1^* 0.5[(p1^* p2)^2 + (p1 p2^*)^2] = (p1^* p2) p2 = ov * p2!
        # Factor 2 for real/imag grad: 2 * (eta/8) * ov * p2 = (eta/4) * ov * p2!
        dp1 = (a1 + b1 * r1sq + gamma * r2sq) * p1 + (eta / 8.0) * (ov * p2)
        dp2 = (a2 + b2 * r2sq + gamma * r1sq) * p2 + (eta / 8.0) * (np.conj(ov) * p1)
        g_psi[1:-1, 0] += 2.0 * h * dp1
        g_psi[1:-1, 1] += 2.0 * h * dp2

        g = np.empty((N - 2, 6))
        g[:, 0] = g_psi[1:-1, 0].real
        g[:, 1] = g_psi[1:-1, 0].imag
        g[:, 2] = g_psi[1:-1, 1].real
        g[:, 3] = g_psi[1:-1, 1].imag
        g[:, 4] = g_A2[1:-1]
        g[:, 5] = g_A3[1:-1]
        # Exact derivative w.r.t. scaled free right-boundary global phase z[-1] = dR / dR_scale
        g_dR = dR_scale * float((g_psi[-1, 0].conj() * (1j * psi[-1, 0])
                                 + g_psi[-1, 1].conj() * (1j * psi[-1, 1])).real)
        return float(E_tot), np.concatenate([g.ravel(), np.array([g_dR])])

    # Also allow high maxiter and maxcor=40 so global-phase mode converges cleanly everywhere
    res = minimize(energy_and_grad, z0, jac=True, method='L-BFGS-B',
                   options={'gtol': gtol, 'ftol': 1e-15, 'maxiter': max(maxiter, 15000), 'maxcor': 40})
    dR_opt = float(dR_scale * res.x[-1])
    F_full = np.empty((N, 6))
    F_full[0] = bc_L; F_full[-1] = make_bc_R(dR_opt); F_full[1:-1] = res.x[:-1].reshape(N - 2, 6)
    psi = np.stack([F_full[:, 0] + 1j * F_full[:, 1], F_full[:, 2] + 1j * F_full[:, 3]], axis=1)
    A2, A3 = F_full[:, 4], F_full[:, 5]
    # Magnetic field at midpoints x_m in rotated frame: B = (0, -dA3/dx1, +dA2/dx1)
    x_m = 0.5 * (x[1:] + x[:-1])
    B_rot = np.stack([np.zeros(N - 1), -(A3[1:] - A3[:-1]) / h, (A2[1:] - A2[:-1]) / h], axis=1)
    B_mag = np.linalg.norm(B_rot, axis=1)
    idx_max = int(np.argmax(B_mag))
    B_max = float(B_mag[idx_max])
    B_max_vec = B_rot[idx_max]
    # Total flux (should be ~0)
    flux_rot = np.sum(B_rot, axis=0) * h
    # Twisting angle relative to B_max_vec (over region where |B| > 1e-3 * B_max)
    mask_tw = B_mag > 1e-3 * max(B_max, 1e-12)
    if B_max > 1e-8 and np.any(mask_tw):
        b_u = B_max_vec / B_max
        dots = np.abs(B_rot[mask_tw] @ b_u) / B_mag[mask_tw]
        cross = np.linalg.norm(np.cross(B_rot[mask_tw], b_u), axis=1) / B_mag[mask_tw]
        tw_deg = np.degrees(np.arctan2(cross, dots))
        tw_max_deg = float(np.max(tw_deg))
    else:
        tw_max_deg = 0.0

    # Also compute the UNSCREENED Biot-Savart field from the exact same matter-driven current J_m(x)!
    # Exact Ampere law: d_1 B_2 = +J_3, d_1 B_3 = -J_2, where
    #   J_i = Im(Q^{ab}_{ij} psi_a^* D_j psi_b) = J_i^{matter} - R_avg_{ij} A_j
    #   with J_i^{matter} = Im(Q^{ab}_{i1} psi_a^* d_1 psi_b + Q^{ab}_{ij} psi_a^* (-i) d_b(d_j phi_b) ...)
    # Cleanest gauge-invariant decomposition: J_i = Im(Q^{ab}_{ij} psi_a^* (d_j - i A_j) psi_b)
    #   In gauge A1=0, write psi_a = rho_a e^{i phi_a}, phi_S = (phi1+phi2)/2, p_j = A_j - d_j phi_S.
    #   Then J_i = J_i^{matter} - <R>_{ij} p_j (with exact screening current -<R>_{ij} p_j)!
    #   So J_i^{matter}(x_m) = Im(Q^{ab}_{ij} rho_a e^{-i d_a phi_R} (d_j rho_b + i rho_b d_b d_j phi_R) e^{i d_b phi_R})
    #   Equivalently: J_i^{matter} = J_i^{total} + <R_local>_{ij} p_j,
    #   where p_2 = A2, p_3 = A3 (since phi_S is independent of x2, x3!), and p_1 = -d_1 phi_S!
    rho = np.abs(psi)
    rho_m = 0.5 * (rho[1:] + rho[:-1])
    phi_raw = np.unwrap(np.angle(psi), axis=0)
    phiS = 0.5 * (phi_raw[:, 0] + phi_raw[:, 1])
    phiR = 0.5 * (phi_raw[:, 0] - phi_raw[:, 1])
    dphiS_1 = (phiS[1:] - phiS[:-1]) / h
    dphiR_1 = (phiR[1:] - phiR[:-1]) / h
    drho_1 = (rho[1:] - rho[:-1]) / h
    # Matter-driven current (setting gauge-invariant vector p = 0)
    J_mat = np.zeros((N - 1, 3))
    c2 = np.cos(2.0 * phiR); s2 = np.sin(2.0 * phiR)
    c2m = 0.5 * (c2[1:] + c2[:-1]); s2m = 0.5 * (s2[1:] + s2[:-1])
    d_sgn = [1.0, -1.0]
    for a in range(2):
        for b in range(2):
            # exp(i (d_b - d_a) phiR): for (0,1): exp(-2i phiR) = c2 - i s2; for (1,0): c2 + i s2
            if a == b:
                ReQ, ImQ = 1.0, 0.0
            elif a == 0:
                ReQ, ImQ = c2m, -s2m
            else:
                ReQ, ImQ = c2m, +s2m
            Qab = Q_t[a][b]
            # J_i^{matter} += Im( (ReQ + i ImQ) Qab[i,0] * rho_a * (drho_b + i rho_b d_b dphiR_1) )
            for i in range(3):
                val = (ReQ + 1j * ImQ) * Qab[i, 0] * rho_m[:, a] * (drho_1[:, b] + 1j * d_sgn[b] * rho_m[:, b] * dphiR_1)
                J_mat[:, i] += val.imag
    # Enforce exact longitudinal current conservation J_1 = 0 to eliminate p_1 = -d_1 phi_S:
    #   J_i^{eff,matter} = J_i^{matter} - (<R_local>_{i1} / <R_local>_{11}) * J_1^{matter}
    R_loc = np.zeros((N - 1, 3, 3))
    for a in range(2):
        for b in range(2):
            ReQ = 1.0 if a == b else c2m
            R_loc += (rho_m[:, a] * rho_m[:, b] * ReQ)[:, None, None] * Q_t[a][b][None, :, :]
    J_eff = J_mat - (R_loc[:, :, 0] / np.maximum(R_loc[:, 0, 0], 1e-12)[:, None]) * J_mat[:, 0:1]
    # Subtract tiny constant average so J_eff integrates cleanly (exact boundary value 0)
    B_unscr_2 = np.cumsum(J_eff[:, 2]) * h
    B_unscr_3 = -np.cumsum(J_eff[:, 1]) * h
    B_unscr_2 -= 0.5 * (B_unscr_2[0] + B_unscr_2[-1])
    B_unscr_3 -= 0.5 * (B_unscr_3[0] + B_unscr_3[-1])
    B_unscr_mag = np.sqrt(B_unscr_2**2 + B_unscr_3**2)
    B_unscr_max = float(np.max(B_unscr_mag))
    # Also compute screening ratio and half-max width of B_mag
    half_mask = B_mag >= 0.5 * B_max if B_max > 1e-10 else np.zeros_like(B_mag, dtype=bool)
    fwhm_peak = float(np.sum(half_mask) * h)
    # Note: for odd B(x), there are two lobes; define lobe FWHM as half total width above 0.5 B_max
    lobe_width = 0.5 * fwhm_peak
    # Also verify exact longitudinal current conservation J_1(x) == 0 across the wall
    # In midpoint scheme: J_1 = Im sum_{a,b,j} Q^{ab}_{1j} psi_m[a]^* D_{b,j}
    dpsi_1_f = (psi[1:] - psi[:-1]) / h
    psi_m_f = 0.5 * (psi[1:] + psi[:-1])
    D_f = np.empty((N - 1, 2, 3), dtype=complex)
    D_f[:, :, 0] = dpsi_1_f
    D_f[:, :, 1] = -1j * (0.5 * (A2[1:] + A2[:-1]))[:, None] * psi_m_f
    D_f[:, :, 2] = -1j * (0.5 * (A3[1:] + A3[:-1]))[:, None] * psi_m_f
    J1_full = np.zeros(N - 1)
    for a in range(2):
        for b in range(2):
            val = np.zeros(N - 1, dtype=complex)
            for j in range(3):
                val += Q_t[a][b][0, j] * D_f[:, b, j]
            J1_full += (psi_m_f[:, a].conj() * val).imag
    J1_max = float(np.max(np.abs(J1_full)))
    phi12_out = np.unwrap(np.angle(psi[:, 1]) - np.angle(psi[:, 0]))
    final_winding = "acw" if float(phi12_out[-1] - phi12_out[0]) > 0.0 else "cw"
    return {
        "success": bool(res.success),
        "nit": int(res.nit),
        "grad_inf": float(np.max(np.abs(res.jac))),
        "delta_R_deg": float(np.degrees(dR_opt)),
        "J1_max": J1_max,
        "energy": float(res.fun),
        "final_winding": final_winding,
        "B_max_dim": B_max,
        "B_unscr_max_dim": B_unscr_max,
        "screening_ratio": float(B_max / B_unscr_max) if B_unscr_max > 1e-12 else 1.0,
        "B_max_vec_cryst": (R_rot @ B_max_vec).tolist(),
        "x_at_max": float(x_m[idx_max]),
        "flux_residual_max": float(np.max(np.abs(flux_rot))),
        "twisting_max_deg": tw_max_deg,
        "lobe_fwhm_dim": lobe_width,
        "x_m": x_m,
        "B_rot": B_rot,
        "B_mag": B_mag,
        "rho": rho,
        "phi12": phi12_out,
    }


def current_sheet_screening_vs_kappa(kappa_list):
    """
    Exact analytical-plus-quadrature screening factor for a localized spontaneous
    current sheet of core width xi (e.g., chiral/twin boundary, odd in x):
      J_y^matter(x) = J0 * (x/xi) * exp(-x^2 / (2 xi^2)).
    Unscreened field:
      B_z^unscr(x) = mu0 * int_{-inf}^x J_y^matter(x') dx' = -mu0 J0 xi * exp(-x^2 / (2 xi^2))
      (Wait: that's EVEN, peak |B_unscr| = mu0 J0 xi at x=0!)
    Screened field solves (lam^2 d_x^2 - 1) B_z = lam^2 d_x (-mu0 J_y^matter) = -mu0 lam^2 J_y'(x)
    Wait: check sign! d_x(B_z) = mu0 (J_y^matter - lam^-2 A_y), d_x A_y = B_z
          => d_x^2 B_z - lam^-2 B_z = mu0 d_x J_y^matter!
          (Test: for J_y = J0 delta(x), B_z = (mu0 J0 / 2) sgn(x) e^{-|x|/lam},
           B_z' = mu0 J0 delta(x) - (mu0 J0 / 2 lam) e^{-|x|/lam}, B_z'' - lam^-2 B_z = mu0 J0 delta'(x)! EXACT!)
    Solve via exact Fourier transform (even in k -> cosine transform!):
      B_z^scr(x) / (mu0 J0 xi) = -(2/pi) int_0^inf [ k^2 xi^2 / (k^2 xi^2 + kappa^-2) ] * sqrt(pi/2) * exp(-k^2 xi^2 / 2) * cos(k x) d(k xi)
      Check kappa -> inf (lam -> inf, unscreened):
        -(2/pi) * sqrt(pi/2) * int_0^inf exp(-u^2/2) cos(u x/xi) du = -exp(-x^2/(2 xi^2))! EXACT!
      Check kappa << 1 (type-I, lam << xi):
        B_z^scr(0) / (mu0 J0 xi) = -kappa^2 * sqrt(2/pi) int_0^inf u^2 exp(-u^2/2) du = -kappa^2!
        (Because B_z^scr(x) = -mu0 lam^2 J_y'(x) = -mu0 lam^2 J0/xi * (1 - x^2/xi^2) e^{-x^2/(2 xi^2)}, at x=0: -kappa^2!)
    """
    rows = []
    for kap in kappa_list:
        def b_scr_at(z):
            val, _ = quad(lambda u: (u**2 / (u**2 + kap**(-2))) * np.exp(-0.5 * u**2) * np.cos(u * z),
                          0.0, 12.0, epsabs=1e-13, epsrel=1e-11, limit=200)
            return -np.sqrt(2.0 / np.pi) * val
        zs = np.linspace(0.0, max(6.0, 3.0 * kap), 120)
        b0 = abs(b_scr_at(0.0))
        # Also compute exact asymptotic small-kappa: B_scr(0)/B_unscr(0) = 1 - sqrt(pi/2)/kap * exp(1/(2 kap^2)) * erfc(1/(sqrt(2) kap))
        # Check integral of u^2/(u^2+a^2) e^{-u^2/2}: 1 - a^2/(u^2+a^2) -> 1 - a * sqrt(pi/2) e^{a^2/2} erfc(a/sqrt(2))!
        from scipy.special import erfcx
        a = 1.0 / kap
        b0_exact = 1.0 - a * np.sqrt(np.pi / 2.0) * erfcx(a / np.sqrt(2.0))
        assert abs(b0 - b0_exact) < 1e-10, (kap, b0, b0_exact)
        # Profile robustness check: odd sech current sheet J_y(x) = J0 * tanh(x/xi) * sech(x/xi),
        # unscreened B_z(x) = -mu0 J0 xi * sech(x/xi), Fourier transform sqrt(pi/2)*sech(pi k xi / 2).
        b0_sech, _ = quad(lambda u: (u**2 / (u**2 + kap**(-2))) / np.cosh(0.5 * np.pi * u),
                          0.0, 20.0, epsabs=1e-13, epsrel=1e-11, limit=200)
        rows.append({
            "kappa": float(kap),
            "B_scr_0_over_B_unscr_0": float(b0_exact),
            "B_scr_0_over_B_unscr_0_sech": float(b0_sech),
            "small_kappa_approx_kappa2": float(kap**2),
        })
    return rows


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    print("=== 1. Benchmark: Speight, Winyard & Babaev (arXiv:2106.00475) Appendix A ===")
    alpha = [-0.5, -0.5]
    beta = [4.0, 6.0]
    gamma = 1.5
    eta = 1.0
    Q_sis = [np.diag([4.0, 4.0, 0.3]), np.diag([0.5, 0.5, 2.0]), np.diag([1.0, 1.0, 0.2])]
    Q_sid = [np.diag([4.0, 4.0, 0.3]), np.diag([0.5, 0.5, 2.0]), np.diag([1.0, -1.0, 0.2])]

    # H_c2 benchmark check
    hc2_sis_basal = compute_hc2(Q_sis, alpha, [1.0, 0.0, 0.0])
    hc2_sis_c = compute_hc2(Q_sis, alpha, [0.0, 0.0, 1.0])
    hc2_sid_c = compute_hc2(Q_sid, alpha, [0.0, 0.0, 1.0])
    hc2_sid_a = compute_hc2(Q_sid, alpha, [1.0, 0.0, 0.0])
    hc2_sid_110 = compute_hc2(Q_sid, alpha, [1.0, 1.0, 0.0])
    print(f"  H_c2 s+is: basal={hc2_sis_basal:.4f} (paper: 1.6468), c={hc2_sis_c:.4f} (paper: 4.2656)")
    print(f"  H_c2 s+id: c={hc2_sid_c:.4f} (paper: 2.6596), a={hc2_sid_a:.4f}, [110]={hc2_sid_110:.4f} (paper min: 1.0245)")

    # Linearized modes at theta=0, phi=pi/4 for s+id (Sec. III.3 of 2106.00475)
    _, modes_sid = linearized_modes(Q_sid, alpha, beta, gamma, eta, [1.0, 1.0, 0.0])
    print("  s+id linearized modes at n=[1,1,0]/sqrt(2) (paper: 0.33, 0.39, 0.65+-0.084i, 1.63):")
    for m in modes_sid:
        print(f"    mu={m['mu_re']:.4f} + {m['mu_im']:+.4f}i, mix={m['mix_angle_deg']:5.2f} deg, B_dir={np.round(m['B_dir_cryst'], 3)}")

    # Note: make sure all benchmark & LaNiC2 solves use tight gtol=1e-10, maxiter=5000
    bench_cases = [
        ("s+is_0.1736_0_0.9848_cw", Q_sis, [0.1736, 0.0, 0.9848], -1),
        ("s+is_0.1736_0_0.9848_acw", Q_sis, [0.1736, 0.0, 0.9848], +1),
        ("s+id_-0.5878_-0.8090_0_cw", Q_sid, [-0.5878, -0.8090, 0.0], -1),
        ("s+id_-0.500_-0.700_0.500_cw", Q_sid, [-0.5, -0.7, 0.5], -1),
        ("s+id_0.1736_0_0.9848_cw", Q_sid, [0.1736, 0.0, 0.9848], -1),
        ("s+id_1_0_0_axis_null", Q_sid, [1.0, 0.0, 0.0], -1),
    ]
    bench_res = {}
    for name, Qc, nh, wd in bench_cases:
        sol = solve_domain_wall_1d(Qc, alpha, beta, gamma, eta, nh, winding=wd, N=401, L=25.0, gtol=1e-10, maxiter=5000)
        hc2_ref = hc2_sis_basal if Qc is Q_sis else min(hc2_sid_a, hc2_sid_110)
        print(f"  {name:28s}: ok={sol['success']} nit={sol['nit']:4d} jac={sol['grad_inf']:.1e} E={sol['energy']:.6f} "
              f"B_max={sol['B_max_dim']:.6f} (B_max/Hc2={sol['B_max_dim']/hc2_ref:.4f}) "
              f"B_unscr={sol['B_unscr_max_dim']:.5f} scr={sol['screening_ratio']:.3f} "
              f"twist={sol['twisting_max_deg']:.1f} dR={sol['delta_R_deg']:+.1f} |J1|={sol['J1_max']:.1e} flux={sol['flux_residual_max']:.1e}")
        bench_res[name] = {k: v for k, v in sol.items() if not isinstance(v, np.ndarray)}

    print("\n=== 2. Convergence table on twisting s+id domain wall [-0.5,-0.7,0.5] (N and L, free delta_R) ===")
    conv_rows = []
    for N, L in [(101, 15.0), (201, 20.0), (401, 25.0), (801, 35.0), (1201, 45.0), (1601, 60.0)]:
        sol = solve_domain_wall_1d(Q_sid, alpha, beta, gamma, eta, [-0.5, -0.7, 0.5], winding=-1, N=N, L=L, gtol=1e-10, maxiter=5000)
        row = {"N": N, "L": L, "h": round(2 * L / (N - 1), 4), "ok": sol["success"], "jac": sol["grad_inf"],
               "E": sol["energy"], "B_max": sol["B_max_dim"], "twist_deg": sol["twisting_max_deg"],
               "delta_R_deg": sol["delta_R_deg"], "J1_max": sol["J1_max"], "flux_res": sol["flux_residual_max"]}
        conv_rows.append(row)
        print(f"  N={N:4d}, L={L:4.1f}, h={row['h']:.4f}: ok={row['ok']} E={row['E']:.8f}, B_max={row['B_max']:.8f}, "
              f"twist={row['twist_deg']:.2f} deg, dR={row['delta_R_deg']:+6.2f} deg, |J1|={row['J1_max']:.1e}, flux={row['flux_res']:.1e}")

    print("\n=== 3. Orthorhombic C_{2v} LaNiC2-calibrated two-component GL domain walls ===")
    # Calibration to Sundar et al. (arXiv:2011.02503):
    #   H_c2^{||a} = 1530 Oe, lam_bc = 154.8 nm, xi_bc = 46.4 nm -> kappa_bc = 3.336
    #   Two gaps: Delta_1 / Delta_2 = 1.82 / 0.77 = 2.364
    # In dimensionless GL units, set alpha1=-1, alpha2=-0.35, beta1=1, beta2=1, gamma=0.1,
    # and scale Q^{11}, Q^{22} so that kappa_eff = lam_bc / xi_bc = 3.34!
    # Check: if Q^{aa} ~ q0, then u_0 ~ 1, lam_dim ~ 1/sqrt(q0), xi_dim ~ sqrt(q0), so kappa = lam/xi ~ 1/q0!
    # Thus q0 ~ 1/3.34 ~ 0.30 gives kappa ~ 3.34! Refine exact scale factor after computing H_c2^{||a} and <R>_{bc}!
    alpha_lnc = [-1.0, -0.35]
    beta_lnc = [1.0, 1.0]
    gamma_lnc = 0.05
    eta_lnc = 1.0
    u_lnc, _ = ground_state(alpha_lnc, beta_lnc, gamma_lnc, eta_lnc)
    print(f"  LaNiC2 condensate amplitudes (u1, u2) = {np.round(u_lnc, 4)}, ratio u1/u2 = {u_lnc[0]/u_lnc[1]:.3f} (Delta1/Delta2=2.36)")

    # Base orthorhombic stiffness (representative a, b, c anisotropy ~ 1 : 0.7 : 1.6)
    q_base = 0.085
    def make_lnc_Q(s12=0.25, sign_y=+1.0, aniso_b=0.70, aniso_c=1.60, eta_val=1.0):
        # Component 1 heavier along b, lighter along c; Component 2 opposite (necessary for mode mixing!)
        Q11 = q_base * np.diag([1.0, aniso_b, aniso_c])
        Q22 = q_base * np.diag([0.55, 1.35 * aniso_b, 0.35 * aniso_c])
        Q12 = s12 * np.sqrt(Q11 * Q22)
        Q12[1, 1] *= sign_y
        return [Q11, Q22, Q12]

    # Calibrate physical units for reference case (s12=0.25, sign_y=-1, eta=1.0)
    Q_ref = make_lnc_Q(s12=0.25, sign_y=-1.0)
    hc2_a_dim = compute_hc2(Q_ref, alpha_lnc, [1.0, 0.0, 0.0])
    # Penetration depths along b, c: lam_j = 1/sqrt(<R>_jj)
    Ravg_ref = u_lnc[0]**2 * Q_ref[0] + u_lnc[1]**2 * Q_ref[1]
    lam_bc_dim = (Ravg_ref[1, 1] * Ravg_ref[2, 2]) ** (-0.25)
    # Physical calibration:
    #   H_c2^{||a} = 1530 G  =>  B_scale_G = 1530.0 / hc2_a_dim
    #   lam_bc = 154.8 nm    =>  ell_0_nm  = 154.8 / lam_bc_dim
    # Check implied kappa_bc = lam_bc_dim * sqrt(hc2_a_dim)!
    kappa_ref = lam_bc_dim * np.sqrt(hc2_a_dim)
    print(f"  Calibration (q_base={q_base}): hc2_a_dim={hc2_a_dim:.3f}, lam_bc_dim={lam_bc_dim:.3f}, kappa_bc={kappa_ref:.3f} (exp: 3.336)")
    # Adjust q_base so kappa_bc matches 3.336 exactly! (kappa scales as 1/q_base!)
    q_base = q_base * (kappa_ref / 3.336)
    Q_ref = make_lnc_Q(s12=0.25, sign_y=-1.0)
    hc2_a_dim = compute_hc2(Q_ref, alpha_lnc, [1.0, 0.0, 0.0])
    Ravg_ref = u_lnc[0]**2 * Q_ref[0] + u_lnc[1]**2 * Q_ref[1]
    lam_bc_dim = (Ravg_ref[1, 1] * Ravg_ref[2, 2]) ** (-0.25)
    kappa_ref = lam_bc_dim * np.sqrt(hc2_a_dim)
    B_scale_G = 1530.0 / hc2_a_dim
    ell_0_nm = 154.8 / lam_bc_dim
    print(f"  Recalibrated (q_base={q_base:.5f}): hc2_a_dim={hc2_a_dim:.3f}, lam_bc_dim={lam_bc_dim:.3f}, "
          f"kappa_bc={kappa_ref:.4f}, B_scale={B_scale_G:.2f} G, ell_0={ell_0_nm:.2f} nm")

    # Sweep Q^12 strength s12, sign_y (s+is-like vs s+id-like), eta, and orientation n_hat!
    lnc_dw_results = []
    # 1. Orientation scan at s12=0.25, sign_y=-1 (all three orthorhombic principal axes + off-axis directions)
    orient_cases = [
        ("[1,0,0]", [1., 0., 0.]),
        ("[0,1,0]", [0., 1., 0.]),
        ("[0,0,1]", [0., 0., 1.]),
        ("[1,1,0]", [1., 1., 0.]),
        ("[1,0,1]", [1., 0., 1.]),
        ("[0,1,1]", [0., 1., 1.]),
        ("[1,1,1]", [1., 1., 1.]),
        ("[0.58,0.81,0]", [0.58, 0.81, 0.0]),
    ]
    print("\n  Orientation scan (s12=0.25, sign_y=-1, eta=1.0):")
    saved_profile = None
    for oname, nh in orient_cases:
        sol_cw = solve_domain_wall_1d(Q_ref, alpha_lnc, beta_lnc, gamma_lnc, eta_lnc, nh, winding=-1, N=401, L=30.0, gtol=1e-10, maxiter=5000)
        sol_acw = solve_domain_wall_1d(Q_ref, alpha_lnc, beta_lnc, gamma_lnc, eta_lnc, nh, winding=+1, N=401, L=30.0, gtol=1e-10, maxiter=5000)
        sol = sol_cw if sol_cw["energy"] <= sol_acw["energy"] else sol_acw
        _, modes = linearized_modes(Q_ref, alpha_lnc, beta_lnc, gamma_lnc, eta_lnc, nh)
        ell1_nm = modes[0]["length_re"] * ell_0_nm
        B_max_G = sol["B_max_dim"] * B_scale_G
        B_unscr_G = sol["B_unscr_max_dim"] * B_scale_G
        lobe_nm = sol["lobe_fwhm_dim"] * ell_0_nm
        row = {
            "group": "orientation_scan", "label": oname, "s12": 0.25, "sign_y": -1, "eta": eta_lnc,
            "ok": sol["success"], "jac": sol["grad_inf"], "delta_R_deg": sol["delta_R_deg"], "J1_max": sol["J1_max"],
            "B_max_G": B_max_G, "B_unscr_max_G": B_unscr_G, "screening_ratio": sol["screening_ratio"],
            "lobe_fwhm_nm": lobe_nm, "ell_dom_nm": ell1_nm, "twist_deg": sol["twisting_max_deg"],
            "flux_res_G": sol["flux_residual_max"] * B_scale_G, "min_winding": sol["final_winding"],
            "energy": sol["energy"], "energy_cw": sol_cw["energy"], "energy_acw": sol_acw["energy"],
        }
        lnc_dw_results.append(row)
        print(f"    {oname:14s}: ok={sol['success']} E={sol['energy']:.6f} ({row['min_winding']}) B_max={B_max_G:6.2f} G, "
              f"B_unscr={B_unscr_G:6.2f} G, scr={sol['screening_ratio']:.3f}, lobe={lobe_nm:5.1f} nm, "
              f"ell1={ell1_nm:5.1f} nm, twist={sol['twisting_max_deg']:4.1f} deg, dR={sol['delta_R_deg']:+6.1f} deg")
        if oname == "[1,1,1]":
            saved_profile = {
                "x_nm": (sol["x_m"] * ell_0_nm).tolist(),
                "B_mag_G": (sol["B_mag"] * B_scale_G).tolist(),
                "B_rot_G": (sol["B_rot"] * B_scale_G).tolist(),
                "label": "LaNiC2_s12_0.25_signy_-1_111",
            }

    # 2. Coupling strength s12 & sign_y sweep at n=[1,1,1] (calibrated per s12 to H_c2||a=1530 G, lam_bc=154.8 nm)
    print("\n  Q^12 coupling sweep at n=[1,1,1] (calibrated per s12 to H_c2||a=1530 G, lam_bc=154.8 nm):")
    for s12 in [0.0, 0.05, 0.15, 0.25, 0.50]:
        for sy in ([+1.0] if s12 == 0.0 else [+1.0, -1.0]):
            Q_s = make_lnc_Q(s12=s12, sign_y=sy)
            hc2_s = compute_hc2(Q_s, alpha_lnc, [1.0, 0.0, 0.0])
            Bs = 1530.0 / hc2_s
            sol_cw = solve_domain_wall_1d(Q_s, alpha_lnc, beta_lnc, gamma_lnc, eta_lnc, [1., 1., 1.], winding=-1, N=401, L=30.0, gtol=1e-10, maxiter=5000)
            sol_acw = solve_domain_wall_1d(Q_s, alpha_lnc, beta_lnc, gamma_lnc, eta_lnc, [1., 1., 1.], winding=+1, N=401, L=30.0, gtol=1e-10, maxiter=5000)
            sol = sol_cw if sol_cw["energy"] <= sol_acw["energy"] else sol_acw
            row = {
                "group": "s12_sweep", "label": f"s12={s12:.2f},sy={sy:+.0f}", "s12": s12, "sign_y": sy, "eta": eta_lnc,
                "ok": sol["success"], "jac": sol["grad_inf"], "delta_R_deg": sol["delta_R_deg"], "J1_max": sol["J1_max"],
                "B_max_G": sol["B_max_dim"] * Bs, "B_unscr_max_G": sol["B_unscr_max_dim"] * Bs,
                "screening_ratio": sol["screening_ratio"], "lobe_fwhm_nm": sol["lobe_fwhm_dim"] * ell_0_nm,
                "twist_deg": sol["twisting_max_deg"], "flux_res_G": sol["flux_residual_max"] * Bs,
                "min_winding": sol["final_winding"],
                "energy": sol["energy"], "energy_cw": sol_cw["energy"], "energy_acw": sol_acw["energy"],
            }
            lnc_dw_results.append(row)
            print(f"    s12={s12:.2f}, sy={sy:+.0f}: ok={sol['success']} E={sol['energy']:.6f} ({row['min_winding']}) "
                  f"B_max={row['B_max_G']:6.2f} G, B_unscr={row['B_unscr_max_G']:6.2f} G, "
                  f"scr={row['screening_ratio']:.3f}, lobe={row['lobe_fwhm_nm']:5.1f} nm, twist={row['twist_deg']:4.1f} deg")
            if s12 == 0.05 and sy == -1.0:
                saved_profile_weak = {
                    "x_nm": (sol["x_m"] * ell_0_nm).tolist(),
                    "B_mag_G": (sol["B_mag"] * Bs).tolist(),
                    "B_rot_G": (sol["B_rot"] * Bs).tolist(),
                    "label": "LaNiC2_s12_0.05_signy_-1_111",
                }

    # Principal-axis wall energies for the weak-wall calibration (s12=0.05, sy=-1) used in Module 4
    print("\n  Principal-axis wall energies for weak wall (s12=0.05, sy=-1, eta=1.0):")
    Q_weak = make_lnc_Q(s12=0.05, sign_y=-1.0)
    weak_axis_energies = []
    for oname, nh in [("[1,0,0]", [1., 0., 0.]), ("[0,1,0]", [0., 1., 0.]), ("[0,0,1]", [0., 0., 1.])]:
        s_cw = solve_domain_wall_1d(Q_weak, alpha_lnc, beta_lnc, gamma_lnc, eta_lnc, nh, winding=-1, N=401, L=30.0, gtol=1e-10, maxiter=5000)
        s_acw = solve_domain_wall_1d(Q_weak, alpha_lnc, beta_lnc, gamma_lnc, eta_lnc, nh, winding=+1, N=401, L=30.0, gtol=1e-10, maxiter=5000)
        sol = s_cw if s_cw["energy"] <= s_acw["energy"] else s_acw
        weak_axis_energies.append({
            "label": oname, "s12": 0.05, "sign_y": -1, "eta": eta_lnc,
            "ok": sol["success"], "B_max_G": sol["B_max_dim"] * (1530.0 / compute_hc2(Q_weak, alpha_lnc, [1.0, 0.0, 0.0])),
            "min_winding": sol["final_winding"],
            "energy": sol["energy"], "energy_cw": s_cw["energy"], "energy_acw": s_acw["energy"],
        })
        print(f"    weak {oname:8s}: E={sol['energy']:.6f} (E_cw={s_cw['energy']:.6f}, E_acw={s_acw['energy']:.6f}), B_max={weak_axis_energies[-1]['B_max_G']:.3f} G")

    # 3. Phase-locking eta sweep (s12=0.25, sy=-1, n=[1,1,1]), checking both windings and keeping lower energy
    print("\n  Phase-locking eta sweep (s12=0.25, sy=-1, n=[1,1,1], both windings checked):")
    for et in [0.1, 0.3, 1.0, 2.5]:
        u_e, _ = ground_state(alpha_lnc, beta_lnc, gamma_lnc, et)
        R_e = u_e[0]**2 * Q_ref[0] + u_e[1]**2 * Q_ref[1]
        lam_e = (R_e[1, 1] * R_e[2, 2]) ** (-0.25)
        ell_e = 154.8 / lam_e
        kap_e = float(lam_e * np.sqrt(hc2_a_dim))
        sol_cw = solve_domain_wall_1d(Q_ref, alpha_lnc, beta_lnc, gamma_lnc, et, [1., 1., 1.], winding=-1, N=401, L=30.0, gtol=1e-10, maxiter=5000)
        sol_acw = solve_domain_wall_1d(Q_ref, alpha_lnc, beta_lnc, gamma_lnc, et, [1., 1., 1.], winding=+1, N=401, L=30.0, gtol=1e-10, maxiter=5000)
        sol = sol_cw if sol_cw["energy"] <= sol_acw["energy"] else sol_acw
        row = {
            "group": "eta_sweep", "label": f"eta={et:.1f}", "s12": 0.25, "sign_y": -1, "eta": et,
            "kappa_bc": kap_e, "ok": sol["success"], "jac": sol["grad_inf"],
            "delta_R_deg": sol["delta_R_deg"], "J1_max": sol["J1_max"],
            "B_max_G": sol["B_max_dim"] * B_scale_G, "B_unscr_max_G": sol["B_unscr_max_dim"] * B_scale_G,
            "screening_ratio": sol["screening_ratio"], "lobe_fwhm_nm": sol["lobe_fwhm_dim"] * ell_e,
            "twist_deg": sol["twisting_max_deg"], "flux_res_G": sol["flux_residual_max"] * B_scale_G,
            "min_winding": sol["final_winding"],
            "energy": sol["energy"], "energy_cw": sol_cw["energy"], "energy_acw": sol_acw["energy"],
        }
        lnc_dw_results.append(row)
        print(f"    eta={et:.1f}: ok={sol['success']} E={sol['energy']:.6f} ({row['min_winding']}; E_cw={sol_cw['energy']:.6f}, E_acw={sol_acw['energy']:.6f}) "
              f"B_max={row['B_max_G']:6.2f} G, B_unscr={row['B_unscr_max_G']:6.2f} G, "
              f"scr={row['screening_ratio']:.4f}, lobe={row['lobe_fwhm_nm']:5.1f} nm, twist={row['twist_deg']:4.1f} deg")

    # Convergence check for widest eta=0.1 wall (lower-energy winding +1) beyond N=401, L=30
    print("\n  Grid/domain convergence check for eta=0.1, winding=+1, n=[1,1,1]:")
    u_01, _ = ground_state(alpha_lnc, beta_lnc, gamma_lnc, 0.1)
    R_01 = u_01[0]**2 * Q_ref[0] + u_01[1]**2 * Q_ref[1]
    ell_01 = 154.8 / ((R_01[1, 1] * R_01[2, 2]) ** (-0.25))
    eta01_conv = []
    for N_c, L_c in [(401, 30.0), (801, 30.0), (801, 60.0)]:
        s_c = solve_domain_wall_1d(Q_ref, alpha_lnc, beta_lnc, gamma_lnc, 0.1, [1., 1., 1.], winding=+1, N=N_c, L=L_c, gtol=1e-10, maxiter=5000)
        crow = {
            "N": N_c, "L": L_c, "h": round(2 * L_c / (N_c - 1), 4), "ok": s_c["success"],
            "energy": s_c["energy"], "B_max_G": s_c["B_max_dim"] * B_scale_G,
            "B_unscr_max_G": s_c["B_unscr_max_dim"] * B_scale_G,
            "screening_ratio": s_c["screening_ratio"],
            "lobe_fwhm_nm": s_c["lobe_fwhm_dim"] * ell_01,
            "twist_deg": s_c["twisting_max_deg"], "delta_R_deg": s_c["delta_R_deg"],
        }
        eta01_conv.append(crow)
        print(f"    N={N_c:4d}, L={L_c:4.1f}: E={crow['energy']:.7f}, B_max={crow['B_max_G']:.4f} G, "
              f"scr={crow['screening_ratio']:.5f}, lobe={crow['lobe_fwhm_nm']:.2f} nm, dR={crow['delta_R_deg']:+.2f} deg")

    # 4. Exact single-component current-sheet screening vs kappa (type-I Re vs LaNiC2 vs type-II Re powder)
    print("\n=== 4. Exact current-sheet screening factor B_scr(0) / B_unscr(0) vs kappa ===")
    kappas = [0.1, 0.2, 0.35, 0.5, 0.707, 1.0, 2.0, 3.34, 5.0, 10.0, 20.0, 50.0]
    cs_rows = current_sheet_screening_vs_kappa(kappas)
    for r in cs_rows:
        print(f"  kappa={r['kappa']:6.3f}: Gauss={r['B_scr_0_over_B_unscr_0']:.4f}, sech={r['B_scr_0_over_B_unscr_0_sech']:.4f} (small-kappa ~ kappa^2 = {r['small_kappa_approx_kappa2']:.4f})")

    out = {
        "benchmark_2106_00475": {
            "hc2": {"sis_basal": hc2_sis_basal, "sis_c": hc2_sis_c, "sid_c": hc2_sid_c, "sid_a": hc2_sid_a, "sid_110": hc2_sid_110},
            "linearized_sid_110": modes_sid,
            "domain_walls": bench_res,
            "convergence_NL": conv_rows,
        },
        "lanic2_calibration": {
            "q_base": q_base, "u0": u_lnc.tolist(), "hc2_a_dim": hc2_a_dim,
            "lam_bc_dim": lam_bc_dim, "kappa_bc": kappa_ref,
            "B_scale_G": B_scale_G, "ell_0_nm": ell_0_nm,
        },
        "lanic2_domain_walls": lnc_dw_results,
        "weak_wall_principal_axes": weak_axis_energies,
        "eta0p1_convergence_NL": eta01_conv,
        "current_sheet_screening_vs_kappa": cs_rows,
    }
    m2_path = os.path.join(out_dir, "module2_results.json")
    dw_path = os.path.join(out_dir, "dw_profiles.json")
    with open(m2_path, "w") as f:
        json.dump(out, f, indent=2)
    with open(dw_path, "w") as f:
        json.dump({"strong": saved_profile, "weak": saved_profile_weak}, f)
    print(f"\nSaved {m2_path} and {dw_path}")


if __name__ == "__main__":
    main()
