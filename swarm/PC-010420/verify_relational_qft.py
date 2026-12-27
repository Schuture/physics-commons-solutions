#!/usr/bin/env python3
"""Reproduce the numerical examples in Section 6 of PC-010420.

Run from this folder on one CPU thread with the command in solution.md.
This script overwrites verification_data.json beside itself.

The four suites exercise the Gaussian coherent kernel, the coupled
symplectic lattice, continuum quadrature in 1+1 dimensions and a local
spin circuit. They illustrate the calculations. The general causal and
Hilbert-Schmidt estimates are analytical results in Sections 2 and 3.
"""

import json
import math
import os
import numpy as np
from scipy import linalg, special
from scipy.integrate import trapezoid


# ==============================================================================
# Part 1: Gaussian Bargmann kernel algebra for canonical Bogoliubov unitaries
# ==============================================================================

def symplectic_to_bogoliubov(T, A):
    """
    Given T in Sp(2M, R) implementing U^dag z U = T z, and A satisfying
    A^T Omega A = Omega and S_g = 0.5 * A @ A.T, return (alpha, beta) such that
    U^dag a U = alpha @ a + beta @ a^dag.
    """
    M = T.shape[0] // 2
    R = linalg.solve(A, T @ A)
    # C = 1/sqrt(2) * [[I, iI], [I, -iI]], C^{-1} = C^dag
    eye = np.eye(M, dtype=complex)
    C = np.block([[eye, 1j * eye], [eye, -1j * eye]]) / math.sqrt(2.0)
    B = C @ R @ C.conj().T
    alpha = B[:M, :M]
    beta = B[:M, M:]
    return alpha, beta


def bogoliubov_to_kernel(alpha, beta):
    """
    Build the canonical-phase Gaussian Bargmann kernel (F0, Q) for U^{can}:
      <0| exp(eta_bar^T a) U^{can} exp(zeta^T a^dag) |0>
        = F0 * exp(0.5 * v^T Q v),   v = [eta_bar; zeta],
    with F0 = |det(alpha)|^{-1/2} > 0, Q = [[X, Y], [Y^T, Z]],
      Y = (alpha^dag)^{-1}, X = beta @ Y^T, Z = -beta^dag @ Y.
    """
    _, logabsdet = np.linalg.slogdet(alpha)
    F0 = float(math.exp(-0.5 * logabsdet))
    Y = linalg.inv(alpha.conj().T)
    X = beta @ Y.T
    Z = -beta.conj().T @ Y
    # Enforce exact complex symmetry (clean rounding noise)
    X = 0.5 * (X + X.T)
    Z = 0.5 * (Z + Z.T)
    Q = np.block([[X, Y], [Y.T, Z]])
    return F0, Q


def kernel_adjoint(K):
    """Kernel of U^dag from kernel of U: conjugate entries and swap (eta_bar, zeta)."""
    F0, Q = K
    M = Q.shape[0] // 2
    X, Y, Z = Q[:M, :M], Q[:M, M:], Q[M:, M:]
    Q_adj = np.block([[Z.conj(), Y.conj().T], [Y.conj(), X.conj()]])
    return np.conj(F0), Q_adj


def compose_kernels(K_left, K_right):
    """
    Exact composition of two Gaussian Bargmann kernels:
      K(eta_bar, zeta) = int (d^{2M}w / pi^M) exp(-|w|^2) K_left(eta_bar, w) K_right(w_bar, zeta).
    Uses the principal-branch log-determinant (valid since ||X_right||, ||Z_left|| < 1).
    """
    F1, Q1 = K_left
    F2, Q2 = K_right
    M = Q1.shape[0] // 2
    X1, Y1T, Z1 = Q1[:M, :M], Q1[M:, :M], Q1[M:, M:]
    X2, Y2, Z2 = Q2[:M, :M], Q2[:M, M:], Q2[M:, M:]

    # Exponent in [w; w_bar] = u:
    # -0.5 u^T [[ -Z1, I ], [ I, -X2 ]] u + u^T [ Y1T eta_bar; Y2 zeta ]
    eye = np.eye(M, dtype=complex)
    A_mat = np.block([[-Z1, eye], [eye, -X2]])
    # Integral = det(I - Z1 X2)^{-1/2} exp(0.5 b^T A_mat^{-1} b)
    # Check: det(A_mat) = det([[ -Z1, I ], [ I, -X2 ]]) = (-1)^M det(I - Z1 X2),
    # and the unperturbed (Z1=X2=0) integral equals 1.
    mat_det = eye - Z1 @ X2
    evals = linalg.eigvals(mat_det)
    # Principal branch log (safe because ||Z1||, ||X2|| < 1 -> Re(evals) > 0)
    assert np.all(evals.real > 0.0), f"Unexpected eigenvalue in compose_kernels: {evals}"
    log_det = np.sum(np.log(evals))
    F_new = F1 * F2 * np.exp(-0.5 * log_det)

    # b = [ Y1T @ eta_bar ; Y2 @ zeta ] = B_mat @ v
    B_mat = np.block([[Y1T, np.zeros((M, M), dtype=complex)],
                      [np.zeros((M, M), dtype=complex), Y2]])
    Q_base = np.block([[X1, np.zeros((M, M), dtype=complex)],
                       [np.zeros((M, M), dtype=complex), Z2]])
    Q_new = Q_base + B_mat.T @ linalg.solve(A_mat, B_mat)
    Q_new = 0.5 * (Q_new + Q_new.T)
    return F_new, Q_new


def eval_coherent_kernel(K, zeta_left, zeta_right):
    """Evaluate <zeta_left | U | zeta_right> for normalized coherent states."""
    F0, Q = K
    v = np.concatenate([zeta_left.conj(), zeta_right])
    norm = -0.5 * (np.vdot(zeta_left, zeta_left).real + np.vdot(zeta_right, zeta_right).real)
    return F0 * np.exp(norm + 0.5 * (v @ Q @ v))


def test_bargmann_vs_fock():
    """Cross-check Gaussian Bargmann kernel algebra against brute-force M=2 Fock space."""
    M = 2
    n_cut = 14
    a1_1d = np.diag(np.sqrt(np.arange(1, n_cut)), 1).astype(complex)
    I1 = np.eye(n_cut, dtype=complex)
    a_ops = [np.kron(a1_1d, I1), np.kron(I1, a1_1d)]
    ad_ops = [a.conj().T for a in a_ops]

    # Build two non-commuting quadratic Hermitian generators H1, H2 (mixing + squeezing)
    H1 = (0.28 * (a_ops[0] @ a_ops[1] + ad_ops[0] @ ad_ops[1])
          + 0.19 * (ad_ops[0] @ a_ops[1] + ad_ops[1] @ a_ops[0])
          + 0.15 * (ad_ops[0] @ ad_ops[0] + a_ops[0] @ a_ops[0]))
    H2 = (0.22 * (1j * ad_ops[0] @ ad_ops[1] - 1j * a_ops[0] @ a_ops[1])
          - 0.25 * (ad_ops[1] @ ad_ops[1] + a_ops[1] @ a_ops[1])
          + 0.17 * (ad_ops[0] @ a_ops[0]))
    U1_fock = linalg.expm(-1j * H1)
    U2_fock = linalg.expm(-1j * H2)
    # Fix canonical phases <0|U|0> > 0
    vac = np.zeros(n_cut * n_cut, dtype=complex)
    vac[0] = 1.0
    ph1 = np.vdot(vac, U1_fock @ vac)
    ph2 = np.vdot(vac, U2_fock @ vac)
    U1_fock *= np.exp(-1j * np.angle(ph1))
    U2_fock *= np.exp(-1j * np.angle(ph2))

    # Build exact corresponding Bogoliubov matrices for U^dag [a; a^dag] U = B [a; a^dag]
    def bog_from_quad(c_aa, c_ada):
        # H = 0.5 [a^dag, a] M_h [a; a^dag] with M_h = [[c_ada, c_aa^dag], [c_aa, c_ada^T]]
        # U = exp(-i H) => d/dt (U^dag v U) = i [H, v]
        # [a_i, 0.5 (a^dag c_ada a + a^dag c_aa^dag a^dag + a c_aa a + a c_ada^T a^dag)]
        #   = c_ada a + c_aa^dag a^dag
        # so i[H, a] = -i (c_ada a + c_aa^dag a^dag)
        #    i[H, a^dag] = +i (c_aa a + c_ada^T a^dag)
        G = np.block([[-1j * c_ada, -1j * c_aa.conj().T],
                      [1j * c_aa, 1j * c_ada.T]])
        B = linalg.expm(G)
        return B[:M, :M], B[:M, M:]

    # H1 = 0.28(a0 a1 + ad0 ad1) + 0.19(ad0 a1 + ad1 a0) + 0.15(ad0^2 + a0^2)
    c_ada1 = np.array([[0.0, 0.19], [0.19, 0.0]], dtype=complex)
    c_aa1 = np.array([[0.30, 0.28], [0.28, 0.0]], dtype=complex)
    a1, b1 = bog_from_quad(c_aa1, c_ada1)
    # H2 = 0.22 i ad0 ad1 - 0.22 i a0 a1 - 0.25(ad1^2 + a1^2) + 0.17 ad0 a0
    c_ada2 = np.array([[0.17, 0.0], [0.0, 0.0]], dtype=complex)
    c_aa2 = np.array([[0.0, -0.22j], [-0.22j, -0.50]], dtype=complex)
    a2, b2 = bog_from_quad(c_aa2, c_ada2)

    K1 = bogoliubov_to_kernel(a1, b1)
    K2 = bogoliubov_to_kernel(a2, b2)
    K12 = compose_kernels(kernel_adjoint(K1), K2)
    K_4 = compose_kernels(compose_kernels(kernel_adjoint(K1), kernel_adjoint(K2)),
                          compose_kernels(K2, K1))

    def coh(z):
        def c1(zi):
            v = np.array([zi**n / math.sqrt(math.factorial(n)) for n in range(n_cut)], dtype=complex)
            return math.exp(-0.5 * abs(zi)**2) * v
        return np.kron(c1(z[0]), c1(z[1]))

    zL = np.array([0.35 - 0.2j, -0.15 + 0.4j])
    zR = np.array([0.2 + 0.3j, 0.25 - 0.1j])
    cL, cR = coh(zL), coh(zR)

    err1 = abs(eval_coherent_kernel(K1, zL, zR) - np.vdot(cL, U1_fock @ cR))
    err12 = abs(eval_coherent_kernel(K12, zL, zR) - np.vdot(cL, U1_fock.conj().T @ U2_fock @ cR))
    # Also check non-trivial 4-operator product with U1' != U1, U2' != U2
    a1p, b1p = bog_from_quad(1.3 * c_aa1, 1.3 * c_ada1)
    a2p, b2p = bog_from_quad(0.7 * c_aa2, 0.7 * c_ada2)
    K1p = bogoliubov_to_kernel(a1p, b1p)
    K2p = bogoliubov_to_kernel(a2p, b2p)
    U1p_fock = linalg.expm(-1.3j * H1)
    U1p_fock *= np.exp(-1j * np.angle(np.vdot(vac, U1p_fock @ vac)))
    U2p_fock = linalg.expm(-0.7j * H2)
    U2p_fock *= np.exp(-1j * np.angle(np.vdot(vac, U2p_fock @ vac)))
    K_gen = compose_kernels(compose_kernels(kernel_adjoint(K1), kernel_adjoint(K2)),
                            compose_kernels(K2p, K1p))
    fock_val = np.vdot(cL, U1_fock.conj().T @ U2_fock.conj().T @ U2p_fock @ U1p_fock @ cR)
    ker_val = eval_coherent_kernel(K_gen, zL, zR)
    err_gen = abs(ker_val - fock_val)

    # Check exact unitarity of K_4 = U1^dag U2^dag U2 U1 = I
    err_unit = abs(eval_coherent_kernel(K_4, zL, zR) - np.vdot(cL, cR))
    assert max(err1, err12, err_gen, err_unit) < 1e-6, (err1, err12, err_gen, err_unit)
    return {
        "err_single": float(err1),
        "err_overlap": float(err12),
        "err_four_op": float(err_gen),
        "err_unitarity": float(err_unit),
        "n_cut": n_cut,
    }


# ==============================================================================
# Part 2: Exact symplectic causal-lightcone 1+1D coupled Klein-Gordon model
# ==============================================================================

def bump(u):
    """Smooth bump with closed support [-1, 1] and value 1 at the origin."""
    u = np.asarray(u, dtype=float)
    out = np.zeros_like(u, dtype=float)
    m = np.abs(u) < 1.0
    out[m] = np.exp(-1.0 / (1.0 - u[m]**2) + 1.0)
    return float(out) if out.ndim == 0 else out


class SymplecticLightconeKG:
    """
    Two persistently bilinearly coupled Klein-Gordon fields on 1+1D periodic lattice
    with spacing dt = dx = h and causal bound dist_ring(j, j') <= |n - n'|.
    Recurrence: Phi^{n+1} = K^n Phi^n - Phi^{n-1}, where K^n is symmetric with
    off-diagonal 2x2 blocks I_2 - (h^2/4)(M^n_j + M^n_{j+1}).
    Strictly symplectic (T^T Omega T = Omega to machine precision).
    Continuum dispersion: cos(omega h) = (1 - h^2 M^2/2) cos(k h) -> omega^2 = k^2 + M^2 + O(h^2).
    """

    def __init__(self, N_x, h, m_phi, m_psi, g):
        self.N_x = N_x
        self.h = h
        self.m_phi = m_phi
        self.m_psi = m_psi
        self.g = g
        self.M_modes = 2 * N_x  # 2 fields * N_x sites
        self.M0 = np.array([[m_phi**2, g], [g, m_psi**2]], dtype=float)
        # Normal-mode diagonalization
        evals, evecs = linalg.eigh(self.M0)
        assert np.all(evals > 0), f"Unstable coupling: evals={evals}"
        self.M_pm_sq = evals
        self.R_mix = evecs  # R^T M0 R = diag(M_-^2, M_+^2)

        # Build canonical symplectic basis A for the exact interacting discrete vacuum
        # using normal modes in space-time:
        # For spatial Fourier mode k_r = 2*pi*r/N_x, eigenvalue of free K0 in mode alpha is
        #   lam = 2 * (1 - 0.5 * h^2 * M_alpha^2) * cos(k_r)
        # Stationary modes satisfy |lam| < 2, with cos(omega h) = lam / 2.
        # For z=(Phi^n,-Phi^{n-1}) the step is [[K,I],[-I,0]], symplectic
        # for symmetric K. A positive-frequency mode c*(1,-exp(i omega h))
        # has i u^dag Omega u = 2 |c|^2 sin(omega h). Thus the real
        # canonical basis has columns sqrt(2) (Re u, -Im u).
        U_pos = np.zeros((2 * self.M_modes, self.M_modes), dtype=complex)
        self.omegas = np.zeros(self.M_modes)
        col = 0
        # Normalised complex spatial Fourier modes on the ring
        for r in range(N_x):
            k_r = 2.0 * math.pi * r / N_x
            e_r = np.exp(1j * k_r * np.arange(N_x)) / math.sqrt(N_x)
            for a_idx in range(2):
                M_sq = evals[a_idx]
                lam = 2.0 * (1.0 - 0.5 * h * h * M_sq) * math.cos(k_r)
                assert abs(lam) < 2.0 - 1e-12, f"Unstable mode lam={lam}, reduce h!"
                wh = math.acos(lam / 2.0)
                self.omegas[col] = wh / h
                c = 1.0 / math.sqrt(2.0 * math.sin(wh))
                vec_space = np.kron(e_r, evecs[:, a_idx])
                U_pos[:self.M_modes, col] = c * vec_space
                U_pos[self.M_modes:, col] = -c * np.exp(1j * wh) * vec_space
                col += 1

        self.U_pos = U_pos
        self.A = np.hstack([math.sqrt(2.0) * U_pos.real, -math.sqrt(2.0) * U_pos.imag])
        # Verify exact canonical symplecticity A^T Omega A = Omega
        M = self.M_modes
        self.Omega = np.block([[np.zeros((M, M)), np.eye(M)],
                               [-np.eye(M), np.zeros((M, M))]])
        symp_err = np.max(np.abs(self.A.T @ self.Omega @ self.A - self.Omega))
        assert symp_err < 1e-11, f"Vacuum basis A not symplectic: {symp_err}"
        self.K0 = self._build_K(np.zeros((N_x, 2, 2)))
        self.T0 = self._step_mat(self.K0)
        self.T0_inv = np.block([[np.zeros((M, M)), -np.eye(M)],
                                [np.eye(M), self.K0]])
        assert np.max(np.abs(self.T0 @ self.T0_inv - np.eye(2 * M))) < 1e-13

    def _build_K(self, dM):
        """dM has shape (N_x, 2, 2), symmetric per site."""
        N_x, h = self.N_x, self.h
        M_tot = self.M0[None, :, :] + dM  # (N_x, 2, 2)
        I2 = np.eye(2)
        K = np.zeros((self.M_modes, self.M_modes), dtype=float)
        for j in range(N_x):
            jp = (j + 1) % N_x
            blk = I2 - 0.25 * h * h * (M_tot[j] + M_tot[jp])
            K[2*j:2*j+2, 2*jp:2*jp+2] = blk
            K[2*jp:2*jp+2, 2*j:2*j+2] = blk.T
        return K

    def _step_mat(self, K):
        M = self.M_modes
        return np.block([[K, np.eye(M)], [-np.eye(M), np.zeros((M, M))]])

    def scattering_matrix(self, rho_grid, k_val, N_t):
        """
        Compute exact interaction-picture scattering matrix T_k in Sp(2M, R)
        over time steps n = 0, ..., N_t - 1, such that U_k^dag z U_k = T_k z.
        rho_grid has shape (N_t, N_x).
        Interaction density: delta L = -k * g * rho(t, x) * phi * psi,
        so delta M^n_j = [[0, k*g*rho], [k*g*rho, 0]].
        Check Heisenberg order:
          z_{n+1} = T_k^n z_n => z_out = T_k^{N_t-1} ... T_k^0 z_in.
          In interaction picture referenced to n=0:
          z_I = T_0^{-N_t} z_out = (T_0^{-N_t} T_k^{N_t-1} ... T_k^0) z_in = T_k z_in!
        """
        M = self.M_modes
        T_tot = np.eye(2 * M, dtype=float)
        sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]])
        for n in range(N_t):
            if np.any(rho_grid[n] != 0.0):
                dM = (k_val * self.g) * rho_grid[n][:, None, None] * sigma_x[None, :, :]
                Tn = self._step_mat(self._build_K(dM))
            else:
                Tn = self.T0
            T_tot = Tn @ T_tot
        # Pull back to n=0 interaction picture: T_0^{-N_t} @ T_tot
        T0_inv_pow = np.linalg.matrix_power(self.T0_inv, N_t)
        return T0_inv_pow @ T_tot

    def local_weyl_shift(self, n_site, j_site, field_idx, coeff):
        """Return coherent displacement zeta corresponding to unitary W = exp(i * coeff * Phi^{n_site}_{j_site, field_idx})."""
        # Phi^{n_site} = [I, 0] @ T_0^{n_site} @ z_0
        M = self.M_modes
        xi_n = np.zeros(2 * M)
        xi_n[2 * j_site + field_idx] = coeff
        T0_pow = np.linalg.matrix_power(self.T0, n_site)
        xi_0 = T0_pow.T @ xi_n  # Phi^{n_site} = xi_0^T z_0
        # W(xi)=exp(i xi^T z) gives W^dag z W=z-Omega xi.
        dx = -self.Omega @ (self.A.T @ xi_0)
        return (dx[:M] + 1j * dx[M:]) / math.sqrt(2.0)

    def local_weyl_vector(self, n_site, j_site, field_idx, coeff):
        """Return xi_0 such that coeff * Phi^{n_site}_{j_site, field_idx} = xi_0^T z_0."""
        M = self.M_modes
        xi_n = np.zeros(2 * M)
        xi_n[2 * j_site + field_idx] = coeff
        return np.linalg.matrix_power(self.T0, n_site).T @ xi_n

    def classical_action_IO(self, rho_grid, zeta, N_t):
        """
        The local mass perturbation changes both adjacent bonds. Its discrete
        action is -g h^2 sum [(rho_j+rho_{j+1})/2] times
        [(phi_j psi_{j+1} + phi_{j+1} psi_j)/2], summed over all times
        and bonds, with the fields evolved in the coupled background.
        """
        M = self.M_modes
        x_cl = math.sqrt(2.0) * np.concatenate([zeta.real, zeta.imag])
        z = self.A @ x_cl
        val = 0.0
        N_x, h = self.N_x, self.h
        for n in range(N_t):
            if np.any(rho_grid[n] != 0.0):
                phi = z[:M:2]
                psi = z[1:M:2]
                for j in range(N_x):
                    jp = (j + 1) % N_x
                    rho_avg = 0.5 * (rho_grid[n, j] + rho_grid[n, jp])
                    if rho_avg != 0.0:
                        val += -self.g * h * h * rho_avg * 0.5 * (phi[j] * psi[jp] + phi[jp] * psi[j])
            z = self.T0 @ z
        return float(val)


def run_suite_1b_bogoliubov():
    """Test finite-lattice quantities for the Fourier-Gaussian instrument."""
    # Parameters: persistent coupling g = 0.35, m_phi = 1.0, m_psi = 1.2 (g^2 = 0.1225 < 1.44)
    N_x = 24
    h = 0.25
    m_phi, m_psi, g = 1.0, 1.2, 0.35
    sys_kg = SymplecticLightconeKG(N_x, h, m_phi, m_psi, g)
    N_t = 14

    # Check exact symplecticity of scattering matrix T_k
    rho1 = np.zeros((N_t, N_x))
    for n in range(2, 6):
        for j in range(2, 6):
            rho1[n, j] = bump((n - 3.5) / 2.2) * bump((j - 3.5) / 2.2)
    T1 = sys_kg.scattering_matrix(rho1, 0.8, N_t)
    symp_err_Tk = float(np.max(np.abs(T1.T @ sys_kg.Omega @ T1 - sys_kg.Omega)))
    assert symp_err_Tk < 1e-11, symp_err_Tk

    # 1. Single-event mean <q>_{omega_alpha} -> I_O[Phi_cl] and exact normalization
    # Construct a coherent state from two local excitations
    zeta = (sys_kg.local_weyl_shift(0, 3, 0, 1.4) + sys_kg.local_weyl_shift(0, 4, 1, -1.1))
    I_cl = sys_kg.classical_action_IO(rho1, zeta, N_t)

    # Compare two *normalised* implementers, including the relative phase.
    # Equation (15) supplies the complex overlap. Using its modulus alone
    # would miss a change of phase in the selective instrument.
    def continuity_checks():
        k0 = 0.8
        alpha0, beta0 = symplectic_to_bogoliubov(T1, sys_kg.A)
        ref = bogoliubov_to_kernel(alpha0, beta0)
        assert ref[0] > 0
        rows = []
        for step in [0.125, 0.0625, 0.03125, 0.015625]:
            Tk = sys_kg.scattering_matrix(rho1, k0 + step, N_t)
            alpha1, beta1 = symplectic_to_bogoliubov(Tk, sys_kg.A)
            nxt = bogoliubov_to_kernel(alpha1, beta1)
            assert nxt[0] > 0
            rel = compose_kernels(kernel_adjoint(ref), nxt)
            ov_vac = rel[0]
            ov_coh = eval_coherent_kernel(rel, zeta, zeta)
            assert max(ov_vac.real, ov_coh.real) < 1.0
            rows.append({
                "k": k0, "delta_k": step,
                "beta_distance_HS": float(np.linalg.norm(beta1 - beta0)),
                "vacuum_distance": math.sqrt(2.0 - 2.0 * ov_vac.real),
                "coherent_distance": math.sqrt(2.0 - 2.0 * ov_coh.real),
                "vacuum_overlap_k_plus_delta": nxt[0],
            })
        for key in ["beta_distance_HS", "vacuum_distance", "coherent_distance"]:
            assert all(0.45 < b[key] / a[key] < 0.55 for a, b in zip(rows, rows[1:]))
        return rows

    continuity = continuity_checks()

    def compute_mean_var_1event(sys_obj, rho, zeta_st, eps, n_k=21):
        # Gauss-Hermite quadrature for |g_hat(k)|^2 dk = sqrt(eps^2/pi) exp(-eps^2 k^2) dk
        # Substitute u = eps * k: du/sqrt(pi) exp(-u^2)
        u_pts, w_pts = np.polynomial.hermite.hermgauss(n_k)
        w_norm = w_pts / math.sqrt(math.pi)
        k_pts = u_pts / eps
        dk = 1e-4
        mean_val = 0.0
        m2_val = 0.0
        for u, w, k in zip(u_pts, w_norm, k_pts):
            # O_O(k) = -i U_k^dag U_k'
            Tm = sys_obj.scattering_matrix(rho, k - dk, N_t)
            T0_k = sys_obj.scattering_matrix(rho, k, N_t)
            Tp = sys_obj.scattering_matrix(rho, k + dk, N_t)
            Km = bogoliubov_to_kernel(*symplectic_to_bogoliubov(Tm, sys_obj.A))
            K0 = bogoliubov_to_kernel(*symplectic_to_bogoliubov(T0_k, sys_obj.A))
            Kp = bogoliubov_to_kernel(*symplectic_to_bogoliubov(Tp, sys_obj.A))
            # <zeta| K0^dag Kp |zeta> - <zeta| K0^dag Km |zeta> over 2 dk
            ov_p = eval_coherent_kernel(compose_kernels(kernel_adjoint(K0), Kp), zeta_st, zeta_st)
            ov_m = eval_coherent_kernel(compose_kernels(kernel_adjoint(K0), Km), zeta_st, zeta_st)
            d1 = (-1j * (ov_p - ov_m) / (2.0 * dk)).real
            # Approximate ||dU/dk |zeta>||^2 with a central difference.
            # Subtraction near unit overlap amplifies roundoff by dk^(-2).
            ov_mp = eval_coherent_kernel(compose_kernels(kernel_adjoint(Km), Kp), zeta_st, zeta_st)
            o2 = (2.0 - 2.0 * ov_mp.real) / (4.0 * dk * dk)
            mean_val += w * d1
            m2_val += w * o2
        var_val = 0.5 * eps * eps + m2_val - mean_val * mean_val
        return float(mean_val), float(var_val)

    mean_vac, var_vac = compute_mean_var_1event(sys_kg, rho1, np.zeros_like(zeta), eps=10.0, n_k=15)
    mean_coh, var_coh = compute_mean_var_1event(sys_kg, rho1, zeta, eps=10.0, n_k=15)
    mean_coh_e2, var_coh_e2 = compute_mean_var_1event(sys_kg, rho1, zeta, eps=2.0, n_k=19)
    assert abs(mean_vac) < 1e-8
    assert abs(mean_coh - I_cl) < abs(mean_coh_e2 - I_cl) < 1e-4
    # Check normalization & positivity of p(q) explicitly on a q-grid
    eps_p = 1.5
    u_pts, w_pts = np.polynomial.hermite.hermgauss(19)
    # K_O(q) = int dk/sqrt(2pi) g_hat(k) e^{-ikq} U(k)
    # The substitution u=eps*k/sqrt(2) absorbs the entire window exponential.
    k_q = np.sqrt(2.0) * u_pts / eps_p
    c_k = (1.0 / math.sqrt(2.0 * math.pi)) * (eps_p * eps_p / math.pi)**0.25 * (math.sqrt(2.0) / eps_p) * w_pts
    Ks_q = [bogoliubov_to_kernel(*symplectic_to_bogoliubov(sys_kg.scattering_matrix(rho1, kv, N_t), sys_kg.A)) for kv in k_q]
    # Precompute Gram matrix G_{ab} = <zeta| K_a^dag K_b |zeta>
    nk = len(k_q)
    G_gram = np.zeros((nk, nk), dtype=complex)
    for a_i in range(nk):
        Ka_adj = kernel_adjoint(Ks_q[a_i])
        G_gram[a_i, a_i] = 1.0
        for b_i in range(a_i + 1, nk):
            val = eval_coherent_kernel(compose_kernels(Ka_adj, Ks_q[b_i]), zeta, zeta)
            G_gram[a_i, b_i] = val
            G_gram[b_i, a_i] = np.conj(val)
    # Integrate p(q) = sum_{a,b} c_a c_b exp(i(k_a - k_b) q) G_{ab} over q using fine grid
    qs = np.linspace(-8.0, 8.0, 641)
    E_mat = np.exp(-1j * np.outer(k_q, qs))  # (nk, nq)
    v_mat = c_k[:, None] * E_mat
    p_vals = np.einsum('aq,ab,bq->q', v_mat.conj(), G_gram, v_mat).real
    norm_p = float(trapezoid(p_vals, qs))
    min_p = float(np.min(p_vals))
    mean_from_grid = float(trapezoid(qs * p_vals, qs))
    assert min_p > -1e-12, f"Negative probability: {min_p}"
    assert abs(norm_p - 1.0) < 1e-4, f"Normalization error: {norm_p}"

    # 2. Check g = 0 limit (must be exact trivial noise!)
    sys_g0 = SymplecticLightconeKG(N_x, h, m_phi, m_psi, 0.0)
    mean_g0, var_g0 = compute_mean_var_1event(sys_g0, rho1, zeta, eps=2.0, n_k=11)
    assert abs(mean_g0) < 1e-11 and abs(var_g0 - 2.0) < 1e-5, (mean_g0, var_g0)

    # 3. Spacelike separated two-event commutativity: O1 and O2 strictly outside each other's discrete lightcone
    # Sites on N_x = 24 ring: O1 at n in {2,3}, j in {2,3}; O2 at n in {2,3}, j in {14,15}
    # Include one lattice neighbour on each side of a perturbed site.
    rho_sl1 = np.zeros((N_t, N_x))
    rho_sl2 = np.zeros((N_t, N_x))
    rho_sl1[2:4, 2:4] = 1.0
    rho_sl2[2:4, 14:16] = 1.0
    T_sl1 = sys_kg.scattering_matrix(rho_sl1, 0.7, N_t)
    T_sl2 = sys_kg.scattering_matrix(rho_sl2, -0.5, N_t)
    comm_symp_sl = float(np.max(np.abs(T_sl1 @ T_sl2 - T_sl2 @ T_sl1)))
    assert comm_symp_sl < 1e-12, f"Spacelike scattering matrices do not commute: {comm_symp_sl}"

    K_sl1 = bogoliubov_to_kernel(*symplectic_to_bogoliubov(T_sl1, sys_kg.A))
    K_sl2 = bogoliubov_to_kernel(*symplectic_to_bogoliubov(T_sl2, sys_kg.A))
    K_sl1p = bogoliubov_to_kernel(*symplectic_to_bogoliubov(sys_kg.scattering_matrix(rho_sl1, 0.25, N_t), sys_kg.A))
    K_sl2p = bogoliubov_to_kernel(*symplectic_to_bogoliubov(sys_kg.scattering_matrix(rho_sl2, 0.4, N_t), sys_kg.A))
    # Compare <zeta| K1^dag K2^dag K2' K1' |zeta> vs <zeta| K2^dag K1^dag K1' K2' |zeta>
    ov_12 = eval_coherent_kernel(compose_kernels(compose_kernels(kernel_adjoint(K_sl1), kernel_adjoint(K_sl2)),
                                                 compose_kernels(K_sl2p, K_sl1p)), zeta, zeta)
    ov_21 = eval_coherent_kernel(compose_kernels(compose_kernels(kernel_adjoint(K_sl2), kernel_adjoint(K_sl1)),
                                                 compose_kernels(K_sl1p, K_sl2p)), zeta, zeta)
    sl_order_err = float(abs(ov_12 - ov_21))
    assert sl_order_err < 1e-12, f"Spacelike 2-event order error: {sl_order_err}"

    # 4. Three-region check. Activating either central site (n,10)
    # perturbs the two bonds with ends j=9,10,11 at the same time.
    rho_mid = np.zeros((N_t, N_x))
    rho_mid[2, 10] = 3.0
    rho_mid[9, 10] = 3.0
    # Verify causal geometry explicitly
    def ring_dist(a, b):
        d = abs(a - b) % N_x
        return min(d, N_x - d)
    assert ring_dist(2, 16) > (10 - 1)       # O1 perp O2
    assert min(ring_dist(j, 2) for j in (9, 10, 11)) > (2 - 1)  # support of y perp O1
    assert ring_dist(10, 16) <= (10 - 2)     # y in J^-(O2)
    assert ring_dist(10, 2) <= (9 - 1)       # x in J^+(O1)
    assert min(ring_dist(j, 16) for j in (9, 10, 11)) > (10 - 9)  # support of x perp O2
    assert ring_dist(10, 10) <= (9 - 2)      # y < x

    xi1 = sys_kg.local_weyl_vector(1, 2, 0, 1.3)
    xi2 = sys_kg.local_weyl_vector(10, 16, 0, 1.1)
    # Check baseline [xi1, xi2] = 0
    assert abs(xi1 @ sys_kg.Omega @ xi2) < 1e-13

    # Test non-selective Bogoliubov action U_k^dag W(xi2) U_k = W(T_k^T xi2)
    # Signal detected by W(xi1) = commutator xi1^T Omega (T_k^T xi2)
    # vs WRONG ORDER U_k W(xi2) U_k^dag = W((T_k^{-1})^T xi2)
    sorkin_correct_max = 0.0
    sorkin_wrong_max = 0.0
    for kv in [0.2, 0.5, 1.0, -0.8]:
        Tk = sys_kg.scattering_matrix(rho_mid, kv, N_t)
        Tk_inv = linalg.inv(Tk)
        # Note: U_k^dag Phi(xi2) U_k = xi2^T (T_k z) = (T_k^T xi2)^T z
        sig_ok = abs(xi1 @ sys_kg.Omega @ (Tk.T @ xi2))
        sig_bad = abs(xi1 @ sys_kg.Omega @ (Tk_inv.T @ xi2))
        sorkin_correct_max = max(sorkin_correct_max, sig_ok)
        sorkin_wrong_max = max(sorkin_wrong_max, sig_bad)
    assert sorkin_correct_max < 1e-12, f"Sorkin violation in Bogoliubov: {sorkin_correct_max}"
    assert sorkin_wrong_max > 1e-6, f"Expected wrong-order violation, got {sorkin_wrong_max}"

    # Also test full expectation-value difference of cos(Phi(xi2)) after unitary W(xi1)
    # under non-selective E_O(W(xi2)) = sum w_k W(T_k^T xi2) vs wrong order
    u_s, w_s = np.polynomial.hermite.hermgauss(11)
    w_s = w_s / math.sqrt(math.pi)
    k_s = u_s / 0.8
    def sig_expectation(wrong_order=False):
        diff = 0.0
        for wv, kv in zip(w_s, k_s):
            Tk = sys_kg.scattering_matrix(rho_mid, kv, N_t)
            Tuse = linalg.inv(Tk) if wrong_order else Tk
            eta2 = Tuse.T @ xi2
            # Re <0| W(xi1)^dag W(eta2) W(xi1) |0> - Re <0| W(eta2) |0>
            # = (cos(xi1^T Omega eta2) - 1) * exp(-0.5 * eta2^T S_g eta2)
            # where S_g = 0.5 * A @ A.T
            ph = float(xi1 @ sys_kg.Omega @ eta2)
            Sg_val = 0.5 * float(np.sum((sys_kg.A.T @ eta2)**2))
            # Evaluate cos(ph)-1 without subtracting near-equal numbers.
            diff += wv * (-2 * math.sin(0.5 * ph)**2) * math.exp(-0.5 * Sg_val)
        return float(abs(diff))
    sorkin_exp_ok = sig_expectation(wrong_order=False)
    sorkin_exp_wrong = sig_expectation(wrong_order=True)
    print(f"    [diag] sorkin_symp: ok={sorkin_correct_max:.2e}, wrong={sorkin_wrong_max:.2e}; exp: ok={sorkin_exp_ok:.2e}, wrong={sorkin_exp_wrong:.2e}")
    assert sorkin_exp_ok < 1e-14
    assert sorkin_exp_wrong > 1e-11, sorkin_exp_wrong

    # 5. Compare overlap factors for two timelike events in opposite orders.
    # O1 at n in {1,2}, j in {4,5}; O2 at n in {6,7}, j in {4,5} (timelike!)
    rho_tl1 = np.zeros((N_t, N_x))
    rho_tl2 = np.zeros((N_t, N_x))
    rho_tl1[1:3, 4:6] = 1.0
    rho_tl2[6:8, 4:6] = 1.0
    T_tl1 = sys_kg.scattering_matrix(rho_tl1, 0.8, N_t)
    T_tl2 = sys_kg.scattering_matrix(rho_tl2, 0.6, N_t)
    tl_comm = float(np.max(np.abs(T_tl1 @ T_tl2 - T_tl2 @ T_tl1)))
    zeta_tl = sys_kg.local_weyl_shift(0, 4, 0, 1.5) + sys_kg.local_weyl_shift(0, 5, 1, -1.2)
    K_tl1 = bogoliubov_to_kernel(*symplectic_to_bogoliubov(T_tl1, sys_kg.A))
    K_tl2 = bogoliubov_to_kernel(*symplectic_to_bogoliubov(T_tl2, sys_kg.A))
    K_tl1p = bogoliubov_to_kernel(*symplectic_to_bogoliubov(sys_kg.scattering_matrix(rho_tl1, 0.3, N_t), sys_kg.A))
    K_tl2p = bogoliubov_to_kernel(*symplectic_to_bogoliubov(sys_kg.scattering_matrix(rho_tl2, -0.2, N_t), sys_kg.A))
    ov_tl_12 = eval_coherent_kernel(compose_kernels(compose_kernels(kernel_adjoint(K_tl1), kernel_adjoint(K_tl2)),
                                                    compose_kernels(K_tl2p, K_tl1p)), zeta_tl, zeta_tl)
    ov_tl_21 = eval_coherent_kernel(compose_kernels(compose_kernels(kernel_adjoint(K_tl2), kernel_adjoint(K_tl1)),
                                                    compose_kernels(K_tl1p, K_tl2p)), zeta_tl, zeta_tl)
    tl_order_diff = float(abs(ov_tl_12 - ov_tl_21))
    assert tl_order_diff > 1e-4, f"Expected timelike order asymmetry, got {tl_order_diff}"

    # Change of the second generator mean after the fixed perturbation U1(k1).
    # This compares two input unitaries, not two postselected outcomes.
    dk = 1e-4
    def eval_O2_after_U1(k1_val):
        Tu1 = sys_kg.scattering_matrix(rho_tl1, k1_val, N_t)
        Ku1 = bogoliubov_to_kernel(*symplectic_to_bogoliubov(Tu1, sys_kg.A))
        K2p = bogoliubov_to_kernel(*symplectic_to_bogoliubov(sys_kg.scattering_matrix(rho_tl2, dk, N_t), sys_kg.A))
        K2m = bogoliubov_to_kernel(*symplectic_to_bogoliubov(sys_kg.scattering_matrix(rho_tl2, -dk, N_t), sys_kg.A))
        # <zeta | U1^dag U2(dk) U1 | zeta>
        ov_p = eval_coherent_kernel(compose_kernels(kernel_adjoint(Ku1), compose_kernels(K2p, Ku1)), zeta_tl, zeta_tl)
        ov_m = eval_coherent_kernel(compose_kernels(kernel_adjoint(Ku1), compose_kernels(K2m, Ku1)), zeta_tl, zeta_tl)
        return float((-1j * (ov_p - ov_m) / (2.0 * dk)).real)
    q2_no_k1 = eval_O2_after_U1(0.0)
    q2_with_k1 = eval_O2_after_U1(1.0)
    causal_shift_q2 = abs(q2_with_k1 - q2_no_k1)
    assert causal_shift_q2 > 1e-5, f"Expected causal shift in <q2>, got {causal_shift_q2}"

    # 6. Discrete grid refinement at fixed length and time. Finite-grid
    # residuals compare two evaluations of the same discrete observable.
    L_x = 6.0
    T_phys = 2.0
    conv_rows = []
    for Nx_c in [18, 24, 30, 36, 48, 60]:
        h_c = L_x / Nx_c
        Nt_c = int(round(T_phys / h_c))
        assert abs(Nt_c * h_c - T_phys) < 1e-12, (Nx_c, Nt_c, h_c)
        sc = SymplecticLightconeKG(Nx_c, h_c, m_phi, m_psi, g)
        rho_c = np.zeros((Nt_c, Nx_c))
        for n in range(Nt_c):
            t_val = (n + 0.5) * h_c - 0.5 * T_phys
            for j in range(Nx_c):
                x_val = (j + 0.5) * h_c - 0.5 * L_x
                rho_c[n, j] = bump(t_val / 0.7) * bump(x_val / 0.7)
        Tk_c = sc.scattering_matrix(rho_c, 0.5, Nt_c)
        _, beta_c = symplectic_to_bogoliubov(Tk_c, sc.A)
        hs_sq = float(np.sum(np.abs(beta_c)**2))
        vac_ov = float(bogoliubov_to_kernel(*symplectic_to_bogoliubov(Tk_c, sc.A))[0])
        # Smooth initial data at the first time slice n=0.
        x_grid = (np.arange(Nx_c) + 0.5) * h_c - 0.5 * L_x
        phi0 = 0.8 * np.cos(2.0 * math.pi * x_grid / L_x)
        psi0 = 0.7 * np.cos(2.0 * math.pi * x_grid / L_x + 0.3)
        # Zero centred time difference via Phi^{-1}=K0 Phi^0/2.
        q0_vec = np.zeros(2 * Nx_c)
        q0_vec[0::2] = phi0
        q0_vec[1::2] = psi0
        z0_cl = np.concatenate([q0_vec, -0.5 * (sc.K0 @ q0_vec)])
        x_cl = linalg.solve(sc.A, z0_cl)
        zeta_c = (x_cl[:2*Nx_c] + 1j * x_cl[2*Nx_c:]) / math.sqrt(2.0)
        I_cl_c = sc.classical_action_IO(rho_c, zeta_c, Nt_c)
        # Finite-diff <O_O(0)>
        dk_c = 1e-5
        Kp = bogoliubov_to_kernel(*symplectic_to_bogoliubov(sc.scattering_matrix(rho_c, dk_c, Nt_c), sc.A))
        Km = bogoliubov_to_kernel(*symplectic_to_bogoliubov(sc.scattering_matrix(rho_c, -dk_c, Nt_c), sc.A))
        q_mean_c = float((-1j * (eval_coherent_kernel(Kp, zeta_c, zeta_c) - eval_coherent_kernel(Km, zeta_c, zeta_c)) / (2.0 * dk_c)).real)
        assert abs(q_mean_c - I_cl_c) < 1e-7, (Nx_c, q_mean_c, I_cl_c)
        conv_rows.append({
            "N_x": Nx_c, "N_t": Nt_c, "h": h_c,
            "beta_HS_sq": hs_sq, "vac_overlap": vac_ov,
            "I_cl": I_cl_c, "q_mean_k0": q_mean_c,
            "abs_diff": abs(q_mean_c - I_cl_c),
        })

    return {
        "params": {"N_x": N_x, "N_t": N_t, "h": h, "m_phi": m_phi, "m_psi": m_psi, "g": g},
        "symp_err_Tk": symp_err_Tk,
        "continuity_check": continuity,
        "I_cl": I_cl,
        "mean_vac_eps10": mean_vac, "var_vac_eps10": var_vac,
        "mean_coh_eps10": mean_coh, "var_coh_eps10": var_coh,
        "mean_coh_eps2": mean_coh_e2, "var_coh_eps2": var_coh_e2,
        "p_grid_norm": norm_p, "p_grid_min": min_p, "p_grid_mean_eps1.5": mean_from_grid,
        "g0_mean": mean_g0, "g0_var_minus_half_eps2": var_g0 - 2.0,
        "spacelike_T_comm": comm_symp_sl, "spacelike_2event_order_err": sl_order_err,
        "sorkin_correct_symp_max": sorkin_correct_max,
        "sorkin_wrong_symp_max": sorkin_wrong_max,
        "sorkin_correct_exp": sorkin_exp_ok,
        "sorkin_wrong_exp": sorkin_exp_wrong,
        "timelike_T_comm": tl_comm,
        "timelike_2event_order_diff": tl_order_diff,
        "causal_shift_q2_k1_1": causal_shift_q2,
        "q2_no_k1": q2_no_k1, "q2_with_k1": q2_with_k1,
        "convergence_table": conv_rows,
    }


# ==============================================================================
# Part 3: Continuum 1+1D bilinear model — Mutual-force POVM + No-Go checks
# ==============================================================================

def rectangle_margin(left, right, *, timelike=False):
    """Lower bound on spatial minus temporal separation over both closed supports.
    With timelike=True return the opposite lower bound, using the same radii.
    Entries are (t0,x0,rt,rx,...) with compact rectangular support.
    """
    dt, dx = abs(left[0] - right[0]), abs(left[1] - right[1])
    widths = left[2] + left[3] + right[2] + right[3]
    return (dt - dx if timelike else dx - dt) - widths


def certify_eq17_point(m_phi, m_psi, g, points, order=14):
    """Bound the point-limit right side of (17) with rational Bessel series.

    points = (sender, x, y, receiver) in matrix multiplication order.
    On the three strictly timelike links, J_0(sqrt(s M^2)) uses the series
    sum (-s M^2 / 4)^j/(j!)^2.  The norm bound is checked entrywise by rows.
    The truncation error below concerns the mathematical series, not the
    conversion of its rational partial sum to a double for reporting.
    """
    from fractions import Fraction as Q

    m1, m2, coupling = (Q(str(v)) for v in (m_phi, m_psi, g))
    mass = np.array([[m1**2, coupling], [coupling, m2**2]], dtype=object)
    sigma_x = np.array([[0, 1], [1, 0]], dtype=object)
    pts = [tuple(Q(str(x)) for x in pair) for pair in points]
    kernels = []
    for (t1, x1), (t2, x2) in zip(pts, pts[1:]):
        s = (t1 - t2)**2 - (x1 - x2)**2
        assert s > 0
        arg = (-s/4) * mass
        assert max(sum(abs(v) for v in row) for row in arg) < 2
        term = np.eye(2, dtype=object)
        total = term.copy()
        for j in range(1, order + 1):
            term = (term @ arg) * Q(1, j*j)
            total += term
        kernels.append(total * (Q(1, 2) if t1 > t2 else Q(-1, 2)))

    estimate = -coupling**2 * (kernels[0] @ sigma_x @ kernels[1] @ sigma_x @ kernels[2])[0, 0]
    # Norms of both exact and truncated propagators are < exp(2)/2 < 4.
    first_omitted = Q(2**(order+1), 2 * math.factorial(order+1)**2)
    per_kernel = first_omitted / (1 - Q(2, (order+2)**2))
    bound = coupling**2 * 3 * 4**2 * per_kernel
    assert Q(-999, 10**6) < estimate - bound < estimate + bound < Q(-998, 10**6)
    return {"order": order, "partial_sum": float(estimate),
            "series_error_bound": float(bound),
            "strict_interval": [-0.000999, -0.000998]}


def smeared_eq17(masses, rotation, g, points, radius, order):
    """Evaluate (17) on four L1-normalised separable smooth bumps.

    For fixed Gauss-Legendre points, contract the three kernels in sequence.
    Each link uses a two-dimensional tensor grid at either end. Chunking
    bounds memory without approximating the transfer matrices.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    weights = weights * bump(nodes)
    weights /= weights.sum()
    t = radius * np.repeat(nodes, order)
    x = radius * np.tile(nodes, order)
    prob = np.outer(weights, weights).ravel()
    row = np.zeros((2, prob.size))
    row[0] = 1.0
    for step, ((ta, xa), (tb, xb)) in enumerate(zip(points, points[1:])):
        assert abs(ta - tb) - abs(xa - xb) > 4 * radius
        left = (rotation.T @ row) * prob
        right = np.empty_like(left)
        for start in range(0, prob.size, 128):
            sl = slice(start, start + 128)
            dt = (ta - tb) + t[:, None] - t[None, sl]
            dx = (xa - xb) + x[:, None] - x[None, sl]
            tau = np.sqrt(dt*dt - dx*dx)
            for a, mass in enumerate(masses):
                right[a, sl] = (0.5 * np.sign(ta - tb)) * (left[a] @ special.j0(mass * tau))
        row = rotation @ right
        if step < 2:
            row = row[::-1]  # sigma_x between propagators, in the original basis
    return float(-g*g * (row[0] @ prob))


def run_suite_1a_continuum():
    """Continuum 1+1D momentum quadrature and checks of (16)-(18)."""
    m_phi, m_psi, g = 1.0, 1.3, 0.4
    M0 = np.array([[m_phi**2, g], [g, m_psi**2]])
    evals, R = linalg.eigh(M0)
    M_masses = np.sqrt(evals)

    # For each field smearing f(t,x)=b((t-t0)/rt)b((x-x0)/rx)/(rt rx)
    # its transform on shell is exp(i omega t0 - i p x0) bhat(omega rt) bhat(-p rx).
    def bump_ft_func(n_u=512):
        us = np.linspace(-1.0, 1.0, n_u, endpoint=False) + 1.0 / n_u
        du = 2.0 / n_u
        bu = bump(us)
        def bhat(w_arr):
            return (bu @ np.exp(1j * np.outer(us, w_arr))) * du
        return bhat

    bhat = bump_ft_func(512)

    def wightman_matrix(specs, P_max, N_p):
        """Midpoint quadrature of the vacuum Wightman form.

        Each spec is (t0, x0, rt, rx, field_idx). The commutator divided
        by i is 2 Im W = -(retarded - advanced) with Section 3's modes.
        """
        ps = np.linspace(-P_max, P_max, N_p, endpoint=False) + P_max / N_p
        dp = 2.0 * P_max / N_p
        n = len(specs)
        W = np.zeros((n, n), dtype=complex)
        space = {rx: bhat(-ps * rx) for rx in {spec[3] for spec in specs}}
        for alpha in range(2):
            om = np.sqrt(ps**2 + M_masses[alpha]**2)
            wt = dp / (2.0 * math.pi * 2.0 * om)
            time = {rt: bhat(om * rt) for rt in {spec[2] for spec in specs}}
            Fhat = np.zeros((n, N_p), dtype=complex)
            for idx, (t0, x0, rt, rx, fi) in enumerate(specs):
                # f_hat(w, p) = exp(i w t0 - i p x0) bhat(w rt) bhat(-p rx)
                Fhat[idx] = R[fi, alpha] * np.exp(1j * (om * t0 - ps * x0)) * time[rt] * space[rx]
            # W_{ab} += sum_p wt * conj(Fhat_a) * Fhat_b
            W += (Fhat.conj() * wt[None, :]) @ Fhat.T
        return W

    # First two sites at each of O1, O2, O3, then the two intermediate bumps.
    specs = [
        (-1.5, -1.8, 0.12, 0.12, 1),  # 0: psi in O1 (F_{psi->phi} = -g psi)
        (-1.5, -1.8, 0.12, 0.12, 0),  # 1: phi in O1
        ( 1.5,  2.0, 0.12, 0.12, 1),  # 2: psi in O2
        ( 1.5,  2.0, 0.12, 0.12, 0),  # 3: phi in O2
        ( 1.5, -1.8, 0.12, 0.12, 1),  # 4: psi in O3 (timelike future of O1)
        ( 1.5, -1.8, 0.12, 0.12, 0),  # 5: phi in O3
        ( 0.9, -0.2, 0.12, 0.12, 0),  # 6: phi at x in J^+(O1) cap O2^perp
        (-0.9,  0.2, 0.12, 0.12, 1),  # 7: psi at y in J^-(O2) cap O1^perp
    ]
    assert rectangle_margin(specs[0], specs[2]) > 0
    assert rectangle_margin(specs[0], specs[4], timelike=True) > 0
    # First vary spacing at fixed cutoff on the raw (unscaled) Wightman form.
    conv_quad = []
    W_ref = wightman_matrix(specs, P_max=100.0, N_p=2048)
    for Np in [256, 512, 1024, 2048]:
        Pmax = 100.0
        Wc = W_ref if Np == 2048 else wightman_matrix(specs, P_max=Pmax, N_p=Np)
        err = float(np.max(np.abs(Wc - W_ref)))
        conv_quad.append({"N_p": Np, "P_max": Pmax, "max_abs_err": err,
                          "Re_W_04": float(Wc[0, 4].real), "Im_W_04": float(Wc[0, 4].imag)})

    # Now vary the cutoff at the same momentum spacing, 200/2048.
    cutoff_changes = []
    prev = W_ref
    for pmax, count in [(200.0, 4096), (400.0, 8192)]:
        val = wightman_matrix(specs, P_max=pmax, N_p=count)
        change = float(np.max(abs(val - prev)))
        cutoff_changes.append({"P_max": pmax, "N_p": count, "difference": change})
        prev = val
    assert conv_quad[2]["max_abs_err"] < 1e-9
    assert cutoff_changes[-1]["difference"] < 1e-7
    W = (g * g) * W_ref  # F_a = -g Phi(spec_a), baseline cutoff 100.
    S = W.real
    Omega = 2.0 * W.imag  # [F_a, F_b] = i Omega_{ab}

    # Check Robertson-Schroedinger positivity S + i/2 Omega >= 0
    min_eig_RS = float(np.min(linalg.eigvalsh(S + 0.5j * Omega)))
    assert min_eig_RS >= -1e-13, min_eig_RS

    # Check spacelike commutator between O1 (0,1) and O2 (2,3) vanishes
    sl_comm_cont = float(np.max(np.abs(Omega[0:2, 2:4])))
    assert sl_comm_cont < 1e-9, sl_comm_cont

    # Check timelike commutator between O1 (0,1) and O3 (4,5) including off-diagonal mutual-force commutator!
    tl_comm_cont = float(np.max(np.abs(Omega[0:2, 4:6])))
    tl_comm_phipsi = float(abs(Omega[0, 5]))  # |[F_{psi->phi}(O1), F_{phi->psi}(O3)]| ~ g^3!
    assert tl_comm_phipsi > 1e-4, tl_comm_phipsi

    # Proposition 4. At O1 both variables have the same profile and commute.
    assert abs(Omega[0, 1]) < 1e-14
    eps_t = 0.5
    Sig_t = (eps_t**2) * np.eye(2)
    alpha_12 = Omega[0:2, 2:4]  # should be 0 -> damping = 1
    alpha_13 = Omega[0:2, 4:6]  # nonzero -> damping < 1
    damp_O2 = float(math.exp(-0.25 * float(alpha_12[:, 0].T @ linalg.solve(Sig_t, alpha_12[:, 0]))))
    damp_O3 = float(math.exp(-0.25 * float(alpha_13[:, 0].T @ linalg.solve(Sig_t, alpha_13[:, 0]))))
    assert abs(damp_O2 - 1.0) < 1e-12
    assert damp_O3 < 1.0 - 1e-4

    # Evaluate (18) at an intermediate two-variable reading.
    assert linalg.eigvalsh(Sig_t + 0.5j * Omega[6:8, 6:8])[0] > 0
    damp_mid_O2 = float(math.exp(-0.25 * float(Omega[6:8, 2].T @ linalg.solve(Sig_t, Omega[6:8, 2]))))
    # Check the timelike two-reading Gaussian law (Proposition 4).
    # X1 = F_{psi->phi}(O1) [idx 0], X2 = F_{psi->phi}(O3) [idx 4], [X1, X2] = i alpha_12
    # Exact joint covariance [[S11 + eps^2/2, S12], [S12, S22 + eps^2/2 + alpha_12^2/(2 eps^2)]]
    # Cross-check numerically via Gauss-Hermite quadrature of the characteristic function!
    a12 = float(Omega[0, 4])
    eps1_2m, eps2_2m = 0.6, 0.7
    b_t = 0.8
    q1_t = 0.35
    u_2m, w_2m = np.polynomial.hermite.hermgauss(41)
    # p(q1) E[e^{i b q2} | q1] = (eps1 / (2 pi sqrt(pi))) int ds dd (1/2)
    #   exp(-(eps1^2/4)(s^2+d^2) - i d q1 + (i/2) s b a12 - 0.5 (b^2 S22 + 2 b d S12 + d^2 S11) - eps2^2 b^2 / 4)
    # Test the full 2D (s,d) Gauss-Hermite integral against the conditional law.
    sc_s = 2.0 / eps1_2m
    sc_d = 1.0 / math.sqrt(0.25 * eps1_2m**2 + 0.5 * S[0, 0])
    s_pts, d_pts = u_2m * sc_s, u_2m * sc_d
    pref_2m = (eps1_2m / (4.0 * math.pi * math.sqrt(math.pi))) * sc_s * sc_d
    w_s = w_2m * np.exp(0.5j * s_pts * b_t * a12)
    w_d = w_2m * np.exp(-1j * d_pts * q1_t - b_t * S[0, 4] * d_pts)
    cf_num = pref_2m * math.exp(-0.5 * b_t**2 * S[4, 4] - 0.25 * eps2_2m**2 * b_t**2) * float(np.sum(w_s).real) * np.sum(w_d)
    var1_ex = S[0, 0] + 0.5 * eps1_2m**2
    var2_ex = S[4, 4] + 0.5 * eps2_2m**2 + (a12**2) / (2.0 * eps1_2m**2)
    p1_ex = math.exp(-0.5 * q1_t**2 / var1_ex) / math.sqrt(2.0 * math.pi * var1_ex)
    mu2_ex = (S[0, 4] / var1_ex) * q1_t
    v2c_ex = var2_ex - (S[0, 4]**2) / var1_ex
    cf_ex = p1_ex * np.exp(1j * b_t * mu2_ex - 0.5 * b_t**2 * v2c_ex)
    prop4_2mode_err = float(abs(cf_num - cf_ex))
    assert prop4_2mode_err < 1e-13, prop4_2mode_err
    # Check timelike O1 -> O3: back-action adds +0.5 * alpha^T Sig_t^{-1} alpha to variance of F_O3!
    var_O3_no_O1 = float(S[4, 4] + 0.5 * eps_t**2)
    var_O3_after_O1_ns = float(S[4, 4] + 0.5 * eps_t**2 + 0.5 * float(alpha_13[:, 0].T @ linalg.solve(Sig_t, alpha_13[:, 0])))
    assert var_O3_after_O1_ns > var_O3_no_O1

    # Proposition 3.1. For x and y, separation of the centres alone does not
    # suffice. Check strict spacelike/timelike separation of the full supports.
    specs_nogo = [
        (-0.5, -1.6, 0.12, 0.12, 0),  # sender
        (-0.5,  1.6, 0.12, 0.12, 1),  # receiver
        ( 0.6, -1.4, 0.12, 0.12, 0),  # x
        (-1.6,  1.4, 0.12, 0.12, 1),  # y
    ]
    spacelike_gap = min(rectangle_margin(specs_nogo[i], specs_nogo[j])
                        for i, j in [(0, 1), (0, 3), (1, 2), (2, 3)])
    timelike_gap = min(rectangle_margin(specs_nogo[i], specs_nogo[j], timelike=True)
                       for i, j in [(0, 2), (3, 1)])
    assert spacelike_gap > 0 and timelike_gap > 0
    assert specs_nogo[0][0] < specs_nogo[2][0] and specs_nogo[3][0] < specs_nogo[1][0]
    W_ng = wightman_matrix(specs_nogo, P_max=100.0, N_p=2048)
    S_ng = W_ng.real
    Om_ng = 2.0 * W_ng.imag
    assert abs(Om_ng[0, 1]) < 1e-9  # O1 perp O2
    assert abs(Om_ng[0, 3]) < 1e-9  # O1 perp y
    assert abs(Om_ng[2, 1]) < 1e-9  # x perp O2
    assert abs(Om_ng[2, 3]) < 1e-9  # x perp y!
    gam2 = float(Om_ng[3, 1])  # [psi(y), psi(O2)]/i
    gam1 = float(Om_ng[0, 2])  # [phi(O1), phi(x)]/i
    # Independent spacetime check of the two timelike commutators (no
    # momentum cutoff). Both use equal-width profiles at both endpoints.
    def timelike_commutator(spec_a, spec_b, steps=192):
        ta, xa, rt, rx, fa = spec_a
        tb, xb, rt2, rx2, fb = spec_b
        assert (rt, rx) == (rt2, rx2) and rectangle_margin(spec_a, spec_b, timelike=True) > 0
        u = (np.arange(steps) + 0.5) * 2 / steps - 1
        w = bump(u) * 2 / steps
        profile = np.correlate(w, w, mode="full")
        diffs = np.arange(-steps + 1, steps) * 2 / steps
        tau = np.sqrt((ta - tb + rt * diffs[:, None])**2 - (xa - xb + rx * diffs[None, :])**2)
        values = np.array([profile @ special.j0(mass * tau) @ profile for mass in M_masses])
        return float(-0.5 * np.sign(ta-tb) * ((R[fa] * R[fb]) @ values))

    gam1_position = timelike_commutator(specs_nogo[0], specs_nogo[2])
    gam2_position = timelike_commutator(specs_nogo[3], specs_nogo[1])
    commutator_error = max(abs(gam1_position - gam1), abs(gam2_position - gam2))
    assert commutator_error < 1e-6, commutator_error
    gam = gam1 * gam2
    assert abs(gam) > 1e-4, f"Expected nonzero gamma, got {gam}"
    # Closed-form ratio for W(s phi(O1))^dag E_{M_g}(W(t psi(O2))) W(s phi(O1)) / E_{M_g}(W(t psi(O2))):
    eps_ng, s_ng, t_ng = 0.5, 1.0, 1.0
    A_ng = eps_ng**2 + 0.5 * (t_ng**2) * (gam2**2) * S_ng[2, 2]
    B_ng = (t_ng**2) * gam2 * S_ng[1, 2]
    # Compare Gaussian quadrature with (16) at the same input covariances.
    u_ng, w_ng = np.polynomial.hermite.hermgauss(61)
    k_ng = u_ng / math.sqrt(A_ng)
    # With [phi(f1), phi(f)] = +i gam1, [psi(h), psi(f2)] = +i gam2 (Om_ng = 2 Im W):
    #   e^{-ikM} psi(f2) e^{ikM} = psi(f2) + k gam2 phi(f)
    #   e^{-iA} e^{iB} e^{iA} = e^{iB + [A,B]} => factor e^{+i s t k gam}
    #   Gaussian integral: int dk exp(-A k^2 - (B - i s t gam) k) = sqrt(pi/A) exp((B - i s t gam)^2 / (4A))
    #   Divide by exp(B^2 / (4A)) => exp((-s^2 t^2 gam^2 - 2 i s t gam B) / (4A)).
    num = sum(wv * np.exp(+1j * s_ng * t_ng * gam * kv - B_ng * kv)
              for wv, kv in zip(w_ng / math.sqrt(math.pi), k_ng))
    den = sum(wv * np.exp(-B_ng * kv)
              for wv, kv in zip(w_ng / math.sqrt(math.pi), k_ng))
    ratio_num = num / den
    ratio_exact = np.exp((-s_ng**2 * t_ng**2 * gam**2 - 2j * s_ng * t_ng * gam * B_ng) / (4.0 * A_ng))
    assert abs(ratio_num - ratio_exact) < 1e-12, (ratio_num, ratio_exact)
    signal_prop31 = float(abs(ratio_exact.real - 1.0))
    assert signal_prop31 > 1e-5, signal_prop31

    # Proposition 3.2. Compute the formal coefficient of eps^(-2) in this example.
    # Point-limit check with exact 1+1D Bessel J_0 Pauli-Jordan propagator:
    #   Delta_M(t, x) = 0.5 * sgn(t) * J_0(M * sqrt(t^2 - x^2)) * theta(t^2 - x^2)
    def delta_mat(dt, dx):
        if dt * dt <= dx * dx:
            return np.zeros((2, 2))
        s = math.sqrt(dt * dt - dx * dx)
        sgn = 1.0 if dt > 0 else -1.0
        d_diag = np.diag([0.5 * sgn * float(special.j0(M_masses[0] * s)),
                          0.5 * sgn * float(special.j0(M_masses[1] * s))])
        return R @ d_diag @ R.T

    # Geometry: O1=(-1.5,-1.8), O2=(1.5,2.0) [O1 perp O2],
    #           y=(-0.9, 0.2) in J^-(O2) cap O1^perp, x=(0.9,-0.2) in J^+(O1) cap O2^perp, y < x!
    x1 = (-1.5, -1.8)
    x2 = ( 1.5,  2.0)
    y_pt = (-0.9,  0.2)
    x_pt = ( 0.9, -0.2)
    assert np.all(delta_mat(x2[0] - x1[0], x2[1] - x1[1]) == 0.0)
    assert np.all(delta_mat(y_pt[0] - x1[0], y_pt[1] - x1[1]) == 0.0)
    assert np.all(delta_mat(x2[0] - x_pt[0], x2[1] - x_pt[1]) == 0.0)
    sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]])
    d_1x = delta_mat(x1[0] - x_pt[0], x1[1] - x_pt[1])[0, :]  # row vector [D^{phi phi}, D^{phi psi}]
    d_xy = delta_mat(x_pt[0] - y_pt[0], x_pt[1] - y_pt[1])
    d_y2 = delta_mat(y_pt[0] - x2[0], y_pt[1] - x2[1])[:, 0]  # col vector [D^{phi phi}; D^{psi phi}]
    eq17 = float(-(g * g) * (d_1x @ (sigma_x @ d_xy @ sigma_x) @ d_y2))
    points = [x1, x_pt, y_pt, x2]
    bounds = certify_eq17_point(m_phi, m_psi, g, points)
    assert abs(bounds["partial_sum"] - eq17) < 1e-15
    assert abs(smeared_eq17(M_masses, R, g, points, 0.0, 3) - eq17) < 1e-15
    # Verify all three spacelike gaps for the smeared example as well.
    radius = 0.12
    assert min(rectangle_margin((*a, radius, radius), (*b, radius, radius))
               for a, b in ((x1, x2), (x1, y_pt), (x_pt, x2))) > 0
    smeared = []
    for order in [12, 20, 32, 40]:
        val = smeared_eq17(M_masses, R, g, points, radius, order)
        smeared.append({"order_per_axis": order, "eq17": val, "coefficient": val / 4})
    assert abs(smeared[-1]["eq17"]) > 1e-4
    assert abs(smeared[-1]["eq17"] - smeared[-2]["eq17"]) < 1e-8

    return {
        "params": {"m_phi": m_phi, "m_psi": m_psi, "g": g, "M_minus": float(M_masses[0]), "M_plus": float(M_masses[1])},
        "min_eig_RS": min_eig_RS,
        "spacelike_comm": sl_comm_cont,
        "timelike_comm_max": tl_comm_cont,
        "timelike_comm_phipsi": tl_comm_phipsi,
        "damping_O2_spacelike": damp_O2,
        "damping_O3_timelike": damp_O3,
        "damping_mid_O2": damp_mid_O2,
        "var_O3_no_O1": var_O3_no_O1,
        "var_O3_after_O1_ns": var_O3_after_O1_ns,
        "prop4_2mode_cf_err": prop4_2mode_err,
        "prop31_supports": specs_nogo,
        "prop31_min_spacelike_gap": spacelike_gap,
        "prop31_min_timelike_gap": timelike_gap,
        "prop31_commutators": [gam1, gam2],
        "prop31_bessel_commutators": [gam1_position, gam2_position],
        "prop31_commutator_error": commutator_error,
        "prop31_gamma": gam,
        "prop31_ratio_exact": [float(ratio_exact.real), float(ratio_exact.imag)],
        "prop31_ratio_err": float(abs(ratio_num - ratio_exact)),
        "prop31_signal_Re": signal_prop31,
        "prop32_eq17_point": eq17,
        "prop32_coeff_order_eps_m2": eq17 / 4,
        "prop32_point_certificate": bounds,
        "prop32_points": points,
        "prop32_radius": radius,
        "prop32_smearing_quadrature": smeared,
        "quadrature_convergence": conv_quad,
        "cutoff_changes": cutoff_changes,
    }


# ==============================================================================
# Part 4: A coupled spin circuit with a discrete causal order
# ==============================================================================

def run_suite_2_nonlinear_circuit():
    """Discrete tests with two spins per site, without a continuum limit."""
    L = 5
    d_site = 4
    # Local 2-field operators (4x4): phi = sigma_x x I, psi = I x sigma_x; kinetic = sigma_z x I + I x sigma_z
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    phi_l = np.kron(sx, I2)
    psi_l = np.kron(I2, sx)
    kin_l = np.kron(sz, I2) + np.kron(I2, sz)

    g = 0.45
    lam12 = 0.35
    J_hop = 0.55
    # Local interaction V_int(phi, psi) = g phi psi + lam12 (phi + 0.3 I)^2 (psi - 0.2 I)^2
    # The shifted polynomial reduces to a constant, two linear terms and a product.
    I4 = np.eye(4, dtype=complex)
    V_int_l = g * (phi_l @ psi_l) + lam12 * (np.linalg.matrix_power(phi_l + 0.3 * I4, 2) @ np.linalg.matrix_power(psi_l - 0.2 * I4, 2))
    V_int_l = 0.5 * (V_int_l + V_int_l.conj().T)

    # Confirm the reduction before building the static two-site gate.
    reduced = g * (phi_l @ psi_l) + lam12 * ((1.09*I4 + 0.6*phi_l) @ (1.04*I4 - 0.4*psi_l))
    assert np.max(abs(V_int_l - reduced)) < 1e-14
    H_bond = (0.5 * (np.kron(kin_l, I4) + np.kron(I4, kin_l))
              + J_hop * (np.kron(phi_l, phi_l) + np.kron(psi_l, psi_l))
              + 0.5 * (np.kron(V_int_l, I4) + np.kron(I4, V_int_l)))
    G_gate = linalg.expm(-1j * 0.7 * H_bond)

    # Build causal layers on L=5 open chain:
    #   even: (0,1), (2,3);   odd: (1,2), (3,4)
    def layer_bonds(t):
        return [(0, 1), (2, 3)] if (t % 2 == 0) else [(1, 2), (3, 4)]

    # Check the three-region geometry by reachability through causal layers.
    #   O1 perp O2, y in J^-(O2) cap O1^perp, x in J^+(O1) cap O2^perp, y < x,
    #   O_mid = {y, x}, O_mid cap J^-(O1) = empty, O_mid cap J^+(O2) = empty.
    T_max = 6
    def forward_cone(t0, j0):
        cone = {(t0, j0)}
        cur = {j0}
        for t in range(t0, T_max):
            nxt = set(cur)
            for a, b in layer_bonds(t):
                if a in cur or b in cur:
                    nxt.update((a, b))
            cur = nxt
            for j in cur:
                cone.add((t + 1, j))
        return cone

    O1, O2, y_pt, x_pt = (0, 0), (2, 4), (0, 4), (5, 1)

    def spacelike(a, b):
        return a not in forward_cone(*b) and b not in forward_cone(*a)

    assert spacelike(O1, O2) and spacelike(O1, y_pt) and spacelike(x_pt, O2)
    assert x_pt in forward_cone(*O1) and O2 in forward_cone(*y_pt)
    assert x_pt in forward_cone(*y_pt)

    # Fast tensor-contraction statevector evolution
    def apply_1site(psi, op4, j):
        sh = [d_site] * L
        arr = psi.reshape(sh)
        out = np.tensordot(op4, arr, axes=([1], [j]))
        out = np.moveaxis(out, 0, j)
        return out.reshape(-1)

    def apply_2site(psi, gate16, j):
        sh = [d_site] * j + [d_site, d_site] + [d_site] * (L - j - 2)
        arr = psi.reshape(sh)
        g4 = gate16.reshape(d_site, d_site, d_site, d_site)
        out = np.tensordot(g4, arr, axes=([2, 3], [j, j + 1]))
        out = np.moveaxis(out, [0, 1], [j, j + 1])
        return out.reshape(-1)

    def evolve_layer(psi, t, inverse=False):
        gt = G_gate.conj().T if inverse else G_gate
        for a, b in layer_bonds(t):
            psi = apply_2site(psi, gt, a)
        return psi

    def evolve_to(psi, t_from, t_to):
        if t_to > t_from:
            for t in range(t_from, t_to):
                psi = evolve_layer(psi, t, inverse=False)
        elif t_to < t_from:
            for t in range(t_from - 1, t_to - 1, -1):
                psi = evolve_layer(psi, t, inverse=True)
        return psi

    def apply_heis_op(psi, op4, t_op, j_op):
        """Apply Heisenberg operator op4(t_op, j_op) = U(t_op)^dag op4_j U(t_op) to |psi> at t=0."""
        v = evolve_to(psi, 0, t_op)
        v = apply_1site(v, op4, j_op)
        return evolve_to(v, t_op, 0)

    # Initial entangled state |psi0> (random reproducible normalized state)
    rng = np.random.default_rng(10420)
    dim = d_site ** L
    psi0 = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    psi0 /= np.linalg.norm(psi0)

    # Local intervention U1 at O1, local effect B2 at O2 (non-trivial!)
    U1_loc = linalg.expm(-1j * (0.9 * phi_l + 0.5 * kin_l))
    B2_loc = 0.5 * (I4 + 0.5 * psi_l + 0.3 * (phi_l @ psi_l))
    B2_loc = 0.5 * (B2_loc + B2_loc.conj().T)
    assert np.all(linalg.eigvalsh(B2_loc) >= -1e-12) and np.all(linalg.eigvalsh(B2_loc) <= 1.0 + 1e-12)

    # Bogoliubov local perturbation U_O(k) = T exp(-i k (V(y) + V(x))) = exp(-i k V(x)) exp(-i k V(y))
    # Naive non-time-ordered unitary U_naive(k) = exp(-i k (V(y) + V(x)))
    def apply_U_bog(psi, k_val, inverse=False):
        Vy_gate = linalg.expm((1j if inverse else -1j) * k_val * V_int_l)
        Vx_gate = linalg.expm((1j if inverse else -1j) * k_val * V_int_l)
        if not inverse:
            # U_bog = e^{-ik V_x} e^{-ik V_y} => apply V_y first, then V_x
            v = apply_heis_op(psi, Vy_gate, y_pt[0], y_pt[1])
            v = apply_heis_op(v, Vx_gate, x_pt[0], x_pt[1])
        else:
            # U_bog^dag = e^{+ik V_y} e^{+ik V_x} => apply V_x first, then V_y
            v = apply_heis_op(psi, Vx_gate, x_pt[0], x_pt[1])
            v = apply_heis_op(v, Vy_gate, y_pt[0], y_pt[1])
        return v

    psi_with_U1 = apply_heis_op(psi0, U1_loc, *O1)

    def two_kick_spectral_average(state, inverse=False, eps=0.7):
        """Independent evaluation of the Gaussian k integral from the spectrum.

        U(k) is a sum of 16 ordered products of projectors with frequencies
        lambda_a+lambda_b. The Gaussian average multiplies each interference
        term by exp(-(freq_i-freq_j)^2/(4 eps^2)).
        """
        vals, basis = linalg.eigh(V_int_l)
        proj = [np.outer(col, col.conj()) for col in basis.T]
        first, second = (x_pt, y_pt) if inverse else (y_pt, x_pt)
        components = []
        for p_first in proj:
            v = apply_heis_op(state, p_first, *first)
            for p_second in proj:
                components.append(apply_heis_op(v, p_second, *second))
        states = np.stack(components)
        assert np.linalg.norm(np.sum(states, axis=0) - state) < 1e-12
        observed = np.stack([apply_heis_op(v, B2_loc, *O2) for v in states])
        freqs = np.add.outer(vals, vals).ravel()
        gaussian = np.exp(-np.subtract.outer(freqs, freqs)**2 / (4 * eps**2))
        avg = np.sum(gaussian * (states.conj() @ observed.T))
        assert abs(avg.imag) < 1e-13
        return float(avg.real)

    def two_kick_quadrature(state, inverse, order, eps=0.7):
        nodes, weights = np.polynomial.hermite.hermgauss(order)
        avg = 0.0
        for w, k in zip(weights / math.sqrt(math.pi), nodes / eps):
            v = apply_U_bog(state, k, inverse=inverse)
            avg += w * np.vdot(v, apply_heis_op(v, B2_loc, *O2)).real
        return float(avg)

    inputs = [psi0, psi_with_U1]
    spectral = np.array([[two_kick_spectral_average(v, inverse) for v in inputs]
                         for inverse in (False, True)])
    sorkin_bog_nl, sorkin_wrong_nl = map(float, abs(spectral[:, 1] - spectral[:, 0]))
    assert sorkin_bog_nl < 1e-13 and sorkin_wrong_nl > 1e-6
    two_kick_rows = []
    for order in (9, 17, 25):
        approx = np.array([[two_kick_quadrature(v, inverse, order) for v in inputs]
                           for inverse in (False, True)])
        two_kick_rows.append({
            "nodes": order, "max_expectation_error": float(np.max(abs(approx - spectral))),
            "forward_change": float(abs(approx[0, 1] - approx[0, 0])),
            "reverse_change": float(abs(approx[1, 1] - approx[1, 0]))})
    assert two_kick_rows[-1]["max_expectation_error"] < 1e-12


    # Coefficient of the double commutator for the naive single exponential.
    # Check [U1, -1/4 eps^-2 [V_y + V_x, [V_y + V_x, B2]]] via statevector action!
    def apply_H_mid(v):
        return apply_heis_op(v, V_int_l, y_pt[0], y_pt[1]) + apply_heis_op(v, V_int_l, x_pt[0], x_pt[1])
    def apply_B2(v):
        return apply_heis_op(v, B2_loc, O2[0], O2[1])
    def double_comm_expectation(ps):
        # <ps| [H, [H, B2]] |ps> = <ps| H^2 B2 + B2 H^2 - 2 H B2 H |ps>
        H_ps = apply_H_mid(ps)
        B_ps = apply_B2(ps)
        BH_ps = apply_B2(H_ps)
        H2_ps = apply_H_mid(H_ps)
        return float((np.vdot(H2_ps, B_ps) + np.vdot(B_ps, H2_ps) - 2.0 * np.vdot(H_ps, BH_ps)).real)
    # Compute the eps^(-2) coefficient only.
    sig_naive_order2 = float(abs(-0.25 * (double_comm_expectation(psi_with_U1) - double_comm_expectation(psi0))))
    assert sig_naive_order2 > 1e-6, sig_naive_order2

    # Compare the two spacelike orders on the chosen initial vector.
    U_y = linalg.expm(-1j * 0.6 * V_int_l)
    U_x = linalg.expm(-1j * 0.8 * V_int_l)
    v12 = apply_heis_op(apply_heis_op(psi0, U_x, O2[0], O2[1]), U_y, O1[0], O1[1])
    v21 = apply_heis_op(apply_heis_op(psi0, U_y, O1[0], O1[1]), U_x, O2[0], O2[1])
    sl_comm_nl = float(np.linalg.norm(v12 - v21))
    assert sl_comm_nl < 1e-13, sl_comm_nl

    # Evaluate the density at a finite Fourier grid on the spin circuit.
    eps_nl = 1.0
    k_nl = np.linspace(-6.5 / eps_nl, 6.5 / eps_nl, 65)
    dk_nl = k_nl[1] - k_nl[0]
    g_hat_nl = (eps_nl**2 / math.pi)**0.25 * np.exp(-0.5 * (eps_nl * k_nl)**2)
    c_nl = (dk_nl / math.sqrt(2.0 * math.pi)) * g_hat_nl
    vecs = [apply_U_bog(psi0, kv, inverse=False) for kv in k_nl]
    G_nl = np.array([[np.vdot(vecs[a], vecs[b]) for b in range(len(k_nl))] for a in range(len(k_nl))])
    qs_nl = np.linspace(-10.0, 10.0, 801)
    v_nl = c_nl[:, None] * np.exp(-1j * np.outer(k_nl, qs_nl))
    p_nl = np.einsum('aq,ab,bq->q', v_nl.conj(), G_nl, v_nl).real
    norm_nl = float(trapezoid(p_nl, qs_nl))
    min_nl = float(np.min(p_nl))
    assert min_nl > -1e-12 and abs(norm_nl - 1.0) < 1e-4, (norm_nl, min_nl)

    def finite_family_check():
        """Five circuit events, including two intermediate three-kick readings.

        Read the actual phi*psi term after reducing the local polynomial at
        a two-level site. For the three kicks of one event the same k is used
        at all three points. Both intermediate outcomes are integrated out.
        """
        sender = (0, 4)
        region1 = [(0, 2), (1, 3), (2, 3)]  # y, z, x
        region2 = [(1, 2), (2, 2), (3, 2)]
        rec_c, rec_d = (3, 0), (3, 1)
        regions = [[sender], region1, region2, [rec_c], [rec_d]]
        # All causal edges respect this order. Verify there are paths even
        # though the two receivers are spacelike to the sender and each other.
        def reaches(left, right):
            return any(q in forward_cone(*p) for p in left for q in right)

        assert all(not reaches(regions[i], regions[j]) for i in range(5) for j in range(i))
        assert all(reaches(regions[i], regions[j])
                   for i, j in [(0, 1), (0, 2), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4)])
        assert all(not reaches(regions[i], regions[j]) for i, j in [(0, 3), (0, 4), (3, 4)])
        for y, z, x in (region1, region2):
            assert z in forward_cone(*y) and x in forward_cone(*z)
            assert x in forward_cone(*sender) and z not in forward_cone(*sender)
            assert all(c in forward_cone(*y) and c not in forward_cone(*z) for c in (rec_c, rec_d))

        product = phi_l @ psi_l
        v = float(np.trace(product @ V_int_l).real / d_site)
        assert abs(v - (g - 0.24 * lam12)) < 1e-14
        assert np.allclose(product @ product, I4)
        eps = 0.5
        # The conjugation of a three-kick product with product^2=I has only
        # the harmonics exp(2 i j theta), |j| <= 3, theta=k*v. Seven samples
        # integrate this polynomial exactly with Gaussian moments from (8).
        theta = np.pi * np.arange(7) / 7.0
        j = np.arange(-3, 4)
        harmonics = np.exp(2j * np.outer(j, theta))
        moments = np.exp(-(v * j / eps)**2)
        weights = (moments @ harmonics.conj()).real / 7
        assert np.max(np.abs(harmonics @ weights - moments)) < 2e-15
        assert np.min(weights) > 0
        # A single retained event U(k)=exp(-ik v product) has mean -v*sign
        # on the two eigenspaces. Integrate its Gaussian density over q>0.
        plus = 0.5 * (I4 - special.erf(v / eps) * product)
        order_residual = 0.0

        def kick(path, angle, state, *, inverse=False):
            if inverse:
                path, angle = path[::-1], -angle
            gate = math.cos(angle) * I4 - 1j * math.sin(angle) * product
            for point in path:
                state = apply_heis_op(state, gate, *point)
            return state

        def probabilities(state):
            nonlocal order_residual
            u = evolve_to(state, 0, rec_c[0])
            c = apply_1site(u, plus, rec_c[1])
            d = apply_1site(u, plus, rec_d[1])
            cd = apply_1site(c, plus, rec_d[1])
            dc = apply_1site(d, plus, rec_c[1])
            order_residual = max(order_residual, float(np.linalg.norm(cd - dc)))
            pc, pd, both = (float(np.vdot(u, vec).real) for vec in (c, d, cd))
            return np.array([both, pc - both, pd - both, 1 - pc - pd + both])

        def average(state, *, inverse=False, reduced=False):
            # The support argument allows each x and z to drop out, since
            # they commute with the remaining effect at that backward step.
            b1, b2 = (region1[:1], region2[:1]) if reduced else (region1, region2)
            out = np.zeros(4)
            for a, w1 in zip(theta, weights):
                after_b1 = kick(b1, a, state, inverse=inverse)
                for b, w2 in zip(theta, weights):
                    after_b2 = kick(b2, b, after_b1, inverse=inverse)
                    out += w1 * w2 * probabilities(after_b2)
            assert np.min(out) > 0 and abs(out.sum() - 1) < 1e-13
            return out

        altered = apply_heis_op(psi0, U1_loc, *sender)
        p, p_a = average(psi0), average(altered)
        def conditional(dist):
            return dist[0] / (dist[0] + dist[1])

        joint_change = float(np.max(abs(p_a - p)))
        conditional_change = float(abs(conditional(p_a) - conditional(p)))
        support_error = float(np.max(abs(p - average(psi0, reduced=True))))
        wrong = float(np.max(abs(average(altered, inverse=True) - average(psi0, inverse=True))))
        disturbance = float(np.max(abs(p - probabilities(psi0))))
        assert max(joint_change, conditional_change, support_error, order_residual) < 1e-12
        assert wrong > 1e-9 and disturbance > 1e-6, (wrong, disturbance)
        return {"regions": regions, "coefficient": v, "epsilon": eps,
                "joint_bins_pp_pm_mp_mm": p.tolist(),
                "p_D_positive_given_C_positive": float(conditional(p)),
                "max_intervention_change": joint_change,
                "conditional_change": conditional_change, "support_error": support_error,
                "receiver_order_error": order_residual, "reverse_time_change": wrong,
                "max_change_if_intermediates_omitted": disturbance}

    return {
        "L": L, "dim": dim, "T_max": T_max, "g": g, "lam12": lam12, "J_hop": J_hop,
        "O1": list(O1), "O2": list(O2), "y_pt": list(y_pt), "x_pt": list(x_pt),
        "two_kick_spectral_expectations": spectral.tolist(),
        "two_kick_quadrature": two_kick_rows,
        "sorkin_bogoliubov_signal": sorkin_bog_nl,
        "sorkin_wrong_order_signal": sorkin_wrong_nl,
        "sorkin_naive_exp_order_epsm2_signal": sig_naive_order2,
        "spacelike_comm_err": sl_comm_nl,
        "p_grid_norm": norm_nl, "p_grid_min": min_nl,
        "finite_family": finite_family_check(),
    }


def main():
    results = {}
    print("[1/4] Cross-checking Gaussian Bargmann kernel vs truncated M=2 Fock space...")
    results["bargmann_vs_fock"] = test_bargmann_vs_fock()
    print("  OK:", json.dumps(results["bargmann_vs_fock"]))

    print("[2/4] Running Suite 1B: 1+1D symplectic lightcone Bogoliubov instrument...")
    results["suite_1b_bogoliubov"] = run_suite_1b_bogoliubov()
    s1b = results["suite_1b_bogoliubov"]
    print(f"  I_cl={s1b['I_cl']:.6f}, <q>_(eps=10)={s1b['mean_coh_eps10']:.6f}, <q>_vac={s1b['mean_vac_eps10']:.2e}")
    print(f"  p_norm={s1b['p_grid_norm']:.8f}, p_min={s1b['p_grid_min']:.2e}, g0_mean={s1b['g0_mean']:.2e}")
    print(f"  SL_T_comm={s1b['spacelike_T_comm']:.2e}, SL_2ev_err={s1b['spacelike_2event_order_err']:.2e}")
    print(f"  Sorkin pairing={s1b['sorkin_correct_symp_max']:.2e} (exp={s1b['sorkin_correct_exp']:.2e}), reversed={s1b['sorkin_wrong_symp_max']:.2e} (exp={s1b['sorkin_wrong_exp']:.2e})")
    print(f"  TL_order_diff={s1b['timelike_2event_order_diff']:.6f}, causal_shift_q2={s1b['causal_shift_q2_k1_1']:.6f}")
    for row in s1b["continuity_check"]:
        print(f"  delta_k={row['delta_k']:.6f} beta_distance={row['beta_distance_HS']:.8f} "
              f"vacuum_distance={row['vacuum_distance']:.8f} coherent_distance={row['coherent_distance']:.8f}")
    print("  Convergence table:")
    for r in s1b["convergence_table"]:
        print(f"    N_x={r['N_x']:2d} N_t={r['N_t']:2d} h={r['h']:.4f} | ||beta||_HS^2={r['beta_HS_sq']:.6f} | <O_0>={r['q_mean_k0']:.6f} | I_cl={r['I_cl']:.6f}")

    print("[3/4] Running Suite 1A: 1+1D force readings and the examples in Propositions 3.1 and 3.2...")
    results["suite_1a_continuum"] = run_suite_1a_continuum()
    s1a = results["suite_1a_continuum"]
    print(f"  min_eig(S+iOm/2)={s1a['min_eig_RS']:.2e}, SL_comm={s1a['spacelike_comm']:.2e}, TL_phipsi={s1a['timelike_comm_phipsi']:.6f}")
    print(f"  damp_O2={s1a['damping_O2_spacelike']:.12f}, damp_O3={s1a['damping_O3_timelike']:.6f}")
    print(f"  Prop 3.1 ratio_err={s1a['prop31_ratio_err']:.2e}, signal={s1a['prop31_signal_Re']:.6f}")
    print(f"  Prop 3.2 point limit C={s1a['prop32_eq17_point']:.6e}, coefficient C/4={s1a['prop32_coeff_order_eps_m2']:.6e}")
    print("  Quadrature convergence:")
    for r in s1a["quadrature_convergence"]:
        print(f"    N_p={r['N_p']:4d} max_abs_err={r['max_abs_err']:.2e}")

    for row in s1a["cutoff_changes"]:
        print(f"    P_max={row['P_max']:.0f} N_p={row['N_p']} cutoff_change={row['difference']:.2e}")

    print("[4/4] Checking the coupled spin circuit and five-event family...")
    results["suite_2_nonlinear_circuit"] = run_suite_2_nonlinear_circuit()
    s2 = results["suite_2_nonlinear_circuit"]
    print(f"  L={s2['L']} dim={s2['dim']} O1={s2['O1']} O2={s2['O2']} y={s2['y_pt']} x={s2['x_pt']}")
    print(f"  Two kicks, averaged change={s2['sorkin_bogoliubov_signal']:.2e}, "
          f"reversed={s2['sorkin_wrong_order_signal']:.6e}")
    print(f"  Naive exponential, change of coefficient={s2['sorkin_naive_exp_order_epsm2_signal']:.6e}")
    print(f"  SL_comm={s2['spacelike_comm_err']:.2e}, p_norm={s2['p_grid_norm']:.8f}, p_min={s2['p_grid_min']:.2e}")

    family = s2["finite_family"]
    print(f"  P(D+|C+)={family['p_D_positive_given_C_positive']:.9f}, "
          f"max bin change={family['max_intervention_change']:.2e}, "
          f"reversed={family['reverse_time_change']:.2e}")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verification_data.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2, allow_nan=False)
        f.write("\n")
    print("\nALL CHECKS PASSED. Saved verification_data.json")


if __name__ == "__main__":
    main()
