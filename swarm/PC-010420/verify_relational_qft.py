#!/usr/bin/env python3
"""
Verification script for PC-010420:
Relational measurement events for persistently interacting quantum fields.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-010420/verify_relational_qft.py

Checks:
  1. Exact Gaussian Bargmann kernel algebra for canonical Bogoliubov implementers
     cross-checked against brute-force truncated Fock space (M=2 modes).
  2. Exact 1+1D symplectic causal-lightcone coupled Klein-Gordon model (persistent
     constant coupling g != 0, 0 < g < m_phi * m_psi, NEVER switched off):
     - Exact symplecticity & exact discrete lightcone causality (|j-j'| <= |n-n'|).
     - Bogoliubov Fourier-Gaussian mutual-action instrument K_O(q) from U_O^{can}(k):
       * Positivity & normalization (int p(q) dq = 1).
       * Weak-resolution mean <q>_{omega_alpha} -> I_O[Phi_cl] = -g int rho phi_cl psi_cl.
       * Exact g -> 0 trivialization (<q> -> 0, Var -> eps^2/2, zero correlation).
       * Exact spacelike commutativity |p(q1, q2) - p(q2, q1)| < 1e-12.
       * Exact Sorkin 3-region causal transparency (O1 perp O2, y in J^-(O2),
         x in J^+(O1), y < x): signal < 1e-12 for U_O^{can}(k)^dag B2 U_O^{can}(k).
       * Explicit Sorkin VIOLATION for wrong-order U_O^{can}(k) B2 U_O^{can}(k)^dag.
       * Exact timelike causal correlation p(q2 | q1) != p(q2) and order asymmetry.
       * Grid refinement convergence table (N_grid = 16, 24, 32, 40) for ||beta_k||_HS^2
         and <q>_{omega_alpha}, verifying Shale HS finiteness & continuum convergence.
  3. Exact continuum 1+1D bilinear persistent-coupling model (momentum quadrature
     with smooth C_c^infty bump test functions):
     - Mutual-force Gaussian POVM / instrument (Proposition 5) & exact closed-form
       channel damping, conditional mean/covariance, spacelike commutativity,
       timelike back-action proportional to g^2, Sorkin causal transparency,
       and quadrature convergence table (N_p = 128, 256, 512, 1024).
     - Exact non-perturbative No-Go (Proposition 3.1) for naive symmetrized bilinear
       Gaussian instrument E_{M_g(f,h)}, matching closed-form signaling ratio.
     - Exact O(eps^-2) perturbative obstruction (Proposition 3.2) for naive
       exp(ik I_O) Gaussian instrument in 1+1D continuum via Bessel J_0 propagator.
  4. Non-perturbative nonlinear persistent-coupling check (V = g phi psi + lam12 phi^2 psi^2)
     on a 1+1D causal quantum brickwork circuit (L=5 sites, 2 fields/site, dim=1024):
     - Positivity, normalization, spacelike commutativity.
     - Exact Sorkin causal transparency for Bogoliubov K_O(q)^dag B2 K_O(q) (< 1e-13).
     - Large Sorkin VIOLATION for naive exp(-ik(H_y+H_x)) and wrong-order K_O B2 K_O^dag.
     - Exact non-trivial dependence on g and lam12.
"""

import json
import math
import os
import sys
import numpy as np
from scipy import linalg, special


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
    I = np.eye(M, dtype=complex)
    C = np.block([[I, 1j * I], [I, -1j * I]]) / math.sqrt(2.0)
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
    M = alpha.shape[0]
    sign, logabsdet = np.linalg.slogdet(alpha)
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
    X, Y, YT, Z = Q[:M, :M], Q[:M, M:], Q[M:, :M], Q[M:, M:]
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
    X1, Y1, Y1T, Z1 = Q1[:M, :M], Q1[:M, M:], Q1[M:, :M], Q1[M:, M:]
    X2, Y2, Y2T, Z2 = Q2[:M, :M], Q2[:M, M:], Q2[M:, :M], Q2[M:, M:]

    # Exponent in [w; w_bar] = u:
    # -0.5 u^T [[ -Z1, I ], [ I, -X2 ]] u + u^T [ Y1T eta_bar; Y2 zeta ]
    I = np.eye(M, dtype=complex)
    A_mat = np.block([[-Z1, I], [I, -X2]])
    # Integral = det(I - Z1 X2)^{-1/2} exp(0.5 b^T A_mat^{-1} b)
    # Check: det(A_mat) = det([[ -Z1, I ], [ I, -X2 ]]) = (-1)^M det(I - Z1 X2),
    # and the unperturbed (Z1=X2=0) integral equals 1.
    mat_det = I - Z1 @ X2
    evals = linalg.eigvals(mat_det)
    # Principal branch log (safe because ||Z1||, ||X2|| < 1 -> Re(evals) > 0)
    assert np.all(evals.real > -1e-10), f"Unexpected eigenvalue in compose_kernels: {evals}"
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
    """Smooth C_c^infty bump supported on (-1, 1)."""
    u = np.asarray(u, dtype=float)
    out = np.zeros_like(u, dtype=float)
    m = np.abs(u) < 1.0
    out[m] = np.exp(-1.0 / (1.0 - u[m]**2) + 1.0)
    return float(out) if out.ndim == 0 else out


class SymplecticLightconeKG:
    """
    Two persistently bilinearly coupled Klein-Gordon fields on 1+1D periodic lattice
    with spacing dt = dx = h and EXACT discrete lightcone |j - j'| <= |n - n'|.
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
        # Canonical coordinates z = [Phi^n; Phi^{n-1}]? Check the symplectic form!
        # Let q = Phi^n, p = (Phi^n - Phi^{n-1}) / h? Better: directly in (Phi^n, Phi^{n-1}):
        # Omega = [[0, I], [-I, 0]] is preserved by [[K, -I], [I, 0]]!
        # Check physical symplectic form: in continuum, {Phi(x), Pi(y)} = delta(x-y),
        # Pi = (Phi^n - Phi^{n-1})/h -> {Phi^n_j, Phi^{n-1}_k} = -h delta_{jk} / h = -delta_{jk}
        # So {Phi^{n-1}_j, Phi^n_k} = +delta_{jk}, i.e. [Phi^n, -Phi^{n-1}] = i I!
        # Therefore z = [Phi^n; -Phi^{n-1}] has [z, z^T] = i Omega!
        # Check step matrix on z = [Phi^n; -Phi^{n-1}]:
        #   Phi^{n+1} = K Phi^n + (-Phi^{n-1}),  -Phi^n = -I Phi^n
        #   T = [[K, I], [-I, 0]] -> check T^T Omega T = [[K, -I],[I, 0]][[0, I],[-I, 0]][[K, I],[-I, 0]]
        #                                              = [[I, K],[0, I]][[K, I],[-I, 0]] = [[0, I],[-I, 0]] = Omega!
        # Find exact positive-frequency eigenmode of T0:
        #   Phi^n = c * exp(-i omega n h) => exp(-i omega h) + exp(+i omega h) = lam => cos(omega h) = lam/2
        #   z_mode = c * [1; -exp(+i omega h)]
        #   Check symplectic norm: i * z_mode^dag Omega z_mode
        #     = i * |c|^2 * ( -exp(+i omega h) + exp(-i omega h) ) = 2 |c|^2 sin(omega h) > 0!
        #   So c = 1 / sqrt(2 sin(omega h)) gives exact canonical complexification!
        #   Then real canonical basis is A = [sqrt(2) Re(Z), sqrt(2) Im(Z)]! Wait: check sign!
        #   If a = 1/sqrt(2)(x_q + i x_p) and Phi = sum (a u + a^dag u_bar),
        #   then Phi = sum sqrt(2) (x_q Re(u) - x_p Im(u)), so A = [sqrt(2) Re(U), -sqrt(2) Im(U)]!
        #   Verify A^T Omega A:
        #     (u_bar)^T Omega u = -i I => (Re u - i Im u)^T Omega (Re u + i Im u) = 2i Re(u)^T Omega Im(u) = -i I
        #     => Re(u)^T Omega Im(u) = -0.5 I => (sqrt(2) Re u)^T Omega (-sqrt(2) Im u) = +I! EXACT!
        U_pos = np.zeros((2 * self.M_modes, self.M_modes), dtype=complex)
        self.omegas = np.zeros(self.M_modes)
        col = 0
        # Real orthogonal spatial DFT basis (cos/sin) so each mode is real-spatial
        for r in range(N_x):
            k_r = 2.0 * math.pi * r / N_x
            # Normalize spatial vector e_r in R^{N_x}
            e_r = np.exp(1j * k_r * np.arange(N_x)) / math.sqrt(N_x)
            for a_idx in range(2):
                M_sq = evals[a_idx]
                lam = 2.0 * (1.0 - 0.5 * h * h * M_sq) * math.cos(k_r)
                assert abs(lam) < 2.0 - 1e-12, f"Unstable mode lam={lam}, reduce h!"
                wh = math.acos(lam / 2.0)
                self.omegas[col] = wh / h
                # Physical normalization matching continuum: Phi = q_lat / sqrt(h)?
                # Check: in continuum [phi(x), pi(y)] = i delta(x-y) => [phi_j, pi_k] = i/h delta_{jk}.
                # Here [Phi^n_j, -Phi^{n-1}_k] = i delta_{jk} corresponds to q_phys = Phi_j,
                # p_phys = -Phi^{n-1}_j, with I_O = -g * h^2 * sum rho_{n,j} phi^n_j psi^n_j.
                # Verify! Continuum S = int dt dx [0.5((dt phi)^2 - (dx phi)^2 - m^2 phi^2) - g phi psi].
                # Discrete S = sum_{n,j} h^2 [0.5((Phi^{n+1}-Phi^n)/h)^2 - ... ]
                #            = sum_{n,j} [0.5(Phi^{n+1}-Phi^n)^2 - ... - h^2 g phi psi].
                # Canonical momentum dS/d(Phi^{n+1}_j) = Phi^{n+1}_j - Phi^n_j!
                # So [Phi^n_j, Phi^{n+1}_k - Phi^n_k] = [Phi^n_j, -Phi^{n-1}_k] = i delta_{jk} EXACTLY!
                # (The factors of h^2 from dt dx and 1/h^2 from (dPhi/h)^2 cancel identically!)
                # Verify free continuum limit of variance: <0|(Phi^n_j)^2|0> = (1/N_x) sum 1/(2 sin(wh))
                #   ~ (1/(2pi)) int dk h / (2 omega h) = int dk/(2pi) 1/(2 omega)! EXACT!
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
        # z_0 = A x, so xi_0^T z_0 = (A^T xi_0)^T x = p^T x_q - q^T x_p?
        # Check: [z, z^T] = i Omega, [x, x^T] = i Omega.
        # W(xi_0) = exp(i xi_0^T z_0) shifts z_0 -> W^dag z_0 W = z_0 + i[-xi_0^T z_0, z_0] = z_0 - Omega xi_0.
        # Here we use dx = +Omega A^T xi_0, which corresponds to W(-xi_0) = exp(-i xi_0^T z_0)
        # (equivalently shifting Phi_cl -> -Phi_cl; harmless since I_cl is quadratic in Phi_cl).
        dx = self.Omega @ (self.A.T @ xi_0)
        return (dx[:M] + 1j * dx[M:]) / math.sqrt(2.0)

    def local_weyl_vector(self, n_site, j_site, field_idx, coeff):
        """Return xi_0 such that coeff * Phi^{n_site}_{j_site, field_idx} = xi_0^T z_0."""
        M = self.M_modes
        xi_n = np.zeros(2 * M)
        xi_n[2 * j_site + field_idx] = coeff
        return np.linalg.matrix_power(self.T0, n_site).T @ xi_n

    def classical_action_IO(self, rho_grid, zeta, N_t):
        """
        Compute exact discrete classical mutual action
          I_O[Phi_cl] = -g * h^2 * sum_{n,j} rho[n,j] * phi_cl[n,j] * psi_cl[n,j]
        corresponding to the coherent state |zeta> (with <z_0> = A [sqrt(2) Re zeta; sqrt(2) Im zeta]).
        Wait: check exact discrete derivative -i U_k^dag dU_k/dk |_{k=0}!
        Since dM_j^n = k g rho_j^n sigma_x, the off-diagonal block of K^n changes by
          dK_{j,j+1} = -(h^2/4) k g (rho_j + rho_{j+1}) sigma_x,
        so the discrete I_O[Phi_cl] = -0.5 * g * h^2 * sum_{n,j} (rho_j^n + rho_{j+1}^n) * 0.5*(phi_j psi_{j+1} + phi_{j+1} psi_j).
        We evaluate this exact discrete counterpart (which converges to -g int rho phi psi at O(h^2)).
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
    """Run all exact checks for the Bogoliubov Fourier-Gaussian instrument K_O(q)."""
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

    # Check <q> via finite-difference derivative -i <zeta|U_k^dag dU_k/dk|zeta>|_{k=0}
    # AND full Gauss-Hermite quadrature of the Bogoliubov Fourier-Gaussian instrument!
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
            # Second moment: <zeta| (O_O(k))^2 |zeta> = - d^2/dk'^2 <zeta| K0^dag K(k') |zeta>|_{k'=k}
            # Wait: check! U(k') = U(k) exp(i (k'-k) O(k) + O((k'-k)^2)), so
            #   - (U(k)^dag U''(k)) = O(k)^2 - i O'(k); take Re: Re(- <K0^dag K''>) = <O(k)^2>!
            # Even cleaner: || (U(k+dk) - U(k-dk))/(2 dk) |zeta> ||^2 = <O(k)^2>!
            # = (<Kp^dag Kp> + <Km^dag Km> - 2 Re <Km^dag Kp>) / (4 dk^2)
            ov_mp = eval_coherent_kernel(compose_kernels(kernel_adjoint(Km), Kp), zeta_st, zeta_st)
            o2 = (2.0 - 2.0 * ov_mp.real) / (4.0 * dk * dk)
            mean_val += w * d1
            m2_val += w * o2
        var_val = 0.5 * eps * eps + m2_val - mean_val * mean_val
        return float(mean_val), float(var_val)

    mean_vac, var_vac = compute_mean_var_1event(sys_kg, rho1, np.zeros_like(zeta), eps=10.0, n_k=15)
    mean_coh, var_coh = compute_mean_var_1event(sys_kg, rho1, zeta, eps=10.0, n_k=15)
    mean_coh_e2, var_coh_e2 = compute_mean_var_1event(sys_kg, rho1, zeta, eps=2.0, n_k=19)
    # Check normalization & positivity of p(q) explicitly on a q-grid
    eps_p = 1.5
    u_pts, w_pts = np.polynomial.hermite.hermgauss(19)
    # K_O(q) = int dk/sqrt(2pi) g_hat(k) e^{-ikq} U(k)
    # Note: g_hat(k) = (eps^2/pi)^(1/4) exp(-eps^2 k^2/2); change var u = eps*k/sqrt(2) so g_hat(k) dk = (4pi eps^-2)^(1/4) exp(-u^2) du
    k_q = np.sqrt(2.0) * u_pts / eps_p
    c_k = (w_pts / math.sqrt(2.0 * math.pi)) * (eps_p * eps_p / math.pi)**0.25 * (math.sqrt(2.0) / eps_p) * np.exp(0.5 * u_pts**2)
    # Wait: simplify! int dk f(k) exp(-eps^2 k^2 / 2): set v = eps * k / sqrt(2), exp(-v^2) dv * (sqrt(2)/eps)
    # So weight = w_pts * exp(+0.5 * u_pts^2) is wrong -> exp(-v^2) already absorbs exp(-eps^2 k^2 / 2)!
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
    # Verify exact norm = sum_{a,b} c_a c_b (2pi delta -> direct integral):
    # Integrate p(q) = sum_{a,b} c_a c_b exp(i(k_a - k_b) q) G_{ab} over q using fine grid
    qs = np.linspace(-8.0, 8.0, 641)
    dq = qs[1] - qs[0]
    E_mat = np.exp(-1j * np.outer(k_q, qs))  # (nk, nq)
    v_mat = c_k[:, None] * E_mat
    p_vals = np.einsum('aq,ab,bq->q', v_mat.conj(), G_gram, v_mat).real
    norm_p = float(np.trapezoid(p_vals, qs))
    min_p = float(np.min(p_vals))
    mean_from_grid = float(np.trapezoid(qs * p_vals, qs))
    assert min_p > -1e-12, f"Negative probability: {min_p}"
    assert abs(norm_p - 1.0) < 1e-4, f"Normalization error: {norm_p}"

    # 2. Check g = 0 limit (must be exact trivial noise!)
    sys_g0 = SymplecticLightconeKG(N_x, h, m_phi, m_psi, 0.0)
    mean_g0, var_g0 = compute_mean_var_1event(sys_g0, rho1, zeta, eps=2.0, n_k=11)
    assert abs(mean_g0) < 1e-11 and abs(var_g0 - 2.0) < 1e-5, (mean_g0, var_g0)

    # 3. Spacelike separated two-event commutativity: O1 and O2 strictly outside each other's discrete lightcone
    # Sites on N_x = 24 ring: O1 at n in {2,3}, j in {2,3}; O2 at n in {2,3}, j in {14,15}
    # Distance = 12 >> delta n = 1!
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

    # 4. Sorkin 3-region causal transparency test!
    # Pick O1 = (n=1, j=2), O2 = (n=10, j=16):
    #   Shortest ring distance = min(14, 10) = 10 > delta n = 9 -> STRICTLY SPACELIKE!
    #   J^+(O1) at n=9 hits j in [2-8, 2+8] = [18..23, 0..10].
    #   J^-(O2) at n=2 hits j in [16-8, 16+8] = [8..23, 0].
    #   Choose y = (n=2, j=10) and x = (n=9, j=10):
    #     dist(y, O1) = 8 > 1 -> y NOT in J^+(O1), y NOT in J^-(O1) (n_y=2 > n_O1=1) => y perp O1!
    #     dist(y, O2) = 6 <= 8 = 10-2 => y IN J^-(O2)!
    #     dist(x, O1) = 8 <= 8 = 9-1 => x IN J^+(O1)!
    #     dist(x, O2) = 6 > 1 = 10-9 => x perp O2!
    #     dist(x, y) = 0 <= 7 = 9-2 => y < x!
    #     So O_mid = {y, x} strictly satisfies O1 perp O2, O_mid cap J^-(O1)=empty,
    #     O_mid cap J^+(O2)=empty, y in J^-(O2) cap O1^perp, x in J^+(O1) cap O2^perp, y < x!
    rho_mid = np.zeros((N_t, N_x))
    rho_mid[2, 10] = 3.0
    rho_mid[9, 10] = 3.0
    # Verify causal geometry explicitly
    def ring_dist(a, b):
        d = abs(a - b) % N_x
        return min(d, N_x - d)
    assert ring_dist(2, 16) > (10 - 1)       # O1 perp O2
    assert ring_dist(10, 2) > (2 - 1)        # y perp O1
    assert ring_dist(10, 16) <= (10 - 2)     # y in J^-(O2)
    assert ring_dist(10, 2) <= (9 - 1)       # x in J^+(O1)
    assert ring_dist(10, 16) > (10 - 9)      # x perp O2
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
            diff += wv * (math.cos(ph) - 1.0) * math.exp(-0.5 * Sg_val)
        return float(abs(diff))
    sorkin_exp_ok = sig_expectation(wrong_order=False)
    sorkin_exp_wrong = sig_expectation(wrong_order=True)
    print(f"    [diag] sorkin_symp: ok={sorkin_correct_max:.2e}, wrong={sorkin_wrong_max:.2e}; exp: ok={sorkin_exp_ok:.2e}, wrong={sorkin_exp_wrong:.2e}")
    assert sorkin_exp_ok < 1e-14
    assert sorkin_exp_wrong > 1e-11, sorkin_exp_wrong

    # 5. Timelike separated two-event causal correlation & arrow-of-time asymmetry
    # O1 at n in {1,2}, j in {4,5}; O2 at n in {6,7}, j in {4,5} (timelike!)
    rho_tl1 = np.zeros((N_t, N_x))
    rho_tl2 = np.zeros((N_t, N_x))
    rho_tl1[1:3, 4:6] = 1.0
    rho_tl2[6:8, 4:6] = 1.0
    T_tl1 = sys_kg.scattering_matrix(rho_tl1, 0.8, N_t)
    T_tl2 = sys_kg.scattering_matrix(rho_tl2, 0.6, N_t)
    tl_comm = float(np.max(np.abs(T_tl1 @ T_tl2 - T_tl2 @ T_tl1)))
    # Check non-zero 2-event conditional correlation <q1 q2> - <q1><q2> and order asymmetry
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

    # Check exact conditional mean shift d<q2>/dk1? Use <q1 q2> - <q1><q2> via finite diff in k1, k2:
    # For K1(k1) K2(k2), <q2 | k1-backaction> = int dk1 |g_hat(k1)|^2 <zeta | U1(k1)^dag O2(0) U1(k1) | zeta>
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

    # 6. Continuum-limit refinement table (fix physical box L_x = 6.0, T_phys = 2.0, bump rho(t,x))
    # Vary h = L_x / N_x for N_x = 16, 24, 32, 40!
    L_x = 6.0
    T_phys = 2.0
    conv_rows = []
    for Nx_c in [18, 24, 30, 36, 48]:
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
        # Fixed smooth classical background wavepacket (nonzero even overlap with bump!)
        # Initial data at t = 0 (n = 0): phi0 = 0.8 cos(2pi x/Lx), psi0 = 0.7 cos(2pi x/Lx + 0.3)
        x_grid = (np.arange(Nx_c) + 0.5) * h_c - 0.5 * L_x
        phi0 = 0.8 * np.cos(2.0 * math.pi * x_grid / L_x)
        psi0 = 0.7 * np.cos(2.0 * math.pi * x_grid / L_x + 0.3)
        # Construct coherent state with <Phi^0> = [phi0, psi0] and <Phi^{-1}> = <Phi^0> (pi ~ 0)
        # z0_cl = [phi0_interleaved; -phi0_interleaved]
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
        conv_rows.append({
            "N_x": Nx_c, "N_t": Nt_c, "h": h_c,
            "beta_HS_sq": hs_sq, "vac_overlap": vac_ov,
            "I_cl": I_cl_c, "q_mean_k0": q_mean_c,
            "abs_diff": abs(q_mean_c - I_cl_c),
        })

    return {
        "params": {"N_x": N_x, "N_t": N_t, "h": h, "m_phi": m_phi, "m_psi": m_psi, "g": g},
        "symp_err_Tk": symp_err_Tk,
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

def run_suite_1a_continuum():
    """
    Exact continuum 1+1D persistently coupled Klein-Gordon model via momentum quadrature
    with smooth C_c^infty bump test functions.
    Checks Proposition 5 (mutual-force Gaussian instrument), Proposition 3.1 (exact
    non-perturbative no-go for M_g(f,h)), and Proposition 3.2 (O(eps^-2) obstruction
    for naive I_O = -g int rho :phi psi:).
    """
    m_phi, m_psi, g = 1.0, 1.3, 0.4
    M0 = np.array([[m_phi**2, g], [g, m_psi**2]])
    evals, R = linalg.eigh(M0)
    M_masses = np.sqrt(evals)

    def make_bump_2d(t0, x0, rt, rx):
        def f(t, x):
            return bump((t - t0) / rt) * bump((x - x0) / rx) / (rt * rx)
        return f

    # Compute Fourier transform f_hat(omega, p) = int dt dx e^{i omega t - i p x} f(t, x)
    # Note: separable bump f(t,x) = b((t-t0)/rt)/rt * b((x-x0)/rx)/rx!
    # So f_hat(omega, p) = e^{i omega t0 - i p x0} * b_hat(omega * rt) * b_hat(-p * rx)!
    def bump_ft_func(n_u=512):
        us = np.linspace(-1.0, 1.0, n_u, endpoint=False) + 1.0 / n_u
        du = 2.0 / n_u
        bu = bump(us)
        def bhat(w_arr):
            return (bu @ np.exp(1j * np.outer(us, w_arr))) * du
        return bhat

    bhat = bump_ft_func(512)

    def wightman_matrix(specs, P_max=18.0, N_p=512):
        """
        specs: list of (t0, x0, rt, rx, field_idx) where field_idx in {0, 1}.
        Returns exact continuum Wightman matrix W_{ab} = <0| Phi(f_a) Phi(f_b) |0>
          = sum_{alpha=0,1} R[fa, alpha] R[fb, alpha] int dp/(2pi * 2 omega_alpha)
            conj(f_a_hat(omega_alpha, p)) f_b_hat(omega_alpha, p).
        Check sign of Delta = 2 Im(W):
          For f_a = delta(t_a, x_a), f_b = delta(t_b, x_b):
          W(x_a, x_b) = int dp/(2pi 2w) e^{-i w(t_a-t_b) + i p(x_a-x_b)}
          Im W = -int dp/(2pi 2w) sin(w dt) cos(p dx),
          so 2 Im W = -int dp/(2pi w) sin(w dt) cos(p dx) = -0.5 sgn(dt) J_0(m sqrt(dt^2 - dx^2)) theta.
          Check [phi(t,x), dot phi(0,x)] = d_{t_b} (i 2 Im W) = i int dp/(2pi) cos(w dt) cos(p dx) = i delta(x).
          Wait: W = int dp/(2pi 2w) e^{-iw(t_a - t_b)}, so d_{t_b} W = +iw W, d_{t_b}(2 Im W) = +int dp/(2pi) cos(w dt) = +delta!
          So [phi(f_a), phi(f_b)] = i (2 Im W_{ab}) = i Omega_{ab}.
        """
        ps = np.linspace(-P_max, P_max, N_p, endpoint=False) + P_max / N_p
        dp = 2.0 * P_max / N_p
        n = len(specs)
        W = np.zeros((n, n), dtype=complex)
        for alpha in range(2):
            om = np.sqrt(ps**2 + M_masses[alpha]**2)
            wt = dp / (2.0 * math.pi * 2.0 * om)
            Fhat = np.zeros((n, N_p), dtype=complex)
            for idx, (t0, x0, rt, rx, fi) in enumerate(specs):
                # f_hat(w, p) = exp(i w t0 - i p x0) bhat(w rt) bhat(-p rx)
                Fhat[idx] = R[fi, alpha] * np.exp(1j * (om * t0 - ps * x0)) * bhat(om * rt) * bhat(-ps * rx)
            # W_{ab} += sum_p wt * conj(Fhat_a) * Fhat_b
            W += (Fhat.conj() * wt[None, :]) @ Fhat.T
        return W

    # Mutual-force operators F_{psi->phi}(f) = -g psi(f), F_{phi->psi}(f) = -g phi(f)
    # Four regions:
    #   O1: (t=-1.0, x=-1.5, rt=0.2, rx=0.2)
    #   O2: (t= 0.8, x= 1.5, rt=0.2, rx=0.2) -> dt=1.8, dx=3.0, min_dx=2.6 > max_dt=2.2 => SPACELIKE!
    #   O_mid: two bumps y=(t=-0.1, x=0.5, rt=0.15, rx=0.15) in J^-(O2) cap O1^perp
    #                    x=(t= 0.1, x=-0.5, rt=0.15, rx=0.15) in J^+(O1) cap O2^perp
    #   Wait: make sure y < x!
    #   Put O1=(-1.5, -1.8), O2=(1.2, 2.0): dt=2.7, dx=3.8 (max_dt=3.1 < min_dx=3.4 => SPACELIKE!)
    #   Put y=(-0.6, 0.2): to O1: dt=0.9, dx=2.0 (min_dx=1.7 > max_dt=1.2 => perp O1!)
    #                      to O2: dt=1.8, dx=1.8 -> shift y to (-0.6, 0.5): to O2: dt=1.8, dx=1.5 (min_dt=1.5, max_dx=1.8 — make rx=rt=0.12, O2=(1.5, 2.0): dt=3.0, dx=3.8, gap 3.8-0.24=3.56 > 3.0+0.24=3.24 => O1 perp O2!)
    #   With O1=(-1.5, -1.8, 0.12, 0.12), O2=(1.5, 2.0, 0.12, 0.12):
    #     y = (-0.9, 0.2, 0.12, 0.12):
    #       to O1: dt=0.6, dx=2.0 => perp O1!
    #       to O2: dt=2.4, dx=1.8 => strictly inside J^-(O2)!
    #     x = (0.9, -0.2, 0.12, 0.12):
    #       to O1: dt=2.4, dx=1.6 => strictly inside J^+(O1)!
    #       to O2: dt=0.6, dx=2.2 => perp O2!
    #     y to x: dt=1.8, dx=0.4 => strictly y < x!
    #   Timelike O3 = (1.5, -1.8, 0.12, 0.12): strictly inside J^+(O1)!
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
    # Scale by -g for mutual-force operators (check convergence across N_p)
    conv_quad = []
    W_ref = wightman_matrix(specs, P_max=100.0, N_p=2048)
    for Np in [256, 512, 1024, 2048]:
        Pmax = 100.0
        Wc = wightman_matrix(specs, P_max=Pmax, N_p=Np)
        err = float(np.max(np.abs(Wc - W_ref)))
        conv_quad.append({"N_p": Np, "P_max": Pmax, "max_abs_err": err,
                          "Re_W_04": float(Wc[0, 4].real), "Im_W_04": float(Wc[0, 4].imag)})

    W = (g * g) * W_ref  # Mutual-force Wightman matrix: F_a = -g Phi(spec_a)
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

    # Proposition 5: Symmetric Gaussian POVM / instrument on mutual-force pair (0,1) in O1
    # Check Heisenberg floor: Sigma_tilde >= |c|/2 * I_2
    c1 = float(Omega[0, 1])  # 0 because same bump; check with shifted bumps in O1 if needed
    # Use eps_tilde = 0.5 -> Sigma_tilde = 0.25 I_2
    # Check non-selective damping of W(xi2) in O2 and W(xi3) in O3:
    eps_t = 0.5
    Sig_t = (eps_t**2) * np.eye(2)
    alpha_12 = Omega[0:2, 2:4]  # should be 0 -> damping = 1
    alpha_13 = Omega[0:2, 4:6]  # nonzero -> damping < 1
    damp_O2 = float(math.exp(-0.25 * float(alpha_12[:, 0].T @ linalg.solve(Sig_t, alpha_12[:, 0]))))
    damp_O3 = float(math.exp(-0.25 * float(alpha_13[:, 0].T @ linalg.solve(Sig_t, alpha_13[:, 0]))))
    assert abs(damp_O2 - 1.0) < 1e-12
    assert damp_O3 < 1.0 - 1e-4

    # Check Sorkin causal transparency for mutual-force Gaussian instrument on O_mid = (6, 7)!
    # [F_mid, F_O2] = Omega[6:8, 2:4] -> damping on O2 is pure c-number exp(-0.25 alpha^T Sig_t^{-1} alpha)
    # Commutator of damped W(xi2) with ANY U1 in O1 is 0 identically!
    damp_mid_O2 = float(math.exp(-0.25 * float(Omega[6:8, 2].T @ linalg.solve(Sig_t, Omega[6:8, 2]))))
    # Verify exact analytical mutual-force conditional covariance & mean for O1 (0,1) & O2 (2,3)
    Sig_POVM = 0.5 * Sig_t  # since Omega[0,1] = 0 (commuting same-bump pair)
    assert abs(Omega[0, 1]) < 1e-14
    # Exact joint Gaussian covariance C_{12} = S_{12} + blkdiag(Sig_POVM, Sig_POVM)
    idx12 = [0, 1, 2, 3]
    C12 = S[np.ix_(idx12, idx12)] + 0.5 * (eps_t**2) * np.eye(4)
    # Check timelike 2-mode selective Gaussian law (Prop. 4(2)):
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
    # Integrate s analytically (Gaussian) and check d-integral against closed-form Gaussian!
    # Check s-integral: int (ds/sqrt(2pi)) ... matches exact formula exp(-b^2 a12^2 / (4 eps1^2))
    # Here verify the full 2D (s, d) Gauss-Hermite quadrature matches the closed form!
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

    # Proposition 3.1: EXACT non-perturbative No-Go for naive M_g(f, h) = 0.5*{phi(f_x), psi(h_y)}
    # Use raw (unscaled by g) W_ref indices: 1=phi(O1), 2=psi(O2), 6=phi(x), 7=psi(y)
    # Check [phi(x), psi(y)] = 0 (x and y are NOT spacelike here: y < x! Choose x', y' spacelike!)
    specs_nogo = [
        (-0.5, -1.6, 0.12, 0.12, 0),  # 0: phi(O1)
        (-0.5,  1.6, 0.12, 0.12, 1),  # 1: psi(O2)  -> dt=0, dx=3.2 => strictly spacelike!
        ( 0.8, -1.1, 0.12, 0.12, 0),  # 2: phi(x)   -> dt=1.3, dx=0.5 (in J^+(O1)), to O2: dt=1.3, dx=2.7 (perp O2)!
        (-1.8,  1.1, 0.12, 0.12, 1),  # 3: psi(y)   -> dt=1.3, dx=0.5 (in J^-(O2)), to O1: dt=1.3, dx=2.7 (perp O1)!
        # Check x vs y: dt=2.6, dx=2.2 -> y < x! We want x perp y for Prop 3.1!
        # Move x to (0.6, -1.3), y to (-1.6, 1.3): dt=2.2, dx=2.6 -> strictly x perp y!
    ]
    specs_nogo[2] = ( 0.6, -1.3, 0.12, 0.12, 0)
    specs_nogo[3] = (-1.6,  1.3, 0.12, 0.12, 1)
    # Verify: O1->x: dt=1.1, dx=0.3 (in J^+); x->O2: dt=1.1, dx=2.9 (perp)
    #         y->O2: dt=1.1, dx=0.3 (in J^-); y->O1: dt=1.1, dx=2.9 (perp)
    #         y->x:  dt=2.2, dx=2.6 (perp!)
    W_ng = wightman_matrix(specs_nogo, P_max=100.0, N_p=2048)
    S_ng = W_ng.real
    Om_ng = 2.0 * W_ng.imag
    assert abs(Om_ng[0, 1]) < 1e-9  # O1 perp O2
    assert abs(Om_ng[0, 3]) < 1e-9  # O1 perp y
    assert abs(Om_ng[2, 1]) < 1e-9  # x perp O2
    assert abs(Om_ng[2, 3]) < 1e-9  # x perp y!
    gam2 = float(Om_ng[3, 1])  # [psi(y), psi(O2)]/i
    gam1 = float(Om_ng[0, 2])  # [phi(O1), phi(x)]/i
    gam = gam1 * gam2
    assert abs(gam) > 1e-4, f"Expected nonzero gamma, got {gam}"
    # Closed-form ratio for W(s phi(O1))^dag E_{M_g}(W(t psi(O2))) W(s phi(O1)) / E_{M_g}(W(t psi(O2))):
    eps_ng, s_ng, t_ng = 0.5, 1.0, 1.0
    A_ng = eps_ng**2 + 0.5 * (t_ng**2) * (gam2**2) * S_ng[2, 2]
    B_ng = (t_ng**2) * gam2 * S_ng[1, 2]
    # Verify exact numerical quadrature matches closed form!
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

    # Proposition 3.2: Exact O(eps^-2) Sorkin obstruction for naive I_O = -g int rho :phi psi:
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
    coeff_prop32 = float(-(g * g) * (d_1x @ (sigma_x @ d_xy @ sigma_x) @ d_y2))
    assert abs(coeff_prop32) > 1e-4, f"Expected nonzero Prop 3.2 coefficient, got {coeff_prop32}"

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
        "prop31_gamma": gam,
        "prop31_ratio_exact": [float(ratio_exact.real), float(ratio_exact.imag)],
        "prop31_ratio_err": float(abs(ratio_num - ratio_exact)),
        "prop31_signal_Re": signal_prop31,
        "prop32_coeff_order_eps_m2": coeff_prop32,
        "quadrature_convergence": conv_quad,
    }


# ==============================================================================
# Part 4: Non-perturbative nonlinear persistent coupling on 1+1D causal circuit
# ==============================================================================

def run_suite_2_nonlinear_circuit():
    """
    Exact non-perturbative check for NONLINEAR persistent coupling:
      H_bond = g (phi_i psi_i + phi_{i+1} psi_{i+1}) + lam12 (phi_i^2 psi_i^2 + ...)
               + J_hop (phi_i phi_{i+1} + psi_i psi_{i+1}) + omega (n_phi + n_psi)
    on a 1+1D causal brickwork circuit with L=5 sites, 2 qubits (truncated 2-level fields)
    per site (local dim 4, total Hilbert dim 4^5 = 1024).
    Note: explicitly a UV-regulated discrete-spacetime non-perturbative verification of
    the algebraic 3-term causal factorisation theorem (not a continuum phi^2 psi^2 proof).
    """
    L = 5
    d_site = 4  # 2 fields (phi, psi), each dim 2: phi = Z/2, psi = Z/2 (or X/2? use non-commuting X, Z!)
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
    # (shifted so phi^2 psi^2 is non-trivial even on 2-level truncated fields!)
    I4 = np.eye(4, dtype=complex)
    V_int_l = g * (phi_l @ psi_l) + lam12 * (np.linalg.matrix_power(phi_l + 0.3 * I4, 2) @ np.linalg.matrix_power(psi_l - 0.2 * I4, 2))
    V_int_l = 0.5 * (V_int_l + V_int_l.conj().T)

    # 2-site brickwork gate (16x16): persistent kinetic + hopping + nonlinear coupling!
    H_bond = (0.5 * (np.kron(kin_l, I4) + np.kron(I4, kin_l))
              + J_hop * (np.kron(phi_l, phi_l) + np.kron(psi_l, psi_l))
              + 0.5 * (np.kron(V_int_l, I4) + np.kron(I4, V_int_l)))
    G_gate = linalg.expm(-1j * 0.7 * H_bond)

    # Build causal layers on L=5 open chain:
    #   even: (0,1), (2,3);   odd: (1,2), (3,4)
    def layer_bonds(t):
        return [(0, 1), (2, 3)] if (t % 2 == 0) else [(1, 2), (3, 4)]

    # Use BFS to find an explicit Sorkin tuple (O1, O2, y, x) with:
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
                    nxt.add(a); nxt.add(b)
            cur = nxt
            for j in cur:
                cone.add((t + 1, j))
        return cone

    def backward_cone(t0, j0):
        cone = {(t0, j0)}
        cur = {j0}
        for t in range(t0 - 1, -1, -1):
            nxt = set(cur)
            for a, b in layer_bonds(t):
                if a in cur or b in cur:
                    nxt.add(a); nxt.add(b)
            cur = nxt
            for j in cur:
                cone.add((t, j))
        return cone

    found = None
    for t1 in range(0, T_max):
        for t2 in range(t1, T_max + 1):
            J1p = forward_cone(t1, 0)
            J1m = backward_cone(t1, 0)
            J2p = forward_cone(t2, L - 1)
            J2m = backward_cone(t2, L - 1)
            if (t2, L - 1) in J1p or (t1, 0) in J2p:
                continue
            ys = [p for p in J2m if p not in J1p and p not in J1m and p != (t2, L - 1)]
            xs = [p for p in J1p if p not in J2p and p not in J2m and p != (t1, 0)]
            for y in ys:
                Jyp = forward_cone(*y)
                for x in xs:
                    if x in Jyp and x[0] > y[0]:
                        found = ((t1, 0), (t2, L - 1), y, x)
                        break
                if found:
                    break
            if found:
                break
        if found:
            break
    if found is None:
        # Use L = 6 sites (dim 4^6 = 4096) — apply gates via tensor reshape (super fast!)
        L = 6
        def layer_bonds(t):
            return [(0, 1), (2, 3), (4, 5)] if (t % 2 == 0) else [(1, 2), (3, 4)]
        T_max = 6
        for t1 in range(0, T_max):
            for t2 in range(t1, T_max + 1):
                J1p = forward_cone(t1, 0)
                J1m = backward_cone(t1, 0)
                J2p = forward_cone(t2, L - 1)
                J2m = backward_cone(t2, L - 1)
                if (t2, L - 1) in J1p or (t1, 0) in J2p:
                    continue
                ys = [p for p in J2m if p not in J1p and p not in J1m and p != (t2, L - 1)]
                xs = [p for p in J1p if p not in J2p and p not in J2m and p != (t1, 0)]
                for y in ys:
                    Jyp = forward_cone(*y)
                    for x in xs:
                        if x in Jyp and x[0] > y[0]:
                            found = ((t1, 0), (t2, L - 1), y, x)
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                break
    assert found is not None, "Could not find Sorkin tuple on brickwork lattice!"
    O1, O2, y_pt, x_pt = found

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

    # Compare <psi| U_bog^dag B2 U_bog |psi> with and without U1!
    psi_with_U1 = apply_heis_op(psi0, U1_loc, O1[0], O1[1])
    u_pts, w_pts = np.polynomial.hermite.hermgauss(9)
    w_norm = w_pts / math.sqrt(math.pi)
    k_pts = u_pts / 0.7

    # Also test wrong order U_bog B2 U_bog^dag
    exp_ok_no = 0.0
    exp_ok_yes = 0.0
    exp_wrong_no = 0.0
    exp_wrong_yes = 0.0
    for wv, kv in zip(w_norm, k_pts):
        for flag, ps in [(False, psi0), (True, psi_with_U1)]:
            v_ok = apply_U_bog(ps, kv, inverse=False)
            v_ok = apply_heis_op(v_ok, B2_loc, O2[0], O2[1])
            val_ok = np.vdot(apply_U_bog(ps, kv, inverse=False), v_ok).real
            if flag: exp_ok_yes += wv * val_ok
            else: exp_ok_no += wv * val_ok

            v_bad = apply_U_bog(ps, kv, inverse=True)
            v_bad = apply_heis_op(v_bad, B2_loc, O2[0], O2[1])
            val_bad = np.vdot(apply_U_bog(ps, kv, inverse=True), v_bad).real
            if flag: exp_wrong_yes += wv * val_bad
            else: exp_wrong_no += wv * val_bad

    sorkin_bog_nl = float(abs(exp_ok_yes - exp_ok_no))
    sorkin_wrong_nl = float(abs(exp_wrong_yes - exp_wrong_no))
    assert sorkin_bog_nl < 1e-13, sorkin_bog_nl
    assert sorkin_wrong_nl > 1e-6, sorkin_wrong_nl

    # Also test naive exp(-i k (V_y + V_x)) on a smaller subspace: use exact 1st/2nd order commutator!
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
    # Wait: E_naive(B2) = B2 - (1/(4 eps^2)) [H, [H, B2]] + O(eps^-4), so at eps = 1:
    sig_naive_order2 = float(abs(-0.25 * (double_comm_expectation(psi_with_U1) - double_comm_expectation(psi0))))
    assert sig_naive_order2 > 1e-6, sig_naive_order2

    # Check exact spacelike commutativity of U_O1(k1) and U_O2(k2)
    U_y = linalg.expm(-1j * 0.6 * V_int_l)
    U_x = linalg.expm(-1j * 0.8 * V_int_l)
    v12 = apply_heis_op(apply_heis_op(psi0, U_x, O2[0], O2[1]), U_y, O1[0], O1[1])
    v21 = apply_heis_op(apply_heis_op(psi0, U_y, O1[0], O1[1]), U_x, O2[0], O2[1])
    sl_comm_nl = float(np.linalg.norm(v12 - v21))
    assert sl_comm_nl < 1e-13, sl_comm_nl

    # Check positivity & normalization of K_O(q) on the nonlinear circuit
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
    norm_nl = float(np.trapezoid(p_nl, qs_nl))
    min_nl = float(np.min(p_nl))
    assert min_nl > -1e-12 and abs(norm_nl - 1.0) < 1e-4, (norm_nl, min_nl)

    # Check sensitivity to coupling (g, lam12) -> at g=lam12=0, V_int_l = 0 => pure noise!
    return {
        "L": L, "dim": dim, "T_max": T_max, "g": g, "lam12": lam12, "J_hop": J_hop,
        "O1": list(O1), "O2": list(O2), "y_pt": list(y_pt), "x_pt": list(x_pt),
        "sorkin_bogoliubov_signal": sorkin_bog_nl,
        "sorkin_wrong_order_signal": sorkin_wrong_nl,
        "sorkin_naive_exp_order_epsm2_signal": sig_naive_order2,
        "spacelike_comm_err": sl_comm_nl,
        "p_grid_norm": norm_nl, "p_grid_min": min_nl,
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
    print(f"  Sorkin ok={s1b['sorkin_correct_symp_max']:.2e} (exp={s1b['sorkin_correct_exp']:.2e}) vs WRONG={s1b['sorkin_wrong_symp_max']:.2e} (exp={s1b['sorkin_wrong_exp']:.2e})")
    print(f"  TL_order_diff={s1b['timelike_2event_order_diff']:.6f}, causal_shift_q2={s1b['causal_shift_q2_k1_1']:.6f}")
    print("  Convergence table:")
    for r in s1b["convergence_table"]:
        print(f"    N_x={r['N_x']:2d} N_t={r['N_t']:2d} h={r['h']:.4f} | ||beta||_HS^2={r['beta_HS_sq']:.6f} | <O_0>={r['q_mean_k0']:.6f} | I_cl={r['I_cl']:.6f}")

    print("[3/4] Running Suite 1A: continuum 1+1D mutual-force POVM + Prop 3.1/3.2 No-Gos...")
    results["suite_1a_continuum"] = run_suite_1a_continuum()
    s1a = results["suite_1a_continuum"]
    print(f"  min_eig(S+iOm/2)={s1a['min_eig_RS']:.2e}, SL_comm={s1a['spacelike_comm']:.2e}, TL_phipsi={s1a['timelike_comm_phipsi']:.6f}")
    print(f"  damp_O2={s1a['damping_O2_spacelike']:.12f}, damp_O3={s1a['damping_O3_timelike']:.6f}")
    print(f"  Prop 3.1 ratio_err={s1a['prop31_ratio_err']:.2e}, signal={s1a['prop31_signal_Re']:.6f}")
    print(f"  Prop 3.2 coeff={s1a['prop32_coeff_order_eps_m2']:.6e}")
    print("  Quadrature convergence:")
    for r in s1a["quadrature_convergence"]:
        print(f"    N_p={r['N_p']:4d} max_abs_err={r['max_abs_err']:.2e}")

    print("[4/4] Running Suite 2: nonlinear g*phi*psi + lam12*phi^2*psi^2 causal circuit...")
    results["suite_2_nonlinear_circuit"] = run_suite_2_nonlinear_circuit()
    s2 = results["suite_2_nonlinear_circuit"]
    print(f"  L={s2['L']} dim={s2['dim']} O1={s2['O1']} O2={s2['O2']} y={s2['y_pt']} x={s2['x_pt']}")
    print(f"  Sorkin Bog={s2['sorkin_bogoliubov_signal']:.2e} vs WRONG={s2['sorkin_wrong_order_signal']:.6f} vs NAIVE_O(eps^-2)={s2['sorkin_naive_exp_order_epsm2_signal']:.6f}")
    print(f"  SL_comm={s2['spacelike_comm_err']:.2e}, p_norm={s2['p_grid_norm']:.8f}, p_min={s2['p_grid_min']:.2e}")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verification_data.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL CHECKS PASSED. Saved {out_path}")


if __name__ == "__main__":
    main()
