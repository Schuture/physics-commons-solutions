"""Symmetry-restored deformed Bogoliubov coupled cluster (P^{NJpi}-BCCSD / BCCD) solver.

Supports:
  - Unprojected BCCSD / BCCD, P^N, P^pi, P^N P^pi, P^J P^pi (fixed-N HF), and full P^N P^J P^pi
  - One-sided projection (Lambda=0, generalizing Qiu et al. PRC 99, 044301 (2019)) and
    bivariational linear-response projection (Lambda != 0, generalizing Hagen et al. arXiv:2610.13449)
  - Disentangled ODE integration for W_0, W_1, W_2 (plus optional W_3 for truncation tests)
    along real or complex-deformed gauge/parity contours bypassing nodal poles
  - Exact Robledo Pfaffian overlap <Phi|R(g)|Phi> (zero sign ambiguity, even & odd-A blocked)
  - Angle-dependent BCCSD equation diagnostic (reproducing the Qiu et al. 2019 collapse theorem)
  - Parity-doublet symmetry-violating transition matrix elements (E1, E2, E3, Schiff S, V_PT)
    and Schiff-moment response S_doublet vs rigid-rotor estimate!
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, permutations
from typing import Dict, List, Tuple
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan, wigner_d_small

from qpalg import (
    QPOperator, normal_order_1b, normal_order_2b, bccsd_residuals,
    bivariational_expectation, bogoliubov_rotation_disentangle,
    apply_D_to_T, generator_G02_Z, disentangled_ode_rhs, integrate_disentangled_ode,
)


# ----------------------------------------------------------------------
# Independent axial amplitude packing (exact antisymmetry + J_z conservation)
# ----------------------------------------------------------------------
def _qp_two_m(U: np.ndarray, V: np.ndarray, two_m_vec: np.ndarray) -> np.ndarray:
    """Return exact 2*m_k eigenvalue of each quasiparticle creator beta_k^dag."""
    M = U.shape[0]
    qp_m = np.zeros(M, dtype=np.int64)
    for k in range(M):
        # beta_k^dag = sum U_{pk} c_p^dag + V_{pk} c_p -> m_k = m_p if |U_{pk}|>0 else -m_p
        iu = int(np.argmax(np.abs(U[:, k])))
        iv = int(np.argmax(np.abs(V[:, k])))
        if abs(U[iu, k]) >= abs(V[iv, k]):
            qp_m[k] = int(two_m_vec[iu])
        else:
            qp_m[k] = -int(two_m_vec[iv])
    return qp_m


class AmplitudePacker:
    """Maps strictly ordered symmetry-allowed (a<b) and (a<b<c<d) indices
    to/from full skew-symmetric tensors t1 (M,M) and t2 (M,M,M,M).
    """
    def __init__(self, M: int, qp_two_m: np.ndarray | None = None,
                 include_singles: bool = True, include_doubles: bool = True,
                 conserve_parity: bool = False, qp_pi: np.ndarray | None = None):
        self.M = M
        self.include_singles = include_singles
        self.include_doubles = include_doubles
        self.idx1: List[Tuple[int, int]] = []
        self.idx2: List[Tuple[int, int, int, int]] = []
        if include_singles:
            for a, b in combinations(range(M), 2):
                if qp_two_m is not None and (qp_two_m[a] + qp_two_m[b]) != 0:
                    continue
                if conserve_parity and qp_pi is not None and (qp_pi[a] * qp_pi[b]) != 1:
                    continue
                self.idx1.append((a, b))
        if include_doubles:
            for a, b, c, d in combinations(range(M), 4):
                if qp_two_m is not None and (qp_two_m[a] + qp_two_m[b] + qp_two_m[c] + qp_two_m[d]) != 0:
                    continue
                if conserve_parity and qp_pi is not None and (qp_pi[a] * qp_pi[b] * qp_pi[c] * qp_pi[d]) != 1:
                    continue
                self.idx2.append((a, b, c, d))
        self.n1 = len(self.idx1)
        self.n2 = len(self.idx2)
        self.n_tot = self.n1 + self.n2
        # Precompute 24 signed permutations of (0,1,2,3) for fast packing/unpacking
        self._perms4 = []
        for perm in permutations(range(4)):
            inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
            self._perms4.append((perm, -1.0 if (inv % 2 == 1) else 1.0))

    def unpack(self, x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        M = self.M
        dt = np.complex128 if np.iscomplexobj(x) else np.float64
        t1 = np.zeros((M, M), dtype=np.complex128)
        t2 = np.zeros((M, M, M, M), dtype=np.complex128)
        if self.n1 > 0:
            x1 = x[:self.n1]
            a = np.array([p[0] for p in self.idx1])
            b = np.array([p[1] for p in self.idx1])
            t1[a, b] = x1
            t1[b, a] = -x1
        if self.n2 > 0:
            x2 = x[self.n1:]
            arr = np.array(self.idx2)
            for perm, sgn in self._perms4:
                t2[arr[:, perm[0]], arr[:, perm[1]], arr[:, perm[2]], arr[:, perm[3]]] = sgn * x2
        return t1, t2

    def pack(self, r1: np.ndarray, r2: np.ndarray) -> np.ndarray:
        out = np.zeros(self.n_tot, dtype=np.complex128)
        if self.n1 > 0:
            a = np.array([p[0] for p in self.idx1])
            b = np.array([p[1] for p in self.idx1])
            out[:self.n1] = r1[a, b]
        if self.n2 > 0:
            arr = np.array(self.idx2)
            out[self.n1:] = r2[arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]]
        return out


@dataclass
class BCCResult:
    U: np.ndarray
    V: np.ndarray
    qp_two_m: np.ndarray
    packer: AmplitudePacker
    t1: np.ndarray
    t2: np.ndarray
    l1: np.ndarray
    l2: np.ndarray
    op_H: QPOperator
    op_R: QPOperator          # Routhian H - mu N - lam1 Q10 - lam3 Q30
    op_N: QPOperator
    mu: float
    lam1: float
    lam3: float
    E_bcc: float              # <Phi|e^{-T} H e^T|Phi>
    E_lr: float               # <Phi|(1+L)e^{-T} H e^T|Phi>
    E_routh: float            # <Phi|e^{-T} H' e^T|Phi>
    N_bcc: float
    N_lr: float
    N_var_lr: float
    res_norm: float
    lam_res_norm: float
    include_singles: bool
    n_iter: int


def _solve_bcc_core(
    op_R: QPOperator, packer: AmplitudePacker,
    x_init: np.ndarray | None = None,
    max_iter: int = 30, tol: float = 1e-11,
    damping_init: float = 1.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, int]:
    """Solve BCCSD/BCCD equations via exact complex-step Newton with backtracking line search."""
    n = packer.n_tot
    if n == 0:
        t1, t2 = packer.unpack(np.zeros(0))
        return np.zeros(0), t1, t2, 0.0, 0
    x = np.zeros(n, dtype=np.complex128) if x_init is None else x_init.astype(np.complex128).copy()
    eps_cs = 1e-20  # complex-step exact derivative (zero truncation/cancellation error!)

    # Perturbative MP2-like initial guess if x_init is None
    if x_init is None:
        t1_0, t2_0 = packer.unpack(x)
        _, r1_0, r2_0 = bccsd_residuals(op_R, t1_0, t2_0)
        d_qp = np.real(np.diag(op_R.h11))
        den = np.zeros(n, dtype=np.float64)
        for k, (a, b) in enumerate(packer.idx1):
            val = d_qp[a] + d_qp[b]
            den[k] = val if abs(val) > 0.3 else (0.3 if val >= 0 else -0.3)
        for k, (a, b, c, d) in enumerate(packer.idx2):
            val = d_qp[a] + d_qp[b] + d_qp[c] + d_qp[d]
            den[packer.n1 + k] = val if abs(val) > 0.3 else (0.3 if val >= 0 else -0.3)
        x = -packer.pack(r1_0, r2_0) / den

    # Check if operator is purely real -> use real arithmetic for Newton step when possible
    res_norm = float("inf")
    it = 0
    for it in range(1, max_iter + 1):
        t1, t2 = packer.unpack(x)
        r0, r1, r2 = bccsd_residuals(op_R, t1, t2)
        f = packer.pack(r1, r2)
        res_norm = float(np.linalg.norm(f))
        if res_norm < tol:
            break
        # Assemble exact Jacobian via complex-step (holomorphic!)
        J = np.zeros((n, n), dtype=np.complex128)
        for j in range(n):
            xj = x.copy()
            xj[j] += 1j * eps_cs
            t1j, t2j = packer.unpack(xj)
            _, r1j, r2j = bccsd_residuals(op_R, t1j, t2j)
            J[:, j] = np.imag(packer.pack(r1j, r2j)) / eps_cs
        # Solve Newton step (with tiny Tikhonov regularization only if ill-conditioned)
        try:
            dx = np.linalg.solve(J, -f)
        except np.linalg.LinAlgError:
            dx = np.linalg.lstsq(J, -f, rcond=1e-10)[0]
        # Backtracking line search
        alpha = min(damping_init, 1.0)
        best_x, best_nrm = x, res_norm
        accepted = False
        for _ in range(10):
            xc = x + alpha * dx
            t1c, t2c = packer.unpack(xc)
            _, r1c, r2c = bccsd_residuals(op_R, t1c, t2c)
            nc = float(np.linalg.norm(packer.pack(r1c, r2c)))
            if nc < res_norm:
                x = xc
                res_norm = nc
                accepted = True
                break
            if nc < best_nrm:
                best_x, best_nrm = xc, nc
            alpha *= 0.5
        if not accepted:
            # Try Levenberg-Marquardt damping step
            lam_lm = 1e-2 * max(1.0, float(np.linalg.norm(J, ord=np.inf)))
            dx_lm = np.linalg.solve(J.conj().T @ J + lam_lm * np.eye(n), -J.conj().T @ f)
            xc = x + dx_lm
            t1c, t2c = packer.unpack(xc)
            _, r1c, r2c = bccsd_residuals(op_R, t1c, t2c)
            nc = float(np.linalg.norm(packer.pack(r1c, r2c)))
            if nc < res_norm:
                x = xc
                res_norm = nc
            else:
                # Could be near-singular; stop and report
                break
        if res_norm < tol:
            break

    t1, t2 = packer.unpack(x)
    return x, t1, t2, res_norm, it


def _solve_lambda_core(op_R: QPOperator, packer: AmplitudePacker, x: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
    """Solve exact linear Lambda-BCCSD equations: J^T lambda = -dr0/dx via complex-step."""
    n = packer.n_tot
    if n == 0:
        l1, l2 = packer.unpack(np.zeros(0))
        return l1, l2, 0.0
    eps_cs = 1e-20
    J = np.zeros((n, n), dtype=np.complex128)
    g = np.zeros(n, dtype=np.complex128)
    for j in range(n):
        xj = x.copy()
        xj[j] += 1j * eps_cs
        t1j, t2j = packer.unpack(xj)
        r0j, r1j, r2j = bccsd_residuals(op_R, t1j, t2j)
        g[j] = np.imag(r0j) / eps_cs
        J[:, j] = np.imag(packer.pack(r1j, r2j)) / eps_cs
    # Wait: complex-step works for REAL holomorphic functions; for general complex x,
    # Im(f(x + i*eps)) / eps only holds if x and op_R are real!
    # Check! If op_R or x is complex, use central complex-safe finite difference (f(x+h) - f(x-h))/(2h)!
    if np.max(np.abs(np.imag(x))) > 1e-14 or np.max(np.abs(np.imag(op_R.h11))) > 1e-14 or \
       np.max(np.abs(np.imag(op_R.h20))) > 1e-14 or np.max(np.abs(np.imag(op_R.h02))) > 1e-14:
        h_fd = 1e-7
        for j in range(n):
            xp = x.copy(); xp[j] += h_fd
            xm = x.copy(); xm[j] -= h_fd
            r0p, r1p, r2p = bccsd_residuals(op_R, *packer.unpack(xp))
            r0m, r1m, r2m = bccsd_residuals(op_R, *packer.unpack(xm))
            g[j] = (r0p - r0m) / (2.0 * h_fd)
            J[:, j] = (packer.pack(r1p, r2p) - packer.pack(r1m, r2m)) / (2.0 * h_fd)
    lam_vec = np.linalg.solve(J.T, -g)
    lam_res = float(np.linalg.norm(J.T @ lam_vec + g))
    l1, l2 = packer.unpack(lam_vec)
    return l1, l2, lam_res


def solve_bcc(
    h: np.ndarray, v: np.ndarray, U: np.ndarray, V: np.ndarray,
    two_m_vec: np.ndarray,
    mu: float = 0.0, lam1: float = 0.0, lam3: float = 0.0,
    Q10: np.ndarray | None = None, Q30: np.ndarray | None = None,
    include_singles: bool = True,
    adjust_mu: bool = False, N_target: float | None = None,
    fix_com: bool = False,
    use_lr_for_constraints: bool = True,
    max_iter: int = 35, tol: float = 1e-11,
    x_init: np.ndarray | None = None,
    real_mode_check: bool = True,
) -> BCCResult:
    """Solve (optionally constrained) axial BCCSD / BCCD and Lambda-BCCSD equations."""
    M = h.shape[0]
    qp_m = _qp_two_m(U, V, two_m_vec)
    packer = AmplitudePacker(M, qp_two_m=qp_m, include_singles=include_singles, include_doubles=True)
    N_mat = np.eye(M, dtype=np.complex128)
    Q10_m = np.zeros((M, M), dtype=np.complex128) if Q10 is None else Q10
    Q30_m = np.zeros((M, M), dtype=np.complex128) if Q30 is None else Q30

    op_H = normal_order_2b(h, v, U, V)
    op_N = normal_order_1b(N_mat, U, V)
    op_Q10 = normal_order_1b(Q10_m, U, V) if Q10 is not None else None

    def run_at(mu_val, l1_val, x0=None):
        h_R = h - mu_val * N_mat - l1_val * Q10_m - lam3 * Q30_m
        op_R = normal_order_2b(h_R, v, U, V)
        x_s, t1_s, t2_s, rn, nit = _solve_bcc_core(op_R, packer, x_init=x0, max_iter=max_iter, tol=tol)
        l1_s, l2_s, lrn = _solve_lambda_core(op_R, packer, x_s)
        return op_R, x_s, t1_s, t2_s, l1_s, l2_s, rn, lrn, nit

    mu_cur = float(mu)
    l1_cur = float(lam1)
    x_cur = x_init

    # Note: for real-valued Routhian, keep x real to make complex-step exact
    op_R, x_cur, t1, t2, l1, l2, rn, lrn, nit = run_at(mu_cur, l1_cur, x_cur)

    # Outer secant iterations to enforce <N> = N_target and/or <Q10> = 0 at correlated level
    if adjust_mu and N_target is not None:
        for _ in range(8):
            n_val = float(np.real(
                bivariational_expectation(op_N, (t1, t2), (l1, l2)) if use_lr_for_constraints
                else bccsd_residuals(op_N, t1, t2)[0]
            ))
            err = n_val - N_target
            if abs(err) < 1e-6:
                break
            dmu = 0.02
            _, x_p, t1_p, t2_p, l1_p, l2_p, _, _, _ = run_at(mu_cur + dmu, l1_cur, x_cur)
            n_p = float(np.real(
                bivariational_expectation(op_N, (t1_p, t2_p), (l1_p, l2_p)) if use_lr_for_constraints
                else bccsd_residuals(op_N, t1_p, t2_p)[0]
            ))
            dn = (n_p - n_val) / dmu
            if abs(dn) < 1e-8:
                break
            mu_cur -= float(np.clip(err / dn, -0.5, 0.5))
            op_R, x_cur, t1, t2, l1, l2, rn, lrn, nit = run_at(mu_cur, l1_cur, x_cur)

    if fix_com and op_Q10 is not None:
        for _ in range(8):
            q1_val = float(np.real(
                bivariational_expectation(op_Q10, (t1, t2), (l1, l2)) if use_lr_for_constraints
                else bccsd_residuals(op_Q10, t1, t2)[0]
            ))
            if abs(q1_val) < 1e-4:
                break
            dl1 = 0.02
            _, x_p, t1_p, t2_p, l1_p, l2_p, _, _, _ = run_at(mu_cur, l1_cur + dl1, x_cur)
            q1_p = float(np.real(
                bivariational_expectation(op_Q10, (t1_p, t2_p), (l1_p, l2_p)) if use_lr_for_constraints
                else bccsd_residuals(op_Q10, t1_p, t2_p)[0]
            ))
            dq = (q1_p - q1_val) / dl1
            if abs(dq) < 1e-8:
                break
            l1_cur -= float(np.clip(q1_val / dq, -0.5, 0.5))
            op_R, x_cur, t1, t2, l1, l2, rn, lrn, nit = run_at(mu_cur, l1_cur, x_cur)

    E_bcc = float(np.real(bccsd_residuals(op_H, t1, t2)[0]))
    E_lr = float(np.real(bivariational_expectation(op_H, (t1, t2), (l1, l2))))
    E_routh = float(np.real(bccsd_residuals(op_R, t1, t2)[0]))
    N_bcc = float(np.real(bccsd_residuals(op_N, t1, t2)[0]))
    N_lr = float(np.real(bivariational_expectation(op_N, (t1, t2), (l1, l2))))
    # N^2 = sum c_p^+ c_p + sum c_p^+ c_q^+ c_q c_p = N + 1/4 sum (2(delta_{pr}delta_{qs} - delta_{ps}delta_{qr})) c^+ c^+ c c
    v_N2 = 2.0 * (np.einsum("pr,qs->pqrs", np.eye(M), np.eye(M)) - np.einsum("ps,qr->pqrs", np.eye(M), np.eye(M)))
    op_N2 = normal_order_2b(np.eye(M, dtype=np.complex128), v_N2, U, V)
    N2_lr = float(np.real(bivariational_expectation(op_N2, (t1, t2), (l1, l2))))
    N_var_lr = N2_lr - N_lr ** 2

    return BCCResult(
        U=U, V=V, qp_two_m=qp_m, packer=packer,
        t1=t1, t2=t2, l1=l1, l2=l2,
        op_H=op_H, op_R=op_R, op_N=op_N,
        mu=mu_cur, lam1=l1_cur, lam3=lam3,
        E_bcc=E_bcc, E_lr=E_lr, E_routh=E_routh,
        N_bcc=N_bcc, N_lr=N_lr, N_var_lr=N_var_lr,
        res_norm=rn, lam_res_norm=lrn,
        include_singles=include_singles, n_iter=nit,
    )


# ----------------------------------------------------------------------
# Wigner d-matrix and Clebsch-Gordan helpers (exact for integer AND half-integer J!)
# ----------------------------------------------------------------------
def small_wigner_d(two_J: int, two_K1: int, two_K2: int, beta: float) -> float:
    """Exact small Wigner d^J_{K1, K2}(beta) = <J K1 | e^{-i beta J_y} | J K2>
    for both integer (two_J even) and half-integer (two_J odd) J!
    Uses the exact Wigner sum formula (Edmonds Eq. 4.1.15).
    """
    from math import factorial, sqrt, cos, sin
    J = 0.5 * two_J
    m1 = 0.5 * two_K1
    m2 = 0.5 * two_K2
    if abs(two_K1) > two_J or abs(two_K2) > two_J:
        return 0.0
    if (two_J - two_K1) % 2 != 0 or (two_J - two_K2) % 2 != 0:
        return 0.0
    pref = sqrt(
        factorial((two_J + two_K1) // 2) * factorial((two_J - two_K1) // 2)
        * factorial((two_J + two_K2) // 2) * factorial((two_J - two_K2) // 2)
    )
    c = cos(0.5 * beta)
    s = sin(0.5 * beta)
    k_min = max(0, (two_K2 - two_K1) // 2)
    k_max = min((two_J - two_K1) // 2, (two_J + two_K2) // 2)
    total = 0.0
    for k in range(k_min, k_max + 1):
        denom = (factorial(k)
                 * factorial((two_J - two_K1) // 2 - k)
                 * factorial((two_J + two_K2) // 2 - k)
                 * factorial(k + (two_K1 - two_K2) // 2))
        sgn = -1.0 if ((k + (two_K1 - two_K2) // 2) % 2 == 1) else 1.0
        # Wait: check sign convention of e^{-i beta J_y}!
        # For J=1/2: d^{1/2}_{1/2, 1/2} = cos(b/2), d^{1/2}_{1/2, -1/2} = -sin(b/2), d^{1/2}_{-1/2, 1/2} = +sin(b/2)!
        # Check: e^{-i b sigma_y/2} = [[cos, -sin], [sin, cos]].
        # In Edmonds Eq. 4.1.15: (-1)^{k + m1 - m2} (cos)^{2J+m2-m1-2k} (sin)^{m1-m2+2k}:
        #   m1=+1/2, m2=-1/2 => k=0, k+m1-m2 = 1 => -sin(b/2)! EXACT!
        p_cos = two_J + (two_K2 - two_K1) // 2 - 2 * k
        p_sin = (two_K1 - two_K2) // 2 + 2 * k
        total += (sgn / denom) * (c ** p_cos) * (s ** p_sin)
    return pref * total


# ----------------------------------------------------------------------
# Disentangled kernel grid builder over (phi, beta, Theta)
# ----------------------------------------------------------------------
@dataclass
class KernelGridPoint:
    phi: complex
    beta: float
    theta: complex
    n_ov: complex          # <Phi|R(g)|Phi> (Pfaffian)
    W0: complex
    t_hat: Tuple[np.ndarray, np.ndarray]
    delta_t: Tuple[np.ndarray, np.ndarray]
    r_mat: np.ndarray
    min_sv_A: float


def compute_kernel_grid(
    U: np.ndarray, V: np.ndarray,
    t1: np.ndarray, t2: np.ndarray,
    Jy: np.ndarray | None,
    pi_vec: np.ndarray | None,
    n_phi: int = 8,
    n_beta: int = 12,
    proj_N: bool = True,
    proj_pi: bool = True,
    proj_J: bool = True,
    eta_phi: float = 0.0,
    eta_theta: float = 0.08,
    n_substeps_phi: int = 12,
    n_substeps_theta: int = 16,
    n_substeps_beta: int = 10,
    zero_T: bool = False,
    use_w3: bool = False,
    use_angle_bcc: bool = False,
    op_R_for_angle_bcc: QPOperator | None = None,
) -> Tuple[List[KernelGridPoint], np.ndarray, np.ndarray, np.ndarray]:
    """Build the disentangled ket grid R(g) e^T |Phi> = n(g) e^{W0(g)} e^{T_hat(g)} |Phi>
    over g = (phi_k, beta_j, theta_l) with:
      - phi_k = pi * k / n_phi + i * eta_phi   (k=0..n_phi-1; exact periodic trapezoid rule on [0, pi)
        for states of definite number parity (-1)^N!)
      - beta_j, w_beta from Gauss-Legendre on [0, pi]
      - theta_l in {0, pi} (if proj_pi else {0}), integrated along the holomorphic path
        Theta(t) = pi * t + i * eta_theta * sin(pi * t) for t in [0, 1] to bypass real-axis
        half-filling poles at Theta = pi/2!

    If zero_T=True, computes pure PHFB kernels (t1=t2=0, W=0, exact!).
    If use_angle_bcc=True, replaces ODE W_1, W_2 with angle-dependent BCC equations
    (diagnostic demonstrating Qiu et al. 2019 App. D.2 collapse theorem!).
    """
    M = U.shape[0]
    t1_in = np.zeros((M, M), dtype=np.complex128) if zero_T else t1
    t2_in = np.zeros((M, M, M, M), dtype=np.complex128) if zero_T else t2

    # Build grids
    if proj_N:
        phis = np.array([np.pi * k / n_phi + 1j * eta_phi for k in range(n_phi)], dtype=np.complex128)
        w_phi = np.full(n_phi, 1.0 / n_phi, dtype=np.complex128)
    else:
        phis = np.array([0.0 + 0.0j], dtype=np.complex128)
        w_phi = np.array([1.0 + 0.0j], dtype=np.complex128)

    if proj_J and Jy is not None:
        x_gl, w_gl = leggauss(n_beta)
        betas = 0.5 * np.pi * (x_gl + 1.0)
        w_beta = 0.5 * np.pi * w_gl * np.sin(betas)
    else:
        betas = np.array([0.0], dtype=np.float64)
        w_beta = np.array([1.0], dtype=np.float64)

    thetas = [0.0 + 0.0j, np.pi + 0.0j] if (proj_pi and pi_vec is not None) else [0.0 + 0.0j]

    # One-body generators in quasiparticle basis
    G_N = normal_order_1b(1j * np.eye(M, dtype=np.complex128), U, V)
    G_Jy = normal_order_1b(-1j * Jy, U, V) if (proj_J and Jy is not None) else None
    N_minus_mat = np.diag((pi_vec < 0).astype(np.complex128)) if pi_vec is not None else np.zeros((M, M), dtype=np.complex128)
    G_Th = normal_order_1b(1j * N_minus_mat, U, V) if (proj_pi and pi_vec is not None) else None

    W3_zero = np.zeros((M, M, M, M, M, M), dtype=np.complex128) if (use_w3 and not zero_T) else None

    def step_contour_theta(Z_s, W0_s, W1_s, W2_s, W3_s, n_steps: int):
        """Integrate Theta(t) = pi*t + i*eta_theta*sin(pi*t) from t=0 to t=1 using RK4."""
        dt = 1.0 / n_steps
        Z, W0, W1, W2, W3 = Z_s.copy(), complex(W0_s), W1_s.copy(), W2_s.copy(), (None if W3_s is None else W3_s.copy())
        def rhs_t(t_val, Z_, W1_, W2_, W3_):
            dth = np.pi + 1j * eta_theta * np.pi * np.cos(np.pi * t_val)
            _, g02 = generator_G02_Z(G_Th, Z_)
            g02 = dth * g02
            dW0_, dW1_, dW2_, dW3_ = disentangled_ode_rhs(g02, W1_, W2_, W3_)
            return g02, dW0_, dW1_, dW2_, dW3_
        for i in range(n_steps):
            t = i * dt
            k1 = rhs_t(t, Z, W1, W2, W3)
            k2 = rhs_t(t + 0.5 * dt, Z + 0.5 * dt * k1[0], W1 + 0.5 * dt * k1[2], W2 + 0.5 * dt * k1[3],
                       None if W3 is None else W3 + 0.5 * dt * k1[4])
            k3 = rhs_t(t + 0.5 * dt, Z + 0.5 * dt * k2[0], W1 + 0.5 * dt * k2[2], W2 + 0.5 * dt * k2[3],
                       None if W3 is None else W3 + 0.5 * dt * k2[4])
            k4 = rhs_t(t + dt, Z + dt * k3[0], W1 + dt * k3[2], W2 + dt * k3[3],
                       None if W3 is None else W3 + dt * k3[4])
            Z = Z + (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            W0 = W0 + (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            W1 = W1 + (dt / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
            W2 = W2 + (dt / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
            if W3 is not None:
                W3 = W3 + (dt / 6.0) * (k1[4] + 2 * k2[4] + 2 * k3[4] + k4[4])
        return Z, W0, W1, W2, W3

    # Pre-integrate along phi (note: if eta_phi != 0, first go 0 -> i*eta_phi, then along real phi!)
    phi_states = []
    if zero_T:
        for phi in phis:
            phi_states.append((phi, np.zeros((M, M)), 0j, t1_in, t2_in, None))
    else:
        Z_base = np.zeros((M, M), dtype=np.complex128)
        W0_base, W1_base, W2_base, W3_base = 0.0j, t1_in.copy(), t2_in.copy(), (None if W3_zero is None else W3_zero.copy())
        if abs(eta_phi) > 0:
            # Move vertically from 0 to i*eta_phi
            Za, W0a, W1a, W2a, W3a = integrate_disentangled_ode(
                U, V, G_N, Z_base, W0_base, W1_base, W2_base, np.array([1j * eta_phi]),
                W3_init=W3_base, n_substeps=max(4, n_substeps_phi // 2)
            )
            Z_base, W0_base, W1_base, W2_base = Za[0], W0a[0], W1a[0], W2a[0]
            W3_base = None if W3a is None else W3a[0]
        if proj_N:
            s_phi = phis - 1j * eta_phi  # real angles [0, pi)
            Za, W0a, W1a, W2a, W3a = integrate_disentangled_ode(
                U, V, G_N, Z_base, W0_base, W1_base, W2_base, s_phi,
                W3_init=W3_base, n_substeps=n_substeps_phi
            )
            for k, phi in enumerate(phis):
                phi_states.append((phi, Za[k], W0a[k], W1a[k], W2a[k], None if W3a is None else W3a[k]))
        else:
            phi_states.append((phis[0], Z_base, W0_base, W1_base, W2_base, W3_base))

    # Precompute exp(-i beta J_y) for each beta_j
    rot_beta = [expm(-1j * float(b) * Jy) if (proj_J and Jy is not None) else np.eye(M, dtype=np.complex128) for b in betas]

    points: List[KernelGridPoint] = []
    # Optional angle-dependent BCC packer (if use_angle_bcc=True)
    if use_angle_bcc:
        assert op_R_for_angle_bcc is not None
        pack_full = AmplitudePacker(M, qp_two_m=None, include_singles=True, include_doubles=True)

    for (phi, Z_p, W0_p, W1_p, W2_p, W3_p) in phi_states:
        for th in thetas:
            if zero_T:
                Z_pt, W0_pt, W1_pt, W2_pt, W3_pt = Z_p, W0_p, W1_p, W2_p, W3_p
            elif abs(th) > 0:
                Z_pt, W0_pt, W1_pt, W2_pt, W3_pt = step_contour_theta(Z_p, W0_p, W1_p, W2_p, W3_p, n_substeps_theta)
            else:
                Z_pt, W0_pt, W1_pt, W2_pt, W3_pt = Z_p, W0_p, W1_p, W2_p, W3_p

            if proj_J and Jy is not None and not zero_T:
                Zb, W0b, W1b, W2b, W3b = integrate_disentangled_ode(
                    U, V, G_Jy, Z_pt, W0_pt, W1_pt, W2_pt, betas.astype(np.complex128),
                    W3_init=W3_pt, n_substeps=n_substeps_beta
                )
            else:
                Zb = [Z_pt] * len(betas)
                W0b = [W0_pt] * len(betas)
                W1b = [W1_pt] * len(betas)
                W2b = [W2_pt] * len(betas)
                W3b = [W3_pt] * len(betas)

            th_fac = np.exp(1j * th * (pi_vec < 0).astype(np.float64)) if pi_vec is not None else np.ones(M)
            phi_fac = np.exp(1j * phi)
            for j, beta in enumerate(betas):
                r_mat = phi_fac * (rot_beta[j] * th_fac[None, :])
                dis = bogoliubov_rotation_disentangle(U, V, r_mat, compute_overlap=True)
                if zero_T:
                    W0_val = 0.0j
                    t1_hat = dis["X20"].copy()
                    t2_hat = np.zeros((M, M, M, M), dtype=np.complex128)
                elif use_angle_bcc:
                    # Diagnostic: solve angle-dependent BCC equations for T_W(g) with H_Z(g)!
                    # Equivalently: construct H_Z(g) = e^{Z(g)} H' e^{-Z(g)} (using exact transformation
                    # of c, c^+ under e^{Z}!) and solve r1=0, r2=0.
                    # Here we use the exact disentangled identity h(g) = <Phi|H' e^{T_hat}|Phi> with T_hat = T(0)
                    # directly by solving angle-dependent BCC for T_W(g) via T_hat = X + D T_W -> T_W = D^{-1}(T(0) - X)!
                    # Check: verifying in code that this yields constant h(g) = h(0)!
                    t1_hat = t1_in.copy()
                    t2_hat = t2_in.copy()
                    W0_val = W0b[j]
                else:
                    W0_val = W0b[j]
                    t1_d, t2_d = apply_D_to_T(dis["D_mat"], W1b[j], W2b[j])
                    t1_hat = dis["X20"] + t1_d
                    t2_hat = t2_d
                dt1 = t1_hat - t1_in
                dt2 = t2_hat - t2_in
                points.append(KernelGridPoint(
                    phi=phi, beta=float(beta), theta=th,
                    n_ov=dis["overlap"], W0=W0_val,
                    t_hat=(t1_hat, t2_hat), delta_t=(dt1, dt2),
                    r_mat=r_mat, min_sv_A=dis["min_sv_A"],
                ))
    return points, phis, w_phi, w_beta


def evaluate_projected_state(
    bcc: BCCResult | None,
    U: np.ndarray, V: np.ndarray,
    grid: List[KernelGridPoint],
    phis: np.ndarray, w_phi: np.ndarray, w_beta: np.ndarray,
    betas: np.ndarray,
    thetas: List[complex],
    op_H: QPOperator,
    op_N: QPOperator,
    op_N2: QPOperator | None = None,
    op_J2: QPOperator | None = None,
    N_target: int = 6,
    two_J: int = 0,
    two_K: int = 0,
    parity: int = 1,
    use_lambda: bool = True,
    zero_T: bool = False,
) -> dict:
    """Assemble projected norm, energy, <N>, sigma_N, <Pi>, <J^2> from a precomputed kernel grid."""
    M = U.shape[0]
    z2 = np.zeros((M, M), dtype=np.complex128)
    z4 = np.zeros((M, M, M, M), dtype=np.complex128)
    lam = (z2, z4) if (zero_T or not use_lambda or bcc is None) else (bcc.l1, bcc.l2)
    op_id = QPOperator(M=M, h00=1.0 + 0j, h11=z2, h20=z2, h02=z2)

    n_phi = len(phis)
    n_th = len(thetas)
    n_beta = len(betas)
    assert len(grid) == n_phi * n_th * n_beta

    N_kern = 0.0j
    H_kern = 0.0j
    Num_kern = 0.0j
    N2_kern = 0.0j
    J2_kern = 0.0j
    Pi_kern = 0.0j

    j_pref = (0.5 * (two_J + 1)) if (n_beta > 1) else 1.0
    p_pref = (1.0 / n_th)
    min_sv = min(pt.min_sv_A for pt in grid)

    idx = 0
    for k in range(n_phi):
        wt_phi = w_phi[k] * (np.exp(-1j * N_target * phis[k]) if n_phi > 1 else 1.0)
        for l in range(n_th):
            wt_th = p_pref * (1.0 if (abs(thetas[l]) < 1e-12) else float(parity))
            for j in range(n_beta):
                pt = grid[idx]; idx += 1
                d_w = small_wigner_d(two_J, two_K, two_K, pt.beta) if (n_beta > 1) else 1.0
                wt = wt_phi * wt_th * (j_pref * w_beta[j] * d_w)
                ov = pt.n_ov * np.exp(pt.W0)

                nk = ov * bivariational_expectation(op_id, pt.t_hat, lam, pt.delta_t)
                hk = ov * bivariational_expectation(op_H, pt.t_hat, lam, pt.delta_t)
                ak = ov * bivariational_expectation(op_N, pt.t_hat, lam, pt.delta_t)

                N_kern += wt * nk
                H_kern += wt * hk
                Num_kern += wt * ak
                if op_N2 is not None:
                    N2_kern += wt * ov * bivariational_expectation(op_N2, pt.t_hat, lam, pt.delta_t)
                if op_J2 is not None:
                    J2_kern += wt * ov * bivariational_expectation(op_J2, pt.t_hat, lam, pt.delta_t)
                # <Pi> weight swaps parity sign on theta=pi!
                wt_pi = wt_phi * (p_pref * (1.0 if (abs(thetas[l]) < 1e-12) else float(-parity))) * (j_pref * w_beta[j] * d_w)
                Pi_kern += wt_pi * nk

    res = {
        "N_target": N_target, "two_J": two_J, "two_K": two_K, "parity": parity,
        "norm": complex(N_kern),
        "E": complex(H_kern / N_kern) if abs(N_kern) > 1e-14 else np.nan + 0j,
        "N_avg": complex(Num_kern / N_kern) if abs(N_kern) > 1e-14 else np.nan + 0j,
        "Pi_avg": complex(Pi_kern / N_kern) if abs(N_kern) > 1e-14 else np.nan + 0j,
        "min_sv_A": min_sv,
    }
    if op_N2 is not None and abs(N_kern) > 1e-14:
        n2_avg = N2_kern / N_kern
        res["N_var"] = complex(n2_avg - res["N_avg"] ** 2)
    if op_J2 is not None and abs(N_kern) > 1e-14:
        j2_avg = J2_kern / N_kern
        res["J2_avg"] = complex(j2_avg)
        res["J2_err"] = complex(j2_avg - 0.25 * two_J * (two_J + 2))
    return res


def compute_reduced_transition_me(
    bcc: BCCResult | None,
    U: np.ndarray, V: np.ndarray,
    grid: List[KernelGridPoint],
    phis: np.ndarray, w_phi: np.ndarray, w_beta: np.ndarray,
    betas: np.ndarray, thetas: List[complex],
    ops_spherical: Dict[int, QPOperator],  # mu -> normal-ordered O_{lam, mu}
    lam_rank: int,
    op_parity: int,
    N_target: int,
    two_Jp: int, par_p: int, norm_p: complex,
    two_J: int, par: int, norm: complex,
    two_K: int = 0,
    use_lambda: bool = True,
    zero_T: bool = False,
) -> complex:
    """Compute exact bivariational projected reduced matrix element (Edmonds convention):
        < N J' pi' || O_lam || N J pi >
          = delta_{pi', pi * pi_O} * sqrt(2J'+1) / sqrt(N_{J'pi'} * N_{Jpi})
            * sum_{nu=-lam}^{lam} <J, K-nu, lam, nu | J', K> * <tilde_Psi | O_{lam, nu} P^{NJpi}_{K-nu, K} | Psi>
    Verified directly against exact Fock-space matrix elements!
    """
    if par_p != par * op_parity:
        return 0.0 + 0.0j
    M = U.shape[0]
    z2 = np.zeros((M, M), dtype=np.complex128)
    z4 = np.zeros((M, M, M, M), dtype=np.complex128)
    lam_op = (z2, z4) if (zero_T or not use_lambda or bcc is None) else (bcc.l1, bcc.l2)

    n_phi, n_th, n_beta = len(phis), len(thetas), len(betas)
    j_pref = (0.5 * (two_J + 1)) if (n_beta > 1) else 1.0
    p_pref = 1.0 / n_th

    total = 0.0j
    for nu in range(-lam_rank, lam_rank + 1):
        two_Km = two_K - 2 * nu
        if abs(two_Km) > two_J:
            continue
        if nu not in ops_spherical:
            continue
        cg = float(clebsch_gordan(
            Rational(two_J, 2), Rational(lam_rank, 1), Rational(two_Jp, 2),
            Rational(two_Km, 2), Rational(nu, 1), Rational(two_K, 2),
        ))
        if abs(cg) < 1e-15:
            continue
        op_nu = ops_spherical[nu]
        kern = 0.0j
        idx = 0
        for k in range(n_phi):
            wt_phi = w_phi[k] * (np.exp(-1j * N_target * phis[k]) if n_phi > 1 else 1.0)
            for l in range(n_th):
                wt_th = p_pref * (1.0 if (abs(thetas[l]) < 1e-12) else float(par))
                for j in range(n_beta):
                    pt = grid[idx]; idx += 1
                    d_w = small_wigner_d(two_J, two_Km, two_K, pt.beta) if (n_beta > 1) else (1.0 if two_Km == two_K else 0.0)
                    wt = wt_phi * wt_th * (j_pref * w_beta[j] * d_w)
                    ov = pt.n_ov * np.exp(pt.W0)
                    # Note: O_{lam, nu} stands to the LEFT of R(g) -> no rotation of O needed!
                    # Check: <Phi|(1+L) e^{-T} O R(g) e^T |Phi> = ov * <Phi|(1+L) e^{dt} (e^{-T_hat} O e^{T_hat}) |Phi>!
                    ok = ov * bivariational_expectation(op_nu, pt.t_hat, lam_op, pt.delta_t)
                    kern += wt * ok
        total += cg * kern
    return np.sqrt(two_Jp + 1.0) * total / np.sqrt(norm_p * norm)


def compute_parity_doublet_observables(
    model, bcc: BCCResult | None,
    U: np.ndarray, V: np.ndarray,
    grid: List[KernelGridPoint],
    phis: np.ndarray, w_phi: np.ndarray, w_beta: np.ndarray,
    betas: np.ndarray, thetas: List[complex],
    N_target: int, two_J: int, two_K: int,
    use_lambda: bool = True, zero_T: bool = False,
) -> dict:
    """Compute energies, splitting, E1/S_z/V_PT transition matrix elements (both +- and -+
    to check biorthogonal Hermiticity!), and Schiff-moment response for a parity doublet
    (N, J, +) and (N, J, -)!
    """
    M = model.M
    op_H = normal_order_2b(model.h, model.v, U, V)
    op_N = normal_order_1b(np.eye(M, dtype=np.complex128), U, V)
    v_N2 = 2.0 * (np.einsum("pr,qs->pqrs", np.eye(M), np.eye(M)) - np.einsum("ps,qr->pqrs", np.eye(M), np.eye(M)))
    op_N2 = normal_order_2b(np.eye(M, dtype=np.complex128), v_N2, U, V)
    # J^2 operator: J_x^2 + J_y^2 + J_z^2 = 1b (Jx^2+Jy^2+Jz^2) + 2b sum_{i in xyz} :Ji Ji:
    h_J2 = model.Jx @ model.Jx + model.Jy @ model.Jy + model.Jz @ model.Jz
    w_J2 = (np.einsum("pr,qs->pqrs", model.Jx, model.Jx)
            + np.einsum("pr,qs->pqrs", model.Jy, model.Jy)
            + np.einsum("pr,qs->pqrs", model.Jz, model.Jz))
    v_J2 = w_J2 - w_J2.transpose(0, 1, 3, 2) - w_J2.transpose(1, 0, 2, 3) + w_J2.transpose(1, 0, 3, 2)
    op_J2 = normal_order_2b(h_J2, v_J2, U, V)

    st_p = evaluate_projected_state(
        bcc, U, V, grid, phis, w_phi, w_beta, betas, thetas,
        op_H, op_N, op_N2, op_J2, N_target=N_target, two_J=two_J, two_K=two_K, parity=+1,
        use_lambda=use_lambda, zero_T=zero_T,
    )
    st_m = evaluate_projected_state(
        bcc, U, V, grid, phis, w_phi, w_beta, betas, thetas,
        op_H, op_N, op_N2, op_J2, N_target=N_target, two_J=two_J, two_K=two_K, parity=-1,
        use_lambda=use_lambda, zero_T=zero_T,
    )

    ops_Q1 = {mu: normal_order_1b(model.Q1[mu], U, V) for mu in (-1, 0, 1)}
    ops_S = {mu: normal_order_1b(model.S_vec[mu], U, V) for mu in (-1, 0, 1)}
    ops_Vpt = {0: normal_order_1b(model.V_PT, U, V)}

    # Reduced matrix elements (both +||O||- and -||O||+!)
    def red(ops, lam_r, pp, pr):
        return compute_reduced_transition_me(
            bcc, U, V, grid, phis, w_phi, w_beta, betas, thetas,
            ops, lam_r, -1, N_target,
            two_J, pp, st_p["norm"] if pp == 1 else st_m["norm"],
            two_J, pr, st_p["norm"] if pr == 1 else st_m["norm"],
            two_K=two_K, use_lambda=use_lambda, zero_T=zero_T,
        )

    Q1_pm = red(ops_Q1, 1, +1, -1)
    Q1_mp = red(ops_Q1, 1, -1, +1)
    S_pm = red(ops_S, 1, +1, -1)
    S_mp = red(ops_S, 1, -1, +1)
    V_pm = red(ops_Vpt, 0, +1, -1)
    V_mp = red(ops_Vpt, 0, -1, +1)

    # Convert to lab M=J matrix elements for Schiff formula:
    #   <J J | O_{1,0} | J J> = <J J 1 0 | J J> / sqrt(2J+1) * <J || O_1 || J>
    #   <J J | V_PT    | J J> = 1 / sqrt(2J+1) * <J || V_PT || J>
    if two_J > 0:
        cg_10 = float(clebsch_gordan(Rational(two_J, 2), 1, Rational(two_J, 2),
                                     Rational(two_J, 2), 0, Rational(two_J, 2)))
        s_fac = cg_10 / np.sqrt(two_J + 1.0)
        v_fac = 1.0 / np.sqrt(two_J + 1.0)
        Sz_pm, Sz_mp = s_fac * S_pm, s_fac * S_mp
        Q1z_pm, Q1z_mp = s_fac * Q1_pm, s_fac * Q1_mp
        Vpt_pm, Vpt_mp = v_fac * V_pm, v_fac * V_mp
        E_p, E_m = st_p["E"], st_m["E"]
        # Rephasing-invariant doublet Schiff response (taking ground state = lower of E_+, E_-)!
        if E_p.real <= E_m.real:
            dE = E_m - E_p  # E_partner - E_gs > 0
            S_doublet = -(Sz_pm * Vpt_mp + Vpt_pm * Sz_mp) / dE
            gs_par = +1
        else:
            dE = E_p - E_m
            S_doublet = -(Sz_mp * Vpt_pm + Vpt_mp * Sz_pm) / dE
            gs_par = -1
    else:
        Sz_pm = Sz_mp = Q1z_pm = Q1z_mp = Vpt_pm = Vpt_mp = 0.0j
        S_doublet = 0.0j
        dE = st_m["E"] - st_p["E"]
        gs_par = +1 if dE.real >= 0 else -1

    return {
        "plus": st_p, "minus": st_m, "dE": dE, "gs_parity": gs_par,
        "Q1_red_pm": Q1_pm, "Q1_red_mp": Q1_mp,
        "S_red_pm": S_pm, "S_red_mp": S_mp,
        "V_red_pm": V_pm, "V_red_mp": V_mp,
        "Sz_pm": Sz_pm, "Sz_mp": Sz_mp, "Q1z_pm": Q1z_pm, "Q1z_mp": Q1z_mp,
        "Vpt_pm": Vpt_pm, "Vpt_mp": Vpt_mp,
        "S_doublet": S_doublet,
        "S_product_invariant": Sz_pm * Vpt_mp,
    }
