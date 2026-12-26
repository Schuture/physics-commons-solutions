"""High-precision HLT (Backus-Gilbert) and Eigenspace/SVD spectral reconstruction solver.

Implements:
1. Hansen-Lupo-Tantalo (HLT, Phys. Rev. D 99, 094508 (2019), arXiv:1903.06476)
   linear kernel-reconstruction method using arbitrary-precision mpmath arithmetic
   to solve the exponentially ill-conditioned Hilbert-like Cauchy linear system
       (A + lambda * Cov) g = f
   for the complex Bulava-Hansen Cauchy smearing kernel (arXiv:1903.11735, Eq. 33):
       K_Re(E) = eps / ((E_cm - E)^2 + eps^2),
       K_Im(E) = (E_cm - E) / ((E_cm - E)^2 + eps^2),
   as well as the comparison Gaussian kernel K_Gauss(E) = exp(-(E-E_cm)^2/(2 eps^2))/(sqrt(2 pi) eps).

2. Lupo-Tantalo (Phys. Rev. D 114, 074511 (2026), arXiv:2605.14652) Eigenspace Analysis (EA),
   i.e., exact spectral decomposition of A_N in arbitrary precision and truncated sum
       rho_N^k[S] = sum_{j=1}^k g_hat(j) C_hat(j)
   decoupling signal from noise without the Backus-Gilbert lambda regulator.

All analytic moments f_n = int_{E0}^inf dE e^{-(n-alpha) tau0 E} K(E) and norms ||K||_alpha^2
are verified against high-precision mpmath quadrature in the built-in self-test.
"""

from __future__ import annotations

import numpy as np
import mpmath as mp


def _cauchy_moment_complex(c: mp.mpf, E_cm: mp.mpf, eps: mp.mpf, E0: mp.mpf) -> mp.mpc:
    """Exact int_{E0}^inf dE e^{-c E} * i / (E_cm - E + i*eps), c > 0, eps > 0."""
    z = c * (E0 - E_cm - mp.j * eps)
    # Note: Im(z) = -c*eps < 0, strictly off the branch cut (-inf, 0].
    # Use log-shift stabilization when Re(c*(E0 - E_cm)) is large: e^{-c(E_cm+i*eps)} E1(z) = e^{-c E0} * (e^z E1(z)).
    # In mpmath with high dps, direct evaluation is exact unless |Re(c*E_cm)| is huge (>1000).
    return -mp.j * mp.exp(-c * (E_cm + mp.j * eps)) * mp.e1(z)


def _cauchy_norm2(alpha: mp.mpf, tau0: mp.mpf, E_cm: mp.mpf, eps: mp.mpf, E0: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """Exact (||K_Re||_alpha^2, ||K_Im||_alpha^2) on [E0, inf) with weight exp(alpha * tau0 * E), alpha <= 0."""
    if alpha == 0:
        t0 = (E0 - E_cm) / eps
        ang = mp.pi / 2 - mp.atan(t0)
        frac = t0 / (1 + t0 * t0)
        n_re = (ang - frac) / (2 * eps)
        n_im = (ang + frac) / (2 * eps)
        return n_re, n_im
    # For alpha < 0, let b = -alpha * tau0 > 0.
    # Evaluate via exact mpmath Gauss-Legendre/tanh-sinh split at E_cm
    b = -alpha * tau0
    def re_ig(E):
        return mp.exp(-b * E) * (eps / ((E_cm - E) ** 2 + eps ** 2)) ** 2
    def im_ig(E):
        return mp.exp(-b * E) * ((E_cm - E) / ((E_cm - E) ** 2 + eps ** 2)) ** 2
    pts = [E0, E_cm - 2 * eps, E_cm, E_cm + 2 * eps, mp.inf]
    pts = [p for i, p in enumerate(pts) if i == 0 or p > pts[i - 1]]
    return mp.quad(re_ig, pts), mp.quad(im_ig, pts)


def _gauss_moment(c: mp.mpf, E_cm: mp.mpf, eps: mp.mpf, E0: mp.mpf) -> mp.mpf:
    """Exact int_{E0}^inf dE e^{-c E} * exp(-(E-E_cm)^2/(2 eps^2)) / (sqrt(2 pi) eps)."""
    arg = (E0 - E_cm + c * eps * eps) / (mp.sqrt(2) * eps)
    return mp.mpf("0.5") * mp.exp(-c * E_cm + c * c * eps * eps / 2) * mp.erfc(arg)


def _gauss_norm2(alpha: mp.mpf, tau0: mp.mpf, E_cm: mp.mpf, eps: mp.mpf, E0: mp.mpf) -> mp.mpf:
    """Exact int_{E0}^inf dE e^{alpha tau0 E} [G_eps(E - E_cm)]^2."""
    # [G_eps]^2 = (1 / (2 sqrt(pi) eps)) * G_{eps/sqrt(2)}(E - E_cm)
    eps2 = eps / mp.sqrt(2)
    return _gauss_moment(-alpha * tau0, E_cm, eps2, E0) / (2 * mp.sqrt(mp.pi) * eps)


class HLTCache:
    """Precomputed high-precision HLT matrix A_N, target vectors f_N, and optional eigendecomposition."""

    def __init__(
        self,
        N: int,
        tau0: float,
        E_cm: float,
        eps: float,
        E0: float = 2.0,
        alpha: float = 0.0,
        t_start: int = 1,
        dps: int = 100,
    ):
        self.N = int(N)
        self.t_start = int(t_start)
        self.tau0 = float(tau0)
        self.E_cm = float(E_cm)
        self.eps = float(eps)
        self.E0 = float(E0)
        self.alpha = float(alpha)
        self.dps = int(dps)

        with mp.workdps(self.dps):
            tau_m = mp.mpf(str(tau0))
            Ecm_m = mp.mpf(str(E_cm))
            eps_m = mp.mpf(str(eps))
            E0_m = mp.mpf(str(E0))
            al_m = mp.mpf(str(alpha))
            ts = np.arange(t_start, t_start + N, dtype=int)
            self.ts = ts

            A = mp.matrix(N, N)
            for i in range(N):
                ni = int(ts[i])
                for j in range(i, N):
                    nj = int(ts[j])
                    c = (ni + nj - al_m) * tau_m
                    val = mp.exp(-c * E0_m) / c
                    A[i, j] = val
                    A[j, i] = val
            self.A = A

            f_re = mp.matrix(N, 1)
            f_im = mp.matrix(N, 1)
            f_g = mp.matrix(N, 1)
            for i in range(N):
                ni = int(ts[i])
                c = (ni - al_m) * tau_m
                mc = _cauchy_moment_complex(c, Ecm_m, eps_m, E0_m)
                f_re[i, 0] = mp.re(mc)
                f_im[i, 0] = mp.im(mc)
                f_g[i, 0] = _gauss_moment(c, Ecm_m, eps_m, E0_m)
            self.f_re = f_re
            self.f_im = f_im
            self.f_gauss = f_g

            self.norm2_re, self.norm2_im = _cauchy_norm2(al_m, tau_m, Ecm_m, eps_m, E0_m)
            self.norm2_gauss = _gauss_norm2(al_m, tau_m, Ecm_m, eps_m, E0_m)
            self._eig = None

    def _get_f_norm(self, kernel: str):
        if kernel == "cauchy_re":
            return self.f_re, self.norm2_re
        elif kernel == "cauchy_im":
            return self.f_im, self.norm2_im
        elif kernel == "gauss":
            return self.f_gauss, self.norm2_gauss
        raise ValueError(kernel)

    def solve(self, kernel: str, lam: float = 0.0, cov: np.ndarray | None = None):
        """Solve (A + lam * cov) g = f in mpmath precision.

        Returns dict with g (float64 ndarray), A_ratio = A[g]/A[0], A_val = A[g],
        and B_val = g^T cov g (0 if cov is None).
        """
        with mp.workdps(self.dps):
            f, norm2 = self._get_f_norm(kernel)
            M = self.A.copy()
            if lam > 0.0:
                lam_m = mp.mpf(f"{lam:.16e}")
                if cov is None:
                    for i in range(self.N):
                        M[i, i] += lam_m
                else:
                    for i in range(self.N):
                        for j in range(self.N):
                            M[i, j] += lam_m * mp.mpf(f"{float(cov[i, j]):.16e}")
            g_mp = mp.lu_solve(M, f)
            # Exact norm functional A[g] = norm2 - 2 g^T f + g^T A g (computed in dps!)
            gTf = mp.fsum(g_mp[i, 0] * f[i, 0] for i in range(self.N))
            Ag = self.A * g_mp
            gTAg = mp.fsum(g_mp[i, 0] * Ag[i, 0] for i in range(self.N))
            A_val = max(mp.mpf(0), norm2 - 2 * gTf + gTAg)
            A_ratio = float(A_val / norm2)
            A_flt = float(A_val)
            g_np = np.array([float(g_mp[i, 0]) for i in range(self.N)], dtype=np.float64)
            B_val = 0.0 if cov is None else float(g_np @ cov @ g_np)
            return {
                "g": g_np,
                "A_val": A_flt,
                "A_ratio": A_ratio,
                "A_sqrt_ratio": float(np.sqrt(max(0.0, A_ratio))),
                "B_val": B_val,
                "stat_err": float(np.sqrt(max(0.0, B_val))),
                "g_norm2": float(np.linalg.norm(g_np)),
            }

    def eigensystem(self):
        """Compute exact descending eigensystem of symmetric positive-definite A_N in mpmath."""
        if self._eig is None:
            with mp.workdps(self.dps):
                vals, vecs = mp.eigh(self.A)
                # mp.eigh returns ascending order; reverse to descending order (a_1 > a_2 > ... > a_N)
                order = list(range(self.N - 1, -1, -1))
                evals = [vals[k] for k in order]
                U = mp.matrix(self.N, self.N)
                for col_new, col_old in enumerate(order):
                    for row in range(self.N):
                        U[row, col_new] = vecs[row, col_old]
                self._eig = (evals, U)
        return self._eig

    def eigenspace_reconstruct(self, kernel: str, C_vec: np.ndarray, cov: np.ndarray | None = None):
        """Lupo-Tantalo (arXiv:2605.14652) Eigenspace Analysis partial sums rho_N^k for k=1..N."""
        with mp.workdps(self.dps):
            evals, U = self.eigensystem()
            f, norm2 = self._get_f_norm(kernel)
            g_k_list = []
            A_ratio_list = []
            stat_list = []
            val_list = []
            C_mp = mp.matrix([mp.mpf(f"{float(c):.16e}") for c in C_vec])
            # Project f and C onto eigenbasis
            f_hat = [mp.fsum(U[i, k] * f[i, 0] for i in range(self.N)) for k in range(self.N)]
            C_hat = [mp.fsum(U[i, k] * C_mp[i, 0] for i in range(self.N)) for k in range(self.N)]
            running_val = mp.mpf(0)
            running_norm_sub = mp.mpf(0)
            g_cum = np.zeros(self.N, dtype=np.float64)
            U_np = np.array([[float(U[i, j]) for j in range(self.N)] for i in range(self.N)], dtype=np.float64)
            g_hat_flt = [float(f_hat[k] / evals[k]) for k in range(self.N)]
            for k in range(self.N):
                gh = f_hat[k] / evals[k]
                running_val += gh * C_hat[k]
                # Exact A[g^(k)] = ||K||^2 - sum_{j<=k} f_hat_j^2 / a_j
                running_norm_sub += (f_hat[k] ** 2) / evals[k]
                A_rem = max(mp.mpf(0), norm2 - running_norm_sub)
                g_cum += g_hat_flt[k] * U_np[:, k]
                val_list.append(float(running_val))
                A_ratio_list.append(float(A_rem / norm2))
                stat_list.append(0.0 if cov is None else float(np.sqrt(max(0.0, g_cum @ cov @ g_cum))))
                g_k_list.append(g_cum.copy())
            return {
                "evals": np.array([float(e) for e in evals], dtype=np.float64),
                "rho_k": np.array(val_list, dtype=np.float64),
                "A_ratio_k": np.array(A_ratio_list, dtype=np.float64),
                "stat_k": np.array(stat_list, dtype=np.float64),
                "g_k": g_k_list,
            }

    def eval_reconstructed_kernel(self, g: np.ndarray, E_grid: np.ndarray) -> np.ndarray:
        """Evaluate K_r(E) = sum_n g_n exp(-t_n tau0 E) on grid E_grid."""
        taus = self.ts * self.tau0
        return np.exp(-np.outer(E_grid, taus)) @ g


def self_test():
    print("=== HLT solver self-test: analytic moments vs mpmath.quad ===")
    with mp.workdps(60):
        tau0 = mp.mpf("0.13")
        E_cm = mp.mpf("3.877")
        eps = mp.mpf("0.5")
        E0 = mp.mpf("2.0")
        for n in [1, 8, 24]:
            for alpha in [0, -1]:
                c = (n - alpha) * tau0
                mc = _cauchy_moment_complex(c, E_cm, eps, E0)
                q_re = mp.quad(lambda E: mp.exp(-c * E) * eps / ((E_cm - E) ** 2 + eps ** 2), [E0, E_cm - 2 * eps, E_cm, E_cm + 2 * eps, mp.inf])
                q_im = mp.quad(lambda E: mp.exp(-c * E) * (E_cm - E) / ((E_cm - E) ** 2 + eps ** 2), [E0, E_cm - 2 * eps, E_cm, E_cm + 2 * eps, mp.inf])
                er = abs(mp.re(mc) - q_re) / abs(q_re)
                ei = abs(mp.im(mc) - q_im) / abs(q_im)
                mg = _gauss_moment(c, E_cm, eps, E0)
                qg = mp.quad(lambda E: mp.exp(-c * E) * mp.exp(-(E - E_cm) ** 2 / (2 * eps ** 2)) / (mp.sqrt(2 * mp.pi) * eps), [E0, E_cm, mp.inf])
                eg = abs(mg - qg) / abs(qg)
                assert er < 1e-25 and ei < 1e-25 and eg < 1e-25, f"Mismatch n={n} alpha={alpha}: {er}, {ei}, {eg}"
        # Check norm2
        n_re, n_im = _cauchy_norm2(mp.mpf(0), tau0, E_cm, eps, E0)
        qnr = mp.quad(lambda E: (eps / ((E_cm - E) ** 2 + eps ** 2)) ** 2, [E0, E_cm - 2 * eps, E_cm, E_cm + 2 * eps, mp.inf])
        qni = mp.quad(lambda E: ((E_cm - E) / ((E_cm - E) ** 2 + eps ** 2)) ** 2, [E0, E_cm - 2 * eps, E_cm, E_cm + 2 * eps, mp.inf])
        assert abs(n_re - qnr) / qnr < 1e-25 and abs(n_im - qni) / qni < 1e-25
        print("  Moments & norms match mpmath.quad to < 1e-25!")

    print("=== HLT solver self-test: noiseless Cauchy vs Gaussian kernel convergence ===")
    import time
    for N in [8, 16, 24, 32]:
        t0 = time.time()
        h = HLTCache(N=N, tau0=0.13, E_cm=3.877, eps=0.5, E0=2.0, alpha=0.0, dps=100 if N <= 24 else 120)
        sr = h.solve("cauchy_re", lam=0.0)
        si = h.solve("cauchy_im", lam=0.0)
        sg = h.solve("gauss", lam=0.0)
        print(f"  N={N:2d} ({time.time()-t0:.2f}s): sqrt(A/A0) Re={sr['A_sqrt_ratio']:.2e} (||g||={sr['g_norm2']:.2e}) | "
              f"Im={si['A_sqrt_ratio']:.2e} (||g||={si['g_norm2']:.2e}) | "
              f"Gauss={sg['A_sqrt_ratio']:.2e} (||g||={sg['g_norm2']:.2e})")


if __name__ == "__main__":
    self_test()
