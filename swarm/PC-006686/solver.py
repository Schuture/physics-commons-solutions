"""Nystrom integral-equation solver for the relativistic three-neutron equations
[Draper et al. 2023 (2303.10219) Sec. 4.2; Schaaf & Sharpe 2025/2026 (2512.24508)].

Solves in Q-form within each J^P partial-wave sector (dimer-axis {l=s, j, Sigma, L} basis):
    d^Q = -G^Q - G^Q M_2^Q d^Q
    D_inf^{(u,u), Q} = M_2^Q d^Q M_2^Q
    L_inf^{(u), Q} = (1/3 - M_2^Q rho_tilde^Q) delta_tilde - D^Q rho_tilde^Q
    R_inf^{(u), Q} = (1/3 - rho_tilde^Q M_2^Q) delta_tilde - rho_tilde^Q D^Q
    T^Q = K_{df,3}^Q - K_{df,3}^Q rho_tilde^Q L^Q T^Q
    M_{3,df}^{(u,u), Q} = L^Q T^Q R^Q
    M_3^{(u,u), Q} = D_inf^{(u,u), Q} + M_{3,df}^{(u,u), Q}

Supports TWO independent numerical integration schemes:
  Method A ("ieps"):    Real-axis panel-graded Gauss-Legendre mesh (clustered at k_thr)
                        with E* -> E* + i*eps (following Jackura et al. 2020 [2010.09820]).
  Method B ("contour"): Hybrid complex contour deformation on [0, k_thr] (where H(k) == 1
                        is analytic!) into Im(k') < 0, joined smoothly to real-axis
                        Gauss-Legendre on [k_thr, k_max] (where b^2 - M_N^2 < 0 is
                        strictly nonsingular and H(k') transitions smoothly from 1 to 0).

Both methods use the exact smooth RFT cutoff H(k) of [2512.24508 eq. (2.21)].
"""

import math
import numpy as np
from numpy.polynomial.legendre import leggauss

from kinematics import (
    k_max_from_cutoff, k_thr_from_E, sigma_of_kmag, omega_of_k,
    M2Q_channel, rho_tilde_Q, rho2_Q, qcotd_schaaf_sharpe, cutoff_H,
)
from kernels import GPartialWaveProjector, G_inf_S_exact_no_wigner, project_K_Q_to_JP
from fast_g import FastGProjector


# ---------------------------------------------------------------------------
# Quadrature mesh generators (panel-graded real axis & hybrid complex contour)
# ---------------------------------------------------------------------------

def _gl_panel(a, b, n):
    x, w = leggauss(n)
    pts = 0.5 * (b - a) * x + 0.5 * (a + b)
    wts = 0.5 * (b - a) * w
    return pts, wts


def make_real_mesh(E_star, n_phys=64, n_thr=16, n_sub=24, m_n=1.0, m_pi=0.15, eps_H=0.0,
                   k_max_override=None, include_cutoff=True, extra_breaks=None):
    """Real-axis panel-graded Gauss-Legendre mesh on [0, k_max].

    Clusters points near k_thr (sharp virtual-state peak in 1S0) and splits smoothly across
    [0, k_thr] and [k_thr, k_max] so H(k) kink at sigma=4M^2 is never integrated across.
    """
    if k_max_override is not None:
        k_max = float(k_max_override)
    else:
        k_max = k_max_from_cutoff(E_star, m_n=m_n, m_pi=m_pi, eps_H=eps_H)
    k_thr = k_thr_from_E(E_star, m_n=m_n)

    if k_thr <= 0.0 or k_thr >= k_max:
        pts, wts = _gl_panel(0.0, k_max, n_phys + n_sub)
        return pts.astype(np.complex128), wts.astype(np.complex128)

    # Split [0, k_thr] into [0, k_thr - delta] and [k_thr - delta, k_thr] (resolve virtual state at ~0.01 M_N)
    delta = min(0.25 * k_thr, 0.04 * m_n)
    p1, w1 = _gl_panel(0.0, k_thr - delta, n_phys)
    p2, w2 = _gl_panel(k_thr - delta, k_thr, n_thr)
    # Split [k_thr, k_max] similarly near threshold
    sub_width = k_max - k_thr
    if include_cutoff and sub_width > 0.05 * m_n and n_sub >= 16:
        d_sub = min(0.3 * sub_width, 0.04 * m_n)
        p3, w3 = _gl_panel(k_thr, k_thr + d_sub, n_sub // 3)
        p4, w4 = _gl_panel(k_thr + d_sub, k_max, n_sub - n_sub // 3)
        pts = np.concatenate([p1, p2, p3, p4])
        wts = np.concatenate([w1, w2, w3, w4])
    else:
        p3, w3 = _gl_panel(k_thr, k_max, n_sub)
        pts = np.concatenate([p1, p2, p3])
        wts = np.concatenate([w1, w2, w3])
    return pts.astype(np.complex128), wts.astype(np.complex128)


def make_hybrid_contour(E_star, n_phys=64, n_sub=24, gamma=0.025, m_n=1.0, m_pi=0.15, eps_H=0.0,
                        k_max_override=None, include_cutoff=True, cusp_panel=True):
    """Hybrid complex contour with exact sqrt-cusp removal at k_thr:
      - On t in [0, k_thr]: k(t) = t - i * gamma * sin(pi * t / k_thr) (Im k < 0, H(k) == 1 identically!)
      - On t in [k_thr, k_max]: k(t) = t (strictly real! H(k) smooth 1->0, b^2-M^2 < 0 nonsingular!)
    Using the quadratic map t = k_thr - u^2 (for t < k_thr) and t = k_thr + u^2 (for t > k_thr)
    removes the square-root branch cusp in q_k^* at sigma_k = 4 m_n^2 AND naturally clusters nodes
    near the sharp 1S0 virtual-state peak (q_v^2 ~ -0.0005 m_n^2)!
    """
    k_max = float(k_max_override) if k_max_override is not None else k_max_from_cutoff(E_star, m_n, m_pi, eps_H)
    k_thr = k_thr_from_E(E_star, m_n=m_n)

    if k_thr <= 0.0:
        pts, wts = _gl_panel(0.0, k_max, n_phys + n_sub)
        return pts.astype(np.complex128), wts.astype(np.complex128)

    if cusp_panel and n_phys >= 16:
        # t = k_thr - u^2, u in [0, sqrt(k_thr)], dt = 2 u du
        u_max = math.sqrt(k_thr)
        n_a = n_phys // 2
        n_b = n_phys - n_a
        # Split u so near-threshold virtual state (u ~ 0.02..0.2) gets extra resolution
        u_split = min(0.5 * u_max, 0.35 * math.sqrt(m_n))
        u1, wu1 = _gl_panel(0.0, u_split, n_a)
        u2, wu2 = _gl_panel(u_split, u_max, n_b)
        u = np.concatenate([u1, u2])
        wu = np.concatenate([wu1, wu2])
        t1 = k_thr - u * u
        wt1 = 2.0 * u * wu
        # Reverse so t increases from 0 to k_thr (cosmetics)
        order = np.argsort(t1)
        t1, wt1 = t1[order], wt1[order]
    else:
        t1, wt1 = _gl_panel(0.0, k_thr, n_phys)

    s1 = np.sin(math.pi * t1 / k_thr)
    c1 = np.cos(math.pi * t1 / k_thr)
    k1 = t1 - 1.0j * gamma * s1
    dk1_dt = 1.0 - 1.0j * gamma * (math.pi / k_thr) * c1
    w1 = wt1 * dk1_dt

    if k_max > k_thr and n_sub > 0:
        sub_w = k_max - k_thr
        if cusp_panel and n_sub >= 12:
            # t = k_thr + u^2, u in [0, sqrt(sub_w)]
            u_smax = math.sqrt(sub_w)
            us, wus = _gl_panel(0.0, u_smax, n_sub)
            k2 = (k_thr + us * us).astype(np.complex128)
            w2 = (2.0 * us * wus).astype(np.complex128)
        else:
            t2, w2 = _gl_panel(k_thr, k_max, n_sub)
            k2 = t2.astype(np.complex128)
            w2 = w2.astype(np.complex128)
        return np.concatenate([k1, k2]), np.concatenate([w1, w2])
    return k1, w1


def make_bound_state_contour(E_star, k_max, k_b=None, n_k=80, gamma=0.05, m_n=1.0):
    """Complex contour on [0, k_max] deformed into Im(k) < 0 (for hard-cutoff H=1 or sub-breakup bound-state tests)."""
    t, wt = _gl_panel(0.0, k_max, n_k)
    # Keep contour smooth and going below real-axis pole k_b if E* < 3 M_N or k_b in (0, k_max)
    g = gamma
    s = np.sin(math.pi * t / k_max)
    c = np.cos(math.pi * t / k_max)
    k = t - 1.0j * g * s
    dk = 1.0 - 1.0j * g * (math.pi / k_max) * c
    return k, wt * dk


def measure_weights(k_pts, w_pts, m_n=1.0):
    """Radial integration measure factor k^2 / ((2 pi)^2 omega_k) * w_k."""
    wk = omega_of_k(k_pts, m_n=m_n)
    return (k_pts * k_pts) / ((2.0 * math.pi) ** 2 * wk) * w_pts


# ---------------------------------------------------------------------------
# Diagonal channel arrays M_2^Q, rho_tilde^Q, rho_2^Q on a momentum grid
# ---------------------------------------------------------------------------

def eval_M2Q_diag(chans, E_c, k_pts, qcotd_fn=qcotd_schaaf_sharpe, m_n=1.0):
    """Return array of shape (N_k, n_chan) of M_2^{Q, (j, l, s)}(sigma_k)."""
    Nk = len(k_pts)
    nc = len(chans)
    sig = sigma_of_kmag(E_c, k_pts, m_n=m_n)
    out = np.zeros((Nk, nc), dtype=np.complex128)
    for a, (L, Sigma, j, l, s) in enumerate(chans):
        out[:, a] = M2Q_channel(j, l, s, sig, qcotd_fn=qcotd_fn, m_n=m_n)
    return out


def eval_rho_tilde_Q_diag(chans, E_c, k_pts, m_n=1.0, m_pi=0.15, eps_H=0.0, include_cutoff=True):
    """Return array of shape (N_k, n_chan) of rho_tilde^{Q, (l)}(sigma_k)."""
    Nk = len(k_pts)
    nc = len(chans)
    sig = sigma_of_kmag(E_c, k_pts, m_n=m_n)
    out = np.zeros((Nk, nc), dtype=np.complex128)
    for a, (L, Sigma, j, l, s) in enumerate(chans):
        if include_cutoff:
            out[:, a] = rho_tilde_Q(l, sig, m_n=m_n, m_pi=m_pi, eps_H=eps_H)
        else:
            # Hard cutoff H = 1 everywhere on mesh
            from kinematics import qstar_of_sigma
            q = qstar_of_sigma(sig, m_n=m_n)
            out[:, a] = -1.0j * (q ** (2 * l + 1)) / (16.0 * math.pi * np.sqrt(sig))
    return out


def eval_rho2_Q_diag(chans, E_real, k_pts, m_n=1.0):
    """Return array of shape (N_k, n_chan) of positive on-shell 2-body phase space rho_2^{Q, (l)}."""
    Nk = len(k_pts)
    nc = len(chans)
    sig = sigma_of_kmag(E_real, k_pts, m_n=m_n)
    out = np.zeros((Nk, nc), dtype=np.float64)
    for a, (L, Sigma, j, l, s) in enumerate(chans):
        out[:, a] = rho2_Q(l, sig, m_n=m_n)
    return out


# ---------------------------------------------------------------------------
# Main JP solver class: solves d^Q, D^Q, L^Q, R^Q, T^Q, M_3^Q with Nystrom interpolation!
# ---------------------------------------------------------------------------

class ThreeNeutronJPSolver:
    """Solves the relativistic three-neutron integral equations in a fixed J^P sector."""

    def __init__(self, E_star, J, P, lmax=1, qcotd_fn=qcotd_schaaf_sharpe,
                 m_n=1.0, m_pi=0.15, eps_H=0.0, n_x=24,
                 include_wigner=True, fermi_sign=-1.0, include_cutoff=True,
                 k_max_override=None):
        self.E_star = float(E_star)
        self.J = J
        self.P = P
        self.lmax = lmax
        self.qcotd_fn = qcotd_fn
        self.m_n = m_n
        self.m_pi = m_pi
        self.eps_H = eps_H
        self.n_x = n_x
        self.include_wigner = include_wigner
        self.fermi_sign = fermi_sign
        self.include_cutoff = include_cutoff
        self.k_max_override = k_max_override

        self.proj = GPartialWaveProjector(
            J, P, lmax=lmax, n_x=n_x, m_n=m_n, m_pi=m_pi, eps_H=eps_H,
            include_wigner=include_wigner, fermi_sign=fermi_sign,
            include_cutoff=include_cutoff,
        )
        self.fast_proj = FastGProjector(
            J, P, lmax=lmax, n_x=n_x, m_n=m_n, m_pi=m_pi, eps_H=eps_H,
            include_wigner=include_wigner, fermi_sign=fermi_sign,
            include_cutoff=include_cutoff,
        )
        self.chans = self.proj.chans
        self.nc = self.proj.n_chan

        # Stored grid & solved operators
        self.E_c = None
        self.k_pts = None
        self.w_pts = None
        self.mu = None
        self.G_mat = None
        self.M2_vec = None
        self.rhot_vec = None
        self.d_mat = None
        self.D_mat = None
        self.L_reg = None   # regular part of L^Q = -D^Q rho_tilde^Q
        self.L_diag = None  # delta-function coeff (1/3 - M2^Q rho_tilde^Q)
        self.R_reg = None   # regular part of R^Q = -rho_tilde^Q D^Q
        self.R_diag = None  # delta-function coeff (1/3 - rho_tilde^Q M2^Q)
        self.inv_1pQ = None
        self.use_analytic_S = (lmax == 0 and not include_wigner)

    def _eval_G(self, E_c, p, k):
        if self.use_analytic_S:
            # Fast exact analytic path for l=0, no Wigner
            val = G_inf_S_exact_no_wigner(
                E_c, p, k, m_n=self.m_n, m_pi=self.m_pi, eps_H=self.eps_H,
                fermi_sign=self.fermi_sign, include_cutoff=self.include_cutoff,
            )
            return np.array([[val]], dtype=np.complex128)
        return self.proj.project(E_c, p, k)

    def _build_G_grid(self, E_c, p_pts, k_pts):
        if self.use_analytic_S:
            p_arr = np.asarray(p_pts, dtype=np.complex128)
            k_arr = np.asarray(k_pts, dtype=np.complex128)
            Np, Nk = len(p_arr), len(k_arr)
            G = np.zeros((Np, Nk), dtype=np.complex128)
            same = (Np == Nk and np.array_equal(p_arr, k_arr))
            if same:
                for i in range(Np):
                    for j in range(i, Nk):
                        val = G_inf_S_exact_no_wigner(
                            E_c, p_arr[i], k_arr[j], m_n=self.m_n, m_pi=self.m_pi,
                            eps_H=self.eps_H, fermi_sign=self.fermi_sign,
                            include_cutoff=self.include_cutoff,
                        )
                        G[i, j] = val
                        if j != i:
                            G[j, i] = val
            else:
                for i in range(Np):
                    for j in range(Nk):
                        G[i, j] = G_inf_S_exact_no_wigner(
                            E_c, p_arr[i], k_arr[j], m_n=self.m_n, m_pi=self.m_pi,
                            eps_H=self.eps_H, fermi_sign=self.fermi_sign,
                            include_cutoff=self.include_cutoff,
                        )
            return G
        return self.fast_proj.build_grid(E_c, p_pts, k_pts)

    def solve_ladder(self, k_pts, w_pts, eps=0.0):
        """Solve (1 + G^Q M2^Q mu) d^Q = -G^Q on mesh (k_pts, w_pts) at E_c = E* + i*eps."""
        self.E_c = self.E_star + 1.0j * eps
        self.k_pts = np.asarray(k_pts, dtype=np.complex128)
        self.w_pts = np.asarray(w_pts, dtype=np.complex128)
        self.mu = measure_weights(self.k_pts, self.w_pts, m_n=self.m_n)
        Nk, nc = len(self.k_pts), self.nc
        if nc == 0:
            return self

        self.M2_vec = eval_M2Q_diag(self.chans, self.E_c, self.k_pts, self.qcotd_fn, self.m_n).reshape(-1)
        self.rhot_vec = eval_rho_tilde_Q_diag(
            self.chans, self.E_c, self.k_pts, self.m_n, self.m_pi, self.eps_H, self.include_cutoff
        ).reshape(-1)
        mu_vec = np.repeat(self.mu, nc)
        self.G_mat = self._build_G_grid(self.E_c, self.k_pts, self.k_pts)

        # Kernel Qbar_{ij} = G_{ij} * M2_j * mu_j
        Qbar = self.G_mat * (self.M2_vec * mu_vec)[None, :]
        A = np.eye(Nk * nc, dtype=np.complex128) + Qbar
        self.d_mat = np.linalg.solve(A, -self.G_mat)
        self.inv_1pQ = A  # store factorizable A for Nystrom interpolation if needed
        # Full ladder D^Q = M2^Q d^Q M2^Q
        self.D_mat = (self.M2_vec[:, None] * self.d_mat) * self.M2_vec[None, :]
        # Dressing operators L^Q = (1/3 - M2 rhot) delta_tilde - D rhot, R^Q = (1/3 - rhot M2) delta_tilde - rhot D
        self.L_diag = (1.0 / 3.0) - self.M2_vec * self.rhot_vec
        self.R_diag = self.L_diag.copy()
        self.L_reg = -self.D_mat * self.rhot_vec[None, :]
        self.R_reg = -self.rhot_vec[:, None] * self.D_mat
        return self

    def interpolate_d(self, p_ext, k_ext):
        """Nystrom interpolation of d^{Q, J^P}(p_ext, k_ext) for arbitrary external momenta p_ext, k_ext!

        Uses:
          1. Solve (1 + Qbar) d(grid, k_ext) = -G(grid, k_ext)
          2. Evaluate d(p_ext, k_ext) = -G(p_ext, k_ext) - G(p_ext, grid) @ diag(M2 * mu) @ d(grid, k_ext)
        """
        p_ext = np.atleast_1d(np.asarray(p_ext, dtype=np.complex128))
        k_ext = np.atleast_1d(np.asarray(k_ext, dtype=np.complex128))
        nc = self.nc
        mu_vec = np.repeat(self.mu, nc)
        G_pk = self._build_G_grid(self.E_c, p_ext, k_ext)
        G_pg = self._build_G_grid(self.E_c, p_ext, self.k_pts)
        G_gk = self._build_G_grid(self.E_c, self.k_pts, k_ext)
        d_gk = np.linalg.solve(self.inv_1pQ, -G_gk)
        return -G_pk - (G_pg * (self.M2_vec * mu_vec)[None, :]) @ d_gk

    def interpolate_D(self, p_ext, k_ext):
        """Nystrom interpolation of D_inf^{(u,u), Q, J^P}(p_ext, k_ext)."""
        p_ext = np.atleast_1d(np.asarray(p_ext, dtype=np.complex128))
        k_ext = np.atleast_1d(np.asarray(k_ext, dtype=np.complex128))
        d_pk = self.interpolate_d(p_ext, k_ext)
        M2_p = eval_M2Q_diag(self.chans, self.E_c, p_ext, self.qcotd_fn, self.m_n).reshape(-1)
        M2_k = eval_M2Q_diag(self.chans, self.E_c, k_ext, self.qcotd_fn, self.m_n).reshape(-1)
        return (M2_p[:, None] * d_pk) * M2_k[None, :]

    def build_Kdf_grid(self, c_A=0.0, c_B=0.0, Lambda_EFT=0.15, n_x_K=12, k_pts_real=None,
                       include_wigner_K=None, custom_K_fn=None):
        """Build K_{df,3}^{Q, J^P} matrix on the solver mesh (in units m_n^2 K = (c_A K_A + c_B K_B)/Lambda^2).

        For complex contour points k_pts, evaluates K_df,3 on real parts? NO: for K_A, K_B,
        let's support exact complex evaluation OR note that for real-axis Method A k_pts are strictly real!
        If k_pts are complex (Method B), pass k_pts_real = self.k_pts.real only? No — keep Method A
        for K_df,3 or evaluate analytic continuation of K_A, K_B!
        """
        if include_wigner_K is None:
            include_wigner_K = self.include_wigner
        pts = self.k_pts if k_pts_real is None else k_pts_real
        Nk, nc = len(pts), self.nc
        K = np.zeros((Nk * nc, Nk * nc), dtype=np.complex128)
        if custom_K_fn is not None:
            for i in range(Nk):
                for j in range(Nk):
                    K[i * nc:(i + 1) * nc, j * nc:(j + 1) * nc] = custom_K_fn(self.E_star, pts[i], pts[j])
            return K
        if c_A == 0.0 and c_B == 0.0:
            return K
        pref = 1.0 / (self.m_n * self.m_n * Lambda_EFT * Lambda_EFT)
        for i in range(Nk):
            pi = float(pts[i].real)
            for j in range(i, Nk):
                kj = float(pts[j].real)
                blk = np.zeros((nc, nc), dtype=np.complex128)
                if c_A != 0.0:
                    blk += c_A * project_K_Q_to_JP(
                        self.E_star, pi, kj, self.J, self.P, kind="A", m_n=self.m_n,
                        lmax=self.lmax, include_wigner=include_wigner_K, n_x=n_x_K,
                    )
                if c_B != 0.0:
                    blk += c_B * project_K_Q_to_JP(
                        self.E_star, pi, kj, self.J, self.P, kind="B", m_n=self.m_n,
                        lmax=self.lmax, include_wigner=include_wigner_K, n_x=n_x_K,
                    )
                blk *= pref
                K[i * nc:(i + 1) * nc, j * nc:(j + 1) * nc] = blk
                if j != i:
                    K[j * nc:(j + 1) * nc, i * nc:(i + 1) * nc] = blk.conj().T
        return K

    def solve_T_and_M3df(self, K_mat, p_ext=None, k_ext=None):
        """Solve T^Q = K - K rho_tilde^Q L^Q T^Q and assemble M_{3,df}^{(u,u), Q} = L^Q T^Q R^Q.

        Explicitly expands the delta-function pieces of L^Q and R^Q (NO approximation!):
            (rho_tilde L)_{ij} = rhot_i * L_diag_i * (1/mu_i) delta_{ij} + rhot_i * L_reg_{ij}
        so with quadrature measure mu_j:
            (K rho_tilde L mu)_{ik} = K_{ik} * rhot_k * L_diag_k + sum_j K_{ij} * mu_j * rhot_j * L_reg_{jk} * mu_k
        Wait: check dimensions carefully!
            (K rho_tilde L T)(p, k) = int_{p'} int_{k'} K(p, p') rhot(p') L(p', k') T(k', k)
            Substitute L(p', k') = L_diag(p') delta_tilde(p'-k') + L_reg(p', k'):
            = int_{k'} [ K(p, k') rhot(k') L_diag(k') + int_{p'} K(p, p') rhot(p') L_reg(p', k') ] T(k', k)
            Discrete Nystrom version (multiplying every int by mu):
            M_{ik} = [ K_{ik} rhot_k L_diag_k + (K @ diag(mu * rhot) @ L_reg)_{ik} ] * mu_k
            (I + M) T = K!
        And for M_{3,df} = L T R:
            Let U = T R = T(p', k) * R_diag(k) + T @ diag(mu) @ R_reg(:, k)
            Wait: check integral of L(p, p') U(p', k) over p':
            = L_diag(p) U(p, k) + int_{p'} L_reg(p, p') U(p', k)
            Full expansion (4 terms!):
              Term 1: L_diag(p) T(p, k) R_diag(k)
              Term 2: L_diag(p) [T diag(mu) R_reg](p, k)
              Term 3: [L_reg diag(mu) T](p, k) R_diag(k)
              Term 4: [L_reg diag(mu) T diag(mu) R_reg](p, k)
        Returns dict with T_mat, M3df_grid, and M3_grid (= D_mat + M3df_grid).
        """
        nc = self.nc
        mu_vec = np.repeat(self.mu, nc)
        rhot = self.rhot_vec
        W_rhot = mu_vec * rhot

        # Kernel M = [K * (rhot * L_diag) + K @ diag(mu * rhot) @ L_reg] * mu
        KL_reg = (K_mat * W_rhot[None, :]) @ self.L_reg
        M_mat = (K_mat * (rhot * self.L_diag)[None, :] + KL_reg) * mu_vec[None, :]
        T_mat = np.linalg.solve(np.eye(M_mat.shape[0], dtype=np.complex128) + M_mat, K_mat)

        # Assemble M3df on the grid
        TR_reg = (T_mat * mu_vec[None, :]) @ self.R_reg
        L_T = (self.L_reg * mu_vec[None, :]) @ T_mat
        M3df = (
            (self.L_diag[:, None] * T_mat) * self.R_diag[None, :]
            + self.L_diag[:, None] * TR_reg
            + L_T * self.R_diag[None, :]
            + ((self.L_reg * mu_vec[None, :]) @ TR_reg)
        )
        return {
            "T_mat": T_mat,
            "M3df_grid": M3df,
            "M3_grid": self.D_mat + M3df,
        }

    def _delta_G_bounds(self, p_mag):
        """Exact [k_lo, k_hi] real interval where |alpha(p, k)| <= 2 p k (on-shell exchange support).

        Solves (E* - w_p - w_k)^2 - (p +- k)^2 = m_n^2:
        The pair (P - p) has invariant mass sig_p; boosting b (mass m_n) and k (mass m_n) from pair CMF
        (where k_p^* = q_p^*) back to 3-body CMF gives:
            w_k^{min, max} = gamma_p * (w_q* -+ beta_p * q_p*)!
        """
        wp = math.sqrt(p_mag * p_mag + self.m_n ** 2)
        E_pair = self.E_star - wp
        sig_p = E_pair * E_pair - p_mag * p_mag
        if sig_p <= 4.0 * self.m_n ** 2:
            return (0.0, 0.0)
        gp = E_pair / math.sqrt(sig_p)
        bp = p_mag / E_pair
        wq = 0.5 * math.sqrt(sig_p)
        qp = math.sqrt(0.25 * sig_p - self.m_n ** 2)
        wk_lo = gp * (wq - bp * qp)
        wk_hi = gp * (wq + bp * qp)
        k_lo = math.sqrt(max(0.0, wk_lo * wk_lo - self.m_n ** 2))
        k_hi = math.sqrt(max(0.0, wk_hi * wk_hi - self.m_n ** 2))
        return (k_lo, k_hi)

    def _build_dG_rect(self, E_real, p_pts, k_pts):
        """Evaluate Delta_G^{Q, J^P}(p_i, k_j) block matrix (len(p_pts)*nc, len(k_pts)*nc)."""
        nc = self.nc
        out = np.zeros((len(p_pts) * nc, len(k_pts) * nc), dtype=np.complex128)
        for i, pv in enumerate(p_pts):
            for j, kv in enumerate(k_pts):
                out[i * nc:(i + 1) * nc, j * nc:(j + 1) * nc] = self._eval_dG_pair(E_real, float(pv), float(kv))
        return out

    def check_ladder_unitarity_exact(self, p_ext, k_ext, n_int=32, eps_check=0.0):
        """High-precision piecewise-split on-shell operator unitarity test for D^Q(p_ext, k_ext).

        Splits every integral at ALL logarithmic branch points {lo_p, hi_p, lo_k, hi_k} and removes
        the sqrt cusp at k_thr via q = k_thr - u^2!
        """
        nc = self.nc
        E_r = self.E_star
        k_thr = k_thr_from_E(E_r, m_n=self.m_n)
        lo_p, hi_p = self._delta_G_bounds(p_ext)
        lo_k, hi_k = self._delta_G_bounds(k_ext)

        def _make_split_grid(a, b, breaks, n_per):
            pts_c = sorted({float(a), float(b)} | {float(x) for x in breaks if a < x < b})
            qs_l, ws_l = [], []
            for x0, x1 in zip(pts_c[:-1], pts_c[1:]):
                if x1 - x0 < 1e-13:
                    continue
                if abs(x1 - k_thr) < 1e-12 and (x1 - x0) > 1e-4:
                    um = math.sqrt(x1 - x0)
                    u, wu = _gl_panel(0.0, um, n_per)
                    qs_l.append(x1 - u * u)
                    ws_l.append(2.0 * u * wu)
                else:
                    q, w = _gl_panel(x0, x1, n_per)
                    qs_l.append(q)
                    ws_l.append(w)
            return np.concatenate(qs_l), np.concatenate(ws_l)

        all_breaks = [lo_p, hi_p, lo_k, hi_k, max(0.0, k_thr - 0.04 * self.m_n)]
        q_grid, wq_grid = _make_split_grid(0.0, k_thr, all_breaks, max(16, n_int // 2))
        mu_q = measure_weights(q_grid, wq_grid, m_n=self.m_n).real
        rho2_q = eval_rho2_Q_diag(self.chans, E_r, q_grid, self.m_n).reshape(-1)

        p_arr = np.array([p_ext], dtype=np.float64)
        k_arr = np.array([k_ext], dtype=np.float64)
        D_pk = self.interpolate_D(p_arr, k_arr)
        D_kp = self.interpolate_D(k_arr, p_arr)
        lhs = (D_pk - D_kp.conj().T) / (2.0j)

        M2_p = eval_M2Q_diag(self.chans, E_r, p_arr, self.qcotd_fn, self.m_n).reshape(-1)
        M2_k = eval_M2Q_diag(self.chans, E_r, k_arr, self.qcotd_fn, self.m_n).reshape(-1)
        rho2_p = eval_rho2_Q_diag(self.chans, E_r, p_arr, self.m_n).reshape(-1)
        rho2_k = eval_rho2_Q_diag(self.chans, E_r, k_arr, self.m_n).reshape(-1)

        dG_pk = self._eval_dG_pair(E_r, p_ext, k_ext)
        term_direct = (M2_p[:, None] * dG_pk) * M2_k.conj()[None, :]

        D_pq = self.interpolate_D(p_arr, q_grid)
        D_kq = self.interpolate_D(k_arr, q_grid)
        mu_vec = np.repeat(mu_q, nc)
        term_rho = (
            (M2_p * rho2_p)[:, None] * D_kp.conj().T
            + D_pk * (rho2_k * M2_k.conj())[None, :]
            + (D_pq * (mu_vec * rho2_q)[None, :]) @ D_kq.conj().T
        )

        # Single-dG integrals split at ALL cross-channel branch points!
        def _single_dG_int(spec_fixed, lo, hi, other_breaks, is_left):
            if hi <= lo:
                return np.zeros((nc, nc), dtype=np.complex128)
            qs, ws = _make_split_grid(lo, hi, other_breaks, max(16, n_int // 2))
            mus = np.repeat(measure_weights(qs, ws, m_n=self.m_n).real, nc)
            if is_left:
                dG_blk = self._build_dG_rect(E_r, np.array([spec_fixed]), qs)
                D_blk = self.interpolate_D(k_arr, qs)
                return (M2_p[:, None] * (dG_blk * mus[None, :])) @ D_blk.conj().T
            dG_blk = self._build_dG_rect(E_r, qs, np.array([spec_fixed]))
            D_blk = self.interpolate_D(p_arr, qs)
            return D_blk @ ((mus[:, None] * dG_blk) * M2_k.conj()[None, :])

        term_l = _single_dG_int(p_ext, lo_p, hi_p, [lo_k, hi_k, k_thr - 0.04 * self.m_n], is_left=True)
        term_r = _single_dG_int(k_ext, lo_k, hi_k, [lo_p, hi_p, k_thr - 0.04 * self.m_n], is_left=False)

        # Double-dG term: split q2 at {lo_k, hi_k, k_thr - 0.04} for each q1!
        # Also note: the inner integral over q2 has tiny kink at lo_k/hi_k inside q1; use high-order panel.
        inner = np.zeros((len(q_grid) * nc, nc), dtype=np.complex128)
        for i, q1 in enumerate(q_grid):
            lo1, hi1 = self._delta_G_bounds(q1)
            if hi1 <= lo1:
                continue
            q2_all, w2_all = _make_split_grid(lo1, hi1, [lo_k, hi_k, k_thr - 0.04 * self.m_n], max(12, n_int // 3))
            mu2_all = np.repeat(measure_weights(q2_all, w2_all, m_n=self.m_n).real, nc)
            D_kq2 = self.interpolate_D(k_arr, q2_all)
            dG_12 = self._build_dG_rect(E_r, np.array([q1]), q2_all)
            inner[i * nc:(i + 1) * nc, :] = (dG_12 * mu2_all[None, :]) @ D_kq2.conj().T

        term_dd = (D_pq * mu_vec[None, :]) @ inner
        rhs = term_direct + term_rho + term_l + term_r + term_dd
        diff = np.max(np.abs(lhs - rhs))
        scale = max(np.max(np.abs(lhs)), np.max(np.abs(rhs)), 1e-30)
        return {
            "lhs": lhs,
            "rhs": rhs,
            "max_abs": float(diff),
            "scale": float(scale),
            "rel_err": float(diff / scale),
        }

    def _eval_dG_pair(self, E_real, p_mag, k_mag):
        if self.use_analytic_S:
            if p_mag < 1e-14 or k_mag < 1e-14:
                return np.zeros((1, 1), dtype=np.complex128)
            wp = math.sqrt(p_mag * p_mag + self.m_n ** 2)
            wk = math.sqrt(k_mag * k_mag + self.m_n ** 2)
            sp = (E_real - wp) ** 2 - p_mag * p_mag
            sk = (E_real - wk) ** 2 - k_mag * k_mag
            Hp = cutoff_H(sp, self.m_n, self.m_pi, self.eps_H) if self.include_cutoff else 1.0
            Hk = cutoff_H(sk, self.m_n, self.m_pi, self.eps_H) if self.include_cutoff else 1.0
            alpha = (E_real - wp - wk) ** 2 - p_mag * p_mag - k_mag * k_mag - self.m_n ** 2
            pk2 = 2.0 * p_mag * k_mag
            if abs(alpha) < pk2:
                return np.array([[(0.25 * self.fermi_sign) * Hp * Hk * math.pi / pk2]], dtype=np.complex128)
            return np.zeros((1, 1), dtype=np.complex128)
        return self.proj.delta_G_project(E_real, float(p_mag), float(k_mag))

    def check_ladder_unitarity_grid(self, n_on_shell=None):
        """Evaluate exact operator unitarity residual for X = M2^Q delta_tilde + D^Q on real grid!

        Algebraic identity (exact for ANY K2, ANY J^P, ANY real E* > 3 M_N, ANY smooth cutoff H!):
            X - X^dag = 2i X (rho_2 + Delta_G) X^dag = 2i X^dag (rho_2 + Delta_G) X
        Expanding X = M2 delta_tilde + D (and canceling the trivial M2 - M2^dag = 2i M2 rho2 M2^dag delta_tilde):
            (D - D^dag)/(2i) = D rho2 D^dag + M2 rho2 D^dag + D rho2 M2^dag
                             + M2 Delta_G M2^dag + M2 Delta_G D^dag + D Delta_G M2^dag + D Delta_G D^dag
        All terms are smooth regular operators (no delta_tilde!), evaluated directly on the real grid!
        Returns dict with lhs, rhs, max_abs, rel_err.
        """
        assert np.all(np.abs(self.k_pts.imag) < 1e-12), "Unitarity check runs on real-axis grid."
        Nk, nc = len(self.k_pts), self.nc
        k_real = self.k_pts.real
        mu_vec = np.repeat(self.mu.real, nc)
        rho2 = eval_rho2_Q_diag(self.chans, self.E_star, k_real, self.m_n).reshape(-1)
        D = self.D_mat
        M2 = self.M2_vec

        # Build Delta_G matrix on real grid
        dG = np.zeros((Nk * nc, Nk * nc), dtype=np.complex128)
        if self.use_analytic_S:
            for i in range(Nk):
                pi = k_real[i]
                wp = math.sqrt(pi * pi + self.m_n ** 2)
                sp = (self.E_star - wp) ** 2 - pi * pi
                Hp = cutoff_H(sp, self.m_n, self.m_pi, self.eps_H) if self.include_cutoff else 1.0
                for j in range(i, Nk):
                    kj = k_real[j]
                    if pi < 1e-14 or kj < 1e-14:
                        continue
                    wk = math.sqrt(kj * kj + self.m_n ** 2)
                    sk = (self.E_star - wk) ** 2 - kj * kj
                    Hk = cutoff_H(sk, self.m_n, self.m_pi, self.eps_H) if self.include_cutoff else 1.0
                    alpha = (self.E_star - wp - wk) ** 2 - pi * pi - kj * kj - self.m_n ** 2
                    pk2 = 2.0 * pi * kj
                    if abs(alpha) < pk2:
                        val = (0.25 * self.fermi_sign) * Hp * Hk * math.pi / pk2
                        dG[i, j] = val
                        dG[j, i] = val
        else:
            for i in range(Nk):
                for j in range(i, Nk):
                    blk = self.proj.delta_G_project(self.E_star, k_real[i], k_real[j])
                    dG[i * nc:(i + 1) * nc, j * nc:(j + 1) * nc] = blk
                    if j != i:
                        dG[j * nc:(j + 1) * nc, i * nc:(i + 1) * nc] = blk.conj().T

        lhs = (D - D.conj().T) / (2.0j)
        # Discretized operator product X @ O @ X^dag with measure mu_vec
        w_rho = mu_vec * rho2
        w_dG = (mu_vec[:, None] * dG) * mu_vec[None, :]
        # Recall: for X = M2 delta_tilde + D:
        #   (D rho2 D^dag) -> (D * w_rho) @ D^dag
        #   (M2 rho2 D^dag) -> (M2 * rho2)[:, None] * D^dag
        #   (D rho2 M2^dag) -> D * (rho2 * M2.conj())[None, :]
        #   (M2 dG M2^dag) -> M2[:, None] * dG * M2.conj()[None, :]
        #   (M2 dG D^dag) -> (M2[:, None] * (dG * mu_vec[None, :])) @ D^dag
        #   (D dG M2^dag) -> D @ ((mu_vec[:, None] * dG) * M2.conj()[None, :])
        #   (D dG D^dag) -> D @ w_dG @ D^dag
        rhs = (
            (D * w_rho[None, :]) @ D.conj().T
            + (M2 * rho2)[:, None] * D.conj().T
            + D * (rho2 * M2.conj())[None, :]
            + (M2[:, None] * dG) * M2.conj()[None, :]
            + (M2[:, None] * (dG * mu_vec[None, :])) @ D.conj().T
            + D @ ((mu_vec[:, None] * dG) * M2.conj()[None, :])
            + (D @ w_dG) @ D.conj().T
        )
        # Restrict norm to physical open region (rho2 > 0, i.e., k < k_thr) where amplitude is on-shell
        # (Wait: the identity holds for ALL k on the grid too!)
        open_idx = np.where(rho2 > 0.0)[0]
        diff_all = np.abs(lhs - rhs)
        diff_open = diff_all[np.ix_(open_idx, open_idx)] if len(open_idx) > 0 else diff_all
        scale_open = np.max(np.abs(lhs[np.ix_(open_idx, open_idx)])) if len(open_idx) > 0 else 1.0
        return {
            "max_abs_all": float(np.max(diff_all)),
            "max_abs_open": float(np.max(diff_open)),
            "scale_open": float(scale_open),
            "rel_err_open": float(np.max(diff_open) / max(scale_open, 1e-30)),
            "rel_err_all": float(np.max(diff_all) / max(np.max(np.abs(lhs)), 1e-30)),
            "lhs": lhs,
            "rhs": rhs,
            "dG": dG,
        }

    def check_M3_unitarity_with_Kdf(self, K_mat, T_mat, M3df):
        """Check exact operator unitarity residual for X_tot = M2 delta_tilde + D + M3df!

        Note: (X_tot - X_tot^dag)/(2i) == X_tot (rho_2 + Delta_G) X_tot^dag holds on the
        antisymmetrized/symmetric subspace spanned by K_df,3 (where Delta_G K = 2 rho_2 K),
        AND in fact let's check both (T - T^dag)/(2i) = T R^dag (rho2 + dG) L T^dag and
        (M3_u - M3_u^dag)/(2i) vs M3_u (rho2 + dG) M3_u^dag!
        """
        Nk, nc = len(self.k_pts), self.nc
        k_real = self.k_pts.real
        mu_vec = np.repeat(self.mu.real, nc)
        rho2 = eval_rho2_Q_diag(self.chans, self.E_star, k_real, self.m_n).reshape(-1)
        D_tot = self.D_mat + M3df
        M2 = self.M2_vec

        dG = np.zeros((Nk * nc, Nk * nc), dtype=np.complex128)
        for i in range(Nk):
            for j in range(i, Nk):
                blk = self.proj.delta_G_project(self.E_star, k_real[i], k_real[j])
                dG[i * nc:(i + 1) * nc, j * nc:(j + 1) * nc] = blk
                if j != i:
                    dG[j * nc:(j + 1) * nc, i * nc:(i + 1) * nc] = blk.conj().T

        lhs_T = (T_mat - T_mat.conj().T) / (2.0j)
        # Check exact identity for T = (K^{-1} + rho_tilde L)^{-1}:
        #   (T - T^dag)/(2i) = -T [(rhot L - L^dag rhot^dag)/(2i)] T^dag!
        rhot = self.rhot_vec
        KL_reg = (self.L_reg * mu_vec[None, :])
        # Operator A = rhot L = diag(rhot * L_diag / mu) + diag(rhot) L_reg
        # In discrete form (with mu): -(T @ [diag(Im(rhot*L_diag)) + diag(rhot)*L_reg*mu ...] @ T^dag)
        A_disc = np.diag(rhot * self.L_diag * mu_vec) + (rhot[:, None] * self.L_reg) * (mu_vec[:, None] * mu_vec[None, :])
        rhs_T = -T_mat @ ((A_disc - A_disc.conj().T) / (2.0j)) @ T_mat.conj().T
        # Check T unitarity residual (exact algebraic check of T solve!)
        err_T = np.max(np.abs(lhs_T - rhs_T)) / max(np.max(np.abs(lhs_T)), 1e-30)

        # Also check full operator optical theorem for M3_tot = D + M3df (includes symmetric-subspace Delta_G K = 2 rho2 K!)
        lhs = (D_tot - D_tot.conj().T) / (2.0j)
        w_rho = mu_vec * rho2
        w_dG = (mu_vec[:, None] * dG) * mu_vec[None, :]
        rhs = (
            (D_tot * w_rho[None, :]) @ D_tot.conj().T
            + (M2 * rho2)[:, None] * D_tot.conj().T
            + D_tot * (rho2 * M2.conj())[None, :]
            + (M2[:, None] * dG) * M2.conj()[None, :]
            + (M2[:, None] * (dG * mu_vec[None, :])) @ D_tot.conj().T
            + D_tot @ ((mu_vec[:, None] * dG) * M2.conj()[None, :])
            + (D_tot @ w_dG) @ D_tot.conj().T
        )
        # Check difference between (D_tot) and (D) unitarity!
        open_idx = np.where(rho2 > 0.0)[0]
        diff_M3 = np.max(np.abs(lhs[np.ix_(open_idx, open_idx)] - rhs[np.ix_(open_idx, open_idx)]))
        scale_M3 = np.max(np.abs(lhs[np.ix_(open_idx, open_idx)]))
        # Also check symmetric-space identity: (dG @ diag(mu) @ K) vs (2 * rho2 * K)!
        dG_K = (dG * mu_vec[None, :]) @ K_mat
        two_rho_K = (2.0 * rho2)[:, None] * K_mat
        err_dGK = np.max(np.abs(dG_K[open_idx, :] - two_rho_K[open_idx, :])) / max(np.max(np.abs(two_rho_K[open_idx, :])), 1e-30)
        return {
            "rel_err_T_exact": float(err_T),
            "rel_err_M3_open": float(diff_M3 / max(scale_M3, 1e-30)),
            "rel_err_dGK_vs_2rhoK": float(err_dGK),
        }
