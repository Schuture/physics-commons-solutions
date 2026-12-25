"""Core Lieb-Liniger TBA, cubic QGHD tensors, finite-N Bethe ansatz,
exact Slavnov density form factors, and GPE/Whitham utilities for PC-014235.

Units: hbar = m = 1,
    H = sum_{j=1}^N (-(1/2) d_{x_j}^2) + c sum_{j<l} delta(x_j - x_l),  c > 0.

Conventions (repulsive Bethe equations):
    L lambda_j + sum_{l=1}^N phi(lambda_j - lambda_l) = 2 pi I_j,
    phi(x) = 2 arctan(x / c),   varphi(x) = phi'(x) = 2 c / (c^2 + x^2) > 0.
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ellipe, ellipj, ellipk


def phi_ll(x, c):
    return 2.0 * np.arctan(x / c)


def varphi_ll(x, c):
    return 2.0 * c / (c * c + x * x)


def varphi_ll_d1(x, c):
    return -4.0 * c * x / (c * c + x * x) ** 2


def varphi_ll_d2(x, c):
    return 4.0 * c * (3.0 * x * x - c * c) / (c * c + x * x) ** 3


class SplitFermiSeaTBA:
    """Zero-entropy split Fermi sea TBA for repulsive Lieb-Liniger (c > 0).

    Occupied rapidity region: M = union_{i=1}^q [theta_{2i-1}, theta_{2i}],
    with theta_1 < theta_2 < ... < theta_{2q} and chiralities
    sigma_a = (-1)^a in {-1, +1} (1-indexed: a = 1..2q).
    """

    def __init__(self, thetas, c, nq=48, adaptive=False, max_panels=80):
        self.thetas = np.asarray(thetas, dtype=np.float64)
        self.c = float(c)
        assert len(self.thetas) % 2 == 0 and np.all(np.diff(self.thetas) > 0)
        self.q = len(self.thetas) // 2
        self.m = 2 * self.q
        self.sigmas = np.array([(-1.0) ** (a + 1) for a in range(self.m)])

        xg, wg = leggauss(nq)
        xs, ws = [], []
        for i in range(self.q):
            a, b = self.thetas[2 * i], self.thetas[2 * i + 1]
            if adaptive:
                n_pan = max(4, min(max_panels, int(np.ceil((b - a) / (4.0 * self.c)))))
                s = np.linspace(0.0, np.pi, n_pan + 1)
                br = 0.5 * (a + b) - 0.5 * (b - a) * np.cos(s)
                for p in range(n_pan):
                    u, v = br[p], br[p + 1]
                    xs.append(0.5 * (v - u) * xg + 0.5 * (v + u))
                    ws.append(0.5 * (v - u) * wg)
            else:
                xs.append(0.5 * (b - a) * xg + 0.5 * (b + a))
                ws.append(0.5 * (b - a) * wg)
        self.x = np.concatenate(xs)
        self.w = np.concatenate(ws)
        self.wp = self.w / (2.0 * np.pi)

        diff = self.x[:, None] - self.x[None, :]
        self.IK = np.eye(len(self.x)) - varphi_ll(diff, self.c) * self.wp[None, :]
        self.Kt = varphi_ll(self.thetas[:, None] - self.x[None, :], self.c) * self.wp[None, :]

        # Dressed functions f^{dr} = (1 - T)^{-1} f
        self.one_x = np.linalg.solve(self.IK, np.ones_like(self.x))
        self.th_x = np.linalg.solve(self.IK, self.x)
        self.E0_x = np.linalg.solve(self.IK, 0.5 * self.x ** 2)

        self.one_dr = 1.0 + self.Kt @ self.one_x
        self.th_dr = self.thetas + self.Kt @ self.th_x
        self.E0_dr = 0.5 * self.thetas ** 2 + self.Kt @ self.E0_x
        self.veff = self.th_dr / self.one_dr

        # Shift function F(theta | theta_b) = [phi(. - theta_b)]^{dr}(theta) / (2pi)
        rhs_F = phi_ll(self.x[:, None] - self.thetas[None, :], self.c) / (2.0 * np.pi)
        self.F_xb = np.linalg.solve(self.IK, rhs_F)
        self.F_ab = (phi_ll(self.thetas[:, None] - self.thetas[None, :], self.c) / (2.0 * np.pi)
                     + self.Kt @ self.F_xb)

        # Dressed differential scattering kernel calK_{de} = varphi^{dr}(theta_d, theta_e) / (2pi)
        rhs_K = varphi_ll(self.x[:, None] - self.thetas[None, :], self.c) / (2.0 * np.pi)
        self.calK_xb = np.linalg.solve(self.IK, rhs_K)
        self.calK = (varphi_ll(self.thetas[:, None] - self.thetas[None, :], self.c) / (2.0 * np.pi)
                     + self.Kt @ self.calK_xb)

        # Eliens-Caux symplectic matrix M_{ab} = delta_{ab} - sigma_b F_{ba}
        self.M = np.eye(self.m) - self.F_ab.T * self.sigmas[None, :]

        # Bethe momenta k_a = p(theta_a), k^a = sigma_a k_a, dressed energies eps_a = E0^{Dr}(theta_a)
        phi_tx = phi_ll(self.thetas[:, None] - self.x[None, :], self.c) * self.wp[None, :]
        self.k_a = self.thetas + phi_tx @ self.one_x
        self.k_up = self.sigmas * self.k_a
        self.eps_a = 0.5 * self.thetas ** 2 - (self.x * self.w) @ self.F_xb

        # Conserved densities
        self.density = float(self.wp @ self.one_x)
        self.current = float(self.wp @ (self.x * self.one_x))
        self.energy = float(self.wp @ (0.5 * self.x ** 2 * self.one_x))

        # Exact first derivatives at Fermi points: (f^{dr})' = (f')^{dr} - sum_m sigma_m calK_{dm} f^{dr}_m
        self.d_one_dr = -(self.calK * self.sigmas[None, :]) @ self.one_dr
        self.d_th_dr = self.one_dr - (self.calK * self.sigmas[None, :]) @ self.th_dr
        self.d_veff = (self.d_th_dr - self.veff * self.d_one_dr) / self.one_dr

        # Canonical cubic couplings in delta alpha_d = sum_a M_{ad} delta k^a
        self.inv_mstar = self.d_veff / self.one_dr
        self.g_de = (self.sigmas[:, None] * self.calK
                     * (self.veff[None, :] - self.veff[:, None])
                     / self.one_dr[:, None])
        np.fill_diagonal(self.g_de, 0.0)

    def A_upper(self):
        """Flux Jacobian A^{ab} = d eps_a / d k^b = [M diag(sigma * veff) M^T]_{ab}."""
        return self.M @ np.diag(self.sigmas * self.veff) @ self.M.T

    def C_canonical(self):
        """Symmetric canonical cubic tensor C_{def} (C_{ddd} = 1/m*_d, C_{dde} = g_{de}, C_{def} = 0)."""
        m = self.m
        C = np.zeros((m, m, m))
        for d in range(m):
            C[d, d, d] = self.inv_mstar[d]
            for e in range(m):
                if e != d:
                    C[d, d, e] = self.g_de[d, e]
                    C[d, e, d] = self.g_de[d, e]
                    C[e, d, d] = self.g_de[d, e]
        return C

    def B_upper(self):
        """Exact cubic tensor B^{abc} = d A^{ab} / d k^c = 2pi d^3 E / (dk^a dk^b dk^c)."""
        C = self.C_canonical()
        M = self.M
        return np.einsum("def,ad,be,cf->abc", C, M, M, M)

    def dressed_higher_derivs(self):
        """Exact p', p'', p''', e', e'', e''', w_DND, and d^2 veff / dp^2 at Fermi points."""
        def dress_at_t(fn):
            sol = np.linalg.solve(self.IK, fn(self.x))
            return fn(self.thetas) + self.Kt @ sol

        K0 = self.calK
        dr1 = np.column_stack([
            dress_at_t(lambda u, tj=tj: varphi_ll_d1(u - tj, self.c) / (2.0 * np.pi))
            for tj in self.thetas
        ])
        K1 = dr1 - K0 @ (self.sigmas[:, None] * K0)
        p1 = self.one_dr
        p2 = -(K0 * self.sigmas[None, :]) @ p1
        p3 = -(K1 * self.sigmas[None, :]) @ p1
        e1 = self.th_dr
        e2 = p1 - (K0 * self.sigmas[None, :]) @ e1
        e3 = p2 - (K1 * self.sigmas[None, :]) @ e1
        w_dnd = (p1 * e3 - p3 * e1) / (12.0 * p1 ** 4)
        d2v_dp2 = ((e3 * p1 - e1 * p3) * p1 - 3.0 * p2 * (e2 * p1 - e1 * p2)) / (p1 ** 5)
        return dict(p1=p1, p2=p2, p3=p3, e1=e1, e2=e2, e3=e3, w_dnd=w_dnd, d2v_dp2=d2v_dp2)

    def d_one_dr_dtheta_diag(self):
        """Exact partial_{theta_d}[1^{dr}(theta_d)] holding theta_{e != d} fixed."""
        return -((self.calK * self.sigmas[None, :]) @ self.one_dr) + self.sigmas * np.diag(self.calK) * self.one_dr

    def equal_time_S3_coeff(self):
        """Exact coefficient c_3 in S_3(q1, q2) = c_3 * q1 * q2 (q1, q2 > 0, q3 = -(q1+q2))."""
        tot = 0.0
        for d in range(self.m):
            for e in range(d + 1, self.m):
                if self.sigmas[d] * self.sigmas[e] < 0:
                    tot += self.one_dr[d] * self.one_dr[e] * self.calK[d, e]
        return float(tot / np.pi)


def solve_thetas_for_k(k_up_target, theta_init, c, nq=48, adaptive=False, max_panels=80, tol=1e-13):
    th = np.array(theta_init, dtype=np.float64)
    for _ in range(40):
        tba = SplitFermiSeaTBA(th, c, nq=nq, adaptive=adaptive, max_panels=max_panels)
        res = tba.k_up - k_up_target
        if np.max(np.abs(res)) < tol:
            return th, tba
        J = tba.sigmas[:, None] * tba.M * tba.one_dr[None, :]
        th -= np.linalg.solve(J, res)
    raise RuntimeError(f"Newton failed to converge: max|res|={np.max(np.abs(res))}")


def solve_ground_state_theta(rho, c, nq=64, adaptive=False, max_panels=80, tol=1e-13):
    tf = np.pi * rho
    for _ in range(40):
        tba = SplitFermiSeaTBA([-tf, tf], c, nq=nq, adaptive=adaptive, max_panels=max_panels)
        err = tba.density - rho
        if abs(err) < tol:
            return tf, tba
        tf -= err / (tba.one_dr[1] ** 2 / np.pi)
    raise RuntimeError(f"GS theta_F Newton failed: err={err}")


def solve_bethe(I, L, c, tol=1e-12, max_iter=100):
    I = np.asarray(I, dtype=np.float64)
    lam = 2.0 * np.pi * I / L
    for _ in range(max_iter):
        diff = lam[:, None] - lam[None, :]
        res = L * lam + np.sum(2.0 * np.arctan(diff / c), axis=1) - 2.0 * np.pi * I
        if np.max(np.abs(res)) < tol:
            break
        K = varphi_ll(diff, c)
        G = -K
        np.fill_diagonal(G, L + np.sum(K, axis=1) - np.diag(K))
        lam -= np.linalg.solve(G, res)
    else:
        raise RuntimeError(f"Bethe Newton failed: max|res|={np.max(np.abs(res))}")
    diff = lam[:, None] - lam[None, :]
    K = varphi_ll(diff, c)
    G = -K
    np.fill_diagonal(G, L + np.sum(K, axis=1) - np.diag(K))
    return lam, G


def slavnov_density_ff(lam, mu, G_lam, G_mu, c):
    """Exact normalized |<mu|rho(0)|lam>| via Slavnov determinant (De Nardis & Panfil 2015, Eqs. 172-179)."""
    N = len(lam)
    P_diff = np.sum(mu) - np.sum(lam)
    if abs(P_diff) < 1e-14:
        raise ValueError("Zero momentum transfer not supported by off-diagonal formula.")
    Vp = np.prod((mu[:, None] - lam[None, :] + 1j * c) / (lam[:, None] - lam[None, :] + 1j * c), axis=0)
    dV = Vp - np.conj(Vp)
    p_idx = int(np.argmax(np.abs(dV)))
    pref_j = np.zeros(N)
    for j in range(N):
        d1 = mu - lam[j]
        d2 = np.delete(lam, j) - lam[j]
        log_a = np.sum(np.log(np.abs(d1))) - np.sum(np.log(np.abs(d2)))
        sgn = np.prod(np.sign(d1)) * np.prod(np.sign(d2))
        pref_j[j] = sgn * np.exp(log_a)
    K = varphi_ll(lam[:, None] - lam[None, :], c)
    U = (1j * pref_j / dV)[:, None] * (K - K[p_idx:p_idx + 1, :])
    _, logdet_u = np.linalg.slogdet(np.eye(N) + U)
    mask = ~np.eye(N, dtype=bool)
    diff_ll = lam[:, None] - lam[None, :]
    diff_mm = mu[:, None] - mu[None, :]
    diff_ml = mu[:, None] - lam[None, :]
    log_num = (np.log(abs(P_diff))
               + np.sum(np.log(np.abs(dV))) - np.log(abs(dV[p_idx]))
               + np.sum(np.log(np.sqrt(diff_ll ** 2 + c ** 2)))
               - np.sum(np.log(np.abs(diff_ml)))
               + logdet_u)
    _, logdet_Gl = np.linalg.slogdet(G_lam)
    _, logdet_Gm = np.linalg.slogdet(G_mu)
    log_pl = 0.5 * np.sum(np.log(1.0 + (c / diff_ll[mask]) ** 2))
    log_pm = 0.5 * np.sum(np.log(1.0 + (c / diff_mm[mask]) ** 2))
    log_den = N * np.log(c) + 0.5 * (log_pl + log_pm + logdet_Gl + logdet_Gm)
    return float(np.exp(log_num - log_den))


def slavnov_density_ff_real(lam, mu, G_lam, G_mu, c):
    """Exact real signed <mu|rho(0)|lam> in canonical symmetric ABA basis (Hermitian for all N).

    For c -> infinity free fermions, cyclic triple products satisfy
    <0|rho_{-1}|1><1|rho_{-1}|2a><2a|rho_2|0> = (-1)^{N-1}.
    """
    N = len(lam)
    P_diff = np.sum(mu) - np.sum(lam)
    if abs(P_diff) < 1e-14:
        raise ValueError("Zero momentum transfer not supported by off-diagonal formula.")
    Vp = np.prod((mu[:, None] - lam[None, :] + 1j * c) / (lam[:, None] - lam[None, :] + 1j * c), axis=0)
    dV = Vp - np.conj(Vp)
    p_idx = int(np.argmax(np.abs(dV)))
    pref_j = np.zeros(N)
    for j in range(N):
        d1 = mu - lam[j]
        d2 = np.delete(lam, j) - lam[j]
        pref_j[j] = (np.prod(np.sign(d1)) * np.prod(np.sign(d2))
                     * np.exp(np.sum(np.log(np.abs(d1))) - np.sum(np.log(np.abs(d2)))))
    K = varphi_ll(lam[:, None] - lam[None, :], c)
    U = (1j * pref_j / dV)[:, None] * (K - K[p_idx:p_idx + 1, :])
    det_iu = np.linalg.det(np.eye(N) + U)
    mask = ~np.eye(N, dtype=bool)
    dll = lam[:, None] - lam[None, :]
    dmm = mu[:, None] - mu[None, :]
    dml = mu[:, None] - lam[None, :]
    ang = (np.angle(P_diff) + np.sum(np.angle(dV)) - np.angle(dV[p_idx])
           - np.sum(np.angle(dml)) + np.angle(det_iu)
           + (N * (N - 1) // 2) * np.pi - (N - 1) * 0.5 * np.pi)
    lmag = (np.log(abs(P_diff)) + np.sum(np.log(np.abs(dV))) - np.log(abs(dV[p_idx]))
            + np.sum(np.log(np.sqrt(dll ** 2 + c ** 2))) - np.sum(np.log(np.abs(dml)))
            + np.log(abs(det_iu)))
    _, lGl = np.linalg.slogdet(G_lam)
    _, lGm = np.linalg.slogdet(G_mu)
    lden = N * np.log(c) + 0.5 * (
        0.5 * np.sum(np.log(1.0 + (c / dll[mask]) ** 2))
        + 0.5 * np.sum(np.log(1.0 + (c / dmm[mask]) ** 2))
        + lGl + lGm
    )
    val = np.exp(lmag - lden + 1j * ang)
    assert abs(val.imag) < 1e-8 * (1.0 + abs(val.real)), f"Non-real FF: {val}"
    return float(val.real)


def whitham_velocities(r):
    """Exact GPE Whitham characteristic velocities v_i(r1..r4) (Moller et al. 2304.10533, Eq. 17)."""
    r1, r2, r3, r4 = r
    V = 0.5 * (r1 + r2 + r3 + r4)
    M = (r2 - r1) * (r4 - r3) / ((r4 - r2) * (r3 - r1))
    K, E = ellipk(M), ellipe(M)
    v1 = V - (r4 - r1) * (r2 - r1) * K / ((r4 - r1) * K - (r4 - r2) * E)
    v2 = V + (r3 - r2) * (r2 - r1) * K / ((r3 - r2) * K - (r3 - r1) * E)
    v3 = V - (r4 - r3) * (r3 - r2) * K / ((r3 - r2) * K - (r4 - r2) * E)
    v4 = V + (r4 - r3) * (r4 - r1) * K / ((r4 - r1) * K - (r3 - r1) * E)
    return np.array([v1, v2, v3, v4])


def whitham_cn_cj_ce(r, n_grid=4000):
    """Period-averaged c*n, c*j, c*E of the GPE cnoidal wave (H = 1/2|psi_x|^2 + c/2|psi|^4)."""
    r1, r2, r3, r4 = r
    V = 0.5 * (r1 + r2 + r3 + r4)
    M = (r2 - r1) * (r4 - r3) / ((r4 - r2) * (r3 - r1))
    K = ellipk(M)
    u_g = np.linspace(0.0, 2.0 * K, n_grid, endpoint=False)
    sn, cn, dn, _ = ellipj(u_g, M)
    k_wave = np.sqrt((r4 - r2) * (r3 - r1))
    n_phi = 0.25 * (r4 - r3 - r2 + r1) ** 2 + (r4 - r3) * (r2 - r1) * sn ** 2
    dn_dx = k_wave * 2.0 * (r4 - r3) * (r2 - r1) * sn * cn * dn
    Q = (-r1 - r2 + r3 + r4) * (-r1 + r2 - r3 + r4) * (r1 - r2 - r3 + r4)
    u_phi = V + Q / (8.0 * n_phi)
    return (
        float(np.mean(n_phi)),
        float(np.mean(n_phi * u_phi)),
        float(np.mean(0.5 * n_phi * u_phi ** 2 + dn_dx ** 2 / (8.0 * n_phi) + 0.5 * n_phi ** 2)),
    )
