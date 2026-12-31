"""Core 1LPT / 2LPT peak-theory, Hoffman-Ribak 3D FFT, and Bond-Myers ODE engine.

Implements:
1. Exact 1LPT (Zel'dovich) peak-theory statistics matching Ye et al. (2025,
   arXiv:2508.10070) Eqs. (23)-(79) and Harada et al. (2016, arXiv:1609.01588).
2. Exact 3D periodic FFT 2LPT Poisson solver (EdS: D_2 = -(3/7) D_1^2,
   div D^(2) = -(3/7) mu_2(D^(1)_{,})) with Hoffman-Ribak (1991) 15-constraint
   Gaussian random field conditioning and exact 15x15 bilinear tensor B_{ab}
   for M_2(C_mean, C_mean) plus exact residual realizations M_2^{res}.
3. Bond-Myers (1996) / Eisenstein-Loeb (1995) nonlinear triaxial ellipsoidal
   collapse ODEs in an Einstein-de Sitter background.

Units: c = G = 1, comoving characteristic scale q_0* = sqrt(sigma_0 / sigma_2).
"""
import numpy as np
from scipy.special import ellipe
from scipy.integrate import solve_ivp


# ----------------------------------------------------------------------
# 1. Exact 1LPT / Peak-Theory Algebra (Ye et al. 2025, arXiv:2508.10070)
# ----------------------------------------------------------------------
def peak_Q3(nu, l1, l2, l3, dB, dC, w1, w2, w3, gamma):
    """Quadratic form Q_3 in peak number density Eq. (76) of arXiv:2508.10070."""
    x = l1 + l2 + l3
    y = 0.5 * (l1 - l3)
    z = 0.5 * (l1 - 2.0 * l2 + l3)
    om = 1.0 - gamma * gamma
    return (
        x * x
        + (nu - x * gamma) ** 2 / om
        + 15.0 * y * y
        + 15.0 * (dB - y * gamma) ** 2 / om
        + 5.0 * z * z
        + 5.0 * (dC - z * gamma) ** 2 / om
        + 15.0 * (w1 * w1 + w2 * w2 + w3 * w3) / om
    )


def peak_prefactor_sphere(gamma):
    """(4pi/3) * A * gamma^(-3/2) from Eq. (37) & Eq. (73) of arXiv:2508.10070."""
    om = 1.0 - gamma * gamma
    A = (3.0**5.5 * 5.0**5) / (2.0**6.5 * np.pi**5.5 * (om**3))
    return (4.0 * np.pi / 3.0) * A * (gamma ** (-1.5))


def build_M1_from_params(nu, dB, dC, w1, w2, w3):
    """Rescaled 1LPT tidal tensor D_tilde^(1)_{ij}/sigma_0, Eq. (30) of 2508.10070."""
    M = np.empty(nu.shape + (3, 3), dtype=float)
    M[..., 0, 0] = nu / 3.0 + dB + dC / 3.0
    M[..., 1, 1] = nu / 3.0 - 2.0 * dC / 3.0
    M[..., 2, 2] = nu / 3.0 - dB + dC / 3.0
    M[..., 0, 1] = M[..., 1, 0] = -w3
    M[..., 0, 2] = M[..., 2, 0] = -w2
    M[..., 1, 2] = M[..., 2, 1] = -w1
    return M


def tensor_to_5(T):
    """Map symmetric 3x3 matrix T to traceless 5-vector (tB, tC, u1, u2, u3) matching Eq. (66)."""
    tB = 0.5 * (T[..., 0, 0] - T[..., 2, 2])
    tC = 0.5 * (T[..., 0, 0] - 2.0 * T[..., 1, 1] + T[..., 2, 2])
    u1 = -T[..., 1, 2]
    u2 = -T[..., 0, 2]
    u3 = -T[..., 0, 1]
    return np.stack([tB, tC, u1, u2, u3], axis=-1)


def five_to_traceless_3x3(v):
    """Inverse of tensor_to_5 for traceless symmetric 3x3 matrices."""
    tB, tC, u1, u2, u3 = v[..., 0], v[..., 1], v[..., 2], v[..., 3], v[..., 4]
    M = np.zeros(v.shape[:-1] + (3, 3), dtype=float)
    M[..., 0, 0] = tB + tC / 3.0
    M[..., 1, 1] = -2.0 * tC / 3.0
    M[..., 2, 2] = -tB + tC / 3.0
    M[..., 0, 1] = M[..., 1, 0] = -u3
    M[..., 0, 2] = M[..., 2, 0] = -u2
    M[..., 1, 2] = M[..., 2, 1] = -u1
    return M


def hoop_check_from_T(T, l1, l2, l3, nu, s_c, sigma_h_star):
    """Evaluate pancake hoop criterion x_l <= x_th for evolution matrix T(s_c).

    Note: T(s_c) has smallest eigenvalue 0 (collapsed axis), and two positive
    eigenvalues defining the pancake ellipse via T(s_c) Lambda^-1 T(s_c).
    Uses exact Eq. (35) generalized to arbitrary collapse time s_c = sigma_0(t_c)
    (reduces to Eq. (35) when s_c = 1/d_max in 1LPT).
    """
    # Compute B = T @ diag(1/l1, 1/l2, 1/l3) @ T
    invL = np.stack([1.0 / l1, 1.0 / l2, 1.0 / l3], axis=-1)  # (..., 3)
    # (T * sqrt(invL)) @ (T * sqrt(invL)).T
    W = T * np.sqrt(invL)[..., None, :]
    B = np.einsum("...ik,...jk->...ij", W, W)
    evals = np.linalg.eigvalsh(B)  # ascending: [~0, x_s^2, x_l^2]
    xs2 = np.maximum(evals[..., 1], 0.0)
    xl2 = np.maximum(evals[..., 2], 1e-300)
    xl = np.sqrt(xl2)
    e2 = np.clip(1.0 - xs2 / xl2, 0.0, 1.0)
    Ee = ellipe(e2)
    # a(t_h) / a(t_c) = sigma_h / s_c = [2*nu / ((l1*l2*l3)^(1/3) * s_c)] * sigma_h*
    # x_th = (pi / (2 E(e))) * (1 / (l1*l2*l3)^(1/6)) * (sigma_h / s_c)
    #      = (pi * nu) / (E(e) * (l1*l2*l3)^(1/2) * s_c) * sigma_h*
    x_th = (np.pi * nu) / (Ee * np.sqrt(l1 * l2 * l3) * s_c) * sigma_h_star
    return xl, x_th, xl <= x_th, e2


# ----------------------------------------------------------------------
# 2. 3D Periodic FFT Hoffman-Ribak 2LPT Engine
# ----------------------------------------------------------------------
class HR2LPTBasis:
    """Exact 15-constraint Hoffman-Ribak basis & 2LPT bilinear tensor on N^3 grid.

    Constraints order (length 15, matching 2508.10070 Eq. 66):
      0: nu = delta/s0
      1..3: d1_{x,y,z} / s1  (= 0 at peak)
      4..6: d2_{xx,yy,zz} / s2 (= -lam1, -lam2, -lam3 in principal frame)
      7..9: d2_{xy,xz,yz} / s2 (= 0 in principal frame)
      10: T_B = (M1_xx - M1_zz)/(2 s0) = dB  (where M1 = -D1_{ij})
      11: T_C = (M1_xx - 2 M1_yy + M1_zz)/(2 s0) = dC
      12: M1_xy / s0 = -w3
      13: M1_xz / s0 = -w2
      14: M1_yz / s0 = -w1
    Active non-zero peak parameters (9): [0, 4, 5, 6, 10, 11, 12, 13, 14].
    """

    ACTIVE_IDX = [0, 4, 5, 6, 10, 11, 12, 13, 14]

    def __init__(self, N=32, L=20.0, spectrum_type="lognormal", param=0.334, kp=1.0):
        self.N = N
        self.L = L
        self.dx = L / N
        x = np.fft.fftfreq(N, d=1.0 / L)
        self.X, self.Y, self.Z = np.meshgrid(x, x, x, indexing="ij")
        kf = 2.0 * np.pi * np.fft.fftfreq(N, d=self.dx)
        KX, KY, KZ = np.meshgrid(kf, kf, kf, indexing="ij")
        self.Ks = [KX, KY, KZ]
        self.K2 = KX * KX + KY * KY + KZ * KZ
        self.K = np.sqrt(self.K2)
        self.K2_safe = np.where(self.K2 == 0, 1.0, self.K2)
        mask_k = self.K2 > 0

        # Dimensionless P(k) (delta_k variance ~ P(k) / k^3)
        with np.errstate(divide="ignore", invalid="ignore"):
            if spectrum_type == "lognormal":
                Pdim = np.where(mask_k, np.exp(-0.5 * (np.log(self.K / kp) / param) ** 2), 0.0)
            elif spectrum_type == "gaussian_shell":
                Pdim = np.where(mask_k, np.exp(-0.5 * ((self.K - kp) / (param * kp)) ** 2), 0.0)
            elif spectrum_type == "power_gauss":
                Pdim = np.where(mask_k, (self.K / kp) ** param * np.exp(-(self.K / kp) ** 2), 0.0)
            else:
                raise ValueError(spectrum_type)
            P3d = np.where(mask_k, Pdim / (self.K**3), 0.0)
        P3d /= np.sum(P3d)
        self.P3d = P3d
        self.s0 = float(np.sqrt(np.sum(P3d)))
        self.s1 = float(np.sqrt(np.sum(self.K2 * P3d)))
        self.s2 = float(np.sqrt(np.sum((self.K2**2) * P3d)))
        self.gamma = float(self.s1**2 / (self.s0 * self.s2))
        self.q0s = float(np.sqrt(self.s0 / self.s2))

        ops_k = [
            np.ones_like(self.K) / self.s0,
            1j * KX / self.s1,
            1j * KY / self.s1,
            1j * KZ / self.s1,
            -KX * KX / self.s2,
            -KY * KY / self.s2,
            -KZ * KZ / self.s2,
            -KX * KY / self.s2,
            -KX * KZ / self.s2,
            -KY * KZ / self.s2,
            0.5 * (KX * KX - KZ * KZ) / self.K2_safe / self.s0 * mask_k,
            0.5 * (KX * KX - 2.0 * KY * KY + KZ * KZ) / self.K2_safe / self.s0 * mask_k,
            KX * KY / self.K2_safe / self.s0 * mask_k,
            KX * KZ / self.K2_safe / self.s0 * mask_k,
            KY * KZ / self.K2_safe / self.s0 * mask_k,
        ]
        self.ops_k = ops_k
        n_c = len(ops_k)
        M = np.zeros((n_c, n_c))
        for a in range(n_c):
            for b in range(a, n_c):
                val = float(np.sum(ops_k[a] * np.conj(ops_k[b]) * P3d).real)
                M[a, b] = M[b, a] = val
        self.M = M
        self.Minv = np.linalg.inv(M)
        # Basis Fourier fields phi_a(k) = sum_b Minv[b, a] * conj(ops_k[b]) * P3d
        # so delta_mean(k; C) = sum_a C_a * phi_a(k)
        xi_k = np.array([np.conj(op) * P3d for op in ops_k])  # (15, N, N, N)
        self.xi_k = xi_k
        # Active 9 basis fields for mean field
        self.phi_act_k = np.tensordot(self.Minv[:, self.ACTIVE_IDX].T, xi_k, axes=(1, 0))  # (9, N, N, N)
        # Symmetric 3x3 index map (6 components): (0,0),(1,1),(2,2),(1,2),(0,2),(0,1)
        self.sym_pairs = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
        self._build_bilinear_tensor()

    def _d1_hessian_real(self, dk):
        """Return symmetric 6-component array D1_{ij}(q) (shape 6, N, N, N) for Fourier field dk."""
        Ks, K2, K2s, N = self.Ks, self.K2, self.K2_safe, self.N
        mk = K2 > 0
        out = np.empty((6, N, N, N), dtype=float)
        for m, (i, j) in enumerate(self.sym_pairs):
            out[m] = (np.fft.ifftn(-Ks[i] * Ks[j] * dk / K2s * mk) * (N**3)).real
        return out

    def _m2_from_mu2(self, mu2):
        """Return 6-component M2_0 = -D2_{ij}(0) from real-space mu_2 field."""
        Ks, K2, K2s, N = self.Ks, self.K2, self.K2_safe, self.N
        mu2_k = np.fft.fftn(mu2) / (N**3)
        phi2_k = (3.0 / 7.0) * mu2_k / K2s * (K2 > 0)
        out = np.empty(6, dtype=float)
        for m, (i, j) in enumerate(self.sym_pairs):
            # -D2_{ij}(0) = -sum_k (-k_i k_j phi2_k) = +sum_k k_i k_j phi2_k
            out[m] = float(np.sum(Ks[i] * Ks[j] * phi2_k).real)
        return out

    def _build_bilinear_tensor(self):
        """Precompute exact 9x9x6 symmetric bilinear tensor B_{ab, m} for M2_0(delta_mean).

        Note: mu_2(A, B) = 0.5 * [tr(A) tr(B) - tr(A B)] is symmetric bilinear!
        So M2_0(sum_a C_a phi_a) = sum_{a,b} C_a C_b B_{ab}, with B_{ab} = B_{ba}.
        """
        n_a = len(self.ACTIVE_IDX)
        hess = [self._d1_hessian_real(self.phi_act_k[a]) for a in range(n_a)]
        # Precompute traces
        trs = [h[0] + h[1] + h[2] for h in hess]
        B = np.zeros((n_a, n_a, 6), dtype=float)
        for a in range(n_a):
            ha, ta = hess[a], trs[a]
            for b in range(a, n_a):
                hb, tb = hess[b], trs[b]
                tr_ab = (
                    ha[0] * hb[0] + ha[1] * hb[1] + ha[2] * hb[2]
                    + 2.0 * (ha[3] * hb[3] + ha[4] * hb[4] + ha[5] * hb[5])
                )
                mu2_ab = 0.5 * (ta * tb - tr_ab)
                val = self._m2_from_mu2(mu2_ab)
                B[a, b] = B[b, a] = val
        # Store as (9, 9, 6); note symmetry!
        self.B_mm = B

    def eval_M2_mean_3x3(self, C9):
        """Exact mean-field M2_0 (..., 3, 3) for active constraint vectors C9 (..., 9).

        C9 = [nu, -l1, -l2, -l3, dB, dC, -w3, -w2, -w1].
        """
        v6 = np.einsum("...a,...b,abm->...m", C9, C9, self.B_mm)
        return self._sym6_to_3x3(v6)

    def _sym6_to_3x3(self, v6):
        M = np.empty(v6.shape[:-1] + (3, 3), dtype=float)
        M[..., 0, 0] = v6[..., 0]
        M[..., 1, 1] = v6[..., 1]
        M[..., 2, 2] = v6[..., 2]
        M[..., 1, 2] = M[..., 2, 1] = v6[..., 3]
        M[..., 0, 2] = M[..., 2, 0] = v6[..., 4]
        M[..., 0, 1] = M[..., 1, 0] = v6[..., 5]
        return M

    def sample_residual_M2_pool(self, n_pool=64, seed=2025):
        """Sample exact residual fields delta_res (orthogonal to all 15 constraints)
        and store their linear cross-couplings L_r[a, m] and quadratic term R_r[m].

        Total exact M2_0(C9, r) = C9^T B_mm C9 + 2 L_r^T C9 + R_r!
        Zero approximation! Exact for EVERY realization r and ANY C9!
        """
        rng = np.random.default_rng(seed)
        N = self.N
        n_a = len(self.ACTIVE_IDX)
        hess_a = [self._d1_hessian_real(self.phi_act_k[a]) for a in range(n_a)]
        trs_a = [h[0] + h[1] + h[2] for h in hess_a]
        L_pool = np.zeros((n_pool, n_a, 6), dtype=float)
        R_pool = np.zeros((n_pool, 6), dtype=float)
        for r in range(n_pool):
            w = rng.normal(size=(N, N, N))
            dk_u = (np.fft.fftn(w) / (N**1.5)) * np.sqrt(self.P3d)
            C_u = np.array([float(np.sum(op * dk_u).real) for op in self.ops_k])
            dk_res = dk_u - np.tensordot(self.Minv @ C_u, self.xi_k, axes=(0, 0))
            hr = self._d1_hessian_real(dk_res)
            trr = hr[0] + hr[1] + hr[2]
            tr_rr = (
                hr[0] ** 2 + hr[1] ** 2 + hr[2] ** 2
                + 2.0 * (hr[3] ** 2 + hr[4] ** 2 + hr[5] ** 2)
            )
            R_pool[r] = self._m2_from_mu2(0.5 * (trr * trr - tr_rr))
            for a in range(n_a):
                ha, ta = hess_a[a], trs_a[a]
                tr_ar = (
                    ha[0] * hr[0] + ha[1] * hr[1] + ha[2] * hr[2]
                    + 2.0 * (ha[3] * hr[3] + ha[4] * hr[4] + ha[5] * hr[5])
                )
                L_pool[r, a] = self._m2_from_mu2(0.5 * (ta * trr - tr_ar))
        return L_pool, R_pool

    def full_hr_spin_diagnostics(self, nu, l1, l2, l3, n_real=32, seed=7):
        """Direct 3D volume integrals of q x D1, q x D2, and D1 x D2 over the ellipsoid V_L
        (with exact CM subtraction and exact boundary radius check at t_c).
        """
        A = np.sqrt(2.0 * self.q0s**2 * nu / np.array([l1, l2, l3]))
        q0 = float((A[0] * A[1] * A[2]) ** (1.0 / 3.0))
        mask_V = (self.X / A[0]) ** 2 + (self.Y / A[1]) ** 2 + (self.Z / A[2]) ** 2 <= 1.0
        V_pts = np.stack([self.X[mask_V], self.Y[mask_V], self.Z[mask_V]], axis=0)
        V_rel = V_pts - V_pts.mean(axis=1, keepdims=True)
        C_t = np.zeros(15)
        C_t[0] = nu
        C_t[4], C_t[5], C_t[6] = -l1, -l2, -l3
        rng = np.random.default_rng(seed)
        N, Ks, K2, K2s = self.N, self.Ks, self.K2, self.K2_safe
        mk = K2 > 0
        s_c1 = 3.0 / nu
        out = {"1lpt_full_cm": [], "2lpt_full_cm_2qxd2": [], "2lpt_full_cm_s1xd2": [],
               "2lpt_cancel_ta": [], "2lpt_cancel_tc": [], "w2_rms": [], "dB2": [],
               "boundary_r_rms_1lpt": [], "trM2_err": [], "c_err": [], "s_c2_over_c1": []}
        for ir in range(n_real):
            w = rng.normal(size=(N, N, N))
            dk_u = (np.fft.fftn(w) / (N**1.5)) * np.sqrt(self.P3d)
            C_u = np.array([float(np.sum(op * dk_u).real) for op in self.ops_k])
            dk = dk_u + np.tensordot(self.Minv @ (C_t - C_u), self.xi_k, axes=(0, 0))
            if ir == 0:
                C_chk = np.array([float(np.sum(op * dk).real) for op in self.ops_k])
                out["c_err"].append(float(np.max(np.abs(C_chk - C_t))))
            # Compute D1, D2
            D1 = np.array([(np.fft.ifftn(1j * Ks[i] * dk / K2s * mk) * (N**3)).real for i in range(3)])
            h = self._d1_hessian_real(dk)
            tr1 = h[0] + h[1] + h[2]
            tr1_sq = h[0]**2 + h[1]**2 + h[2]**2 + 2.0 * (h[3]**2 + h[4]**2 + h[5]**2)
            mu2 = 0.5 * (tr1 * tr1 - tr1_sq)
            mu2_k = np.fft.fftn(mu2) / (N**3)
            phi2_k = (3.0 / 7.0) * mu2_k / K2s * mk
            D2 = np.array([(np.fft.ifftn(1j * Ks[i] * phi2_k) * (N**3)).real for i in range(3)])
            M1_0 = -np.array([[h[0][0,0,0], h[5][0,0,0], h[4][0,0,0]],
                              [h[5][0,0,0], h[1][0,0,0], h[3][0,0,0]],
                              [h[4][0,0,0], h[3][0,0,0], h[2][0,0,0]]])
            M2_0 = self._sym6_to_3x3(self._m2_from_mu2(mu2))
            mu2_0 = 0.5 * (M1_0.trace() ** 2 - np.sum(M1_0**2))
            out["trM2_err"].append(abs(float(M2_0.trace() - (3.0 / 7.0) * mu2_0)))
            out["w2_rms"].append(float(np.sqrt((M2_0[0,1]**2 + M2_0[0,2]**2 + M2_0[1,2]**2) / 3.0)))
            out["dB2"].append(float(0.5 * (M2_0[0,0] - M2_0[2,2])))

            d1_v = D1[:, mask_V]; d1_v = d1_v - d1_v.mean(axis=1, keepdims=True)
            d2_v = D2[:, mask_V]; d2_v = d2_v - d2_v.mean(axis=1, keepdims=True)
            d2_q = -M2_0 @ V_rel

            def sm(s, xv, vv):
                # Exact matching to 2508.10070 Eq. (46) & spin_mag_from_T:
                # r x r_dot = a^2 H s (x x dx/ds), so
                # a_tilde * sh*^(1/2) = (s^(3/2) * q0*/q0) * (2 / q0^2) * |mean_V(x x dx/ds)|
                return float(np.linalg.norm(np.cross(xv, vv, axis=0).mean(axis=1)) * (2.0 * (s**1.5) * self.q0s / (q0**3)))

            # Check actual residual RMS radius at t_c under 1LPT full field (explains why O(q^4) violates local hoop!)
            x_1c = V_rel + s_c1 * d1_v
            out["boundary_r_rms_1lpt"].append(float(np.sqrt(np.mean(np.sum(x_1c**2, axis=0))) / q0))
            out["1lpt_full_cm"].append(sm(s_c1, x_1c, d1_v))
            out["2lpt_full_cm_2qxd2"].append(sm(s_c1, V_rel, 2.0 * s_c1 * d2_v))
            out["2lpt_full_cm_s1xd2"].append(sm(s_c1, s_c1 * d1_v, s_c1 * d2_v))
            # Exact quadratic 2LPT hoop cancellation at t_c2:
            tr_m2 = float(M2_0.trace() / 3.0)
            disc = (nu / 3.0) ** 2 + 4.0 * max(tr_m2, 1e-12)
            s_c2 = float((-(nu / 3.0) + np.sqrt(disc)) / (2.0 * max(tr_m2, 1e-12))) if tr_m2 > 0 else s_c1
            M1_can = (1.0 / s_c2) * np.eye(3) - s_c2 * M2_0
            d1_can = -M1_can @ V_rel
            out["s_c2_over_c1"].append(s_c2 / s_c1)
            out["2lpt_cancel_tc"].append(sm(s_c2, V_rel + s_c2 * d1_can + s_c2**2 * d2_q, d1_can + 2.0 * s_c2 * d2_q))
            out["2lpt_cancel_ta"].append(sm(0.5 * s_c2, V_rel + 0.5 * s_c2 * d1_can + 0.25 * s_c2**2 * d2_q, d1_can + s_c2 * d2_q))
        return out


# ----------------------------------------------------------------------
# 3. Bond-Myers (1996) / Eisenstein-Loeb (1995) Ellipsoidal Collapse ODE
# ----------------------------------------------------------------------
_GL_NODES, _GL_WEIGHTS = np.polynomial.legendre.leggauss(64)
_GL_PHI = 0.25 * np.pi * (_GL_NODES + 1.0)
_GL_W = 0.25 * np.pi * _GL_WEIGHTS
_GL_TAN = np.tan(_GL_PHI)
_GL_SEC2 = 1.0 / (np.cos(_GL_PHI) ** 2)


def alpha_ellip_vec(b):
    """Exact ellipsoid potential integrals alpha_i(b_1, b_2, b_3), sum(alpha_i) = 2."""
    b = np.maximum(np.asarray(b, float), 1e-8)
    det = b[0] * b[1] * b[2]
    b_sc = det ** (1.0 / 3.0)
    s = (b_sc * _GL_TAN) ** 2
    ds = 2.0 * (b_sc**2) * _GL_TAN * _GL_SEC2
    denom = np.sqrt((b[0] ** 2 + s) * (b[1] ** 2 + s) * (b[2] ** 2 + s))
    return np.array([det * np.sum(_GL_W * ds / ((b[i] ** 2 + s) * denom)) for i in range(3)])


def bond_myers_collapse(d_eig, rtol=1e-9, atol=1e-11, a_i=1e-4, a_max=8.0, stop_on_axis=0.0):
    """Integrate Bond-Myers (1996) EdS ellipsoidal collapse ODEs for linear tide eigenvalues d_eig.

    Linear initial condition at a_i: b_k(a) = 1 - a * d_k, db_k/dlna = -a * d_k.
    Returns dict with collapse scale factor a_c (when min(b) hits stop_on_axis+1e-4),
    axis ratios b(a_c), and turnaround scale factor a_ta (first axis with db/da = 0).
    """
    dv = np.asarray(d_eig, float)
    d_ext = dv - dv.sum() / 3.0

    def rhs(lna, y):
        b, v = y[:3], y[3:]
        b_s = np.maximum(b, 1e-7)
        det = b_s[0] * b_s[1] * b_s[2]
        delta = 1.0 / det - 1.0
        al = alpha_ellip_vec(b_s)
        a = np.exp(lna)
        acc = -1.5 * b_s * (1.0 / 3.0 + 0.5 * al * delta + a * d_ext) - 0.5 * v + 0.5 * b_s
        return np.concatenate([v, acc])

    def ev_coll(lna, y):
        return float(np.min(y[:3]) - max(stop_on_axis, 1e-4))
    ev_coll.terminal = True
    ev_coll.direction = -1

    def ev_ta(lna, y):
        # d(a*b)/dt = 0 <=> b + db/dlna = 0 on fastest-collapsing axis
        idx = int(np.argmin(y[:3]))
        return float(y[idx] + y[3 + idx])
    ev_ta.terminal = False
    ev_ta.direction = -1

    y0 = np.concatenate([1.0 - a_i * dv, -a_i * dv])
    sol = solve_ivp(rhs, (np.log(a_i), np.log(a_max)), y0,
                    method="RK45", rtol=rtol, atol=atol, events=[ev_coll, ev_ta])
    a_c = float(np.exp(sol.t_events[0][0])) if len(sol.t_events[0]) > 0 else np.inf
    b_c = sol.y_events[0][0][:3].tolist() if len(sol.t_events[0]) > 0 else [np.nan] * 3
    a_ta = float(np.exp(sol.t_events[1][0])) if len(sol.t_events[1]) > 0 else np.nan
    return {"a_c": a_c, "b_c": b_c, "a_ta": a_ta}
