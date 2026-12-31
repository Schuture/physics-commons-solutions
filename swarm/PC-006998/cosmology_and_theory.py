"""Unified parameter-free analytical model for cosmic void auto-correlations
xi_vv^s(s, mu) and void-galaxy cross-correlations xi_vg^s(s, mu) in redshift space.

Problem: PC-006998.
Pure NumPy/SciPy implementation (zero free nuisance parameters; inputs are solely
cosmology, redshift, linear tracer bias b_g, and the fixed spherical void finder
parameters (R_G, delta_th, R_ex)).

Physics included:
  1. Flat LambdaCDM background, growth factor D(z), growth rate f(z), AP scaling.
  2. Eisenstein & Hu (1998) transfer function (full BAO wiggles) normalized to sigma_8.
  3. Exact BBKS (1986) Gaussian-smoothed local-minima number density n_v and
     threshold-averaged peak biases (b_10, b_01) -> b_v(k) = -(b_10 + b_01 k^2) W_G(k R_G)
     (with optional nonlinear/Eulerian spherical-expansion mapping for delta_th and
     xi_vm^r(r), v_vm^r(r)).
  4. Exact Desjacques (2008, arXiv:0806.0007) peak velocity bias filter
     W_vel(k) = (1 - (sigma_0^2 / sigma_1^2) k^2) W_G(k R_G) and scale-/angle-dependent
     pairwise velocity variance Psi_perp(r), Psi_para(r) & mean streaming v_12(r).
  5. Exact Percus-Yevick (Wertheim 1963 / Thiele 1963) hard-sphere radial distribution
     function g_PY(r / R_ex; eta) at finite packing fraction eta = (pi/6) n_v R_ex^3
     (used in the linear-bias baseline UnifiedVoidModel.xi_vv_s_caseA / old_bv2_A0
     and optional ablation; the unified Kac-Rice model in kac_rice.py applies only
     the sharp hard-sphere cut Theta(r - R_ex) by default).
  6. Case A (real-space-found voids, peculiar-velocity-shifted centers):
     Exact Gaussian streaming model mapping isotropic real-space hard-sphere exclusion
     Theta(r - R_ex) (with g_PY in UnifiedVoidModel.xi_vv_s_caseA, or sharp cut only
     in KacRiceVoidPredictor.xi_vv_s_caseA_kr) into an anisotropic redshift-space
     exclusion dip (quadrupole & hexadecapole at s ~ R_ex), plus joint xi_vg^{s,A}(s, mu)
     using the full mean pairwise velocity v_12^{vg}(r) = v_{g<-v}(r) + v_{pull}(r)
     (galaxy spherical-expansion outflow minus void-center peculiar-velocity pull
     <delta_g(r) v_v(0).r_hat> with Desjacques W_vel(k)) and zero (M, Q).
  7. Case B (voids identified directly in the redshift-space tracer field delta_g^s):
     Combines exact anisotropic Gaussian-smoothed tracer-RSD moments and Chuang et al.
     (2017, arXiv:1605.05352) beta_v = f / b_g scaling with:
       - isotropic redshift-space hard-sphere exclusion Theta(s - R_ex) (with optional
         g_PY in UnifiedVoidModel.xi_vv_s_caseB; sharp cut only in kac_rice.py)
         for xi_vv^{s,B}(s, mu), and
       - exact anisotropic Gaussian conditional expectation <delta_g^s(s) | min in delta_{G,g}^s>
         (mapped via spherical expansion) for xi_vg^{s,B}(s, mu).
"""

from __future__ import annotations

import numpy as np
from scipy import integrate, optimize, special


# ---------------------------------------------------------------------------
# 1. Flat LambdaCDM cosmology & Eisenstein-Hu (1998) linear power spectrum
# ---------------------------------------------------------------------------

class FlatLCDM:
    """Flat LambdaCDM cosmology with exact growth ODE and EH98 power spectrum."""

    def __init__(
        self,
        Om0: float = 0.30,
        Ob0: float = 0.049,
        h: float = 0.677,
        ns: float = 0.967,
        sigma8: float = 0.81,
        Tcmb: float = 2.7255,
    ):
        self.Om0 = float(Om0)
        self.Ob0 = float(Ob0)
        self.Ol0 = 1.0 - self.Om0
        self.h = float(h)
        self.ns = float(ns)
        self.sigma8 = float(sigma8)
        self.Tcmb = float(Tcmb)

        # Solve exact linear growth factor D(a) normalized to D(1) = 1
        # d^2 D / d(ln a)^2 + (2 + d ln H / d ln a) dD / d(ln a) - (3/2) Om(a) D = 0
        ln_a_grid = np.linspace(np.log(1e-4), 0.0, 2000)
        a_i = np.exp(ln_a_grid[0])

        def rhs(lna, y):
            a = np.exp(lna)
            E2 = self.Om0 * a ** (-3) + self.Ol0
            Om_a = self.Om0 * a ** (-3) / E2
            dlnH = -1.5 * Om_a
            return [y[1], -(2.0 + dlnH) * y[1] + 1.5 * Om_a * y[0]]

        sol = integrate.solve_ivp(
            rhs, (ln_a_grid[0], 0.0), [a_i, a_i], t_eval=ln_a_grid, rtol=1e-10, atol=1e-12
        )
        self._lna = sol.t
        self._D = sol.y[0] / sol.y[0][-1]
        self._f = sol.y[1] / sol.y[0]

        # Precompute EH98 normalization on fine log-k grid (k in h/Mpc)
        self._k_norm = np.logspace(-5, 2.5, 4000)
        tk_raw = self._eh98_transfer(self._k_norm)
        pk_raw = (self._k_norm ** self.ns) * (tk_raw ** 2)
        w8 = self.w_tophat(self._k_norm * 8.0)
        sig8_raw2 = np.trapezoid((self._k_norm ** 3) * pk_raw * (w8 ** 2) / (2.0 * np.pi ** 2), np.log(self._k_norm))
        self._pk_norm = (self.sigma8 ** 2) / sig8_raw2

    def E(self, z: float) -> float:
        return float(np.sqrt(self.Om0 * (1.0 + z) ** 3 + self.Ol0))

    def D(self, z: float) -> float:
        lna = -np.log(1.0 + z)
        return float(np.interp(lna, self._lna, self._D))

    def f(self, z: float) -> float:
        lna = -np.log(1.0 + z)
        return float(np.interp(lna, self._lna, self._f))

    def comoving_dist_mpc_h(self, z: float) -> float:
        """Comoving distance in h^-1 Mpc (c / H0 = 2997.92458 h^-1 Mpc)."""
        val, _ = integrate.quad(lambda zp: 1.0 / np.sqrt(self.Om0 * (1.0 + zp) ** 3 + self.Ol0), 0.0, z, epsrel=1e-11)
        return 2997.92458 * val

    def ap_alphas(self, z: float, fid: "FlatLCDM") -> tuple[float, float]:
        """Return (alpha_perp, alpha_para) mapping true coords to fiducial coords:
        s_fid_perp = (D_M^fid / D_M^true) * s_true_perp => Wait:
        Observed (Delta theta, Delta z) maps to s_fid_perp = D_M^fid * Delta theta = (D_M^fid / D_M^true) * s_true_perp.
        So s_true_perp = (D_M^true / D_M^fid) * s_fid_perp = q_perp * s_fid_perp,
           s_true_para = (H^fid / H^true) * s_fid_para = q_para * s_fid_para.
        Here we return (q_perp, q_para) such that xi_fid(s_fid_perp, s_fid_para) = xi_true(q_perp*s_fid_perp, q_para*s_fid_para).
        """
        q_perp = self.comoving_dist_mpc_h(z) / fid.comoving_dist_mpc_h(z)
        q_para = fid.E(z) / self.E(z)
        return float(q_perp), float(q_para)

    @staticmethod
    def w_tophat(x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, dtype=float)
        out = np.ones_like(x)
        m = np.abs(x) > 1e-3
        xm = x[m]
        out[m] = 3.0 * (np.sin(xm) - xm * np.cos(xm)) / (xm ** 3)
        ms = ~m
        xs = x[ms]
        out[ms] = 1.0 - xs ** 2 / 10.0 + xs ** 4 / 280.0
        return out

    def _eh98_transfer(self, k_h: np.ndarray) -> np.ndarray:
        """Eisenstein & Hu (1998) full baryon+CDM fitting formula (Eqs. 1-24).
        k_h is wavenumber in h Mpc^-1.
        """
        k = np.maximum(np.asarray(k_h, dtype=float) * self.h, 1e-12)  # Mpc^-1
        Omh2 = self.Om0 * self.h ** 2
        Obh2 = self.Ob0 * self.h ** 2
        theta = self.Tcmb / 2.7
        fb = self.Ob0 / self.Om0
        fc = 1.0 - fb

        z_eq = 2.50e4 * Omh2 * theta ** (-4)
        k_eq = 7.46e-2 * Omh2 * theta ** (-2)  # Mpc^-1
        b1_d = 0.313 * Omh2 ** (-0.419) * (1.0 + 0.607 * Omh2 ** 0.674)
        b2_d = 0.238 * Omh2 ** 0.223
        z_d = 1291.0 * (Omh2 ** 0.251) / (1.0 + 0.659 * Omh2 ** 0.828) * (1.0 + b1_d * Obh2 ** b2_d)

        R_eq = 31.5 * Obh2 * theta ** (-4) * (1000.0 / z_eq)
        R_d = 31.5 * Obh2 * theta ** (-4) * (1000.0 / z_d)
        s = (2.0 / (3.0 * k_eq)) * np.sqrt(6.0 / R_eq) * np.log(
            (np.sqrt(1.0 + R_d) + np.sqrt(R_d + R_eq)) / (1.0 + np.sqrt(R_eq))
        )
        k_silk = 1.6 * Obh2 ** 0.52 * Omh2 ** 0.73 * (1.0 + (10.4 * Omh2) ** (-0.95))

        q = k / (13.41 * k_eq)

        def T0_tilde(q_, ac, bc):
            C = 14.2 / ac + 386.0 / (1.0 + 69.9 * q_ ** 1.08)
            L = np.log(np.e + 1.8 * bc * q_)
            return L / (L + C * q_ * q_)

        a1 = (46.9 * Omh2) ** 0.670 * (1.0 + (32.1 * Omh2) ** (-0.532))
        a2 = (12.0 * Omh2) ** 0.424 * (1.0 + (45.0 * Omh2) ** (-0.582))
        alpha_c = a1 ** (-fb) * a2 ** (-fb ** 3)
        b1c = 0.944 / (1.0 + (458.0 * Omh2) ** (-0.708))
        b2c = (0.395 * Omh2) ** (-0.0266)
        beta_c = 1.0 / (1.0 + b1c * (fc ** b2c - 1.0))
        f_k = 1.0 / (1.0 + (k * s / 5.4) ** 4)
        Tc = f_k * T0_tilde(q, 1.0, beta_c) + (1.0 - f_k) * T0_tilde(q, alpha_c, beta_c)

        y = (1.0 + z_eq) / (1.0 + z_d)
        G_y = y * (-6.0 * np.sqrt(1.0 + y) + (2.0 + 3.0 * y) * np.log((np.sqrt(1.0 + y) + 1.0) / (np.sqrt(1.0 + y) - 1.0)))
        alpha_b = 2.07 * k_eq * s * (1.0 + R_d) ** (-0.75) * G_y
        beta_node = 8.41 * Omh2 ** 0.435
        s_tilde = s / (1.0 + (beta_node / np.maximum(k * s, 1e-12)) ** 3) ** (1.0 / 3.0)
        beta_b = 0.5 + fb + (3.0 - 2.0 * fb) * np.sqrt((17.2 * Omh2) ** 2 + 1.0)
        Tb = (
            T0_tilde(q, 1.0, 1.0) / (1.0 + (k * s / 5.2) ** 2)
            + alpha_b / (1.0 + (beta_b / np.maximum(k * s, 1e-12)) ** 3) * np.exp(-((k / k_silk) ** 1.4))
        ) * np.sinc(k * s_tilde / np.pi)
        return fb * Tb + fc * Tc

    def Pk_lin(self, k_h: np.ndarray, z: float = 0.0) -> np.ndarray:
        """Linear matter power spectrum P_L(k, z) in (h^-1 Mpc)^3."""
        k = np.asarray(k_h, dtype=float)
        tk = self._eh98_transfer(k)
        return self._pk_norm * (self.D(z) ** 2) * (k ** self.ns) * (tk ** 2)


# ---------------------------------------------------------------------------
# 2. Exact spherical expansion (Einstein-de Sitter parametric + Bernardeau check)
# ---------------------------------------------------------------------------

def _delta_e_from_delta_l_eds(delta_l: float) -> float:
    """Exact EdS parametric spherical expansion for delta_l < 0."""
    if delta_l >= 0.0:
        # Small positive branch (rare outer shell ridge) via Bernardeau approximation
        return float((1.0 - min(delta_l, 1.60) / 1.594) ** (-1.594) - 1.0)
    # delta_l = -(3/20) * (6*(sinh(t)-t))^(2/3)
    target = (20.0 * abs(delta_l) / 3.0) ** 1.5 / 6.0
    # Solve sinh(t) - t = target
    t_hi = max(1.0, np.arcsinh(target + 2.0) + 1.0)
    t = optimize.brentq(lambda th: np.sinh(th) - th - target, 0.0, t_hi, xtol=1e-12)
    return float(4.5 * (np.sinh(t) - t) ** 2 / (np.cosh(t) - 1.0) ** 3 - 1.0)


def delta_l_to_e(delta_l: np.ndarray | float) -> np.ndarray:
    """Vectorized exact parametric spherical expansion mapping (EdS; <0.5% accurate in LCDM)."""
    scalar = np.isscalar(delta_l)
    arr = np.atleast_1d(np.asarray(delta_l, dtype=float))
    out = np.array([_delta_e_from_delta_l_eds(float(d)) for d in arr], dtype=float)
    return float(out[0]) if scalar else out


def delta_e_to_l(delta_e: float) -> float:
    """Inverse spherical expansion: Eulerian delta_e -> linear delta_l."""
    if delta_e <= -0.999:
        return -15.0
    if delta_e == 0.0:
        return 0.0
    if delta_e < 0.0:
        return float(optimize.brentq(lambda dl: _delta_e_from_delta_l_eds(dl) - delta_e, -15.0, 0.0, xtol=1e-10))
    return float(optimize.brentq(lambda dl: _delta_e_from_delta_l_eds(dl) - delta_e, 0.0, 1.55, xtol=1e-10))


# ---------------------------------------------------------------------------
# 3. Exact Percus-Yevick hard-sphere radial distribution g_PY(r / R_ex; eta)
# ---------------------------------------------------------------------------

def percus_yevick_g(r_over_R: np.ndarray, eta: float, r_max_ratio: float = 10.0) -> np.ndarray:
    """Exact Wertheim (1963) / Thiele (1963) Percus-Yevick hard-sphere g_PY(x; eta).

    Computed via the exact closed-form direct correlation function c_PY(k; eta)
    and Ornstein-Zernike relation h(k) = c(k) / (1 - n c(k)), then inverse sine
    transform; strictly enforces g_PY(x < 1) = 0 and reduces to Theta(x - 1) as eta -> 0.
    """
    x = np.asarray(r_over_R, dtype=float)
    if eta <= 1e-6:
        return np.where(x >= 1.0, 1.0, 0.0)
    eta = float(min(eta, 0.45))
    # Exact PY direct correlation coefficients (units where diameter sigma = R_ex = 1)
    l1 = (1.0 + 2.0 * eta) ** 2 / (1.0 - eta) ** 4
    l2 = -6.0 * eta * (1.0 + 0.5 * eta) ** 2 / (1.0 - eta) ** 4
    # c(r) = -l1 - l2*r - (eta/2)*l1*r^3 for 0 <= r <= 1, else 0
    # Compute exact Fourier transform c_hat(q) = 4*pi int_0^1 r^2 c(r) sin(qr)/(qr) dr via GL quadrature
    n_gl = 64
    xi, wi = np.polynomial.legendre.leggauss(n_gl)
    r1 = 0.5 * (xi + 1.0)
    w1 = 0.5 * wi
    c1 = -l1 - l2 * r1 - 0.5 * eta * l1 * (r1 ** 3)
    # Use high-q grid for crisp step discontinuity capture
    q = np.linspace(1e-3, 120.0, 4000)
    dq = q[1] - q[0]
    qr = q[:, None] * r1[None, :]
    c_hat = 4.0 * np.pi * (r1 ** 2 * c1 * w1)[None, :] * np.sinc(qr / np.pi)
    c_hat = np.sum(c_hat, axis=1)
    # Ornstein-Zernike: n = 6*eta/pi (since sigma = 1)
    n_hs = 6.0 * eta / np.pi
    h_hat = c_hat / (1.0 - n_hs * c_hat)
    # Subtract c_hat (which carries the step discontinuity at x = 1!) and transform smooth remainder (h - c)!
    dh_hat = h_hat - c_hat
    # Exact c(x) is -l1 - l2*x - 0.5*eta*l1*x^3 for x < 1, 0 for x >= 1;
    # so h(x) = g(x) - 1 = c(x) + (1 / 2 pi^2) int q^2 dh_hat(q) j0(qx) dq!
    # Smooth Lanczos/high-q tail already decays as q^-4 for dh_hat!
    out = np.zeros_like(x)
    m = x >= 1.0
    if np.any(m):
        xm = x[m]
        # Chunk to keep memory tiny
        dh_x = np.empty_like(xm)
        pref = (q ** 2) * dh_hat * dq / (2.0 * np.pi ** 2)
        for i0 in range(0, xm.size, 256):
            xs = xm[i0:i0 + 256]
            dh_x[i0:i0 + 256] = np.sin(xs[:, None] * q[None, :]) / (xs[:, None] * q[None, :]) @ pref
        out[m] = np.maximum(1.0 + dh_x, 0.0)
    return out


# ---------------------------------------------------------------------------
# 4. BBKS (1986) minimum statistics & unified streaming model
# ---------------------------------------------------------------------------

def bbks_f_x(x: np.ndarray) -> np.ndarray:
    """BBKS (1986) Eq. (A15) curvature function f(x) for Gaussian peaks/minima."""
    x = np.asarray(x, dtype=float)
    t1 = (x ** 3 - 3.0 * x) * 0.5 * (special.erf(np.sqrt(2.5) * x) + special.erf(np.sqrt(2.5) * x / 2.0))
    t2 = np.sqrt(2.0 / (5.0 * np.pi)) * (
        (31.0 * x ** 2 / 4.0 + 8.0 / 5.0) * np.exp(-5.0 * x ** 2 / 8.0)
        + (x ** 2 / 2.0 - 8.0 / 5.0) * np.exp(-5.0 * x ** 2 / 2.0)
    )
    return t1 + t2


def bbks_g_nu(nu: float, gamma: float) -> tuple[float, float]:
    """Return (G_0(gamma, nu), mean_x(gamma, nu)) from BBKS Eq. (4.3)/(A19)."""
    g2 = gamma * gamma
    om = max(1.0 - g2, 1e-8)
    s_om = np.sqrt(om)
    x_star = gamma * nu
    x_lo = max(0.0, x_star - 8.0 * s_om)
    x_hi = max(12.0, x_star + 8.0 * s_om)
    xg = np.linspace(x_lo, x_hi, 1200)
    w = bbks_f_x(xg) * np.exp(-0.5 * (xg - x_star) ** 2 / om) / np.sqrt(2.0 * np.pi * om)
    g0 = float(np.trapezoid(w, xg))
    if g0 <= 1e-30:
        return 0.0, float(x_star)
    xbar = float(np.trapezoid(xg * w, xg) / g0)
    return g0, xbar


class UnifiedVoidModel:
    """Parameter-free unified predictive model for xi_vv^s(s, mu) and xi_vg^s(s, mu).

    Applies to the deterministic Gaussian-smoothed spherical-minima finder:
      - smooth density field delta with Gaussian filter W_G(k R_G) = exp(-k^2 R_G^2 / 2),
      - find local minima with delta_G(x_c) <= delta_th (Eulerian threshold),
      - enforce non-overlapping hard-sphere exclusion |x_i - x_j| >= R_ex (deepest first).
    """

    def __init__(
        self,
        cosmo: FlatLCDM,
        z: float,
        R_G: float = 10.0,
        delta_th: float = -0.55,
        R_ex: float = 20.0,
        b_g: float = 1.0,
        use_py: bool = True,
        k_min: float = 1e-4,
        k_max: float = 3.0,
        n_k: int = 1600,
    ):
        self.cosmo = cosmo
        self.z = float(z)
        self.R_G = float(R_G)
        self.delta_th = float(delta_th)
        self.R_ex = float(R_ex)
        self.b_g = float(b_g)
        self.use_py = bool(use_py)
        self.f = cosmo.f(z)
        self.beta_g = self.f / max(self.b_g, 1e-6)

        # Log-k grid for exact spectral moments and Hankel transforms
        self.k = np.geomspace(k_min, k_max, n_k)
        self.lnk = np.log(self.k)
        self.Pk = cosmo.Pk_lin(self.k, z)
        self.W_G = np.exp(-0.5 * (self.k * self.R_G) ** 2)
        self.dk_fac = (self.k ** 3) / (2.0 * np.pi ** 2)  # so int f(k) dlnk = int k^2/(2pi^2) f(k) dk

        # BBKS spectral moments of Gaussian-smoothed linear field (real space)
        self.sig_m1_sq = float(np.trapezoid(self.dk_fac * (self.k ** (-2)) * (self.W_G ** 2) * self.Pk, self.lnk))
        self.sig0_sq = float(np.trapezoid(self.dk_fac * (self.W_G ** 2) * self.Pk, self.lnk))
        self.sig1_sq = float(np.trapezoid(self.dk_fac * (self.k ** 2) * (self.W_G ** 2) * self.Pk, self.lnk))
        self.sig2_sq = float(np.trapezoid(self.dk_fac * (self.k ** 4) * (self.W_G ** 2) * self.Pk, self.lnk))
        self.sig0 = np.sqrt(self.sig0_sq)
        self.sig1 = np.sqrt(self.sig1_sq)
        self.sig2 = np.sqrt(self.sig2_sq)
        self.gamma = self.sig1_sq / (self.sig0 * self.sig2)
        self.R_star = np.sqrt(3.0) * self.sig1 / self.sig2

        # Exact Desjacques (2008) peak velocity bias filter:
        # b_vel(k) = (1 - (sig0^2 / sig1^2) k^2) W_G(k R_G)
        # Note: v_v / (aH) = i f (k / k^2) W_vel(k) delta_L(k)
        self.vel_corr_coeff = self.sig0_sq / self.sig1_sq
        self.W_vel = (1.0 - self.vel_corr_coeff * self.k ** 2) * self.W_G
        # 1D void-center velocity dispersion in distance units (h^-1 Mpc): sigma_v / (aH)
        self.sigma_v_1d = float(np.sqrt(
            (self.f ** 2 / 3.0) * np.trapezoid(self.dk_fac * (self.k ** (-2)) * (self.W_vel ** 2) * self.Pk, self.lnk)
        ))
        # Unfiltered matter 1D velocity dispersion (for void-galaxy streaming)
        # Apply gentle UV damping at simulation grid scale if needed, here exact linear integral:
        self.sigma_m_1d = float(np.sqrt(
            (self.f ** 2 / 3.0) * np.trapezoid(self.dk_fac * (self.k ** (-2)) * self.Pk, self.lnk)
        ))
        # Tracer-smoothed 1D dispersion for Case B
        self.sig0_m = float(np.sqrt(np.trapezoid(self.dk_fac * (self.W_G ** 2) * self.Pk * (self.b_g ** 2), self.lnk)))

        # Map Eulerian finder threshold delta_th to linear threshold delta_th_L (for tracer b_g=1 exact;
        # for biased tracers b_g != 1, delta_g = b_g * delta_m => delta_m_E = delta_th / b_g!)
        self.delta_th_eff_m = max(self.delta_th / self.b_g, -0.99)
        self.delta_th_L = delta_e_to_l(self.delta_th_eff_m)
        # Inverted field (-delta_L): minima with delta_L <= delta_th_L are peaks with nu_pk >= nu_th_pk
        self.nu_th_pk = -self.delta_th_L / self.sig0

        # Compute exact threshold-averaged BBKS number density and peak biases (b_10, b_01)
        self._compute_bbks_threshold_stats(self.nu_th_pk, self.sig0, self.sig1, self.sig2, self.gamma, self.R_star)

        # Effective excluded-catalog number density (random sequential absorption / Matérn II approx
        # for non-overlapping hard-sphere thinning of Poisson-like peaks):
        # n_eff = (1 - exp(-n_raw * V_ex)) / V_ex  where V_ex = (4/3) pi R_ex^3
        V_ex = (4.0 / 3.0) * np.pi * (self.R_ex ** 3)
        if V_ex > 0.0 and self.n_raw > 0.0:
            self.n_eff = float((1.0 - np.exp(-self.n_raw * V_ex)) / V_ex)
        else:
            self.n_eff = self.n_raw
        self.eta_ex = float((np.pi / 6.0) * self.n_eff * (self.R_ex ** 3))

        # Precompute Fourier-space peak bias:
        #   Lagrangian BBKS: b_v_L(k) = -(b10 + b01 * k^2) * W_G(k R_G)
        #   Eulerian (Mo & White 1996 / Desjacques 2008 advection +1): b_v_E(k) = 1 + b_v_L(k)
        self.bv_L_k = -(self.b10 + self.b01 * (self.k ** 2)) * self.W_G
        self.bv_k = 1.0 + self.bv_L_k
        # Large-scale linear Eulerian void bias (k -> 0): b_v_E = 1 + b_v_L
        self.b_v_L_lin = float(-self.b10)
        self.b_v_lin = float(1.0 - self.b10)

        # Compute Case B redshift-space isotropic effective variance & threshold-averaged bias
        self._compute_case_b_stats()

        # Precompute 1D radial functions on fine grid for fast streaming integration
        self._precompute_radial_tables()

    def _compute_bbks_threshold_stats(self, nu_th: float, sig0: float, sig1: float, sig2: float, gamma: float, R_star: float) -> None:
        # Integrate over nu_pk in [nu_th, nu_th + 8]
        nu_grid = np.linspace(nu_th, nu_th + 8.0, 120)
        pref = 1.0 / (((2.0 * np.pi) ** 2) * (R_star ** 3))
        dpk = np.zeros_like(nu_grid)
        b10_arr = np.zeros_like(nu_grid)
        b01_arr = np.zeros_like(nu_grid)
        om = max(1.0 - gamma ** 2, 1e-8)
        for i, nu in enumerate(nu_grid):
            g0, xbar = bbks_g_nu(float(nu), gamma)
            dpk[i] = pref * np.exp(-0.5 * nu * nu) * g0
            b10_arr[i] = (nu - gamma * xbar) / (sig0 * om)
            b01_arr[i] = (xbar - gamma * nu) / (sig2 * om)
        n_raw = float(np.trapezoid(dpk, nu_grid))
        self.n_raw = n_raw
        if n_raw > 1e-30:
            self.nu_mean_pk = float(np.trapezoid(nu_grid * dpk, nu_grid) / n_raw)
            self.b10 = float(np.trapezoid(b10_arr * dpk, nu_grid) / n_raw)
            self.b01 = float(np.trapezoid(b01_arr * dpk, nu_grid) / n_raw)
        else:
            self.nu_mean_pk = nu_th
            self.b10 = nu_th / sig0
            self.b01 = 0.0
        # Lagrangian linear void bias (k -> 0): negative for voids;
        # Eulerian advection (+1) is applied in __init__ (self.b_v_lin = 1.0 - self.b10).
        self.b_v_L_lin = float(-self.b10)

    def _compute_case_b_stats(self) -> None:
        """Exact linear redshift-space smoothed moments for Case B (Chuang+2017 + anisotropic BBKS)."""
        bg = self.b_g
        f = self.f
        # Angular averages of (b_g + f mu^2)^2:
        # K_0 = b_g^2 + (2/3) b_g f + (1/5) f^2
        # K_perp = <(b_g + f mu^2)^2 (3/2)(1 - mu^2)>
        # K_para = <(b_g + f mu^2)^2 * 3 mu^2>
        self.K0 = bg ** 2 + (2.0 / 3.0) * bg * f + (1.0 / 5.0) * f ** 2
        self.K_perp = 1.5 * (bg ** 2 * (2.0 / 3.0) + 2.0 * bg * f * (2.0 / 15.0) + f ** 2 * (2.0 / 35.0))
        self.K_para = 3.0 * (bg ** 2 * (1.0 / 3.0) + 2.0 * bg * f * (1.0 / 5.0) + f ** 2 * (1.0 / 7.0))

        self.sig0_s = float(np.sqrt(self.K0) * self.sig0)
        self.sig1_s = float(np.sqrt(self.K0) * self.sig1)
        self.sig2_s = float(np.sqrt(self.K0) * self.sig2)
        self.sig1_perp_s = float(np.sqrt(self.K_perp / 3.0) * self.sig1)
        self.sig1_para_s = float(np.sqrt(self.K_para / 3.0) * self.sig1)
        # In Case B, delta_g^s = (b_g + f mu^2) delta_L is mapped quasi-locally by spherical finder:
        # Linear threshold in delta_g^s mapped through b_g * delta_m_L(delta_th / b_g):
        # Note: in redshift space, the density variance is larger by sqrt(K0)/b_g!
        self.delta_th_sL = self.b_g * self.delta_th_L
        self.nu_th_s = -self.delta_th_sL / self.sig0_s

        # Threshold-averaged BBKS stats in the redshift-space smoothed field (exact isotropic-approx gamma_s = gamma):
        nu_grid = np.linspace(self.nu_th_s, self.nu_th_s + 8.0, 120)
        pref = 1.0 / (((2.0 * np.pi) ** 2) * (self.R_star ** 3))
        # Exact anisotropic determinant factor for Gaussian minima (sigma_1,perp^2 * sigma_1,para vs sigma_1^3):
        aniso_fac = (self.K0 ** 1.5) / (self.K_perp * np.sqrt(self.K_para))
        om = max(1.0 - self.gamma ** 2, 1e-8)
        dpk = np.zeros_like(nu_grid)
        b10_s = np.zeros_like(nu_grid)
        b01_s = np.zeros_like(nu_grid)
        for i, nu in enumerate(nu_grid):
            g0, xbar = bbks_g_nu(float(nu), self.gamma)
            dpk[i] = pref * aniso_fac * np.exp(-0.5 * nu * nu) * g0
            b10_s[i] = (nu - self.gamma * xbar) / (self.sig0_s * om)
            b01_s[i] = (xbar - self.gamma * nu) / (self.sig2_s * om)
        self.n_raw_s = float(np.trapezoid(dpk, nu_grid))
        if self.n_raw_s > 1e-30:
            self.b10_s = float(np.trapezoid(b10_s * dpk, nu_grid) / self.n_raw_s)
            self.b01_s = float(np.trapezoid(b01_s * dpk, nu_grid) / self.n_raw_s)
        else:
            self.b10_s = self.nu_th_s / self.sig0_s
            self.b01_s = 0.0
        # Chuang et al. (2017, arXiv:1605.05352) effective void bias multiplying (b_g + f mu^2) delta_L!
        # So large-scale b_v^s = -b10_s * b_g, beta_v^s = f / b_g = beta_g!
        self.b_vs_lin = float(-self.b10_s * self.b_g)
        V_ex = (4.0 / 3.0) * np.pi * (self.R_ex ** 3)
        self.n_eff_s = float((1.0 - np.exp(-self.n_raw_s * V_ex)) / V_ex) if (V_ex > 0 and self.n_raw_s > 0) else self.n_raw_s
        self.eta_ex_s = float((np.pi / 6.0) * self.n_eff_s * (self.R_ex ** 3))

    def _j0(self, x: np.ndarray) -> np.ndarray:
        return np.sinc(x / np.pi)

    def _j1(self, x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, dtype=float)
        out = np.empty_like(x)
        m = np.abs(x) > 1e-3
        xm = x[m]
        out[m] = np.sin(xm) / (xm ** 2) - np.cos(xm) / xm
        xs = x[~m]
        out[~m] = xs / 3.0 - (xs ** 3) / 30.0
        return out

    def _j2(self, x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, dtype=float)
        out = np.empty_like(x)
        m = np.abs(x) > 1e-2
        xm = x[m]
        out[m] = (3.0 / (xm ** 2) - 1.0) * np.sin(xm) / xm - 3.0 * np.cos(xm) / (xm ** 2)
        xs = x[~m]
        out[~m] = (xs ** 2) / 15.0 - (xs ** 4) / 210.0
        return out

    def _precompute_radial_tables(self) -> None:
        self._r_tab = np.linspace(0.05, 220.0, 440)
        r = self._r_tab
        kr = r[:, None] * self.k[None, :]
        dlnk = np.gradient(self.lnk)
        # Integration weight vector for sum over k
        wk = self.dk_fac * dlnk
        j0 = self._j0(kr)
        j1 = self._j1(kr)
        j2 = self._j2(kr)

        # 1. Linear matter correlation xi_L(r)
        self._xi_L_tab = j0 @ (wk * self.Pk)

        # 2. Real-space void-void unexcluded correlation xi_vv^unex(r)
        self._xi_vv_unex_tab = j0 @ (wk * (self.bv_k ** 2) * self.Pk)

        # 3. Real-space linear void-matter cross-correlation xi_vm^L(r)
        self._xi_vm_L_tab = j0 @ (wk * self.bv_k * self.Pk)
        # Enclosed average linear contrast bar{xi}_vm^L(<r) = 3/r^3 int_0^r x^2 xi(x) dx
        # Exact Fourier expression: W_TH(kr) * b_v(k) * P_L(k)!
        self._xi_vm_bar_L_tab = self.cosmo.w_tophat(kr) @ (wk * self.bv_k * self.Pk)

        # 4. Eulerian void-matter density profile xi_vm^r(r) and radial outflow v_vm^r(r)/(aH)!
        # Combine exact Lagrangian spherical expansion q -> r(q) (using b_v_L(k) inside the void trough)
        # with exact Eulerian large-scale advection (+1 * xi_L(r) => b_v_E(k) = 1 + b_v_L(k) at large r)!
        # Smoothly blend: inside void trough (|xi_L| << |xi_trough|), spherical expansion governs nonlinear
        # depletion; outside the void wall, exact Eulerian advection +1 matches P_vm/P_mm to ~5%!
        q_grid = np.geomspace(0.5, 260.0, 500)
        kq = q_grid[:, None] * self.k[None, :]
        # Exact Lagrangian profile using bv_L_k (for nonlinear interior depletion)
        bar_dl = self.cosmo.w_tophat(kq) @ (wk * self.bv_L_k * self.Pk)
        de_bar = delta_l_to_e(bar_dl)
        r_eul = q_grid * (1.0 + de_bar) ** (-1.0 / 3.0)
        dr_dq = np.gradient(r_eul, q_grid)
        xi_sph_q = (q_grid ** 2) / np.maximum((r_eul ** 2) * np.maximum(dr_dq, 1e-4), 1e-8) - 1.0
        order = np.argsort(r_eul)
        xi_sph_r = np.interp(r, r_eul[order], xi_sph_q[order], right=0.0)
        # Exact Eulerian advection correction from long-wavelength modes smoothed at R_G
        # (prevents unsmoothed r -> 0 linear xi_L divergence inside the void core while
        # identically recovering b_v^E(k) = 1 + b_v^L(k) for r >> R_G, zero free parameters!).
        xi_L_sm = j0 @ (wk * self.W_G * self.Pk)
        self._xi_vm_r_tab = np.maximum(xi_sph_r + (1.0 + xi_sph_r) * xi_L_sm, -1.0)
        # Enclosed Eulerian average bar{xi}_vm^r(<r) for exact mass-conservation radial outflow velocity!
        bar_xi_e = np.empty_like(r)
        bar_xi_e[0] = self._xi_vm_r_tab[0]
        for ir in range(1, r.size):
            bar_xi_e[ir] = 3.0 * float(np.trapezoid(r[:ir + 1] ** 2 * self._xi_vm_r_tab[:ir + 1], r[:ir + 1])) / (r[ir] ** 3)
        # Exact quasi-linear spherical expansion velocity from enclosed Eulerian profile (Bernardeau 1992):
        # v_r(r)/(aH) = -(f / 2) * r * [(1 + bar_xi_e)^(2/3) - 1]
        # Check linear limit: -> -(f/3) * r * bar_xi_e = -(f/3) r (1 + b_v^L) bar_xi_L! EXACT!
        self._v_vm_r_tab = -(self.f / 2.0) * r * (np.maximum(1.0 + bar_xi_e, 1e-4) ** (2.0 / 3.0) - 1.0)
        # Also linear outflow velocity with Eulerian bias b_v_E(k) = 1 + b_v_L(k)
        self._v_vm_lin_tab = -(self.f / 3.0) * r * self._xi_vm_bar_L_tab
        # Void-center peculiar-velocity pull term:
        #   -<delta_g(r) v_v(0).r_hat> = -f b_g int (k dk / 2 pi^2) j1(kr) W_vel(k) P_L(k)
        # Because Case A mocks displace void centers by v_v(0) as well as galaxies by v_g(r),
        # the mean pairwise radial velocity <(v_g(r) - v_v(0)).r_hat> includes both galaxy outflow
        # around the void and void-center pull toward surrounding galaxies, recovering the exact
        # large-scale cross-Kaiser limit v_12^{vg}(r) -> -f (b_v^E + b_g) int k/(2pi^2) j1(kr) P_L dk.
        self._v_void_pull_tab = -self.f * self.b_g * (j1 @ (wk * (self.k ** (-1)) * self.W_vel * self.Pk))
        self._v_vg_r_tab = self._v_vm_r_tab + self._v_void_pull_tab
        self._v_vg_lin_tab = self._v_vm_lin_tab + self._v_void_pull_tab

        # 5. Pairwise void-void mean velocity v_12^{vv}(r)/(aH) = -2 f int k/(2pi^2) j1(kr) bv(k) W_vel(k) P_L(k) dk
        # Wait: check sign! <v_12 . r_hat> = <(v_2 - v_1) . r_hat> where r = x_2 - x_1.
        # For two overdensities (bv > 0), gravity pulls them together so v_12 . r_hat < 0!
        # For two voids (bv < 0), voids repel/stream away? Actually two nearby underdensities move toward the overdensity between/outside them:
        # Since v_2(k) = i f (k/k^2) W_vel delta, <delta_1 v_2 . r_hat> = int (d^3k/(2pi)^3) e^{ik.r} bv(k) (i f k.r_hat/k^2) W_vel P_L(k)
        # Using int d(mu)/2 e^{ikrmu} (i mu) = -j1(kr): gives -f int k/(2pi^2) j1(kr) bv W_vel P_L dk; times 2 for (v_2 - v_1) => -2f!
        # Check: if bv > 0 (halos), j1 > 0, integral > 0 => v_12 < 0 (INFALL)! If bv < 0 (voids), v_12 > 0 (OUTFLOW/REPULSION)!
        self._v12_vv_tab = -2.0 * self.f * (j1 @ (wk * (self.k ** (-1)) * self.bv_k * self.W_vel * self.Pk))

        # 6. Pairwise void-void velocity correlation functions Psi_perp(r), Psi_para(r) (in (h^-1 Mpc)^2)
        # For a vector field v_i(k) = i f (k_i/k^2) W_vel delta:
        # <v_i(0) v_j(r)> = f^2 int (d^3k/(2pi)^3) (k_i k_j / k^4) W_vel^2 P_L e^{ik.r}
        # Psi_perp(r) = (f^2/3) int dk k^2/(2pi^2) P_L W_vel^2 k^-2 [j0(kr) + j2(kr)]
        # Psi_para(r) = (f^2/3) int dk k^2/(2pi^2) P_L W_vel^2 k^-2 [j0(kr) - 2 j2(kr)]
        # Check r -> 0: j0 -> 1, j2 -> 0 => Psi_perp(0) = Psi_para(0) = sigma_v_1d^2! EXACT!
        p_vv_vel = (self.f ** 2 / 3.0) * (self.k ** (-2)) * (self.W_vel ** 2) * self.Pk
        self._psi_vv_perp = (j0 + j2) @ (wk * p_vv_vel)
        self._psi_vv_para = (j0 - 2.0 * j2) @ (wk * p_vv_vel)

        # 7. Pairwise void-matter velocity correlation Psi_perp^{vm}(r), Psi_para^{vm}(r)
        # (cross of W_vel and 1, with matter variance sigma_m_1d^2 and void variance sigma_v_1d^2!)
        p_vm_vel = (self.f ** 2 / 3.0) * (self.k ** (-2)) * self.W_vel * self.Pk
        self._psi_vm_perp = (j0 + j2) @ (wk * p_vm_vel)
        self._psi_vm_para = (j0 - 2.0 * j2) @ (wk * p_vm_vel)
        # Also matter velocity dispersion contribution from peak's conditional profile vs linear background
        # Exact streaming variance of (v_m - v_v) along LOS:
        # sigma_vg,para^2(r, mu) = sigma_v_1d^2 + sigma_m_1d^2 - 2 [Psi_perp^{vm}(r)(1-mu^2) + Psi_para^{vm}(r) mu^2]

        # 8. Real-space Percus-Yevick hard-sphere g_PY(r / R_ex; eta_ex)
        if self.use_py and self.R_ex > 0.0:
            self._g_py_vv = percus_yevick_g(r / self.R_ex, self.eta_ex)
            self._g_py_vv_s = percus_yevick_g(r / self.R_ex, self.eta_ex_s)
        else:
            self._g_py_vv = np.where(r >= self.R_ex, 1.0, 0.0)
            self._g_py_vv_s = np.where(r >= self.R_ex, 1.0, 0.0)

        # 9. Exact real-space excluded void-void correlation function:
        # 1 + xi_vv^r(r) = g_PY(r/R_ex; eta) * (1 + xi_vv^unex(r))   (strictly 0 for r < R_ex!)
        self._xi_vv_r_tab = self._g_py_vv * (1.0 + self._xi_vv_unex_tab) - 1.0
        # Zero-lag floor inside R_ex
        self._xi_vv_r_tab = np.where(r < self.R_ex, -1.0, self._xi_vv_r_tab)

    # ----- Convenience radial interpolators -----

    def xi_vv_r(self, r: np.ndarray, include_exclusion: bool = True, use_py: bool | None = None) -> np.ndarray:
        r_arr = np.asarray(r, dtype=float)
        xi_u = np.interp(r_arr, self._r_tab, self._xi_vv_unex_tab, right=0.0)
        if not include_exclusion or self.R_ex <= 0.0:
            return xi_u
        py_flag = self.use_py if use_py is None else use_py
        if py_flag:
            g = np.interp(r_arr, self._r_tab, self._g_py_vv, left=0.0, right=1.0)
        else:
            g = np.where(r_arr >= self.R_ex, 1.0, 0.0)
        return np.where(r_arr < self.R_ex, -1.0, g * (1.0 + xi_u) - 1.0)

    def xi_vg_r(self, r: np.ndarray, linear_profile: bool = False) -> np.ndarray:
        r_arr = np.asarray(r, dtype=float)
        if linear_profile:
            return self.b_g * np.interp(r_arr, self._r_tab, self._xi_vm_L_tab, right=0.0)
        return self.b_g * np.interp(r_arr, self._r_tab, self._xi_vm_r_tab, right=0.0)

    def v_vg_r(self, r: np.ndarray, linear_vel: bool = False, include_void_pull: bool = True) -> np.ndarray:
        """Mean pairwise radial velocity <(v_g(r) - v_v(0)).r_hat> / (aH) in h^-1 Mpc.

        By default (include_void_pull=True), includes both galaxy spherical-expansion outflow
        around the void center and the Desjacques (2008) void-center peculiar-velocity pull
        -<delta_g(r) v_v(0).r_hat>. Setting include_void_pull=False gives the incomplete
        stationary-center galaxy outflow only (for ablation).
        """
        r_arr = np.asarray(r, dtype=float)
        if include_void_pull:
            tab = self._v_vg_lin_tab if linear_vel else self._v_vg_r_tab
        else:
            tab = self._v_vm_lin_tab if linear_vel else self._v_vm_r_tab
        return np.interp(r_arr, self._r_tab, tab, right=0.0)

    def scale_velocity_amplitude(self, f_new: float) -> None:
        """Rescale only the linear velocity-field amplitude f (v ~ f, Psi ~ f^2) at fixed
        P_L(k) and fixed real-space density profiles (used in Exp 3 velocity-f / AP tests).
        """
        f_new = float(f_new)
        sf = f_new / self.f if abs(self.f) > 1e-12 else 0.0
        self.f = f_new
        self.sigma_v_1d *= sf
        self.sigma_m_1d *= sf
        self._v_vm_r_tab = self._v_vm_r_tab * sf
        self._v_vm_lin_tab = self._v_vm_lin_tab * sf
        self._v_void_pull_tab = self._v_void_pull_tab * sf
        self._v_vg_r_tab = self._v_vg_r_tab * sf
        self._v_vg_lin_tab = self._v_vg_lin_tab * sf
        self._v12_vv_tab = self._v12_vv_tab * sf
        self._psi_vv_perp = self._psi_vv_perp * (sf ** 2)
        self._psi_vv_para = self._psi_vv_para * (sf ** 2)
        self._psi_vm_perp = self._psi_vm_perp * (sf ** 2)
        self._psi_vm_para = self._psi_vm_para * (sf ** 2)

    def v12_vv_r(self, r: np.ndarray) -> np.ndarray:
        return np.interp(np.asarray(r, dtype=float), self._r_tab, self._v12_vv_tab, right=0.0)

    def sigma_vv_para(self, r: np.ndarray, mu_r: np.ndarray) -> np.ndarray:
        r_arr = np.asarray(r, dtype=float)
        pp = np.interp(r_arr, self._r_tab, self._psi_vv_perp, right=0.0)
        pl = np.interp(r_arr, self._r_tab, self._psi_vv_para, right=0.0)
        var = 2.0 * self.sigma_v_1d ** 2 - 2.0 * (pp * (1.0 - mu_r ** 2) + pl * (mu_r ** 2))
        return np.sqrt(np.maximum(var, 1e-6))

    def sigma_vg_para(self, r: np.ndarray, mu_r: np.ndarray) -> np.ndarray:
        r_arr = np.asarray(r, dtype=float)
        pp = np.interp(r_arr, self._r_tab, self._psi_vm_perp, right=0.0)
        pl = np.interp(r_arr, self._r_tab, self._psi_vm_para, right=0.0)
        var = self.sigma_v_1d ** 2 + self.sigma_m_1d ** 2 - 2.0 * (pp * (1.0 - mu_r ** 2) + pl * (mu_r ** 2))
        return np.sqrt(np.maximum(var, 1e-6))

    # ----- Case A: Exact Gaussian streaming model (real-space-found voids) -----

    def xi_vv_s_caseA(
        self,
        s_perp: np.ndarray,
        s_para: np.ndarray,
        include_exclusion: bool = True,
        use_py: bool | None = None,
        const_sigma: float | None = None,
        zero_v12: bool = False,
        sigma_scale: float = 1.0,
        y_half: float = 65.0,
        n_quad: int = 220,
    ) -> np.ndarray:
        """Exact Gaussian streaming model for xi_vv^{s,A}(s_perp, s_para).

        Splits the r_para integration at the exclusion boundaries +-sqrt(R_ex^2 - s_perp^2)
        so the Heaviside step discontinuity introduces ZERO quadrature ringing!
        """
        sp, sl = np.broadcast_arrays(np.asarray(s_perp, dtype=float), np.asarray(s_para, dtype=float))
        shape = sp.shape
        sp_f = sp.ravel()
        sl_f = sl.ravel()
        out = np.empty_like(sp_f)

        xi_gl, wi_gl = np.polynomial.legendre.leggauss(n_quad)
        f_eff = self.f
        if f_eff < 1e-10 and const_sigma is None:
            return self.xi_vv_r(np.hypot(sp_f, sl_f), include_exclusion=include_exclusion, use_py=use_py).reshape(shape)

        # Integrate 1 + xi_vv^s - 1 = int [xi_vv^r(r)] G(...) dr_para + (int G(...) dr_para - 1)
        # Note: computing directly on 1 + xi_vv^r with wide y_half guarantees exact pair conservation!
        for i in range(sp_f.size):
            p = sp_f[i]
            l = sl_f[i]
            # Build integration panels for r_para around l, explicitly splitting at +-y0 if excluded
            panels = []
            lo_all, hi_all = l - y_half, l + y_half
            if include_exclusion and self.R_ex > 0.0 and p < self.R_ex:
                y0 = np.sqrt(max(self.R_ex ** 2 - p ** 2, 0.0))
                pts = sorted([lo_all, hi_all] + [c for c in (-y0, y0) if lo_all < c < hi_all])
                for a, b in zip(pts[:-1], pts[1:]):
                    mid_pt = 0.5 * (a + b)
                    if abs(mid_pt) < y0 - 1e-12:
                        continue  # strictly 1 + xi_vv^r == 0 inside exclusion sphere!
                    panels.append((a, b))
            else:
                panels.append((lo_all, hi_all))

            acc = 0.0
            for a, b in panels:
                half = 0.5 * (b - a)
                mid = 0.5 * (a + b)
                rp = mid + half * xi_gl
                w = half * wi_gl
                r = np.hypot(p, rp)
                mu_r = np.where(r > 1e-12, rp / r, 0.0)
                xi_r = self.xi_vv_r(r, include_exclusion=include_exclusion, use_py=use_py)
                v12 = 0.0 if zero_v12 else mu_r * self.v12_vv_r(r)
                sig = (const_sigma if const_sigma is not None else self.sigma_vv_para(r, mu_r)) * sigma_scale
                G = np.exp(-0.5 * ((l - rp - v12) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
                acc += float(np.sum(w * (1.0 + xi_r) * G))
            out[i] = acc - 1.0
        return out.reshape(shape)

    def xi_vg_s_caseA(
        self,
        s_perp: np.ndarray,
        s_para: np.ndarray,
        linear_profile: bool = False,
        linear_vel: bool = False,
        include_void_pull: bool = True,
        sigma_scale: float = 1.0,
        y_half: float = 65.0,
        n_quad: int = 160,
    ) -> np.ndarray:
        """Exact parameter-free Gaussian streaming model for xi_vg^{s,A}(s_perp, s_para).

        Uses the full pairwise mean velocity v_12^{vg}(r) = v_{g<-v}(r) + v_{pull}(r)
        by default (include_void_pull=True).
        """
        sp, sl = np.broadcast_arrays(np.asarray(s_perp, dtype=float), np.asarray(s_para, dtype=float))
        shape = sp.shape
        sp_f = sp.ravel()
        sl_f = sl.ravel()
        if self.f < 1e-10:
            return self.xi_vg_r(np.hypot(sp_f, sl_f), linear_profile=linear_profile).reshape(shape)
        xi_gl, wi_gl = np.polynomial.legendre.leggauss(n_quad)
        rp = sl_f[:, None] + y_half * xi_gl[None, :]
        w = y_half * wi_gl[None, :]
        r = np.hypot(sp_f[:, None], rp)
        mu_r = np.where(r > 1e-12, rp / r, 0.0)
        xi_r = self.xi_vg_r(r, linear_profile=linear_profile)
        v_r = mu_r * self.v_vg_r(r, linear_vel=linear_vel, include_void_pull=include_void_pull)
        sig = self.sigma_vg_para(r, mu_r) * sigma_scale
        G = np.exp(-0.5 * ((sl_f[:, None] - rp - v_r) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
        return (np.sum(w * (1.0 + xi_r) * G, axis=1) - 1.0).reshape(shape)

    # ----- Case B: Redshift-space-identified voids (Chuang+2017 + anisotropic BBKS + s-space exclusion) -----

    def _caseB_unexcluded_spectrum(self, k: np.ndarray, mu_k: np.ndarray, kind: str = "vv") -> np.ndarray:
        """Anisotropic linear power spectrum in redshift space for Case B voids.

        Following Chuang et al. (2017, arXiv:1605.05352), voids defined as minima
        of the Gaussian-smoothed redshift-space tracer field delta_{G,g}^s obey:
          delta_v^{s,B}(k) = -(b10_s + b01_s k^2) W_G(k R_G) * (b_g + f mu_k^2) * delta_L(k).
        Note: for b_g > 0, this gives beta_v = f / b_g (POSITIVE, opposite sign from Case A!).
        """
        W = np.exp(-0.5 * (k * self.R_G) ** 2)
        bv_s = -(self.b10_s + self.b01_s * (k ** 2)) * W
        kaiser_g = self.b_g + self.f * (mu_k ** 2)
        Pk = self.cosmo.Pk_lin(k, self.z)
        if kind == "vv":
            return (bv_s ** 2) * (kaiser_g ** 2) * Pk
        elif kind == "vg":
            # Cross-correlation of redshift-space void with redshift-space tracer!
            return bv_s * (kaiser_g ** 2) * Pk
        else:
            raise ValueError(kind)

    def _aniso_pk_to_xi(self, s_perp: np.ndarray, s_para: np.ndarray, kind: str = "vv", n_mu: int = 24) -> np.ndarray:
        """Exact 2D multipole expansion (l=0,2,4,6) inverse Hankel transform of P^s(k, mu_k)."""
        s = np.hypot(s_perp, s_para)
        mu_s = np.where(s > 1e-12, s_para / s, 0.0)
        # Gauss-Legendre in mu_k in [0, 1] (even parity!)
        x_m, w_m = np.polynomial.legendre.leggauss(n_mu)
        muk = 0.5 * (x_m + 1.0)
        wm = 0.5 * w_m
        P_km = self._caseB_unexcluded_spectrum(self.k[:, None], muk[None, :], kind=kind)
        dlnk = np.gradient(self.lnk)
        wk = self.dk_fac * dlnk
        s_flat = s.ravel()
        mu_flat = mu_s.ravel()
        ks = s_flat[:, None] * self.k[None, :]
        xi = np.zeros_like(s_flat)
        for ell in (0, 2, 4, 6):
            Leg_k = special.eval_legendre(ell, muk)
            P_ell = (2 * ell + 1) * (P_km @ (wm * Leg_k))
            # spherical_jn(ell, ks)
            jl = special.spherical_jn(ell, ks)
            sign = (-1) ** (ell // 2)
            xi_ell = sign * (jl @ (wk * P_ell))
            xi += xi_ell * special.eval_legendre(ell, mu_flat)
        return xi.reshape(s.shape)

    def xi_vv_s_caseB(
        self,
        s_perp: np.ndarray,
        s_para: np.ndarray,
        include_exclusion: bool = True,
        use_py: bool | None = None,
    ) -> np.ndarray:
        """Unified Case B prediction: Chuang+17 anisotropic BBKS + isotropic s-space exclusion."""
        sp, sl = np.broadcast_arrays(np.asarray(s_perp, dtype=float), np.asarray(s_para, dtype=float))
        s = np.hypot(sp, sl)
        xi_u = self._aniso_pk_to_xi(sp, sl, kind="vv")
        if not include_exclusion or self.R_ex <= 0.0:
            return xi_u
        py_flag = self.use_py if use_py is None else use_py
        if py_flag:
            g = np.interp(s, self._r_tab, self._g_py_vv_s, left=0.0, right=1.0)
        else:
            g = np.where(s >= self.R_ex, 1.0, 0.0)
        return np.where(s < self.R_ex, -1.0, g * (1.0 + xi_u) - 1.0)

    def xi_vg_s_caseB(
        self,
        s_perp: np.ndarray,
        s_para: np.ndarray,
        apply_sph_map: bool = True,
    ) -> np.ndarray:
        """Unified Case B void-galaxy cross-correlation in redshift space.

        Linear part is exact Gaussian conditional mean <delta_g^s(s) | min in delta_{G,g}^s>;
        optional spherical-expansion mapping turns deep linear minima into physical
        1 + delta_E > 0 void troughs (parameter-free!).
        """
        sp, sl = np.broadcast_arrays(np.asarray(s_perp, dtype=float), np.asarray(s_para, dtype=float))
        xi_lin = self._aniso_pk_to_xi(sp, sl, kind="vg")
        if not apply_sph_map:
            return xi_lin
        # Smoothly map linear contrast delta_m_L = xi_lin / b_g through exact spherical expansion!
        # Wait: xi_lin already includes (1 + beta_g mu_k^2)^2, so apply spherical expansion to the
        # density trough while keeping the linear quadrupole ratio on large scales (|xi_lin| << 1)!
        de = delta_l_to_e(xi_lin / max(self.b_g, 1e-6)) * self.b_g
        return np.maximum(de, -1.0)

    # ----- Pure Kaiser baseline & multipole projection helpers -----

    def xi_vv_kaiser_multipoles(self, s: np.ndarray, b_v: float | None = None, beta_override: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Standard large-scale Kaiser multipoles (xi_0, xi_2, xi_4) with zero exclusion."""
        bv = self.b_v_lin if b_v is None else float(b_v)
        beta = (self.f / bv) if beta_override is None else float(beta_override)
        c0 = (bv ** 2) * (1.0 + (2.0 / 3.0) * beta + (1.0 / 5.0) * beta ** 2)
        c2 = (bv ** 2) * ((4.0 / 3.0) * beta + (4.0 / 7.0) * beta ** 2)
        c4 = (bv ** 2) * ((8.0 / 35.0) * beta ** 2)
        dlnk = np.gradient(self.lnk)
        wk = self.dk_fac * dlnk
        ks = np.asarray(s, dtype=float)[:, None] * self.k[None, :]
        xi0 = c0 * (special.spherical_jn(0, ks) @ (wk * self.Pk))
        xi2 = -c2 * (special.spherical_jn(2, ks) @ (wk * self.Pk))
        xi4 = c4 * (special.spherical_jn(4, ks) @ (wk * self.Pk))
        return xi0, xi2, xi4

    def xi_vg_kaiser_multipoles(self, s: np.ndarray, b_v: float | None = None, b_g: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Exact large-scale cross-Kaiser multipoles for P_vg^s(k,mu) = (b_v + f mu^2)(b_g + f mu^2) P_L(k)."""
        bv = self.b_v_lin if b_v is None else float(b_v)
        bg = self.b_g if b_g is None else float(b_g)
        f = self.f
        c0 = bv * bg + (1.0 / 3.0) * f * (bv + bg) + (1.0 / 5.0) * (f ** 2)
        c2 = (2.0 / 3.0) * f * (bv + bg) + (4.0 / 7.0) * (f ** 2)
        c4 = (8.0 / 35.0) * (f ** 2)
        dlnk = np.gradient(self.lnk)
        wk = self.dk_fac * dlnk
        ks = np.asarray(s, dtype=float)[:, None] * self.k[None, :]
        xi0 = c0 * (special.spherical_jn(0, ks) @ (wk * self.Pk))
        xi2 = -c2 * (special.spherical_jn(2, ks) @ (wk * self.Pk))
        xi4 = c4 * (special.spherical_jn(4, ks) @ (wk * self.Pk))
        return xi0, xi2, xi4

    def multipoles_from_2d(
        self,
        s_grid: np.ndarray,
        fn_2d,
        n_mu: int = 24,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Project any symmetric xi(s_perp, s_para) onto Legendre multipoles (xi_0, xi_2, xi_4)."""
        x_m, w_m = np.polynomial.legendre.leggauss(n_mu)
        mu = 0.5 * (x_m + 1.0)
        w = 0.5 * w_m
        s_arr = np.asarray(s_grid, dtype=float)
        sp = s_arr[:, None] * np.sqrt(1.0 - mu[None, :] ** 2)
        sl = s_arr[:, None] * mu[None, :]
        xi_2d = fn_2d(sp, sl)
        L0 = np.ones_like(mu)
        L2 = special.eval_legendre(2, mu)
        L4 = special.eval_legendre(4, mu)
        xi0 = 1.0 * (xi_2d @ (w * L0))
        xi2 = 5.0 * (xi_2d @ (w * L2))
        xi4 = 9.0 * (xi_2d @ (w * L4))
        return xi0, xi2, xi4
